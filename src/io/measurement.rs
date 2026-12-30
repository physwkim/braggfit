//! What a file of a powder pattern is, told by what stands in it.

use crate::io::cif::{self, Word};
use crate::io::unreadable::numbers;
use crate::io::{
    Pattern, PatternError, Row, Unreadable, Uxd, distances, gsas, is_cif, panalytical, uxd,
};

/// A pattern and what was read in another way than its reader may expect.
#[derive(Clone, Debug, PartialEq)]
pub struct Measurement {
    pub pattern: Pattern,
    pub remarks: Vec<String>,
}

impl From<Uxd> for Measurement {
    fn from(read: Uxd) -> Self {
        Self {
            pattern: read.pattern,
            remarks: read.remark.into_iter().collect(),
        }
    }
}

impl Measurement {
    pub(crate) fn of(two_theta: Vec<f64>, intensity: Vec<f64>) -> Self {
        Self {
            pattern: Pattern {
                two_theta,
                intensity,
                sigma: None,
            },
            remarks: Vec::new(),
        }
    }

    /// Columns picked by their numbers, from 1.
    pub fn of_columns(
        text: &str,
        x: usize,
        y: usize,
        sigma: Option<usize>,
    ) -> Result<Self, PatternError> {
        let (rows, titles) = columns(text)?;
        let picked = rows.into_iter().map(|(line, values)| {
            let own = [Some(x), Some(y), sigma].into_iter().flatten();
            let own = own.map(|at| values.get(at.checked_sub(1)?).copied());
            let reason = "there are fewer columns";
            let own = own.collect::<Option<Vec<f64>>>();
            Ok((line, own.ok_or(PatternError::Line { line, reason })?))
        });
        Self::of_rows(picked.collect::<Result<_, _>>()?, titles)
    }

    fn of_rows(rows: Vec<Row>, titles: usize) -> Result<Self, PatternError> {
        let remark = format!("lines of titles before the numbers: {titles}");
        Ok(Self {
            pattern: Pattern::from_rows(rows)?,
            remarks: (titles > 0).then_some(remark).into_iter().collect(),
        })
    }

    pub fn parse(text: &str) -> Result<Self, PatternError> {
        let first = text.lines().map(str::trim).find(|line| !line.is_empty());
        let first = first.unwrap_or_default().trim_start_matches('\u{feff}');
        let laboratory = if uxd::is_uxd(text) {
            Some(Uxd::parse(text).map(Self::from))
        } else if panalytical::is_one(text) {
            Some(panalytical::parse(text))
        } else if first.starts_with("*RAS_") {
            Some(ras(text))
        } else if first.eq_ignore_ascii_case("SIETRONICS XRD SCAN") {
            Some(sietronics(text))
        } else {
            None
        };
        if let Some(read) = laboratory {
            let read = read.map_err(|error| PatternError::Content(error.to_string()))?;
            in_order(&read.pattern)?;
            return Ok(read);
        }
        let start = text.lines().map(str::trim);
        let mut start = start.filter(|line| !line.is_empty() && !line.starts_with('#'));
        if start.next().is_some_and(is_cif) {
            return profile(text);
        }
        if let Some(read) = stepped(text) {
            return Ok(read);
        }
        let (rows, titles) = match gsas::rows(text).or_else(|| distances::rows(text)) {
            Some(rows) => (rows?, 0),
            None => columns(text)?,
        };
        Self::of_rows(rows, titles)
    }
}

fn in_order(pattern: &Pattern) -> Result<(), PatternError> {
    if pattern.two_theta.len() < 2 {
        return Err(PatternError::TooShort);
    }
    if pattern.two_theta.windows(2).any(|pair| pair[1] <= pair[0]) {
        let reason = "the angles of the scan are not strictly increasing";
        return Err(PatternError::Content(reason.into()));
    }
    Ok(())
}

/// The value of a line `*NAME "value"`.
fn setting<'a>(line: &'a str, name: &str) -> Option<&'a str> {
    let rest = line.strip_prefix(name)?;
    rest.starts_with(' ').then(|| rest.trim().trim_matches('"'))
}

/// Rigaku: angle, intensity and the factor of the attenuator, which is multiplied in.
fn ras(text: &str) -> Result<Measurement, Unreadable> {
    let mut lines = (1..).zip(text.lines().map(str::trim));
    let mut unit = None;
    let mut start = None;
    for (number, line) in lines.by_ref() {
        unit = setting(line, "*MEAS_SCAN_UNIT_Y").or(unit);
        if line == "*RAS_INT_START" {
            start = Some(number);
            break;
        }
    }
    let start = start.ok_or_else(|| Unreadable::new(1, "*RAS_INT_START", "is missing"))?;
    let (mut points, mut factors) = (Vec::new(), Vec::new());
    let mut is_closed = false;
    for (number, line) in lines.by_ref() {
        if line.starts_with('*') {
            is_closed = line == "*RAS_INT_END";
            break;
        }
        let [angle, intensity, ref rest @ ..] = numbers(line)[..] else {
            let reason = format!("{line:?} is not an angle and an intensity");
            return Err(Unreadable::new(number, "point", reason));
        };
        points.push([angle, intensity]);
        factors.push(rest.first().copied().unwrap_or(1.0));
    }
    if !is_closed {
        let reason = "has no *RAS_INT_END after it: the file is cut off";
        return Err(Unreadable::new(start, "*RAS_INT_START", reason));
    }
    let others = lines.filter(|(_, line)| *line == "*RAS_INT_START").count();
    let two_theta = points.iter().map(|point| point[0]).collect();
    let intensity = points.iter().zip(&factors).map(|(p, factor)| p[1] * factor);
    let mut read = Measurement::of(two_theta, intensity.collect());
    if factors.iter().any(|factor| *factor != 1.0) {
        let sigma = points.iter().zip(&factors);
        let sigma = sigma.map(|(point, factor)| point[1].max(1.0).sqrt() * factor);
        read.pattern.sigma = Some(sigma.collect());
        let remark = "the factors of the attenuator in the file are multiplied in";
        read.remarks.push(remark.into());
    }
    if let Some(unit) = unit.filter(|unit| !unit.is_empty() && *unit != "counts") {
        let remark =
            format!("the file gives {unit}, not counts: its square root is no uncertainty");
        read.remarks.push(remark);
    }
    if others > 0 {
        let remark = format!("the first scan of the file; {others} more are left out");
        read.remarks.push(remark);
    }
    Ok(read)
}

/// First angle, last one and step on lines of their own, and the counts after `SCANDATA`.
fn sietronics(text: &str) -> Result<Measurement, Unreadable> {
    let lines: Vec<(usize, &str)> = (1..).zip(text.lines().map(str::trim)).collect();
    let title = lines.iter().position(|(_, line)| !line.is_empty());
    let head = lines.get(title.unwrap_or(0) + 1..).unwrap_or_default();
    let value = |at: usize, name: &str| {
        let line = head.get(at).map_or("", |(_, line)| *line);
        let found = numbers(line).first().copied();
        found.ok_or_else(|| Unreadable::new(at + 2, name, format!("{line:?} is not a number")))
    };
    let (first, last, step) = (value(0, "start")?, value(1, "end")?, value(2, "step")?);
    let data = head.iter().position(|(_, line)| *line == "SCANDATA");
    let data = data.ok_or_else(|| Unreadable::new(1, "SCANDATA", "is missing"))?;
    let mut intensity = Vec::new();
    for (number, line) in &head[data + 1..] {
        let own = numbers(line);
        if own.len() != words(line).count() {
            return Err(Unreadable::new(*number, "counts", format!("{line:?}")));
        }
        intensity.extend(own);
    }
    let expected = (last - first) / step + 1.0;
    if step <= 0.0 || (expected - intensity.len() as f64).abs() > 1.0 {
        let reason = format!(
            "{} counts from {first} to {last} in steps of {step}",
            intensity.len()
        );
        return Err(Unreadable::new(4, "step", reason));
    }
    let two_theta = (0..intensity.len()).map(|i| first + step * i as f64);
    Ok(Measurement::of(two_theta.collect(), intensity))
}

fn words(line: &str) -> impl Iterator<Item = &str> {
    line.split([' ', '\t', ',']).filter(|word| !word.is_empty())
}

/// First angle, step and last one, perhaps before a title, and then the counts, as many of them as
/// that makes. `None` when the numbers do not agree: these files have no mark.
fn stepped(text: &str) -> Option<Measurement> {
    let lines = text.lines().map(str::trim);
    let lines = lines.filter(|line| !line.is_empty() && !line.starts_with(['#', '!']));
    let lines: Vec<&str> = lines.collect();
    let of = |at: usize| {
        let [first, step, last, ..] = numbers(lines[at])[..] else {
            return None;
        };
        let count = (last - first) / step + 1.0;
        let is_whole = step > 0.0 && count > 3.0 && (count - count.round()).abs() < 0.02;
        let body = &lines[at + 1..];
        let expected = is_whole.then_some(count.round() as usize)?;
        // A line of three may be a point with its uncertainty.
        if body.iter().all(|line| words(line).count() == 3)
            || body.iter().map(|line| words(line).count()).sum::<usize>() != expected
        {
            return None;
        }
        let counts: Vec<f64> = body.iter().flat_map(|line| numbers(line)).collect();
        (counts.len() == expected).then(|| {
            let two_theta = (0..expected).map(|i| first + step * i as f64);
            Measurement::of(two_theta.collect(), counts)
        })
    };
    (0..lines.len().min(8)).find_map(of)
}

/// Lines before the first that starts with a number are titles, as is the number of points alone on
/// its line. Between semicolons a comma is that of a decimal.
fn columns(text: &str) -> Result<(Vec<Row>, usize), PatternError> {
    let mut rows: Vec<Row> = Vec::new();
    let mut titles = Vec::new();
    let mut promised = None;
    let mut is_wave = false;
    for (line, raw) in (1..).zip(text.lines()) {
        let trimmed = raw.trim().trim_start_matches('\u{feff}');
        if trimmed.is_empty() || trimmed.starts_with(['#', '!']) || trimmed == "XYDATA" {
            continue;
        }
        if is_wave && trimmed == "END" {
            break;
        }
        let decimal = trimmed.contains(';').then(|| {
            let points = trimmed.replace(',', ".");
            points.replace(';', " ")
        });
        let numbers = words(decimal.as_deref().unwrap_or(trimmed)).map(str::parse::<f64>);
        let numbers: Vec<_> = numbers.collect();
        if rows.is_empty() && numbers.first().is_some_and(Result::is_err) {
            is_wave |= trimmed == "BEGIN";
            titles.push(line);
            continue;
        }
        if !rows.is_empty() && trimmed.to_uppercase().starts_with("BANK") {
            let reason = "a second BANK: say which to read as fullprof:14,2";
            return Err(PatternError::Line { line, reason });
        }
        let values = numbers.into_iter().collect::<Result<Vec<_>, _>>();
        let reason = "not a number";
        let values = values.map_err(|_| PatternError::Line { line, reason })?;
        if let [count] = values[..]
            && rows.is_empty()
            && !titles.is_empty()
            && promised.is_none()
        {
            promised = Some((line, count));
            continue;
        }
        rows.push((line, values));
    }
    if let (true, Some(line)) = (rows.is_empty(), titles.first()) {
        let reason = "not a number";
        return Err(PatternError::Line {
            line: *line,
            reason,
        });
    }
    if let Some((line, count)) = promised
        && count != rows.len() as f64
    {
        let reason = "neither two columns nor the number of points that follow";
        return Err(PatternError::Line { line, reason });
    }
    Ok((rows, titles.len() + usize::from(promised.is_some())))
}

const ANGLES: [&str; 4] = [
    "_pd_proc_2theta_corrected",
    "_pd_meas_2theta_corrected",
    "_pd_meas_2theta_scan",
    "_pd_meas_time_of_flight",
];
const INTENSITIES: [&str; 5] = [
    "_pd_meas_counts_total",
    "_pd_meas_intensity_total",
    "_pd_proc_intensity_total",
    "_pd_meas_intensity_net",
    "_pd_proc_intensity_net",
];

/// The measured profile of a powder CIF: a loop of intensities with their angles or times, or with
/// a range and a step for them.
fn profile(text: &str) -> Result<Measurement, PatternError> {
    let refuse = |reason: &str| PatternError::Content(reason.into());
    let words = cif::words(text);
    let tables = cif::tables(&words);
    let column = |names: &[String], wanted: &[&str]| {
        let mut wanted = wanted.iter();
        wanted.find_map(|own| names.iter().position(|name| name == own))
    };
    let mut found = tables
        .iter()
        .filter_map(|table| Some((table, column(&table.names, &INTENSITIES)?)));
    let (table, height) = found.next().ok_or_else(|| {
        refuse("this is a CIF without a measured profile, which is read as a structure and not as data")
    })?;
    let others = found.count();
    let angle = column(&table.names, &ANGLES);
    let weight = column(&table.names, &["_pd_proc_ls_weight"]);
    let single = |name: &str| {
        let after = |at: usize| words.get(at + 1).and_then(|word| cif::with_esd(word.1));
        let at = words
            .iter()
            .position(|word: &Word| cif::name(word).as_deref() == Some(name));
        at.and_then(after).map(|[value, _]| value)
    };
    let range = ["_pd_meas", "_pd_proc"].iter().find_map(|kind| {
        let of = |end: &str| single(&format!("{kind}_2theta_range_{end}"));
        Some((of("min")?, of("inc")?))
    });
    if angle.is_none() && range.is_none() {
        let reason = "the profile of this CIF has neither angles 2θ nor times of flight";
        return Err(refuse(reason));
    }
    let mut points: Vec<[f64; 4]> = Vec::new();
    for (index, row) in table.body.chunks(table.names.len()).enumerate() {
        let value = |at: usize| {
            let word = row.get(at).map_or("nothing", |word| word.1);
            cif::with_esd(word).ok_or_else(|| {
                let name = &table.names[at];
                let reason = format!("point {} of the profile: {name} is {word:?}", index + 1);
                PatternError::Content(reason)
            })
        };
        if row
            .get(height)
            .is_some_and(|word| matches!(word.1, "." | "?"))
        {
            continue;
        }
        let [y, sigma] = value(height)?;
        let x = match (angle, range) {
            (Some(at), _) => value(at)?[0],
            (None, Some((first, step))) => first + step * index as f64,
            (None, None) => return Err(refuse("no angles")),
        };
        let weight = weight.map_or(Ok([0.0; 2]), value)?[0];
        points.push([x, y, sigma, weight]);
    }
    let pick = |at: usize| -> Vec<f64> { points.iter().map(|point| point[at]).collect() };
    let mut read = Measurement::of(pick(0), pick(1));
    in_order(&read.pattern)?;
    if points.iter().all(|point| point[2] > 0.0) {
        read.pattern.sigma = Some(pick(2));
    } else if points.iter().all(|point| point[3] > 0.0) {
        read.pattern.sigma = Some(points.iter().map(|p| p[3].powf(-0.5)).collect());
        read.remarks
            .push("the uncertainties are those of the weights in the file".into());
    }
    read.remarks
        .push(format!("the column {} of the CIF", table.names[height]));
    if others > 0 {
        let remark = format!("the first profile of the file; {others} more are left out");
        read.remarks.push(remark);
    }
    Ok(read)
}
