//! The data files a control file goes with.

use std::fmt::Write;

use crate::io::{Measurement, Unreadable, Uxd};

use crate::pcr::model::{Pattern, Pcr};
use crate::pcr::text::Issue;

/// An observed pattern.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Data {
    pub two_theta: Vec<f64>,
    pub intensity: Vec<f64>,
    /// Standard uncertainties, when the file has them.
    pub sigma: Option<Vec<f64>>,
    /// Of the sample, in K, when the format has it and the file gives it.
    pub temperature: Option<f64>,
    /// What was read in another way than its reader may expect.
    pub remarks: Vec<String>,
}

impl Data {
    /// Readings at one angle as their mean with the weights 1/σ², which gives a least-squares sum
    /// the same minimum. `None` when there is such an angle and no σ.
    pub(crate) fn merged(self) -> Option<Self> {
        if self.two_theta.windows(2).all(|pair| pair[0] < pair[1]) {
            return Some(self);
        }
        let sigma = self.sigma?;
        let mut merged = Self {
            temperature: self.temperature,
            remarks: self.remarks,
            ..Self::default()
        };
        let mut sums: Vec<[f64; 2]> = Vec::new();
        for ((x, y), sigma) in self.two_theta.iter().zip(&self.intensity).zip(sigma) {
            let weight = sigma.powi(-2);
            if merged.two_theta.last() != Some(x) {
                merged.two_theta.push(*x);
                sums.push([0.0; 2]);
            }
            let sum = sums.last_mut()?;
            sum[0] += weight;
            sum[1] += weight * y;
        }
        merged.intensity = sums.iter().map(|[weight, sum]| sum / weight).collect();
        merged.sigma = Some(sums.iter().map(|[weight, _]| weight.powf(-0.5)).collect());
        Some(merged)
    }
}

/// Lines of a header the program skips at most.
const HEADER: usize = 7;
/// Lines it always skips before two or three columns.
const COLUMNS_HEADER: usize = 6;
/// A step no scan has; it bounds what a corrupted header can ask for.
const MOST_POINTS: f64 = 1.0e7;

type Numbered<'a> = (usize, &'a str);

pub(crate) fn numbers(text: &str) -> Vec<f64> {
    (text.split([' ', '\t', ',']).filter(|word| !word.is_empty()))
        .map_while(|word| word.parse().ok().filter(|v: &f64| v.is_finite()))
        .collect()
}

fn of_a_laboratory(read: Result<Measurement, Unreadable>) -> Result<Data, Issue> {
    let read = read.map_err(|error| Issue::new(error.line, error.item, error.reason))?;
    Ok(Data {
        two_theta: read.pattern.two_theta,
        intensity: read.pattern.intensity,
        sigma: read.pattern.sigma,
        temperature: None,
        remarks: read.remarks,
    })
}

/// First angle, step and number of points of `Ti step Tf`.
fn grid(text: &str) -> Option<(f64, f64, usize)> {
    let &[first, step, last, ..] = numbers(text).as_slice() else {
        return None;
    };
    let count = (last - first) / step + 1.5;
    (step > 0.0 && (4.0..MOST_POINTS).contains(&count)).then_some((first, step, count as usize))
}

impl Data {
    /// `ins` is the format as the control file numbers it. An issue names a line of `text`. For a
    /// file of several banks or by time of flight, [`Pcr::data`] knows which bank and what steps.
    pub fn parse(text: &str, ins: i32) -> Result<Self, Issue> {
        Self::of_bank(text, ins, 0, false)
    }

    /// The bank `index`, from 0, of a file whose control file is not known. `by_time`: a file of
    /// GSAS (`ins` = 12) is by time of flight.
    pub fn of_file(text: &str, ins: i32, index: usize, by_time: bool) -> Result<Self, Issue> {
        let banks = matches!(ins, 0 | 14) || ins == 12 && by_time;
        if index > 0 && !banks {
            let reason = format!("{ins}: this data format has one bank only");
            return Err(Issue::new(1, "Ins", reason));
        }
        let data = Self::of_bank(text, ins, index, by_time)?;
        let twice = || {
            Issue::new(
                1,
                "x",
                "a place comes twice, and nothing says how sure it is",
            )
        };
        data.merged().ok_or_else(twice)
    }

    /// The bank `index` in the order of the file, by its times or by its angles.
    fn of_bank(text: &str, ins: i32, index: usize, by_time: bool) -> Result<Self, Issue> {
        let lines: Vec<Numbered> = (1..).zip(text.lines()).collect();
        match ins {
            0 if lines.iter().any(is_bank) => raw_bank(&lines, index),
            0 => stepped(&lines, 1),
            1 => counted(&lines),
            2 => forty_lines(&lines),
            3 => several_scans(&lines),
            4 | -4 => stepped(&lines, 2),
            5 => two_axis(&lines),
            6 => detectors(&lines),
            7 => triples(&lines),
            8 => apart(&lines),
            9 => of_a_laboratory(Uxd::parse(text).map(Measurement::from)),
            10 => headed_columns(&lines),
            11 => timed(&lines),
            // The program goes to the next bank with times only.
            12 => gsas(&lines, if by_time { index } else { 0 }, by_time),
            13 => of_a_laboratory(crate::io::panalytical::parse(text)),
            14 => bank(&lines, index),
            _ => Err(Issue::new(
                1,
                "Ins",
                format!("{ins}: this data format is not supported"),
            )),
        }
    }

    /// A measured background: the first angle, the step and the last one before the heights, or a
    /// comment before pairs of angle and height.
    pub fn parse_background(text: &str) -> Result<Self, Issue> {
        let lines: Vec<Numbered> = (1..).zip(text.lines()).collect();
        if let Some(first) = lines.first()
            && grid(first.1).is_some()
            && let Ok(data) = stepped(&lines, 1)
        {
            return Ok(data);
        }
        let data = columns(lines.get(1..).unwrap_or_default(), [1.0, 1.0])?;
        if let Some(pair) = data.two_theta.windows(2).find(|pair| pair[0] == pair[1]) {
            let reason = format!("{} comes twice", pair[0]);
            return Err(Issue::new(2, "2θ", reason));
        }
        Ok(data)
    }

    /// Columns of 2θ, intensity and σ if there is one.
    pub(crate) fn text(&self) -> String {
        let mut text = String::new();
        for (i, (x, y)) in self.two_theta.iter().zip(&self.intensity).enumerate() {
            // The angles of a step scan are sums, whose last digits mean nothing.
            write!(text, "{x:.6} {y:?}").expect("a String takes all");
            if let Some(sigma) = &self.sigma {
                write!(text, " {:?}", sigma[i]).expect("a String takes all");
            }
            text.push('\n');
        }
        text
    }

    /// Zero intensity from `min` to `max`, for a calculation without data.
    #[must_use]
    pub(crate) fn blank(min: f64, step: f64, max: f64) -> Option<Self> {
        let (first, step, count) = grid(&format!("{min} {step} {max}"))?;
        Some(Self {
            two_theta: angles(first, step, count),
            intensity: vec![0.0; count],
            ..Self::default()
        })
    }

    /// The points whose index and angle `keep` holds for.
    pub(crate) fn only(&self, keep: impl Fn(usize, f64) -> bool) -> Self {
        let kept: Vec<usize> = (0..self.two_theta.len())
            .filter(|&i| keep(i, self.two_theta[i]))
            .collect();
        let pick = |values: &Vec<f64>| kept.iter().map(|&i| values[i]).collect();
        Self {
            two_theta: pick(&self.two_theta),
            intensity: pick(&self.intensity),
            sigma: self.sigma.as_ref().map(pick),
            temperature: self.temperature,
            remarks: self.remarks.clone(),
        }
    }
}

impl Pcr {
    /// The data of the pattern `index` in the text of its file. Patterns in a row that name one
    /// file take its banks in their order.
    ///
    /// # Errors
    ///
    /// An issue that names a line of `text`.
    ///
    /// # Panics
    ///
    /// If there is no such pattern.
    pub fn data(&self, index: usize, text: &str) -> Result<Data, Issue> {
        let pattern = &self.patterns[index];
        let name = |pattern: &Pattern| pattern.data.as_ref().map(|name| name.item.clone());
        let own = name(pattern);
        let before = (self.patterns[..index].iter().rev())
            .take_while(|other| own.is_some() && name(other) == own)
            .count();
        let ins = pattern.output.item.ins;
        Data::of_bank(text, ins, before, pattern.flight.is_some())
    }
}

pub(crate) fn angles(first: f64, step: f64, count: usize) -> Vec<f64> {
    (0..count).map(|i| first + step * i as f64).collect()
}

/// A number in a field of fixed columns, where a blank is zero and digits without a point have
/// `decimals` behind it.
fn field(line: &Numbered, from: usize, width: usize, decimals: i32) -> Result<f64, Issue> {
    let (number, text) = *line;
    let end = text.len().min(from + width);
    let word = text.get(from.min(end)..end).unwrap_or("?").trim();
    if word.is_empty() {
        return Ok(0.0);
    }
    let value = word.parse().ok().filter(|v: &f64| v.is_finite());
    let Some(value) = value else {
        let reason = format!("{word:?} in column {} is not a number", from + 1);
        return Err(Issue::new(number, "field", reason));
    };
    let is_whole = !word.contains(['.', 'e', 'E']);
    Ok(value / if is_whole { 10_f64.powi(decimals) } else { 1.0 })
}

fn line<'a, 'b>(lines: &'b [Numbered<'a>], index: usize) -> Result<&'b Numbered<'a>, Issue> {
    (lines.get(index)).ok_or_else(|| Issue::new(lines.len(), "header", "the file ends in it"))
}

/// First angle, step and number of points in the line of this index.
fn grid_in(lines: &[Numbered], index: usize) -> Result<(f64, f64, usize), Issue> {
    let (number, text) = *line(lines, index)?;
    grid(text).ok_or_else(|| Issue::new(number, "header", "not first angle, step and last angle"))
}

/// Pairs of two values in fields of these widths, to the end of the lines or up to a second value
/// of −1000.
fn pairs(lines: &[Numbered], widths: [usize; 2]) -> Result<Vec<[f64; 2]>, Issue> {
    let width = widths[0] + widths[1];
    let mut found = Vec::new();
    for line in lines {
        for i in 0..line.1.trim_end().len().div_ceil(width) {
            let first = field(line, i * width, widths[0], 0)?;
            let second = field(line, i * width + widths[0], widths[1], 0)?;
            if (second + 1000.0).abs() < 1.0e-3 {
                return Ok(found);
            }
            found.push([first, second]);
        }
    }
    Ok(found)
}

fn enough<T>(found: &mut Vec<T>, count: usize, header: usize) -> Result<(), Issue> {
    if found.len() < count {
        let reason = format!("{} values follow where it announces {count}", found.len());
        return Err(Issue::new(header, "header", reason));
    }
    found.truncate(count);
    Ok(())
}

/// Means of several detectors: their number and the intensity, whose variance is
/// `norm`·intensity/number.
fn averaged(first: f64, step: f64, means: &[[f64; 2]], norm: f64) -> Data {
    let intensity = |[_, y]: [f64; 2]| if y <= 1.0e-5 { 1.0 } else { y };
    let sigma = |[n, y]: [f64; 2]| (norm * intensity([n, y]) / n.max(1.0)).sqrt();
    Data {
        two_theta: angles(first, step, means.len()),
        intensity: means.iter().copied().map(intensity).collect(),
        sigma: Some(means.iter().copied().map(sigma).collect()),
        ..Data::default()
    }
}

/// `Ins` = 1: `Ti step Tf` and ten pairs of detectors and intensity a line.
fn counted(lines: &[Numbered]) -> Result<Data, Issue> {
    let (first, step, count) = grid_in(lines, 0)?;
    let mut means = pairs(&lines[1..], [2, 6])?;
    enough(&mut means, count, 1)?;
    Ok(averaged(first, step, &means, 1.0))
}

/// `Ins` = 2: after five lines forty with half their first 2θ and ten intensities 0.2° apart. The
/// first and the last point take the intensities of their neighbours.
fn forty_lines(lines: &[Numbered]) -> Result<Data, Issue> {
    const LINES: usize = 40;
    let start = field(line(lines, 5)?, 0, 7, 3)?;
    let mut intensity = Vec::with_capacity(10 * LINES);
    for index in 5..5 + LINES {
        let line = line(lines, index)?;
        let angle = field(line, 0, 7, 3)?;
        if (angle - start - (index - 5) as f64).abs() > 0.01 {
            let reason = format!("{angle} is not 1° behind the angle of the line before");
            return Err(Issue::new(line.0, "angle", reason));
        }
        for column in 0..10 {
            intensity.push(field(line, 7 + 6 * column, 6, 0)?);
        }
    }
    let last = intensity.len() - 1;
    intensity[0] = intensity[1];
    intensity[last] = intensity[last - 1];
    Ok(Data {
        two_theta: angles(2.0 * start, 0.2, intensity.len()),
        intensity,
        remarks: vec![
            "the program takes the angle before each line but the first for an intensity, and \
             loses the last of the line; here all ten are read"
                .into(),
        ],
        ..Data::default()
    })
}

/// `Ins` = 3: the first angle, the step and, last of three temperatures, that of the sample stand
/// in the fourth line, the number of points in the fifth.
fn several_scans(lines: &[Numbered]) -> Result<Data, Issue> {
    let scan = line(lines, 3)?;
    let (first, step) = (field(scan, 23, 8, 3)?, field(scan, 23 + 6 * 9, 8, 3)?);
    let count = field(line(lines, 4)?, 0, 4, 0)?;
    if step <= 0.0 || count < 1.0 {
        return Err(Issue::new(4, "header", "no step or no points"));
    }
    let mut means = pairs(&lines[5..], [2, 8])?;
    enough(&mut means, count as usize, 5)?;
    let temperature = field(scan, 23 + 9 * 9, 8, 3).ok();
    Ok(Data {
        temperature: temperature.filter(|kelvin| *kelvin > 0.0),
        ..averaged(first, step, &means, 1.0)
    })
}

/// `Ins` = 6: the step in the second line, the first angle in the third and in the fourth the
/// monitor counts the intensities are for and were measured with. The program never uses the line
/// of points before the one that ends the file, full or not.
fn detectors(lines: &[Numbered]) -> Result<Data, Issue> {
    let step = field(line(lines, 1)?, 16, 8, 3)?;
    let first = field(line(lines, 2)?, 0, 8, 3)?;
    let monitors = line(lines, 3)?;
    let (now, measured) = (field(monitors, 0, 8, 0)?, field(monitors, 8, 8, 0)?);
    if step <= 0.0 {
        return Err(Issue::new(2, "header", "no step in columns 17 to 24"));
    }
    let norm = if measured < 1.0 { 1.0 } else { now / measured };
    let ends = |line: &Numbered| field(line, 2, 6, 0).is_ok_and(|y| (y + 1000.0).abs() < 1.0e-3);
    let mut body = &lines[4..];
    if let Some(end) = body.iter().position(ends) {
        body = &body[..end.saturating_sub(1)];
    }
    let means = pairs(body, [2, 6])?;
    Ok(averaged(first, step, &means, norm))
}

/// Numbers that go on over lines.
fn listed(lines: &[Numbered], count: usize, header: usize) -> Result<(Vec<f64>, usize), Issue> {
    let mut found = Vec::new();
    let mut used = 0;
    for (number, text) in lines {
        if found.len() >= count {
            break;
        }
        let words = text.split([' ', '\t', ',']).filter(|w| !w.is_empty());
        let read = numbers(text);
        if read.len() < words.count() {
            let reason = format!("{text:?} is not all numbers");
            return Err(Issue::new(*number, "intensity", reason));
        }
        found.extend(read);
        used += 1;
    }
    enough(&mut found, count, header)?;
    Ok((found, used))
}

/// The program takes a variance of 1 where there is none.
fn uncertainty(variance: f64) -> f64 {
    if variance < 1.0e-6 {
        1.0
    } else {
        variance.sqrt()
    }
}

/// `Ins` = 5: after three lines of text a line of counts and monitors, `Ti step Tf`, all
/// intensities and perhaps all uncertainties.
fn two_axis(lines: &[Numbered]) -> Result<Data, Issue> {
    let (number, text) = *line(lines, 3)?;
    let [_, _, _, has_sigma, monitors @ ..] = &numbers(text)[..] else {
        return Err(Issue::new(number, "header", "fewer than four numbers"));
    };
    let (first, step, count) = grid_in(lines, 4)?;
    let (intensity, used) = listed(&lines[5..], count, 5)?;
    let sigma = if *has_sigma == 0.0 {
        let norm = match monitors {
            [a, b, ..] if *a > 1.0 && *b > 1.0 => a / b,
            _ => 1.0,
        };
        intensity.iter().map(|y| uncertainty(y * norm)).collect()
    } else {
        let (sigma, _) = listed(&lines[5 + used..], count, 5)?;
        sigma.into_iter().map(|s| uncertainty(s * s)).collect()
    };
    Ok(Data {
        two_theta: angles(first, step, count),
        intensity,
        sigma: Some(sigma),
        ..Data::default()
    })
}

/// `Ins` = 7: the number of points, and five points of angle, intensity and uncertainty a line, of
/// which the program halves the variance.
fn triples(lines: &[Numbered]) -> Result<Data, Issue> {
    let count = field(line(lines, 0)?, 0, 5, 0)? as usize;
    let mut points = Vec::new();
    for line in &lines[1..] {
        for from in (0..line.1.trim_end().len()).step_by(23) {
            points.push([
                field(line, from, 7, 2)?,
                field(line, from + 8, 8, 1)?,
                field(line, from + 17, 5, 1)?,
            ]);
        }
    }
    enough(&mut points, count, 1)?;
    if let Some(i) = (1..count).find(|&i| points[i][0] <= points[i - 1][0]) {
        let reason = format!("{} does not come after {}", points[i][0], points[i - 1][0]);
        return Err(Issue::new(2 + i / 5, "2θ", reason));
    }
    Ok(Data {
        two_theta: points.iter().map(|p| p[0]).collect(),
        intensity: points.iter().map(|p| p[1]).collect(),
        sigma: Some((points.iter().map(|p| uncertainty(0.5 * p[2] * p[2]))).collect()),
        ..Data::default()
    })
}

/// `Ins` = 8: after two lines of text `Ti step Tf`, all intensities and all uncertainties.
fn apart(lines: &[Numbered]) -> Result<Data, Issue> {
    let (first, step, count) = grid_in(lines, 2)?;
    let (intensity, used) = listed(&lines[3..], count, 3)?;
    let (sigma, _) = listed(&lines[3 + used..], count, 3)?;
    Ok(Data {
        two_theta: angles(first, step, count),
        intensity,
        sigma: Some(sigma.into_iter().map(|s| uncertainty(s * s)).collect()),
        ..Data::default()
    })
}

/// `Ins` = 11: after four lines of text `Ti step Tf` and five pairs of time and intensity a line;
/// the intensities are taken to the mean time.
fn timed(lines: &[Numbered]) -> Result<Data, Issue> {
    let (first, step, count) = grid_in(lines, 4)?;
    let mut points = pairs(&lines[5..], [6, 10])?;
    enough(&mut points, count, 5)?;
    if points.iter().any(|[time, _]| *time < 1.0e-6) {
        return Err(Issue::new(5, "time", "a point was measured for no time"));
    }
    let mean = points.iter().map(|p| p[0]).sum::<f64>() / count as f64;
    Ok(Data {
        two_theta: angles(first, step, count),
        intensity: points.iter().map(|[time, y]| y * mean / time).collect(),
        sigma: None,
        ..Data::default()
    })
}

/// `Ti step Tf` and then the intensities, or with `rows` = 2 rows of ten intensities and rows of
/// their uncertainties in turn.
fn stepped(lines: &[Numbered], rows: usize) -> Result<Data, Issue> {
    let found = (lines.iter().take(HEADER).enumerate())
        .find_map(|(i, (number, text))| Some((i, *number, grid(text)?)));
    let Some((header, number, (first, step, count))) = found else {
        let reason = format!("no line of first angle, step and last angle in the first {HEADER}");
        return Err(Issue::new(1, "header", reason));
    };
    let mut columns = vec![Vec::new(); rows];
    let filled = (lines[header + 1..].iter()).filter(|(_, text)| !text.trim().is_empty());
    for (i, (number, text)) in filled.enumerate() {
        let column = &mut columns[i % rows];
        if column.len() >= count {
            break;
        }
        let words = text
            .split([' ', '\t', ','])
            .filter(|w| !w.is_empty())
            .count();
        let read = numbers(text);
        if read.len() < words {
            return Err(Issue::new(
                *number,
                "intensity",
                format!("{text:?} is not all numbers"),
            ));
        }
        column.extend(read);
    }
    for column in &mut columns {
        if column.len() < count {
            let reason = format!("{} values follow where it announces {count}", column.len());
            return Err(Issue::new(number, "header", reason));
        }
        column.truncate(count);
    }
    let sigma = (rows == 2).then(|| columns.pop().expect("two columns"));
    Ok(Data {
        two_theta: angles(first, step, count),
        intensity: columns.pop().expect("one column"),
        sigma,
        ..Data::default()
    })
}

/// 2θ, intensity and perhaps σ after six lines, which with `XYDATA` may hold factors.
fn headed_columns(lines: &[Numbered]) -> Result<Data, Issue> {
    let (header, body) = lines.split_at(COLUMNS_HEADER.min(lines.len()));
    let mut factors = [1.0, 1.0];
    let mut step = None;
    let mut temperature = None;
    if header
        .first()
        .is_some_and(|(_, t)| t.trim_start().starts_with("XYDATA"))
    {
        for (_, text) in header {
            if let Some(rest) = text.trim_start().strip_prefix("TEMP") {
                temperature = numbers(rest).first().copied();
            }
            let Some(rest) = text.trim_start().strip_prefix("INTER") else {
                continue;
            };
            let values = numbers(rest);
            if let [x, y, interpolate, ..] = values[..] {
                step = (values.get(3).copied()).filter(|_| interpolate != 0.0);
                factors = [x, y].map(|f| if f == 0.0 { 1.0 } else { f });
            }
        }
    }
    let mut data = columns(body, factors)?;
    data.temperature = temperature.filter(|kelvin| *kelvin > 0.0);
    let is_off = |step: f64| {
        let first = data.two_theta.first().copied().unwrap_or_default();
        let places = (0..).map(|i| first + step * f64::from(i));
        (data.two_theta.iter().zip(places)).any(|(x, place)| (x - place).abs() > 0.1 * step)
    };
    if step.is_some_and(is_off) {
        let remark = "the points stay as measured; the program would take heights at a constant \
                      step for them, but calculate at the places in the file";
        data.remarks.push(remark.into());
    }
    Ok(data)
}

fn is_bank(line: &Numbered) -> bool {
    line.1.starts_with("BANK")
}

/// The lines of one bank, from the one that starts it, and a remark if there are others.
fn bank_of<'a, 'b>(
    lines: &'b [Numbered<'a>],
    index: usize,
    starts: impl Fn(&Numbered<'a>) -> bool,
) -> Result<(&'b [Numbered<'a>], Vec<String>), Issue> {
    let heads: Vec<usize> = (0..lines.len()).filter(|&i| starts(&lines[i])).collect();
    let Some(&head) = heads.get(index) else {
        let reason = match heads.len() {
            0 => "no line begins with it".into(),
            n => format!(
                "the file has {n}, and this pattern needs number {}",
                index + 1
            ),
        };
        return Err(Issue::new(1, "BANK", reason));
    };
    let end = heads.get(index + 1).copied().unwrap_or(lines.len());
    let remark = format!(
        "of the {} banks of the file this is number {} ({})",
        heads.len(),
        index + 1,
        lines[head].1.trim()
    );
    let remarks = if heads.len() > 1 {
        vec![remark]
    } else {
        Vec::new()
    };
    Ok((&lines[head..end], remarks))
}

/// `Ins` = 0 with `BANK`: behind it the number of points up to column 41, the first time and the
/// step from column 47 to 90.
fn raw_bank(lines: &[Numbered], index: usize) -> Result<Data, Issue> {
    let (lines, remarks) = bank_of(lines, index, is_bank)?;
    let (number, text) = lines[0];
    let part = |from: usize, to: usize| {
        let to = to.min(text.len());
        numbers(text.get(from.min(to)..to).unwrap_or_default())
    };
    let (&[_, count, ..], &[first, step, ..]) = (&part(4, 41)[..], &part(46, 90)[..]) else {
        let reason = "no number of points up to column 41, or no first time and step behind it";
        return Err(Issue::new(number, "BANK", reason));
    };
    if step <= 0.0 || !(1.0..MOST_POINTS).contains(&count) {
        return Err(Issue::new(number, "BANK", "no step or no points"));
    }
    let count = count as usize;
    let (intensity, _) = listed(&lines[1..], count, number)?;
    Ok(Data {
        two_theta: angles(first, step, count),
        intensity,
        remarks,
        ..Data::default()
    })
}

/// Points of `N` fields of these widths and implied decimals, `a_line` of them in a line.
fn points<const N: usize>(
    lines: &[Numbered],
    fields: [(usize, i32); N],
    a_line: usize,
    count: usize,
    header: usize,
) -> Result<Vec<[f64; N]>, Issue> {
    let width: usize = fields.iter().map(|f| f.0).sum();
    let mut found = Vec::new();
    for line in lines {
        for i in 0..line.1.trim_end().len().div_ceil(width).min(a_line) {
            if found.len() == count {
                return Ok(found);
            }
            let mut from = i * width;
            let mut point = [0.0; N];
            for (value, (width, decimals)) in point.iter_mut().zip(fields) {
                *value = field(line, from, width, decimals)?;
                from += width;
            }
            found.push(point);
        }
    }
    enough(&mut found, count, header)?;
    Ok(found)
}

/// `Ins` = 12: after `BANK` the number of the bank, of points and of lines, how the points are
/// spaced, four numbers and the kind of the fields. `ESD` and `STD` count from the first angle and
/// the step in 0.01°, or from the first time and the step in µs; `ALT` has its times in 1/32 µs and with `RALF` counts of a channel, which are
/// divided by its width in ms. A point whose uncertainty is zero was not measured.
fn gsas(lines: &[Numbered], index: usize, by_time: bool) -> Result<Data, Issue> {
    let (lines, remarks) = bank_of(lines, index, is_bank)?;
    let (number, text) = lines[0];
    let issue = |reason: String| Issue::new(number, "BANK", reason);
    let words: Vec<&str> = text.split_whitespace().collect();
    let count = (words.get(2).and_then(|word| word.parse().ok()))
        .filter(|&count: &usize| count > 0 && (count as f64) < MOST_POINTS)
        .ok_or_else(|| issue("no number of points".into()))?;
    let spacing = words.get(4).copied().unwrap_or_default();
    let values = numbers(&words.get(5..).unwrap_or_default().join(" "));
    let kind = words.get(5 + values.len()).copied().unwrap_or("STD");
    let body = &lines[1..];
    match (kind, spacing) {
        ("ESD" | "STD", "CONST") => {
            let [first, step, ..] = values[..] else {
                return Err(issue("no first angle and step".into()));
            };
            let unit = if by_time { 1.0 } else { 100.0 };
            let two_theta = angles(first / unit, step / unit, count);
            if step <= 0.0 {
                return Err(issue("no step".into()));
            }
            if !by_time && two_theta[count - 1] > 180.0 {
                let reason = "goes beyond 180°, and the pattern is not one by time of flight";
                return Err(issue(reason.into()));
            }
            let (intensity, sigma) = if kind == "ESD" {
                let read = points(body, [(8, 0), (8, 0)], 5, count, number)?;
                read.into_iter().map(|[y, sigma]| (y, sigma)).unzip()
            } else {
                let read = points(body, [(2, 0), (6, 0)], 10, count, number)?;
                let counted = |[n, y]: [f64; 2]| {
                    let y = if y <= 0.0 { 1.0 } else { y };
                    (y, (y / n.max(1.0)).sqrt())
                };
                read.into_iter().map(counted).unzip()
            };
            Ok(Data {
                two_theta,
                intensity,
                sigma: Some(sigma),
                remarks,
                ..Data::default()
            })
        }
        ("ALT", "CONST" | "RALF") => {
            let read = points(body, [(8, 0), (7, 4), (5, 2)], 4, count, number)?;
            let data = Data {
                two_theta: read.iter().map(|p| p[0] / 32.0).collect(),
                intensity: read.iter().map(|p| p[1]).collect(),
                sigma: Some(read.iter().map(|p| p[2]).collect()),
                remarks,
                ..Data::default()
            };
            if data.two_theta.windows(2).any(|pair| pair[1] <= pair[0]) {
                return Err(issue("its times do not increase".into()));
            }
            if spacing == "RALF" {
                per_width(data, 1000.0, number)
            } else {
                Ok(data)
            }
        }
        _ => {
            let reason = format!("fields {kind} with the spacing {spacing:?} are not supported");
            Err(issue(reason))
        }
    }
}

/// Counts of channels, times `factor`, divided by the widths. The last point, whose channel has no
/// end, is left out.
fn per_width(mut data: Data, factor: f64, header: usize) -> Result<Data, Issue> {
    let widths: Vec<f64> = (data.two_theta.windows(2))
        .map(|pair| pair[1] - pair[0])
        .collect();
    if let Some(at) = widths.iter().position(|width| *width <= 0.0) {
        let reason = format!("{} comes twice", data.two_theta[at]);
        return Err(Issue::new(header, "time", reason));
    }
    data.two_theta.truncate(widths.len());
    for values in std::iter::once(&mut data.intensity).chain(&mut data.sigma) {
        values.truncate(widths.len());
        for (value, width) in values.iter_mut().zip(&widths) {
            *value *= factor / width;
        }
    }
    Ok(data)
}

/// `Ins` = 14: a title, comments, and after a line `BANK` time, intensity and σ. With `RALF` in
/// that line both are counts of a channel and are divided by its width, so the last point, whose
/// channel has no end, is left out.
fn bank(lines: &[Numbered], index: usize) -> Result<Data, Issue> {
    let (own, remarks) = bank_of(lines, index, |(number, text)| {
        *number > 1 && text.trim_start().to_uppercase().starts_with("BANK")
    })?;
    let header = own[0].0 - 1;
    let mut factor = 1000.0;
    for (number, text) in &lines[1..header] {
        let mut words = text.split_whitespace();
        if words.any(|word| word.trim_start_matches('#').eq_ignore_ascii_case("fac_y")) {
            let given = words.next().and_then(|word| word.parse().ok());
            factor = given
                .filter(|f: &f64| f.is_finite() && *f > 0.0)
                .ok_or_else(|| Issue::new(*number, "fac_y", "no positive number follows it"))?;
        }
    }
    let data = Data {
        remarks,
        ..columns(&own[1..], [1.0, factor])?
    };
    if own[0].1.to_uppercase().contains("RALF") {
        per_width(data, 1.0, own[0].0)
    } else {
        Ok(data)
    }
}

fn columns(body: &[Numbered], factors: [f64; 2]) -> Result<Data, Issue> {
    let mut data = Data::default();
    let mut sigma = Vec::new();
    for (number, text) in body {
        if text.trim().is_empty() || text.starts_with(['!', '#']) {
            continue;
        }
        let row = numbers(text);
        let [x, y, ..] = row[..] else {
            return Err(Issue::new(
                *number,
                "point",
                format!("{text:?} is not 2θ and intensity"),
            ));
        };
        let x = x * factors[0];
        if let Some(before) = data.two_theta.last().filter(|&&before| x < before) {
            let reason = format!("{x} does not come after {before}");
            return Err(Issue::new(*number, "2θ", reason));
        }
        if sigma.len()
            != if row.len() > 2 {
                data.two_theta.len()
            } else {
                0
            }
        {
            let reason = "only some of the points have an uncertainty";
            return Err(Issue::new(*number, "σ", reason));
        }
        data.two_theta.push(x);
        data.intensity.push(y * factors[1]);
        sigma.extend(row.get(2).map(|s| s * factors[1]));
    }
    data.sigma = (!sigma.is_empty()).then_some(sigma);
    Ok(data)
}
