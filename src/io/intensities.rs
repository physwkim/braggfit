//! Lists of integrated intensities with their standard uncertainties.

use std::fmt::Write as _;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::io::{PatternError, Ratio, Ratios};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IntensityFormat {
    /// FullProf manual, "Reflection file" CODFILn.hkl, whose third line says what the values are,
    /// or with `dim` on its second line the list of several phases of `Int = 2`.
    Fullprof,
    /// Lines of h, k, l, F, σ in the format (3I4,2F8.2), up to 0 0 0.
    Hklf3,
    /// The same with F².
    Hklf4,
    /// F² with the number of the twin domain in a further I4; a negative one adds the reflection
    /// to the lines after it, up to the next positive one.
    Hklf5,
    /// FullProf's file of a crystal in a white beam (Laue or time of flight): h, k, l, F², σ, the
    /// number of the scale, which becomes the domain, wavelength, 2θ, absorption and mean path.
    White,
    /// h, k, l, F², σ and, if there are several, the number of the domain from 1, or those of the
    /// phase and the domain, separated by blanks or commas; `#` starts a comment. A negative domain
    /// adds the reflection to the lines after it, up to the next positive one. Before them there may
    /// be `wavelength 0.8` and, for satellites, one `wave 0.5 0 0` or more: then the number of the
    /// wave follows l on every line, 0 for a main reflection.
    Columns,
}

/// One reflection in an observation.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Indexed {
    pub hkl: [i32; 3],
    /// Place in [`Intensities::waves`] of the propagation vector that `hkl` is taken with.
    pub wave: Option<usize>,
    /// From 0; `None` where the file does not name phases.
    pub phase: Option<usize>,
    /// From 0.
    pub domain: usize,
    /// As the file gives it.
    pub multiplicity: Option<u32>,
    /// The two numbers after σ and the code in a file of FullProf, which are the real and the
    /// imaginary part of a partial structure factor if the job says so; after the path in
    /// [`IntensityFormat::White`].
    pub partial: Option<[f64; 2]>,
    /// Of [`IntensityFormat::White`].
    pub beam: Option<Beam>,
}

/// What a file tells of the beam that one reflection was measured with.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Beam {
    /// Å
    pub wavelength: f64,
    pub absorption: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Observation {
    pub reflections: Vec<Indexed>,
    /// Of F², or of the sums of powder lines, on the scale of the file.
    pub value: f64,
    /// 0 where the file does not say.
    pub sigma: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Intensities {
    /// Where every reflection has its own, that of the first.
    pub wavelength: Option<f64>,
    /// Sums of powder lines, multiplicity and Lorentz factor included, or F² of a crystal; `None`
    /// where the format does not say.
    pub powder: Option<bool>,
    /// Of a powder in a capillary: μR, which the sums still have in them.
    pub mu_r: Option<f64>,
    /// Of the beam that the sums of powder lines are of: K in K + (1 - K) cos² 2θ.
    pub polarization: Option<f64>,
    pub waves: Vec<[f64; 3]>,
    pub observations: Vec<Observation>,
    /// The list where the values are flipping ratios.
    pub ratios: Option<Ratios>,
}

pub(crate) fn fail(line: usize, reason: &'static str) -> PatternError {
    PatternError::Line { line, reason }
}

impl Intensities {
    pub fn read(path: &Path, format: IntensityFormat) -> Result<Self, PatternError> {
        let text = crate::io::text(path).map_err(|source| PatternError::Read {
            path: path.display().to_string(),
            source,
        })?;
        Self::parse(&text, format)
    }

    pub fn parse(text: &str, format: IntensityFormat) -> Result<Self, PatternError> {
        let found = match format {
            IntensityFormat::Fullprof => fullprof(text)?,
            IntensityFormat::White => white(text)?,
            IntensityFormat::Columns => columns(text)?,
            IntensityFormat::Hklf3 | IntensityFormat::Hklf4 | IntensityFormat::Hklf5 => {
                shelx(text, format)?
            }
        };
        if found.observations.len() < 2 {
            return Err(PatternError::TooShort);
        }
        Ok(found)
    }

    /// As [`IntensityFormat::Columns`], after `title` as a comment.
    pub fn to_columns(&self, title: &str) -> Result<String, PatternError> {
        let mut all = self.observations.iter().flat_map(|own| &own.reflections);
        let has_phases = all.clone().any(|own| own.phase.is_some());
        if self.powder == Some(true)
            || has_phases && !self.waves.is_empty()
            || all.any(|own| own.partial.is_some())
        {
            let reason = "a list in columns is of a crystal, without partial structure factors, and \
                          has either phases or waves";
            return Err(PatternError::Content(reason.into()));
        }
        let mut text: String = (title.lines()).map(|line| format!("# {line}\n")).collect();
        if let Some(own) = self.wavelength {
            let _ = writeln!(text, "wavelength {own}");
        }
        for [x, y, z] in &self.waves {
            let _ = writeln!(text, "wave {x} {y} {z}");
        }
        let sigma = self.observations.iter().map(|own| own.sigma);
        let least = (sigma.filter(|own| *own > 0.0)).fold(f64::INFINITY, f64::min);
        let values = self.observations.iter().map(|own| own.value.abs());
        // Without any σ seven digits of the largest value.
        let least = match least.is_finite() {
            true => least,
            false => 1.0e-4 * values.fold(0.0, f64::max),
        };
        let digits = (2.0 - least.log10().floor()).clamp(0.0, 12.0) as usize;
        let has_domains = (self.observations.iter())
            .flat_map(|own| &own.reflections)
            .any(|own| own.domain > 0);
        for own in &self.observations {
            for (left, one) in (0..own.reflections.len()).rev().zip(&own.reflections) {
                for index in one.hkl {
                    let _ = write!(text, "{index:5}");
                }
                if !self.waves.is_empty() {
                    let _ = write!(text, "{:4}", one.wave.map_or(0, |n| n + 1));
                }
                let _ = write!(text, " {:12.digits$} {:10.digits$}", own.value, own.sigma);
                if has_phases {
                    let _ = write!(text, "{:4}", one.phase.unwrap_or(0) + 1);
                }
                let domain = one.domain as i64 + 1;
                if has_phases || has_domains || left > 0 {
                    let _ = write!(text, "{:4}", if left > 0 { -domain } else { domain });
                }
                text.push('\n');
            }
        }
        Ok(text)
    }
}

/// Reflections that wait for the value of their sum.
#[derive(Default)]
struct Sums {
    done: Vec<Observation>,
    open: Vec<Indexed>,
    last: usize,
    /// The file has a σ for each, so that one of 0 is a small one, rounded.
    all_have_sigma: bool,
}

impl Sums {
    fn waits(&mut self, line: usize, reflection: Indexed) {
        self.last = line;
        self.open.push(reflection);
    }

    fn ends(
        &mut self,
        line: usize,
        reflection: Indexed,
        [value, sigma]: [f64; 2],
    ) -> Result<(), PatternError> {
        // Below 0 without a σ it is the sign of a sum, in a list that has none.
        let has_sigma = sigma > 0.0 || sigma == 0.0 && (value >= 0.0 || self.all_have_sigma);
        if !(value.is_finite() && has_sigma && sigma.is_finite()) {
            let needs = "needs an intensity and a σ from zero on, above it for a negative one";
            return Err(fail(line, needs));
        }
        self.open.push(reflection);
        self.done.push(Observation {
            reflections: std::mem::take(&mut self.open),
            value,
            sigma,
        });
        Ok(())
    }

    fn finish(self) -> Result<Vec<Observation>, PatternError> {
        if self.open.is_empty() {
            Ok(self.done)
        } else {
            Err(fail(self.last, "adds to an intensity that does not follow"))
        }
    }
}

/// F² and its σ. The variance of the square of a normal F is 4F²σ² + 2σ⁴, which stays above zero
/// for a reflection that was not seen. The sign is that of a background larger than the peak.
pub(crate) fn squared([value, sigma]: [f64; 2]) -> [f64; 2] {
    let variance = 4.0 * (value * sigma).powi(2) + 2.0 * sigma.powi(4);
    [value * value.abs(), variance.sqrt()]
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Kind {
    Whole,
    /// Digits after a point that is not written.
    Real(i32),
    Skip,
}

/// The fields of a Fortran format such as `(3i4,2f10.2,i4,3f8.4)`.
pub(crate) fn fields(format: &str) -> Option<Vec<(Kind, usize)>> {
    let inner = format.trim().strip_prefix('(')?;
    let inner = &inner[..inner.rfind(')')?];
    let mut fields = Vec::new();
    for item in inner.split(',') {
        let item = item.trim().to_ascii_lowercase();
        let letter = item.find(|c: char| c.is_ascii_alphabetic())?;
        let count: usize = match item[..letter].trim() {
            "" => 1,
            count => count.parse().ok()?,
        };
        let rest = item[letter + 1..].trim();
        let (width, digits) = rest.split_once('.').unwrap_or((rest, "0"));
        let field = match &item[letter..=letter] {
            "x" => (Kind::Skip, if rest.is_empty() { 1 } else { return None }),
            "i" => (Kind::Whole, rest.parse().ok()?),
            "f" | "e" | "g" => (Kind::Real(digits.parse().ok()?), width.parse().ok()?),
            // Text, which is a remark behind the numbers.
            "a" => (Kind::Skip, rest.parse().unwrap_or(1)),
            _ => return None,
        };
        if count > 100 || field.1 > 100 {
            return None;
        }
        fields.extend(std::iter::repeat_n(field, count));
    }
    Some(fields)
}

/// What the fields hold, `None` for those that are blank or beyond the end of the line.
pub(crate) fn split(line: &str, fields: &[(Kind, usize)]) -> Option<Vec<Option<f64>>> {
    let mut from = 0;
    let mut found = Vec::new();
    for &(kind, width) in fields {
        let part = line.get(from.min(line.len())..(from + width).min(line.len()))?;
        from += width;
        let part = part.trim();
        let digits = match kind {
            Kind::Skip => continue,
            Kind::Whole => 0,
            Kind::Real(digits) => digits,
        };
        found.push(if part.is_empty() {
            None
        } else {
            let part = part.replace(['d', 'D'], "e");
            let value: f64 = part.parse().ok()?;
            let written = part.contains(['.', 'e', 'E']);
            Some(if written {
                value
            } else {
                value / 10f64.powi(digits)
            })
        });
    }
    Some(found)
}

pub(crate) fn whole(value: f64) -> Option<i32> {
    (value.fract() == 0.0 && value.abs() < 1.0e6).then_some(value as i32)
}

fn shelx(text: &str, format: IntensityFormat) -> Result<Intensities, PatternError> {
    let own = fields("(3i4,2f8.2,i4)").expect("a format");
    let mut sums = Sums {
        all_have_sigma: true,
        ..Sums::default()
    };
    for (line, raw) in (1..).zip(text.lines()) {
        if raw.trim().is_empty() {
            continue;
        }
        let read = || {
            let found = split(raw, &own)?;
            let index = |i: usize| found[i].and_then(whole);
            let values = [found[3].unwrap_or(0.0), found[4].unwrap_or(0.0)];
            Some(([index(0)?, index(1)?, index(2)?], values, found[5]))
        };
        let (hkl, values, number) =
            read().ok_or_else(|| fail(line, "does not follow the format (3I4,2F8.2,I4)"))?;
        if hkl == [0; 3] {
            break;
        }
        let mut reflection = Indexed {
            hkl,
            ..Indexed::default()
        };
        if format != IntensityFormat::Hklf5 {
            let values = match format {
                IntensityFormat::Hklf3 => squared(values),
                _ => values,
            };
            sums.ends(line, reflection, values)?;
            continue;
        }
        let number = number.and_then(whole).filter(|n| *n != 0);
        let number = number.ok_or_else(|| fail(line, "has no number of a domain"))?;
        reflection.domain = number.unsigned_abs() as usize - 1;
        if number < 0 {
            sums.waits(line, reflection);
        } else {
            sums.ends(line, reflection, values)?;
        }
    }
    Ok(Intensities {
        observations: sums.finish()?,
        ..Intensities::default()
    })
}

/// A line of [`IntensityFormat::Columns`] with its indices as they are written.
pub(crate) struct Row {
    pub line: usize,
    pub hkl: [f64; 3],
    pub wave: Option<usize>,
    pub phase: Option<usize>,
    pub domain: usize,
    /// To the lines after it.
    pub adds: bool,
    pub values: [f64; 2],
}

#[derive(Default)]
pub(crate) struct Rows {
    pub wavelength: Option<f64>,
    pub waves: Vec<[f64; 3]>,
    pub rows: Vec<Row>,
}

pub(crate) fn rows(text: &str) -> Result<Rows, PatternError> {
    let mut found = Rows::default();
    let mut names_phases = None;
    for (line, raw) in (1..).zip(text.lines()) {
        let raw = raw.split('#').next().unwrap_or_default();
        let head = ["wavelength", "wave"].map(|word| item(raw, word));
        if let Some(given) = head[0].or(head[1]) {
            if !found.rows.is_empty() {
                return Err(fail(line, "belongs before the reflections"));
            }
            match (head[0].is_some(), &numbers(given)[..]) {
                (true, &[own]) if own > 0.0 && own.is_finite() => found.wavelength = Some(own),
                (false, &[x, y, z]) if [x, y, z].iter().all(|v| v.is_finite()) => {
                    found.waves.push([x, y, z]);
                }
                _ => return Err(fail(line, "is no wavelength, or no wave of three numbers")),
            }
            continue;
        }
        let fields = raw.split(|c: char| c == ',' || c.is_whitespace());
        let fields: Option<Vec<f64>> = (fields.filter(|field| !field.is_empty()))
            .map(|field| field.parse().ok())
            .collect();
        let mut fields = fields.ok_or_else(|| fail(line, "not a number"))?;
        if fields.is_empty() {
            continue;
        }
        let mut wave = None;
        if !found.waves.is_empty() {
            let number = (fields.len() > 5)
                .then(|| whole(fields.remove(3)))
                .flatten();
            let number = number.and_then(|n| usize::try_from(n).ok());
            let number = number.filter(|n| *n <= found.waves.len());
            let number = number
                .ok_or_else(|| fail(line, "needs the number of a wave above, or 0, after h k l"))?;
            wave = number.checked_sub(1);
        }
        let (values, phase, domain) = match fields[..] {
            [h, k, l, value, sigma] => ([h, k, l, value, sigma], None, 1.0),
            [h, k, l, value, sigma, domain] => ([h, k, l, value, sigma], None, domain),
            [h, k, l, value, sigma, phase, domain] if found.waves.is_empty() => {
                ([h, k, l, value, sigma], Some(phase), domain)
            }
            _ => {
                return Err(fail(
                    line,
                    "expected h k l F² σ and perhaps a domain, or a phase and a domain",
                ));
            }
        };
        let is_first = *names_phases.get_or_insert(phase.is_some()) == phase.is_some();
        if !is_first {
            return Err(fail(
                line,
                "names a phase, or none, unlike the lines before",
            ));
        }
        let [h, k, l, value, sigma] = values;
        let read = || {
            let place = |n: f64| Some(whole(n).filter(|n| *n > 0)? as usize - 1);
            let phase = match phase {
                Some(phase) => Some(place(phase)?),
                None => None,
            };
            let is_one = wave.is_some() || [h, k, l] != [0.0; 3];
            is_one.then_some((phase, place(domain.abs())?))
        };
        let (phase, place) = read()
            .ok_or_else(|| fail(line, "has no reflection, or a phase or a domain below 1"))?;
        found.rows.push(Row {
            line,
            hkl: [h, k, l],
            wave,
            phase,
            domain: place,
            adds: domain < 0.0,
            values: [value, sigma],
        });
    }
    Ok(found)
}

fn columns(text: &str) -> Result<Intensities, PatternError> {
    let found = rows(text)?;
    let mut sums = Sums::default();
    for own in found.rows {
        let line = own.line;
        let [h, k, l] = own.hkl.map(whole);
        let (Some(h), Some(k), Some(l)) = (h, k, l) else {
            return Err(fail(line, "has indices that are not whole numbers"));
        };
        let reflection = Indexed {
            hkl: [h, k, l],
            wave: own.wave,
            phase: own.phase,
            domain: own.domain,
            ..Indexed::default()
        };
        if own.adds {
            sums.waits(line, reflection);
        } else {
            sums.ends(line, reflection, own.values)?;
        }
    }
    Ok(Intensities {
        wavelength: found.wavelength,
        waves: found.waves,
        observations: sums.finish()?,
        ..Intensities::default()
    })
}

pub(crate) fn numbers(line: &str) -> Vec<f64> {
    let words = line.split_whitespace();
    words.map_while(|word| word.parse().ok()).collect()
}

/// From Cthm and Rpolarz: of 1 - K + K·Cthm·cos² 2θ, on a scale of its own, what does not depend on
/// 2θ. K is the part in the plane of diffraction before the monochromator; 0 is a tube, with half.
fn monochromatic(values: &[f64]) -> Option<f64> {
    let [cthm, k] = *values else { return None };
    let is_part = |v: f64| (0.0..=1.0).contains(&v);
    let k = if k == 0.0 { 0.5 } else { k };
    let polarization = (1.0 - k) / (1.0 - k + k * cthm);
    (is_part(cthm) && is_part(k) && is_part(polarization)).then_some(polarization)
}

/// FullProf, notes of 16 February 2004: title, comments, a format, how many propagation vectors, these
/// and the reflections.
fn white(text: &str) -> Result<Intensities, PatternError> {
    let is_note = |raw: &str| raw.trim().is_empty() || raw.trim_start().starts_with(['!', '#']);
    let mut lines = (1..).zip(text.lines()).skip(1).peekable();
    while lines.next_if(|(_, raw)| is_note(raw)).is_some() {}
    let end = text.lines().count();
    let (line, format) = lines
        .next()
        .ok_or_else(|| fail(end, "needs a format on a line after it"))?;
    let own = fields(format);
    let own = own.ok_or_else(|| fail(line, "is not a Fortran format of i, f and x"))?;
    let kinds = own.iter().map(|field| field.0);
    let kinds: Vec<Kind> = kinds.filter(|kind| *kind != Kind::Skip).collect();
    let reals = kinds
        .iter()
        .take_while(|kind| **kind == Kind::Whole)
        .count();
    let is_real = |i: usize| matches!(kinds.get(i), Some(Kind::Real(_)));
    let is_known = matches!(reals, 3 | 4)
        && [0, 1, 3].iter().all(|i| is_real(reals + i))
        && kinds.get(reals + 2) == Some(&Kind::Whole);
    if !is_known {
        return Err(fail(
            line,
            "is not a format of h, k, l, F², σ, a whole number and the wavelength",
        ));
    }
    let single = |raw: &str| matches!(numbers(raw)[..], [_] if raw.split_whitespace().count() == 1);
    let mut waves = Vec::new();
    if let Some((line, count)) = lines.next_if(|(_, raw)| single(raw)) {
        let count: usize = (count.trim().parse())
            .map_err(|_| fail(line, "is not the number of propagation vectors"))?;
        for n in 1..=count {
            let (line, raw) = lines
                .next()
                .ok_or_else(|| fail(end, "ends before the propagation vectors"))?;
            waves.push(match numbers(raw)[..] {
                [x, y, z] => [x, y, z],
                [number, x, y, z] if number == n as f64 => [x, y, z],
                _ => return Err(fail(line, "is not a propagation vector")),
            });
        }
    }
    if (reals == 4) == waves.is_empty() {
        return Err(fail(
            line,
            "needs a fourth whole number, that of the propagation vector, if and only if the \
             vectors are listed",
        ));
    }
    let mut sums = Sums::default();
    let mut wavelength = None;
    for (line, raw) in lines {
        if is_note(raw) {
            continue;
        }
        let read = || {
            let found = split(raw, &own)?;
            let index = |i: usize| found[i].and_then(whole);
            let place = |i: usize| usize::try_from(index(i)?).ok()?.checked_sub(1);
            let of = |i: usize| found.get(reals + i).copied().flatten();
            let positive = |value: &f64| *value > 0.0 && value.is_finite();
            let reflection = Indexed {
                hkl: [index(0)?, index(1)?, index(2)?],
                wave: match waves.len() {
                    0 => None,
                    count => Some(place(3).filter(|n| *n < count)?),
                },
                domain: place(reals + 2)?,
                beam: Some(Beam {
                    wavelength: of(3).filter(positive)?,
                    absorption: of(5).filter(positive),
                }),
                partial: of(7).zip(of(8)).map(<[f64; 2]>::from),
                ..Indexed::default()
            };
            Some((reflection, [of(0)?, of(1).unwrap_or(0.0)]))
        };
        let (reflection, values) = read().ok_or_else(|| {
            fail(
                line,
                "does not follow the format, or has no wavelength, or a scale or vector that is \
                 none",
            )
        })?;
        if reflection.hkl == [0; 3] && reflection.wave.is_none() {
            return Err(fail(line, "is no reflection"));
        }
        wavelength = wavelength.or(reflection.beam.map(|beam| beam.wavelength));
        sums.ends(line, reflection, values)?;
    }
    Ok(Intensities {
        wavelength,
        powder: Some(false),
        waves,
        observations: sums.finish()?,
        ..Intensities::default()
    })
}

/// The word that starts a line of the head of a list of several phases, and what follows it.
fn item<'a>(line: &'a str, word: &str) -> Option<&'a str> {
    let line = line.trim_start();
    let (first, rest) = line.split_at_checked(word.len())?;
    let ends = rest.is_empty() || rest.starts_with(char::is_whitespace);
    (first.eq_ignore_ascii_case(word) && ends).then(|| rest.trim())
}

/// F² of reflections of several phases and their domains (FullProf, notes of August 2022): a
/// negative one adds the reflection to the next that is not.
fn mixed(text: &str) -> Result<Intensities, PatternError> {
    let mut lines = (1..).zip(text.lines()).skip(1);
    let mut next = |reason| {
        lines
            .next()
            .ok_or_else(|| fail(text.lines().count(), reason))
    };
    let (line, dimension) = next("needs the dimension on the line after it")?;
    if item(dimension, "dim") != Some("3") {
        return Err(fail(line, "asks for other indices than h, k, l"));
    }
    let (line, format) = next("needs a format on the line after it")?;
    let own = fields(format);
    let own = own.ok_or_else(|| fail(line, "is not a Fortran format of i, f and x"))?;
    let kinds = own.iter().map(|field| field.0);
    let kinds: Vec<Kind> = kinds.filter(|kind| *kind != Kind::Skip).collect();
    use Kind::{Real, Whole};
    if !matches!(
        kinds[..],
        [Whole, Whole, Whole, Real(_), Real(_), Whole, Whole]
    ) {
        return Err(fail(
            line,
            "is not a format of h, k, l, intensity, σ, phase and domain",
        ));
    }
    let (line, wavelength) = next("needs the wavelength on the line after it")?;
    let wavelength = item(wavelength, "lambda").and_then(|given| given.parse::<f64>().ok());
    let wavelength = wavelength.filter(|v| *v > 0.0 && v.is_finite());
    let wavelength = wavelength.ok_or_else(|| fail(line, "has no wavelength after lambda"))?;

    let mut sums = Sums::default();
    for (line, raw) in lines {
        if raw.trim().is_empty() {
            continue;
        }
        let read = || {
            let found = split(raw, &own)?;
            let index = |i: usize| found[i].and_then(whole);
            let place = |i: usize| usize::try_from(index(i)?).ok()?.checked_sub(1);
            let reflection = Indexed {
                hkl: [index(0)?, index(1)?, index(2)?],
                phase: Some(place(5)?),
                domain: place(6)?,
                ..Indexed::default()
            };
            Some((reflection, [found[3]?, found[4].unwrap_or(0.0)]))
        };
        let (reflection, values) = read().ok_or_else(|| {
            fail(
                line,
                "does not follow the format, or has a phase or a domain below 1",
            )
        })?;
        if reflection.hkl == [0; 3] {
            return Err(fail(line, "is no reflection"));
        }
        if values[0] < 0.0 {
            sums.waits(line, reflection);
        } else {
            sums.ends(line, reflection, values)?;
        }
    }
    Ok(Intensities {
        wavelength: Some(wavelength),
        powder: Some(false),
        observations: sums.finish()?,
        ..Intensities::default()
    })
}

fn fullprof(text: &str) -> Result<Intensities, PatternError> {
    if text
        .lines()
        .nth(1)
        .is_some_and(|line| item(line, "dim").is_some())
    {
        return mixed(text);
    }
    if let Some(ratios) = Ratios::parse(text)? {
        let one = |own: &Ratio| Observation {
            reflections: vec![Indexed {
                hkl: own.hkl,
                partial: own.nuclear,
                ..Indexed::default()
            }],
            value: own.ratio,
            sigma: own.sigma,
        };
        return Ok(Intensities {
            wavelength: Some(ratios.wavelength),
            powder: Some(false),
            observations: ratios.reflections.iter().map(one).collect(),
            ratios: Some(ratios),
            ..Intensities::default()
        });
    }
    let mut lines = (1..).zip(text.lines()).skip(1);
    let mut next = |reason| {
        lines
            .next()
            .ok_or_else(|| fail(text.lines().count(), reason))
    };
    let (line, format) = next("needs a format on the line after it")?;
    let own = fields(format);
    let own = own.ok_or_else(|| fail(line, "is not a Fortran format of i, f and x"))?;
    let kinds: Vec<Kind> = own
        .iter()
        .map(|f| f.0)
        .filter(|k| *k != Kind::Skip)
        .collect();
    let real = kinds.iter().position(|kind| matches!(kind, Kind::Real(_)));
    let real = real.filter(|at| matches!(at, 3 | 4));
    let real = real.filter(|at| matches!(kinds.get(at + 1), Some(Kind::Real(_))));
    let real = real.ok_or_else(|| fail(line, "is not a format of h, k, l, value and σ"))?;
    let after = kinds[real + 2..].iter();
    if after.take_while(|kind| **kind == Kind::Whole).count() > 1 {
        return Err(fail(
            line,
            "has more than one code after σ, which is not read",
        ));
    }
    let coded = kinds.get(real + 2) == Some(&Kind::Whole);
    let partial = real + 2 + usize::from(coded);

    let (line, head) = next("needs the wavelength and what the values are on the line after it")?;
    let head = numbers(head);
    let &[wavelength, amplitude, sort] = head
        .first_chunk()
        .ok_or_else(|| fail(line, "is not a wavelength and two whole numbers"))?;
    if !(wavelength > 0.0 && wavelength.is_finite()) {
        return Err(fail(line, "has no wavelength"));
    }
    let powder = sort == 2.0;
    let amplitude = match (amplitude, sort) {
        (_, 2.0) | (0.0, 0.0 | 1.0) => false,
        (1.0, 0.0 | 1.0) => true,
        _ => {
            return Err(fail(
                line,
                "asks for other data than F², F, sums of powder lines or flipping ratios",
            ));
        }
    };
    let mu_r = head.get(3).copied().filter(|mu_r| powder && *mu_r != 0.0);
    if mu_r.is_some_and(|mu_r| !(mu_r > 0.0 && mu_r.is_finite())) {
        return Err(fail(line, "has a μR below zero"));
    }

    let mut lines = lines.peekable();
    let monochromator = lines.next_if(|(_, raw)| powder && raw.split_whitespace().count() == 2);
    let polarization = match monochromator {
        Some((line, raw)) => {
            let own = monochromatic(&numbers(raw));
            Some(own.ok_or_else(|| fail(line, "is no Cthm and Rpolarz from 0 to 1"))?)
        }
        None => None,
    };
    let mut waves: Vec<[f64; 3]> = Vec::new();
    let count = lines.next_if(|(_, raw)| {
        let words: Vec<&str> = raw.split_whitespace().collect();
        matches!(words[..], [one] if one.parse::<usize>().is_ok())
    });
    if let Some((_, count)) = count {
        for n in 1..=count.trim().parse().unwrap_or(0) {
            let (line, raw) = lines
                .next()
                .ok_or_else(|| fail(text.lines().count(), "ends before the propagation vectors"))?;
            match numbers(raw)[..] {
                [number, x, y, z, ..] if number == f64::from(n) => waves.push([x, y, z]),
                _ => {
                    return Err(fail(
                        line,
                        "is not the number and vector of a propagation vector",
                    ));
                }
            }
        }
    }
    if (real == 4) != !waves.is_empty() {
        return Err(fail(
            2,
            "needs a fourth whole number, that of the propagation vector, if and only if the \
             vectors are listed",
        ));
    }

    let mut sums = Sums::default();
    for (line, raw) in lines {
        if raw.trim().is_empty() {
            continue;
        }
        let read = || {
            let found = split(raw, &own)?;
            let index = |i: usize| found[i].and_then(whole);
            let hkl = [index(0)?, index(1)?, index(2)?];
            let wave = if real == 4 { Some(index(3)?) } else { None };
            let code = if coded { found[real + 2] } else { None };
            let code = whole(code.unwrap_or(0.0)).filter(|code| *code >= 0)?;
            Some((
                hkl,
                wave,
                [found[real]?, found[real + 1].unwrap_or(0.0)],
                code,
                match found.get(partial..partial + 2) {
                    Some(&[Some(a), Some(b)]) => Some([a, b]),
                    _ => None,
                },
            ))
        };
        let (hkl, wave, values, code, partial) =
            read().ok_or_else(|| fail(line, "does not follow the format"))?;
        let wave = match wave {
            None if hkl == [0; 3] => return Err(fail(line, "is no reflection")),
            None => None,
            Some(n) if (1..=waves.len() as i32).contains(&n) => Some(n as usize - 1),
            Some(_) => return Err(fail(line, "has the number of a vector that is not listed")),
        };
        let mut reflection = Indexed {
            hkl,
            wave,
            partial,
            ..Indexed::default()
        };
        if !powder {
            reflection.domain = usize::try_from(code - 1).unwrap_or(0);
        } else if wave.is_some() {
            reflection.multiplicity = u32::try_from(code).ok().filter(|m| *m > 0);
        }
        if sort != 0.0 && values[0] < 0.0 {
            sums.waits(line, reflection);
        } else {
            let values = if amplitude { squared(values) } else { values };
            sums.ends(line, reflection, values)?;
        }
    }
    Ok(Intensities {
        wavelength: Some(wavelength),
        powder: Some(powder),
        mu_r,
        polarization,
        waves,
        observations: sums.finish()?,
        ratios: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn refused(text: &str, format: IntensityFormat) -> String {
        Intensities::parse(text, format).unwrap_err().to_string()
    }

    fn single(hkl: [i32; 3], domain: usize) -> Indexed {
        Indexed {
            hkl,
            domain,
            ..Indexed::default()
        }
    }

    #[test]
    fn a_list_of_fullprof_is_read_by_its_columns() {
        let text = [
            "title",
            "(3i4,2f8.2,i4,3f8.4)",
            " 1.5400 0 0",
            "   1   0 -12   12.50    1.25   1",
            "   2   0   0    1250     100",
        ]
        .join("\n");
        let list = Intensities::parse(&text, IntensityFormat::Fullprof).unwrap();
        assert_eq!(list.wavelength, Some(1.54));
        assert_eq!(list.powder, Some(false));
        let values: Vec<_> = list
            .observations
            .iter()
            .map(|o| (o.value, o.sigma))
            .collect();
        assert_eq!(values, [(12.5, 1.25), (12.5, 1.0)]);
        assert_eq!(list.observations[0].reflections, [single([1, 0, -12], 0)]);
    }

    #[test]
    fn a_list_of_a_white_beam_has_a_wavelength_for_each() {
        let rows = [
            "title",
            "! of a bank",
            "# and another",
            "(3i4,2f9.2,i3,4f9.4)",
            "0",
            "   1   0   2   120.50     2.50  1   1.2000  40.0000   0.9000   0.1500",
            "   0   0  -4    -1.25     1.00 11   0.8000  35.0000",
        ];
        let list = Intensities::parse(&rows.join("\n"), IntensityFormat::White).unwrap();
        assert_eq!((list.wavelength, list.powder), (Some(1.2), Some(false)));
        let [first, second] = &list.observations[..] else {
            panic!("two");
        };
        let beam = |wavelength, absorption| {
            Some(Beam {
                wavelength,
                absorption,
            })
        };
        assert_eq!(first.reflections[0].beam, beam(1.2, Some(0.9)));
        assert_eq!(second.reflections[0].beam, beam(0.8, None));
        assert_eq!((second.value, second.reflections[0].domain), (-1.25, 10));

        let refused = |row: usize, text: &str| {
            let mut rows = rows;
            rows[row] = text;
            refused(&rows.join("\n"), IntensityFormat::White)
        };
        assert!(refused(3, "(3i4,2f9.2,4f9.4)").contains("whole number and the wavelength"));
        assert!(refused(4, "1").contains("propagation vector"));
        let none = "   0   0  -4    -1.25     1.00  0   0.8000";
        assert!(refused(6, none).contains("a scale or vector"));
    }

    #[test]
    fn a_white_beam_has_partial_structure_factors_after_the_path() {
        let row = "   1   0   2   120.50     2.50  1   1.2000  40.0000   0.9000   0.1500";
        let of = |more: &str| {
            let text = format!("t\n(3i4,2f9.2,i3,6f9.4)\n0\n{row}{more}\n{row}\n");
            let list = Intensities::parse(&text, IntensityFormat::White).unwrap();
            list.observations[0].reflections[0].partial
        };
        assert_eq!(of("   0.5000  -0.2500"), Some([0.5, -0.25]));
        assert_eq!([of("   0.5000"), of("")], [None; 2]);
    }

    #[test]
    fn a_white_beam_with_propagation_vectors() {
        let row = "   0   0   0   2   120.50     2.50  1   1.2000";
        for vectors in ["0.5 0 0\n0 0 0.333", "1 0.5 0 0\n2 0 0 0.333"] {
            let text = format!("t\n(4i4,2f9.2,i3,4f9.4)\n2\n{vectors}\n{row}\n{row}\n");
            let list = Intensities::parse(&text, IntensityFormat::White).unwrap();
            assert_eq!(list.waves, [[0.5, 0.0, 0.0], [0.0, 0.0, 0.333]]);
            assert_eq!(list.observations[0].reflections[0].wave, Some(1));
        }
    }

    #[test]
    fn amplitudes_become_their_squares() {
        let text = "title\n(3i4,2f8.2)\n 1.54 1 0\n   1   0   0    3.00    0.10\n   2   0   0    0.00    0.50\n";
        let list = Intensities::parse(text, IntensityFormat::Fullprof).unwrap();
        let [first, second] = &list.observations[..] else {
            panic!("two");
        };
        assert_eq!(first.value, 9.0);
        assert!((first.sigma - 0.6).abs() < 1.0e-3);
        assert_eq!(second.value, 0.0);
        assert!((second.sigma - 0.5f64.powi(2) * 2f64.sqrt()).abs() < 1.0e-12);
    }

    #[test]
    fn negative_values_add_to_the_next_one() {
        let of = |sort| {
            format!(
                "title\n(3i4,2f8.2,i4)\n1.5 0 {sort}\n   1   0   0   -1.00    0.00   1\n   0   1   0    7.00    0.50   2\n   1   1   0    3.00    0.50   2\n"
            )
        };
        let twins = Intensities::parse(&of(1), IntensityFormat::Fullprof).unwrap();
        assert_eq!(
            twins.observations[0].reflections,
            [single([1, 0, 0], 0), single([0, 1, 0], 1)]
        );
        assert_eq!(twins.observations.len(), 2);
        // The code of a powder line is that of nothing here.
        let powder = Intensities::parse(&of(2), IntensityFormat::Fullprof).unwrap();
        assert_eq!(powder.observations[0].reflections[1], single([0, 1, 0], 0));
        assert_eq!(powder.powder, Some(true));
        assert!(refused(&of(0), IntensityFormat::Fullprof).contains("line 4: needs an intensity"));
        let end = format!("{}   1   1   1   -1.00\n", of(1));
        assert!(refused(&end, IntensityFormat::Fullprof).contains("line 7: adds to an intensity"));
    }

    #[test]
    fn a_mixed_list_names_phase_and_domain() {
        let text = "two phases\ndim 3\n(3i4,2f12.2,2i4)\nlambda 0.84\n   \
                    0  -4   2       -1.00        0.00   1   2\n   \
                    2   0   2       -1.00        0.00   2   1\n  \
                    -1  -1   0   265052.81      433.11   2   3\n   \
                    0   0   2        0.00      422.18   1   1\n";
        let list = Intensities::parse(text, IntensityFormat::Fullprof).unwrap();
        assert_eq!((list.wavelength, list.powder), (Some(0.84), Some(false)));
        let of = |hkl, phase, domain| Indexed {
            phase: Some(phase),
            ..single(hkl, domain)
        };
        let wanted = [
            Observation {
                reflections: vec![
                    of([0, -4, 2], 0, 1),
                    of([2, 0, 2], 1, 0),
                    of([-1, -1, 0], 1, 2),
                ],
                value: 265052.81,
                sigma: 433.11,
            },
            Observation {
                reflections: vec![of([0, 0, 2], 0, 0)],
                value: 0.0,
                sigma: 422.18,
            },
        ];
        assert_eq!(list.observations, wanted);
        for (from, to, said) in [
            ("dim 3", "dim 4", "other indices than h, k, l"),
            ("2i4)", "i4)", "intensity, σ, phase and domain"),
            ("lambda 0.84", "0.84", "no wavelength after lambda"),
            (
                "422.18   1   1",
                "422.18   0   1",
                "a phase or a domain below 1",
            ),
            ("   0   0   2 ", "   0   0   0 ", "is no reflection"),
            (
                "        0.00      422",
                "       -1.00      422",
                "that does not follow",
            ),
        ] {
            assert!(text.contains(from), "{from}");
            let found = refused(&text.replace(from, to), IntensityFormat::Fullprof);
            assert!(found.contains(said), "{to}: {found}");
        }
    }

    #[test]
    fn satellites_name_their_vector() {
        let text = "title\n(3i4,i4,2f8.2,i4)\n1.5 0 2\n2\n1 0.5 0 0\n2 -0.5 0 0\n   1   0   0   2    1.00    0.10   4\n   0   0   0   1    1.00    0.10   2\n";
        let list = Intensities::parse(text, IntensityFormat::Fullprof).unwrap();
        assert_eq!(list.waves, [[0.5, 0.0, 0.0], [-0.5, 0.0, 0.0]]);
        assert_eq!(
            list.observations[0].reflections,
            [Indexed {
                hkl: [1, 0, 0],
                wave: Some(1),
                multiplicity: Some(4),
                ..Indexed::default()
            }]
        );
        let missing = text.replace("(3i4,i4,", "(3i4,");
        assert!(refused(&missing, IntensityFormat::Fullprof).contains("line 2: needs a fourth"));
    }

    #[test]
    fn a_powder_brings_its_absorption_and_polarization() {
        let of = |head: &str| {
            let line = "   1   0   0    1.00    0.10\n";
            let text = format!("title\n(3i4,2f8.2)\n{head}\n{line}{line}");
            let list = Intensities::parse(&text, IntensityFormat::Fullprof).unwrap();
            (list.mu_r, list.polarization)
        };
        assert_eq!(of("1.5 0 2 0.7"), (Some(0.7), None));
        assert_eq!(of("1.5 0 2 0.0"), (None, None));
        assert_eq!(of("1.5 0 0 0.7"), (None, None));
        assert_eq!(of("1.5 0 2\n 1.0 0.5"), (None, Some(0.5)));
        assert_eq!(of("1.5 0 2\n 0.6 0.0"), (None, Some(0.625)));
        // 0.5 and 0.4 cos² are 5/9 and 4/9 cos² but for the scale.
        let (_, own) = of("1.5 0 2\n 0.8 0.5");
        assert!((own.unwrap() - 5.0 / 9.0).abs() < 1.0e-12);
    }

    #[test]
    fn a_partial_structure_factor_is_read_where_the_format_has_it() {
        let of = |format: &str, lines: &str| {
            let text = format!("title\n{format}\n1.5 0 0\n{lines}");
            let list = Intensities::parse(&text, IntensityFormat::Fullprof).unwrap();
            let all = list.observations.iter();
            all.map(|own| own.reflections[0].partial)
                .collect::<Vec<_>>()
        };
        let lines =
            "   1   0   0    1.00    0.10   1    0.50   -2.25\n   2   0   0    1.00    0.10   1\n";
        let own = of("(3i4,2f8.2,i4,3f8.2)", lines);
        assert_eq!(own, [Some([0.5, -2.25]), None]);
        assert_eq!(of("(3i4,2f8.2,i4)", lines), [None, None]);
        let lines = "   1   0   0    1.00    0.10    0.50   -2.25\n   2   0   0    1.00    0.10    0.00    0.00\n";
        let own = of("(3i4,2f8.2,2f8.2)", lines);
        assert_eq!(own, [Some([0.5, -2.25]), Some([0.0, 0.0])]);
    }

    #[test]
    fn what_a_list_cannot_say_is_refused() {
        let of = |format: &str, head: &str| {
            let text = format!("title\n{format}\n{head}\n   1   0   0    1.00    0.10\n");
            refused(&text, IntensityFormat::Fullprof)
        };
        assert!(of("*", "1.5 0 0").contains("line 2: is not a Fortran format"));
        assert!(of("(2i4,2f8.2)", "1.5 0 0").contains("line 2: is not a format of h, k, l"));
        assert!(of("(3i4,2f8.2,2i4)", "1.5 0 0").contains("more than one code"));
        assert!(of("(3i4,2f8.2)", "1.5 2 0").contains("line 2: has fewer numbers"));
        assert!(of("(3i4,2f8.2)", "1.5 3 0").contains("line 3: asks for other data"));
        assert!(of("(3i4,2f8.2)", "1.5 0 2 -0.7").contains("line 3: has a μR below"));
        assert!(of("(3i4,2f8.2)", "1.5 0 2\n 0.9 1.5").contains("line 4: is no Cthm"));
        assert!(of("(3i4,2f8.2)", "1.5 0 0").contains("fewer than two"));
    }

    #[test]
    fn lists_of_shelx_end_at_the_origin() {
        let text = "   1   0   0   16.00    0.80   2\n  -1   0   0    -.50    0.80   1\n   0   0   0    0.00    0.00   0\nTITL\n";
        let list = Intensities::parse(text, IntensityFormat::Hklf4).unwrap();
        assert_eq!(list.observations.len(), 2);
        assert_eq!(list.observations[1].value, -0.5);
        assert_eq!(list.observations[0].reflections, [single([1, 0, 0], 0)]);
        assert_eq!((list.wavelength, list.powder), (None, None));
        let absent = text.replace("    0.80   1", "    0.00   1");
        let list = Intensities::parse(&absent, IntensityFormat::Hklf4).unwrap();
        let absent = &list.observations[1];
        assert_eq!([absent.value, absent.sigma], [-0.5, 0.0]);
        let amplitudes = Intensities::parse(text, IntensityFormat::Hklf3).unwrap();
        assert_eq!(amplitudes.observations[0].value, 256.0);
        assert_eq!(amplitudes.observations[1].value, -0.25);

        let text = "   1   0   0   16.00    0.80  -2\n   0   1   0   16.00    0.80   1\n   0   0   2    1.00    0.80   2\n";
        let list = Intensities::parse(text, IntensityFormat::Hklf5).unwrap();
        assert_eq!(
            list.observations[0].reflections,
            [single([1, 0, 0], 1), single([0, 1, 0], 0)]
        );
        assert_eq!(list.observations[1].reflections, [single([0, 0, 2], 1)]);
        let missing = text.replace("  -2\n", "\n");
        assert!(refused(&missing, IntensityFormat::Hklf5).contains("no number of a domain"));
    }

    #[test]
    fn sums_and_satellites_go_through_columns() {
        let text = [
            "wavelength 0.8",
            "wave 0.5 0 0",
            "wave -0.5 0 0  # the other",
            "1 0 -2 0 10.5 0.25 -1",
            "0 1 2 0 10.5 0.25 2",
            "0 0 0 2 7 0.5",
        ]
        .join("\n");
        let list = Intensities::parse(&text, IntensityFormat::Columns).unwrap();
        assert_eq!(list.wavelength, Some(0.8));
        assert_eq!(list.waves, [[0.5, 0.0, 0.0], [-0.5, 0.0, 0.0]]);
        let satellite = Indexed {
            wave: Some(1),
            ..single([0; 3], 0)
        };
        let reflections = |n: usize| &list.observations[n].reflections;
        assert_eq!(
            reflections(0),
            &[single([1, 0, -2], 0), single([0, 1, 2], 1)]
        );
        assert_eq!(reflections(1), &[satellite]);
        assert_eq!(list.observations[0].value, 10.5);
        let written = list.to_columns("a title").unwrap();
        assert!(written.starts_with("# a title\nwavelength 0.8\n"));
        let again = Intensities::parse(&written, IntensityFormat::Columns).unwrap();
        assert_eq!(again, list);
        let bare = Intensities {
            observations: vec![
                Observation {
                    sigma: 0.0,
                    value: 0.012345678,
                    ..list.observations[1].clone()
                };
                2
            ],
            ..list
        };
        let written = bare.to_columns("without σ").unwrap();
        let again = Intensities::parse(&written, IntensityFormat::Columns).unwrap();
        assert!((again.observations[0].value / 0.012345678 - 1.0).abs() < 1.0e-6);
        for (text, reason) in [
            ("1 0 0 5 1\nwave 0 0 0.5", "belongs before"),
            ("wave 0 0 0.5\n1 0 0 5 1", "number of a wave"),
            ("wave 0 0 0.5\n1 0 0 2 5 1", "number of a wave"),
            ("1 0 0 5 1 -1\n", "does not follow"),
            ("1 0 0.5 5 1\n", "not whole"),
        ] {
            let told = refused(text, IntensityFormat::Columns);
            assert!(told.contains(reason), "{told}");
        }
    }

    #[test]
    fn columns_need_no_widths() {
        let text = "# h k l\n1 0 -2, 5.5 0.2\n0 1 0 7 0.1 2 # second\n";
        let list = Intensities::parse(text, IntensityFormat::Columns).unwrap();
        assert_eq!(list.observations[0].reflections, [single([1, 0, -2], 0)]);
        assert_eq!(list.observations[1].reflections, [single([0, 1, 0], 1)]);
        let text = "1 0 -2 5.5 0.2 2 1\n0 1 0 7 0.1 1 3\n";
        let list = Intensities::parse(text, IntensityFormat::Columns).unwrap();
        let of = |n: usize| list.observations[n].reflections[0];
        assert_eq!((of(0).phase, of(0).domain), (Some(1), 0));
        assert_eq!((of(1).phase, of(1).domain), (Some(0), 2));
        let mixed = format!("{text}1 1 1 5 1 2\n");
        assert!(refused(&mixed, IntensityFormat::Columns).contains("line 3: names a phase"));
        assert!(refused("1 0 0 5 1 0 1\n", IntensityFormat::Columns).contains("a phase or"));
        assert!(refused("1 0 0 5 -1\n", IntensityFormat::Columns).contains("σ from zero on"));
        assert!(refused("1 0 0.5 5 1\n", IntensityFormat::Columns).contains("line 1"));
    }
}
