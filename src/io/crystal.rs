//! Measured intensities of a single crystal as a diffractometer or its programs leave them.

use std::path::Path;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::io::cif::{Table, Word, name, tables, with_esd, words};
use crate::io::intensities::{Kind, fail, fields, numbers, rows, split, squared};
use crate::io::{Intensities, IntensityFormat, PatternError};

/// How to read a file of measured intensities.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CrystalFile {
    /// `columns` (h k l I σ and perhaps a domain, the indices real numbers), `fullprof`, `hklf3`,
    /// `hklf4`, `hklf5`, `sxd`, `denzo` (a .x file, of which the spots that go on in the next image
    /// are left out), `sca` (the merged list of Scalepack), `cif`, `coll5` (the .fsq and .col files of the ILL), `d3` (the
    /// flipping ratios of its D3, .fli and .bpbres), or a Fortran format of h, k, l, I, σ and
    /// perhaps a domain that passes over everything else with x: `(6x,3f7.3,2f10.2)`.
    pub format: String,
    /// How many lines each reflection has in a Fortran format, which is of the first.
    #[serde(default = "one")]
    pub lines: usize,
    /// Lines before the reflections in a Fortran format.
    #[serde(default)]
    pub skip: usize,
    /// The values of columns or of a Fortran format are F and not F².
    #[serde(default)]
    pub amplitudes: bool,
    /// Indices of each reflection in columns or in a Fortran format: from 4 on they are the orders
    /// of the satellite, one for each wave, as Jana writes h k l m.
    #[serde(default = "three")]
    pub indices: usize,
}

fn three() -> usize {
    3
}

fn one() -> usize {
    1
}

impl CrystalFile {
    #[must_use]
    pub fn new(format: &str) -> Self {
        Self {
            format: format.to_owned(),
            lines: 1,
            skip: 0,
            amplitudes: false,
            indices: 3,
        }
    }
}

/// A place in reciprocal space.
#[derive(Clone, Debug, PartialEq)]
pub struct Spot {
    /// Indices, with the wave of a satellite in them unless `orders` has it.
    pub q: [f64; 3],
    /// How often each of the waves, which the file does not know, is to be added.
    pub orders: Vec<i32>,
    /// From 0.
    pub domain: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Measured {
    /// Several where the value is of their sum.
    pub spots: Vec<Spot>,
    pub value: f64,
    /// 0 where the file does not say.
    pub sigma: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct CrystalData {
    pub wavelength: Option<f64>,
    pub cell: Option<[f64; 6]>,
    pub waves: Vec<[f64; 3]>,
    pub measured: Vec<Measured>,
}

impl CrystalData {
    pub fn read(path: &Path, file: &CrystalFile) -> Result<Self, PatternError> {
        let text = crate::io::text(path).map_err(|source| PatternError::Read {
            path: path.display().to_string(),
            source,
        })?;
        Self::parse(&text, file)
    }

    pub fn parse(text: &str, file: &CrystalFile) -> Result<Self, PatternError> {
        let list = |format| Intensities::parse(text, format).and_then(from_list);
        let format = file.format.trim();
        let is_layout = format.starts_with('(');
        let is_free = is_layout || format == "columns";
        if file.amplitudes && !is_free || (file.lines != 1 || file.skip != 0) && !is_layout {
            let reason = "lines and skip belong to a Fortran format, and amplitudes to one or to \
                          columns";
            return Err(PatternError::Content(reason.into()));
        }
        if file.indices != 3 && !(is_free && (4..=6).contains(&file.indices)) {
            let reason =
                "a reflection has 3 indices, or up to 6 in columns and in a Fortran format";
            return Err(PatternError::Content(reason.into()));
        }
        let mut found = match format {
            "columns" if file.indices > 3 => with_orders(text, file)?,
            "columns" => free(text, file.amplitudes)?,
            "fullprof" => list(IntensityFormat::Fullprof)?,
            "hklf3" => list(IntensityFormat::Hklf3)?,
            "hklf4" => list(IntensityFormat::Hklf4)?,
            "hklf5" => list(IntensityFormat::Hklf5)?,
            "sxd" => sxd(text)?,
            "denzo" => denzo(text)?,
            "sca" => scalepack(text)?,
            "cif" => cif(text)?,
            "coll5" => coll5(text)?,
            "d3" => d3(text)?,
            _ if is_layout => {
                let lines = (1..).zip(text.lines()).skip(file.skip);
                layout(lines, format, file)?
            }
            _ => {
                return Err(PatternError::Content(format!(
                    "{format} is none of columns, fullprof, hklf3, hklf4, hklf5, sxd, denzo, sca, \
                     cif, coll5, d3 and a Fortran format such as (6x,3f7.3,2f10.2)"
                )));
            }
        };
        let is_number = |own: &Measured| {
            let q = own.spots.iter().flat_map(|spot| spot.q);
            q.chain([own.value, own.sigma]).all(f64::is_finite) && own.sigma >= 0.0
        };
        if let Some(n) = found.measured.iter().position(|own| !is_number(own)) {
            return Err(PatternError::Content(format!(
                "reflection {} has an index or an intensity that is no number, or a σ below zero",
                n + 1
            )));
        }
        found.waves.retain(|wave| *wave != [0.0; 3]);
        if found.measured.len() < 2 {
            return Err(PatternError::TooShort);
        }
        Ok(found)
    }
}

fn from_list(list: Intensities) -> Result<CrystalData, PatternError> {
    let mut all = list.observations.iter().flat_map(|own| &own.reflections);
    let refused = if list.powder == Some(true) {
        "the file has sums of powder lines"
    } else if all.any(|own| own.phase.is_some_and(|phase| phase > 0)) {
        "the file has the reflections of several phases"
    } else {
        ""
    };
    if !refused.is_empty() {
        return Err(PatternError::Content(refused.into()));
    }
    let waves = &list.waves;
    let measured = list.observations.iter().map(|own| Measured {
        spots: (own.reflections.iter())
            .map(|one| {
                let wave = one.wave.map_or([0.0; 3], |n| waves[n]);
                Spot {
                    orders: Vec::new(),
                    q: std::array::from_fn(|i| f64::from(one.hkl[i]) + wave[i]),
                    domain: one.domain,
                }
            })
            .collect(),
        value: own.value,
        sigma: own.sigma,
    });
    Ok(CrystalData {
        wavelength: list.wavelength,
        cell: None,
        measured: measured.collect(),
        waves: list.waves,
    })
}

fn free(text: &str, amplitudes: bool) -> Result<CrystalData, PatternError> {
    let found = rows(text)?;
    let mut measured = Vec::new();
    let mut spots = Vec::new();
    for own in found.rows {
        if own.phase.is_some_and(|phase| phase > 0) {
            return Err(fail(own.line, "is of another phase than the first"));
        }
        let wave = own.wave.map_or([0.0; 3], |n| found.waves[n]);
        spots.push(Spot {
            orders: Vec::new(),
            q: std::array::from_fn(|i| own.hkl[i] + wave[i]),
            domain: own.domain,
        });
        if !own.adds {
            let [value, sigma] = squares(own.values, amplitudes);
            measured.push(Measured {
                spots: std::mem::take(&mut spots),
                value,
                sigma,
            });
        }
    }
    if !spots.is_empty() {
        let last = text.lines().count();
        return Err(fail(last, "adds to an intensity that does not follow"));
    }
    Ok(CrystalData {
        wavelength: found.wavelength,
        cell: None,
        waves: found.waves,
        measured,
    })
}

fn squares(values: [f64; 2], amplitudes: bool) -> [f64; 2] {
    if amplitudes { squared(values) } else { values }
}

/// h k l, the orders, the value, σ and perhaps a domain.
fn entry(found: &[f64], file: &CrystalFile) -> Option<Measured> {
    let (hkl, orders) = found.get(..file.indices)?.split_first_chunk()?;
    let rest = &found[file.indices..];
    let &[value, sigma] = rest.first_chunk()?;
    let domain = match rest.get(2) {
        Some(domain) => crate::io::intensities::whole(*domain).filter(|n| *n > 0)? as usize,
        None => 1,
    };
    let orders = orders.iter().map(|m| crate::io::intensities::whole(*m));
    let [value, sigma] = squares([value, sigma], file.amplitudes);
    Some(Measured {
        spots: vec![Spot {
            q: *hkl,
            orders: orders.collect::<Option<_>>()?,
            domain: domain - 1,
        }],
        value,
        sigma,
    })
}

fn is_end(found: &[f64], indices: usize) -> bool {
    (found.get(..indices)).is_some_and(|own| own.iter().all(|v| *v == 0.0))
}

fn with_orders(text: &str, file: &CrystalFile) -> Result<CrystalData, PatternError> {
    let is_comment = |raw: &str| raw.is_empty() || raw.starts_with(['#', '!']);
    let mut measured = Vec::new();
    for (line, raw) in (1..).zip(text.lines().map(str::trim)) {
        if is_comment(raw) {
            continue;
        }
        let own: Option<Vec<f64>> = raw.split_whitespace().map(|v| v.parse().ok()).collect();
        let own = own.and_then(|own| match is_end(&own, file.indices) {
            true => Some(None),
            false => entry(&own, file).map(Some),
        });
        match own {
            Some(Some(own)) => measured.push(own),
            Some(None) => break,
            None => {
                let what = format!("is not {} indices, an intensity and its σ", file.indices);
                return Err(PatternError::Content(format!("line {line} {what}")));
            }
        }
    }
    Ok(CrystalData {
        measured,
        ..CrystalData::default()
    })
}

/// What the program COLL5 writes, of four formats that differ in the length of their lines.
fn coll5(text: &str) -> Result<CrystalData, PatternError> {
    const FORMATS: [(usize, usize, &str); 4] = [
        (71, 2, "(6x,3f7.3,2f10.2)"),
        (70, 1, "(6x,3i4,2f10.2)"),
        (68, 1, "(6x,3f6.2,f8.0,f4.0)"),
        (74, 1, "(4x,3f6.2,2f10.2)"),
    ];
    let mut lines = (1..)
        .zip(text.lines())
        .filter(|(_, raw)| !raw.trim().is_empty());
    let first = lines.next().ok_or(PatternError::TooShort)?;
    let length = first.1.trim_end().len();
    let Some((_, each, format)) = FORMATS.iter().find(|own| own.0 == length) else {
        return Err(PatternError::Content(format!(
            "the first line has {length} characters, and those of COLL5 have 71 (.fsq), 70, 68 or \
             74 (.col): give the Fortran format instead"
        )));
    };
    let file = CrystalFile {
        lines: *each,
        ..CrystalFile::new(format)
    };
    layout(std::iter::once(first).chain(lines), format, &file)
}

/// Ratios of one sample in one field; they are to be merged as intensities are.
fn d3(text: &str) -> Result<CrystalData, PatternError> {
    const FORMAT: &str = "(8x,3f8.3,24x,2f10.4)";
    let whole = fields("(i8,3f8.3,3f8.2,2f10.4,f10.2,f10.3)").unwrap_or_default();
    let of_file = |(line, raw): (usize, &str)| {
        let found = split(raw, &whole)?;
        Some((line, found.get(9).copied()??, found.get(10).copied()??))
    };
    let lines = || {
        (1..)
            .zip(text.lines())
            .filter(|(_, raw)| !raw.trim().is_empty())
    };
    let mut first = None;
    for own in lines() {
        if numbers(own.1).iter().all(|v| *v == 0.0) {
            break;
        }
        let (line, temperature, field) =
            of_file(own).ok_or_else(|| fail(own.0, "does not follow the format of D3"))?;
        let (t, h): (f64, f64) = *first.get_or_insert((temperature, field));
        if (temperature - t).abs() > 0.05 * t.abs() + 0.1 || (field - h).abs() > 0.01 * h.abs() {
            let what = format!(
                "has {temperature} K and a field of {field}, and the first reflection {t} K and \
                 {h}: put each into a file of its own, or pass over both with {FORMAT}"
            );
            return Err(PatternError::Content(format!("line {line} {what}")));
        }
    }
    layout(lines(), FORMAT, &CrystalFile::new(FORMAT))
}

/// Up to 0 0 0.
fn layout<'a>(
    lines: impl Iterator<Item = (usize, &'a str)>,
    format: &str,
    file: &CrystalFile,
) -> Result<CrystalData, PatternError> {
    let own = fields(format);
    let own = own.ok_or_else(|| {
        PatternError::Content(format!("{format} is not a Fortran format of i, f and x"))
    })?;
    let count = own.iter().filter(|field| field.0 != Kind::Skip).count();
    let least = file.indices + 2;
    if !(least..=least + 1).contains(&count) || file.lines == 0 {
        return Err(PatternError::Content(format!(
            "{format} has {count} numbers in place of {} indices, I, σ and perhaps a domain: pass \
             over the others with x",
            file.indices
        )));
    }
    let mut measured = Vec::new();
    let lines = lines.filter(|(_, raw)| !raw.trim().is_empty());
    for (line, raw) in lines.step_by(file.lines) {
        let found = split(raw, &own).unwrap_or_default();
        // A last line of 0 0 0 may have nothing more.
        let known: Vec<f64> = found.iter().map_while(|own| *own).collect();
        if is_end(&known, file.indices) {
            break;
        }
        let own = (known.len() == found.len()).then(|| entry(&known, file));
        let own = own.flatten();
        measured.push(own.ok_or_else(|| fail(line, "does not follow the Fortran format"))?);
    }
    Ok(CrystalData {
        measured,
        ..CrystalData::default()
    })
}

/// A title, comments, a line that is a Fortran format, a line 0 0 0, and the reflections, whose
/// first five numbers are h, k, l, F² and σ.
fn sxd(text: &str) -> Result<CrystalData, PatternError> {
    let is_comment = |raw: &str| raw.trim_start().starts_with(['#', '!']);
    let mut lines = (1..).zip(text.lines()).skip(1);
    let mut lines = lines.by_ref().filter(|(_, raw)| !is_comment(raw));
    let format = lines.find_map(|(_, raw)| {
        let raw = raw.trim();
        (raw.starts_with('(') && raw.ends_with(')')).then_some(raw)
    });
    let missing = || PatternError::Content("the file has no line that is a Fortran format".into());
    let own = fields(format.ok_or_else(missing)?).ok_or_else(missing)?;
    let mut measured = Vec::new();
    for (line, raw) in lines {
        if raw.trim().is_empty() || numbers(raw) == [0.0; 3] {
            continue;
        }
        let read = || {
            let found = split(raw, &own)?;
            let &[h, k, l, value, sigma] = found.first_chunk()?;
            Some(([h?, k?, l?], value?, sigma?))
        };
        let (q, value, sigma) =
            read().ok_or_else(|| fail(line, "does not follow the format of the file"))?;
        measured.push(Measured {
            spots: vec![Spot {
                q,
                orders: Vec::new(),
                domain: 0,
            }],
            value,
            sigma,
        });
    }
    Ok(CrystalData {
        measured,
        ..CrystalData::default()
    })
}

/// A .x file by the HKL manual of Gewirth, 6th edition: a title, three lines of orientation, one of
/// the image, and the spots up to 999. The intensity by profile fitting has its Lorentz factor.
fn denzo(text: &str) -> Result<CrystalData, PatternError> {
    const SPOTS: &str = "(3i4,i2,f8.0,8x,7x,f6.0)";
    let own = fields(SPOTS).expect("a format");
    let mut lines = (1..).zip(text.lines()).skip(4);
    let image = lines.next().map(|(_, raw)| numbers(raw));
    let wavelength = image
        .and_then(|own| own.get(3).copied())
        .filter(|own| *own > 0.0);
    let mut measured = Vec::new();
    for (line, raw) in lines {
        if numbers(raw).first() == Some(&999.0) {
            break;
        }
        let spot = split(raw, &own).and_then(|own| own.into_iter().collect::<Option<Vec<f64>>>());
        let Some(&[h, k, l, partial, value, sigma]) = spot.as_deref() else {
            return Err(fail(line, "is no spot of a .x file"));
        };
        if partial == 0.0 {
            measured.push(Measured {
                spots: vec![Spot {
                    q: [h, k, l],
                    domain: 0,
                    orders: Vec::new(),
                }],
                value,
                sigma,
            });
        }
    }
    Ok(CrystalData {
        wavelength,
        measured,
        ..CrystalData::default()
    })
}

/// The merged list of Scalepack: three lines, the last with the cell (CCP4 manual of
/// scalepack2mtz), and h k l, I, σ, or I+, σ, I-, σ, as (3i4,4f8.1) (HKL manual, OUTPUT
/// FILE), where one over 10⁶ has no point: hence f8.0.
fn scalepack(text: &str) -> Result<CrystalData, PatternError> {
    let own = fields("(3i4,4f8.0)").expect("a format");
    let mut lines = (1..).zip(text.lines()).skip(2);
    let cell = lines.next().map(|(_, raw)| numbers(raw));
    let cell = cell.and_then(|own| <[f64; 6]>::try_from(own).ok());
    let is_cell = |own: &[f64; 6]| own.iter().all(|part| *part > 0.0);
    let cell = cell.filter(is_cell).ok_or_else(|| {
        let reason = "has no cell, as the third line of a merged .sca file has; for one that is \
                      not merged give its Fortran format and the lines to skip";
        fail(3, reason)
    })?;
    let mut measured = Vec::new();
    for (line, raw) in lines.filter(|(_, raw)| !raw.trim().is_empty()) {
        let known = split(raw.trim_end(), &own);
        let Some(&[Some(h), Some(k), Some(l), ref values @ ..]) = known.as_deref() else {
            return Err(fail(line, "is no reflection of a merged .sca file"));
        };
        for (pair, sign) in values.as_chunks::<2>().0.iter().zip([1.0, -1.0]) {
            match pair {
                // A mate that was not measured is blank or has a σ of -1.
                [None, None] | [Some(_), Some(-1.0)] => {}
                &[Some(value), Some(sigma)] => measured.push(Measured {
                    spots: vec![Spot {
                        q: [h, k, l].map(|own| own * sign + 0.0),
                        orders: Vec::new(),
                        domain: 0,
                    }],
                    value,
                    sigma,
                }),
                _ => return Err(fail(line, "has an intensity without a σ")),
            }
        }
    }
    Ok(CrystalData {
        cell: Some(cell),
        measured,
        ..CrystalData::default()
    })
}

/// The unmerged list that SHELXL puts into a CIF, or else the first loop of reflections with
/// measured values.
fn cif(text: &str) -> Result<CrystalData, PatternError> {
    let words = words(text);
    let item = |wanted: &str| {
        let at = (words.iter()).position(|word| name(word).as_deref() == Some(wanted))?;
        words.get(at + 1).copied()
    };
    let number = |wanted: &str| Some(with_esd(item(wanted)?.1)?[0]);
    let cell = [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ];
    let cell: Option<Vec<f64>> = (cell.iter())
        .map(|part| number(&format!("_cell_{part}")))
        .collect();
    let mut found = match item("_shelx_hkl_file") {
        Some((true, list)) => {
            Intensities::parse(list, IntensityFormat::Hklf4).and_then(from_list)?
        }
        _ => CrystalData {
            measured: reflections(&words)?,
            ..CrystalData::default()
        },
    };
    found.cell = cell.and_then(|own| own.try_into().ok());
    found.wavelength = number("_diffrn_radiation_wavelength")
        .or_else(|| number("_diffrn_radiation_wavelength_wavelength"));
    Ok(found)
}

fn reflections(words: &[Word]) -> Result<Vec<Measured>, PatternError> {
    const VALUES: [(&str, &str, bool); 5] = [
        (
            "_diffrn_refln_intensity_net",
            "_diffrn_refln_intensity_",
            false,
        ),
        ("_refln_f_squared_meas", "_refln_f_squared_", false),
        ("_refln_intensity_meas", "_refln_intensity_", false),
        ("_refln_f_meas", "_refln_f_", true),
        ("_refln_f_meas_au", "_refln_f_", true),
    ];
    for Table { names, body, .. } in tables(words) {
        let place = |wanted: &str| names.iter().position(|own| own == wanted);
        let index = |prefix: &str| {
            let [h, k, l] = ["h", "k", "l"].map(|one| place(&format!("{prefix}_index_{one}")));
            Some([h?, k?, l?])
        };
        let found = VALUES.iter().find_map(|(value, sigma, amplitude)| {
            let prefix = value.starts_with("_diffrn");
            let hkl = index(if prefix { "_diffrn_refln" } else { "_refln" })?;
            let sigma = ["sigma", "u", "su", "meas_su", "sigma_au", "meas_sigma"]
                .iter()
                .find_map(|end| place(&format!("{sigma}{end}")));
            Some((hkl, place(value)?, sigma, *amplitude))
        });
        let Some((hkl, value, sigma, amplitude)) = found else {
            continue;
        };
        let mut measured = Vec::new();
        for (n, row) in body.chunks(names.len()).enumerate() {
            let missing = |word: &str| matches!(word, "?" | ".");
            if row.len() == names.len() && missing(row[value].1) {
                continue;
            }
            let read = || {
                let get = |at: usize| row.get(at)?.1.parse::<f64>().ok();
                let [value, own] = with_esd(row.get(value)?.1)?;
                let sigma = match sigma {
                    Some(at) if missing(row.get(at)?.1) => 0.0,
                    Some(at) => get(at)?,
                    None => own,
                };
                Some(([get(hkl[0])?, get(hkl[1])?, get(hkl[2])?], [value, sigma]))
            };
            let (q, values) = read().ok_or_else(|| {
                PatternError::Content(format!("reflection {} of the CIF is not whole", n + 1))
            })?;
            let [value, sigma] = squares(values, amplitude);
            measured.push(Measured {
                spots: vec![Spot {
                    q,
                    orders: Vec::new(),
                    domain: 0,
                }],
                value,
                sigma,
            });
        }
        return Ok(measured);
    }
    Err(PatternError::Content(
        "the CIF has no loop of measured reflections".into(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(text: &str, file: &CrystalFile) -> Vec<([f64; 3], usize, f64, f64)> {
        let found = CrystalData::parse(text, file).unwrap();
        (found.measured.iter())
            .map(|own| {
                let [spot] = &own.spots[..] else {
                    panic!("a sum")
                };
                (spot.q, spot.domain, own.value, own.sigma)
            })
            .collect()
    }

    fn refused(text: &str, file: &CrystalFile) -> String {
        CrystalData::parse(text, file).unwrap_err().to_string()
    }

    const WANTED: [([f64; 3], usize, f64, f64); 2] = [
        ([1.0, 0.0, -2.0], 0, 120.5, 3.25),
        ([0.5, 1.0, 3.0], 0, -1.0, 2.0),
    ];

    #[test]
    fn files_of_coll5_are_told_by_the_length_of_their_lines() {
        let angles = "   10.10   20.20   30.30";
        let fsq = |h: f64, k: f64, l: f64, value: f64, sigma: f64| {
            format!("    11{h:7.3}{k:7.3}{l:7.3}{value:10.2}{sigma:10.2}{angles}\n more of it\n")
        };
        let all = fsq(1.0, 0.0, -2.0, 120.5, 3.25) + &fsq(0.5, 1.0, 3.0, -1.0, 2.0);
        let file = CrystalFile::new("coll5");
        assert_eq!(read(&all, &file), WANTED);
        let col = |h: f64, k: f64, l: f64, value: f64, sigma: f64| {
            format!("  11{h:6.2}{k:6.2}{l:6.2}{value:10.2}{sigma:10.2}{angles}   40.40\n")
        };
        let all = col(1.0, 0.0, -2.0, 120.5, 3.25) + &col(0.5, 1.0, 3.0, -1.0, 2.0);
        assert_eq!(read(&all, &file), WANTED);
        let whole = |numor: i32, h: i32, k: i32, l: i32, value: f64, sigma: f64| {
            format!("{numor:6}{h:4}{k:4}{l:4}{value:10.2}{sigma:10.2}{angles}   40.40\n")
        };
        // Numbers without a space between them.
        let all =
            whole(123_456, -101, -102, -103, 1_234_567.25, 2.0) + &whole(1, 1, 0, 0, 5.0, 1.0);
        let found = read(&all, &file);
        assert_eq!(found[0], ([-101.0, -102.0, -103.0], 0, 1_234_567.25, 2.0));
        let short = |value: f64, sigma: f64| {
            format!("    11  1.00  0.00 -2.00{value:7.0}.{sigma:3.0}.{angles}   40.40\n")
        };
        let all = short(120.0, 3.0) + &short(90.0, 2.0);
        assert_eq!(read(&all, &file)[1], ([1.0, 0.0, -2.0], 0, 90.0, 2.0));
        assert!(refused("1 2 3 4 5\n", &file).contains("9 characters"));
    }

    #[test]
    fn flipping_ratios_of_d3_are_of_one_field() {
        let line = |h: f64, ratio: f64, field: f64| {
            format!(
                "{:8}{h:8.3}{:8.3}{:8.3}{:8.2}{:8.2}{:8.2}{ratio:10.4}{:10.4}{:10.2}{field:10.3}\n",
                1234, 0.0, 2.0, 10.1, 20.2, 0.0, 0.0125, 1.52
            )
        };
        let file = CrystalFile::new("d3");
        let found = read(&(line(1.0, 1.25, 5.0) + &line(2.0, 0.8, 5.0)), &file);
        assert_eq!(found[1], ([2.0, 0.0, 2.0], 0, 0.8, 0.0125));
        let error = refused(&(line(1.0, 1.25, 5.0) + &line(2.0, 0.8, 9.0)), &file);
        assert!(
            error.contains("a field of 9") && error.contains("line 2"),
            "{error}"
        );
    }

    #[test]
    fn more_than_three_indices_are_orders() {
        let file = CrystalFile {
            indices: 5,
            ..CrystalFile::new("columns")
        };
        let text =
            "# h k l m n I s\n1 0 -2 0 1 120.5 3.25\n0 0 0 1 0 7 1\n0 0 0 0 0 0 0\n9 9 9 9\n";
        let found = CrystalData::parse(text, &file).unwrap().measured;
        assert_eq!(found.len(), 2);
        assert_eq!(found[0].spots[0].orders, [0, 1]);
        assert_eq!(
            (found[1].value, &found[1].spots[0].orders),
            (7.0, &vec![1, 0])
        );
        let fixed = CrystalFile {
            indices: 4,
            ..CrystalFile::new("(4i4,2f8.2)")
        };
        let text = "   1   0  -2  -1  120.50    3.25\n   0   0   0   1    7.00    1.00\n   0   0   0   0\n";
        let found = CrystalData::parse(text, &fixed).unwrap().measured;
        assert_eq!((found.len(), &found[0].spots[0].orders), (2, &vec![-1]));
        assert!(refused("1 0 0 0.5 7 1\n", &CrystalFile { indices: 4, ..file }).contains("line 1"));
        let file = CrystalFile {
            indices: 4,
            ..CrystalFile::new("hklf4")
        };
        assert!(refused("", &file).contains("indices"));
    }

    #[test]
    fn a_layout_passes_over_what_is_not_needed() {
        let one = "\
title of the list
    11  1.000  0.000 -2.000    120.50      3.25   10.10   20.20
    12  0.500  1.000  3.000     -1.00      2.00   10.10   20.20
     0  0.000  0.000  0.000
    13  9.000  1.000  3.000     -1.00      2.00
";
        let mut file = CrystalFile::new("(6x,3f7.3,2f10.2)");
        file.skip = 1;
        assert_eq!(read(one, &file), WANTED);
        let two = "
    11  1.000  0.000 -2.000    120.50      3.25
 100 101 102 104
    12  0.500  1.000  3.000     -1.00      2.00
 100 101 102 104
";
        let mut file = CrystalFile::new("(6x,3f7.3,2f10.2)");
        file.lines = 2;
        assert_eq!(read(two, &file), WANTED);
        let told = refused(two, &CrystalFile::new("(i6,3f7.3,2f10.2,f8.2)"));
        assert!(told.contains("in place of"), "{told}");
        let told = refused(one, &CrystalFile::new("(6x,3f7.3,2f10.2)"));
        assert!(told.contains("line 1"), "{told}");
    }

    #[test]
    fn columns_may_have_real_indices_and_amplitudes() {
        let text = "# h k l I s\n1 0 -2 120.5 3.25\n0.5, 1, 3, -1, 2\n";
        let mut file = CrystalFile::new("columns");
        assert_eq!(read(text, &file), WANTED);
        file.amplitudes = true;
        let [first, _] = read(text, &file)[..] else {
            panic!("two")
        };
        assert_eq!(first.2, 120.5 * 120.5);
        let spread = 4.0 * (120.5f64 * 3.25).powi(2) + 2.0 * 3.25f64.powi(4);
        assert!((first.3 - spread.sqrt()).abs() < 1.0e-9);
        file.format = "hklf4".into();
        assert!(refused(text, &file).contains("amplitudes"));
    }

    #[test]
    fn a_file_may_bring_its_format() {
        let text = "\
a title
# a comment
  (3f6.1,2f9.2,i4,2f10.4)
     0 0 0
! h k l
   1.0   0.0  -2.0   120.50     3.25   1    1.2000   30.0000
   0.5   1.0   3.0    -1.00     2.00   1    1.3000   31.0000
";
        assert_eq!(read(text, &CrystalFile::new("sxd")), WANTED);
    }

    #[test]
    fn the_whole_spots_of_an_image_are_read() {
        let text = "\
crystal
  0.0  0.1  0.0  0 1 0
  0.1  0.0  0.0  1 0 0
  0.0  0.0  0.1  0 0 1
  0.00000  1.50000 1332.82227  1.54180  72.1579 178.6024 170.2019 0.2500
   1   0  -2 0   120.5   131.0   1.82  20.4 0.919   29.6  684.4 0.172  1529.5
 -27   7   4 1    68.2    50.5   1.69  19.6 0.920   37.6  702.4 0.208  1119.9
-100-112 -32 0  118141    5399  24.77 -1003 0.997 1372.8 1196.3 0.191  3094.7
 999 17 17
 11111111111111111
error density 0.750
";
        let found = CrystalData::parse(&text.replace("-1003", " 1003"), &CrystalFile::new("denzo"));
        let found = found.unwrap();
        assert_eq!(found.wavelength, Some(1.5418));
        let values: Vec<_> = found
            .measured
            .iter()
            .map(|own| (own.value, own.sigma))
            .collect();
        assert_eq!(values, [(120.5, 20.4), (118141.0, 1003.0)]);
        assert_eq!(found.measured[1].spots[0].q, [-100.0, -112.0, -32.0]);
        let told = refused(
            &text.replace("-27   7", "-27   x"),
            &CrystalFile::new("denzo"),
        );
        assert!(told.contains("line 7"), "{told}");
    }

    #[test]
    fn scalepack_writes_friedel_mates_beside_each_other() {
        let head =
            "    1\n -987\n    50.100    60.200    70.300    90.000    91.500    90.000 p21\n";
        let text = format!(
            "{head}   1   0  -2   120.5     3.2   118.0     3.5\n   0   2   0 1234567    12.5\n\
             -100-112 -32     0.0    -1.0    -4.0     2.0\n"
        );
        let file = CrystalFile::new("sca");
        let found = CrystalData::parse(&text, &file).unwrap();
        assert_eq!(found.cell, Some([50.1, 60.2, 70.3, 90.0, 91.5, 90.0]));
        let list: Vec<_> = (found.measured.iter())
            .map(|own| (own.spots[0].q, own.value, own.sigma))
            .collect();
        let wanted = [
            ([1.0, 0.0, -2.0], 120.5, 3.2),
            ([-1.0, 0.0, 2.0], 118.0, 3.5),
            ([0.0, 2.0, 0.0], 1_234_567.0, 12.5),
            ([100.0, 112.0, 32.0], -4.0, 2.0),
        ];
        assert_eq!(list, wanted);
        assert!(refused(&text.replace("     3.2", "        "), &file).contains("line 4"));
        assert!(refused(&text.replace("    12.5", "    -2.0"), &file).contains("below zero"));

        // By `no merge original index`, after two lines that this list does not explain.
        let text = "\
    1 p1
  1  0  0  0  1  0  0  0  1
   1   0  -2   1   0   2    11 1 0  1   120.5     3.2
-100-112 -32 100 112  32    12 2 1  2 1234567     2.0
";
        assert!(refused(text, &file).contains("not merged"));
        let mut file = CrystalFile::new("(3i4,25x,2f8.0)");
        file.skip = 2;
        let found = CrystalData::parse(text, &file).unwrap();
        assert_eq!(found.measured[1].spots[0].q, [-100.0, -112.0, -32.0]);
        assert_eq!(
            (found.measured[1].value, found.measured[1].sigma),
            (1_234_567.0, 2.0)
        );
    }

    #[test]
    fn a_cif_has_a_loop_or_a_whole_list() {
        let head = "data_a\n_cell_length_a 5.0(1)\n_cell_length_b 6\n_cell_length_c 7\n\
                    _cell_angle_alpha 90\n_cell_angle_beta 91.25(3)\n_cell_angle_gamma 90\n\
                    _diffrn_radiation_wavelength 0.71073\n\
                    loop_\n_atom_site_label\n_atom_site_type_symbol\n'A 1' O\n";
        let rows = "loop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n_refln_F_squared_calc\n\
                    _refln_F_squared_meas\n_refln_F_squared_sigma\n\
                    1 0 -2 119 120.5 3.25\n0.5 1 3 0 -1 2\n2 0 0 1 ? ?\n";
        let text = format!("{head}{rows}_other 'x'\n");
        let file = CrystalFile::new("cif");
        assert_eq!(read(&text, &file), WANTED);
        let found = CrystalData::parse(&text, &file).unwrap();
        assert_eq!(found.cell, Some([5.0, 6.0, 7.0, 90.0, 91.25, 90.0]));
        assert_eq!(found.wavelength, Some(0.71073));
        let brackets = "data_a loop_ _refln.index_h _refln.index_k _refln.index_l \
                        _refln.F_squared_meas 1 0 -2 120.50(325) 0.5 1 3 -1(2)";
        assert_eq!(read(brackets, &file), WANTED);
        let list = "   1   0  -2  120.50    3.25\n   2   0   1   12.00    1.00\n   0   0   0\n";
        let text = format!("{head}_shelx_hkl_file\n;\n{list};\n{rows}");
        let found = read(&text, &file);
        assert_eq!(found[1], ([2.0, 0.0, 1.0], 0, 12.0, 1.0));
        assert!(refused(head, &file).contains("no loop"));
    }

    #[test]
    fn a_satellite_has_its_wave_in_its_place() {
        let text = "wave 0 0 0.25\n1 0 0 1 5 1\n1 0 0 0 6 1\n";
        let found = CrystalData::parse(text, &CrystalFile::new("columns")).unwrap();
        assert_eq!(found.waves, [[0.0, 0.0, 0.25]]);
        assert_eq!(found.measured[0].spots[0].q, [1.0, 0.0, 0.25]);
        assert_eq!(found.measured[1].spots[0].q, [1.0, 0.0, 0.0]);
    }
}
