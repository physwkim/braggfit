//! Measured intensities of a single crystal as a diffractometer or its programs leave them.

use std::path::Path;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::intensities::{Kind, fail, fields, numbers, rows, split, squared};
use crate::{Intensities, IntensityFormat, PatternError};

/// How to read a file of measured intensities.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CrystalFile {
    /// `columns` (h k l I σ and perhaps a domain, the indices real numbers), `fullprof`, `hklf3`,
    /// `hklf4`, `hklf5`, `sxd`, `cif`, or a Fortran format of h, k, l, I, σ and perhaps a domain
    /// that passes over everything else with x: `(6x,3f7.3,2f10.2)`.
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
        }
    }
}

/// A place in reciprocal space.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spot {
    /// Indices, with the wave of a satellite in them.
    pub q: [f64; 3],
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
        let bytes = std::fs::read(path).map_err(|source| PatternError::Read {
            path: path.display().to_string(),
            source,
        })?;
        Self::parse(&String::from_utf8_lossy(&bytes), file)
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
        let mut found = match format {
            "columns" => free(text, file.amplitudes)?,
            "fullprof" => list(IntensityFormat::Fullprof)?,
            "hklf3" => list(IntensityFormat::Hklf3)?,
            "hklf4" => list(IntensityFormat::Hklf4)?,
            "hklf5" => list(IntensityFormat::Hklf5)?,
            "sxd" => sxd(text)?,
            "cif" => cif(text)?,
            _ if is_layout => {
                let lines = (1..).zip(text.lines()).skip(file.skip);
                layout(lines, format, file.lines, file.amplitudes)?
            }
            _ => {
                return Err(PatternError::Content(format!(
                    "{format} is none of columns, fullprof, hklf3, hklf4, hklf5, sxd, cif and a \
                     Fortran format such as (6x,3f7.3,2f10.2)"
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

/// Up to 0 0 0.
fn layout<'a>(
    lines: impl Iterator<Item = (usize, &'a str)>,
    format: &str,
    each: usize,
    amplitudes: bool,
) -> Result<CrystalData, PatternError> {
    let own = fields(format);
    let own = own.ok_or_else(|| {
        PatternError::Content(format!("{format} is not a Fortran format of i, f and x"))
    })?;
    let count = own.iter().filter(|field| field.0 != Kind::Skip).count();
    if !(5..=6).contains(&count) || each == 0 {
        return Err(PatternError::Content(format!(
            "{format} has {count} numbers in place of h, k, l, I, σ and perhaps a domain: pass over \
             the others with x"
        )));
    }
    let mut measured = Vec::new();
    let lines = lines.filter(|(_, raw)| !raw.trim().is_empty());
    for (line, raw) in lines.step_by(each) {
        let read = || {
            let found = split(raw, &own)?;
            let q = [found[0]?, found[1]?, found[2]?];
            if q == [0.0; 3] {
                return Some(None);
            }
            let domain = match found.get(5) {
                Some(domain) => crate::intensities::whole((*domain)?).filter(|n| *n > 0)? as usize,
                None => 1,
            };
            Some(Some((q, [found[3]?, found[4]?], domain)))
        };
        let own = read().ok_or_else(|| fail(line, "does not follow the Fortran format"))?;
        let Some((q, values, domain)) = own else {
            break;
        };
        let [value, sigma] = squares(values, amplitudes);
        measured.push(Measured {
            spots: vec![Spot {
                q,
                domain: domain - 1,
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
            spots: vec![Spot { q, domain: 0 }],
            value,
            sigma,
        });
    }
    Ok(CrystalData {
        measured,
        ..CrystalData::default()
    })
}

/// The words of a CIF; whether one stood in quotes or between semicolons goes with it.
fn words(text: &str) -> Vec<(bool, &str)> {
    let mut found = Vec::new();
    let mut rest = text;
    let mut starts_line = true;
    loop {
        let trimmed = rest.trim_start_matches(|c: char| c.is_whitespace() && c != '\n');
        let Some(first) = trimmed.chars().next() else {
            return found;
        };
        let at_start = starts_line && trimmed.len() == rest.len();
        starts_line = false;
        match first {
            '\n' => {
                rest = &trimmed[1..];
                starts_line = true;
            }
            '#' => rest = trimmed.find('\n').map_or("", |end| &trimmed[end..]),
            ';' if at_start => {
                let end = trimmed.find("\n;").unwrap_or(trimmed.len());
                found.push((true, &trimmed[1..end]));
                rest = trimmed.get(end + 2..).unwrap_or("");
            }
            '\'' | '"' => {
                let inner = &trimmed[1..];
                let closes = |&(at, _): &(usize, &str)| {
                    let next = inner[at + 1..].chars().next();
                    next.is_none_or(char::is_whitespace)
                };
                let end = inner.match_indices(first).find(closes);
                let end = end.map_or(inner.len(), |(at, _)| at);
                found.push((true, &inner[..end]));
                rest = inner.get(end + 1..).unwrap_or("");
            }
            _ => {
                let end = trimmed.find(char::is_whitespace).unwrap_or(trimmed.len());
                found.push((false, &trimmed[..end]));
                rest = &trimmed[end..];
            }
        }
    }
}

/// A number and, in brackets, its uncertainty.
fn with_esd(word: &str) -> Option<[f64; 2]> {
    let Some((value, esd)) = word.split_once('(') else {
        return Some([word.parse().ok()?, 0.0]);
    };
    let digits = value.split_once('.').map_or(0, |(_, part)| part.len());
    let esd: f64 = esd.strip_suffix(')')?.parse().ok()?;
    Some([value.parse().ok()?, esd / 10f64.powi(digits as i32)])
}

/// The unmerged list that SHELXL puts into a CIF, or else the first loop of reflections with
/// measured values.
fn cif(text: &str) -> Result<CrystalData, PatternError> {
    let words = words(text);
    let name = |word: &(bool, &str)| {
        let is_name = !word.0 && word.1.starts_with('_');
        is_name.then(|| word.1.to_ascii_lowercase().replace('.', "_"))
    };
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
            measured: reflections(&words, name)?,
            ..CrystalData::default()
        },
    };
    found.cell = cell.and_then(|own| own.try_into().ok());
    found.wavelength = number("_diffrn_radiation_wavelength")
        .or_else(|| number("_diffrn_radiation_wavelength_wavelength"));
    Ok(found)
}

fn reflections(
    words: &[(bool, &str)],
    name: impl Fn(&(bool, &str)) -> Option<String>,
) -> Result<Vec<Measured>, PatternError> {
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
    let is_loop = |word: &(bool, &str)| !word.0 && word.1.eq_ignore_ascii_case("loop_");
    let mut at = 0;
    while let Some(next) = words[at..].iter().position(is_loop) {
        at += next + 1;
        let names: Vec<String> = words[at..].iter().map_while(&name).collect();
        at += names.len();
        let place = |wanted: &str| names.iter().position(|own| own == wanted);
        let ends = |word: &(bool, &str)| {
            let start = word.1.get(..5).unwrap_or_default();
            name(word).is_some()
                || is_loop(word)
                || !word.0
                    && ["data_", "save_"]
                        .iter()
                        .any(|own| start.eq_ignore_ascii_case(own))
        };
        let length = words[at..].iter().position(ends);
        let body = &words[at..length.map_or(words.len(), |length| at + length)];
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
                spots: vec![Spot { q, domain: 0 }],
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
                let [spot] = own.spots[..] else {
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
