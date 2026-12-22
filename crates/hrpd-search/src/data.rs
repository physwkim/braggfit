use std::collections::BTreeSet;

use hrpd_engine::Phase;
use serde::{Deserialize, Serialize};

use crate::{SearchError, input, upstream};

/// One family of equivalent reflections.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Reflection {
    pub hkl: [i32; 3],
    /// What |F|² is multiplied with: the multiplicity and every correction that depends on the
    /// angle.
    pub factor: f64,
}

/// A measured sum over reflections that overlap, up to a common scale.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Observed {
    pub reflections: Vec<Reflection>,
    pub value: f64,
    pub sigma: f64,
}

/// A reflection as a Le Bail or Pawley fit leaves it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Peak {
    pub reflection: Reflection,
    /// 2θ or whatever the pattern is a function of, and the FWHM in the same unit.
    pub position: f64,
    pub width: f64,
    pub area: f64,
    pub sigma: f64,
}

/// Adds up peaks that are nearer to the next one than `within` times their mean width: how much
/// of the sum belongs to which, the pattern does not say.
#[must_use]
pub fn group(peaks: &[Peak], within: f64) -> Vec<Observed> {
    let mut sorted = peaks.to_vec();
    sorted.sort_by(|a, b| a.position.total_cmp(&b.position));
    let near = |a: &Peak, b: &Peak| b.position - a.position <= within * 0.5 * (a.width + b.width);
    (sorted.chunk_by(near))
        .map(|chunk| Observed {
            reflections: chunk.iter().map(|peak| peak.reflection).collect(),
            value: chunk.iter().map(|peak| peak.area).sum(),
            sigma: (chunk.iter().map(|peak| peak.sigma.powi(2)).sum::<f64>()).sqrt(),
        })
        .collect()
}

/// The widths of the integer and real fields of a Fortran format such as `(3i4,2f10.2,i4,3f8.4)`.
fn widths(format: &str) -> Option<Vec<(char, usize)>> {
    let inner = format.trim().strip_prefix('(')?.strip_suffix(')')?;
    let mut fields = Vec::new();
    for item in inner.split(',') {
        let item = item.trim().to_ascii_lowercase();
        let letter = item.find(|c: char| c.is_ascii_alphabetic())?;
        let count = match &item[..letter] {
            "" => 1,
            count => count.parse().ok()?,
        };
        let kind = item[letter..].chars().next()?;
        let width = item[letter + 1..].split('.').next()?;
        let width = match (kind, width) {
            ('x', "") => 1,
            ('i' | 'f' | 'e' | 'g', width) => width.parse().ok()?,
            _ => return None,
        };
        fields.extend(std::iter::repeat_n((kind, width), count));
    }
    Some(fields)
}

/// Reads a list of integrated intensities: a title; the Fortran format of the reflections; the
/// wavelength, 0 for F² or 1 for F, and 0 for a crystal or 2 for a powder; then on each line h, k, l,
/// the value and its σ. A negative value adds its reflection to the lines after it, up to the
/// next one with a value.
///
/// Of a crystal it is |F|², and of a powder this times the multiplicity and
/// 1/(2 sin²θ cos θ).
pub fn read_intensities(text: &str, phase: &Phase) -> Result<Vec<Observed>, SearchError> {
    let mut lines = text.lines().enumerate().skip(1);
    let refuse =
        |line: usize, reason: &str| input(format!("line {} of the intensities {reason}", line + 1));
    let (at, format) = lines.next().ok_or_else(|| refuse(1, "is missing"))?;
    let fields = widths(format).ok_or_else(|| refuse(at, "is not a format of h, k, l, I and σ"))?;
    let kinds: String = (fields.iter().map(|field| field.0))
        .filter(|kind| *kind != 'x')
        .take(5)
        .map(|kind| if kind == 'i' { 'i' } else { 'f' })
        .collect();
    if kinds != "iiiff" {
        return Err(refuse(at, "is not a format of h, k, l, I and σ"));
    }
    let (at, head) = lines.next().ok_or_else(|| refuse(2, "is missing"))?;
    let head: Vec<f64> = (head.split_whitespace())
        .map_while(|word| word.parse().ok())
        .collect();
    let [wavelength, kind, powder] = *head
        .first_chunk()
        .ok_or_else(|| refuse(at, "is not a wavelength and two whole numbers"))?;
    let amplitude = match kind {
        0.0 => false,
        1.0 => true,
        _ => return Err(refuse(at, "asks for other data than F² or F")),
    };
    let powder = match powder {
        0.0 => false,
        2.0 if !amplitude => true,
        _ => {
            return Err(refuse(
                at,
                "asks for data that are neither of one crystal nor of a powder",
            ));
        }
    };
    let cell = cell(phase)?;
    let mut list = Vec::new();
    let mut waiting = Vec::new();
    for (at, line) in lines.filter(|(_, line)| !line.trim().is_empty()) {
        let (mut from, mut read) = (0, Vec::new());
        for &(kind, width) in &fields {
            let part = line.get(from..(from + width).min(line.len()));
            from += width;
            if kind != 'x' {
                read.extend(part.and_then(|part| part.trim().parse::<f64>().ok()));
            }
            if read.len() == 5 {
                break;
            }
        }
        let [h, k, l, value, sigma] =
            *(read.first_chunk()).ok_or_else(|| refuse(at, "does not follow the format"))?;
        let hkl = [h, k, l].map(|v| v as i32);
        if hkl == [0; 3] {
            return Err(refuse(at, "is no reflection"));
        }
        let factor = if powder {
            let multiplicity = (phase.space_group())
                .reflection_family(hkl, true)
                .map_err(upstream)?
                .multiplicity;
            let sine = 0.5 * wavelength * cell.q_squared(hkl).sqrt();
            if !(sine > 0.0 && sine < 1.0) {
                return Err(refuse(at, "is out of reach of the wavelength"));
            }
            let cosine = (1.0 - sine * sine).sqrt();
            multiplicity as f64 / (2.0 * sine * sine * cosine)
        } else {
            1.0
        };
        waiting.push(Reflection { hkl, factor });
        if value < 0.0 {
            continue;
        }
        let (value, sigma) = match amplitude {
            true => (value * value, 2.0 * value * sigma),
            false => (value, sigma),
        };
        if sigma <= 0.0 {
            return Err(refuse(at, "has no σ above 0"));
        }
        list.push(Observed {
            reflections: std::mem::take(&mut waiting),
            value,
            sigma,
        });
    }
    if !waiting.is_empty() {
        return Err(input(
            "the last reflections of the list belong to no measured value",
        ));
    }
    Ok(list)
}

pub(crate) fn cell(phase: &Phase) -> Result<phasesmith_crystallography::CellGeometry, SearchError> {
    unit_cell(phase.cell()).geometry().map_err(upstream)
}

pub(crate) fn unit_cell(cell: [f64; 6]) -> phasesmith_crystallography::UnitCell {
    let [a, b, c, alpha, beta, gamma] = cell;
    phasesmith_crystallography::UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    }
}

/// The families of an observation.
pub(crate) fn families(
    phase: &Phase,
    hkl: impl Iterator<Item = [i32; 3]>,
) -> Result<BTreeSet<[i32; 3]>, SearchError> {
    hkl.map(|hkl| {
        let family = phase.space_group().reflection_family(hkl, true);
        family.map(|family| family.canonical_hkl).map_err(upstream)
    })
    .collect()
}
