use std::collections::BTreeSet;

use hrpd_engine::{Extracted, Phase, esd_of_sum};
use phasesmith_crystallography::CellGeometry;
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

/// What of the reflections of an observation adds up.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Sum {
    #[default]
    Intensities,
    /// |F|, as in the lists of some programs. The factors go with |F| too.
    Amplitudes,
}

/// A measured sum over reflections that overlap, up to a common scale.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Observed {
    pub reflections: Vec<Reflection>,
    #[serde(default)]
    pub sum: Sum,
    pub value: f64,
    pub sigma: f64,
}

/// How the areas of a Le Bail fit become observations.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Overlap {
    /// Reflections nearer to the next one than this times their mean width count as one.
    pub within: f64,
    /// Added to the esd, relative to the area: the model of the search has errors that the
    /// counts do not know of, such as the displacements.
    pub error: f64,
}

impl Default for Overlap {
    fn default() -> Self {
        Self {
            within: 0.7,
            error: 0.03,
        }
    }
}

fn reflection(own: &Extracted) -> Result<Reflection, SearchError> {
    let hkl = own.hkl.map(f64::round);
    if hkl != own.hkl {
        return Err(input(format!(
            "{} has satellites, which the search does not calculate",
            own.phase
        )));
    }
    Ok(Reflection {
        hkl: hkl.map(|h| h as i32),
        factor: own.factor,
    })
}

/// Nearer than this part of their width, two peaks change a profile as one would.
const ONE: f64 = 0.1;

/// Every reflection of `list`, which is in the order of the positions, and those that a profile
/// does not tell apart together.
pub(crate) fn of_areas(list: &[Extracted]) -> Result<(Vec<Observed>, Vec<Observed>), SearchError> {
    let observed = |chunk: &[Extracted]| {
        Ok(Observed {
            sum: Sum::Intensities,
            reflections: chunk.iter().map(reflection).collect::<Result<_, _>>()?,
            value: chunk.iter().map(|own| own.area).sum(),
            sigma: 1.0,
        })
    };
    let near =
        |a: &Extracted, b: &Extracted| b.position - a.position <= ONE * 0.5 * (a.width + b.width);
    Ok((
        list.chunks(1)
            .map(observed)
            .collect::<Result<_, SearchError>>()?,
        list.chunk_by(near)
            .map(observed)
            .collect::<Result<_, SearchError>>()?,
    ))
}

/// The observations that a Le Bail fit gives of one of its phases. How much of the sum of
/// reflections that overlap belongs to which, the pattern does not say; such a sum with a
/// reflection of another phase is left out.
pub fn group(
    list: &[Extracted],
    phase: &str,
    overlap: Overlap,
) -> Result<Vec<Observed>, SearchError> {
    let found = together(list, phase, overlap)?;
    found.into_iter().map(|own| observed(list, own)).collect()
}

/// The places in `list` of the reflections that overlap, together: each is nearer to the next one
/// than `within` times their mean width.
#[must_use]
pub fn clusters(list: &[Extracted], within: f64) -> Vec<Vec<usize>> {
    let mut sorted: Vec<usize> = (0..list.len()).collect();
    sorted.sort_by(|&a, &b| list[a].position.total_cmp(&list[b].position));
    let near = |&a: &usize, &b: &usize| {
        let (a, b) = (&list[a], &list[b]);
        b.position - a.position <= within * 0.5 * (a.width + b.width)
    };
    sorted.chunk_by(near).map(<[usize]>::to_vec).collect()
}

/// The [`clusters`] of one phase alone, with the esd of each from `esd`, which gets its places.
pub fn sums(
    list: &[Extracted],
    phase: &str,
    within: f64,
    esd: impl Fn(&[usize]) -> Option<f64>,
) -> Result<Vec<Observed>, SearchError> {
    let found = alone(list, phase, within, esd)?;
    found.into_iter().map(|own| observed(list, own)).collect()
}

fn observed(list: &[Extracted], own: Together) -> Result<Observed, SearchError> {
    let reflections = own.members.iter().map(|&i| reflection(&list[i]));
    Ok(Observed {
        sum: Sum::Intensities,
        reflections: reflections.collect::<Result<_, _>>()?,
        value: own.value,
        sigma: own.sigma,
    })
}

/// The sum of the areas of reflections that overlap.
pub(crate) struct Together {
    pub members: Vec<usize>,
    pub value: f64,
    pub sigma: f64,
}

fn alone(
    list: &[Extracted],
    phase: &str,
    within: f64,
    esd: impl Fn(&[usize]) -> Option<f64>,
) -> Result<Vec<Together>, SearchError> {
    let own = |chunk: &Vec<usize>| chunk.iter().all(|&i| list[i].phase == phase);
    let found: Vec<Together> = (clusters(list, within).into_iter().filter(own))
        .map(|members| {
            let sigma = esd(&members).ok_or_else(|| {
                input(format!(
                    "the fit gives no esd of the areas of {phase} at {:.3}",
                    list[members[0]].position
                ))
            })?;
            Ok(Together {
                value: members.iter().map(|&i| list[i].area).sum(),
                sigma,
                members,
            })
        })
        .collect::<Result<_, SearchError>>()?;
    match found[..] {
        [] => Err(input(format!(
            "the fit has no reflection that is of {phase} alone"
        ))),
        _ => Ok(found),
    }
}

/// The areas that [`group`] takes, satellites too.
pub(crate) fn together(
    list: &[Extracted],
    phase: &str,
    overlap: Overlap,
) -> Result<Vec<Together>, SearchError> {
    let Overlap { within, error } = overlap;
    if !(within >= 0.0 && error >= 0.0 && within.is_finite() && error.is_finite()) {
        return Err(input(
            "the overlap and the error of the areas must be numbers from zero on",
        ));
    }
    let mut found = alone(list, phase, within, |members| esd_of_sum(list, members))?;
    for own in &mut found {
        own.sigma = own.sigma.hypot(error * own.value);
    }
    Ok(found)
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
/// the value and its σ. With 1 for the powder the values are sums of |F|. A negative value adds its reflection to the lines after it, up to the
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
    let (of_powder, sum) = match powder {
        0.0 => (false, Sum::Intensities),
        1.0 => (false, Sum::Amplitudes),
        2.0 if !amplitude => (true, Sum::Intensities),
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
        let factor = if of_powder {
            corrections(phase, &cell, hkl, wavelength)?
                .ok_or_else(|| refuse(at, "is out of reach of the wavelength"))?
        } else {
            1.0
        };
        waiting.push(Reflection { hkl, factor });
        if value < 0.0 {
            continue;
        }
        let (value, sigma) = match amplitude && sum == Sum::Intensities {
            true => (value * value, 2.0 * value * sigma),
            false => (value, sigma),
        };
        if sigma <= 0.0 {
            return Err(refuse(at, "has no σ above 0"));
        }
        list.push(Observed {
            reflections: std::mem::take(&mut waiting),
            sum,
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

/// The list that [`read_intensities`] reads, of a powder, with sums from the areas of a fit at
/// any radiation: each reflection takes the share of its |F|² and gets the factor that it has at
/// `wavelength`, or without one at that which puts the last at 2θ = 60°. In the order of the angles.
pub fn write_intensities(
    title: &str,
    observed: &[Observed],
    phase: &Phase,
    wavelength: Option<f64>,
) -> Result<String, SearchError> {
    let cell = cell(phase)?;
    let wavelength = wavelength.unwrap_or_else(|| {
        let hkl = observed.iter().flat_map(|own| &own.reflections);
        let farthest = hkl.map(|own| cell.q_squared(own.hkl)).fold(0.0, f64::max);
        farthest.sqrt().recip()
    });
    let mut sums = Vec::with_capacity(observed.len());
    for own in observed {
        let (mut before, mut after) = (0.0, 0.0);
        for one in &own.reflections {
            before += one.factor;
            after += corrections(phase, &cell, one.hkl, wavelength)?
                .ok_or_else(|| input(format!("{:?} is out of reach of the wavelength", one.hkl)))?;
        }
        let factor = after / before;
        if !(factor > 0.0 && factor.is_finite()) {
            return Err(input("the corrections of a reflection leave no intensity"));
        }
        let first = own.reflections.iter().map(|one| cell.q_squared(one.hkl));
        let first = first.fold(f64::INFINITY, f64::min);
        let value = (factor * own.value).max(0.0);
        sums.push((first, own, value, factor * own.sigma));
    }
    sums.sort_by(|a, b| a.0.total_cmp(&b.0));
    let least = (sums.iter().map(|own| own.3)).fold(f64::INFINITY, f64::min);
    let largest = (sums.iter().map(|own| own.2.max(own.3))).fold(0.0, f64::max);
    let digits = (2.0 - least.log10().floor()).clamp(0.0, 9.0) as usize;
    let width = format!("{largest:.digits$}").len().max(5) + 2;
    let mut text = format!("{title}\n(3i5,2f{width}.{digits},i4)\n{wavelength} 0 2\n");
    for (_, own, value, sigma) in sums {
        for (n, one) in (1..).zip(&own.reflections) {
            let [h, k, l] = one.hkl;
            let (value, sigma) = match n == own.reflections.len() {
                true => (value, sigma),
                false => (-1.0, 0.0),
            };
            text += &format!(
                "{h:5}{k:5}{l:5}{value:width$.digits$}{sigma:width$.digits$}{:4}\n",
                1
            );
        }
    }
    Ok(text)
}

/// The multiplicity times 1/(2 sin²θ cos θ), if the wavelength reaches the reflection.
fn corrections(
    phase: &Phase,
    cell: &CellGeometry,
    hkl: [i32; 3],
    wavelength: f64,
) -> Result<Option<f64>, SearchError> {
    let multiplicity = (phase.space_group())
        .reflection_family(hkl, true)
        .map_err(upstream)?
        .multiplicity;
    let sine = 0.5 * wavelength * cell.q_squared(hkl).sqrt();
    if !(sine > 0.0 && sine < 1.0) {
        return Ok(None);
    }
    let cosine = (1.0 - sine * sine).sqrt();
    Ok(Some(multiplicity as f64 / (2.0 * sine * sine * cosine)))
}

/// Reads the points of a profile that is laid out as sums over the reflections of `list`: the
/// number of points, comments (`!`), then for each point two numbers of its own, the first and the
/// last reflection, counted from 1, the measured value, its variance, the
/// calculated one and the background; and on the next lines what |F|² of each of these reflections is
/// multiplied with. A point with a reflection past the end of the list says nothing.
pub fn read_points(text: &str, list: &[Observed]) -> Result<Vec<Observed>, SearchError> {
    let hkl: Vec<[i32; 3]> = (list.iter())
        .flat_map(|own| own.reflections.iter().map(|one| one.hkl))
        .collect();
    let lines = text.lines().enumerate();
    let mut lines = lines.filter(|(_, line)| {
        let line = line.trim_start();
        !line.is_empty() && !line.starts_with('!')
    });
    let refuse = |line: usize, reason: &str| {
        input(format!("line {} of the profile points {reason}", line + 1))
    };
    let numbers = |line: &str| -> Option<Vec<f64>> {
        line.split_whitespace()
            .map(|word| word.parse().ok())
            .collect()
    };
    lines.next();
    let mut points = Vec::new();
    while let Some((at, line)) = lines.next() {
        let head = numbers(line).ok_or_else(|| refuse(at, "is not of numbers"))?;
        let [_, _, first, last, value, variance, _, background] =
            *(head.first_chunk()).ok_or_else(|| refuse(at, "has fewer than eight numbers"))?;
        let whole = |v: f64| (v.fract() == 0.0 && (1.0..1.0e6).contains(&v)).then_some(v as usize);
        let (Some(first), Some(last)) = (whole(first), whole(last)) else {
            return Err(refuse(at, "has no numbers of reflections"));
        };
        if last < first || variance <= 0.0 {
            return Err(refuse(at, "has no reflection or no variance above 0"));
        }
        let mut factors = Vec::with_capacity(last - first + 1);
        while factors.len() < last - first + 1 {
            let (at, line) = lines
                .next()
                .ok_or_else(|| refuse(at, "has too few factors"))?;
            factors.extend(numbers(line).ok_or_else(|| refuse(at, "is not of numbers"))?);
        }
        let Some(own) = hkl.get(first - 1..last) else {
            continue;
        };
        if factors.len() != own.len() {
            return Err(refuse(at, "has more factors than reflections"));
        }
        let reflections = own.iter().zip(factors);
        points.push(Observed {
            reflections: (reflections.map(|(&hkl, factor)| Reflection { hkl, factor })).collect(),
            sum: Sum::Intensities,
            value: value - background,
            sigma: variance.sqrt(),
        });
    }
    match points[..] {
        [] => Err(input(
            "no profile point has all its reflections in the list",
        )),
        _ => Ok(points),
    }
}

pub(crate) fn cell(phase: &Phase) -> Result<CellGeometry, SearchError> {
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
