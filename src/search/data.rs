use std::collections::BTreeSet;
use std::num::NonZeroUsize;

use crate::engine::{Extracted, Phase, esd_of_sum};
use crate::io::{Intensities, IntensityFormat};
use phasesmith_crystallography::CellGeometry;
use serde::{Deserialize, Serialize};

use crate::search::{SearchError, input, upstream};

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
    /// Every intensity counts alike, whatever its esd: for a list whose weak reflections have
    /// esds too small for a model that is still rough.
    pub equal: bool,
    /// How many of the first ones count, in the order of the list. Left out: all.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub first: Option<NonZeroUsize>,
}

impl Overlap {
    pub(crate) fn check(&self) -> Result<(), SearchError> {
        let is_good = |v: f64| v >= 0.0 && v.is_finite();
        match is_good(self.within) && is_good(self.error) {
            true => Ok(()),
            false => Err(input(
                "the overlap and the error of the intensities must be numbers from zero on",
            )),
        }
    }

    /// Leaves the ones that count.
    pub fn cut<T>(&self, list: &mut Vec<T>) {
        list.truncate(self.first.map_or(usize::MAX, NonZeroUsize::get));
    }

    /// What `value` is weighed by.
    #[must_use]
    pub fn sigma(&self, value: f64, esd: f64) -> f64 {
        match self.equal {
            true => 1.0,
            false => esd.hypot(self.error * value),
        }
    }
}

impl Default for Overlap {
    fn default() -> Self {
        Self {
            within: 0.7,
            error: 0.03,
            equal: false,
            first: None,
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
    overlap.check()?;
    let mut found = alone(list, phase, overlap.within, |members| {
        esd_of_sum(list, members)
    })?;
    for own in &mut found {
        own.sigma = overlap.sigma(own.value, own.sigma);
    }
    overlap.cut(&mut found);
    Ok(found)
}

/// Reads a list of integrated intensities as [`IntensityFormat::Fullprof`] has it, of one crystal
/// or of a powder: a title; the Fortran format of the reflections; the wavelength, 0 for F² or 1 for
/// F, and 0 for a crystal or 2 for a powder; then on each line h, k, l, the value and its σ. With 1
/// for the powder the values are sums of |F|. A negative value adds its reflection to the lines
/// after it, up to the next one with a value.
///
/// Of a crystal it is |F|², and of a powder this times the multiplicity, 1/(2 sin²θ cos θ) and the
/// polarization if the line after the wavelength gives it.
pub fn read_intensities(text: &str, phase: &Phase) -> Result<Vec<Observed>, SearchError> {
    let refuse = |line: usize, reason: &str| input(format!("line {line} {reason}"));
    let read = Intensities::parse(text, IntensityFormat::Fullprof)
        .map_err(|error| input(error.to_string()))?;
    if !read.waves.is_empty() {
        return Err(input(
            "the list has satellites, which the search does not have",
        ));
    }
    let head = text.lines().nth(2).unwrap_or_default().split_whitespace();
    let head: Vec<f64> = head.map_while(|word| word.parse().ok()).collect();
    let &[wavelength, amplitude, kind] =
        (head.first_chunk()).ok_or_else(|| input("the list is of several phases"))?;
    if read.mu_r.is_some() {
        return Err(refuse(
            3,
            "gives a μR, which the search does not correct for: take it out of the values first",
        ));
    }
    let (sum, is_root) = match kind == 1.0 {
        true => (Sum::Amplitudes, amplitude == 1.0),
        false => (Sum::Intensities, false),
    };
    let cell = cell(phase)?;
    let k = read.polarization.unwrap_or(1.0);
    let list = read.observations.iter().map(|own| {
        let last = own.reflections.last().map_or([0; 3], |last| last.hkl);
        let of = |reason: &str| input(format!("{last:?} of the list {reason}"));
        let reflections = own.reflections.iter().map(|one| {
            let hkl = one.hkl;
            let factor = match read.powder == Some(true) {
                true => {
                    let (factor, cosine) = corrections(phase, &cell, hkl, wavelength)?
                        .ok_or_else(|| of("is out of reach of the wavelength"))?;
                    factor * (k + (1.0 - k) * cosine * cosine)
                }
                false => 1.0,
            };
            Ok(Reflection { hkl, factor })
        });
        // The reader has squared what is |F|.
        let (value, sigma) = match is_root {
            // σ(F²)² = 4 F² σ² + 2 σ⁴
            true => {
                let variance = (own.value * own.value + 0.5 * own.sigma * own.sigma).sqrt();
                (own.value.sqrt(), (variance - own.value).max(0.0).sqrt())
            }
            false => (own.value, own.sigma),
        };
        if sigma.is_nan() || sigma <= 0.0 {
            return Err(of("has no σ above 0"));
        }
        Ok(Observed {
            reflections: reflections.collect::<Result<_, SearchError>>()?,
            sum,
            value,
            sigma,
        })
    });
    list.collect()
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
            let (factor, _) = corrections(phase, &cell, one.hkl, wavelength)?
                .ok_or_else(|| input(format!("{:?} is out of reach of the wavelength", one.hkl)))?;
            after += factor;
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

/// The multiplicity times 1/(2 sin²θ cos θ), and cos 2θ, if the wavelength reaches the reflection.
fn corrections(
    phase: &Phase,
    cell: &CellGeometry,
    hkl: [i32; 3],
    wavelength: f64,
) -> Result<Option<(f64, f64)>, SearchError> {
    let multiplicity = (phase.space_group())
        .reflection_family(hkl, true)
        .map_err(upstream)?
        .multiplicity;
    let sine = 0.5 * wavelength * cell.q_squared(hkl).sqrt();
    if !(sine > 0.0 && sine < 1.0) {
        return Ok(None);
    }
    let cosine = (1.0 - sine * sine).sqrt();
    let factor = multiplicity as f64 / (2.0 * sine * sine * cosine);
    Ok(Some((factor, 1.0 - 2.0 * sine * sine)))
}

/// A point of a profile as a sum over reflections that follow each other in a list.
#[derive(Clone, Debug, PartialEq)]
pub struct ProfilePoint {
    /// Place of the first of them in the list.
    pub first: usize,
    /// What |F|² of each is multiplied with: the multiplicity, 1/(2 sin²θ cos θ), other corrections
    /// and the height of the peak.
    pub factors: Vec<f64>,
    /// Without the background.
    pub value: f64,
    pub sigma: f64,
}

/// Reads the points of a profile over a list of `count` reflections: the
/// number of points, comments (`!`), then for each point two numbers of its own, the first and the
/// last reflection, counted from 1, the measured value, its variance, the
/// calculated one and the background; and on the next lines the factors. A point with a reflection
/// past the end of the list says nothing.
pub fn read_points(text: &str, count: usize) -> Result<Vec<ProfilePoint>, SearchError> {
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
        if last > count {
            continue;
        }
        if factors.len() != last - first + 1 {
            return Err(refuse(at, "has more factors than reflections"));
        }
        points.push(ProfilePoint {
            first: first - 1,
            factors,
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

/// The points that `text` has, see [`read_points`], as observations of the reflections of `list`.
pub fn observed_points(text: &str, list: &[Observed]) -> Result<Vec<Observed>, SearchError> {
    let hkl: Vec<[i32; 3]> = (list.iter())
        .flat_map(|own| own.reflections.iter().map(|one| one.hkl))
        .collect();
    let of_point = |own: ProfilePoint| Observed {
        reflections: (hkl[own.first..].iter().zip(own.factors))
            .map(|(&hkl, factor)| Reflection { hkl, factor })
            .collect(),
        sum: Sum::Intensities,
        value: own.value,
        sigma: own.sigma,
    };
    let points = read_points(text, hkl.len())?;
    Ok(points.into_iter().map(of_point).collect())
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
