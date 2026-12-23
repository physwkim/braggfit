//! What a structure solution needs of a pattern: the amplitudes its model scatters with, and the
//! intensities a Le Bail fit leaves.

use phasesmith_crystallography::ScatteringBatch;

use super::{Column, Model, PhaseModel, spacing};
use crate::fit::Fit;
use crate::model::{Params, Setup};
use crate::{EngineError, unsupported};

/// Correlations below this are left out of [`Extracted::covariances`].
const CORRELATION: f64 = 1.0e-3;

/// A reflection of a Le Bail fit, as its reference line shows it.
#[derive(Clone, Debug, PartialEq)]
pub struct Extracted {
    pub phase: String,
    /// Whole numbers but for a satellite.
    pub hkl: [f64; 3],
    pub multiplicity: usize,
    /// On the axis of the pattern, as the FWHM is.
    pub position: f64,
    pub width: f64,
    pub area: f64,
    /// Of one held at zero it is that with everything else fixed; `None` when the fit has no
    /// covariance.
    pub esd: Option<f64>,
    /// The area is, up to the scale of the phase, this times |F|²: the multiplicity and the
    /// corrections that depend on the angle and the direction.
    pub factor: f64,
    /// With the others in the list, by their indices. Reflections that overlap share an area in
    /// proportions the pattern does not say, so that the esd of their sum is far below theirs.
    pub covariances: Vec<(usize, f64)>,
}

/// The esd of the sum of the areas of `members` in a list of one pattern.
#[must_use]
pub fn esd_of_sum(list: &[Extracted], members: &[usize]) -> Option<f64> {
    let square = |&i: &usize| list[i].esd.map(|esd| esd * esd);
    if members.iter().all(|&i| list[i].area <= 0.0) {
        let largest = members.iter().map(square).collect::<Option<Vec<_>>>()?;
        return Some(largest.into_iter().fold(0.0, f64::max).sqrt());
    }
    let mut total = 0.0;
    for i in members.iter().filter(|&&i| list[i].area > 0.0) {
        total += square(i)?;
        let others = list[*i].covariances.iter();
        total += (others.filter(|(j, _)| members.contains(j)))
            .map(|(_, covariance)| covariance)
            .sum::<f64>();
    }
    Some(total.max(0.0).sqrt())
}

/// What the atoms of a phase scatter at sin θ/λ = `s` (Å⁻¹), without their displacement.
#[derive(Clone, Debug, PartialEq)]
pub struct Amplitudes {
    /// By `s` and atom: real and imaginary part, in electrons or fm.
    pub values: Vec<Vec<[f64; 2]>>,
    pub warnings: Vec<String>,
}

/// The same as those of a calculated pattern, for its reference line.
pub fn amplitudes(setup: &Setup, phase: &str, s: &[f64]) -> Result<Amplitudes, EngineError> {
    let own = (setup.phases.iter())
        .find(|own| own.name == phase)
        .ok_or_else(|| unsupported(format!("no phase is named {phase}")))?;
    if own.intensities.is_some() || own.sites().is_empty() {
        return Err(unsupported(format!("{phase} has no atoms that scatter")));
    }
    let model = PhaseModel::new(own, setup)?;
    let reference = model.set.first().copied().unwrap_or(0);
    let batch = model.amplitudes(s, &model.anomalous[reference])?;
    let parts = batch.real.iter().zip(&batch.imag);
    let parts: Vec<[f64; 2]> = parts.map(|(&real, &imaginary)| [real, imaginary]).collect();
    Ok(Amplitudes {
        values: parts.chunks(batch.site_count).map(<[_]>::to_vec).collect(),
        warnings: model.warnings,
    })
}

impl PhaseModel {
    /// With one of the sets of f′ and f″. The only place where these meet the form factors.
    pub(super) fn amplitudes(
        &self,
        s: &[f64],
        anomalous: &[[f64; 2]],
    ) -> Result<ScatteringBatch, EngineError> {
        let mut batch = self.scattering.evaluate(s)?;
        let sites = anomalous.len();
        let rows = (batch.real.chunks_mut(sites)).zip(batch.imag.chunks_mut(sites));
        for (real, imaginary) in rows {
            for ((f, g), [f1, f2]) in real.iter_mut().zip(imaginary).zip(anomalous) {
                *f += f1;
                *g += f2;
            }
        }
        Ok(batch)
    }
}

/// The intensities of one pattern among the unknowns of a fit.
pub(crate) struct Areas<'a> {
    values: &'a [f64],
    columns: &'a [Column],
    /// Row and column of the covariance; `None` for one held at zero.
    rows: Vec<Option<usize>>,
    covariance: &'a [f64],
    size: usize,
    sigma: &'a [f64],
    unit: f64,
}

impl<'a> Areas<'a> {
    /// `unit` is what the covariance is multiplied with.
    pub fn new<T>(fit: &'a Fit<T>, first: usize, sigma: &'a [f64], unit: f64) -> Self {
        let mut rows = vec![None; fit.values.len()];
        for (row, &unknown) in fit.active.iter().enumerate() {
            rows[unknown] = Some(row);
        }
        Self {
            values: &fit.values[first..],
            columns: &fit.point.columns[first..],
            rows: rows.split_off(first),
            covariance: &fit.covariance,
            size: fit.active.len(),
            sigma,
            unit,
        }
    }

    fn covariance(&self, i: usize, j: usize) -> Option<f64> {
        if self.covariance.is_empty() {
            return None;
        }
        match (self.rows[i], self.rows[j]) {
            (Some(a), Some(b)) => Some(self.unit * self.covariance[a * self.size + b]),
            (None, None) if i == j => {
                let column = &self.columns[i];
                let slopes = column.values.iter().zip(&self.sigma[column.start..]);
                let weight: f64 = slopes.map(|(slope, sigma)| (slope / sigma).powi(2)).sum();
                (weight > 0.0).then(|| self.unit / weight)
            }
            _ => None,
        }
    }
}

impl Model<'_> {
    pub(crate) fn extracted(
        &self,
        params: &Params,
        areas: &Areas,
    ) -> Result<Vec<Extracted>, EngineError> {
        let at = self.values(params)?;
        let reference = self.lines(params)?[0];
        let mut found = Vec::new();
        let mut numbers = Vec::new();
        for (p, phase) in self.phases.iter().enumerate() {
            let cell = self.cell(p, params)?;
            let indices = self.indices(p, params)?;
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
            for (r, (&hkl, d)) in indices.iter().zip(d).enumerate() {
                let ray = self.ray(p, (hkl, self.kind(p, r)), cell, (0, reference), d);
                let Some(placed) = ray.and_then(|ray| self.place(ray, &at)) else {
                    continue;
                };
                let halves = self.fwhm(&self.shifted(&placed.ray, placed.position), &at)?;
                let number = phase.first + r;
                numbers.push(number);
                found.push(Extracted {
                    phase: self.setup.phases[p].name.clone(),
                    hkl,
                    multiplicity: phase.multiplicity[r],
                    position: placed.position,
                    width: 0.5 * (halves[0] + halves[1]),
                    area: areas.values[number],
                    esd: areas.covariance(number, number).map(f64::sqrt),
                    factor: phase.multiplicity[r] as f64
                        * self.terms.intensity(&placed.ray, &at.terms).value,
                    covariances: Vec::new(),
                });
            }
        }
        for i in 0..found.len() {
            let Some(esd) = found[i].esd else { continue };
            let others = (found.iter().enumerate()).filter(|(j, _)| *j != i);
            let others = others.filter_map(|(j, other)| {
                let both = areas.covariance(numbers[i], numbers[j])?;
                (both.abs() > CORRELATION * esd * other.esd?).then_some((j, both))
            });
            found[i].covariances = others.collect();
        }
        Ok(found)
    }
}
