//! What a structure solution needs of a pattern: the amplitudes its model scatters with, and the
//! intensities a Le Bail fit leaves.

use std::collections::HashMap;

use phasesmith_crystallography::ScatteringBatch;
use serde::{Deserialize, Serialize};

use super::shelled::Sums;
use super::{Atoms, Column, Intensities, Model, PhaseModel, spacing, value};
use crate::bragg::{Misfit, Observed, PhaseFit, Reflection};
use crate::fit::Fit;
use crate::model::{Params, Setup, Weighting};
use crate::{EngineError, unsupported};

/// Correlations below this are left out of [`Extracted::covariances`].
const CORRELATION: f64 = 1.0e-3;

/// A reflection of a Le Bail fit, as its reference line shows it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub esd: Option<f64>,
    /// The area is, up to the scale of the phase, this times |F|²: the multiplicity and the
    /// corrections that depend on the angle and the direction.
    pub factor: f64,
    /// With the others in the list, by their indices. Reflections that overlap share an area in
    /// proportions the pattern does not say, so that the esd of their sum is far below theirs.
    #[serde(skip)]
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
    if !own.shells.is_empty() {
        return Err(unsupported(format!(
            "{phase} has an atom that is a shell, which scatters differently in every direction"
        )));
    }
    let mut own = own.clone();
    own.lebail = false;
    let model = PhaseModel::new(&own, setup)?;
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

/// The width that every point stands for: the step to the nearer neighbour, since the farther one
/// may lie beyond an excluded region.
fn steps(x: &[f64]) -> impl Iterator<Item = f64> {
    let gap = |i: usize| x.get(i + 1).map(|next| next - x[i]);
    (0..x.len()).map(move |i| {
        let before = i.checked_sub(1).and_then(gap);
        let nearer = [before, gap(i)].into_iter().flatten();
        nearer.fold(f64::INFINITY, f64::min)
    })
}

impl Model<'_> {
    /// What a reflection has of `net`, in units of its intensity: every point divided in
    /// proportion to the `calculated` contributions. `None` without a point.
    pub(crate) fn share(column: &Column, net: &[f64], calculated: &[f64]) -> Option<f64> {
        let (mut shared, mut area) = (0.0, 0.0);
        let points = net.iter().zip(calculated).skip(column.start);
        for (v, (net, calculated)) in column.values.iter().zip(points) {
            if *calculated > 0.0 {
                shared += v * net / calculated;
            }
            area += v;
        }
        (area > 0.0).then(|| shared / area)
    }

    /// The σ of [`Self::share`] if `net` has these.
    fn share_esd(column: &Column, sigma: &[f64], calculated: &[f64]) -> Option<f64> {
        let (mut variance, mut area) = (0.0, 0.0);
        let points = sigma.iter().zip(calculated).skip(column.start);
        for (v, (sigma, calculated)) in column.values.iter().zip(points) {
            if *calculated > 0.0 {
                variance += (v * sigma / calculated).powi(2);
            }
            area += v;
        }
        (area > 0.0).then(|| variance.sqrt() / area)
    }

    /// `areas` are those of the extracted phases, which are not in the answer.
    pub(crate) fn observed(&self, params: &Params, areas: &[f64]) -> Result<Observed, EngineError> {
        if self.terms.list().is_some() {
            return Ok(Observed {
                reflections: Vec::new(),
                phases: Vec::new(),
            });
        }
        let whole = self.filtered(self.evaluate(params, &Intensities::Extracted(areas), &[])?);
        let above = |y: &[f64]| -> Vec<f64> {
            (y.iter().zip(&whole.background))
                .map(|(y, background)| y - background)
                .collect()
        };
        let data = &self.setup.data;
        let (net, calculated) = (above(&data.intensity), above(&whole.y));
        // Equal weights are no uncertainties.
        let known = data.sigma.is_some() || self.setup.weighting != Some(Weighting::Unit);
        let sigma = self.setup.sigma().filter(|_| known);
        let unit = vec![1.0; self.reflection_count()];
        let shapes = self.evaluate(params, &Intensities::All(&unit), &[])?;
        let steps: Vec<f64> = steps(&data.two_theta).collect();
        let at = self.values(params)?;
        let lines = self.lines(params)?;
        let all: f64 = self.shares(params)?.iter().sum();
        let mut found = Observed {
            reflections: Vec::new(),
            phases: Vec::new(),
        };
        let on_points = |column: &Column| {
            let widths = steps.iter().skip(column.start);
            let part: f64 = column.values.iter().zip(widths).map(|(v, w)| v * w).sum();
            (part / all).clamp(0.0, 1.0)
        };
        let (mut first, mut taken, mut everything) = (0, 0, 0.0);
        for (p, phase) in self.phases.iter().enumerate() {
            let shapes = &shapes.reflections[first..];
            first += phase.count();
            if phase.extracted {
                let areas = &areas[taken..][..phase.count()];
                taken += phase.count();
                let shares = areas.iter().zip(shapes).filter_map(|(area, column)| {
                    let share = Self::share(column, &net, &calculated)?;
                    Some(area * share * on_points(column))
                });
                everything += shares.sum::<f64>();
                continue;
            }
            let name = &self.setup.phases[p].name;
            let scale = value(params, &format!("{name}/scale"))?;
            let cell = self.cell(p, params)?;
            let indices = self.indices(p, params)?;
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
            let structures = self.structures(p, &d, params)?;
            let strengths = &structures[phase.set[0]].intensity;
            let factors = self.factors(p, &d, params)?;
            let [mut bragg, mut amplitudes, mut magnetic] = [Misfit::default(); 3];
            for (r, (&hkl, d)) in indices.iter().zip(d).enumerate() {
                let kind = self.kind(p, r);
                let ray = self.ray(p, (hkl, kind), cell, (0, lines[0]), d);
                let Some(placed) = ray.and_then(|ray| self.place(ray, &at)) else {
                    continue;
                };
                let factor = match phase.has_areas() {
                    true => 1.0,
                    false => {
                        let factor = self.terms.intensity(&placed.ray, &at.terms);
                        let arms = phase.arms.get(r).map_or(&[][..], Vec::as_slice);
                        let weak = self.extinguish(factor, &placed.ray, (r, arms), strengths, &at);
                        weak.factor.value
                    }
                };
                let area = scale * factor * strengths[r];
                let column = &shapes[r];
                let measured = on_points(column);
                let observed = Self::share(column, &net, &calculated).map(|share| area * share);
                if let Some(observed) = observed {
                    bragg.add(measured, observed, area);
                    if kind.magnetic {
                        magnetic.add(measured, observed, area);
                    }
                }
                let position = placed.position;
                let sample = self.terms.sample(&placed.ray, &at.terms);
                let theta = (0.5 * placed.ray.two_theta).to_radians();
                let wavelength = placed.ray.line.wavelength;
                let [size, strain] =
                    [sample.size, sample.strain].map(|own| own.breadth().map(f64::to_radians));
                let one = Reflection {
                    phase: name.clone(),
                    hkl,
                    multiplicity: phase.multiplicity[r],
                    magnetic: kind.magnetic,
                    d,
                    position,
                    width: self.arc(placed, &at)?.map(|arc| arc.mean()),
                    calculated: area,
                    squared: (!phase.has_areas())
                        .then(|| strengths[r] / phase.multiplicity[r] as f64),
                    factor: factors.get(r).copied(),
                    size: size.map(|breadth| wavelength / (breadth * theta.cos())),
                    strain: strain.map(|breadth| breadth / (4.0 * theta.tan())),
                    observed,
                    esd: (sigma.as_ref())
                        .and_then(|sigma| Self::share_esd(column, sigma, &calculated))
                        .map(|esd| area * esd),
                    measured,
                };
                if let (Some(o), Some(c)) = (one.squared_observed(), one.squared) {
                    amplitudes.add(measured, o.max(0.0).sqrt(), c.max(0.0).sqrt());
                }
                found.reflections.push(one);
            }
            everything += bragg.total;
            found.phases.push(PhaseFit {
                phase: name.clone(),
                bragg: bragg.ratio(),
                structure_factor: amplitudes.ratio(),
                magnetic: magnetic.ratio(),
                share: (bragg.total > 0.0).then_some(bragg.total),
            });
        }
        for own in &mut found.phases {
            own.share = own.share.map(|part| part / everything);
        }
        Ok(found)
    }

    /// [`Reflection::factor`] of the reflections of a phase that are no satellites.
    fn factors(&self, p: usize, d: &[f64], params: &Params) -> Result<Vec<[f64; 2]>, EngineError> {
        let phase = &self.phases[p];
        if phase.fixed.is_some() || phase.hkl.is_empty() {
            return Ok(Vec::new());
        }
        let s: Vec<f64> = d[..phase.hkl.len()].iter().map(|d| 0.5 / d).collect();
        let scattering = phase.amplitudes(&s, &phase.anomalous[phase.set[0]])?;
        let atoms = Atoms {
            xyz: &self.coordinates(p, params)?,
            occupancy: &self.site_values(p, params, "occ")?,
            displacements: &self.displacements(p, params)?,
        };
        // The real parts of the scattering factors alone make the mean of F(hkl) and the conjugate
        // of F(-h-k-l), which is the Fourier coefficient of the density.
        let sums = self.sums(p, &s, params, &atoms, &scattering)?;
        let factor = |sum: &Sums| [sum.value[0].re, sum.value[0].im];
        Ok(sums.iter().map(factor).collect())
    }

    /// The areas of the extracted phases among `found`, in the order of their reflections.
    pub(crate) fn areas(
        &self,
        found: &[Extracted],
        params: &Params,
    ) -> Result<Vec<f64>, EngineError> {
        let mut areas = Vec::new();
        for p in (0..self.phases.len()).filter(|&p| self.phases[p].extracted) {
            let name = &self.setup.phases[p].name;
            let own = found.iter().filter(|own| own.phase == *name);
            // A propagation vector has moved since by rounding alone.
            let key = |hkl: [f64; 3]| hkl.map(|v| (v * 1.0e6).round() as i64);
            let own: HashMap<_, _> = own.map(|own| (key(own.hkl), own.area)).collect();
            let indices = self.indices(p, params)?;
            let known = indices.into_iter().map(|hkl| own.get(&key(hkl)));
            areas.extend(known.map(|area| area.copied().unwrap_or(0.0)));
        }
        Ok(areas)
    }

    pub(crate) fn extracted(
        &self,
        params: &Params,
        areas: &Areas,
    ) -> Result<Vec<Extracted>, EngineError> {
        let at = self.values(params)?;
        let reference = self.lines(params)?[0];
        let mut found = Vec::new();
        let mut numbers = Vec::new();
        let mut first = 0;
        for (p, phase) in self.phases.iter().enumerate() {
            if !phase.extracted {
                continue;
            }
            let own = first..;
            first += phase.count();
            let cell = self.cell(p, params)?;
            let indices = self.indices(p, params)?;
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
            for (number, (r, (&hkl, d))) in own.zip(indices.iter().zip(d).enumerate()) {
                let ray = self.ray(p, (hkl, self.kind(p, r)), cell, (0, reference), d);
                let Some(placed) = ray.and_then(|ray| self.place(ray, &at)) else {
                    continue;
                };
                let intensity = self.terms.beside_strength(&placed.ray, &at.terms).value;
                let Some(arc) = self.arc(placed, &at)? else {
                    continue;
                };
                numbers.push(number);
                found.push(Extracted {
                    phase: self.setup.phases[p].name.clone(),
                    hkl,
                    multiplicity: phase.multiplicity[r],
                    position: arc.position,
                    width: arc.mean(),
                    area: areas.values[number],
                    esd: areas.covariance(number, number).map(f64::sqrt),
                    factor: phase.multiplicity[r] as f64 * intensity,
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
