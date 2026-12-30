//! What a structure solution needs of a pattern: the amplitudes its model scatters with, and the
//! intensities a Le Bail fit leaves.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::LN_2;

use serde::{Deserialize, Serialize};

use super::listed::NOTHING;
use super::shelled::Sums;
use super::{
    Atoms, Column, Evaluation, Intensities, Model, PhaseModel, Values, execution, listed, spacing,
    value,
};
use crate::engine::bragg::{Misfit, Observed, PhaseFit, Reflection};
use crate::engine::extraction::{Held, Overlap, Part, Tie, equivalents, is_same};
use crate::engine::fit::Fit;
use crate::engine::form_factors::SiteAmplitudes;
use crate::engine::model::{Params, Setup};
use crate::engine::modulated::Waves;
use crate::engine::shapes::Voigt;
use crate::engine::terms::{Effect, LeastMeasured, Ray, Widths};
use crate::engine::{EngineError, unsupported};

/// Correlations below this are left out of [`Extracted::covariances`].
const CORRELATION: f64 = 1.0e-3;

/// What tells the reflections of a list from each other: a propagation vector has moved since by
/// rounding alone.
pub(super) fn key(hkl: [f64; 3]) -> [i64; 3] {
    hkl.map(|v| (v * 1.0e6).round() as i64)
}

/// The same for all that these rotations and the opposite make equal.
pub(super) fn place(rotations: &[[[i32; 3]; 3]], q: [f64; 3]) -> [i64; 3] {
    let turned = rotations.iter().flat_map(|rotation| {
        let q: [f64; 3] =
            std::array::from_fn(|j| (0..3).map(|i| q[i] * f64::from(rotation[i][j])).sum());
        [q, q.map(|c| -c)]
    });
    let all = turned.map(|q| q.map(|c| (c * 1.0e5).round() as i64));
    all.max().unwrap_or_default()
}

/// Tells the reflections of one phase that have a nuclear and a magnetic one at their place, or at
/// one that `rotations` make equal, each with an intensity.
pub(super) fn mix(all: &mut [Reflection], rotations: &[[[i32; 3]; 3]]) {
    let key = |hkl: [f64; 3]| place(rotations, hkl);
    let least = NOTHING * all.iter().map(|own| own.calculated).fold(0.0, f64::max);
    let of = |magnetic: bool| -> HashSet<[i64; 3]> {
        (all.iter().filter(|own| own.magnetic == magnetic))
            .filter(|own| own.calculated > least)
            .map(|own| key(own.hkl))
            .collect()
    };
    let (nuclear, magnetic) = (of(false), of(true));
    for own in all {
        let place = key(own.hkl);
        own.mixed = nuclear.contains(&place) && magnetic.contains(&place);
    }
}

/// What gives a reflection its intensity, by the groups of the phase.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Cause {
    #[default]
    Nuclear,
    Magnetic,
    /// The data have the sum of the two alone.
    Both,
}

impl Cause {
    fn is_nuclear(&self) -> bool {
        *self == Self::Nuclear
    }
}

/// Number in [`Model::extracted_count`], phase, number in the phase.
type Numbers = [usize; 3];

/// A reflection of a Le Bail fit, as its reference line shows it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Extracted {
    pub phase: String,
    /// Whole numbers but for a satellite.
    pub hkl: [f64; 3],
    pub multiplicity: usize,
    #[serde(default, skip_serializing_if = "Cause::is_nuclear")]
    pub cause: Cause,
    /// On the axis of the pattern, as the FWHM is.
    pub position: f64,
    pub width: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub voigt: Option<Voigt>,
    pub area: f64,
    /// Of one held at zero it is that with everything else fixed; `None` when the fit has no
    /// covariance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub esd: Option<f64>,
    /// Held as [`crate::engine::Extraction`] says, so that it has no esd.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub held: bool,
    /// The area is, up to the scale of the phase, this times |F|²: the multiplicity and the
    /// corrections that depend on the angle and the direction.
    pub factor: f64,
    /// With the others in the list, by their indices. Reflections that overlap share an area in
    /// proportions the pattern does not say, so that the esd of their sum is far below theirs.
    #[serde(skip)]
    pub covariances: Vec<(usize, f64)>,
}

/// The esd of the sum of the areas of `members` in a list of one pattern. `None` too if all of them
/// were held.
#[must_use]
pub fn esd_of_sum(list: &[Extracted], members: &[usize]) -> Option<f64> {
    let members: Vec<usize> = (members.iter().copied())
        .filter(|&i| !list[i].held)
        .collect();
    if members.is_empty() {
        return None;
    }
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
    let batch = model.amplitudes((s, f64::INFINITY), &model.anomalous[reference])?;
    let parts = batch.real.iter().zip(&batch.imag);
    let parts: Vec<[f64; 2]> = parts.map(|(&real, &imaginary)| [real, imaginary]).collect();
    Ok(Amplitudes {
        values: parts.chunks(batch.site_count).map(<[_]>::to_vec).collect(),
        warnings: model.warnings,
    })
}

impl PhaseModel {
    /// With one of the sets of f′ and f″. The only place where these meet the form factors. `seen`
    /// is that of [`Model::last_peak`].
    pub(super) fn amplitudes(
        &self,
        (s, seen): (&[f64], f64),
        anomalous: &[[f64; 2]],
    ) -> Result<SiteAmplitudes, EngineError> {
        let mut batch = self.scattering.evaluate(s, seen)?;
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

/// Of the extracted phases of one pattern, by number of the reflection.
pub(crate) struct Division {
    /// The area of one that is no unknown.
    pub held: Vec<Option<f64>>,
    /// The areas that the partition starts from, in units of their mean.
    pub start: Vec<f64>,
    pub pairs: Vec<Pair>,
    pub warnings: Vec<String>,
}

/// Neighbours whose |F|² should be alike, as [`Overlap`] says.
pub(crate) struct Pair {
    /// With [`Extracted::factor`].
    pub members: [(usize, f64); 2],
    pub tie: Tie,
    /// Of [`Tie::Weight`], by how near they are; 1 for the other.
    pub share: f64,
}

/// Of the mean start. The partition only multiplies, so a reflection alone at its place would never
/// leave zero; beside another one this stays next to nothing.
const NO_START: f64 = 1.0e-6;

/// Difference of [`Pair::share`] that a fit does not have to follow.
const SAME_SHARE: f64 = 1.0e-3;

impl Division {
    /// Whether a fit with this one is also one with `other`, of the same reflections.
    pub fn serves(&self, other: &Self) -> bool {
        let shares = |own: &Self| -> BTreeMap<[usize; 2], f64> {
            let pairs = own.pairs.iter();
            pairs
                .map(|pair| (pair.members.map(|(i, _)| i), pair.share))
                .collect()
        };
        let [here, there] = [shares(self), shares(other)];
        let near = |pair| {
            let [a, b] = [&here, &there].map(|own| own.get(pair).copied().unwrap_or(0.0));
            (a - b).abs() < SAME_SHARE
        };
        self.held == other.held && here.keys().chain(there.keys()).all(near)
    }
}

/// The intensities of one pattern among the unknowns of a fit.
pub(crate) struct Areas<'a> {
    values: &'a [f64],
    /// Its unknown and the row of that in the covariance, which is `None` for one at its limit of
    /// zero. `None` for a reflection that is no unknown.
    unknowns: Vec<Option<(usize, Option<usize>)>>,
    columns: &'a [Column],
    covariance: &'a [f64],
    size: usize,
    sigma: &'a [f64],
    unit: f64,
}

impl<'a> Areas<'a> {
    /// `unit` is what the covariance is multiplied with.
    pub fn new<T>(
        fit: &'a Fit<T>,
        (values, unknowns): (&'a [f64], &[Option<usize>]),
        sigma: &'a [f64],
        unit: f64,
    ) -> Self {
        let mut rows = vec![None; fit.values.len()];
        for (row, &unknown) in fit.active.iter().enumerate() {
            rows[unknown] = Some(row);
        }
        let unknowns = unknowns.iter();
        Self {
            values,
            unknowns: (unknowns.map(|own| own.map(|i| (i, rows[i])))).collect(),
            columns: &fit.point.columns,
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
        let (one, other) = (self.unknowns[i]?, self.unknowns[j]?);
        match (one.1, other.1) {
            (Some(a), Some(b)) => Some(self.unit * self.covariance[a * self.size + b]),
            (None, None) if i == j => {
                let column = &self.columns[one.0];
                let slopes = column.values.iter().zip(&self.sigma[column.start..]);
                let weight: f64 = slopes.map(|(slope, sigma)| (slope / sigma).powi(2)).sum();
                (weight > 0.0).then_some(self.unit / weight)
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

/// A term that takes a reflection away gives it a factor just above zero.
const NO_FACTOR: f64 = 1.0e-100;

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
        (area > 0.0).then_some(shared / area)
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

    /// The profile of every reflection at an area of one, and how much of one lies on the points.
    fn on_points(
        &self,
        params: &Params,
    ) -> Result<(Evaluation, impl Fn(&Column) -> f64 + Sync + use<>), EngineError> {
        let unit = vec![1.0; self.reflection_count()];
        let shapes = self.evaluate(params, &Intensities::All(&unit), &[])?;
        let steps: Vec<f64> = steps(&self.setup.data.two_theta).collect();
        let all: f64 = self.shares(params)?.iter().sum();
        let on_points = move |column: &Column| {
            let widths = steps.iter().skip(column.start);
            let part: f64 = column.values.iter().zip(widths).map(|(v, w)| v * w).sum();
            (part / all).clamp(0.0, 1.0)
        };
        Ok((shapes, on_points))
    }

    /// How much of the profile of each of `found` lies on the points, 0 to 1. `None` for one that
    /// the pattern does not have.
    pub(crate) fn measured(
        &self,
        params: &Params,
        found: &[Extracted],
    ) -> Result<Vec<Option<f64>>, EngineError> {
        if found.is_empty() {
            return Ok(Vec::new());
        }
        let (shapes, on_points) = self.on_points(params)?;
        let columns = &shapes.reflections;
        let shares = execution().map_ordered(columns.len(), 2, |r| on_points(&columns[r]));
        let mut measured = HashMap::new();
        let mut first = 0;
        for (p, phase) in self.phases.iter().enumerate() {
            let own = &shares[first..];
            first += phase.count();
            if !phase.extracted {
                continue;
            }
            let name = self.setup.phases[p].name.as_str();
            for (hkl, share) in self.indices(p, params)?.into_iter().zip(own) {
                measured.insert((name, key(hkl)), *share);
            }
        }
        let of = |own: &Extracted| measured.get(&(own.phase.as_str(), key(own.hkl))).copied();
        Ok(found.iter().map(of).collect())
    }

    /// `areas` are those of the extracted phases, which are not in the answer.
    pub(crate) fn observed(&self, params: &Params, areas: &[f64]) -> Result<Observed, EngineError> {
        if !self.terms.has_peaks() {
            return Ok(Observed {
                reflections: Vec::new(),
                phases: Vec::new(),
                kinds: self.kinds(params)?,
            });
        }
        let whole = self.evaluate(params, &Intensities::Extracted(areas), &[])?;
        let whole = self.filtered(whole, params, &[])?;
        let above = |y: &[f64]| -> Vec<f64> {
            (y.iter().zip(&whole.background))
                .map(|(y, background)| y - background)
                .collect()
        };
        let data = &self.setup.data;
        let (net, calculated) = (above(&data.intensity), above(&whole.y));
        let sigma = self.known_sigma();
        let (shapes, on_points) = self.on_points(params)?;
        // How much lies on the points, the share of the data and its σ.
        let sums = execution().map_ordered(shapes.reflections.len(), 2, |r| {
            let column = &shapes.reflections[r];
            let esd = |sigma: &Vec<f64>| Self::share_esd(column, sigma, &calculated);
            (
                on_points(column),
                Self::share(column, &net, &calculated),
                sigma.as_ref().and_then(esd),
            )
        });
        let at = self.values(params)?;
        let lines = self.lines(params)?;
        let mut found = Observed {
            reflections: Vec::new(),
            phases: Vec::new(),
            kinds: Vec::new(),
        };
        let least = LeastMeasured::of(self.setup);
        let (mut first, mut taken, mut everything) = (0, 0, 0.0);
        for (p, phase) in self.phases.iter().enumerate() {
            let sums = &sums[first..];
            first += phase.count();
            if phase.extracted {
                let areas = &areas[taken..][..phase.count()];
                taken += phase.count();
                let shares = (areas.iter().zip(sums))
                    .filter_map(|(area, (measured, share, _))| Some(area * (*share)? * measured));
                everything += shares.sum::<f64>();
                continue;
            }
            let name = &self.setup.phases[p].name;
            let scale = value(params, &format!("{name}/scale"))?;
            if phase.stack.is_some() {
                let total = self.on_grid(p, params, |r| sums[r].0)?;
                everything += total;
                found.phases.push(PhaseFit {
                    phase: name.clone(),
                    bragg: None,
                    structure_factor: None,
                    nuclear: None,
                    magnetic: None,
                    purely_magnetic: None,
                    share: (total > 0.0).then_some(total),
                });
                continue;
            }
            let cell = self.cell(p, params)?;
            let indices = self.indices(p, params)?;
            let (d, _) = spacing(phase, &self.lattice_values(p, params)?, &indices)?;
            let structures = self.structures(p, &d, params, &[])?;
            let strengths = &structures[phase.set[0]].intensity;
            let factors = self.factors(p, &d, params)?;
            let moments = self.magnetic_factors(p, &indices, params)?;
            let [mut bragg, mut amplitudes] = [Misfit::default(); 2];
            let start = found.reflections.len();
            let mut total = 0.0;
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
                let (measured, share, esd) = sums[r];
                // A negative share of nothing is 0, not −0.
                let observed = share.map(|share| area * share + 0.0);
                total += observed.map_or(0.0, |observed| measured * observed);
                let counts = measured >= least;
                if let Some(observed) = observed.filter(|_| counts) {
                    bragg.add(measured, observed, area);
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
                    mixed: false,
                    d,
                    position,
                    voigt: self.voigt(&placed.ray, &at)?,
                    width: self.arc(placed, &at)?.map(|arc| arc.mean()),
                    calculated: area,
                    squared: (!phase.has_areas())
                        .then(|| strengths[r] / phase.multiplicity[r] as f64),
                    factor: factors.get(r).copied(),
                    moments: moments.get(r).copied().flatten().into_iter().collect(),
                    size: size.map(|breadth| wavelength / (breadth * theta.cos())),
                    strain: strain.map(|breadth| breadth / (4.0 * theta.tan())),
                    observed,
                    esd: esd.map(|esd| area * esd),
                    measured,
                };
                if let (true, Some(o), Some(c)) = (counts, one.squared_observed(), one.squared) {
                    amplitudes.add(measured, o.max(0.0).sqrt(), c.max(0.0).sqrt());
                }
                found.reflections.push(one);
            }
            everything += total;
            let own = &mut found.reflections[start..];
            mix(own, phase.lattice.space_group().rotations());
            let of = |wanted: fn(&Reflection) -> bool| {
                let mut misfit = Misfit::default();
                for own in own
                    .iter()
                    .filter(|own| own.measured >= least && wanted(own))
                {
                    if let Some(observed) = own.observed {
                        misfit.add(own.measured, observed, own.calculated);
                    }
                }
                misfit.ratio()
            };
            let magnetic = of(|own| own.magnetic);
            let is_mixed = own.iter().any(|own| own.mixed);
            found.phases.push(PhaseFit {
                phase: name.clone(),
                bragg: bragg.ratio(),
                structure_factor: amplitudes.ratio(),
                nuclear: magnetic.and_then(|_| of(|own| !own.magnetic)),
                magnetic,
                purely_magnetic: is_mixed
                    .then(|| of(|own| own.magnetic && !own.mixed))
                    .flatten(),
                share: (total > 0.0).then_some(total),
            });
        }
        for own in &mut found.phases {
            own.share = own.share.map(|part| part / everything);
        }
        Ok(found)
    }

    /// [`Reflection::factor`] of the reflections of a phase that are no satellites.
    pub(super) fn factors(
        &self,
        p: usize,
        d: &[f64],
        params: &Params,
    ) -> Result<Vec<[f64; 2]>, EngineError> {
        let phase = &self.phases[p];
        if phase.fixed.is_some() || phase.hkl.is_empty() {
            return Ok(Vec::new());
        }
        let s: Vec<f64> = d[..phase.hkl.len()].iter().map(|d| 0.5 / d).collect();
        let scattering = phase.amplitudes(
            (&s, self.last_peak(params)?),
            &phase.anomalous[phase.set[0]],
        )?;
        let atoms = Atoms {
            xyz: &self.coordinates(p, params)?,
            occupancy: &self.site_values(p, params, "occ")?,
            displacements: &self.displacements(p, params)?,
        };
        // The real parts of the scattering factors alone make the mean of F(hkl) and the conjugate
        // of F(-h-k-l), which is the Fourier coefficient of the density.
        let sums = self.sums(p, (&phase.hkl, &s), params, &atoms, &scattering)?;
        let factor = |sum: &Sums| match sum.value[0].norm() <= sum.terms.rounding() {
            true => [0.0; 2],
            false => [sum.value[0].re, sum.value[0].im],
        };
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
            let own: HashMap<_, _> = own.map(|own| (key(own.hkl), own.area)).collect();
            let indices = self.indices(p, params)?;
            let known = indices.into_iter().map(|hkl| own.get(&key(hkl)));
            areas.extend(known.map(|area| area.copied().unwrap_or(0.0)));
        }
        Ok(areas)
    }

    fn cause(&self, p: usize, r: usize) -> Cause {
        let phase = &self.phases[p];
        match (phase.hkl.get(r), &phase.waves) {
            (Some(hkl), _) if phase.joined.contains(hkl) => Cause::Both,
            (None, Some(Waves::Magnetic(_))) => Cause::Magnetic,
            (None, _) if self.kind(p, r).magnetic => Cause::Both,
            _ => Cause::Nuclear,
        }
    }

    /// The width that [`Tie::Weight`] counts in; next to 0 where the phase makes all of it.
    fn width_of_pattern(&self, ray: &Ray, at: &Values) -> f64 {
        let k = self.shape_of[ray.phase];
        let [variance, lorentzian, rise, fall] = self.terms.without_phase(ray, &at.terms);
        let widths = Widths {
            variance: Effect::constant(variance, 0),
            lorentzian: Effect::constant(lorentzian, 0),
            form: None,
        };
        let fwhm = self.shapes[k].fwhm(self.along(ray), &widths, &at.shapes[k]);
        let own = fwhm.map_or(0.0, |[low, high]| 0.5 * (low + high));
        let has_pulse = rise > 0.0 && fall > 0.0;
        own + if has_pulse {
            LN_2 * (rise.recip() + fall.recip())
        } else {
            0.0
        }
    }

    /// The reflections of the extracted phases that have a place, without their areas, and their
    /// [`Self::width_of_pattern`].
    fn outlines(&self, params: &Params) -> Result<Vec<(Numbers, Extracted, f64)>, EngineError> {
        let at = self.values(params)?;
        let reference = self.lines(params)?[0];
        let mut found = Vec::new();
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
                let of_pattern = self.width_of_pattern(&placed.ray, &at);
                let voigt = self.voigt(&placed.ray, &at)?;
                let Some(arc) = self.arc(placed, &at)? else {
                    continue;
                };
                let one = Extracted {
                    phase: self.setup.phases[p].name.clone(),
                    hkl,
                    multiplicity: phase.multiplicity[r],
                    cause: self.cause(p, r),
                    position: arc.position,
                    width: arc.mean(),
                    voigt,
                    area: 0.0,
                    esd: None,
                    held: false,
                    factor: phase.multiplicity[r] as f64 * intensity,
                    covariances: Vec::new(),
                };
                found.push(([number, p, r], one, of_pattern));
            }
        }
        Ok(found)
    }

    /// What a fit from `params` does with the intensities of the extracted phases.
    pub(crate) fn division(&self, params: &Params) -> Result<Division, EngineError> {
        let mut division = Division {
            held: vec![None; self.extracted_count()],
            start: vec![1.0; self.extracted_count()],
            pairs: Vec::new(),
            warnings: Vec::new(),
        };
        let phases = self.phases.iter().zip(&self.setup.phases);
        if !self.phases.iter().any(|own| own.extracted) {
            return Ok(division);
        }
        let mut placed = vec![Vec::new(); self.phases.len()];
        for ([number, p, r], one, of_pattern) in self.outlines(params)? {
            placed[p].push((number, r, one, of_pattern));
        }
        let mut first = 0;
        for (p, (own, phase)) in phases.enumerate().filter(|(_, (own, _))| own.extracted) {
            let numbers = first..first + own.count();
            first = numbers.end;
            let asked = &phase.extraction;
            let placed = &placed[p];
            let mut inside = vec![asked.region.is_none(); own.count()];
            if let Some([low, high]) = asked.region {
                for (_, r, one, _) in placed {
                    inside[*r] = (low..=high).contains(&one.position);
                }
            }
            for (r, inside) in inside.into_iter().enumerate() {
                let cause = self.cause(p, r);
                let main = cause != Cause::Magnetic && self.kind(p, r).satellite.is_none();
                let asked = match asked.only {
                    None => true,
                    Some(Part::Main) => main,
                    Some(Part::Satellites) => !main,
                    Some(Part::Magnetic) => cause != Cause::Nuclear,
                };
                if !(inside && asked) {
                    division.held[numbers.start + r] = Some(0.0);
                }
            }
            if !asked.listed.is_empty() {
                let group = own.lattice.space_group();
                let indices = self.indices(p, params)?;
                let mut open = vec![false; indices.len()];
                let mut absent = Vec::new();
                for &hkl in &asked.listed {
                    let images = equivalents(group, hkl);
                    let mut found = false;
                    // A magnetic reflection can have the indices of a nuclear one.
                    for (open, own) in open.iter_mut().zip(&indices) {
                        let same = is_same(&images, *own);
                        *open |= same;
                        found |= same;
                    }
                    if !found {
                        absent.push(hkl);
                    }
                }
                for (r, _) in open.iter().enumerate().filter(|(_, open)| !**open) {
                    division.held[numbers.start + r] = Some(0.0);
                }
                if !absent.is_empty() {
                    division.warnings.push(format!(
                        "{} of the {} reflections listed for the extraction of {} are not among \
                         those of the data: {}",
                        absent.len(),
                        asked.listed.len(),
                        phase.name,
                        listed(&absent)
                    ));
                }
            }
            // Nothing of these is in the pattern, whatever area they have.
            for (number, _, one, _) in placed {
                if one.factor < NO_FACTOR {
                    division.held[*number] = Some(0.0);
                }
            }
            for (given, what) in [(&asked.held, "held"), (&asked.start, "starting")] {
                let is_start = what == "starting";
                let (found, absent) = self.areas_of(p, params, given, is_start)?;
                if absent > 0 {
                    division.warnings.push(format!(
                        "{absent} of {} {what} intensities of {} belong to no reflection inside the \
                         data",
                        given.len(),
                        phase.name
                    ));
                }
                let mean = found.values().sum::<f64>() / found.len() as f64;
                for (r, area) in found {
                    let number = numbers.start + r;
                    if !is_start {
                        division.held[number] = Some(area);
                    } else if mean > 0.0 {
                        division.start[number] = (area / mean).max(NO_START);
                    }
                }
            }
            let empty = division.held[numbers].iter();
            let empty = empty.filter(|held| **held == Some(0.0)).count();
            if empty > 0 {
                division.warnings.push(format!(
                    "{empty} reflections of {} are held at no intensity",
                    phase.name
                ));
            }
            let Some(Overlap { within, tie }) = asked.overlap else {
                continue;
            };
            let mut open: Vec<_> = (placed.iter())
                .filter(|(number, _, one, _)| division.held[*number].is_none() && one.factor > 0.0)
                .collect();
            open.sort_by(|a, b| a.2.position.total_cmp(&b.2.position));
            let widths = open.iter().map(|(_, _, one, of_pattern)| match tie {
                Tie::Spread(_) => one.width,
                Tie::Weight(_) => *of_pattern,
            });
            let widths: Vec<f64> = widths.collect();
            let widest = widths.iter().copied().fold(0.0, f64::max);
            let farthest = within * widest;
            // What every line has at least, for the sake of the sampling alone.
            let least = (8.0 * LN_2 * super::variance_floor(self.setup)).sqrt();
            if matches!(tie, Tie::Weight(_)) && widths.len() > 1 && widest < 1.001 * least {
                division.warnings.push(format!(
                    "the pattern has no width without {}, in which a weight for overlaps counts: \
                     only reflections at one place are tied",
                    phase.name
                ));
            }
            for (k, (i, _, a, _)) in open.iter().enumerate() {
                let others = match tie {
                    Tie::Spread(_) => 1,
                    Tie::Weight(_) => usize::MAX,
                };
                let following = open.iter().zip(&widths).skip(k + 1).take(others);
                for ((j, _, b, _), width) in following {
                    let distance = b.position - a.position;
                    if distance >= farthest {
                        break;
                    }
                    let reach = within * 0.5 * (widths[k] + width);
                    if distance < reach {
                        division.pairs.push(Pair {
                            members: [(*i, a.factor), (*j, b.factor)],
                            tie,
                            share: match tie {
                                Tie::Spread(_) => 1.0,
                                Tie::Weight(_) => (1.0 - distance / reach).powi(2),
                            },
                        });
                    }
                }
            }
        }
        Ok(division)
    }

    /// The areas of `given` by the numbers of their reflections in a phase; how many have none.
    /// Equivalents add up or are refused.
    fn areas_of(
        &self,
        p: usize,
        params: &Params,
        given: &[Held],
        adds_up: bool,
    ) -> Result<(BTreeMap<usize, f64>, usize), EngineError> {
        let group = self.phases[p].lattice.space_group();
        let indices = self.indices(p, params)?;
        let mut found = BTreeMap::new();
        let mut absent = 0;
        for Held { hkl, area } in given {
            let images = equivalents(group, *hkl);
            let is = |own: &[f64; 3]| is_same(&images, *own);
            let Some(r) = indices.iter().position(is) else {
                absent += 1;
                continue;
            };
            let own = found.get(&r).copied();
            if own.is_some() && !adds_up {
                let [h, k, l] = hkl;
                let name = &self.setup.phases[p].name;
                return Err(unsupported(format!(
                    "{name}: extraction: {h} {k} {l} or an equivalent is held twice"
                )));
            }
            found.insert(r, own.unwrap_or(0.0) + area);
        }
        Ok((found, absent))
    }

    /// Those of the extracted reflections that have a place, by their numbers and without esds.
    pub(crate) fn placed(
        &self,
        params: &Params,
        areas: &[f64],
        held: impl Fn(usize) -> bool,
    ) -> Result<Vec<(usize, Extracted)>, EngineError> {
        let outlines = self.outlines(params)?.into_iter();
        let whole = outlines.map(|([number, ..], one, _)| {
            let whole = Extracted {
                area: areas[number],
                held: held(number),
                ..one
            };
            (number, whole)
        });
        Ok(whole.collect())
    }

    pub(crate) fn extracted(
        &self,
        params: &Params,
        areas: &Areas,
    ) -> Result<Vec<Extracted>, EngineError> {
        let held = |number: usize| areas.unknowns[number].is_none();
        let (numbers, mut found): (Vec<usize>, Vec<Extracted>) =
            (self.placed(params, areas.values, held)?.into_iter()).unzip();
        for (&number, one) in numbers.iter().zip(&mut found) {
            one.esd = areas.covariance(number, number).map(f64::sqrt);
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
