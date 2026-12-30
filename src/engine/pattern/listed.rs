//! The observations of an intensity list, or of flipping ratios, as those of single reflections.

use std::collections::HashMap;

use super::extracted::{mix, place};
use super::polarized::CHANNELS;
use super::*;
use crate::engine::bragg::{Kind, KindFit, Misfit, Reflection};
use crate::engine::list::IntensityList;
use crate::engine::model::Weighting;

/// Of the largest calculated intensity: what the symmetry forbids comes out as rounding.
pub(super) const NOTHING: f64 = 1.0e-12;

/// The spacings and the structures of every phase.
pub(super) type ByPhase = (Vec<Vec<f64>>, Vec<Shared<Vec<Structure>>>);

/// What the observations say of one reflection: Σ w x / Σ w over its measurements x with their
/// variances.
#[derive(Clone, Copy, Default)]
struct Mean {
    weight: f64,
    sum: f64,
    variance: f64,
}

impl Mean {
    fn add(&mut self, weight: f64, value: f64, variance: f64) {
        self.weight += weight;
        self.sum += weight * value;
        self.variance += weight * weight * variance;
    }

    fn value(&self) -> Option<f64> {
        (self.weight > 0.0).then_some(self.sum / self.weight)
    }

    fn esd(&self) -> Option<f64> {
        (self.weight > 0.0).then(|| self.variance.sqrt() / self.weight)
    }
}

/// The amplitude of the moments of one reflection, as flipping ratios have it.
pub(super) struct Flipped {
    pub hkl: [f64; 3],
    pub d: f64,
    /// In parts of that of the model; `None` where no amplitude gives the ratio.
    pub amplitude: Option<f64>,
    /// `None` without σ of the data.
    pub esd: Option<f64>,
}

impl Model<'_> {
    /// Reflections of phase `p` that are equal by its symmetry.
    fn groups(&self, p: usize, indices: &[[f64; 3]]) -> Vec<Vec<usize>> {
        let phase = &self.phases[p];
        let nuclear = phase.lattice.space_group().rotations();
        let magnetic = match &phase.waves {
            Some(Waves::Magnetic(own)) => &own.rotations,
            _ => nuclear,
        };
        let flips = self
            .terms
            .list()
            .is_some_and(|list| list.flipping.is_some());
        let mut groups: BTreeMap<_, Vec<usize>> = BTreeMap::new();
        for (r, q) in indices.iter().enumerate() {
            let is_main = r < phase.hkl.len();
            let rotations = if is_main && !flips { nuclear } else { magnetic };
            groups
                .entry((is_main, place(rotations, *q)))
                .or_default()
                .push(r);
        }
        groups.into_values().collect()
    }

    /// The observed intensities of the reflections of a list, the equivalents together: the share
    /// that each has of the calculated intensity of an observation is that of the observed one.
    /// `None` without a list, and nothing for flipping ratios, which are no intensities.
    pub(crate) fn listed(&self, params: &Params) -> Result<Option<Vec<Reflection>>, EngineError> {
        match self.terms.list() {
            None => return Ok(None),
            Some(list) if list.flipping.is_some() => return Ok(Some(Vec::new())),
            Some(_) => {}
        }
        let (spacings, structures) = self.of_list(params)?;
        let peaks = self.contributions(params, &spacings, &structures)?;
        let at = self.values(params)?;
        let data = &self.setup.data;
        let mut whole = vec![0.0; data.intensity.len()];
        for (&point, intensity) in peaks.point.iter().zip(&peaks.intensity) {
            whole[point] += intensity;
        }
        let least = NOTHING * whole.iter().copied().fold(0.0, f64::max);
        let sigma = self.known_sigma();

        let mut parts: BTreeMap<((usize, usize), usize), f64> = BTreeMap::new();
        for (n, &owner) in peaks.owner.iter().enumerate() {
            *parts.entry((owner, peaks.point[n])).or_default() += peaks.intensity[n];
        }
        let mut positions = HashMap::new();
        for (owner, position) in peaks.owner.iter().zip(&peaks.position) {
            positions.entry(*owner).or_insert(*position);
        }
        let mut found = Vec::new();
        for (p, phase) in self.phases.iter().enumerate() {
            let start = found.len();
            let indices = self.indices(p, params)?;
            let factors = self.factors(p, &spacings[p], params)?;
            let moments = self.magnetic_factors(p, &indices, params)?;
            let strengths = &structures[p][phase.set[0]].intensity;
            // The magnetic domains of a reflection follow each other and are one here.
            let domains = |r: usize| match self.domain(p, r) {
                None => 0..1,
                Some(_) => 0..self.terms.domains(p).len(),
            };
            for mut group in self.groups(p, &indices) {
                group.retain(|&r| self.domain(p, r).is_none_or(|domain| domain == 0));
                let (mut mean, mut intensity) = (Mean::default(), [0.0; 2]);
                for &r in &group {
                    for (_, i) in parts
                        .range(((p, r), 0)..=((p, r), usize::MAX))
                        .map(|(at, _)| at)
                    {
                        let own = domains(r).filter_map(|n| parts.get(&((p, r + n), *i)));
                        let own: f64 = own.sum();
                        if whole[*i] <= least {
                            continue;
                        }
                        let sigma = sigma.as_ref().map_or(1.0, |sigma| sigma[*i]);
                        let ratio = data.intensity[*i] / whole[*i];
                        mean.add((own / sigma).powi(2), ratio, (sigma / whole[*i]).powi(2));
                        intensity = [intensity[0] + own, intensity[1] + 1.0];
                    }
                }
                let r = group[0];
                let Some(&position) = positions.get(&(p, r)) else {
                    continue;
                };
                let calculated = intensity[0] / f64::max(intensity[1], 1.0);
                let each = |r: &usize| {
                    let own = domains(*r).map(|n| {
                        let one = Effect::constant(strengths[r + n], at.terms.len());
                        match self.domain(p, r + n) {
                            None => one.value,
                            Some(domain) => self.terms.of_domain(one, (p, domain), &at.terms).value,
                        }
                    });
                    own.sum::<f64>() / phase.multiplicity[*r] as f64
                };
                found.push(Reflection {
                    phase: self.setup.phases[p].name.clone(),
                    hkl: indices[r],
                    multiplicity: phase.multiplicity[r],
                    magnetic: self.kind(p, r).magnetic,
                    mixed: false,
                    d: spacings[p][r],
                    position,
                    width: None,
                    voigt: None,
                    calculated,
                    squared: (!phase.has_areas())
                        .then(|| group.iter().map(each).sum::<f64>() / group.len() as f64),
                    factor: factors.get(r).copied(),
                    moments: domains(r)
                        .filter_map(|n| moments.get(r + n).copied().flatten())
                        .collect(),
                    size: None,
                    strain: None,
                    observed: mean.value().map(|x| calculated * x),
                    esd: (sigma.as_ref())
                        .and_then(|_| mean.esd())
                        .map(|esd| calculated * esd),
                    measured: 1.0,
                });
            }
            mix(&mut found[start..], phase.lattice.space_group().rotations());
        }
        Ok(Some(found))
    }

    /// Nothing for flipping ratios, where the kinds interfere, and for a list of one kind.
    pub(super) fn kinds(&self, params: &Params) -> Result<Vec<KindFit>, EngineError> {
        let is_apart = |list: &IntensityList| list.flipping.is_none();
        if !self.terms.list().is_some_and(is_apart) {
            return Ok(Vec::new());
        }
        let (spacings, structures) = self.of_list(params)?;
        let peaks = self.contributions(params, &spacings, &structures)?;
        let data = &self.setup.data;
        let mut parts = vec![[0.0; 2]; data.intensity.len()];
        for ((&point, &(p, r)), intensity) in
            peaks.point.iter().zip(&peaks.owner).zip(&peaks.intensity)
        {
            parts[point][usize::from(self.kind(p, r).magnetic)] += intensity;
        }
        let whole = |[nuclear, magnetic]: [f64; 2]| nuclear + magnetic;
        let least = NOTHING * parts.iter().copied().map(whole).fold(0.0, f64::max);
        let sigma = self.known_sigma();
        let mut kinds: BTreeMap<Kind, Vec<usize>> = BTreeMap::new();
        for (point, own) in parts.iter().enumerate() {
            let kind = match own.map(|part| part > least) {
                [true, false] => Kind::Nuclear,
                [false, true] => Kind::Magnetic,
                [true, true] => Kind::Mixed,
                [false, false] => continue,
            };
            kinds.entry(kind).or_default().push(point);
        }
        if kinds.len() < 2 {
            return Ok(Vec::new());
        }
        let fits = kinds.into_iter().map(|(kind, points)| {
            let [mut squares, mut amplitudes] = [Misfit::default(); 2];
            let mut weighted = [0.0; 2];
            for &point in &points {
                let pair = [data.intensity[point], whole(parts[point])];
                squares.add(1.0, pair[0], pair[1]);
                let [o, c] = pair.map(|intensity| intensity.max(0.0).sqrt());
                amplitudes.add(1.0, o, c);
                if let Some(sigma) = &sigma {
                    weighted[0] += ((pair[0] - pair[1]) / sigma[point]).powi(2);
                    weighted[1] += (pair[0] / sigma[point]).powi(2);
                }
            }
            KindFit {
                kind,
                observations: points.len(),
                squares: squares.ratio(),
                weighted: (weighted[1] > 0.0).then(|| (weighted[0] / weighted[1]).sqrt()),
                amplitudes: amplitudes.ratio(),
            }
        });
        Ok(fits.collect())
    }

    pub(super) fn of_list(&self, params: &Params) -> Result<ByPhase, EngineError> {
        let (mut spacings, mut structures) = (Vec::new(), Vec::new());
        for p in 0..self.phases.len() {
            let d = self.spacings(p, params)?;
            structures.push(Shared::new(self.structures(p, &d, params, &[])?));
            spacings.push(d);
        }
        Ok((spacings, structures))
    }

    /// The amplitude, in parts of that of the model, at which the moments of phase `p` give the
    /// observed flipping ratios: of the two roots of the equation of second degree the one nearer
    /// to the model, then to the mean of the equivalents (Nathans et al., J. Phys. Chem. Solids 10 (1959) 138).
    pub(super) fn flipped(&self, p: usize, params: &Params) -> Result<Vec<Flipped>, EngineError> {
        let flipping = self.terms.list().and_then(|list| list.flipping.as_ref());
        let refuse = |why: &str| {
            let name = &self.setup.phases[p].name;
            unsupported(format!("no density of {name}: {why}"))
        };
        let flipping = flipping.ok_or_else(|| refuse("the data are no flipping ratios"))?;
        let domains = self.terms.domains(p);
        if domains.len() > 1 {
            return Err(refuse(
                "the ratios do not tell what each of its magnetic domains has in them",
            ));
        }
        if self
            .terms
            .list()
            .is_some_and(|list| list.kind == crate::engine::ListKind::Powder)
        {
            return Err(refuse("the ratios are of a powder"));
        }
        if !flipping.twin_fields.is_empty() {
            return Err(refuse(
                "the ratios do not tell what each of its twins has in them",
            ));
        }
        let (spacings, structures) = self.of_list(params)?;
        let now = self.waves(p, params)?;
        let wave = now.as_ref().and_then(Now::uniform);
        let (Some(now), Some(wave)) = (now, wave) else {
            return Err(refuse("it has no moments with k = 0"));
        };
        // The intensity of each channel for moments m times as large, as c₀ + c₁m + c₂m².
        let main = self.phases[p].hkl.len();
        let mut channels: Vec<[[f64; 3]; CHANNELS]> = Vec::with_capacity(main);
        for (r, &spacing) in spacings[p][..main].iter().enumerate() {
            let satellite = Satellite {
                hkl: self.phases[p].hkl[r],
                wave,
                order: 1,
                spacing,
                multiplicity: 1,
                domain: 0,
            };
            let (_, own) = (now.polarized(&satellite, &domains, flipping.field))
                .ok_or_else(|| refuse("the field has no direction in it"))?;
            let [up, turned, down, back] = [0, 1, 2, 3].map(|n| structures[p][n].intensity[r]);
            let square = own.along.norm_sqr();
            let nuclear = 0.5 * (up + down) - square;
            let cross = 0.5 * (up - down);
            channels.push([
                [nuclear, cross, square],
                [0.0, 0.0, turned],
                [nuclear, -cross, square],
                [0.0, 0.0, back],
            ]);
        }
        let peaks = self.contributions(params, &spacings, &structures)?;
        let data = &self.setup.data;
        let count = data.intensity.len();
        let mut whole = vec![0.0; 2 * count];
        // Of what goes with the amplitude, with the weakening that the model has there.
        let mut parts: BTreeMap<(usize, usize), [f64; 3]> = BTreeMap::new();
        for (n, &(phase, r)) in peaks.owner.iter().enumerate() {
            let point = peaks.point[n];
            whole[point] += peaks.intensity[n];
            // What λ/2 brings is too small a part of an intensity to tell an amplitude.
            let is_direct = (self.observed[point % count].iter())
                .any(|part| !part.is_half && part.component.phase == p && part.rows.contains(&r));
            if phase == p && r < main && is_direct {
                let factor = peaks.scale_of(n) * peaks.factor[n].value;
                let own = parts.entry((r, point)).or_default();
                for (sum, c) in own.iter_mut().zip(channels[r][peaks.set[n]]) {
                    *sum += factor * c;
                }
            }
        }
        let sigma = self.known_sigma();
        let indices = self.indices(p, params)?;
        let mut found = Vec::new();
        for group in self.groups(p, &indices[..main]) {
            let is_listed = |r: &usize| parts.range((*r, 0)..(*r + 1, 0)).next().is_some();
            if !group.iter().any(is_listed) {
                continue;
            }
            let near = |target: f64| {
                let mut mean = Mean::default();
                for &r in &group {
                    for i in 0..count {
                        let (Some(up), Some(down)) =
                            (parts.get(&(r, i)), parts.get(&(r, count + i)))
                        else {
                            continue;
                        };
                        let ratio = data.intensity[i];
                        let sigma = sigma.as_ref().map_or(1.0, |sigma| sigma[i]);
                        let rest =
                            |point: usize, own: &[f64; 3]| whole[point] - own.iter().sum::<f64>();
                        let mut c: [f64; 3] = std::array::from_fn(|n| up[n] - ratio * down[n]);
                        c[0] += rest(i, up) - ratio * rest(count + i, down);
                        let Some(m) = nearest_root(c, target) else {
                            continue;
                        };
                        // R = U/D, so that dm/dR = D / (U′ − R D′).
                        let slope = c[1] + 2.0 * c[2] * m;
                        let below =
                            whole[count + i] + down[1] * (m - 1.0) + down[2] * (m * m - 1.0);
                        if slope.abs() <= 1.0e-9 * below {
                            continue;
                        }
                        let variance = (sigma * below / slope).powi(2);
                        mean.add(variance.recip(), m, variance);
                    }
                }
                mean
            };
            // Near its extreme a ratio has two roots close to each other; the equivalents tell which.
            let mean = near(near(1.0).value().unwrap_or(1.0));
            found.push(Flipped {
                hkl: indices[group[0]],
                d: spacings[p][group[0]],
                amplitude: mean.value(),
                esd: sigma.as_ref().and_then(|_| mean.esd()),
            });
        }
        Ok(found)
    }

    pub(super) fn spacings(&self, p: usize, params: &Params) -> Result<Vec<f64>, EngineError> {
        let lattice = self.lattice_values(p, params)?;
        Ok(spacing(&self.phases[p], &lattice, &self.indices(p, params)?)?.0)
    }

    /// Equal weights are no uncertainties.
    pub(super) fn known_sigma(&self) -> Option<Vec<f64>> {
        let known =
            self.setup.data.sigma.is_some() || self.setup.weighting != Some(Weighting::Unit);
        self.setup.errors().filter(|_| known)
    }
}

/// Of c₀ + c₁m + c₂m².
fn nearest_root([c0, c1, c2]: [f64; 3], target: f64) -> Option<f64> {
    let size = c0.abs().max(c1.abs()).max(c2.abs());
    if c2.abs() <= 1.0e-12 * size {
        return (c1.abs() > 1.0e-12 * size).then_some(-c0 / c1);
    }
    let square = c1 * c1 - 4.0 * c2 * c0;
    // A double root that rounding takes away.
    let square = if square.abs() <= 1.0e-12 * c1 * c1 {
        0.0
    } else {
        square
    };
    if square < 0.0 {
        return None;
    }
    let q = -0.5 * (c1 + c1.signum() * square.sqrt());
    let roots = [q / c2, if q == 0.0 { 0.0 } else { c0 / q }];
    (roots.into_iter()).min_by(|a, b| (a - target).abs().total_cmp(&(b - target).abs()))
}
