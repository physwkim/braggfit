//! A list of integrated intensities in the place of a pattern.

use std::collections::{BTreeSet, HashMap};
use std::sync::Arc as Shared;

use super::polarized::{CHANNELS, opposite, shares};
use super::{Arm, Model, Peaks, Structure, Weakened, listed, spacing, value};
use crate::engine::list::{Component, ListKind};
use crate::engine::model::Params;
use crate::engine::modulated::{Satellite, Waves};
use crate::engine::terms::{Effect, Widths};
use crate::engine::{EngineError, unsupported};

/// A [`Component`], with what the phase has for it.
#[derive(Clone, Debug)]
pub(super) struct Part {
    pub(super) component: Component,
    /// Of the nuclear or main reflection, and of the satellites that come with it.
    pub(super) rows: Vec<usize>,
    /// The nuclear reflection of the ray, where only a magnetic one at its place is listed: it
    /// has no part in the sum, but the ray is weakened by both.
    beside: Option<usize>,
    /// At the place of `component`, by λ/2.
    pub(super) is_half: bool,
    /// The rows are of hkl + k in the place of the opposite of a magnetic hkl - k, for which
    /// F⊥* × F⊥ has the other sign.
    is_opposite: bool,
}

/// The indices, the wave, the order, how often it counts, the bits of [`Component::partial`] and
/// the magnetic domain.
type Key = ([i32; 3], usize, i32, u32, [u64; 2], usize);

/// What a [`Part`] is made of before the number of main reflections is known.
struct Found {
    component: Component,
    rows: Vec<(usize, usize)>,
    beside: Option<(usize, usize)>,
    is_half: bool,
    is_opposite: bool,
}

impl Model<'_> {
    pub(crate) fn is_list(&self) -> bool {
        self.terms.list().is_some()
    }

    pub(crate) fn has_peaks(&self) -> bool {
        self.terms.has_peaks()
    }

    /// Of the cells, by phase.
    pub(crate) fn lattice_names(&self) -> impl Iterator<Item = &str> {
        let names = self.phases.iter().flat_map(|phase| &phase.lattice_names);
        names.map(String::as_str)
    }

    pub(super) fn with_observations(mut self, params: &Params) -> Result<Self, EngineError> {
        let Some(list) = self.terms.list().cloned() else {
            return Ok(self);
        };
        // The satellites of a phase come after its reflections, whose number the end tells.
        let mut found: Vec<[Vec<Key>; 2]> = vec![Default::default(); self.phases.len()];
        let mut places: Vec<[HashMap<Key, usize>; 2]> = vec![Default::default(); self.phases.len()];
        let mut row = |p: usize, kind: usize, key: Key| {
            let all = &mut found[p][kind];
            let place = places[p][kind].entry(key).or_insert_with(|| {
                all.push(key);
                all.len() - 1
            });
            (kind, *place)
        };
        let mut parts = Vec::new();
        for &number in &self.setup.data.two_theta {
            let mut own = Vec::new();
            for &component in list.components(number)? {
                let mut add = |of: &Component, is_half: bool| -> Result<(), EngineError> {
                    let mut keys = self.keys(of, list.kind, params)?;
                    if list.flipping.is_some() {
                        self.check_ratio(of, params)?;
                        // Both amplitudes are one line, with the structures of all domains.
                        let is_main = keys.iter().any(|(kind, _)| *kind == 0);
                        let still = (keys.iter()).find(|(kind, _)| is_main && *kind == 1);
                        match still.map(|(_, key)| key.1) {
                            // Those that the nuclei have alike differ in the moments.
                            Some(wave) if list.kind == ListKind::Powder => {
                                keys.retain(|(kind, key)| {
                                    *kind == 1 && key.1 == wave && key.5 == 0
                                });
                                for (kind, key) in &mut keys {
                                    (*kind, key.1, key.2) = (0, 0, 0);
                                }
                            }
                            _ => keys.retain(|(kind, key)| *kind == 0 || !is_main && key.5 == 0),
                        }
                    }
                    let rows = keys.into_iter().map(|(kind, key)| row(of.phase, kind, key));
                    let rows = rows.collect();
                    let beside = match self.nuclear_beside(of, params)? {
                        None => None,
                        Some(main) => (self.keys(&main, list.kind, params)?.into_iter())
                            .find(|(kind, _)| *kind == 0)
                            .map(|(kind, key)| row(main.phase, kind, key)),
                    };
                    own.push(Found {
                        component,
                        rows,
                        beside,
                        is_half,
                        is_opposite: of.satellite < 0,
                    });
                    Ok(())
                };
                add(&component, false)?;
                if !list.half_wavelength {
                    continue;
                }
                if let Some(twice) = self.twice(&component, params)? {
                    add(&twice, true)?;
                }
            }
            parts.push(own);
        }
        for (p, [nuclear, satellites]) in found.into_iter().enumerate() {
            let phase = &mut self.phases[p];
            let all = nuclear.iter().chain(&satellites);
            phase.multiplicity = all.map(|key| key.3 as usize).collect();
            phase.hkl = nuclear.iter().map(|key| key.0).collect();
            phase.partial = nuclear
                .iter()
                .map(|key| key.4.map(f64::from_bits))
                .collect();
            let satellites = satellites.into_iter();
            phase.satellites = satellites
                .map(|(hkl, wave, order, multiplicity, _, domain)| Satellite {
                    hkl,
                    wave,
                    order,
                    spacing: 0.0,
                    multiplicity,
                    domain,
                })
                .collect();
            if phase.waves.is_none() {
                let own = parts.iter().flatten();
                let own = own.filter(|found| found.component.phase == p && !found.is_half);
                let own: BTreeSet<_> = own.map(|found| found.component.hkl).collect();
                self.note_absent(p, &own)?;
            }
        }
        let phases = &self.phases;
        let part = |found: Found| {
            let main = phases[found.component.phase].hkl.len();
            let place = |(kind, place): (usize, usize)| kind * main + place;
            Part {
                component: found.component,
                rows: found.rows.into_iter().map(place).collect(),
                beside: found.beside.map(place),
                is_half: found.is_half,
                is_opposite: found.is_opposite,
            }
        };
        self.observed = (parts.into_iter())
            .map(|own| own.into_iter().map(part).collect())
            .collect();
        Ok(self)
    }

    /// (1/Å) of the first reflection of every point; empty without a list.
    pub(crate) fn sines_over_lambda(&self, params: &Params) -> Result<Vec<f64>, EngineError> {
        let mut d = Vec::new();
        for (p, phase) in self.phases.iter().enumerate() {
            let values = self.lattice_values(p, params)?;
            d.push(spacing(phase, &values, &self.indices(p, params)?)?.0);
        }
        let first = self.observed.iter().map(|parts| &parts[0]);
        Ok(first
            .map(|part| 0.5 / d[part.component.phase][part.rows[0]])
            .collect())
    }

    /// Of twice the indices of `component` and the wave: as a main reflection where these are whole,
    /// else as the satellite they are of; `None` where the phase has nothing there.
    fn twice(
        &self,
        component: &Component,
        params: &Params,
    ) -> Result<Option<Component>, EngineError> {
        let p = component.phase;
        let own = self.own(p, params)?;
        let hkl = component.hkl.map(|i| 2 * i);
        let of = |hkl, satellite| Component {
            hkl,
            satellite,
            ..*component
        };
        let number = component.satellite;
        Ok(match &self.phases[p].waves {
            _ if number == 0 => Some(of(hkl, 0)),
            Some(Waves::Modulated(_)) => {
                let own = self.setup.phases[p].modulated.as_ref();
                let own = own.expect("the waves are its");
                own.twice(number).map(|twice| of(hkl, twice))
            }
            Some(waves @ Waves::Magnetic(_)) => {
                let along = |n: i32| {
                    let wave = n.unsigned_abs() as usize - 1;
                    let along = waves.along(&satellite(wave, 1), &own);
                    along.map(|c| c * f64::from(n.signum()))
                };
                if number.unsigned_abs() as usize > waves.wave_count() {
                    return Ok(None);
                }
                let added = along(number).map(|c| 2.0 * c);
                let rest = |other: [f64; 3]| {
                    let rest: [f64; 3] = std::array::from_fn(|i| added[i] - other[i]);
                    let is_whole = rest.iter().all(|c| (c - c.round()).abs() < 1.0e-6);
                    is_whole.then(|| std::array::from_fn(|i| hkl[i] + rest[i].round() as i32))
                };
                let count = waves.wave_count() as i32;
                let mut others = (1..=count).flat_map(|n| [n, -n]);
                (rest([0.0; 3]).map(|hkl| of(hkl, 0)))
                    .or_else(|| others.find_map(|n| Some(of(rest(along(n))?, n))))
            }
            None => None,
        })
    }

    /// The main reflection at the place of a magnetic one that is listed without it. Where it matters
    /// for a ratio, `check_ratio` has refused it.
    fn nuclear_beside(
        &self,
        component: &Component,
        params: &Params,
    ) -> Result<Option<Component>, EngineError> {
        let is_ratio = (self.terms.list()).is_some_and(|list| list.flipping.is_some());
        match is_ratio {
            true => Ok(None),
            false => self.main_at(component, params),
        }
    }

    /// The two amplitudes at one place interfere, for which both have to be in one reflection.
    fn check_ratio(&self, component: &Component, params: &Params) -> Result<(), EngineError> {
        let Some(main) = self.main_at(component, params)? else {
            return Ok(());
        };
        let phase = &self.setup.phases[component.phase];
        let group = &phase.structure.space_group;
        if (group.is_systematically_absent(main.hkl)).map_err(crate::engine::upstream)? {
            return Ok(());
        }
        let ([h, k, l], [m, n, o]) = (component.hkl, main.hkl);
        Err(unsupported(format!(
            "{}: satellite {} of {h} {k} {l} has no flipping ratio of its own, since the nuclei have \
             {m} {n} {o} at the same place and the two interfere: give the propagation vector as \
             0 0 0 and list {m} {n} {o}",
            phase.name, component.satellite,
        )))
    }

    /// The main reflection at the place of a satellite of a phase with nuclei.
    fn main_at(
        &self,
        component: &Component,
        params: &Params,
    ) -> Result<Option<Component>, EngineError> {
        let (p, number) = (component.phase, component.satellite);
        let Some(waves @ Waves::Magnetic(_)) = &self.phases[p].waves else {
            return Ok(None);
        };
        if number == 0 || !waves.nuclear() {
            return Ok(None);
        }
        let wave = number.unsigned_abs() as usize - 1;
        let along = waves.along(&satellite(wave, number.signum()), &self.own(p, params)?);
        let is_whole = along.iter().all(|c| (c - c.round()).abs() < 1.0e-9);
        Ok(is_whole.then(|| Component {
            hkl: std::array::from_fn(|i| component.hkl[i] + along[i].round() as i32),
            satellite: 0,
            ..*component
        }))
    }

    fn note_absent(&mut self, p: usize, own: &BTreeSet<[i32; 3]>) -> Result<(), EngineError> {
        let group = &self.setup.phases[p].structure.space_group;
        let mut absent = BTreeSet::new();
        for &hkl in own {
            if group
                .is_systematically_absent(hkl)
                .map_err(crate::engine::upstream)?
            {
                absent.insert(hkl);
            }
        }
        if !absent.is_empty() {
            let indices: Vec<_> = absent.iter().map(|hkl| hkl.map(f64::from)).collect();
            self.phases[p].warnings.push(format!(
                "{}: the space group leaves nothing of {} of the listed reflections: {}",
                self.setup.phases[p].name,
                indices.len(),
                listed(&indices),
            ));
        }
        Ok(())
    }

    /// What a component is made of: whether each is a satellite, and which.
    fn keys(
        &self,
        component: &Component,
        kind: ListKind,
        params: &Params,
    ) -> Result<Vec<(usize, Key)>, EngineError> {
        let p = component.phase;
        let phase = &self.phases[p];
        let name = &self.setup.phases[p].name;
        let (hkl, number) = (component.hkl, component.satellite);
        let waves = phase.waves.as_ref();
        let refuse = |what: String| {
            let [h, k, l] = hkl;
            Err(unsupported(format!(
                "{name}: {h} {k} {l}, satellite {number}: {what}"
            )))
        };
        let own = self.own(p, params)?;
        // Adding zero takes the sign off a zero.
        let partial = component.partial.map(|part| (part + 0.0).to_bits());
        // A magnetic wave and whether it is hkl + k; or the order of a modulated structure.
        let (is_main, satellites): (bool, Vec<(usize, i32)>) = match waves {
            None if number != 0 => {
                return refuse("the phase has neither propagation vectors nor a modulation".into());
            }
            None => (true, Vec::new()),
            Some(Waves::Modulated(own)) if !own.has(number) => {
                return refuse("the phase has no satellite with this number".into());
            }
            Some(Waves::Modulated(_)) => (false, vec![(0, number)]),
            Some(waves @ Waves::Magnetic(_)) => {
                let still = |wave: &usize| {
                    let along = waves.along(&satellite(*wave, 1), &own);
                    along.iter().all(|c| c.abs() < 1.0e-9)
                };
                match number.unsigned_abs() as usize {
                    0 => (
                        waves.nuclear(),
                        (0..waves.wave_count())
                            .filter(still)
                            .map(|w| (w, 1))
                            .collect(),
                    ),
                    n if n > waves.wave_count() => {
                        return refuse(format!(
                            "the phase has {} propagation vectors",
                            waves.wave_count()
                        ));
                    }
                    n => (false, vec![(n - 1, number.signum())]),
                }
            }
        };
        let vector = |wave: usize, order: i32| match waves {
            None => [0.0; 3],
            Some(waves) => waves.along(&satellite(wave, order), &own),
        };
        let total = |wave: usize, order: i32| {
            let along = vector(wave, order);
            std::array::from_fn::<f64, 3, _>(|i| f64::from(hkl[i]) + along[i])
        };
        let first = satellites.first().map_or([0.0; 3], |&(w, o)| vector(w, o));
        if hkl == [0; 3] && first.iter().all(|c| c.abs() < 1.0e-9) {
            return refuse("this is the origin".into());
        }
        // A magnetic one stands for hkl + k; the opposite of hkl - k has the same intensity.
        let key = |hkl: [i32; 3], (wave, order): (usize, i32), count: u32| {
            let is_opposite = matches!(waves, Some(Waves::Magnetic(_))) && order < 0;
            match is_opposite {
                true => (hkl.map(|i| -i), wave, 1, count, [0; 2], 0),
                false => (hkl, wave, order, count, [0; 2], 0),
            }
        };
        // One after the other, in this order.
        let domains = self.terms.domains(p).len();
        let each = |own: ([i32; 3], usize, i32, u32, [u64; 2], usize)| {
            (0..domains).map(move |domain| (1, (own.0, own.1, own.2, own.3, own.4, domain)))
        };
        if let Some(count) = (component.multiplicity).or((kind == ListKind::Crystal).then_some(1)) {
            let main = is_main.then_some((0, (hkl, 0, 0, count, partial, 0)));
            let others = satellites
                .iter()
                .flat_map(|&own| each(key(hkl, own, count)));
            return Ok(main.into_iter().chain(others).collect());
        }
        let images = |q: [f64; 3]| {
            let rotations = phase.lattice.space_group().rotations();
            let turned = rotations.iter().flat_map(|r| {
                let q: [f64; 3] =
                    std::array::from_fn(|j| (0..3).map(|i| q[i] * f64::from(r[i][j])).sum());
                [q, q.map(|c| -c)]
            });
            let mut all: Vec<[f64; 3]> = Vec::new();
            for q in turned {
                let is_new = |own: &[f64; 3]| (0..3).any(|i| (own[i] - q[i]).abs() > 1.0e-6);
                if all.iter().all(is_new) {
                    all.push(q);
                }
            }
            all
        };
        let mut keys = Vec::new();
        if is_main {
            let own = images(hkl.map(f64::from)).len();
            keys.push((0, (hkl, 0, 0, own as u32, partial, 0)));
        }
        for (wave, order) in satellites {
            let orders = match waves {
                Some(Waves::Modulated(own)) => own.equivalent(order),
                _ => vec![order],
            };
            let along: Vec<_> = orders.iter().map(|&m| (m, vector(wave, m))).collect();
            let whole = |q: [f64; 3]| {
                along.iter().find_map(|(order, along)| {
                    let rest = std::array::from_fn::<f64, 3, _>(|i| q[i] - along[i]);
                    let near = rest.map(f64::round);
                    let is_whole = (0..3).all(|i| (rest[i] - near[i]).abs() < 1.0e-6);
                    is_whole.then(|| (near.map(|c| c as i32), *order))
                })
            };
            // Opposite ones are equal, and one of them is always hkl + order·k.
            let mut others = BTreeSet::new();
            let mut same = 0;
            for q in images(total(wave, order)) {
                let opposite = whole(q.map(|c| -c));
                if let Some(own) = whole(q) {
                    same += 1;
                    others.insert(own);
                } else if let Some(own) = opposite {
                    same += 1;
                    others.insert(own);
                }
            }
            // Where both of a pair are in, the set has each of them.
            let count = same / others.len() as u32;
            let own = |(hkl, order)| each(key(hkl, (wave, order), count));
            keys.extend(others.into_iter().flat_map(own));
        }
        Ok(keys)
    }

    /// Of a magnetic reflection of a phase.
    pub(super) fn domain(&self, p: usize, r: usize) -> Option<usize> {
        let phase = &self.phases[p];
        let place = r.checked_sub(phase.hkl.len())?;
        Some(phase.satellites[place].domain)
    }

    fn part_arms(&self, part: &Part, r: usize, indices: &[[f64; 3]]) -> Vec<Arm> {
        let phase = &self.phases[part.component.phase];
        let is_main = |&&r: &&usize| r < phase.hkl.len();
        let Some(main) = part.rows.iter().find(is_main).copied().or(part.beside) else {
            return Vec::new();
        };
        let arm = |share: f64, other: usize, of: usize| Arm {
            share,
            other: Some(other),
            hkl: indices[of],
            // The sum over them is the reflection that all have in common.
            domain: (r == main)
                .then(|| self.domain(part.component.phase, other))
                .flatten(),
        };
        if r != main {
            return vec![arm(1.0, main, r)];
        }
        let of = |r: usize| phase.multiplicity[r] as f64;
        let magnetic = part.rows.iter().filter(|&&r| r != main);
        let mut arms = magnetic
            .map(|&r| arm(of(r) / of(main), r, r))
            .collect::<Vec<_>>();
        Arm::complete(&mut arms, indices[main]);
        arms
    }

    /// Every part of every point as a line of its own, which is all in that point.
    pub(super) fn contributions(
        &self,
        params: &Params,
        d: &[Vec<f64>],
        structures: &[Shared<Vec<Structure>>],
    ) -> Result<Peaks, EngineError> {
        let mut peaks = Peaks::default();
        let at = self.values(params)?;
        let line = self.lines(params)?[0];
        let nothing = || Effect::constant(0.0, at.terms.len());
        let mut indices = Vec::new();
        let mut cells = Vec::new();
        for (p, phase) in self.setup.phases.iter().enumerate() {
            peaks
                .scale
                .push(value(params, &format!("{}/scale", phase.name))?);
            indices.push(self.indices(p, params)?);
            cells.push(self.cell(p, params)?);
        }
        let flipping = self.terms.list().and_then(|list| list.flipping.as_ref());
        let beams = match flipping {
            None => vec![None],
            Some(own) => vec![
                Some(own.polarization),
                Some(-own.polarization * own.flipper),
            ],
        };
        let count = self.observed.len();
        let points = (beams.iter().enumerate())
            .flat_map(|(state, &beam)| (0..count).map(move |point| (state, beam, point)));
        for (state, beam, point) in points {
            for part in &self.observed[point] {
                let p = part.component.phase;
                let sets: Vec<(usize, Option<usize>, f64)> = match beam {
                    // A phase without moments has one structure for all spins.
                    Some(polarization) if structures[p].len() > 1 => {
                        let domains = self.terms.domains(p).len();
                        let first = part.component.domain * domains;
                        let of_domain = |domain| {
                            let shares = shares(polarization).into_iter().enumerate();
                            shares.map(move |(channel, share)| {
                                let channel = match part.is_opposite {
                                    true => opposite(channel),
                                    false => channel,
                                };
                                let set = (first + domain) * CHANNELS + channel;
                                (set, Some(domain), share)
                            })
                        };
                        (0..domains).flat_map(of_domain).collect()
                    }
                    _ => vec![(self.phases[p].set[0], None, 1.0)],
                };
                for &r in &part.rows {
                    let (hkl, spacing) = (indices[p][r], d[p][r]);
                    let kind = self.kind(p, r);
                    let mut line = line;
                    let mut transmission = 1.0;
                    if let Some(own) = part.component.beam {
                        line.wavelength = own.wavelength;
                        transmission = own.transmission;
                    }
                    if part.is_half {
                        line.wavelength *= 0.5;
                    }
                    let ray = self.ray(p, (hkl, kind), cells[p], (0, line), spacing);
                    let Some(ray) = ray else {
                        return Err(unsupported(format!(
                            "{}: {} has no Bragg angle at {} Å, being {spacing:.4} Å apart",
                            self.setup.phases[p].name,
                            listed(&[hkl]),
                            line.wavelength,
                        )));
                    };
                    let factor = self.terms.intensity(&ray, &at.terms);
                    let arms = self.part_arms(part, r, &indices[p]);
                    for &(set, domain, share) in &sets {
                        let intensity = &structures[p][set].intensity;
                        let Weakened {
                            factor,
                            gain,
                            others,
                        } = self.extinguish(factor.clone(), &ray, (r, &arms), intensity, &at);
                        let factor = match domain.or_else(|| self.domain(p, r)) {
                            Some(domain) => (self.terms).of_domain(factor, (p, domain), &at.terms),
                            None => factor,
                        };
                        let factor = (self.terms)
                            .shared(factor, &part.component, part.is_half, &at.terms)
                            .scaled(share * transmission);
                        let tan = (0.5 * ray.two_theta).to_radians().tan();
                        peaks.point.push(state * count + point);
                        peaks.strength.push(intensity[r]);
                        peaks.gain.push(gain);
                        peaks.others.push(others);
                        peaks.set.push(set);
                        peaks.owner.push((p, r));
                        peaks
                            .d_bragg_d_spacing
                            .push((-2.0 * tan / spacing).to_degrees());
                        peaks.d_wave_d_spacing.push(0.0);
                        peaks.position.push(ray.two_theta);
                        peaks.shift.push(nothing());
                        peaks.widths.push(Widths {
                            variance: nothing(),
                            lorentzian: nothing(),
                            form: None,
                        });
                        peaks.ray.push(ray.clone());
                        let whole = factor.value * intensity[r];
                        peaks.factor.push(factor);
                        peaks.is_apart.push(self.terms.is_apart(&part.component));
                        let scale = peaks.scale_of(peaks.is_apart.len() - 1);
                        peaks.intensity.push(scale * whole);
                    }
                }
            }
        }
        Ok(peaks)
    }
}

pub(super) fn satellite(wave: usize, order: i32) -> Satellite {
    Satellite {
        hkl: [0; 3],
        wave,
        order,
        spacing: 0.0,
        multiplicity: 1,
        domain: 0,
    }
}

#[cfg(test)]
pub(super) mod tests {
    use std::path::Path;
    use std::sync::Arc;

    use super::super::tests::{
        check_params, directional, magnetic, modulated, modulated_twice, setup,
    };
    use crate::engine::model::{Phase, Setup};
    use crate::engine::pattern::Intensities;
    use crate::engine::terms::TermSpec;
    use crate::engine::{
        Anomalous, Capillary, Extinction, ExtinctionModel, IntensityList, Line, MagneticDomain,
        MagneticDomains, Params, Radiation, Sampling, calculate, initial_parameters,
    };

    use super::*;
    use crate::engine::OwnBeam;
    use crate::engine::pattern::vectors::MagneticFactor;

    const X_RAYS: Radiation = Radiation::XRay { polarization: 0.5 };

    fn single(hkl: [i32; 3]) -> Component {
        Component {
            hkl,
            ..Component::default()
        }
    }

    pub fn list(mut setup: Setup, kind: ListKind, observations: Vec<Vec<Component>>) -> Setup {
        setup.data = Arc::new(crate::io::Pattern {
            intensity: vec![100.0; observations.len()],
            two_theta: (1..=observations.len()).map(|n| n as f64).collect(),
            sigma: None,
        });
        setup.lines = vec![Line::sharp(1.3)];
        (setup.axial, setup.radius_mm, setup.shape) = (None, None, None);
        setup.background_terms = 0;
        setup.terms = vec![
            TermSpec::Intensities(IntensityList {
                kind,
                half_wavelength: false,
                domain_scales: false,
                weights: Vec::new(),
                flipping: None,
                observations: Arc::new(observations),
            })
            .build(&setup.phases)
            .unwrap(),
        ];
        setup
    }

    fn of(cif: &str, radiation: Radiation) -> Setup {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data");
        let mut setup = setup(Sampling::Point);
        setup.radiation = radiation;
        setup.phases = vec![Phase::from_cif("g", &path.join(cif)).unwrap()];
        setup.phases[0].anomalous = Anomalous {
            table: matches!(radiation, Radiation::XRay { .. }),
            ..Anomalous::default()
        };
        setup
    }

    pub fn some(satellites: &[i32]) -> Vec<Component> {
        let hkl = (0..60).map(|i| [i % 4 - 1, (i / 4) % 5 - 2, 1 + i / 20]);
        let hkl = hkl.step_by(satellites.len());
        hkl.flat_map(|hkl| {
            let own = satellites.iter();
            own.map(move |&satellite| Component {
                satellite,
                ..single(hkl)
            })
        })
        .collect()
    }

    fn with_extinction(mut setup: Setup, start: f64) -> Setup {
        let own = Extinction::new(0, &setup.phases[0], ExtinctionModel::Empirical, start);
        setup.terms.push(Arc::new(own));
        setup
    }

    fn check(setup: &Setup, set: &[(&str, f64)]) {
        let mut params = initial_parameters(setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 0.7;
        for &(name, value) in set {
            params.get_mut(name).unwrap().value = value;
        }
        check_params(setup, params, &Intensities::Structure, true, 1.0e-6);
    }

    fn twinned(components: Vec<Component>) -> Vec<Vec<Component>> {
        let other = |component: &Component| Component {
            hkl: [component.hkl[1], component.hkl[0], -component.hkl[2]],
            domain: 1,
            ..*component
        };
        (components.iter().enumerate())
            .map(|(i, component)| match i % 3 {
                0 => vec![*component],
                1 => vec![other(component)],
                _ => vec![*component, other(component)],
            })
            .collect()
    }

    #[test]
    fn derivatives_of_a_list_match_finite_differences() {
        for cif in ["general.cif", "oblique.cif"] {
            for radiation in [X_RAYS, Radiation::Neutron, Radiation::Electron] {
                let own = list(of(cif, radiation), ListKind::Crystal, twinned(some(&[0])));
                check(
                    &with_extinction(own, 0.02),
                    &[("g/twin2", 0.3), ("g/extinction", 0.02)],
                );
                let mut own = list(of(cif, radiation), ListKind::Powder, twinned(some(&[0])));
                own.terms.push(Arc::new(Capillary::new(0.6)));
                check(
                    &with_extinction(own, 0.02),
                    &[("g/twin2", 0.3), ("g/extinction", 0.02)],
                );
            }
        }
    }

    #[test]
    fn derivatives_by_the_scales_of_the_domains_match_finite_differences() {
        for half_wavelength in [false, true] {
            let own = of("general.cif", Radiation::Neutron);
            let mut setup = list(own, ListKind::Crystal, twinned(some(&[0])));
            let own = IntensityList {
                half_wavelength,
                domain_scales: true,
                weights: Vec::new(),
                ..IntensityList::of(&setup).unwrap()
            };
            setup.terms = vec![TermSpec::Intensities(own).build(&setup.phases).unwrap()];
            let mut set = vec![("g/scale2", 0.4), ("g/extinction", 0.02)];
            set.extend(half_wavelength.then_some((HALF, 0.05)));
            check(&with_extinction(setup, 0.02), &set);
        }
    }

    fn with_half_wavelength(mut setup: Setup) -> Setup {
        let mut own = IntensityList::of(&setup).unwrap();
        own.half_wavelength = true;
        let place = setup
            .terms
            .iter()
            .position(|term| matches!(term.spec(), Some(TermSpec::Intensities(_))));
        setup.terms[place.unwrap()] = TermSpec::Intensities(own).build(&setup.phases).unwrap();
        setup
    }

    const HALF: &str = "pattern/half_wavelength";

    fn with_partial(mut all: Vec<Vec<Component>>) -> Vec<Vec<Component>> {
        for (i, component) in all.iter_mut().flatten().enumerate() {
            let i = i as f64;
            component.partial = [20.0 * (1.3 * i).sin(), 15.0 * (0.7 * i).cos()];
        }
        all
    }

    #[test]
    fn derivatives_with_a_partial_structure_factor_match_finite_differences() {
        for radiation in [X_RAYS, Radiation::Neutron] {
            for cif in ["oblique.cif", "general.cif"] {
                let all = with_partial(twinned(some(&[0])));
                let own = list(of(cif, radiation), ListKind::Crystal, all);
                check(
                    &with_extinction(own, 0.02),
                    &[("g/twin2", 0.3), ("g/extinction", 0.02)],
                );
            }
        }
    }

    /// Those of atoms that the model does not have, against the whole structure.
    #[test]
    fn a_partial_structure_factor_stands_for_the_atoms_that_are_left_out() {
        for radiation in [X_RAYS, Radiation::Neutron] {
            let whole = of("oblique.cif", radiation);
            let all: Vec<_> = some(&[0]).into_iter().map(|own| vec![own]).collect();
            let sums = |setup: &Setup, all: &[Vec<Component>]| {
                let own = list(setup.clone(), ListKind::Crystal, all.to_vec());
                let mut params = initial_parameters(&own).unwrap();
                params.get_mut("g/scale").unwrap().value = 1.0;
                calculate(&own, &params).unwrap().calculated
            };
            let mut less = whole.clone();
            let left = less.phases[0].structure.sites.pop().unwrap();
            // |A + P|² for P = x and P = ix gives A of the atoms that are left out.
            let mut other = whole.clone();
            other.phases[0].structure.sites = vec![left];
            let with = |p: [f64; 2]| {
                let mut all = all.clone();
                all.iter_mut().flatten().for_each(|own| own.partial = p);
                sums(&other, &all)
            };
            let [none, real, imaginary] = [[0.0; 2], [3.0, 0.0], [0.0, 3.0]].map(with);
            let mut added = all.clone();
            for (i, own) in added.iter_mut().flatten().enumerate() {
                own.partial = [&real, &imaginary].map(|sum| (sum[i] - none[i] - 9.0) / 6.0);
            }
            let (found, wanted) = (sums(&less, &added), sums(&whole, &all));
            let largest = wanted.iter().copied().fold(0.0, f64::max);
            for (found, wanted) in found.iter().zip(&wanted) {
                let off = (found - wanted).abs();
                assert!(off < 1.0e-9 * largest, "{found} {wanted}");
            }
        }
    }

    #[test]
    fn derivatives_with_a_share_of_half_the_wavelength_match_finite_differences() {
        for radiation in [X_RAYS, Radiation::Neutron] {
            let own = of("oblique.cif", radiation);
            let own = list(own, ListKind::Crystal, twinned(some(&[0])));
            check(
                &with_extinction(with_half_wavelength(own), 0.02),
                &[("g/twin2", 0.3), ("g/extinction", 0.02), (HALF, 0.05)],
            );
        }
        for waves in [
            &[[0.5, 0.0, 0.5]][..],
            &[[0.13, 0.21, 0.0], [0.26, 0.42, 0.0]],
        ] {
            let own = directional(waves, true);
            let own = list(own, ListKind::Crystal, twinned(some(&[0, 1])));
            let twin = [("g/twin2", 0.3), (HALF, 0.05)];
            check(&with_half_wavelength(own), &twin);
        }
        let own = list(
            modulated(Radiation::Neutron),
            ListKind::Crystal,
            twinned(some(&[0, 1])),
        );
        let twin = [("g/twin2", 0.3), (HALF, 0.05)];
        check(&with_half_wavelength(own), &twin);
    }

    fn white(mut all: Vec<Vec<Component>>) -> Vec<Vec<Component>> {
        for (i, component) in all.iter_mut().flatten().enumerate() {
            component.beam = Some(OwnBeam {
                wavelength: 0.8 + 0.5 * (0.7 * i as f64).sin().abs(),
                transmission: 1.0 - 0.02 * (i % 7) as f64,
            });
        }
        all
    }

    #[test]
    fn derivatives_in_a_white_beam_match_finite_differences() {
        for cif in ["oblique.cif", "general.cif"] {
            let own = of(cif, Radiation::Neutron);
            let own = list(own, ListKind::Crystal, white(twinned(some(&[0]))));
            let twin = [("g/twin2", 0.3), ("g/extinction", 0.02)];
            check(&with_extinction(own, 0.02), &twin);
        }
        let own = of("oblique.cif", Radiation::Neutron);
        let own = list(own, ListKind::Crystal, white(twinned(some(&[0]))));
        let twin = [("g/twin2", 0.3), ("g/extinction", 0.02), (HALF, 0.05)];
        check(&with_extinction(with_half_wavelength(own), 0.02), &twin);
        let own = directional(&[[0.13, 0.21, 0.0]], true);
        let all = white(twinned(some(&[0, 1])));
        check(&list(own, ListKind::Crystal, all), &[("g/twin2", 0.3)]);
    }

    /// Against a list for each reflection, whose only line is the one it was measured with.
    #[test]
    fn a_white_beam_is_as_many_lists_with_a_line_each() {
        let all = white(some(&[0]).into_iter().map(|own| vec![own]).collect());
        let calculated = |all: Vec<Vec<Component>>, wavelength| {
            let own = of("general.cif", Radiation::Neutron);
            let mut own = with_extinction(list(own, ListKind::Crystal, all), 0.02);
            own.lines = vec![Line::sharp(wavelength)];
            let mut params = initial_parameters(&own).unwrap();
            params.get_mut("g/scale").unwrap().value = 1.0;
            params.get_mut("g/extinction").unwrap().value = 0.02;
            calculate(&own, &params).unwrap().calculated
        };
        let together = calculated(all.clone(), 1.3);
        let alone: Vec<f64> = (all.iter())
            .map(|own| {
                let beam = own[0].beam.unwrap();
                let one = calculated(vec![vec![single(own[0].hkl)]; 2], beam.wavelength);
                beam.transmission * one[0]
            })
            .collect();
        same(&together, &alone);
        let fixed = calculated(
            all.iter().map(|own| vec![single(own[0].hkl)]).collect(),
            1.3,
        );
        assert!((fixed.iter().zip(&alone)).any(|(a, b)| (a / b - 1.0).abs() > 0.05));
    }

    /// Against lists of the same crystal at λ and, with all indices doubled, at λ/2.
    #[test]
    fn half_the_wavelength_adds_the_reflection_at_twice_the_place() {
        let crystal = |components: Vec<Vec<Component>>, waves: Option<&[[f64; 3]]>| {
            let mut own = of("general.cif", Radiation::Neutron);
            if let Some(waves) = waves {
                own = directional(waves, true);
            }
            with_extinction(list(own, ListKind::Crystal, components), 0.02)
        };
        let calculated = |setup: &Setup| {
            let mut params = initial_parameters(setup).unwrap();
            params.get_mut("g/scale").unwrap().value = 1.0;
            params.get_mut("g/extinction").unwrap().value = 0.02;
            if let Some(half) = params.get_mut(HALF) {
                half.value = 0.05;
            }
            calculate(setup, &params).unwrap().calculated
        };
        // The reflections, and what is at twice their place.
        let one = |satellite: i32, by: fn([i32; 3]) -> Component| {
            let own = some(&[satellite]).into_iter();
            own.map(|c| (vec![c], vec![by(c.hkl.map(|i| 2 * i))]))
                .unzip()
        };
        let third = |[h, k, l]: [i32; 3]| Component {
            satellite: -1,
            ..single([h, k, l + 1])
        };
        type Lists = (Vec<Vec<Component>>, Vec<Vec<Component>>);
        let cases: [(Option<&[[f64; 3]]>, Lists); 4] = [
            (None, one(0, single)),
            (
                Some(&[[0.5, 0.0, 0.5]]),
                one(1, |[h, k, l]| single([h + 1, k, l + 1])),
            ),
            (Some(&[[0.0, 0.0, 1.0 / 3.0]]), one(1, third)),
            (Some(&[[0.0, 0.0, 1.0 / 3.0]]), one(0, single)),
        ];
        for (waves, (main, second)) in cases {
            let main = crystal(main, waves);
            let mut second = crystal(second, waves);
            second.lines = vec![Line::sharp(0.65)];
            let (first, second) = (calculated(&main), calculated(&second));
            let sum: Vec<f64> = (first.iter().zip(&second))
                .map(|(a, b)| a + 0.05 * b)
                .collect();
            assert!(second.iter().any(|value| *value > 1.0));
            same(&calculated(&with_half_wavelength(main)), &sum);
        }
        // In a white beam it is half of the wavelength of each reflection.
        let own = white(some(&[0]).into_iter().map(|c| vec![c]).collect());
        let mut twice = own.clone();
        for component in twice.iter_mut().flatten() {
            component.hkl = component.hkl.map(|i| 2 * i);
            component.beam.as_mut().unwrap().wavelength *= 0.5;
        }
        let (main, second) = (crystal(own, None), crystal(twice, None));
        let sum: Vec<f64> = (calculated(&main).iter().zip(&calculated(&second)))
            .map(|(a, b)| a + 0.05 * b)
            .collect();
        same(&calculated(&with_half_wavelength(main)), &sum);
        // Without a place in the phase there is nothing to add.
        let alone = crystal(
            some(&[1]).into_iter().map(|c| vec![c]).collect(),
            Some(&[[0.13, 0.21, 0.0]]),
        );
        same(
            &calculated(&with_half_wavelength(alone.clone())),
            &calculated(&alone),
        );
    }

    #[test]
    fn derivatives_of_an_extinction_by_direction_match_finite_differences() {
        for cif in ["general.cif", "oblique.cif"] {
            let mut own = list(of(cif, X_RAYS), ListKind::Crystal, twinned(some(&[0])));
            let term = Extinction::new(0, &own.phases[0], ExtinctionModel::Anisotropic, 0.02);
            own.terms.push(Arc::new(term));
            check(&own, &[("g/twin2", 0.3), ("g/extinction12", 2.0e-4)]);
        }
    }

    /// Equal in all directions it is the isotropic one.
    #[test]
    fn an_extinction_by_direction_starts_as_the_isotropic_one() {
        let of_model = |model| {
            let mut own = list(
                of("oblique.cif", X_RAYS),
                ListKind::Crystal,
                twinned(some(&[0])),
            );
            let term = Extinction::new(0, &own.phases[0], model, 0.02);
            own.terms.push(Arc::new(term));
            at_the_start(&own).1
        };
        same(
            &of_model(ExtinctionModel::Anisotropic),
            &of_model(ExtinctionModel::Empirical),
        );
    }

    #[test]
    fn derivatives_of_satellites_in_a_list_match_finite_differences() {
        let waves: [(&[[f64; 3]], &[i32]); 3] = [
            (&[[0.0; 3]], &[0]),
            (&[[0.5, 0.0, 0.5]], &[0, 1, -1]),
            (&[[0.13, 0.21, 0.0], [0.0, 0.0, 0.32]], &[0, 1, -1, 2, -2]),
        ];
        for kind in [ListKind::Crystal, ListKind::Powder] {
            for (waves, satellites) in waves {
                let components = some(satellites).into_iter().map(|c| vec![c]).collect();
                let own = list(directional(waves, true), kind, components);
                check(&with_extinction(own, 0.02), &[("g/extinction", 0.02)]);
            }
            for radiation in [Radiation::Neutron, X_RAYS] {
                let components = some(&[0, 1, -1, -2]).into_iter().map(|c| vec![c]).collect();
                check(&list(modulated(radiation), kind, components), &[]);
            }
            let components = some(&[0, 1, -2, 3, -4]).into_iter().map(|c| vec![c]);
            let twice = modulated_twice(Radiation::Neutron);
            check(&list(twice, kind, components.collect()), &[]);
        }
    }

    #[test]
    fn derivatives_of_flipping_ratios_match_finite_differences() {
        let components = some(&[0]).into_iter().map(|c| vec![c]).collect();
        let mut own = list(
            directional(&[[0.0; 3]], true),
            ListKind::Crystal,
            components,
        );
        let magnetic = own.phases[0].magnetic.as_mut().unwrap();
        let crate::engine::Moments::Atoms(atoms) = &mut magnetic.moments else {
            unreachable!()
        };
        atoms[0].multipoles = vec![crate::engine::Multipole::Integral(
            crate::engine::RadialTerm {
                weight: 1.0,
                order: 2,
                gaussians: [[3.0, 18.0], [4.0, 7.0], [1.2, 2.6]],
                constant: 0.002,
            },
        )];
        let own = as_ratios(own, BEAM.field);
        check(&own, &[]);
        check(&with_extinction(own, 0.02), &[("g/extinction", 0.02)]);
    }

    #[test]
    fn derivatives_of_flipping_ratios_of_satellites_match_finite_differences() {
        for (waves, satellites) in [
            (&[[0.5, 0.0, 0.5]][..], &[1][..]),
            (&[[0.13, 0.21, 0.0]], &[1, -1]),
            (&[[0.13, 0.21, 0.0], [0.0; 3]], &[0, 1, -1]),
        ] {
            let all: Vec<_> = some(satellites).into_iter().map(|c| vec![c]).collect();
            let own = list(directional(waves, true), ListKind::Crystal, all.clone());
            let own = with_domains(as_ratios(own, BEAM.field), &DOMAINS);
            check(&own, &SHARES);
            let set = [("g/extinction", 0.02), (HALF, 0.05)];
            let own = with_extinction(with_half_wavelength(own), 0.02);
            check(&own, &[&set[..], &SHARES].concat());
        }
        let all: Vec<_> = some(&[1, -1]).into_iter().map(|c| vec![c]).collect();
        let own = list(by_vectors(&[[0.13, 0.21, 0.0]]), ListKind::Crystal, all);
        check(&as_ratios(own, BEAM.field), &[]);
    }

    #[test]
    fn flipping_ratios_of_satellites_have_the_two_intensities_of_all_domains() {
        let all: Vec<_> = some(&[1, -1]).into_iter().map(|c| vec![c]).collect();
        let own = list(
            directional(&[[0.13, 0.21, 0.0]], true),
            ListKind::Crystal,
            all,
        );
        let first = 1.0 - SHARES.iter().map(|own| own.1).sum::<f64>();
        let mut crystals = vec![(first, own.clone())];
        for (domain, (_, share)) in DOMAINS.iter().zip(SHARES) {
            crystals.push((share, turned(&own, domain)));
        }
        let expected = by_crystals(&crystals, &[]);
        let together = as_ratios(with_domains(own, &DOMAINS), BEAM.field);
        same(&calculated(&together, &SHARES), &expected);
        assert!(expected.iter().any(|ratio| (ratio - 1.0).abs() > 0.05));
    }

    const BEAM: crate::engine::Flipping = crate::engine::Flipping {
        field: [1.0, -2.0, 1.0],
        polarization: 0.93,
        flipper: 0.96,
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
    };

    fn as_ratios(mut setup: Setup, field: [f64; 3]) -> Setup {
        let mut list = IntensityList::of(&setup).unwrap();
        list.flipping = Some(crate::engine::Flipping { field, ..BEAM });
        setup.terms[0] = TermSpec::Intensities(list).build(&setup.phases).unwrap();
        setup
    }

    /// The ratios of crystals side by side, the two intensities of each found from its ratio and
    /// from its intensity in a beam that is not polarized.
    fn by_crystals(crystals: &[(f64, Setup)], set: &[(&str, f64)]) -> Vec<f64> {
        let (up, down) = (BEAM.polarization, BEAM.polarization * BEAM.flipper);
        let mut sums = vec![[0.0; 2]; crystals[0].1.data.intensity.len()];
        for (share, own) in crystals {
            let means = calculated(own, set);
            let ratios = calculated(&as_ratios(own.clone(), BEAM.field), set);
            for ((sum, mean), ratio) in sums.iter_mut().zip(means).zip(ratios) {
                let part = mean * (ratio - 1.0) / (up + ratio * down);
                sum[0] += share * (mean + up * part);
                sum[1] += share * (mean - down * part);
            }
        }
        sums.iter().map(|[up, down]| up / down).collect()
    }

    #[test]
    fn flipping_ratios_have_the_two_intensities_of_all_domains() {
        let of = |a, b, c| MagneticDomain {
            rotation: [[a, 0, 0], [0, b, 0], [0, 0, c]],
            ..DOMAINS[0]
        };
        let improper = [of(-1, -1, -1), of(-1, 1, 1), of(1, -1, 1), of(1, 1, -1)];
        let all: Vec<_> = some(&[0]).into_iter().map(|c| vec![c]).collect();
        let own = list(directional(&[[0.0; 3]], true), ListKind::Crystal, all);
        for domains in [DOMAINS, improper] {
            let first = 1.0 - SHARES.iter().map(|own| own.1).sum::<f64>();
            let mut crystals = vec![(first, own.clone())];
            for (domain, (_, share)) in domains.iter().zip(SHARES) {
                crystals.push((share, turned(&own, domain)));
            }
            let expected = by_crystals(&crystals, &[]);
            let together = with_domains(own.clone(), &domains);
            let found = calculated(&as_ratios(together, BEAM.field), &SHARES);
            same(&found, &expected);
            let alone = calculated(&as_ratios(own.clone(), BEAM.field), &[]);
            assert!(found.iter().zip(&alone).any(|(a, b)| (a - b).abs() > 0.01));
        }
    }

    /// Moments along one line, half of them the other way round, have no interference left.
    #[test]
    fn opposite_domains_of_equal_shares_do_not_turn_with_the_flipper() {
        // Moments along c alone leave nothing of 0 0 l with l odd, as the nuclei do.
        let is_there = |c: &Component| c.hkl[..2] != [0, 0] || c.hkl[2] % 2 == 0;
        let all = some(&[0]).into_iter().filter(is_there);
        let all: Vec<_> = all.map(|c| vec![c]).collect();
        let mut own = list(directional(&[[0.0; 3]], true), ListKind::Crystal, all);
        let magnetic = own.phases[0].magnetic.as_mut().unwrap();
        let crate::engine::Moments::Atoms(atoms) = &mut magnetic.moments else {
            unreachable!()
        };
        (atoms.iter_mut()).for_each(|atom| atom.moments[0].real = [0.0, 0.0, 1.4]);
        let opposite = MagneticDomain {
            rotation: [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
            ..DOMAINS[0]
        };
        let own = as_ratios(with_domains(own, &[opposite]), BEAM.field);
        let ratios = |share| calculated(&own, &[("g/domain2", share)]);
        let far = |ratios: &[f64]| ratios.iter().map(|r| (r - 1.0).abs()).fold(0.0, f64::max);
        assert!(far(&ratios(0.5)) < 1.0e-12);
        assert!(far(&ratios(0.2)) > 0.05);
    }

    /// P 2₁2₁2₁ allows every change of the signs of the coordinates.
    #[test]
    fn domains_of_flipping_ratios_can_be_turned_crystals() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
        let text = std::fs::read_to_string(path).unwrap();
        for signs in [[1, -1, -1], [-1, -1, 1], [-1, -1, -1], [1, 1, -1]] {
            let domain = MagneticDomain {
                rotation: std::array::from_fn(|i| {
                    std::array::from_fn(|j| if i == j { signs[i] } else { 0 })
                }),
                ..DOMAINS[0]
            };
            let place = |line: &str| {
                let mut words: Vec<String> = line.split_whitespace().map(str::to_owned).collect();
                if ["Pb1", "S1", "O1"].contains(&words.first().map_or("", |word| word)) {
                    for (word, sign) in words[2..5].iter_mut().zip(signs) {
                        *word = (f64::from(sign) * word.parse::<f64>().unwrap()).to_string();
                    }
                }
                words.join(" ") + "\n"
            };
            let all: Vec<_> = some(&[0]).into_iter().map(|c| vec![c]).collect();
            let own = |cif: String| {
                let mut own = directional(&[[0.0; 3]], true);
                let mut phase = Phase::from_cif_text("g", cif.into()).unwrap();
                phase.set_anisotropic(|label| label == "Pb1").unwrap();
                phase.magnetic = own.phases[0].magnetic.take();
                own.phases[0] = phase;
                list(own, ListKind::Crystal, all.clone())
            };
            let first = own(text.clone());
            let other = turned(&own(text.lines().map(place).collect()), &domain);
            let expected = by_crystals(&[(0.7, first.clone()), (0.3, other)], &[]);
            let domain = MagneticDomain {
                turns_atoms: true,
                ..domain
            };
            let own = as_ratios(with_domains(first, &[domain]), BEAM.field);
            same(&calculated(&own, &[("g/domain2", 0.3)]), &expected);
            check(&own, &[("g/domain2", 0.3)]);
        }
    }

    #[test]
    fn derivatives_of_flipping_ratios_of_domains_match_finite_differences() {
        let all: Vec<_> = some(&[0]).into_iter().map(|c| vec![c]).collect();
        let own = list(directional(&[[0.0; 3]], true), ListKind::Crystal, all);
        let with_atoms = MagneticDomain {
            turns_atoms: true,
            ..DOMAINS[0]
        };
        let domains = [&DOMAINS[..], &[with_atoms]].concat();
        let shares = [&SHARES[..], &[("g/domain6", 0.12)]].concat();
        let own = with_domains(with_half_wavelength(as_ratios(own, BEAM.field)), &domains);
        let set = [("g/extinction", 0.02), (HALF, 0.05)];
        check(&own, &[&set[1..], &shares].concat());
        check(&with_extinction(own, 0.02), &[&set[..], &shares].concat());
    }

    #[test]
    fn derivatives_of_flipping_ratios_of_twins_match_finite_differences() {
        for (waves, satellites) in [
            (&[[0.0; 3]][..], &[0][..]),
            (&[[0.13, 0.21, 0.0], [0.0; 3]], &[0, 1, -1]),
        ] {
            for (domain_scales, name) in [(false, "g/twin2"), (true, "g/scale2")] {
                let own = directional(waves, true);
                let own = list(own, ListKind::Crystal, twinned(some(satellites)));
                let mut list = IntensityList::of(&own).unwrap();
                list.domain_scales = domain_scales;
                list.flipping = Some(crate::engine::Flipping {
                    twin_fields: vec![[0.3, 1.0, 0.8]],
                    ..BEAM
                });
                let mut own = with_domains(own, &DOMAINS);
                own.terms[0] = TermSpec::Intensities(list).build(&own.phases).unwrap();
                let own = with_extinction(with_half_wavelength(own), 0.02);
                let set = [(name, 0.3), ("g/extinction", 0.02), (HALF, 0.05)];
                check(&own, &[&set[..], &SHARES].concat());
            }
        }
    }

    fn of_powder(own: Setup, domain_scales: bool, twin_fields: Vec<[f64; 3]>) -> Setup {
        let mut own = own;
        let mut list = IntensityList::of(&own).unwrap();
        list.domain_scales = domain_scales;
        list.flipping = Some(crate::engine::Flipping {
            twin_fields,
            angle: Some(60.0),
            ..BEAM
        });
        own.terms[0] = TermSpec::Intensities(list).build(&own.phases).unwrap();
        own
    }

    #[test]
    fn a_flipping_ratio_of_a_powder_line_has_all_its_reflections() {
        let hkls: Vec<_> = some(&[0]).into_iter().step_by(7).collect();
        let whole = hkls.iter().map(|&own| vec![own]).collect();
        let apart = hkls.iter().map(|own| {
            let signs = (0..8).map(|n| [n & 1, n >> 1 & 1, n >> 2].map(|bit| 1 - 2 * bit));
            let turned = signs.map(|sign| std::array::from_fn(|i| sign[i] * own.hkl[i]));
            let distinct: std::collections::BTreeSet<[i32; 3]> = turned.collect();
            let each = distinct.into_iter().map(|hkl| Component {
                multiplicity: Some(1),
                ..single(hkl)
            });
            each.collect()
        });
        let [whole, apart] = [whole, apart.collect()].map(|all| {
            let own = list(directional(&[[0.0; 3]], true), ListKind::Powder, all);
            calculated(&of_powder(own, false, Vec::new()), &[])
        });
        same(&whole, &apart);
        assert!(whole.iter().any(|ratio| (ratio - 1.0).abs() > 0.05));
    }

    #[test]
    fn derivatives_of_flipping_ratios_of_a_powder_match_finite_differences() {
        for (waves, satellites) in [
            (&[[0.0; 3]][..], &[0][..]),
            (&[[0.13, 0.21, 0.0], [0.0; 3]], &[0, 1]),
        ] {
            for (domain_scales, name) in [(false, "g/twin2"), (true, "g/scale2")] {
                let own = directional(waves, true);
                let own = list(own, ListKind::Powder, twinned(some(satellites)));
                let own = of_powder(own, domain_scales, vec![[0.3, 1.0, 0.8]]);
                let own = with_extinction(with_domains(own, &DOMAINS), 0.02);
                let set = [(name, 0.3), ("g/extinction", 0.02)];
                check(&own, &[&set[..], &SHARES].concat());
            }
        }
    }

    #[test]
    fn flipping_ratios_refuse_what_a_turned_crystal_leaves_open() {
        let with = |domains: &[MagneticDomain]| {
            let all = some(&[0]).into_iter().map(|own| vec![own]).collect();
            let own = list(directional(&[[0.0; 3]], true), ListKind::Crystal, all);
            let mut own = with_domains(own, domains);
            let mut list = IntensityList::of(&own).unwrap();
            for component in Arc::make_mut(&mut list.observations).iter_mut().flatten() {
                component.partial = [1.0, 0.0];
            }
            list.flipping = Some(crate::engine::Flipping {
                listed_nuclei: true,
                ..BEAM
            });
            own.terms[0] = TermSpec::Intensities(list).build(&own.phases).unwrap();
            Model::new(&own).err().map(|refused| refused.to_string())
        };
        assert_eq!(with(&DOMAINS), None);
        let refused = with(&[MagneticDomain {
            turns_atoms: true,
            ..DOMAINS[0]
        }]);
        assert!(refused.unwrap().contains("turns the atoms"));
    }

    /// Extinction weakens both parts of a ray alike, so that it leaves the share of the magnetic one
    /// as it is.
    #[test]
    fn a_magnetic_part_listed_alone_is_weakened_by_the_whole_ray() {
        for kind in [ListKind::Crystal, ListKind::Powder] {
            let sums = |satellites: &[i32], extinction: f64| {
                let each = some(&[0]).into_iter();
                let all = each.map(|own| {
                    let of = |&satellite: &i32| Component { satellite, ..own };
                    satellites.iter().map(of).collect()
                });
                let own = list(directional(&[[0.0; 3]], true), kind, all.collect());
                let own = with_extinction(own, extinction);
                let mut params = initial_parameters(&own).unwrap();
                params.get_mut("g/scale").unwrap().value = 1.0;
                calculate(&own, &params).unwrap().calculated
            };
            let share = |extinction| {
                let whole = sums(&[0], extinction);
                let alone = sums(&[1], extinction);
                (whole.iter().zip(alone))
                    .map(|(whole, alone)| (alone / whole, *whole))
                    .collect::<Vec<_>>()
            };
            let (free, weak) = (share(0.0), share(1.0));
            assert!(free.iter().any(|(share, _)| *share > 0.01 && *share < 0.99));
            assert!(free.iter().zip(&weak).any(|(a, b)| b.1 < 0.9 * a.1));
            if kind == ListKind::Crystal {
                let shares = |all: &[(f64, f64)]| all.iter().map(|own| own.0).collect::<Vec<_>>();
                same(&shares(&weak), &shares(&free));
            }
            let components = some(&[1, -1]).into_iter().map(|c| vec![c]).collect();
            let own = list(directional(&[[0.0; 3]], true), kind, components);
            check(&with_extinction(own, 0.02), &[("g/extinction", 0.02)]);
        }
    }

    /// Turned about a, about c, of the other hand, and both of these.
    const DOMAINS: [MagneticDomain; 4] = {
        const fn of(a: i32, b: i32, c: i32, conjugate: bool) -> MagneticDomain {
            MagneticDomain {
                amplitudes: 0,
                rotation: [[a, 0, 0], [0, b, 0], [0, 0, c]],
                turns_atoms: false,
                conjugate,
            }
        }
        [
            of(1, -1, -1, false),
            of(-1, -1, 1, false),
            of(1, 1, 1, true),
            of(-1, -1, 1, true),
        ]
    };
    const SHARES: [(&str, f64); 4] = [
        ("g/domain2", 0.1),
        ("g/domain3", 0.2),
        ("g/domain4", 0.15),
        ("g/domain5", 0.25),
    ];
    const WAVES: [&[[f64; 3]]; 3] = [&[[0.0; 3]], &[[0.5, 0.0, 0.5]], &[[0.13, 0.21, 0.0]]];

    fn with_domains(mut setup: Setup, domains: &[MagneticDomain]) -> Setup {
        let own = MagneticDomains::new(0, &setup.phases[0], domains).unwrap();
        setup.terms.push(Arc::new(own));
        setup
    }

    fn calculated(setup: &Setup, set: &[(&str, f64)]) -> Vec<f64> {
        let mut params = initial_parameters(setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 1.0;
        for &(name, value) in set {
            params.get_mut(name).unwrap().value = value;
        }
        calculate(setup, &params).unwrap().calculated
    }

    fn turned(setup: &Setup, domain: &MagneticDomain) -> Setup {
        let mut setup = setup.clone();
        let magnetic = setup.phases[0].magnetic.as_mut().unwrap();
        let crate::engine::Moments::Atoms(atoms) = &mut magnetic.moments else {
            unreachable!()
        };
        for moment in atoms.iter_mut().flat_map(|atom| &mut atom.moments) {
            for i in 0..3 {
                let turn = f64::from(domain.rotation[i][i]);
                moment.real[i] *= turn;
                moment.imaginary[i] *= if domain.conjugate { -turn } else { turn };
            }
        }
        setup
    }

    #[test]
    fn magnetic_domains_are_as_many_crystals_with_other_moments() {
        for waves in WAVES {
            let all = twinned(some(&[0, 1, -1]));
            let own = list(directional(waves, true), ListKind::Crystal, all);
            let own = with_extinction(with_half_wavelength(own), 0.5);
            let set = [("g/extinction", 0.5), ("g/twin2", 0.3), (HALF, 0.05)];
            let mut expected = vec![0.0; own.data.intensity.len()];
            let first = 1.0 - SHARES.iter().map(|own| own.1).sum::<f64>();
            let same_one = calculated(&own, &set);
            let mut each = vec![(first, same_one.clone())];
            for (domain, (_, share)) in DOMAINS.iter().zip(SHARES) {
                each.push((share, calculated(&turned(&own, domain), &set)));
            }
            for (share, values) in &each {
                (expected.iter_mut().zip(values)).for_each(|(sum, one)| *sum += share * one);
            }
            let found = calculated(&with_domains(own, &DOMAINS), &[&set[..], &SHARES].concat());
            same(&found, &expected);
            let largest = expected.iter().copied().fold(0.0, f64::max);
            let is_off = |(a, b): (&f64, &f64)| (a - b).abs() > 1.0e-3 * largest;
            assert!(found.iter().zip(&same_one).any(is_off));
        }
    }

    #[test]
    fn the_domains_of_a_powder_line_add_up() {
        for multiplicity in [None, Some(4)] {
            for waves in WAVES {
                let mut all = some(&[0, 1]);
                all.iter_mut()
                    .for_each(|own| own.multiplicity = multiplicity);
                let all = all.into_iter().map(|own| vec![own]).collect();
                let own = list(directional(waves, true), ListKind::Powder, all);
                let own = with_extinction(own, 0.02);
                let set = [("g/extinction", 0.02)];
                let first = 1.0 - SHARES.iter().map(|own| own.1).sum::<f64>();
                let same_one = calculated(&own, &set);
                let mut expected: Vec<f64> = same_one.iter().map(|one| first * one).collect();
                for (domain, (_, share)) in DOMAINS.iter().zip(SHARES) {
                    let each = calculated(&turned(&own, domain), &set);
                    (expected.iter_mut().zip(each)).for_each(|(sum, one)| *sum += share * one);
                }
                let own = with_domains(own, &DOMAINS);
                let set = [&set[..], &SHARES].concat();
                let found = calculated(&own, &set);
                same(&found, &expected);
                let largest = expected.iter().copied().fold(0.0, f64::max);
                let is_off = |(a, b): (&f64, &f64)| (a - b).abs() > 1.0e-3 * largest;
                assert!(found.iter().zip(&same_one).any(is_off));
                check(&own, &set);
            }
        }
    }

    /// Turned with its atoms a domain has at h what the first has at the h that the rotation brings
    /// there; what the nuclei scatter stays.
    #[test]
    fn a_domain_can_turn_the_atoms_with_the_moments() {
        let domain = MagneticDomain {
            turns_atoms: true,
            ..DOMAINS[0]
        };
        let of = |satellite: i32, turn: i32, domains: &[MagneticDomain], set: &[(&str, f64)]| {
            let all = some(&[satellite]).into_iter().map(|own| {
                let [h, k, l] = own.hkl;
                vec![Component {
                    hkl: [h, turn * k, turn * l],
                    ..own
                }]
            });
            let own = directional(&[[0.0; 3]], true);
            let own = list(own, ListKind::Crystal, all.collect());
            match domains {
                [] => calculated(&own, set),
                _ => calculated(&with_domains(own, domains), set),
            }
        };
        let [whole, moments, there] = [(0, 1), (1, 1), (1, -1)].map(|(s, t)| of(s, t, &[], &[]));
        let expected = (whole.iter().zip(&moments).zip(&there))
            .map(|((whole, own), there)| whole + 0.4 * (there - own));
        let found = of(0, 1, &[domain], &[("g/domain2", 0.4)]);
        same(&found, &expected.collect::<Vec<_>>());
        assert!((moments.iter().zip(&there)).any(|(a, b)| (a / b - 1.0).abs() > 0.1));
    }

    #[test]
    fn derivatives_of_magnetic_domains_match_finite_differences() {
        for waves in WAVES {
            let all = twinned(some(&[0, 1, -1]));
            let own = list(directional(waves, true), ListKind::Crystal, all);
            let own = with_domains(with_half_wavelength(own), &DOMAINS);
            let set = [("g/twin2", 0.3), (HALF, 0.05), ("g/extinction", 0.02)];
            check(&own, &[&set[..2], &SHARES].concat());
            check(&with_extinction(own, 0.02), &[&set[..], &SHARES].concat());
        }
    }

    /// The moments of [`directional`] as basis vectors, with those of two further domains.
    fn by_vectors(waves: &[[f64; 3]]) -> Setup {
        let mut setup = directional(waves, true);
        let magnetic = setup.phases[0].magnetic.as_mut().unwrap();
        let crate::engine::Moments::Atoms(atoms) = &magnetic.moments else {
            unreachable!()
        };
        let is_real = waves[0].iter().all(|k| (2.0 * k).fract() == 0.0);
        let sites = atoms.iter().zip([1.0, -1.0]).map(|(atom, sign)| {
            let own = &atom.moments[0];
            let of = |turn: [f64; 3], late: f64| {
                let late = if is_real { 0.0 } else { late };
                let (sin, cos) = late.sin_cos();
                vec![[0, 1, 2].map(|i| {
                    let (re, im) = (turn[i] * own.real[i], turn[i] * own.imaginary[i]);
                    [re * cos - im * sin, re * sin + im * cos]
                })]
            };
            crate::engine::MagneticSite {
                name: atom.name.clone(),
                site: atom.site.clone(),
                images: vec![atom.image.clone()],
                form_factor: atom.form_factor.clone(),
                multipoles: Vec::new(),
                modes: vec![crate::engine::BasisVector {
                    wave: 0,
                    amplitudes: of([1.0; 3], 0.0),
                    domains: vec![
                        of([-1.0, 1.0, 0.5], 0.7 * sign),
                        of([1.0, -sign, 1.0], -1.1 * sign),
                    ],
                    real: 0.9,
                    imaginary: if is_real { 0.0 } else { 0.4 },
                }],
            }
        });
        magnetic.moments = crate::engine::Moments::Modes(sites.collect());
        setup
    }

    fn vectors(setup: &mut Setup) -> impl Iterator<Item = &mut crate::engine::BasisVector> {
        let magnetic = setup.phases[0].magnetic.as_mut().unwrap();
        let crate::engine::Moments::Modes(sites) = &mut magnetic.moments else {
            unreachable!()
        };
        sites.iter_mut().flat_map(|site| &mut site.modes)
    }

    const FURTHER: [MagneticDomain; 3] = {
        const fn of(amplitudes: usize, own: MagneticDomain) -> MagneticDomain {
            MagneticDomain { amplitudes, ..own }
        }
        let kept = MagneticDomain {
            rotation: crate::magnetic::Domain::FIRST.rotation,
            ..DOMAINS[0]
        };
        [of(1, kept), of(2, kept), of(2, DOMAINS[0])]
    };

    #[test]
    fn a_domain_can_have_amplitudes_of_its_own() {
        for waves in WAVES {
            let all: Vec<_> = twinned(some(&[1, -1]));
            let own = list(by_vectors(waves), ListKind::Crystal, all);
            let set = &SHARES[..3];
            let mut expected = vec![0.0; own.data.intensity.len()];
            let mut parts = vec![(1.0 - set.iter().map(|own| own.1).sum::<f64>(), own.clone())];
            for (domain, (_, share)) in FURTHER.iter().zip(set) {
                let mut alone = own.clone();
                for mode in vectors(&mut alone) {
                    mode.amplitudes = mode.domains[domain.amplitudes - 1].clone();
                    for own in mode.amplitudes.iter_mut().flatten().zip([0, 1, 2]) {
                        let turn = f64::from(domain.rotation[own.1][own.1]);
                        *own.0 = own.0.map(|v| turn * v);
                    }
                }
                parts.push((*share, alone));
            }
            let each: Vec<_> = (parts.iter())
                .map(|(share, setup)| (share, calculated(setup, &[("g/twin2", 0.3)])))
                .collect();
            for (share, values) in &each {
                (expected.iter_mut().zip(values)).for_each(|(sum, one)| *sum += *share * one);
            }
            let whole = with_domains(own, &FURTHER);
            let set = [&[("g/twin2", 0.3)], set].concat();
            same(&calculated(&whole, &set), &expected);
            let largest = expected.iter().copied().fold(0.0, f64::max);
            for (_, values) in &each[1..] {
                let mut both = values.iter().zip(&each[0].1);
                assert!(both.any(|(a, b)| (a - b).abs() > 1.0e-3 * largest));
            }
            check(&whole, &set);
        }
    }

    #[test]
    fn amplitudes_that_a_domain_lacks_are_refused() {
        let all: Vec<_> = some(&[1]).into_iter().map(|own| vec![own]).collect();
        let own = list(by_vectors(WAVES[2]), ListKind::Crystal, all);
        let said = |phase: &Phase, amplitudes: usize| {
            let domain = MagneticDomain {
                amplitudes,
                ..FURTHER[0]
            };
            let refused = MagneticDomains::new(0, phase, &[domain]).unwrap_err();
            refused.to_string()
        };
        assert!(said(&own.phases[0], 3).contains("has 2"));
        assert!(said(&directional(WAVES[2], true).phases[0], 1).contains("has 0"));
        // The phase is replaced after the domains were checked.
        let mut bare = with_domains(own.clone(), &FURTHER);
        vectors(&mut bare).for_each(|mode| mode.domains.clear());
        assert!(Model::new(&bare).is_err());
        let mut uneven = own.clone();
        vectors(&mut uneven).next().unwrap().domains.pop();
        let error = Model::new(&uneven).err().unwrap().to_string();
        assert!(error.contains("as many entries"), "{error}");
        let mut short = own;
        vectors(&mut short).next().unwrap().domains[1].pop();
        assert!(Model::new(&short).is_err());
    }

    /// The means of a list have a reflection once, with the sum over the domains.
    #[test]
    fn a_reflection_is_listed_once_for_all_domains() {
        let all = some(&[1]).into_iter().map(|own| vec![own]).collect();
        let own = list(directional(WAVES[2], true), ListKind::Crystal, all);
        let of = |setup: &Setup, set: &[(&str, f64)]| {
            let mut params = initial_parameters(setup).unwrap();
            params.get_mut("g/scale").unwrap().value = 0.7;
            for &(name, value) in set {
                params.get_mut(name).unwrap().value = value;
            }
            let model = Model::new(setup)
                .unwrap()
                .with_reflections(&params)
                .unwrap();
            model.listed(&params).unwrap().unwrap()
        };
        let one = of(&own, &[]);
        let alone = DOMAINS.map(|domain| of(&turned(&own, &domain), &[]));
        let with_atoms = MagneticDomain {
            turns_atoms: true,
            ..DOMAINS[0]
        };
        let domains = [&DOMAINS[..], &[with_atoms]].concat();
        let shares = [&SHARES[..], &[("g/domain6", 0.12)]].concat();
        let found = of(&with_domains(own, &domains), &shares);
        assert_eq!(found.len(), one.len());
        for (n, (a, b)) in found.iter().zip(&one).enumerate() {
            assert_eq!(a.hkl, b.hkl);
            assert_eq!((a.moments.len(), b.moments.len()), (6, 1));
            assert_eq!(a.moments[0].whole, b.moments[0].whole);
            assert!((a.moments[0].share - 0.18).abs() < 1.0e-12);
            for (own, alone) in a.moments[1..].iter().zip(&alone) {
                let parts = |own: &MagneticFactor| [own.whole, own.across].concat().concat();
                let expected = parts(&alone[n].moments[0]);
                let mut both = parts(own).into_iter().zip(expected);
                assert!(both.all(|(a, b)| (a - b).abs() < 1.0e-9), "{own:?}");
            }
            for own in [a, b] {
                let sum: f64 = own.moments.iter().map(|own| own.share * own.squared).sum();
                let squared = own.squared.unwrap();
                assert!((sum - squared).abs() < 1.0e-9 * squared, "{own:?}");
            }
            let squared = 0.7 * a.squared.unwrap();
            assert!(
                (squared - a.calculated).abs() < 1.0e-9 * a.calculated,
                "{a:?}"
            );
        }
        assert!((found.iter().zip(&one)).any(|(a, b)| (a.calculated - b.calculated).abs() > 0.1));
    }

    #[test]
    fn magnetic_domains_that_cannot_be_are_refused() {
        let all: Vec<_> = some(&[0]).into_iter().map(|own| vec![own]).collect();
        let setup = directional(&[[0.0; 3]], true);
        let own = list(setup.clone(), ListKind::Crystal, all);
        let new = |phase: &Phase, domains: &[MagneticDomain]| {
            let error = MagneticDomains::new(0, phase, domains).unwrap_err();
            error.to_string()
        };
        assert!(new(&own.phases[0], &[]).contains("no second one"));
        let quarter = MagneticDomain {
            rotation: [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
            ..DOMAINS[0]
        };
        let said = new(&own.phases[0], &[DOMAINS[0], quarter]);
        assert!(said.contains("domain 3 does not keep the cell"), "{said}");
        let mut bare = own.phases[0].clone();
        bare.magnetic = None;
        assert!(new(&bare, &DOMAINS).contains("no magnetic structure"));
        let other = with_domains(setup, &DOMAINS);
        let said = initial_parameters(&other).and_then(|params| calculate(&other, &params));
        let said = said.unwrap_err().to_string();
        assert!(said.contains("need a list of intensities"), "{said}");
        let mut params = initial_parameters(&with_domains(own.clone(), &DOMAINS)).unwrap();
        for (name, _) in SHARES {
            params.get_mut(name).unwrap().value = 0.3;
        }
        assert!(calculate(&with_domains(own, &DOMAINS), &params).is_err());
    }

    fn spacings(model: &Model<'_>, params: &Params) -> Vec<f64> {
        let phase = &model.phases[0];
        let cell = model.lattice_values(0, params).unwrap();
        let own = model.own(0, params).unwrap();
        spacing(phase, &cell, &phase.indices(&own)).unwrap().0
    }

    fn at_the_start(setup: &Setup) -> (Params, Vec<f64>) {
        let mut params = initial_parameters(setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 1.0;
        let calculated = calculate(setup, &params).unwrap().calculated;
        (params, calculated)
    }

    fn same(found: &[f64], expected: &[f64]) {
        assert_eq!(found.len(), expected.len());
        let largest = expected.iter().copied().fold(0.0, f64::max);
        for (n, (found, expected)) in (1..).zip(found.iter().zip(expected)) {
            assert!(
                (found - expected).abs() < 1.0e-9 * largest,
                "{n}: {found} {expected}"
            );
        }
    }

    /// P 1 with anisotropic atoms, whose Friedel mates differ by f″.
    #[test]
    fn a_crystal_has_the_square_of_a_direct_sum() {
        let own = list(
            of("oblique.cif", X_RAYS),
            ListKind::Crystal,
            twinned(some(&[0])),
        );
        let (mut params, _) = at_the_start(&own);
        params.get_mut("g/twin2").unwrap().value = 0.3;
        let found = calculate(&own, &params).unwrap().calculated;
        let model = Model::new(&own).unwrap().with_reflections(&params).unwrap();
        let sites = own.phases[0].sites();
        let [a, b, c, al, be, ga] = [5.0, 6.0, 7.0, 82.0f64, 97.0, 108.0];
        let [ca, cb, cg] = [al, be, ga].map(|x| x.to_radians().cos());
        let [sa, sb, sg] = [al, be, ga].map(|x| x.to_radians().sin());
        let root = (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).sqrt();
        let star = [sa / (a * root), sb / (b * root), sg / (c * root)];
        let cos = [
            (cb * cg - ca) / (sb * sg),
            (ca * cg - cb) / (sa * sg),
            (ca * cb - cg) / (sa * sb),
        ];
        let tensors = [
            [0.010, 0.014, 0.018, 0.004, 0.002, 0.003],
            [0.012, 0.009, 0.020, 0.001, -0.003, 0.002],
        ];
        let square = |hkl: [i32; 3]| {
            let q: [f64; 3] = std::array::from_fn(|i| f64::from(hkl[i]) * star[i]);
            let across = [
                q[1] * q[2] * cos[0],
                q[0] * q[2] * cos[1],
                q[0] * q[1] * cos[2],
            ];
            let q_squared = q.iter().map(|c| c * c).sum::<f64>() + 2.0 * across.iter().sum::<f64>();
            let s = 0.5 * q_squared.sqrt();
            let normal = model.phases[0].scattering.evaluate(&[s], s).unwrap().real;
            let (mut re, mut im) = (0.0, 0.0);
            for (i, site) in sites.iter().enumerate() {
                let u: f64 = match tensors.get(i) {
                    Some([u11, u22, u33, u12, u13, u23]) => {
                        u11 * q[0] * q[0]
                            + u22 * q[1] * q[1]
                            + u33 * q[2] * q[2]
                            + 2.0 * (u12 * q[0] * q[1] + u13 * q[0] * q[2] + u23 * q[1] * q[2])
                    }
                    None => params[&format!("g/{}/uiso", site.label)].value * q_squared,
                };
                let debye = (-2.0 * std::f64::consts::PI.powi(2) * u).exp();
                let turns: f64 = (0..3).map(|k| f64::from(hkl[k]) * site.xyz[k]).sum();
                let (sin, cos) = (std::f64::consts::TAU * turns).sin_cos();
                let [f1, f2] = model.phases[0].anomalous[0][i];
                let f = normal[i] + f1;
                re += debye * (f * cos - f2 * sin);
                im += debye * (f * sin + f2 * cos);
            }
            re * re + im * im
        };
        let expected: Vec<f64> = (twinned(some(&[0])).iter())
            .map(|components| {
                let own = components.iter();
                own.map(|c| [0.7, 0.3][c.domain] * square(c.hkl)).sum()
            })
            .collect();
        same(&found, &expected);
        let mates = some(&[0]).into_iter();
        let differing =
            mates.filter(|c| (square(c.hkl) / square(c.hkl.map(|i| -i)) - 1.0).abs() > 0.01);
        assert!(differing.count() > 10);
    }

    /// What a powder has under one line is the sum over a crystal's equivalent reflections.
    #[test]
    fn a_powder_line_is_the_sum_over_its_equivalents() {
        for (cif, equivalents) in [("general.cif", 8), ("fluorite.cif", 48)] {
            let hkl = [1, 3, 5];
            let mut all = BTreeSet::new();
            for [i, j, k] in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                if equivalents == 48 || [i, j, k] == [0, 1, 2] {
                    all.extend((0..8).map(|signs| {
                        let sign = |bit: i32| if signs & (1 << bit) == 0 { 1 } else { -1 };
                        [sign(0) * hkl[i], sign(1) * hkl[j], sign(2) * hkl[k]]
                    }));
                }
            }
            assert_eq!(all.len(), equivalents);
            let crystal = all.iter().map(|&hkl| single(hkl)).collect();
            let crystal = list(of(cif, X_RAYS), ListKind::Crystal, vec![crystal; 2]);
            let powder = list(
                of(cif, X_RAYS),
                ListKind::Powder,
                vec![vec![single(hkl)]; 2],
            );
            let given = Component {
                multiplicity: Some(equivalents as u32),
                ..single(hkl)
            };
            let given = list(of(cif, X_RAYS), ListKind::Powder, vec![vec![given]; 2]);
            let (params, sum) = at_the_start(&crystal);
            let model = Model::new(&powder).unwrap();
            let model = model.with_reflections(&params).unwrap();
            let d = spacings(&model, &params);
            let sine = 1.3 / (2.0 * d[0]);
            let cos_squared = (2.0 * sine.asin()).cos().powi(2);
            let factor = (0.5 + 0.5 * cos_squared) / (sine * sine * (1.0 - sine * sine).sqrt());
            let (_, found) = at_the_start(&powder);
            same(&found, &[factor * sum[0]; 2]);
            let (_, found) = at_the_start(&given);
            same(&found, &[factor * sum[0]; 2]);
        }
    }

    /// A list of all satellites of a powder pattern against the pattern's own intensities.
    #[test]
    fn a_powder_list_has_the_intensities_of_the_pattern() {
        let still = directional(&[[0.0; 3]], true);
        let mut set = vec![still.clone()];
        for waves in [
            &[[0.5, 0.0, 0.5]][..],
            &[[0.0, 0.0, 0.5]],
            &[[0.13, 0.21, 0.0], [0.0, 0.0, 0.32]],
            &[[0.0; 3], [0.0, 0.0, 0.32]],
        ] {
            let mut own = still.clone();
            own.phases[0].magnetic = Some(magnetic(waves, true));
            set.push(own);
        }
        set.push(modulated(Radiation::Neutron));
        set.push(modulated(X_RAYS));
        set.push(modulated_twice(Radiation::Neutron));
        for mut pattern in set {
            (pattern.axial, pattern.radius_mm) = (None, None);
            pattern.lines = vec![Line::sharp(1.3)];
            pattern.terms.clear();
            let mut params = initial_parameters(&pattern).unwrap();
            params.get_mut("g/scale").unwrap().value = 1.0;
            let model = Model::new(&pattern).unwrap();
            let model = model.with_reflections(&params).unwrap();
            let d = spacings(&model, &params);
            let structures = model.structures(0, &d, &params, &[]).unwrap();
            let phase = &model.phases[0];
            let is_modulated = matches!(phase.waves, Some(Waves::Modulated(_)));
            let nuclear = phase.hkl.len();
            let still = |r: usize| (d[r] * 1.0e9).round() as i64;
            let indices = model.indices(0, &params).unwrap();
            let mut expected: HashMap<(i64, [i32; 3]), f64> = HashMap::new();
            let mut components = Vec::new();
            for (r, value) in structures[0].intensity.iter().enumerate() {
                let component = match r < nuclear {
                    true => single(phase.hkl[r]),
                    false => {
                        let own = &phase.satellites[r - nuclear];
                        let waves = phase.waves.as_ref().unwrap();
                        let along = waves.along(own, &model.own(0, &params).unwrap());
                        let number = match is_modulated {
                            true => own.order,
                            false if along == [0.0; 3] => 0,
                            false => own.order * (own.wave as i32 + 1),
                        };
                        Component {
                            satellite: number,
                            ..single(own.hkl)
                        }
                    }
                };
                // Of different crystallographic forms at one place each keeps its own.
                let form = match is_modulated {
                    true => component.hkl.map(|h| 100 * h.abs()),
                    false => indices[r].map(|h| (100.0 * h).round().abs() as i32),
                };
                let key = (still(r), form);
                *expected.entry(key).or_default() += value;
                components.push((key, component));
            }
            let mut seen = BTreeSet::new();
            components.retain(|(key, _)| seen.insert(*key));
            let observed = components.iter().map(|(_, c)| vec![*c]).collect();
            let own = list(pattern.clone(), ListKind::Powder, observed);
            let (_, found) = at_the_start(&own);
            let polarized = |place: i64| {
                let sine = 1.3 / (2.0 * place as f64 * 1.0e-9);
                let p = match pattern.radiation {
                    Radiation::Neutron | Radiation::Electron => 1.0,
                    Radiation::XRay { polarization } => polarization,
                };
                let cos_squared = (2.0 * sine.asin()).cos().powi(2);
                (p + (1.0 - p) * cos_squared) / (sine * sine * (1.0 - sine * sine).sqrt())
            };
            let largest = found.iter().copied().fold(0.0, f64::max);
            for ((key, component), found) in components.iter().zip(&found) {
                let expected = expected[key] * polarized(key.0);
                assert!(
                    (found - expected).abs() < 1.0e-6 * largest,
                    "{component:?}: {found} {expected}"
                );
            }
        }
    }

    /// With k = c*/2 the reflection hkl + 2k is h k l+1.
    #[test]
    fn a_commensurate_satellite_has_one_intensity_by_every_order() {
        let mut own = modulated(Radiation::Neutron);
        let structure = own.phases[0].modulated.as_mut().unwrap();
        structure.wave = [0.0, 0.0, 0.5];
        structure.period = crate::engine::Period::Commensurate { phase: 0.1 };
        let by_order = |order: i32| {
            let of_all = some(&[1]).into_iter().map(|component| {
                let [h, k, l] = component.hkl;
                vec![Component {
                    satellite: 1 + 2 * order,
                    ..single([h, k, l - order])
                }]
            });
            at_the_start(&list(own.clone(), ListKind::Crystal, of_all.collect())).1
        };
        let first = by_order(0);
        assert!(first.iter().any(|value| *value > 1.0));
        same(&by_order(-1), &first);
        same(&by_order(1), &first);
    }
}
