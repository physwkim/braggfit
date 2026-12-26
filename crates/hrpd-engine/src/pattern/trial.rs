//! A modulated phase for a search that changes the waves of its atoms and nothing else.

use std::f64::consts::TAU;

use hrpd_magnetic::{self as magnetic, Complex64, ModulatedAmplitude, ModulatedSums};

use super::Model;
use crate::experiment::{Patterns, Reflections, Stack};
use crate::harmonics::Metric;
use crate::known::resolve;
use crate::magnetic::Built;
use crate::model::{Params, Setup};
use crate::modulated::{ModulatedModel, Waves};
use crate::{EngineError, unsupported};

/// How far, against the value, a tie may be off a straight line.
const STRAIGHT: f64 = 1.0e-9;

/// A reflection of [`TrialWaves`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrialReflection {
    /// With the wave vector in it.
    pub hkl: [f64; 3],
    /// 0 for a main reflection.
    pub order: i32,
    /// What its intensity is multiplied with in a pattern without extinction; `None` for one that
    /// has no place there, and in a list.
    pub factor: Option<f64>,
}

/// The intensities of a modulated phase where chosen parameters of its waves, crenels and moments
/// take other values.
pub struct TrialWaves {
    pub reflections: Vec<TrialReflection>,
    /// Of a list: by intensity, the reflections of this phase in it and what each is multiplied with.
    pub points: Vec<Vec<(usize, f64)>>,
    /// Of each chosen parameter, what the engine allows.
    pub limits: Vec<[f64; 2]>,
    model: ModulatedModel,
    sums: ModulatedSums,
    /// The values of all parameters of the waves with every chosen one at zero.
    rest: Vec<f64>,
    /// By chosen parameter: what one unit adds to those of the waves.
    slopes: Vec<Vec<(usize, f64)>>,
    atoms: Vec<Vec<usize>>,
}

impl TrialWaves {
    /// `chosen` are names of `params`. All that these do not move stays at `params`.
    pub fn new(
        setup: &Setup,
        phase: &str,
        params: &Params,
        chosen: &[String],
    ) -> Result<Self, EngineError> {
        let refuse = |why: &str| unsupported(format!("{phase}: {why}"));
        let p = (setup.phases.iter())
            .position(|own| own.name == phase)
            .ok_or_else(|| unsupported(format!("no phase is named {phase}")))?;
        let patterns = Patterns::from(setup);
        let at = resolve(patterns.clone(), params)?;
        let stack = Stack::new(&patterns, &Reflections::Calculated(&at))?;
        let part = &stack.parts[0];
        let Some(Waves::Modulated(model)) = &part.model.phases[p].waves else {
            return Err(refuse("it is not modulated and has no waves"));
        };
        let own = |shift: &[(&String, f64)]| -> Result<Vec<f64>, EngineError> {
            let mut moved = params.clone();
            for (name, value) in shift {
                let param = moved.get_mut(*name);
                let param = param.ok_or_else(|| EngineError::UnknownParameter((*name).clone()))?;
                param.value = *value;
            }
            let all = resolve(patterns.clone(), &moved)?;
            part.model.own(p, &part.local(&all)?)
        };
        let zero: Vec<(&String, f64)> = chosen.iter().map(|name| (name, 0.0)).collect();
        let rest = own(&zero)?;
        let mut slopes = Vec::with_capacity(chosen.len());
        for i in 0..chosen.len() {
            let mut one = zero.clone();
            one[i].1 = 1.0;
            let by = own(&one)?.into_iter().zip(&rest).map(|(a, b)| a - b);
            slopes.push((by.enumerate().filter(|(_, by)| *by != 0.0)).collect::<Vec<_>>());
        }
        let far: Vec<f64> = (0..chosen.len()).map(|i| 0.7 + 0.31 * i as f64).collect();
        let shift: Vec<_> = chosen.iter().zip(far.iter().copied()).collect();
        let straight = moved(&rest, &slopes, &far);
        let is_near = |(a, b): (f64, &f64)| (a - b).abs() <= STRAIGHT * (1.0 + b.abs());
        if !own(&shift)?.into_iter().zip(&straight).all(is_near) {
            return Err(refuse("a tie among the waves is not linear"));
        }
        let mut atoms = Vec::with_capacity(chosen.len());
        for (name, slopes) in chosen.iter().zip(&slopes) {
            let touched = model.touched(slopes.iter().map(|&(i, _)| i));
            atoms.push(touched.ok_or_else(|| {
                unsupported(format!("{name} moves more than the waves of the atoms"))
            })?);
        }
        let of_wave = |name: &String| {
            let own = name.strip_prefix(phase)?.strip_prefix('/')?;
            let own = model.own.iter().find(|one| one.name == own)?;
            Some(own.limits)
        };
        let limits = chosen.iter().map(|name| of_wave(name).unwrap_or(FREE));
        let local = part.local(&at)?;
        Ok(Self {
            limits: limits.collect(),
            reflections: part.model.trial_reflections(p, &local)?,
            points: part.model.trial_points(p, &local)?,
            sums: part.model.trial_sums(p, &local)?,
            model: model.clone(),
            rest,
            slopes,
            atoms,
        })
    }

    #[must_use]
    pub fn atom_count(&self) -> usize {
        self.sums.model().atoms.len()
    }

    /// The atoms that a chosen parameter changes.
    #[must_use]
    pub fn atoms(&self, chosen: usize) -> &[usize] {
        &self.atoms[chosen]
    }

    /// What an atom adds to each reflection where the chosen parameters have these values.
    #[must_use]
    pub fn amplitudes(&self, atom: usize, values: &[f64]) -> Vec<ModulatedAmplitude> {
        let own = moved(&self.rest, &self.slopes, values);
        let mut now = self.sums.model().atoms[atom].clone();
        self.model.put(atom, &mut now, &own);
        self.sums.of_atom(atom, &now)
    }

    fn atoms_at(&self, values: &[f64]) -> Vec<magnetic::ModulatedAtom> {
        let own = moved(&self.rest, &self.slopes, values);
        let mut atoms = self.sums.model().atoms.clone();
        for (site, atom) in atoms.iter_mut().enumerate() {
            self.model.put(site, atom, &own);
        }
        atoms
    }

    fn squares(&self, atoms: &[magnetic::ModulatedAtom]) -> Vec<f64> {
        let own = atoms.iter().enumerate();
        let own: Vec<_> = own.map(|(i, atom)| self.sums.of_atom(i, atom)).collect();
        let mut squares = Vec::new();
        self.intensities(&own, &mut squares);
        squares
    }

    /// How far two structures are apart, where descriptions with other origins of x4, inverted ones
    /// and those with every moment turned round are one if their intensities are: the largest
    /// difference of a coefficient against what `ranges` of the chosen parameters let it change.
    /// `None` beyond `within`.
    #[must_use]
    pub fn difference(&self, a: &[f64], b: &[f64], ranges: &[f64], within: f64) -> Option<f64> {
        /// Of the largest intensity.
        const SAME: f64 = 1.0e-6;
        /// Of a coefficient that no chosen parameter moves.
        const HELD: f64 = 1.0e-6;
        let mut widths = vec![0.0; self.rest.len()];
        for (slopes, range) in self.slopes.iter().zip(ranges) {
            (slopes.iter()).for_each(|&(i, by)| widths[i] += (by * range).abs());
        }
        let [a, b] = [a, b].map(|values| self.atoms_at(values));
        let off = |a: &[magnetic::ModulatedAtom]| {
            let parts = self.model.coefficients(a).zip(self.model.coefficients(&b));
            let off = parts.map(|((is_centre, by, a), (_, _, b))| {
                let width: f64 = by.iter().map(|&(i, by)| (by * widths[i]).abs()).sum();
                let off = if is_centre {
                    (a - b) - (a - b).round()
                } else {
                    a - b
                };
                off.abs() / width.max(HELD)
            });
            off.fold(0.0, f64::max)
        };
        let mut found: Vec<(f64, Vec<magnetic::ModulatedAtom>)> = Vec::new();
        for (is_inverted, moments) in [(false, 1.0), (false, -1.0), (true, 1.0), (true, -1.0)] {
            let image = |shift| Image {
                shift,
                is_inverted,
                moments,
            };
            let turned: Vec<_> = a.iter().map(|atom| image(0.0).of(atom)).collect();
            let mut shifts = vec![0.0, 0.25, 0.5, 0.75];
            for (a, b) in turned.iter().zip(&b) {
                for ((n, from), (_, to)) in pairs(a).into_iter().zip(pairs(b)) {
                    if from[0].hypot(from[1]) > HELD && to[0].hypot(to[1]) > HELD {
                        let way = (from[1].atan2(from[0]) - to[1].atan2(to[0])) / TAU;
                        shifts.extend((0..n).map(|k| (way + k as f64) / n as f64));
                    }
                }
                if let (Some(a), Some(b)) = (&a.window, &b.window) {
                    shifts.push(a.centre - b.centre);
                }
            }
            for shift in shifts {
                let own: Vec<_> = a.iter().map(|atom| image(shift).of(atom)).collect();
                let off = off(&own);
                if off <= within {
                    found.push((off, own));
                }
            }
        }
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        let wanted = self.squares(&a);
        let largest = wanted.iter().copied().fold(0.0, f64::max);
        let is_same = |atoms: &[magnetic::ModulatedAtom]| {
            let own = self.squares(atoms);
            let mut both = own.iter().zip(&wanted);
            both.all(|(a, b)| (a - b).abs() <= SAME * largest)
        };
        let first = found.iter().find(|(_, atoms)| is_same(atoms))?;
        Some(first.0)
    }

    /// Of each reflection, from what all atoms add.
    pub fn intensities(&self, atoms: &[Vec<ModulatedAmplitude>], out: &mut Vec<f64>) {
        self.sums.intensities(atoms.iter().map(Vec::as_slice), out);
    }
}

/// The parameters of `params` that [`TrialWaves`] can move.
pub fn wave_names(setup: &Setup, phase: &str, params: &Params) -> Result<Vec<String>, EngineError> {
    let patterns = Patterns::from(setup);
    let at = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&at))?;
    let mut phases = setup.phases.iter().zip(&stack.parts[0].model.phases);
    let found = phases.find(|(own, _)| own.name == phase);
    let Some(Some(Waves::Modulated(model))) = found.map(|(_, own)| &own.waves) else {
        return Ok(Vec::new());
    };
    let is_wave = |i: &usize| model.touched([*i].into_iter()).is_some();
    let own = (0..model.own.len()).filter(is_wave);
    let names = own.map(|i| format!("{phase}/{}", model.own[i].name));
    Ok(names.filter(|name| params.contains_key(name)).collect())
}

/// Another description of a structure, which can have the same intensities: with another origin of
/// x4, inverted, or with every moment turned round.
#[derive(Clone, Copy)]
struct Image {
    shift: f64,
    is_inverted: bool,
    moments: f64,
}

/// The coefficients of a wave of the harmonic `n` where x4 + `shift` takes the place of x4.
fn delayed(cosine: &mut f64, sine: &mut f64, n: usize, shift: f64) {
    let (s, c) = (TAU * n as f64 * shift).sin_cos();
    (*cosine, *sine) = (*cosine * c + *sine * s, *sine * c - *cosine * s);
}

/// The cosine and the sine of each component of the waves of an atom, with the harmonic.
fn pairs(atom: &magnetic::ModulatedAtom) -> Vec<(usize, [f64; 2])> {
    let mut all = Vec::new();
    for (n, own) in (1..).zip(&atom.fillings) {
        all.push((n, *own));
    }
    let moments = atom.magnetism.iter().map(|own| &own.waves);
    for waves in std::iter::once(&atom.shifts).chain(moments) {
        for (n, own) in (1..).zip(waves) {
            all.extend((0..3).map(|i| (n, [own.cosine[i], own.sine[i]])));
        }
    }
    for (n, own) in (1..).zip(&atom.vibrations) {
        all.extend((0..6).map(|i| (n, [own.cosine[i], own.sine[i]])));
    }
    all
}

impl Image {
    fn of(self, atom: &magnetic::ModulatedAtom) -> magnetic::ModulatedAtom {
        let mut atom = atom.clone();
        // An inversion turns a displacement round, and neither a moment nor a tensor.
        let (polar, axial) = if self.is_inverted {
            ([-1.0, 1.0], [1.0, -1.0])
        } else {
            ([1.0; 2], [1.0; 2])
        };
        let one = |own: [&mut f64; 2], n: usize, signs: [f64; 2]| {
            let [cosine, sine] = own;
            *cosine *= signs[0];
            *sine *= signs[1];
            delayed(cosine, sine, n, self.shift);
        };
        for (n, [cosine, sine]) in (1..).zip(&mut atom.fillings) {
            one([cosine, sine], n, axial);
        }
        for (n, own) in (1..).zip(&mut atom.shifts) {
            for (cosine, sine) in own.cosine.iter_mut().zip(&mut own.sine) {
                one([cosine, sine], n, polar);
            }
        }
        for (n, own) in (1..).zip(&mut atom.vibrations) {
            for (cosine, sine) in own.cosine.iter_mut().zip(&mut own.sine) {
                one([cosine, sine], n, axial);
            }
        }
        if let Some(window) = &mut atom.window {
            window.centre = if self.is_inverted {
                -window.centre
            } else {
                window.centre
            } - self.shift;
            if self.is_inverted {
                // The Legendre polynomials from the first order on.
                for own in window.shifts.iter_mut().skip(1).step_by(2) {
                    own.iter_mut().for_each(|v| *v = -*v);
                }
                for own in window.vibrations.iter_mut().step_by(2) {
                    own.iter_mut().for_each(|v| *v = -*v);
                }
            }
        }
        if let Some(own) = &mut atom.magnetism {
            own.mean.iter_mut().for_each(|v| *v *= self.moments);
            let signs = axial.map(|sign| sign * self.moments);
            for (n, own) in (1..).zip(&mut own.waves) {
                for (cosine, sine) in own.cosine.iter_mut().zip(&mut own.sine) {
                    one([cosine, sine], n, signs);
                }
            }
        }
        atom
    }
}

const FREE: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];

fn moved(rest: &[f64], slopes: &[Vec<(usize, f64)>], values: &[f64]) -> Vec<f64> {
    let mut own = rest.to_vec();
    for (slopes, value) in slopes.iter().zip(values) {
        slopes.iter().for_each(|&(i, by)| own[i] += by * value);
    }
    own
}

impl Model<'_> {
    fn trial_sums(&self, p: usize, params: &Params) -> Result<ModulatedSums, EngineError> {
        let phase = &self.phases[p];
        let now = self.waves(p, params)?.expect("the phase has waves");
        let Built::Modulated(built) = &now.built else {
            unreachable!("the phase is modulated")
        };
        let of_crate = |own: &crate::modulated::Satellite| magnetic::Satellite {
            hkl: own.hkl,
            orders: (built.numbers().orders(own.order)).expect("the number is of the structure"),
            spacing: own.spacing,
            multiplicity: own.multiplicity,
        };
        let satellites: Vec<_> = phase.satellites.iter().map(of_crate).collect();
        let s: Vec<f64> = satellites.iter().map(|own| 0.5 / own.spacing).collect();
        let lengths = phase.amplitudes(
            (&s, self.last_peak(params)?),
            &phase.anomalous[phase.set[0]],
        )?;
        let shells = self.shell_values(p, params)?;
        let cell = self.cell(p, params)?;
        let metric = Metric::new(cell);
        let length = |row: usize, site: usize, _: f64| {
            let at = row * lengths.site_count + site;
            Complex64::new(lengths.real[at], lengths.imag[at])
        };
        let density = magnetic::Shapes {
            counts: &now.densities.counts,
            at: |site, q| now.densities.at(site, 0, q),
        };
        let spread = |_: usize, site: usize, q: [f64; 3]| {
            let k = phase.shells.iter().position(|shell| shell.site == site)?;
            Some(phase.shells[k].aspherical(q, (cell, &metric), &shells[k]))
        };
        Ok(built.sums(&satellites, length, density, spread))
    }

    fn trial_reflections(
        &self,
        p: usize,
        params: &Params,
    ) -> Result<Vec<TrialReflection>, EngineError> {
        let is_list = self.terms.list().is_some();
        let at = self.values(params)?;
        let line = self.lines(params)?[0];
        let scale = super::value(params, &format!("{}/scale", self.setup.phases[p].name))?;
        let (cell, d) = (self.cell(p, params)?, self.spacings(p, params)?);
        let indices = self.indices(p, params)?.into_iter().zip(d).enumerate();
        let one = |(r, (hkl, d)): (usize, ([f64; 3], f64))| {
            let ray = || self.ray(p, (hkl, self.kind(p, r)), cell, (0, line), d);
            let placed = (!is_list).then(ray).flatten();
            let placed = placed.and_then(|ray| self.place(ray, &at));
            let factor =
                |placed: super::Placed| scale * self.terms.intensity(&placed.ray, &at.terms).value;
            TrialReflection {
                hkl,
                order: self.phases[p].satellites[r].order,
                factor: placed.map(factor),
            }
        };
        Ok(indices.map(one).collect())
    }

    fn trial_points(
        &self,
        p: usize,
        params: &Params,
    ) -> Result<Vec<Vec<(usize, f64)>>, EngineError> {
        if self.terms.list().is_none() {
            return Ok(Vec::new());
        }
        let (spacings, structures) = self.of_list(params)?;
        let peaks = self.contributions(params, &spacings, &structures)?;
        let mut points = vec![Vec::new(); self.setup.data.intensity.len()];
        for (n, &(phase, r)) in peaks.owner.iter().enumerate() {
            if phase == p {
                points[peaks.point[n]].push((r, peaks.scale_of(n) * peaks.factor[n].value));
            }
        }
        Ok(points)
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::modulated;
    use super::*;
    use crate::{Radiation, calculate, initial_parameters, observed_intensities};

    fn close(all: &[(f64, f64)]) {
        let largest = all.iter().fold(0.0_f64, |most, own| most.max(own.0.abs()));
        assert!(largest > 0.0);
        for (n, (own, wanted)) in all.iter().enumerate() {
            assert!(
                (own - wanted).abs() < 1.0e-6 * largest,
                "{n}: {own} {wanted}"
            );
        }
    }

    #[test]
    fn other_waves_give_the_areas_of_the_whole_calculation() {
        for radiation in [Radiation::Neutron, Radiation::XRay { polarization: 0.5 }] {
            let mut setup = modulated(radiation);
            setup.phases[0].lebail = false;
            let mut params = initial_parameters(&setup).unwrap();
            params.get_mut("g/scale").unwrap().value = 1.7;
            let waves = |name: &&String| {
                let last = name.rsplit('/').next().unwrap();
                ["_c", "_s", "_l", "crenel_width"]
                    .iter()
                    .any(|part| last.contains(part))
            };
            let chosen: Vec<String> = params.keys().filter(waves).cloned().collect();
            assert!(chosen.len() > 12, "{chosen:?}");
            let trial = TrialWaves::new(&setup, "g", &params, &chosen).unwrap();
            assert!((0..chosen.len()).all(|i| trial.atoms(i).len() == 1));
            for turn in 0..2 {
                for (i, name) in chosen.iter().enumerate() {
                    params.get_mut(name).unwrap().value *=
                        1.0 - 0.2 * f64::from(turn * (i as i32 % 3));
                }
                let values: Vec<f64> = chosen.iter().map(|name| params[name].value).collect();
                let atoms = (0..trial.atom_count()).map(|atom| trial.amplitudes(atom, &values));
                let mut squares = Vec::new();
                trial.intensities(&atoms.collect::<Vec<_>>(), &mut squares);
                let own = trial.reflections.iter().zip(&squares);
                let own: Vec<f64> = own.filter_map(|(one, i)| Some(one.factor? * i)).collect();
                let whole = observed_intensities(&setup, &params, &[]).unwrap();
                let whole = &whole[0].reflections;
                assert_eq!(own.len(), whole.len());
                close(
                    &own.iter()
                        .zip(whole)
                        .map(|(a, b)| (*a, b.calculated))
                        .collect::<Vec<_>>(),
                );
            }
            assert!(calculate(&setup, &params).is_ok());
        }
    }

    #[test]
    fn descriptions_of_one_structure_do_not_differ() {
        let mut setup = modulated(Radiation::Neutron);
        setup.phases[0].lebail = false;
        let params = initial_parameters(&setup).unwrap();
        let mut chosen = wave_names(&setup, "g", &params).unwrap();
        chosen.retain(|name| !name.contains("crenel_width"));
        let trial = TrialWaves::new(&setup, "g", &params, &chosen).unwrap();
        let here: Vec<f64> = chosen.iter().map(|name| params[name].value).collect();
        let ranges = vec![1.0; chosen.len()];
        let other = |to: &dyn Fn(&str, f64) -> f64| -> Option<f64> {
            let own = chosen.iter().zip(&here);
            let own: Vec<f64> = own.map(|(name, value)| to(name, *value)).collect();
            trial.difference(&here, &own, &ranges, 0.2)
        };
        let is_moment = |name: &str| name.rsplit('/').next().unwrap().starts_with('m');
        // The operations let the origin of x4 move by a half alone.
        let half = |name: &str, value: f64| match name {
            _ if name.ends_with("centre") => value + 0.5,
            _ if name.ends_with("_c1") || name.ends_with("_s1") => -value,
            _ => value,
        };
        let turned = |name: &str, value: f64| if is_moment(name) { -value } else { value };
        assert!(chosen.iter().any(|name| is_moment(name)));
        for to in [&half as &dyn Fn(&str, f64) -> f64, &turned] {
            let off = other(to).unwrap();
            assert!(off < 1.0e-9, "{off}");
        }
        let off = other(&|name, value| value + if name.ends_with("Pb1/mz") { 0.05 } else { 0.0 });
        assert!((off.unwrap() - 0.05).abs() < 1.0e-9, "{off:?}");
        let apart = |name: &str, value: f64| match name.ends_with("Pb1/mx_c1") {
            true => -value,
            false => value,
        };
        assert_eq!(other(&apart), None);
    }
}
