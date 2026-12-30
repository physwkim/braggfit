//! A modulated phase for a search that changes the waves of its atoms and nothing else.

use std::f64::consts::TAU;

use crate::magnetic::{self, Complex64, ModulatedAmplitude, ModulatedSums};

use super::Model;
use crate::engine::experiment::{Patterns, Reflections, Stack};
use crate::engine::harmonics::Metric;
use crate::engine::known::resolve;
use crate::engine::magnetic::Built;
use crate::engine::model::{Params, Setup};
use crate::engine::modulated::{ModulatedModel, Waves};
use crate::engine::{EngineError, unsupported};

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

    /// How far two structures are apart, where descriptions with other origins of x4 to x6, inverted ones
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
        let model = self.sums.model();
        for (is_inverted, moments) in [(false, 1.0), (false, -1.0), (true, 1.0), (true, -1.0)] {
            let image = |shift| Image {
                shift,
                is_inverted,
                moments,
                model,
            };
            let turned: Vec<_> = a.iter().map(|atom| image([0.0; 3]).of(atom)).collect();
            let mut ways = Vec::new();
            for (a, b) in turned.iter().zip(&b) {
                for (from, to) in pairs(a).into_iter().zip(pairs(b)) {
                    let [a, b] = [from.parts, to.parts].map(|[c, s]| c.hypot(s));
                    if a > HELD && b > HELD {
                        let [a_way, b_way] = [from.parts, to.parts].map(|[c, s]| s.atan2(c) / TAU);
                        ways.push(Way {
                            orders: model.combination(from.place),
                            turn: a_way - b_way,
                            kind: from.kind,
                            size: a.min(b),
                        });
                    }
                }
                if let (Some(a), Some(b)) = (&a.window, &b.window) {
                    ways.push(Way {
                        orders: a.along,
                        turn: a.centre - b.centre,
                        kind: Kind::Centre,
                        size: 1.0,
                    });
                }
            }
            for shift in shifts(ways, model.waves.len()) {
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
/// x4, x5 and x6, inverted, or with every moment turned round.
#[derive(Clone, Copy)]
struct Image<'a> {
    shift: [f64; 3],
    is_inverted: bool,
    moments: f64,
    model: &'a magnetic::ModulatedModel,
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Filling,
    Shift,
    Moment,
    Vibration,
    Centre,
}

/// One component of a wave of an atom, at `place` of its list.
struct Pair {
    place: usize,
    kind: Kind,
    /// Cosine and sine.
    parts: [f64; 2],
}

/// A wave that comes to its place where `orders` · the shift is `turn` and a whole number.
#[derive(Clone, Copy)]
struct Way {
    orders: [i32; 3],
    turn: f64,
    kind: Kind,
    size: f64,
}

/// The coefficients of a wave where x4 + the shift takes the place of x4; `turn` is the shift
/// times the order.
fn delayed(cosine: &mut f64, sine: &mut f64, turn: f64) {
    let (s, c) = (TAU * turn).sin_cos();
    (*cosine, *sine) = (*cosine * c + *sine * s, *sine * c - *cosine * s);
}

fn pairs(atom: &magnetic::ModulatedAtom) -> Vec<Pair> {
    let mut all = Vec::new();
    let mut add = |place, kind, cosine: &[f64], sine: &[f64]| {
        let parts = cosine.iter().zip(sine).map(|(c, s)| [*c, *s]);
        all.extend(parts.map(|parts| Pair { place, kind, parts }));
    };
    for (place, [cosine, sine]) in atom.fillings.iter().enumerate() {
        add(place, Kind::Filling, &[*cosine], &[*sine]);
    }
    for (place, own) in atom.shifts.iter().enumerate() {
        add(place, Kind::Shift, &own.cosine, &own.sine);
    }
    for (place, own) in (atom.magnetism.iter()).flat_map(|own| own.waves.iter().enumerate()) {
        add(place, Kind::Moment, &own.cosine, &own.sine);
    }
    for (place, own) in atom.vibrations.iter().enumerate() {
        add(place, Kind::Vibration, &own.cosine, &own.sine);
    }
    all
}

/// Where the origin of `count` waves may have gone: a quarter of a period along each, or where as
/// many ways with independent orders lead.
fn shifts(mut ways: Vec<Way>, count: usize) -> Vec<[f64; 3]> {
    /// Of one harmonic, with one wave, two and three: the choices of two and three multiply.
    const WAYS: [usize; 3] = [usize::MAX, 4, 2];
    /// Origins that one choice of ways may leave open.
    const OPEN: i32 = 64;
    let sizes = [
        Kind::Filling,
        Kind::Shift,
        Kind::Moment,
        Kind::Vibration,
        Kind::Centre,
    ]
    .map(|kind| {
        let own = ways.iter().filter(|own| own.kind == kind);
        (kind, own.map(|own| own.size).fold(0.0, f64::max))
    });
    for own in &mut ways {
        let largest = sizes.iter().find(|(kind, _)| *kind == own.kind);
        own.size /= largest.map_or(1.0, |(_, size)| *size);
    }
    ways.sort_by(|a, b| b.size.total_cmp(&a.size));
    let mut kept: Vec<Way> = Vec::new();
    for own in ways {
        if kept.iter().filter(|one| one.orders == own.orders).count() < WAYS[count - 1] {
            kept.push(own);
        }
    }
    // Along a wave that no atom has, any origin will do.
    kept.extend((0..count).map(|wave| Way {
        orders: std::array::from_fn(|i| i32::from(i == wave)),
        turn: 0.0,
        kind: Kind::Centre,
        size: 0.0,
    }));

    let mut all: Vec<[f64; 3]> = (0..4_usize.pow(count as u32))
        .map(|n| std::array::from_fn(|i| 0.25 * f64::from((n >> (2 * i)) as u32 % 4)))
        .collect();
    let mut chosen = vec![0; count];
    choose(&kept, &mut chosen, 0, &mut |ways| {
        let mut rows = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        for (row, own) in rows.iter_mut().zip(ways) {
            *row = own.orders;
        }
        let across: [[i32; 3]; 3] = std::array::from_fn(|i| {
            let [a, b] = [rows[(i + 1) % 3], rows[(i + 2) % 3]];
            std::array::from_fn(|j| {
                let (k, l) = ((j + 1) % 3, (j + 2) % 3);
                a[k] * b[l] - a[l] * b[k]
            })
        });
        let volume: i32 = (0..3).map(|j| rows[0][j] * across[0][j]).sum();
        let steps = volume.abs();
        let open = steps.checked_pow(count as u32).unwrap_or(i32::MAX);
        if steps == 0 || open > OPEN {
            return;
        }
        for n in 0..open {
            let mut rest = n;
            let mut turns = [0.0; 3];
            for (turn, own) in turns.iter_mut().zip(ways) {
                *turn = own.turn + f64::from(rest % steps);
                rest /= steps;
            }
            all.push(std::array::from_fn(|j| {
                let sum: f64 = (0..3).map(|i| turns[i] * f64::from(across[i][j])).sum();
                sum / f64::from(volume)
            }));
        }
    });
    all
}

/// Every choice of as many of `ways` as `chosen` has places, whatever the order.
fn choose(ways: &[Way], chosen: &mut [usize], done: usize, found: &mut dyn FnMut(&[Way])) {
    if done == chosen.len() {
        let own: Vec<Way> = chosen.iter().map(|i| ways[*i]).collect();
        return found(&own);
    }
    let from = if done == 0 { 0 } else { chosen[done - 1] + 1 };
    for i in from..ways.len() {
        chosen[done] = i;
        choose(ways, chosen, done + 1, found);
    }
}

impl Image<'_> {
    fn of(self, atom: &magnetic::ModulatedAtom) -> magnetic::ModulatedAtom {
        let mut atom = atom.clone();
        // An inversion turns a displacement round, and neither a moment nor a tensor.
        let (polar, axial) = if self.is_inverted {
            ([-1.0, 1.0], [1.0, -1.0])
        } else {
            ([1.0; 2], [1.0; 2])
        };
        let one = |own: [&mut f64; 2], place: usize, signs: [f64; 2]| {
            let [cosine, sine] = own;
            *cosine *= signs[0];
            *sine *= signs[1];
            let orders = self.model.combination(place).into_iter();
            let turn = orders.zip(self.shift).map(|(n, by)| f64::from(n) * by);
            delayed(cosine, sine, turn.sum());
        };
        for (n, [cosine, sine]) in (0..).zip(&mut atom.fillings) {
            one([cosine, sine], n, axial);
        }
        for (n, own) in (0..).zip(&mut atom.shifts) {
            for (cosine, sine) in own.cosine.iter_mut().zip(&mut own.sine) {
                one([cosine, sine], n, polar);
            }
        }
        for (n, own) in (0..).zip(&mut atom.vibrations) {
            for (cosine, sine) in own.cosine.iter_mut().zip(&mut own.sine) {
                one([cosine, sine], n, axial);
            }
        }
        if let Some(window) = &mut atom.window {
            window.centre = if self.is_inverted {
                -window.centre
            } else {
                window.centre
            } - (window.along.iter().zip(self.shift))
                .map(|(n, by)| f64::from(*n) * by)
                .sum::<f64>();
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
            for (n, own) in (0..).zip(&mut own.waves) {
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
        let of_crate = |own: &crate::engine::modulated::Satellite| magnetic::Satellite {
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
    use crate::engine::{Radiation, calculate, initial_parameters, observed_intensities};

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

    #[test]
    fn origins_along_several_waves_and_of_listed_harmonics_do_not_differ() {
        let two = ([0.11, 0.23, 0.0], vec![[0.31, 0.0, 0.17]]);
        let of_two = vec![vec![1, 1], vec![1, -1], vec![0, 1]];
        let cases = [
            ((two.0, two.1), of_two, vec![0.13, 0.37]),
            (
                ([0.0, 0.0, 0.29], Vec::new()),
                vec![vec![2], vec![3]],
                vec![0.13],
            ),
        ];
        for ((wave, further), harmonics, shift) in cases {
            let mut setup = modulated(Radiation::Neutron);
            // Without an operation, any origin is as good.
            let text = "data_made\n_cell_length_a 5.1\n_cell_length_b 6.3\n_cell_length_c 7.4\n\
                _cell_angle_alpha 82\n_cell_angle_beta 97\n_cell_angle_gamma 108\n\
                _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n\
                _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                _atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
                Pb1 Pb 0 0 0 1 0.005\n";
            let modulated = setup.phases[0].modulated.take();
            setup.phases[0] = crate::engine::Phase::from_cif_text("g", text.into()).unwrap();
            setup.phases[0].modulated = modulated;
            let own = setup.phases[0].modulated.as_mut().unwrap();
            own.operations.clear();
            own.wave = wave;
            own.further_waves = further;
            own.harmonics = harmonics.clone();
            own.atoms.truncate(1);
            for wave in &mut own.atoms[0].displacement {
                wave.cosine.truncate(1);
                wave.sine.truncate(1);
            }
            own.atoms[0].position.resize(
                harmonics.len(),
                crate::engine::Harmonic {
                    cosine: [0.004, 0.001, -0.007],
                    sine: [0.002, -0.006, 0.0],
                },
            );
            let params = initial_parameters(&setup).unwrap();
            let chosen = wave_names(&setup, "g", &params).unwrap();
            let trial = TrialWaves::new(&setup, "g", &params, &chosen).unwrap();
            let value = |name: &str| params[name].value;
            let here: Vec<f64> = chosen.iter().map(|name| value(name)).collect();
            let there = chosen.iter().map(|name| {
                let (rest, last) = name.rsplit_once('_').unwrap_or((name, ""));
                let place = last.get(1..).and_then(|n| n.parse::<usize>().ok());
                let Some(place) = place.filter(|_| last.starts_with(['c', 's'])) else {
                    return value(name);
                };
                let [mut c, mut s] = ["c", "s"].map(|own| value(&format!("{rest}_{own}{place}")));
                let orders = harmonics[place - 1].iter().zip(&shift);
                delayed(
                    &mut c,
                    &mut s,
                    orders.map(|(n, by)| f64::from(*n) * by).sum(),
                );
                if last.starts_with('c') { c } else { s }
            });
            let there: Vec<f64> = there.collect();
            let ranges = vec![1.0; chosen.len()];
            let off = trial.difference(&here, &there, &ranges, 0.2).unwrap();
            assert!(off < 1.0e-9, "{off}");
        }
    }
}
