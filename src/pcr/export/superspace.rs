use std::collections::BTreeSet;

use crate::engine::{
    Modulated, ModulatedAtom, Period, Phase as Known, Setup, TermSpec, TimeOfFlight, cell_axes,
};
use crate::magnetic::{Operation, SatelliteNumbers};

use super::codes::Codes;
use super::pattern::{Plan, Scope};
use super::phase::reciprocal;
use super::scattering::Kinds;
use super::{ExportError, Loss, at};
use crate::pcr::convert::{COMPONENTS, DISPLACEMENT, Harmonic, Keepers, WaveMatrix, names_of};
use crate::pcr::convert::{axial, group_of, polar, repeats_of, scalar, tensor, wave_directions};
use crate::pcr::mcif::superspace::total;
use crate::pcr::model::{Atom, Contribution, Crenel, Modulation, Moment, Param, Superspace};
use crate::pcr::text::Number;

const AXES: [&str; 3] = ["x", "y", "z"];
const MOMENT: [&str; 3] = ["mx", "my", "mz"];
/// The most harmonics of a wave that the program has.
const MOST: usize = 12;

/// A modulated phase with the operations of its superspace group.
pub struct Space<'a> {
    known: &'a Known,
    own: &'a Modulated,
    members: Vec<Operation>,
    waves: Vec<[f64; 3]>,
    /// Those of Q_coeff: first the ones with amplitudes, by their place in the lists of an atom.
    harmonics: Vec<Harmonic>,
    satellites: SatelliteNumbers,
    /// Places in those lists that have nothing in them and no satellites.
    empty: Vec<usize>,
    scope: Scope<'a>,
}

/// Why the program has no such modulation.
fn refusal(known: &Known) -> Option<&'static str> {
    let own = known.modulated.as_ref()?;
    if !matches!(own.period, Period::Incommensurate { .. }) {
        return Some("the program has no waves with a fixed phase");
    }
    let has_window = own.atoms.iter().any(|atom| atom.crenel.is_some());
    if has_window && !own.further_waves.is_empty() {
        return Some("the program stops on a crenel beside several wave vectors");
    }
    let satellites = own.numbers();
    let mut wanted = satellites.wanted().filter_map(|n| satellites.orders(n));
    if wanted.any(|own| total(own) as usize > MOST) {
        return Some("more harmonics than the program has");
    }
    let mut full = (0..longest(own)).filter(|place| !is_empty(own, *place));
    let is_shown = |place: usize| {
        let number = satellites.number(own.harmonic(place));
        number.is_some_and(|n| satellites.wanted().any(|wanted| wanted == n.abs()))
    };
    (!full.all(is_shown)).then_some("amplitudes of a harmonic whose satellites are left out")
}

/// How many harmonics some atom has amplitudes for.
fn longest(own: &Modulated) -> usize {
    let lengths = own.atoms.iter().map(|atom| {
        let moments = atom.moment.as_ref().map_or(0, |own| own.waves.len());
        let of_nuclei = atom.position.len().max(atom.occupancy.len());
        moments.max(of_nuclei).max(atom.displacement.len())
    });
    lengths.max().unwrap_or(0)
}

/// Whether the amplitudes of the harmonic at `place` are all zero.
fn is_empty(own: &Modulated, place: usize) -> bool {
    let is_zero = |list: &[f64]| list.iter().all(|v| *v == 0.0);
    own.atoms.iter().all(|atom| {
        let position = atom.position.get(place);
        let displacement = atom.displacement.get(place);
        let moment = (atom.moment.as_ref()).and_then(|own| own.waves.get(place));
        position.is_none_or(|own| is_zero(&own.cosine) && is_zero(&own.sine))
            && displacement.is_none_or(|own| is_zero(&own.cosine) && is_zero(&own.sine))
            && moment.is_none_or(|own| is_zero(&own.cosine) && is_zero(&own.sine))
            && atom.occupancy.get(place).is_none_or(|own| is_zero(own))
    })
}

/// Whether the widths of the satellites of a phase have a place, that of a size model.
pub fn has_widths(setup: &Setup, place: usize) -> bool {
    let known = &setup.phases[place];
    known.modulated.is_some()
        && refusal(known).is_none()
        && TimeOfFlight::of(setup).is_none()
        && !(setup.terms.iter())
            .any(|t| matches!(t.spec(), Some(TermSpec::Size { phase, .. }) if phase == place))
}

impl<'a> Space<'a> {
    /// `None` where the program has no such phase, which is then named.
    pub fn new(scope: Scope<'a>, known: &'a Known, codes: &mut Codes) -> Option<Self> {
        let own = known.modulated.as_ref()?;
        let mut leave = |reason: &str| {
            let what = format!("the modulation of {}", known.name);
            codes.leave(what, reason, Loss::Curve);
        };
        if let Some(reason) = refusal(known) {
            leave(reason);
            return None;
        }
        let waves: Vec<_> = own.waves().collect();
        let operations = own.operations.iter().map(|text| Operation::parse(text));
        let members = operations.collect::<Result<Vec<_>, _>>().ok();
        let Some(members) = members.and_then(|all| group_of(&all, waves.len())) else {
            leave("the operations cannot be read");
            return None;
        };
        let satellites = own.numbers();
        let mut wanted: Vec<_> = (satellites.wanted())
            .filter_map(|n| satellites.orders(n))
            .collect();
        let mut harmonics = Vec::new();
        let mut empty = Vec::new();
        for place in 0..longest(own) {
            let orders = own.harmonic(place);
            let number = place + 1;
            match wanted.iter().position(|own| *own == orders) {
                Some(at) => {
                    wanted.remove(at);
                    harmonics.push(Harmonic { orders, number });
                }
                None => empty.push(number),
            }
        }
        for orders in wanted {
            let number = harmonics.len() + empty.len() + 1;
            harmonics.push(Harmonic { orders, number });
        }
        if harmonics.is_empty() {
            let mut orders = [0; 3];
            orders[0] = 1;
            harmonics.push(Harmonic { orders, number: 1 });
        }
        Some(Self {
            known,
            own,
            members,
            waves,
            harmonics,
            satellites,
            empty,
            scope,
        })
    }

    pub fn symbol(&self) -> &'static str {
        let inverts = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
        if self.members.iter().any(|own| own.rotation == inverts) {
            "P -1"
        } else {
            "P 1"
        }
    }

    /// What the intensities of the program have more, as it counts every atom several times.
    pub fn points(&self) -> f64 {
        repeats_of(&self.members).powi(2)
    }

    fn name(&self, codes: &Codes, rest: &str) -> String {
        let name = format!("{}/{rest}", self.known.name);
        self.scope.name(codes, &name)
    }

    /// `gain` times values of which those at the pivots of `free` are parameters.
    fn values<const N: usize>(
        &self,
        codes: &mut Codes,
        names: &[String; N],
        free: &[(usize, [f64; N])],
        stored: [f64; N],
        gain: f64,
    ) -> [Param; N] {
        let free: Vec<_> = (free.iter()).map(|(at, own)| (*at, own.to_vec())).collect();
        let all = self.all_values(codes, names, &free, &stored, gain);
        std::array::from_fn(|i| all[i])
    }

    fn all_values(
        &self,
        codes: &mut Codes,
        names: &[String],
        free: &[(usize, Vec<f64>)],
        stored: &[f64],
        gain: f64,
    ) -> Vec<Param> {
        let names: Vec<_> = names.iter().map(|name| self.name(codes, name)).collect();
        let there: Vec<_> = (free.iter())
            .filter(|(pivot, _)| codes.has(&names[*pivot]))
            .collect();
        let own = |k: usize| {
            let moved = |(pivot, direction): &&(usize, Vec<f64>)| {
                (codes.value(&names[*pivot]) - stored[*pivot]) * direction[k]
            };
            let value = stored[k] + there.iter().map(moved).sum::<f64>();
            let terms = there.iter().filter(|(_, direction)| direction[k] != 0.0);
            let terms = terms.map(|(pivot, own)| (names[*pivot].clone(), gain * own[k]));
            let terms: Vec<_> = terms.collect();
            codes.linear(gain * value, &terms)
        };
        (0..names.len()).map(own).collect()
    }

    /// Those of the first `count` harmonics, with M components each, or of all where the site takes
    /// one of these to a later one. `stored` has those at a place in the lists of an atom.
    fn amplitudes<const M: usize>(
        &self,
        codes: &mut Codes,
        (label, parts): (&str, &[&str]),
        (keepers, matrix): (&Keepers, WaveMatrix),
        count: usize,
        stored: &dyn Fn(usize) -> [f64; M],
        gain: f64,
    ) -> Vec<[Param; M]> {
        let all = &self.harmonics;
        let sets = keepers.sets(all, count);
        let sets = sets.or_else(|_| keepers.sets(all, all.len()));
        let sets = sets.unwrap_or_else(|_| all.iter().map(|own| vec![*own]).collect());
        let mut made = vec![[Param::default(); M]; sets.iter().map(Vec::len).sum()];
        for set in sets {
            let names = names_of(&set, label, parts);
            let free = keepers.wave::<M>(&set, matrix);
            let stored: Vec<f64> = set.iter().flat_map(|own| stored(own.number - 1)).collect();
            let values = self.all_values(codes, &names, &free, &stored, gain);
            for (own, values) in set.iter().zip(values.as_chunks().0) {
                if let Some(place) = all.iter().position(|other| other == own) {
                    made[place] = *values;
                }
            }
        }
        made
    }

    /// The file of the reflections of a Le Bail fit. The program wants numbers on the second line,
    /// reads it with intensities only, passes over the two numbers after the multiplicity, and
    /// leaves an intensity of 0 at 0.
    pub fn listed(
        &self,
        hkls: &[[f64; 3]],
        areas: &[Option<f64>],
        (what, codes): (&str, &mut Codes),
    ) -> String {
        if self.waves.len() > 1 {
            let reason = "a file of reflections of several wave vectors";
            codes.leave(what, reason, Loss::Curve);
        }
        let [x, y, z] = self.own.wave;
        let mut text = format!("Reflections of {}\n{} 0 0.0\n", self.known.name, hkls.len());
        text += &format!("Number of propagation vectors: 1\n  1 {x:?} {y:?} {z:?}\n");
        let (_, back) = cell_axes(self.known.cell());
        for (hkl, area) in hkls.iter().zip(areas) {
            let Some(([h, k, l], order, multiplicity)) = self.numbered(*hkl) else {
                codes.leave(what, "a reflection that is no satellite", Loss::Curve);
                continue;
            };
            let across = |j: usize| (0..3).map(|i| hkl[i] * back[i][j]).sum::<f64>();
            let s = 0.5 * (0..3).map(|j| across(j).powi(2)).sum::<f64>().sqrt();
            let area = area.filter(|area| *area > 0.0).unwrap_or(1.0);
            text += &format!("{h:4}{k:4}{l:4}{order:4}{multiplicity:6} 1 1 {s:.6} {area:?}\n");
        }
        text
    }

    /// The indices, the order and the multiplicity of the reflection that lies there.
    fn numbered(&self, hkl: [f64; 3]) -> Option<([i32; 3], i32, usize)> {
        let orders = self
            .harmonics
            .iter()
            .flat_map(|own| [own.orders[0], -own.orders[0]]);
        let orders = std::iter::once(0).chain(orders);
        let away = |order: i32| -> [f64; 3] {
            std::array::from_fn(|i| hkl[i] - f64::from(order) * self.own.wave[i])
        };
        let far = |own: &[f64; 3]| own.iter().map(|v| (v - v.round()).abs()).sum::<f64>();
        let mut known = orders.map(|order| (order, away(order)));
        let (order, main) = known.find(|(_, main)| far(main) < 1.0e-3)?;
        let main = main.map(|v| v.round() as i32);
        let mut family = BTreeSet::new();
        for member in &self.members {
            let own = &member.extra[0];
            let turned: [i32; 3] = std::array::from_fn(|j| {
                let rotated = (0..3).map(|i| main[i] * member.rotation[i][j]);
                rotated.sum::<i32>() + order * own.index[j]
            });
            let order = order * own.waves[0];
            family.extend([(turned, order), (turned.map(|v| -v), -order)]);
        }
        Some((main, order, family.len()))
    }

    pub fn waves(&self, codes: &mut Codes) -> Vec<[Param; 3]> {
        let ends = (1..=self.waves.len()).map(|n| match n {
            1 => String::new(),
            n => format!("_{n}"),
        });
        let names = ends.flat_map(|end| ["kx", "ky", "kz"].map(|own| format!("{own}{end}")));
        let names: Vec<String> = names.collect();
        let free = wave_directions(&self.members, self.waves.len());
        let stored = self.waves.as_flattened();
        let values = self.all_values(codes, &names, &free, stored, 1.0);
        values.as_chunks().0.to_vec()
    }

    /// The widths of the satellites, those of all patterns when one has them.
    pub fn widths(
        &self,
        plans: &[Plan],
        contributions: &mut [Option<Contribution>],
        codes: &mut Codes,
    ) {
        let place_in = |plan: &Plan| {
            plan.phases
                .iter()
                .position(|own| own.name == self.known.name)
        };
        let is_there = |plan: &Plan| {
            let place = place_in(plan);
            place.is_some_and(|own| {
                let is_own = |term: &TermSpec| matches!(term, TermSpec::SatelliteSize { phase } if *phase == own);
                has_widths(plan.setup, own) && plan.terms.iter().any(is_own)
            })
        };
        if !plans.iter().any(is_there) {
            return;
        }
        let has_size = |own: &Contribution| own.size_model.item != 0;
        if self.harmonics.len() > 1 && contributions.iter().flatten().any(has_size) {
            let what = format!("the widths of the satellites of {}", self.known.name);
            let reason = "the program has them in all patterns or none";
            codes.leave(what, reason, Loss::Curve);
            return;
        }
        for (plan, own) in plans.iter().zip(contributions) {
            let Some(own) = own.as_mut().filter(|own| own.size_model.item == 0) else {
                continue;
            };
            let mut widths = self.harmonics.iter().map(|own| {
                let n = self.satellites.number(own.orders).map_or(0, i32::abs);
                let name = format!("{}/satellite_size{n}", self.known.name);
                let name = plan.scope.name(codes, &name);
                if is_there(plan) {
                    codes.scaled(&name, 1.0)
                } else {
                    Param::default()
                }
            });
            own.size_model = at(8);
            own.widths.lor_siz = widths.next().unwrap_or_default();
            own.broadening = widths.collect();
        }
    }

    fn atom(&self, label: &str) -> Option<&'a ModulatedAtom> {
        self.own.atoms.iter().find(|own| own.site == label)
    }

    /// The letters of the parts that some atom has.
    fn letters(&self) -> String {
        let is_tensor = |own: &ModulatedAtom| {
            let sites = self.known.sites();
            (sites.iter()).any(|site| site.label == own.site && site.u_aniso.is_some())
        };
        let is_there = |has: &dyn Fn(&ModulatedAtom) -> bool| self.own.atoms.iter().any(has);
        [
            ('D', is_there(&|own| !own.position.is_empty())),
            ('O', is_there(&|own| !own.occupancy.is_empty())),
            (
                'B',
                is_there(&|own| !own.displacement.is_empty() && !is_tensor(own)),
            ),
            (
                'U',
                is_there(&|own| !own.displacement.is_empty() && is_tensor(own)),
            ),
            ('C', is_there(&|own| own.crenel.is_some())),
        ]
        .into_iter()
        .filter_map(|(letter, is_there)| is_there.then_some(letter))
        .collect()
    }

    /// `limit` is the largest sin θ/λ of the patterns.
    pub fn header(&self, limit: f64, codes: &mut Codes) -> Superspace {
        let mut generators: Vec<_> = (self.own.operations.iter())
            .map(|text| at(operator(text, 3 + self.waves.len())))
            .collect();
        if generators.is_empty() {
            generators.push(at(["x,y,z,t,1", "x,y,z,t,u,1", "x,y,z,t,u,v,1"]
                [self.waves.len() - 1]
                .to_owned()));
        }
        let mut kinds = self.letters();
        if kinds.is_empty() {
            kinds.push('D');
        }
        let waves = self.waves.len();
        let highest = |wave: usize| {
            let own = self.harmonics.iter().map(|own| own.orders[wave].abs());
            own.max().unwrap_or(1).max(1)
        };
        Superspace {
            generators,
            kinds: at(kinds),
            harmonics: (self.harmonics.iter())
                .map(|own| at(own.orders[..waves].to_vec()))
                .collect(),
            orders: (0..waves).map(|wave| at(highest(wave))).collect(),
            limits: vec![at(codes.number("the largest sin θ/λ", limit)); waves],
        }
    }

    /// Gives the written atoms their waves and moments.
    pub fn dress(
        &self,
        plan: &Plan,
        atoms: &mut [Atom],
        kinds: &Kinds,
        codes: &mut Codes,
    ) -> Result<(), ExportError> {
        let letters = self.letters();
        let group = self.known.space_group();
        let mut is_unseen = false;
        for (atom, site) in atoms.iter_mut().zip(self.known.sites()) {
            let own = self.atom(&site.label);
            let has_waves = own.is_some_and(|own| {
                !own.position.is_empty()
                    || !own.occupancy.is_empty()
                    || !own.displacement.is_empty()
                    || own.crenel.is_some()
            });
            let label = site.label.replace('/', "_");
            self.pass_over(&label, codes);
            let keepers = Keepers::new(&self.members, site.xyz);
            let moment = own.and_then(|own| own.moment.as_ref());
            let mut count = 0;
            let mut values = Vec::new();
            if let Some(moment) = moment.filter(|_| plan.is_neutron) {
                let element = site.element.to_ascii_uppercase();
                let kind = kinds.name(&self.known.name, &site.label);
                if kind != element {
                    let reason = "the program has one length for all magnetic atoms of an element";
                    let what = format!("{}/{}", self.known.name, site.label);
                    codes.leave(what, reason, Loss::Curve);
                }
                atom.kind = kinds
                    .magnetic_name(&self.known.name, &site.label)
                    .to_owned();
                let names = MOMENT.map(|part| format!("{label}/{part}"));
                let free = keepers.still(0, &axial);
                values.extend(self.values(codes, &names, &free, moment.mean, 1.0));
                let given = moment.waves.len();
                count = (self.harmonics.iter())
                    .filter(|own| own.number <= given || has_waves)
                    .count();
                let stored = |place: usize| {
                    let wave = moment.waves.get(place);
                    wave.map_or([0.0; 6], |own| joined(own.cosine, own.sine))
                };
                let of = (label.as_str(), &MOMENT[..]);
                let made = self.amplitudes(codes, of, (&keepers, &axial), count, &stored, 1.0);
                count = made.len();
                values.extend(made.into_iter().flatten());
            } else if moment.is_some() {
                is_unseen = true;
                let prefix = self.name(codes, &format!("{label}/m"));
                codes.claim_all(&prefix);
            }
            let mut count = count as i32;
            if let Some(own) = own.filter(|_| has_waves) {
                let orbit = group
                    .expand_sites(&[site.xyz], crate::pcr::convert::TOLERANCE)
                    .map_err(super::phase::upstream)?;
                let share = orbit.fractional_xyz.len() as f64 / group.operations().len() as f64;
                let of = (own, label.as_str(), site.u_aniso.is_some());
                let mut waves = self.dressing(of, &keepers, share, &letters, codes);
                let used = [
                    used(&waves.positions, 6),
                    used(&waves.occupancies, 2),
                    used(&waves.displacements, 2),
                    used(&waves.tensors, 12),
                    used(values.get(3..).unwrap_or_default(), 6),
                ];
                let longest = used.into_iter().fold(1, usize::max);
                waves.positions.truncate(6 * longest);
                waves.occupancies.truncate(2 * longest);
                waves.displacements.truncate(2 * longest);
                waves.tensors.truncate(12 * longest);
                values.truncate(3 + 6 * longest);
                atom.modulation = Some(waves);
                count = -(longest as i32);
            }
            let most = if has_waves { 4 } else { 6 };
            if count.abs() > most {
                let what = format!("the harmonics of {}/{}", self.known.name, site.label);
                let reason = format!("the program reads no more than {most} of such an atom");
                codes.leave(what, &reason, Loss::Program);
            }
            atom.moment = Some(Moment {
                numbers: at([count, 0]),
                values,
                spherical: false,
            });
        }
        if is_unseen {
            let what = format!("the moments of {}", self.known.name);
            codes.leave(what, "X-rays do not see them", Loss::Refinement);
        }
        Ok(())
    }

    /// The amplitudes at an empty place of the lists, which are zero and stay so.
    fn pass_over(&self, label: &str, codes: &mut Codes) {
        for number in &self.empty {
            let set = [Harmonic {
                orders: [0; 3],
                number: *number,
            }];
            let parts = [&AXES[..], &MOMENT, &["occ", "uiso"], &COMPONENTS].concat();
            for name in names_of(&set, label, &parts) {
                let name = self.name(codes, &name);
                if !codes.is_active(&name) {
                    codes.claim(&name);
                }
            }
        }
    }

    fn dressing(
        &self,
        (own, label, is_tensor): (&ModulatedAtom, &str, bool),
        keepers: &Keepers,
        share: f64,
        letters: &str,
        codes: &mut Codes,
    ) -> Modulation {
        let edges = reciprocal(self.known.cell());
        let tensor = tensor(edges);
        let mut made = Modulation::default();
        let count = self.harmonics.len();
        if letters.contains('D') {
            let stored = |place: usize| {
                let wave = own.position.get(place);
                wave.map_or([0.0; 6], |own| joined(own.cosine, own.sine))
            };
            let of = (label, &AXES[..]);
            let values = self.amplitudes(codes, of, (keepers, &polar), count, &stored, 1.0);
            made.positions = values.into_iter().flatten().collect();
        }
        if letters.contains('O') {
            let stored = |place: usize| own.occupancy.get(place).copied().unwrap_or_default();
            let of = (label, &["occ"][..]);
            let values = self.amplitudes(codes, of, (keepers, &scalar), count, &stored, share);
            made.occupancies = values.into_iter().flatten().collect();
        }
        let term = |place: usize, i: usize, parts: usize| {
            let wave = own.displacement.get(place)?;
            let of = [&wave.cosine, &wave.sine][i / parts];
            of.get(i % parts).copied()
        };
        if letters.contains('B') {
            let mut values = vec![[Param::default(); 2]; count];
            if !is_tensor {
                let stored =
                    |place: usize| std::array::from_fn(|i| term(place, i, 1).unwrap_or(0.0));
                let of = (label, &["uiso"][..]);
                let gain = 1.0 / DISPLACEMENT;
                values = self.amplitudes(codes, of, (keepers, &scalar), count, &stored, gain);
            }
            made.displacements = values.into_iter().flatten().collect();
        }
        if letters.contains('U') {
            let mut values = vec![[Param::default(); 12]; count];
            if is_tensor {
                let stored =
                    |place: usize| std::array::from_fn(|i| term(place, i, 6).unwrap_or(0.0));
                let of = (label, &COMPONENTS[..]);
                let ours = self.amplitudes(codes, of, (keepers, &tensor), count, &stored, 1.0);
                let placed =
                    |own: [Param; 12]| std::array::from_fn(|i| own[i / 6 * 6 + PLACES[i % 6]]);
                values = ours.into_iter().map(placed).collect();
            }
            made.tensors = values.into_iter().flatten().collect();
        }
        if letters.contains('C') {
            made.crenel = Some(self.crenel((own, label, is_tensor), keepers, codes));
        }
        made
    }

    fn crenel(
        &self,
        (own, label, is_tensor): (&ModulatedAtom, &str, bool),
        keepers: &Keepers,
        codes: &mut Codes,
    ) -> Crenel {
        let Some(crenel) = &own.crenel else {
            return Crenel {
                centre: Param::default(),
                width: Param::default(),
                positions: Vec::new(),
                tensors: Vec::new(),
            };
        };
        let of_window = [
            ("crenel_centre", crenel.centre),
            ("crenel_width", crenel.width),
        ];
        let [[centre], [width]] = of_window.map(|(name, stored)| {
            let names = [format!("{label}/{name}")];
            self.values(codes, &names, &[(0, [1.0])], [stored], 1.0)
        });
        if !is_tensor && !crenel.displacement.is_empty() {
            let what = format!("the displacements in the crenel of {label}");
            codes.leave(what, "the program has them as tensors", Loss::Curve);
        }
        let keepers = keepers.of_crenel(crenel.centre);
        let tensor = tensor(reciprocal(self.known.cell()));
        let mut positions = Vec::new();
        for (stored, n) in crenel.position.iter().zip(1..) {
            let names = AXES.map(|part| format!("{label}/{part}_l{n}"));
            let free = keepers.still(n, &polar);
            positions.extend(self.values(codes, &names, &free, *stored, 1.0));
        }
        let mut tensors = Vec::new();
        for (stored, n) in crenel.displacement.iter().filter(|_| is_tensor).zip(1..) {
            let stored = std::array::from_fn(|k| stored.get(k).copied().unwrap_or(0.0));
            let names = COMPONENTS.map(|part| format!("{label}/{part}_l{n}"));
            let free = keepers.still(n, &tensor);
            let ours: [Param; 6] = self.values(codes, &names, &free, stored, 1.0);
            tensors.extend(PLACES.map(|k| ours[k]));
        }
        Crenel {
            centre,
            width,
            positions,
            tensors,
        }
    }
}

/// How many harmonics of `parts` values each there are up to the last that is not zero.
fn used(values: &[Param], parts: usize) -> usize {
    let is_active =
        |own: &Param| own.item.value != Number::default() || own.item.code != Number::default();
    let last = values.iter().rposition(is_active);
    last.map_or(0, |at| at / parts + 1)
}

/// Where the program's 11 22 33 12 13 23 stand in our order.
const PLACES: [usize; 6] = [0, 1, 2, 5, 4, 3];

fn joined(cosine: [f64; 3], sine: [f64; 3]) -> [f64; 6] {
    std::array::from_fn(|i| [cosine, sine][i / 3][i % 3])
}

/// `-x,y+1/2,z,-t,1` of `-x1,x2+1/2,x3,-x4`.
fn operator(text: &str, dimension: usize) -> String {
    let mut text: String = text.to_lowercase().split_whitespace().collect();
    for (ours, own) in [
        ("x1", "x"),
        ("x2", "y"),
        ("x3", "z"),
        ("x4", "t"),
        ("x5", "u"),
        ("x6", "v"),
    ] {
        text = text.replace(ours, own);
    }
    let mut items: Vec<&str> = text.split(',').collect();
    let reversal = match items.last() {
        Some(&("-1" | "\u{2212}1")) => "-1",
        _ => "1",
    };
    items.truncate(dimension);
    format!("{},{reversal}", items.join(","))
}
