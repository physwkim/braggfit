use std::collections::BTreeSet;

use hrpd_engine::{
    Modulated, ModulatedAtom, Period, Phase as Known, Setup, TermSpec, TimeOfFlight, cell_axes,
};
use hrpd_magnetic::Operation;

use super::codes::Codes;
use super::pattern::{Plan, Scope};
use super::phase::reciprocal;
use super::scattering::Kinds;
use super::{ExportError, Loss, at, constant, number};
use crate::convert::{COMPONENTS, DISPLACEMENT, Keepers};
use crate::convert::{axial, fixed, group_of, polar, repeats_of, scalar, tensor, wave_directions};
use crate::model::{Atom, Contribution, Crenel, Modulation, Moment, Param, Superspace};

const AXES: [&str; 3] = ["x", "y", "z"];
const MOMENT: [&str; 3] = ["mx", "my", "mz"];
const TERMS: [&str; 2] = ["c", "s"];
/// The most harmonics of a wave that the program has.
const MOST: usize = 12;

/// A modulated phase with the operations of its superspace group.
pub struct Space<'a> {
    known: &'a Known,
    own: &'a Modulated,
    members: Vec<Operation>,
    order: usize,
    scope: Scope<'a>,
}

/// Why the program has no such modulation.
fn refusal(known: &Known) -> Option<&'static str> {
    let own = known.modulated.as_ref()?;
    let Period::Incommensurate { order } = own.period else {
        return Some("the program has no waves with a fixed phase");
    };
    let order = (order as usize).max(1);
    let longest = own.atoms.iter().map(|atom| {
        let moments = atom.moment.as_ref().map_or(0, |own| own.waves.len());
        let of_nuclei = atom.position.len().max(atom.occupancy.len());
        moments.max(of_nuclei).max(atom.displacement.len())
    });
    let is_counted = |(i, own): (usize, &Vec<i32>)| own[..] == [i as i32 + 1];
    if !own.further_waves.is_empty() {
        Some("more than one wave vector is not written by this version")
    } else if !own.satellites.is_empty() {
        Some("a choice of satellites is not written by this version")
    } else if !own.harmonics.iter().enumerate().all(is_counted) {
        Some("harmonics in another order are not written by this version")
    } else if order > MOST {
        Some("more harmonics than the program has")
    } else if longest.max().is_some_and(|longest| longest > order) {
        Some("harmonics above the order of the satellites")
    } else {
        None
    }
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
        let Period::Incommensurate { order } = own.period else {
            return None;
        };
        let order = (order as usize).max(1);
        let operations = own.operations.iter().map(|text| Operation::parse(text));
        let members = operations.collect::<Result<Vec<_>, _>>().ok();
        let Some(members) = members.and_then(|all| group_of(&all, 1)) else {
            leave("the operations cannot be read");
            return None;
        };
        Some(Self {
            known,
            own,
            members,
            order,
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
        let names = names.each_ref().map(|name| self.name(codes, name));
        let there: Vec<_> = (free.iter())
            .filter(|(pivot, _)| codes.has(&names[*pivot]))
            .collect();
        std::array::from_fn(|k| {
            let moved = |(pivot, direction): &&(usize, [f64; N])| {
                (codes.value(&names[*pivot]) - stored[*pivot]) * direction[k]
            };
            let value = stored[k] + there.iter().map(moved).sum::<f64>();
            let terms = there.iter().filter(|(_, direction)| direction[k] != 0.0);
            let terms = terms.map(|(pivot, own)| (names[*pivot].clone(), gain * own[k]));
            let terms: Vec<_> = terms.collect();
            codes.linear(gain * value, &terms)
        })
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
        let highest = self.order as i32;
        let orders = std::iter::once(0).chain((1..=highest).flat_map(|n| [n, -n]));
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

    pub fn wave(&self, codes: &mut Codes) -> [Param; 3] {
        let names = ["kx", "ky", "kz"].map(str::to_owned);
        let free = fixed(wave_directions(&self.members, 1));
        self.values(codes, &names, &free, self.own.wave, 1.0)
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
        if self.order > 1 && contributions.iter().flatten().any(has_size) {
            let what = format!("the widths of the satellites of {}", self.known.name);
            let reason = "the program has them in all patterns or none";
            codes.leave(what, reason, Loss::Curve);
            return;
        }
        for (plan, own) in plans.iter().zip(contributions) {
            let Some(own) = own.as_mut().filter(|own| own.size_model.item == 0) else {
                continue;
            };
            let mut widths = (1..=self.order).map(|n| {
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
    pub fn header(&self, limit: f64) -> Superspace {
        let mut generators: Vec<_> = (self.own.operations.iter())
            .map(|text| at(operator(text)))
            .collect();
        if generators.is_empty() {
            generators.push(at("x,y,z,t,1".to_owned()));
        }
        let mut kinds = self.letters();
        if kinds.is_empty() {
            kinds.push('D');
        }
        let order = self.order as i32;
        Superspace {
            generators,
            kinds: at(kinds),
            harmonics: (1..=order).map(|n| at(vec![n])).collect(),
            orders: vec![at(order)],
            limits: vec![at(number(limit))],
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
                count = moment.waves.len().min(self.order);
                if has_waves {
                    count = self.order;
                }
                for n in 1..=count {
                    let wave = moment.waves.get(n - 1);
                    let stored = wave.map_or([0.0; 6], |own| joined(own.cosine, own.sine));
                    let names = waved(&label, MOMENT, n);
                    let free = keepers.of_harmonic(n, &axial);
                    values.extend(self.values(codes, &names, &free, stored, 1.0));
                }
            } else if moment.is_some() {
                is_unseen = true;
                let prefix = self.name(codes, &format!("{label}/m"));
                codes.claim_all(&prefix);
            }
            let mut count = count as i32;
            if let Some(own) = own.filter(|_| has_waves) {
                count = -(self.order as i32);
                let orbit = group
                    .expand_sites(&[site.xyz], crate::convert::TOLERANCE)
                    .map_err(super::phase::upstream)?;
                let share = orbit.fractional_xyz.len() as f64 / group.operations().len() as f64;
                let of = (own, label.as_str(), site.u_aniso.is_some());
                atom.modulation = Some(self.waves(of, &keepers, share, &letters, codes));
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

    fn waves(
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
        for n in 1..=self.order {
            if letters.contains('D') {
                let wave = own.position.get(n - 1);
                let stored = wave.map_or([0.0; 6], |own| joined(own.cosine, own.sine));
                let free = keepers.of_harmonic(n, &polar);
                let names = waved(label, AXES, n);
                let values = self.values(codes, &names, &free, stored, 1.0);
                made.positions.extend(values);
            }
            if letters.contains('O') {
                let stored = own.occupancy.get(n - 1).copied().unwrap_or_default();
                let free = keepers.of_harmonic(n, &scalar);
                let names = waved(label, ["occ"], n);
                let values = self.values(codes, &names, &free, stored, share);
                made.occupancies.extend(values);
            }
            let wave = own.displacement.get(n - 1);
            let term = |list: &[f64], k: usize| list.get(k).copied().unwrap_or(0.0);
            if letters.contains('B') {
                let mut values = [Param::default(); 2];
                if !is_tensor {
                    let stored =
                        wave.map_or([0.0; 2], |own| [term(&own.cosine, 0), term(&own.sine, 0)]);
                    let free = keepers.of_harmonic(n, &scalar);
                    let names = waved(label, ["uiso"], n);
                    values = self.values(codes, &names, &free, stored, 1.0 / DISPLACEMENT);
                }
                made.displacements.extend(values);
            }
            if letters.contains('U') {
                let mut values = [Param::default(); 12];
                if is_tensor {
                    let stored = std::array::from_fn(|i| {
                        wave.map_or(0.0, |own| term([&own.cosine, &own.sine][i / 6], i % 6))
                    });
                    let free = keepers.of_harmonic(n, &tensor);
                    let names = waved(label, COMPONENTS, n);
                    let ours: [Param; 12] = self.values(codes, &names, &free, stored, 1.0);
                    values = std::array::from_fn(|i| ours[i / 6 * 6 + PLACES[i % 6]]);
                }
                made.tensors.extend(values);
            }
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
                centre: constant(0.0),
                width: constant(0.0),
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

/// Where the program's 11 22 33 12 13 23 stand in our order.
const PLACES: [usize; 6] = [0, 1, 2, 5, 4, 3];

fn joined(cosine: [f64; 3], sine: [f64; 3]) -> [f64; 6] {
    std::array::from_fn(|i| [cosine, sine][i / 3][i % 3])
}

fn waved<const N: usize, const M: usize>(
    label: &str,
    parts: [&str; N],
    harmonic: usize,
) -> [String; M] {
    std::array::from_fn(|i| format!("{label}/{}_{}{harmonic}", parts[i % N], TERMS[i / N]))
}

/// `-x,y+1/2,z,-t,1` of `-x1,x2+1/2,x3,-x4`.
fn operator(text: &str) -> String {
    let mut text: String = text.to_lowercase().split_whitespace().collect();
    for (ours, own) in [("x1", "x"), ("x2", "y"), ("x3", "z"), ("x4", "t")] {
        text = text.replace(ours, own);
    }
    let mut items: Vec<&str> = text.split(',').collect();
    let reversal = match items.last() {
        Some(&("-1" | "\u{2212}1")) => "-1",
        _ => "1",
    };
    items.truncate(4);
    format!("{},{reversal}", items.join(","))
}
