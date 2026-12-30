//! The layers of a crystal along c as a phase with stacking faults whose layers follow each other
//! without one.

use std::collections::BTreeSet;
use std::sync::Arc;

use crate::engine::{
    Average, EngineError, Formula, Phase, Quantity, Site, StackCount, StackLayer, StackSpread,
    StackTransition, Stacked, State,
};
use phasesmith_crystallography::{SpaceGroup, UnitCell};
use phasesmith_io::space_group_settings_for_cell;
use serde::{Deserialize, Serialize};

use super::lower::placed_exactly;
use super::{LowerSymmetry, mentioned, operation_text, refuse, replaced, types, written};
use crate::project::{Snapshot, renew, specs, structures};

/// What [`crate::project::Command::StackLayers`] does.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackLayers {
    pub phase: String,
    /// Element or label of the atoms that mark the layers: each plane of them is one, and one of
    /// them is its origin.
    pub origin: String,
}

/// Å, within which two atoms or shifts are the same.
const SAME: f64 = 0.005;
/// Å, between the heights of atoms of one plane.
const FLAT: f64 = 0.1;

/// From -1/2, which is left out, to 1/2.
fn near(v: f64) -> f64 {
    let v = v - v.round();
    if v < 1.0e-5 - 0.5 { v + 1.0 } else { v }
}

/// From 0 to 1, with what is almost 1 at 0.
fn inside(v: f64) -> f64 {
    let v = v.rem_euclid(1.0);
    if v > 1.0 - 1.0e-9 { 0.0 } else { v }
}

struct Crystal<'a> {
    own: &'a Phase,
    sites: Vec<Site>,
    /// Edges of the cell of one layer (Å).
    edges: [f64; 3],
}

/// Atoms by their number, with their places from the origin of the layer in its cell.
type Content = Vec<(usize, [f64; 3])>;

struct Layer {
    /// By number of the content that it has.
    kind: usize,
    origin: usize,
}

impl Crystal<'_> {
    fn is_near(&self, by: [f64; 3]) -> bool {
        (by.iter().zip(self.edges)).all(|(by, edge)| (by * edge).abs() < SAME)
    }

    fn are_alike(&self, a: usize, b: usize) -> bool {
        let [one, two] = [a, b].map(|i| &self.sites[i]);
        let close = |a: f64, b: f64| (a - b).abs() < 1.0e-4;
        let u = match (one.u_aniso, two.u_aniso) {
            (Some(a), Some(b)) => a.iter().zip(b).all(|(a, b)| close(*a, b)),
            (None, None) => match (one.u_iso, two.u_iso) {
                (Some(a), Some(b)) => close(a, b),
                (a, b) => a == b,
            },
            _ => false,
        };
        let [a, b] = [&one.label, &two.label];
        u && one.element == two.element
            && close(one.occupancy, two.occupancy)
            && self.own.form_factors.get(a) == self.own.form_factors.get(b)
            && self.own.lengths.get(a) == self.own.lengths.get(b)
            && self.own.shells.get(a) == self.own.shells.get(b)
            && self.own.anomalous.sites.get(a) == self.own.anomalous.sites.get(b)
    }

    fn content(&self, atoms: &[usize], origin: usize, count: f64) -> Content {
        let from = self.sites[origin].xyz;
        let place = |&atom: &usize| {
            let by: [f64; 3] = std::array::from_fn(|i| self.sites[atom].xyz[i] - from[i]);
            (atom, [near(by[0]), near(by[1]), near(by[2]) * count])
        };
        atoms.iter().map(place).collect()
    }

    fn is_same(&self, one: &Content, other: &Content) -> bool {
        one.len() == other.len()
            && one.iter().all(|&(atom, at)| {
                other.iter().any(|&(own, place)| {
                    let by = [
                        near(at[0] - place[0]),
                        near(at[1] - place[1]),
                        at[2] - place[2],
                    ];
                    self.is_near(by) && self.are_alike(atom, own)
                })
            })
    }

    /// The planes of the origins from below, each with the atoms that are nearer to it than to any
    /// other. One halfway belongs to the plane below it.
    fn planes(&self, origins: &[usize], height: f64) -> Vec<(Vec<usize>, Vec<usize>)> {
        let z = |i: usize| self.sites[i].xyz[2];
        let mut sorted = origins.to_vec();
        sorted.sort_by(|&a, &b| inside(z(a)).total_cmp(&inside(z(b))));
        let mut planes: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
        for atom in sorted {
            let own = planes.iter_mut().find(|(some, _)| {
                (some.iter()).any(|&own| (near(z(own) - z(atom)) * height).abs() < FLAT)
            });
            match own {
                Some((some, _)) => some.push(atom),
                None => planes.push((vec![atom], Vec::new())),
            }
        }
        for atom in 0..self.sites.len() {
            let from = |plane: &(Vec<usize>, Vec<usize>)| near(z(atom) - z(plane.0[0]));
            let all = (0..planes.len()).map(|plane| (plane, from(&planes[plane])));
            let nearest = all.reduce(|best, own| {
                let by = own.1.abs() - best.1.abs();
                match by < -1.0e-5 || (by < 1.0e-5 && own.1 > best.1) {
                    true => own,
                    false => best,
                }
            });
            if let Some((plane, _)) = nearest {
                planes[plane].1.push(atom);
            }
        }
        planes
    }

    /// From the origin of a layer to that of one above it, in the edges of the cell of a layer.
    fn shift(&self, from: usize, to: usize, count: usize) -> [f64; 3] {
        let [from, to] = [from, to].map(|i| self.sites[i].xyz);
        let up = match inside(to[2] - from[2]) {
            up if count == 1 || up * self.edges[2] < SAME => 1.0,
            up => up,
        };
        let within = |i: usize| match inside(to[i] - from[i]) {
            v if (1.0 - v) * self.edges[i] < SAME => 0.0,
            v if v * self.edges[i] < SAME => 0.0,
            v => v,
        };
        let tidy = |v: f64| (v * 1.0e10).round() / 1.0e10;
        [tidy(within(0)), tidy(within(1)), tidy(up * count as f64)]
    }
}

/// Of the tables, for a group with these axes and this origin.
fn symbol(group: &SpaceGroup, cell: [f64; 6]) -> Option<String> {
    let texts = |group: &SpaceGroup| -> BTreeSet<String> {
        let all = group.operations().iter().map(|own| {
            let shift = own.translation().map(|t| inside(t.as_f64()));
            operation_text(&own.rotation(), shift, ["x", "y", "z"])
        });
        all.collect()
    };
    let [a, b, c, alpha, beta, gamma] = cell;
    let cell = UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    };
    let own = texts(group);
    let known = space_group_settings_for_cell(cell).ok()?.into_iter();
    let mut known = known.filter(|known| texts(&known.space_group) == own);
    known.next().map(|known| known.hall_symbol)
}

fn letters(kind: usize) -> String {
    match u8::try_from(kind) {
        Ok(kind @ 0..26) => char::from(b'A' + kind).to_string(),
        _ => format!("L{}", kind + 1),
    }
}

/// A formula of the value that `own` gives, times a factor.
fn times(own: &Formula, factor: &str) -> Result<Formula, EngineError> {
    let text = own.to_string();
    match text.contains('{') || mentioned(own).is_empty() {
        true => Formula::parse(&format!("({text}) {factor}")),
        false => Formula::parse(&format!("{{{}}} {factor}", text.trim())),
    }
}

struct Split {
    phase: Phase,
    /// How many layers the cell had.
    count: usize,
    notes: Vec<String>,
}

impl StackLayers {
    fn split(&self, whole: &Phase, own: &Phase) -> Result<Split, EngineError> {
        let sites = own.sites();
        let named = |i: usize| {
            let own = &sites[i].label;
            whole.sites().iter().any(|site| site.label == self.origin)
                && (*own == self.origin || own.starts_with(&format!("{}_", self.origin)))
        };
        let mut origins: Vec<usize> = (0..sites.len()).filter(|&i| named(i)).collect();
        if origins.is_empty() {
            let is_own = |i: &usize| sites[*i].element.eq_ignore_ascii_case(&self.origin);
            origins = (0..sites.len()).filter(is_own).collect();
        }
        if origins.is_empty() {
            return refuse(format!(
                "{} has neither an atom nor an element {}",
                self.phase, self.origin
            ));
        }
        let cell = own.cell();
        let [alpha, beta, gamma] = [cell[3], cell[4], cell[5]].map(|v| v.to_radians().cos());
        let height = cell[2]
            * ((1.0 - alpha * alpha - beta * beta - gamma * gamma + 2.0 * alpha * beta * gamma)
                / (1.0 - gamma * gamma))
                .sqrt();
        let mut crystal = Crystal {
            own,
            edges: [cell[0], cell[1], cell[2]],
            sites,
        };
        let planes = crystal.planes(&origins, height);
        let count = planes.len();
        crystal.edges[2] = cell[2] / count as f64;

        let mut kinds: Vec<Content> = Vec::new();
        let mut layers: Vec<Layer> = Vec::new();
        for (some, atoms) in &planes {
            let as_from = |origin: usize| crystal.content(atoms, origin, count as f64);
            let fits = some.iter().filter_map(|&origin| {
                let own = as_from(origin);
                let kind = kinds.iter().position(|kind| crystal.is_same(kind, &own))?;
                Some(Layer { kind, origin })
            });
            // Of origins that serve alike, the one that is reached by the smallest shift.
            let shift = |own: &Layer| {
                let from = layers
                    .last()
                    .map_or(some[0], |before: &Layer| before.origin);
                crystal.shift(from, own.origin, count)
            };
            let best = fits.min_by(|a, b| {
                let [a, b] = [a, b].map(shift);
                match crystal.is_near(std::array::from_fn(|i| a[i] - b[i])) {
                    true => std::cmp::Ordering::Equal,
                    false => a
                        .map(|v| (v * 1.0e3).round())
                        .partial_cmp(&b.map(|v| (v * 1.0e3).round()))
                        .expect("numbers"),
                }
            });
            let own = best.unwrap_or_else(|| {
                kinds.push(as_from(some[0]));
                Layer {
                    kind: kinds.len() - 1,
                    origin: some[0],
                }
            });
            layers.push(own);
        }
        let shifts: Vec<[f64; 3]> = (0..count)
            .map(|i| crystal.shift(layers[i].origin, layers[(i + 1) % count].origin, count))
            .collect();

        // Layers of one kind are one state where the same follows them for ever.
        let mut states: Vec<usize> = layers.iter().map(|own| own.kind).collect();
        loop {
            let mut seen: Vec<usize> = Vec::new();
            let next: Vec<usize> = (0..count)
                .map(|i| {
                    let alike = |&j: &usize| {
                        let by: [f64; 3] = std::array::from_fn(|k| shifts[i][k] - shifts[j][k]);
                        states[i] == states[j]
                            && states[(i + 1) % count] == states[(j + 1) % count]
                            && crystal.is_near([near(by[0]), near(by[1]), by[2]])
                    };
                    seen.iter().position(alike).unwrap_or_else(|| {
                        seen.push(i);
                        seen.len() - 1
                    })
                })
                .collect();
            let is_done = seen.len() == states.iter().collect::<BTreeSet<_>>().len();
            states = next;
            if is_done {
                break;
            }
        }
        let first = |state: usize| states.iter().position(|own| *own == state).expect("one is");
        let all: Vec<usize> = (0..=*states.iter().max().expect("a plane"))
            .map(first)
            .collect();
        let names: Vec<String> = (all.iter().enumerate())
            .map(|(state, &i)| {
                let of_kind = |state: &usize| layers[all[*state]].kind == layers[i].kind;
                let name = letters(layers[i].kind);
                match (0..all.len()).filter(of_kind).count() {
                    1 => name,
                    _ => format!("{name}{}", (0..=state).filter(of_kind).count()),
                }
            })
            .collect();
        let faults = Stacked {
            layers: (all.iter().zip(&names))
                .map(|(&i, name)| StackLayer {
                    name: name.clone(),
                    atoms: (kinds[layers[i].kind].iter())
                        .map(|(atom, _)| crystal.sites[*atom].label.clone())
                        .collect(),
                })
                .collect(),
            transitions: (all.iter().zip(&names))
                .map(|(&i, name)| StackTransition {
                    from: name.clone(),
                    to: names[states[(i + 1) % count]].clone(),
                    probability: None,
                    shift: shifts[i],
                    spread: StackSpread::default(),
                })
                .collect(),
            count: StackCount::Infinite,
            average: symbol(whole.space_group(), cell).map(|group| Average::Cycle {
                cycle: states.iter().map(|state| state + 1).collect(),
                group,
            }),
            width: None,
            texture: None,
        };

        let mut notes = vec![format!(
            "{count} layer{} in the cell, of {} kind{}{}",
            if count == 1 { "" } else { "s" },
            kinds.len(),
            if kinds.len() == 1 { "" } else { "s" },
            match all.len() == kinds.len() {
                true => String::new(),
                false => format!(
                    ", written as {} because the same kind is not always followed in the same way",
                    all.len()
                ),
            }
        )];
        if faults.average.is_none() {
            notes.push(
                "the space group has no name with these axes: the marks under the pattern are \
                 those of the cell of a layer"
                    .into(),
            );
        }
        let kept: Vec<Site> = (kinds.iter().flatten())
            .map(|&(atom, xyz)| Site {
                xyz,
                ..crystal.sites[atom].clone()
            })
            .collect();
        let mut of_layer = cell;
        of_layer[2] = crystal.edges[2];
        let mut new = written(&own.name, of_layer, &["x,y,z".into()], &kept, &types(own)?)?;
        new.anomalous = own.anomalous.clone();
        new.form_factors = own.form_factors.clone();
        new.lengths = own.lengths.clone();
        new.shells = own.shells.clone();
        let has = |name: &String| kept.iter().any(|site| site.label == *name);
        new.anomalous.sites.retain(|name, _| has(name));
        new.form_factors.retain(|name, _| has(name));
        new.lengths.retain(|name, _| has(name));
        new.shells.retain(|name, _| has(name));
        new.own_widths = own.own_widths;
        new.particle_um = own.particle_um;
        new.shape = own.shape.clone();
        new.faults = Some(faults);
        Ok(Split {
            phase: new,
            count,
            notes,
        })
    }

    pub(crate) fn apply(&self, next: &mut Snapshot, current: &Snapshot) -> Result<(), EngineError> {
        let phases = |of: &Snapshot| {
            let all = structures(of).or_else(refuse)?;
            let own = |(_, phases): (String, Vec<Phase>)| {
                phases.into_iter().find(|own| own.name == self.phase)
            };
            Ok::<_, EngineError>(all.into_iter().map(own).collect::<Vec<Option<Phase>>>())
        };
        let (exact, moved) = placed_exactly(current, &self.phase)?;
        let current = &exact;
        let whole = phases(current)?;
        let Some(first) = whole.iter().flatten().next() else {
            return refuse(format!("no phase is named {}", self.phase));
        };
        for own in whole.iter().flatten() {
            let what = [
                (own.faults.is_some(), "has layers already"),
                (own.magnetic.is_some(), "has moments"),
                (own.modulated.is_some(), "is modulated"),
                (own.lebail, "has intensities taken from the data"),
                (own.intensities.is_some(), "has intensities of its own"),
                (own.sites().is_empty(), "has no atoms"),
            ];
            if let Some((_, what)) = what.into_iter().find(|(is, _)| *is) {
                return refuse(format!("{} {what}: no layers are made of it", self.phase));
            }
        }
        if first.space_group().operations().len() > 1 {
            let lower = LowerSymmetry {
                phase: self.phase.clone(),
                operations: vec!["x,y,z".into()],
            };
            lower.apply(next, current)?;
        }
        let current = next.clone();
        let mut made: Option<Split> = None;
        let present = phases(&current)?;
        let members = &mut Arc::make_mut(&mut next.experiment).patterns;
        for ((member, whole), own) in members.iter_mut().zip(&whole).zip(&present) {
            let (Some(whole), Some(own)) = (whole, own) else {
                continue;
            };
            let split = self.split(whole, own)?;
            if made
                .as_ref()
                .is_some_and(|made| made.phase.faults != split.phase.faults)
            {
                return refuse(format!(
                    "{} has other layers in {} than in the pattern before",
                    self.phase, member.name
                ));
            }
            let setup = &mut member.setup;
            let place = setup.phases.iter().position(|own| own.name == self.phase);
            setup.phases[place.expect("it is there")] = split.phase.clone();
            let terms = specs(setup)?.into_iter();
            let terms = terms.map(|spec| spec.build(&setup.phases));
            setup.terms = terms.collect::<Result<_, _>>()?;
            made.get_or_insert(split);
        }
        let mut made = made.expect("one pattern has the phase");
        self.carry(next, &current, &present, &made)?;
        let common = Arc::clone(&next.experiment);
        renew(next, &current, &common)?;
        if (crate::engine::parameters(&*current.experiment)?.keys())
            .filter(|name| !next.params.contains_key(*name))
            .any(|name| {
                let own = current.params.get(name);
                own.is_some_and(|own| matches!(own.state, State::Free { .. }))
            })
        {
            made.notes
                .push("what was refined of the atoms is fixed now".into());
        }
        crate::engine::calculate_extracted(&*next.experiment, &next.params, &[])?;
        next.notes = [moved, made.notes].concat().into();
        Ok(())
    }

    /// The parameters of the phase as those of the layers: c is that of one layer, the scale that
    /// of its cell, and the atoms start with the numbers of theirs.
    fn carry(
        &self,
        next: &mut Snapshot,
        current: &Snapshot,
        present: &[Option<Phase>],
        made: &Split,
    ) -> Result<(), EngineError> {
        let count = made.count as f64;
        let members = &current.experiment.patterns;
        let of_phase = |name: &str| -> Option<String> {
            let own = format!("{}/", self.phase);
            let rest = name.strip_prefix(&own).or_else(|| {
                let mut all = members.iter();
                all.find_map(|member| {
                    let rest = name.strip_prefix(&member.name)?.strip_prefix('/')?;
                    rest.strip_prefix(&own)
                })
            });
            rest.map(str::to_owned)
        };
        let atoms: BTreeSet<String> = (present.iter().flatten().flat_map(Phase::sites))
            .map(|site| site.label.replace('/', "_"))
            .collect();
        let is_atom = |name: &str| {
            let rest = of_phase(name);
            rest.is_some_and(|rest| {
                rest.split_once('/')
                    .is_some_and(|(own, _)| atoms.contains(own))
            })
        };
        let is_c = |name: &str| of_phase(name).as_deref() == Some("c");
        let is_scale = |name: &str| of_phase(name).as_deref() == Some("scale");
        for own in &current.experiment.restraints {
            let is_own = match &own.quantity {
                Quantity::Distance { phase, .. }
                | Quantity::Angle { phase, .. }
                | Quantity::Torsion { phase, .. }
                | Quantity::Difference { phase, .. }
                | Quantity::Moment { phase, .. }
                | Quantity::RealPart { phase, .. } => *phase == self.phase,
                Quantity::Sum(terms) => {
                    (terms.iter()).any(|(_, name)| is_atom(name) || is_c(name) || is_scale(name))
                }
            };
            if is_own {
                return refuse(format!(
                    "the restraint of {} is on what {} has no more as layers: take it away first",
                    own.quantity, self.phase
                ));
            }
        }
        next.params.retain(|name, _| !is_atom(name));
        for (name, param) in &mut next.params {
            if let State::Tied(formula) = &mut param.state {
                if let Some(other) = mentioned(formula).iter().find(|own| is_atom(own)) {
                    return refuse(format!("{name} is tied to {other}: untie it first"));
                }
                let with = |own: &str| match () {
                    () if is_c(own) => Some(format!("({{{own}}} * {count})")),
                    () if is_scale(own) => Some(format!("({{{own}}} / {})", count * count)),
                    () => None,
                };
                *formula = Formula::parse(&replaced(formula, &with))?;
            }
            let (factor, text) = match () {
                () if is_c(name) => (1.0 / count, format!("/ {count}")),
                () if is_scale(name) => (count * count, format!("* {}", count * count)),
                () => continue,
            };
            param.value *= factor;
            match &mut param.state {
                State::Tied(formula) => *formula = times(formula, &text)?,
                State::Free { min, max } => {
                    [min, max]
                        .into_iter()
                        .flatten()
                        .for_each(|own| *own *= factor);
                }
                State::Fixed => {}
            }
        }
        Ok(())
    }
}
