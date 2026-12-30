//! A phase in a subgroup of its symmetry that keeps its cell: the same crystal, with the atoms that
//! are no longer equivalent written one by one.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::engine::{
    EngineError, Experiment, Formula, FourierMoment, Image, MagneticAtom, Moments, Param, Params,
    Phase, Quantity, State, parse_operation, space_group,
};
use crate::magnetic::Operation;
use phasesmith_crystallography::symmetry::SymmetryOperation;
use serde::{Deserialize, Serialize};

use super::matrix::{Vector, inverse, real, times, transposed};
use super::{
    MOMENT, PLACE, Part as Numbers, SPHERICAL, TENSOR, TINY, Turn, alone, clean, compare,
    magnetic_text, operation_text, refuse, replaced, sum_text, tidy, types, written,
};
use crate::project::{Snapshot, arrows, renew, specs, structures};

/// What [`crate::project::Command::LowerSymmetry`] does.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LowerSymmetry {
    pub phase: String,
    /// They make the subgroup: operations of the space group, as `-x,y+1/2,-z`, in a phase with
    /// moments of its magnetic group, as `-x,y+1/2,-z,-1`. None for the whole magnetic group.
    #[serde(default)]
    pub operations: Vec<String>,
}

/// Of coordinates, as the engine takes them.
const NEAR: f64 = 1.0e-4;
const MOST: usize = 4608;
const CELL: [&str; 6] = super::CELL;

#[derive(Clone, Debug)]
struct Turning {
    rotation: [[i32; 3]; 3],
    translation: Vector,
    reverses_time: bool,
}

impl Turning {
    fn one() -> Self {
        Self {
            rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            translation: [0.0; 3],
            reverses_time: false,
        }
    }

    /// With the time that it tells of, if it does.
    fn parse(text: &str) -> Result<(Self, bool), EngineError> {
        let own = Operation::parse(text).or_else(|error| refuse(error.to_string()))?;
        if !own.extra.is_empty() {
            return refuse(format!("{text} is an operation of superspace"));
        }
        let made = Self {
            rotation: own.rotation,
            translation: own.translation,
            reverses_time: own.reverses_time,
        };
        Ok((made, text.matches(',').count() > 2))
    }

    fn at(&self, x: Vector) -> Vector {
        let turned = times(&real(&self.rotation), x);
        [0, 1, 2].map(|i| turned[i] + self.translation[i])
    }

    fn after(&self, first: &Self) -> Self {
        let rotation = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let along = (0..3).map(|k| self.rotation[i][k] * first.rotation[k][j]);
                along.sum()
            })
        });
        Self {
            rotation,
            translation: self.at(first.translation),
            reverses_time: self.reverses_time != first.reverses_time,
        }
    }

    /// Without whole cells.
    fn key(&self, with_time: bool) -> ([[i32; 3]; 3], [i64; 3], bool) {
        let place = self
            .translation
            .map(|v| ((v * 24.0).round() as i64).rem_euclid(24));
        (self.rotation, place, with_time && self.reverses_time)
    }

    fn text(&self) -> String {
        let shift = self.translation.map(|v| within(v, TINY));
        operation_text(&self.rotation, shift, ["x", "y", "z"])
    }

    fn magnetic_text(&self) -> String {
        magnetic_text(&Operation {
            rotation: self.rotation,
            translation: self.translation.map(|v| within(v, TINY)),
            reverses_time: self.reverses_time,
            extra: Vec::new(),
        })
    }
}

fn within(v: f64, near: f64) -> f64 {
    match (v - v.round()).abs() < near {
        true => 0.0,
        false => v.rem_euclid(1.0),
    }
}

fn made_by(some: &[Turning]) -> Result<Vec<Turning>, EngineError> {
    let mut all = vec![Turning::one()];
    let mut known = BTreeSet::from([all[0].key(true)]);
    let mut next = 0;
    while next < all.len() {
        for own in some {
            let mut made = own.after(&all[next]);
            made.translation = made.translation.map(|v| within(v, NEAR));
            if known.insert(made.key(true)) {
                all.push(made);
            }
        }
        if all.len() > MOST {
            return refuse("the operations make no group");
        }
        next += 1;
    }
    Ok(all)
}

/// The operation of `group` with the whole cells that takes `from` to `to`.
fn reaching(group: &[Turning], from: Vector, to: Vector) -> Option<Turning> {
    group.iter().find_map(|own| {
        let at = own.at(from);
        let cells = [0, 1, 2].map(|i| (to[i] - at[i]).round());
        let is_there = (0..3).all(|i| (to[i] - at[i] - cells[i]).abs() < NEAR);
        is_there.then(|| {
            let mut own = own.clone();
            own.translation = [0, 1, 2].map(|i| own.translation[i] + cells[i]);
            own
        })
    })
}

/// One of the sites that a site falls into, and the operation of the old group that takes the old
/// atom there.
#[derive(Clone, Debug)]
struct Part {
    label: String,
    by: Turning,
}

struct Plan {
    /// Of space.
    group: Vec<Turning>,
    operations: Vec<String>,
    magnetic: Vec<String>,
    sites: BTreeMap<String, Vec<Part>>,
    /// By the old atom with a moment, the new ones: name, site, image. The first is the old one.
    moments: BTreeMap<String, Vec<[String; 3]>>,
}

fn free_label(wanted: &str, taken: &mut BTreeSet<String>) -> String {
    let mut label = wanted.to_owned();
    while !taken.insert(label.clone()) {
        label.push('\'');
    }
    label
}

impl Plan {
    fn new(asked: &LowerSymmetry, own: &Phase) -> Result<Self, EngineError> {
        let (some, magnetic) = asked.generators(own)?;
        let texts: Vec<String> = some.iter().map(Turning::text).collect();
        let parsed = texts.iter().map(|text| parse_operation(text));
        let made = space_group(&parsed.collect::<Result<Vec<_>, _>>()?)?;
        let turning = |own: &SymmetryOperation| Turning {
            rotation: own.rotation(),
            translation: own.translation().map(|t| t.as_f64()),
            reverses_time: false,
        };
        let mut all: Vec<Turning> = (own.space_group().operations().iter())
            .map(turning)
            .collect();
        all.sort_by_key(|own| own.key(false) != Turning::one().key(false));
        let group: Vec<Turning> = (crate::engine::identity_first(&made).iter())
            .map(turning)
            .collect();
        let known: BTreeSet<_> = all.iter().map(|own| own.key(false)).collect();
        if let Some(other) = group.iter().find(|own| !known.contains(&own.key(false))) {
            return refuse(format!(
                "{} is no operation of {}: a subgroup in another cell needs the new axes first",
                other.text(),
                asked.phase
            ));
        }
        let mut taken: BTreeSet<String> = own.sites().into_iter().map(|own| own.label).collect();
        let mut sites = BTreeMap::new();
        for site in own.sites() {
            let mut places: Vec<(Vector, Turning)> = Vec::new();
            for by in &all {
                let at = by.at(site.xyz);
                if (places.iter()).any(|(from, _)| reaching(&group, *from, at).is_some()) {
                    continue;
                }
                let mut by = by.clone();
                if !places.is_empty() {
                    let inside = at.map(|v| within(v, NEAR));
                    by.translation =
                        [0, 1, 2].map(|i| by.translation[i] + (inside[i] - at[i]).round());
                }
                places.push((at, by));
            }
            let is_split = places.len() > 1;
            let parts = (1..).zip(places).map(|(n, (_, by))| Part {
                label: match is_split {
                    true => free_label(&format!("{}_{n}", site.label), &mut taken),
                    false => site.label.clone(),
                },
                by,
            });
            let parts: Vec<Part> = parts.collect();
            sites.insert(site.label, parts);
        }
        let mut plan = Self {
            operations: group.iter().map(Turning::text).collect(),
            group,
            magnetic,
            sites,
            moments: BTreeMap::new(),
        };
        plan.moments = plan.carriers(own)?;
        Ok(plan)
    }

    fn carriers(&self, own: &Phase) -> Result<BTreeMap<String, Vec<[String; 3]>>, EngineError> {
        let mut found = BTreeMap::new();
        let Some(magnetic) = &own.magnetic else {
            return Ok(found);
        };
        let Moments::Atoms(atoms) = &magnetic.moments else {
            return Ok(found);
        };
        let of = |text: &String| Turning::parse(text).map(|own| own.0);
        let old = magnetic.operations.iter().map(of);
        let old = made_by(&old.collect::<Result<Vec<_>, _>>()?)?;
        let mut taken: BTreeSet<String> = atoms.iter().map(|own| own.name.clone()).collect();
        for atom in atoms {
            let xyz = self.place(own, &atom.site)?;
            let at = Turning::parse(&atom.image)?.0.at(xyz);
            let mut parts: Vec<(usize, String, String)> = Vec::new();
            for (n, part) in self.sites[&atom.site].iter().enumerate() {
                let here = part.by.at(xyz);
                if let Some(image) = reaching(&self.group, here, at) {
                    let image = operation_text(&image.rotation, image.translation, ["x", "y", "z"]);
                    parts.insert(0, (n, part.label.clone(), image));
                } else if reaching(&old, at, here).is_some() {
                    parts.push((n, part.label.clone(), "x,y,z".into()));
                }
            }
            let is_split = parts.len() > 1;
            let made = parts.into_iter().map(|(n, site, image)| {
                let name = match is_split {
                    true => free_label(&format!("{}_{}", atom.name, n + 1), &mut taken),
                    false => atom.name.clone(),
                };
                [name, site, image]
            });
            found.insert(atom.name.clone(), made.collect());
        }
        Ok(found)
    }

    fn place(&self, own: &Phase, label: &str) -> Result<Vector, EngineError> {
        let site = own.sites().into_iter().find(|own| own.label == label);
        site.map_or_else(
            || refuse(format!("{} has no atom {label}", own.name)),
            |own| Ok(own.xyz),
        )
    }

    fn lowered(&self, own: &Phase) -> Result<Phase, EngineError> {
        let cell = own.cell();
        let kinds = types(own)?;
        let mut new_kinds = BTreeMap::new();
        let mut sites = Vec::new();
        for site in own.sites() {
            for part in &self.sites[&site.label] {
                let mut made = site.clone();
                made.label.clone_from(&part.label);
                made.xyz = part.by.at(site.xyz);
                let direct = real(&part.by.rotation);
                let turn = Turn {
                    axes: transposed(&inverse(&direct)),
                    direct,
                    origin: [0.0; 3],
                    old: cell,
                    new: cell,
                };
                made.u_aniso = site.u_aniso.map(|u| turn.tensor(u));
                if let Some(kind) = kinds.get(&site.label) {
                    new_kinds.insert(part.label.clone(), kind.clone());
                }
                sites.push(made);
            }
        }
        let mut new = written(&own.name, cell, &self.operations, &sites, &new_kinds)?;
        new.anomalous = own.anomalous.clone();
        new.anomalous.sites = self.by_part(&own.anomalous.sites);
        new.form_factors = self.by_part(&own.form_factors);
        new.lengths = self.by_part(&own.lengths);
        new.shells = self.by_part(&own.shells);
        new.own_widths = own.own_widths;
        new.particle_um = own.particle_um;
        new.shape = own.shape.clone();
        new.lebail = own.lebail;
        new.intensities = own.intensities.clone();
        new.extraction = own.extraction.clone();
        new.magnetic = own.magnetic.clone();
        if let Some(magnetic) = &mut new.magnetic {
            magnetic.operations.clone_from(&self.magnetic);
            if let Moments::Atoms(atoms) = &mut magnetic.moments {
                *atoms = self.atoms(own, atoms)?;
            }
        }
        Ok(new)
    }

    fn by_part<T: Clone>(&self, own: &BTreeMap<String, T>) -> BTreeMap<String, T> {
        let all = own.iter().flat_map(|(label, value)| {
            let parts = self.sites.get(label).into_iter().flatten();
            let labels: Vec<String> = parts.map(|part| part.label.clone()).collect();
            let labels = match labels.is_empty() {
                true => vec![label.clone()],
                false => labels,
            };
            labels.into_iter().map(|label| (label, value.clone()))
        });
        all.collect()
    }

    fn atoms(&self, own: &Phase, atoms: &[MagneticAtom]) -> Result<Vec<MagneticAtom>, EngineError> {
        let arrows = arrows::moments(own).or_else(refuse)?;
        let mut made = Vec::new();
        for atom in atoms {
            let xyz = self.place(own, &atom.site)?;
            for (n, [name, site, image]) in self.moments[&atom.name].iter().enumerate() {
                let mut new = atom.clone();
                new.name.clone_from(name);
                new.site.clone_from(site);
                new.image.clone_from(image);
                if n > 0 {
                    let part = self.sites[&atom.site].iter().find(|own| own.label == *site);
                    let at = part.expect("a part of the site").by.at(xyz);
                    let is_there = |own: &&arrows::Arrow| {
                        (0..3).all(|i| within(own.position[i] - at[i], NEAR) == 0.0)
                    };
                    let Some(arrow) = arrows.iter().find(is_there) else {
                        return refuse(format!("no moment is known at {at:?}"));
                    };
                    let known = arrow.waves.iter().map(|(_, own)| FourierMoment {
                        real: own.real.map(clean),
                        imaginary: own.imaginary.map(clean),
                    });
                    new.moments = known.collect();
                }
                made.push(new);
            }
        }
        Ok(made)
    }

    fn part(&self, xyz: Vector, image: &Image) -> Option<Image> {
        let from = Turning {
            rotation: image.rotation,
            translation: image.translation,
            reverses_time: false,
        };
        let to = from.at(xyz);
        self.sites.get(&image.label)?.iter().find_map(|part| {
            let own = reaching(&self.group, part.by.at(xyz), to)?;
            Some(Image {
                label: part.label.clone(),
                rotation: own.rotation,
                translation: own.translation.map(clean),
            })
        })
    }
}

/// The last part of a parameter's name, and the atom before it.
fn atom_of<'a>(phase: &str, name: &'a str) -> Option<(&'a str, &'a str)> {
    let rest = name.strip_prefix(phase)?.strip_prefix('/')?;
    rest.rsplit_once('/')
}

/// Of a number of the cell.
fn component(name: &str) -> usize {
    let last = name.rsplit('/').next();
    CELL.iter().position(|own| Some(*own) == last).unwrap_or(0)
}

fn is_of_moment(last: &str) -> bool {
    MOMENT.contains(&last) || SPHERICAL.contains(&last)
}

fn in_names(label: &str) -> String {
    label.replace('/', "_")
}

/// What a number is made of: old ones with their factors or, without factors, numbers that turn
/// into each other.
type Sources = Vec<(Option<f64>, String)>;

/// From where the new parameters of one pattern come, all under the names that they have when
/// shared.
struct Origins {
    before: Params,
    after: Params,
    /// The old ones under their new names.
    renamed: BTreeMap<String, String>,
    /// New ones besides.
    made: BTreeMap<String, Sources>,
}

impl Origins {
    fn new(
        plan: &Plan,
        phase: &str,
        at: usize,
        next: &Experiment,
        now: &Snapshot,
    ) -> Result<Self, EngineError> {
        let before = alone(&now.experiment, at)?;
        let after = alone(next, at)?;
        let mut renamed = BTreeMap::new();
        for name in before.keys() {
            let new = atom_of(phase, name).and_then(|(atom, last)| {
                let new = match is_of_moment(last) {
                    true => plan
                        .moments
                        .iter()
                        .find(|(own, _)| **own == atom)
                        .map(|(_, parts)| parts[0][0].clone()),
                    false => (plan.sites.iter())
                        .find(|(own, _)| in_names(own) == atom)
                        .map(|(_, parts)| in_names(&parts[0].label)),
                };
                Some(format!("{phase}/{}/{last}", new?))
            });
            let new = new.unwrap_or_else(|| name.clone());
            if after.contains_key(&new) {
                renamed.insert(name.clone(), new);
            }
        }
        let mut own = Self {
            before,
            after,
            renamed,
            made: BTreeMap::new(),
        };
        own.measure(plan, phase, at, next, now)?;
        Ok(own)
    }

    /// The old names whose numbers turn together, with the new names that come of them.
    fn groups(&self, plan: &Plan, phase: &str) -> Vec<(Numbers, Vec<String>, Vec<String>)> {
        let mut groups = vec![(Numbers::Cell, vec![phase.to_owned()])];
        for (label, parts) in &plan.sites {
            let parts = parts
                .iter()
                .map(|own| format!("{phase}/{}", in_names(&own.label)));
            let parts: Vec<String> = parts.collect();
            groups.push((Numbers::Place(label.clone()), parts.clone()));
            groups.push((Numbers::Tensor(label.clone()), parts));
        }
        for (name, parts) in &plan.moments {
            let parts: Vec<String> = (parts.iter())
                .map(|own| format!("{phase}/{}", own[0]))
                .collect();
            groups.push((Numbers::Moment(name.clone(), 0), parts.clone()));
            groups.push((Numbers::Spherical(name.clone(), 0), parts));
        }
        let taken: BTreeSet<&String> = self.renamed.values().collect();
        let groups = groups.into_iter().map(|(numbers, parts)| {
            let last: &[&str] = match numbers {
                Numbers::Cell => &CELL,
                Numbers::Place(_) => &PLACE,
                Numbers::Tensor(_) => &TENSOR,
                Numbers::Moment(..) => &MOMENT,
                _ => &SPHERICAL,
            };
            let old = last.iter().map(|last| numbers.name(phase, last));
            let old = old.filter(|name| self.before.contains_key(name)).collect();
            let new = parts.iter().flat_map(|own| {
                let names = last.iter().map(move |last| format!("{own}/{last}"));
                names.filter(|name| self.after.contains_key(name) && !taken.contains(name))
            });
            let new: Vec<String> = new.collect();
            (numbers, old, new)
        });
        groups.filter(|(_, _, new)| !new.is_empty()).collect()
    }

    fn measure(
        &mut self,
        plan: &Plan,
        phase: &str,
        at: usize,
        next: &Experiment,
        now: &Snapshot,
    ) -> Result<(), EngineError> {
        let groups = self.groups(plan, phase);
        let mut start = now.clone();
        for param in start.params.values_mut() {
            param.state = State::Fixed;
        }
        let member = &now.experiment.patterns[at].name;
        for (numbers, old, new) in &groups {
            let whole = match numbers {
                Numbers::Spherical(..) => old.iter().map(|own| (None, own.clone())).collect(),
                _ => Vec::new(),
            };
            for name in new {
                self.made.insert(name.clone(), whole.clone());
            }
        }
        let most = groups.iter().map(|(_, old, _)| old.len()).max();
        for k in 0..most.unwrap_or(0) {
            let mut moved = start.clone();
            for (numbers, old, _) in &groups {
                if let Some(source) = old.get(k)
                    && !matches!(numbers, Numbers::Spherical(..))
                {
                    let name = global(&start.params, member, source);
                    if let Some(param) = moved.params.get_mut(&name) {
                        param.value += numbers.step(component(source));
                    }
                }
            }
            let (_, phases) = structures(&moved).or_else(refuse)?.swap_remove(at);
            let own = phases.iter().find(|own| own.name == phase);
            let own = own.expect("the pattern has the phase");
            let mut experiment = next.clone();
            let setup = &mut experiment.patterns[at].setup;
            let place = setup.phases.iter().position(|own| own.name == phase);
            setup.phases[place.expect("the pattern has the phase")] = plan.lowered(own)?;
            let there = alone(&experiment, at)?;
            for (numbers, old, new) in &groups {
                let Some(source) = old.get(k) else {
                    continue;
                };
                if matches!(numbers, Numbers::Spherical(..)) {
                    continue;
                }
                let by = numbers.step(component(source));
                for name in new {
                    let Some(moved) = there.get(name) else {
                        return refuse(format!("{name} comes and goes with {source}"));
                    };
                    let slope = tidy((moved.value - self.after[name].value) / by);
                    if slope.abs() > 1.0e-6 {
                        let made = self.made.get_mut(name).expect("of a group");
                        made.push((Some(slope), source.clone()));
                    }
                }
            }
        }
        // What belongs to an atom as a whole is the same in all its parts.
        for (label, parts) in &plan.sites {
            for part in &parts[1..] {
                let prefix = format!("{phase}/{}/", in_names(&part.label));
                for name in self.after.keys() {
                    if let Some(last) = name.strip_prefix(&prefix)
                        && !self.made.contains_key(name)
                    {
                        let source = format!("{phase}/{}/{last}", in_names(label));
                        if self.before.contains_key(&source) {
                            self.made.insert(name.clone(), vec![(Some(1.0), source)]);
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

/// The model with the atoms of a phase that count as on a special position, but lie beside it by
/// the rounding of their coordinates, exactly there, and what is to be said of them. The full
/// symmetry averages over their images, which a subgroup no longer does.
pub(super) fn placed_exactly(
    current: &Snapshot,
    phase: &str,
) -> Result<(Snapshot, Vec<String>), EngineError> {
    let mut now = current.clone();
    now.params = crate::engine::resolve(&*current.experiment, &current.params)?;
    let present = structures(&now).or_else(refuse)?;
    let mut exact = current.clone();
    let mut notes = BTreeSet::new();
    let members = &mut Arc::make_mut(&mut exact.experiment).patterns;
    for (member, (_, phases)) in members.iter_mut().zip(present) {
        let mut own = member.setup.phases.iter_mut();
        let own = own.find(|own| own.name == phase);
        let there = phases.into_iter().find(|own| own.name == phase);
        let (Some(own), Some(there)) = (own, there) else {
            continue;
        };
        let mut sites = own.sites();
        for (site, there) in sites.iter_mut().zip(there.sites()) {
            let Some(onto) = special_position(own, there.xyz)? else {
                continue;
            };
            let to = onto(there.xyz);
            let names = PLACE.map(|last| {
                let name = format!("{phase}/{}/{last}", in_names(&site.label));
                global(&current.params, &member.name, &name)
            });
            let is_tied = names.iter().any(|name| {
                let param = current.params.get(name);
                param.is_some_and(|param| matches!(param.state, State::Tied(_)))
            });
            if is_tied || (0..3).all(|i| (to[i] - there.xyz[i]).abs() < TINY) {
                continue;
            }
            site.xyz = onto(site.xyz);
            for (name, value) in names.iter().zip(to) {
                if let Some(param) = exact.params.get_mut(name) {
                    param.value = value;
                }
            }
            let text = |xyz: Vector| xyz.map(short).join(" ");
            notes.insert(format!(
                "{} of {phase} was put from {} exactly on its special position, {}",
                site.label,
                text(there.xyz),
                text(to)
            ));
        }
        own.restore(own.cell(), &sites)?;
    }
    Ok((exact, notes.into_iter().collect()))
}

/// What takes a point onto the special position that `xyz` counts as on, if it does.
fn special_position(
    own: &Phase,
    xyz: Vector,
) -> Result<Option<impl Fn(Vector) -> Vector>, EngineError> {
    let group = own.space_group();
    let images = group.expand_sites(&[xyz], NEAR);
    let count = images.or_else(|error| refuse(error.to_string()))?;
    let count = count.fractional_xyz.len();
    let staying = group.operations().iter().filter_map(|by| {
        let mut by = Turning {
            rotation: by.rotation(),
            translation: by.translation().map(|t| t.as_f64()),
            reverses_time: false,
        };
        let at = by.at(xyz);
        let cells = [0, 1, 2].map(|i| (at[i] - xyz[i]).round());
        by.translation = [0, 1, 2].map(|i| by.translation[i] - cells[i]);
        let near = |i: usize| (at[i] - xyz[i] - cells[i]).abs() < NEAR * (1.0 + 1.0e-6);
        (0..3).all(near).then_some(by)
    });
    let staying: Vec<Turning> = staying.collect();
    // Of points beside each other, as on two sides of a centre, they make no group.
    let is_group = staying.len() * count == group.operations().len();
    Ok((is_group && staying.len() > 1).then_some(move |x: Vector| {
        let all = staying.iter().map(|by| by.at(x));
        let sum = all.fold([0.0; 3], |sum, at| [0, 1, 2].map(|i| sum[i] + at[i]));
        sum.map(|v| v / staying.len() as f64)
    }))
}

fn short(v: f64) -> String {
    let text = format!("{v:.9}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    text.to_owned()
}

/// The name of a parameter that a pattern has for itself, if it does.
fn global(params: &Params, member: &str, name: &str) -> String {
    let own = format!("{member}/{name}");
    match params.contains_key(&own) {
        true => own,
        false => name.to_owned(),
    }
}

impl LowerSymmetry {
    /// Those of the subgroup and, where there are moments, those of its magnetic group.
    fn generators(&self, own: &Phase) -> Result<(Vec<Turning>, Vec<String>), EngineError> {
        if own.modulated.is_some() || own.faults.is_some() {
            return refuse(format!(
                "{} is modulated or has layers with faults: its symmetry stays",
                self.phase
            ));
        }
        let parsed = self.operations.iter().map(|text| Turning::parse(text));
        let mut some = parsed.collect::<Result<Vec<_>, _>>()?;
        let Some(magnetic) = &own.magnetic else {
            if some.is_empty() {
                return refuse("give operations that make the subgroup, as -x,y+1/2,-z");
            }
            return Ok((some.into_iter().map(|own| own.0).collect(), Vec::new()));
        };
        let is_simple = matches!(&magnetic.moments, Moments::Atoms(atoms) if !atoms.is_empty())
            && matches!(&magnetic.waves[..], [k] if k.iter().all(|v| v.abs() < TINY));
        if !is_simple {
            return refuse(format!(
                "the moments of {} have to be those of atoms, with the wave vector 0: write it in \
                 the cell of the magnetic structure first",
                self.phase
            ));
        }
        let of = |text: &String| Turning::parse(text).map(|own| own.0);
        let whole = magnetic.operations.iter().map(of);
        let whole = made_by(&whole.collect::<Result<Vec<_>, _>>()?)?;
        if some.is_empty() {
            some = whole.iter().map(|own| (own.clone(), true)).collect();
        }
        for (own, tells_time) in &mut some {
            let found = whole
                .iter()
                .find(|other| own.key(*tells_time) == other.key(*tells_time));
            let Some(found) = found else {
                return refuse(format!(
                    "{} is no operation of the magnetic group of {}",
                    own.magnetic_text(),
                    self.phase
                ));
            };
            own.reverses_time = found.reverses_time;
        }
        let some: Vec<Turning> = some.into_iter().map(|own| own.0).collect();
        let texts = some.iter().map(Turning::magnetic_text).collect();
        Ok((some, texts))
    }

    pub(crate) fn apply(&self, next: &mut Snapshot, current: &Snapshot) -> Result<(), EngineError> {
        let (exact, moved) = placed_exactly(current, &self.phase)?;
        let current = &exact;
        next.experiment = Arc::clone(&current.experiment);
        next.params = current.params.clone();
        let mut now = current.clone();
        now.params = crate::engine::resolve(&*current.experiment, &current.params)?;
        if let Some(body) = (current.experiment.bodies.iter()).find(|own| own.phase == self.phase) {
            return refuse(format!(
                "the rigid body {} holds atoms of {}: take it away first",
                body.name, self.phase
            ));
        }
        let mut plans: BTreeMap<usize, (Plan, Phase)> = BTreeMap::new();
        let present = structures(&now).or_else(refuse)?;
        let members = &mut Arc::make_mut(&mut next.experiment).patterns;
        for (at, (member, (_, phases))) in members.iter_mut().zip(present).enumerate() {
            let setup = &mut member.setup;
            let place = setup.phases.iter().position(|own| own.name == self.phase);
            let own = phases.into_iter().find(|own| own.name == self.phase);
            let (Some(place), Some(own)) = (place, own) else {
                continue;
            };
            let plan = Plan::new(self, &own)?;
            let labels = |plan: &Plan| -> Vec<Vec<String>> {
                let parts = plan.sites.values();
                parts
                    .map(|own| own.iter().map(|own| own.label.clone()).collect())
                    .collect()
            };
            if let Some((first, _)) = plans.values().next()
                && labels(first) != labels(&plan)
            {
                return refuse(format!(
                    "the atoms of {} fall into other sites in {} than in the pattern before",
                    self.phase, member.name
                ));
            }
            let is_all = plan.group.len() == own.space_group().operations().len();
            if is_all && plan.magnetic.is_empty() {
                return refuse(format!(
                    "these operations make the whole symmetry of {}",
                    self.phase
                ));
            }
            setup.phases[place] = plan.lowered(&own)?;
            let terms = specs(setup)?.into_iter();
            let terms = terms.map(|spec| spec.build(&setup.phases));
            setup.terms = terms.collect::<Result<_, _>>()?;
            plans.insert(at, (plan, own));
        }
        let Some((plan, own)) = plans.values().next() else {
            return refuse(format!("no phase is named {}", self.phase));
        };
        let mut names: BTreeMap<String, String> = BTreeMap::new();
        let mut made: BTreeMap<String, (f64, Sources)> = BTreeMap::new();
        for (at, (plan, _)) in &plans {
            let member = &now.experiment.patterns[*at].name;
            let found = Origins::new(plan, &self.phase, *at, &next.experiment, &now)?;
            for (old, new) in &found.renamed {
                let name = global(&now.params, member, old);
                let new = match name == *old {
                    true => new.clone(),
                    false => format!("{member}/{new}"),
                };
                names.insert(name, new);
            }
            for (name, sources) in &found.made {
                let value = found.after[name].value;
                let globals: Sources = (sources.iter())
                    .map(|(factor, own)| (*factor, global(&now.params, member, own)))
                    .collect();
                let mut own = globals.iter().zip(sources).map(|(now, old)| now.1 != old.1);
                let is_own = own.next().unwrap_or(false);
                if own.any(|other| other != is_own) {
                    return refuse(format!(
                        "{member} has some of the numbers of {name} for itself and shares the \
                         others: share all or none first"
                    ));
                }
                let name = match is_own {
                    true => format!("{member}/{name}"),
                    false => name.clone(),
                };
                made.entry(name).or_insert((value, globals));
            }
        }
        let rename = |formula: &Formula| -> Result<Formula, EngineError> {
            let has_braces = formula.to_string().contains('{');
            let new = |name: &str| {
                names.get(name).map(|new| match has_braces {
                    true => format!("{{{new}}}"),
                    false => new.clone(),
                })
            };
            Formula::parse(&replaced(formula, &new))
        };
        let notes = self.write(next, &now, &names, &made, &rename)?;
        let has_restraints = self.restraints(next, plan, own, &names)?;
        let common = Arc::clone(&next.experiment);
        renew(next, current, &common)?;
        compare(next, current, "in the subgroup")?;
        let mut notes = [moved, notes].concat();
        if has_restraints {
            notes.push(format!(
                "a restraint of a distance or an angle in {} holds the one that it names, not those \
                 that were equal to it",
                self.phase
            ));
        }
        next.notes = notes.into();
        Ok(())
    }

    /// The parameters under their new names, the old numbers and states in the new ones, and what
    /// is to be said of them.
    fn write(
        &self,
        next: &mut Snapshot,
        now: &Snapshot,
        names: &BTreeMap<String, String>,
        made: &BTreeMap<String, (f64, Sources)>,
        rename: &dyn Fn(&Formula) -> Result<Formula, EngineError>,
    ) -> Result<Vec<String>, EngineError> {
        let mut params = Params::new();
        for (name, param) in &next.params {
            let mut param = param.clone();
            if let State::Tied(formula) = &param.state {
                param.state = State::Tied(rename(formula)?);
            }
            params.insert(names.get(name).unwrap_or(name).clone(), param);
        }
        let mut allowed = Vec::new();
        let mut tied = Vec::new();
        for (name, (value, sources)) in made {
            let states = sources.iter().map(|(_, own)| &now.params[own].state);
            let states: Vec<&State> = states.collect();
            let last = name.rsplit('/').next().unwrap_or_default();
            let is_whole = ![&CELL[..], &PLACE, &TENSOR, &MOMENT, &SPHERICAL]
                .concat()
                .contains(&last);
            let is_tied = states.iter().any(|own| matches!(own, State::Tied(_)));
            let state = if sources.is_empty() {
                allowed.push(name.clone());
                State::Fixed
            } else if states.iter().all(|own| matches!(own, State::Fixed)) {
                State::Fixed
            } else if is_tied || is_whole {
                let mut terms = Vec::new();
                let mut rest = *value;
                for (factor, own) in sources {
                    let Some(factor) = factor else {
                        return refuse(format!("{own} is tied: untie it first"));
                    };
                    rest -= factor * now.params[own].value;
                    terms.push((*factor, format!("{{{}}}", names.get(own).unwrap_or(own))));
                }
                if is_whole {
                    tied.push(name.clone());
                }
                State::Tied(Formula::parse(&sum_text(&terms, near_zero(rest)))?)
            } else {
                State::Free {
                    min: None,
                    max: None,
                }
            };
            params.insert(
                name.clone(),
                Param {
                    value: *value,
                    state,
                },
            );
        }
        next.params = params;
        let mut notes = Vec::new();
        if !allowed.is_empty() {
            notes.push(format!(
                "the subgroup leaves these free, and they stay fixed for now: {}. A pattern of the \
                 old structure may not say which way they go: move them a little before they are \
                 refined",
                allowed.join(", ")
            ));
        }
        if !tied.is_empty() {
            notes.push(format!(
                "these follow the first part of their atom: {}",
                tied.join(", ")
            ));
        }
        Ok(notes)
    }

    /// Whether there is one of a distance or an angle in the phase.
    fn restraints(
        &self,
        next: &mut Snapshot,
        plan: &Plan,
        own: &Phase,
        names: &BTreeMap<String, String>,
    ) -> Result<bool, EngineError> {
        let mut any = false;
        let mut image = |image: &mut Image| -> Result<(), EngineError> {
            any = true;
            let xyz = plan.place(own, &image.label)?;
            let Some(made) = plan.part(xyz, image) else {
                return refuse(format!(
                    "a restraint names {image}, which is no atom any more"
                ));
            };
            *image = made;
            Ok(())
        };
        for own in &mut Arc::make_mut(&mut next.experiment).restraints {
            match &mut own.quantity {
                Quantity::Distance { phase, atoms } if *phase == self.phase => {
                    atoms.iter_mut().try_for_each(&mut image)?;
                }
                Quantity::Angle { phase, atoms } if *phase == self.phase => {
                    atoms.iter_mut().try_for_each(&mut image)?;
                }
                Quantity::Torsion { phase, atoms } if *phase == self.phase => {
                    atoms.iter_mut().try_for_each(&mut image)?;
                }
                Quantity::Difference { phase, atoms } if *phase == self.phase => {
                    atoms.iter_mut().flatten().try_for_each(&mut image)?;
                }
                Quantity::Moment { phase, atom } if *phase == self.phase => {
                    if let Some(parts) = plan.moments.get(atom) {
                        atom.clone_from(&parts[0][0]);
                    }
                }
                Quantity::RealPart { phase, .. } if *phase == self.phase => {
                    return refuse(format!(
                        "{} is of the present waves and origin: take the restraint away first",
                        own.quantity
                    ));
                }
                Quantity::Sum(terms) => {
                    for (_, name) in terms {
                        if let Some(new) = names.get(name) {
                            name.clone_from(new);
                        }
                    }
                }
                _ => {}
            }
        }
        Ok(any)
    }
}

fn near_zero(v: f64) -> f64 {
    let v = clean(v);
    if v.abs() < TINY { 0.0 } else { v }
}
