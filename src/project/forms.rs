//! Magnetic atoms between components and size and angles, with the ties of their symmetry images.

use std::collections::BTreeSet;

use crate::engine::{Formula, Magnetic, MagneticAtom, MomentForm, Moments, Params, Phase, State};

use crate::project::Command;
use crate::project::moments::{alone, placed};

/// Enough for three unknown factors and the proof that they are right.
const PROBES: usize = 8;
const NEAR: f64 = 1.0e-6;

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Component,
    Size,
    Angle,
}

/// Of a moment, by the end of a parameter's name.
fn kind(last: &str) -> Option<Kind> {
    match last.split('_').next()? {
        "mx" | "my" | "mz" | "ix" | "iy" | "iz" => Some(Kind::Component),
        "size" | "isize" => Some(Kind::Size),
        "theta" | "phi" | "itheta" | "iphi" | "chi" => Some(Kind::Angle),
        _ => None,
    }
}

fn atoms(magnetic: &mut Magnetic) -> &mut [MagneticAtom] {
    match &mut magnetic.moments {
        Moments::Atoms(atoms) => atoms,
        Moments::Modes(_) => &mut [],
    }
}

fn names(formula: &Formula) -> Vec<String> {
    let text = formula.to_string();
    if !text.contains('{') {
        return vec![text];
    }
    let parts = text.split('{').skip(1);
    let names = parts.filter_map(|part| part.split('}').next());
    names.map(|name| name.trim().to_owned()).collect()
}

/// What makes `wanted` of the structure of `phase`, which has the values of `params`. If it only
/// changes how atoms are refined, the images that are tied to such an atom, or that it is tied to,
/// change with it and get ties that say the same. Images with ties that cannot be said so stay.
#[must_use]
pub fn switched(phase: &Phase, params: &Params, mut wanted: Magnetic) -> Vec<Command> {
    let mut ties = Vec::new();
    if let Some(magnetic) = &phase.magnetic {
        let mut now = magnetic.clone();
        let was: Vec<MomentForm> = atoms(&mut now).iter().map(|atom| atom.form).collect();
        let asked: Vec<MomentForm> = (atoms(&mut wanted).iter()).map(|atom| atom.form).collect();
        for (atom, asked) in atoms(&mut now).iter_mut().zip(&asked) {
            atom.form = *asked;
        }
        if now == wanted {
            let family = Family::of(phase, params, atoms(&mut now));
            let mut done = BTreeSet::new();
            for (index, &to) in asked.iter().enumerate() {
                let first = family.first(index);
                if was[index] == to || !done.insert(first) {
                    continue;
                }
                let all: Vec<usize> = (0..asked.len())
                    .filter(|other| family.first(*other) == first)
                    .collect();
                let against = |other: &usize| was[*other] == to && asked[*other] != to;
                if all.len() == 1 || all.iter().any(against) {
                    continue;
                }
                if let Some(found) = family.ties(first, &all, to) {
                    ties.extend(found);
                    for other in all {
                        atoms(&mut wanted)[other].form = to;
                    }
                }
            }
        }
    }
    let structure = Command::SetMagnetic {
        phase: phase.name.clone(),
        magnetic: Some(wanted),
    };
    let ties = ties.into_iter().map(|(name, formula)| Command::SetState {
        name,
        state: State::Tied(formula),
    });
    std::iter::once(structure).chain(ties).collect()
}

/// The atoms of a phase and which of them follow others.
struct Family<'a> {
    phase: &'a Phase,
    params: &'a Params,
    names: Vec<String>,
    follows: Vec<Option<usize>>,
}

impl<'a> Family<'a> {
    fn of(phase: &'a Phase, params: &'a Params, atoms: &[MagneticAtom]) -> Self {
        let names = (atoms.iter())
            .map(|atom| format!("{}/{}/", phase.name, atom.name))
            .collect();
        let mut family = Self {
            phase,
            params,
            names,
            follows: Vec::new(),
        };
        family.follows = (0..atoms.len()).map(|atom| family.followed(atom)).collect();
        family
    }

    /// The parameters of an atom's moment, by the ends of their names.
    fn own(&self, params: &Params, atom: usize) -> Vec<(String, f64, State)> {
        let start = &self.names[atom];
        let own = params.iter().filter_map(|(name, param)| {
            let last = name.strip_prefix(start)?;
            kind(last)?;
            Some((last.to_owned(), param.value, param.state.clone()))
        });
        own.collect()
    }

    /// The one atom that all ties of this one lead to, if nothing of it is refined on its own.
    fn followed(&self, atom: usize) -> Option<usize> {
        let mut found = BTreeSet::new();
        for (_, _, state) in self.own(self.params, atom) {
            match state {
                State::Free { .. } => return None,
                State::Fixed => {}
                State::Tied(formula) => {
                    for name in names(&formula) {
                        let of = |start: &String| name.strip_prefix(start).and_then(kind).is_some();
                        found.insert(self.names.iter().position(of)?);
                    }
                }
            }
        }
        let first = found.pop_first()?;
        (found.is_empty() && first != atom).then_some(first)
    }

    fn first(&self, atom: usize) -> usize {
        let mut at = atom;
        for _ in 0..self.follows.len() {
            match self.follows[at] {
                Some(next) => at = next,
                None => return at,
            }
        }
        // They follow each other.
        atom
    }

    /// The ties of all other atoms to the new parameters of `first`. What the present ties make of
    /// some of its moments is compared with the new parameters that these moments have.
    fn ties(&self, first: usize, all: &[usize], to: MomentForm) -> Option<Vec<(String, Formula)>> {
        let mut used = BTreeSet::new();
        for &atom in all.iter().filter(|atom| **atom != first) {
            for (_, _, state) in self.own(self.params, atom) {
                if let State::Tied(formula) = state {
                    if formula.limits() != [None; 2] {
                        return None;
                    }
                    used.extend(names(&formula));
                }
            }
        }
        let own = self.own(self.params, first);
        let moves = own.iter().filter(|(last, _, state)| {
            *state != State::Fixed || used.contains(&format!("{}{last}", self.names[first]))
        });
        // The images may have fixed numbers that follow from fixed ones of the first.
        [own.iter().collect(), moves.collect()]
            .into_iter()
            .find_map(|varied: Vec<_>| {
                let probes: Option<Vec<Params>> = (0..PROBES)
                    .map(|probe| self.probe(probe, first, &varied, all, to))
                    .collect();
                self.fitted(&probes?, first, all)
            })
    }

    /// The parameters in the new form after some of `first` in the old one got other values.
    fn probe(
        &self,
        probe: usize,
        first: usize,
        varied: &[&(String, f64, State)],
        all: &[usize],
        to: MomentForm,
    ) -> Option<Params> {
        const PRIMES: [f64; 8] = [2.0, 3.0, 5.0, 7.0, 11.0, 13.0, 17.0, 19.0];
        let other = |index: usize, last: &str| {
            let part = PRIMES[index % PRIMES.len()].sqrt() * (probe + 1) as f64;
            let part = (part + index as f64 * 0.1).fract();
            match kind(last) {
                Some(Kind::Size) => 1.0 + 3.0 * part,
                Some(Kind::Angle) => 20.0 + 140.0 * part,
                _ => 1.0 + 6.0 * (part - 0.5),
            }
        };
        // Other values in the old form would not stay a helix.
        let of_helix;
        let (phase, varied) = if to == MomentForm::Helix {
            of_helix = self.as_helix(first, other)?;
            (&of_helix, &[][..])
        } else {
            (self.phase, varied)
        };
        let moved = placed(phase, |params| {
            for &atom in all.iter().filter(|atom| **atom != first) {
                for (last, _, state) in self.own(self.params, atom) {
                    if let Some(param) = params.get_mut(&format!("{}{last}", self.names[atom])) {
                        param.state = state;
                    }
                }
            }
            for (index, (last, ..)) in varied.iter().enumerate() {
                let name = format!("{}{last}", self.names[first]);
                let param = params.get_mut(&name).ok_or("no such parameter")?;
                param.value = other(index, last);
            }
            Ok(())
        });
        let mut moved = moved.ok()?;
        let magnetic = moved.magnetic.as_mut()?;
        for &atom in all {
            atoms(magnetic).get_mut(atom)?.form = to;
        }
        crate::engine::parameters(&alone(&moved)).ok()
    }

    /// The phase where the helix of `first` has other values.
    fn as_helix(&self, first: usize, other: impl Fn(usize, &str) -> f64) -> Option<Phase> {
        let mut phase = self.phase.clone();
        let own = atoms(phase.magnetic.as_mut()?).get_mut(first)?;
        let was = std::mem::replace(&mut own.form, MomentForm::Helix);
        let start = &self.names[first];
        let mut moved = placed(&phase, |params| {
            let own = params.iter_mut().filter_map(|(name, param)| {
                let last = name.strip_prefix(start)?;
                kind(last).map(|_| (last.to_owned(), param))
            });
            for (index, (last, param)) in own.enumerate() {
                param.value = other(index, &last);
            }
            Ok(())
        })
        .ok()?;
        atoms(moved.magnetic.as_mut()?).get_mut(first)?.form = was;
        Some(moved)
    }

    fn fitted(
        &self,
        probes: &[Params],
        first: usize,
        all: &[usize],
    ) -> Option<Vec<(String, Formula)>> {
        let series = |atom: usize| -> Option<Vec<Series>> {
            let own = self.own(probes.first()?, atom).into_iter();
            let own = own.map(|(last, ..)| {
                let name = format!("{}{last}", self.names[atom]);
                let values: Option<Vec<f64>> = (probes.iter())
                    .map(|params| Some(params.get(&name)?.value))
                    .collect();
                Some(Series {
                    kind: kind(&last)?,
                    name,
                    last,
                    values: values?,
                })
            });
            own.collect()
        };
        let sources: Vec<Series> = (series(first)?.into_iter())
            .filter(|source| !source.constant())
            .collect();
        let mut found = Vec::new();
        for &atom in all.iter().filter(|atom| **atom != first) {
            for series in series(atom)? {
                if !series.constant() {
                    let formula = series.of(&sources)?;
                    found.push((series.name, Formula::parse(&formula).ok()?));
                }
            }
        }
        Some(found)
    }
}

/// A parameter in all probes.
struct Series {
    name: String,
    last: String,
    kind: Kind,
    values: Vec<f64>,
}

fn turned(degrees: f64) -> f64 {
    let turned = degrees.rem_euclid(360.0);
    if turned > 180.0 + NEAR {
        turned - 360.0
    } else {
        turned
    }
}

/// Without the last digits, which the angles and the solution of the equations leave.
fn round(value: f64) -> f64 {
    (value * 1.0e10).round() / 1.0e10
}

impl Series {
    fn constant(&self) -> bool {
        self.values.iter().all(|value| match self.kind {
            Kind::Angle => turned(value - self.values[0]).abs() < NEAR,
            _ => (value - self.values[0]).abs() < NEAR,
        })
    }

    /// The formula of those of the same kind that gives these values. The one with the same name
    /// goes first, and few before many.
    fn of(&self, sources: &[Self]) -> Option<String> {
        let mut sources: Vec<&Self> = (sources.iter()).filter(|s| s.kind == self.kind).collect();
        sources.sort_by_key(|source| source.last != self.last);
        if self.kind == Kind::Angle {
            return sources.iter().find_map(|source| self.turned_from(source));
        }
        let most = if self.kind == Kind::Size { 1 } else { 3 };
        (1..=most).find_map(|count| {
            let mut sets = subsets(sources.len(), count).into_iter();
            sets.find_map(|set| {
                let set: Vec<&Self> = set.into_iter().map(|index| sources[index]).collect();
                self.sum_of(&set)
            })
        })
    }

    fn turned_from(&self, source: &Self) -> Option<String> {
        [1.0, -1.0].into_iter().find_map(|sign| {
            let pairs = self.values.iter().zip(&source.values);
            let by: Vec<f64> = pairs.map(|(own, of)| turned(own - sign * of)).collect();
            let same = by.iter().all(|one| turned(one - by[0]).abs() < NEAR);
            let by = round(by[0]);
            same.then(|| {
                let start = if sign < 0.0 { "-1 * " } else { "" };
                let end = match by {
                    0.0 => String::new(),
                    by if by < 0.0 => format!(" - {}", -by),
                    by => format!(" + {by}"),
                };
                format!("{start}{{{}}}{end}", source.name)
            })
        })
    }

    fn sum_of(&self, sources: &[&Self]) -> Option<String> {
        let row = |probe: usize| -> Vec<f64> {
            let row = sources.iter().map(|source| source.values[probe]);
            row.chain([self.values[probe]]).collect()
        };
        let factors = solved((0..sources.len()).map(row).collect())?;
        let right = (0..self.values.len()).all(|probe| {
            let terms = sources.iter().zip(&factors);
            let sum: f64 = terms.map(|(s, factor)| s.values[probe] * factor).sum();
            (sum - self.values[probe]).abs() < NEAR
        });
        let term = |(source, factor): (&&Self, &f64)| match round(*factor) {
            1.0 => format!("{{{}}}", source.name),
            factor => format!("{factor} * {{{}}}", source.name),
        };
        let terms: Vec<String> = sources.iter().zip(&factors).map(term).collect();
        right.then(|| terms.join(" + "))
    }
}

fn subsets(of: usize, count: usize) -> Vec<Vec<usize>> {
    if count == 0 {
        return vec![Vec::new()];
    }
    let ending = |last: usize| {
        let mut sets = subsets(last, count - 1);
        sets.iter_mut().for_each(|set| set.push(last));
        sets
    };
    (0..of).flat_map(ending).collect()
}

/// The solution of linear equations, each with its right side as the last number.
pub(crate) fn solved(mut rows: Vec<Vec<f64>>) -> Option<Vec<f64>> {
    let count = rows.len();
    for column in 0..count {
        let size = |row: &usize| rows[*row][column].abs();
        let best = (column..count).max_by(|a, b| size(a).total_cmp(&size(b)))?;
        if size(&best) < 1.0e-9 {
            return None;
        }
        rows.swap(column, best);
        let pivot = rows[column].clone();
        for (index, row) in rows.iter_mut().enumerate() {
            if index != column {
                let factor = row[column] / pivot[column];
                for (value, from) in row.iter_mut().zip(&pivot) {
                    *value -= factor * from;
                }
            }
        }
    }
    let value = |row: usize| rows[row][count] / rows[row][row];
    Some((0..count).map(value).collect())
}

#[cfg(test)]
mod tests {
    use crate::engine::FourierMoment;

    use super::*;
    use crate::project::{Project, Snapshot, magnetic};

    const CIF: &str = include_str!("../../tests/engine/data/general.cif");

    fn atom(name: &str, real: [f64; 3], imaginary: [f64; 3]) -> MagneticAtom {
        MagneticAtom {
            name: name.into(),
            site: match name {
                "a" => "Pb1",
                "b" => "S1",
                _ => "O1",
            }
            .into(),
            image: "x,y,z".into(),
            form_factor: magnetic::constant(),
            multipoles: Vec::new(),
            moments: vec![FourierMoment { real, imaginary }],
            form: MomentForm::Components,
        }
    }

    /// Atoms in no symmetry, so that every number is a parameter, with these ties and free parameters.
    fn project(
        gamma: f64,
        atoms: Vec<MagneticAtom>,
        ties: &[(&str, &str)],
        free: &[&str],
    ) -> Project {
        let cif = CIF.replace("P 21 21 21", "P 1");
        let cif = cif.replace("gamma 90", &format!("gamma {gamma}"));
        let mut phase = Phase::from_cif_text("g", cif.into()).unwrap();
        phase.magnetic = Some(Magnetic {
            nuclear: true,
            waves: vec![[0.0, 0.0, 0.31]],
            operations: Vec::new(),
            moments: Moments::Atoms(atoms),
        });
        let project = Project::new(alone(&phase)).unwrap();
        let tied = |formula: &str| State::Tied(Formula::parse(formula).unwrap());
        let ties = ties.iter().map(|(name, formula)| (*name, tied(formula)));
        let free = free.iter().map(|name| {
            let (min, max) = (None, None);
            (*name, State::Free { min, max })
        });
        for (name, state) in ties.chain(free) {
            let name = name.into();
            project.execute(Command::SetState { name, state }).unwrap();
        }
        project
    }

    /// Changes one atom. The notes on lost ties.
    fn switch(project: &Project, index: usize, to: MomentForm) -> Vec<String> {
        let before = project.snapshot();
        let phase = &before.experiment.patterns[0].setup.phases[0];
        let mut wanted = phase.magnetic.clone().unwrap();
        // Numbers of the parameters, so that the structure itself does not matter here.
        let Moments::Atoms(atoms) = &mut wanted.moments else {
            unreachable!()
        };
        atoms[index].form = to;
        for command in switched(phase, &before.params, wanted) {
            project.execute(command).unwrap();
        }
        project.snapshot().lost_ties(&before)
    }

    fn value(snapshot: &Snapshot, name: &str) -> f64 {
        let resolved = crate::engine::resolve(&*snapshot.experiment, &snapshot.params).unwrap();
        resolved[&format!("g/{name}")].value
    }

    fn put(project: &Project, name: &str, value: f64) {
        let name = format!("g/{name}");
        project.execute(Command::Set { name, value }).unwrap();
    }

    /// The Cartesian vector of a size and angles.
    fn vector(snapshot: &Snapshot, atom: &str) -> [f64; 3] {
        let own = |last: &str| value(snapshot, &format!("{atom}/{last}"));
        let (size, theta, phi) = (own("size"), own("theta"), own("phi"));
        let (theta, phi) = (theta.to_radians(), phi.to_radians());
        let across = size * theta.sin();
        [across * phi.cos(), across * phi.sin(), size * theta.cos()]
    }

    #[track_caller]
    fn near(found: [f64; 3], wanted: [f64; 3]) {
        let far = |(a, b): (f64, f64)| (a - b).abs() > 1.0e-6;
        assert!(
            !found.into_iter().zip(wanted).any(far),
            "{found:?} {wanted:?}"
        );
    }

    #[test]
    fn an_image_follows_through_both_forms() {
        let ties = [
            ("g/b/mx", "-1 * {g/a/mx}"),
            ("g/b/my", "{g/a/my}"),
            ("g/b/mz", "-1 * {g/a/mz}"),
        ];
        let free = ["g/a/mx", "g/a/my", "g/a/mz"];
        let zero = [0.0; 3];
        let atoms = vec![
            atom("a", [1.0, 2.0, 0.5], zero),
            atom("b", [-1.0, 2.0, -0.5], zero),
        ];
        // Through the first atom and through its image.
        for index in [0, 1] {
            let project = project(90.0, atoms.clone(), &ties, &free);
            assert_eq!(switch(&project, index, MomentForm::Spherical), [""; 0]);
            let now = project.snapshot();
            for name in ["g/a/size", "g/b/size"] {
                let size = 5.25_f64.sqrt();
                assert!((now.params[name].value - size).abs() < 1.0e-6);
            }
            put(&project, "a/size", 3.0);
            put(&project, "a/theta", 70.0);
            put(&project, "a/phi", 25.0);
            let now = project.snapshot();
            let [x, y, z] = vector(&now, "a");
            near(vector(&now, "b"), [-x, y, -z]);

            assert_eq!(switch(&project, index, MomentForm::Components), [""; 0]);
            put(&project, "a/mx", 0.3);
            put(&project, "a/mz", -0.8);
            let now = project.snapshot();
            for (last, sign) in [("mx", -1.0), ("my", 1.0), ("mz", -1.0)] {
                let own = |atom: &str| value(&now, &format!("{atom}/{last}"));
                assert!((own("b") - sign * own("a")).abs() < 1.0e-6, "{last}");
            }
        }
    }

    /// An image on a twofold axis along b, half a period on.
    #[test]
    fn an_image_follows_a_helix() {
        let ties = [
            ("g/b/mx", "{g/a/mx}"),
            ("g/b/my", "-1 * {g/a/my}"),
            ("g/b/mz", "{g/a/mz}"),
            ("g/b/ix", "{g/a/ix}"),
            ("g/b/iy", "-1 * {g/a/iy}"),
            ("g/b/iz", "{g/a/iz}"),
        ];
        let free = ["mx", "my", "mz", "ix", "iy", "iz"].map(|last| format!("g/a/{last}"));
        let free: Vec<&str> = free.iter().map(String::as_str).collect();
        let atoms = vec![
            atom("a", [1.0, 2.0, 0.5], [2.0, -1.0, 0.0]),
            atom("b", [1.0, -2.0, 0.5], [2.0, 1.0, 0.0]),
        ];
        for index in [0, 1] {
            let project = project(90.0, atoms.clone(), &ties, &free);
            assert_eq!(switch(&project, index, MomentForm::Helix), [""; 0]);
            put(&project, "a/isize", 3.0);
            put(&project, "a/theta", 70.0);
            put(&project, "a/chi", 25.0);
            assert_eq!(switch(&project, index, MomentForm::Components), [""; 0]);
            let now = project.snapshot();
            for last in ["mx", "my", "mz", "ix", "iy", "iz"] {
                let sign = if last.ends_with('y') { -1.0 } else { 1.0 };
                let own = |atom: &str| now.params[&format!("g/{atom}/{last}")].value;
                assert!((own("b") - sign * own("a")).abs() < 1.0e-6, "{last}");
            }
        }
        // At no right angle there is no helix.
        let skew = vec![atom("a", [1.0, 2.0, 0.5], [2.0, 1.0, 0.0])];
        let project = project(90.0, skew, &[], &[]);
        let before = project.snapshot();
        let phase = &before.experiment.patterns[0].setup.phases[0];
        let mut wanted = phase.magnetic.clone().unwrap();
        super::atoms(&mut wanted)[0].form = MomentForm::Helix;
        for command in switched(phase, &before.params, wanted) {
            let error = project.execute(command).unwrap_err().to_string();
            assert!(error.contains("not at right angles"), "{error}");
        }
    }

    /// Along the axes of a hexagonal cell a threefold axis mixes the components.
    #[test]
    fn components_that_mix_become_an_angle_and_back() {
        let ties = [
            ("g/b/mx", "-1 * {g/a/my}"),
            ("g/b/my", "{g/a/mx} - {g/a/my}"),
            ("g/b/mz", "g/a/mz"),
            // The image of an image.
            ("g/c/mx", "-1 * {g/b/my}"),
            ("g/c/my", "{g/b/mx} - {g/b/my}"),
            ("g/c/mz", "g/b/mz"),
        ];
        let atoms = ["a", "b", "c"].map(|name| atom(name, [1.0, 0.4, 0.7], [0.0; 3]));
        let project = project(120.0, atoms.to_vec(), &ties, &["g/a/mx"]);
        assert_eq!(switch(&project, 0, MomentForm::Spherical), [""; 0]);
        let text = |name: &str| match &project.snapshot().params[name].state {
            State::Tied(formula) => formula.to_string(),
            other => panic!("{name} {other:?}"),
        };
        assert_eq!(text("g/b/size"), "{g/a/size}");
        assert_eq!(text("g/b/theta"), "{g/a/theta}");
        assert_eq!(text("g/b/phi"), "{g/a/phi} + 120");
        assert_eq!(text("g/c/phi"), "{g/a/phi} - 120");
        assert_eq!(switch(&project, 2, MomentForm::Components), [""; 0]);
        put(&project, "a/mx", 2.0);
        put(&project, "a/my", -0.5);
        let now = project.snapshot();
        let of = |atom: &str| ["mx", "my", "mz"].map(|last| value(&now, &format!("{atom}/{last}")));
        let [x, y, z] = of("a");
        near(of("b"), [-y, x - y, z]);
        near(of("c"), [y - x, -x, z]);
    }

    /// The second wave part is half of the first, and components that are fixed at 0 stay there.
    #[test]
    fn a_factor_and_fixed_components_are_kept() {
        let ties = [("g/b/mx", "0.5 * {g/a/mx}"), ("g/b/iy", "0.5 * {g/a/iy}")];
        let free = ["g/a/mx", "g/a/iy"];
        let atoms = vec![
            atom("a", [2.0, 0.0, 0.0], [0.0, 3.0, 0.0]),
            atom("b", [1.0, 0.0, 0.0], [0.0, 1.5, 0.0]),
        ];
        let project = project(90.0, atoms, &ties, &free);
        assert_eq!(switch(&project, 0, MomentForm::Spherical), [""; 0]);
        put(&project, "a/size", 4.0);
        put(&project, "a/isize", 5.0);
        let now = project.snapshot();
        assert!((value(&now, "b/size") - 2.0).abs() < 1.0e-9);
        assert!((value(&now, "b/isize") - 2.5).abs() < 1.0e-9);
        assert!((value(&now, "b/iphi") - 90.0).abs() < 1.0e-9);
    }

    /// Half along a alone is no formula of a size and angles; an atom that is also refined on its own
    /// is no image.
    #[test]
    fn ties_that_cannot_be_said_in_the_other_form_are_told() {
        let half = [("g/b/mx", "0.5 * {g/a/mx}"), ("g/b/my", "g/a/my")];
        let one = [("g/b/mx", "g/a/mx")];
        let own: &[&str] = &["g/a/mx", "g/a/my"];
        let both: &[&str] = &["g/a/mx", "g/b/my"];
        for (ties, free) in [(&half[..], own), (&one[..], both)] {
            let atoms = ["a", "b"].map(|name| atom(name, [1.0, 2.0, 0.0], [0.0; 3]));
            let project = project(90.0, atoms.to_vec(), ties, free);
            let told = switch(&project, 0, MomentForm::Spherical);
            assert_eq!(told.len(), ties.len(), "{told:?}");
            let now = project.snapshot();
            assert!(now.params.contains_key("g/a/size"));
            assert!(now.params.contains_key("g/b/mx"));
            assert_eq!(now.params["g/b/mx"].state, State::Fixed);
        }
    }
}
