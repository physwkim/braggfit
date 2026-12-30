//! Random moments to start a refinement from, and random displacements of atoms.

use std::f64::consts::TAU;

use crate::engine::{Phase, State};
use crate::search::Random;

use crate::project::axes::matrix::{inverse, times, transposed};
use crate::project::moments::{entries, is_angle, largest};
use crate::project::{Change, ChangeAxes, Command, LowerSymmetry, Snapshot, changed, structures};

/// What [`random_displacements`] does with a phase.
#[derive(Clone, Debug, PartialEq)]
pub struct RandomDisplacements {
    pub phase: String,
    /// How many cells the new one has along a, b and c.
    pub supercell: [u32; 3],
    /// Å. Each atom goes anywhere in a cube with this edge round its place, so that the mean
    /// square displacement along any direction is a twelfth of its square.
    pub edge: f64,
    pub seed: u64,
}

/// Of the atoms in the cell, which are refused as soon as the phase would have more.
const MOST: usize = 20_000;

/// The changes that write a phase as a cell or supercell without symmetry and move every atom in
/// it by itself. The same seed moves them in the same way.
pub fn random_displacements(
    snapshot: &Snapshot,
    asked: &RandomDisplacements,
) -> Result<Vec<Command>, String> {
    let RandomDisplacements {
        phase,
        supercell,
        edge,
        seed,
    } = asked;
    if !(edge.is_finite() && *edge >= 0.0) {
        return Err(format!("a box of {edge} Å"));
    }
    if supercell.contains(&0) {
        return Err("a supercell has at least one cell along each axis".into());
    }
    let mut commands = Vec::new();
    let mut now = snapshot.clone();
    let mut then = |now: &mut Snapshot, command: Command| {
        let change = Change::read(command.clone()).map_err(|error| error.to_string())?;
        *now = changed(now, &change).map_err(|error| error.to_string())?;
        commands.push(command);
        Ok::<_, String>(())
    };
    let own = of_name(&now, phase)?;
    let cells = supercell.iter().map(|&n| n as usize).product::<usize>();
    let atoms = own.sites().len() * own.space_group().operations().len();
    if atoms.saturating_mul(cells) > MOST {
        return Err(format!(
            "{phase} may have {atoms} atoms in the cell; {cells} cells are too many"
        ));
    }
    let lower = |own: &Phase| {
        let one = match own.magnetic {
            Some(_) => "x,y,z,1",
            None => "x,y,z",
        };
        (own.space_group().operations().len() > 1).then(|| {
            Command::LowerSymmetry(Box::new(LowerSymmetry {
                phase: phase.clone(),
                operations: vec![one.into()],
            }))
        })
    };
    if let Some(command) = lower(&own) {
        then(&mut now, command)?;
    }
    if cells > 1 {
        let mut axes = [[0.0; 3]; 3];
        for (i, &n) in supercell.iter().enumerate() {
            axes[i][i] = f64::from(n);
        }
        let change = ChangeAxes {
            phase: phase.clone(),
            axes,
            origin: [0.0; 3],
        };
        then(&mut now, Command::ChangeAxes(Box::new(change)))?;
        if let Some(command) = lower(&of_name(&now, phase)?) {
            then(&mut now, command)?;
        }
    }

    let own = of_name(&now, phase)?;
    let to_fractional = inverse(&transposed(&edges(own.cell())));
    let mut random = Random::new(*seed, 0);
    let mut moved = 0;
    for site in own.sites() {
        let shift: [f64; 3] = std::array::from_fn(|_| 0.5 * edge * random.signed());
        let shift = times(&to_fractional, shift);
        let names =
            ["x", "y", "z"].map(|axis| format!("{phase}/{}/{axis}", site.label.replace('/', "_")));
        let is_own = |name: &String| {
            let param = now.params.get(name);
            param.is_some_and(|param| !matches!(param.state, State::Tied(_)))
        };
        if !names.iter().all(is_own) {
            return Err(format!(
                "the place of {} in {phase} is tied to other parameters",
                site.label
            ));
        }
        for ((name, start), shift) in names.into_iter().zip(site.xyz).zip(shift) {
            let value = start + shift;
            commands.push(Command::Set { name, value });
        }
        moved += 1;
    }
    match moved {
        0 => Err(format!("{phase} has no atoms")),
        _ => Ok(commands),
    }
}

/// The edges of a cell by rows, in Å along axes at right angles.
fn edges([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [[f64; 3]; 3] {
    let [(_, ca), (_, cb), (sg, cg)] = [alpha, beta, gamma].map(|v| v.to_radians().sin_cos());
    let along = (ca - cb * cg) / sg;
    [
        [a, 0.0, 0.0],
        [b * cg, b * sg, 0.0],
        [
            c * cb,
            c * along,
            c * (1.0 - cb * cb - along * along).sqrt(),
        ],
    ]
}

/// As the snapshot has it now.
fn of_name(snapshot: &Snapshot, name: &str) -> Result<Phase, String> {
    let phases = structures(snapshot)?.into_iter().flat_map(|(_, own)| own);
    let mut own = phases.filter(|own| own.name == name);
    own.next()
        .ok_or_else(|| format!("there is no phase {name}"))
}

/// The changes that give the atoms of a phase random moments, each between a half of `size` (μB)
/// and all of it, or up to it where a part that stays is larger than that half already. The
/// refined parameters of the moments change, or where none is refined all that are not tied; what
/// is tied to them follows. The same seed gives the same moments.
pub fn random_moments(
    snapshot: &Snapshot,
    phase: &str,
    size: f64,
    seed: u64,
) -> Result<Vec<Command>, String> {
    if !(size.is_finite() && size > 0.0) {
        return Err(format!("a largest moment of {size} μB"));
    }
    let mut atoms: Vec<Atom> = Vec::new();
    for (index, entry) in entries(&of_name(snapshot, phase)?).iter().enumerate() {
        let names = entry.numbers.iter().map(|last| Number {
            name: format!("{phase}/{}/{last}", entry.name),
            angle: is_angle(last),
        });
        let numbers = names.filter(|number| {
            let param = snapshot.params.get(&number.name);
            param.is_some_and(|param| !matches!(param.state, State::Tied(_)))
        });
        atoms.push(Atom {
            index,
            numbers: numbers.collect(),
        });
    }
    let is_free = |number: &Number| {
        let param = &snapshot.params[&number.name];
        matches!(param.state, State::Free { .. })
    };
    if atoms.iter().flat_map(|atom| &atom.numbers).any(is_free) {
        for atom in &mut atoms {
            atom.numbers.retain(is_free);
        }
    }
    atoms.retain(|atom| atom.numbers.iter().any(|number| !number.angle));
    if atoms.is_empty() {
        return Err(format!("{phase} has no moment that could change"));
    }

    let mut random = Random::new(seed, 0);
    let mut trial = snapshot.clone();
    for number in atoms.iter().flat_map(|atom| &atom.numbers) {
        set(&mut trial, &number.name, drawn(number, &mut random));
    }
    let mut first = trial.clone();
    for atom in &atoms {
        atom.scale(&mut first, &trial, 0.0);
    }
    let rest = sizes(&first, phase)?;
    let whole = sizes(&trial, phase)?;
    let start = trial.clone();
    let mut wanted = Vec::new();
    for atom in &atoms {
        let rest = rest[atom.index];
        if rest >= size {
            return Err(format!(
                "what stays of the moment of {} has {rest:.2} μB",
                atom.name()
            ));
        }
        if whole[atom.index] == 0.0 {
            return Err(format!("{} cannot have a moment", atom.name()));
        }
        let least = rest.max(0.5 * size);
        let goal = least + (size - least) * random.unit();
        wanted.push(goal);
        atom.scale(&mut trial, &start, goal / whole[atom.index]);
    }
    // Where nothing stays, the size goes with the factor and one step is enough.
    let made = sizes(&trial, phase)?;
    for (atom, goal) in atoms.iter().zip(wanted) {
        if (made[atom.index] - goal).abs() > 1.0e-6 * size {
            let mut at = |factor| {
                atom.scale(&mut trial, &start, factor);
                Ok::<_, String>(sizes(&trial, phase)?[atom.index])
            };
            let mut low = 0.0;
            let mut high = 1.0;
            while at(high)? < goal {
                if high > 1.0e6 {
                    return Err(format!("the moment of {} does not grow", atom.name()));
                }
                low = high;
                high *= 2.0;
            }
            for _ in 0..30 {
                let middle = 0.5 * (low + high);
                match at(middle)? < goal {
                    true => low = middle,
                    false => high = middle,
                }
            }
            at(low)?;
        }
    }
    let numbers = atoms.into_iter().flat_map(|atom| atom.numbers);
    let changes = numbers.map(|Number { name, .. }| Command::Set {
        value: trial.params[&name].value,
        name,
    });
    Ok(changes.collect())
}

struct Number {
    name: String,
    angle: bool,
}

struct Atom {
    /// Among the entries of the phase.
    index: usize,
    numbers: Vec<Number>,
}

impl Atom {
    fn name(&self) -> &str {
        let name = &self.numbers[0].name;
        name.rsplit_once('/').map_or(name, |(atom, _)| atom)
    }

    fn scale(&self, to: &mut Snapshot, from: &Snapshot, factor: f64) {
        for number in self.numbers.iter().filter(|number| !number.angle) {
            set(to, &number.name, factor * from.params[&number.name].value);
        }
    }
}

fn set(snapshot: &mut Snapshot, name: &str, value: f64) {
    if let Some(param) = snapshot.params.get_mut(name) {
        param.value = value;
    }
}

/// An angle in degrees, or a number of a normal distribution, for which all directions of
/// components at right angles are as likely.
fn drawn(number: &Number, random: &mut Random) -> f64 {
    let last = number.name.rsplit('/').next().unwrap_or_default();
    match last.split('_').next() {
        Some("theta" | "itheta") => random.signed().acos().to_degrees(),
        _ if number.angle => 180.0 * random.signed(),
        _ => (-2.0 * (1.0 - random.unit()).ln()).sqrt() * (TAU * random.unit()).cos(),
    }
}

fn sizes(snapshot: &Snapshot, name: &str) -> Result<Vec<f64>, String> {
    largest(&of_name(snapshot, name)?)
}
