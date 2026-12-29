//! Magnetic structures: what a wave vector allows the moments of a site to do, how a choice of it
//! becomes the model of a phase, and where the magnetic reflections are. Moments are those of
//! `braggfit_magnetic`: real·cos(2πk·R) + imaginary·sin(2πk·R) in the cell at R, in μ_B along unit
//! vectors parallel to a, b and c.

use braggfit_engine::{
    BasisVector, FourierMoment, Harmonic, Magnetic, MagneticAtom, MagneticFormFactor, MagneticSite,
    MomentForm, Moments, Multipole, Phase, Spherical, SphericalAxes,
};
pub use braggfit_magnetic::Quantity;
use braggfit_magnetic::{
    Amplitudes, Complex64, Helix, ModeStructure, Operation, Orbit, Reflection, SpaceGroup,
    Structure,
};
use braggfit_project::Snapshot;
pub use braggfit_project::magnetic::{Moment, constant, moments, site, size};
use braggfit_project::magnetic::{applied, form_factor, mode_model, multipoles, resolve_axes};
use std::f64::consts::TAU;
use std::fmt::Write;

use serde::Deserialize;
use serde_json::{Value, json};

use crate::irreps::Source;
pub use crate::irreps::{Constant, Entry, Irreps, Own, Symbolic};
use crate::{models, view};
use braggfit_project::structures;

/// The representations of a wave vector with their basis vectors on the atoms of one site.
#[derive(Debug)]
pub struct Choices {
    pub quantity: Quantity,
    /// Å.
    lengths: [f64; 3],
    /// The given wave vector first.
    pub arms: Vec<[f64; 3]>,
    pub opposite: bool,
    /// Those that keep the wave vector.
    pub operations: Vec<String>,
    /// Atoms that these make of each other; one set of coefficients belongs to each.
    pub orbits: Vec<Orbit>,
    pub representations: Vec<Choice>,
    pub table: Symbolic,
}

#[derive(Debug)]
pub struct Choice {
    pub dimension: usize,
    /// In the order of [`Choices::operations`].
    pub characters: Vec<Complex64>,
    pub vectors: Vec<Vector>,
}

impl Choice {
    /// The vectors to start from: of a representation of more dimensions one direction in each.
    pub fn first(&self) -> Vec<usize> {
        let all = self.vectors.iter().enumerate();
        all.filter(|(_, vector)| vector.partner == 0)
            .map(|(index, _)| index)
            .collect()
    }
}

#[derive(Debug)]
pub struct Vector {
    /// Which of [`Choices::orbits`].
    pub orbit: usize,
    /// Which of the dimensions of the representation.
    pub partner: usize,
    pub amplitudes: Amplitudes,
}

fn words(error: impl std::fmt::Display) -> String {
    error.to_string()
}

pub fn choices(
    phase: &Phase,
    position: [f64; 3],
    k: [f64; 3],
    quantity: Quantity,
    own: &Own,
) -> Result<Choices, String> {
    let operations = phase.space_group().operations().iter();
    let operations: Vec<Operation> = operations
        .map(|operation| Operation {
            rotation: operation.rotation(),
            translation: operation.translation().map(|t| t.as_f64()),
            reverses_time: false,
            extra: Vec::new(),
        })
        .collect();
    let group = SpaceGroup::new(phase.cell(), &operations).map_err(words)?;
    let star = group.star(k);
    let orbits = own.orbits(&star, position)?;
    let representations = own.representations(&star)?;
    let table = Symbolic::of(&star, &representations)?;
    let representations = representations.into_iter().map(|representation| {
        let mut vectors = Vec::new();
        for (orbit, atoms) in orbits.iter().enumerate() {
            for partners in star.basis_of(quantity, atoms, &representation) {
                for (partner, amplitudes) in partners.into_iter().enumerate() {
                    vectors.push(Vector {
                        orbit,
                        partner,
                        amplitudes,
                    });
                }
            }
        }
        Choice {
            dimension: representation.dimension,
            characters: representation.characters(),
            vectors,
        }
    });
    let representations = representations.collect();
    let operations = star.little_group.iter().map(|o| {
        let operation = braggfit_engine::operation(o.rotation, o.translation);
        operation.map(view::operation_text)
    });
    Ok(Choices {
        quantity,
        lengths: {
            let [a, b, c, ..] = phase.cell();
            [a, b, c]
        },
        arms: star.arms.iter().map(|arm| arm.k).collect(),
        opposite: star.opposite.is_some(),
        operations: operations.collect::<Result<_, _>>().map_err(words)?,
        orbits,
        representations,
        table,
    })
}

impl Choices {
    /// The matrices of all representations side by side, a line for each operation, and the
    /// constants in them, with tabs between the columns.
    pub fn symbolic(&self) -> String {
        let table = &self.table;
        let numbers = (1..=table.matrices.len()).map(|number| format!("\t{number}"));
        let mut text = format!("operation\telement{}\n", numbers.collect::<String>());
        for (place, operation) in self.operations.iter().enumerate() {
            let own = table.matrices.iter().map(|own| format!("\t{}", own[place]));
            let own: String = own.collect();
            let _ = writeln!(text, "{operation}\t{}{own}", table.elements[place]);
        }
        text + &self.constants()
    }

    /// A line for each constant of the table.
    pub fn constants(&self) -> String {
        let mut text = String::new();
        for own in &self.table.constants {
            let form = own.form.as_ref();
            let form = form.map_or_else(String::new, |form| format!(" = {form}"));
            let value = match own.value.im.abs() < 5.0e-7 {
                true => format!("{:.6}", own.value.re),
                false => format!("{:.6}", own.value),
            };
            let _ = writeln!(text, "{} = {value}{form}", own.name);
        }
        if self.table.has_k() {
            let k = self.arms[0].map(|k| k.to_string()).join(", ");
            let _ = writeln!(text, "(kx, ky, kz) = ({k})");
        }
        if self.table.constants.iter().any(|own| own.value.im != 0.0) {
            text += "a star marks the complex conjugate\n";
        }
        text
    }

    /// The waves of the atoms of `vector` in place of the amplitudes, which are of 1 Å: x4 is
    /// k·(R + x) where the amplitudes go with k·R, and the components are along the whole axes.
    fn waves(&self, vector: &Vector) -> Vec<Harmonic> {
        let atoms = self.orbits[vector.orbit].positions.iter();
        let waves = atoms.zip(&vector.amplitudes).map(|(position, amplitude)| {
            let turns: f64 = (0..3).map(|i| self.arms[0][i] * position[i]).sum();
            let turn = Complex64::cis(TAU * turns);
            let own: [Complex64; 3] =
                std::array::from_fn(|i| amplitude[i] * turn / self.lengths[i]);
            Harmonic {
                cosine: own.map(|c| c.re),
                sine: own.map(|c| c.im),
            }
        });
        waves.collect()
    }
}

/// As the tool `representations` answers.
pub fn shown(choices: &Choices) -> Value {
    let number = |value: f64| (1.0e6 * value).round() / 1.0e6 + 0.0;
    let pair = |value: Complex64| [number(value.re), number(value.im)];
    let orbits = choices.orbits.iter();
    let orbits = orbits.map(|orbit| orbit.positions.iter().map(|p| p.map(number)).collect());
    let orbits: Vec<Vec<[f64; 3]>> = orbits.collect();
    let all = choices.representations.iter().enumerate();
    let all = all.map(|(index, choice)| {
        let vectors = choice.vectors.iter().enumerate().map(|(index, vector)| {
            let amplitudes = vector.amplitudes.iter().map(|a| a.map(pair));
            let mut shown = json!({
                "vector": index + 1,
                "atoms": vector.orbit,
                "dimension": vector.partner + 1,
                "amplitudes": amplitudes.collect::<Vec<_>>(),
            });
            if choices.quantity == Quantity::Displacement {
                let waves = choices.waves(vector).into_iter().map(
                    |own| json!({ "cosine": own.cosine.map(number), "sine": own.sine.map(number) }),
                );
                shown["position"] = waves.collect();
            }
            shown
        });
        json!({
            "number": index + 1,
            "dimension": choice.dimension,
            "characters": choice.characters.iter().copied().map(pair).collect::<Vec<_>>(),
            "matrices": choices.table.matrices[index],
            "vectors": vectors.collect::<Vec<_>>(),
        })
    });
    let constants = choices
        .table
        .constants
        .iter()
        .map(|own| json!({ "name": own.name, "value": pair(own.value), "form": own.form }));
    json!({
        "star": choices.arms.iter().map(|arm| arm.map(number)).collect::<Vec<_>>(),
        "opposite_in_star": choices.opposite,
        "operations": choices.operations,
        "elements": choices.table.elements,
        "constants": constants.collect::<Vec<_>>(),
        "atoms": orbits,
        "representations": all.collect::<Vec<_>>(),
    })
}

/// The same as [`shown`] to read.
pub fn listed(choices: &Choices) -> String {
    let row = |all: &[f64; 3]| all.map(|c| format!("{c:9.5}")).join(" ");
    let arms = choices.arms.iter().copied().map(wave);
    let mut text = format!("star of k: {}\n", arms.collect::<Vec<_>>().join(" "));
    let opposite = if choices.opposite { "" } else { "not " };
    let _ = writeln!(text, "-k is {opposite}in the star");
    let _ = writeln!(text, "== matrices of the representations");
    text += &aligned(&choices.symbolic());
    for (index, own) in choices.representations.iter().enumerate() {
        let count = own.vectors.len();
        let _ = writeln!(
            text,
            "== representation {} of dimension {}: {count} basis vectors",
            index + 1,
            own.dimension
        );
        let characters = choices.operations.iter().zip(&own.characters);
        let characters =
            characters.map(|(operation, value)| format!("{operation} : {}", complex(*value)));
        let _ = writeln!(
            text,
            "characters  {}",
            characters.collect::<Vec<_>>().join("  ")
        );
        for (index, vector) in own.vectors.iter().enumerate() {
            let _ = writeln!(
                text,
                "vector {} (dimension {}): atom at, real and imaginary parts along a, b, c",
                index + 1,
                vector.partner + 1
            );
            let atoms = choices.orbits[vector.orbit].positions.iter();
            for (position, amplitude) in atoms.zip(&vector.amplitudes) {
                let [real, imaginary] = [amplitude.map(|c| c.re), amplitude.map(|c| c.im)];
                let parts = [position, &real, &imaginary].map(row);
                let _ = writeln!(text, "  {}", parts.join("   "));
            }
        }
    }
    text
}

/// Columns that tabs divide, each as wide as its longest.
fn aligned(text: &str) -> String {
    let mut widths: Vec<usize> = Vec::new();
    for line in text.lines().filter(|line| line.contains('\t')) {
        for (place, cell) in line.split('\t').enumerate() {
            let size = cell.chars().count();
            match widths.get_mut(place) {
                Some(width) => *width = size.max(*width),
                None => widths.push(size),
            }
        }
    }
    let lines = text.lines().map(|line| {
        if !line.contains('\t') {
            return format!("{line}\n");
        }
        let cells = line.split('\t').zip(&widths);
        let cells = cells.map(|(cell, &width)| format!("{cell:width$}"));
        let line = cells.collect::<Vec<_>>().join("  ");
        format!("{}\n", line.trim_end())
    });
    lines.collect()
}

/// Basis vectors of one representation for the atoms of one site.
pub struct Wanted<'a> {
    pub site: &'a str,
    /// Which wave vector of the structure the choices are for.
    pub wave: usize,
    pub choices: &'a Choices,
    pub representation: usize,
    pub vectors: &'a [usize],
    /// Without it that of the site stays.
    pub form_factor: Option<MagneticFormFactor>,
    /// Those of the site stay if there are none.
    pub multipoles: Vec<Multipole>,
    /// Coefficient of the first vector on each orbit; the others start from 0.
    pub start: f64,
}

/// `before` with the basis vectors in place of what the site had for that wave vector. Moments
/// that are given as components go, for all sites.
pub fn with_representation(
    phase: &Phase,
    before: Option<&Magnetic>,
    wanted: Wanted<'_>,
) -> Result<Magnetic, String> {
    let Wanted {
        site: label,
        wave,
        choices,
        ..
    } = wanted;
    let position = site(phase, label)?.xyz;
    let number = wanted.representation + 1;
    let choice = choices.representations.get(wanted.representation);
    let choice = choice.ok_or_else(|| {
        let count = choices.representations.len();
        format!("there is no representation {number}: this wave vector has {count}")
    })?;
    if choice.vectors.is_empty() {
        return Err(format!(
            "representation {number} allows no moment on {label}"
        ));
    }
    if wanted.vectors.is_empty() {
        return Err("choose at least one basis vector".into());
    }
    let mut magnetic = before
        .cloned()
        .unwrap_or_else(|| started(vec![choices.arms[0]]));
    if wave >= magnetic.waves.len() {
        return Err(format!("the structure has no wave vector {}", wave + 1));
    }
    let mut sites = match std::mem::replace(&mut magnetic.moments, Moments::Modes(Vec::new())) {
        Moments::Modes(sites) => sites,
        Moments::Atoms(_) => {
            magnetic.operations.clear();
            Vec::new()
        }
    };
    let positions: Vec<[f64; 3]> = (choices.orbits.iter())
        .flat_map(|orbit| orbit.positions.iter().copied())
        .collect();
    let mut form_factor = wanted.form_factor;
    let mut multipoles = wanted.multipoles;
    let mut modes = Vec::new();
    let mut place = sites.len();
    while let Some(at) = sites.iter().position(|own| own.site == label) {
        let own = sites.remove(at);
        place = place.min(at);
        let of = |image: &String| Ok(applied(&Operation::parse(image).map_err(words)?, position));
        let theirs: Vec<[f64; 3]> = own.images.iter().map(of).collect::<Result<_, String>>()?;
        let placed = |given: &Vec<[[f64; 2]; 3]>| {
            let mut amplitudes = vec![[[0.0; 2]; 3]; positions.len()];
            for (at, amplitude) in theirs.iter().zip(given) {
                let same = |p: &[f64; 3]| (0..3).all(|i| (p[i] - at[i]).abs() < 1.0e-3);
                let index = positions.iter().position(same).ok_or_else(|| {
                    format!("{label} has atoms in other cells; remove it from the structure first")
                })?;
                amplitudes[index] = *amplitude;
            }
            Ok::<_, String>(amplitudes)
        };
        for mode in own.modes.into_iter().filter(|mode| mode.wave != wave) {
            modes.push(BasisVector {
                amplitudes: placed(&mode.amplitudes)?,
                domains: (mode.domains.iter())
                    .map(&placed)
                    .collect::<Result<_, _>>()?,
                ..mode
            });
        }
        form_factor = form_factor.or(Some(own.form_factor));
        if multipoles.is_empty() {
            multipoles = own.multipoles;
        }
    }
    let mut started = vec![false; choices.orbits.len()];
    for &index in wanted.vectors {
        let vector = choice.vectors.get(index).ok_or_else(|| {
            let count = choice.vectors.len();
            format!(
                "representation {number} has no basis vector {}: it has {count}",
                index + 1
            )
        })?;
        // The vectors of one site are one list over all of its atoms, whatever orbits they form
        // under this wave vector: another one may join them otherwise.
        let orbits = choices.orbits.iter().enumerate();
        let amplitudes = orbits.flat_map(|(orbit, atoms)| match orbit == vector.orbit {
            true => (vector.amplitudes.iter())
                .map(|a| a.map(|part| [part.re, part.im]))
                .collect(),
            false => vec![[[0.0; 2]; 3]; atoms.positions.len()],
        });
        let first = !std::mem::replace(&mut started[vector.orbit], true);
        modes.push(BasisVector {
            wave,
            amplitudes: amplitudes.collect(),
            domains: Vec::new(),
            real: if first { wanted.start } else { 0.0 },
            imaginary: 0.0,
        });
    }
    modes.sort_by_key(|mode| mode.wave);
    let taken: Vec<&str> = sites.iter().map(|own| own.name.as_str()).collect();
    let own = MagneticSite {
        name: free_name(label, &taken),
        site: label.to_owned(),
        images: (choices.orbits.iter())
            .flat_map(|orbit| orbit.images.iter().map(operation_text))
            .collect(),
        form_factor: form_factor.unwrap_or_else(constant),
        multipoles,
        modes,
    };
    sites.insert(place, own);
    magnetic.moments = Moments::Modes(sites);
    Ok(magnetic)
}

/// `before` with an atom whose moment is given by its components, `moment` along each axis.
/// Coefficients of basis vectors go, for all sites.
pub fn with_atom(
    phase: &Phase,
    before: Option<&Magnetic>,
    k: [f64; 3],
    label: &str,
    moment: [f64; 3],
    form_factor: Option<MagneticFormFactor>,
) -> Result<Magnetic, String> {
    site(phase, label)?;
    let mut magnetic = before.cloned().unwrap_or_else(|| started(vec![k]));
    let mut atoms = match magnetic.moments {
        Moments::Atoms(atoms) => atoms,
        Moments::Modes(_) => Vec::new(),
    };
    let taken: Vec<&str> = atoms.iter().map(|own| own.name.as_str()).collect();
    let mut moments = vec![FourierMoment::default(); magnetic.waves.len()];
    moments[0].real = moment;
    atoms.push(MagneticAtom {
        name: free_name(label, &taken),
        site: label.to_owned(),
        image: "x,y,z".into(),
        form_factor: form_factor.unwrap_or_else(constant),
        multipoles: Vec::new(),
        moments,
        form: braggfit_engine::MomentForm::Components,
    });
    magnetic.moments = Moments::Atoms(atoms);
    Ok(magnetic)
}

/// With the moments that the basis vectors give now as components of every atom. What the
/// representation ties is free after it, the coefficients of multipoles too, which each atom has
/// for itself then.
pub fn as_components(phase: &Phase, magnetic: &Magnetic) -> Result<Magnetic, String> {
    let Moments::Modes(sites) = &magnetic.moments else {
        return Ok(magnetic.clone());
    };
    let found = moments(phase, magnetic)?;
    let mut atoms: Vec<MagneticAtom> = Vec::new();
    for (own, (_, found)) in sites.iter().zip(found) {
        for (image, one) in own.images.iter().zip(found) {
            let taken: Vec<&str> = atoms.iter().map(|own| own.name.as_str()).collect();
            atoms.push(MagneticAtom {
                name: free_name(&own.name, &taken),
                site: own.site.clone(),
                image: image.clone(),
                form_factor: own.form_factor.clone(),
                multipoles: own.multipoles.clone(),
                moments: one.moments,
                form: braggfit_engine::MomentForm::Components,
            });
        }
    }
    Ok(Magnetic {
        moments: Moments::Atoms(atoms),
        operations: Vec::new(),
        ..magnetic.clone()
    })
}

/// `label` as the name of a parameter, with a number if it is taken.
fn free_name(label: &str, taken: &[&str]) -> String {
    let allowed = |c: &char| c.is_ascii_alphanumeric() || matches!(c, '_' | '-');
    let mut name: String = label.chars().filter(allowed).collect();
    if name.is_empty() {
        name = "atom".into();
    }
    let mut numbered = (2..).map(|n| format!("{name}_{n}"));
    match taken.contains(&name.as_str()) {
        true => (numbered.find(|name| !taken.contains(&name.as_str()))).unwrap_or(name),
        false => name,
    }
}

/// With whole cells in the translation, on which the moment of an atom depends.
fn operation_text(operation: &Operation) -> String {
    let row = |i: usize| {
        let mut text = String::new();
        for (factor, axis) in operation.rotation[i].iter().zip(["x", "y", "z"]) {
            match factor {
                0 => continue,
                1 if text.is_empty() => {}
                1 => text.push('+'),
                _ => text.push('-'),
            }
            text.push_str(axis);
        }
        let t = operation.translation[i];
        let fraction = [1, 2, 3, 4, 6, 8, 12].into_iter().find_map(|below| {
            let above = (t * f64::from(below)).round();
            ((t - above / f64::from(below)).abs() < 1.0e-4).then_some((above, below))
        });
        match fraction {
            Some((0.0, _)) => text,
            Some((above, 1)) => format!("{text}{above:+}"),
            Some((above, below)) => format!("{text}{above:+}/{below}"),
            None => format!("{text}{t:+}"),
        }
    };
    [0, 1, 2].map(row).join(",")
}

/// The magnetic structure of a phase where the parameters of the snapshot put it. What is in the
/// phases there has the values of the last fit.
pub fn current(snapshot: &Snapshot, phase: &str) -> Result<Option<Magnetic>, String> {
    Ok(placed(snapshot, phase)?.and_then(|own| own.magnetic))
}

/// A phase that has a magnetic structure, both where the parameters of the snapshot put them.
pub fn placed(snapshot: &Snapshot, phase: &str) -> Result<Option<Phase>, String> {
    let all = snapshot.experiment.patterns.iter();
    let mut all = all.flat_map(|member| &member.setup.phases);
    if !all.any(|own| own.name == phase && own.magnetic.is_some()) {
        return Ok(None);
    }
    let phases = structures(snapshot)?.into_iter();
    let mut phases = phases.flat_map(|(_, phases)| phases);
    Ok(phases.find(|own| own.name == phase && own.magnetic.is_some()))
}

/// A phase where the parameters of the snapshot put it, the only one if no name is given.
pub fn phase(snapshot: &Snapshot, name: Option<&str>) -> Result<Phase, String> {
    let mut phases: Vec<Phase> = Vec::new();
    for phase in structures(snapshot)?.into_iter().flat_map(|(_, all)| all) {
        if phases.iter().all(|known| known.name != phase.name) {
            phases.push(phase);
        }
    }
    view::one(phases, name, "phase", |phase| &phase.name)
}

/// The magnetic reflections with a spacing of at least `smallest` Å that the symmetry allows,
/// from the largest on. The values of the moments do not count.
pub fn reflections(
    phase: &Phase,
    magnetic: &Magnetic,
    smallest: f64,
) -> Result<Vec<Reflection>, String> {
    let sites = match &magnetic.moments {
        Moments::Modes(sites) => sites,
        Moments::Atoms(_) => {
            let operations = magnetic.operations.iter();
            let operations = operations.map(|text| Operation::parse(text));
            let built = Structure::new(braggfit_magnetic::Model {
                cell: phase.cell(),
                operations: operations.collect::<Result<_, _>>().map_err(words)?,
                waves: magnetic.waves.clone(),
                atoms: Vec::new(),
            });
            return built.and_then(|b| b.reflections(smallest)).map_err(words);
        }
    };
    // Basis vectors come without operations. What the representation makes zero is so for
    // coefficients without a relation to each other.
    let any = |_: &BasisVector, count: usize| {
        let turn = |n: usize| (0.618_034 * n as f64).fract() + 0.5;
        [turn(2 * count + 1), turn(2 * count + 2)]
    };
    let built = mode_model(phase, magnetic, sites, any)?;
    let built = ModeStructure::new(built).map_err(words)?;
    let all = built.reflections(smallest).map_err(words)?;
    let all: Vec<(f64, Reflection)> = (all.into_iter())
        .map(|one| (built.evaluate(&one).intensity, one))
        .collect();
    let largest = all.iter().map(|(intensity, _)| *intensity);
    let least = 1.0e-9 * largest.fold(0.0, f64::max);
    let mut found: Vec<Reflection> = Vec::new();
    for (_, one) in all.into_iter().filter(|(intensity, _)| *intensity > least) {
        let same = |known: &&mut Reflection| {
            known.wave == one.wave && (known.spacing - one.spacing).abs() < 1.0e-7 * one.spacing
        };
        let mut near = found.iter_mut().rev().take(2 * magnetic.waves.len() + 2);
        match near.find(same) {
            Some(known) if known.hkl < one.hkl => *known = one,
            Some(_) => {}
            None => found.push(one),
        }
    }
    Ok(found)
}

/// Every form of a magnetic structure that set_model takes, as an example.
pub fn examples() -> Vec<Value> {
    let ion = json!({ "table": "ions.txt", "ion": "Mn3+", "c2": 0.0 });
    let own = json!({ "ion": "Mn3+", "table": [[0.0, 1.0], [0.25, 0.7], [0.5, 0.3], [1.0, 0.05]] });
    let orbitals = json!({ "orbitals": {
        "degree": 2,
        "radial": { "slater": { "power": 2, "zeta": 8.0 } },
        "coefficients": [{ "m": 0, "real": 1.0 }, { "m": 2, "real": 0.3 }],
        "axes": [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
    } });
    vec![
        json!({
            "waves": [[0.0, 0.0, 0.0]],
            "moments": { "atoms": [
                {
                    "name": "Mn", "site": "Mn1", "image": "x,y,z",
                    "form_factor": { "slater": { "power": 4, "zeta": 8.0 } },
                    "multipoles": [
                        { "isotropic": { "table": "ions.txt", "ion": "Mn3+", "orders": [2] } },
                        { "slater": { "order": 4, "power": 4, "zeta": 8.0 } },
                    ],
                    "moments": [{ "real": [0.0, 0.0, 3.8], "imaginary": [0.0, 0.0, 0.0] }],
                },
            ] },
        }),
        json!({
            "waves": [[0.0, 0.0, 0.0]],
            "moments": { "atoms": [{
                "name": "Mn", "site": "Mn1", "image": "x,y,z", "form_factor": orbitals,
                "moments": [{ "real": [0.0, 0.0, 3.8], "imaginary": [0.0, 0.0, 0.0] }],
            }] },
        }),
        json!({
            "waves": [[0.0, 0.0, 0.5]],
            "operations": ["x,y,z,1"],
            "moments": { "atoms": [{
                "name": "Mn", "site": "Mn1", "image": "x,y,z", "form_factor": ion,
                "multipoles": { "table": "ions.txt", "ion": "Mn3+", "orders": [2] },
                "moments": [{ "real": [0.0, 0.0, 3.8], "imaginary": [0.0, 0.0, 0.0] }],
            }] },
        }),
        json!({
            "waves": [[0.0, 0.0, 0.5]],
            "moments": { "atoms": [{
                "name": "Mn", "site": "Mn1", "image": "x,y,z", "form_factor": own,
                "form": "spherical",
                "moments": [{ "real": { "size": 3.8, "theta": 90.0, "phi": 30.0 } }],
            }] },
        }),
        json!({
            "waves": [[0.0, 0.0, 0.5]],
            "moments": { "representations": [{
                "site": "Mn1", "wave": 0, "number": 1, "vectors": [1], "form_factor": ion,
                "start": 3.8,
            }] },
        }),
        json!("none"),
    ]
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FromRepresentation {
    site: String,
    #[serde(default)]
    wave: usize,
    /// These from 1, as the tool `representations` has them.
    number: usize,
    irreps: Option<Source>,
    #[serde(default)]
    sublattices: Vec<[f64; 3]>,
    vectors: Option<Vec<usize>>,
    form_factor: MagneticFormFactor,
    #[serde(default)]
    multipoles: Vec<Multipole>,
    #[serde(default = "one")]
    start: f64,
}

fn one() -> f64 {
    1.0
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SizeAndAngles {
    size: f64,
    #[serde(default)]
    theta: f64,
    #[serde(default)]
    phi: f64,
}

/// A moment that goes round: the real and the imaginary part at right angles.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GivenHelix {
    size: f64,
    isize: f64,
    #[serde(default)]
    theta: f64,
    #[serde(default)]
    phi: f64,
    #[serde(default)]
    chi: f64,
}

impl GivenHelix {
    /// The real and the imaginary part.
    pub fn components(&self, axes: &SphericalAxes) -> Result<[[f64; 3]; 2], String> {
        // Components do not keep the plane of a helix with one part alone.
        if self.size <= 0.0 || self.isize == 0.0 || !(0.0..=180.0).contains(&self.theta) {
            return Err(
                "the size of a helix is above 0, isize is not 0, and theta is from 0 to 180".into(),
            );
        }
        Ok(axes.helix_components(Helix {
            sizes: [self.size, self.isize],
            theta: self.theta,
            phi: self.phi,
            chi: self.chi,
        }))
    }
}

/// Where the moments are helices, their components.
fn helices(name: &str, moments: &mut [Value], axes: &SphericalAxes) -> Result<bool, String> {
    let is_helix = |moment: &Value| moment.get("size").is_some();
    if !moments.iter().any(is_helix) {
        return Ok(false);
    }
    if !moments.iter().all(is_helix) {
        return Err(format!("{name}: give all its moments as a helix or none"));
    }
    for moment in moments {
        let read = serde_json::from_value::<GivenHelix>(moment.take());
        let read = read.map_err(|error| error.to_string());
        let parts = read.and_then(|helix| helix.components(axes));
        let [real, imaginary] = parts.map_err(|error| format!("{name}: {error}"))?;
        *moment = json!({ "real": real, "imaginary": imaginary });
    }
    Ok(true)
}

/// An atom with its moments by size and angles, or as a helix, is refined by them.
fn to_components(atom: &mut Value, axes: &SphericalAxes) -> Result<(), String> {
    let name = atom["name"].as_str().unwrap_or("atom").to_owned();
    let Some(atom) = atom.as_object_mut() else {
        return Ok(());
    };
    // The older name.
    if let Some(form) = atom.remove("spherical") {
        atom.entry("form").or_insert(form);
    }
    if atom.get("form") == Some(&json!(MomentForm::Components)) {
        atom.remove("form");
    }
    if let Some(moments) = atom.get_mut("moments").and_then(Value::as_array_mut)
        && helices(&name, moments, axes)?
    {
        atom.insert("form".into(), json!(MomentForm::Helix));
        return Ok(());
    }
    let moments = atom.get_mut("moments").and_then(Value::as_array_mut);
    let parts = (moments.into_iter().flatten())
        .filter_map(Value::as_object_mut)
        .flat_map(|moment| moment.values_mut());
    let (by_angles, by_components): (Vec<_>, Vec<_>) = parts.partition(|part| part.is_object());
    if by_angles.is_empty() {
        return Ok(());
    }
    if !by_components.is_empty() {
        return Err(format!(
            "{name}: give all its moments by components or all by angles"
        ));
    }
    for part in by_angles {
        let read = serde_json::from_value(part.take());
        let SizeAndAngles { size, theta, phi } =
            read.map_err(|error| format!("{name}: {error}"))?;
        if size < 0.0 || !(0.0..=180.0).contains(&theta) {
            return Err(format!(
                "{name}: a size is 0 or more, and theta from 0 to 180"
            ));
        }
        // Components do not keep an angle that means nothing.
        let along_z = theta == 0.0 || theta == 180.0;
        if (size == 0.0 && theta != 0.0) || ((size == 0.0 || along_z) && phi != 0.0) {
            return Err(format!(
                "{name}: a moment of size 0 has no angles and one along z no phi; leave them out \
                 here, and set their parameters afterwards"
            ));
        }
        *part = json!(axes.components(Spherical { size, theta, phi }));
    }
    atom.insert("form".into(), json!(MomentForm::Spherical));
    Ok(())
}

/// A structure as set_model takes it: that of [`Magnetic`], where a form factor may name an ion of
/// a table, a moment may have a size and angles, and moments may name a
/// representation. `table` reads the table of form factors at a path, and `text` any other file.
pub fn read(
    mut given: Value,
    phase: &Phase,
    table: impl Fn(&str) -> Result<String, String>,
    text: impl Fn(&str) -> Result<String, String>,
) -> Result<Option<Magnetic>, String> {
    if given == "none" {
        return Ok(None);
    }
    let wrong = |error: serde_json::Error| format!("magnetic: {error}");
    for kind in ["atoms", "modes", "representations"] {
        let entries = given.pointer_mut(&format!("/moments/{kind}"));
        let entries = entries.and_then(Value::as_array_mut).into_iter().flatten();
        let told = |error| format!("magnetic: {error}");
        for entry in entries {
            let label = entry["site"].as_str().unwrap_or_default().to_owned();
            if let Some(factor) = entry.get_mut("form_factor") {
                resolve_axes(factor, phase, &label).map_err(told)?;
                *factor = json!(form_factor(factor.take(), &table).map_err(told)?);
            }
            if let Some(own) = entry.get_mut("multipoles") {
                *own = json!(multipoles(own.take(), &table).map_err(told)?);
            }
        }
    }
    let atoms = given.pointer_mut("/moments/atoms");
    if let Some(atoms) = atoms.and_then(Value::as_array_mut) {
        let axes = SphericalAxes::new(phase.cell()).map_err(words)?;
        for atom in atoms {
            to_components(atom, &axes).map_err(|error| format!("magnetic: {error}"))?;
        }
    }
    let taken = given.pointer_mut("/moments/representations");
    let Some(chosen) = taken.map(Value::take) else {
        let read: Magnetic = serde_json::from_value(given.clone()).map_err(wrong)?;
        return match models::unknown(&given, &json!(read)) {
            Some(name) => Err(format!("magnetic: `{name}` is not known here")),
            None => Ok(Some(read)),
        };
    };
    given["moments"] = json!({ "modes": [] });
    let asked = given.clone();
    let mut magnetic: Magnetic = serde_json::from_value(given).map_err(wrong)?;
    let chosen: Vec<FromRepresentation> = serde_json::from_value(chosen).map_err(wrong)?;
    for one in chosen {
        let k = magnetic.waves.get(one.wave).copied();
        let k = k.ok_or_else(|| format!("magnetic: there is no wave {}; from 0", one.wave))?;
        let irreps = one.irreps.map(|source| source.read(&text)).transpose()?;
        let own = Own {
            irreps,
            sublattices: one.sublattices,
        };
        let position = site(phase, &one.site)?.xyz;
        let found = choices(phase, position, k, Quantity::Moment, &own)?;
        let from_one = |number: usize| number.checked_sub(1).ok_or("magnetic: numbers from 1");
        let representation = from_one(one.number)?;
        let vectors = match one.vectors {
            Some(vectors) => (vectors.into_iter())
                .map(from_one)
                .collect::<Result<Vec<_>, _>>()?,
            None => (found.representations.get(representation))
                .map(Choice::first)
                .unwrap_or_default(),
        };
        let wanted = Wanted {
            site: &one.site,
            wave: one.wave,
            choices: &found,
            representation,
            vectors: &vectors,
            form_factor: Some(one.form_factor),
            multipoles: one.multipoles,
            start: one.start,
        };
        let made = with_representation(phase, Some(&magnetic), wanted);
        magnetic = made.map_err(|error| format!("magnetic: {error}"))?;
    }
    if let Some(name) = models::unknown(&asked, &json!(magnetic)) {
        return Err(format!("magnetic: `{name}` is not known here"));
    }
    Ok(Some(magnetic))
}

/// Three components, which may be fractions as 1/3.
pub fn parse_wave(text: &str) -> Result<[f64; 3], String> {
    three(text).ok_or_else(|| format!("“{text}” is not a wave vector, such as 0 0 1/2"))
}

/// Positions with a semicolon between them; none of an empty text.
pub fn parse_positions(text: &str) -> Result<Vec<[f64; 3]>, String> {
    let all = text.split(';').filter(|part| !part.trim().is_empty());
    let position = |part: &str| {
        let part = part.trim();
        three(part).ok_or_else(|| format!("“{part}” is not a position, such as 0 1/2 0.25"))
    };
    all.map(position).collect()
}

fn three(text: &str) -> Option<[f64; 3]> {
    let number = |text: &str| -> Option<f64> {
        let value = match text.split_once('/') {
            Some((top, bottom)) => top.parse::<f64>().ok()? / bottom.parse::<f64>().ok()?,
            None => text.parse().ok()?,
        };
        value.is_finite().then_some(value)
    };
    let parts = text.split(|c: char| c == ',' || c.is_whitespace());
    let parts: Option<Vec<f64>> = parts.filter(|part| !part.is_empty()).map(number).collect();
    parts?.try_into().ok()
}

/// One wave vector or several, with a semicolon between them.
pub fn parse_waves(text: &str) -> Result<Vec<[f64; 3]>, String> {
    text.split(';').map(parse_wave).collect()
}

/// A structure of these wave vectors, before it has a moment.
pub fn started(waves: Vec<[f64; 3]>) -> Magnetic {
    Magnetic {
        nuclear: true,
        waves,
        operations: Vec::new(),
        moments: Moments::Modes(Vec::new()),
    }
}

/// To three decimal places: `0`, `-0.5`, `0.5 - 0.866i`.
pub fn complex(value: Complex64) -> String {
    let short = |x: f64| ((1000.0 * x).round() / 1000.0 + 0.0).to_string();
    let (re, im) = (short(value.re), short(value.im));
    let minus = im.strip_prefix('-');
    let size = match minus.unwrap_or(&im) {
        "1" => "",
        size => size,
    };
    match (&*re, &*im, minus) {
        (_, "0", _) => re,
        ("0", _, None) => format!("{size}i"),
        ("0", _, Some(_)) => format!("-{size}i"),
        (_, _, None) => format!("{re} + {size}i"),
        (_, _, Some(_)) => format!("{re} - {size}i"),
    }
}

pub fn wave(k: [f64; 3]) -> String {
    let short = |x: f64| ((1.0e4 * x).round() / 1.0e4 + 0.0).to_string();
    let [a, b, c] = k.map(short);
    format!("({a} {b} {c})")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn every_basis_vector_is_in_one_representation() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"));
        let path = path.join("../braggfit-engine/tests/data/general.cif");
        let mut phase = Phase::from_cif("g", &path).unwrap();
        let general = phase.sites()[0].xyz;
        for (k, dimensions, arms) in [
            // The four of 222, and at the zone boundary the pair that its screw axes join.
            ([0.0; 3], vec![1, 1, 1, 1], 1),
            ([0.0, 0.0, 0.5], vec![2], 1),
            ([0.0, 0.0, 0.31], vec![1, 1], 2),
            ([0.11, 0.23, 0.31], vec![1], 4),
        ] {
            let found = choices(&phase, general, k, Quantity::Moment, &Own::default()).unwrap();
            let all = &found.representations;
            let of: Vec<usize> = all.iter().map(|r| r.dimension).collect();
            assert_eq!((of, found.arms.len()), (dimensions, arms), "{k:?}");
            assert_eq!(all.iter().map(|r| r.vectors.len()).sum::<usize>(), 12);
            for r in all {
                assert_eq!(r.characters.len(), found.operations.len());
                for vector in &r.vectors {
                    let atoms = &found.orbits[vector.orbit].positions;
                    assert_eq!(vector.amplitudes.len(), atoms.len());
                }
            }
        }
        let found = choices(&phase, general, [0.0; 3], Quantity::Moment, &Own::default()).unwrap();
        assert_eq!(found.operations[0], "x,y,z");
        assert!(found.operations.contains(&"-x+1/2,-y,z+1/2".to_owned()));
        // A centring translation belongs to the group and not to the list.
        phase
            .set_symmetry(&["I".into(), "-x,-y,-z".into()])
            .unwrap();
        let found = choices(
            &phase,
            [0.0; 3],
            [0.0; 3],
            Quantity::Moment,
            &Own::default(),
        )
        .unwrap();
        assert_eq!(found.operations, ["x,y,z", "-x,-y,-z"]);
        // The centring fixes the second atom by the first, and a moment does not change under
        // inversion, so one of the two representations cannot be here.
        let mut counts: Vec<usize> = found
            .representations
            .iter()
            .map(|r| r.vectors.len())
            .collect();
        counts.sort_unstable();
        assert_eq!(counts, [0, 3]);
    }

    #[test]
    fn a_displacement_is_the_same_as_a_wave_of_the_superspace_model() {
        let phase = general();
        let [a, b, c, ..] = phase.cell();
        let k = [0.0, 0.0, 0.31];
        let found = choices(
            &phase,
            phase.sites()[0].xyz,
            k,
            Quantity::Displacement,
            &Own::default(),
        )
        .unwrap();
        for vector in found.representations.iter().flat_map(|own| &own.vectors) {
            let waves = found.waves(vector);
            let atoms = found.orbits[vector.orbit].positions.iter();
            for ((x, amplitude), wave) in atoms.zip(&vector.amplitudes).zip(waves) {
                for cell in [0.0, 1.0, 7.0] {
                    let by_cell = Complex64::cis(-TAU * k[2] * cell);
                    let (sin, cos) = (TAU * k[2] * (cell + x[2])).sin_cos();
                    for (i, edge) in [a, b, c].into_iter().enumerate() {
                        let moved = wave.cosine[i] * cos + wave.sine[i] * sin;
                        assert!((moved * edge - (amplitude[i] * by_cell).re).abs() < 1.0e-12);
                    }
                }
            }
        }
    }

    fn general() -> Phase {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"));
        let path = path.join("../braggfit-engine/tests/data/general.cif");
        Phase::from_cif("g", &path).unwrap()
    }

    fn chosen(phase: &Phase, before: Option<&Magnetic>, wave: usize, k: [f64; 3]) -> Magnetic {
        let found = choices(
            phase,
            site(phase, "Pb1").unwrap().xyz,
            k,
            Quantity::Moment,
            &Own::default(),
        )
        .unwrap();
        let wanted = Wanted {
            site: "Pb1",
            wave,
            choices: &found,
            representation: 0,
            vectors: &found.representations[0].first(),
            form_factor: None,
            multipoles: Vec::new(),
            start: 1.5,
        };
        with_representation(phase, before, wanted).unwrap()
    }

    #[test]
    fn a_second_wave_vector_leaves_the_first_as_it_is() {
        let phase = general();
        let first = chosen(&phase, None, 0, [0.0; 3]);
        let mut both = first.clone();
        both.waves.push([0.11, 0.23, 0.31]);
        let both = chosen(&phase, Some(&both), 1, [0.11, 0.23, 0.31]);
        let of = |magnetic: &Magnetic| {
            let mut all = moments(&phase, magnetic).unwrap().remove(0).1;
            all.sort_by(|a, b| a.position.partial_cmp(&b.position).unwrap());
            all
        };
        let (before, after) = (of(&first), of(&both));
        assert_eq!((before.len(), after.len()), (4, 4));
        for (before, after) in before.iter().zip(&after) {
            assert_eq!(before.moments[0], after.moments[0]);
            assert!(after.sizes[1] > 0.0);
        }
        // The same choice again changes nothing.
        assert_eq!(chosen(&phase, Some(&both), 1, both.waves[1]), both);
    }

    #[test]
    fn reflections_are_those_that_the_moments_can_give() {
        let phase = general();
        for k in [[0.0; 3], [0.0, 0.0, 0.5], [0.0, 0.0, 0.31]] {
            let modes = chosen(&phase, None, 0, k);
            let found = reflections(&phase, &modes, 1.5).unwrap();
            let atoms = as_components(&phase, &modes).unwrap();
            let all = reflections(&phase, &atoms, 1.5).unwrap();
            assert!(!found.is_empty() && found.len() <= all.len());
            for one in &found {
                let near = |other: &&Reflection| (other.spacing - one.spacing).abs() < 1.0e-9;
                assert!(all.iter().any(|other| near(&other)), "{k:?} {:?}", one.hkl);
            }
            let ordered = found.windows(2).all(|w| w[0].spacing >= w[1].spacing);
            assert!(ordered, "{k:?}");
        }
    }

    #[test]
    fn an_operation_keeps_whole_cells() {
        for text in ["x,y,z", "-x+1/2,y-1,z-1/4", "x-y+2/3,x+5/3,-z+1/12"] {
            assert_eq!(operation_text(&Operation::parse(text).unwrap()), text);
        }
    }

    #[test]
    fn a_wave_vector_may_have_fractions() {
        assert_eq!(parse_wave("1/3, -1/2 0.25"), Ok([1.0 / 3.0, -0.5, 0.25]));
        let two = vec![[0.0, 0.0, 0.5], [0.5, 0.0, 0.0]];
        assert_eq!(parse_waves("0 0 1/2; 1/2 0 0"), Ok(two));
        assert!(parse_waves("0 0 1/2;").is_err());
        for text in ["", "0 0", "0 0 0 0", "1/0 0 0", "a 0 0", "0 0 nan"] {
            assert!(parse_wave(text).is_err(), "{text}");
        }
    }

    #[test]
    fn a_complex_number_is_short() {
        for (re, im, text) in [
            (0.0, 0.0, "0"),
            (-0.0001, 0.0, "0"),
            (-1.0, 0.0, "-1"),
            (0.0, 1.0, "i"),
            (0.0, -1.0, "-i"),
            (0.5, -0.866_025, "0.5 - 0.866i"),
            (1.0, 1.0, "1 + i"),
        ] {
            assert_eq!(complex(Complex64::new(re, im)), text);
        }
    }
}
