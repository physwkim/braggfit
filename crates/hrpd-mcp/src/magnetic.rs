//! Magnetic structures: what a wave vector allows the moments of a site to do, how a choice of it
//! becomes the model of a phase, and where the magnetic reflections are. Moments are those of
//! `hrpd_magnetic`: real·cos(2πk·R) + imaginary·sin(2πk·R) in the cell at R, in μ_B along unit
//! vectors parallel to a, b and c.

use hrpd_engine::{
    BasisVector, FourierMoment, Magnetic, MagneticAtom, MagneticFormFactor, MagneticSite, Moments,
    Phase, RadialTerm, Site,
};
use hrpd_magnetic::{
    Amplitudes, Complex64, Displacement, FormFactor, Mode, ModeModel, ModeStructure, Operation,
    Orbit, RadialIntegral, Reflection, SpaceGroup, Structure,
};
use hrpd_project::Snapshot;
use serde::Deserialize;
use serde_json::{Value, json};

use crate::curves::structures;
use crate::{models, view};

/// The representations of a wave vector with their basis vectors on the atoms of one site.
#[derive(Debug)]
pub struct Choices {
    /// The given wave vector first.
    pub arms: Vec<[f64; 3]>,
    pub opposite: bool,
    /// Those that keep the wave vector.
    pub operations: Vec<String>,
    /// Atoms that these make of each other; one set of coefficients belongs to each.
    pub orbits: Vec<Orbit>,
    pub representations: Vec<Choice>,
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

pub fn choices(phase: &Phase, position: [f64; 3], k: [f64; 3]) -> Result<Choices, String> {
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
    let orbits = star.orbits(position);
    let representations = star.representations().into_iter().map(|representation| {
        let mut vectors = Vec::new();
        for (orbit, atoms) in orbits.iter().enumerate() {
            for partners in star.basis(atoms, &representation) {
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
        let operation = hrpd_engine::operation(o.rotation, o.translation);
        operation.map(view::operation_text)
    });
    Ok(Choices {
        arms: star.arms.iter().map(|arm| arm.k).collect(),
        opposite: star.opposite.is_some(),
        operations: operations.collect::<Result<_, _>>().map_err(words)?,
        orbits,
        representations,
    })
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
            json!({
                "vector": index + 1,
                "atoms": vector.orbit,
                "dimension": vector.partner + 1,
                "amplitudes": amplitudes.collect::<Vec<_>>(),
            })
        });
        json!({
            "number": index + 1,
            "dimension": choice.dimension,
            "characters": choice.characters.iter().copied().map(pair).collect::<Vec<_>>(),
            "vectors": vectors.collect::<Vec<_>>(),
        })
    });
    json!({
        "star": choices.arms.iter().map(|arm| arm.map(number)).collect::<Vec<_>>(),
        "opposite_in_star": choices.opposite,
        "operations": choices.operations,
        "atoms": orbits,
        "representations": all.collect::<Vec<_>>(),
    })
}

/// The site of a phase with this label.
pub fn site(phase: &Phase, label: &str) -> Result<Site, String> {
    let sites = phase.sites();
    let labels: Vec<String> = sites.iter().map(|site| site.label.clone()).collect();
    let found = sites.into_iter().find(|site| site.label == label);
    found.ok_or_else(|| {
        let labels = labels.join(", ");
        format!("{} has no atom {label}; it has {labels}", phase.name)
    })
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
    let mut magnetic = before.cloned().unwrap_or_else(|| Magnetic {
        nuclear: true,
        waves: vec![choices.arms[0]],
        operations: Vec::new(),
        moments: Moments::Modes(Vec::new()),
    });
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
    let mut modes = Vec::new();
    let mut place = sites.len();
    while let Some(at) = sites.iter().position(|own| own.site == label) {
        let own = sites.remove(at);
        place = place.min(at);
        let of = |image: &String| Ok(applied(&Operation::parse(image).map_err(words)?, position));
        let theirs: Vec<[f64; 3]> = own.images.iter().map(of).collect::<Result<_, String>>()?;
        for mode in own.modes.into_iter().filter(|mode| mode.wave != wave) {
            let mut amplitudes = vec![[[0.0; 2]; 3]; positions.len()];
            for (at, amplitude) in theirs.iter().zip(&mode.amplitudes) {
                let same = |p: &[f64; 3]| (0..3).all(|i| (p[i] - at[i]).abs() < 1.0e-3);
                let index = positions.iter().position(same).ok_or_else(|| {
                    format!("{label} has atoms in other cells; remove it from the structure first")
                })?;
                amplitudes[index] = *amplitude;
            }
            modes.push(BasisVector { amplitudes, ..mode });
        }
        form_factor = form_factor.or(Some(own.form_factor));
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
    let mut magnetic = before.cloned().unwrap_or_else(|| Magnetic {
        nuclear: true,
        waves: vec![k],
        operations: Vec::new(),
        moments: Moments::Atoms(Vec::new()),
    });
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
        moments,
    });
    magnetic.moments = Moments::Atoms(atoms);
    Ok(magnetic)
}

/// With the moments that the basis vectors give now as components of every atom. What the
/// representation ties is free after it.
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
                moments: one.moments,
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

/// In place of a form factor that nobody has given yet: 1 at every angle.
pub fn constant() -> MagneticFormFactor {
    MagneticFormFactor(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[0.0; 2]; 3],
        constant: 1.0,
    }])
}

fn applied(operation: &Operation, x: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| {
        let turned = (0..3).map(|j| f64::from(operation.rotation[i][j]) * x[j]);
        turned.sum::<f64>() + operation.translation[i]
    })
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

/// An atom with a moment.
#[derive(Clone, Debug, PartialEq)]
pub struct Moment {
    pub position: [f64; 3],
    /// One for each wave vector.
    pub moments: Vec<FourierMoment>,
    /// The largest that each wave alone gives in any cell.
    pub sizes: Vec<f64>,
}

/// The moments of every entry of a structure: of the atom that is given, or of all that basis
/// vectors are for.
pub fn moments(phase: &Phase, magnetic: &Magnetic) -> Result<Vec<(String, Vec<Moment>)>, String> {
    let cell = phase.cell();
    let made = |position, moments: Vec<FourierMoment>| Moment {
        position,
        sizes: (moments.iter().zip(&magnetic.waves))
            .map(|(moment, k)| size(cell, moment, *k))
            .collect(),
        moments,
    };
    match &magnetic.moments {
        Moments::Atoms(atoms) => (atoms.iter())
            .map(|own| {
                let image = Operation::parse(&own.image).map_err(words)?;
                let position = applied(&image, site(phase, &own.site)?.xyz);
                Ok((own.name.clone(), vec![made(position, own.moments.clone())]))
            })
            .collect(),
        Moments::Modes(sites) => {
            let model = mode_model(phase, magnetic, sites, |mode, _| {
                [mode.real, mode.imaginary]
            })?;
            let built = ModeStructure::new(model).map_err(words)?;
            let mut atoms = built.atoms().atoms.iter().map(|atom| {
                let moments = atom.moments.iter().map(|moment| FourierMoment {
                    real: moment.real,
                    imaginary: moment.imaginary,
                });
                made(atom.position, moments.collect())
            });
            let own = |own: &MagneticSite| {
                let count = own.images.len();
                (own.name.clone(), atoms.by_ref().take(count).collect())
            };
            Ok(sites.iter().map(own).collect())
        }
    }
}

/// The largest size of real·cos(φ) + imaginary·sin(φ) over the phase angles of the cells.
pub fn size([_, _, _, alpha, beta, gamma]: [f64; 6], moment: &FourierMoment, k: [f64; 3]) -> f64 {
    let [yz, xz, xy] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
    let product = |u: [f64; 3], v: [f64; 3]| {
        (u[0] * v[0] + u[1] * v[1] + u[2] * v[2])
            + yz * (u[1] * v[2] + u[2] * v[1])
            + xz * (u[0] * v[2] + u[2] * v[0])
            + xy * (u[0] * v[1] + u[1] * v[0])
    };
    let cosine = product(moment.real, moment.real);
    if k.iter()
        .all(|c| (2.0 * c - (2.0 * c).round()).abs() < 1.0e-6)
    {
        return cosine.max(0.0).sqrt();
    }
    let sine = product(moment.imaginary, moment.imaginary);
    let mixed = product(moment.real, moment.imaginary);
    let half = 0.5 * (cosine - sine);
    (0.5 * (cosine + sine) + half.hypot(mixed)).sqrt()
}

fn mode_model(
    phase: &Phase,
    magnetic: &Magnetic,
    sites: &[MagneticSite],
    coefficient: impl Fn(&BasisVector, usize) -> [f64; 2],
) -> Result<ModeModel, String> {
    let mut count = 0;
    let sites = sites.iter().map(|own| {
        let images = own.images.iter().map(|image| Operation::parse(image));
        let modes = own.modes.iter().map(|mode| {
            let [real, imaginary] = coefficient(mode, count);
            count += 1;
            let complex = |[re, im]: [f64; 2]| Complex64::new(re, im);
            Mode {
                wave: mode.wave,
                amplitudes: mode.amplitudes.iter().map(|a| a.map(complex)).collect(),
                real,
                imaginary,
            }
        });
        Ok(hrpd_magnetic::Site {
            position: site(phase, &own.site)?.xyz,
            occupancy: 1.0,
            displacement: Displacement::Isotropic(0.0),
            form_factor: FormFactor(vec![(
                1.0,
                RadialIntegral {
                    order: 0,
                    gaussians: [[0.0; 2]; 3],
                    constant: 1.0,
                },
            )]),
            modes: modes.collect(),
            images: images.collect::<Result<_, _>>().map_err(words)?,
        })
    });
    Ok(ModeModel {
        cell: phase.cell(),
        waves: magnetic.waves.clone(),
        sites: sites.collect::<Result<_, String>>()?,
    })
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
            let built = Structure::new(hrpd_magnetic::Model {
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
    vec![
        json!({
            "waves": [[0.0, 0.0, 0.5]],
            "operations": ["x,y,z,1"],
            "moments": { "atoms": [{
                "name": "Mn", "site": "Mn1", "image": "x,y,z", "form_factor": ion,
                "moments": [{ "real": [0.0, 0.0, 3.8], "imaginary": [0.0, 0.0, 0.0] }],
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
    vectors: Option<Vec<usize>>,
    form_factor: MagneticFormFactor,
    #[serde(default = "one")]
    start: f64,
}

fn one() -> f64 {
    1.0
}

/// A structure as set_model takes it: that of [`Magnetic`], where a form factor may name an ion of
/// a table and moments may name a representation. `table` reads the file at a path.
pub fn read(
    mut given: Value,
    phase: &Phase,
    table: impl Fn(&str) -> Result<String, String>,
) -> Result<Option<Magnetic>, String> {
    if given == "none" {
        return Ok(None);
    }
    let wrong = |error: serde_json::Error| format!("magnetic: {error}");
    for kind in ["atoms", "modes", "representations"] {
        let entries = given.pointer_mut(&format!("/moments/{kind}"));
        let entries = entries.and_then(Value::as_array_mut).into_iter().flatten();
        for factor in entries.filter_map(|entry| entry.get_mut("form_factor")) {
            if factor.is_object() {
                *factor = json!(from_table(factor, &table)?);
            }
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
        let found = choices(phase, site(phase, &one.site)?.xyz, k)?;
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

fn from_table(
    given: &Value,
    table: &impl Fn(&str) -> Result<String, String>,
) -> Result<MagneticFormFactor, String> {
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct FromTable {
        table: String,
        ion: String,
        #[serde(default)]
        c2: f64,
    }
    let given: FromTable = serde_json::from_value(given.clone())
        .map_err(|error| format!("magnetic: form_factor: {error}"))?;
    let text = table(&given.table)?;
    MagneticFormFactor::from_table(&text, &given.ion, given.c2).map_err(words)
}

/// Three components, which may be fractions as 1/3.
pub fn parse_wave(text: &str) -> Result<[f64; 3], String> {
    let refuse = || format!("“{text}” is not a wave vector, such as 0 0 1/2");
    let number = |text: &str| -> Option<f64> {
        let value = match text.split_once('/') {
            Some((top, bottom)) => top.parse::<f64>().ok()? / bottom.parse::<f64>().ok()?,
            None => text.parse().ok()?,
        };
        value.is_finite().then_some(value)
    };
    let parts = text.split(|c: char| c == ',' || c.is_whitespace());
    let parts: Option<Vec<f64>> = parts.filter(|part| !part.is_empty()).map(number).collect();
    let parts = parts.ok_or_else(refuse)?;
    parts.try_into().map_err(|_| refuse())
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
        let path = path.join("../hrpd-engine/tests/data/general.cif");
        let mut phase = Phase::from_cif("g", &path).unwrap();
        let general = phase.sites()[0].xyz;
        for (k, dimensions, arms) in [
            // The four of 222, and at the zone boundary the pair that its screw axes join.
            ([0.0; 3], vec![1, 1, 1, 1], 1),
            ([0.0, 0.0, 0.5], vec![2], 1),
            ([0.0, 0.0, 0.31], vec![1, 1], 2),
            ([0.11, 0.23, 0.31], vec![1], 4),
        ] {
            let found = choices(&phase, general, k).unwrap();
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
        let found = choices(&phase, general, [0.0; 3]).unwrap();
        assert_eq!(found.operations[0], "x,y,z");
        assert!(found.operations.contains(&"-x+1/2,-y,z+1/2".to_owned()));
        // A centring translation belongs to the group and not to the list.
        phase
            .set_symmetry(&["I".into(), "-x,-y,-z".into()])
            .unwrap();
        let found = choices(&phase, [0.0; 3], [0.0; 3]).unwrap();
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

    fn general() -> Phase {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"));
        let path = path.join("../hrpd-engine/tests/data/general.cif");
        Phase::from_cif("g", &path).unwrap()
    }

    fn chosen(phase: &Phase, before: Option<&Magnetic>, wave: usize, k: [f64; 3]) -> Magnetic {
        let found = choices(phase, site(phase, "Pb1").unwrap().xyz, k).unwrap();
        let wanted = Wanted {
            site: "Pb1",
            wave,
            choices: &found,
            representation: 0,
            vectors: &found.representations[0].first(),
            form_factor: None,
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
    fn a_size_counts_the_angles_of_the_cell_and_the_turn_of_the_wave() {
        let hexagonal = [5.0, 5.0, 9.0, 90.0, 90.0, 120.0];
        let moment = |real, imaginary| FourierMoment { real, imaginary };
        let general = [0.1, 0.2, 0.3];
        for (cell, moment, k, wanted) in [
            (hexagonal, moment([1.0, 1.0, 0.0], [0.0; 3]), [0.0; 3], 1.0),
            (
                [5.0, 5.0, 5.0, 90.0, 90.0, 90.0],
                moment([3.0, 0.0, 0.0], [0.0, 3.0, 0.0]),
                general,
                3.0,
            ),
            (
                hexagonal,
                moment([3.0, 0.0, 0.0], [4.0, 0.0, 0.0]),
                general,
                5.0,
            ),
        ] {
            assert!((size(cell, &moment, k) - wanted).abs() < 1.0e-9);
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
