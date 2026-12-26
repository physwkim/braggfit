//! Random moments to start a refinement from.

mod common;

use std::sync::Arc;

use hrpd_engine::{
    Formula, FourierMoment, Magnetic, MagneticAtom, MagneticFormFactor, MomentForm, Moments, Phase,
    Radiation, State,
};
use hrpd_project::magnetic::size;
use hrpd_project::{
    Caller, Command, End, Method, Project, RandomDisplacements, random_displacements,
    random_moments, structures,
};

const INCOMMENSURATE: [f64; 3] = [0.0, 0.0, 0.31];
const FREE: State = State::Free {
    min: None,
    max: None,
};

fn project(k: [f64; 3], form: MomentForm, moments: &[[[f64; 3]; 2]]) -> Project {
    let mut setup = common::setup(20);
    setup.radiation = Radiation::Neutron;
    let site = setup.phases[0].sites()[0].label.clone();
    let images = ["x,y,z", "x+1,y,z"];
    let atoms = moments.iter().zip(images).zip(["one", "two"]);
    let atoms = atoms.map(|((&[real, imaginary], image), name)| MagneticAtom {
        name: name.into(),
        site: site.clone(),
        image: image.into(),
        multipoles: Vec::new(),
        form_factor: MagneticFormFactor::from(Vec::new()),
        moments: vec![FourierMoment { real, imaginary }],
        form,
    });
    setup.phases[0].magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![k],
        operations: Vec::new(),
        moments: Moments::Atoms(atoms.collect()),
    });
    let mut truth = hrpd_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    truth.get_mut("pattern/background/0").unwrap().value = 50.0;
    let calculated = hrpd_engine::calculate(&setup, &truth).unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = calculated;
    Project::new(setup).unwrap()
}

fn state(project: &Project, name: &str, state: State) {
    let name = name.into();
    project.execute(Command::SetState { name, state }).unwrap();
}

fn start(project: &Project, seed: u64) -> Vec<FourierMoment> {
    let changes = random_moments(&project.snapshot(), "g", 3.0, seed).unwrap();
    project.change(Caller::default(), changes).unwrap();
    now(project).1
}

fn now(project: &Project) -> (Phase, Vec<FourierMoment>) {
    let mut patterns = structures(&project.snapshot()).unwrap();
    let phase = patterns.remove(0).1.remove(0);
    let Some(Magnetic {
        moments: Moments::Atoms(atoms),
        ..
    }) = &phase.magnetic
    else {
        panic!("moments by atom");
    };
    let moments = atoms.iter().map(|atom| atom.moments[0]).collect();
    (phase, moments)
}

fn sizes(project: &Project, k: [f64; 3]) -> Vec<f64> {
    let (phase, moments) = now(project);
    let of = |moment| size(phase.cell(), moment, k);
    moments.iter().map(of).collect()
}

#[test]
fn every_atom_gets_a_moment_within_the_size() {
    let unit = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    for form in [MomentForm::Components, MomentForm::Spherical] {
        let project = project(INCOMMENSURATE, form, &[unit, unit]);
        let first = start(&project, 1);
        let found = sizes(&project, INCOMMENSURATE);
        assert!(
            found.iter().all(|m| (1.5..=3.0 + 1.0e-6).contains(m)),
            "{found:?}"
        );
        assert_ne!(found[0], found[1]);
        assert_ne!(start(&project, 2), first);
        let again = start(&project, 1);
        for (a, b) in again.iter().zip(&first) {
            for axis in 0..3 {
                assert!((a.real[axis] - b.real[axis]).abs() < 1.0e-6);
                assert!((a.imaginary[axis] - b.imaginary[axis]).abs() < 1.0e-6);
            }
        }
        project.execute(Command::Undo).unwrap();
        assert_ne!(now(&project).1, first);
    }
}

#[test]
fn what_is_fixed_beside_refined_ones_stays() {
    let project = project(
        [0.0; 3],
        MomentForm::Components,
        &[[[0.1, 0.1, 2.0], [0.0; 3]]],
    );
    state(&project, "g/one/mx", FREE);
    state(&project, "g/one/my", FREE);
    let own = start(&project, 5);
    assert_eq!(own[0].real[2], 2.0);
    assert!(own[0].real[0] != 0.1 && own[0].real[1] != 0.1);
    let found = sizes(&project, [0.0; 3])[0];
    assert!((1.5..=3.0 + 1.0e-6).contains(&found), "{found}");
    let refused = random_moments(&project.snapshot(), "g", 0.5, 1).unwrap_err();
    assert!(
        refused.contains("what stays of the moment of g/one"),
        "{refused}"
    );
    let refused = random_moments(&project.snapshot(), "g", 0.0, 1).unwrap_err();
    assert!(refused.contains("0 μB"), "{refused}");
}

/// The cell has axes at right angles and only the powder is seen, so that no sign shows.
#[test]
fn a_refinement_finds_the_moment_from_a_random_start() {
    let truth = [1.0, 2.0, 1.5];
    let project = project([0.0; 3], MomentForm::Components, &[[truth, [0.0; 3]]]);
    project.execute(common::sqrt()).unwrap();
    for name in ["scale", "one/mx", "one/my", "one/mz"] {
        state(&project, &format!("g/{name}"), FREE);
    }
    state(&project, "pattern/background/0", FREE);
    for seed in 1..=3 {
        start(&project, seed);
        assert!(matches!(
            common::refine(&project, Method::Rietveld),
            End::Refined {
                committed: Some(_),
                ..
            }
        ));
        let found = now(&project).1[0].real;
        for (value, wanted) in found.iter().zip(truth) {
            assert!((value.abs() - wanted).abs() < 1.0e-3, "{seed}: {found:?}");
        }
    }
}

#[test]
fn a_tied_atom_follows() {
    let unit = [[0.0, 0.0, 1.0], [0.0; 3]];
    let project = project([0.0; 3], MomentForm::Components, &[unit, unit]);
    for axis in ["mx", "my", "mz"] {
        let tie = Formula::parse(&format!("-1 * {{g/one/{axis}}}")).unwrap();
        state(&project, &format!("g/two/{axis}"), State::Tied(tie));
    }
    let own = start(&project, 3);
    for axis in 0..3 {
        assert!((own[0].real[axis] + own[1].real[axis]).abs() < 1.0e-9);
    }
    assert!(own[0].real[0] != 0.0);
}

fn displaced(supercell: [u32; 3], edge: f64, seed: u64) -> Project {
    let project = common::project(20);
    let asked = RandomDisplacements {
        phase: "g".into(),
        supercell,
        edge,
        seed,
    };
    let changes = random_displacements(&project.snapshot(), &asked).unwrap();
    project.change(Caller::default(), changes).unwrap();
    project
}

fn calculated(project: &Project) -> Vec<f64> {
    let now = project.snapshot();
    let setup = &now.experiment.patterns[0].setup;
    let found = hrpd_engine::calculate(setup, &now.params)
        .unwrap()
        .calculated;
    let background = now.params["pattern/background/0"].value;
    found.into_iter().map(|own| own - background).collect()
}

fn off(a: &[f64], b: &[f64]) -> f64 {
    let squares = |v: &mut dyn Iterator<Item = f64>| v.map(|v| v * v).sum::<f64>().sqrt();
    squares(&mut a.iter().zip(b).map(|(a, b)| a - b)) / squares(&mut b.iter().copied())
}

#[test]
fn a_supercell_at_rest_has_the_same_pattern() {
    let own = calculated(&common::project(20));
    let made = displaced([2, 1, 3], 0.0, 1);
    assert_eq!(made.snapshot().revision, 2);
    assert!(off(&calculated(&made), &own) < 1.0e-6);
    project_is_undone(&made, &own);
}

fn project_is_undone(made: &Project, own: &[f64]) {
    made.execute(Command::Undo).unwrap();
    assert!(off(&calculated(made), own) < 1.0e-12);
}

/// The mean of the structure factor over a cube is that of a displacement parameter of edge²/12,
/// as long as the edge is small against the spacings.
#[test]
fn random_displacements_act_as_a_displacement_parameter() {
    let edge = 0.3;
    let u = edge * edge / 12.0;
    let rest = displaced([4, 3, 3], 0.0, 1);
    let made = displaced([4, 3, 3], edge, 1);
    let places = |project: &Project| {
        let mut patterns = structures(&project.snapshot()).unwrap();
        let phase = patterns.remove(0).1.remove(0);
        let cell = phase.cell();
        let places = phase
            .sites()
            .into_iter()
            .map(move |site| std::array::from_fn::<f64, 3, _>(|i| site.xyz[i] * cell[i]));
        places.collect::<Vec<_>>()
    };
    let moved = places(&made).into_iter().zip(places(&rest));
    let moved: Vec<f64> = moved
        .flat_map(|(a, b)| [0, 1, 2].map(|i| a[i] - b[i]))
        .collect();
    assert!(moved.iter().all(|own| own.abs() <= 0.5 * edge + 1.0e-9));
    let mean = moved.iter().map(|own| own * own).sum::<f64>() / moved.len() as f64;
    assert!((mean / u - 1.0).abs() < 0.15, "{mean} for {u}");

    let still = common::project(20);
    let own = calculated(&still);
    let names: Vec<(String, f64)> = (still.snapshot().params.iter())
        .filter(|(name, _)| name.ends_with("/uiso"))
        .map(|(name, param)| (name.clone(), param.value + u))
        .collect();
    for (name, value) in names {
        still.execute(Command::Set { name, value }).unwrap();
    }
    let damped = calculated(&still);
    let found = calculated(&made);
    let (to_damped, to_own) = (off(&found, &damped), off(&found, &own));
    assert!(to_damped < 0.4 * to_own, "{to_damped} {to_own}");
    assert_ne!(calculated(&displaced([4, 3, 3], edge, 2)), found);
}

#[test]
fn displacements_that_cannot_be_are_refused() {
    let project = common::project(20);
    let refused = |phase: &str, supercell, edge| {
        let asked = RandomDisplacements {
            phase: phase.into(),
            supercell,
            edge,
            seed: 1,
        };
        random_displacements(&project.snapshot(), &asked).unwrap_err()
    };
    assert!(refused("other", [1; 3], 0.1).contains("no phase other"));
    assert!(refused("g", [1, 0, 1], 0.1).contains("at least one cell"));
    assert!(refused("g", [90, 90, 90], 0.1).contains("too many"));
    assert!(refused("g", [1; 3], -0.1).contains("a box of"));
}

#[test]
fn a_phase_without_moments_is_refused() {
    let project = common::project(20);
    for (phase, reason) in [("g", "no moment"), ("other", "no phase other")] {
        let refused = random_moments(&project.snapshot(), phase, 3.0, 1).unwrap_err();
        assert!(refused.contains(reason), "{refused}");
    }
}
