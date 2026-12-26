mod common;

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use hrpd_engine::{
    Amount, Anomalous, BackgroundSpec, EngineError, Experiment, FormFactor, Formula, FourierMoment,
    Harmonic, Interpolation, Listed, Listing, Magnetic, MagneticAtom, MagneticFormFactor, Member,
    Modulated, ModulatedAtom, Moments, Period, RadialTerm, Radiation, Sampling, ScatteringLength,
    Shell, State, Status, TermSpec, Weighting,
};
use hrpd_project::{Command, End, Method, Project, Reply};

use common::{project, refine, setup, sqrt};

#[test]
fn refinement_needs_a_weighting_when_the_data_have_no_sigma() {
    for method in [Method::Rietveld, Method::LeBail] {
        let project = project(50);
        let before = project.snapshot();
        let End::Failed(reason) = refine(&project, method) else {
            panic!("refined without a weighting");
        };
        assert_eq!(reason, EngineError::NoWeighting.to_string());
        assert!(Arc::ptr_eq(&before, &project.snapshot()));
    }
}

#[test]
fn every_weighting_can_be_chosen() {
    for weighting in [Weighting::Sqrt, Weighting::Unit, Weighting::Likelihood] {
        let project = project(50);
        let pattern = "pattern".into();
        project
            .execute(Command::SetWeighting { pattern, weighting })
            .unwrap();
        let End::Refined { outcome, .. } = refine(&project, Method::Rietveld) else {
            panic!("no result");
        };
        assert_eq!(outcome.status, Status::Converged, "{weighting:?}");
        let counted = weighting == Weighting::Likelihood;
        assert_eq!(outcome.deviance.is_some(), counted);
    }
}

#[test]
fn a_phase_takes_given_intensities_and_its_atoms_back() {
    let project = project(50);
    let atoms = values(&project, "g/Pb1/");
    assert!(!atoms.is_empty());
    project
        .execute(Command::Set {
            name: "g/scale".into(),
            value: 7.0,
        })
        .unwrap();
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("given.int");
    std::fs::write(&path, "one\ntwo\n0 0 2 2 30.0\n0 1 1 4 20.0\n").unwrap();
    let load = Command::LoadIntensities {
        pattern: "pattern".into(),
        phase: "g".into(),
        path,
        amount: Amount::Area,
    };
    project.execute(load).unwrap();
    assert!(values(&project, "g/Pb1/").is_empty());
    assert_eq!(values(&project, "g/scale")[0].1, 7.0);
    let set = |intensities| Command::SetIntensities {
        pattern: "pattern".into(),
        phase: "g".into(),
        intensities,
    };
    let half = Listing {
        amount: Amount::Area,
        reflections: vec![Listed {
            hkl: [0, 1, 1],
            multiplicity: 2,
            value: 1.0,
        }],
    };
    let refused = project.execute(set(Some(half))).unwrap_err().to_string();
    assert!(refused.contains("the list has 2 reflections"), "{refused}");
    project.execute(set(None)).unwrap();
    assert_eq!(values(&project, "g/Pb1/"), atoms);
}

#[test]
fn an_atom_takes_a_given_form_factor_and_that_of_the_table_back() {
    let project = project(50);
    let calculated = || match project.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let before = calculated();
    let set = |label: &str, f: f64| Command::SetFormFactors {
        pattern: "pattern".into(),
        phase: "g".into(),
        form_factors: [(
            label.to_owned(),
            FormFactor::Gaussians {
                terms: Vec::new(),
                constant: f,
            },
        )]
        .into(),
    };
    let refused = project.execute(set("Q", 1.0)).unwrap_err().to_string();
    assert!(refused.contains("g/Q: not an atom"), "{refused}");
    project.execute(set("Pb1", 5.0)).unwrap();
    assert_ne!(calculated(), before);
    let none = Command::SetFormFactors {
        pattern: "pattern".into(),
        phase: "g".into(),
        form_factors: BTreeMap::new(),
    };
    project.execute(none).unwrap();
    assert_eq!(calculated(), before);

    let shells = |shells: &[(&str, f64, usize)]| Command::SetShells {
        phase: "g".into(),
        shells: (shells.iter())
            .map(|&(label, radius, order)| (label.to_owned(), Shell { radius, order }.into()))
            .collect(),
    };
    project.execute(shells(&[("O1", 0.4, 2)])).unwrap();
    assert_ne!(calculated(), before);
    let set = Command::Set {
        name: "g/O1/radius".into(),
        value: 0.7,
    };
    project.execute(set).unwrap();
    project
        .execute(shells(&[("O1", 0.4, 2), ("S1", 0.2, 0)]))
        .unwrap();
    let snapshot = project.snapshot();
    assert_eq!(snapshot.params["g/O1/radius"].value, 0.7);
    let shown = |name| hrpd_project::units::unit(&snapshot.experiment, name);
    assert_eq!(shown("g/O1/radius"), Some("angstrom"));
    let body = Command::SetShells {
        phase: "g".into(),
        shells: serde_json::from_str(
            r#"{ "O1": { "cylinder": { "radii": [0.4, 0.5], "length": 0.6,
                 "z": [0, 0, 1], "x": [1, 0, 0] } } }"#,
        )
        .unwrap(),
    };
    project.execute(body).unwrap();
    let snapshot = project.snapshot();
    for (name, size) in [("radius_1", 0.4), ("radius_2", 0.5), ("length", 0.6)] {
        let name = format!("g/O1/{name}");
        let experiment = &snapshot.experiment;
        assert_eq!(snapshot.params[&name].value, size);
        let unit = hrpd_project::units::unit(experiment, &name);
        assert_eq!(unit, Some("angstrom"));
        let group = hrpd_project::groups::group(experiment, &name);
        assert_eq!(group, hrpd_project::groups::Group::Atoms);
        assert!(!hrpd_project::groups::is_usual(experiment, &name));
    }
    project.execute(shells(&[])).unwrap();
    assert_eq!(calculated(), before);
}

#[test]
fn a_nucleus_takes_a_given_length_and_that_of_the_table_back() {
    let set = |label: &str, length: ScatteringLength| Command::SetScatteringLengths {
        pattern: "pattern".into(),
        phase: "g".into(),
        lengths: [(label.to_owned(), length)].into(),
    };
    let project = project(50);
    let refused = project.execute(set("Pb1", 5.0.into())).unwrap_err();
    assert!(refused.to_string().contains("for neutrons"), "{refused}");
    let neutrons = Command::SetRadiation {
        pattern: "pattern".into(),
        radiation: Radiation::Neutron,
    };
    project.execute(neutrons).unwrap();
    let calculated = || match project.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let before = calculated();
    let refused = project.execute(set("Q", 1.0.into())).unwrap_err();
    assert!(refused.to_string().contains("g/Q"), "{refused}");
    project.execute(set("Pb1", 5.0.into())).unwrap();
    let real = calculated();
    assert_ne!(real, before);
    project.execute(set("Pb1", [5.0, 3.0].into())).unwrap();
    assert_ne!(calculated(), real);
    let none = Command::SetScatteringLengths {
        pattern: "pattern".into(),
        phase: "g".into(),
        lengths: BTreeMap::new(),
    };
    project.execute(none).unwrap();
    assert_eq!(calculated(), before);
}

#[test]
fn the_density_of_a_moment_stays_when_something_else_changes() {
    let magnetic = |x: f64, power: u8| -> Magnetic {
        serde_json::from_value(serde_json::json!({
            "waves": [[0.0, 0.0, 0.0]],
            "moments": { "atoms": [{
                "name": "m", "site": "Pb1", "image": "x,y,z",
                "form_factor": { "slater": { "power": 4, "zeta": 8.0 } },
                "multipoles": [{ "slater": { "order": 4, "power": power, "zeta": 6.0 } }],
                "moments": [{ "real": [x, 0.0, 0.0], "imaginary": [0.0, 0.0, 0.0] }],
            }] },
        }))
        .unwrap()
    };
    let mut setup = setup(50);
    setup.radiation = Radiation::Neutron;
    let project = Project::new(setup).unwrap();
    let set = |x, power| {
        let magnetic = Some(magnetic(x, power));
        let phase = "g".into();
        project
            .execute(Command::SetMagnetic { phase, magnetic })
            .unwrap();
    };
    set(3.0, 4);
    let names = ["g/m/zeta", "g/m/multipole_4_0", "g/m/multipole_zeta_4"];
    let values = || names.map(|name| project.snapshot().params[name].value);
    assert_eq!(values(), [8.0, 0.0, 6.0]);
    for (name, value) in names.into_iter().zip([7.5, 0.2, 5.5]) {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    }
    set(3.5, 4);
    assert_eq!(project.snapshot().params["g/m/mx"].value, 3.5);
    assert_eq!(values(), [7.5, 0.2, 5.5]);
    // The coefficients of another function are not those of this one.
    set(3.5, 5);
    assert_eq!(values(), [7.5, 0.0, 6.0]);
}

#[test]
fn the_density_of_a_wave_of_moments_stays_when_something_else_changes() {
    let set = |project: &Project, x: f64, power: u8| {
        let modulated = serde_json::from_value(serde_json::json!({
            "wave": [0.0, 0.0, 0.31],
            "operations": ["-x1+1/2,-x2,x3+1/2,x4", "-x1,x2+1/2,-x3+1/2,-x4"],
            "period": { "incommensurate": { "order": 1 } },
            "atoms": [{ "site": "Pb1", "moment": {
                "form_factor": { "slater": { "power": 4, "zeta": 8.0 } },
                "multipoles": [{ "slater": { "order": 4, "power": power, "zeta": 6.0 } }],
                "waves": [{ "cosine": [x, 0.0, 0.0], "sine": [0.0, 0.0, 0.0] }],
            } }],
        }))
        .unwrap();
        let (phase, modulated) = ("g".into(), Some(modulated));
        project
            .execute(Command::SetModulated { phase, modulated })
            .unwrap();
    };
    let mut setup = setup(50);
    setup.radiation = Radiation::Neutron;
    let project = Project::new(setup).unwrap();
    set(&project, 3.0, 4);
    let names = [
        "g/Pb1/zeta",
        "g/Pb1/multipole_4_0",
        "g/Pb1/multipole_zeta_4",
    ];
    let values = || names.map(|name| project.snapshot().params[name].value);
    assert_eq!(values(), [8.0, 0.0, 6.0]);
    for (name, value) in names.into_iter().zip([7.5, 0.2, 5.5]) {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    }
    set(&project, 3.5, 4);
    assert_eq!(project.snapshot().params["g/Pb1/mx_c1"].value, 3.5);
    assert_eq!(values(), [7.5, 0.2, 5.5]);
    set(&project, 3.5, 5);
    assert_eq!(values(), [7.5, 0.0, 6.0]);
}

#[test]
fn a_phase_takes_a_magnetic_structure_and_gives_it_up() {
    let magnetic = |x: f64| Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: "Pb1".into(),
            image: "x,y,z".into(),
            multipoles: Vec::new(),
            form_factor: MagneticFormFactor::from(vec![RadialTerm {
                weight: 1.0,
                order: 0,
                gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
                constant: 0.0,
            }]),
            moments: vec![FourierMoment {
                real: [x, 0.0, 0.0],
                imaginary: [0.0; 3],
            }],
            form: hrpd_engine::MomentForm::Components,
        }]),
    };
    let set = |magnetic| Command::SetMagnetic {
        phase: "g".into(),
        magnetic,
    };
    let mut patterns = Vec::new();
    for (name, radiation) in [
        ("n", Radiation::Neutron),
        ("x", Radiation::XRay { polarization: 0.5 }),
        ("m", Radiation::Neutron),
    ] {
        let mut setup = setup(50);
        setup.radiation = radiation;
        patterns.push(Member {
            name: name.into(),
            weight: 1.0,
            setup,
        });
    }
    let project = Project::new(Experiment {
        patterns,
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let calculated = || match project.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns,
        other => panic!("{other:?}"),
    };
    let before = calculated();
    project.execute(set(Some(magnetic(3.0)))).unwrap();
    let with = calculated();
    let same = |i: usize| before[i].calculated == with[i].calculated;
    assert_eq!([same(0), same(1), same(2)], [false, true, false]);

    let moment = |value| Command::Set {
        name: "g/m/mx".into(),
        value,
    };
    project.execute(moment(2.5)).unwrap();
    // The same again changes nothing; another one starts with its own numbers.
    project.execute(set(Some(magnetic(3.0)))).unwrap();
    assert_eq!(project.snapshot().params["g/m/mx"].value, 2.5);
    project.execute(set(Some(magnetic(3.5)))).unwrap();
    assert_eq!(project.snapshot().params["g/m/mx"].value, 3.5);
    // Whether it is refined stays, as far as the range holds the new number.
    let range = |min| State::Free {
        min: Some(min),
        max: None,
    };
    for (min, kept) in [(3.0, range(3.0)), (3.2, State::Fixed)] {
        project
            .execute(Command::SetState {
                name: "g/m/mx".into(),
                state: range(min),
            })
            .unwrap();
        project.execute(set(Some(magnetic(3.1)))).unwrap();
        assert_eq!(project.snapshot().params["g/m/mx"].state, kept);
        project.execute(set(Some(magnetic(3.5)))).unwrap();
    }

    // Of two ties, the one to a parameter that goes is lost, and told.
    let mut two = magnetic(3.5);
    let Moments::Atoms(atoms) = &mut two.moments else {
        unreachable!()
    };
    let mut other = atoms[0].clone();
    (other.name, other.image) = ("n".into(), "1/2-x,-y,1/2+z".into());
    atoms.push(other);
    project.execute(set(Some(two.clone()))).unwrap();
    let tied = |formula| State::Tied(Formula::parse(formula).unwrap());
    for (name, formula) in [("g/n/mx", "-1 * {g/m/mx}"), ("g/n/my", "0.5 * {g/n/mz}")] {
        let (name, state) = (name.into(), tied(formula));
        project.execute(Command::SetState { name, state }).unwrap();
    }
    let with_ties = project.snapshot();
    let Moments::Atoms(atoms) = &mut two.moments else {
        unreachable!()
    };
    atoms[0].form = hrpd_engine::MomentForm::Spherical;
    project.execute(set(Some(two))).unwrap();
    let after = project.snapshot();
    assert_eq!(after.params["g/n/mx"].state, State::Fixed);
    assert_eq!(after.params["g/n/my"].state, tied("0.5 * {g/n/mz}"));
    let lost = after.lost_ties(&with_ties);
    assert_eq!(lost, ["no longer tied: g/n/mx = -1 * {g/m/mx}"]);
    project.execute(set(Some(magnetic(3.5)))).unwrap();

    let lines = |terms| Command::SetTerms {
        pattern: "n".into(),
        terms,
    };
    let own = vec![TermSpec::MagneticLines { phase: 0 }];
    project.execute(lines(own)).unwrap();
    let mut alone = magnetic(3.0);
    alone.nuclear = false;
    for (command, why) in [
        (set(None), "widths of magnetic lines"),
        (set(Some(alone)), "for neutrons, and x has others"),
        (
            Command::SetMagnetic {
                phase: "q".into(),
                magnetic: None,
            },
            "no phase is named q",
        ),
        (
            Command::SetRadiation {
                pattern: "n".into(),
                radiation: Radiation::XRay { polarization: 0.5 },
            },
            "for neutrons alone",
        ),
    ] {
        let refused = project.execute(command).unwrap_err().to_string();
        assert!(refused.contains(why), "{refused}");
    }
    project.execute(lines(Vec::new())).unwrap();
    project.execute(set(None)).unwrap();
    let now = calculated();
    assert!((0..3).all(|i| before[i].calculated == now[i].calculated));
    assert!(!project.snapshot().params.contains_key("g/m/mx"));
}

#[test]
fn x_rays_take_waves_without_moments_for_an_extracted_phase() {
    let project = project(50);
    let bare = |nuclear| Command::SetMagnetic {
        phase: "g".into(),
        magnetic: Some(Magnetic {
            nuclear,
            waves: vec![[0.5, 0.0, 0.0]],
            operations: Vec::new(),
            moments: Moments::Atoms(Vec::new()),
        }),
    };
    let lebail = |lebail| Command::SetLeBail {
        pattern: "pattern".into(),
        phase: "g".into(),
        lebail,
    };
    let refused = project.execute(bare(true)).unwrap_err().to_string();
    assert!(refused.contains("for neutrons alone"), "{refused}");
    project.execute(lebail(true)).unwrap();
    project.execute(bare(false)).unwrap();
    let snapshot = project.snapshot();
    let phase = &snapshot.experiment.patterns[0].setup.phases[0];
    assert!(!phase.magnetic.as_ref().unwrap().nuclear);
    let refused = project.execute(lebail(false)).unwrap_err().to_string();
    assert!(refused.contains("for neutrons alone"), "{refused}");
    project
        .execute(Command::SetMagnetic {
            phase: "g".into(),
            magnetic: None,
        })
        .unwrap();
    project.execute(lebail(false)).unwrap();
}

#[test]
fn f_prime_and_f_double_prime_come_from_the_table_or_by_atom() {
    let set = |table, sites: &[(&str, &[[f64; 2]])]| Command::SetAnomalous {
        pattern: "pattern".into(),
        phase: "g".into(),
        anomalous: Anomalous {
            table,
            sites: (sites.iter())
                .map(|(label, pairs)| ((*label).to_owned(), pairs.to_vec()))
                .collect(),
        },
    };
    let project = project(50);
    let calculated = || match project.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let none = calculated();
    project.execute(set(true, &[])).unwrap();
    let table = calculated();
    assert_ne!(table, none);
    let one = [("Pb1", &[[-4.0, 8.5]][..])];
    project.execute(set(true, &one)).unwrap();
    let both = calculated();
    assert_ne!(both, table);
    project.execute(set(false, &one)).unwrap();
    assert_ne!(calculated(), both);

    let before = project.snapshot().revision;
    for (sites, reason) in [
        (("Q", &[[1.0, 1.0]][..]), "g/Q, which is not an atom"),
        (("Pb1", &[[-4.0, -8.5]][..]), "not negative"),
        (("Pb1", &[[-4.0, 8.5]; 3][..]), "3 pairs of f′ and f″ for"),
    ] {
        let refused = project.execute(set(true, &[sites])).unwrap_err();
        assert!(refused.to_string().contains(reason), "{refused}");
    }
    assert_eq!(project.snapshot().revision, before);
    project.execute(set(false, &[])).unwrap();
    assert_eq!(calculated(), none);

    let neutrons = Command::SetRadiation {
        pattern: "pattern".into(),
        radiation: Radiation::Neutron,
    };
    project.execute(neutrons).unwrap();
    let refused = project.execute(set(true, &[])).unwrap_err().to_string();
    assert!(refused.contains("for X-rays"), "{refused}");
}

#[test]
fn own_widths_bring_their_parameters_and_leave_the_others() {
    let project = project(50);
    let set = |own_widths| Command::SetOwnWidths {
        pattern: "pattern".into(),
        phase: "g".into(),
        own_widths,
    };
    let value = |name: &str, value| Command::Set {
        name: name.into(),
        value,
    };
    project.execute(value("pattern/W", 0.02)).unwrap();
    let before = project.snapshot().params.clone();
    project.execute(set(true)).unwrap();
    let new: Vec<String> = (project.snapshot().params.keys())
        .filter(|name| !before.contains_key(*name))
        .cloned()
        .collect();
    assert_eq!(new, ["g/U", "g/V", "g/W", "g/X", "g/Y"]);
    project.execute(value("g/X", 0.1)).unwrap();
    project.execute(set(true)).unwrap();
    assert_eq!(project.snapshot().params["g/X"].value, 0.1);
    project.execute(set(false)).unwrap();
    assert_eq!(project.snapshot().params, before);
}

#[test]
fn particle_sizes_are_given_for_all_phases_or_none() {
    let project = project(50);
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
    let name = "k".into();
    project.execute(Command::AddPhase { name, path }).unwrap();
    let set = |sizes: &[(&str, f64)]| Command::SetParticles {
        pattern: "pattern".into(),
        particle_um: (sizes.iter())
            .map(|(phase, size)| ((*phase).to_owned(), *size))
            .collect(),
    };
    let sizes = || {
        let snapshot = project.snapshot();
        let phases = &snapshot.experiment.patterns[0].setup.phases;
        phases.iter().map(|p| p.particle_um).collect::<Vec<_>>()
    };
    for (given, reason) in [
        (&[("g", 28.0)][..], "k has no particle size"),
        (&[("g", 28.0), ("k", 0.0)], "k: a particle size of 0 µm"),
        (
            &[("g", 28.0), ("k", 5.0), ("q", 1.0)],
            "no phase is named q",
        ),
    ] {
        let refused = project.execute(set(given)).unwrap_err().to_string();
        assert!(refused.contains(reason), "{refused}");
    }
    assert_eq!(sizes(), [None; 2]);
    let both = [("g", 28.0), ("k", 5.0)];
    project.execute(set(&both)).unwrap();
    assert_eq!(sizes(), [Some(28.0), Some(5.0)]);
    project.execute(set(&[])).unwrap();
    assert_eq!(sizes(), [None; 2]);

    let neutrons = Command::SetRadiation {
        pattern: "pattern".into(),
        radiation: Radiation::Neutron,
    };
    project.execute(neutrons).unwrap();
    let refused = project.execute(set(&both)).unwrap_err().to_string();
    assert!(refused.contains("for X-rays"), "{refused}");
    project.execute(set(&[])).unwrap();
}

#[test]
fn a_phase_takes_another_space_group_and_that_of_its_cif_back() {
    let project = project(50);
    let strain = TermSpec::Strain {
        phase: 0,
        strain: 1.0e-3,
        mixing: 0.5,
    };
    project
        .execute(Command::SetTerms {
            pattern: "pattern".into(),
            terms: vec![strain],
        })
        .unwrap();
    project
        .execute(Command::Set {
            name: "g/a".into(),
            value: 6.01,
        })
        .unwrap();
    let before = values(&project, "g/");
    let set = |operations: &[&str]| Command::SetSymmetry {
        phase: "g".into(),
        operations: operations.iter().map(ToString::to_string).collect(),
    };
    for (operations, message) in [
        (&["-y,x,z"][..], "g: "),
        (&["x+y,y,z"], "belong to no space group"),
        (&["Q"], "no lattice"),
    ] {
        let error = project.execute(set(operations)).unwrap_err().to_string();
        assert!(error.contains(message), "{error}");
    }
    project.execute(set(&["-x,1/2+y,1/2-z"])).unwrap();
    assert_eq!(values(&project, "g/beta"), [("g/beta".into(), 90.0)]);
    assert_eq!(values(&project, "g/a")[0].1, 6.01);
    assert!(values(&project, "g/s").len() > before.iter().filter(|p| p.0.contains("/s")).count());
    project.execute(set(&[])).unwrap();
    assert_eq!(values(&project, "g/"), before);
}

#[test]
fn only_a_converged_refinement_is_committed() {
    for (max_iterations, converges) in [(1, false), (100, true)] {
        let project = project(max_iterations);
        project.execute(sqrt()).unwrap();
        let before = project.snapshot();
        let End::Refined { outcome, committed } = refine(&project, Method::Rietveld) else {
            panic!("no result");
        };
        assert_eq!(
            outcome.status == Status::Converged,
            converges,
            "{outcome:?}"
        );
        let current = project.snapshot();
        assert_eq!(Arc::ptr_eq(&before, &current), !converges);
        assert_eq!(
            committed.is_some_and(|c| Arc::ptr_eq(&c, &current)),
            converges
        );
    }
}

#[test]
fn a_rejected_command_changes_nothing() {
    let project = project(50);
    let before = project.snapshot();
    let set = |name: &str| Command::Set {
        name: name.into(),
        value: 1.0,
    };
    let tie = |name: &str, formula| Command::SetState {
        name: name.into(),
        state: State::Tied(Formula::parse(formula).unwrap()),
    };
    for (command, message) in [
        (set("g/nothing"), "unknown parameter g/nothing"),
        (set("g/alpha"), "g/alpha is fixed at 90 by symmetry"),
        (tie("g/nothing", "g/a"), "unknown parameter g/nothing"),
        (tie("g/a", "2 * {g/nothing}"), "unknown parameter g/nothing"),
        (tie("g/a", "g/alpha"), "g/alpha is fixed at 90 by symmetry"),
        (tie("g/a", "g/a"), "ties form a cycle: g/a → g/a"),
    ] {
        let error = project.execute(command).unwrap_err().to_string();
        assert!(error.starts_with(message), "{error}");
        assert!(Arc::ptr_eq(&before, &project.snapshot()));
    }
    project.execute(tie("g/a", "g/b")).unwrap();
    let error = project.execute(tie("g/b", "g/a")).unwrap_err();
    assert!(error.to_string().starts_with("ties form a cycle"));
}

#[test]
fn a_new_shape_starts_from_its_values_and_leaves_the_rest() {
    let project = project(50);
    let shape = |phase: Option<&str>, text: &str| {
        let shape = (!text.is_empty()).then(|| serde_json::from_str(text).unwrap());
        project.execute(Command::SetShape {
            pattern: "pattern".into(),
            phase: phase.map(Into::into),
            shape,
        })
    };
    let state = |name: &str, state| {
        let name = name.into();
        project.execute(Command::SetState { name, state }).unwrap();
    };
    let own = || {
        let snapshot = project.snapshot();
        let names = snapshot.params.iter().filter_map(|(name, param)| {
            let last = name.split('/').next_back().unwrap();
            let of_shape = last.starts_with("eta") || last.starts_with('m');
            of_shape.then(|| (name.clone(), param.value))
        });
        names.collect::<Vec<_>>()
    };
    let before = project.snapshot().params.clone();
    assert!(own().is_empty());

    shape(None, r#"{"name": "pseudo_voigt", "eta": [0.3, 0.0]}"#).unwrap();
    let of = |owner: &str, eta: f64| {
        [
            (format!("{owner}/eta"), eta),
            (format!("{owner}/eta_slope"), 0.0),
        ]
    };
    assert_eq!(own(), of("pattern", 0.3));
    for name in ["g/scale", "pattern/background/0"] {
        assert_eq!(project.snapshot().params[name], before[name]);
    }

    // The same name with another starting value.
    let name = "pattern/eta".into();
    project.execute(Command::Set { name, value: 0.9 }).unwrap();
    shape(None, r#"{"name": "pseudo_voigt", "eta": [0.4, 0.0]}"#).unwrap();
    assert_eq!(own(), of("pattern", 0.4));

    // The shape of the pattern has no parameters while no phase has it.
    shape(Some("g"), r#"{"name": "pseudo_voigt", "eta": [0.6, 0.0]}"#).unwrap();
    assert_eq!(own(), of("g", 0.6));
    let tie = State::Tied(Formula::parse("0.1 * {g/eta}").unwrap());
    state("pattern/zero", tie);
    let refused = project.snapshot();
    let error = shape(Some("g"), "").unwrap_err().to_string();
    assert!(error.starts_with("unknown parameter g/eta"), "{error}");
    assert!(shape(Some("h"), "").is_err());
    assert!(Arc::ptr_eq(&refused, &project.snapshot()));
    state("pattern/zero", State::Fixed);
    shape(Some("g"), "").unwrap();
    assert_eq!(own(), of("pattern", 0.4));
    shape(None, "").unwrap();
    let after = project.snapshot().params.clone();
    assert!(after.keys().eq(before.keys()));
}

#[test]
fn a_goniometer_radius_brings_the_displacement_and_takes_it_out() {
    let project = project(50);
    let radius = |radius_mm| {
        project.execute(Command::SetRadius {
            pattern: "pattern".into(),
            radius_mm,
        })
    };
    let name = "pattern/displacement";
    let before = project.snapshot().params.clone();
    radius(Some(217.5)).unwrap();
    assert_eq!(project.snapshot().params[name].value, 0.0);
    let set = Command::Set {
        name: name.into(),
        value: 0.1,
    };
    project.execute(set).unwrap();
    radius(Some(173.0)).unwrap();
    let kept = project.snapshot();
    assert_eq!(kept.params[name].value, 0.1);
    assert_eq!(kept.experiment.patterns[0].setup.radius_mm, Some(173.0));

    for wrong in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let error = radius(Some(wrong)).unwrap_err().to_string();
        assert!(error.contains("above 0"), "{error}");
    }
    assert!(Arc::ptr_eq(&kept, &project.snapshot()));
    radius(None).unwrap();
    assert_eq!(project.snapshot().params, before);
}

#[test]
fn the_points_become_means_over_bins_and_back() {
    let project = project(50);
    let sampling = |sampling| {
        project.execute(Command::SetSampling {
            pattern: "pattern".into(),
            sampling,
        })
    };
    let calculated = || match project.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let points = calculated();
    let params = project.snapshot().params.clone();
    sampling(Sampling::Bins { width: 0.02 }).unwrap();
    let kept = project.snapshot();
    assert_eq!(kept.params, params);
    assert_ne!(calculated(), points);

    for (width, reason) in [
        (0.0, "above 0"),
        (f64::NAN, "above 0"),
        (0.03, "does not fit points"),
    ] {
        let error = sampling(Sampling::Bins { width }).unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    }
    assert!(Arc::ptr_eq(&kept, &project.snapshot()));
    sampling(Sampling::Point).unwrap();
    assert_eq!(calculated(), points);
}

#[test]
fn the_axial_divergence_starts_from_its_values_and_goes() {
    let project = project(50);
    let axial = |axial| {
        project.execute(Command::SetAxial {
            pattern: "pattern".into(),
            axial,
        })
    };
    let shape = |text: &str| {
        project.execute(Command::SetShape {
            pattern: "pattern".into(),
            phase: None,
            shape: serde_json::from_str(text).unwrap(),
        })
    };
    let before = values(&project, "pattern/");
    axial(Some([0.01, 0.02])).unwrap();
    let own = |name: &str| project.snapshot().params[name].value;
    assert_eq!([own("pattern/S_L"), own("pattern/H_L")], [0.01, 0.02]);
    axial(Some([0.03, 0.0])).unwrap();
    assert_eq!([own("pattern/S_L"), own("pattern/H_L")], [0.03, 0.0]);

    let kept = project.snapshot();
    for wrong in [[-0.01, 0.0], [0.0, f64::NAN]] {
        let error = axial(Some(wrong)).unwrap_err().to_string();
        assert!(error.contains("0 or more"), "{error}");
    }
    let refused = shape(r#"{ "name": "gaussian" }"#).unwrap_err().to_string();
    assert!(refused.contains("Thompson-Cox-Hastings"), "{refused}");
    assert!(Arc::ptr_eq(&kept, &project.snapshot()));

    // It goes together with the asymmetry of the same shape.
    shape(r#"{ "name": "thompson_cox_hastings", "asymmetry": [-0.05, 0.0, 0.0, 0.0] }"#).unwrap();
    assert_eq!(
        [own("pattern/S_L"), own("pattern/asymmetry_1")],
        [0.03, -0.05]
    );
    axial(None).unwrap();
    assert!(!project.snapshot().params.contains_key("pattern/S_L"));
    shape("null").unwrap();
    assert_eq!(values(&project, "pattern/"), before);

    shape(r#"{ "name": "gaussian" }"#).unwrap();
    assert!(axial(Some([0.01, 0.01])).is_err());
}

#[test]
fn a_pattern_gets_its_own_cell_and_gives_it_back() {
    let member = |name: &str| Member {
        name: name.into(),
        weight: 1.0,
        setup: setup(50),
    };
    let project = Project::new(Experiment {
        patterns: vec![member("one"), member("two")],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let shared = project.snapshot().params["g/a"].value;
    let own = |value| Command::Set {
        name: "two/g/a".into(),
        value,
    };
    let share = |name: &str| Command::Share { name: name.into() };
    assert!(project.execute(share("two/g/a")).is_err());
    project.execute(own(shared + 0.1)).unwrap();
    let snapshot = project.snapshot();
    assert_eq!(snapshot.params["g/a"].value, shared);
    assert_eq!(snapshot.params["two/g/a"].value, shared + 0.1);
    let tie = Command::SetState {
        name: "g/b".into(),
        state: State::Tied(Formula::parse("two/g/a").unwrap()),
    };
    project.execute(tie).unwrap();
    assert!(project.execute(share("two/g/a")).is_err(), "g/b needs it");
    let fixed = Command::SetState {
        name: "g/b".into(),
        state: State::Fixed,
    };
    project.execute(fixed).unwrap();
    project.execute(share("two/g/a")).unwrap();
    assert!(!project.snapshot().params.contains_key("two/g/a"));
    for name in ["g/a", "two/g/scale", "two/zero"] {
        assert!(project.execute(share(name)).is_err(), "{name}");
    }
    let weight = |weight| Command::SetWeight {
        pattern: "two".into(),
        weight,
    };
    assert!(project.execute(weight(0.0)).is_err());
    project.execute(weight(2.0)).unwrap();
    assert_eq!(project.snapshot().experiment.patterns[1].weight, 2.0);
}

fn values(project: &Project, text: &str) -> Vec<(String, f64)> {
    let snapshot = project.snapshot();
    let found = snapshot
        .params
        .iter()
        .filter(|(name, _)| name.contains(text));
    found
        .map(|(name, param)| (name.clone(), param.value))
        .collect()
}

#[test]
fn terms_keep_the_parameters_that_stay() {
    let project = project(50);
    let terms = |terms: Vec<TermSpec>| {
        let pattern = "pattern".into();
        project.execute(Command::SetTerms { pattern, terms })
    };
    let strain = |strain| TermSpec::Strain {
        phase: 0,
        strain,
        mixing: 0.5,
    };
    let capillary = TermSpec::Capillary { mu_r: 0.3 };
    let before = project.snapshot().params.clone();
    terms(vec![strain(1.0e-3), capillary.clone()]).unwrap();
    let started = values(&project, "g/s");
    assert_eq!(values(&project, "strain_mixing").len(), 1);
    let set = |name: &str, value| {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    };
    set("pattern/muR", 0.4);
    set("g/s400", 7.0);

    // One goes, the other stays as it is.
    let capillary = TermSpec::Capillary { mu_r: 0.4 };
    terms(vec![capillary.clone()]).unwrap();
    assert_eq!(values(&project, "pattern/muR")[0].1, 0.4);
    assert!(values(&project, "g/s400").is_empty());
    // Another start is another term.
    terms(vec![capillary, strain(1.0e-3)]).unwrap();
    set("g/s400", 7.0);
    terms(vec![strain(2.0e-3)]).unwrap();
    let first = started.iter().find(|(name, _)| name == "g/s400").unwrap().1;
    let again = values(&project, "g/s400")[0].1;
    assert!((again / first - 4.0).abs() < 1e-12, "{again} {first}");
    assert!(values(&project, "muR").is_empty());

    let refused = project.snapshot();
    let missing = TermSpec::HklShifts {
        phase: 1,
        shifts: Vec::new(),
    };
    assert!(terms(vec![missing]).is_err());
    assert_eq!(project.snapshot().revision, refused.revision);
    terms(Vec::new()).unwrap();
    assert_eq!(project.snapshot().params, before);
}

#[test]
fn a_term_that_goes_takes_the_values_of_single_patterns_along() {
    let member = |name: &str| Member {
        name: name.into(),
        weight: 1.0,
        setup: setup(10),
    };
    let patterns = vec![member("one"), member("two")];
    let project = Project::new(Experiment {
        patterns,
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let before = project.snapshot().params.clone();
    let terms = |pattern: &str, terms: Vec<TermSpec>| {
        let pattern = pattern.into();
        project
            .execute(Command::SetTerms { pattern, terms })
            .unwrap();
    };
    let strain = TermSpec::Strain {
        phase: 0,
        strain: 1.0e-3,
        mixing: 0.5,
    };
    for pattern in ["one", "two"] {
        terms(pattern, vec![strain.clone()]);
    }
    let own = "two/g/s400".to_owned();
    let own = Command::Set {
        name: own,
        value: 9.0,
    };
    project.execute(own).unwrap();
    // The other pattern still has it.
    terms("one", Vec::new());
    let left = values(&project, "s400");
    assert!(left.iter().any(|(_, value)| *value == 9.0), "{left:?}");
    terms("two", Vec::new());
    assert_eq!(project.snapshot().params, before);
}

#[test]
fn files_give_a_resolution_and_a_background() {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("instrument-files");
    std::fs::create_dir_all(&directory).unwrap();
    let (law, empty) = (directory.join("made.irf"), directory.join("empty.xye"));
    std::fs::write(
        &law,
        "Made up\n0.02 0 0.01 0.01 0.02 0\n0.02 0 0.01 0.01 0.02 0\n",
    )
    .unwrap();
    let background: String = (0..50).map(|i| format!("{} 5.0 1.0\n", 10 + i)).collect();
    std::fs::write(&empty, background).unwrap();
    let project = project(50);
    let pattern = || "pattern".to_owned();
    let resolution = |path: &Path| Command::LoadResolution {
        pattern: pattern(),
        path: path.into(),
        res: 1,
        bank: 0,
        wavelengths: None,
    };
    let calculated = || match project.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let highest = || calculated().into_iter().fold(0.0, f64::max);
    let sharp = highest();
    // The second one takes the place of the first.
    project.execute(resolution(&law)).unwrap();
    let broad = highest();
    assert!(broad < 0.9 * sharp, "{broad} {sharp}");
    project.execute(resolution(&law)).unwrap();
    assert_eq!(highest(), broad);
    assert!(
        project
            .execute(resolution(&directory.join("none")))
            .is_err()
    );

    // A file of something else is named, where a list of intensities is asked for as well.
    let intensities = Command::LoadIntensities {
        pattern: pattern(),
        phase: "g".into(),
        path: empty.clone(),
        amount: Amount::Area,
    };
    for command in [resolution(&empty), intensities] {
        let told = project.execute(command).unwrap_err().to_string();
        assert!(told.starts_with(&*empty.to_string_lossy()), "{told}");
    }

    let load = || Command::LoadBackground {
        pattern: pattern(),
        path: empty.clone(),
    };
    let below = calculated();
    let name = "pattern/background/0".into();
    let constant = project.snapshot().params["pattern/background/0"].clone();
    project.execute(load()).unwrap();
    let above = calculated();
    let added = above.iter().zip(&below).map(|(a, b)| a - b);
    assert!(added.into_iter().all(|d| (d - 5.0).abs() < 1e-9));
    project.execute(Command::Set { name, value: 3.0 }).unwrap();
    project.execute(load()).unwrap();
    assert_eq!(values(&project, "background/file_").len(), 4);
    assert_eq!(values(&project, "background/0")[0].1, 3.0);

    let points = BackgroundSpec::Points {
        points: vec![[15.0, 1.0], [55.0, 2.0]],
        interpolation: Interpolation::Linear,
    };
    let set = Command::SetBackground {
        pattern: pattern(),
        terms: 1,
        parts: vec![points],
        filter: Some(300),
        least: None,
    };
    project.execute(set).unwrap();
    let names = values(&project, "pattern/background/");
    let names: Vec<_> = names
        .iter()
        .map(|(name, value)| (&name[19..], *value))
        .collect();
    assert_eq!(names, [("0", 3.0), ("point1", 1.0), ("point2", 2.0)]);
    let state = &project.snapshot().params["pattern/background/0"].state;
    assert_eq!(*state, constant.state);
}

#[test]
fn waves_of_a_phase_go_to_every_pattern_that_has_it() {
    let modulated = |size: f64| Modulated {
        operations: ["-x1,1/2+x2,1/2-x3,-x4,1", "1/2+x1,1/2-x2,-x3,-x4,1"]
            .map(Into::into)
            .to_vec(),
        wave: [0.0, 0.0, 0.31],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: vec![ModulatedAtom {
            site: "Pb1".into(),
            occupancy: Vec::new(),
            position: vec![Harmonic {
                cosine: [0.0; 3],
                sine: [size, 0.0, 0.0],
            }],
            displacement: Vec::new(),
            crenel: None,
            moment: None,
        }],
    };
    let set = |modulated| Command::SetModulated {
        phase: "g".into(),
        modulated,
    };
    let patterns = [
        ("n", Radiation::Neutron),
        ("x", Radiation::XRay { polarization: 0.5 }),
    ];
    let patterns = patterns.map(|(name, radiation)| {
        let mut setup = setup(50);
        setup.radiation = radiation;
        Member {
            name: name.into(),
            weight: 1.0,
            setup,
        }
    });
    let project = Project::new(Experiment {
        patterns: patterns.into(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let calculated = || match project.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns,
        other => panic!("{other:?}"),
    };
    let before = calculated();
    project.execute(set(Some(modulated(0.05)))).unwrap();
    let with = calculated();
    assert!((0..2).all(|i| before[i].calculated != with[i].calculated));

    let name = "g/Pb1/x_s1";
    let command = Command::Set {
        name: name.into(),
        value: 0.04,
    };
    project.execute(command).unwrap();
    let free = State::Free {
        min: None,
        max: None,
    };
    let command = Command::SetState {
        name: name.into(),
        state: free.clone(),
    };
    project.execute(command).unwrap();
    // The same again changes nothing; another one starts with its own numbers.
    for (size, value) in [(0.05, 0.04), (0.03, 0.03)] {
        project.execute(set(Some(modulated(size)))).unwrap();
        let param = project.snapshot().params[name].clone();
        assert_eq!((param.value, param.state), (value, free.clone()));
    }

    let kept = project.snapshot();
    let mut unknown = modulated(0.03);
    unknown.atoms[0].site = "Pb2".into();
    let nowhere = Command::SetModulated {
        phase: "q".into(),
        modulated: None,
    };
    for (command, why) in [
        (set(Some(unknown)), "Pb2"),
        (nowhere, "no phase is named q"),
    ] {
        let refused = project.execute(command).unwrap_err().to_string();
        assert!(refused.contains(why), "{refused}");
        assert!(Arc::ptr_eq(&kept, &project.snapshot()));
    }
    project.execute(set(None)).unwrap();
    let now = calculated();
    assert!((0..2).all(|i| before[i].calculated == now[i].calculated));
    assert!(!project.snapshot().params.contains_key(name));
}

/// Its lower limit takes a displacement below zero, and the saved project goes on from there.
#[test]
fn a_displacement_below_zero_is_refined_saved_and_reopened() {
    let project = project(50);
    let name = "g/Pb1/uiso";
    let value = project.snapshot().params[name].value;
    let set = |value| Command::Set {
        name: name.into(),
        value,
    };
    let limits = State::Free {
        min: Some(-0.05),
        max: None,
    };
    project.execute(sqrt()).unwrap();
    project.execute(set(-0.001)).unwrap();
    project
        .execute(Command::SetState {
            name: name.into(),
            state: limits.clone(),
        })
        .unwrap();
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("below-zero.json");
    (project.execute(Command::Save { path: path.clone() })).unwrap();
    let opened = Project::open(&path).unwrap();
    assert_eq!(opened.snapshot().params[name].state, limits);
    assert!(matches!(
        refine(&opened, Method::Rietveld),
        End::Refined { .. }
    ));
    let found = opened.snapshot().params[name].value;
    assert!((found - value).abs() < 1.0e-6, "{found}");
}

#[test]
fn a_phase_starts_from_a_shelx_file() {
    let project = project(50);
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("made-up.res");
    let text = "TITL made up\nCELL 0.71 4 5 6 90 90 90\nLATT 1\nSFAC PB O\nFVAR 1 0.02\n\
                PB1 1 10 10 10 10.5 21\nO1 2 0.1 0.2 0.3 11 0.01\nHKLF 4\n";
    std::fs::write(&path, text).unwrap();
    let name = "k".into();
    project.execute(Command::AddPhase { name, path }).unwrap();
    let scale = project.snapshot().params["k/scale"].state.clone();
    assert!(
        matches!(scale, State::Free { .. }),
        "as in a new project: {scale:?}"
    );
    let sites = project.snapshot().experiment.patterns[0].setup.phases[1].sites();
    assert_eq!(sites.len(), 2);
    assert_eq!((sites[0].element.as_str(), sites[0].occupancy), ("Pb", 1.0));
    assert_eq!(sites[0].u_iso, Some(0.02));
}

#[test]
fn a_phase_brings_the_ties_and_restraints_of_its_shelx_file() {
    let project = project(50);
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("made-up-ties.res");
    let text = "TITL made up\nCELL 0.71 4 5 6 90 90 90\nLATT -1\nSFAC O H\nFLAT O1 H1\nDFIX 0.9 O1 H1\n\
                O1 1 0.1 0.2 0.3 11 0.01\nAFIX 3\nH1 2 0.3 0.2 0.3 11 -1.2\nHKLF 4\n";
    std::fs::write(&path, text).unwrap();
    let name = "k".into();
    project.execute(Command::AddPhase { name, path }).unwrap();
    let added = project.snapshot();
    let State::Tied(formula) = &added.params["k/H1/x"].state else {
        panic!("{:?}", added.params["k/H1/x"]);
    };
    assert_eq!(formula.to_string(), "0.2 + {k/O1/x}");
    assert_eq!(added.experiment.restraints.len(), 1);
    assert!(
        added
            .notes()
            .iter()
            .any(|note| note.contains("FLAT (line 5)"))
    );

    let name = "k/O1/x".into();
    project.execute(Command::Set { name, value: 0.2 }).unwrap();
    assert!(project.snapshot().notes().is_empty());
}

#[test]
fn a_phase_brings_the_rigid_groups_of_its_shelx_file() {
    let project = project(50);
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("made-up-group.res");
    let text = "TITL made up\nCELL 0.71 4 5 6 90 90 90\nLATT -1\nSFAC O H\nAFIX 9\n\
                O1 1 0.1 0.2 0.3 11 0.01\nH1 2 0.3 0.25 0.3 11 0.01\n\
                H2 2 0.1 0.3 0.42 11 0.01\nAFIX 0\nHKLF 4\n";
    std::fs::write(&path, text).unwrap();
    let name = "k".into();
    project.execute(Command::AddPhase { name, path }).unwrap();
    let added = project.snapshot();
    assert_eq!(added.experiment.bodies.len(), 1);
    let far = &added.params["k/O1_group/H2/distance"].state;
    assert!(matches!(far, State::Tied(_)), "{far:?}");

    let name = "k/O1_group/x".into();
    project.execute(Command::Set { name, value: 0.2 }).unwrap();
    let moved = project.snapshot();
    assert!((moved.params["k/H1/x"].value - 0.4).abs() < 1.0e-6);
}

#[test]
fn no_atom_of_a_cif_goes_without_a_word() {
    let project = project(50);
    let cif = |rest: &str| {
        let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("lost-atom.cif");
        let source =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
        let source = std::fs::read_to_string(source).unwrap();
        let text = format!("{}\n{rest}\n", source.trim_end());
        std::fs::write(&path, text).unwrap();
        let name = "k".into();
        project.execute(Command::AddPhase { name, path })
    };
    let refused = cif("Z1 O 0.1 0.6 0.1 -0.5 0.01").unwrap_err().to_string();
    assert!(
        refused.contains("Z1") && refused.contains("-0.5"),
        "{refused}"
    );
    cif("Z1 O 0.1 0.6 0.1 1 -0.003").unwrap();
    let added = project.snapshot();
    assert_eq!(added.params["k/Z1/uiso"].value, -0.003);
    let told = |notes: &[String]| {
        notes
            .iter()
            .any(|note| note.contains("Z1 has a displacement"))
    };
    assert!(told(added.notes()));
    project.execute(sqrt()).unwrap();
    let End::Refined { outcome, .. } = refine(&project, Method::Rietveld) else {
        panic!("no result");
    };
    assert!(told(&outcome.warnings), "{:?}", outcome.warnings);
}
