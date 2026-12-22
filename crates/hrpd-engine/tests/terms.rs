//! A new effect refines through the public [`Term`] alone.

use std::path::Path;
use std::sync::Arc;

use hrpd_engine::*;
use hrpd_io::Pattern;

mod made;
use made::Made;

fn setup(terms: Vec<Arc<dyn Term>>) -> Setup {
    let two_theta: Vec<f64> = (0..1000).map(|i| 15.0 + 0.03 * f64::from(i)).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![10.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.1)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        max_iterations: 100,
        terms,
    }
}

#[test]
fn a_new_term_refines() {
    let mut setup = setup(vec![Arc::new(Made)]);
    let mut truth = initial_parameters(&setup).unwrap();
    let mut set = |name: &str, value| truth.get_mut(name).unwrap().value = value;
    set("g/scale", 1.0);
    set("g/made/k", 0.3);
    set("g/made/shift", 0.02);
    set("g/made/s", 0.01);
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;

    let mut start = truth.clone();
    let moved = [
        ("g/made/k", 0.1),
        ("g/made/shift", -0.01),
        ("g/made/s", 0.005),
        ("g/a", 0.001),
        ("g/scale", 0.05),
        ("pattern/zero", 0.005),
    ];
    for (name, by) in moved {
        let param = start.get_mut(name).unwrap();
        param.value += by;
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, by) in moved {
        let off = outcome.params[name].value - truth[name].value;
        println!("{name} {off:.1e}");
        assert!(off.abs() < 1e-4 * by.abs(), "{name} {off:e}");
    }
}

#[test]
fn a_name_belongs_to_one_term() {
    let error = initial_parameters(&setup(vec![Arc::new(Made), Arc::new(Made)])).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("two parameters are named g/made/")
    );
}

#[test]
fn a_term_gives_back_what_it_was_made_from() {
    let phases = setup(Vec::new()).phases;
    for spec in [
        TermSpec::Capillary { mu_r: 0.3 },
        TermSpec::Plate {
            mu_per_cm: 12.0,
            thickness_mm: Some(0.5),
            radius_mm: Some(200.0),
        },
        TermSpec::Plate {
            mu_per_cm: 12.0,
            thickness_mm: Some(0.5),
            radius_mm: None,
        },
        TermSpec::Roughness { p: 0.1, q: 0.2 },
        TermSpec::March {
            phase: 0,
            direction: [1, 0, 2],
            axis: TextureAxis::ScatteringVector,
            r: 0.8,
        },
    ] {
        let term = spec.build(&phases).unwrap();
        assert_eq!(term.spec(), Some(spec));
    }
    let missing = TermSpec::March {
        phase: 1,
        direction: [0, 0, 1],
        axis: TextureAxis::Spindle,
        r: 1.0,
    };
    assert!(missing.build(&phases).is_err());
}
