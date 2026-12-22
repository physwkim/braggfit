//! Size, strain, shifts and texture refine together through the public [`Term`]s.

use std::path::Path;
use std::sync::Arc;

use hrpd_engine::*;
use hrpd_io::Pattern;

#[test]
fn microstructure_and_texture_refine() {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
    let phase = Phase::from_cif("g", &cif).unwrap();
    let rule = HklRule::new([0, 0, 1], 2, 1).unwrap();
    let terms: Vec<Arc<dyn Term>> = vec![
        Arc::new(Strain::new(0, &phase, 1.0e-3, 0.3).unwrap()),
        Arc::new(
            Size::new(
                0,
                &phase,
                800.0,
                0.5,
                SizeShape::Harmonics(0),
                &[ExtraSize::Rule(rule)],
            )
            .unwrap(),
        ),
        Arc::new(HklShifts::new(0, &phase, &[HklShift::Rule(rule)]).unwrap()),
        Arc::new(Harmonics::new(0, &phase, 2, TextureAxis::ScatteringVector).unwrap()),
    ];
    let two_theta: Vec<f64> = (0..2000).map(|i| 15.0 + 0.03 * f64::from(i)).collect();
    let mut setup = Setup {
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
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        max_iterations: 100,
        terms,
    };
    let mut truth = initial_parameters(&setup).unwrap();
    let isotropic = truth.clone();
    let strain = |name: &str| isotropic[name].value;
    let moved = [
        ("g/scale", 1.0, 0.05),
        ("g/a", truth["g/a"].value, 0.001),
        ("g/s400", 1.3 * strain("g/s400"), 0.2 * strain("g/s400")),
        ("g/s004", 0.8 * strain("g/s004"), -0.2 * strain("g/s004")),
        ("g/size_0_0", 1.5, 0.3),
        ("g/size_rule1", 1.0, -0.3),
        ("g/shift_rule1", 0.05, 0.02),
        ("g/texture_2_0", 0.2, -0.1),
    ];
    let mut start = truth.clone();
    for (name, value, by) in moved {
        truth.get_mut(name).unwrap().value = value;
        let param = start.get_mut(name).unwrap();
        param.value = value + by;
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;

    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    for (name, value, by) in moved {
        let off = outcome.params[name].value - value;
        println!("{name} {off:.1e}");
        assert!(off.abs() < 1e-3 * by.abs(), "{name} {off:e}");
    }
    assert!(outcome.warnings.is_empty(), "{:?}", outcome.warnings);
    let [
        Texture {
            phase,
            distribution,
        },
    ] = &outcome.patterns[0].textures[..]
    else {
        panic!("one phase has a texture");
    };
    assert_eq!(phase, "g");
    // Functions of mean square 1 add their squares.
    assert!((distribution.index - 1.04).abs() < 1e-4, "{distribution:?}");

    truth.get_mut("g/texture_2_0").unwrap().value = 1.5;
    let warnings = calculate(&setup, &truth).unwrap().warnings;
    assert_eq!(warnings.len(), 1, "{warnings:?}");
    assert!(warnings[0].starts_with("g: the orientation distribution"));
}
