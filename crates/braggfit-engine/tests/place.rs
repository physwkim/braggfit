//! A zero or a displacement moves a line along the axis; its width and shape stay those of its
//! Bragg angle.

use std::path::Path;
use std::sync::Arc;

use braggfit_engine::{
    Asymmetry, Control, EnergyDispersive, Line, Numerical, Params, PeakShape, Phase, PulseShape,
    Radiation, Sampling, Setup, Split, State, Status, Symmetric, TermSpec, TimeOfFlight, Triple,
    Weighting, calculate, initial_parameters, rietveld,
};
use braggfit_io::Pattern;

fn setup(cif: &str, x: impl Iterator<Item = f64>) -> Setup {
    let x: Vec<f64> = x.collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join(cif);
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; x.len()],
            two_theta: x,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.2)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 200,
        terms: Vec::new(),
    }
}

fn general(x: impl Iterator<Item = f64>) -> Setup {
    setup("tests/data/general.cif", x)
}

fn angles() -> impl Iterator<Item = f64> {
    (0..3000).map(|i| 12.0 + 0.04 * f64::from(i))
}

fn with(setup: &Setup, values: &[(&str, f64)]) -> Params {
    let mut params = initial_parameters(setup).unwrap();
    for (name, value) in values {
        params.get_mut(*name).unwrap().value = *value;
    }
    params
}

/// The largest difference between the pattern with the zero and the one without it on an axis
/// that is moved as far, over the highest point.
fn off(mut setup: Setup, zero: f64, values: &[(&str, f64)]) -> f64 {
    let params = with(&setup, values);
    let expected = calculate(&setup, &params).unwrap().calculated;
    for x in &mut Arc::make_mut(&mut setup.data).two_theta {
        *x += zero;
    }
    let params = with(&setup, &[values, &[("pattern/zero", zero)]].concat());
    let found = calculate(&setup, &params).unwrap().calculated;
    let highest = expected.iter().copied().fold(0.0, f64::max);
    let differences = expected.iter().zip(found).map(|(a, b)| (a - b).abs());
    differences.fold(0.0, f64::max) / highest
}

const WIDTHS: [(&str, f64); 5] = [
    ("pattern/U", 0.04),
    ("pattern/V", -0.03),
    ("pattern/W", 0.02),
    ("pattern/X", 0.05),
    ("pattern/Y", 0.05),
];

#[test]
fn a_zero_moves_a_pattern_and_changes_nothing_else() {
    let skewed = Some(Asymmetry {
        p: [0.05, 0.01, -0.04, 0.02],
        below: 90.0,
    });
    let table = (-100..=100).map(|i| {
        let u = 0.1 * f64::from(i);
        vec![u, (-u * u).exp(), 1.0 / (u * u + 1.0).powi(2)]
    });
    let numerical = Numerical::new(vec![20.0, 120.0], table.collect()).unwrap();
    let shapes = [
        ("divergence", Some([0.02, 0.03]), None),
        (
            "divergence with asymmetry",
            Some([0.02, 0.03]),
            Some(PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, skewed)),
        ),
        (
            "pseudo-Voigt",
            None,
            Some(PeakShape::Symmetric(
                Symmetric::PseudoVoigt { eta: [0.3, 0.004] },
                skewed,
            )),
        ),
        (
            "Pearson VII",
            None,
            Some(PeakShape::Symmetric(
                Symmetric::PearsonVii {
                    m: [1.2, 9.0, 300.0],
                },
                None,
            )),
        ),
        (
            "split",
            None,
            Some(PeakShape::Split(Split {
                eta: [0.2, 0.003],
                eta_right: [0.6, -0.002],
                wider: [0.002, -0.001, 0.003],
            })),
        ),
        (
            "triple",
            None,
            Some(PeakShape::Triple(
                Triple {
                    eta: [0.3, 0.004],
                    satellites: [0.2, 0.35],
                    offset: 0.003,
                },
                skewed,
            )),
        ),
        (
            "numerical",
            None,
            Some(PeakShape::Numerical(Arc::new(numerical), skewed)),
        ),
    ];
    let mut failed = Vec::new();
    for (name, axial, shape) in shapes {
        let mut setup = general(angles());
        (setup.axial, setup.shape) = (axial, shape);
        let off = off(setup, 0.25, &WIDTHS);
        println!("{name:<26} {off:.1e}");
        if off > 1.0e-9 {
            failed.push(name);
        }
    }
    let mut bank = general((0..3000).map(|i| 3000.0 + 5.0 * f64::from(i)));
    bank.radiation = Radiation::Neutron;
    let flight = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
    bank.terms = vec![TermSpec::TimeOfFlight(flight).build(&bank.phases).unwrap()];
    let mut detector = general((0..1500).map(|i| 11.0 + 0.02 * f64::from(i)));
    let spec = TermSpec::EnergyDispersive(EnergyDispersive::new(14.0));
    detector.terms = vec![spec.build(&detector.phases).unwrap()];
    for (name, setup, zero) in [("time of flight", bank, 20.0), ("energy", detector, 0.1)] {
        let off = off(setup, zero, &[]);
        println!("{name:<26} {off:.1e}");
        if off > 1.0e-9 {
            failed.push(name);
        }
    }
    assert!(failed.is_empty(), "{failed:?}");
}

/// Around a single line without Lorentzian tails of others, where a displacement moves the whole pattern like a zero.
#[test]
fn a_displacement_moves_a_line_as_a_zero_does() {
    let window = (0..500).map(|i| 21.0 + 0.01 * f64::from(i));
    let mut setup = setup("../../examples/LaB6.cif", window);
    let radius = 217.5;
    setup.radius_mm = Some(radius);
    let [zero, a] = [0.25_f64, 4.1569];
    // The line 110 at 1.2 Å.
    let theta = (1.2 / (2.0 * a / 2.0_f64.sqrt())).asin();
    let displacement = -zero.to_radians() * radius / (2.0 * theta.cos());
    let widths = [
        ("g/a", a),
        ("pattern/U", 0.4),
        ("pattern/W", 0.02),
        ("pattern/X", 0.0),
    ];
    let [by_zero, by_displacement] = [
        ("pattern/zero", zero),
        ("pattern/displacement", displacement),
    ]
    .map(|shift| {
        let params = with(&setup, &[&widths[..], &[shift]].concat());
        calculate(&setup, &params).unwrap().calculated
    });
    let highest = by_zero.iter().copied().fold(0.0, f64::max);
    let differences = by_zero
        .iter()
        .zip(by_displacement)
        .map(|(a, b)| (a - b).abs());
    let off = differences.fold(0.0, f64::max) / highest;
    assert!(off < 1.0e-9, "{off:e}");
}

/// The data are the pattern without a zero on an axis that is moved, so that the widths of the
/// lines are known apart from the way the program treats a zero.
#[test]
fn the_widths_do_not_take_up_a_zero() {
    let zero = 0.25;
    let truth = [
        ("g/scale", 1.0e-3),
        ("g/a", 4.1569),
        ("pattern/U", 0.04),
        ("pattern/V", -0.03),
        ("pattern/W", 0.02),
        ("pattern/Y", 0.03),
        ("pattern/background/0", 20.0),
    ];
    let mut setup = setup("../../examples/LaB6.cif", angles());
    let made = calculate(&setup, &with(&setup, &truth)).unwrap();
    let data = Arc::make_mut(&mut setup.data);
    data.sigma = Some(made.calculated.iter().map(|y| y.sqrt()).collect());
    data.intensity = made.calculated;
    data.two_theta.iter_mut().for_each(|x| *x += zero);
    let truth = [&truth[..], &[("pattern/zero", zero)]].concat();
    let mut params = with(&setup, &truth);
    for (name, value) in &truth {
        let param = params.get_mut(*name).unwrap();
        param.value = match *name {
            "pattern/zero" => value - 0.01,
            "g/a" => value + 1.0e-4,
            _ => 1.02 * value,
        };
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let mut failed = Vec::new();
    for (name, truth) in truth {
        let found = outcome.values.iter().find(|v| v.name == name).unwrap();
        let off = (found.value - truth) / found.esd.unwrap();
        println!("{name:<22} {off:>9.4} esd");
        if off.abs() > 0.002 {
            failed.push(name);
        }
    }
    assert!(failed.is_empty(), "{failed:?}");
}
