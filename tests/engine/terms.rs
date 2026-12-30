//! A new effect refines through the public [`Term`] alone.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

#[path = "made/mod.rs"]
mod made;
use made::Made;

fn setup(terms: Vec<Arc<dyn Term>>) -> Setup {
    let two_theta: Vec<f64> = (0..1000).map(|i| 15.0 + 0.03 * f64::from(i)).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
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
        background_least: None,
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
    let mut phases = setup(Vec::new()).phases;
    phases[0].modulated = Some(Modulated {
        operations: Vec::new(),
        wave: [0.0, 0.0, 0.29],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: Vec::new(),
    });
    phases[0].magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: Vec::new(),
        moments: Moments::Atoms(Vec::new()),
    });
    for spec in [
        TermSpec::Capillary { mu_r: 0.3 },
        TermSpec::Plate {
            mu_per_cm: 12.0,
            thickness_mm: Some(0.5),
            radius_mm: Some(200.0),
            lines: Vec::new(),
        },
        TermSpec::Plate {
            mu_per_cm: 12.0,
            thickness_mm: Some(0.5),
            radius_mm: None,
            lines: vec![PlateLine {
                line: 1,
                mu_per_cm: 30.0,
            }],
        },
        TermSpec::LineAbsorption { line: 1, mu_r: 0.4 },
        TermSpec::LineThickness { line: 1, mu_t: 0.4 },
        TermSpec::FixedIncidence { incidence: 5.0 },
        TermSpec::Transmission {
            mu_t: 0.3,
            incidence: Some(80.0),
        },
        TermSpec::Transmission {
            mu_t: 0.3,
            incidence: None,
        },
        TermSpec::Film {
            layers: vec![FilmLayer {
                phase: 0,
                mu_t: 0.2,
            }],
        },
        TermSpec::VariableSlit,
        TermSpec::Overflow { two_theta: 20.0 },
        TermSpec::Lorentz {
            factor: LorentzLaw::InPlane,
        },
        TermSpec::Lorentz {
            factor: LorentzLaw::Corrected,
        },
        TermSpec::IntensityCurve {
            curve: AngleCurve::Points(vec![[10.0, 1.1], [20.0, 0.9]]),
        },
        TermSpec::IntensityCurve {
            curve: AngleCurve::Polynomial(vec![1.0, 0.01]),
        },
        TermSpec::IntensityCurve {
            curve: AngleCurve::Maxwellian(vec![1.0, 1.0, 9.0]),
        },
        TermSpec::PhaseShift {
            phase: 0,
            cos_2theta: false,
        },
        TermSpec::PhaseShift {
            phase: 0,
            cos_2theta: true,
        },
        TermSpec::Roughness { p: 0.1, q: 0.2 },
        TermSpec::PairDistribution(PairDistribution {
            qmax: Some(25.0),
            within: 3.0,
            molecules: vec![Molecule {
                phase: 0,
                atoms: vec!["S1".into(), "O1 1-x,y,z".into()],
            }],
            exponential: true,
            spheres: vec![Sphere {
                phase: 0,
                diameter: 50.0,
                degree: Some(4),
            }],
            sheets: Vec::new(),
        }),
        TermSpec::Pitschke { c: 0.8, tau: 0.02 },
        TermSpec::Wavelength,
        TermSpec::LineWavelength { line: 1 },
        TermSpec::PhaseZero { phase: 0 },
        TermSpec::ModeAmplitudes {
            phase: 0,
            names: vec!["Q1".into(), "GM5+".into()],
        },
        TermSpec::SmallestSpacing { phase: 0, d: 1.5 },
        TermSpec::LeastMeasured { share: 0.95 },
        TermSpec::HeldBackground { iterations: 3 },
        TermSpec::LineWidths { line: 1 },
        TermSpec::PhaseLineWidths { phase: 0, line: 1 },
        TermSpec::LineRatio { line: 1 },
        TermSpec::Offset { radius_mm: 500.0 },
        TermSpec::March {
            phase: 0,
            direction: [1, 0, 2],
            axis: TextureAxis::ScatteringVector,
            r: 0.8,
        },
        TermSpec::TextureMixture {
            phase: 0,
            axis: TextureAxis::Beam,
            density: PoleDensity::Exponential,
            parts: vec![PoleShare {
                poles: Poles {
                    direction: [1, 0, 2],
                    coefficient: -1.5,
                },
                share: 0.3,
            }],
            rest: None,
        },
        TermSpec::Oriented {
            phase: 0,
            direction: [1, 0, 2],
        },
        TermSpec::HklFactors {
            phase: 0,
            factors: vec![HklFactor {
                hkl: [1.0, 1.0, 0.31],
                value: 0.8,
            }],
            only_listed: true,
        },
        TermSpec::Turbostratic {
            phase: 0,
            stacking: CellAxis::B,
            layers: 12,
            broadening: 1.5,
        },
        TermSpec::Harmonics {
            phase: 0,
            order: 4,
            axis: TextureAxis::Spindle,
        },
        TermSpec::Strain {
            phase: 0,
            strain: 1.0e-3,
            mixing: 0.25,
        },
        TermSpec::CorrelatedStrain {
            phase: 0,
            components: vec![StrainComponent {
                form: [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                start: 1.0e-3,
            }],
            mixing: 0.25,
        },
        TermSpec::HarmonicStrain {
            phase: 0,
            strain: 1.0e-3,
            order: 4,
            mixing: 0.25,
        },
        TermSpec::DirectedStrain {
            phase: 0,
            parts: vec![
                DirectedPart {
                    law: StrainLaw::Stretch([1, 1, 0]),
                    start: 1.0e-3,
                },
                DirectedPart {
                    law: StrainLaw::L4,
                    start: 0.0,
                },
            ],
            mixing: 0.25,
        },
        TermSpec::Size {
            phase: 0,
            diameter: 500.0,
            mixing: 0.75,
            shape: SizeShape::Harmonics(2),
            extra: vec![
                ExtraSize::Platelet([0, 0, 1]),
                ExtraSize::Needle([1, 0, 0]),
                ExtraSize::Rule(HklRule::new([1, 1, 0], 2, 1).unwrap()),
            ],
        },
        TermSpec::HklShifts {
            phase: 0,
            shifts: vec![
                HklShift::Cosine([0, 0, 1]),
                HklShift::Sine([0, 1, 0]),
                HklShift::Rule(HklRule::new([0, 0, 1], 0, 2).unwrap()),
                HklShift::Form(2),
            ],
        },
        TermSpec::Single {
            phase: 0,
            reflections: vec![[1, 1, 1], [0, 2, 0]],
            of_axis: false,
            pulse: false,
            sides: 0,
        },
        TermSpec::Single {
            phase: 0,
            reflections: vec![[1, 1, 1], [0, 2, 0]],
            of_axis: true,
            pulse: true,
            sides: 0,
        },
        TermSpec::Single {
            phase: 0,
            reflections: vec![[1, 1, 1]],
            of_axis: false,
            pulse: false,
            sides: 2,
        },
        TermSpec::MagneticLines { phase: 0 },
        TermSpec::SmallestMagneticSpacing { phase: 0, d: 1.5 },
        TermSpec::SmallestSatelliteSpacing { phase: 0, d: 1.5 },
        TermSpec::SatelliteSize { phase: 0 },
        TermSpec::OverallDisplacement { phase: 0, b: -0.3 },
        TermSpec::Extinction {
            phase: 0,
            model: ExtinctionModel::Sabine,
            start: 0.5,
        },
        TermSpec::BeckerCoppens {
            phase: 0,
            solution: BeckerCoppensForm::Published,
            distribution: MosaicSpread::Fresnel,
            part: ExtinctionPart::Both,
            radius: 12.5,
            mosaic: 3000.0,
            path: 1.5,
        },
        TermSpec::ResolutionFile {
            text: "One line\n0.02 -0.01 0.01 0.01 0.02 0\n0.02 -0.01 0.01 0.01 0.02 0\n".into(),
            res: 1,
            bank: 0,
            wavelengths: Some([1.0, 1.1]),
        },
    ] {
        let term = spec.build(&phases).unwrap();
        assert_eq!(term.spec().as_ref(), Some(&spec));
        let text = serde_json::to_string(&spec).unwrap();
        assert_eq!(serde_json::from_str::<TermSpec>(&text).unwrap(), spec);
    }
    let missing = TermSpec::March {
        phase: 1,
        direction: [0, 0, 1],
        axis: TextureAxis::Spindle,
        r: 1.0,
    };
    assert!(missing.build(&phases).is_err());
}

#[test]
fn a_background_gives_back_what_it_was_made_from() {
    for spec in [
        BackgroundSpec::Points {
            points: vec![[10.0, 3.0], [20.0, 5.0], [40.0, 2.0]],
            interpolation: Interpolation::Spline,
        },
        BackgroundSpec::Debye {
            wavelength: 1.0,
            distances: vec![1.6, 2.6],
        },
        BackgroundSpec::DebyeOverTime {
            dif_c: 7000.0,
            distances: vec![1.6],
        },
        BackgroundSpec::DebyeOverEnergy {
            two_theta: 10.0,
            distances: vec![1.6],
        },
        BackgroundSpec::Measured {
            two_theta: vec![10.0, 20.0],
            intensity: vec![1.0, 2.0],
        },
        BackgroundSpec::Peaks(vec![Hump {
            position: 20.0,
            area: 50.0,
            fwhm: Sides::Each([4.0, 6.0]),
            eta: Sides::Both(0.5),
        }]),
        BackgroundSpec::Inverse { at: 10.0, terms: 3 },
    ] {
        assert_eq!(spec.build().unwrap().spec(), Some(spec));
    }
}

#[test]
fn a_written_rule_needs_coefficients() {
    let read = |text| serde_json::from_str::<HklRule>(text);
    let rule = read(r#"{"coefficients": [1, -1, 0], "modulus": 3}"#).unwrap();
    assert_eq!(Some(rule), HklRule::new([1, -1, 0], 3, 0));
    assert!(read(r#"{"coefficients": [0, 0, 0], "modulus": 3}"#).is_err());
}

#[test]
fn a_reflection_is_refused_when_its_width_in_total_is_not_positive() {
    let mut setup = setup(Vec::new());
    let single = Single::new(0, &setup.phases[0], &[[1, 1, 1]]).unwrap();
    setup.terms.push(Arc::new(single));
    let with = |values: &[(&str, f64)]| {
        let mut params = initial_parameters(&setup).unwrap();
        for name in ["U", "V", "X", "Y"] {
            params.get_mut(&format!("pattern/{name}")).unwrap().value = 0.0;
        }
        params.get_mut("pattern/W").unwrap().value = 0.004;
        for &(name, value) in values {
            params.get_mut(name).unwrap().value = value;
        }
        calculate(&setup, &params).map_err(|error| error.to_string())
    };
    let variance = "g/variance_1_1_1";
    let lorentzian = "g/lorentzian_1_1_1";
    assert!(with(&[(variance, -0.0039)]).is_ok());
    assert!(with(&[(lorentzian, -0.0499), ("pattern/X", 0.05)]).is_ok());
    for (values, what) in [
        (&[(variance, -0.0041)][..], "Gaussian variance"),
        (&[(lorentzian, -1.0e-4)], "Lorentzian width"),
    ] {
        let error = with(values).unwrap_err();
        assert!(error.contains(what) && error.contains("g: "), "{error}");
        assert!(error.contains("of 1 -1 -1 and its equivalents"), "{error}");
    }
}

/// From each of these starts the fit tries a variance that is below 0 in total.
#[test]
fn a_step_to_a_width_that_is_not_positive_is_rejected() {
    let mut setup = setup(Vec::new());
    let single = Single::new(0, &setup.phases[0], &[[1, 1, 1]]).unwrap();
    setup.terms.push(Arc::new(single));
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("pattern/W").unwrap().value = 0.004;
    truth.get_mut("g/variance_1_1_1").unwrap().value = -0.0039;
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    for value in [-0.003, 0.004, 0.3] {
        let mut start = truth.clone();
        let param = start.get_mut("g/variance_1_1_1").unwrap();
        param.value = value;
        param.state = State::Free {
            min: None,
            max: None,
        };
        let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        let found = outcome.params["g/variance_1_1_1"].value;
        assert!((found + 0.0039).abs() < 1.0e-7, "{value}: {found}");
    }
}

/// The Lorentzian width of this reflection is held too large, so its variance ends at 0 in total,
/// where the other widths and the cell have to go on.
#[test]
fn a_width_that_would_be_negative_in_total_is_held_there() {
    for is_flight in [false, true] {
        let mut setup = setup(Vec::new());
        let mut widths = [("pattern/W", 0.001), ("pattern/X", 0.08)];
        let mut own = ("g/lorentzian_1_1_1", -0.07);
        if is_flight {
            let time: Vec<f64> = (0..2000).map(|i| 6000.0 * 1.0006f64.powi(i)).collect();
            setup.data = Arc::new(Pattern {
                intensity: vec![1.0; time.len()],
                two_theta: time,
                sigma: None,
            });
            setup.radiation = Radiation::Neutron;
            let bank = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
            setup.terms = vec![TermSpec::TimeOfFlight(bank).build(&setup.phases).unwrap()];
            widths = [("pattern/sigma1", 10.0), ("pattern/gamma1", 8.0)];
            own.1 = -25.0;
        }
        let single = Single::new(0, &setup.phases[0], &[[1, 1, 1]]).unwrap();
        setup.terms.push(Arc::new(match is_flight {
            true => single.of_axis(),
            false => single,
        }));
        let mut truth = initial_parameters(&setup).unwrap();
        for name in ["U", "V", "X", "Y"].map(|name| format!("pattern/{name}")) {
            if let Some(param) = truth.get_mut(&name) {
                param.value = 0.0;
            }
        }
        let scale = if is_flight { 0.1 } else { 1.0e-3 };
        for (name, value) in widths.into_iter().chain([own, ("g/scale", scale)]) {
            truth.get_mut(name).unwrap().value = value;
        }
        Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;

        let mut start = truth.clone();
        start.get_mut(own.0).unwrap().value = 0.0;
        let free = [
            ("g/variance_1_1_1", 0.0),
            (widths[0].0, 1.5 * widths[0].1),
            ("g/scale", 0.7 * scale),
            ("g/a", 1.0002 * truth["g/a"].value),
            ("pattern/background/0", 20.0),
        ];
        for (name, value) in free {
            let param = start.get_mut(name).unwrap();
            param.value = value;
            param.state = State::Free {
                min: None,
                max: None,
            };
        }
        let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        assert!(outcome.iterations <= 20, "{}", outcome.iterations);
        let mut values = outcome.values.iter();
        let own = values.find(|value| value.name == "g/variance_1_1_1");
        let own = own.unwrap();
        assert!(own.value < 0.0 && own.at_bound, "{own:?}");
        let cell = outcome.values.iter().find(|value| value.name == "g/a");
        assert!(!cell.unwrap().at_bound);
        assert!(
            own.held_by[0].contains("Gaussian variance of 1 -1 -1"),
            "{own:?}"
        );
    }
}

const PB: &str = "g/b_overall";

fn overall(others: Vec<TermSpec>) -> Setup {
    let mut setup = setup(Vec::new());
    let mut specs = vec![TermSpec::OverallDisplacement { phase: 0, b: 0.0 }];
    specs.extend(others);
    let built = specs.iter().map(|spec| spec.build(&setup.phases).unwrap());
    setup.terms = built.collect();
    setup
}

fn atoms(params: &Params) -> Vec<String> {
    let names = params.keys().filter(|name| name.ends_with("/uiso"));
    names.cloned().collect()
}

/// B = 8π²U.
#[test]
fn an_overall_displacement_is_that_of_every_atom_also_under_extinction() {
    let extinction = |model, start| TermSpec::Extinction {
        phase: 0,
        model,
        start,
    };
    for others in [
        vec![],
        vec![extinction(ExtinctionModel::Empirical, 5.0)],
        vec![extinction(ExtinctionModel::Sabine, 3.0)],
    ] {
        let extinguished = !others.is_empty();
        let setup = overall(others);
        let mut params = initial_parameters(&setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 1.0;
        let of = |params: &Params| calculate(&setup, params).unwrap().calculated;
        let without = of(&params);
        let mut whole = params.clone();
        whole.get_mut(PB).unwrap().value = 0.8;
        let mut each = params.clone();
        for name in atoms(&params) {
            each.get_mut(&name).unwrap().value += 0.8 / (8.0 * std::f64::consts::PI.powi(2));
        }
        let (whole, each) = (of(&whole), of(&each));
        let top = each.iter().copied().fold(0.0, f64::max);
        let far = |a: &[f64], b: &[f64]| {
            let pairs = a.iter().zip(b).map(|(a, b)| (a - b).abs());
            pairs.fold(0.0, f64::max) / top
        };
        assert!(far(&whole, &without) > 1.0e-3);
        assert!(far(&whole, &each) < 1.0e-6, "{:e}", far(&whole, &each));
        if extinguished {
            let mut free = params.clone();
            for (name, param) in &mut free {
                if name == "g/extinction" {
                    param.value = 0.0;
                }
            }
            assert!(far(&of(&free), &without) > 1.0e-2);
        }
    }
}

#[test]
fn an_overall_displacement_refines_and_cannot_be_told_from_that_of_all_atoms() {
    let mut setup = overall(Vec::new());
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 1.0;
    truth.get_mut(PB).unwrap().value = -0.25;
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    let atoms = atoms(&truth);
    let fit = |free: &[&str]| {
        let mut start = truth.clone();
        start.get_mut(PB).unwrap().value = 0.1;
        for name in free {
            start.get_mut(*name).unwrap().state = State::Free {
                min: None,
                max: None,
            };
        }
        rietveld(&setup, &start, &Control::default()).unwrap()
    };
    let alone = fit(&["g/scale", PB]);
    assert_eq!(alone.status, Status::Converged);
    assert!((alone.params[PB].value + 0.25).abs() < 1.0e-4);
    assert!(alone.unresolved.is_empty());

    let mut every = vec!["g/scale", PB];
    every.extend(atoms.iter().map(String::as_str));
    // One of them left out is enough to tell.
    let but_one = fit(&every[..every.len() - 1]);
    assert_eq!(but_one.status, Status::Converged);
    let all = fit(&every);
    assert_eq!(all.status, Status::Converged);
    let mut said = all.warnings.iter();
    let why = said.find(|own| own.contains("the data do not determine it"));
    let why = why.unwrap_or_else(|| panic!("{:?}", all.warnings));
    for name in &atoms {
        let mut pairs = all.unresolved.iter();
        let told = pairs.any(|(a, b)| a == name || b == name);
        assert!(told, "{name}: {:?}, {why}", all.unresolved);
        assert!(why.contains(name.as_str()), "{why}");
    }
    assert!(why.contains(PB) && !why.contains("scale"), "{why}");
    assert!(why.ends_with("; fix one of them or tie them"), "{why}");
}

/// Its law is that of a plate in symmetric reflection.
#[test]
fn a_plate_under_a_fixed_beam_or_in_transmission_has_no_displacement() {
    let has = |specimen: Option<TermSpec>| {
        let mut setup = setup(Vec::new());
        setup.radius_mm = Some(200.0);
        let own = specimen.map(|own| own.build(&setup.phases).unwrap());
        setup.terms = own.into_iter().collect();
        let params = braggfit::engine::initial_parameters(&setup).unwrap();
        params.contains_key("pattern/displacement")
    };
    let through = |incidence| {
        Some(TermSpec::Transmission {
            mu_t: 0.5,
            incidence,
        })
    };
    assert!(has(None) && has(Some(TermSpec::VariableSlit)));
    assert!(!has(Some(TermSpec::FixedIncidence { incidence: 5.0 })));
    assert!(!has(through(Some(30.0))) && !has(through(None)));
}
