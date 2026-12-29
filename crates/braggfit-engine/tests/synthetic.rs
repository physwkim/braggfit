use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use braggfit_engine::{
    Amount, Anomalous, Asymmetry, AxisWidths, BasisVector, BeamAbsorption, Body, Capillary,
    Control, CorrelatedStrain, Crenel, DirectedPart, DirectedStrain, DisplacementWave,
    EnergyAbsorption, EnergyDispersive, EngineError, Experiment, Extinction, ExtinctionModel,
    FixedIncidence, Folded, FormFactor, Formula, FourierMoment, HalfWidths, Harmonic,
    HarmonicStrain, Image, InstrumentWidths, Internal, Line, LineAbsorption, LineRatio,
    LineThickness, LineWavelength, LineWidths, Link, Listed, Listing, Magnetic, MagneticAtom,
    MagneticCurve, MagneticFormFactor, MagneticLines, MagneticSite, March, Modulated,
    ModulatedAtom, ModulatedMoment, Moments, Multipole, Numerical, Offset, OrbitalCoefficient,
    OrbitalRadial, Orbitals, Outcome, Params, PeakShape, Period, Phase, PhaseLineWidths, Pitschke,
    Plate, PlateLine, PoleDensity, PoleShare, Poles, PulseShape, Quantity, RadialTerm, Radiation,
    Restraint, Roughness, Sampling, SatelliteSize, Setup, Single, SpecimenShape, SpectrumCurve,
    Split, State, Status, StrainComponent, StrainLaw, Symmetric, Term, TermSpec, TextureAxis,
    TimeOfFlight, Tls, Transmission, Triple, VoigtWidths, Wavelength, Weighting,
    initial_parameters, lebail, rietveld,
};
use braggfit_io::Pattern;

const TRUTH: [(&str, f64); 19] = [
    ("g/scale", 1.0e-4),
    ("g/a", 6.0021),
    ("g/b", 6.9987),
    ("g/c", 8.0013),
    ("g/Pb1/x", 0.15),
    ("g/Pb1/y", 0.22),
    ("g/Pb1/z", 0.31),
    ("g/Pb1/uiso", 0.012),
    ("g/S1/x", 0.40),
    ("g/S1/y", 0.10),
    ("g/S1/z", 0.70),
    ("pattern/U", 0.004),
    ("pattern/V", -0.003),
    ("pattern/W", 0.003),
    ("pattern/X", 0.02),
    ("pattern/Y", 0.015),
    ("pattern/zero", 0.031),
    ("pattern/background/0", 80.0),
    ("pattern/background/1", -15.0),
];

/// Every line of LaB6 is strong: no extracted intensity comes near its limit at zero.
const LAB6_TRUTH: [(&str, f64); 10] = [
    ("g/scale", 1.0e-3),
    ("g/a", 4.1569),
    ("pattern/U", 0.004),
    ("pattern/V", -0.003),
    ("pattern/W", 0.003),
    ("pattern/X", 0.02),
    ("pattern/Y", 0.015),
    ("pattern/zero", 0.031),
    ("pattern/background/0", 80.0),
    ("pattern/background/1", -15.0),
];

fn start_offset(name: &str, truth: f64) -> f64 {
    match name {
        "g/scale" | "h/scale" => 2.0e-5,
        "h/a" => 0.001,
        "pattern/eta" | "h/eta" | "h/eta_right" => 0.1,
        "pattern/eta_slope" | "h/wider_W" => 0.001,
        "pattern/asymmetry_1" => 0.03,
        "pattern/satellite_above" | "pattern/satellite_below" => 0.03,
        "pattern/satellite_offset" => 1e-4,
        "pattern/m" => 0.3,
        "pattern/m_1" => 2.0,
        "h/W" => 0.001,
        "g/a" | "g/b" | "g/c" => 0.003,
        "pattern/wavelength" => -2.0e-4,
        "pattern/U" | "pattern/V" => 0.001,
        "pattern/W" => 0.001,
        "pattern/X" | "pattern/Y" => 0.008,
        "g/extinction" => 0.5 * truth,
        "pattern/muR" | "pattern/muR2" | "pattern/mu_t" => 0.3,
        "pattern/mu" => 5.0,
        "pattern/inner" => 0.1,
        "pattern/zero" => -0.02,
        "pattern/offset_across" | "pattern/offset_along" => 0.1,
        "pattern/background/0" => 10.0,
        "pattern/background/1" => 10.0,
        "g/m/theta" | "g/m/phi" | "g/m/chi" | "g/m/O1/angle" => 1.0,
        "g/kz" => 0.002,
        "g/m/mx" | "g/m/my" | "g/m/mz" | "h/m/mx" | "g/m/c1" | "g/m/c2" => 0.2,
        "g/Pb1/mx_c1" | "g/Pb1/my_s1" => 0.2,
        "g/m/S1/distance" | "g/m/O1/distance" => 0.02,
        "g/m/t11" | "g/m/t22" | "g/m/t33" => 0.003,
        "g/m/l33" => 4.0,
        "pattern/sigma1" if truth < 1.0 => 0.2 * truth,
        "pattern/sigma1" => 10.0,
        "pattern/alpha1" => 0.1 * truth,
        "pattern/beta0" if truth < 1.0 => 0.004,
        "pattern/beta0" | "pattern/beta0_t" | "pattern/kappa" => 0.1 * truth,
        "pattern/crossover" => 0.02,
        _ => 0.008,
    }
}

fn exact_tolerance(name: &str, truth: f64) -> f64 {
    match name {
        "g/scale" | "h/scale" | "g/extinction" => 1e-4 * truth,
        "h/a" | "pattern/wavelength" => 1e-6,
        "h/W" | "h/wider_W" | "pattern/eta_slope" => 1e-5,
        "pattern/eta" | "h/eta" | "h/eta_right" | "pattern/m" => 1e-4,
        "pattern/m_1" => 1e-3,
        "pattern/satellite_above" | "pattern/satellite_below" => 1e-4,
        "h/X" | "h/Y" => 1e-4,
        "g/satellite_size1" => 1e-3,
        "g/a" | "g/b" | "g/c" => 1e-6,
        "pattern/U" | "pattern/V" | "pattern/W" => 1e-5,
        "pattern/X" | "pattern/Y" => 1e-4,
        "pattern/zero" => 1e-5,
        "pattern/offset_across" | "pattern/offset_along" => 1e-4,
        "g/Pb1/uiso" => 1e-4,
        "pattern/mu" => 1e-4,
        "g/strain_variance3" => 1e-7 * truth,
        "g/m/theta" | "g/m/phi" | "g/m/chi" | "g/m/O1/angle" => 1e-3,
        "g/m/l33" => 1e-2,
        "g/kz" => 1e-6,
        "g/m/mx" | "g/m/my" | "g/m/mz" | "h/m/mx" | "g/m/c1" | "g/m/c2" => 1e-4,
        "pattern/sigma1" | "pattern/beta0_t" | "pattern/kappa" => 1e-5 * truth,
        _ if name.starts_with("pattern/background/") => 1e-2,
        _ => 1e-5,
    }
}

fn blank_setup(cif: &str) -> Setup {
    let two_theta: Vec<f64> = (0..4500).map(|i| 12.0 + 0.02 * f64::from(i)).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join(cif);
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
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
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 200,
        terms: Vec::new(),
    }
}

/// Deterministic, between 0 and 1 (xorshift64*).
fn uniforms(seed: u64) -> impl FnMut() -> f64 {
    let mut state = seed;
    move || {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        ((state.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
}

/// Standard normal deviates (Box–Muller).
fn normals(seed: u64) -> impl FnMut() -> f64 {
    let mut uniform = uniforms(seed);
    move || (-2.0 * uniform().ln()).sqrt() * (std::f64::consts::TAU * uniform()).cos()
}

fn structural_truth(experiment: &Experiment, params: &Params) -> Vec<f64> {
    let mut patterns = braggfit_engine::calculate_all(experiment, params).unwrap();
    patterns.remove(0).calculated
}

fn data(experiment: &mut Experiment) -> &mut Pattern {
    Arc::make_mut(&mut experiment.patterns[0].setup.data)
}

/// The structural pattern without the tails of the reflections that lie outside the data, which
/// a Le Bail extraction has no term for.
fn extracted_truth(experiment: &Experiment, params: &Params) -> Vec<f64> {
    let mut experiment = experiment.clone();
    data(&mut experiment).intensity = structural_truth(&experiment, params);
    let mut outcome = lebail(&experiment, params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    outcome.patterns.remove(0).calculated
}

/// Poisson deviates of the given means (Knuth).
fn counts(means: &[f64], seed: u64) -> Vec<f64> {
    let mut uniform = uniforms(seed);
    let draw = |mean: &f64| {
        // In parts, for e^-mean not to vanish.
        let parts = (mean / 500.0).ceil();
        let mut total = 0.0;
        for _ in 0..parts as usize {
            let mut product = uniform();
            while product > (-mean / parts).exp() {
                product *= uniform();
                total += 1.0;
            }
        }
        total
    };
    means.iter().map(draw).collect()
}

/// The true pattern and restraints, with the normal noise of `seed` added at their known σ, and
/// a start off the truth with every parameter that `case.free` accepts refined.
fn with_start(case: &Case, truth: &[f64], seed: Option<u64>) -> (Experiment, Params) {
    let (mut experiment, mut params) = at_the_truth(case);
    let mut y = truth.to_vec();
    let counted = experiment.patterns[0].setup.weighting == Some(Weighting::Likelihood);
    if let (Some(seed), true) = (seed, counted) {
        y = counts(&y, seed);
    } else if let Some(seed) = seed {
        let sigma: Vec<f64> = y.iter().map(|value| value.sqrt()).collect();
        let mut normal = normals(seed);
        for (value, sigma) in y.iter_mut().zip(&sigma) {
            *value += sigma * normal();
        }
        for restraint in &mut experiment.restraints {
            restraint.target += restraint.sigma * normal();
        }
        data(&mut experiment).sigma = Some(sigma);
    }
    data(&mut experiment).intensity = y;
    for (name, value) in case.refined() {
        let param = params.get_mut(name).unwrap();
        if matches!(param.state, State::Tied(_)) {
            continue;
        }
        param.value = value + start_offset(name, value);
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    (experiment, params)
}

fn at_the_truth(case: &Case) -> (Experiment, Params) {
    let mut setup = blank_setup(case.cif);
    (case.prepare)(&mut setup);
    let mut experiment = Experiment::from(setup);
    experiment.bodies = (case.bodies)();
    let mut params = braggfit_engine::initial_parameters(&experiment).unwrap();
    for &(name, value) in case.truth {
        params.get_mut(name).unwrap().value = value;
    }
    for (name, formula) in case.ties {
        params.get_mut(*name).unwrap().state = State::Tied(Formula::parse(formula).unwrap());
    }
    let phases = &experiment.patterns[0].setup.phases;
    let restraints = (case.restraints)().into_iter().map(|(quantity, sigma)| {
        let target = quantity.measure(phases, &params).unwrap().value;
        Restraint {
            quantity,
            target,
            sigma,
        }
    });
    experiment.restraints = restraints.collect();
    (experiment, params)
}

struct Case {
    cif: &'static str,
    prepare: fn(&mut Setup),
    truth: &'static [(&'static str, f64)],
    /// With their σ.
    restraints: fn() -> Vec<(Quantity, f64)>,
    bodies: fn() -> Vec<Body>,
    method: fn(&Experiment, &Params, &Control) -> Result<Outcome, EngineError>,
    pattern: fn(&Experiment, &Params) -> Vec<f64>,
    free: fn(&str) -> bool,
    /// True at the truth.
    ties: &'static [(&'static str, &'static str)],
}

impl Case {
    fn refined(&self) -> impl Iterator<Item = (&'static str, f64)> {
        self.truth
            .iter()
            .copied()
            .filter(|(name, _)| (self.free)(name))
    }
}

const RIETVELD: Case = Case {
    cif: "tests/data/general.cif",
    prepare: |_| {},
    truth: &TRUTH,
    restraints: Vec::new,
    bodies: Vec::new,
    method: |experiment, params, cancel| rietveld(experiment, params, cancel),
    pattern: structural_truth,
    free: |_| true,
    ties: &[],
};

/// Sums, products and a chain of parameters that the data correlate.
const TIED: Case = Case {
    free: |name| name == "g/scale" || name.contains("/Pb1/") || name.starts_with("g/S1/"),
    ties: &[
        ("g/S1/x", "{g/Pb1/x} + {g/Pb1/z} - 0.06"),
        ("g/S1/z", "{g/S1/x} * {g/Pb1/x} / 0.06 - 0.3"),
        ("g/S1/uiso", "2 * {g/Pb1/uiso} / {g/S1/x}"),
    ],
    ..RIETVELD
};

/// Between the two lines f′ of Pb changes by 0.34 electrons and f″ by 1.27.
const ANOMALOUS: Case = Case {
    prepare: |setup| {
        let line = |wavelength, weight| Line {
            weight,
            ..Line::sharp(wavelength)
        };
        setup.lines = vec![line(1.5406, 1.0), line(1.3922, 0.5)];
        setup.phases[0].anomalous = Anomalous {
            table: true,
            ..Anomalous::default()
        };
    },
    free: |name| name == "g/scale" || name.contains("/Pb1/") || name.starts_with("g/S1/"),
    ..RIETVELD
};

/// μR is refined with the scale and a displacement parameter, which imitate it.
const CAPILLARY: Case = Case {
    prepare: |setup| setup.terms = vec![Arc::new(Capillary::new(1.5))],
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/muR", 1.5),
        ("pattern/W", 0.003),
        ("pattern/zero", 0.031),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The zero is held: with it the three shifts and the cell are hardly separable.
const OFFSET: Case = Case {
    prepare: |setup| setup.terms = vec![Arc::new(Offset::new(500.0).unwrap())],
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/offset_across", 0.3),
        ("pattern/offset_along", -0.2),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The cell of the second phase, which stays fixed, gives the scale.
const WAVELENGTH: Case = Case {
    prepare: |setup| {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
        setup.phases.push(Phase::from_cif("h", &cif).unwrap());
        setup.terms = vec![Arc::new(Wavelength)];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("h/scale", 1.0e-3),
        ("pattern/wavelength", 1.2004),
        ("pattern/W", 0.003),
        ("pattern/zero", 0.031),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const EXTINCTION: Case = Case {
    prepare: |setup| {
        let model = ExtinctionModel::Empirical;
        setup.terms = vec![Arc::new(Extinction::new(0, &setup.phases[0], model, 0.0))];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("g/extinction", 0.02),
        ("pattern/W", 0.003),
        ("pattern/zero", 0.031),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

fn bank(setup: &mut Setup, pulse: PulseShape, relative_bins: Option<f64>) {
    let time: Vec<f64> = (0..2000).map(|i| 6000.0 * 1.0006f64.powi(i)).collect();
    setup.data = Arc::new(Pattern {
        intensity: vec![1.0; time.len()],
        two_theta: time,
        sigma: None,
    });
    setup.radiation = Radiation::Neutron;
    let bank = TimeOfFlight {
        relative_bins,
        ..TimeOfFlight::new(90.0, 5000.0, pulse)
    };
    setup.terms = vec![TermSpec::TimeOfFlight(bank).build(&setup.phases).unwrap()];
}

const BACK_TO_BACK: Case = Case {
    prepare: |setup| bank(setup, PulseShape::BackToBack, Some(6.0e-4)),
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/sigma1", 30.0),
        ("pattern/alpha1", 0.2),
        ("pattern/beta0", 0.05),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// In a holder of two walls, the radius of the inner one refined at a known absorption.
const HOLLOW: Case = Case {
    prepare: |setup| {
        bank(setup, PulseShape::BackToBack, Some(6.0e-4));
        let bank = TimeOfFlight {
            relative_bins: Some(6.0e-4),
            absorption: Some(BeamAbsorption::Annulus {
                mu_r: 0.0,
                per_angstrom: 0.5,
                inner: 0.5,
                wall: None,
            }),
            ..TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack)
        };
        setup.terms = vec![TermSpec::TimeOfFlight(bank).build(&setup.phases).unwrap()];
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/Pb1/uiso", 0.012),
        ("pattern/inner", 0.5),
        ("pattern/sigma1", 30.0),
        ("pattern/alpha1", 0.2),
        ("pattern/beta0", 0.05),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// A spectrum of the beam that nothing but the known displacement tells from one of the atoms.
const TIMES_CURVE: Case = Case {
    prepare: |setup| {
        bank(setup, PulseShape::BackToBack, Some(6.0e-4));
        let mut bank = TimeOfFlight::of(setup).unwrap();
        bank.curve = Some(SpectrumCurve {
            range: [5000.0, 20000.0],
            terms: 3,
        });
        setup.terms = vec![TermSpec::TimeOfFlight(bank).build(&setup.phases).unwrap()];
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/sigma1", 30.0),
        ("pattern/alpha1", 0.2),
        ("pattern/beta0", 0.05),
        ("pattern/spectrum/1", -0.6),
        ("pattern/spectrum/2", -0.3),
        ("pattern/spectrum/3", 0.15),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    free: |name| name != "g/Pb1/uiso",
    ..RIETVELD
};

/// With the L edges of lead, and those of its attenuation, among the data.
const ENERGIES: Case = Case {
    prepare: |setup| {
        let energy: Vec<f64> = (0..900).map(|i| 11.0 + 0.02 * f64::from(i)).collect();
        setup.data = Arc::new(Pattern {
            intensity: vec![1.0; energy.len()],
            two_theta: energy,
            sigma: None,
        });
        setup.sampling = Sampling::Bins { width: 0.02 };
        setup.lines.truncate(1);
        (setup.axial, setup.radius_mm) = (None, None);
        setup.phases[0].anomalous = Anomalous {
            table: true,
            ..Anomalous::default()
        };
        let detector = EnergyDispersive {
            spectrum: Some(vec![[10.0, 0.6], [18.0, 1.0], [30.0, 0.5]]),
            absorption: Some(EnergyAbsorption {
                shape: SpecimenShape::Cylinder,
                size_mm: 0.05,
                coefficients: vec![[10.0, 30.0], [13.04, 14.0], [13.04, 32.0], [30.0, 4.0]],
            }),
            ..EnergyDispersive::new(14.0)
        };
        let spec = TermSpec::EnergyDispersive(detector);
        setup.terms = vec![spec.build(&setup.phases).unwrap()];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/zero", 0.02),
        ("pattern/sigma1", 5.0e-4),
        ("pattern/gamma0", 0.03),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// A curve beside the table, and the displacement known, for which two of its terms could stand.
const SPECTRUM_CURVE: Case = Case {
    prepare: |setup| {
        (ENERGIES.prepare)(setup);
        let mut detector = EnergyDispersive::of(setup).unwrap();
        detector.curve = Some(SpectrumCurve {
            range: [10.0, 30.0],
            terms: 3,
        });
        let spec = TermSpec::EnergyDispersive(detector);
        setup.terms = vec![spec.build(&setup.phases).unwrap()];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/zero", 0.02),
        ("pattern/sigma1", 5.0e-4),
        ("pattern/gamma0", 0.03),
        ("pattern/spectrum/1", -0.4),
        ("pattern/spectrum/2", -0.25),
        ("pattern/spectrum/3", 0.1),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    free: |name| name != "g/Pb1/uiso",
    ..RIETVELD
};

/// The parameters are what the sample adds to the instrument of the file.
const WITH_FILE: Case = Case {
    prepare: |setup| {
        bank(setup, PulseShape::BackToBack, Some(6.0e-4));
        let text = "Made up\nTWOTH 90\nLIST_SIG_GAM_ALF_BET 3\n\
                    1.0 35 1 0.22 0.052\n1.8 90 2 0.13 0.048\n4.0 480 4 0.06 0.045\n";
        let file = TermSpec::ResolutionFile {
            text: text.into(),
            res: 5,
            bank: 0,
            wavelengths: None,
        };
        let file = file.build(&setup.phases).unwrap();
        setup.terms.push(file);
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/sigma2", 6.0),
        ("pattern/gamma1", 4.0),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const SYMMETRIC: Case = Case {
    prepare: |setup| bank(setup, PulseShape::Symmetric, Some(6.0e-4)),
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/sigma1", 30.0),
        ("pattern/gamma1", 4.0),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The instrument is known under g, and h has a shape of its own.
const SHAPES_OF_TIMES: Case = Case {
    prepare: |setup| {
        bank(setup, PulseShape::Symmetric, Some(6.0e-4));
        let split = Split {
            eta: [0.3, 0.0],
            eta_right: [0.3, 0.0],
            wider: [0.0; 3],
        };
        let instrument = InstrumentWidths::Axis(AxisWidths {
            sigma1: 25.0,
            sigma2: 1.0,
            gamma1: 2.0,
            ..AxisWidths::default()
        });
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
        let mut second = Phase::from_cif("h", &cif).unwrap();
        let eta = [0.2, 0.0];
        second.shape = Some(PeakShape::Symmetric(Symmetric::PseudoVoigt { eta }, None));
        setup.phases.push(second);
        setup.shape = Some(PeakShape::Folded(Folded::Split(split, instrument)));
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("h/scale", 1.0e-1),
        ("h/a", 4.1569),
        ("pattern/sigma1", 30.0),
        ("pattern/eta", 0.2),
        ("pattern/eta_slope", 0.1),
        ("pattern/eta_right", 0.6),
        ("pattern/wider_V", 20.0),
        ("h/eta", 0.5),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const OWN_WIDTHS_OVER_ENERGIES: Case = Case {
    prepare: |setup| {
        (ENERGIES.prepare)(setup);
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
        let mut second = Phase::from_cif("h", &cif).unwrap();
        second.own_widths = true;
        setup.phases.push(second);
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("h/scale", 1.0e-3),
        ("h/a", 4.1569),
        ("h/sigma2", 2.0e-5),
        ("h/gamma1", 2.0e-3),
        ("pattern/sigma1", 5.0e-4),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const OWN_DIVERGENCE: Case = Case {
    prepare: |setup| {
        setup.axial = Some([0.02, 0.02]);
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
        let mut second = Phase::from_cif("h", &cif).unwrap();
        second.shape = Some(PeakShape::Diverging(
            Symmetric::ThompsonCoxHastings,
            None,
            Some([0.01, 0.0]),
        ));
        setup.phases.push(second);
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("h/scale", 1.0e-3),
        ("h/a", 4.1569),
        ("h/S_L", 0.05),
        ("pattern/S_L", 0.03),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const SPLIT_OVER_ENERGIES: Case = Case {
    prepare: |setup| {
        (ENERGIES.prepare)(setup);
        setup.shape = Some(PeakShape::Split(Split {
            eta: [0.3, 0.0],
            eta_right: [0.3, 0.0],
            wider: [0.0; 3],
        }));
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/sigma1", 5.0e-4),
        ("pattern/eta", 0.7),
        ("pattern/eta_slope", -0.01),
        ("pattern/eta_right", 0.1),
        ("pattern/wider_V", 3.0e-4),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const IKEDA_CARPENTER: Case = Case {
    prepare: |setup| bank(setup, PulseShape::IkedaCarpenter, None),
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/sigma1", 60.0),
        ("pattern/alpha1", 1.5),
        ("pattern/kappa", 40.0),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const CROSSOVER: Case = Case {
    prepare: |setup| bank(setup, PulseShape::Crossover, None),
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/sigma1", 60.0),
        ("pattern/crossover", 0.45),
        ("pattern/zero_e", 20.0),
        ("pattern/crossover_width", 5.0),
        ("pattern/beta0_t", 30.0),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    free: |name| !matches!(name, "pattern/zero_e" | "pattern/crossover_width"),
    ..RIETVELD
};

const SABINE: Case = Case {
    prepare: |setup| {
        setup.radiation = Radiation::Neutron;
        let model = ExtinctionModel::Sabine;
        setup.terms = vec![Arc::new(Extinction::new(0, &setup.phases[0], model, 0.0))];
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("g/extinction", 2.0e4),
        ("pattern/W", 0.003),
        ("pattern/zero", 0.031),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const ABSORBER: Case = Case {
    prepare: |setup| {
        setup.radiation = Radiation::Neutron;
        setup.phases[0].lengths = [("Pb1".into(), [6.5, -13.82].into())].into();
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/x", 0.15),
        ("pattern/W", 0.003),
        ("pattern/zero", 0.031),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Three counts at most points.
const COUNTED: Case = Case {
    prepare: |setup| setup.weighting = Some(Weighting::Likelihood),
    truth: &[
        ("g/scale", 1.0e-4),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("pattern/W", 0.003),
        ("pattern/X", 0.02),
        ("pattern/zero", 0.031),
        ("pattern/background/0", 3.0),
        ("pattern/background/1", -0.5),
    ],
    ..RIETVELD
};

fn textured(setup: &mut Setup, axis: TextureAxis) {
    let march = March::new(0, &setup.phases[0], [0, 1, 1], axis, 1.0).unwrap();
    setup.terms = vec![Arc::new(march)];
}

const TEXTURED_PLATE: Case = Case {
    prepare: |setup| textured(setup, TextureAxis::ScatteringVector),
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/uiso", 0.012),
        ("g/march", 0.7),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const TEXTURED_CAPILLARY: Case = Case {
    prepare: |setup| textured(setup, TextureAxis::Spindle),
    ..TEXTURED_PLATE
};

fn in_harmonics(setup: &mut Setup, axis: TextureAxis) {
    let phase = 0;
    let texture = TermSpec::Harmonics {
        phase,
        order: 2,
        axis,
    };
    setup.terms.push(texture.build(&setup.phases).unwrap());
}

/// At the one angle of a bank the poles turn with the index alone.
const HARMONICS_OVER_TIMES: Case = Case {
    prepare: |setup| {
        (BACK_TO_BACK.prepare)(setup);
        in_harmonics(setup, TextureAxis::Spindle);
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/Pb1/uiso", 0.012),
        ("g/texture_2_0", 0.3),
        ("g/texture_2_2+", -0.2),
        ("pattern/sigma1", 30.0),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const HARMONICS_OVER_ENERGIES: Case = Case {
    prepare: |setup| {
        (ENERGIES.prepare)(setup);
        in_harmonics(setup, TextureAxis::ScatteringVector);
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/Pb1/uiso", 0.012),
        ("g/texture_2_0", 0.3),
        ("g/texture_2_2+", -0.2),
        ("pattern/sigma1", 5.0e-4),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Two preferred orientations in an anvil cell, among crystallites at random.
const PRESSED: Case = Case {
    prepare: |setup| {
        let part = |direction, coefficient| PoleShare {
            poles: Poles {
                direction,
                coefficient,
            },
            share: 0.4,
        };
        let texture = TermSpec::TextureMixture {
            phase: 0,
            axis: TextureAxis::Beam,
            density: PoleDensity::Exponential,
            parts: vec![part([0, 1, 1], -1.0), part([1, 0, 0], -1.0)],
            rest: None,
        };
        setup.terms = vec![texture.build(&setup.phases).unwrap()];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/x", 0.15),
        ("g/pole1", -2.5),
        ("g/pole2", -1.5),
        ("g/pole_share1", 0.5),
        ("g/pole_share2", 0.3),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Thin, so that both the thickness and the transparency show.
const PLATE: Case = Case {
    prepare: |setup| {
        let data = Arc::make_mut(&mut setup.data);
        data.two_theta = (0..1500).map(|i| 12.0 + 0.04 * f64::from(i)).collect();
        data.intensity = vec![0.0; 1500];
        setup.terms = vec![Arc::new(Plate::new(50.0, Some(0.05), Some(200.0)).unwrap())];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/uiso", 0.012),
        ("pattern/mu", 50.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Half an attenuation length thick.
const THROUGH: Case = Case {
    prepare: |setup| {
        let slit = TermSpec::Overflow { two_theta: 25.0 };
        let plate = TermSpec::Transmission {
            mu_t: 0.5,
            incidence: Some(80.0),
        };
        let specs = [
            slit,
            plate,
            TermSpec::PhaseShift {
                phase: 0,
                cos_2theta: false,
            },
        ];
        setup.terms = specs.map(|spec| spec.build(&setup.phases).unwrap()).into();
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/Pb1/x", 0.15),
        ("g/zero", 0.02),
        ("g/shift_cos_theta", -0.03),
        ("g/shift_sin_2theta", 0.01),
        ("pattern/mu_t", 0.5),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const PHASE_OFF_THE_AXIS: Case = Case {
    prepare: |setup| {
        let shift = TermSpec::PhaseShift {
            phase: 0,
            cos_2theta: true,
        };
        setup.terms = vec![shift.build(&setup.phases).unwrap()];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/Pb1/x", 0.15),
        ("g/shift_sin_2theta", 0.01),
        ("g/shift_cos_2theta", 0.015),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Both lines are absorbed by the capillary, the second more.
const TWO_ABSORPTIONS: Case = Case {
    prepare: |setup| {
        let mut second = Line::sharp(1.3);
        second.weight = 0.6;
        setup.lines.push(second);
        setup.terms = vec![
            Arc::new(Capillary::new(0.8)),
            Arc::new(LineAbsorption::new(1, 2.0)),
        ];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/Pb1/x", 0.15),
        ("pattern/muR", 0.8),
        ("pattern/muR2", 2.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// As [`TWO_ABSORPTIONS`], in a plate the beam goes through.
const TWO_THICKNESSES: Case = Case {
    prepare: |setup| {
        (TWO_ABSORPTIONS.prepare)(setup);
        setup.terms = vec![
            Arc::new(Transmission::new(0.4, Some(80.0)).unwrap()),
            Arc::new(LineThickness::new(1, 1.0)),
        ];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/Pb1/x", 0.15),
        ("pattern/mu_t", 0.4),
        ("pattern/mu_t2", 1.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The second line, taken up more strongly, comes from less of the plate and from nearer its surface.
const TWO_ATTENUATIONS: Case = Case {
    prepare: |setup| {
        (TWO_ABSORPTIONS.prepare)(setup);
        let second = PlateLine {
            line: 1,
            mu_per_cm: 60.0,
        };
        let plate = Plate::by_line(20.0, Some(0.2), Some(200.0), vec![second]);
        setup.terms = vec![Arc::new(plate.unwrap())];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/Pb1/x", 0.15),
        ("pattern/mu", 20.0),
        ("pattern/mu2", 60.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const CORRELATED: Case = Case {
    prepare: |setup| {
        let phase = &setup.phases[0];
        let cell = phase.cell();
        let component = |i: usize| StrainComponent {
            form: std::array::from_fn(|j| f64::from(i == j) * 2.0 / cell[i].powi(2)),
            start: 1.5e-3,
        };
        let components = [0, 1, 2].map(component);
        let strain = CorrelatedStrain::new(0, phase, &components, 0.0).unwrap();
        setup.terms = vec![Arc::new(strain)];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/strain1", 20.0),
        ("g/strain2", 12.0),
        ("g/strain3", 15.0),
        ("g/strain1_2", 0.4),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const DIRECTED: Case = Case {
    prepare: |setup| {
        let laws = [
            StrainLaw::Stretch([1, 1, 0]),
            StrainLaw::Cosine([0, 0, 1]),
            StrainLaw::H2k2,
        ];
        let parts = laws.map(|law| DirectedPart { law, start: 1.5e-3 });
        let strain = DirectedStrain::new(0, &setup.phases[0], &parts, 0.0).unwrap();
        setup.terms = vec![Arc::new(strain)];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/strain_variance1", 700.0),
        ("g/strain_variance2", 250.0),
        ("g/strain_variance3", 900.0),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const HARMONIC: Case = Case {
    prepare: |setup| {
        let strain = HarmonicStrain::new(0, &setup.phases[0], 1.5e-3, 2, 0.0).unwrap();
        setup.terms = vec![Arc::new(strain)];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/strain_0_0", 18.0),
        ("g/strain_2_0", 3.0),
        ("g/strain_2_2+", -2.0),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// q is held: with p it only trades one form of the loss for another.
const ROUGH: Case = Case {
    prepare: |setup| setup.terms = vec![Arc::new(Roughness { p: 0.4, q: 0.1 })],
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/uiso", 0.012),
        ("pattern/roughness_p", 0.4),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// As above under a beam at 5° to the plate, where the loss changes the more with the angle out.
const ROUGH_AT_FIXED_INCIDENCE: Case = Case {
    prepare: |setup| {
        let fixed = FixedIncidence::new(5.0).unwrap();
        setup.terms = vec![Arc::new(Roughness { p: 0.4, q: 0.1 }), Arc::new(fixed)];
    },
    ..ROUGH
};

/// τ is held, as q above.
const PITSCHKE: Case = Case {
    prepare: |setup| setup.terms = vec![Arc::new(Pitschke { c: 0.8, tau: 0.03 })],
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/uiso", 0.012),
        ("pattern/roughness_c", 0.8),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const SINGLE: Case = Case {
    prepare: |setup| {
        let single = Single::new(0, &setup.phases[0], &[[0, 2, 0]]).unwrap();
        setup.terms = vec![Arc::new(single)];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/variance_0_2_0", 0.004),
        ("g/lorentzian_0_2_0", 0.08),
        ("g/shift_0_2_0", -0.02),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const NARROWER: Case = Case {
    prepare: |setup| {
        let single = Single::new(0, &setup.phases[0], &[[0, 2, 0]]).unwrap();
        setup.terms = vec![Arc::new(single)];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/c", 8.0013),
        ("g/variance_0_2_0", -0.002),
        ("g/lorentzian_0_2_0", -0.04),
        ("pattern/W", 0.004),
        ("pattern/X", 0.08),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The second line is broader by U and W and narrower by V.
const LINE_WIDTHS: Case = Case {
    prepare: |setup| {
        let line = |wavelength, weight| Line {
            weight,
            ..Line::sharp(wavelength)
        };
        setup.lines = vec![line(1.5406, 1.0), line(1.3922, 0.5)];
        setup.terms = vec![Arc::new(LineWidths { line: 1 })];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("pattern/W", 0.003),
        ("pattern/U2", 0.01),
        ("pattern/V2", -0.004),
        ("pattern/W2", 0.002),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The widths of the second line for one phase of two alone, whose peaks are as strong.
const LINE_WIDTHS_OF_A_PHASE: Case = Case {
    prepare: |setup| {
        (LINE_WIDTHS.prepare)(setup);
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/general.cif");
        setup.phases.push(Phase::from_cif("h", &cif).unwrap());
        setup.terms = vec![Arc::new(PhaseLineWidths { phase: 0, line: 1 })];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("h/scale", 1.0e-3),
        ("h/a", 6.1021),
        ("h/b", 7.0987),
        ("h/c", 8.1013),
        ("pattern/W", 0.003),
        ("g/U2", 0.01),
        ("g/V2", -0.004),
        ("g/W2", 0.002),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The second line, whose wavelength stays, gives the scale in place of a known cell.
const OWN_WAVELENGTH: Case = Case {
    prepare: |setup| {
        (LINE_WIDTHS.prepare)(setup);
        setup.terms = vec![Arc::new(Wavelength), Arc::new(LineWavelength { line: 1 })];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("pattern/wavelength", 1.5411),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The lines come with twice the intensity that the second one has.
const RATIO: Case = Case {
    prepare: |setup| {
        (LINE_WIDTHS.prepare)(setup);
        setup.terms = vec![Arc::new(LineRatio { line: 1 })];
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("pattern/ratio2", 0.25),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// h is broader than the pattern's widths by its Gaussian part and Y, and narrower by X.
const OWN_WIDTHS: Case = Case {
    prepare: |setup| {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
        let mut second = Phase::from_cif("h", &cif).unwrap();
        second.own_widths = true;
        second.particle_um = Some(12.0);
        setup.phases[0].particle_um = Some(4.0);
        setup.phases.push(second);
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("h/scale", 1.0e-3),
        ("h/a", 4.1569),
        ("h/W", 0.004),
        ("h/X", -0.01),
        ("h/Y", 0.08),
        ("pattern/W", 0.003),
        ("pattern/X", 0.02),
        ("pattern/Y", 0.015),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// P 21 written down for atoms whose CIF is in P 21 21 21: β is free then.
const WRITTEN: Case = Case {
    prepare: |setup| {
        let operations = ["-x, y+1/2, -z+1/2".to_owned()];
        setup.phases[0].set_symmetry(&operations).unwrap();
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/beta", 90.313),
        ("g/Pb1/x", 0.152),
        ("g/Pb1/uiso", 0.012),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// A mirror between a and c, which are no axes of a symbol: a = c and α = γ.
const DIAGONAL: Case = Case {
    cif: "tests/data/diagonal.cif",
    prepare: |setup| {
        let operations = ["z, y, x".to_owned()];
        setup.phases[0].set_symmetry(&operations).unwrap();
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/alpha", 96.021),
        ("g/beta", 102.987),
        ("g/Pb1/x", 0.152),
        ("g/Pb1/uiso", 0.012),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Areas of LaB6 made up for the test, in the place of its atoms.
const GIVEN: Case = Case {
    prepare: |setup| {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
        let mut second = Phase::from_cif("h", &cif).unwrap();
        let mut reflections = Vec::new();
        for h in 1..6i32 {
            for (k, l) in (0..=h).flat_map(|k| (0..=k).map(move |l| (k, l))) {
                let signs = 1 << [h, k, l].iter().filter(|i| **i != 0).count();
                let orders = match (h == k, k == l) {
                    (true, true) => 1,
                    (false, false) => 6,
                    _ => 3,
                };
                reflections.push(Listed {
                    hkl: [h, k, l],
                    multiplicity: signs * orders,
                    value: f64::from(30 + 17 * (h + 2 * k + 5 * l) % 40),
                });
            }
        }
        second.intensities = Some(Listing {
            amount: Amount::Area,
            reflections,
        });
        setup.phases.push(second);
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("h/scale", 1.0),
        ("h/a", 4.1569),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Sulphur as Gaussians and lead as a table, both far from those of the elements.
const OWN_FACTORS: Case = Case {
    prepare: |setup| {
        let slow = |s: f64| [s, 70.0 / (1.0 + 2.0 * s * s)];
        let table = (0..=30).map(|i| slow(0.05 * f64::from(i))).collect();
        let gaussians = FormFactor::Gaussians {
            terms: vec![[25.0, 4.0], [6.0, 30.0]],
            constant: 1.5,
        };
        setup.phases[0].form_factors = [
            ("Pb1".to_owned(), FormFactor::Table(table)),
            ("S1".to_owned(), gaussians),
        ]
        .into();
    },
    ..RIETVELD
};

/// In the oblique cell every U_ij of both atoms is free.
const TENSORS: Case = Case {
    cif: "tests/data/oblique.cif",
    truth: &[
        ("g/scale", 1.0e-2),
        ("g/a", 5.0021),
        ("g/b", 5.9987),
        ("g/c", 7.0013),
        ("g/alpha", 82.01),
        ("g/beta", 96.99),
        ("g/gamma", 108.02),
        ("g/Pb1/u11", 0.010),
        ("g/Pb1/u22", 0.014),
        ("g/Pb1/u33", 0.018),
        ("g/Pb1/u23", 0.003),
        ("g/Pb1/u13", 0.002),
        ("g/Pb1/u12", 0.004),
        ("g/S1/u11", 0.012),
        ("g/S1/u22", 0.009),
        ("g/S1/u33", 0.020),
        ("g/S1/u23", 0.002),
        ("g/S1/u13", -0.003),
        ("g/S1/u12", 0.001),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// g has the shape of the pattern, with its share of a Lorentzian, its slope and the asymmetry of
/// the low angles; h has its own, wider on the high-angle side.
const SHAPES: Case = Case {
    prepare: |setup| {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
        let mut second = Phase::from_cif("h", &cif).unwrap();
        second.shape = Some(PeakShape::Split(Split {
            eta: [0.5, 0.0],
            eta_right: [0.5, 0.0],
            wider: [0.0; 3],
        }));
        setup.phases.push(second);
        setup.shape = Some(PeakShape::Symmetric(
            Symmetric::PseudoVoigt { eta: [0.5, 0.0] },
            Some(Asymmetry {
                p: [0.0; 4],
                below: 60.0,
            }),
        ));
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("h/scale", 1.0e-3),
        ("h/a", 4.1569),
        ("pattern/W", 0.003),
        ("pattern/eta", 0.3),
        ("pattern/eta_slope", 0.004),
        ("pattern/asymmetry_1", -0.03),
        ("h/eta", 0.2),
        ("h/eta_right", 0.7),
        ("h/wider_W", 0.002),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The instrument is split under g and a Voigt function under h.
const FOLDED: Case = Case {
    prepare: |setup| {
        let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
        let mut second = Phase::from_cif("h", &cif).unwrap();
        let split = Split {
            eta: [0.5, 0.0],
            eta_right: [0.5, 0.0],
            wider: [0.0; 3],
        };
        let voigt = VoigtWidths {
            u: 1.0e-3,
            v: -1.0e-3,
            w: 1.0e-3,
            x: 0.01,
            y: 0.0,
        };
        second.shape = Some(PeakShape::Folded(Folded::Split(
            split,
            InstrumentWidths::Angles(voigt),
        )));
        setup.phases.push(second);
        let half = |w, eta| HalfWidths {
            u: 1.0e-3,
            v: -1.0e-3,
            w,
            eta,
            eta_slope: 1.0e-3,
        };
        setup.shape = Some(PeakShape::Folded(Folded::ThompsonCoxHastings {
            left: half(2.0e-3, 0.6),
            right: half(1.0e-3, 0.2),
        }));
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("h/scale", 1.0e-3),
        ("h/a", 4.1569),
        ("pattern/W", 0.003),
        ("pattern/Y", 0.03),
        ("h/eta", 0.2),
        ("h/eta_right", 0.7),
        ("h/wider_W", 0.002),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The tails fall as 1/x^2.6 at low and as 1/x^3.2 at high angles.
const PEARSON: Case = Case {
    prepare: |setup| {
        setup.shape = Some(PeakShape::Symmetric(
            Symmetric::PearsonVii { m: [2.0, 0.0, 0.0] },
            None,
        ));
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 4.1569),
        ("pattern/U", 0.004),
        ("pattern/V", -0.003),
        ("pattern/W", 0.003),
        ("pattern/m", 1.7),
        ("pattern/m_1", -8.0),
        ("pattern/zero", 0.031),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..LEBAIL_LAB6
};

/// The axial divergence, with the asymmetry that it leaves over. The slit is held.
const AXIAL_SKEWED: Case = Case {
    prepare: |setup| {
        setup.axial = Some([0.03, 0.02]);
        setup.shape = Some(PeakShape::Symmetric(
            Symmetric::ThompsonCoxHastings,
            Some(Asymmetry {
                p: [0.0; 4],
                below: 180.0,
            }),
        ));
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 4.1569),
        ("pattern/W", 0.003),
        ("pattern/Y", 0.05),
        ("pattern/zero", 0.031),
        ("pattern/S_L", 0.035),
        ("pattern/asymmetry_1", -0.02),
        ("pattern/asymmetry_4", 0.01),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..LEBAIL_LAB6
};

/// The axial divergence over a pseudo-Voigt function whose share is a rule in 2θ.
const AXIAL_RULED: Case = Case {
    prepare: |setup| {
        setup.axial = Some([0.03, 0.02]);
        setup.shape = Some(PeakShape::Symmetric(
            Symmetric::PseudoVoigt { eta: [0.5, 0.0] },
            None,
        ));
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 4.1569),
        ("pattern/U", 0.004),
        ("pattern/V", -0.003),
        ("pattern/W", 0.003),
        ("pattern/eta", 0.2),
        ("pattern/eta_slope", 0.004),
        ("pattern/zero", 0.031),
        ("pattern/S_L", 0.035),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..LEBAIL_LAB6
};

/// The satellites are where the main peak has fallen to a third, at 0.17° for 2θ = 60°.
const TRIPLE: Case = Case {
    prepare: |setup| {
        setup.shape = Some(PeakShape::Triple(
            Triple {
                eta: [0.5, 0.0],
                satellites: [0.3, 0.3],
                offset: 0.0025,
            },
            None,
        ));
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 4.1569),
        ("pattern/U", 0.004),
        ("pattern/V", -0.003),
        ("pattern/W", 0.003),
        ("pattern/eta", 0.3),
        ("pattern/satellite_above", 0.2),
        ("pattern/satellite_below", 0.35),
        ("pattern/satellite_offset", 0.0026),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..LEBAIL_LAB6
};

/// The profile is sharper at the low angles than at the high ones and leans to them.
const NUMERICAL: Case = Case {
    prepare: |setup| {
        let table = (-160..=160).map(|i| {
            let u = 0.05 * f64::from(i);
            let side = if u < 0.0 { 1.2 } else { 0.85 };
            let gaussian = (-2.77 * u * u).exp();
            vec![u, gaussian, 1.0 / (2.634 * side * u).cosh()]
        });
        let numerical = Numerical::new(vec![20.0, 90.0], table.collect()).unwrap();
        setup.shape = Some(PeakShape::Numerical(Arc::new(numerical), None));
    },
    truth: &[
        ("g/scale", 1.0e-3),
        ("g/a", 4.1569),
        ("pattern/U", 0.004),
        ("pattern/V", -0.003),
        ("pattern/W", 0.003),
        ("pattern/zero", 0.031),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..LEBAIL_LAB6
};

/// The oxygen, which the lead outshines, held by its distances, an angle and its occupancy.
const RESTRAINED: Case = Case {
    truth: &[
        ("g/scale", 1.0e-4),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/z", 0.31),
        ("g/Pb1/uiso", 0.012),
        ("g/S1/x", 0.40),
        ("g/S1/occ", 0.9),
        ("g/O1/x", 0.605),
        ("g/O1/y", 0.345),
        ("g/O1/z", 0.123),
        ("g/O1/occ", 0.8),
        ("pattern/W", 0.003),
        ("pattern/zero", 0.031),
    ],
    restraints: || {
        let phase = || "g".to_owned();
        let above = Image {
            translation: [0.0, 0.0, -1.0],
            ..Image::new("S1")
        };
        let turned = Image {
            label: "Pb1".into(),
            rotation: [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
            translation: [0.5, 0.5, 0.0],
        };
        let distance = |atoms| Quantity::Distance {
            phase: phase(),
            atoms,
        };
        let atoms = [above.clone(), Image::new("O1"), turned.clone()];
        vec![
            (distance([Image::new("Pb1"), Image::new("O1")]), 0.004),
            (distance([Image::new("O1"), turned]), 0.004),
            (distance([above, Image::new("O1")]), 0.004),
            (
                Quantity::Angle {
                    phase: phase(),
                    atoms,
                },
                0.1,
            ),
            (
                Quantity::Sum(vec![(1.0, "g/S1/occ".into()), (-0.5, "g/O1/occ".into())]),
                0.003,
            ),
        ]
    },
    ..RIETVELD
};

/// All atoms as one bent molecule, which librates.
const RIGID: Case = Case {
    prepare: |setup| setup.phases[0].set_anisotropic(|_| true).unwrap(),
    truth: &[
        ("g/scale", 1.0e-4),
        ("g/a", 6.0021),
        ("g/m/x", 0.151),
        ("g/m/y", 0.222),
        ("g/m/z", 0.313),
        ("g/m/theta", 50.0),
        ("g/m/phi", 25.0),
        ("g/m/chi", 70.0),
        ("g/m/S1/distance", 2.6),
        ("g/m/O1/distance", 2.4),
        ("g/m/O1/angle", 105.0),
        ("g/m/t11", 0.010),
        ("g/m/t22", 0.014),
        ("g/m/t33", 0.012),
        ("g/m/l33", 30.0),
        ("pattern/W", 0.003),
        ("pattern/zero", 0.031),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    bodies: || {
        let distance = 2.5;
        let bent = Link::Third {
            distance,
            to: 0,
            angle: 100.0,
        };
        let label = |own: &str| Some(own.to_owned());
        vec![Body {
            name: "m".into(),
            phase: "g".into(),
            atoms: ["Pb1", "S1", "O1"].map(label).to_vec(),
            internal: Internal::ZMatrix(vec![Link::First, Link::Second { distance }, bent]),
            centre: [0.15, 0.22, 0.31],
            angles: [48.0, 24.0, 71.0],
            tls: Some(Tls::default()),
        }]
    },
    ..RIETVELD
};

const LEBAIL: Case = Case {
    cif: "tests/data/general.cif",
    prepare: |_| {},
    truth: &TRUTH,
    restraints: Vec::new,
    bodies: Vec::new,
    method: |experiment, params, cancel| lebail(experiment, params, cancel),
    pattern: extracted_truth,
    free: |name| name.starts_with("pattern/") || matches!(name, "g/a" | "g/b" | "g/c"),
    ties: &[],
};

const LEBAIL_RATIO: Case = Case {
    prepare: RATIO.prepare,
    truth: RATIO.truth,
    ..LEBAIL
};

const LEBAIL_LAB6: Case = Case {
    cif: "../../examples/LaB6.cif",
    truth: &LAB6_TRUTH,
    ..LEBAIL
};

fn recovers_the_truth(case: &Case) {
    let Case {
        method, pattern, ..
    } = *case;
    let (experiment, params) = at_the_truth(case);
    let (experiment, params) = with_start(case, &pattern(&experiment, &params), None);
    let outcome = method(&experiment, &params, &Control::default()).unwrap();
    assert_eq!(
        outcome.status,
        Status::Converged,
        "{:?}",
        outcome.unresolved
    );
    let mut failed = Vec::new();
    for (name, truth) in case.refined() {
        let got = fitted(&outcome, name);
        println!("{name:<24} {truth:>12.6} {got:>14.8}");
        if (got - truth).abs() > exact_tolerance(name, truth) {
            failed.push(name);
        }
    }
    assert!(failed.is_empty(), "outside tolerance: {failed:?}");
}

const SEEDS: u64 = 64;

/// Over `SEEDS` independent noise sets the pull (fit - truth) / esd of a parameter must have
/// mean 0 and standard deviation 1. The limits give all tests of one call together a 1% chance
/// of failing a right program: mean within z / √n, variance within the χ² quantiles for n - 1.
fn pulls_are_standard_normal(case: &Case, limits: [f64; 3]) {
    let Case {
        method, pattern, ..
    } = *case;
    let (experiment, params) = at_the_truth(case);
    let truth = pattern(&experiment, &params);
    // The first of a mixture's fractions; for two phases the other one has the same pull.
    let first = |outcome: &Outcome| outcome.patterns[0].fractions.first().cloned();
    let (mut exact, params_exact) = with_start(case, &truth, None);
    data(&mut exact).sigma = Some(truth.iter().map(|value| value.sqrt()).collect());
    let mixed = method(&exact, &params_exact, &Control::default()).unwrap();
    let true_fraction = first(&mixed).map(|fraction| fraction.value);
    let next = AtomicU64::new(1);
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get().div_ceil(2));
    let pulls: Vec<Vec<f64>> = std::thread::scope(|scope| {
        let work = || {
            let mut rows = Vec::new();
            loop {
                let seed = next.fetch_add(1, Ordering::Relaxed);
                if seed > SEEDS {
                    return rows;
                }
                let (experiment, params) =
                    with_start(case, &truth, Some(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
                let outcome = method(&experiment, &params, &Control::default()).unwrap();
                assert_eq!(outcome.status, Status::Converged, "seed {seed}");
                let pull = |(name, truth): (&str, f64)| {
                    let value = outcome.values.iter().find(|v| v.name == name).unwrap();
                    (value.value - truth) / value.esd.unwrap()
                };
                let fraction =
                    first(&outcome).map(|f| (f.value - true_fraction.unwrap()) / f.esd.unwrap());
                rows.push(case.refined().map(pull).chain(fraction).collect());
            }
        };
        let workers: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
        workers
            .into_iter()
            .flat_map(|w| w.join().unwrap())
            .collect()
    });
    let count = pulls.len() as f64;
    let [mean_limit, low, high] = limits;
    let mut failed = Vec::new();
    let names = case.refined().map(|(name, _)| name);
    for (i, name) in names.chain(true_fraction.map(|_| "fraction")).enumerate() {
        let mean = pulls.iter().map(|p| p[i]).sum::<f64>() / count;
        let variance = pulls.iter().map(|p| (p[i] - mean).powi(2)).sum::<f64>() / (count - 1.0);
        let spread = variance.sqrt();
        println!("{name:<24} mean {mean:>7.3} spread {spread:.3}");
        if mean.abs() > mean_limit || spread < low || spread > high {
            failed.push(name);
        }
    }
    assert!(failed.is_empty(), "outside the limits: {failed:?}");
}

#[test]
fn rietveld_recovers_the_truth() {
    recovers_the_truth(&RIETVELD);
}

#[test]
fn lebail_recovers_the_truth() {
    recovers_the_truth(&LEBAIL);
}

#[test]
fn rietveld_pulls_are_standard_normal() {
    pulls_are_standard_normal(&RIETVELD, [0.456, 0.690, 1.335]);
}

#[test]
fn tied_pulls_are_standard_normal() {
    pulls_are_standard_normal(&TIED, [0.427, 0.708, 1.313]);
}

/// Not on the general crystal: a weak intensity held at zero or above is too high on average,
/// which moves the other parameters by up to half an esd.
#[test]
fn lebail_pulls_are_standard_normal() {
    pulls_are_standard_normal(&LEBAIL_LAB6, [0.432, 0.705, 1.316]);
}

#[test]
fn anomalous_recovers_the_truth() {
    recovers_the_truth(&ANOMALOUS);
}

#[test]
fn anomalous_pulls_are_standard_normal() {
    pulls_are_standard_normal(&ANOMALOUS, [0.427, 0.708, 1.313]);
}

#[test]
fn capillary_recovers_the_truth() {
    recovers_the_truth(&CAPILLARY);
}

#[test]
fn capillary_pulls_are_standard_normal() {
    pulls_are_standard_normal(&CAPILLARY, [0.432, 0.705, 1.316]);
}

#[test]
fn an_offset_recovers_the_truth() {
    recovers_the_truth(&OFFSET);
}

#[test]
fn offset_pulls_are_standard_normal() {
    pulls_are_standard_normal(&OFFSET, [0.432, 0.705, 1.316]);
}

#[test]
fn a_wavelength_recovers_the_truth() {
    recovers_the_truth(&WAVELENGTH);
}

#[test]
fn wavelength_pulls_are_standard_normal() {
    pulls_are_standard_normal(&WAVELENGTH, [0.432, 0.705, 1.316]);
}

#[test]
fn extinction_recovers_the_truth() {
    recovers_the_truth(&EXTINCTION);
    recovers_the_truth(&SABINE);
}

#[test]
fn extinction_pulls_are_standard_normal() {
    pulls_are_standard_normal(&EXTINCTION, [0.432, 0.705, 1.316]);
}

#[test]
fn the_ratio_of_the_radii_of_a_hollow_specimen_recovers_the_truth() {
    recovers_the_truth(&HOLLOW);
}

#[test]
fn a_bank_recovers_the_truth() {
    recovers_the_truth(&BACK_TO_BACK);
    recovers_the_truth(&IKEDA_CARPENTER);
    recovers_the_truth(&SYMMETRIC);
    recovers_the_truth(&WITH_FILE);
    recovers_the_truth(&CROSSOVER);
}

#[test]
fn energies_recover_the_truth() {
    recovers_the_truth(&ENERGIES);
    recovers_the_truth(&SPECTRUM_CURVE);
    recovers_the_truth(&TIMES_CURVE);
}

#[test]
fn harmonics_over_times_and_energies_recover_the_truth() {
    recovers_the_truth(&HARMONICS_OVER_TIMES);
    recovers_the_truth(&HARMONICS_OVER_ENERGIES);
}

#[test]
fn peak_shapes_over_times_and_energies_recover_the_truth() {
    recovers_the_truth(&SHAPES_OF_TIMES);
    recovers_the_truth(&SPLIT_OVER_ENERGIES);
}

#[test]
fn a_divergence_of_a_phase_recovers_the_truth() {
    recovers_the_truth(&OWN_DIVERGENCE);
}

#[test]
fn own_widths_over_energies_recover_the_truth() {
    recovers_the_truth(&OWN_WIDTHS_OVER_ENERGIES);
}

#[test]
fn a_peak_shape_of_another_axis_is_refused() {
    let split = Split {
        eta: [0.3, 0.0],
        eta_right: [0.3, 0.0],
        wider: [0.0; 3],
    };
    let folded = |widths| PeakShape::Folded(Folded::Split(split, widths));
    let refused = |case: &Case, shape: PeakShape, what: &str| {
        for of_phase in [false, true] {
            let mut setup = blank_setup(case.cif);
            (case.prepare)(&mut setup);
            match of_phase {
                true => setup.phases[0].shape = Some(shape.clone()),
                false => setup.shape = Some(shape.clone()),
            }
            let error = initial_parameters(&setup).unwrap_err().to_string();
            assert!(error.contains(what), "{error}");
        }
    };
    refused(&BACK_TO_BACK, PeakShape::Split(split), "the rise and decay");
    let degrees = folded(InstrumentWidths::Angles(VoigtWidths {
        u: 0.0,
        v: 0.0,
        w: 1.0e-3,
        x: 0.0,
        y: 0.0,
    }));
    let by_d = folded(InstrumentWidths::Axis(AxisWidths {
        sigma0: 1.0,
        sigma_times_d: 1.0,
        ..AxisWidths::default()
    }));
    let skewed = Asymmetry {
        p: [0.01, 0.0, 0.0, 0.0],
        below: 60.0,
    };
    for case in [&SYMMETRIC, &ENERGIES] {
        refused(case, degrees.clone(), "widths in degrees");
        let gaussian = PeakShape::Symmetric(Symmetric::Gaussian, Some(skewed));
        refused(case, gaussian, "an asymmetry");
    }
    refused(&ENERGIES, by_d.clone(), "widths by d");
    refused(&RIETVELD, by_d, "with sigma and gamma");
}

#[test]
fn pulls_of_a_refined_spectrum_are_standard_normal() {
    pulls_are_standard_normal(&SPECTRUM_CURVE, [0.441, 0.699, 1.324]);
}

#[test]
fn a_spectrum_refined_with_the_only_structure_is_warned_about() {
    let (experiment, params) = at_the_truth(&SPECTRUM_CURVE);
    let pattern = (RIETVELD.pattern)(&experiment, &params);
    let warned = |free: &[&str], phases: usize| {
        let (mut experiment, mut params) = with_start(&SPECTRUM_CURVE, &pattern, None);
        let setup = &mut experiment.patterns[0].setup;
        for i in 1..phases {
            let mut other = setup.phases[0].clone();
            other.name = format!("p{i}");
            setup.phases.push(other);
        }
        for (name, param) in initial_parameters(&experiment).unwrap() {
            params.entry(name).or_insert(param);
        }
        for param in params.values_mut() {
            param.state = State::Fixed;
        }
        for name in free {
            params.get_mut(*name).unwrap().state = State::Free {
                min: None,
                max: None,
            };
        }
        let outcome = rietveld(&experiment, &params, &Control::default()).unwrap();
        let own = (outcome.warnings.iter()).find(|w| w.contains("incident spectrum"));
        own.cloned()
    };
    let first = "pattern/spectrum/1";
    for structural in ["g/Pb1/uiso", "g/O1/x"] {
        let own = warned(&["g/scale", first, structural], 1).unwrap();
        assert!(own.contains(structural), "{own}");
        assert_eq!(warned(&["g/scale", structural], 1), None);
        assert_eq!(warned(&["g/scale", first, structural], 2), None);
    }
    assert_eq!(warned(&["g/scale", first], 1), None);
}

#[test]
fn pulls_by_energy_are_standard_normal() {
    pulls_are_standard_normal(&ENERGIES, [0.432, 0.705, 1.316]);
}

/// The gain and the cell are determined by their ratio alone.
#[test]
fn the_gain_is_not_refined_with_the_cell() {
    let (experiment, params) = at_the_truth(&ENERGIES);
    let pattern = (RIETVELD.pattern)(&experiment, &params);
    let (experiment, mut params) = with_start(&ENERGIES, &pattern, None);
    let free = State::Free {
        min: None,
        max: None,
    };
    params.get_mut("pattern/gain").unwrap().state = free;
    let fit = |params: &Params| rietveld(&experiment, params, &Control::default());
    let error = fit(&params).unwrap_err().to_string();
    assert!(error.contains("pattern/gain"), "{error}");
    params.get_mut("g/a").unwrap().state = State::Fixed;
    fit(&params).unwrap();
}

#[test]
fn a_pattern_of_energies_refuses_what_belongs_to_angles() {
    let refused = |change: &dyn Fn(&mut Setup), what: &str| {
        let mut setup = blank_setup(ENERGIES.cif);
        (ENERGIES.prepare)(&mut setup);
        change(&mut setup);
        let error = initial_parameters(&setup).unwrap_err().to_string();
        assert!(error.contains(what), "{error}");
    };
    refused(&|setup| setup.radiation = Radiation::Neutron, "neutrons");
    refused(
        &|setup| setup.phases[0].particle_um = Some(1.0),
        "microabsorption",
    );
    refused(&|setup| setup.axial = Some([0.01; 2]), "cannot have");
    refused(
        &|setup| setup.terms.push(Arc::new(Capillary::new(1.0))),
        "cannot have",
    );
    refused(
        &|setup| {
            let bank = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
            let bank = TermSpec::TimeOfFlight(bank);
            setup.terms.push(bank.build(&setup.phases).unwrap());
        },
        "time-of-flight pattern cannot have X-rays",
    );
}

#[test]
fn back_to_back_pulls_are_standard_normal() {
    pulls_are_standard_normal(&BACK_TO_BACK, [0.432, 0.705, 1.316]);
}

#[test]
fn ikeda_carpenter_pulls_are_standard_normal() {
    pulls_are_standard_normal(&IKEDA_CARPENTER, [0.432, 0.705, 1.316]);
}

#[test]
fn crossover_pulls_are_standard_normal() {
    pulls_are_standard_normal(&CROSSOVER, [0.432, 0.705, 1.316]);
}

#[test]
fn complex_lengths_recover_the_truth() {
    recovers_the_truth(&ABSORBER);
}

#[test]
fn complex_length_pulls_are_standard_normal() {
    pulls_are_standard_normal(&ABSORBER, [0.432, 0.705, 1.316]);
}

#[test]
fn sabine_extinction_pulls_are_standard_normal() {
    pulls_are_standard_normal(&SABINE, [0.432, 0.705, 1.316]);
}

#[test]
fn counted_recovers_the_truth() {
    recovers_the_truth(&COUNTED);
}

#[test]
fn counted_pulls_are_standard_normal() {
    pulls_are_standard_normal(&COUNTED, [0.432, 0.705, 1.316]);
}

#[test]
fn march_recovers_the_truth() {
    recovers_the_truth(&TEXTURED_PLATE);
    recovers_the_truth(&TEXTURED_CAPILLARY);
}

#[test]
fn march_on_a_plate_pulls_are_standard_normal() {
    pulls_are_standard_normal(&TEXTURED_PLATE, [0.432, 0.705, 1.316]);
}

#[test]
fn march_in_a_capillary_pulls_are_standard_normal() {
    pulls_are_standard_normal(&TEXTURED_CAPILLARY, [0.432, 0.705, 1.316]);
}

#[test]
fn plate_recovers_the_truth() {
    recovers_the_truth(&PLATE);
}

#[test]
fn plate_pulls_are_standard_normal() {
    pulls_are_standard_normal(&PLATE, [0.432, 0.705, 1.316]);
}

#[test]
fn two_textures_about_the_beam_recover_the_truth() {
    recovers_the_truth(&PRESSED);
}

/// The pattern is linear in the shares, so that these data are those of 0.72 and 0.48.
#[test]
fn the_shares_of_a_mixture_stay_within_the_whole() {
    let (experiment, mut params) = at_the_truth(&PRESSED);
    let mut of = |shares: [f64; 2]| {
        for (name, share) in ["g/pole_share1", "g/pole_share2"].into_iter().zip(shares) {
            params.get_mut(name).unwrap().value = share;
        }
        (PRESSED.pattern)(&experiment, &params)
    };
    let (full, none) = (of([0.6, 0.4]), of([0.0; 2]));
    let beyond: Vec<f64> = (full.iter().zip(&none))
        .map(|(full, none)| 1.2 * full - 0.2 * none)
        .collect();
    let (experiment, params) = with_start(&PRESSED, &beyond, None);
    let outcome = (PRESSED.method)(&experiment, &params, &Control::default()).unwrap();
    let sum = fitted(&outcome, "g/pole_share1") + fitted(&outcome, "g/pole_share2");
    assert!((0.99..=1.0 + 1.0e-6).contains(&sum), "{sum}");
}

#[test]
fn a_plate_in_transmission_recovers_the_truth() {
    recovers_the_truth(&THROUGH);
}

#[test]
fn a_phase_off_the_axis_recovers_the_truth() {
    recovers_the_truth(&PHASE_OFF_THE_AXIS);
}

#[test]
fn transmission_pulls_are_standard_normal() {
    pulls_are_standard_normal(&THROUGH, [0.432, 0.705, 1.316]);
}

#[test]
fn an_absorption_by_line_recovers_the_truth() {
    recovers_the_truth(&TWO_ABSORPTIONS);
}

#[test]
fn a_second_line_is_absorbed_where_the_first_is_not() {
    fn of(lines: &[usize], terms: Vec<Arc<dyn Term>>) -> Vec<f64> {
        let mut setup = blank_setup(RIETVELD.cif);
        (TWO_ABSORPTIONS.prepare)(&mut setup);
        let all = std::mem::take(&mut setup.lines);
        setup.lines = lines.iter().map(|&i| all[i]).collect();
        for (line, weight) in setup.lines.iter_mut().zip([1.0, 0.6]) {
            line.weight = weight;
        }
        setup.terms = terms;
        let experiment = Experiment::from(setup);
        let mut params = initial_parameters(&experiment).unwrap();
        for name in ["pattern/background/0", "pattern/background/1"] {
            if let Some(own) = params.get_mut(name) {
                own.value = 0.0;
            }
        }
        (RIETVELD.pattern)(&experiment, &params)
    }
    let both = of(
        &[0, 1],
        vec![
            Arc::new(Capillary::new(0.0)),
            Arc::new(LineAbsorption::new(1, 2.0)),
        ],
    );
    let first = of(&[0], Vec::new());
    let second = of(&[1], vec![Arc::new(Capillary::new(2.0))]);
    let largest = both.iter().copied().fold(0.0, f64::max);
    assert!(largest > 0.0);
    for ((both, first), second) in both.iter().zip(first).zip(second) {
        assert!((both - first - 0.6 * second).abs() < 1e-9 * largest);
    }
}

#[test]
fn thickness_by_line_recovers_the_truth() {
    recovers_the_truth(&TWO_THICKNESSES);
    // As thick as for the first line, the plate is the one without a second thickness.
    let (mut experiment, mut params) = at_the_truth(&TWO_THICKNESSES);
    params.get_mut("pattern/mu_t2").unwrap().value = params["pattern/mu_t"].value;
    let own = (TWO_THICKNESSES.pattern)(&experiment, &params);
    experiment.patterns[0].setup.terms.pop();
    let mut one = initial_parameters(&experiment).unwrap();
    for (name, param) in one.iter_mut() {
        param.value = params[name].value;
    }
    assert_eq!(own, (TWO_THICKNESSES.pattern)(&experiment, &one));
}

#[test]
fn attenuation_by_line_recovers_the_truth() {
    recovers_the_truth(&TWO_ATTENUATIONS);
    // Taken up as the first line, the second needs no coefficient of its own.
    let (mut experiment, mut params) = at_the_truth(&TWO_ATTENUATIONS);
    let mu = params["pattern/mu"].value;
    params.get_mut("pattern/mu2").unwrap().value = mu;
    let own = (TWO_ATTENUATIONS.pattern)(&experiment, &params);
    let plate = Plate::new(mu, Some(0.2), Some(200.0)).unwrap();
    experiment.patterns[0].setup.terms = vec![Arc::new(plate)];
    let mut one = initial_parameters(&experiment).unwrap();
    for (name, param) in one.iter_mut() {
        param.value = params[name].value;
    }
    assert_eq!(own, (TWO_ATTENUATIONS.pattern)(&experiment, &one));
}

#[test]
fn attenuation_by_line_pulls_are_standard_normal() {
    pulls_are_standard_normal(&TWO_ATTENUATIONS, [0.432, 0.705, 1.316]);
}

#[test]
fn absorption_by_line_pulls_are_standard_normal() {
    pulls_are_standard_normal(&TWO_ABSORPTIONS, [0.432, 0.705, 1.316]);
}

#[test]
fn correlated_strain_recovers_the_truth() {
    recovers_the_truth(&CORRELATED);
}

#[test]
fn correlated_strain_pulls_are_standard_normal() {
    pulls_are_standard_normal(&CORRELATED, [0.432, 0.705, 1.316]);
}

#[test]
fn directed_strain_recovers_the_truth() {
    recovers_the_truth(&DIRECTED);
}

#[test]
fn directed_strain_pulls_are_standard_normal() {
    pulls_are_standard_normal(&DIRECTED, [0.432, 0.705, 1.316]);
}

#[test]
fn harmonic_strain_recovers_the_truth() {
    recovers_the_truth(&HARMONIC);
}

#[test]
fn harmonic_strain_pulls_are_standard_normal() {
    pulls_are_standard_normal(&HARMONIC, [0.432, 0.705, 1.316]);
}

#[test]
fn a_written_group_recovers_the_truth() {
    recovers_the_truth(&WRITTEN);
}

#[test]
fn a_written_group_has_standard_normal_pulls() {
    pulls_are_standard_normal(&WRITTEN, [0.432, 0.705, 1.316]);
}

#[test]
fn a_mirror_between_two_axes_recovers_the_truth() {
    recovers_the_truth(&DIAGONAL);
}

#[test]
fn a_mirror_between_two_axes_has_standard_normal_pulls() {
    pulls_are_standard_normal(&DIAGONAL, [0.432, 0.705, 1.316]);
}

#[test]
fn given_intensities_recover_the_truth() {
    recovers_the_truth(&GIVEN);
}

#[test]
fn given_intensities_pulls_are_standard_normal() {
    pulls_are_standard_normal(&GIVEN, [0.432, 0.705, 1.316]);
}

#[test]
fn own_form_factors_recover_the_truth() {
    recovers_the_truth(&OWN_FACTORS);
}

#[test]
fn own_form_factors_pulls_are_standard_normal() {
    pulls_are_standard_normal(&OWN_FACTORS, [0.456, 0.690, 1.335]);
}

#[test]
fn restrained_atoms_recover_the_truth() {
    recovers_the_truth(&RESTRAINED);
}

#[test]
fn restrained_pulls_are_standard_normal() {
    pulls_are_standard_normal(&RESTRAINED, [0.446, 0.696, 1.328]);
}

/// The restraints of the case are worth something, and are the only thing said of the pattern's
/// factors.
#[test]
fn restraints_narrow_what_they_hold() {
    let (experiment, params) = at_the_truth(&RESTRAINED);
    let truth = structural_truth(&experiment, &params);
    let (held, start) = with_start(&RESTRAINED, &truth, Some(5));
    let mut alone = held.clone();
    alone.restraints.clear();
    let fit = |experiment: &Experiment| rietveld(experiment, &start, &Control::default()).unwrap();
    let (held, alone) = (fit(&held), fit(&alone));
    for name in ["g/O1/x", "g/O1/y", "g/O1/z", "g/O1/occ"] {
        let [held, alone] = [&held, &alone].map(|fit| esd(fit, name));
        println!("{name} {held} {alone}");
        assert!(held < alone, "{name}");
    }
    assert_eq!(held.factors.points, truth.len());
    assert_eq!(held.restraints.len(), 5);
    assert!(alone.restraints.is_empty());
    assert!(esd(&held, "g/O1/x") < 0.6 * esd(&alone, "g/O1/x"));
    let covariance = held.covariance.as_ref().unwrap();
    let found =
        braggfit_engine::geometry(&experiment, &held.params, Some(covariance), 4.0).unwrap();
    for restrained in &held.restraints[..4] {
        let listed = found
            .iter()
            .find(|f| (f.value - restrained.value).abs() < 1e-9);
        let esd = listed.unwrap().esd.unwrap();
        assert!(esd > 0.0 && esd < restrained.restraint.sigma, "{esd}");
        assert!(restrained.chi2() < 16.0);
    }
}

/// Whole turns make no difference, on whichever side of 180° the target is.
#[test]
fn a_torsion_is_held_by_the_shorter_way_round() {
    let (experiment, params) = at_the_truth(&RESTRAINED);
    let truth = structural_truth(&experiment, &params);
    let (mut held, start) = with_start(&RESTRAINED, &truth, None);
    let labels = ["Pb1", "S1", "O1", "Pb1"];
    let mut atoms = labels.map(Image::new);
    atoms[3] = Image::parse("Pb1 x+1/2,1/2-y,-z").unwrap();
    let phase = "g".to_owned();
    let quantity = Quantity::Torsion { phase, atoms };
    let phases = &experiment.patterns[0].setup.phases;
    let own = quantity.measure(phases, &params).unwrap().value;
    for target in [own + 3.0, own + 363.0, own - 357.0] {
        held.restraints = vec![Restraint {
            quantity: quantity.clone(),
            target,
            sigma: 1.0e-3,
        }];
        let fit = rietveld(&held, &start, &Control::default()).unwrap();
        let value = fit.restraints[0].value;
        assert!((value - target).abs() < 0.05, "{value} {target}");
        let moved = quantity.measure(phases, &fit.params).unwrap().value;
        let off = (moved - own - 3.0) / 360.0;
        assert!((off - off.round()).abs() < 2.0e-4, "{moved} {own}");
    }
    held.restraints[0].quantity = Quantity::Torsion {
        phase: "g".into(),
        atoms: ["Pb1", "S1", "Pb1 x,y,z+1", "S1 x,y,z+1"].map(|own| Image::parse(own).unwrap()),
    };
    assert!(rietveld(&held, &start, &Control::default()).is_ok());
}

#[test]
fn a_restraint_reaches_through_ties_and_is_checked() {
    let (mut experiment, mut start) = at_the_truth(&RIETVELD);
    data(&mut experiment).intensity = structural_truth(&experiment, &start);
    start.get_mut("g/S1/occ").unwrap().state =
        State::Tied(Formula::parse("1.5 - {g/O1/occ}").unwrap());
    start.get_mut("g/O1/occ").unwrap().state = State::Free {
        min: None,
        max: None,
    };
    let fit = |experiment: &Experiment| rietveld(experiment, &start, &Control::default());
    let quantity = Quantity::Sum(vec![(1.0, "g/S1/occ".into()), (3.0, "g/O1/occ".into())]);
    let restraint = Restraint {
        quantity,
        target: 3.0,
        sigma: 1e-6,
    };
    experiment.restraints = vec![restraint.clone()];
    // 1.5 + 2 O1/occ = 3
    let refined = fit(&experiment).unwrap();
    assert!((fitted(&refined, "g/O1/occ") - 0.75).abs() < 1e-5);
    assert!((refined.restraints[0].value - 3.0).abs() < 1e-5);

    let pairs = [["Pb1", "S1"], ["Pb1", "O1"]].map(|pair| pair.map(Image::new));
    let difference = Quantity::Difference {
        phase: "g".into(),
        atoms: pairs.clone(),
    };
    let phases = &experiment.patterns[0].setup.phases;
    let before = difference.measure(phases, &start).unwrap().value;
    let target = before + 0.02;
    let alike = Restraint {
        quantity: difference,
        target,
        sigma: 1e-6,
    };
    let mut held = experiment.clone();
    held.restraints = vec![alike];
    let mut moving = start.clone();
    let free = State::Free {
        min: None,
        max: None,
    };
    moving.get_mut("g/O1/x").unwrap().state = free;
    let refined = rietveld(&held, &moving, &Control::default()).unwrap();
    let [first, second] = pairs.map(|atoms| {
        let phase = "g".to_owned();
        let length = Quantity::Distance { phase, atoms };
        length.measure(phases, &refined.params).unwrap().value
    });
    let off = first - second - target;
    assert!(off.abs() < 1e-5, "{off}");

    let distance = |atoms: [&str; 2], phase: &str| Quantity::Distance {
        phase: phase.into(),
        atoms: atoms.map(Image::new),
    };
    let refused = [
        (distance(["Pb1", "S1"], "g"), 0.0, "± 0"),
        (distance(["S1", "S1"], "g"), 0.1, "S1"),
        (distance(["S1", "S2"], "g"), 0.1, "S2"),
        (distance(["Pb1", "S1"], "h"), 0.1, "no phase h"),
        (Quantity::Sum(vec![(1.0, "g/no".into())]), 0.1, "g/no"),
    ];
    for (quantity, sigma, reason) in refused {
        experiment.restraints = vec![Restraint {
            quantity,
            target: 1.0,
            sigma,
        }];
        let error = fit(&experiment).unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    }
    experiment.restraints = vec![restraint];
    experiment.patterns[0].setup.weighting = Some(Weighting::Unit);
    let error = fit(&experiment).unwrap_err().to_string();
    assert!(error.contains("unit weights"), "{error}");
}

/// The σ of the data are a quarter of their scatter.
#[test]
fn restraints_by_chi2_count_as_the_scatter_of_the_data_says() {
    let (mut experiment, start) = at_the_truth(&RIETVELD);
    let mut normal = normals(7);
    let noisy = structural_truth(&experiment, &start).into_iter();
    let noisy: Vec<f64> = noisy.map(|y| y + 8.0 * normal()).collect();
    data(&mut experiment).sigma = Some(vec![2.0; noisy.len()]);
    data(&mut experiment).intensity = noisy;
    let mut start = start;
    for name in ["g/scale", "g/S1/x", "g/O1/x"] {
        start.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    let fit = |experiment: &Experiment| rietveld(experiment, &start, &Control::default());
    let free = fit(&experiment).unwrap();
    let scatter = esd(&free, "g/O1/x");
    let target = fitted(&free, "g/O1/x") + 10.0 * scatter;
    let held = |sigma| {
        vec![Restraint {
            quantity: Quantity::Sum(vec![(1.0, "g/O1/x".into())]),
            target,
            sigma,
        }]
    };
    let mut by_chi2 = experiment.clone();
    by_chi2.restraints = held(4.0 * scatter);
    let plain = fit(&by_chi2).unwrap();
    by_chi2.restraints_by_chi2 = true;
    let found = fit(&by_chi2).unwrap();
    assert_eq!(found.status, Status::Converged);
    let chi2 = found.factors.chi2;
    assert!((14.0..18.0).contains(&chi2), "{chi2}");
    let moved = |outcome: &Outcome| (fitted(outcome, "g/O1/x") - fitted(&free, "g/O1/x")) / scatter;
    assert!(moved(&plain) < 0.8 && moved(&found) > 4.0);

    experiment.restraints = held(4.0 * scatter / chi2.sqrt());
    let by_hand = fit(&experiment).unwrap();
    let apart = moved(&found) - moved(&by_hand);
    assert!(apart.abs() < 1.0e-2, "{apart}");

    data(&mut by_chi2).sigma = None;
    by_chi2.patterns[0].setup.weighting = Some(Weighting::Unit);
    let unit = fit(&by_chi2).unwrap();
    let apart = moved(&found) - moved(&unit);
    assert!(apart.abs() < 1.0e-2, "{apart}");
    // The data say 1 esd of 4 scatters, the restraint 1 of its own.
    let expected = scatter * 4.0 * (1.0 + 1.0_f64).sqrt().recip();
    let ratio = esd(&unit, "g/O1/x") / expected;
    assert!((ratio - 1.0).abs() < 0.1, "{ratio}");
}

#[test]
fn a_le_bail_fit_follows_the_sums_it_can_refine() {
    let (mut experiment, mut start) = at_the_truth(&RIETVELD);
    data(&mut experiment).intensity = structural_truth(&experiment, &start);
    let a = start["g/a"].value;
    start.get_mut("g/a").unwrap().state = State::Free {
        min: None,
        max: None,
    };
    let sum = |name: &str, target| Restraint {
        quantity: Quantity::Sum(vec![(1.0, name.into())]),
        target,
        sigma: 1.0e-7,
    };
    experiment.restraints = vec![sum("g/O1/x", 0.9), sum("g/a", a + 0.001)];
    let outcome = lebail(&experiment, &start, &Control::default()).unwrap();
    assert!((fitted(&outcome, "g/a") - a - 0.001).abs() < 1.0e-5);
    let [held] = outcome.restraints.as_slice() else {
        panic!("{:?}", outcome.restraints);
    };
    assert_eq!(held.restraint.target, a + 0.001);
}

#[test]
fn a_rigid_body_recovers_the_truth() {
    recovers_the_truth(&RIGID);
}

#[test]
fn rigid_pulls_are_standard_normal() {
    pulls_are_standard_normal(&RIGID, [0.456, 0.690, 1.335]);
}

/// The bond is a parameter of the body and, from the coordinates of its atoms, a distance.
#[test]
fn atoms_of_a_rigid_body_have_its_errors() {
    let (experiment, params) = at_the_truth(&RIGID);
    let truth = structural_truth(&experiment, &params);
    let (experiment, start) = with_start(&RIGID, &truth, Some(7));
    let fit = rietveld(&experiment, &start, &Control::default()).unwrap();
    let covariance = fit.covariance.as_ref().unwrap();
    let found = braggfit_engine::geometry(&experiment, &fit.params, Some(covariance), 3.0).unwrap();
    let value = |name: &str| fit.values.iter().find(|v| v.name == name).unwrap();
    for name in ["g/m/S1/distance", "g/m/O1/distance", "g/m/O1/angle"] {
        let own = value(name);
        let same = found.iter().find(|f| (f.value - own.value).abs() < 1e-7);
        let (esd, expected) = (same.unwrap().esd.unwrap(), own.esd.unwrap());
        assert!(
            (esd / expected - 1.0).abs() < 1e-5,
            "{name} {esd} {expected}"
        );
    }
    // The first atom is the origin.
    for axis in ["x", "y", "z"] {
        let [atom, body] = ["g/Pb1", "g/m"].map(|at| value(&format!("{at}/{axis}")));
        assert!((atom.esd.unwrap() / body.esd.unwrap() - 1.0).abs() < 1e-9);
        assert_eq!(fit.params[&atom.name].state, State::Fixed);
        assert_eq!(fit.params[&atom.name].value, atom.value);
    }

    let extracted = lebail(&experiment, &start, &Control::default());
    let error = extracted.unwrap_err().to_string();
    assert!(error.contains("g/m/"), "{error}");
}

#[test]
fn a_rigid_body_that_makes_no_sense_is_refused() {
    let (mut experiment, start) = at_the_truth(&RIGID);
    data(&mut experiment).intensity = structural_truth(&experiment, &start);
    let fit = |experiment: &Experiment, name: &str, state: State| {
        let mut start = start.clone();
        start.get_mut(name).unwrap().state = state;
        rietveld(experiment, &start, &Control::default())
    };
    let free = || State::Free {
        min: None,
        max: None,
    };
    let tied = |text: &str| State::Tied(Formula::parse(text).unwrap());
    let mut second = experiment.clone();
    second.bodies.push(second.bodies[0].clone());
    let mut other = second.clone();
    other.bodies[1].name = "n".into();
    let mut elsewhere = experiment.clone();
    elsewhere.bodies[0].phase = "h".into();
    let refused = [
        (&experiment, "g/S1/x", free(), "has to stay fixed"),
        (
            &experiment,
            "g/a",
            tied("6 + {g/S1/x}"),
            "rigid body m gives",
        ),
        (&second, "g/a", free(), "two rigid bodies have"),
        (&elsewhere, "g/a", free(), "no phase is named h"),
    ];
    for (experiment, name, state, reason) in refused {
        let error = fit(experiment, name, state).unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    }
    let error = braggfit_engine::initial_parameters(&other).unwrap_err();
    assert!(error.to_string().contains("as well"), "{error}");
}

#[test]
fn own_widths_recover_the_truth() {
    recovers_the_truth(&OWN_WIDTHS);
}

#[test]
fn own_widths_pulls_are_standard_normal() {
    pulls_are_standard_normal(&OWN_WIDTHS, [0.446, 0.696, 1.328]);
}

#[test]
fn shapes_recover_the_truth() {
    recovers_the_truth(&SHAPES);
    recovers_the_truth(&FOLDED);
    recovers_the_truth(&PEARSON);
    recovers_the_truth(&AXIAL_SKEWED);
}

#[test]
fn the_axial_divergence_over_a_ruled_share_is_recovered() {
    recovers_the_truth(&AXIAL_RULED);
}

#[test]
fn numerical_profile_recovers_the_truth() {
    recovers_the_truth(&NUMERICAL);
}

#[test]
fn numerical_profile_pulls_are_standard_normal() {
    pulls_are_standard_normal(&NUMERICAL, [0.429, 0.707, 1.314]);
}

#[test]
fn triple_pseudo_voigt_recovers_the_truth() {
    recovers_the_truth(&TRIPLE);
}

#[test]
fn triple_pseudo_voigt_pulls_are_standard_normal() {
    pulls_are_standard_normal(&TRIPLE, [0.435, 0.703, 1.319]);
}

#[test]
fn shapes_pulls_are_standard_normal() {
    pulls_are_standard_normal(&SHAPES, [0.448, 0.693, 1.330]);
}

#[test]
fn axial_asymmetry_pulls_are_standard_normal() {
    pulls_are_standard_normal(&AXIAL_SKEWED, [0.432, 0.705, 1.316]);
}

#[test]
fn pearson_lebail_pulls_are_standard_normal() {
    pulls_are_standard_normal(&PEARSON, [0.432, 0.704, 1.317]);
}

#[test]
fn tensors_recover_the_truth() {
    recovers_the_truth(&TENSORS);
}

#[test]
fn tensors_pulls_are_standard_normal() {
    pulls_are_standard_normal(&TENSORS, [0.461, 0.687, 1.339]);
}

#[test]
fn pitschke_roughness_recovers_the_truth() {
    recovers_the_truth(&PITSCHKE);
}

#[test]
fn pitschke_roughness_pulls_are_standard_normal() {
    pulls_are_standard_normal(&PITSCHKE, [0.432, 0.705, 1.316]);
}

#[test]
fn single_reflections_recover_the_truth() {
    recovers_the_truth(&SINGLE);
}

#[test]
fn a_narrower_reflection_recovers_the_truth() {
    recovers_the_truth(&NARROWER);
}

#[test]
fn a_narrower_reflection_pulls_are_standard_normal() {
    pulls_are_standard_normal(&NARROWER, [0.432, 0.705, 1.316]);
}

#[test]
fn single_reflections_pulls_are_standard_normal() {
    pulls_are_standard_normal(&SINGLE, [0.432, 0.705, 1.316]);
}

#[test]
fn line_widths_recover_the_truth() {
    recovers_the_truth(&LINE_WIDTHS);
}

#[test]
fn line_widths_of_a_phase_recover_the_truth() {
    recovers_the_truth(&LINE_WIDTHS_OF_A_PHASE);
}

#[test]
fn line_widths_pulls_are_standard_normal() {
    pulls_are_standard_normal(&LINE_WIDTHS, [0.432, 0.705, 1.316]);
}

#[test]
fn the_ratio_of_two_lines_recovers_the_truth() {
    recovers_the_truth(&RATIO);
}

#[test]
fn an_extraction_recovers_the_ratio_of_two_lines() {
    recovers_the_truth(&LEBAIL_RATIO);
}

#[test]
fn pulls_of_the_ratio_of_two_lines_are_standard_normal() {
    pulls_are_standard_normal(&RATIO, [0.432, 0.705, 1.316]);
}

#[test]
fn a_wavelength_beside_one_that_stays_recovers_the_truth() {
    recovers_the_truth(&OWN_WAVELENGTH);
}

#[test]
fn pulls_of_a_wavelength_beside_one_that_stays_are_standard_normal() {
    pulls_are_standard_normal(&OWN_WAVELENGTH, [0.432, 0.705, 1.316]);
}

#[test]
fn one_wavelength_has_to_stay_where_no_cell_does() {
    let (experiment, truth) = at_the_truth(&OWN_WAVELENGTH);
    let mut params = truth.clone();
    let free = State::Free {
        min: None,
        max: None,
    };
    for (name, _) in OWN_WAVELENGTH.truth {
        params.get_mut(*name).unwrap().state = free.clone();
    }
    assert!(rietveld(&experiment, &params, &Control::default()).is_ok());
    params.get_mut("pattern/wavelength2").unwrap().state = free;
    let error = rietveld(&experiment, &params, &Control::default()).unwrap_err();
    assert!(error.to_string().contains("only their ratio"), "{error}");
}

#[test]
fn widths_of_a_line_that_cannot_have_them_are_refused() {
    let (experiment, _) = at_the_truth(&LINE_WIDTHS);
    for line in [0, 2] {
        let mut setup = experiment.patterns[0].setup.clone();
        let wanted = format!("not for line {} of 2", line + 1);
        let terms: [Arc<dyn Term>; 4] = [
            Arc::new(PhaseLineWidths { phase: 0, line }),
            Arc::new(LineWidths { line }),
            Arc::new(LineWavelength { line }),
            Arc::new(LineRatio { line }),
        ];
        for term in terms {
            setup.terms = vec![term];
            let error = braggfit_engine::initial_parameters(&setup).unwrap_err();
            assert!(error.to_string().contains(&wanted), "{error}");
        }
    }
}

#[test]
fn roughness_recovers_the_truth() {
    recovers_the_truth(&ROUGH);
}

#[test]
fn roughness_under_a_fixed_beam_recovers_the_truth() {
    recovers_the_truth(&ROUGH_AT_FIXED_INCIDENCE);
}

#[test]
fn roughness_pulls_are_standard_normal() {
    pulls_are_standard_normal(&ROUGH, [0.432, 0.705, 1.316]);
}

/// Noise puts the best U, V, W at the limit where the lines have no Gaussian part at some angle.
#[test]
fn lines_without_a_gaussian_part_converge() {
    let case = Case {
        cif: LEBAIL_LAB6.cif,
        prepare: |setup| setup.max_iterations = 30,
        truth: &[
            ("g/scale", 1.0e-3),
            ("g/a", 4.1569),
            ("pattern/U", 0.0),
            ("pattern/V", 0.0),
            ("pattern/W", 1.0e-5),
            ("pattern/X", 0.05),
            ("pattern/Y", 0.1),
            ("pattern/background/0", 80.0),
        ],
        ..RIETVELD
    };
    let (experiment, params) = at_the_truth(&case);
    let truth = structural_truth(&experiment, &params);
    let ends: Vec<String> = (1..=16u64)
        .map(|seed| {
            let seed = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let (experiment, params) = with_start(&case, &truth, Some(seed));
            let outcome = rietveld(&experiment, &params, &Control::default()).unwrap();
            format!("{:?} {}", outcome.status, outcome.iterations)
        })
        .collect();
    println!("{ends:#?}");
    assert!(ends.iter().all(|end| end.starts_with("Converged")));
}

/// Without f′ and f″, |F|² of a reflection does not depend on the wavelength.
#[test]
fn emission_lines_add_up() {
    let mut setup = blank_setup(RIETVELD.cif);
    let mut params = braggfit_engine::initial_parameters(&setup).unwrap();
    for (name, value) in TRUTH {
        params.get_mut(name).unwrap().value = value;
    }
    params.get_mut("pattern/background/0").unwrap().value = 0.0;
    params.get_mut("pattern/background/1").unwrap().value = 0.0;
    let [first, second] = [Line::sharp(1.5406), Line::sharp(1.5444)];
    let mut pattern = |lines| {
        setup.lines = lines;
        braggfit_engine::calculate(&setup, &params)
            .unwrap()
            .calculated
    };
    let (alone, companion) = (pattern(vec![first]), pattern(vec![second]));
    let weighted = Line {
        weight: 0.5,
        ..second
    };
    let both = pattern(vec![first, weighted]);
    // Each pattern leaves out its own far tails, those below half of 1e-4 of its highest point.
    let left_out = 0.5e-4 * both.iter().copied().fold(0.0, f64::max);
    for ((a, c), sum) in alone.iter().zip(&companion).zip(&both) {
        assert!((a + 0.5 * c - sum).abs() <= left_out, "{a} {c} {sum}");
    }
}

fn esd(outcome: &Outcome, name: &str) -> f64 {
    let value = outcome.values.iter().find(|value| value.name == name);
    value.unwrap().esd.unwrap()
}

fn fitted(outcome: &Outcome, name: &str) -> f64 {
    outcome.params[name].value
}

fn form_factor() -> MagneticFormFactor {
    MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[0.4, 12.0], [0.35, 5.0], [0.27, 0.8]],
        constant: -0.02,
    }])
}

fn magnetic(wave: [f64; 3], operations: &[&str], site: &str, moment: [[f64; 3]; 2]) -> Magnetic {
    let [real, imaginary] = moment;
    Magnetic {
        nuclear: true,
        waves: vec![wave],
        operations: operations.iter().map(|o| o.to_string()).collect(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: site.into(),
            image: "x,y,z".into(),
            form_factor: form_factor(),
            multipoles: Vec::new(),
            moments: vec![FourierMoment { real, imaginary }],
            form: braggfit_engine::MomentForm::Components,
        }]),
    }
}

fn neutrons(setup: &mut Setup, lengths: &[(&str, f64)]) {
    setup.radiation = Radiation::Neutron;
    setup.phases[0].lengths = (lengths.iter())
        .map(|&(label, b)| (label.into(), [b, 0.0].into()))
        .collect();
}

/// The second fit takes the lines beyond the data that reach into it at the result, as the data
/// have them; at the start others are above the limit, which moves the background by 0.03.
fn twice(
    experiment: &Experiment,
    params: &Params,
    control: &Control,
) -> Result<Outcome, EngineError> {
    rietveld(
        experiment,
        &rietveld(experiment, params, control)?.params,
        control,
    )
}

/// k = 0 and an operation that reverses time.
const ANTIFERROMAGNET: Case = Case {
    prepare: |setup| {
        neutrons(setup, &[("Pb1", 9.4), ("S1", 2.8), ("O1", 5.8)]);
        let operations = ["-x+1/2,-y,z+1/2,-1", "-x,y+1/2,-z+1/2,1"];
        let moment = [[3.0, -2.0, 4.0], [0.0; 3]];
        setup.phases[0].magnetic = Some(magnetic([0.0; 3], &operations, "Pb1", moment));
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/z", 0.31),
        ("g/O1/y", 0.35),
        ("g/m/mx", 3.0),
        ("g/m/my", -2.0),
        ("g/m/mz", 4.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The density of the moment is not the same in all directions.
const MULTIPOLES: Case = Case {
    prepare: |setup| {
        (ANTIFERROMAGNET.prepare)(setup);
        let magnetic = setup.phases[0].magnetic.as_mut().unwrap();
        let Moments::Atoms(atoms) = &mut magnetic.moments else {
            unreachable!()
        };
        atoms[0].multipoles = vec![Multipole::Integral(RadialTerm {
            weight: 1.0,
            order: 2,
            gaussians: [[3.0, 18.0], [4.0, 7.0], [1.2, 2.6]],
            constant: 0.002,
        })];
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/z", 0.31),
        ("g/O1/y", 0.35),
        ("g/m/mx", 3.0),
        ("g/m/my", -2.0),
        ("g/m/mz", 4.0),
        ("g/m/multipole_2_0", 0.5),
        ("g/m/multipole_2_2+", -0.3),
        ("g/m/multipole_2_2-", 0.4),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// One electron in a mixture of d orbitals.
const ORBITALS: Case = Case {
    prepare: |setup| {
        (ANTIFERROMAGNET.prepare)(setup);
        let magnetic = setup.phases[0].magnetic.as_mut().unwrap();
        let Moments::Atoms(atoms) = &mut magnetic.moments else {
            unreachable!()
        };
        let coefficient = |m, real| OrbitalCoefficient {
            m,
            real,
            imaginary: None,
        };
        atoms[0].form_factor.curve = MagneticCurve::Orbitals(Box::new(Orbitals {
            degree: 2,
            radial: OrbitalRadial::Hydrogen {
                shell: 3,
                zeta: 4.0,
            },
            coefficients: vec![coefficient(0, 1.0), coefficient(2, 0.2)],
            s: None,
            axes: Some([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
        }));
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/z", 0.31),
        ("g/O1/y", 0.35),
        ("g/m/mx", 3.0),
        ("g/m/my", -2.0),
        ("g/m/mz", 4.0),
        ("g/m/zeta", 4.6),
        ("g/m/orbital_2+", 0.5),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

fn by_angles(setup: &mut Setup) {
    let magnetic = setup.phases[0].magnetic.as_mut().unwrap();
    let Moments::Atoms(atoms) = &mut magnetic.moments else {
        unreachable!()
    };
    atoms
        .iter_mut()
        .for_each(|atom| atom.form = braggfit_engine::MomentForm::Spherical);
}

/// The same crystal with its moment by size and angles.
const ANGLES: Case = Case {
    prepare: |setup| {
        (ANTIFERROMAGNET.prepare)(setup);
        by_angles(setup);
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/z", 0.31),
        ("g/O1/y", 0.35),
        ("g/m/size", 5.4),
        ("g/m/theta", 42.0),
        ("g/m/phi", -33.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// An elliptic helix across a general axis, whose two parts stay at right angles.
const ELLIPTIC: Case = Case {
    prepare: |setup| {
        (ANTIFERROMAGNET.prepare)(setup);
        let moment = [[3.0, -2.0, 4.0], [1.5, 2.25, 0.0]];
        let mut magnetic = magnetic(
            [0.0, 0.0, 0.31],
            &["-x1+1/2,-x2,x3+1/2,x4,1"],
            "Pb1",
            moment,
        );
        if let Moments::Atoms(atoms) = &mut magnetic.moments {
            atoms[0].form = braggfit_engine::MomentForm::Helix;
        }
        setup.phases[0].magnetic = Some(magnetic);
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/z", 0.31),
        ("g/m/size", 5.0),
        ("g/m/isize", 3.0),
        ("g/m/theta", 130.0),
        ("g/m/phi", 145.0),
        ("g/m/chi", 175.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Two atoms, one of a size that is known, with their moments in one plane through z.
const IN_ONE_PLANE: Case = Case {
    prepare: |setup| {
        (ANGLES.prepare)(setup);
        let Moments::Atoms(atoms) = &mut setup.phases[0].magnetic.as_mut().unwrap().moments else {
            unreachable!()
        };
        let mut second = atoms[0].clone();
        second.name = "n".into();
        second.site = "O1".into();
        second.moments[0].real = [-1.5, 1.0, 1.0];
        atoms.push(second);
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/m/size", 5.4),
        ("g/m/theta", 42.0),
        ("g/m/phi", -33.0),
        ("g/n/size", 2.0),
        ("g/n/theta", 65.0),
        ("g/n/phi", 147.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    free: |name| name != "g/m/size" && name != "g/n/phi",
    ties: &[("g/n/phi", "{g/m/phi} + 180")],
    ..RIETVELD
};

/// On an axis 3m that leaves the moment one direction.
const ON_AN_AXIS: Case = Case {
    cif: "tests/data/wurtzite.cif",
    prepare: |setup| {
        neutrons(setup, &[("Zn1", 5.7), ("O1", 5.8)]);
        let operations = ["x-y,x,z+1/2,-1", "-y,-x,z,-1"];
        let moment = [[0.0, 0.0, 3.5], [0.0; 3]];
        setup.phases[0].magnetic = Some(magnetic([0.0; 3], &operations, "Zn1", moment));
    },
    truth: &[
        ("g/scale", 1.0),
        ("g/a", 3.2511),
        ("g/c", 5.2012),
        ("g/O1/z", 0.382),
        ("g/m/mz", 3.5),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    method: twice,
    ..RIETVELD
};

/// k on the zone boundary, at a site whose threefold axis leaves one direction.
const DOUBLED: Case = Case {
    cif: "../../examples/LaB6.cif",
    prepare: |setup| {
        neutrons(setup, &[("La", 8.24), ("B", 6.65)]);
        let moment = [[2.0; 3], [0.0; 3]];
        setup.phases[0].magnetic = Some(magnetic([0.5; 3], &["z,x,y,1"], "La", moment));
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 4.1563),
        ("g/La/uiso", 0.0045),
        ("g/B/x", 0.198),
        ("g/m/mx", 2.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Magnetic lines with a width and a shift of their own.
const SMALL_DOMAINS: Case = Case {
    cif: "../../examples/LaB6.cif",
    prepare: |setup| {
        (DOUBLED.prepare)(setup);
        let term = MagneticLines::new(0, &setup.phases[0]).unwrap();
        setup.terms.push(Arc::new(term));
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 4.1563),
        ("g/La/uiso", 0.0045),
        ("g/B/x", 0.198),
        ("g/m/mx", 4.0),
        ("g/magnetic_W", 0.01),
        ("g/magnetic_X", 0.1),
        ("g/magnetic_shift", 0.01),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

const HELIX: Case = Case {
    cif: "../../examples/LaB6.cif",
    prepare: |setup| {
        neutrons(setup, &[("La", 8.24), ("B", 6.65)]);
        let moment = [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0]];
        let turn = ["-x2,x1,x3,x4+1/4,1"];
        setup.phases[0].magnetic = Some(magnetic([0.0, 0.0, 0.23], &turn, "La", moment));
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 4.1563),
        ("g/kz", 0.2312),
        ("g/La/uiso", 0.0045),
        ("g/B/x", 0.198),
        ("g/m/mx", 4.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    method: twice,
    ..RIETVELD
};

/// With satellites of the first order and few enough reflections for 64 fits.
fn wavy(setup: &mut Setup, occupancy: [f64; 2], position: Harmonic, moment: Option<Harmonic>) {
    setup.lines = vec![Line::sharp(2.0)];
    let operations = ["-x1,x2+1/2,-x3+1/2,-x4,1", "x1+1/2,-x2+1/2,-x3,-x4,1"];
    setup.phases[0].modulated = Some(Modulated {
        operations: operations.map(String::from).to_vec(),
        wave: [0.0, 0.0, 0.31],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: vec![ModulatedAtom {
            site: "Pb1".into(),
            occupancy: vec![occupancy],
            position: vec![position],
            displacement: Vec::new(),
            crenel: None,
            moment: moment.map(|wave| ModulatedMoment {
                form_factor: form_factor(),
                multipoles: Vec::new(),
                mean: [0.0; 3],
                waves: vec![wave],
            }),
        }],
    });
}

/// Position and moment of one atom along the same wave.
const MODULATED: Case = Case {
    prepare: |setup| {
        neutrons(setup, &[("Pb1", 9.4), ("S1", 2.8), ("O1", 5.8)]);
        let position = Harmonic {
            cosine: [0.01, 0.0, 0.0],
            sine: [0.02, 0.0, 0.0],
        };
        let moment = Harmonic {
            cosine: [3.0, 0.0, 0.0],
            sine: [0.0, -2.0, 0.0],
        };
        wavy(setup, [0.0; 2], position, Some(moment));
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/kz", 0.3112),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/x_c1", 0.01),
        ("g/Pb1/x_s1", 0.02),
        ("g/Pb1/mx_c1", 3.0),
        ("g/Pb1/my_s1", -2.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The moments of the wave with a density that is not the same in all directions.
const DENSE_WAVE: Case = Case {
    prepare: |setup| {
        (MODULATED.prepare)(setup);
        let modulated = setup.phases[0].modulated.as_mut().unwrap();
        let moment = modulated.atoms[0].moment.as_mut().unwrap();
        moment.multipoles = vec![Multipole::Integral(RadialTerm {
            weight: 1.0,
            order: 2,
            gaussians: [[3.0, 18.0], [4.0, 7.0], [1.2, 2.6]],
            constant: 0.002,
        })];
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/kz", 0.3112),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/x_c1", 0.01),
        ("g/Pb1/x_s1", 0.02),
        ("g/Pb1/mx_c1", 3.0),
        ("g/Pb1/my_s1", -2.0),
        ("g/Pb1/multipole_2_0", 0.5),
        ("g/Pb1/multipole_2_2+", -0.3),
        ("g/Pb1/multipole_2_2-", 0.4),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..MODULATED
};

fn short_ranged(setup: &mut Setup) {
    let term = SatelliteSize::new(0, &setup.phases[0]).unwrap();
    setup.terms.push(Arc::new(term));
}

/// A helix that keeps its phase over 500 Å.
const SHORT_HELIX: Case = Case {
    prepare: |setup| {
        (HELIX.prepare)(setup);
        short_ranged(setup);
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 4.1563),
        ("g/kz", 0.2312),
        ("g/La/uiso", 0.0045),
        ("g/B/x", 0.198),
        ("g/m/mx", 4.0),
        ("g/satellite_size1", 2.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..HELIX
};

const SHORT_WAVE: Case = Case {
    prepare: |setup| {
        (MODULATED.prepare)(setup);
        short_ranged(setup);
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/kz", 0.3112),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/x", 0.15),
        ("g/Pb1/x_c1", 0.01),
        ("g/Pb1/x_s1", 0.02),
        ("g/Pb1/mx_c1", 3.0),
        ("g/Pb1/my_s1", -2.0),
        ("g/satellite_size1", 2.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..MODULATED
};

/// Occupancy and position of one atom along the same wave.
const MODULATED_XRAY: Case = Case {
    prepare: |setup| {
        let position = Harmonic {
            cosine: [0.0; 3],
            sine: [0.0, 0.02, 0.01],
        };
        wavy(setup, [0.1, 0.05], position, None);
    },
    truth: &[
        ("g/scale", 1.0e-4),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/kz", 0.3112),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/z", 0.31),
        ("g/Pb1/occ_c1", 0.1),
        ("g/Pb1/occ_s1", 0.05),
        ("g/Pb1/y_s1", 0.02),
        ("g/Pb1/z_s1", 0.01),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// An atom that is there for a part of the wave alone, where it is shifted along a line.
const CRENEL: Case = Case {
    prepare: |setup| {
        wavy(setup, [0.0; 2], Harmonic::default(), None);
        let atom = &mut setup.phases[0].modulated.as_mut().unwrap().atoms[0];
        atom.occupancy.clear();
        atom.position.clear();
        atom.displacement = vec![DisplacementWave {
            cosine: vec![0.004],
            sine: vec![-0.003],
        }];
        atom.crenel = Some(Crenel {
            along: Vec::new(),
            centre: 0.3,
            width: 0.7,
            position: vec![[0.0, 0.02, 0.0]],
            displacement: Vec::new(),
        });
    },
    truth: &[
        ("g/scale", 1.0e-4),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/kz", 0.3112),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/uiso_c1", 0.004),
        ("g/Pb1/uiso_s1", -0.003),
        ("g/Pb1/crenel_centre", 0.3),
        ("g/Pb1/crenel_width", 0.7),
        ("g/Pb1/y_l1", 0.02),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// Coefficients of basis vectors on the four images of a general position.
const MODES: Case = Case {
    prepare: |setup| {
        neutrons(setup, &[("Pb1", 9.4), ("S1", 2.8), ("O1", 5.8)]);
        let mode = |along: [[f64; 3]; 4], real: f64| BasisVector {
            wave: 0,
            amplitudes: along.map(|image| image.map(|v| [v, 0.0])).to_vec(),
            domains: Vec::new(),
            real,
            imaginary: 0.0,
        };
        let images = [
            "x,y,z",
            "-x+1/2,-y,z+1/2",
            "-x,y+1/2,-z+1/2",
            "x+1/2,-y+1/2,-z",
        ];
        let c = [0.0, 0.0, 1.0];
        let down = [0.0, 0.0, -1.0];
        let a = [1.0, 0.0, 0.0];
        let back = [-1.0, 0.0, 0.0];
        setup.phases[0].magnetic = Some(Magnetic {
            nuclear: true,
            waves: vec![[0.0; 3]],
            operations: Vec::new(),
            moments: Moments::Modes(vec![MagneticSite {
                name: "m".into(),
                site: "Pb1".into(),
                images: images.map(String::from).to_vec(),
                form_factor: form_factor(),
                multipoles: Vec::new(),
                modes: vec![mode([c, down, c, down], 3.0), mode([a, a, back, back], 2.0)],
            }]),
        });
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 6.0021),
        ("g/b", 6.9987),
        ("g/c", 8.0013),
        ("g/Pb1/uiso", 0.012),
        ("g/Pb1/z", 0.31),
        ("g/m/c1", 3.0),
        ("g/m/c2", 2.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ..RIETVELD
};

/// The magnetic lines as a phase of their own, with the scale and the cell of the nuclear one.
const APART: Case = Case {
    cif: "../../examples/LaB6.cif",
    prepare: |setup| {
        (DOUBLED.prepare)(setup);
        let mut own = setup.phases[0].clone();
        own.name = "h".into();
        own.magnetic.as_mut().unwrap().nuclear = false;
        setup.phases[0].magnetic = None;
        setup.phases.push(own);
    },
    truth: &[
        ("g/scale", 1.0e-1),
        ("g/a", 4.1563),
        ("g/La/uiso", 0.0045),
        ("g/B/x", 0.198),
        ("h/m/mx", 2.0),
        ("pattern/W", 0.003),
        ("pattern/background/0", 80.0),
        ("pattern/background/1", -15.0),
    ],
    ties: &[
        ("h/scale", "{g/scale}"),
        ("h/a", "{g/a}"),
        ("h/La/uiso", "{g/La/uiso}"),
    ],
    ..RIETVELD
};

#[test]
fn antiferromagnet_recovers_the_truth() {
    recovers_the_truth(&ANTIFERROMAGNET);
}

#[test]
fn multipoles_of_a_moment_recover_the_truth() {
    recovers_the_truth(&MULTIPOLES);
}

#[test]
fn an_orbital_with_a_moment_recovers_the_truth() {
    recovers_the_truth(&ORBITALS);
}

#[test]
fn moment_on_an_axis_recovers_the_truth() {
    recovers_the_truth(&ON_AN_AXIS);
}

#[test]
fn zone_boundary_recovers_the_truth() {
    recovers_the_truth(&DOUBLED);
}

#[test]
fn widths_of_magnetic_lines_recovers_the_truth() {
    recovers_the_truth(&SMALL_DOMAINS);
}

#[test]
fn helix_recovers_the_truth() {
    recovers_the_truth(&HELIX);
}

#[test]
fn modulated_neutrons_recovers_the_truth() {
    recovers_the_truth(&MODULATED);
    recovers_the_truth(&DENSE_WAVE);
}

#[test]
fn widths_of_satellites_recover_the_truth() {
    recovers_the_truth(&SHORT_HELIX);
    recovers_the_truth(&SHORT_WAVE);
}

#[test]
fn modulated_xrays_recovers_the_truth() {
    recovers_the_truth(&MODULATED_XRAY);
}

#[test]
fn an_atom_in_a_part_of_the_wave_is_recovered() {
    recovers_the_truth(&CRENEL);
}

#[test]
fn modes_recovers_the_truth() {
    recovers_the_truth(&MODES);
}

#[test]
fn magnetic_phase_recovers_the_truth() {
    recovers_the_truth(&APART);
}

/// What the symmetry of the site leaves of the moment and of k.
#[test]
fn symmetry_leaves_the_free_components_of_a_moment() {
    let free = |case: &Case| {
        let mut setup = blank_setup(case.cif);
        (case.prepare)(&mut setup);
        let names = initial_parameters(&setup).unwrap().into_keys();
        let own = |name: &String| name.starts_with("g/m/") || name.starts_with("g/k");
        names.filter(own).collect::<Vec<_>>()
    };
    assert_eq!(free(&ANTIFERROMAGNET), ["g/m/mx", "g/m/my", "g/m/mz"]);
    assert_eq!(free(&ON_AN_AXIS), ["g/m/mz"]);
    assert_eq!(free(&DOUBLED), ["g/m/mx"]);
    // One of the two is the angle at which the helix starts, which no intensity depends on.
    assert_eq!(free(&HELIX), ["g/kz", "g/m/mx", "g/m/my"]);
    assert_eq!(free(&MODES), ["g/m/c1", "g/m/c2"]);
}

#[test]
fn antiferromagnet_pulls_are_standard_normal() {
    pulls_are_standard_normal(&ANTIFERROMAGNET, [0.446, 0.696, 1.328]);
}

#[test]
fn angles_of_a_moment_recover_the_truth() {
    recovers_the_truth(&ANGLES);
}

#[test]
fn an_elliptic_helix_recovers_the_truth() {
    recovers_the_truth(&ELLIPTIC);
}

#[test]
fn elliptic_helix_pulls_are_standard_normal() {
    pulls_are_standard_normal(&ELLIPTIC, [0.446, 0.696, 1.328]);
}

#[test]
fn angles_of_a_moment_pulls_are_standard_normal() {
    pulls_are_standard_normal(&ANGLES, [0.446, 0.696, 1.328]);
}

#[test]
fn a_known_size_and_moments_in_one_plane_recover_the_truth() {
    recovers_the_truth(&IN_ONE_PLANE);
}

/// φ of a moment along z, and both angles of one of size 0.
#[test]
fn an_angle_that_means_nothing_is_held_with_a_warning() {
    for (size, idle) in [(4.0, &["g/m/phi"][..]), (0.0, &["g/m/theta", "g/m/phi"])] {
        let mut setup = blank_setup(ANGLES.cif);
        (ANGLES.prepare)(&mut setup);
        let mut params = initial_parameters(&setup).unwrap();
        for (name, value) in [("size", size), ("theta", 0.0), ("phi", 25.0)] {
            params.get_mut(&format!("g/m/{name}")).unwrap().value = value;
        }
        params.get_mut("g/scale").unwrap().value = 0.1;
        params.get_mut("pattern/background/0").unwrap().value = 50.0;
        let mut experiment = Experiment::from(setup);
        let truth = (RIETVELD.pattern)(&experiment, &params);
        data(&mut experiment).intensity = truth;
        params.get_mut("g/scale").unwrap().value = 0.11;
        for name in ["g/scale", "pattern/background/0"].iter().chain(idle) {
            params.get_mut(*name).unwrap().state = State::Free {
                min: None,
                max: None,
            };
        }
        let outcome = rietveld(&experiment, &params, &Control::default()).unwrap();
        assert_eq!(
            outcome.status,
            Status::Converged,
            "{:?}",
            outcome.unresolved
        );
        assert!((fitted(&outcome, "g/scale") - 0.1).abs() < 1.0e-6);
        for name in idle {
            assert_eq!(fitted(&outcome, name), params[*name].value);
            let value = outcome.values.iter().find(|v| v.name == *name).unwrap();
            assert_eq!(value.esd, None);
            let told = |warning: &&String| warning.starts_with(&format!("{name} stays at"));
            assert_eq!(outcome.warnings.iter().filter(told).count(), 1);
        }
    }
}

/// Of a powder of a uniaxial crystal (Shirane, Acta Cryst. 12 (1959) 282).
#[test]
fn a_powder_does_not_tell_phi_in_a_uniaxial_crystal() {
    let mut setup = blank_setup(ON_AN_AXIS.cif);
    neutrons(&mut setup, &[("Zn1", 5.7), ("O1", 5.8)]);
    let moment = [[2.0, 0.5, 2.0], [0.0; 3]];
    setup.phases[0].magnetic = Some(magnetic([0.0; 3], &[], "Zn1", moment));
    by_angles(&mut setup);
    let mut params = initial_parameters(&setup).unwrap();
    params.get_mut("pattern/background/0").unwrap().value = 50.0;
    let mut experiment = Experiment::from(setup);
    let truth = (RIETVELD.pattern)(&experiment, &params);
    data(&mut experiment).intensity = truth;
    for name in ["g/scale", "g/m/theta", "g/m/phi"] {
        params.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    params.get_mut("g/scale").unwrap().value *= 1.05;
    let outcome = rietveld(&experiment, &params, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    let held = format!("{:?}", outcome.warnings);
    assert!(held.contains("g/m/phi is held at"), "{held}");
    let esd = |name: &str| outcome.values.iter().find(|v| v.name == name).unwrap().esd;
    assert_eq!(esd("g/m/phi"), None);
    assert!(esd("g/m/theta").is_some());
}

#[test]
fn moment_on_an_axis_pulls_are_standard_normal() {
    pulls_are_standard_normal(&ON_AN_AXIS, [0.427, 0.708, 1.313]);
}

#[test]
fn zone_boundary_pulls_are_standard_normal() {
    pulls_are_standard_normal(&DOUBLED, [0.427, 0.708, 1.313]);
}

#[test]
fn widths_of_magnetic_lines_pulls_are_standard_normal() {
    pulls_are_standard_normal(&SMALL_DOMAINS, [0.438, 0.701, 1.322]);
}

#[test]
fn helix_pulls_are_standard_normal() {
    pulls_are_standard_normal(&HELIX, [0.432, 0.705, 1.316]);
}

#[test]
fn modulated_neutron_pulls_are_standard_normal() {
    pulls_are_standard_normal(&MODULATED, [0.446, 0.696, 1.328]);
}

#[test]
fn widths_of_magnetic_satellites_pulls_are_standard_normal() {
    pulls_are_standard_normal(&SHORT_HELIX, [0.435, 0.703, 1.319]);
}

#[test]
fn widths_of_modulated_satellites_pulls_are_standard_normal() {
    pulls_are_standard_normal(&SHORT_WAVE, [0.448, 0.694, 1.330]);
}

#[test]
fn modulated_xray_pulls_are_standard_normal() {
    pulls_are_standard_normal(&MODULATED_XRAY, [0.446, 0.696, 1.328]);
}

#[test]
fn mode_pulls_are_standard_normal() {
    pulls_are_standard_normal(&MODES, [0.438, 0.701, 1.322]);
}

#[test]
fn magnetic_phase_pulls_are_standard_normal() {
    pulls_are_standard_normal(&APART, [0.427, 0.708, 1.313]);
}

/// The cell moves reflections across the end of the data, so that the fit is repeated.
#[test]
fn iterations_of_a_repeated_fit_count_together() {
    let case = Case {
        cif: "../../examples/LaB6.cif",
        truth: &[
            ("g/scale", 1.0e-4),
            ("g/a", 4.1563),
            ("pattern/W", 0.003),
            ("pattern/background/0", 80.0),
        ],
        ..RIETVELD
    };
    let (experiment, truth) = at_the_truth(&case);
    let (experiment, start) = with_start(&case, &(case.pattern)(&experiment, &truth), None);
    let whole = rietveld(&experiment, &start, &Control::default()).unwrap();
    let rest = rietveld(&experiment, &whole.params, &Control::default()).unwrap();
    println!("{} then {}", whole.iterations, rest.iterations);
    assert!(whole.iterations > rest.iterations + 2);
}

fn mixed(share: [f64; 2], start: [f64; 2], refined: bool) -> Outcome {
    let truth = [
        ("g/scale", 1.0e-3),
        ("g/a", 4.1569),
        ("pattern/W", 0.003),
        ("pattern/eta", share[0]),
        ("pattern/eta_slope", share[1]),
        ("pattern/background/0", 80.0),
    ];
    let case = Case {
        cif: "../../examples/LaB6.cif",
        prepare: |setup| {
            let eta = [0.5, 0.0];
            setup.shape = Some(PeakShape::Symmetric(Symmetric::PseudoVoigt { eta }, None));
        },
        truth: Vec::from(truth).leak(),
        ..RIETVELD
    };
    let (experiment, params) = at_the_truth(&case);
    let (experiment, mut params) =
        with_start(&case, &(case.pattern)(&experiment, &params), Some(7));
    for (name, value) in ["pattern/eta", "pattern/eta_slope"].into_iter().zip(start) {
        let param = params.get_mut(name).unwrap();
        param.value = value;
        if !refined {
            param.state = State::Fixed;
        }
    }
    rietveld(&experiment, &params, &Control::default()).unwrap()
}

/// Folded with an instrument, a share outside a mixture means nothing: the fit ends at its limit.
#[test]
fn a_share_folded_with_an_instrument_stays_within_a_mixture() {
    let case = Case {
        cif: "../../examples/LaB6.cif",
        prepare: |setup| {
            let split = Split {
                eta: [0.5, 0.0],
                eta_right: [0.5, 0.0],
                wider: [0.0; 3],
            };
            setup.shape = Some(PeakShape::Split(split));
        },
        truth: &[
            ("g/scale", 1.0e-3),
            ("g/a", 4.1569),
            ("pattern/W", 0.003),
            ("pattern/eta", 1.0),
            ("pattern/eta_right", 0.5),
            ("pattern/background/0", 80.0),
        ],
        ..RIETVELD
    };
    let (mut experiment, params) = at_the_truth(&case);
    let data = (case.pattern)(&experiment, &params);
    let (from, mut start) = with_start(&case, &data, Some(7));
    experiment = from;
    start.get_mut("pattern/eta").unwrap().value = 0.7;
    let setup = &mut experiment.patterns[0].setup;
    let Some(PeakShape::Split(split)) = setup.shape else {
        unreachable!()
    };
    // The data have none of this Gaussian width, so the share would rise past 1.
    let voigt = VoigtWidths {
        u: 0.0,
        v: 0.0,
        w: 1.0e-3,
        x: 0.0,
        y: 0.0,
    };
    let voigt = InstrumentWidths::Angles(voigt);
    setup.shape = Some(PeakShape::Folded(Folded::Split(split, voigt)));
    let outcome = rietveld(&experiment, &start, &Control::default()).unwrap();
    let eta = fitted(&outcome, "pattern/eta");
    assert!(
        (0.999..=1.0 + 1.0e-9).contains(&eta),
        "{eta} {:?}",
        outcome.warnings
    );

    let mut beyond = start;
    beyond.get_mut("pattern/eta").unwrap().value = 1.2;
    let refused = rietveld(&experiment, &beyond, &Control::default()).unwrap_err();
    assert!(
        refused.to_string().contains("pattern/eta is above 1"),
        "{refused}"
    );
}

/// Peaks with a tail that the shape does not have: with a share far from 0 to 1, χ² has minima
/// of its own, about 1 % above the lowest here.
#[test]
fn a_share_far_outside_a_mixture_does_not_keep_the_fit_there() {
    let tailed = Case {
        cif: "../../examples/LaB6.cif",
        prepare: |setup| setup.axial = Some([0.02, 0.02]),
        truth: &[
            ("g/scale", 1.0e-3),
            ("g/a", 4.1569),
            ("pattern/W", 3.0e-4),
            ("pattern/S_L", 0.06),
            ("pattern/background/0", 80.0),
        ],
        ..RIETVELD
    };
    let (experiment, params) = at_the_truth(&tailed);
    let measured = structural_truth(&experiment, &params);
    let case = Case {
        prepare: |setup| {
            let eta = [0.5, 0.0];
            setup.shape = Some(PeakShape::Symmetric(Symmetric::PseudoVoigt { eta }, None));
        },
        truth: &[
            ("g/scale", 1.0e-3),
            ("g/a", 4.1569),
            ("pattern/U", 0.0),
            ("pattern/V", 0.0),
            ("pattern/W", 3.0e-4),
            ("pattern/eta", 0.1),
            ("pattern/eta_slope", 0.0),
            ("pattern/background/0", 80.0),
        ],
        ..tailed
    };
    let ends = [[0.3, 0.0], [0.0, 0.04], [5.0, 0.0], [0.9, 0.01]].map(|share| {
        let (experiment, mut params) = with_start(&case, &measured, Some(7));
        let start = [("pattern/U", 0.0), ("pattern/V", 0.0)];
        let share = [("pattern/eta", share[0]), ("pattern/eta_slope", share[1])];
        for (name, value) in start.into_iter().chain(share) {
            params.get_mut(name).unwrap().value = value;
        }
        let outcome = rietveld(&experiment, &params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        outcome.factors.chi2
    });
    println!("{ends:?}");
    assert!(ends.iter().all(|end| (end / ends[0] - 1.0).abs() < 1.0e-4));
}

#[test]
fn a_share_that_the_data_put_outside_a_mixture_is_found_and_told() {
    let outcome = mixed([0.9, 0.004], [0.2, 0.0], true);
    let found = ["pattern/eta", "pattern/eta_slope"].map(|name| fitted(&outcome, name));
    println!("{found:?} {:?}", outcome.warnings);
    assert!((found[0] - 0.9).abs() < 0.03 && (found[1] - 0.004).abs() < 5.0e-4);
    assert!(
        outcome
            .warnings
            .iter()
            .any(|w| w.contains("pattern/eta is above 1"))
    );

    let held = mixed([0.1, 0.004], [2.0, 0.0], false);
    assert!(
        held.warnings
            .iter()
            .any(|w| w.contains("pattern/eta is above 1"))
    );
}
