//! The widths of an instrument from the peaks of a pattern.

use std::path::Path;
use std::sync::Arc;

use hrpd_engine::{
    Bank, Line, PulseShape, Radiation, Sampling, Setup, TimeOfFlight, Weighting, back_to_back,
};
use hrpd_index::Peak;
use hrpd_index::flight::{self, LAW as OF_TIMES};
use hrpd_index::resolution::Law;
use hrpd_io::Pattern;
use hrpd_project::create::{Instrument, Widths};
use hrpd_project::instrument::Given;
use hrpd_project::resolution::{Asked, Constant, Fit, Resolution, file_of_pattern};
use hrpd_project::{Author, Caller, Command, Project, Snapshot};

const LAW: [f64; 3] = [6.0e-4, -3.0e-4, 9.0e-4];
const USER: Caller = Caller {
    author: Author::Human,
    base: None,
};

fn variance(two_theta: f64) -> f64 {
    let tan = (0.5 * two_theta).to_radians().tan();
    (LAW[0] * tan + LAW[1]) * tan + LAW[2]
}

fn level(data: Pattern) -> Project {
    Project::new(Setup {
        data: Arc::new(data),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.5406)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: Vec::new(),
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 5,
        terms: Vec::new(),
    })
    .unwrap()
}

/// Gaussian peaks with a law of their widths on a level, and their list.
fn measured() -> Project {
    let two_theta: Vec<f64> = (0..11_000).map(|i| 12.0 + 0.01 * f64::from(i)).collect();
    let count = |at: &f64| {
        let peak = |i: i32| {
            let place = 17.0 + 6.1 * f64::from(i);
            4000.0 * (-0.5 * (at - place).powi(2) / variance(place)).exp()
        };
        100.0 + (0..17).map(peak).sum::<f64>()
    };
    let project = level(Pattern {
        intensity: two_theta.iter().map(count).collect(),
        two_theta,
        sigma: None,
    });
    let find = Command::FindPeaks {
        pattern: name(&project.snapshot()),
        search: hrpd_index::Search::default(),
    };
    project.change(USER, vec![find]).unwrap();
    project
}

fn name(snapshot: &Snapshot) -> String {
    snapshot.experiment.patterns[0].name.clone()
}

fn law_of(found: &Resolution) -> Law {
    match &found.fit {
        Fit::Angles { found, .. } => found.law,
        Fit::Times { .. } => panic!("times"),
    }
}

fn gaussian(snapshot: &Snapshot) -> Asked {
    let mut asked = Asked::of(snapshot, &name(snapshot));
    asked.constants[3..].fill(Constant::Held(Some(0.0)));
    asked
}

#[test]
fn the_law_comes_from_the_list_and_goes_to_the_pattern() {
    let project = measured();
    let before = project.snapshot();
    let pattern = name(&before);
    let found = gaussian(&before).run(&before).unwrap();
    assert_eq!(found.fit.peaks().len(), 17);
    for at in [20.0, 60.0, 110.0] {
        let fwhm = (8.0 * 2f64.ln() * variance(at)).sqrt();
        let own = law_of(&found).fwhm(at).unwrap();
        assert!((own / fwhm - 1.0).abs() < 2e-3, "{own} for {fwhm} at {at}");
    }
    assert_eq!(project.snapshot().revision, before.revision);

    let commands = found.commands(&before).unwrap();
    project.change(USER, commands).unwrap();
    let after = project.snapshot();
    for (letter, value) in ["U", "V", "W", "X", "Y"].iter().zip(law_of(&found).widths) {
        let own = after.params.get(&format!("{pattern}/{letter}")).unwrap();
        assert!((own.value - value).abs() < 1e-12, "{letter}");
    }
}

#[test]
fn the_files_have_the_same_widths() {
    let project = measured();
    let snapshot = project.snapshot();
    let found = gaussian(&snapshot).run(&snapshot).unwrap();
    let json = found.file(Path::new("w.json")).unwrap();
    let instrument: Instrument = serde_json::from_str(&json).unwrap();
    assert_eq!(Some(&instrument), found.instrument().as_ref());
    assert_eq!(instrument.widths, Some(Widths::from(law_of(&found).widths)));
    let form = hrpd_io::Form::Law(hrpd_io::Law::Tangent);
    let irf = hrpd_io::Irf::parse(&found.file(Path::new("w.IRF")).unwrap(), form).unwrap();
    for at in [20.0, 60.0, 110.0] {
        let [square, lorentz] = irf.banks[0].widths(false, at).unwrap();
        let own = law_of(&found).fwhm(at).unwrap();
        assert!(
            (square.sqrt() / own - 1.0).abs() < 1e-4,
            "{square} for {own}"
        );
        assert_eq!(lorentz, 0.0);
    }
    assert!(found.file(Path::new("w.txt")).is_err());
}

#[test]
fn a_resolution_file_of_the_pattern_gives_way() {
    let project = measured();
    let snapshot = project.snapshot();
    let pattern = name(&snapshot);
    let found = gaussian(&snapshot).run(&snapshot).unwrap();
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("resolution");
    std::fs::create_dir_all(&folder).unwrap();
    let path = folder.join("own.irf");
    std::fs::write(&path, found.file(&path).unwrap()).unwrap();
    let load = Command::LoadResolution {
        pattern: pattern.clone(),
        path,
        res: 1,
        bank: 0,
        wavelengths: None,
    };
    project.change(USER, vec![load]).unwrap();
    let snapshot = project.snapshot();
    assert_eq!(snapshot.experiment.patterns[0].setup.terms.len(), 1);
    let mut asked = gaussian(&snapshot);
    asked.constants[1] = Constant::Held(None);
    let refused = asked.run(&snapshot).unwrap_err();
    assert!(refused.contains("free V or give"), "{refused}");
    let again = gaussian(&snapshot).run(&snapshot).unwrap();
    project
        .change(USER, again.commands(&snapshot).unwrap())
        .unwrap();
    assert!(
        project.snapshot().experiment.patterns[0]
            .setup
            .terms
            .is_empty()
    );
}

#[test]
fn a_pattern_gives_its_widths_to_a_file() {
    let project = measured();
    let snapshot = project.snapshot();
    let pattern = name(&snapshot);
    let found = gaussian(&snapshot).run(&snapshot).unwrap();
    let commands = found.commands(&snapshot).unwrap();
    project.change(USER, commands).unwrap();
    let own = |file: &str| {
        let form = hrpd_io::Form::Law(hrpd_io::Law::Tangent);
        let irf = hrpd_io::Irf::parse(file, form).unwrap();
        [20.0, 60.0, 110.0].map(|at| irf.banks[0].widths(false, at).unwrap())
    };
    let file = file_of_pattern(&project.snapshot(), &pattern).unwrap();
    assert_eq!(own(&file), own(&found.file(Path::new("w.irf")).unwrap()));

    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("of-pattern.irf");
    std::fs::write(&path, file).unwrap();
    let load = Command::LoadResolution {
        pattern: pattern.clone(),
        path,
        res: 1,
        bank: 0,
        wavelengths: None,
    };
    project.change(USER, vec![load]).unwrap();
    let refused = file_of_pattern(&project.snapshot(), &pattern).unwrap_err();
    assert!(refused.contains("already come from"), "{refused}");
}

#[test]
fn without_a_list_there_is_nothing_to_fit() {
    let project = level(Pattern {
        two_theta: vec![10.0, 11.0, 12.0],
        intensity: vec![1.0; 3],
        sigma: None,
    });
    let snapshot = project.snapshot();
    let refused = gaussian(&snapshot).run(&snapshot).unwrap_err();
    assert!(refused.contains("find them first"), "{refused}");
}

const DIF_C: f64 = 5000.0;

/// The constants that are not 0.
const TRUE: [(&str, f64); 6] = [
    ("sigma1", 60.0),
    ("sigma2", 8.0),
    ("gamma1", 4.0),
    ("alpha1", 0.25),
    ("beta0", 0.04),
    ("beta1", 0.03),
];

fn true_values() -> [f64; OF_TIMES.len()] {
    OF_TIMES.map(|(name, ..)| {
        let own = TRUE.iter().find(|own| own.0 == name);
        own.map_or(0.0, |own| own.1)
    })
}

fn d_of(n: i32) -> f64 {
    0.9 * 1.09f64.powi(n)
}

/// A pattern of times with 16 peaks, whose variance is that of the law times `wide(n)`, and
/// their list.
fn times(pulse: PulseShape, wide: impl Fn(i32) -> f64) -> Project {
    let two_theta: Vec<f64> = (0..3800).map(|i| 4000.0 * 1.0004f64.powi(i)).collect();
    let mut seed = 5u64;
    let mut normal = || {
        let mut even = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let far = (-2.0 * (1.0 - even()).ln()).sqrt();
        far * (std::f64::consts::TAU * even()).cos()
    };
    let peaks: Vec<_> = (0..16)
        .map(|n| {
            let [variance, gamma, rise, fall] = flight::parts(&true_values(), d_of(n));
            // The peak is the sum of the Gaussian ones and the Lorentzian of the same FWHM.
            let own = [variance * wide(n), gamma];
            (DIF_C * d_of(n), own, [rise, fall])
        })
        .collect();
    let mut count = |at: &f64| {
        let of = |(place, [variance, gamma], tails): &(f64, [f64; 2], [f64; 2])| {
            let widths = hrpd_index::resolution::voigt(*variance, *gamma);
            60_000.0 * back_to_back(at - place, widths, *tails)[0]
        };
        let own = 150.0 + peaks.iter().map(of).sum::<f64>();
        own + own.sqrt() * normal()
    };
    let intensity = two_theta.iter().map(&mut count).collect();
    let angles = level(Pattern {
        two_theta,
        intensity,
        sigma: None,
    });
    let mut setup = angles.snapshot().experiment.patterns[0].setup.clone();
    setup.radiation = Radiation::Neutron;
    let bank = Bank::new(&TimeOfFlight::new(90.0, DIF_C, pulse)).unwrap();
    setup.terms = vec![Arc::new(bank)];
    let project = Project::new(setup).unwrap();
    let find = Command::FindPeaks {
        pattern: name(&project.snapshot()),
        search: hrpd_index::Search::default(),
    };
    project.change(USER, vec![find]).unwrap();
    project
}

#[test]
fn the_law_over_times_is_that_of_the_model() {
    let values: [f64; OF_TIMES.len()] = std::array::from_fn(|i| 0.3 + 0.1 * i as f64);
    let spec = TimeOfFlight::new(90.0, DIF_C, PulseShape::BackToBack);
    let bank = Bank::new(&spec).unwrap();
    let own = |name: &str| {
        let at = OF_TIMES.iter().position(|own| own.0 == name);
        at.map(|i| values[i])
    };
    for d in [0.7, 1.9] {
        let model = bank.instrumental(d, own).unwrap();
        for (a, b) in flight::parts(&values, d).iter().zip(model) {
            assert!((a / b - 1.0).abs() < 1e-9, "{a} {b}");
        }
    }
}

/// With the constants free that the peaks have.
fn of_true(snapshot: &Snapshot) -> Asked {
    let mut asked = Asked::of(snapshot, &name(snapshot));
    for (i, (own, ..)) in OF_TIMES.iter().enumerate() {
        let free = TRUE.iter().any(|(name, _)| name == own);
        asked.constants[i] = match free {
            true => Constant::Free,
            false => Constant::Held(Some(0.0)),
        };
    }
    asked
}

#[test]
fn the_law_over_times_comes_from_the_list_and_goes_to_the_pattern() {
    let project = times(PulseShape::BackToBack, |_| 1.0);
    let before = project.snapshot();
    let asked = of_true(&before);
    let found = asked.run(&before).unwrap();
    assert_eq!(found.fit.peaks().len(), 16);
    let (_, chi2, _) = found.fit.quality();
    assert!((0.85..1.15).contains(&chi2), "{chi2}");
    let constants = found.fit.constants();
    for ((name, value, esd), real) in constants.iter().zip(true_values()) {
        assert!(
            (value - real).abs() <= 4.0 * esd,
            "{name} {value} {esd} {real}"
        );
    }
    for (n, peak) in found.fit.peaks().iter().enumerate() {
        let off = peak.at - DIF_C * d_of(n as i32);
        assert!(off.abs() < 4.5 * peak.at_esd, "{n} {off} {}", peak.at_esd);
    }

    let commands = found.commands(&before).unwrap();
    project.change(USER, commands).unwrap();
    let after = project.snapshot();
    for (own, value, _) in &constants {
        let set = after.params[&format!("{}/{own}", name(&after))].value;
        assert_eq!(set, *value, "{own}");
    }
    assert_eq!(found.irf(), file_of_pattern(&after, &name(&after)).unwrap());
    let refused = found.file(Path::new("w.json")).unwrap_err();
    assert!(refused.contains(".irf"), "{refused}");
}

#[test]
fn the_only_pattern_takes_the_law_under_a_name_of_its_own() {
    let project = times(PulseShape::BackToBack, |_| 1.0);
    let mut experiment = (*project.snapshot().experiment).clone();
    experiment.patterns[0].name = "bank1".into();
    let project = Project::new(experiment).unwrap();
    let find = Command::FindPeaks {
        pattern: "bank1".into(),
        search: hrpd_index::Search::default(),
    };
    project.change(USER, vec![find]).unwrap();
    let before = project.snapshot();
    let found = of_true(&before).run(&before).unwrap();
    project
        .change(USER, found.commands(&before).unwrap())
        .unwrap();
    let after = project.snapshot();
    for (own, value, _) in found.fit.constants() {
        assert_eq!(after.params[&format!("pattern/{own}")].value, value);
    }
}

#[test]
fn the_only_pattern_takes_a_file_under_a_name_of_its_own() {
    let mut experiment = (*measured().snapshot().experiment).clone();
    experiment.patterns[0].name = "lab".into();
    let project = Project::new(experiment).unwrap();
    let given = Given {
        instrument: Instrument {
            zero: Some(0.0123),
            ..Instrument::default()
        },
        ..Given::default()
    };
    let commands = given.commands(&project.snapshot(), "lab").unwrap();
    project.change(USER, commands).unwrap();
    assert_eq!(project.snapshot().params["pattern/zero"].value, 0.0123);
}

#[test]
fn a_peak_over_times_can_have_widths_of_its_own() {
    let project = times(PulseShape::BackToBack, |n| if n == 7 { 3.0 } else { 1.0 });
    let before = project.snapshot();
    let mut asked = of_true(&before);
    asked.own = [true, false, false, false];
    let found = asked.run(&before).unwrap();
    let shapes = found.fit.shapes();
    let real = 3.0 * flight::parts(&true_values(), d_of(7))[0];
    let own = &shapes[7];
    assert!(
        (own.parts[0] / real - 1.0).abs() < 0.15,
        "{own:?} for {real}"
    );
    assert!(own.esds[0] > 0.0 && own.esds[1] == 0.0, "{own:?}");
    assert!(shapes[6].parts[0] < 0.6 * own.parts[0]);

    project
        .change(USER, found.commands(&before).unwrap())
        .unwrap();
    let after = project.snapshot();
    let setup = &after.experiment.patterns[0].setup;
    let bank = Bank::of(setup).unwrap().unwrap();
    let value = |own: &str| Some(after.params.get(&format!("{}/{own}", name(&after)))?.value);
    for own in shapes {
        let model = bank.instrumental(own.spacing, value).unwrap();
        for (a, b) in own.parts.iter().zip(model) {
            assert!((a - b).abs() < 1e-4 * a.abs() + 1e-6, "{own:?} {model:?}");
        }
    }
    // The next fit starts without that file.
    let again = Asked::of(&after, &name(&after)).run(&after).unwrap();
    project
        .change(USER, again.commands(&after).unwrap())
        .unwrap();
    let terms = &project.snapshot().experiment.patterns[0].setup.terms;
    assert_eq!(terms.len(), 1);
}

#[test]
fn a_law_over_times_needs_the_pulse_and_enough_peaks() {
    let project = times(PulseShape::IkedaCarpenter, |_| 1.0);
    let snapshot = project.snapshot();
    let refused = Asked::of(&snapshot, &name(&snapshot)).run(&snapshot);
    let refused = refused.unwrap_err();
    assert!(refused.contains("back_to_back"), "{refused}");

    let start = flight::Start {
        values: true_values(),
        free: [true; OF_TIMES.len()],
        own: [false; 4],
        place_error: 0.0,
    };
    let peak = |at: f64| Peak {
        at,
        fwhm: 30.0,
        area: 1.0,
        ..Peak::default()
    };
    let data = &snapshot.experiment.patterns[0].setup.data;
    let data = hrpd_index::Data {
        places: &data.two_theta,
        counts: &data.intensity,
        errors: None,
    };
    let peaks = [6000.0, 9000.0].map(peak);
    let refused = flight::law(&data, back_to_back, &|at| at / DIF_C, &peaks, &start);
    let refused = refused.unwrap_err().to_string();
    assert!(refused.contains("as many peaks"), "{refused}");
}
