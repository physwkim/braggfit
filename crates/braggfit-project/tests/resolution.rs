//! The widths of an instrument from the peaks of a pattern.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::sync::Arc;

use braggfit_engine::{
    Bank, Line, PulseShape, Radiation, Sampling, Setup, TimeOfFlight, Weighting, erfc, pulsed,
};
use braggfit_index::Peak;
use braggfit_index::flight::{self, Kind, Pulse};
use braggfit_index::resolution::Law;
use braggfit_io::Pattern;
use braggfit_project::create::{Instrument, Widths};
use braggfit_project::instrument::Given;
use braggfit_project::resolution::{Asked, Constant, Fit, Resolution, file_of_pattern};
use braggfit_project::{Author, Caller, Command, Project, Snapshot};

const LAW: [f64; 3] = [6.0e-4, -3.0e-4, 9.0e-4];
const USER: Caller = Caller {
    author: Author::Human,
    base: None,
    threads: 0,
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
        search: braggfit_index::Search::default(),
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
    let form = braggfit_io::Form::Law(braggfit_io::Law::Tangent);
    let irf = braggfit_io::Irf::parse(&found.file(Path::new("w.IRF")).unwrap(), form).unwrap();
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
    let folder = scratch::folder().join("resolution");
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
        let form = braggfit_io::Form::Law(braggfit_io::Law::Tangent);
        let irf = braggfit_io::Irf::parse(file, form).unwrap();
        [20.0, 60.0, 110.0].map(|at| irf.banks[0].widths(false, at).unwrap())
    };
    let file = file_of_pattern(&project.snapshot(), &pattern).unwrap();
    assert_eq!(own(&file), own(&found.file(Path::new("w.irf")).unwrap()));

    let path = scratch::folder().join("of-pattern.irf");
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

const WIDTHS: [(&str, f64); 3] = [("sigma1", 60.0), ("sigma2", 8.0), ("gamma1", 4.0)];
const CARPENTER: [(&str, f64); 4] = [
    ("alpha0", 1.5),
    ("alpha1", 2.5),
    ("beta0", 25.0),
    ("kappa", 40.0),
];
const CROSSOVER: [(&str, f64); 6] = [
    ("alpha1_e", 3.0),
    ("alpha0_t", 6.0),
    ("beta1_e", 12.0),
    ("beta0_t", 28.0),
    ("crossover", 0.6),
    ("crossover_width", 3.0),
];

fn of(pulse: PulseShape) -> (Kind, Vec<(&'static str, f64)>) {
    let with = |own: &[(&'static str, f64)]| WIDTHS.iter().chain(own).copied().collect();
    match pulse {
        PulseShape::BackToBack => (Kind::BackToBack, TRUE.to_vec()),
        PulseShape::IkedaCarpenter => (Kind::IkedaCarpenter, with(&CARPENTER)),
        PulseShape::Crossover => (Kind::Crossover, with(&CROSSOVER)),
        PulseShape::Symmetric => (Kind::Symmetric, with(&[])),
    }
}

fn values_of(pulse: PulseShape) -> Vec<f64> {
    let (kind, real) = of(pulse);
    let value = |own: &flight::Term| {
        let own = real.iter().find(|real| real.0 == own.name);
        own.map_or(0.0, |own| own.1)
    };
    kind.law().iter().map(value).collect()
}

/// At 90°.
fn drawn(pulse: PulseShape) -> Pulse {
    Pulse {
        kind: of(pulse).0,
        draw: |kind, x, widths, tails| {
            let shape = match kind {
                Kind::BackToBack => PulseShape::BackToBack,
                Kind::IkedaCarpenter => PulseShape::IkedaCarpenter,
                Kind::Crossover => PulseShape::Crossover,
                Kind::Symmetric => PulseShape::Symmetric,
            };
            pulsed(shape, x, widths, tails)
        },
        erfc,
        wavelength: 2.0f64.sqrt(),
    }
}

fn true_values() -> Vec<f64> {
    values_of(PulseShape::BackToBack)
}

fn parts(d: f64) -> flight::Parts {
    drawn(PulseShape::BackToBack).parts(&true_values(), d)
}

/// The parts with the rates of rise and fall, as the engine tells them.
fn rates(pulse: PulseShape, values: &[f64], d: f64) -> [f64; 5] {
    let [variance, gamma, rise, fall, kappa] = drawn(pulse).parts(values, d);
    let share = (-81.799 / (kappa * 2.0 * d * d)).exp();
    match pulse {
        PulseShape::BackToBack => [variance, gamma, rise, fall, 0.0],
        PulseShape::IkedaCarpenter => [variance, gamma, 1.0 / rise, 1.0 / fall, share],
        PulseShape::Crossover => [variance, gamma, 1.0 / rise, 1.0 / fall, 0.0],
        PulseShape::Symmetric => [variance, gamma, 0.0, 0.0, 0.0],
    }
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
            let [variance, gamma, tails @ ..] = rates(pulse, &values_of(pulse), d_of(n));
            // The peak is the sum of the Gaussian ones and the Lorentzian of the same FWHM.
            let own = [variance * wide(n), gamma];
            (DIF_C * d_of(n), own, tails)
        })
        .collect();
    let mut count = |at: &f64| {
        let of = |(place, [variance, gamma], tails): &(f64, [f64; 2], [f64; 3])| {
            let widths = braggfit_index::resolution::voigt(*variance, *gamma);
            60_000.0 * pulsed(pulse, at - place, widths, *tails)[0]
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
    if pulse == PulseShape::Crossover {
        let set = [
            ("difC_e", DIF_C),
            ("crossover", 0.6),
            ("crossover_width", 3.0),
        ];
        let set = set.map(|(own, value)| Command::Set {
            name: format!("{}/{own}", name(&project.snapshot())),
            value,
        });
        project.change(USER, set.to_vec()).unwrap();
    }
    let find = Command::FindPeaks {
        pattern: name(&project.snapshot()),
        search: braggfit_index::Search::default(),
    };
    project.change(USER, vec![find]).unwrap();
    project
}

#[test]
fn the_law_over_times_is_that_of_the_model() {
    for pulse in ALL {
        let law = of(pulse).0.law();
        let value = |i: usize| f64::from(u8::from(law[i].of_pattern)) * (0.3 + 0.1 * i as f64);
        let values: Vec<f64> = (0..law.len()).map(value).collect();
        let bank = Bank::new(&TimeOfFlight::new(90.0, DIF_C, pulse)).unwrap();
        let own = |name: &str| {
            let at = law.iter().position(|own| own.name == name);
            at.map(|i| values[i])
        };
        for d in [0.7, 1.9] {
            let model = bank.instrumental(d, own).unwrap();
            for (a, b) in rates(pulse, &values, d).iter().zip(model) {
                assert!((a - b).abs() <= 1e-9 * b.abs(), "{pulse:?} {a} {b}");
            }
        }
    }
}

const ALL: [PulseShape; 4] = [
    PulseShape::BackToBack,
    PulseShape::IkedaCarpenter,
    PulseShape::Crossover,
    PulseShape::Symmetric,
];

/// With the constants free that the peaks have.
fn of_true(snapshot: &Snapshot) -> Asked {
    of_pulse(snapshot, PulseShape::BackToBack)
}

fn of_pulse(snapshot: &Snapshot, pulse: PulseShape) -> Asked {
    let mut asked = Asked::of(snapshot, &name(snapshot));
    let (kind, real) = of(pulse);
    for (i, own) in kind.law().iter().enumerate() {
        asked.constants[i] = match real.iter().any(|(name, _)| *name == own.name) {
            _ if own.part.is_none() => Constant::Held(None),
            true => Constant::Free,
            false => Constant::Held(Some(0.0)),
        };
    }
    asked
}

#[test]
fn every_pulse_has_its_law_from_the_list() {
    for pulse in [
        PulseShape::IkedaCarpenter,
        PulseShape::Crossover,
        PulseShape::Symmetric,
    ] {
        let project = times(pulse, |_| 1.0);
        let before = project.snapshot();
        let found = of_pulse(&before, pulse).run(&before).unwrap();
        assert_eq!(found.fit.peaks().len(), 16, "{pulse:?}");
        let (_, chi2, _) = found.fit.quality();
        assert!((0.85..1.15).contains(&chi2), "{pulse:?} {chi2}");
        for ((own, value, esd), real) in found.fit.constants().iter().zip(values_of(pulse)) {
            let off = (value - real).abs();
            assert!(
                off <= 4.0 * esd && *esd <= 0.35 * real,
                "{pulse:?} {own} {value} {esd} {real}"
            );
        }
        // The place is that of the pulse and not of the top.
        for (n, peak) in found.fit.peaks().iter().enumerate() {
            let off = peak.at - DIF_C * d_of(n as i32);
            assert!(off.abs() < 4.5 * peak.at_esd, "{pulse:?} {n} {off}");
        }
        project
            .change(USER, found.commands(&before).unwrap())
            .unwrap();
        let after = project.snapshot();
        assert_eq!(
            found.irf().unwrap(),
            file_of_pattern(&after, &name(&after)).unwrap()
        );
    }
}

/// The widths of the engine with a file are those that were written to it.
#[test]
fn every_pulse_can_have_widths_of_single_peaks() {
    for pulse in [
        PulseShape::IkedaCarpenter,
        PulseShape::Crossover,
        PulseShape::Symmetric,
    ] {
        let project = times(pulse, |n| if n == 7 { 3.0 } else { 1.0 });
        let before = project.snapshot();
        let mut asked = of_pulse(&before, pulse);
        asked.own[0] = true;
        let found = asked.run(&before).unwrap();
        let shapes = found.fit.shapes();
        assert!(shapes[6].parts[0] < 0.6 * shapes[7].parts[0], "{pulse:?}");
        project
            .change(USER, found.commands(&before).unwrap())
            .unwrap();
        let after = project.snapshot();
        let bank = Bank::of(&after.experiment.patterns[0].setup);
        let bank = bank.unwrap().unwrap();
        let value = |own: &str| Some(after.params.get(&format!("{}/{own}", name(&after)))?.value);
        let values: Vec<f64> = found.fit.constants().iter().map(|own| own.1).collect();
        for own in shapes {
            let model = bank.instrumental(own.spacing, value).unwrap();
            let mut wanted = rates(pulse, &values, own.spacing);
            wanted[..2].copy_from_slice(&own.parts[..2]);
            for (a, b) in wanted.iter().zip(model) {
                assert!(
                    (a - b).abs() < 1e-4 * a.abs() + 1e-6,
                    "{pulse:?} {own:?} {model:?}"
                );
            }
        }
        let again = file_of_pattern(&after, &name(&after)).unwrap();
        let constants = |text: &str| {
            let own = text.lines().filter(|line| line.starts_with("ALF"));
            own.map(str::to_owned).collect::<Vec<_>>()
        };
        assert_eq!(constants(&again), constants(&found.irf().unwrap()));
    }
}

#[test]
fn a_file_has_no_place_for_the_pulse_of_single_peaks() {
    let pulse = PulseShape::IkedaCarpenter;
    let project = times(pulse, |_| 1.0);
    let snapshot = project.snapshot();
    let mut asked = of_pulse(&snapshot, pulse);
    asked.own[3] = true;
    let found = asked.run(&snapshot).unwrap();
    let own = found.fit.shapes()[4];
    assert!((own.parts[3] - 25.0).abs() < 4.0 * own.esds[3], "{own:?}");
    for refused in [
        found.irf().unwrap_err(),
        found.commands(&snapshot).unwrap_err(),
    ] {
        assert!(refused.contains("not beta of every peak"), "{refused}");
    }
}

/// The laws of other programs that the pattern has no parameter for.
#[test]
fn a_rate_by_another_power_goes_to_the_pattern_as_a_list() {
    let project = times(PulseShape::BackToBack, |_| 1.0);
    let before = project.snapshot();
    let mut asked = of_true(&before);
    let names = asked.kind.names();
    let at = |own: &str| names.iter().position(|name| *name == own).unwrap();
    asked.constants[at("beta1")] = Constant::Held(Some(0.0));
    asked.constants[at("beta_over_d")] = Constant::Free;
    let found = asked.run(&before).unwrap();
    let value = found.fit.constants()[at("beta_over_d")].1;
    assert!(value > 0.0, "{value}");
    project
        .change(USER, found.commands(&before).unwrap())
        .unwrap();
    let after = project.snapshot();
    let bank = Bank::of(&after.experiment.patterns[0].setup);
    let own = |own: &str| Some(after.params.get(&format!("{}/{own}", name(&after)))?.value);
    let model = bank.unwrap().unwrap().instrumental(1.7, own).unwrap();
    let beta0 = found.fit.constants()[at("beta0")].1;
    assert!((model[3] - beta0 - value / 1.7).abs() < 1e-5, "{model:?}");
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
    for (own, value, _) in constants.iter().filter(|own| !own.0.contains("_over_d")) {
        let set = after.params[&format!("{}/{own}", name(&after))].value;
        assert_eq!(set, *value, "{own}");
    }
    assert_eq!(
        found.irf().unwrap(),
        file_of_pattern(&after, &name(&after)).unwrap()
    );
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
        search: braggfit_index::Search::default(),
    };
    project.change(USER, vec![find]).unwrap();
    let before = project.snapshot();
    let found = of_true(&before).run(&before).unwrap();
    project
        .change(USER, found.commands(&before).unwrap())
        .unwrap();
    let after = project.snapshot();
    for (own, _) in TRUE {
        let at = of(PulseShape::BackToBack).0.law().iter();
        let at = at
            .zip(found.fit.constants())
            .find(|(term, _)| term.name == own);
        let value = at.unwrap().1.1;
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
    asked.own[0] = true;
    let found = asked.run(&before).unwrap();
    let shapes = found.fit.shapes();
    let real = 3.0 * parts(d_of(7))[0];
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
fn a_law_over_times_needs_enough_peaks() {
    let project = times(PulseShape::BackToBack, |_| 1.0);
    let snapshot = project.snapshot();
    let start = flight::Start {
        values: true_values(),
        free: vec![true; true_values().len()],
        own: [false; 5],
        place_error: 0.0,
    };
    let peak = |at: f64| Peak {
        at,
        fwhm: 30.0,
        area: 1.0,
        ..Peak::default()
    };
    let data = &snapshot.experiment.patterns[0].setup.data;
    let data = braggfit_index::Data {
        places: &data.two_theta,
        counts: &data.intensity,
        errors: None,
    };
    let peaks = [6000.0, 9000.0].map(peak);
    let refused = flight::law(
        &data,
        drawn(PulseShape::BackToBack),
        &|at| at / DIF_C,
        &peaks,
        &start,
    );
    let refused = refused.unwrap_err().to_string();
    assert!(refused.contains("as many peaks"), "{refused}");
}

#[test]
fn a_shape_out_of_all_proportion_ends_the_search_for_its_half_height() {
    for (pulse, parts) in [
        (
            PulseShape::IkedaCarpenter,
            [1.1e-78, 1.9e39, 6.3e54, 4.6e66, 4.8e-74],
        ),
        (
            PulseShape::BackToBack,
            [2.9e-86, 1.3e-152, 8.3e185, 1.0e-100, 0.0],
        ),
    ] {
        let [_, width] = drawn(pulse).top_and_fwhm(parts, 2.0);
        assert!(!width.is_nan(), "{pulse:?}");
    }
}
