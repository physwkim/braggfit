use super::*;
use crate::engine::sampling::Bins;
use crate::engine::terms::tests::{RAY, check_at};

const PULSES: [PulseShape; 3] = [
    PulseShape::BackToBack,
    PulseShape::IkedaCarpenter,
    PulseShape::Crossover,
];

/// Values that all have an effect at the d-spacing of [`ray`].
fn values(pulse: PulseShape, absorption: &[f64]) -> Vec<f64> {
    let mut all = vec![
        -4.0, 5000.0, 3.0, 2.0, 5.0, 40.0, 2.0, 4.0, 6.0, 1.0, 3.0, 0.5,
    ];
    all.extend_from_slice(match pulse {
        PulseShape::BackToBack => &[0.1, 0.4, 0.2, 0.03, 0.05, 0.02],
        PulseShape::IkedaCarpenter => &[1.0, 2.0, 30.0, 50.0],
        PulseShape::Crossover => &[
            7.0, 4900.0, 0.7, 1.5, 0.5, 2.0, 9.0, 1.0, 1.0, 10.0, 60.0, 5.0,
        ],
        PulseShape::Symmetric => &[],
    });
    all.extend_from_slice(absorption);
    all
}

fn ray(bank: &Bank, d: f64) -> Ray {
    let mut ray = RAY;
    ray.line.wavelength = bank.wavelength(d);
    ray
}

fn bank(pulse: PulseShape) -> TimeOfFlight {
    TimeOfFlight::new(90.0, 5000.0, pulse)
}

#[test]
fn times_widths_and_tails_match_finite_differences() {
    for pulse in PULSES {
        let bank = Bank::new(&bank(pulse)).unwrap();
        let values = values(pulse, &[]);
        assert_eq!(bank.parameters().len(), values.len());
        for d in [0.8, 1.4, 2.5] {
            let ray = ray(&bank, d);
            let check = |name: &str, effect: &dyn Fn(&Ray, &[f64]) -> Effect| {
                check_at(&format!("{pulse:?} {name}"), &ray, &values, effect);
            };
            check("time", &|ray, v| bank.shift(ray, v).unwrap());
            check("degree", &|ray, v| bank.per_degree(ray, v));
            check("variance", &|ray, v| bank.widths(ray, v).unwrap().variance);
            check("lorentzian", &|ray, v| {
                bank.widths(ray, v).unwrap().lorentzian
            });
            check("rise", &|ray, v| bank.tails(ray, v).unwrap().rise);
            check("fall", &|ray, v| bank.tails(ray, v).unwrap().fall);
            check("share", &|ray, v| bank.tails(ray, v).unwrap().share);
        }
    }
}

#[test]
fn a_width_cut_at_zero_has_no_slope() {
    let bank = Bank::new(&bank(PulseShape::BackToBack)).unwrap();
    let mut values = values(PulseShape::BackToBack, &[]);
    values[SIGMA..PULSE].copy_from_slice(&[-9.0, 9.0, 0.0, 0.0, 0.0, -2.0, 2.0, 0.0]);
    for (d, open) in [(1.1, true), (0.9, false)] {
        let ray = ray(&bank, d);
        check_at("variance", &ray, &values, &|ray, v| {
            bank.widths(ray, v).unwrap().variance
        });
        check_at("lorentzian", &ray, &values, &|ray, v| {
            bank.widths(ray, v).unwrap().lorentzian
        });
        let widths = bank.widths(&ray, &values).unwrap();
        assert_eq!(widths.variance.value > 0.0, open);
        assert_eq!(widths.lorentzian.value > 0.0, open);
    }
}

#[test]
fn intensities_match_finite_differences() {
    let absorptions = [
        (None, vec![]),
        (
            Some(BeamAbsorption::Cylinder {
                mu_r: 0.2,
                per_angstrom: 0.3,
                smallest: None,
            }),
            vec![0.2, 0.3],
        ),
        (
            Some(BeamAbsorption::Plate {
                mu_t: 0.2,
                per_angstrom: 0.3,
            }),
            vec![0.2, 0.3],
        ),
        (
            Some(BeamAbsorption::PlateBackwards {
                mu_t: 0.2,
                per_angstrom: 0.3,
            }),
            vec![0.2, 0.3],
        ),
        (
            Some(BeamAbsorption::Exponential { coefficient: 0.1 }),
            vec![0.1],
        ),
        (
            Some(BeamAbsorption::ExponentialLinear { coefficient: 0.1 }),
            vec![0.1],
        ),
        (
            Some(BeamAbsorption::Annulus {
                mu_r: 0.2,
                per_angstrom: 0.3,
                inner: 0.7,
                wall: None,
            }),
            vec![0.2, 0.3, 0.7],
        ),
        (
            Some(BeamAbsorption::Annulus {
                mu_r: 0.2,
                per_angstrom: 0.3,
                inner: 0.7,
                wall: Some(WALL),
            }),
            vec![0.2, 0.3, 0.7],
        ),
    ];
    let table = (0..40).map(|i| {
        let t = 1000.0 + 500.0 * f64::from(i);
        [t, 1.0e4 * (-((t / 6000.0).ln().powi(2))).exp()]
    });
    let spectra = [
        IncidentSpectrum::Table(table.collect()),
        IncidentSpectrum::Coefficients {
            range: [1000.0, 20000.0],
            coefficients: [
                50.0, 4.0e4, 60.0, 5.0, 3.0, 1.0, 0.5, 0.2, 0.1, 0.0, 0.0, 0.0,
            ],
        },
    ];
    for pulse in PULSES {
        for (absorption, own) in &absorptions {
            for spectrum in &spectra {
                for two_theta in [80.0, 152.0] {
                    let bank = Bank::new(&TimeOfFlight {
                        absorption: *absorption,
                        spectrum: Some(spectrum.clone()),
                        two_theta,
                        ..bank(pulse)
                    })
                    .unwrap();
                    let values = values(pulse, own);
                    check_at("intensity", &ray(&bank, 1.4), &values, &|ray, v| {
                        bank.intensity(ray, v).unwrap()
                    });
                }
            }
        }
    }
}

#[test]
fn the_cubic_pieces_follow_the_transmission_of_a_cylinder() {
    for two_theta in [27.0_f64, 90.0, 152.9] {
        let bank = Bank::new(&TimeOfFlight {
            two_theta,
            ..bank(PulseShape::BackToBack)
        })
        .unwrap();
        for mu_r in [0.0, 0.03, 0.17, 0.55, 1.23, 4.04, 12.36] {
            let exact = transmission(mu_r, two_theta.to_radians(), 24, 32)[0];
            let own = bank.cylinder.transmission(mu_r, 0.0)[0];
            assert!((own / exact - 1.0).abs() < 1.0e-5, "{two_theta} {mu_r}");
        }
    }
}

#[test]
fn a_cylinder_transmits_no_less_than_its_smallest() {
    let of = |smallest| {
        Bank::new(&TimeOfFlight {
            absorption: Some(BeamAbsorption::Cylinder {
                mu_r: 0.2,
                per_angstrom: 0.3,
                smallest,
            }),
            ..bank(PulseShape::BackToBack)
        })
    };
    let (free, held) = (of(None).unwrap(), of(Some(0.4)).unwrap());
    let own = values(PulseShape::BackToBack, &[0.2, 0.3]);
    let at = |bank: &Bank, d| bank.intensity(&ray(bank, d), &own).unwrap();
    let bare = Bank::new(&bank(PulseShape::BackToBack)).unwrap();
    let ([short, long], none) = ([0.3, 4.0], values(PulseShape::BackToBack, &[]));
    assert_eq!(at(&held, short).value, at(&free, short).value);
    let least = at(&held, long);
    let whole = bare.intensity(&ray(&bare, long), &none).unwrap();
    assert!(at(&free, long).value < least.value);
    assert!((least.value / whole.value - 0.4).abs() < 1.0e-12);
    let first = held.first_of_absorption;
    assert_eq!(least.by_parameters[first..], [0.0, 0.0]);
    check_at("held", &ray(&held, long), &own, &|ray, v| {
        held.intensity(ray, v).unwrap()
    });
    let refused = of(Some(1.5)).unwrap_err().to_string();
    assert!(refused.contains("smallest transmission"), "{refused}");
}

const WALL: HolderWall = HolderWall {
    thickness: 0.05,
    mu_r: 0.4,
    per_angstrom: 0.6,
};

#[test]
fn a_specimen_in_a_holder_is_seen_through_its_walls() {
    let inner = 0.7;
    let of = |wall| {
        let absorption = BeamAbsorption::Annulus {
            mu_r: 0.2,
            per_angstrom: 0.3,
            inner,
            wall,
        };
        Bank::new(&TimeOfFlight {
            absorption: Some(absorption),
            ..bank(PulseShape::BackToBack)
        })
    };
    let own = of(Some(WALL)).unwrap();
    let angle = own.spec.two_theta.to_radians();
    for wavelength in [0.31, 1.0, 2.47, 9.8] {
        let walls = [WALL.thickness, WALL.mu_r + WALL.per_angstrom * wavelength];
        let exact = hollow_transmission(0.2 + 0.3 * wavelength, angle, inner, walls, 24, 32)[0];
        let got = own.cylinder.lined([0.2, 0.3], inner, WALL, wavelength)[0];
        assert!(
            (got / exact - 1.0).abs() < 1.0e-6,
            "{wavelength} {got} {exact}"
        );
    }
    // Walls of nothing change nothing, by either way of keeping the numbers.
    let none = HolderWall {
        thickness: 0.0,
        ..WALL
    };
    let bare = own.cylinder.transmission(0.8, inner)[0];
    let got = own.cylinder.lined([0.2, 0.3], inner, none, 2.0)[0];
    assert!((got / bare - 1.0).abs() < 1.0e-5, "{got} {bare}");
    let thick = HolderWall {
        thickness: 1.5,
        ..WALL
    };
    let refused = of(Some(thick)).unwrap_err().to_string();
    assert!(refused.contains("walls of the holder"), "{refused}");
}

/// A beam that enters at 0 and leaves at depth x after the way x + (T - x)/cos 2θ, or back x/|cos|.
#[test]
fn a_plate_transmits_the_mean_over_its_depth() {
    for two_theta in [20.0_f64, 60.0, 130.0, 170.0] {
        let cos = two_theta.to_radians().cos();
        for mu_t in [0.0, 0.004, 0.3, 2.0] {
            const N: u32 = 4000;
            let mean = (0..N)
                .map(|i| {
                    let x = (f64::from(i) + 0.5) / f64::from(N);
                    let out = if cos > 0.0 { (1.0 - x) / cos } else { -x / cos };
                    (-mu_t * (x + out)).exp()
                })
                .sum::<f64>()
                / f64::from(N);
            let own = through_plate(mu_t, two_theta)[0];
            assert!(
                (own - mean).abs() < 1.0e-6,
                "{two_theta} {mu_t}: {own} {mean}"
            );
        }
    }
}

/// The mean of exp(-2x) down to the depth μt, in front of any bank.
#[test]
fn a_plate_passed_backwards_does_not_know_the_angle() {
    let kind = BeamAbsorption::PlateBackwards {
        mu_t: 0.2,
        per_angstrom: 0.3,
    };
    for two_theta in [30.0, 90.0, 150.0] {
        let bank = Bank::new(&TimeOfFlight {
            absorption: Some(kind),
            ..TimeOfFlight::new(two_theta, 5000.0, PulseShape::BackToBack)
        })
        .unwrap();
        let mut values = vec![0.0; bank.first_of_absorption];
        values.extend([0.2, 0.3]);
        for wavelength in [0.5, 1.0, 3.0] {
            let x: f64 = 0.2 + 0.3 * wavelength;
            let own = bank.absorption(kind, wavelength, &values).value;
            assert!((own - (1.0 - (-2.0 * x).exp()) / (2.0 * x)).abs() < 1.0e-12);
        }
    }
}

#[test]
fn a_time_leads_back_to_its_spacing() {
    for pulse in PULSES {
        let bank = Bank::new(&bank(pulse)).unwrap();
        let values = values(pulse, &[]);
        for d in [0.3, 1.0, 4.0] {
            let time = bank.time(d, &values).value;
            let back = bank.arriving(time, &values).unwrap();
            assert!((back / d - 1.0).abs() < 1.0e-9, "{pulse:?} {d} {back}");
        }
    }
}

/// A point that crosses the end of a line moves χ² by a step, at which a fit stops.
#[test]
fn a_line_ends_below_the_rounding_error() {
    let constant = |value| Effect::constant(value, 0);
    for shape in PULSES {
        let position = [20000.0];
        let widths = [&Widths {
            variance: constant(100.0),
            lorentzian: constant(0.0),
            form: None,
        }];
        let tails = [&Tails {
            rise: constant(0.05),
            fall: constant(0.02),
            share: constant(0.4),
        }];
        let peaks = Peaks {
            position: &position,
            angle: &[90.0],
            intensity: &[1.0],
            widths: &widths,
            tails: &tails,
            broadening: &[],
            moves: &[vec![]],
            rows: 0,
            heights: false,
        };
        let x: Vec<f64> = (0..10000).map(|i| 15000.0 + f64::from(i)).collect();
        let nodes = Nodes::new(&x, Bins::Point, 1, &[], "µs").unwrap();
        let pulse = shape.exponentials().unwrap();
        let pulsed = Pulsed { floor: 0.0, pulse };
        let y = pulsed.profile(&nodes, &peaks, &[]).unwrap().accumulation.y;
        let height = y.iter().copied().fold(0.0, f64::max);
        let mut drawn = y.iter().copied().filter(|&y| y != 0.0);
        let ends = [drawn.next().unwrap(), drawn.next_back().unwrap()];
        assert!(y.contains(&0.0));
        assert!(
            ends.iter().all(|end| end.abs() < 1.0e-13 * height),
            "{shape:?} {ends:?}"
        );
    }
}

#[test]
fn a_pulse_without_a_lorentzian_part_leaves_nothing_far_away() {
    let constant = |value| Effect::constant(value, 0);
    let pulsed = Pulsed {
        floor: 0.0,
        pulse: Pulse::BackToBack,
    };
    let far = |variance: f64, lorentzian: f64, distance: f64| {
        let widths = Widths {
            variance: constant(variance),
            lorentzian: constant(lorentzian),
            form: None,
        };
        pulsed.excess(distance, 0.0, &widths, &[]).unwrap()
    };
    let fwhm = (8.0 * LN_2 * 100.0).sqrt();
    assert_eq!(far(100.0, 0.0, 0.0), 1.0);
    assert!(far(100.0, 0.0, 10.0 * fwhm) < 1.0e-100);
    assert_eq!(far(0.0, 20.0, 200.0), 1.0);
    let mixed = far(100.0, 5.0, 10.0 * fwhm);
    assert!(mixed > 0.1 && mixed < 1.0, "{mixed}");
}

const FILE: &str = "Made up\n\
    ZD2TOF 1 5000 2\nTWOTH 90\nSIGMA 2 40 5\nGAMMA 3 2 1\nALFBE 0.1 0.03 0.4 0.05\n";
const CROSSED: &str = "Made up\n\
    ZD2TOF 1 5000\nZD2TOT 2 4900 3 0.7 1.5\nTWOTH 90\nSIGMA 2 40 5\nGAMMA 3 2 1\n\
    ALFBE 0.5 1 2 10\nALFBT 9 60 1 5\n";
const LISTS: &str = "Made up\nTWOTH 60\nLIST_SIG_GAM_ALF_BET_SHIFT 3\n\
    1.0 50 3 0.6 0.08 -1\n2.0 200 5 0.3 0.04 3\n3.0 500 6 0.2 0.03 2\n";

#[test]
fn a_file_without_rates_is_for_a_bank_without_a_pulse() {
    let (widths, _) = FILE.split_once("ALFBE").unwrap();
    let filed = |text| filed(PulseShape::Symmetric, text, 5);
    let bank = filed(widths).unwrap();
    let ray = ray(&bank, 1.0);
    let own = vec![0.0; bank.parameters().len()];
    let own = [&[0.0, 5000.0], &own[2..]].concat();
    assert_eq!(own.len(), PULSE);
    assert_eq!(bank.widths(&ray, &own).unwrap().variance.value, 47.0);
    assert!(bank.tails(&ray, &own).is_none());
    for refused in [FILE, LISTS] {
        let error = filed(refused).err().unwrap().to_string();
        assert!(error.contains("a rise and a decay"), "{error}");
    }
}

fn filed(pulse: PulseShape, text: &str, res: i32) -> Result<Bank, EngineError> {
    Bank::new(&bank(pulse))?.with_file(&ResolutionFile::new(text, res, 0, None)?, res)
}

/// One shift and the widths and rates of a peak.
fn effects(bank: &Bank, d: f64, values: &[f64]) -> Vec<Effect> {
    let ray = ray(bank, d);
    let widths = bank.widths(&ray, values).unwrap();
    let tails = bank.tails(&ray, values).unwrap();
    let shift = bank.shift(&ray, values).unwrap();
    vec![
        shift,
        widths.variance,
        widths.lorentzian,
        tails.rise,
        tails.fall,
        tails.share,
    ]
}

#[test]
fn the_constants_of_a_file_add_to_the_parameters_of_the_same_meaning() {
    let of_file = [2.0, 40.0, 5.0, 3.0, 2.0, 1.0];
    let widths = ["sigma2", "sigma1", "sigma0", "gamma2", "gamma1", "gamma0"];
    let cases: [(_, _, _, &[(&str, f64)]); 3] = [
        (
            PulseShape::BackToBack,
            FILE,
            5,
            &[
                ("alpha0", 0.1),
                ("beta0", 0.03),
                ("alpha1", 0.4),
                ("beta1", 0.05),
            ],
        ),
        (
            PulseShape::IkedaCarpenter,
            FILE,
            5,
            &[
                ("alpha0", 0.1),
                ("beta0", 0.03),
                ("alpha1", 0.4),
                ("kappa", 0.05),
            ],
        ),
        (
            PulseShape::Crossover,
            CROSSED,
            6,
            &[
                ("alpha0_e", 0.5),
                ("beta0_e", 1.0),
                ("alpha1_e", 2.0),
                ("beta1_e", 10.0),
                ("alpha0_t", 9.0),
                ("beta0_t", 60.0),
                ("alpha1_t", 1.0),
                ("beta1_t", 5.0),
            ],
        ),
    ];
    for (pulse, text, res, of_pulse) in cases {
        let (plain, with_file) = (Bank::new(&bank(pulse)).unwrap(), filed(pulse, text, res));
        let with_file = with_file.unwrap();
        let own = values(pulse, &[]);
        let mut sums = own.clone();
        for (name, value) in widths
            .into_iter()
            .zip(of_file)
            .chain(of_pulse.iter().copied())
        {
            let name = format!("pattern/{name}");
            let at = plain.parameters().iter().position(|p| p.name == name);
            sums[at.unwrap()] += value;
        }
        for d in [0.8, 1.4, 2.5] {
            let both = effects(&plain, d, &sums)
                .into_iter()
                .zip(effects(&with_file, d, &own));
            for (i, (a, b)) in both.enumerate() {
                assert_eq!(
                    (a.value, a.by_wavelength),
                    (b.value, b.by_wavelength),
                    "{i} {pulse:?}"
                );
                assert_eq!(a.by_parameters, b.by_parameters, "{i} {pulse:?}");
            }
        }
        // By itself it is the whole instrument.
        let defaults: Vec<f64> = with_file.parameters().iter().map(|p| p.default).collect();
        assert_eq!(
            effects(&with_file, 1.4, &defaults)[1].value,
            2.0 * 1.4f64.powi(4) + 40.0 * 1.4 * 1.4 + 5.0
        );
    }
}

#[test]
fn the_lists_of_a_file_are_linear_in_between_and_constant_beyond() {
    let bank = filed(PulseShape::BackToBack, LISTS, 5).unwrap();
    let defaults: Vec<f64> = bank.parameters().iter().map(|p| p.default).collect();
    for (d, shift, expected) in [
        (1.5, 1.0, [125.0, 4.0, 0.45, 0.06]),
        (2.0, 3.0, [200.0, 5.0, 0.3, 0.04]),
        (0.5, -1.0, [50.0, 3.0, 0.6, 0.08]),
        (4.0, 2.0, [500.0, 6.0, 0.2, 0.03]),
    ] {
        let found = effects(&bank, d, &defaults);
        assert!((found[0].value - 5000.0 * d - shift).abs() < 1.0e-9, "{d}");
        for (found, expected) in found[1..].iter().zip(expected) {
            assert!((found.value - expected).abs() < 1.0e-9, "{d} {expected}");
        }
    }
    let values = values(PulseShape::BackToBack, &[]);
    for d in [0.7, 1.4, 2.5, 3.6] {
        for i in 0..5 {
            check_at(
                &format!("{i}"),
                &ray(&bank, d),
                &values,
                &|ray: &Ray, v: &[f64]| effects(&bank, bank.spacing(ray), v).swap_remove(i),
            );
        }
    }
    let warnings = bank
        .over([2500.0, 14000.0])
        .unwrap()
        .warnings([2500.0, 14000.0]);
    assert_eq!(warnings.len(), 1, "{warnings:?}");
    assert!(
        warnings[0].contains("from d = 1.000 to 3.000 Å"),
        "{}",
        warnings[0]
    );
}

#[test]
fn a_calibration_in_a_file_is_told_of_where_the_pattern_holds_another() {
    let given = |pulse, text, res| filed(pulse, text, res).unwrap().calibration().clone();
    let one = given(PulseShape::BackToBack, FILE, 5);
    assert_eq!(one.two_theta, Some(90.0));
    assert_eq!(one.values, [("zero", 1.0), ("difC", 5000.0), ("difA", 2.0)]);
    let two = given(PulseShape::Crossover, CROSSED, 6);
    assert_eq!(two.values[..2], [("zero_e", 1.0), ("difC_e", 5000.0)]);
    assert_eq!(
        two.values[2..],
        [
            ("zero", 2.0),
            ("difC", 4900.0),
            ("difB", -3.0),
            ("crossover", 0.7),
            ("crossover_width", 1.5)
        ]
    );
    assert_eq!(given(PulseShape::BackToBack, LISTS, 5).values, []);

    let bank = filed(PulseShape::BackToBack, FILE, 5).unwrap();
    let value = |value: f64, state: State| crate::engine::Param { value, state };
    let mut own = Params::from([
        ("pattern/zero".to_owned(), value(1.0, State::Fixed)),
        ("pattern/difC".to_owned(), value(5000.0, State::Fixed)),
        ("pattern/difA".to_owned(), value(-1.0, State::Fixed)),
    ]);
    let warnings = bank.calibration_warnings(&own);
    assert_eq!(warnings.len(), 1, "{warnings:?}");
    assert!(warnings[0].ends_with("difA 2, not -1"), "{}", warnings[0]);
    let free = State::Free {
        min: None,
        max: None,
    };
    own.insert("pattern/difA".into(), value(-1.0, free));
    assert_eq!(bank.calibration_warnings(&own), [""; 0]);
    let other = filed(PulseShape::BackToBack, LISTS, 5).unwrap();
    let warnings = other.calibration_warnings(&own);
    assert!(warnings[0].contains("60°"), "{warnings:?}");
}

#[test]
fn a_parameter_may_take_off_what_the_file_gives_and_no_more() {
    let broken = |bank: &Bank, name: &str, value: f64| {
        let all = bank.parameters();
        let of = |own: &str| match own == format!("pattern/{name}") {
            true => value,
            false => all.iter().find(|p| p.name == own).unwrap().default,
        };
        let values: Vec<f64> = all.iter().map(|p| of(&p.name)).collect();
        let is_broken = |c: &Condition| {
            let sum: f64 = c.terms.iter().map(|(name, slope)| slope * of(name)).sum();
            c.offset + sum < -c.slack
        };
        bank.conditions(&values).iter().any(is_broken)
    };
    let whole = |bank: Bank| bank.over([2500.0, 14000.0]).unwrap();
    let constants = whole(filed(PulseShape::BackToBack, FILE, 5).unwrap());
    for (name, least) in [
        ("sigma0", -5.0),
        ("gamma0", -1.0),
        ("alpha0", -0.1),
        ("beta0", -0.03),
    ] {
        assert!(!broken(&constants, name, least), "{name}");
        assert!(broken(&constants, name, 40.0 * least), "{name}");
    }
    // Below the lowest point, which is none of the usual places.
    let dip =
        "Made up\nSIGMA 0 40 5\nGAMMA 0 0 0\nLISTALFBET 3\n1 0.6 0.08\n2.03 0.1 0.04\n3 0.4 0.05\n";
    let lists = whole(filed(PulseShape::BackToBack, dip, 5).unwrap());
    assert!(!broken(&lists, "alpha0", -0.099));
    assert!(broken(&lists, "alpha0", -0.101));
    let crossed = whole(filed(PulseShape::Crossover, CROSSED, 6).unwrap());
    assert!(!broken(&crossed, "beta0_t", -40.0));
    assert!(broken(&crossed, "beta0_t", -70.0));
    let ikeda = whole(filed(PulseShape::IkedaCarpenter, FILE, 5).unwrap());
    assert!(!broken(&ikeda, "kappa", -0.04));
    assert!(broken(&ikeda, "kappa", -0.05));
    let bare = FILE.replace("0.1 0.03 0.4 0.05", "0.1 5 0.5 0");
    let bare = whole(filed(PulseShape::IkedaCarpenter, &bare, 5).unwrap());
    let start = |name: &str| {
        let all = bare.parameters();
        let own = all.iter().find(|p| p.name == format!("pattern/{name}"));
        own.unwrap().default
    };
    assert_eq!(["alpha0", "beta0", "kappa"].map(start), [0.0, 0.0, 50.0]);
}

#[test]
fn a_file_for_another_pulse_is_refused() {
    use PulseShape::{BackToBack, Crossover, IkedaCarpenter};
    let bare = CROSSED.split("ALFBT").next().unwrap();
    let with_list = format!("{CROSSED}LISTALFBET 2\n1 0.6 0.08\n2 0.3 0.04\n");
    for (pulse, text, res) in [
        (Crossover, FILE, 5),
        (Crossover, bare, 6),
        (BackToBack, CROSSED, 6),
        (IkedaCarpenter, LISTS, 5),
        (Crossover, LISTS, 6),
        (Crossover, &with_list, 6),
        (BackToBack, "Law\n0.02 0 0.01 0.01 0.02 0\n", 1),
    ] {
        assert!(filed(pulse, text, res).is_err(), "{pulse:?} {res}");
    }
}

#[test]
fn a_curve_of_the_spectrum_covers_the_data_with_a_few_terms() {
    let refused = |range: [f64; 2], terms: usize, what: &str| {
        let mut spec = bank(PulseShape::BackToBack);
        spec.curve = Some(SpectrumCurve { range, terms });
        let made = Bank::new(&spec).and_then(|bank| bank.over([2000.0, 20000.0]));
        let error = made.err().unwrap().to_string();
        assert!(error.contains(what), "{error}");
    };
    refused([1000.0, 30000.0], 0, "1 to 8 terms");
    refused([1000.0, 30000.0], 9, "1 to 8 terms");
    refused([30000.0, 1000.0], 3, "a growing range");
    refused([3000.0, 30000.0], 3, "the curve of it goes from 3000");
}
