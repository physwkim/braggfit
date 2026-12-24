use super::*;
use crate::terms::tests::{RAY, check_at};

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
            }),
            vec![0.2, 0.3],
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
            let own = bank.cylinder.transmission(mu_r)[0];
            assert!((own / exact - 1.0).abs() < 1.0e-5, "{two_theta} {mu_r}");
        }
    }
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
        let widths = [Widths {
            variance: constant(100.0),
            lorentzian: constant(0.0),
        }];
        let tails = [Tails {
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
            kept: [true; 3],
        };
        let x: Vec<f64> = (0..10000).map(|i| 15000.0 + f64::from(i)).collect();
        let pulsed = Pulsed { floor: 0.0, shape };
        let y = pulsed.profile(&x, &peaks, &[]).unwrap().accumulation.y;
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
