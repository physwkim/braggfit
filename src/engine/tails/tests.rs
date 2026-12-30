use super::*;
use phasesmith_core::{TchWidths, TofProfile};

/// Nodes on (0, 1) with their weights.
fn gauss_legendre(count: usize) -> Vec<(f64, f64)> {
    let (nodes, weights) = crate::engine::sampling::gauss_legendre(count);
    let nodes = nodes.iter().map(|x| 0.5 * (x + 1.0));
    nodes.zip(weights.iter().copied()).collect()
}

fn pseudo_voigt(x: f64, fwhm: f64, eta: f64) -> f64 {
    let gauss = 2.0 / fwhm * (LN_2 / PI).sqrt() * (-4.0 * LN_2 * (x / fwhm).powi(2)).exp();
    let lorentz = 2.0 / (PI * fwhm) / (1.0 + 4.0 * (x / fwhm).powi(2));
    (1.0 - eta) * gauss + eta * lorentz
}

fn emitted(kind: Pulse, t: f64, [alpha, beta, share]: [f64; 3]) -> f64 {
    match kind {
        Pulse::BackToBack if t <= 0.0 => alpha * beta / (alpha + beta) * (alpha * t).exp(),
        Pulse::BackToBack => alpha * beta / (alpha + beta) * (-beta * t).exp(),
        Pulse::IkedaCarpenter if t <= 0.0 => 0.0,
        Pulse::IkedaCarpenter => {
            let prompt = 0.5 * alpha.powi(3) * t * t * (-alpha * t).exp();
            let gap = alpha - beta;
            // e^(-βt) ∫ s² e^(-gap s) ds from 0 to t, by quadrature where the integral would cancel.
            let u = gap * t;
            let inner = if u.abs() > 3.0 {
                let left = (-alpha * t).exp() * (2.0 + 2.0 * u + u * u);
                (2.0 * (-beta * t).exp() - left) / gap.powi(3)
            } else {
                let parts = gauss_legendre(20).into_iter();
                let parts = parts.map(|(s, w)| w * t * (s * t).powi(2) * (-u * s - beta * t).exp());
                parts.sum()
            };
            (1.0 - share) * prompt + share * 0.5 * alpha.powi(3) * beta * inner
        }
    }
}

/// ∫ emitted(t) PV(x - t) dt on panels that are fine around both 0 and x.
fn convolved(kind: Pulse, x: f64, [fwhm, eta]: [f64; 2], rates: [f64; 3]) -> f64 {
    let slow = 1.0 / rates[0].min(rates[1]);
    let ends = [-45.0 * slow, 60.0 * slow];
    let mut cuts = vec![ends[0], ends[1]];
    for (centre, step) in [(0.0, 1.0 / rates[0].max(rates[1])), (x, 0.3 * fwhm)] {
        let mut away = 0.0;
        let mut step = step;
        while away < ends[1] - ends[0] {
            cuts.extend([centre - away, centre + away]);
            away += step;
            step *= 1.15;
        }
    }
    cuts.retain(|t| (ends[0]..=ends[1]).contains(t));
    cuts.sort_by(f64::total_cmp);
    let rule = gauss_legendre(12);
    let panel = |pair: &[f64]| -> f64 {
        let (from, long) = (pair[0], pair[1] - pair[0]);
        let part = rule.iter().map(|&(u, w)| {
            let t = from + long * u;
            w * long * emitted(kind, t, rates) * pseudo_voigt(x - t, fwhm, eta)
        });
        part.sum()
    };
    cuts.windows(2).map(panel).sum()
}

const KINDS: [Pulse; 2] = [Pulse::BackToBack, Pulse::IkedaCarpenter];

/// Rates (1/µs) from sharper to much wider than the FWHM of 10 µs, and equal ones.
fn cases() -> Vec<([f64; 2], [f64; 3])> {
    let mut cases = Vec::new();
    for eta in [0.0, 0.4, 1.0] {
        for (alpha, beta) in [
            (0.5, 0.03),
            (0.03, 0.5),
            (5.0, 2.0),
            (30.0, 0.05),
            (0.01, 0.004),
            (0.3, 0.3),
            (0.3, 0.286),
            (0.3, 0.284),
        ] {
            cases.push(([10.0, eta], [alpha, beta, 0.35]));
        }
    }
    cases
}

fn width([fwhm, eta]: [f64; 2]) -> Width {
    Width {
        fwhm,
        eta,
        by_eta: true,
    }
}

fn pulse(kind: Pulse, x: f64, widths: [f64; 2], rates: [f64; 3]) -> [f64; 1 + SLOPES] {
    super::pulse(kind, x, width(widths), rates)
}

#[test]
fn a_gaussian_alone_leaves_out_the_slope_by_the_share_of_the_other() {
    for kind in KINDS {
        for (widths, rates) in cases() {
            let [fwhm, _] = widths;
            for x in places(rates) {
                let mut whole = pulse(kind, x, [fwhm, 0.0], rates);
                whole[3] = 0.0;
                let only = Width {
                    by_eta: false,
                    ..width([fwhm, 0.0])
                };
                assert_eq!(super::pulse(kind, x, only, rates), whole);
            }
        }
    }
}

fn places(rates: [f64; 3]) -> Vec<f64> {
    let slow = 1.0 / rates[0].min(rates[1]);
    let wide = [-6.0, -1.5, -0.3, 0.0, 0.7, 3.0].map(|u| u * slow);
    let near = [-200.0, -40.0, -9.0, -4.0, 0.0, 3.0, 11.0, 60.0, 500.0];
    wide.into_iter().chain(near).collect()
}

#[test]
fn a_pulse_is_its_numerical_convolution() {
    let mut worst = 0.0_f64;
    for kind in KINDS {
        for (widths, rates) in cases() {
            let places = places(rates);
            let pairs: Vec<[f64; 2]> = places
                .iter()
                .map(|&x| {
                    [
                        pulse(kind, x, widths, rates)[0],
                        convolved(kind, x, widths, rates),
                    ]
                })
                .collect();
            let height = pairs.iter().fold(0.0_f64, |high, pair| high.max(pair[1]));
            for (x, [own, other]) in places.iter().zip(pairs) {
                let off = (own - other).abs() / height;
                assert!(
                    off < 1.0e-10,
                    "{kind:?} {widths:?} {rates:?} {x}: {own} {other}"
                );
                worst = worst.max(off);
            }
        }
    }
    println!("largest difference {worst:.1e} of the height");
}

#[test]
fn slopes_of_a_pulse_are_its_differences() {
    let mut worst = 0.0_f64;
    for kind in KINDS {
        for (widths, rates) in cases() {
            let places = places(rates);
            let own: Vec<_> = places
                .iter()
                .map(|&x| pulse(kind, x, widths, rates))
                .collect();
            for slope in 0..SLOPES {
                let size = match slope {
                    0 | 1 => widths[0].min(1.0 / rates[0].max(rates[1])).max(1.0),
                    2 | 5 => 1.0,
                    _ => rates[slope - 3],
                };
                let step = 4.0e-3 * size;
                let at = |x: f64, by: f64| {
                    let (mut x, mut widths, mut rates) = (x, widths, rates);
                    match slope {
                        0 => x -= by,
                        1 | 2 => widths[slope - 1] += by,
                        _ => rates[slope - 3] += by,
                    }
                    pulse(kind, x, widths, rates)[0]
                };
                let highest =
                    (own.iter()).fold(0.0_f64, |high, all| high.max(all[1 + slope].abs()));
                for (&x, all) in places.iter().zip(&own) {
                    let pair = |h: f64| (at(x, h) - at(x, -h)) / (2.0 * h);
                    let [a, b, c] = [pair(step), pair(0.5 * step), pair(0.25 * step)];
                    let [d, e] = [(4.0 * b - a) / 3.0, (4.0 * c - b) / 3.0];
                    let numeric = (16.0 * e - d) / 15.0;
                    let off = (all[1 + slope] - numeric).abs();
                    let off = if highest == 0.0 { off } else { off / highest };
                    assert!(
                        off < 1.0e-6,
                        "{kind:?} {widths:?} {rates:?} {x} slope {slope}: {} {numeric}",
                        all[1 + slope]
                    );
                    worst = worst.max(off);
                }
            }
        }
    }
    println!("largest difference {worst:.1e} of the largest slope");
}

#[test]
fn back_to_back_exponentials_are_those_of_phasesmith() {
    for (gauss, lorentz) in [(8.0, 0.0), (6.0, 5.0), (3.0, 9.0)] {
        let widths = TchWidths {
            gaussian_fwhm: gauss,
            lorentzian_fwhm: lorentz,
        };
        for (alpha, beta) in [(0.5, 0.03), (0.2, 0.15)] {
            let other = TofProfile::new(alpha, beta, widths, 20.0).unwrap();
            let v = gauss * gauss / (8.0 * LN_2);
            let [[fwhm, ..], [eta, ..]] =
                crate::engine::shapes::thompson_cox_hastings(v, lorentz).unwrap();
            let height = other.evaluate(5.0).value;
            for x in [-60.0, -10.0, -2.0, 0.0, 5.0, 30.0, 100.0] {
                let own = pulse(Pulse::BackToBack, x, [fwhm, eta], [alpha, beta, 0.0])[0];
                let off = (own - other.evaluate(x).value).abs() / height;
                assert!(
                    off < 1.0e-4,
                    "{gauss} {lorentz} {alpha} {beta} {x}: {off:e}"
                );
            }
        }
    }
}

#[test]
fn the_exponential_integral_from_the_grid_is_the_summed_one() {
    for row in 0..160 {
        for column in -160..160 {
            let z = Complex::new(0.249 * f64::from(column), 0.249 * f64::from(row) + 1.0e-3);
            if z.square() >= FAR * FAR {
                continue;
            }
            let summed = summed_e1(z);
            let off = scaled_e1(z).plus(summed.scaled(-1.0));
            assert!(off.square() < 1.0e-26 * summed.square(), "{z:?}");
        }
    }
}

#[test]
fn a_pulse_far_away_is_its_series() {
    let mut worst = [0.0_f64; 7];
    for kind in KINDS {
        for (widths, rates) in cases() {
            let clear = Far::begins(kind, widths[0], rates);
            let near = (-50..=50).map(|i| pulse(kind, clear * f64::from(i) / 50.0, widths, rates));
            let peak = near.fold([0.0_f64; 7], |high, own| {
                std::array::from_fn(|c| high[c].max(own[c].abs()))
            });
            for (side, reach) in [(1.0, 1.001_f64), (1.0, 3.0), (-1.0, 30.0), (1.0, 1000.0)] {
                let place = |i: usize| side * clear * reach.powf(i as f64 / (BLOCK - 1) as f64);
                let x: [f64; BLOCK] = std::array::from_fn(place);
                let far = Far::new(kind, [x[0], x[BLOCK - 1]], width(widths), rates);
                let mut columns = [[0.0; BLOCK]; 7];
                far.at(&x, [true; 6], &mut columns);
                for (i, &x) in x.iter().enumerate() {
                    let own = pulse(kind, x, widths, rates);
                    for c in 0..7 {
                        let off = (columns[c][i] - own[c]).abs();
                        // Of the largest on this side, each times its x².
                        let highest = (0..BLOCK).fold(0.0_f64, |high, j| {
                            high.max((columns[c][j] * (place(j) / x).powi(2)).abs())
                        });
                        // Where two rates are nearly the same, `pulse` itself is rounded there.
                        let off = (off - 3.0e-12 * peak[c]).max(0.0);
                        if off > 0.0 {
                            worst[c] = worst[c].max(off / highest);
                        }
                    }
                }
            }
        }
    }
    println!("{worst:?}");
    assert!(worst.iter().all(|off| *off < 1.0e-11), "{worst:?}");
}

#[test]
fn past_a_gaussian_the_exponentials_are_bare() {
    for (fwhm, rates) in [
        (0.3, [2.0, 0.5, 0.0]),
        (6.0, [0.3, 0.02, 0.0]),
        (40.0, [0.05, 0.9, 0.0]),
    ] {
        let own = Width {
            fwhm,
            eta: 0.0,
            by_eta: false,
        };
        let [rise, fall, _] = rates;
        for (side, [rate, other]) in [(-1.0, [rise, fall]), (1.0, [fall, rise])] {
            let begins = Bare::begins(Pulse::BackToBack, own, rate).unwrap();
            let step = 36.0 / rate / (BLOCK - 1) as f64;
            let x: [f64; BLOCK] = std::array::from_fn(|i| side * (begins + i as f64 * step));
            let mut columns = [[0.0; BLOCK]; 1 + SLOPES];
            Bare::new(side, fwhm, [rate, other]).at(&x, &mut columns);
            for (i, x) in x.into_iter().enumerate() {
                let wanted = super::pulse(Pulse::BackToBack, x, own, rates);
                for (column, wanted) in columns.iter().zip(wanted) {
                    // The slope by a rate goes through zero.
                    let size = wanted.abs().max(1.0e-2 * columns[0][i] / rate);
                    let off = (column[i] - wanted).abs() / size;
                    assert!(off < 1.0e-12, "{fwhm} {side} {x}: {} {wanted}", column[i]);
                }
            }
        }
        let lorentzian = Width {
            by_eta: true,
            ..own
        };
        assert!(Bare::begins(Pulse::BackToBack, lorentzian, rise).is_none());
        assert!(Bare::begins(Pulse::IkedaCarpenter, own, rise).is_none());
    }
}
