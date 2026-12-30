use super::*;
use crate::engine::sampling::Bins;
use crate::engine::terms::{Effect, PseudoVoigt};

const FLOOR: f64 = 1.0e-7;
const EIGHT_LN_2: f64 = 8.0 * LN_2;

const SYMMETRIC: [Symmetric; 7] = [
    Symmetric::Gaussian,
    Symmetric::Lorentzian,
    Symmetric::ModifiedLorentzian,
    Symmetric::IntermediateLorentzian,
    Symmetric::PseudoVoigt { eta: [0.3, 0.004] },
    Symmetric::PearsonVii {
        m: [1.2, 9.0, 300.0],
    },
    Symmetric::ThompsonCoxHastings,
];
const ASYMMETRY: Asymmetry = Asymmetry {
    p: [0.05, 0.01, -0.04, 0.02],
    below: 120.0,
};
const SPLIT: Split = Split {
    eta: [0.2, 0.003],
    eta_right: [0.6, -0.002],
    wider: [0.002, -0.001, 0.003],
};

const VOIGT: VoigtWidths = VoigtWidths {
    u: 0.002,
    v: -0.001,
    w: 0.001,
    x: 0.01,
    y: 0.02,
};
const HALVES: [HalfWidths; 2] = [
    HalfWidths {
        u: 0.002,
        v: -0.001,
        w: 0.001,
        eta: 0.2,
        eta_slope: 0.003,
    },
    HalfWidths {
        u: 0.001,
        v: 0.0,
        w: 0.003,
        eta: 0.7,
        eta_slope: -0.002,
    },
];

const TRIPLE: Triple = Triple {
    eta: [0.3, 0.004],
    satellites: [0.2, 0.35],
    offset: 0.003,
};

const ANGLES: [f64; 2] = [20.0, 120.0];

/// Tabulated in [`numerical`] at the two angles: a Gaussian, and 1/cosh with a longer tail at the
/// high angles. The FWHM of the second is 1.05.
fn tabulated(u: f64) -> [f64; 2] {
    [
        (-4.0 * LN_2 * u * u).exp(),
        1.0 / (u * if u < 0.0 { 2.8 } else { 2.4 }).cosh(),
    ]
}

fn numerical(asymmetry: Option<Asymmetry>) -> PeakShape {
    let table = (-500..=600).map(|i| {
        let u = 0.02 * f64::from(i);
        let [first, second] = tabulated(u);
        vec![u, 3.0 * first, 500.0 * second]
    });
    let numerical = Numerical::new(ANGLES.into(), table.collect()).unwrap();
    PeakShape::Numerical(Arc::new(numerical), asymmetry)
}

fn every() -> Vec<Analytic> {
    let symmetric = SYMMETRIC
        .iter()
        .flat_map(|s| [None, Some(ASYMMETRY)].map(|asymmetry| PeakShape::Symmetric(*s, asymmetry)));
    symmetric
        .chain([
            PeakShape::Split(SPLIT),
            PeakShape::Folded(Folded::Split(SPLIT, InstrumentWidths::Angles(VOIGT))),
            PeakShape::Folded(Folded::ThompsonCoxHastings {
                left: HALVES[0],
                right: HALVES[1],
            }),
            PeakShape::Triple(TRIPLE, None),
            PeakShape::Triple(TRIPLE, Some(ASYMMETRY)),
            numerical(None),
            numerical(Some(ASYMMETRY)),
        ])
        .map(|shape| Analytic {
            along: Along::Angle,
            shape,
            floor: FLOOR,
            span: [0.0, 180.0],
            owner: "pattern".into(),
        })
        .collect()
}

/// Over times and over energies, at places as those of the angles.
fn every_on_an_axis() -> Vec<Analytic> {
    let own = |along: Along| {
        let squares = along == Along::Spacing;
        // Of the second and the first power of what the variance goes by.
        let [second, first] = if squares {
            [1.0e-11, 1.0e-7]
        } else {
            [2.0e-7, 1.0e-5]
        };
        let split = Split {
            wider: [second, -0.5 * first, 0.003],
            ..SPLIT
        };
        let instrument = AxisWidths {
            sigma0: 0.001,
            sigma1: first,
            sigma2: second,
            sigma_over_d2: if squares { 0.2 } else { 0.0 },
            sigma_times_d: if squares { 1.0e-5 } else { 0.0 },
            gamma0: 0.01,
            gamma1: 1.0e-4,
            gamma2: 1.0e-6,
        };
        let halves = HALVES.map(|half| HalfWidths {
            u: second,
            v: first,
            ..half
        });
        let [left, right] = halves;
        let symmetric = SYMMETRIC.map(|shape| PeakShape::Symmetric(shape, None));
        let shapes = symmetric.into_iter().chain([
            PeakShape::Split(split),
            PeakShape::Folded(Folded::Split(split, InstrumentWidths::Axis(instrument))),
            PeakShape::Folded(Folded::ThompsonCoxHastings { left, right }),
            numerical(None),
        ]);
        shapes.map(move |shape| {
            assert_eq!(along.refuses(&shape), None);
            Analytic {
                along,
                shape,
                floor: FLOOR,
                span: [0.0, 180.0],
                owner: "pattern".into(),
            }
        })
    };
    own(Along::Spacing).chain(own(Along::Energy)).collect()
}

fn values(shape: &Analytic) -> Vec<f64> {
    shape.parameters().iter().map(|p| p.default).collect()
}

/// Widths that depend on the position and on two parameters a, b.
fn widths(position: f64, [a, b]: [f64; 2]) -> Widths {
    Widths {
        variance: Effect {
            value: 0.002 + a * position * position,
            by_two_theta: 2.0 * a * position,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![position * position, 0.0],
        },
        lorentzian: Effect {
            value: 0.03 + a + b * position,
            by_two_theta: b,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![1.0, position],
        },
        form: None,
    }
}

const BROADENING: [f64; 2] = [1.0e-6, 4.0e-4];

fn points(x: &[f64]) -> Nodes {
    Nodes::new(x, Bins::Point, 1, &[], "°").unwrap()
}

/// Of peaks that lie at their Bragg angles.
fn profile(
    shape: &dyn Shape,
    x: &[f64],
    peaks: &[[f64; 2]],
    broadening: [f64; 2],
    values: &[f64],
) -> Profile {
    let peaks: Vec<_> = peaks.iter().map(|&[at, i]| [i, at, at]).collect();
    moved(shape, x, &peaks, broadening, values)
}

/// Of peaks given by intensity, position and Bragg angle.
fn moved(
    shape: &dyn Shape,
    x: &[f64],
    peaks: &[[f64; 3]],
    broadening: [f64; 2],
    values: &[f64],
) -> Profile {
    let [intensity, position, angle] =
        [0, 1, 2].map(|i| peaks.iter().map(|p| p[i]).collect::<Vec<_>>());
    let widths: Vec<Widths> = angle.iter().map(|p| widths(*p, broadening)).collect();
    let slopes = [0, 1].map(|i| {
        let of = |(w, intensity): (&Widths, &f64)| {
            let [variance, lorentzian] =
                [&w.variance, &w.lorentzian].map(|part| part.by_parameters[i]);
            let mut all = Broadening::default();
            all[..2].copy_from_slice(&[variance, lorentzian].map(|by| intensity * by));
            all
        };
        widths.iter().zip(&intensity).map(of).collect::<Vec<_>>()
    });
    let one_by_one = |peak: usize| -> Vec<Moves> {
        let [first, second, third] = [0, 1, 2].map(|i| LOCAL * peak + i);
        vec![
            (first, [1.0, 0.0, 0.0]),
            (second, [0.0, 1.0, 0.0]),
            (third, [0.0, 0.0, 1.0]),
        ]
    };
    let moves: Vec<_> = (0..intensity.len()).map(one_by_one).collect();
    let peaks = Peaks {
        position: &position,
        angle: &angle,
        intensity: &intensity,
        widths: &widths.iter().collect::<Vec<_>>(),
        tails: &[],
        broadening: &slopes,
        moves: &moves,
        rows: LOCAL * moves.len(),
        heights: true,
    };
    shape.profile(&points(x), &peaks, values).unwrap()
}

fn grid(position: f64, step: f64, count: i32) -> Vec<f64> {
    (-count..=count)
        .map(|i| position + step * (f64::from(i) + 0.3))
        .collect()
}

/// ∫ f over both sides of 0 by the midpoint rule in t with x = c tan t, which reaches infinity.
fn integral(c: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    let step = 0.5 * PI / f64::from(n);
    let half = |sign: f64| -> f64 {
        (0..n)
            .map(|i| {
                let t = (f64::from(i) + 0.5) * step;
                f(sign * c * t.tan()) * c * step / t.cos().powi(2)
            })
            .sum()
    };
    half(-1.0) + half(1.0)
}

/// The asymmetry leaves the area of a shape that is even about the peak alone.
#[test]
fn every_area_is_one() {
    let uneven = |shape: &PeakShape| {
        matches!(
            shape,
            PeakShape::Triple(_, Some(_)) | PeakShape::Numerical(_, Some(_))
        )
    };
    for shape in every().into_iter().filter(|own| !uneven(&own.shape)) {
        for position in [15.0, 60.0, 130.0] {
            let q = shape
                .quantities(position, &widths(position, BROADENING), &values(&shape))
                .unwrap();
            let at = shape.at(&q.value);
            let area = integral(q.value[0], |x| at(x).value);
            assert!(
                (area - 1.0).abs() < 1.0e-6,
                "{:?} {position}: {area}",
                shape.shape
            );
        }
    }
}

/// Where a rising function between 0 and 1 is `wanted`.
fn root(wanted: f64, f: impl Fn(f64) -> f64) -> f64 {
    let (mut low, mut high) = (0.0, 1.0);
    for _ in 0..100 {
        let middle = 0.5 * (low + high);
        if f(middle) < wanted {
            low = middle;
        } else {
            high = middle;
        }
    }
    low
}

/// The definitions without their constants, which are measured: the half width by bisection and
/// the area by quadrature.
fn by_definition(shape: &Analytic, position: f64, x: f64) -> f64 {
    let bell = |form: &dyn Fn(f64) -> f64| -> (f64, f64) {
        let (mut low, mut high) = (0.0, 100.0);
        for _ in 0..100 {
            let middle = 0.5 * (low + high);
            if form(middle) > 0.5 * form(0.0) {
                low = middle;
            } else {
                high = middle;
            }
        }
        (2.0 * low, integral(1.0, form))
    };
    let gaussian = |u: f64| (-u * u).exp();
    let power = |m: f64| move |u: f64| (1.0 + u * u).powf(-m);
    let (gaussian_bell, lorentzian_bell) = (bell(&gaussian), bell(&power(1.0)));
    let scaled = |form: &dyn Fn(f64) -> f64, (width, area): (f64, f64), h: f64, x: f64| {
        form(x * width / h) * width / (h * area)
    };
    let w = widths(position, BROADENING);
    let (v, l) = (w.variance.value + FLOOR, w.lorentzian.value);
    let single = |v: f64| 0.5346 * l + (0.2166 * l * l + EIGHT_LN_2 * v).sqrt();
    let mixed = |h: f64, eta: f64, x: f64| {
        eta * scaled(&power(1.0), lorentzian_bell, h, x)
            + (1.0 - eta) * scaled(&gaussian, gaussian_bell, h, x)
    };
    let voigt = |g: f64, l: f64| {
        let terms = [1.0, 2.69269, 2.42843, 4.47163, 0.07842, 1.0];
        let sum: f64 = (0..6)
            .zip(terms)
            .map(|(i, c)| c * g.powi(5 - i) * l.powi(i))
            .sum();
        sum.powf(0.2)
    };
    let share = |r: f64| 1.36603 * r - 0.47719 * r * r + 0.11116 * r.powi(3);
    // Of the FWHM and the share of the height on the two sides.
    let split = |sides: [(f64, f64); 2]| {
        let side = |x: f64| {
            let (h, eta) = sides[usize::from(x >= 0.0)];
            eta * power(1.0)(x * lorentzian_bell.0 / h)
                + (1.0 - eta) * gaussian(x * gaussian_bell.0 / h)
        };
        side(x) / integral(sides[0].0, side)
    };
    // The areas under a height and a FWHM of 1.
    let [area_g, area_l] = [gaussian_bell, lorentzian_bell].map(|(width, area)| area / width);
    let apart = |(h, eta): (f64, f64)| {
        let area = eta * area_l / (eta * area_l + (1.0 - eta) * area_g);
        let l = h * root(area, share);
        (h * root(h, |g| voigt(h * g, l)), l)
    };
    let together = |(g, l): (f64, f64)| {
        let h = voigt(g, l);
        let area = share(l / h);
        let parts = [area / area_l, (1.0 - area) / area_g];
        (h, parts[0] / (parts[0] + parts[1]))
    };
    let caglioti = |[u, v, w]: [f64; 3]| {
        let t = match shape.along {
            Along::Angle => (0.5 * position).to_radians().tan(),
            Along::Spacing => position * position,
            Along::Energy => position,
        };
        u * t * t + v * t + w
    };
    let factor = |h: f64, asymmetry: &Option<Asymmetry>| {
        asymmetry.filter(|a| position < a.below).map_or(1.0, |a| {
            let z = x / h;
            let fa = 2.0 * z * (-z * z).exp();
            let fb = 2.0 * (2.0 * z * z - 3.0) * fa;
            1.0 + (a.p[0] * fa + a.p[1] * fb) / (0.5 * position).to_radians().tan()
                + (a.p[2] * fa + a.p[3] * fb) / position.to_radians().tan()
        })
    };
    match &shape.shape {
        PeakShape::Folded(Folded::Split(s, i)) => {
            let own = |(h, eta)| {
                let (g, l) = apart((h, eta));
                let theta = (0.5 * position).to_radians();
                let (more, broader) = match i {
                    InstrumentWidths::Angles(i) => (
                        caglioti([i.u, i.v, i.w]),
                        i.x / theta.cos() + i.y * theta.tan(),
                    ),
                    InstrumentWidths::Axis(i) => (
                        caglioti([i.sigma2, i.sigma1, i.sigma0])
                            + i.sigma_over_d2 / position.powi(2)
                            + i.sigma_times_d * position,
                        i.gamma0 + i.gamma1 * position + i.gamma2 * position.powi(2),
                    ),
                };
                together(((g * g + EIGHT_LN_2 * more).sqrt(), l + broader))
            };
            split([
                own((single(v), s.eta[0] + s.eta[1] * position)),
                own((
                    single(v + caglioti(s.wider)),
                    s.eta_right[0] + s.eta_right[1] * position,
                )),
            ])
        }
        PeakShape::Folded(Folded::ThompsonCoxHastings { left, right }) => {
            split([left, right].map(|i| {
                let h = (EIGHT_LN_2 * caglioti([i.u, i.v, i.w])).sqrt();
                let (g, more) = apart((h, i.eta + i.eta_slope * position));
                together(((g * g + EIGHT_LN_2 * v).sqrt(), l + more))
            }))
        }
        PeakShape::Numerical(_, asymmetry) => {
            let share = ((position - ANGLES[0]) / (ANGLES[1] - ANGLES[0])).clamp(0.0, 1.0);
            let [first, second] = [0, 1].map(|i| {
                let area = integral(1.0, |u| tabulated(u)[i]);
                tabulated(x / single(v))[i] / (area * single(v))
            });
            factor(single(v), asymmetry) * ((1.0 - share) * first + share * second)
        }
        PeakShape::Split(s) => {
            let right = s.eta_right[0] + s.eta_right[1] * position;
            split([
                (single(v), s.eta[0] + s.eta[1] * position),
                (single(v + caglioti(s.wider)), right),
            ])
        }
        PeakShape::Triple(t, asymmetry) => {
            // S/(d cos θ) with S = λ Δλ/λ, in radians.
            let (sine, cosine) = (0.5 * position).to_radians().sin_cos();
            let wavelength = 1.5;
            let spacing = 0.5 * wavelength / sine;
            let [above, below] = t.satellites;
            let parts = [
                (1.0 - above - below, 0.0),
                (above, t.offset),
                (below, -t.offset),
            ];
            let one = |(weight, offset): (f64, f64)| {
                let moved = (offset * wavelength / (spacing * cosine)).to_degrees();
                weight * mixed(single(v), t.eta[0] + t.eta[1] * position, x - moved)
            };
            let sum: f64 = parts.into_iter().map(one).sum();
            factor(single(v), asymmetry) * sum
        }
        PeakShape::Symmetric(symmetric, asymmetry)
        | PeakShape::Diverging(symmetric, asymmetry, _) => {
            let seven = |m: f64, x: f64| scaled(&power(m), bell(&power(m)), single(v), x);
            let (h, value) = match symmetric {
                Symmetric::Gaussian => (single(v), mixed(single(v), 0.0, x)),
                Symmetric::Lorentzian => (single(v), mixed(single(v), 1.0, x)),
                Symmetric::ModifiedLorentzian => (single(v), seven(2.0, x)),
                Symmetric::IntermediateLorentzian => (single(v), seven(1.5, x)),
                Symmetric::PseudoVoigt { eta } => {
                    (single(v), mixed(single(v), eta[0] + eta[1] * position, x))
                }
                Symmetric::PearsonVii { m } => {
                    let m = m[0] + m[1] / position + m[2] / (position * position);
                    (single(v), seven(m, x))
                }
                Symmetric::ThompsonCoxHastings => {
                    let g = (EIGHT_LN_2 * v).sqrt();
                    let h = voigt(g, l);
                    (h, mixed(h, share(l / h), x))
                }
            };
            value * factor(h, asymmetry)
        }
    }
}

/// A pseudo-Voigt function taken apart and folded is that of the sums, down to pure ones.
#[test]
fn a_side_comes_apart_into_what_it_was_made_of() {
    for parts in [[0.002, 0.0], [0.002, 0.03], [0.002, 0.3], [1.0e-6, 0.3]] {
        let ([h, eta], _) = put_together(parts).unwrap();
        let (found, _) = taken_apart(h, eta);
        let near = |i: usize| (found[i] - parts[i]).abs() < 1.0e-5 * h * [h, 1.0][i];
        assert!(near(0) && near(1), "{found:?} is not {parts:?}");
    }
    let (pure, _) = taken_apart(0.2, 1.0);
    assert!(
        pure[0] < 1.0e-12 && (pure[1] - 0.2).abs() < 1.0e-5,
        "{pure:?}"
    );
}

/// The rule against the convolution itself, by quadrature, of a sample and an instrument alike on
/// both sides.
#[test]
fn a_folded_shape_is_near_the_convolution() {
    let (h, eta) = (0.12, 0.6);
    let instrument = [0.0015, 0.05];
    let sample = |x: f64| {
        eta / (1.0 + 4.0 * (x / h).powi(2)) + (1.0 - eta) * (-4.0 * LN_2 * (x / h).powi(2)).exp()
    };
    // A Voigt function is a Gaussian folded with a Lorentzian; a Lorentzian of a sum of widths is
    // that of one folded with that of the other.
    let step = 0.002;
    let nodes = || (-3000..=3000).map(|i| step * f64::from(i));
    let lorentzian = |x: f64| {
        let half = 0.5 * instrument[1];
        half / (PI * (half * half + x * x))
    };
    let gaussian =
        |x: f64| (-0.5 * x * x / instrument[0]).exp() / (2.0 * PI * instrument[0]).sqrt();
    let voigt: Vec<f64> = nodes()
        .map(|x| {
            let near = (-150..=150).map(|j| step * f64::from(j));
            near.map(|t| gaussian(t) * lorentzian(x - t)).sum::<f64>() * step
        })
        .collect();
    let area = integral(h, sample);
    let convolution = |x: f64| -> f64 {
        nodes()
            .zip(&voigt)
            .map(|(t, v)| sample(x - t) * v)
            .sum::<f64>()
            * step
            / area
    };
    let (parts, _) = taken_apart(h, eta);
    let ([h, eta], _) = put_together([parts[0] + instrument[0], parts[1] + instrument[1]]).unwrap();
    let q = [h, eta, h, eta, 0.0, 0.0, 0.0];
    let top = convolution(0.0);
    for i in 0..60 {
        let x = 0.01 * f64::from(i);
        let [found, expected] = [split(x, &q).value, convolution(x)];
        assert!(
            (found - expected).abs() < 0.01 * top,
            "{x}: {found} is not {expected} of {top}"
        );
    }
}

#[test]
fn shapes_follow_their_definitions() {
    for shape in every().into_iter().chain(every_on_an_axis()) {
        for position in [25.0, 130.0] {
            let x = grid(position, 0.02, 12);
            let y = profile(&shape, &x, &[[position, 1.0]], BROADENING, &values(&shape))
                .accumulation
                .y;
            let height = y.iter().copied().fold(0.0, f64::max);
            for (x, y) in x.iter().zip(y) {
                let expected = by_definition(&shape, position, x - position);
                assert!(
                    (y - expected).abs() < 1.0e-4 * height,
                    "{:?} at {x}: {y} is not {expected}",
                    shape.shape
                );
            }
        }
    }
}

#[test]
fn derivatives_are_those_of_the_pattern() {
    for shape in every().into_iter().chain(every_on_an_axis()) {
        let (intensity, position, angle) = (250.0, 37.4, 37.0);
        let own = values(&shape);
        let x = grid(position, 0.017, 60);
        let y = |change: &dyn Fn(&mut [f64])| {
            let mut all = vec![intensity, position, angle, BROADENING[0], BROADENING[1]];
            all.extend(&own);
            change(&mut all);
            let (peak, own) = ([all[0], all[1], all[2]], &all[5..]);
            moved(&shape, &x, &[peak], [all[3], all[4]], own)
                .accumulation
                .y
        };
        let found = moved(
            &shape,
            &x,
            &[[intensity, position, angle]],
            BROADENING,
            &own,
        );
        let Accumulation { global, moved, .. } = &found.accumulation;
        assert_eq!((found.broadening, found.own), (0, 2));
        let points = x.len();
        assert_eq!(global.len(), 2 + own.len());
        let mut steps = vec![1.0, 1.0e-4, 1.0e-3, 1.0e-8, 1.0e-6];
        steps.extend(shape.parameters().iter().map(|p| match p.name.as_str() {
            "pattern/m" => 1.0e-3,
            "pattern/m_1" => 1.0e-2,
            "pattern/m_2" => 1.0,
            "pattern/eta_slope" | "pattern/eta_right_slope" => 1.0e-4,
            "pattern/wider_U" => 1.0e-5 / shape.along.powers(angle)[0][0].max(1.0),
            "pattern/wider_V" => 1.0e-5 / shape.along.powers(angle)[1][0].max(1.0),
            "pattern/wider_W" => 1.0e-5,
            "pattern/satellite_offset" => 1.0e-6,
            _ => 1.0e-3,
        }));
        for (i, step) in steps.into_iter().enumerate() {
            let column: Vec<f64> = if i < LOCAL {
                let mut column = moved[i].clone();
                if i > 0 {
                    column.iter_mut().for_each(|value| *value *= intensity);
                }
                if i == 2 && shape.along != Along::Angle {
                    // The slope of the widths by the place comes from what broadens the line.
                    let [a, b] = BROADENING;
                    for (k, value) in column.iter_mut().enumerate() {
                        let by_lorentzian = global[1][k] / angle;
                        let by_variance = (global[0][k] - by_lorentzian) / (angle * angle);
                        *value += 2.0 * a * angle * by_variance + b * by_lorentzian;
                    }
                }
                column
            } else {
                global[i - LOCAL].clone()
            };
            let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(|n: f64| y(&|all| all[i] += n * step));
            let largest = column.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
            assert!(largest > 0.0, "{:?} parameter {i}", shape.shape);
            for k in 0..points {
                let expected = (a[k] - 8.0 * b[k] + 8.0 * c[k] - d[k]) / (12.0 * step);
                assert!(
                    (column[k] - expected).abs() < 1.0e-6 * largest,
                    "{:?} parameter {i} at {}: {} is not {expected} (largest {largest})",
                    shape.shape,
                    x[k] - position,
                    column[k]
                );
            }
        }
    }
}

#[test]
fn numbers_that_are_no_profile_are_refused() {
    let table = |x: [f64; 3], y: [f64; 3]| x.iter().zip(y).map(|(x, y)| vec![*x, y]).collect();
    let good = || table([-1.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    assert!(Numerical::new(vec![50.0], good()).is_ok());
    for (angles, table, reason) in [
        (vec![], good(), "three or more"),
        (vec![50.0, 60.0], good(), "three or more"),
        (vec![f64::NAN], good(), "finite"),
        (
            vec![50.0],
            table([-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            "increase",
        ),
        (
            vec![50.0],
            table([0.0, 1.0, 2.0], [0.0, 1.0, 0.0]),
            "both sides",
        ),
        (
            vec![50.0],
            table([-1.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
            "area",
        ),
    ] {
        let error = Numerical::new(angles, table).unwrap_err();
        assert!(error.contains(reason), "{error}");
    }
}

/// Against the function that PhaseSmith calculates.
#[test]
fn thompson_cox_hastings_is_the_shape_of_the_engine() {
    let shape = Analytic {
        along: Along::Angle,
        shape: PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, None),
        floor: FLOOR,
        span: [0.0, 180.0],
        owner: "pattern".into(),
    };
    let engine = PseudoVoigt::plain(FLOOR);
    let x = grid(50.0, 0.05, 400);
    let peaks = [[48.0, 100.0], [51.0, 30.0]];
    let [ours, theirs] = [&shape as &dyn Shape, &engine]
        .map(|shape| profile(shape, &x, &peaks, BROADENING, &[]).accumulation);
    let near = |a: &[f64], b: &[f64]| {
        let largest = b.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        assert_eq!(a.len(), b.len());
        for (a, b) in a.iter().zip(b) {
            assert!((a - b).abs() < 1.0e-9 * largest, "{a} is not {b}");
        }
    };
    near(&ours.y, &theirs.y);
    for (ours, theirs) in ours.moved.iter().zip(&theirs.moved) {
        near(ours, theirs);
    }
    let w = widths(48.0, BROADENING);
    assert!(
        (shape.fwhm(90.0, &w, &[]).unwrap()[0] - engine.fwhm(90.0, &w, &[]).unwrap()[0]).abs()
            < 1.0e-12
    );
}

fn of_pattern(start: [f64; 2]) -> crate::engine::terms::Divergence {
    crate::engine::terms::Divergence {
        owner: "pattern".into(),
        start,
    }
}

/// Without the divergence that of `Analytic`, with it the product with the skewed factor, and above
/// `below` nothing.
#[test]
fn the_asymmetry_multiplies_the_axial_profile() {
    let skewed = Asymmetry {
        p: [-0.04, 0.01, 0.02, -0.005],
        below: 60.0,
    };
    let form = |asymmetry| Analytic {
        along: Along::Angle,
        shape: PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, asymmetry),
        floor: FLOOR,
        span: [0.0, 180.0],
        owner: "pattern".into(),
    };
    let analytic = form(Some(skewed));
    let engine = |axial, asymmetry| PseudoVoigt {
        form: form(asymmetry),
        axial,
    };
    let of = |shape: &dyn Shape, position: f64, values: &[f64]| {
        let x = grid(position, 0.02, 200);
        let peaks = [[position, 1.0]];
        (
            profile(shape, &x, &peaks, BROADENING, values)
                .accumulation
                .y,
            x,
        )
    };
    let heights = [0.02, 0.03];
    let all = [&heights[..], &skewed.p[..]].concat();
    for position in [25.0, 48.0, 70.0] {
        let (expected, _) = of(&analytic, position, &skewed.p);
        let (found, _) = of(&engine(None, Some(skewed)), position, &skewed.p);
        let near = |a: &[f64], b: &[f64]| {
            let largest = b.iter().copied().fold(0.0, f64::max);
            assert!(
                a.iter()
                    .zip(b)
                    .all(|(a, b)| (a - b).abs() < 1.0e-9 * largest)
            );
        };
        near(&found, &expected);
        let (axial, x) = of(&engine(Some(of_pattern(heights)), None), position, &heights);
        let (found, _) = of(
            &engine(Some(of_pattern(heights)), Some(skewed)),
            position,
            &all,
        );
        let w = widths(position, BROADENING);
        let fwhm = analytic.fwhm(position, &w, &skewed.p).unwrap()[0];
        let [tan, tan2] = [0.5, 1.0].map(|k| (k * position).to_radians().tan());
        let expected: Vec<f64> = (x.iter().zip(&axial))
            .map(|(x, y)| {
                let z = (x - position) / fwhm;
                let fa = 2.0 * z * (-z * z).exp();
                let fb = 2.0 * (2.0 * z * z - 3.0) * fa;
                let [a, b, c, d] = skewed.p;
                let on = f64::from(u8::from(position < skewed.below));
                y * (1.0 + on * ((a * fa + b * fb) / tan + (c * fa + d * fb) / tan2))
            })
            .collect();
        near(&found, &expected);
    }
}

/// A pseudo-Voigt function of the H and η that Thompson, Cox and Hastings give at one place.
#[test]
fn the_divergence_spreads_any_pseudo_voigt_function() {
    let (position, heights) = (25.0, [0.02, 0.03]);
    let x = grid(position, 0.02, 200);
    let of = |symmetric, broadening: Widths, own: &[f64]| {
        let form = Analytic {
            along: Along::Angle,
            shape: PeakShape::Symmetric(symmetric, None),
            floor: 0.0,
            span: [0.0, 180.0],
            owner: "pattern".into(),
        };
        let shape = PseudoVoigt {
            form,
            axial: Some(of_pattern(heights)),
        };
        let peaks = Peaks {
            intensity: &[1.0],
            position: &[position],
            angle: &[position],
            widths: &[&broadening],
            tails: &[],
            broadening: &[],
            moves: &[vec![]],
            rows: 0,
            heights: false,
        };
        let values = [&heights[..], own].concat();
        shape
            .profile(&points(&x), &peaks, &values)
            .unwrap()
            .accumulation
            .y
    };
    let [[fwhm, ..], [eta, ..]] = thompson_cox_hastings(0.002, 0.03).unwrap();
    let both = |variance, lorentzian| Widths {
        variance: Effect::constant(variance, 0),
        lorentzian: Effect::constant(lorentzian, 0),
        form: None,
    };
    let expected = of(Symmetric::ThompsonCoxHastings, both(0.002, 0.03), &[]);
    let own = [eta - 0.004 * position, 0.004];
    let found = of(
        Symmetric::PseudoVoigt { eta: own },
        both(fwhm * fwhm / EIGHT_LN_2, 0.0),
        &own,
    );
    let largest = expected.iter().copied().fold(0.0, f64::max);
    for (a, b) in found.iter().zip(&expected) {
        assert!((a - b).abs() < 1.0e-12 * largest, "{a} is not {b}");
    }
}

/// At more points than one block has.
#[test]
fn a_pattern_is_the_sum_of_its_peaks() {
    let x = grid(60.0, 0.1, 300);
    for shape in every() {
        for count in [1, 5, 17] {
            let peaks: Vec<[f64; 2]> = (0..count as u32)
                .map(|i| [35.0 + 3.0 * f64::from(i), 1.0 + f64::from(i)])
                .collect();
            let own = values(&shape);
            let all = profile(&shape, &x, &peaks, BROADENING, &own).accumulation;
            assert_eq!(all.heights.len(), count);
            let mut sum = vec![0.0; x.len()];
            for (peak, heights) in peaks.iter().zip(&all.heights) {
                let one = profile(&shape, &x, &[*peak], BROADENING, &own).accumulation;
                let mut alone = vec![0.0; x.len()];
                for (y, height) in alone[heights.start..].iter_mut().zip(&heights.values) {
                    *y = peak[1] * height;
                }
                assert_eq!(alone, one.y);
                sum.iter_mut().zip(one.y).for_each(|(a, b)| *a += b);
            }
            for (a, b) in all.y.iter().zip(sum) {
                assert!((a - b).abs() < 1.0e-12 * b.abs().max(1.0));
            }
        }
    }
}

/// What decides which reflections outside the data are kept.
#[test]
fn no_tail_is_above_a_lorentzian_times_its_excess() {
    let position = 40.0;
    let mut heavier = 0;
    for m in [0.6, 1.0, 3.0] {
        let pearson = PeakShape::Symmetric(Symmetric::PearsonVii { m: [m, 0.0, 0.0] }, None);
        let own = Analytic {
            along: Along::Angle,
            shape: pearson,
            floor: FLOOR,
            span: [0.0, 180.0],
            owner: "pattern".into(),
        };
        for shape in every().into_iter().chain([own]) {
            let values = values(&shape);
            let widths = widths(position, BROADENING);
            let [low, high] = shape.fwhm(position, &widths, &values).unwrap();
            let half = 0.25 * (low + high);
            for distance in [2.0, 10.0, 50.0] {
                let excess = shape.excess(distance, position, &widths, &values).unwrap();
                let x = [position - distance, position + distance];
                let y = profile(&shape, &x, &[[position, 1.0]], BROADENING, &values)
                    .accumulation
                    .y;
                let lorentzian = half / PI / (distance * distance + half * half);
                let highest = y[0].max(y[1]);
                assert!(highest <= lorentzian * excess * (1.0 + 1.0e-9), "{shape:?}");
                if excess > 1.0 {
                    heavier += 1;
                    assert!(highest > lorentzian * excess * (1.0 - 1.0e-9), "{shape:?}");
                }
            }
        }
    }
    assert!(heavier > 0);
}

#[test]
fn asymmetry_ends_at_its_limit() {
    let below = ASYMMETRY.below;
    let of = |asymmetry| Analytic {
        along: Along::Angle,
        shape: PeakShape::Symmetric(Symmetric::PseudoVoigt { eta: [0.4, 0.0] }, asymmetry),
        floor: FLOOR,
        span: [0.0, 180.0],
        owner: "pattern".into(),
    };
    let (skewed, plain) = (of(Some(ASYMMETRY)), of(None));
    let same = |position: f64| {
        let x = grid(position, 0.02, 20);
        let y = |s: &Analytic| {
            profile(s, &x, &[[position, 1.0]], BROADENING, &values(s))
                .accumulation
                .y
        };
        y(&skewed) == y(&plain)
    };
    assert!(!same(below - 1.0e-6));
    assert!(same(below));
    assert!(same(below + 10.0));
}

#[test]
fn a_negative_first_parameter_widens_the_low_angle_side() {
    let shape = Analytic {
        along: Along::Angle,
        shape: PeakShape::Symmetric(
            Symmetric::Gaussian,
            Some(Asymmetry {
                p: [-0.05, 0.0, 0.0, 0.0],
                below: 180.0,
            }),
        ),
        floor: FLOOR,
        span: [0.0, 180.0],
        owner: "pattern".into(),
    };
    let x = [29.9, 30.1];
    let y = profile(&shape, &x, &[[30.0, 1.0]], BROADENING, &values(&shape))
        .accumulation
        .y;
    assert!(y[0] > y[1]);
}

#[test]
fn a_pearson_function_without_an_area_is_refused() {
    let at = |m: f64| {
        let shape = Analytic {
            along: Along::Angle,
            shape: PeakShape::Symmetric(Symmetric::PearsonVii { m: [m, 0.0, 0.0] }, None),
            floor: FLOOR,
            span: [0.0, 180.0],
            owner: "pattern".into(),
        };
        shape
            .quantities(40.0, &widths(40.0, BROADENING), &[m, 0.0, 0.0])
            .is_ok()
    };
    assert!(at(0.51));
    assert!(!at(0.5));
    assert!(!at(f64::NAN));
}

/// Γ(1)/Γ(½), Γ(3/2)/Γ(1), Γ(2)/Γ(3/2) and Γ(20)/Γ(39/2).
#[test]
fn the_ratio_of_gamma_functions() {
    let root = PI.sqrt();
    let mut twenty = 1.0 / root;
    for i in 1..20 {
        twenty *= f64::from(i) / (f64::from(i) - 0.5);
    }
    for (m, ratio) in [
        (1.0, 1.0 / root),
        (1.5, 0.5 * root),
        (2.0, 2.0 / root),
        (20.0, twenty),
    ] {
        assert!((half_step(m)[0].exp() / ratio - 1.0).abs() < 1.0e-12, "{m}");
    }
    // ψ(1) − ψ(½) = 2 ln 2
    assert!((half_step(1.0)[1] - 2.0 * LN_2).abs() < 1.0e-12);
}

#[test]
fn slopes_are_finite_without_a_lorentzian_part() {
    for shape in every() {
        let w = Widths {
            variance: Effect {
                value: 0.002,
                by_two_theta: 0.0,
                by_wavelength: 0.0,
                by_cell: [0.0; 6],
                by_parameters: Vec::new(),
            },
            lorentzian: Effect {
                value: 0.0,
                by_two_theta: 0.0,
                by_wavelength: 0.0,
                by_cell: [0.0; 6],
                by_parameters: Vec::new(),
            },
            form: None,
        };
        let q = shape.quantities(40.0, &w, &values(&shape)).unwrap();
        assert!(
            q.by_variance
                .iter()
                .chain(&q.by_lorentzian)
                .all(|d| d.is_finite())
        );
        // The width of an instrument comes on top.
        if !matches!(shape.shape, PeakShape::Folded(_)) {
            assert!((q.value[0] - (EIGHT_LN_2 * (0.002 + FLOOR)).sqrt()).abs() < 1.0e-12);
        }
    }
}

/// The parts of a side put together again are that side, whichever share of the shape η is.
#[test]
fn the_parts_of_a_width_make_it_again() {
    let mut without = 0;
    for shape in every() {
        for position in ANGLES {
            let (at, own) = (widths(position, BROADENING), values(&shape));
            let sides = shape.fwhm(position, &at, &own).unwrap();
            let Some(parts) = shape.voigt(position, &at, &own).unwrap() else {
                without += 1;
                continue;
            };
            let q = shape.quantities(position, &at, &own).unwrap().value;
            for (side, fwhm) in sides.into_iter().enumerate() {
                let [gaussian, lorentzian] = [parts.gaussian[side], parts.lorentzian[side]];
                if gaussian == 0.0 {
                    assert_eq!(lorentzian, fwhm, "{:?}", shape.shape);
                    continue;
                }
                let made = thompson_cox_hastings(gaussian.powi(2) / EIGHT_LN_2, lorentzian);
                let [[whole, ..], [share, ..]] = made.unwrap();
                assert!((whole / fwhm - 1.0).abs() < 1.0e-5, "{:?}", shape.shape);
                let eta = match shape.shape {
                    PeakShape::Split(_) | PeakShape::Folded(_) => of_area(q[2 * side + 1])[0],
                    PeakShape::Symmetric(Symmetric::Gaussian, _)
                    | PeakShape::Diverging(Symmetric::Gaussian, ..) => 0.0,
                    _ => q[1],
                };
                assert!(
                    (share - eta).abs() < 1.0e-5,
                    "{:?}: {share} {eta}",
                    shape.shape
                );
            }
        }
    }
    assert!(without > 0);
}
