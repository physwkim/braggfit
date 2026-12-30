use braggfit::index::{
    Data, Filter, Peak, Search, Smoothing, Wavelengths, find, fit, merged, profile, repeated,
};

/// A generator of the same numbers every time (splitmix64).
struct Draw(u64);

impl Draw {
    fn even(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    fn normal(&mut self) -> f64 {
        (0..12).map(|_| self.even()).sum::<f64>() - 6.0
    }
}

fn peak(at: f64, height: f64, fwhm: f64) -> Peak {
    Peak {
        at,
        height,
        fwhm,
        eta: 0.4,
        ..Peak::default()
    }
}

fn places() -> Vec<f64> {
    (0..4000).map(|i| 10.0 + 0.02 * f64::from(i)).collect()
}

/// Counts of the peaks on a sloping background of a hundred counts.
fn counts(peaks: &[Peak], waves: &Wavelengths, seed: u64) -> Vec<f64> {
    let mut draw = Draw(seed);
    let counts = places().into_iter().map(|x| {
        let sum: f64 = peaks.iter().map(|p| profile(p, waves, x)).sum();
        let mean = 100.0 - 0.5 * (x - 10.0) + sum;
        (mean + mean.sqrt() * draw.normal()).round().max(0.0)
    });
    counts.collect()
}

fn made() -> Vec<Peak> {
    [
        (15.2, 900.0),
        (21.713, 12000.0),
        (30.05, 150.0),
        (30.35, 2500.0),
        (44.1, 700.0),
        (60.777, 300.0),
        (75.5, 5000.0),
    ]
    .map(|(at, height)| peak(at, height, 0.11 + 0.001 * (at - 15.0)))
    .to_vec()
}

fn agree(found: &[Peak], made: &[Peak]) {
    assert_eq!(found.len(), made.len(), "{found:#?}");
    for (found, made) in found.iter().zip(made) {
        let place = (found.at - made.at).abs();
        assert!(place < 5.0 * found.at_esd, "{found:?} of {made:?}");
        assert!(found.at_esd < 0.02, "{found:?}");
        let width = (found.fwhm - made.fwhm).abs();
        assert!(width < 5.0 * found.fwhm_esd, "{found:?} of {made:?}");
        let height = (found.height - made.height).abs();
        assert!(height < 5.0 * found.height_esd, "{found:?} of {made:?}");
    }
}

#[test]
fn every_peak_is_found_and_no_other() {
    let (x, waves) = (places(), Wavelengths::default());
    for seed in 0..10 {
        let y = counts(&made(), &waves, seed);
        let data = Data {
            places: &x,
            counts: &y,
            errors: None,
        };
        agree(
            &find(&data, &waves, &Search::default(), 0).unwrap(),
            &made(),
        );
    }
}

#[test]
fn the_peaks_do_not_depend_on_the_threads() {
    let x = places();
    let waves = Wavelengths::default();
    let y = counts(&made(), &waves, 1);
    let data = Data {
        places: &x,
        counts: &y,
        errors: None,
    };
    let search = Search::default();
    let found = [1, 3, 32].map(|n| find(&data, &waves, &search, n).unwrap());
    assert!(found[0].len() > 1 && found[1] == found[0] && found[2] == found[0]);
    let at: Vec<f64> = found[0].iter().map(|own| own.at).collect();
    let fitted = [1, 3, 32].map(|n| fit(&data, &waves, &at, &search, n).unwrap());
    assert!(fitted[1] == fitted[0] && fitted[2] == fitted[0]);
}

#[test]
fn a_second_emission_line_is_no_peak_of_its_own() {
    let x = places();
    let waves = Wavelengths(vec![[1.0, 1.0], [1.544_39 / 1.540_56, 0.5]]);
    for seed in 0..10 {
        let y = counts(&made(), &waves, seed);
        let data = Data {
            places: &x,
            counts: &y,
            errors: None,
        };
        agree(
            &find(&data, &waves, &Search::default(), 0).unwrap(),
            &made(),
        );
        let one = find(&data, &Wavelengths::default(), &Search::default(), 0).unwrap();
        assert!(one.len() > made().len());
    }
}

/// Counts are often divided by a time or a monitor.
#[test]
fn the_unit_of_the_counts_does_not_matter() {
    let (x, waves) = (places(), Wavelengths::default());
    let y = counts(&made(), &waves, 1);
    for unit in [1.0e-6, 0.002, 50.0] {
        let y: Vec<f64> = y.iter().map(|y| y * unit).collect();
        let data = Data {
            places: &x,
            counts: &y,
            errors: None,
        };
        let mut found = find(&data, &waves, &Search::default(), 0).unwrap();
        for peak in &mut found {
            peak.height /= unit;
            peak.height_esd /= unit;
        }
        agree(&found, &made());
    }
}

#[test]
fn a_place_that_is_given_is_fitted_however_weak() {
    let (x, waves) = (places(), Wavelengths::default());
    let y = counts(&made(), &waves, 3);
    let data = Data {
        places: &x,
        counts: &y,
        errors: None,
    };
    let fitted = |places: &[f64]| fit(&data, &waves, places, &Search::default(), 0);
    let found = fitted(&[50.0, 44.05, 21.75]).unwrap();
    assert_eq!(found.len(), 3);
    agree(&found[..1], &made()[1..2]);
    agree(&found[1..2], &made()[4..5]);
    assert!((found[2].at - 50.0).abs() < 0.2);
    assert!(fitted(&[5.0]).unwrap_err().0.contains("a peak at 5"));
    assert!(fitted(&[20.0, 20.0]).unwrap_err().0.contains("two peaks"));
}

#[test]
fn a_pattern_of_nothing_has_no_peaks() {
    let (x, waves) = (places(), Wavelengths::default());
    let y = counts(&[], &waves, 5);
    let refused = |y: &[f64]| {
        let data = Data {
            places: &x,
            counts: y,
            errors: None,
        };
        find(&data, &waves, &Search::default(), 0).unwrap_err().0
    };
    assert!(refused(&y).contains("no peak"), "{}", refused(&y));
    assert!(refused(&vec![0.0; x.len()]).contains("nothing above zero"));
    assert!(refused(&y[1..]).contains("not as many"));
}

/// Weak lines that overlap, where the strongest tops are blends and wider than one line.
#[test]
fn a_weak_pair_that_shows_one_broad_top_is_found_as_two() {
    let (x, waves) = (places(), Wavelengths::default());
    let alone = [(22.0, 260.0), (26.0, 420.0), (47.0, 330.0), (58.0, 280.0)];
    let blends = [
        (33.0, 2500.0),
        (39.0, 1800.0),
        (52.0, 1500.0),
        (66.0, 1300.0),
    ];
    let mut made = vec![peak(14.0, 160.0, 0.4), peak(14.56, 110.0, 0.4)];
    made.extend(alone.map(|(at, height)| peak(at, height, 0.4)));
    let blends = blends.iter();
    made.extend(blends.flat_map(|(at, h)| [peak(*at, *h, 0.4), peak(at + 0.45, 0.8 * h, 0.4)]));
    made.sort_by(|a, b| a.at.total_cmp(&b.at));
    for seed in 0..10 {
        let y = counts(&made, &waves, seed);
        // The background falls steeply towards the pair.
        let y: Vec<f64> = (x.iter().zip(&y))
            .map(|(x, y)| y + 300.0 * (-(x - 10.0) / 3.0).exp())
            .collect();
        let data = Data {
            places: &x,
            counts: &y,
            errors: None,
        };
        let found = find(&data, &waves, &Search::default(), 0).unwrap();
        let at: Vec<f64> = found.iter().map(|p| p.at).collect();
        assert_eq!(found.len(), made.len(), "{seed}: {at:.2?}");
        for (found, made) in found.iter().zip(&made) {
            let place = (found.at - made.at).abs();
            assert!(place < 0.4 * made.fwhm, "{seed}: {found:?} of {made:?}");
        }
    }
}

/// The weak line is lower than the tail of the strong one where it stands.
#[test]
fn a_line_lower_than_the_tail_it_stands_on_is_found() {
    let (x, waves) = (places(), Wavelengths::default());
    let mut made = made();
    made[5] = peak(60.777, 20000.0, 0.156);
    made.insert(6, peak(61.09, 320.0, 0.156));
    for seed in 0..10 {
        let y = counts(&made, &waves, seed);
        let data = Data {
            places: &x,
            counts: &y,
            errors: None,
        };
        agree(&find(&data, &waves, &Search::default(), 0).unwrap(), &made);
    }
}

#[test]
fn a_line_broader_than_the_others_stays_one() {
    let (x, waves) = (places(), Wavelengths::default());
    let mut made = made();
    made[4] = peak(44.1, 700.0, 0.28);
    for seed in 0..10 {
        let y = counts(&made, &waves, seed);
        let data = Data {
            places: &x,
            counts: &y,
            errors: None,
        };
        agree(&find(&data, &waves, &Search::default(), 0).unwrap(), &made);
    }
}

#[test]
fn the_lines_of_a_merged_peak_are_as_far_from_its_top_as_its_width_says() {
    let (x, waves) = (places(), Wavelengths::default());
    let mut made = made();
    let width = made[4].fwhm;
    let pair = [made[4].at, made[4].at + 0.8 * width];
    made.insert(5, peak(pair[1], made[4].height, width));
    made.extend([80.0, 84.0, 88.0].map(|at| peak(at, 900.0, 0.11 + 0.001 * (at - 15.0))));
    for seed in 0..10 {
        let y = counts(&made, &waves, seed);
        let data = Data {
            places: &x,
            counts: &y,
            errors: None,
        };
        // As one peak, as a list has it that is made by hand.
        let at: Vec<f64> = (made.iter().enumerate())
            .filter(|(i, _)| *i != 5)
            .map(|(_, p)| p.at)
            .collect();
        let found = fit(&data, &waves, &at, &Search::default(), 0).unwrap();
        let apart = merged(&found);
        for (i, (found, apart)) in found.iter().zip(&apart).enumerate() {
            let lines: &[f64] = if i == 4 { &pair } else { &[at[i]] };
            for line in lines {
                let off = (line - found.at).abs();
                assert!(
                    off < found.tolerance(true).hypot(*apart),
                    "{found:?} {apart}"
                );
            }
            assert_eq!(i == 4, *apart > 0.25 * found.fwhm, "{found:?} {apart}");
        }
        assert!((found[4].at - pair[0]).abs() > found[4].tolerance(true));
    }
}

fn smoothing() -> [Smoothing; 2] {
    let by = |(by, points)| Smoothing { by, points };
    [(Filter::Polynomial, 7), (Filter::Fourier, 6)].map(by)
}

#[test]
fn smoothing_only_tells_where_to_look() {
    let made = made();
    let waves = Wavelengths(vec![[1.0, 1.0]]);
    for seed in 0..6 {
        let counts = counts(&made, &waves, seed);
        let places = places();
        let data = Data {
            places: &places,
            counts: &counts,
            errors: None,
        };
        let plain = find(&data, &waves, &Search::default(), 0).unwrap();
        for smoothing in smoothing() {
            let search = Search {
                smoothing: Some(smoothing),
                ..Search::default()
            };
            let found = find(&data, &waves, &search, 0).unwrap();
            agree(&found, &made);
            for (found, plain) in found.iter().zip(&plain) {
                assert!((found.at - plain.at).abs() < 0.2 * plain.at_esd);
                assert!((found.at_esd / plain.at_esd - 1.0).abs() < 0.05);
            }
        }
    }
}

#[test]
fn a_smoothed_curve_keeps_what_varies_slowly_and_stops_at_a_gap() {
    let places: Vec<f64> = (0..200)
        .map(|i| f64::from(i) + if i < 80 { 0.0 } else { 50.0 })
        .collect();
    let [parabola, fourier] = smoothing();
    let bent: Vec<f64> = places.iter().map(|x| 3.0 + x * (0.2 * x - 7.0)).collect();
    for (now, own) in (parabola.curve(&places, &bent).unwrap().iter()).zip(&bent) {
        assert!((now - own).abs() < 1.0e-8 * own.abs().max(1.0));
    }
    let wave = |period: f64| -> Vec<f64> {
        let wave = |x: &f64| (std::f64::consts::TAU * x / period).cos();
        places.iter().map(wave).collect()
    };
    // What is left of a wave far from the ends.
    for (period, left) in [(60.0, 0.98), (12.0, 0.5), (6.0, 0.0), (2.5, 0.0)] {
        let given = wave(period);
        let curve = fourier.curve(&places, &given).unwrap();
        for i in 30..50 {
            assert!((curve[i] - left * given[i]).abs() < 0.01, "{period}");
        }
    }
    let step: Vec<f64> = (0..200).map(|i| if i < 80 { 0.0 } else { 9.0 }).collect();
    for by in smoothing() {
        for (now, own) in by.curve(&places, &step).unwrap().iter().zip(&step) {
            assert!((now - own).abs() < 1.0e-9);
        }
    }
}

#[test]
fn a_smoothing_that_is_none_is_refused() {
    for (by, points) in [
        (Filter::Polynomial, 6),
        (Filter::Polynomial, 3),
        (Filter::Fourier, 2),
        (Filter::Fourier, 502),
    ] {
        assert!(Smoothing { by, points }.curve(&[1.0], &[1.0]).is_err());
    }
}

/// The peaks found that are lines, and those that are part of the shape of the others.
fn told_apart(made: &[Peak], waves: &Wavelengths, seed: u64) -> [Vec<f64>; 2] {
    let (x, y) = (places(), counts(made, waves, seed));
    let data = Data {
        places: &x,
        counts: &y,
        errors: None,
    };
    let search = Search::default();
    let found = find(&data, waves, &search, 0).unwrap();
    let is_shape = repeated(&data, waves, &found, &search, 0).unwrap();
    let (shape, lines): (Vec<_>, Vec<_>) = found.iter().zip(is_shape).partition(|own| own.1);
    [lines, shape].map(|peaks| peaks.iter().map(|own| own.0.at).collect())
}

fn strong() -> Vec<Peak> {
    let lines = [(18.3, 9e3), (29.0, 2e4), (37.7, 1.4e4), (46.0, 1.7e4)];
    let more = [(55.2, 9e3), (64.9, 2e4), (73.4, 1.2e4), (82.1, 1.5e4)];
    let all = lines.into_iter().chain(more);
    all.map(|(at, height)| peak(at, height, 0.12)).collect()
}

#[test]
fn a_bump_beside_every_strong_line_is_part_of_their_shape() {
    let one = Wavelengths::default();
    let two = Wavelengths(vec![[1.0, 1.0], [1.544_39 / 1.540_56, 0.5]]);
    let tan = |at: f64| (0.5 * at).to_radians().tan();
    let in_widths = |own: &Peak| own.at - 3.8 * own.fwhm;
    let in_wavelength = |own: &Peak| own.at - 0.9 * tan(own.at);
    let places: [&dyn Fn(&Peak) -> f64; 2] = [&in_widths, &in_wavelength];
    for (waves, place) in [one, two].iter().zip(places) {
        let mut count = 0;
        for seed in 0..10 {
            let mut made = strong();
            let of = |own: &Peak| peak(place(own), 0.012 * own.height, own.fwhm);
            let bumps: Vec<Peak> = made.iter().map(of).collect();
            made.extend(bumps);
            let [lines, shape] = told_apart(&made, waves, seed);
            assert_eq!(lines.len(), strong().len(), "{seed}: {lines:?} {shape:?}");
            count += shape.len();
        }
        assert!(count > 10, "{count}");
    }
}

#[test]
fn a_weak_line_beside_one_or_two_strong_ones_is_a_line() {
    let waves = Wavelengths::default();
    for seed in 0..10 {
        let mut made = strong();
        made.push(peak(64.9 - 0.45, 500.0, 0.12));
        assert_eq!(told_apart(&made, &waves, seed)[0].len(), 9, "{seed}");
        made.push(peak(73.4 - 0.45, 350.0, 0.12));
        assert_eq!(told_apart(&made, &waves, seed)[0].len(), 10, "{seed}");
    }
}

/// Counts without scatter, of which the fit leaves nothing over.
#[test]
fn a_calculated_peak_is_found_without_and_with_a_width() {
    let places: Vec<f64> = (0..300).map(|i| 15.0 + 0.2 * f64::from(i)).collect();
    let counts: Vec<f64> = (0..300)
        .map(|i| 50.0 + 3000.0 * (-(f64::from(i - 150) / 2.0).powi(2)).exp())
        .collect();
    let sum: f64 = counts.iter().sum();
    assert!((sum - 25634.7231).abs() < 1.0e-3, "{sum}");
    let data = Data {
        places: &places,
        counts: &counts,
        errors: None,
    };
    let wide = 0.4 * std::f64::consts::LN_2.sqrt() * 2.0;
    let found = |width: Option<f64>, threads: usize| {
        let search = Search {
            width,
            ..Search::default()
        };
        find(&data, &Wavelengths::default(), &search, threads)
    };
    let all = [(None, 1), (None, 0), (Some(wide), 1), (Some(wide), 0)];
    let all = all.map(|(width, threads)| (width, threads, found(width, threads)));
    for (.., found) in &all {
        let is_it = |own: &Peak| {
            (own.at - 45.0).abs() < 1.0e-6
                && (own.height - 3000.0).abs() < 0.01
                && (own.fwhm - wide).abs() < 1.0e-5
        };
        assert!(
            matches!(found.as_deref(), Ok([own]) if is_it(own)),
            "{all:?}"
        );
    }
}
