//! Which intensities a fit takes from the data, against patterns made of known ones.

use std::sync::Arc;

use braggfit::engine::{
    Cause, Control, Extracted, Extraction, Held, HklFactor, HklFactors, Line, Magnetic, Modulated,
    Moments, Outcome, Overlap, Params, Part, Period, Phase, Radiation, Sampling, Setup, State,
    Status, Tie, Weighting, area_squares, calculate_extracted, initial_parameters, lebail,
    read_held, read_indices, rietveld,
};
use braggfit::io::Pattern;

const BACKGROUND: f64 = 200.0;

/// An orthorhombic cell with a and b as different as `apart` says, and with satellites or not.
fn made(apart: f64, wave: bool) -> (Setup, Params, Vec<Extracted>) {
    let wave = wave.then(|| group([0.0, 0.0, 0.31], &[]));
    made_of(apart, "P m m m", wave)
}

fn group(wave: [f64; 3], operations: &[&str]) -> Magnetic {
    Magnetic {
        nuclear: true,
        waves: vec![wave],
        operations: operations.iter().copied().map(String::from).collect(),
        moments: Moments::Atoms(Vec::new()),
    }
}

fn made_of(
    apart: f64,
    symbol: &str,
    magnetic: Option<Magnetic>,
) -> (Setup, Params, Vec<Extracted>) {
    let text = format!(
        "data_o\n_cell_length_a 6.0\n_cell_length_b {}\n_cell_length_c 7.7\n_cell_angle_alpha \
         90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
         _symmetry_space_group_name_H-M '{symbol}'\n",
        6.0 + apart
    );
    let mut phase = Phase::from_cif_text("o", text.into()).unwrap();
    phase.lebail = true;
    phase.magnetic = magnetic;
    let two_theta: Vec<f64> = (0..2500).map(|i| 10.0 + 0.02 * f64::from(i)).collect();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![BACKGROUND; two_theta.len()],
            sigma: None,
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.8)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 60,
        terms: Vec::new(),
    };
    let mut params = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("pattern/W", 0.01),
        ("pattern/X", 0.0),
        ("pattern/Y", 0.0),
        ("pattern/background/0", BACKGROUND),
    ] {
        params.get_mut(name).unwrap().value = value;
    }
    free(&mut params, "pattern/background/0", 0.0);
    let mut truth = fit(&setup, &params).patterns.remove(0).extracted;
    for one in &mut truth {
        let [h, k, l] = one.hkl;
        // The same for h k l and k h l.
        one.area = 200.0 * (1.0 + (3.0 * (h * h + k * k) + 5.0 * l * l) % 7.0);
    }
    let y = calculate_extracted(&setup, &params, &[truth.clone()]).unwrap();
    let y = y.into_iter().next().unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = y;
    (setup, params, truth)
}

fn free(params: &mut Params, name: &str, off: f64) {
    let param = params.get_mut(name).unwrap();
    param.value += off;
    param.state = State::Free {
        min: None,
        max: None,
    };
}

fn fit(setup: &Setup, params: &Params) -> Outcome {
    rietveld(setup, params, &Control::default()).unwrap()
}

fn with(setup: &Setup, extraction: Extraction) -> Setup {
    let mut setup = setup.clone();
    setup.phases[0].extraction = extraction;
    setup
}

fn held(list: &[Extracted], which: impl Fn(&Extracted) -> bool) -> Vec<Held> {
    let own = list.iter().filter(|one| which(one));
    // An equivalent of each, as a list from elsewhere may have it.
    own.map(|one| Held {
        hkl: [-one.hkl[0], one.hkl[1], one.hkl[2]],
        area: one.area,
    })
    .collect()
}

fn agree(found: &Outcome, truth: &[Extracted], open: impl Fn(&Extracted) -> bool) {
    assert_eq!(found.status, Status::Converged);
    let list = &found.patterns[0].extracted;
    assert_eq!(list.len(), truth.len());
    let mut opened = 0;
    for truth in truth {
        let one = list.iter().find(|one| one.hkl == truth.hkl).unwrap();
        assert_eq!(one.held, !open(truth), "{one:?}");
        match one.held {
            true => assert_eq!((one.area, one.esd), (truth.area, None)),
            false => {
                opened += 1;
                let off = (one.area - truth.area) / one.esd.unwrap();
                assert!(off.abs() < 0.05, "{one:?}: {off} esd");
            }
        }
    }
    assert!(opened > 3 && opened + 3 < list.len());
}

#[test]
fn only_the_reflections_of_a_region_are_taken_from_the_data() {
    let (setup, mut start, truth) = made(0.8, false);
    free(&mut start, "o/a", 1.0e-3);
    let region = [25.0, 45.0];
    let inside = |one: &Extracted| (region[0]..=region[1]).contains(&one.position);
    let asked = Extraction {
        region: Some(region),
        held: held(&truth, |one| !inside(one)),
        ..Extraction::default()
    };
    for whole in [false, true] {
        let setup = with(&setup, asked.clone());
        let found = match whole {
            true => lebail(&setup, &start, &Control::default()).unwrap(),
            false => fit(&setup, &start),
        };
        agree(&found, &truth, inside);
        assert!((found.params["o/a"].value - 6.0).abs() < 1.0e-5);
        assert!(
            found
                .warnings
                .iter()
                .all(|text| !text.contains("held at no"))
        );
    }
    // One that is held inside the region, and nothing said of those outside.
    let first = truth.iter().find(|one| inside(one)).unwrap();
    let setup = with(
        &setup,
        Extraction {
            region: Some(region),
            held: held(std::slice::from_ref(first), |_| true),
            ..Extraction::default()
        },
    );
    let found = fit(&setup, &start);
    for one in &found.patterns[0].extracted {
        let open = inside(one) && one.hkl != first.hkl;
        assert_eq!(one.held, !open);
        assert!(
            open || one.area
                == if one.hkl == first.hkl {
                    first.area
                } else {
                    0.0
                }
        );
    }
    assert!(
        found
            .warnings
            .iter()
            .any(|text| text.contains("held at no"))
    );
}

#[test]
fn satellites_or_the_others_alone_are_taken_from_the_data() {
    let (setup, start, truth) = made(0.8, true);
    let satellite = |one: &Extracted| one.hkl[2].fract() != 0.0;
    for (only, wanted) in [(Part::Satellites, true), (Part::Main, false)] {
        let open = |one: &Extracted| satellite(one) == wanted;
        let asked = Extraction {
            only: Some(only),
            held: held(&truth, |one| !open(one)),
            ..Extraction::default()
        };
        agree(&fit(&with(&setup, asked), &start), &truth, open);
    }
}

#[test]
fn a_magnetic_group_has_its_own_extinctions() {
    // Along a 2₁ the moments across it scatter in the odd orders, along a 2₁′ in the even ones,
    // and along the 2 in none.
    for (time, some) in [("1", true), ("-1", false)] {
        let screw = format!("x+1/2,-y+1/2,-z,{time}");
        let own = group([0.0; 3], &["-x,-y,z,1", &screw]);
        let (setup, start, truth) = made_of(0.8, "P 21 21 2", Some(own));
        let odd = |v: f64| v % 2.0 != 0.0;
        let mut alone = 0;
        for one in &truth {
            let expected = match one.hkl {
                [0.0, 0.0, _] => Cause::Nuclear,
                [h, 0.0, 0.0] | [0.0, h, 0.0] if odd(h) => Cause::Magnetic,
                [_, 0.0, 0.0] | [0.0, _, 0.0] if some => Cause::Nuclear,
                _ => Cause::Both,
            };
            assert_eq!(one.cause, expected, "{:?}", one.hkl);
            alone += usize::from(expected == Cause::Magnetic);
        }
        assert_eq!(alone > 0, some);
        for only in [
            None,
            Some(Part::Main),
            Some(Part::Satellites),
            Some(Part::Magnetic),
        ] {
            let open = |one: &Extracted| match only {
                None => true,
                Some(Part::Main) => one.cause != Cause::Magnetic,
                Some(Part::Satellites) => one.cause == Cause::Magnetic,
                Some(Part::Magnetic) => one.cause != Cause::Nuclear,
            };
            if !truth.iter().any(open) {
                continue;
            }
            let asked = Extraction {
                only,
                held: held(&truth, |one| !open(one)),
                ..Extraction::default()
            };
            let found = fit(&with(&setup, asked), &start);
            assert_eq!(found.status, Status::Converged);
            for (one, known) in found.patterns[0].extracted.iter().zip(&truth) {
                assert_eq!((one.hkl, one.held), (known.hkl, !open(known)));
                assert!((one.area - known.area).abs() < 1.0e-3 * known.area);
            }
        }
    }
}

#[test]
fn magnetic_reflections_the_laue_class_joins_have_the_multiplicity_of_all() {
    // Of 2/m the hkl of mmm are two orbits.
    let own = Magnetic {
        nuclear: false,
        ..group([0.0; 3], &["-x,-y,z,1"])
    };
    let (_, _, nuclear) = made(0.8, false);
    let (_, _, moments) = made_of(0.8, "P m m m", Some(own));
    assert!(moments.iter().any(|one| one.multiplicity == 8));
    for one in &moments {
        let same = |of: &&Extracted| of.hkl.map(f64::abs) == one.hkl.map(f64::abs);
        let of = nuclear.iter().find(same).unwrap();
        assert_eq!(one.multiplicity, of.multiplicity, "{:?}", one.hkl);
        assert_eq!(one.cause, Cause::Magnetic);
    }
}

#[test]
fn neighbours_that_overlap_share_by_their_structure_factors() {
    let (setup, start, mut truth) = made(0.002, false);
    let of = |list: &[Extracted], hkl: [f64; 3]| {
        list.iter()
            .find(|one| one.hkl.map(f64::abs) == hkl)
            .map(|one| (one.area, one.esd.unwrap_or(0.0)))
            .unwrap()
    };
    // The noise of counts puts one of a pair far above the other.
    let mut noisy = setup.clone();
    let data = Arc::make_mut(&mut noisy.data);
    let mut state = 7u64;
    for y in &mut data.intensity {
        // SplitMix64, of which twelve make one of about a normal distribution.
        let mut uniform = || {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let z = (state ^ (state >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            let z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        };
        *y += y.sqrt() * ((0..12).map(|_| uniform()).sum::<f64>() - 6.0);
    }
    let asked = Extraction {
        overlap: Some(Overlap {
            within: 0.3,
            tie: Tie::Spread(0.02),
        }),
        ..Extraction::default()
    };
    let [alone, linked] = [noisy.clone(), with(&noisy, asked.clone())].map(|own| {
        let found = fit(&own, &start);
        assert_eq!(found.status, Status::Converged);
        found.patterns.into_iter().next().unwrap().extracted
    });
    let mut worst = 0.0f64;
    for one in truth
        .iter()
        .filter(|one| one.hkl[0].abs() > one.hkl[1].abs())
    {
        let [h, k, l] = one.hkl.map(f64::abs);
        let [a, b] = [[h, k, l], [k, h, l]].map(|hkl| (of(&alone, hkl), of(&linked, hkl)));
        worst = worst.max((a.0.0 / b.0.0 - 1.0).abs());
        assert!((a.1.0 / b.1.0 - 1.0).abs() < 0.05, "{:?}", one.hkl);
        // The restraint says nothing of the sum.
        let off = a.1.0 + b.1.0 - 2.0 * one.area;
        assert!(off.abs() < 4.0 * (a.1.1 + b.1.1), "{:?}: {off}", one.hkl);
        assert!(a.1.1 < 0.5 * a.0.1, "{:?}", one.hkl);
    }
    assert!(worst > 0.3, "{worst}");
    // Lines that stand alone stay as they were.
    let (first, second) = (of(&alone, [0.0, 0.0, 1.0]), of(&linked, [0.0, 0.0, 1.0]));
    assert!((first.0 - second.0).abs() < 0.02 * first.1);

    // It gives way to data that say otherwise.
    let (setup, start, _) = made(0.2, false);
    truth = fit(&setup, &start).patterns.remove(0).extracted;
    for one in &mut truth {
        one.area = if one.hkl[0].abs() > one.hkl[1].abs() {
            4000.0
        } else {
            1000.0
        };
    }
    let mut setup = with(&setup, asked);
    let y = calculate_extracted(&setup, &start, &[truth.clone()]).unwrap();
    Arc::make_mut(&mut setup.data).intensity = y.into_iter().next().unwrap().calculated;
    setup.phases[0].extraction.overlap = Some(Overlap {
        within: 5.0,
        tie: Tie::Spread(1.4),
    });
    let found = fit(&setup, &start).patterns.remove(0).extracted;
    let ratio = of(&found, [1.0, 0.0, 0.0]).0 / of(&found, [0.0, 1.0, 0.0]).0;
    assert!((ratio - 4.0).abs() < 0.1, "{ratio}");
}

/// δ/(1 + w·c) is what a restraint of the weight w leaves of a difference δ, in data of any scale.
#[test]
fn a_weighted_restraint_counts_against_what_the_data_say_of_a_pair() {
    let (setup, start, _) = made(0.2, false);
    let mut truth = fit(&setup, &start).patterns.remove(0).extracted;
    let first = |one: &Extracted| one.hkl.map(f64::abs) == [1.0, 0.0, 0.0];
    let ratio = |scale: f64, tie: Option<f64>, truth: &mut Vec<Extracted>| {
        for one in truth.iter_mut() {
            one.area = scale * if first(one) { 4000.0 } else { 1000.0 };
        }
        let overlap = tie.map(|weight| Overlap {
            within: 5.0,
            tie: Tie::Weight(weight),
        });
        let extraction = Extraction {
            overlap,
            listed: vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            ..Extraction::default()
        };
        let mut setup = with(&setup, extraction);
        let listed: Vec<Extracted> = (truth.iter())
            .filter(|one| first(one) || one.hkl.map(f64::abs) == [0.0, 1.0, 0.0])
            .cloned()
            .collect();
        let y = calculate_extracted(&setup, &start, &[listed]).unwrap();
        let data = Arc::make_mut(&mut setup.data);
        data.intensity = y.into_iter().next().unwrap().calculated;
        data.sigma = Some(vec![scale; data.intensity.len()]);
        let mut fixed = start.clone();
        for param in fixed.values_mut() {
            param.state = State::Fixed;
        }
        let found = fit(&setup, &fixed).patterns.remove(0).extracted;
        let of = |hkl: [f64; 3]| {
            let one = found.iter().find(|one| one.hkl.map(f64::abs) == hkl);
            one.map(|one| one.area / one.factor).unwrap()
        };
        let [a, b] = [of([1.0, 0.0, 0.0]), of([0.0, 1.0, 0.0])];
        (a - b) / scale
    };
    let free = ratio(1.0, None, &mut truth);
    let left = [0.05, 0.1].map(|weight| free / ratio(1.0, Some(weight), &mut truth) - 1.0);
    // Of two lines that hardly touch, 2 w (1 − D/(5 FWHM))².
    let of = |k: f64| {
        let one = truth
            .iter()
            .find(|one| one.hkl.map(f64::abs) == [1.0 - k, k, 0.0]);
        one.map(|one| (one.position, one.width)).unwrap()
    };
    let ((at, wide), (other, also)) = (of(0.0), of(1.0));
    let near = 1.0 - (at - other).abs() / (2.5 * (wide + also));
    let wanted = 2.0 * 0.05 * near.powi(2);
    assert!((left[0] / wanted - 1.0).abs() < 0.02, "{left:?} {wanted}");
    assert!((left[1] / left[0] - 2.0).abs() < 1.0e-3, "{left:?}");
    let larger = free / ratio(1000.0, Some(0.05), &mut truth) - 1.0;
    assert!((larger / left[0] - 1.0).abs() < 1.0e-3, "{larger} {left:?}");
    assert!(ratio(1.0, Some(1.0e8), &mut truth).abs() < 1.0e-5 * free);
}

/// Three lines apart from each other, so that χ² is a sum of K (F² − truth)² over them.
#[test]
fn a_weighted_restraint_ties_every_two_within_its_reach() {
    let (setup, start, mut truth) = made(0.2, false);
    let of = |list: &[Extracted], n: usize| {
        let mut hkl = [0.0; 3];
        hkl[n] = 1.0;
        let is = |one: &&Extracted| one.hkl.map(f64::abs) == hkl;
        list.iter().find(is).unwrap().clone()
    };
    truth = [0, 1, 2].map(|n| of(&truth, n)).to_vec();
    let sizes = [1.0, 3.0, 8.0];
    for (one, size) in truth.iter_mut().zip(sizes) {
        one.area = 1000.0 * size * one.factor;
    }
    let within = 60.0;
    let weight = 0.5;
    let extraction = Extraction {
        overlap: Some(Overlap {
            within,
            tie: Tie::Weight(weight),
        }),
        listed: vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        ..Extraction::default()
    };
    let mut setup = with(&setup, extraction);
    let curve = |list: Vec<Extracted>| {
        let y = calculate_extracted(&setup, &start, &[list]).unwrap();
        y.into_iter().next().unwrap().calculated
    };
    let curvature = truth.iter().zip(sizes).map(|(one, size)| {
        let y = curve(vec![one.clone()]);
        let slopes = y.iter().map(|y| (y - BACKGROUND) / (1000.0 * size));
        slopes.map(|slope| slope * slope).sum::<f64>()
    });
    let curvature: Vec<f64> = curvature.collect();
    let y = curve(truth.clone());
    let data = Arc::make_mut(&mut setup.data);
    data.sigma = Some(vec![1.0; y.len()]);
    data.intensity = y;
    setup.weighting = None;
    let mut fixed = start.clone();
    for param in fixed.values_mut() {
        param.state = State::Fixed;
    }
    let found = fit(&setup, &fixed).patterns.remove(0).extracted;
    let found = [0, 1, 2].map(|n| of(&found, n));
    let sizes_found = [0, 1, 2].map(|n| found[n].area / found[n].factor);
    let mut tied = 0;
    for i in 0..3 {
        let own = curvature[i] * (sizes_found[i] - 1000.0 * sizes[i]);
        let mut sum = own;
        for j in (0..3).filter(|j| *j != i) {
            let distance = (found[i].position - found[j].position).abs();
            let near = 1.0 - distance / (within * 0.5 * (found[i].width + found[j].width));
            assert!(near > 0.0);
            tied += 1;
            let stiff = weight * near.powi(2) * (curvature[i] * curvature[j]).sqrt();
            sum += stiff * (sizes_found[i] - sizes_found[j]);
        }
        assert!(sum.abs() < 1.0e-3 * own.abs(), "{i}: {sum} of {own}");
    }
    assert_eq!(tied, 6);
}

#[test]
fn a_weighted_restraint_reaches_as_far_as_the_width_without_the_phase() {
    let (mut setup, _, _) = made(0.2, false);
    setup.phases[0].own_widths = true;
    let mut start = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("pattern/W", 0.01),
        ("o/W", 0.03),
        ("pattern/background/0", 200.0),
    ] {
        start.get_mut(name).unwrap().value = value;
    }
    for name in ["pattern/X", "pattern/Y", "o/X", "o/Y"] {
        start.get_mut(name).unwrap().value = 0.0;
    }
    let mut truth = fit(&setup, &start).patterns.remove(0).extracted;
    let is = |one: &Extracted, hkl: [f64; 3]| one.hkl.map(f64::abs) == hkl;
    let pair = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    for one in &mut truth {
        one.area = if is(one, pair[0]) { 4000.0 } else { 1000.0 };
    }
    let y = calculate_extracted(&setup, &start, &[truth.clone()]).unwrap();
    Arc::make_mut(&mut setup.data).intensity = y.into_iter().next().unwrap().calculated;
    let [a, b] = pair.map(|hkl| truth.iter().find(|one| is(one, hkl)).unwrap());
    // Four times the variance, so twice the width.
    let of_pattern = 0.25 * (a.width + b.width);
    let distance = (a.position - b.position).abs();
    let ratio = |fraction: f64, tie: Tie| {
        let within = distance / (fraction * of_pattern);
        let overlap = Some(Overlap { within, tie });
        let extraction = Extraction {
            overlap,
            ..Extraction::default()
        };
        let found = fit(&with(&setup, extraction), &start).patterns.remove(0);
        let [a, b] = pair.map(|hkl| {
            let one = found.extracted.iter().find(|one| is(one, hkl)).unwrap();
            one.area / one.factor
        });
        a / b
    };
    let stiff = Tie::Weight(1.0e8);
    assert!((ratio(0.9, stiff) - 1.0).abs() < 1.0e-3);
    let free = ratio(1.1, stiff);
    assert!(free > 3.0, "{free}");
    assert!((ratio(1.9, Tie::Spread(1.0e-4)) - 1.0).abs() < 0.01);
}

#[test]
fn a_weighted_restraint_without_a_width_to_count_in_is_told() {
    let (mut setup, _, _) = made(0.2, false);
    setup.phases[0].own_widths = true;
    setup.phases[0].extraction.overlap = Some(Overlap {
        within: 5.0,
        tie: Tie::Weight(1.0),
    });
    let mut start = initial_parameters(&setup).unwrap();
    for name in ["U", "V", "W", "X", "Y"] {
        start.get_mut(&format!("pattern/{name}")).unwrap().value = 0.0;
    }
    start.get_mut("o/W").unwrap().value = 0.03;
    let told = |start: &Params| {
        let warnings = fit(&setup, start).warnings;
        warnings.iter().any(|text| text.contains("no width"))
    };
    assert!(told(&start));
    start.get_mut("pattern/W").unwrap().value = 0.01;
    assert!(!told(&start));
}

/// A start where the two are too far apart for the restraint, or the first is outside the region.
#[test]
fn the_refined_cell_tells_what_is_tied_and_inside() {
    let (mut setup, start, _) = made(0.2, false);
    let mut truth = fit(&setup, &start).patterns.remove(0).extracted;
    let is = |one: &Extracted, hkl: [f64; 3]| one.hkl.map(f64::abs) == hkl;
    let pair = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    for one in &mut truth {
        one.area = if is(one, pair[0]) { 4000.0 } else { 1000.0 };
    }
    let y = calculate_extracted(&setup, &start, &[truth.clone()]).unwrap();
    Arc::make_mut(&mut setup.data).intensity = y.into_iter().next().unwrap().calculated;
    let [a, b] = pair.map(|hkl| truth.iter().find(|one| is(one, hkl)).unwrap());
    let distance = (a.position - b.position).abs();
    let mut off = start.clone();
    let cell = off.get_mut("o/b").unwrap();
    cell.value += 0.003;
    cell.state = State::Free {
        min: None,
        max: None,
    };
    let of = |setup: &Setup| {
        let found = fit(setup, &off);
        assert_eq!(found.status, Status::Converged, "{:?}", found.warnings);
        assert!((found.params["o/b"].value - 6.2).abs() < 3.0e-4);
        let own = &found.patterns[0].extracted;
        pair.map(|hkl| {
            let one = own.iter().find(|one| is(one, hkl)).unwrap();
            (one.area / one.factor, one.held)
        })
    };
    let tied = Extraction {
        overlap: Some(Overlap {
            within: 1.005 * distance / (0.5 * (a.width + b.width)),
            tie: Tie::Spread(1.0e-4),
        }),
        ..Extraction::default()
    };
    let [first, second] = of(&with(&setup, tied));
    assert!(
        (first.0 / second.0 - 1.0).abs() < 0.01,
        "{first:?} {second:?}"
    );
    // The larger cell brings 0 1 0 to a lower angle than it has.
    let inside = Extraction {
        region: Some([b.position - 0.003, 60.0]),
        ..Extraction::default()
    };
    let [_, second] = of(&with(&setup, inside));
    assert!(!second.1 && second.0 > 0.0, "{second:?}");
}

#[test]
fn what_cannot_be_held_is_refused() {
    let (setup, start, _) = made(0.8, false);
    let refused = |extraction: Extraction| {
        let setup = with(&setup, extraction);
        rietveld(&setup, &start, &Control::default())
            .unwrap_err()
            .to_string()
    };
    let one = |hkl, area| Extraction {
        held: vec![Held { hkl, area }],
        ..Extraction::default()
    };
    assert!(refused(one([1.0, 0.0, 0.0], -1.0)).contains("1 0 0"));
    let mut twice = one([1.0, 0.0, 1.0], 1.0);
    twice.held.extend(one([1.0, 0.0, -1.0], 1.0).held);
    assert!(refused(twice).contains("twice"));
    let region = |region| Extraction {
        region: Some(region),
        ..Extraction::default()
    };
    assert!(refused(region([30.0, 20.0])).contains("region"));
    let overlap = |within, spread| Extraction {
        overlap: Some(Overlap {
            within,
            tie: Tie::Spread(spread),
        }),
        ..Extraction::default()
    };
    assert!(refused(overlap(0.1, 0.0)).contains("above zero"));
    let read = |text: &str| serde_json::from_str::<Overlap>(text);
    let weighted = Overlap {
        within: 0.1,
        tie: Tie::Weight(2.0),
    };
    let text = r#"{"within":0.1,"weight":2.0}"#;
    assert_eq!(serde_json::to_string(&weighted).unwrap(), text);
    assert_eq!(read(text).unwrap(), weighted);
    for text in [
        r#"{"within":0.1}"#,
        r#"{"within":0.1,"weight":2.0,"spread":1.0}"#,
    ] {
        assert!(read(text).unwrap_err().to_string().contains("either"));
    }
    let found = fit(&with(&setup, one([1.0, 0.5, 0.0], 3.0)), &start);
    assert!(
        found
            .warnings
            .iter()
            .any(|text| text.contains("1 of 1 held"))
    );

    let (mut unit, start, _) = made(0.002, false);
    unit.weighting = Some(Weighting::Unit);
    let unit = with(&unit, overlap(0.3, 1.0));
    let error = rietveld(&unit, &start, &Control::default()).unwrap_err();
    assert!(error.to_string().contains("unit weights"), "{error}");

    let text = "# from elsewhere\n 1 0 0  25.5 0.3\n\n0, 0.5, 1, 7\n";
    let read = read_held(text).unwrap();
    let wanted = [([1.0, 0.0, 0.0], 25.5), ([0.0, 0.5, 1.0], 7.0)];
    assert!(read.iter().map(|one| (one.hkl, one.area)).eq(wanted));
    assert!(
        read_held("1 0 0\n")
            .unwrap_err()
            .to_string()
            .contains("line 1")
    );
}

#[test]
fn the_squares_of_the_areas_are_those_of_the_profile() {
    let (mut setup, _, _) = made(0.004, false);
    let text = "data_p\n_cell_length_a 5.1\n_cell_length_b 5.1\n_cell_length_c 5.1\n\
                _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                _symmetry_space_group_name_H-M 'P m -3 m'\n";
    let mut other = Phase::from_cif_text("p", text.into()).unwrap();
    other.lebail = true;
    setup.phases.push(other);
    let mut params = initial_parameters(&setup).unwrap();
    for name in ["pattern/X", "pattern/Y"] {
        params.get_mut(name).unwrap().value = 0.0;
    }
    let outcome = lebail(&setup, &params, &Control::default()).unwrap();
    let squares = area_squares(&setup, &outcome, 0, "o").unwrap();
    let fitted = &outcome.patterns[0];
    let count = squares.reflections.len();
    assert!(count > 20 && count < fitted.extracted.len());
    assert!(squares.normal.iter().any(|row| row.len() > 1));

    for step in [0.0, 1.0, 2.5] {
        let areas: Vec<f64> = (0..count)
            .map(|i| step * (30.0 + 170.0 * ((i * 7) % 5) as f64))
            .collect();
        let mut form = squares.rest;
        for (i, (row, right)) in squares.normal.iter().zip(&squares.right).enumerate() {
            let below: f64 = row
                .iter()
                .zip(&areas[i + 1 - row.len()..])
                .map(|(n, a)| n * a)
                .sum();
            let own = row[row.len() - 1] * areas[i];
            form += areas[i] * (2.0 * below - own - 2.0 * right);
        }

        let mut list = fitted.extracted.clone();
        for one in list.iter_mut().filter(|one| one.phase == "o") {
            let place = squares
                .reflections
                .iter()
                .position(|own| own.hkl == one.hkl);
            one.area = areas[place.unwrap()];
        }
        let made = calculate_extracted(&setup, &outcome.params, &[list]).unwrap();
        let observed = &setup.data.intensity;
        let direct: f64 = (observed.iter().zip(&made[0].calculated))
            .map(|(y, c)| (y - c).powi(2) / y)
            .sum();
        assert!((form / direct - 1.0).abs() < 1.0e-6, "{form} {direct}");
    }
}

#[test]
fn a_reflection_that_a_factor_takes_away_is_not_extracted() {
    let (mut setup, start, mut truth) = made(0.8, false);
    let gone = truth[2].hkl;
    truth[2].area = 0.0;
    let y = calculate_extracted(&setup, &start, &[truth.clone()]).unwrap();
    Arc::make_mut(&mut setup.data).intensity = y.into_iter().next().unwrap().calculated;
    let factors = [HklFactor {
        hkl: gone,
        value: 0.0,
    }];
    let known = HklFactors::new(0, &setup.phases[0], &factors).unwrap();
    setup.terms.push(Arc::new(known));
    let found = fit(&setup, &start).patterns.remove(0).extracted;
    for (one, truth) in found.iter().zip(&truth) {
        assert_eq!(one.held, one.hkl == gone, "{one:?}");
        assert!((one.area - truth.area).abs() < 0.1, "{one:?}");
    }

    let factors: Vec<_> = (truth.iter().step_by(3))
        .map(|one| HklFactor {
            hkl: one.hkl,
            value: 1.0,
        })
        .collect();
    let known = HklFactors::new(0, &setup.phases[0], &factors).unwrap();
    setup.terms = vec![Arc::new(known.with_only_listed())];
    let found = fit(&setup, &start).patterns.remove(0).extracted;
    for one in &found {
        let listed = factors.iter().any(|own| own.hkl == one.hkl);
        assert_eq!(one.held, !listed, "{one:?}");
    }
}

#[test]
fn only_listed_reflections_are_taken_from_the_data() {
    for wave in [false, true] {
        let (mut setup, start, mut truth) = made(0.8, wave);
        let wanted: Vec<[f64; 3]> = truth.iter().step_by(4).map(|one| one.hkl).collect();
        for one in &mut truth {
            if !wanted.contains(&one.hkl) {
                one.area = 0.0;
            }
        }
        let y = calculate_extracted(&setup, &start, &[truth.clone()]).unwrap();
        Arc::make_mut(&mut setup.data).intensity = y.into_iter().next().unwrap().calculated;
        // An equivalent of each, and one that the data do not reach.
        let mut listed: Vec<_> = wanted.iter().map(|&[h, k, l]| [h, -k, l]).collect();
        listed.push([9.0, 0.0, 0.0]);
        let asked = Extraction {
            listed,
            ..Extraction::default()
        };
        let found = fit(&with(&setup, asked), &start);
        agree(&found, &truth, |one| wanted.contains(&one.hkl));
        let said = |text: &str| found.warnings.iter().any(|own| own.contains(text));
        assert!(said("1 of the") && said("9 0 0"), "{:?}", found.warnings);
    }
}

#[test]
fn reflections_at_one_place_keep_the_ratio_they_start_from() {
    let (setup, params, truth) = made(0.0, false);
    let of = |hkl: [f64; 3], area: f64| Held { hkl, area };
    let is = |one: &Extracted, hkl: [f64; 3]| one.hkl.map(f64::abs) == hkl;
    let area = |found: &Outcome, hkl: [f64; 3]| {
        let list = &found.patterns[0].extracted;
        list.iter().find(|one| is(one, hkl)).unwrap().area
    };
    let [first, second, alone] = [[1.0, 2.0, 0.0], [2.0, 1.0, 0.0], [0.0, 0.0, 2.0]];
    let list = |areas: [f64; 2]| vec![of(first, areas[0]), of(second, areas[1])];
    let twice = [list([1.0, 1.0]), vec![of([-1.0, 2.0, 0.0], 3.0)]].concat();
    let none = [list([0.0, 5.0]), vec![of(alone, 0.0)]].concat();
    for (start, share) in [
        (Vec::new(), 0.5),
        (list([4.0, 1.0]), 0.8),
        (twice, 0.8),
        (none, 0.0),
    ] {
        let asked = Extraction {
            start,
            ..Extraction::default()
        };
        let found = fit(&with(&setup, asked), &params);
        let sum = area(&found, first) + area(&found, second);
        let true_sum: f64 = (truth.iter())
            .filter(|one| is(one, first) || is(one, second))
            .map(|one| one.area)
            .sum();
        assert!((sum / true_sum - 1.0).abs() < 1.0e-4, "{sum} {true_sum}");
        assert!(
            (area(&found, first) / sum - share).abs() < 1.0e-3,
            "{share}"
        );
        let own = truth.iter().find(|one| is(one, alone)).unwrap().area;
        assert!((area(&found, alone) / own - 1.0).abs() < 1.0e-3);
    }
    let asked = Extraction {
        start: vec![of(first, 0.0)],
        ..Extraction::default()
    };
    let error = rietveld(&with(&setup, asked), &params, &Control::default()).unwrap_err();
    assert!(error.to_string().contains("zero"), "{error}");
}

#[test]
fn a_list_of_indices_is_read() {
    let read = read_indices("# h k l\n1 0 0 25.5\n\n0,1,0.31\n").unwrap();
    assert_eq!(read, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.31]]);
    let error = read_indices("1 0 0\n1 0\n").unwrap_err().to_string();
    assert!(error.contains("line 2"), "{error}");
}

#[test]
fn reflections_that_the_phase_cannot_have_are_refused() {
    let wave = [0.0, 0.0, 0.31];
    let modulated = Modulated {
        operations: ["-x,-y,-z,-x4,1", "-x,-y,z,x4,1", "-x,y,-z,-x4,1"]
            .map(String::from)
            .to_vec(),
        wave,
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: Vec::new(),
    };
    let nuclear = |nuclear: bool| {
        Some(Magnetic {
            nuclear,
            ..group(wave, &[])
        })
    };
    let all = [Part::Main, Part::Satellites, Part::Magnetic];
    for (magnetic, modulated, has) in [
        (None, None, [true, false, false]),
        (None, Some(modulated), [true, true, false]),
        (nuclear(true), None, [true, true, true]),
        (nuclear(false), None, [false, true, true]),
    ] {
        let (mut setup, ..) = made(0.8, false);
        setup.phases[0].magnetic = magnetic;
        setup.phases[0].modulated = modulated;
        for (only, has) in all.into_iter().zip(has) {
            setup.phases[0].extraction.only = Some(only);
            let made = initial_parameters(&setup).map(|_| ());
            assert_eq!(made.is_ok(), has, "{only:?} {made:?}");
        }
    }
}
