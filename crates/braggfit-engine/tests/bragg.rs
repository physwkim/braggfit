use std::path::Path;
use std::sync::Arc;

use braggfit_engine::{
    Amount, DirectedPart, LeastMeasured, Line, Listed, Listing, Observed, Params, Phase, Radiation,
    Reflection, Sampling, Setup, SizeShape, StrainLaw, TermSpec, Weighting, calculate,
    initial_parameters, observed_intensities,
};
use braggfit_io::Pattern;

const BACKGROUND: f64 = 100.0;

/// LaB6 once for every name, scale and cell, with data that are the calculated pattern.
fn made(phases: &[(&str, f64, f64)], lines: Vec<Line>) -> (Setup, Params) {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/LaB6.cif");
    let two_theta: Vec<f64> = (0..4500).map(|i| 18.0 + 0.01 * f64::from(i)).collect();
    let phases_of = phases.iter().map(|(name, ..)| {
        let mut phase = Phase::from_cif(name, &cif).unwrap();
        phase.anomalous.table = false;
        phase
    });
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            sigma: None,
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines,
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: phases_of.collect(),
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 10,
        terms: Vec::new(),
    };
    let mut truth = initial_parameters(&setup).unwrap();
    let mut set = |name: &str, value| truth.get_mut(name).unwrap().value = value;
    set("pattern/W", 4.0e-3);
    set("pattern/X", 0.0);
    set("pattern/background/0", BACKGROUND);
    for (name, scale, a) in phases {
        set(&format!("{name}/scale"), *scale);
        set(&format!("{name}/a"), *a);
    }
    Arc::make_mut(&mut setup.data).intensity = calculate(&setup, &truth).unwrap().calculated;
    (setup, truth)
}

fn one() -> (Setup, Params) {
    made(&[("g", 1.0, 4.157)], vec![Line::sharp(1.5406)])
}

fn observed(setup: &Setup, params: &Params) -> Observed {
    observed_intensities(setup, params, &[]).unwrap().remove(0)
}

fn at(found: &Observed, hkl: [f64; 3]) -> &Reflection {
    let mut own = found.reflections.iter();
    own.find(|r| r.hkl.map(f64::abs) == hkl).unwrap()
}

fn close(a: f64, b: f64, within: f64) {
    assert!((a - b).abs() <= within * b.abs().max(1.0e-300), "{a} {b}");
}

/// Changes what the data have above the background from `from` to `to`.
fn change(setup: &mut Setup, [from, to]: [f64; 2], by: impl Fn(f64) -> f64) {
    let data = Arc::make_mut(&mut setup.data);
    for (x, y) in data.two_theta.iter().zip(&mut data.intensity) {
        if (from..to).contains(x) {
            *y = BACKGROUND + by(*y - BACKGROUND);
        }
    }
}

fn keep(setup: &mut Setup, wanted: impl Fn(f64) -> bool) {
    let data = Arc::make_mut(&mut setup.data);
    let points = data.two_theta.iter().zip(&data.intensity);
    let points = points.filter(|(x, _)| wanted(**x));
    let (two_theta, intensity) = points.map(|(x, y)| (*x, *y)).unzip();
    (data.two_theta, data.intensity) = (two_theta, intensity);
}

#[test]
fn a_perfect_model_observes_what_it_calculates() {
    let doublet = || {
        let mut second = Line::sharp(1.5444);
        second.weight = 0.5;
        vec![Line::sharp(1.5406), second]
    };
    for lines in [vec![Line::sharp(1.5406)], doublet()] {
        let (setup, params) = made(&[("g", 1.0, 4.157)], lines);
        let found = observed(&setup, &params);
        assert!(found.reflections.len() > 5);
        for one in &found.reflections {
            if let Some(observed) = one.observed {
                close(observed, one.calculated, 1.0e-9);
            }
        }
        assert!(
            found.phases[0].bragg.unwrap() < 1.0e-9,
            "{:?}",
            found.phases
        );
        // The area of the curve is that of the reflections, the second line among it.
        let sum: f64 = (setup.data.intensity.iter())
            .map(|y| 0.01 * (y - BACKGROUND))
            .sum();
        let lines: f64 = setup.lines.iter().map(|line| line.weight).sum();
        let inside = found.reflections.iter();
        let areas: f64 = inside.map(|r| r.calculated * r.measured).sum();
        close(sum, areas * lines, 3.0e-3);
        close(at(&found, [0.0, 1.0, 1.0]).measured, 1.0, 3.0e-3);
    }
}

/// By hand: 011 has 1.5 times its calculated area A and nothing else differs, so R is 0.5 A over
/// the sum of all areas plus 0.5 A.
#[test]
fn bragg_r_of_one_wrong_reflection_is_that_by_hand() {
    let (mut setup, params) = one();
    let place = at(&observed(&setup, &params), [0.0, 1.0, 1.0]).position;
    change(&mut setup, [place - 2.0, place + 2.0], |net| 1.5 * net);
    let found = observed(&setup, &params);
    let changed = at(&found, [0.0, 1.0, 1.0]);
    close(changed.observed.unwrap(), 1.5 * changed.calculated, 1.0e-9);
    let other = at(&found, [1.0, 1.0, 1.0]);
    close(other.observed.unwrap(), other.calculated, 1.0e-9);
    let sum: f64 = (found.reflections.iter())
        .filter(|r| r.observed.is_some())
        .map(|r| r.calculated * r.measured)
        .sum();
    let more = 0.5 * changed.calculated * changed.measured;
    close(found.phases[0].bragg.unwrap(), more / (sum + more), 1.0e-9);
}

#[test]
fn overlapping_lines_share_a_point_by_what_they_are_calculated_to_have() {
    let both = [("g", 3.0, 4.157), ("h", 1.0, 4.163)];
    let lines = || vec![Line::sharp(1.5406)];
    let (mut setup, params) = made(&both, lines());
    let place = at(&observed(&setup, &params), [0.0, 1.0, 1.0]).position;
    let range = |x: f64| (place - 2.0..place + 2.0).contains(&x);
    // The phases differ in what the data have too much.
    change(&mut setup, [place, place + 2.0], |net| 2.0 * net);
    keep(&mut setup, range);
    let found = observed(&setup, &params);
    let alone = both.map(|phase| {
        let (mut setup, _) = made(&[phase], lines());
        keep(&mut setup, range);
        let curve = setup.data.intensity.iter();
        curve.map(|y| y - BACKGROUND).collect::<Vec<_>>()
    });
    for (own, (name, ..)) in both.iter().enumerate() {
        let (mut shared, mut area) = (0.0, 0.0);
        for (i, y) in setup.data.intensity.iter().enumerate() {
            let calculated = alone[0][i] + alone[1][i];
            if calculated > 0.0 {
                shared += alone[own][i] * (y - BACKGROUND) / calculated;
            }
            area += alone[own][i];
        }
        let mut reflections = found.reflections.iter();
        let one = reflections.find(|r| r.phase == *name && r.measured > 0.5);
        let one = one.unwrap();
        close(
            one.observed.unwrap() / one.calculated,
            shared / area,
            1.0e-6,
        );
        assert!((1.05..1.95).contains(&(shared / area)));
    }
    // Two at one place keep their ratio.
    let (mut setup, params) = made(&[("g", 3.0, 4.157), ("h", 1.0, 4.157)], lines());
    change(&mut setup, [0.0, 180.0], |net| 2.0 * net);
    let found = observed(&setup, &params);
    for own in &found.phases {
        close(own.bragg.unwrap(), 0.5, 1.0e-9);
    }
}

#[test]
fn only_what_was_measured_counts() {
    let (whole, params) = one();
    let before = observed(&whole, &params);
    let place = at(&before, [0.0, 1.0, 1.0]).position;
    // Wrong in the data, but excluded.
    let mut setup = whole.clone();
    change(&mut setup, [place - 2.0, place + 2.0], |net| 9.0 * net);
    keep(&mut setup, |x| !(place - 2.0..place + 2.0).contains(&x));
    let found = observed(&setup, &params);
    let gone = found.reflections.iter();
    let gone = gone.filter(|r| (r.position - place).abs() < 1.0);
    for one in gone {
        assert_eq!((one.observed, one.measured), (None, 0.0));
    }
    assert!(found.phases[0].bragg.unwrap() < 1.0e-9);
    // The pattern ends in the middle of the line, and has 1.2 times it up to there.
    let mut setup = whole;
    change(&mut setup, [place - 2.0, 180.0], |net| 1.2 * net);
    keep(&mut setup, |x| x < place);
    let found = observed(&setup, &params);
    let cut = at(&found, [0.0, 1.0, 1.0]);
    assert!((cut.measured - 0.5).abs() < 0.05, "{}", cut.measured);
    close(
        cut.calculated,
        at(&before, [0.0, 1.0, 1.0]).calculated,
        1.0e-9,
    );
    close(cut.observed.unwrap(), 1.2 * cut.calculated, 1.0e-9);
}

#[test]
fn a_reflection_measured_in_part_can_be_left_out() {
    let (whole, params) = one();
    let place = at(&observed(&whole, &params), [0.0, 1.0, 1.0]).position;
    let mut setup = whole;
    change(&mut setup, [0.0, place + 2.0], |net| 1.2 * net);
    keep(&mut setup, |x| x > place);
    let with = observed(&setup, &params);
    assert!(with.phases[0].bragg.unwrap() > 1.0e-3);
    setup.terms = vec![Arc::new(LeastMeasured::new(0.95).unwrap())];
    let without = observed(&setup, &params);
    assert!(without.phases[0].bragg.unwrap() < 1.0e-9);
    assert!(without.phases[0].structure_factor.unwrap() < 1.0e-9);
    assert_eq!(without.phases[0].share, with.phases[0].share);
    let kept: Vec<_> = (with.reflections.iter())
        .filter(|r| r.measured >= 0.95)
        .cloned()
        .collect();
    assert!(!kept.is_empty() && kept.len() < with.reflections.len());
    assert_eq!(without.reflections, kept);
    for share in [0.0, 1.01, f64::NAN] {
        assert!(LeastMeasured::new(share).is_err(), "{share}");
    }
}

#[test]
fn a_pattern_of_background_alone_has_no_intensities_and_no_r_factor() {
    let (mut setup, params) = one();
    change(&mut setup, [0.0, 180.0], |_| 0.0);
    let found = observed(&setup, &params);
    let line = at(&found, [0.0, 1.0, 1.0]);
    assert!(line.calculated > 0.0);
    assert!(line.observed.unwrap().abs() < 1.0e-9 * line.calculated);
    let own = &found.phases[0];
    assert_eq!(
        (own.bragg, own.structure_factor, own.share),
        (None, None, None)
    );
}

/// By hand, as above: 011 has 1.44 times its area, so 1.2 times its F.
#[test]
fn r_of_f_and_the_squares_are_those_by_hand() {
    let (mut setup, params) = one();
    let place = at(&observed(&setup, &params), [0.0, 1.0, 1.0]).position;
    change(&mut setup, [place - 2.0, place + 2.0], |net| 1.44 * net);
    let found = observed(&setup, &params);
    let changed = at(&found, [0.0, 1.0, 1.0]);
    let squared = changed.squared.unwrap();
    close(changed.squared_observed().unwrap(), 1.44 * squared, 1.0e-9);
    // Lengths of the atoms of LaB6 at 0 and at (x, 1/2, 1/2), without displacements.
    let phase = &setup.phases[0];
    let sum = braggfit_engine::amplitudes(&setup, "g", &[0.5 / changed.d]).unwrap();
    let boron = phase.sites().iter().position(|s| s.label.starts_with('B'));
    let boron = boron.unwrap();
    let x = params[&format!("g/{}/x", phase.sites()[boron].label)].value;
    let six: f64 = [
        [x, 0.5, 0.5],
        [-x, 0.5, 0.5],
        [0.5, x, 0.5],
        [0.5, -x, 0.5],
        [0.5, 0.5, x],
        [0.5, 0.5, -x],
    ]
    .iter()
    .map(|[_, y, z]| (std::f64::consts::TAU * (y + z)).cos())
    .sum();
    let faded = |site: usize| {
        let u = params[&format!("g/{}/uiso", phase.sites()[site].label)].value;
        let s = 0.5 / changed.d;
        sum.values[0][site][0] * (-8.0 * std::f64::consts::PI.powi(2) * u * s * s).exp()
    };
    close(
        squared,
        (faded(1 - boron) + faded(boron) * six).powi(2),
        1.0e-9,
    );
    let f = |r: &Reflection| r.squared.unwrap().sqrt() * r.measured;
    let seen = found.reflections.iter().filter(|r| r.observed.is_some());
    let sum: f64 = seen.map(f).sum();
    let more = 0.2 * f(changed);
    let own = &found.phases[0];
    close(own.structure_factor.unwrap(), more / (sum + more), 1.0e-9);
    assert_eq!((own.magnetic, own.share), (None, Some(1.0)));
}

#[test]
fn the_shares_of_two_phases_are_those_of_their_areas() {
    let both = [("g", 3.0, 4.157), ("h", 1.0, 4.157)];
    let (setup, params) = made(&both, vec![Line::sharp(1.5406)]);
    let found = observed(&setup, &params);
    let shares: Vec<_> = found.phases.iter().map(|own| own.share.unwrap()).collect();
    close(shares[0], 0.75, 1.0e-9);
    close(shares[1], 0.25, 1.0e-9);
}

/// Three lines alone and two at one place: each of the two counts by its share of both.
#[test]
fn overlapping_reflections_count_as_one() {
    let line = |phase: &str, position: f64, calculated: f64| Reflection {
        phase: phase.into(),
        hkl: [1.0, 0.0, 0.0],
        multiplicity: 1,
        magnetic: false,
        mixed: false,
        d: 1.0,
        position,
        width: Some(0.1),
        voigt: None,
        calculated,
        squared: None,
        factor: None,
        moments: Vec::new(),
        size: None,
        strain: None,
        observed: None,
        esd: None,
        measured: 1.0,
    };
    let lines = [
        line("g", 10.0, 2.0),
        line("g", 20.0, 1.0),
        line("g", 20.04, 3.0),
        line("h", 10.0, 7.0),
        line("h", 30.0, 7.0),
    ];
    let (all, phases) = braggfit_engine::effective_reflections(&lines, 0.5);
    assert_eq!(phases, [("g".to_owned(), 2.0), ("h".to_owned(), 2.0)]);
    // g has 1/3 of its area at 10, h 1/2.
    close(all, 3.0, 1.0e-12);
    let (_, phases) = braggfit_engine::effective_reflections(&lines, 0.25);
    assert_eq!(phases[0].1, 3.0);
}

/// B at (x, ½, ½) and its images about La at the origin, summed by hand with the lengths La
/// 8.24 fm and B 5.30 fm (Sears 1992).
#[test]
fn the_structure_factor_is_the_sum_over_the_atoms() {
    let (mut setup, params) = one();
    let q2 = |r: &Reflection| (std::f64::consts::TAU / r.d).powi(2);
    let lanthanum = |r: &Reflection| (-0.5 * 0.0045 * q2(r)).exp();
    for r in &observed(&setup, &params).reflections {
        let cos = |v: f64| (std::f64::consts::TAU * v).cos();
        let ([h, k, l], x) = (r.hkl, 0.198);
        let waves = 2.0
            * (cos(x * h) * cos(0.5 * (k + l))
                + cos(x * k) * cos(0.5 * (h + l))
                + cos(x * l) * cos(0.5 * (h + k)));
        let boron = (-0.5 * 0.0035 * q2(r)).exp() * waves;
        let [real, imaginary] = r.factor.unwrap();
        close(real, 8.24 * lanthanum(r) + 5.30 * boron, 1.0e-9);
        assert!(imaginary.abs() < 1.0e-9 * real.abs());
        close(r.squared.unwrap(), real * real, 1.0e-9);
    }

    // Absorption goes into the intensity, not into the coefficient of the density.
    setup.radiation = Radiation::XRay { polarization: 0.5 };
    let clear = observed(&setup, &params);
    let sites = &mut setup.phases[0].anomalous.sites;
    sites.insert("La".into(), vec![[0.0, 10.0]]);
    let absorbing = observed(&setup, &params);
    for (clear, r) in clear.reflections.iter().zip(&absorbing.reflections) {
        let [real, _] = r.factor.unwrap();
        close(real, clear.factor.unwrap()[0], 1.0e-12);
        let square = real * real + (10.0 * lanthanum(r)).powi(2);
        close(r.squared.unwrap(), square, 1.0e-9);
    }
}

fn with(term: TermSpec) -> (Setup, Params) {
    // The cell of the CIF, from which the terms have their start values.
    let (mut setup, params) = made(&[("g", 1.0, 4.156)], vec![Line::sharp(1.5406)]);
    let term = term.build(&setup.phases).unwrap();
    setup.terms.push(term);
    let mut all = initial_parameters(&setup).unwrap();
    all.extend(params);
    (setup, all)
}

/// The size and the strain that go into the widths come out of them again, whatever the widths of
/// the instrument.
#[test]
fn apparent_size_and_strain_are_those_of_the_model() {
    let size = |mixing| TermSpec::Size {
        phase: 0,
        diameter: 640.0,
        mixing,
        shape: SizeShape::Harmonics(0),
        extra: Vec::new(),
    };
    for mixing in [0.0, 1.0] {
        let (setup, params) = with(size(mixing));
        for r in &observed(&setup, &params).reflections {
            close(r.size.unwrap(), 640.0, 1.0e-9);
            assert_eq!(r.strain, None);
        }
    }
    // A Voigt function is narrower than its two parts side by side and broader than either.
    let (setup, params) = with(size(0.5));
    let mixed = observed(&setup, &params).reflections[0].size.unwrap();
    assert!((641.0..1279.0).contains(&mixed), "{mixed}");

    let rms = 1.5e-3;
    for (mixing, breadth) in [
        // Integral breadth of a Gaussian over its standard deviation, and of a Lorentzian whose
        // FWHM is that of this Gaussian.
        (0.0, std::f64::consts::TAU.sqrt()),
        (
            1.0,
            0.5 * std::f64::consts::PI * (8.0 * std::f64::consts::LN_2).sqrt(),
        ),
    ] {
        let everywhere = TermSpec::Strain {
            phase: 0,
            strain: rms,
            mixing,
        };
        let by_law = TermSpec::DirectedStrain {
            phase: 0,
            parts: vec![DirectedPart {
                law: StrainLaw::Uniform,
                start: rms,
            }],
            mixing,
        };
        let by_harmonics = TermSpec::HarmonicStrain {
            phase: 0,
            strain: rms,
            order: 4,
            mixing,
        };
        for term in [everywhere, by_law, by_harmonics] {
            let (setup, params) = with(term);
            for r in &observed(&setup, &params).reflections {
                close(r.strain.unwrap(), 0.5 * breadth * rms, 1.0e-9);
                assert_eq!(r.size, None);
            }
        }
    }
}

#[test]
fn without_a_model_of_the_crystallites_there_is_no_size_and_no_strain() {
    let (setup, params) = one();
    let found = observed(&setup, &params);
    assert!(
        found
            .reflections
            .iter()
            .all(|r| r.size.is_none() && r.strain.is_none())
    );
}

/// With the widths of the instrument from a file, X / cos θ is of the size and Y tan θ of the
/// strain. V and W could be of either.
#[test]
fn beside_a_resolution_file_the_widths_of_the_pattern_are_those_of_the_sample() {
    let line = "0.0 0.0 0.004 0.0 0.0 0\n";
    let (setup, mut params) = with(TermSpec::ResolutionFile {
        text: format!("One line\n{line}{line}"),
        res: 1,
        bank: 0,
        wavelengths: None,
    });
    for (name, value) in [("W", 0.0), ("X", 0.05), ("Y", 0.08)] {
        params.get_mut(&format!("pattern/{name}")).unwrap().value = value;
    }
    let half_pi = 0.5 * std::f64::consts::PI;
    for r in &observed(&setup, &params).reflections {
        close(
            r.size.unwrap(),
            1.5406 / (half_pi * 0.05_f64.to_radians()),
            1.0e-9,
        );
        close(
            r.strain.unwrap(),
            0.25 * half_pi * 0.08_f64.to_radians(),
            1.0e-9,
        );
    }
    params.get_mut("pattern/W").unwrap().value = 1.0e-3;
    let found = observed(&setup, &params);
    assert!(
        found
            .reflections
            .iter()
            .all(|r| r.size.is_none() && r.strain.is_none())
    );
}

/// Over many patterns with normal noise the observed areas scatter by the esd each has.
#[test]
fn the_esd_of_an_observed_area_is_its_scatter() {
    let (mut setup, params) = made(&[("g", 0.02, 4.157)], vec![Line::sharp(1.5406)]);
    let exact = setup.data.intensity.clone();
    let sigma: Vec<f64> = exact.iter().map(|y| y.sqrt()).collect();
    Arc::make_mut(&mut setup.data).sigma = Some(sigma.clone());
    let truth = observed(&setup, &params);
    let mut state = 1_u64;
    let mut uniform = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 11) as f64 + 0.5) / (1_u64 << 53) as f64
    };
    let runs = 400;
    let mut squares = vec![0.0; truth.reflections.len()];
    for _ in 0..runs {
        let data = Arc::make_mut(&mut setup.data);
        for ((y, exact), sigma) in data.intensity.iter_mut().zip(&exact).zip(&sigma) {
            let (a, b) = (uniform(), uniform());
            *y = exact + sigma * (-2.0 * a.ln()).sqrt() * (std::f64::consts::TAU * b).cos();
        }
        let found = observed(&setup, &params);
        for ((sum, one), truth) in squares
            .iter_mut()
            .zip(found.reflections)
            .zip(&truth.reflections)
        {
            if let (Some(a), Some(b)) = (one.observed, truth.observed) {
                *sum += (a - b).powi(2) / f64::from(runs);
            }
        }
    }
    let mut seen = 0;
    for (square, one) in squares.iter().zip(&truth.reflections) {
        let Some(esd) = one.esd else { continue };
        // The spread of a standard deviation from 400 values is 3.5 %.
        close(square.sqrt(), esd, 0.15);
        close(
            one.squared_esd().unwrap() / one.squared.unwrap(),
            esd / one.calculated,
            1.0e-9,
        );
        seen += 1;
    }
    assert!(seen > 5);
}

#[test]
fn equal_weights_give_no_esd() {
    let (mut setup, params) = one();
    setup.weighting = Some(Weighting::Unit);
    assert_eq!(at(&observed(&setup, &params), [0.0, 1.0, 1.0]).esd, None);
    setup.weighting = Some(Weighting::Sqrt);
    assert!(at(&observed(&setup, &params), [0.0, 1.0, 1.0]).esd.unwrap() > 0.0);
}

#[test]
fn a_list_of_strengths_in_the_place_of_the_atoms_observes_the_same() {
    let (mut setup, params) = one();
    let atoms = observed(&setup, &params);
    let phase = setup.phases[0].name.clone();
    let strengths = atoms.reflections.iter().map(|r| Listed {
        hkl: r.hkl.map(|h| h as i32),
        multiplicity: r.multiplicity as u32,
        value: r.multiplicity as f64 * r.squared.unwrap(),
    });
    setup.phases[0].intensities = Some(Listing {
        amount: Amount::Strength,
        reflections: strengths.collect(),
    });
    let mut own = initial_parameters(&setup).unwrap();
    for (name, param) in &mut own {
        param.value = params[name].value;
    }
    let listed = observed(&setup, &own);
    assert_eq!(listed.phases[0].phase, phase);
    for (a, b) in listed.reflections.iter().zip(&atoms.reflections) {
        assert_eq!(a.observed.is_some(), b.observed.is_some());
        close(a.observed.unwrap_or(0.0), b.observed.unwrap_or(0.0), 1.0e-9);
        close(a.squared.unwrap(), b.squared.unwrap(), 1.0e-9);
        assert_eq!(a.factor, None);
    }
}
