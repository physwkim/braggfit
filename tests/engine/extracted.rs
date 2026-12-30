use std::f64::consts::{PI, TAU};
use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{
    Control, Experiment, Extracted, Line, Member, Params, Phase, PulseShape, Radiation, Sampling,
    Setup, State, Status, TermSpec, TimeOfFlight, amplitudes, calculate, calculate_extracted,
    esd_of_sum, initial_parameters, lebail, rietveld,
};
use braggfit::io::Pattern;

const U: [(&str, f64); 2] = [("La", 0.0049), ("B", 0.0119)];
const X: f64 = 0.1977;

fn made(radiation: Radiation) -> (Setup, Params) {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/LaB6.cif");
    let two_theta: Vec<f64> = (0..11_000).map(|i| 18.0 + 0.01 * f64::from(i)).collect();
    let mut phase = Phase::from_cif("g", &cif).unwrap();
    phase.anomalous.table = radiation != Radiation::Neutron;
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            sigma: Some(vec![1.0; two_theta.len()]),
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.5406)],
        radiation,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 100,
        terms: Vec::new(),
    };
    let mut truth = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("g/B/x", X),
        ("g/La/uiso", U[0].1),
        ("g/B/uiso", U[1].1),
        ("pattern/W", 4.0e-3),
        ("pattern/X", 0.02),
        ("pattern/background/0", 100.0),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    let scale = |params: &mut Params, value| params.get_mut("g/scale").unwrap().value = value;
    scale(&mut truth, 1.0);
    let height = |y: &[f64]| y.iter().fold(0.0f64, |a, b| a.max(*b));
    let unit = height(&calculate(&setup, &truth).unwrap().calculated) - 100.0;
    scale(&mut truth, 1.0e5 / unit);
    let y = calculate(&setup, &truth).unwrap().calculated;
    let data = Arc::make_mut(&mut setup.data);
    data.sigma = Some(y.iter().map(|y| y.sqrt()).collect());
    data.intensity = y;
    (setup, truth)
}

fn extracted(setup: &Setup, params: &Params) -> Vec<Extracted> {
    let mut start = params.clone();
    // The background takes up the tails of the lines beyond the data, which a Le Bail fit has not.
    for name in ["g/a", "pattern/background/0"] {
        start.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    let outcome = lebail(setup, &start, &Control::default()).unwrap();
    assert_eq!(outcome.status, Status::Converged);
    outcome.patterns.into_iter().next().unwrap().extracted
}

/// Reflections of the same h² + k² + l² lie on each other whatever the fit does.
fn lines(list: &[Extracted]) -> Vec<Vec<usize>> {
    let sum = |one: &Extracted| one.hkl.iter().map(|h| h * h).sum::<f64>();
    let mut lines: Vec<Vec<usize>> = Vec::new();
    for i in 0..list.len() {
        match (lines.iter_mut()).find(|line| (sum(&list[line[0]]) - sum(&list[i])).abs() < 0.5) {
            Some(line) => line.push(i),
            None => lines.push(vec![i]),
        }
    }
    lines
}

/// Pm-3m with La at 0, 0, 0 and B at x, ½, ½.
fn square(setup: &Setup, one: &Extracted, a: f64) -> f64 {
    let [h, k, l] = one.hkl;
    let s = 0.5 * (h * h + k * k + l * l).sqrt() / a;
    let found = amplitudes(setup, "g", &[s]).unwrap();
    let sites = setup.phases[0].sites();
    let half = |a: f64, b: f64| (PI * (a + b)).cos();
    let mut total = [0.0; 2];
    for (site, amplitude) in sites.iter().zip(&found.values[0]) {
        let geometry = match site.label.as_str() {
            "La" => 1.0,
            _ => {
                2.0 * ((TAU * h * X).cos() * half(k, l)
                    + (TAU * k * X).cos() * half(h, l)
                    + (TAU * l * X).cos() * half(h, k))
            }
        };
        let u = U.iter().find(|(label, _)| *label == site.label).unwrap().1;
        let debye = (-8.0 * PI * PI * u * s * s).exp();
        for (total, part) in total.iter_mut().zip(amplitude) {
            *total += site.occupancy * debye * geometry * part;
        }
    }
    total[0] * total[0] + total[1] * total[1]
}

/// The list of a Le Bail fit and the amplitudes say the same as the pattern they came from.
fn returns_the_structure_factors(radiation: Radiation) {
    let (setup, truth) = made(radiation);
    let list = extracted(&setup, &truth);
    let a = truth["g/a"].value;
    let lines = lines(&list);
    assert!(lines.iter().any(|line| line.len() > 1));
    let ratios: Vec<f64> = (lines.iter())
        .map(|line| {
            let area: f64 = line.iter().map(|&i| list[i].area).sum();
            let model = line
                .iter()
                .map(|&i| list[i].factor * square(&setup, &list[i], a));
            area / model.sum::<f64>()
        })
        .collect();
    let mean = ratios.iter().sum::<f64>() / ratios.len() as f64;
    for (line, ratio) in lines.iter().zip(&ratios) {
        assert!(
            (ratio / mean - 1.0).abs() < 1e-3,
            "{:?}: {ratio} {mean}",
            list[line[0]]
        );
    }
}

#[test]
fn x_ray_areas_return_the_structure_factors() {
    returns_the_structure_factors(Radiation::XRay { polarization: 0.5 });
}

#[test]
fn neutron_areas_return_the_structure_factors() {
    returns_the_structure_factors(Radiation::Neutron);
}

#[test]
fn a_reflection_is_described_as_the_pattern_shows_it() {
    let (setup, truth) = made(Radiation::Neutron);
    let list = extracted(&setup, &truth);
    let one = list
        .iter()
        .find(|one| one.hkl.iter().sum::<f64>() == 1.0)
        .unwrap();
    assert_eq!((one.phase.as_str(), one.multiplicity), ("g", 6));
    let bragg = 2.0 * (1.5406 / (2.0 * truth["g/a"].value)).asin().to_degrees();
    assert!((one.position - bragg).abs() < 1e-4);
    let (y, x) = (&setup.data.intensity, &setup.data.two_theta);
    let near = |i: &usize| (x[*i] - bragg).abs() < 1.0;
    let top = (0..x.len())
        .filter(near)
        .map(|i| y[i] - 100.0)
        .fold(0.0, f64::max);
    let above = (0..x.len())
        .filter(near)
        .filter(|&i| y[i] - 100.0 > 0.5 * top);
    let width = 0.01 * above.count() as f64;
    assert!((one.width - width).abs() < 0.015, "{} {width}", one.width);
}

/// The esd of a line against one from repeated counting, and that of its parts against it.
#[test]
fn overlapping_reflections_have_an_esd_together() {
    let (setup, truth) = made(Radiation::Neutron);
    let list = extracted(&setup, &truth);
    let lines = lines(&list);
    let shared = lines.iter().find(|line| line.len() > 1).unwrap();
    let together = esd_of_sum(&list, shared).unwrap();
    let area: f64 = shared.iter().map(|&i| list[i].area).sum();
    for &i in shared {
        assert!(
            list[i].esd.unwrap() > 5.0 * together,
            "{together} {:?}",
            list[i]
        );
    }
    let alone = lines.iter().find(|line| line.len() == 1).unwrap()[0];
    let expected = list[alone].area.sqrt();
    let found = 10.0 * esd_of_sum(&list, &[alone]).unwrap();
    assert!(together < 0.05 * area);
    // Counts in steps of 0.01° add up to 100 times the area; the background and the fit of the
    // shape cost the rest.
    assert!(
        (1.0..2.0).contains(&(found / expected)),
        "{found} {expected}"
    );
}

/// Two that lie on each other can only be told apart by rounding, whatever the pattern weighs.
#[test]
fn the_weight_of_a_pattern_leaves_the_esds_alone() {
    let (mut setup, cubic) = made(Radiation::Neutron);
    // Right angles that the symmetry does not ask for lay hkl and hk-l on each other.
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/oblique.cif");
    setup.phases = vec![Phase::from_cif("g", &cif).unwrap()];
    let data = Arc::make_mut(&mut setup.data);
    data.two_theta.truncate(4000);
    data.intensity.truncate(4000);
    data.sigma = Some(vec![10.0; 4000]);
    let mut truth = initial_parameters(&setup).unwrap();
    for name in ["pattern/W", "pattern/X", "pattern/background/0"] {
        truth.get_mut(name).unwrap().value = cubic[name].value;
    }
    for name in ["g/alpha", "g/beta", "g/gamma"] {
        truth.get_mut(name).unwrap().value = 90.0;
    }
    truth.get_mut("g/scale").unwrap().value = 1.0;
    let y = calculate(&setup, &truth).unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = y;
    let of_weight = |weight| {
        let member = |name: &str, weight| Member {
            name: name.into(),
            weight,
            setup: setup.clone(),
        };
        let experiment = Experiment {
            patterns: vec![member("one", 1.0), member("two", weight)],
            restraints: Vec::new(),
            restraints_by_chi2: false,
            bodies: Vec::new(),
        };
        let mut start = initial_parameters(&experiment).unwrap();
        for (name, param) in &mut start {
            let own = name.replace("one/", "").replace("two/", "");
            let own = [own.clone(), format!("pattern/{own}")];
            param.value = own.iter().find_map(|name| truth.get(name)).unwrap().value;
        }
        start.get_mut("g/a").unwrap().state = State::Free {
            min: None,
            max: None,
        };
        let outcome = lebail(&experiment, &start, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        outcome.patterns.into_iter().next_back().unwrap().extracted
    };
    let [one, four] = [1.0, 4.0].map(of_weight);
    let pair = |own: &[Extracted]| (own[0].position - own[1].position).abs() < 1e-9;
    assert!(one.windows(2).any(pair));
    for (one, four) in one.iter().zip(&four) {
        let [a, b] = [one, four].map(|own| own.esd.unwrap());
        assert!((b / a - 1.0).abs() < 1e-3, "{:?}: {a} {b}", one.hkl);
    }
}

#[test]
fn a_reflection_held_at_zero_has_the_esd_it_would_have_alone() {
    let (mut setup, truth) = made(Radiation::Neutron);
    let whole = extracted(&setup, &truth);
    let weakest = |one: &&Extracted| one.hkl.iter().sum::<f64>() == 1.0;
    let one = whole.iter().find(weakest).unwrap().clone();
    let data = Arc::make_mut(&mut setup.data);
    for (x, y) in data.two_theta.iter().zip(&mut data.intensity) {
        if (x - one.position).abs() < 2.0 {
            *y = 99.0;
        }
    }
    let list = extracted(&setup, &truth);
    let gone = list.iter().find(weakest).unwrap();
    assert_eq!(gone.area, 0.0);
    assert!(gone.covariances.is_empty());
    assert!(gone.esd.unwrap() > 0.0 && gone.esd.unwrap() < 1.01 * one.esd.unwrap());
    let i = list.iter().position(|one| one == gone).unwrap();
    assert_eq!(esd_of_sum(&list, &[i]), gone.esd);
}

#[test]
fn a_reflection_centred_just_outside_the_data_takes_part() {
    let (whole, truth) = made(Radiation::XRay { polarization: 0.5 });
    let params = &truth;
    let all = extracted(&whole, params);
    let is = |one: &&Extracted| one.hkl.iter().map(|h| h * h).sum::<f64>() == 5.0;
    let own = all.iter().find(is).unwrap();
    let named = own.hkl.map(|h| h.to_string()).join(" ");
    // By how many widths the data end before the centre, at their last and at their first point.
    for (widths, takes_part) in [(0.3, true), (1.3, false)] {
        for last in [true, false] {
            let mut setup = whole.clone();
            let data = Arc::make_mut(&mut setup.data);
            let kept = |x: f64| match last {
                true => x <= own.position - widths * own.width,
                false => x >= own.position + widths * own.width,
            };
            let keep: Vec<bool> = data.two_theta.iter().map(|x| kept(*x)).collect();
            let cut = |values: &mut Vec<f64>| {
                let mut keep = keep.iter();
                values.retain(|_| *keep.next().unwrap());
            };
            cut(&mut data.two_theta);
            cut(&mut data.intensity);
            cut(data.sigma.as_mut().unwrap());
            let outcome = lebail(&setup, params, &Control::default()).unwrap();
            let pattern = &outcome.patterns[0];
            let found = pattern.extracted.iter().find(is);
            assert_eq!(found.is_some(), takes_part, "{widths} {last}");
            let warned = (outcome.warnings.iter())
                .any(|text| text.contains("reach into the data") && text.ends_with(&named));
            assert_eq!(warned, !takes_part, "{:?}", outcome.warnings);
            if let Some(found) = found {
                let ratio = found.area / own.area;
                assert!((ratio - 1.0).abs() < 0.05, "{last}: {ratio}");
            }
        }
    }
}

/// Its width, not a fixed angle, says how far outside it may be.
#[test]
fn a_broad_reflection_takes_part_from_further_away() {
    let (mut setup, mut params) = made(Radiation::XRay { polarization: 0.5 });
    params.get_mut("pattern/W").unwrap().value = 1.62;
    // 1.9 degrees before 2 1 1 at 53.99 degrees, which is 3 wide.
    let data = Arc::make_mut(&mut setup.data);
    let count = data.two_theta.partition_point(|x| *x <= 52.09);
    data.two_theta.truncate(count);
    data.intensity.truncate(count);
    data.sigma.as_mut().unwrap().truncate(count);
    setup.data = Arc::new(Pattern {
        intensity: calculate(&setup, &params).unwrap().calculated,
        ..Pattern::clone(&setup.data)
    });
    let outcome = lebail(&setup, &params, &Control::default()).unwrap();
    let found = &outcome.patterns[0].extracted;
    let sum = |one: &Extracted| one.hkl.iter().map(|h| h * h).sum::<f64>();
    let last = found.iter().map(sum).fold(0.0, f64::max);
    assert_eq!(last, 6.0, "{found:?}");

    // It stays when the lines have become narrow.
    params.get_mut("pattern/W").unwrap().value = 4.0e-3;
    params.get_mut("pattern/X").unwrap().value = 0.5;
    setup.phases[0].lebail = true;
    let end = |own: Vec<Extracted>| {
        let one = Experiment::from(setup.clone());
        let y = calculate_extracted(&one, &params, &[own]).unwrap();
        *y[0].calculated.last().unwrap()
    };
    let others = found.iter().filter(|one| sum(one) < 6.0).cloned();
    assert!(end(found.clone()) > end(others.collect()) + 1.0e-3);
}

/// The slow decay of a pulse reaches much further into the data than the width of the peak.
#[test]
fn a_pulse_before_the_first_time_takes_part_as_far_as_it_decays() {
    let (mut whole, _) = made(Radiation::Neutron);
    let time: Vec<f64> = (0..3000).map(|i| 9000.0 + 5.0 * f64::from(i)).collect();
    let data = Arc::make_mut(&mut whole.data);
    data.intensity = vec![1.0; time.len()];
    data.sigma = None;
    data.two_theta = time;
    let bank = TermSpec::TimeOfFlight(TimeOfFlight::new(90.0, 7000.0, PulseShape::BackToBack));
    whole.terms = vec![bank.build(&whole.phases).unwrap()];
    let mut truth = initial_parameters(&whole).unwrap();
    for (name, value) in [
        ("g/B/x", X),
        ("pattern/sigma1", 60.0),
        ("pattern/alpha1", 0.3),
        ("pattern/beta0", 0.02),
        ("pattern/background/0", 100.0),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    let peaks = |setup: &Setup, params: &Params| {
        let y = calculate(setup, params).unwrap();
        let net = y.calculated.iter().zip(&y.background).map(|(y, b)| y - b);
        net.fold(0.0f64, f64::max)
    };
    let unit = peaks(&whole, &truth);
    truth.get_mut("g/scale").unwrap().value *= 1.0e4 / unit;
    let y = calculate(&whole, &truth).unwrap().calculated;
    let data = Arc::make_mut(&mut whole.data);
    data.sigma = Some(y.iter().map(|y| y.sqrt()).collect());
    data.intensity = y;
    let outcome = lebail(&whole, &truth, &Control::default()).unwrap();
    let all = &outcome.patterns[0].extracted;
    let is = |one: &&Extracted| one.hkl.iter().map(|h| h * h).sum::<f64>() == 5.0;
    let own = all.iter().find(is).unwrap();
    // In decay times of 50 µs: with 5 % and with 0.02 % of its area left.
    for (decays, takes_part) in [(3.0, true), (8.5, false)] {
        let mut setup = whole.clone();
        let data = Arc::make_mut(&mut setup.data);
        let first = own.position + 50.0 * decays;
        let from = data.two_theta.partition_point(|x| *x < first);
        data.two_theta.drain(..from);
        data.intensity.drain(..from);
        data.sigma.as_mut().unwrap().drain(..from);
        let outcome = lebail(&setup, &truth, &Control::default()).unwrap();
        let pattern = &outcome.patterns[0];
        let found = pattern.extracted.iter().find(is);
        assert_eq!(found.is_some(), takes_part, "{decays}");
        let off = (pattern.calculated.iter().zip(&setup.data.intensity))
            .fold(0.0f64, |most, (a, b)| most.max((a - b).abs()));
        assert!(off < 10.0, "{decays}: {off} of 10000");
        if let Some(found) = found {
            assert!(
                (found.area / own.area - 1.0).abs() < 0.05,
                "{found:?} {own:?}"
            );
        }
    }
}

#[test]
fn a_rietveld_refinement_has_no_list() {
    let (setup, mut truth) = made(Radiation::Neutron);
    truth.get_mut("g/a").unwrap().state = State::Free {
        min: None,
        max: None,
    };
    let outcome = rietveld(&setup, &truth, &Control::default()).unwrap();
    assert!(outcome.patterns[0].extracted.is_empty());
}

#[test]
fn amplitudes_need_atoms_of_a_known_phase() {
    let (setup, _) = made(Radiation::Neutron);
    let error = amplitudes(&setup, "h", &[0.1]).unwrap_err().to_string();
    assert!(error.contains("no phase is named h"), "{error}");
}
