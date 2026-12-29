use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use braggfit_engine::{
    AreaSquares, Body, Control, Extracted, FormFactor, Formula, Internal, Line, Link, Param,
    Params, Phase, Radiation, Sampling, ScatteringLength, Setup, State,
};
use braggfit_io::Pattern;
use braggfit_search::{
    Around, Contact, Cost, HeldSum, Observed, Options, Overlap, Problem, Reflection, Report,
    SearchError, Start, Sum, Weights, group, observed_points, positions, read_intensities, search,
    search_several, write_intensities,
};

type Values = BTreeMap<String, f64>;

fn phase(cell: [f64; 6], group: &str, atoms: &[(&str, [f64; 3], f64)]) -> Phase {
    let [a, b, c, alpha, beta, gamma] = cell;
    let mut text = format!(
        "data_made\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n"
    );
    for (label, [x, y, z], occupancy) in atoms {
        let element = label.trim_end_matches(|c: char| c.is_ascii_digit());
        text += &format!("{label} {element} {x} {y} {z} {occupancy} 0.008\n");
    }
    Phase::from_cif_text("A", Arc::from(text)).unwrap()
}

/// |F|² from the images of the atoms one by one.
fn square(phase: &Phase, atoms: &BTreeMap<String, [f64; 3]>, hkl: [i32; 3]) -> f64 {
    let operations = phase.space_group().operations();
    let d = d_spacing(phase, hkl);
    let mut sum = [0.0; 2];
    for site in phase.sites() {
        let mut images: Vec<[f64; 3]> = Vec::new();
        for operation in operations {
            let moved = operation.apply_fractional(atoms[&site.label]);
            let same = |other: &[f64; 3]| {
                (0..3).all(|i| (moved[i] - other[i] - (moved[i] - other[i]).round()).abs() < 1.0e-6)
            };
            if !images.iter().any(same) {
                images.push(moved);
            }
        }
        let length = site.occupancy
            * match phase.form_factors.get(&site.label) {
                Some(FormFactor::Gaussians { terms, constant }) => {
                    let sum = terms.iter().map(|[a, b]| a * (-b / (4.0 * d * d)).exp());
                    constant + sum.sum::<f64>()
                }
                _ => phase.lengths[&site.label].real,
            };
        let damping = (-TAU * TAU * 0.5 * site.u_iso.unwrap() / (d * d)).exp();
        for image in images {
            let angle: f64 = (0..3).map(|i| TAU * f64::from(hkl[i]) * image[i]).sum();
            sum[0] += length * damping * angle.cos();
            sum[1] += length * damping * angle.sin();
        }
    }
    sum[0] * sum[0] + sum[1] * sum[1]
}

fn d_spacing(phase: &Phase, hkl: [i32; 3]) -> f64 {
    let [a, b, c, alpha, beta, gamma] = phase.cell();
    let cosines = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
    let volume = (1.0 - cosines.iter().map(|c| c * c).sum::<f64>()
        + 2.0 * cosines.iter().product::<f64>())
    .sqrt();
    let edges = [a, b, c];
    let scaled: [f64; 3] = std::array::from_fn(|i| f64::from(hkl[i]) / edges[i]);
    let sum: f64 = (0..3)
        .map(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            scaled[i].powi(2) * (1.0 - cosines[i].powi(2))
                + 2.0 * scaled[j] * scaled[k] * (cosines[j] * cosines[k] - cosines[i])
        })
        .sum();
    volume / sum.sqrt()
}

/// What a powder pattern down to `d_min` gives, with peaks added up that are nearer than 0.4 of
/// their width, and an error of 2 % on each.
fn simulated(phase: &Phase, atoms: &BTreeMap<String, [f64; 3]>, d_min: f64) -> Vec<Observed> {
    let wavelength = 1.5;
    let most = 12;
    let (mut seen, mut peaks) = (BTreeSet::new(), Vec::new());
    for h in -most..=most {
        for k in -most..=most {
            for l in -most..=most {
                let hkl = [h, k, l];
                if hkl == [0; 3] || d_spacing(phase, hkl) < d_min {
                    continue;
                }
                let family = phase.space_group().reflection_family(hkl, true).unwrap();
                if !seen.insert(family.canonical_hkl)
                    || phase.space_group().is_systematically_absent(hkl).unwrap()
                {
                    continue;
                }
                let theta = (0.5 * wavelength / d_spacing(phase, hkl)).asin();
                let factor = family.multiplicity as f64 / (2.0 * theta.sin().powi(2) * theta.cos());
                let noise = 1.0 + 0.02 * ((peaks.len() * 7919 % 101) as f64 / 50.0 - 1.0);
                let area = 0.37 * factor * square(phase, atoms, hkl) * noise;
                peaks.push(Extracted {
                    phase: phase.name.clone(),
                    hkl: hkl.map(f64::from),
                    multiplicity: family.multiplicity,
                    cause: braggfit_engine::Cause::Nuclear,
                    factor,
                    position: 2.0 * theta.to_degrees(),
                    width: 0.1 + 0.1 * theta.tan(),
                    area,
                    esd: Some(0.02 * area),
                    covariances: Vec::new(),
                    held: false,
                    voigt: None,
                });
            }
        }
    }
    let largest = peaks.iter().map(|peak| peak.area).fold(0.0, f64::max);
    for peak in &mut peaks {
        peak.esd = Some((0.02 * peak.area).max(1.0e-3 * largest));
    }
    let overlap = Overlap {
        within: 0.4,
        error: 0.0,
        equal: false,
        first: None,
    };
    group(&peaks, &phase.name, overlap).unwrap()
}

fn setup_of(phase: &Phase, radiation: Radiation) -> Setup {
    Setup {
        data: Arc::new(Pattern {
            two_theta: vec![10.0, 11.0, 12.0],
            intensity: vec![1.0; 3],
            sigma: Some(vec![1.0; 3]),
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.5)],
        radiation,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase.clone()],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: Vec::new(),
    }
}

/// Of a list, which has no pattern.
fn problem_of(
    phase: &Phase,
    bodies: &[Body],
    params: &Params,
    radiation: Radiation,
    observed: &[Observed],
    contacts: &[Contact],
) -> Result<Problem, SearchError> {
    let setup = setup_of(phase, radiation);
    Problem::new(&setup, &phase.name, bodies, params, observed, contacts)
}

fn values(params: &Params) -> Values {
    let free = (params.iter()).filter(|(_, own)| matches!(own.state, State::Free { .. }));
    free.map(|(name, own)| (name.clone(), own.value)).collect()
}

fn with_lengths(mut phase: Phase, lengths: &[(&str, f64)]) -> Phase {
    for site in phase.sites() {
        let element = lengths.iter().find(|(element, _)| *element == site.element);
        let real = element.unwrap().1;
        let length = ScatteringLength {
            real,
            imaginary: 0.0,
        };
        phase.lengths.insert(site.label, length);
    }
    phase
}

fn run(problem: &Problem, options: &Options) -> Report {
    search(problem, options, &Control::default(), &|_| {}).unwrap()
}

/// How many runs end within 0.1 Å of the true structure.
fn found(problem: &Problem, report: &Report, truth: &Values) -> usize {
    let off = |values| problem.difference(values, truth, 0.1).unwrap();
    report
        .runs
        .iter()
        .filter(|run| off(&run.values).is_some())
        .count()
}

const SALT: [f64; 6] = [7.1, 9.3, 8.2, 90.0, 104.0, 90.0];
const SALT_LENGTHS: [(&str, f64); 3] = [("Sr", 7.02), ("P", 5.13), ("O", 5.80)];

fn salt() -> Phase {
    let atoms = [
        ("Sr1", [0.213, 0.124, 0.317], 1.0),
        ("P1", [0.671, 0.362, 0.243], 1.0),
        ("O1", [0.842, 0.291, 0.129], 1.0),
        ("O2", [0.488, 0.421, 0.093], 1.0),
    ];
    with_lengths(phase(SALT, "P 1 21/c 1", &atoms), &SALT_LENGTHS)
}

fn atoms(phase: &Phase) -> BTreeMap<String, [f64; 3]> {
    (phase.sites().into_iter())
        .map(|site| (site.label, site.xyz))
        .collect()
}

fn salt_problem(contacts: &[Contact]) -> (Problem, Values) {
    let phase = salt();
    let params = positions(&phase, &[]).unwrap();
    let observed = simulated(&phase, &atoms(&phase), 1.3);
    let problem = problem_of(
        &phase,
        &[],
        &params,
        Radiation::Neutron,
        &observed,
        contacts,
    )
    .unwrap();
    (problem, values(&params))
}

#[test]
fn four_atoms_in_general_positions_are_found_from_random_starts() {
    let (problem, truth) = salt_problem(&[]);
    assert_eq!(truth.len(), 12);
    let report = run(&problem, &Options::default());
    let count = found(&problem, &report, &truth);
    assert!(count >= 7, "{count} of 10: {:?}", report.solutions);
    let best = report.best().unwrap();
    assert!(
        problem
            .difference(&best.values, &truth, 0.1)
            .unwrap()
            .is_some()
    );
    assert_eq!(report.solutions[0].runs.len(), count);
}

/// Each free parameter may go no farther than this from its value.
fn kept_near(mut params: Params, by: f64) -> Params {
    for own in params.values_mut() {
        if let State::Free { .. } = own.state {
            own.state = State::Free {
                min: Some(own.value - by),
                max: Some(own.value + by),
            };
        }
    }
    params
}

#[test]
fn the_intensities_are_those_of_a_direct_sum() {
    let phase = salt();
    let params = kept_near(positions(&phase, &[]).unwrap(), 1.0e-3);
    let observed = simulated(&phase, &atoms(&phase), 1.3);
    let problem = problem_of(&phase, &[], &params, Radiation::Neutron, &observed, &[]).unwrap();
    let options = Options {
        runs: 1,
        cycles: 20,
        ..Options::default()
    };
    let report = run(&problem, &options);
    assert!(report.runs[0].misfit < 1.0e-3);
}

#[test]
fn x_rays_take_the_form_factors_of_the_phase() {
    let mut phase = salt();
    for (label, terms, constant) in [
        ("Sr1", vec![[20.0, 1.5], [14.0, 12.0]], 4.0),
        ("P1", vec![[9.0, 2.5], [5.0, 30.0]], 1.0),
        ("O1", vec![[5.0, 6.0], [3.0, 25.0]], 0.2),
        ("O2", vec![[5.0, 6.0], [3.0, 25.0]], 0.2),
    ] {
        let factor = FormFactor::Gaussians { terms, constant };
        phase.form_factors.insert(label.into(), factor);
    }
    let params = kept_near(positions(&phase, &[]).unwrap(), 1.0e-3);
    let observed = simulated(&phase, &atoms(&phase), 1.3);
    let radiation = Radiation::XRay { polarization: 0.5 };
    let problem = problem_of(&phase, &[], &params, radiation, &observed, &[]).unwrap();
    let options = Options {
        runs: 1,
        cycles: 20,
        ..Options::default()
    };
    assert!(run(&problem, &options).runs[0].misfit < 1.0e-3);
}

/// A chain of five atoms that turns about two of its bonds.
fn chain(centre: [f64; 3], angles: [f64; 3], torsions: [f64; 2]) -> Body {
    let further = |distance, angle, torsion, to| Link::Further {
        distance,
        angle,
        torsion,
        to,
    };
    Body {
        name: "chain".into(),
        phase: "A".into(),
        atoms: ["N1", "C1", "C2", "O1", "Cl1"]
            .map(|label| Some(label.into()))
            .into(),
        internal: Internal::ZMatrix(vec![
            Link::First,
            Link::Second { distance: 1.47 },
            Link::Third {
                distance: 1.52,
                to: 1,
                angle: 111.0,
            },
            further(1.36, 118.0, torsions[0], [2, 1, 0]),
            further(1.74, 109.0, torsions[1], [3, 2, 1]),
        ]),
        centre,
        angles,
        tls: None,
    }
}

#[test]
fn a_molecule_is_found_with_its_torsions() {
    let lengths = [("N", 9.36), ("C", 6.646), ("O", 5.803), ("Cl", 9.577)];
    let body = chain([0.23, 0.41, 0.17], [63.0, 128.0, 41.0], [74.0, -152.0]);
    let start = ["N1", "C1", "C2", "O1", "Cl1"]
        .map(|label| (label, [0.11 + 0.01 * label.len() as f64, 0.12, 0.13], 1.0));
    let cell = [6.2, 7.9, 9.1, 90.0, 97.0, 90.0];
    let phase = with_lengths(phase(cell, "P 1 21/c 1", &start), &lengths);
    let mut params = positions(&phase, std::slice::from_ref(&body)).unwrap();
    let internal = ["O1/distance", "O1/angle"].map(|name| format!("A/chain/{name}"));
    assert!(
        internal
            .iter()
            .all(|name| params[name].state == State::Fixed)
    );
    let truth = values(&params);
    assert_eq!(truth.len(), 8, "{truth:?}");
    // The bodies stand somewhere else in the input of the search.
    let other = chain([0.0; 3], [10.0, 20.0, 30.0], [0.0; 2]);
    for (name, own) in positions(&phase, std::slice::from_ref(&other)).unwrap() {
        params.insert(name, own);
    }
    let make = |observed: &[Observed]| {
        problem_of(
            &phase,
            std::slice::from_ref(&other),
            &params,
            Radiation::Neutron,
            observed,
            &[],
        )
        .unwrap()
    };
    let any = [Observed {
        reflections: vec![Reflection {
            hkl: [1, 0, 0],
            factor: 1.0,
        }],
        sum: Sum::Intensities,
        value: 1.0,
        sigma: 1.0,
    }];
    let places = make(&any).atoms(&truth).unwrap();
    let problem = make(&simulated(&phase, &places, 1.3));
    let report = run(&problem, &Options::default());
    let count = found(&problem, &report, &truth);
    assert!(count >= 7, "{count} of 10: {:?}", report.solutions);
}

#[test]
fn the_result_depends_on_the_seed_and_not_on_the_threads() {
    let (problem, _) = salt_problem(&[]);
    let options = |seed, threads| Options {
        seed,
        threads,
        runs: 6,
        cycles: 20,
        cooling: 0.8,
        ..Options::default()
    };
    let one = run(&problem, &options(3, 1));
    assert_eq!(one, run(&problem, &options(3, 5)));
    assert_ne!(one.runs, run(&problem, &options(4, 5)).runs);
    let numbers: Vec<usize> = one.runs.iter().map(|run| run.number).collect();
    assert_eq!(numbers, [0, 1, 2, 3, 4, 5]);
    let mut told: Vec<usize> = one
        .solutions
        .iter()
        .flat_map(|own| own.runs.clone())
        .collect();
    told.sort_unstable();
    assert_eq!(told, numbers);
    assert!(one.solutions.is_sorted_by(|a, b| a.cost <= b.cost));
}

#[test]
fn a_cancelled_search_gives_the_finished_runs() {
    let (problem, _) = salt_problem(&[]);
    let control = Control::default();
    let options = Options {
        runs: 5,
        threads: 1,
        cycles: 10,
        ..Options::default()
    };
    let report = search(&problem, &options, &control, &|run| {
        if run.number == 1 {
            control.cancel();
        }
    })
    .unwrap();
    assert!(report.cancelled);
    assert_eq!(report.runs.len(), 2);
}

/// The distances from one atom to all images of another, the shortest first.
fn distances(phase: &Phase, from: [f64; 3], to: [f64; 3]) -> Vec<f64> {
    let [a, b, c, _, beta, _] = phase.cell();
    let beta = beta.to_radians();
    let mut list = Vec::new();
    for operation in phase.space_group().operations() {
        let image = operation.apply_fractional(to);
        for n in 0..125 {
            let cells = [n / 25, n / 5 % 5, n % 5].map(|v| f64::from(v) - 2.0);
            let [x, y, z]: [f64; 3] = std::array::from_fn(|i| image[i] + cells[i] - from[i]);
            let along = [a * x + c * z * beta.cos(), b * y, c * z * beta.sin()];
            list.push(along.iter().map(|v| v * v).sum::<f64>().sqrt());
        }
    }
    list.sort_by(f64::total_cmp);
    list
}

#[test]
fn contacts_hold_and_become_restraints_between_the_nearest_images() {
    let phase = salt();
    let places = atoms(&phase);
    let mut expected = distances(&phase, places["P1"], places["O1"]);
    expected.extend(distances(&phase, places["P1"], places["O2"]));
    expected.sort_by(f64::total_cmp);
    let itself = distances(&phase, places["O1"], places["O1"])[1];
    let contacts = [
        Contact::Nearest {
            atom: "P1".into(),
            to: vec!["O1".into(), "O2".into()],
            number: 3,
            distance: 1.6,
            sigma: 0.1,
        },
        Contact::Apart {
            atoms: ["O1".into(), "O1".into()],
            least: itself + 0.4,
            sigma: 0.2,
        },
    ];
    let mut params = kept_near(positions(&phase, &[]).unwrap(), 1.0e-6);
    let observed = simulated(&phase, &places, 1.3);
    let make = |params: &Params, contacts: &[Contact]| {
        problem_of(&phase, &[], params, Radiation::Neutron, &observed, contacts).unwrap()
    };
    let problem = make(&params, &contacts);
    let options = Options {
        runs: 1,
        cycles: 5,
        ..Options::default()
    };
    let report = run(&problem, &options);
    let near = expected[..3].iter().map(|d| ((d - 1.6) / 0.1).powi(2));
    let mean = (near.sum::<f64>() + 4.0) / 4.0;
    let ran = &report.runs[0];
    assert!(
        (ran.contacts - mean).abs() < 1.0e-3 * mean,
        "{} {mean}",
        ran.contacts
    );
    assert!((ran.cost - ran.misfit - options.contact_weight * mean).abs() < 1.0e-3 * mean);

    let restraints = problem.restraints(&ran.values).unwrap();
    assert_eq!(restraints.len(), 3);
    for (name, value) in &ran.values {
        params.get_mut(name).unwrap().value = *value;
    }
    for (name, value) in ["a", "b", "c", "alpha", "beta", "gamma"].iter().zip(SALT) {
        let state = State::Fixed;
        params.insert(format!("A/{name}"), Param { value, state });
    }
    for (restraint, expected) in restraints.iter().zip(&expected) {
        assert_eq!((restraint.target, restraint.sigma), (1.6, 0.1));
        let found = restraint
            .quantity
            .measure(std::slice::from_ref(&phase), &params);
        assert!((found.unwrap().value - expected).abs() < 1.0e-4);
    }
}

#[test]
fn structures_that_the_data_cannot_tell_apart_are_one() {
    let (problem, truth) = salt_problem(&[]);
    let phase = salt();
    let changed = |change: &dyn Fn([f64; 3]) -> [f64; 3]| -> Values {
        let places = atoms(&phase);
        let of = |label: &str| change(places[label]);
        (places.keys())
            .flat_map(|label| {
                ["x", "y", "z"]
                    .into_iter()
                    .zip(of(label))
                    .map(move |(axis, value)| (format!("A/{label}/{axis}"), value))
            })
            .collect()
    };
    let off = |values: &Values| problem.difference(values, &truth, 0.3).unwrap();
    let same = |values: &Values| off(values).is_some_and(|off| off < 1.0e-6);
    assert!(same(&changed(&|xyz| xyz)));
    assert!(same(&changed(&|[x, y, z]| [x + 0.5, y, z + 0.5])));
    assert!(same(&changed(&|[x, y, z]| [-x, y + 0.5, 0.5 - z])));
    assert_eq!(off(&changed(&|[x, y, z]| [x + 0.25, y, z])), None);
    // Each atom by the same way, which is no change of the origin that the group allows.
    let shifted = off(&changed(&|[x, y, z]| [x, y + 0.02, z])).unwrap();
    assert!((shifted - 0.02 * SALT[1]).abs() < 1.0e-6);
    // Only one oxygen atom into another image, and the two exchanged.
    let mut swapped = truth.clone();
    for axis in ["x", "y", "z"] {
        let [a, b] = ["O1", "O2"].map(|label| format!("A/{label}/{axis}"));
        swapped.insert(a.clone(), truth[&b] + f64::from(u8::from(axis == "z")));
        swapped.insert(b, truth[&a]);
    }
    assert!(same(&swapped));
    for axis in ["x", "y", "z"] {
        let [a, b] = ["P1", "O2"].map(|label| format!("A/{label}/{axis}"));
        swapped.insert(a.clone(), truth[&b]);
        swapped.insert(b, truth[&a]);
    }
    assert_eq!(off(&swapped), None);
}

#[test]
fn a_polar_group_leaves_the_origin_and_the_hand_open() {
    let list = [
        ("Sr1", [0.213, 0.124, 0.317], 1.0),
        ("P1", [0.671, 0.362, 0.243], 1.0),
        ("O1", [0.842, 0.291, 0.129], 1.0),
    ];
    let phase = with_lengths(phase(SALT, "P 1 21 1", &list), &SALT_LENGTHS);
    let params = positions(&phase, &[]).unwrap();
    let observed = simulated(&phase, &atoms(&phase), 1.5);
    let problem = problem_of(&phase, &[], &params, Radiation::Neutron, &observed, &[]).unwrap();
    let truth = values(&params);
    let mut other = truth.clone();
    for (name, value) in &mut other {
        *value = if name.ends_with('y') {
            0.377 - *value
        } else {
            -*value
        };
    }
    let off = problem.difference(&other, &truth, 0.3).unwrap().unwrap();
    assert!(off < 1.0e-6, "{off}");
    // One atom off: the origin takes up half of the way.
    *other.get_mut("A/P1/y").unwrap() += 0.02;
    let off = problem.difference(&other, &truth, 0.3).unwrap().unwrap();
    assert!(off < 0.02 * SALT[1] && off > 0.005 * SALT[1], "{off}");
}

#[test]
fn tied_atoms_move_together() {
    let phase = salt();
    let mut params = positions(&phase, &[]).unwrap();
    let tie = |text: &str| State::Tied(Formula::parse(text).unwrap());
    params.get_mut("A/O2/y").unwrap().state = tie("0.5 - 2 * {A/O1/y} + {A/P1/x}");
    let observed = simulated(&phase, &atoms(&phase), 1.3);
    let make =
        |params: &Params| problem_of(&phase, &[], params, Radiation::Neutron, &observed, &[]);
    let mut free = values(&params);
    assert_eq!(free.len(), 11);
    free.insert("A/O1/y".into(), 0.4);
    free.insert("A/P1/x".into(), 0.1);
    let y = make(&params).unwrap().atoms(&free).unwrap()["O2"][1];
    assert!((y + 0.2).abs() < 1.0e-9, "{y}");
    params.get_mut("A/O2/y").unwrap().state = tie("{A/O1/y} * {A/O1/y}");
    let refused = make(&params).err().unwrap().to_string();
    assert!(refused.contains("A/O2/y"), "{refused}");
}

#[test]
fn a_body_with_an_axis_is_found_within_limits_that_join() {
    let lengths = [("S", 2.847), ("O", 5.803)];
    let flat = |angles| Body {
        name: "so3".into(),
        phase: "A".into(),
        atoms: ["S1", "O1", "O2", "O3"]
            .map(|label| Some(label.into()))
            .into(),
        internal: Internal::Spherical(vec![
            [0.0; 3],
            [1.5, 110.0, 0.0],
            [1.5, 110.0, 120.0],
            [1.5, 110.0, 240.0],
        ]),
        centre: [0.23, 0.41, 0.17],
        angles,
        tls: None,
    };
    let start = ["S1", "O1", "O2", "O3"].map(|label| (label, [0.11, 0.12, 0.13], 1.0));
    let phase = with_lengths(phase(SALT, "P 1 21/c 1", &start), &lengths);
    let bodies = [flat([63.0, 128.0, 41.0])];
    let mut params = positions(&phase, &bodies).unwrap();
    let chi = "A/so3/chi".to_owned();
    // The true angle is at an end of the range.
    params.get_mut(&chi).unwrap().state = State::Free {
        min: Some(41.0),
        max: Some(161.0),
    };
    let truth = values(&params);
    let make = |observed: &[Observed]| {
        let made = problem_of(&phase, &bodies, &params, Radiation::Neutron, observed, &[]);
        made.unwrap()
    };
    let any = simulated(&phase, &atoms(&phase), 3.0);
    let places = make(&any).atoms(&truth).unwrap();
    let observed = simulated(&phase, &places, 1.5);
    let joined = std::slice::from_ref(&chi);
    let problem = make(&observed).joined(joined).unwrap();
    let options = Options {
        cycles: 100,
        ..Options::default()
    };
    let report = run(&problem, &options);
    let best = report.best().unwrap();
    assert!((41.0..=161.0).contains(&best.values[&chi]));
    let off = problem.difference(&best.values, &truth, 0.1).unwrap();
    assert!(off.is_some(), "{best:?}");

    for name in ["A/so3/O1/distance", "A/none/x"] {
        let refused = make(&observed).joined(&[name.into()]).err().unwrap();
        assert!(refused.to_string().contains(name), "{refused}");
    }
}

#[test]
fn limits_around_the_values_fill_in_what_has_none() {
    let phase = salt();
    let own = chain([0.1, 0.2, 0.3], [40.0, 50.0, 60.0], [70.0, 80.0]);
    let atoms = ["N1", "C1", "C2", "O1", "Cl1"].map(|label| (label, [0.11, 0.12, 0.13], 1.0));
    let of_body = self::phase(SALT, "P 1 21/c 1", &atoms);
    let limits = |params: &Params, name: &str| match params[name].state {
        State::Free {
            min: Some(min),
            max: Some(max),
        } => [min, max],
        ref other => panic!("{name}: {other:?}"),
    };
    let around = Around {
        distance: 0.4,
        angle: 25.0,
    };
    let near = |a: [f64; 2], b: [f64; 2]| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1.0e-9);

    let mut params = positions(&phase, &[]).unwrap();
    params.get_mut("A/P1/x").unwrap().value = 0.7;
    params.get_mut("A/O1/x").unwrap().state = State::Fixed;
    let half = State::Free {
        min: Some(0.4),
        max: None,
    };
    params.get_mut("A/O2/x").unwrap().state = half;
    around.limit(&phase, &[], &mut params).unwrap();
    let by = 0.4 / SALT[0];
    assert!(near(limits(&params, "A/P1/x"), [0.7 - by, 0.7 + by]));
    assert!(near(limits(&params, "A/O2/x"), [0.4, 0.488 + by]));
    assert_eq!(params["A/O1/x"].state, State::Fixed);

    let bodies = [own];
    let mut params = positions(&of_body, &bodies).unwrap();
    for name in ["A/chain/O1/distance", "A/chain/O1/angle"] {
        params.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    around.limit(&of_body, &bodies, &mut params).unwrap();
    let of = |name: &str| (limits(&params, name), params[name].value);
    for (name, by) in [
        ("A/chain/z", 0.4 / SALT[2]),
        ("A/chain/phi", 25.0),
        ("A/chain/O1/torsion", 25.0),
        ("A/chain/O1/distance", 0.1),
        ("A/chain/O1/angle", 10.0),
    ] {
        let (limits, value) = of(name);
        assert!(near(limits, [value - by, value + by]), "{name}: {limits:?}");
    }
    assert_eq!(params["A/chain/C1/distance"].state, State::Fixed);

    let none = Around {
        distance: 0.0,
        ..around
    };
    assert!(none.limit(&phase, &[], &mut params).is_err());
}

#[test]
fn an_atom_that_would_leave_its_special_position_is_refused() {
    let half = [
        ("Sr1", [0.2, 0.25, 0.3], 1.0),
        ("O1", [0.1, 0.05, 0.6], 1.0),
    ];
    let own = with_lengths(
        phase([7.0, 8.0, 9.0, 90.0, 90.0, 90.0], "P n m a", &half),
        &SALT_LENGTHS,
    );
    // By itself it has only the parameters that keep it there.
    let params = positions(&own, &[]).unwrap();
    assert!(!params.contains_key("A/Sr1/y"));
    let observed = simulated(&own, &atoms(&own), 1.5);
    assert!(problem_of(&own, &[], &params, Radiation::Neutron, &observed, &[]).is_ok());
    let body = Body {
        name: "pair".into(),
        phase: "A".into(),
        atoms: vec![Some("Sr1".into()), Some("O1".into())],
        internal: Internal::Cartesian(vec![[0.0; 3], [0.0, 0.0, 2.0]]),
        centre: [0.21, 0.13, 0.32],
        angles: [0.0; 3],
        tls: None,
    };
    let bodies = [body];
    let params = positions(&own, &bodies).unwrap();
    let made = problem_of(&own, &bodies, &params, Radiation::Neutron, &observed, &[]);
    let refused = made.err().unwrap().to_string();
    assert!(refused.contains("A/Sr1"), "{refused}");
}

#[test]
fn a_distance_needs_limits_and_a_parameter_a_use() {
    let phase = salt();
    let observed = simulated(&phase, &atoms(&phase), 1.5);
    let body = Body {
        name: "bond".into(),
        phase: "A".into(),
        atoms: vec![Some("P1".into()), Some("O1".into())],
        internal: Internal::ZMatrix(vec![Link::First, Link::Second { distance: 1.5 }]),
        centre: [0.1, 0.2, 0.3],
        angles: [0.0; 3],
        tls: None,
    };
    let bodies = [body];
    let mut params = positions(&phase, &bodies).unwrap();
    let name = "A/bond/O1/distance";
    let make =
        |params: &Params| problem_of(&phase, &bodies, params, Radiation::Neutron, &observed, &[]);
    params.get_mut(name).unwrap().state = State::Free {
        min: Some(1.4),
        max: None,
    };
    assert!(make(&params).err().unwrap().to_string().contains(name));
    params.get_mut(name).unwrap().state = State::Free {
        min: Some(1.4),
        max: Some(1.6),
    };
    let problem = make(&params).unwrap();
    let options = Options {
        runs: 2,
        cycles: 5,
        ..Options::default()
    };
    for run in run(&problem, &options).runs {
        assert!((1.4..=1.6).contains(&run.values[name]));
    }
}

fn line(phase: &str, h: f64, position: f64) -> Extracted {
    Extracted {
        phase: phase.into(),
        hkl: [h, 0.0, 0.0],
        cause: braggfit_engine::Cause::Nuclear,
        multiplicity: 2,
        position,
        width: 0.1,
        area: 10.0 * h,
        esd: Some(5.0),
        factor: h,
        covariances: Vec::new(),
        held: false,
        voigt: None,
    }
}

#[test]
fn peaks_that_overlap_are_one_observation() {
    let mut list = [
        line("A", 3.0, 20.30),
        line("A", 1.0, 20.0),
        line("A", 2.0, 20.04),
        line("A", 4.0, 20.33),
    ];
    // What the one has more the other has less.
    list[1].covariances = vec![(2, -20.5)];
    list[2].covariances = vec![(1, -20.5)];
    let overlap = Overlap {
        within: 0.5,
        error: 0.0,
        equal: false,
        first: None,
    };
    let found = group(&list, "A", overlap).unwrap();
    let hkl: Vec<Vec<i32>> = (found.iter())
        .map(|own| own.reflections.iter().map(|r| r.hkl[0]).collect())
        .collect();
    assert_eq!(hkl, [vec![1, 2], vec![3, 4]]);
    assert_eq!([found[0].value, found[1].value], [30.0, 70.0]);
    assert!((found[0].sigma - 3.0).abs() < 1.0e-12);
    assert!((found[1].sigma - 50.0_f64.sqrt()).abs() < 1.0e-12);

    let overlap = Overlap {
        within: 0.5,
        error: 0.1,
        equal: false,
        first: None,
    };
    let found = group(&list, "A", overlap).unwrap();
    assert!((found[0].sigma - 18.0_f64.sqrt()).abs() < 1.0e-12);
}

#[test]
fn what_another_phase_shares_is_left_out() {
    let list = [
        line("A", 1.0, 20.0),
        line("B", 2.0, 20.04),
        line("A", 3.0, 21.0),
    ];
    let found = group(&list, "A", Overlap::default()).unwrap();
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].reflections[0].hkl, [3, 0, 0]);
    let error = group(&list, "C", Overlap::default())
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("no reflection that is of C alone"),
        "{error}"
    );
}

#[test]
fn satellites_and_areas_without_an_esd_are_refused() {
    let refused = |one: Extracted| {
        group(&[one], "A", Overlap::default())
            .unwrap_err()
            .to_string()
    };
    let own = line("A", 1.0, 20.0);
    assert!(
        refused(Extracted {
            hkl: [0.5, 0.0, 0.0],
            ..own.clone()
        })
        .contains("satellites")
    );
    assert!(refused(Extracted { esd: None, ..own }).contains("no esd"));
}

#[test]
fn a_list_of_intensities_is_read() {
    let phase = salt();
    let powder = "made up\n(3i4,2f10.2,i4)\n 1.5000 0 2\n   1   0   0     12.00      0.50   1\n   \
                  0   1   1     -1.00      0.50   1\n   1   1   0     30.00      0.60   1\n";
    let list = read_intensities(powder, &phase).unwrap();
    assert_eq!(list.len(), 2);
    assert_eq!((list[1].value, list[1].sigma), (30.0, 0.6));
    let hkl: Vec<[i32; 3]> = list[1].reflections.iter().map(|own| own.hkl).collect();
    assert_eq!(hkl, [[0, 1, 1], [1, 1, 0]]);
    let theta = (0.75 / d_spacing(&phase, [0, 1, 1])).asin();
    let expected = 4.0 / (2.0 * theta.sin().powi(2) * theta.cos());
    assert!((list[1].reflections[0].factor / expected - 1.0).abs() < 1.0e-9);

    // cos² of the monochromator, and half of the beam in either plane.
    let polarized = powder.replace("1.5000 0 2\n", "1.5000 0 2\n 0.8 0.0\n");
    let list = read_intensities(&polarized, &phase).unwrap();
    let by = (1.0 + 0.8 * (2.0 * theta).cos().powi(2)) / 1.8;
    assert!((list[1].reflections[0].factor / (by * expected) - 1.0).abs() < 1.0e-9);
    let absorbed = powder.replace("1.5000 0 2", "1.5000 0 2 0.4");
    let refused = read_intensities(&absorbed, &phase).unwrap_err();
    assert!(
        refused.to_string().contains("line 3 gives a μR"),
        "{refused}"
    );

    let crystal = "made up\n(3i4,2f10.2)\n 1.5000 1 0\n   1   0   0     12.00      0.50\n   \
                   1   1   0      3.00      0.20\n";
    let list = read_intensities(crystal, &phase).unwrap();
    assert!(list[0].value == 144.0 && (list[0].sigma - 12.0).abs() < 0.01);
    assert_eq!(list[0].reflections[0].factor, 1.0);
    let open = powder.replace("30.00", "-1.00");
    assert!(read_intensities(&open, &phase).is_err());

    let sums = powder.replace("1.5000 0 2", "1.5000 0 1");
    let list = read_intensities(&sums, &phase).unwrap();
    assert_eq!((list[1].value, list[1].sum), (30.0, Sum::Amplitudes));
    assert_eq!(list[1].reflections[0].factor, 1.0);
    let roots = sums.replace("1.5000 0 1", "1.5000 1 1");
    let list = read_intensities(&roots, &phase).unwrap();
    assert!((list[1].value - 30.0).abs() < 1.0e-9 && (list[1].sigma - 0.6).abs() < 1.0e-9);
}

#[test]
fn a_list_of_sums_is_read_as_it_was_written() {
    let phase = salt();
    let known = |hkl: [i32; 3], squared: f64| {
        let theta = (0.75 / d_spacing(&phase, hkl)).asin();
        let family = phase.space_group().reflection_family(hkl, true).unwrap();
        let factor = family.multiplicity as f64 / (2.0 * theta.sin().powi(2) * theta.cos());
        (Reflection { hkl, factor }, factor * squared)
    };
    // The areas of another radiation, where the corrections are others.
    let sum = |list: &[([i32; 3], f64)], by: f64| {
        let known: Vec<_> = list.iter().map(|&(hkl, f)| known(hkl, f)).collect();
        let value: f64 = known.iter().map(|own| own.1).sum();
        let of = |(own, _): &(Reflection, f64)| Reflection {
            factor: by * own.factor,
            ..*own
        };
        Observed {
            reflections: known.iter().map(of).collect(),
            sum: Sum::Intensities,
            value: by * value,
            sigma: by * 0.01 * value,
        }
    };
    let far = [([0, 1, 1], 20.0), ([1, 1, 0], 7.0)];
    let near = [([1, 0, 0], 31.0)];
    let text = write_intensities(
        "made up",
        &[sum(&far, 5.0), sum(&near, 3.0)],
        &phase,
        Some(1.5),
    );
    let read = read_intensities(&text.unwrap(), &phase).unwrap();
    assert_eq!(read.len(), 2);
    for (read, truth) in read.iter().zip([sum(&near, 1.0), sum(&far, 1.0)]) {
        let hkl = |own: &Observed| own.reflections.iter().map(|r| r.hkl).collect::<Vec<_>>();
        assert_eq!(hkl(read), hkl(&truth));
        assert!((read.value / truth.value - 1.0).abs() < 0.01, "{read:?}");
        assert!((read.sigma / truth.sigma - 1.0).abs() < 0.01, "{read:?}");
    }
    let without =
        write_intensities("made up", &[sum(&far, 1.0), sum(&near, 1.0)], &phase, None).unwrap();
    assert_eq!(read_intensities(&without, &phase).unwrap().len(), 2);
    let short = write_intensities("made up", &[sum(&far, 1.0)], &phase, Some(30.0));
    assert!(short.unwrap_err().to_string().contains("out of reach"));
}

#[test]
fn a_list_may_hold_sums_of_amplitudes() {
    let phase = salt();
    let places = atoms(&phase);
    let params = kept_near(positions(&phase, &[]).unwrap(), 1.0e-3);
    let misfit = |sum| {
        let mut observed = simulated(&phase, &places, 1.3);
        for own in &mut observed {
            let sizes = (own.reflections.iter())
                .map(|one| one.factor * square(&phase, &places, one.hkl).sqrt());
            own.value = 0.37 * sizes.sum::<f64>();
            own.sigma = 0.02 * own.value + 1.0e-3;
            own.sum = sum;
        }
        let problem = problem_of(&phase, &[], &params, Radiation::Neutron, &observed, &[]);
        let options = Options {
            runs: 1,
            cycles: 20,
            ..Options::default()
        };
        run(&problem.unwrap(), &options).runs[0].misfit
    };
    let [right, wrong] = [Sum::Amplitudes, Sum::Intensities].map(misfit);
    assert!(right < 1.0e-3 && wrong > 1.0e-2, "{right} {wrong}");
}

#[test]
fn points_of_a_profile_are_sums_over_a_list() {
    let phase = salt();
    let list = "made up\n(3i4,2f10.2)\n 1.5000 0 2\n   1   0   0     12.00      0.50\n   \
                0   1   1     -1.00      0.50\n   1   1   0     30.00      0.60\n";
    let list = read_intensities(list, &phase).unwrap();
    let points = "! two of them\n 3 3 0\n! N i first last\n 1 7 1 2 50.0 4.0 48.0 30.0 20.0 19 21\n \
                  0.5 1.5\n 2 9 3 3 90.0 9.0 80.0 30.0 21.0 21 21\n 2.5\n 3 9 3 4 90 9 80 30\n 1 2\n";
    let read = observed_points(points, &list).unwrap();
    assert_eq!(read.len(), 2);
    assert_eq!((read[0].value, read[0].sigma), (20.0, 2.0));
    let own: Vec<_> = read[0]
        .reflections
        .iter()
        .map(|one| (one.hkl, one.factor))
        .collect();
    assert_eq!(own, [([1, 0, 0], 0.5), ([0, 1, 1], 1.5)]);
    for (from, to) in [
        (" 50.0 4.0", " 50.0 0.0"),
        ("0.5 1.5", "0.5 1.5 1"),
        ("1 7 1 2", "1 7 2 1"),
    ] {
        assert!(observed_points(&points.replace(from, to), &list).is_err());
    }
}

#[test]
fn a_panic_in_a_run_keeps_its_words_and_ends_the_search() {
    let (problem, _) = salt_problem(&[]);
    for threads in [1, 3] {
        let options = Options {
            runs: 1000,
            threads,
            cycles: 10,
            ..Options::default()
        };
        let finished = AtomicUsize::new(0);
        let searched = catch_unwind(AssertUnwindSafe(|| {
            search(&problem, &options, &Control::default(), &|run| {
                finished.fetch_add(1, Ordering::Relaxed);
                assert!(run.number != 4, "run {} is broken", run.number);
            })
        }));
        let panic = searched.unwrap_err();
        assert_eq!(panic.downcast_ref::<String>().unwrap(), "run 4 is broken");
        assert!(finished.into_inner() < 1000);
    }
}

/// Peaks of one width, a point every tenth of it, and σ = 1; `twice` is put exactly on the one
/// before it.
fn profile(
    phase: &Phase,
    atoms: &BTreeMap<String, [f64; 3]>,
    twice: usize,
) -> (AreaSquares, Vec<Vec<f64>>, Vec<f64>) {
    let hkls: Vec<[i32; 3]> = (0..4)
        .flat_map(|h| (0..5).flat_map(move |k| (-4..5).map(move |l| [h, k, l])))
        .filter(|&hkl| {
            (hkl[0] > 0 || hkl[2] >= 0) && hkl != [0; 3] && square(phase, atoms, hkl) > 1.0e-9
        })
        .collect();
    let mut place = 5.0;
    let mut reflections = Vec::new();
    for (i, hkl) in hkls.iter().enumerate() {
        place += [0.4, 2.0, 0.7][i % 3] * f64::from(i != twice);
        let mut one = line(&phase.name, 0.0, place);
        one.hkl = hkl.map(f64::from);
        one.factor = 1.0 + 0.1 * (i % 4) as f64;
        (one.width, one.area) = (1.0, 1.0);
        reflections.push(one);
    }
    let points = (10.0 * (place + 5.0)) as usize;
    let columns: Vec<Vec<f64>> = (reflections.iter())
        .map(|one| {
            let at = |i| 0.1 * i as f64 - one.position;
            (0..points).map(|i| (-2.77 * at(i) * at(i)).exp()).collect()
        })
        .collect();
    let mut data: Vec<f64> = (0..points).map(|i| 0.5 * (i as f64 * 1.7).sin()).collect();
    for (one, column) in reflections.iter().zip(&columns) {
        let area = 0.37 * one.factor * square(phase, atoms, one.hkl.map(|h| h as i32));
        data.iter_mut()
            .zip(column)
            .for_each(|(y, c)| *y += area * c);
    }
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let squares = AreaSquares {
        normal: (0..columns.len())
            .map(|i| (0..=i).map(|j| dot(&columns[i], &columns[j])).collect())
            .collect(),
        right: columns.iter().map(|column| dot(column, &data)).collect(),
        rest: dot(&data, &data),
        reflections,
    };
    (squares, columns, data)
}

#[test]
fn a_profile_is_compared_point_by_point() {
    let phase = salt();
    let truth = atoms(&phase);
    let params = positions(&phase, &[]).unwrap();
    let (squares, columns, data) = profile(&phase, &truth, 4);
    let setup = setup_of(&phase, Radiation::Neutron);
    let problem = Problem::of_profile(&setup, &phase.name, &[], &params, &squares, &[]).unwrap();
    let options = Options {
        runs: 6,
        cycles: 200,
        ..Options::default()
    };
    let report = run(&problem, &options);
    let right = values(&params);
    let ran = report.best().unwrap();
    let off = problem.difference(&ran.values, &right, 0.1).unwrap();
    assert!(off.is_some(), "{report:?}");

    let mut places = truth;
    for (name, value) in &ran.values {
        let [_, label, axis] = name.split('/').collect::<Vec<_>>()[..] else {
            panic!("{name}");
        };
        places.get_mut(label).unwrap()["xyz".find(axis).unwrap()] = *value;
    }
    let mut calculated = vec![0.0; data.len()];
    for (one, column) in squares.reflections.iter().zip(&columns) {
        let area = one.factor * square(&phase, &places, one.hkl.map(|h| h as i32));
        calculated
            .iter_mut()
            .zip(column)
            .for_each(|(y, c)| *y += area * c);
    }
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let scale = dot(&data, &calculated) / dot(&calculated, &calculated);
    let left: f64 = (data.iter().zip(&calculated))
        .map(|(y, c)| (y - scale * c).powi(2))
        .sum();
    let direct = left / squares.rest;
    assert!(
        (ran.misfit / direct - 1.0).abs() < 1.0e-4,
        "{} {direct}",
        ran.misfit
    );
}

/// Four atoms and their places in Å in a cube of 20 Å.
fn cluster(places: [(&str, [f64; 3]); 4]) -> Phase {
    let atoms = places.map(|(label, xyz)| (label, xyz.map(|v| 0.3 + v / 20.0), 1.0));
    let cell = [20.0, 20.0, 20.0, 90.0, 90.0, 90.0];
    with_lengths(phase(cell, "P 1", &atoms), &SALT_LENGTHS)
}

/// Of a run that hardly moves anything.
fn at_rest(phase: &Phase, contacts: &[Contact], options: Options) -> (Problem, Report) {
    let params = kept_near(positions(phase, &[]).unwrap(), 1.0e-10);
    let observed = simulated(phase, &atoms(phase), 6.0);
    let neutron = Radiation::Neutron;
    let problem = problem_of(phase, &[], &params, neutron, &observed, contacts).unwrap();
    let options = Options {
        runs: 1,
        cycles: 2,
        temperatures: 2,
        ..options
    };
    let report = run(&problem, &options);
    (problem, report)
}

fn names<const N: usize>(labels: [&str; N]) -> [String; N] {
    labels.map(String::from)
}

/// The last bond is turned by 60° clockwise, seen from the second atom to the third.
fn turned() -> Phase {
    let (sin, cos) = 60_f64.to_radians().sin_cos();
    cluster([
        ("Sr1", [1.5, 0.0, 0.0]),
        ("P1", [0.0; 3]),
        ("O1", [0.0, 0.0, 1.5]),
        ("O2", [1.5 * cos, 1.5 * sin, 1.5]),
    ])
}

#[test]
fn angles_and_torsions_are_those_of_the_nearest_images() {
    let torsion = |torsion| Contact::Torsion {
        atoms: names(["Sr1", "P1", "O1", "O2"]),
        torsion,
        sigma: 10.0,
    };
    let angle = |angle| Contact::Angle {
        atoms: names(["Sr1", "P1", "O1"]),
        angle,
        sigma: 5.0,
    };
    let cases = [
        (torsion(60.0), 0.0),
        (torsion(-60.0), 144.0),
        (torsion(-290.0), 1.0),
        (torsion(-130.0), 289.0),
        (angle(90.0), 0.0),
        (angle(110.0), 16.0),
    ];
    for (contact, expected) in cases {
        let (_, report) = at_rest(
            &turned(),
            std::slice::from_ref(&contact),
            Options::default(),
        );
        let found = report.runs[0].contacts;
        assert!((found - expected).abs() < 1.0e-3, "{contact:?}: {found}");
    }

    let (problem, report) = at_rest(&turned(), &[angle(110.0), torsion(0.0)], Options::default());
    let restraints = problem.restraints(&report.runs[0].values).unwrap();
    assert_eq!(restraints.len(), 2);
    assert_eq!((restraints[0].target, restraints[0].sigma), (110.0, 5.0));
    assert_eq!((restraints[1].target, restraints[1].sigma), (0.0, 10.0));
    let phase = turned();
    let mut params = positions(&phase, &[]).unwrap();
    let names = ["a", "b", "c", "alpha", "beta", "gamma"];
    for (name, value) in names.iter().zip(phase.cell()) {
        let state = State::Fixed;
        params.insert(format!("A/{name}"), Param { value, state });
    }
    let held = restraints[1].quantity.measure(&[phase], &params).unwrap();
    assert!((held.value - 60.0).abs() < 1.0e-3, "{}", held.value);
    assert!(restraints[0].quantity.to_string().contains("Sr1 – P1 – O1"));
}

#[test]
fn an_angle_takes_two_different_images_of_one_atom() {
    let atoms = [("P1", [0.5; 3], 1.0), ("O1", [0.5, 0.5, 0.1], 1.0)];
    let cell = [4.0, 9.0, 3.0, 90.0, 90.0, 90.0];
    let phase = with_lengths(phase(cell, "P m m m", &atoms), &SALT_LENGTHS);
    let mut params = positions(&phase, &[]).unwrap();
    params = kept_near(params, 1.0e-7);
    let observed = simulated(&phase, &self::atoms(&phase), 1.3);
    let contact = Contact::Angle {
        atoms: names(["O1", "P1", "O1"]),
        angle: 170.0,
        sigma: 10.0,
    };
    let neutron = Radiation::Neutron;
    let problem = problem_of(&phase, &[], &params, neutron, &observed, &[contact]).unwrap();
    let options = Options {
        runs: 1,
        cycles: 2,
        ..Options::default()
    };
    let found = run(&problem, &options).runs[0].contacts;
    assert!((found - 1.0).abs() < 1.0e-3, "{found}");
}

#[test]
fn a_farther_neighbour_counts_less_in_the_effective_coordination() {
    let phase = cluster([
        ("P1", [0.0; 3]),
        ("O1", [2.0, 0.0, 0.0]),
        ("O2", [0.0, 2.5, 0.0]),
        ("Sr1", [0.0, 0.0, 1.0]),
    ]);
    let contact = Contact::Coordination {
        atom: "P1".into(),
        to: vec!["O1".into(), "O2".into()],
        number: 1.0,
        sigma: 0.1,
    };
    let (_, report) = at_rest(&phase, &[contact], Options::default());
    let found = 1.0 + 0.1 * report.runs[0].contacts.sqrt();
    assert!((found - 1.165_655_1).abs() < 1.0e-5, "{found}");
}

#[test]
fn valences_are_the_sums_over_the_bonds_of_each_atom() {
    let phase = salt();
    let charges = BTreeMap::from([("Sr", 2), ("P", 5), ("O1", -2), ("O2", -2)]);
    let charges: BTreeMap<String, i32> = (charges.into_iter())
        .map(|(name, charge)| (name.into(), charge))
        .collect();
    let pairs = names(["Sr2+ O2- 2.1 0.37", "P5+ O2- 1.6 0.4"]);
    let contact = |pairs: &[String]| Contact::Valences {
        charges: charges.clone(),
        pairs: pairs.to_vec(),
        table: None,
        sigma: 0.2,
    };
    let (_, report) = at_rest(&phase, &[contact(&pairs)], Options::default());

    let places = atoms(&phase);
    let bond = |cation: &str, anion: &str| -> f64 {
        let (r0, b) = if cation == "P1" {
            (1.6, 0.4)
        } else {
            (2.1, 0.37)
        };
        let near = distances(&phase, places[cation], places[anion]).into_iter();
        near.filter(|d| *d <= 4.5)
            .map(|d: f64| ((r0 - d) / b).exp())
            .sum()
    };
    let off = [
        bond("Sr1", "O1") + bond("Sr1", "O2") - 2.0,
        bond("P1", "O1") + bond("P1", "O2") - 5.0,
        bond("Sr1", "O1") + bond("P1", "O1") - 2.0,
        bond("Sr1", "O2") + bond("P1", "O2") - 2.0,
    ];
    let expected = off.iter().map(|off| (off / 0.2).powi(2)).sum::<f64>() / 4.0;
    let found = report.runs[0].contacts;
    assert!(
        (found - expected).abs() < 1.0e-3 * expected,
        "{found} {expected}"
    );

    let path = std::env::temp_dir().join(format!("braggfit-search-table-{}", std::process::id()));
    let mut text = b"# r0 in \xc5\nloop_\n_valence_param_atom_1\n_valence_param_atom_1_valence\n\
        _valence_param_atom_2\n_valence_param_atom_2_valence\n_valence_param_ro\n\
        _valence_param_b\n"
        .to_vec();
    text.extend(b"Sr 2 O -2 2.1 0.37\nP 5 O -2 1.6 0.4\n");
    std::fs::write(&path, text).unwrap();
    let mut of_table = contact(&[]);
    if let Contact::Valences { table, .. } = &mut of_table {
        *table = Some(path.clone());
    }
    let (_, report) = at_rest(&phase, &[of_table], Options::default());
    std::fs::remove_file(&path).unwrap();
    assert_eq!(report.runs[0].contacts, found);

    let params = positions(&phase, &[]).unwrap();
    let observed = simulated(&phase, &atoms(&phase), 3.0);
    let lacking = [contact(&pairs[..1])];
    let neutron = Radiation::Neutron;
    let error = problem_of(&phase, &[], &params, neutron, &observed, &lacking).err();
    assert!(error.unwrap().to_string().contains("P5+ O2-"));
}

#[test]
fn ions_of_like_charge_push_each_other_within_their_reach() {
    let phase = salt();
    let contact = |reach| Contact::Repulsion {
        charges: [("Sr", 2), ("P", 5), ("O1", -2), ("O2", 0)]
            .map(|(name, charge)| (name.to_owned(), charge))
            .into(),
        reach,
        sigma: 0.5,
    };
    let (_, report) = at_rest(&phase, &[contact(4.2)], Options::default());

    let places = atoms(&phase);
    let push = |one: &str, other: &str, product: f64| -> f64 {
        let near = distances(&phase, places[one], places[other]).into_iter();
        near.filter(|d| *d > 1.0e-3 && *d < 4.2)
            .map(|d| product * (1.0 / d - 1.0 / 4.2))
            .sum()
    };
    let sums = [
        push("Sr1", "Sr1", 4.0) + push("Sr1", "P1", 10.0),
        push("P1", "P1", 25.0) + push("P1", "Sr1", 10.0),
        push("O1", "O1", 4.0),
    ];
    assert!(sums[0] > 0.0);
    let expected = sums.iter().map(|sum| (sum / 0.5).powi(2)).sum::<f64>() / 3.0;
    let found = report.runs[0].contacts;
    assert!(
        (found - expected).abs() < 1.0e-3 * expected,
        "{found} {expected}"
    );

    let params = positions(&phase, &[]).unwrap();
    let observed = simulated(&phase, &atoms(&phase), 3.0);
    let far = [contact(5.0)];
    assert!(problem_of(&phase, &[], &params, Radiation::Neutron, &observed, &far).is_err());
}

#[test]
fn kinds_of_contacts_count_by_their_weights_from_a_given_temperature() {
    let contacts = [
        Contact::Torsion {
            atoms: names(["Sr1", "P1", "O1", "O2"]),
            torsion: 70.0,
            sigma: 10.0,
        },
        Contact::Angle {
            atoms: names(["Sr1", "P1", "O1"]),
            angle: 100.0,
            sigma: 5.0,
        },
    ];
    let options = Options {
        weights: Weights {
            torsion: 3.0,
            angle: 0.5,
            ..Weights::default()
        },
        first_temperature: Some(0.2),
        ..Options::default()
    };
    let (problem, report) = at_rest(&turned(), &contacts, options);
    let own = &report.runs[0];
    assert!((own.contacts - 2.5).abs() < 1.0e-3, "{}", own.contacts);
    assert!((own.cost - own.misfit - 0.05 * 2.5).abs() < 1.0e-4);

    let below = [
        Options {
            first_temperature: Some(-0.1),
            ..Options::default()
        },
        Options {
            weights: Weights {
                apart: -1.0,
                ..Weights::default()
            },
            ..Options::default()
        },
    ];
    for options in below {
        assert!(search(&problem, &options, &Control::default(), &|_| {}).is_err());
    }
}

/// Four atoms that stand where they belong, and their search.
fn in_place(observed: impl Fn(&mut Vec<Observed>)) -> (Problem, Values) {
    let phase = salt();
    let mut params = positions(&phase, &[]).unwrap();
    for own in params.values_mut() {
        own.state = State::Free {
            min: Some(0.0),
            max: Some(1.0),
        };
    }
    let mut list = simulated(&phase, &atoms(&phase), 1.3);
    observed(&mut list);
    let problem = problem_of(&phase, &[], &params, Radiation::Neutron, &list, &[]).unwrap();
    (problem, values(&params))
}

#[test]
fn a_search_may_start_at_the_present_values() {
    let (problem, truth) = in_place(|_| {});
    let options = Options {
        runs: 1,
        cycles: 5,
        temperatures: 1,
        first_temperature: Some(0.0),
        start: Start::Present,
        ..Options::default()
    };
    // Downhill alone, so that the places are kept.
    let report = run(&problem, &options);
    let best = &report.runs[0];
    assert!(best.misfit < 1.0e-3, "{best:?}");
    for (name, value) in &truth {
        assert!((best.values[name] - value).abs() < 0.01, "{name}");
    }

    let phase = salt();
    let mut params = positions(&phase, &[]).unwrap();
    for own in params.values_mut() {
        own.state = State::Free {
            min: Some(own.value + 0.1),
            max: Some(own.value + 0.2),
        };
    }
    let list = simulated(&phase, &atoms(&phase), 1.3);
    let far = problem_of(&phase, &[], &params, Radiation::Neutron, &list, &[]).unwrap();
    let refused = search(&far, &options, &Control::default(), &|_| {}).unwrap_err();
    assert!(refused.to_string().contains("no search can start"));
}

#[test]
fn a_run_ends_by_its_steps_or_by_what_it_accepts() {
    let (problem, truth) = in_place(|_| {});
    let base = Options {
        runs: 1,
        cycles: 20,
        cooling: 0.8,
        ..Options::default()
    };
    let temperatures = |options: &Options| run(&problem, options).runs[0].temperatures;
    let usual = temperatures(&base);
    let coarse = Options {
        last_step: 0.3,
        ..base.clone()
    };
    assert!(temperatures(&coarse) < usual);
    let half = Options {
        least_accepted: 0.5,
        settling: 5,
        ..base.clone()
    };
    assert!(temperatures(&half) < usual);

    // Steps as they are find the end by themselves, where nothing is taken any more.
    let name = truth.keys().next().unwrap();
    let fixed = Options {
        fixed_steps: true,
        steps: truth.keys().map(|name| (name.clone(), 0.2)).collect(),
        ..base.clone()
    };
    let done = temperatures(&fixed);
    assert!(done > 1 && done < base.temperatures, "{done}");

    let refused = |options: Options| {
        let error = search(&problem, &options, &Control::default(), &|_| {}).unwrap_err();
        error.to_string()
    };
    let steps = |name: &str, step: f64| Options {
        steps: [(name.to_owned(), step)].into(),
        ..base.clone()
    };
    assert!(refused(steps("Xx9/x", 0.1)).contains("does not move"));
    assert!(refused(steps(name, 0.0)).contains("above 0"));
    let settling = Options {
        settling: 20,
        ..base.clone()
    };
    assert!(refused(settling).contains("fewer"));
    let present = Options {
        trials: 10,
        start: Start::Present,
        ..base.clone()
    };
    assert!(refused(present).contains("trials at random"));
}

#[test]
fn trials_at_random_give_the_best_of_them_refined() {
    let phase = salt();
    let params = kept_near(positions(&phase, &[]).unwrap(), 0.1);
    let list = simulated(&phase, &atoms(&phase), 1.3);
    let problem = problem_of(&phase, &[], &params, Radiation::Neutron, &list, &[]).unwrap();
    let truth = values(&params);
    let few = Options {
        runs: 4,
        trials: 1,
        ..Options::default()
    };
    let many = Options {
        trials: 3000,
        ..few.clone()
    };
    let (one, best) = (run(&problem, &few), run(&problem, &many));
    let cost = |report: &Report| report.best().unwrap().cost;
    assert!(cost(&best) < cost(&one));
    assert!(best.runs.iter().all(|run| run.temperatures == 0));
    assert!(found(&problem, &best, &truth) > 0);
}

#[test]
fn absolute_deviations_give_the_usual_r_and_do_not_mind_the_errors() {
    let spoil = |list: &mut Vec<Observed>| {
        list[3].value *= 1.5;
        list[5].sigma *= 100.0;
    };
    let (problem, truth) = in_place(spoil);
    let (mut list, phase) = (Vec::new(), salt());
    list.extend(simulated(&phase, &atoms(&phase), 1.3));
    let calculated: Vec<f64> = list.iter().map(|own| own.value).collect();
    spoil(&mut list);
    let ratio = list.iter().map(|own| own.value).sum::<f64>() / calculated.iter().sum::<f64>();
    let off = |(own, c): (&Observed, &f64)| (own.value - ratio * c).abs();
    let r = list.iter().zip(&calculated).map(off).sum::<f64>()
        / list.iter().map(|own| own.value).sum::<f64>();
    let start = Options {
        runs: 1,
        cycles: 1,
        temperatures: 1,
        first_temperature: Some(0.0),
        start: Start::Present,
        ..Options::default()
    };
    let problem = problem.costing(Cost::Absolute).unwrap();
    let report = run(&problem, &start);
    let misfit = report.runs[0].misfit;
    assert!(misfit <= r + 1.0e-9 && misfit > 0.5 * r, "{misfit} {r}");
    let whole = run(&problem, &Options::default());
    assert!(found(&problem, &whole, &truth) > 0);
}

#[test]
fn a_kept_scale_is_that_of_the_data() {
    let options = Options {
        runs: 1,
        cycles: 1,
        temperatures: 1,
        first_temperature: Some(0.0),
        start: Start::Present,
        ..Options::default()
    };
    let (phase, places) = (salt(), atoms(&salt()));
    let of = |scale: f64| {
        let (problem, _) = in_place(|list| {
            for own in list {
                let squares = own.reflections.iter();
                let sum = squares.map(|one| one.factor * square(&phase, &places, one.hkl));
                own.value = 2.0 * sum.sum::<f64>();
            }
        });
        problem.scaled(scale)
    };
    let misfit = |scale| run(&of(scale).unwrap(), &options).runs[0].misfit;
    assert!(misfit(2.0) < 1.0e-9);
    assert!(misfit(1.0) > 0.05);
    assert!(of(0.0).is_err());
}

#[test]
fn sums_of_coordinates_are_held() {
    let (problem, _) = in_place(|_| {});
    let held = |value: f64| Options {
        runs: 2,
        cycles: 40,
        contact_weight: 1.0,
        sums: vec![HeldSum {
            sum: [("A/O1/x".to_owned(), 1.0), ("A/O2/x".to_owned(), -2.0)].into(),
            value,
            sigma: 1.0e-3,
        }],
        ..Options::default()
    };
    for value in [0.11, 0.37] {
        for run in &run(&problem, &held(value)).runs {
            let sum = run.values["A/O1/x"] - 2.0 * run.values["A/O2/x"];
            assert!((sum - value).abs() < 5.0e-3, "{sum} {value}");
            assert!((run.cost - run.misfit - run.contacts).abs() < 1.0e-6);
        }
    }
    let refused = |own: HeldSum| {
        let options = Options {
            sums: vec![own],
            ..Options::default()
        };
        let error = search(&problem, &options, &Control::default(), &|_| {}).unwrap_err();
        error.to_string()
    };
    let one = |name: &str, sigma: f64| HeldSum {
        sum: [(name.to_owned(), 1.0)].into(),
        value: 0.0,
        sigma,
    };
    assert!(refused(one("A/scale", 0.1)).contains("moves by itself"));
    assert!(refused(one("A/O1/x", 0.0)).contains("σ"));
}

/// The scattering lengths of two patterns: one does not tell P from O, the other not Sr from P.
const BLIND: [[(&str, f64); 3]; 2] = [
    [("Sr", 9.0), ("P", 5.5), ("O", 5.5)],
    [("Sr", 7.0), ("P", 7.0), ("O", 3.0)],
];

/// Two patterns find together what each alone leaves open.
fn each_leaves_atoms_open(parts: &[Problem; 2], right: &Values, options: &Options) {
    let [one, two] = parts;
    let is_right = |values: &Values| one.difference(values, right, 0.1).unwrap().is_some();
    for alone in parts {
        let report = run(alone, options);
        let best = report.best().unwrap().misfit;
        let as_good = report.runs.iter().filter(|run| run.misfit < 1.1 * best);
        let wrong = as_good.filter(|run| !is_right(&run.values)).count();
        assert!(wrong > 0, "one pattern is enough: {:?}", report.solutions);
    }
    let together = |weights: [f64; 2]| {
        let parts = [(weights[0], one), (weights[1], two)];
        search_several(&parts, options, &Control::default(), &|_| {}).unwrap()
    };
    let report = together([1.0, 1.0]);
    let best = report.best().unwrap();
    assert!(is_right(&best.values), "{best:?}");
    for run in &report.runs {
        assert_eq!(run.misfits.len(), 2);
        assert!((run.misfit - 0.5 * (run.misfits[0] + run.misfits[1])).abs() < 1.0e-12);
        assert!(is_right(&run.values) || run.misfit > 2.0 * best.misfit);
    }
    // Only the ratio of the weights counts.
    assert_eq!(together([3.0, 3.0]), report);
    let own = &together([3.0, 1.0]).runs[0];
    let mean = 0.75 * own.misfits[0] + 0.25 * own.misfits[1];
    assert!((own.misfit - mean).abs() < 1.0e-12);
}

fn blind(d_min: [f64; 2], contacts: &[Contact]) -> ([Problem; 2], Values) {
    let params = positions(&salt(), &[]).unwrap();
    let parts = [0, 1].map(|i| {
        let phase = with_lengths(salt(), &BLIND[i]);
        let observed = simulated(&phase, &atoms(&phase), d_min[i]);
        problem_of(
            &phase,
            &[],
            &params,
            Radiation::Neutron,
            &observed,
            contacts,
        )
        .unwrap()
    });
    (parts, values(&params))
}

#[test]
fn lists_of_two_patterns_find_what_each_leaves_open() {
    // One list is more than twice as long as the other.
    let (parts, right) = blind([1.0, 1.6], &[]);
    let [many, few] = [1.0, 1.6].map(|d_min| simulated(&salt(), &atoms(&salt()), d_min).len());
    assert!(many > 2 * few, "{many} {few}");
    each_leaves_atoms_open(&parts, &right, &Options::default());
}

#[test]
fn trials_over_two_patterns_find_what_each_leaves_open() {
    // One pattern does not see P, the other not Sr.
    let params = kept_near(positions(&salt(), &[]).unwrap(), 0.1);
    let unseen = [
        [("Sr", 7.0), ("P", 0.0), ("O", 5.8)],
        [("Sr", 0.0), ("P", 5.1), ("O", 5.8)],
    ];
    let parts = unseen.map(|lengths| {
        let phase = with_lengths(salt(), &lengths);
        let list = simulated(&phase, &atoms(&phase), 1.3);
        problem_of(&phase, &[], &params, Radiation::Neutron, &list, &[]).unwrap()
    });
    let trials = Options {
        runs: 4,
        trials: 3000,
        ..Options::default()
    };
    each_leaves_atoms_open(&parts, &values(&params), &trials);
}

#[test]
fn points_of_two_profiles_find_what_each_leaves_open() {
    let params = positions(&salt(), &[]).unwrap();
    let parts = [0, 1].map(|i| {
        let phase = with_lengths(salt(), &BLIND[i]);
        let (squares, ..) = profile(&phase, &atoms(&phase), 4);
        let setup = setup_of(&phase, Radiation::Neutron);
        Problem::of_profile(&setup, &phase.name, &[], &params, &squares, &[]).unwrap()
    });
    each_leaves_atoms_open(&parts, &values(&params), &Options::default());
}

#[test]
fn what_two_patterns_cannot_share_is_refused() {
    let (parts, _) = blind([1.6, 1.6], &[]);
    let reason = |parts: &[(f64, &Problem)]| {
        let options = Options::default();
        let report = search_several(parts, &options, &Control::default(), &|_| {});
        report.err().unwrap().to_string()
    };
    let [one, two] = &parts;
    for weight in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(reason(&[(1.0, one), (weight, two)]).contains("a number above 0"));
    }
    assert!(reason(&[]).contains("no pattern"));
    let mut held = positions(&salt(), &[]).unwrap();
    held.get_mut("A/P1/x").unwrap().state = State::Fixed;
    let phase = with_lengths(salt(), &BLIND[1]);
    let list = simulated(&phase, &atoms(&phase), 1.6);
    let fewer = problem_of(&phase, &[], &held, Radiation::Neutron, &list, &[]).unwrap();
    assert!(reason(&[(1.0, one), (1.0, &fewer)]).contains("the same parameters"));
}

#[test]
fn contacts_count_once_beside_two_patterns() {
    let phase = salt();
    let shortest = distances(&phase, atoms(&phase)["P1"], atoms(&phase)["O1"])[0];
    let contact = Contact::Nearest {
        atom: "P1".into(),
        to: vec!["O1".into()],
        number: 1,
        distance: shortest + 0.4,
        sigma: 0.1,
    };
    let (parts, _) = blind([1.6, 1.6], &[contact]);
    let options = Options {
        start: Start::Present,
        runs: 1,
        temperatures: 1,
        cycles: 1,
        first_temperature: Some(0.0),
        ..Options::default()
    };
    let weighted = [(1.0, &parts[0]), (3.0, &parts[1])];
    let report = search_several(&weighted, &options, &Control::default(), &|_| {}).unwrap();
    let run = &report.runs[0];
    assert!(run.contacts > 0.0);
    let cost = run.misfit + options.contact_weight * run.contacts;
    assert!((run.cost - cost).abs() < 1.0e-9, "{run:?}");
}
