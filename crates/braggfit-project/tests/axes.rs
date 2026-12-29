//! A phase on other axes is the same crystal.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::sync::Arc;

use braggfit_engine::{
    Average, Body, CellAxis, Component, DirectedPart, Experiment, ExtraSize, FourierMoment,
    HklRule, HklShift, IntensityList, Internal, Line, Link, ListKind, ListedSize, Magnetic,
    MagneticAtom, MagneticDomain, MagneticFormFactor, Member, Moments, Phase, RadialTerm,
    Radiation, Sampling, Setup, SizeShape, StackCount, StackLayer, StackSpread, StackTransition,
    Stacked, State, StrainComponent, StrainLaw, TermSpec, TextureAxis, Tls,
};
use braggfit_io::Pattern;
use braggfit_project::{ChangeAxes, Command, Project, Reply, Snapshot};

const FREE: State = State::Free {
    min: None,
    max: None,
};

const MONOCLINIC: &str = "data_m
_cell_length_a 7.1
_cell_length_b 8.3
_cell_length_c 9.7
_cell_angle_alpha 90
_cell_angle_beta 101.3
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1 21/n 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
Fe1 Fe3+ 0.1234 0.2345 0.3456 0.9 0.01
O1 O2- 0.62 0.13 0.81 1 0.015
O2 O2- 0 0 0.5 1 0.02
loop_
_atom_site_aniso_label
_atom_site_aniso_U_11
_atom_site_aniso_U_22
_atom_site_aniso_U_33
_atom_site_aniso_U_23
_atom_site_aniso_U_13
_atom_site_aniso_U_12
Fe1 0.011 0.014 0.009 0.001 0.003 -0.002
";

const RHOMBOHEDRAL: &str = "data_r
_cell_length_a 5.4
_cell_length_b 5.4
_cell_length_c 13.2
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
_space_group_name_H-M_alt 'R -3 c :H'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
La La3+ 0 0 0.25 1 0.008
Mn Mn3+ 0 0 0 1 0.004
O O2- 0.45 0 0.25 1 0.012
";

const CENTRED: &str = "data_c
_cell_length_a 9.1
_cell_length_b 5.7
_cell_length_c 6.6
_cell_angle_alpha 90
_cell_angle_beta 107
_cell_angle_gamma 90
_space_group_name_H-M_alt 'C 1 2/m 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
Mn Mn2+ 0.21 0 0.34 1 0.007
O O2- 0.1 0.23 0.71 1 0.01
";

fn setup(phase: Phase, radiation: Radiation, points: u32) -> Setup {
    let two_theta: Vec<f64> = (0..points).map(|i| 15.0 + 0.02 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.0)],
        radiation,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 20,
        terms: Vec::new(),
    }
}

fn project(cif: &str, radiation: Radiation, magnetic: Option<Magnetic>) -> Project {
    let mut phase = Phase::from_cif_text("g", Arc::from(cif)).unwrap();
    phase.magnetic = magnetic;
    let setup = setup(phase, radiation, 800);
    let project = Project::new(setup).unwrap();
    set(&project, "g/scale", 3.0);
    project
}

fn xray(cif: &str) -> Project {
    project(cif, Radiation::XRay { polarization: 0.5 }, None)
}

fn set(project: &Project, name: &str, value: f64) {
    let name = name.to_owned();
    project.execute(Command::Set { name, value }).unwrap();
}

fn state(project: &Project, name: &str, state: State) {
    let name = name.to_owned();
    project.execute(Command::SetState { name, state }).unwrap();
}

fn tied(text: &str) -> State {
    State::Tied(braggfit_engine::Formula::parse(text).unwrap())
}

fn now(project: &Project) -> Arc<Snapshot> {
    project.snapshot()
}

fn patterns(project: &Project) -> Vec<Vec<f64>> {
    let Reply::Calculated { patterns: all, .. } = project
        .execute(Command::Calculate { revision: None })
        .unwrap()
    else {
        panic!("the reply to this request");
    };
    all.into_iter().map(|own| own.calculated).collect()
}

fn asked(axes: [[f64; 3]; 3], origin: [f64; 3]) -> Command {
    Command::ChangeAxes(Box::new(ChangeAxes {
        phase: "g".into(),
        axes,
        origin,
    }))
}

/// The largest difference over the highest point.
fn off(before: &[Vec<f64>], after: &[Vec<f64>]) -> f64 {
    let one = |(a, b): (&Vec<f64>, &Vec<f64>)| {
        let highest = a.iter().copied().fold(0.0, f64::max);
        let pairs = a.iter().zip(b).map(|(a, b)| (a - b).abs());
        pairs.fold(0.0, f64::max) / highest
    };
    before.iter().zip(after).map(one).fold(0.0, f64::max)
}

#[track_caller]
fn change(project: &Project, axes: [[f64; 3]; 3], origin: [f64; 3]) {
    let before = patterns(project);
    project.execute(asked(axes, origin)).unwrap();
    let off = off(&before, &patterns(project));
    assert!(off < 1.0e-9, "{off:e}");
}

#[track_caller]
fn refused(project: &Project, axes: [[f64; 3]; 3], reason: &str) {
    let before = now(project).revision;
    let error = project.execute(asked(axes, [0.0; 3])).err().unwrap();
    assert!(error.to_string().contains(reason), "{error}");
    assert_eq!(now(project).revision, before);
}

fn value(project: &Project, name: &str) -> f64 {
    now(project).params[name].value
}

const TO_C: [[f64; 3]; 3] = [[-1.0, 0.0, -1.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]];

fn back(axes: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let minor = |i: usize, j: usize| {
        let [a, b] = [(j + 1) % 3, (j + 2) % 3];
        let [c, d] = [(i + 1) % 3, (i + 2) % 3];
        axes[a][c] * axes[b][d] - axes[a][d] * axes[b][c]
    };
    let det: f64 = (0..3).map(|j| axes[0][j] * minor(j, 0)).sum();
    std::array::from_fn(|i| std::array::from_fn(|j| minor(i, j) / det))
}

#[test]
fn a_glide_on_other_axes_keeps_anisotropic_atoms() {
    let project = xray(MONOCLINIC);
    let before = now(&project);
    change(&project, TO_C, [0.0; 3]);
    let cell = now(&project).experiment.patterns[0].setup.phases[0].cell();
    assert!((cell[0] - 10.84).abs() < 0.2, "{cell:?}");
    change(&project, back(TO_C), [0.0; 3]);
    for (name, own) in &before.params {
        let again = value(&project, name);
        assert!((again - own.value).abs() < 1.0e-9, "{name}: {again}");
    }
}

#[test]
fn an_origin_goes_along() {
    let project = xray(MONOCLINIC);
    change(&project, TO_C, [0.25, 0.0, 0.5]);
    let error = project.execute(asked(TO_C, [0.0, 0.07, 0.0])).err();
    let error = error.unwrap().to_string();
    assert!(error.contains("with this origin"), "{error}");
}

#[test]
fn a_rhombohedral_lattice_has_two_cells() {
    let project = xray(RHOMBOHEDRAL);
    let third = 1.0 / 3.0;
    let axes = [
        [2.0 * third, third, third],
        [-third, third, third],
        [-third, -2.0 * third, third],
    ];
    change(&project, axes, [0.0; 3]);
    let cell = now(&project).experiment.patterns[0].setup.phases[0].cell();
    assert!((cell[0] - cell[1]).abs() < 1.0e-9 && (cell[3] - cell[5]).abs() < 1.0e-9);
    // Three times the volume in the hexagonal cell.
    assert!((value(&project, "g/scale") - 27.0).abs() < 1.0e-9);
    change(&project, back(axes), [0.0; 3]);
    assert!((value(&project, "g/scale") - 3.0).abs() < 1.0e-9);
}

#[test]
fn a_centred_cell_has_a_primitive_one() {
    let project = xray(CENTRED);
    let axes = [[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]];
    change(&project, axes, [0.0; 3]);
    change(&project, back(axes), [0.0; 3]);
    // One of the two places that the centring makes the same.
    let x = 2.0 * (value(&project, "g/Mn/x") - 0.21);
    assert!((x - x.round()).abs() < 1.0e-9, "{x}");
}

#[test]
fn a_larger_cell_keeps_the_old_lattice() {
    let project = xray(CENTRED);
    change(
        &project,
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]],
        [0.0; 3],
    );
}

fn moments(wave: [f64; 3], imaginary: [f64; 3]) -> Magnetic {
    Magnetic {
        nuclear: true,
        waves: vec![wave],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "Fe".into(),
            site: "Fe1".into(),
            image: "x,y,z".into(),
            multipoles: Vec::new(),
            form_factor: MagneticFormFactor::from(vec![RadialTerm {
                weight: 1.0,
                order: 0,
                gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
                constant: 0.0,
            }]),
            moments: vec![FourierMoment {
                real: [3.0, 1.0, -2.0],
                imaginary,
            }],
            form: braggfit_engine::MomentForm::Components,
        }]),
    }
}

#[track_caller]
fn there_and_back(wave: [f64; 3], imaginary: [f64; 3]) {
    let bare = project(MONOCLINIC, Radiation::Neutron, None);
    for axes in [TO_C, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]]] {
        let magnetic = Some(moments(wave, imaginary));
        let own = project(MONOCLINIC, Radiation::Neutron, magnetic);
        assert!(off(&patterns(&bare), &patterns(&own)) > 1.0e-3);
        change(&own, axes, [0.0; 3]);
        change(&own, back(axes), [0.0; 3]);
        assert!((value(&own, "g/Fe/mx") - 3.0).abs() < 1.0e-9);
    }
}

#[test]
fn moments_of_the_cell_go_along() {
    there_and_back([0.0; 3], [0.0; 3]);
}

#[test]
fn moments_with_a_wave_of_halves_go_along() {
    there_and_back([0.5, 0.0, 0.5], [0.0; 3]);
}

#[test]
fn moments_with_any_wave_go_along() {
    there_and_back([0.13, 0.0, 0.27], [0.5, 2.0, 1.0]);
}

#[test]
fn magnetic_operations_go_along() {
    let mut magnetic = moments([0.0; 3], [0.0; 3]);
    magnetic.operations = vec!["-x+1/2,y+1/2,-z+1/2,-1".into(), "-x,-y,-z,1".into()];
    let own = project(MONOCLINIC, Radiation::Neutron, Some(magnetic));
    change(&own, TO_C, [0.0, 0.0, 0.5]);
    let double = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]];
    change(&own, double, [0.0; 3]);
}

/// Turned about a, which the new axes call b.
#[test]
fn magnetic_domains_go_along() {
    let square = MONOCLINIC.replace("101.3", "90");
    let mut phase = Phase::from_cif_text("g", Arc::from(square)).unwrap();
    phase.magnetic = Some(moments([0.0; 3], [0.0; 3]));
    let mut setup = setup(phase, Radiation::Neutron, 60);
    setup.data = Arc::new(Pattern {
        intensity: vec![1.0; 60],
        two_theta: (1..=60).map(f64::from).collect(),
        sigma: None,
    });
    let one = |n: i32| {
        vec![Component {
            hkl: [n % 4, n / 4 % 4, 1 + n / 16],
            ..Component::default()
        }]
    };
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new((0..60).map(one).collect()),
    });
    let domains = TermSpec::MagneticDomains {
        phase: 0,
        domains: vec![MagneticDomain {
            amplitudes: 0,
            rotation: [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
            turns_atoms: false,
            conjugate: false,
        }],
    };
    setup.background_terms = 0;
    setup.terms = [list, domains]
        .map(|own| own.build(&setup.phases).unwrap())
        .to_vec();
    let project = Project::new(setup).unwrap();
    set(&project, "g/scale", 3.0);
    let bare = patterns(&project);
    set(&project, "g/domain2", 0.4);
    assert!(off(&bare, &patterns(&project)) > 1.0e-3);
    let turned = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    returned(&project, turned);
}

#[test]
fn patterns_share_the_atoms_after_it() {
    let mut patterns = Vec::new();
    for (name, radiation) in [
        ("x", Radiation::XRay { polarization: 0.5 }),
        ("n", Radiation::Neutron),
    ] {
        let mut phase = Phase::from_cif_text("g", Arc::from(MONOCLINIC)).unwrap();
        if name == "n" {
            phase.magnetic = Some(moments([0.0; 3], [0.0; 3]));
        }
        let setup = setup(phase, radiation, 2000);
        patterns.push(Member {
            name: name.into(),
            weight: 1.0,
            setup,
        });
    }
    let own = Project::new(Experiment {
        patterns,
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    set(&own, "x/g/scale", 2.0);
    set(&own, "n/g/scale", 5.0);
    let names = now(&own).params.len();
    change(&own, TO_C, [0.0; 3]);
    assert_eq!(now(&own).params.len(), names);

    // Coordinates that one pattern has for itself.
    set(&own, "n/g/O1/x", 0.4);
    refused(&own, back(TO_C), "share all or none");
    for (name, at) in [("n/g/O1/y", 0.85), ("n/g/O1/z", 0.2)] {
        set(&own, name, at);
    }
    change(&own, back(TO_C), [0.0; 3]);
    let [x, y] = ["g/O1/y", "n/g/O1/y"].map(|name| value(&own, name));
    assert!((x - y).abs() > 1.0e-3, "{x} {y}");
}

#[test]
fn states_go_to_the_numbers_that_follow() {
    let project = xray(MONOCLINIC);
    let third = State::Free {
        min: Some(0.1),
        max: Some(0.3),
    };
    state(&project, "g/Fe1/y", third);
    state(&project, "g/Fe1/x", FREE);
    state(&project, "g/O1/x", FREE);
    state(&project, "g/O1/z", FREE);
    state(&project, "g/O1/y", tied("0.5 * {g/O1/x} + {g/Fe1/x}"));
    let count = |project: &Project| {
        let params = now(project).params.clone();
        let free = |own: &&braggfit_engine::Param| matches!(own.state, State::Free { .. });
        params.values().filter(free).count()
    };
    let free = count(&project);
    change(&project, TO_C, [0.0; 3]);
    let after = now(&project);
    assert_eq!(count(&project), free);
    // y turned over, and by a whole cell.
    let State::Free {
        min: Some(min),
        max: Some(max),
    } = after.params["g/Fe1/y"].state
    else {
        panic!("{:?}", after.params["g/Fe1/y"]);
    };
    assert!((min - 0.7).abs() < 1.0e-9 && (max - 0.9).abs() < 1.0e-9);

    // The tie holds wherever the free ones go: O1 y (old) = O1 x (old) / 2 + Fe1 x (old).
    for (name, by) in [("g/O1/x", 0.03), ("g/Fe1/x", -0.02)] {
        let at = value(&project, name);
        set(&project, name, at + by);
    }
    change(&project, back(TO_C), [0.0; 3]);
    let snapshot = now(&project);
    let all = braggfit_engine::resolve(&*snapshot.experiment, &snapshot.params).unwrap();
    let at = |name: &str| all[name].value;
    let rest = 2.0 * (at("g/O1/y") - 0.5 * at("g/O1/x") - at("g/Fe1/x"));
    // Whole cells were taken off the coordinates.
    assert!((rest - rest.round()).abs() < 1.0e-9, "{rest}");
}

fn distance(snapshot: &Snapshot, own: &braggfit_engine::Quantity) -> f64 {
    let braggfit_engine::Quantity::Distance { atoms, .. } = own else {
        panic!("{own:?}");
    };
    let phase = &braggfit_project::structures(snapshot).unwrap()[0].1[0];
    let [a, b, c, alpha, beta, gamma] = phase.cell();
    let sites = phase.sites();
    let place = |image: &braggfit_engine::Image| -> [f64; 3] {
        let site = sites.iter().find(|own| own.label == image.label).unwrap();
        std::array::from_fn(|i| {
            let turned: f64 = (0..3)
                .map(|j| f64::from(image.rotation[i][j]) * site.xyz[j])
                .sum();
            turned + image.translation[i]
        })
    };
    let [from, to] = [place(&atoms[0]), place(&atoms[1])];
    let [x, y, z] = [(0, a), (1, b), (2, c)].map(|(i, edge)| (to[i] - from[i]) * edge);
    let cos = |angle: f64| angle.to_radians().cos();
    let mixed = y * z * cos(alpha) + x * z * cos(beta) + x * y * cos(gamma);
    (x * x + y * y + z * z + 2.0 * mixed).sqrt()
}

#[test]
fn restraints_and_a_texture_go_along() {
    let project = xray(MONOCLINIC);
    let march = braggfit_engine::TermSpec::March {
        phase: 0,
        direction: [1, 0, 2],
        axis: braggfit_engine::TextureAxis::Beam,
        r: 0.7,
    };
    project
        .execute(Command::SetTerms {
            pattern: "pattern".into(),
            terms: vec![march],
        })
        .unwrap();
    let image = |label: &str, rotation, translation| braggfit_engine::Image {
        label: label.into(),
        rotation,
        translation,
    };
    let one = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let screw = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]];
    let restraint = |quantity, target| braggfit_engine::Restraint {
        quantity,
        target,
        sigma: 0.01,
    };
    let distance_of = |atoms| braggfit_engine::Quantity::Distance {
        phase: "g".into(),
        atoms,
    };
    let sum = vec![(1.0, "g/O1/z".to_owned()), (2.0, "g/Fe1/x".to_owned())];
    let total = |snapshot: &Snapshot| -> f64 {
        let own = &snapshot.experiment.restraints[2];
        let braggfit_engine::Quantity::Sum(terms) = &own.quantity else {
            panic!("{own:?}");
        };
        let terms = terms
            .iter()
            .map(|(f, name)| f * snapshot.params[name].value);
        terms.sum::<f64>() - own.target
    };
    let all = vec![
        restraint(
            distance_of([
                image("Fe1", one, [0.0; 3]),
                image("O1", screw, [0.5, 0.5, 1.5]),
            ]),
            2.0,
        ),
        restraint(
            distance_of([
                image("O2", one, [0.0, 0.0, 1.0]),
                image("Fe1", one, [0.0; 3]),
            ]),
            3.0,
        ),
        restraint(braggfit_engine::Quantity::Sum(sum), 0.4),
    ];
    project.execute(Command::SetRestraints(all)).unwrap();
    let before = now(&project);
    change(&project, TO_C, [0.0, 0.0, 0.5]);
    let after = now(&project);
    for i in 0..2 {
        let [a, b] =
            [&before, &after].map(|own| distance(own, &own.experiment.restraints[i].quantity));
        assert!((a - b).abs() < 1.0e-9, "{a} {b}");
    }
    assert!((total(&before) - total(&after)).abs() < 1.0e-9);
}

#[test]
fn a_file_brings_the_new_axes_back() {
    let project = xray(MONOCLINIC);
    state(&project, "g/O1/x", FREE);
    change(&project, TO_C, [0.0; 3]);
    let path = scratch::folder().join("axes.h5");
    project
        .execute(Command::Save { path: path.clone() })
        .unwrap();
    let again = Project::open(&path).unwrap();
    assert_eq!(now(&again).params, now(&project).params);
    assert!(off(&patterns(&project), &patterns(&again)) < 1.0e-12);
}

#[test]
fn a_fixed_number_among_free_ones_becomes_a_tie() {
    let project = xray(MONOCLINIC);
    state(&project, "g/O1/z", FREE);
    change(&project, TO_C, [0.0; 3]);
    let after = now(&project);
    // z' = z - x; x' = -x stays where it is.
    assert_eq!(after.params["g/O1/x"].state, State::Fixed);
    assert!(matches!(after.params["g/O1/z"].state, State::Free { .. }));

    let project = xray(MONOCLINIC);
    state(&project, "g/O1/x", FREE);
    change(&project, TO_C, [0.0; 3]);
    let after = now(&project);
    let states = ["g/O1/x", "g/O1/z"].map(|name| after.params[name].state.clone());
    let free = states
        .iter()
        .filter(|own| matches!(own, State::Free { .. }));
    assert_eq!(free.count(), 1, "{states:?}");
    assert!(states.iter().any(|own| matches!(own, State::Tied(_))));
}

#[test]
fn what_cannot_go_along_is_refused() {
    let own = xray(MONOCLINIC);
    let one = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let with = |i: usize, row: [f64; 3]| {
        let mut axes = one;
        axes[i] = row;
        axes
    };
    refused(&own, with(0, [0.5, 0.0, 0.0]), "no vector of the lattice");
    refused(&own, with(0, [-1.0, 0.0, 0.0]), "left-handed");
    refused(&own, with(0, [0.0, 1.0, 0.0]), "in one plane");
    state(&own, "g/a", FREE);
    refused(&own, TO_C, "fix them all or free them all");
    for name in ["g/b", "g/c", "g/beta"] {
        state(&own, name, FREE);
    }
    change(&own, TO_C, [0.0; 3]);
}

fn with_terms(cif: &str, terms: Vec<TermSpec>) -> Project {
    let project = xray(cif);
    let pattern = now(&project).experiment.patterns[0].name.clone();
    project
        .execute(Command::SetTerms { pattern, terms })
        .unwrap();
    project
}

fn components(project: &Project, start: &str) -> Vec<String> {
    let own = now(project);
    let names = own.params.keys().filter(|name| name.starts_with(start));
    names.cloned().collect()
}

/// There and back, by which every parameter has its value again.
#[track_caller]
fn returned(project: &Project, axes: [[f64; 3]; 3]) {
    let before = now(project);
    change(project, axes, [0.0; 3]);
    change(project, back(axes), [0.0; 3]);
    let after = now(project);
    assert_eq!(before.params.len(), after.params.len());
    for (name, own) in &before.params {
        let again = after.params[name].value;
        let near = 1.0e-8 * own.value.abs().max(1.0);
        assert!((again - own.value).abs() < near, "{name}: {again}");
    }
}

#[test]
fn strain_by_direction_goes_along() {
    let strain = TermSpec::Strain {
        phase: 0,
        strain: 0.002,
        mixing: 0.3,
    };
    let project = with_terms(MONOCLINIC, vec![strain]);
    for (name, by) in [("g/s400", 1.7), ("g/s301", 0.4), ("g/s022", 1.3)] {
        let own = value(&project, name);
        set(&project, name, own * by + 0.01);
    }
    let alike = patterns(&project);
    for name in components(&project, "g/s4") {
        state(&project, &name, FREE);
    }
    returned(&project, TO_C);
    set(&project, "g/s400", 9.0 * value(&project, "g/s400"));
    assert!(off(&alike, &patterns(&project)) > 1.0e-3);
}

#[test]
fn a_tie_among_strains_goes_along() {
    let strain = TermSpec::Strain {
        phase: 0,
        strain: 0.002,
        mixing: 0.0,
    };
    let project = with_terms(MONOCLINIC, vec![strain]);
    let all = components(&project, "g/s");
    let quartic = |name: &&String| name[3..].bytes().all(|own| own.is_ascii_digit());
    for name in all.iter().filter(quartic) {
        state(&project, name, FREE);
    }
    state(&project, "g/s004", tied("2 * {g/s400}"));
    set(&project, "g/s040", 3.0);
    change(&project, TO_C, [0.0; 3]);
    let count = |project: &Project| {
        let own = now(project);
        let ties = own.params.values();
        ties.filter(|own| matches!(own.state, State::Tied(_)))
            .count()
    };
    assert_eq!(count(&project), 1);
    change(&project, back(TO_C), [0.0; 3]);
    let [a, c] = ["g/s400", "g/s004"].map(|name| value(&project, name));
    assert!((c - 2.0 * a).abs() < 1.0e-9, "{a} {c}");
}

#[test]
fn a_size_and_a_texture_by_direction_go_along() {
    let rule = |n| HklRule::new(n, 2, 1).unwrap();
    for shape in [SizeShape::Quadratic, SizeShape::Harmonics(4)] {
        let size = TermSpec::Size {
            phase: 0,
            diameter: 400.0,
            mixing: 0.8,
            shape,
            extra: vec![
                ExtraSize::Needle([1, 0, 1]),
                ExtraSize::Rule(rule([1, 0, 1])),
            ],
        };
        let texture = TermSpec::Harmonics {
            phase: 0,
            order: 4,
            axis: TextureAxis::Spindle,
        };
        let shifts = TermSpec::HklShifts {
            phase: 0,
            shifts: vec![HklShift::Form(2), HklShift::Rule(rule([0, 1, 1]))],
        };
        let project = with_terms(MONOCLINIC, vec![size, texture, shifts]);
        let sizes = match shape {
            SizeShape::Quadratic => ["g/size_200", "g/size_101"],
            SizeShape::Harmonics(_) => ["g/size_0_0", "g/size_2_2+"],
        };
        for (name, by) in sizes.into_iter().zip([1.3, 0.2]) {
            set(&project, name, value(&project, name) + by);
        }
        for (name, own) in [
            ("g/size_needle", 0.7),
            ("g/size_rule1", 0.9),
            ("g/texture_2_2-", 0.2),
            ("g/texture_4_4+", -0.1),
            ("g/shift_101", 0.03),
            ("g/shift_rule1", 0.05),
        ] {
            set(&project, name, own);
        }
        returned(&project, TO_C);
        change(&project, TO_C, [0.0; 3]);
        assert_ne!(value(&project, "g/size_rule1"), 0.0);
    }
}

#[test]
fn a_listed_shift_or_size_stays_on_its_axes() {
    let listed = |shift| TermSpec::HklShifts {
        phase: 0,
        shifts: vec![shift],
    };
    let rule = HklRule::new([1, 0, 0], 2, 1).unwrap();
    for shift in [
        HklShift::Listed(rule),
        HklShift::ListedForm([1, 0, 0, 0, 0, 0]),
    ] {
        let project = with_terms(MONOCLINIC, vec![listed(shift)]);
        refused(&project, TO_C, "a listed shift");
    }
    let size = TermSpec::Size {
        phase: 0,
        diameter: 400.0,
        mixing: 0.8,
        shape: SizeShape::Harmonics(0),
        extra: vec![ExtraSize::Listed(ListedSize::new(rule, None).unwrap())],
    };
    refused(&with_terms(MONOCLINIC, vec![size]), TO_C, "a listed size");
}

#[test]
fn a_strain_in_harmonics_goes_along() {
    let strain = TermSpec::HarmonicStrain {
        phase: 0,
        strain: 0.004,
        order: 4,
        mixing: 0.4,
    };
    let project = with_terms(MONOCLINIC, vec![strain]);
    set(&project, "g/strain_2_2+", 5.0);
    set(&project, "g/strain_4_2-", -3.0);
    returned(&project, TO_C);
    change(&project, TO_C, [0.0; 3]);
}

#[test]
fn a_strain_by_a_law_goes_where_the_law_is_the_same() {
    let by = |law| TermSpec::DirectedStrain {
        phase: 0,
        parts: vec![DirectedPart { law, start: 0.004 }],
        mixing: 0.5,
    };
    let component = StrainComponent {
        form: [1.0, 0.0, 0.3, 0.0, 0.2, 0.0],
        start: 0.002,
    };
    let correlated = TermSpec::CorrelatedStrain {
        phase: 0,
        components: vec![component],
        mixing: 0.5,
    };
    for spec in [
        by(StrainLaw::Uniform),
        by(StrainLaw::Stretch([1, 0, 2])),
        correlated,
    ] {
        change(&with_terms(MONOCLINIC, vec![spec]), TO_C, [0.0; 3]);
    }
    let turned = [[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]];
    let opposite = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]];
    let along_c = with_terms(MONOCLINIC, vec![by(StrainLaw::L4)]);
    change(&along_c, opposite, [0.0; 3]);
    refused(&along_c, turned, "a law of h, k, l");
    let along_b = with_terms(MONOCLINIC, vec![by(StrainLaw::H2k2K2l2)]);
    change(&along_b, turned, [0.0; 3]);
}

const LAYER: &str = "data_l
_cell_length_a 3.1
_cell_length_b 5.2
_cell_length_c 6.4
_cell_angle_alpha 90
_cell_angle_beta 97
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1 2/m 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
Fe1 Fe3+ 0 0 0 1 0.01
O1 O2- 0.62 0.5 0.21 1 0.015
";
/// c stays, the layers have other axes.
const IN_LAYER: [[f64; 3]; 3] = [[1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
const LONG: [[f64; 3]; 3] = [[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

#[test]
fn faults_go_along_while_the_stacking_axis_stays() {
    let next = |probability, shift| StackTransition {
        from: "L".into(),
        to: "L".into(),
        probability,
        shift,
        spread: StackSpread::Plane([0.01, 0.002]),
    };
    let faults = Stacked {
        layers: vec![StackLayer {
            name: "L".into(),
            atoms: vec!["Fe1".into(), "O1".into()],
        }],
        transitions: vec![next(Some(0.8), [0.0; 3]), next(None, [0.31, 0.12, 0.02])],
        count: StackCount::Infinite,
        average: Some(Average::Cycle {
            cycle: vec![2],
            group: "P 1".into(),
        }),
        width: None,
        texture: None,
    };
    let with = |faults: Stacked| {
        let project = xray(LAYER);
        let phase = "g".into();
        let faults = Some(faults);
        project
            .execute(Command::SetFaults { phase, faults })
            .unwrap();
        project
    };
    let wide = with(Stacked {
        width: Some([80.0, 120.0]),
        texture: None,
        ..faults.clone()
    });
    let project = with(faults);
    state(&project, "g/stacking_2_x", FREE);
    let sheared = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 1.0]];
    refused(&project, sheared, "faults along its c axis");
    refused(&project, back(TO_C), "faults along its c axis");
    refused(&wide, IN_LAYER, "its direction has to stay");
    // The command compares the patterns itself, and these are slow to calculate.
    let turn = |axes| project.execute(asked(axes, [0.0; 3])).unwrap();
    let before = now(&project);
    let average = || {
        let phase = now(&project).experiment.patterns[0].setup.phases[0].clone();
        let faults = phase.faults.as_ref().unwrap();
        faults.average_crystal(phase.cell()).unwrap().unwrap().0
    };
    let crystal = average();
    turn(IN_LAYER);
    let turned = average();
    assert!((crystal.iter().zip(turned)).all(|(one, two)| (one - two).abs() < 1.0e-9));
    turn(back(IN_LAYER));
    let probability = "g/stacking_1_probability";
    assert_eq!(
        before.params[probability],
        now(&project).params[probability]
    );
    let moved = value(&project, "g/stacking_2_x");
    assert!((moved - 0.31).abs() < 1.0e-12);
    turn(LONG);
    assert!((value(&project, "g/stacking_2_x") - 0.5 * moved).abs() < 1.0e-12);
    assert_eq!(now(&project).params["g/stacking_2_x"].state, FREE);
}

/// Σ U_ij h_i h_j a*_i a*_j.
fn along(cell: [f64; 6], u: [f64; 6], hkl: [f64; 3]) -> f64 {
    let [a, b, c] = [cell[0], cell[1], cell[2]];
    let angles = [cell[3], cell[4], cell[5]].map(f64::to_radians);
    let cos = angles.map(f64::cos);
    let square = cos.iter().map(|own| own * own).sum::<f64>();
    let volume = a * b * c * (1.0 - square + 2.0 * cos[0] * cos[1] * cos[2]).sqrt();
    let sides = [b * c, c * a, a * b];
    let [h, k, l] = [0, 1, 2].map(|i| hkl[i] * sides[i] * angles[i].sin() / volume);
    u[0] * h * h + u[1] * k * k + u[2] * l * l + 2.0 * (u[3] * k * l + u[4] * h * l + u[5] * h * k)
}

#[test]
fn the_tensor_of_a_fault_turns_with_the_axes() {
    let own = [0.02, 0.012, 0.008, 0.002, -0.003, 0.004];
    let names = ["11", "22", "33", "23", "13", "12"].map(|ij| format!("g/stacking_1_spread_{ij}"));
    let project = xray(LAYER);
    let faults = Some(Stacked {
        layers: vec![StackLayer {
            name: "L".into(),
            atoms: vec!["Fe1".into(), "O1".into()],
        }],
        transitions: vec![StackTransition {
            from: "L".into(),
            to: "L".into(),
            probability: None,
            shift: [0.31, 0.12, 0.02],
            spread: StackSpread::Tensor(own),
        }],
        count: StackCount::Infinite,
        average: None,
        width: None,
        texture: None,
    });
    let phase = "g".into();
    project
        .execute(Command::SetFaults { phase, faults })
        .unwrap();
    // The value of the parameter counts and not that of the phase.
    let set = Command::Set {
        name: names[5].clone(),
        value: 0.005,
    };
    project.execute(set).unwrap();
    names.iter().for_each(|name| state(&project, name, FREE));
    let cell = || now(&project).experiment.patterns[0].setup.phases[0].cell();
    let tensor = || names.each_ref().map(|name| value(&project, name));
    let (old_cell, old) = (cell(), tensor());
    assert_eq!(old[5], 0.005);
    project.execute(asked(IN_LAYER, [0.0; 3])).unwrap();
    for hkl in [[1.0, 0.0, 0.0], [0.0, 2.0, 1.0], [1.0, -1.0, 3.0]] {
        let [h, k, l] = hkl;
        let same = along(cell(), tensor(), [h + k, k - h, l]);
        let before = along(old_cell, old, hkl);
        assert!((same / before - 1.0).abs() < 1.0e-9, "{same} {before}");
    }
    assert_eq!(now(&project).params[&names[0]].state, FREE);
    project.execute(asked(back(IN_LAYER), [0.0; 3])).unwrap();
    let kept = old.iter().zip(tensor());
    assert!(
        kept.clone().all(|(a, b)| (a - b).abs() < 1.0e-12),
        "{kept:?}"
    );
}

#[test]
fn layers_without_order_go_along_while_their_axis_stays() {
    let long = LAYER
        .replace("c 6.4", "c 64")
        .replace("beta 97", "beta 90.7");
    let layers = TermSpec::Turbostratic {
        phase: 0,
        stacking: CellAxis::C,
        layers: 10,
        broadening: 2.0,
    };
    let project = with_terms(&long, vec![layers]);
    refused(&project, TO_C, "axis of their stacking");
    change(&project, IN_LAYER, [0.0; 3]);
    change(
        &project,
        [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        [0.0; 3],
    );
    let setup = &now(&project).experiment.patterns[0].setup;
    let Some(TermSpec::Turbostratic { stacking, .. }) = setup.terms[0].spec() else {
        panic!("the term is still there");
    };
    assert_eq!(stacking, CellAxis::A);
}

const TRIO: &str = "data_t
_cell_length_a 7.3
_cell_length_b 8.9
_cell_length_c 6.1
_cell_angle_alpha 90
_cell_angle_beta 104
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1 2/m 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
S1 S 0.2 0.2 0.3 1 0.01
O1 O 0.4 0.3 0.3 1 0.01
O2 O 0.2 0.3 0.5 1 0.01
";
/// c* goes to another line, so that the angles of a body turn into each other.
const TILTED: [[f64; 3]; 3] = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
/// c* goes to -c*.
const OVER: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];

fn body(atoms: &[&str], centre: [f64; 3], angles: [f64; 3], tls: Option<Tls>) -> Body {
    let third = Link::Third {
        distance: 1.47,
        to: 0,
        angle: 116.0,
    };
    let links = [Link::First, Link::Second { distance: 1.44 }, third];
    Body {
        name: "m".into(),
        phase: "g".into(),
        atoms: atoms.iter().map(|own| Some((*own).to_owned())).collect(),
        internal: Internal::ZMatrix(links[..atoms.len()].to_vec()),
        centre,
        angles,
        tls,
    }
}

fn with_body(cif: &str, body: Body) -> Project {
    let project = xray(cif);
    project.execute(Command::SetBodies(vec![body])).unwrap();
    project
}

fn general() -> Body {
    let tls = Tls {
        t: [0.011, 0.014, 0.017, 0.002, -0.001, 0.003],
        l: [9.0, 14.0, 5.0, 1.0, 2.0, -1.5],
        s: [0.02, 0.01, -0.03, 0.04, 0.01, 0.02, -0.01, 0.03, -0.03],
        uiso: [("O1".into(), 0.004)].into(),
    };
    body(
        &["S1", "O1", "O2"],
        [0.23, 0.21, 0.34],
        [48.0, 24.0, 71.0],
        Some(tls),
    )
}

#[test]
fn a_rigid_body_goes_along() {
    let project = with_body(TRIO, general());
    set(&project, "g/m/theta", 51.0);
    set(&project, "g/m/O1/distance", 1.46);
    state(&project, "g/m/x", FREE);
    returned(&project, TILTED);
    change(&project, TILTED, [0.0; 3]);
    let after = now(&project);
    // x, y and z are the old z, x and y.
    assert_eq!(after.params["g/m/y"].state, FREE);
    assert_eq!(after.params["g/m/x"].state, State::Fixed);
    assert!((after.params["g/m/x"].value - 0.34).abs() < 1.0e-12);
    assert!((after.params["g/m/theta"].value - 51.0).abs() > 1.0);
    assert_eq!(after.params["g/m/O1/distance"].value, 1.46);
    assert_eq!(
        after.experiment.bodies[0].angles[0],
        after.params["g/m/theta"].value
    );
    set(&project, "g/m/theta", after.params["g/m/theta"].value + 9.0);
    assert!(off(&patterns(&project), &patterns(&with_body(TRIO, general()))) > 1.0e-3);
}

#[test]
fn angles_that_go_by_themselves_keep_their_states() {
    let project = with_body(TRIO, general());
    state(&project, "g/m/phi", FREE);
    state(&project, "g/m/chi", tied("2 * {g/m/phi} + 23"));
    returned(&project, OVER);
    change(&project, OVER, [0.0; 3]);
    let after = now(&project);
    assert!((after.params["g/m/theta"].value - 132.0).abs() < 1.0e-9);
    assert_eq!(after.params["g/m/theta"].state, State::Fixed);
    let free = |name: &str| !matches!(after.params[name].state, State::Fixed);
    assert!(free("g/m/phi") && free("g/m/chi"));
    refused(&project, TILTED, "fix them all or free them all");
}

#[test]
fn a_body_on_a_mirror_and_one_in_a_line_go_along() {
    let line = body(&["S1", "O1"], [0.2, 0.5, 0.3], [40.0, 0.0, 12.0], None);
    let flat = TRIO
        .replace("0.2 0.2 0.3", "0.2 0.5 0.3")
        .replace("0.4 0.3 0.3", "0.4 0.5 0.5");
    let project = with_body(&flat, line);
    for name in ["g/m/x", "g/m/theta"] {
        state(&project, name, FREE);
    }
    assert!(!now(&project).params.contains_key("g/m/y"));
    change(&project, TILTED, [0.0; 3]);
    let after = now(&project);
    assert_eq!(after.params["g/m/chi"].state, State::Fixed);
    // The mirror holds the angle from the axis at right angles to it.
    assert_eq!(after.params["g/m/theta"].state, State::Fixed);
    assert_eq!(after.params["g/m/phi"].state, FREE);
    assert!(!after.params.contains_key("g/m/z"));
    // Along c*, where phi turns nothing either.
    let upright = body(&["S1", "O1"], [0.2, 0.2, 0.3], [90.0, 90.0, 0.0], None);
    let project = with_body(TRIO, upright);
    for name in ["g/m/theta", "g/m/phi", "g/m/chi"] {
        state(&project, name, FREE);
    }
    change(&project, TILTED, [0.0; 3]);
    let notes = now(&project).notes().join("\n");
    assert!(notes.contains("same axis"), "{notes}");
}
