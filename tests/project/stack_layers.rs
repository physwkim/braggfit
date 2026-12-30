//! A crystal as layers that follow each other without a fault is the same crystal.

use std::sync::Arc;

use braggfit::engine::{
    Average, Formula, Line, Phase, Quantity, Radiation, Restraint, Sampling, Setup, Stacked, State,
};
use braggfit::io::Pattern;
use braggfit::project::{Command, Project, Reply, Snapshot, StackLayers, structures};

const THIRD: f64 = 1.0 / 3.0;

fn cif(cell: [f64; 6], group: &str, atoms: &str) -> String {
    let [a, b, c, alpha, beta, gamma] = cell;
    format!(
        "data_s\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _space_group_name_H-M_alt '{group}'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n\
         _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
         _atom_site_U_iso_or_equiv\n{atoms}\n"
    )
}

fn project(cell: [f64; 6], group: &str, atoms: &str) -> Project {
    let two_theta: Vec<f64> = (0..2000).map(|i| 15.0 + 0.02 * f64::from(i)).collect();
    let setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.0)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif_text("s", cif(cell, group, atoms).into()).unwrap()],
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 20,
        terms: Vec::new(),
    };
    let project = Project::new(setup).unwrap();
    set(&project, "s/scale", 0.01);
    project
}

fn set(project: &Project, name: &str, value: f64) {
    let name = name.into();
    project.execute(Command::Set { name, value }).unwrap();
}

fn stack(project: &Project, origin: &str) -> Result<Arc<Snapshot>, String> {
    let asked = StackLayers {
        phase: "s".into(),
        origin: origin.into(),
    };
    match project.execute(Command::StackLayers(Box::new(asked))) {
        Ok(Reply::Snapshot(now)) => Ok(now),
        Ok(_) => panic!("a change was asked for"),
        Err(error) => Err(error.to_string()),
    }
}

fn curve(snapshot: &Snapshot) -> Vec<f64> {
    let own = braggfit::engine::calculate_extracted(&*snapshot.experiment, &snapshot.params, &[]);
    own.unwrap().swap_remove(0).calculated
}

/// The largest difference over the highest point.
fn apart(one: &[f64], other: &[f64]) -> f64 {
    let top = one.iter().copied().fold(0.0, f64::max);
    let off = one.iter().zip(other).map(|(a, b)| (a - b).abs());
    off.fold(0.0, f64::max) / top
}

fn stays(cell: [f64; 6], group: &str, atoms: &str, origin: &str) -> Stacked {
    let project = project(cell, group, atoms);
    let before = curve(&project.snapshot());
    let now = stack(&project, origin).unwrap();
    let off = apart(&before, &curve(&now));
    assert!(off < 3.0e-3, "{group}: {off}");
    let phases = structures(&now).unwrap().swap_remove(0).1;
    phases[0].faults.clone().unwrap()
}

fn shifts(own: &Stacked) -> Vec<[f64; 3]> {
    own.transitions.iter().map(|next| next.shift).collect()
}

#[test]
fn close_packings_are_one_layer() {
    let at = "Co1 Co 0 0 0 1 0.006";
    let cubic = [2.5, 2.5, 6.12, 90.0, 90.0, 120.0];
    let own = stays(cubic, "R -3 m :H", at, "Co");
    assert_eq!(own.layers.len(), 1);
    let [x, y, z] = shifts(&own)[0];
    assert!((x - 2.0 * THIRD).abs() < 1.0e-6 && (y - THIRD).abs() < 1.0e-6 && z == 1.0);
    let Some(Average::Cycle { cycle, .. }) = &own.average else {
        panic!("{:?}", own.average);
    };
    assert_eq!(cycle, &[1, 1, 1]);

    let at = "Co1 Co 0.3333333 0.6666667 0.25 1 0.006";
    let hexagonal = [2.5, 2.5, 4.1, 90.0, 90.0, 120.0];
    let own = stays(hexagonal, "P 63/m m c", at, "Co1");
    // The same layer, but the shift to the next one is another each time.
    let names: Vec<_> = own.layers.iter().map(|own| own.name.as_str()).collect();
    assert_eq!(names, ["A1", "A2"]);
    assert_eq!(own.layers[0].atoms, own.layers[1].atoms);
}

#[test]
fn the_longer_period_of_4h_is_kept() {
    let at = "Co1 Co 0 0 0 1 0.006\nCo2 Co 0.3333333 0.6666667 0.25 1 0.006";
    let own = stays([2.5, 2.5, 8.2, 90.0, 90.0, 120.0], "P 63/m m c", at, "Co");
    assert_eq!(own.layers.len(), 4);
    assert!(own.average.is_some());
}

/// Two atoms of each layer can be its origin, and the choice must not make two layers of one.
#[test]
fn a_centred_layer_is_one() {
    let own = stays(
        [3.6, 3.6, 3.6, 90.0, 90.0, 90.0],
        "F m -3 m",
        "Cu1 Cu 0 0 0 1 0.006",
        "Cu",
    );
    assert_eq!((own.layers.len(), own.layers[0].atoms.len()), (1, 2));
}

#[test]
fn layers_with_other_atoms_are_of_two_kinds() {
    let atoms = "Mn1 Mn 0.1 0.2 0 1 0.006\nMn2 Mn 0.4 0.3 0.45 1 0.006\n\
                 O1 O 0.3 0.6 0.12 1 0.01\nO2 O 0.7 0.1 0.52 1 0.01\nS1 S 0.6 0.8 0.86 0.7 0.01";
    let own = stays([4.1, 4.7, 9.3, 83.0, 97.0, 104.0], "P 1", atoms, "Mn");
    let names: Vec<_> = own.layers.iter().map(|own| own.name.as_str()).collect();
    assert_eq!(names, ["A", "B"]);
    assert_eq!(own.layers[0].atoms, ["Mn1", "O1", "S1"]);
    let [first, second] = <[_; 2]>::try_from(shifts(&own)).unwrap();
    assert!((first[2] - 0.9).abs() < 1.0e-9 && (first[2] + second[2] - 2.0).abs() < 1.0e-9);
}

#[test]
fn the_cell_goes_along_with_its_state_and_ties() {
    let project = project(
        [2.5, 2.5, 6.12, 90.0, 90.0, 120.0],
        "R -3 m :H",
        "Co1 Co 0 0 0 1 0.006",
    );
    let state = |name: &str, state| {
        let name = name.into();
        project.execute(Command::SetState { name, state }).unwrap();
    };
    state(
        "s/c",
        State::Free {
            min: Some(6.0),
            max: Some(6.3),
        },
    );
    state(
        "pattern/background/0",
        State::Tied(Formula::parse("{s/c} * 2").unwrap()),
    );
    let now = stack(&project, "Co").unwrap();
    let c = &now.params["s/c"];
    assert!((c.value - 2.04).abs() < 1.0e-12);
    let State::Free { min, max } = c.state else {
        panic!("{:?}", c.state);
    };
    let near = |own: Option<f64>, to: f64| (own.unwrap() - to).abs() < 1.0e-12;
    assert!(near(min, 2.0) && near(max, 2.1));
    let all = braggfit::engine::resolve(&*now.experiment, &now.params).unwrap();
    assert!((all["pattern/background/0"].value - 12.24).abs() < 1.0e-9);
    project.execute(Command::Undo).unwrap();
    assert_eq!(project.snapshot().params["s/c"].value, 6.12);
}

#[test]
fn what_is_no_stack_is_refused() {
    let cell = [2.5, 2.5, 6.12, 90.0, 90.0, 120.0];
    let project = project(cell, "R -3 m :H", "Co1 Co 0 0 0 1 0.006");
    let reason = stack(&project, "Mn").unwrap_err();
    assert!(
        reason.contains("neither an atom nor an element Mn"),
        "{reason}"
    );
    let restraint = Restraint {
        quantity: Quantity::Sum(vec![(1.0, "s/c".into())]),
        target: 6.1,
        sigma: 0.1,
    };
    let restraints = vec![restraint];
    project.execute(Command::SetRestraints(restraints)).unwrap();
    let reason = stack(&project, "Co").unwrap_err();
    assert!(reason.contains("restraint"), "{reason}");
    project.execute(Command::SetRestraints(Vec::new())).unwrap();
    stack(&project, "Co").unwrap();
    let reason = stack(&project, "Co").unwrap_err();
    assert!(reason.contains("has layers already"), "{reason}");
}

#[test]
fn layers_come_from_rounded_coordinates_too() {
    let cell = [3.8227, 3.8227, 6.2607, 90.0, 90.0, 120.0];
    let atoms = "Zn Zn 0.3333 0.6667 0 1 0.006\nS S 0.3333 0.6667 0.3748 1 0.006";
    let own = project(cell, "P 63 m c", atoms);
    let now = stack(&own, "Zn").unwrap();
    let notes = now.notes().join("\n");
    let said = "Zn of s was put from 0.3333 0.6667 0 exactly on its special position, \
                0.333333333 0.666666667 0";
    assert_eq!(notes.matches(said).count(), 1, "{notes}");
}
