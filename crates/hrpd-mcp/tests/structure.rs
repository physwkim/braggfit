//! What is drawn of structures whose atoms and distances are worked out by hand.

use std::sync::Arc;

use hrpd_engine::Phase;
use hrpd_mcp::structure::{Along, Structure, structure};

fn phase(group: &str, [a, b, c, alpha, beta, gamma]: [f64; 6], sites: &str) -> Phase {
    let text = format!(
        "data_t\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n{sites}"
    );
    Phase::from_cif_text("t", Arc::from(text)).unwrap()
}

fn perovskite() -> Phase {
    let sites = "Ba1 Ba 0 0 0 1 0.01\nTi1 Ti 0.5 0.5 0.5 1 0.01\nO1 O 0.5 0.5 0 1 0.01\n";
    phase("P m -3 m", [4.0, 4.0, 4.0, 90.0, 90.0, 90.0], sites)
}

fn between(found: &Structure, one: &str, two: &str) -> Vec<f64> {
    let labels = |ends: [usize; 2]| ends.map(|end| found.balls[end].label.as_str());
    let bonds = found.bonds.iter();
    let bonds = bonds.filter(|b| [[one, two], [two, one]].contains(&labels(b.ends)));
    bonds.map(|bond| bond.length).collect()
}

fn near(a: [f64; 3], b: [f64; 3]) -> bool {
    a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1.0e-6)
}

#[test]
fn atoms_on_corners_and_faces_are_repeated_and_metals_are_not_bound_to_each_other() {
    let found = structure(&perovskite(), None).unwrap();
    let count = |label: &str| found.balls.iter().filter(|b| b.label == label).count();
    assert_eq!((count("Ba1"), count("Ti1"), count("O1")), (8, 1, 6));

    let short = between(&found, "Ti1", "O1");
    assert_eq!(short.len(), 6);
    assert!(short.iter().all(|length| (length - 2.0).abs() < 1.0e-9));
    // An O in the middle of a face has the four corners of the face.
    let long = between(&found, "Ba1", "O1");
    assert_eq!(long.len(), 24);
    assert!(
        long.iter()
            .all(|length| (length - 8.0_f64.sqrt()).abs() < 1.0e-9)
    );
    assert_eq!(found.bonds.len(), 30);

    assert_eq!(structure(&perovskite(), Some(2.1)).unwrap().bonds.len(), 6);
    assert_eq!(structure(&perovskite(), Some(0.0)).unwrap().bonds.len(), 0);
    let refused = structure(&perovskite(), Some(11.0)).unwrap_err();
    assert!(refused.contains("not between 0 and 10"), "{refused}");
}

#[test]
fn neighbours_are_those_of_the_crystal_and_not_only_of_the_cell() {
    let found = structure(&perovskite(), None).unwrap();
    let around = found.around(found.labelled("Ba1").unwrap());
    let count = |label: &str| around.iter().filter(|n| n.label == label).count();
    // Twelve O at a/√2 and eight Ti at a√3/2; the next Ba is 4 Å away.
    assert_eq!((count("O1"), count("Ti1"), count("Ba1")), (12, 8, 0));
    assert!((around[0].distance - 8.0_f64.sqrt()).abs() < 1.0e-9);
    assert!((around[12].distance - 12.0_f64.sqrt()).abs() < 1.0e-9);
}

#[test]
fn metals_alone_are_bound() {
    let iron = phase(
        "I m -3 m",
        [2.866, 2.866, 2.866, 90.0, 90.0, 90.0],
        "Fe1 Fe 0 0 0 1 0.01\n",
    );
    let found = structure(&iron, None).unwrap();
    assert_eq!(found.balls.len(), 9);
    // Eight to the middle at a√3/2 and the twelve edges at a, both below 1.15 × 2 × 1.32 Å.
    assert_eq!(found.bonds.len(), 20);
}

#[test]
fn of_atoms_that_share_a_place_the_one_with_more_of_it_is_drawn() {
    let sites = "Na1 Na 0 0 0 0.3 0.01\nK1 K 0 0 0 0.7 0.01\nCl1 Cl 0.5 0.5 0.5 1 0.01\n";
    let mixed = phase("P m -3 m", [3.8, 3.8, 3.8, 90.0, 90.0, 90.0], sites);
    let found = structure(&mixed, None).unwrap();
    for ball in &found.balls {
        assert_eq!(ball.covered, ball.label == "Na1", "{}", ball.label);
    }
    assert_eq!(found.bonds.len(), 8);
    assert!(between(&found, "Na1", "Cl1").is_empty());
    let around = found.around(found.labelled("K1").unwrap());
    assert_eq!((around[0].label.as_str(), around[0].distance), ("Na1", 0.0));
}

#[test]
fn an_oblique_cell_has_its_lengths_angles_and_views() {
    let cell = [5.0, 6.0, 7.0, 80.0, 95.0, 110.0];
    let made = phase("P 1", cell, "Si1 Si 0.1 0.2 0.3 1 0.01\n");
    let found = structure(&made, None).unwrap();
    let dot = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let [a, b, c] = found.axes;
    for (axis, length) in [a, b, c].into_iter().zip(cell) {
        assert!((dot(axis, axis).sqrt() - length).abs() < 1.0e-9);
    }
    let angle = |a, b| {
        (dot(a, b) / (dot(a, a) * dot(b, b)).sqrt())
            .acos()
            .to_degrees()
    };
    assert!((angle(b, c) - 80.0).abs() < 1.0e-9);
    assert!((angle(a, c) - 95.0).abs() < 1.0e-9);
    assert!((angle(a, b) - 110.0).abs() < 1.0e-9);
    assert!(near(found.eye(Along::B).0, b));
    let (star, up) = found.eye(Along::CStar);
    assert!(dot(star, a).abs() < 1.0e-9 && dot(star, b).abs() < 1.0e-9);
    assert!(dot(star, c) > 0.0 && near(up, b));
}
