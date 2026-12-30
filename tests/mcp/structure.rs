//! What is drawn of structures whose atoms and distances are worked out by hand.

use std::f64::consts::TAU;
use std::sync::Arc;

use braggfit::engine::{
    FourierMoment, Harmonic, Magnetic, MagneticAtom, MagneticFormFactor, Modulated, ModulatedAtom,
    Moments, Period, Phase, RadialTerm,
};
use braggfit::mcp::drawing::Arrows;
use braggfit::mcp::site_waves::{AskModulatedSite, modulated_sites};
use braggfit::mcp::structure::{Along, Choice, Eye, Part, Structure, structure};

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

fn longest(longest: f64) -> Choice {
    Choice {
        longest: Some(longest),
        ..Choice::default()
    }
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
    let found = structure(&perovskite(), &Choice::default()).unwrap();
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

    assert_eq!(
        structure(&perovskite(), &longest(2.1)).unwrap().bonds.len(),
        6
    );
    assert_eq!(
        structure(&perovskite(), &longest(0.0)).unwrap().bonds.len(),
        0
    );
    let refused = structure(&perovskite(), &longest(11.0)).unwrap_err();
    assert!(refused.contains("not between 0 and 10"), "{refused}");
}

#[test]
fn neighbours_are_those_of_the_crystal_and_not_only_of_the_cell() {
    let found = structure(&perovskite(), &Choice::default()).unwrap();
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
    let found = structure(&iron, &Choice::default()).unwrap();
    assert_eq!(found.balls.len(), 9);
    // Eight to the middle at a√3/2 and the twelve edges at a, both below 1.15 × 2 × 1.32 Å.
    assert_eq!(found.bonds.len(), 20);
}

#[test]
fn of_atoms_that_share_a_place_the_one_with_more_of_it_is_drawn() {
    let sites = "Na1 Na 0 0 0 0.3 0.01\nK1 K 0 0 0 0.7 0.01\nCl1 Cl 0.5 0.5 0.5 1 0.01\n";
    let mixed = phase("P m -3 m", [3.8, 3.8, 3.8, 90.0, 90.0, 90.0], sites);
    let found = structure(&mixed, &Choice::default()).unwrap();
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
    let found = structure(&made, &Choice::default()).unwrap();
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
    assert!(near(found.eye(Eye::Axis(Along::B)).0, b));
    let (star, up) = found.eye(Eye::Axis(Along::CStar));
    assert!(dot(star, a).abs() < 1.0e-9 && dot(star, b).abs() < 1.0e-9);
    assert!(dot(star, c) > 0.0 && near(up, b));
}

fn close(one: f64, two: f64) -> bool {
    (one - two).abs() < 1.0e-6
}

#[test]
fn a_pair_of_elements_is_left_out_and_still_listed() {
    let choice = Choice {
        without: vec![["O".into(), "Ba".into()]],
        ..Choice::default()
    };
    let found = structure(&perovskite(), &choice).unwrap();
    assert_eq!(found.bonds.len(), 6);
    let pairs = found.pairs.iter().map(|own| {
        let [one, two] = &own.between;
        (format!("{one}-{two}"), own.drawn)
    });
    let known = [("Ba-O".to_owned(), false), ("Ti-O".to_owned(), true)];
    assert_eq!(pairs.collect::<Vec<_>>(), known);
    assert!(close(found.pairs[0].shortest, 8.0_f64.sqrt()));
    assert!(close(found.pairs[1].longest, 2.0));
    found.knows(&choice).unwrap();
    let other = Choice {
        without: vec![["Pb".into(), "O".into()]],
        ..Choice::default()
    };
    assert!(found.knows(&other).unwrap_err().contains("no element Pb"));
}

#[test]
fn cells_beside_each_other_share_the_atoms_between_them() {
    let choice = Choice {
        part: Some(Part::Cells([2, 1, 1])),
        ..Choice::default()
    };
    let found = structure(&perovskite(), &choice).unwrap();
    let count = |label: &str| found.balls.iter().filter(|b| b.label == label).count();
    // 3 × 2 × 2 corners; of the O three faces across a, and twice four faces.
    assert_eq!((count("Ba1"), count("Ti1"), count("O1")), (12, 2, 11));
    let far = found.balls.iter().rposition(|own| own.label == "Ti1");
    let around = found.around(far.unwrap());
    let to = |label: &str| around.iter().filter(|n| n.label == label).count();
    assert_eq!((to("O1"), to("Ba1")), (6, 8));

    for (cells, reason) in [([0, 1, 1], "at least one"), ([200, 200, 1], "can be drawn")] {
        let choice = Choice {
            part: Some(Part::Cells(cells)),
            ..Choice::default()
        };
        let refused = structure(&perovskite(), &choice).unwrap_err();
        assert!(refused.contains(reason), "{refused}");
    }
}

#[test]
fn an_octahedron_has_eight_faces_and_a_cuboctahedron_fourteen() {
    let of = |centre: &str| Choice {
        polyhedra: vec![centre.into()],
        without: vec![["Ba".into(), "O".into()]],
        ..Choice::default()
    };
    let found = structure(&perovskite(), &of("Ti")).unwrap();
    assert_eq!((found.polyhedra.len(), found.balls.len()), (1, 15));
    let own = &found.polyhedra[0];
    assert_eq!((own.corners.len(), own.faces.len()), (6, 8));
    assert!(own.faces.iter().all(|face| face.len() == 3));

    // Each Ba has twelve O, of which those outside of the cell are drawn too.
    let found = structure(&perovskite(), &of("Ba1")).unwrap();
    assert_eq!(found.polyhedra.len(), 8);
    for own in &found.polyhedra {
        let count = |corners| own.faces.iter().filter(|f| f.len() == corners).count();
        assert_eq!((own.corners.len(), count(3), count(4)), (12, 8, 6));
        for corner in &own.corners {
            let [one, two] = [own.centre, *corner].map(|ball| found.balls[ball].position);
            let square: f64 = (one.iter().zip(two)).map(|(a, b)| (a - b).powi(2)).sum();
            assert!(close(square, 0.5));
        }
    }
    found.knows(&of("Ba1")).unwrap();
    assert!(found.knows(&of("Zr")).unwrap_err().contains("Zr"));
}

#[test]
fn balls_change_their_size_and_ellipsoids_hold_half() {
    let choice = Choice {
        size: 0.5,
        ..Choice::default()
    };
    let [whole, small] = [Choice::default(), choice]
        .map(|choice| structure(&perovskite(), &choice).unwrap().balls[0].reach());
    assert!(close(small, 0.5 * whole) && whole > 0.5);
    let choice = Choice {
        size: 3.0,
        ..Choice::default()
    };
    assert!(structure(&perovskite(), &choice).is_err());

    let sites = "O1 O 0 0 0 1 0.01\nO2 O 0.5 0.5 0.5 1 0.01\n";
    let choice = Choice {
        ellipsoids: true,
        ..Choice::default()
    };
    let cell = [4.0, 4.0, 4.0, 90.0, 90.0, 90.0];
    let mut refined = phase("P 1", cell, sites);
    let mut sites = refined.sites();
    sites[1].u_iso = Some(-0.01);
    refined.restore(cell, &sites).unwrap();
    let found = structure(&refined, &choice).unwrap();
    let own = |label: &str| &found.balls[found.labelled(label).unwrap()];
    // The chance to be within r σ is erf(r/√2) − √(2/π) r exp(−r²/2), one half at 1.5382.
    assert!((own("O1").reach() - 0.153_82).abs() < 1.0e-5 && !own("O1").flat);
    assert!(own("O2").flat);
}

#[test]
fn a_place_tells_what_shares_it() {
    let sites = "Na1 Na 0 0 0 0.3 0.01\nK1 K 0 0 0 0.6 0.01\nCl1 Cl 0.5 0.5 0.5 1 0.01\n";
    let mixed = phase("P m -3 m", [3.8, 3.8, 3.8, 90.0, 90.0, 90.0], sites);
    let choice = Choice {
        polyhedra: vec!["Cl".into()],
        ..Choice::default()
    };
    let found = structure(&mixed, &choice).unwrap();
    let own = &found.balls[found.labelled("K1").unwrap()];
    assert_eq!(own.shares, [("K".to_owned(), 0.6), ("Na".to_owned(), 0.3)]);
    let [cube] = found.polyhedra.as_slice() else {
        panic!("{:?}", found.polyhedra)
    };
    assert_eq!((cube.corners.len(), cube.faces.len()), (8, 6));
}

fn screw() -> Phase {
    let sites = "Fe Fe3+ 0 0 0 1 0.004\n";
    let mut phase = phase("P 4", [4.0, 4.0, 6.0, 90.0, 90.0, 90.0], sites);
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0, 0.0, 0.25]],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: "Fe".into(),
            image: "x,y,z".into(),
            multipoles: Vec::new(),
            form_factor: MagneticFormFactor::from(vec![RadialTerm {
                weight: 1.0,
                order: 0,
                gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
                constant: 0.0,
            }]),
            moments: vec![FourierMoment {
                real: [2.0, 0.0, 0.0],
                imaginary: [0.0, 2.0, 0.0],
            }],
            form: braggfit::engine::MomentForm::Components,
        }]),
    });
    phase
}

#[test]
fn moments_turn_from_cell_to_cell_about_the_middle_of_their_atoms() {
    let choice = Choice {
        envelopes: true,
        ..Choice::default()
    };
    let found = structure(&screw(), &choice).unwrap();
    // The wave repeats after four cells; a corner of the cell is there four times.
    assert_eq!((found.cells(), found.balls.len()), (Some([1, 1, 4]), 20));
    assert!(close(found.moment_length.unwrap(), 1.0) && found.turns);
    assert_eq!((found.pointers.len(), found.envelopes.len()), (20, 20));
    let turns = [[2.0, 0.0], [0.0, 2.0], [-2.0, 0.0], [0.0, -2.0]];
    for (ball, own) in found.balls.iter().zip(&found.pointers) {
        assert_eq!(own.shows, Arrows::Moments);
        let [x, y] = turns[ball.position[2].round() as usize % 4];
        assert!(near(ball.moment.unwrap(), [x, y, 0.0]));
        let [a, b, c] = ball.place;
        assert!(near(own.from, [a - 0.5 * x, b - 0.5 * y, c]));
        assert!(near(own.to, [a + 0.5 * x, b + 0.5 * y, c]));
    }
    for own in &found.envelopes {
        for at in &own.points {
            let [x, y, z] = [0, 1, 2].map(|i| at[i] - own.middle[i]);
            assert!(close(x.hypot(y), 1.0) && close(z, 0.0));
        }
    }

    let choice = Choice {
        part: Some(Part::Cells([1, 1, 1])),
        moments: false,
        ..Choice::default()
    };
    let found = structure(&screw(), &choice).unwrap();
    assert_eq!((found.balls.len(), found.pointers.len()), (8, 0));
    assert!(found.moment_length.is_some() && found.turns);
}

#[test]
fn waves_move_the_atoms_or_are_drawn_as_arrows() {
    let sites = "M Mn 0.2 0.3 0.4 1 0.004\nO O 0.7 0.3 0.4 1 0.004\n";
    let mut own = phase("P 1", [4.0, 5.0, 6.0, 90.0, 90.0, 90.0], sites);
    own.modulated = Some(Modulated {
        operations: Vec::new(),
        wave: [1.0 / 3.0, 0.0, 0.0],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Commensurate { phase: 0.15 },
        atoms: vec![ModulatedAtom {
            site: "M".into(),
            occupancy: Vec::new(),
            position: vec![Harmonic {
                cosine: [0.0, 0.0, 0.05],
                sine: [0.02, 0.0, 0.0],
            }],
            displacement: Vec::new(),
            crenel: None,
            moment: None,
        }],
    });
    let moved = |cell: f64| {
        let (sine, cosine) = (TAU * ((0.2 + cell) / 3.0 + 0.15)).sin_cos();
        [0.02 * sine, 0.0, 0.05 * cosine]
    };
    let found = structure(&own, &Choice::default()).unwrap();
    assert_eq!((found.cells(), found.pointers.len()), (Some([3, 1, 1]), 0));
    let metals = |found: &Structure| {
        let own = found.balls.iter().filter(|own| own.label == "M");
        own.cloned().collect::<Vec<_>>()
    };
    for (cell, ball) in metals(&found).iter().enumerate() {
        let [x, y, z] = moved(cell as f64);
        let at = [0.2 + cell as f64 + x, 0.3 + y, 0.4 + z];
        assert!(near(ball.position, at), "{:?} {at:?}", ball.position);
    }

    let choice = Choice {
        displacements: true,
        displacement_length: Some(3.0),
        ..Choice::default()
    };
    let found = structure(&own, &choice).unwrap();
    assert_eq!(found.pointers.len(), 3);
    for (cell, (ball, own)) in metals(&found).iter().zip(&found.pointers).enumerate() {
        assert!(near(ball.position, [0.2 + cell as f64, 0.3, 0.4]));
        assert!(near(own.from, ball.place));
        let [x, y, z] = moved(cell as f64);
        let by = [3.0 * 4.0 * x, 3.0 * 5.0 * y, 3.0 * 6.0 * z];
        assert!(near([0, 1, 2].map(|i| own.to[i] - own.from[i]), by));
    }
}

#[test]
fn a_part_of_the_crystal_has_the_atoms_in_it_and_on_its_faces() {
    let part = |range| {
        let choice = Choice {
            part: Some(Part::Range(range)),
            ..Choice::default()
        };
        structure(&perovskite(), &choice)
    };
    let found = part([[-0.5, 0.5], [0.0, 1.0], [0.25, 0.75]]).unwrap();
    let count = |label: &str| found.balls.iter().filter(|b| b.label == label).count();
    // Ba only at z = 0; Ti on both faces across a; O at (0 ½ ½) and (±½ 0 ½), (±½ 1 ½).
    assert_eq!((count("Ba1"), count("Ti1"), count("O1")), (0, 2, 5));
    assert_eq!(found.cells(), None);
    let told = serde_json::to_value(found.told(&Choice::default(), None).unwrap()).unwrap();
    assert_eq!(
        told["range"],
        serde_json::json!([[-0.5, 0.5], [0.0, 1.0], [0.25, 0.75]])
    );
    assert!(told.get("cells").is_none());
    for range in [[0.5, 0.5], [1.0, 0.0], [0.0, 1.0e9], [f64::NAN, 1.0]] {
        let refused = part([range, [0.0, 1.0], [0.0, 1.0]]).unwrap_err();
        assert!(refused.contains("no range of cells"), "{refused}");
    }
}

#[test]
fn a_direction_and_the_planes_of_the_same_indices_differ_in_an_oblique_cell() {
    let found = phase(
        "P 1",
        [4.0, 5.0, 6.0, 90.0, 110.0, 90.0],
        "A1 Fe 0 0 0 1 0.01",
    );
    let found = structure(&found, &Choice::default()).unwrap();
    let dot = |a: [f64; 3], b: [f64; 3]| -> f64 { a.iter().zip(b).map(|(a, b)| a * b).sum() };
    let [a, b, c] = found.axes;
    let (along, _) = found.eye(Eye::Direction([1.0, 0.0, 1.0]));
    assert!(near(along, [0, 1, 2].map(|i| a[i] + c[i])));
    // (1 0 1) holds b and a − c.
    let (above, up) = found.eye(Eye::Plane([1.0, 0.0, 1.0]));
    assert!(dot(above, b).abs() < 1.0e-9);
    assert!(dot(above, [0, 1, 2].map(|i| a[i] - c[i])).abs() < 1.0e-9);
    assert!(near(up, c));
    // c is not up when the eye looks along it.
    assert!(near(found.eye(Eye::Direction([0.0, 0.0, -2.0])).1, b));
    assert!(Eye::Plane([0.0; 3]).check().is_err());
}

#[test]
fn a_site_is_told_the_waves_of_a_phase_with_two_wave_vectors() {
    let mut own = phase(
        "P -1",
        [4.0, 5.0, 6.0, 80.0, 95.0, 100.0],
        "M Mn 0 0 0 1 0.004\n",
    );
    let sines = |y| Harmonic {
        cosine: [0.0; 3],
        sine: [0.0, y, 0.0],
    };
    own.modulated = Some(Modulated {
        operations: vec!["x1,x2,x3,x4,x5".into(), "-x1,-x2,-x3,-x4,-x5".into()],
        wave: [0.31, 0.0, 0.0],
        further_waves: vec![[0.0, 0.23, 0.0]],
        harmonics: vec![vec![1, 0], vec![0, 1], vec![1, 1]],
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 2 },
        atoms: vec![ModulatedAtom {
            site: "M".into(),
            occupancy: Vec::new(),
            position: vec![sines(0.02), sines(0.01), sines(0.03)],
            displacement: Vec::new(),
            crenel: None,
            moment: None,
        }],
    });
    let told = |own: &Phase| {
        let found = modulated_sites(&AskModulatedSite::default(), Some(own)).unwrap();
        found.sites[0].waves.clone()
    };
    let site = told(&own);
    assert_eq!(site.harmonics, [[1, 0], [0, 1], [1, 1]]);
    assert!(!site.changed);
    let position = site.allowed[0].waves.iter();
    let position: Vec<_> = position.map(|own| (&*own.cosine, &*own.sine)).collect();
    let free = ["x_s1, y_s1, z_s1", "x_s2, y_s2, z_s2", "x_s3, y_s3, z_s3"];
    assert_eq!(position, free.map(|sine| ("0, 0, 0", sine)));
    assert_eq!(site.taken[0].waves[2].sine, "0, 0.03, 0");

    // Without a list, wave n of several.
    let modulated = own.modulated.as_mut().unwrap();
    modulated.harmonics.clear();
    modulated.atoms[0].position.pop();
    assert_eq!(told(&own).harmonics, [[1, 0], [0, 1]]);
}
