//! Magnetic CIF against symmetry and moments that are worked out by hand.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{
    FourierMoment, Line, Magnetic, MagneticAtom, MagneticFormFactor, Moments, Phase, RadialTerm,
    Radiation, Sampling, Setup, Weighting,
};
use braggfit::io::Pattern;
use braggfit::mcp::view::{structure, structure_file};
use braggfit::project::{Command, Project, Reply, arrows};

fn form_factor() -> MagneticFormFactor {
    MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
        constant: 0.0,
    }])
}

fn phase(
    group: &str,
    cell: [f64; 6],
    sites: &str,
    k: [f64; 3],
    moments: &[(&str, &str, [[f64; 3]; 2])],
) -> Phase {
    let [a, b, c, alpha, beta, gamma] = cell;
    let text = format!(
        "data_t\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _cell_formula_units_Z 1\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n{sites}"
    );
    let mut phase = Phase::from_cif_text("t", Arc::from(text)).unwrap();
    let atoms = moments.iter().enumerate();
    let atoms = atoms.map(|(i, (site, image, [real, imaginary]))| MagneticAtom {
        name: format!("m{i}"),
        site: (*site).into(),
        image: (*image).into(),
        multipoles: Vec::new(),
        form_factor: form_factor(),
        moments: vec![FourierMoment {
            real: *real,
            imaginary: *imaginary,
        }],
        form: braggfit::engine::MomentForm::Components,
    });
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![k],
        operations: Vec::new(),
        moments: Moments::Atoms(atoms.collect()),
    });
    phase
}

fn project(phase: Phase) -> Project {
    let two_theta: Vec<f64> = (0..900).map(|i| 5.0 + 0.05 * f64::from(i)).collect();
    let setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.5)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 5,
        terms: Vec::new(),
    };
    Project::new(setup).unwrap()
}

fn written(phase: &Phase) -> Result<String, String> {
    let project = project(phase.clone());
    let file = structure_file(&project.snapshot(), None, None, Path::new("a.mcif"))?;
    String::from_utf8(file).map_err(|error| error.to_string())
}

fn rows<'a>(text: &'a str, head: &str) -> Vec<Vec<&'a str>> {
    let mut all = text.lines().skip_while(|line| *line != head).skip(1);
    let mut found = Vec::new();
    while let Some(line) = all.next().filter(|line| !line.starts_with(['_', 'l', '#'])) {
        let words = line.split_whitespace();
        found.push(words.map(|word| word.trim_matches('\'')).collect());
    }
    found
}

const OPERATIONS: &str = "_space_group_symop_magn_operation.xyz";
const CENTRINGS: &str = "_space_group_symop_magn_centering.xyz";
const ATOMS: &str = "_atom_site_adp_type";
const MOMENTS: &str = "_atom_site_moment.crystalaxis_z";

/// The file has the moment of every atom of `cells`, and the same pattern but for the scale.
fn is_the_same(phase: &Phase, text: &str, cells: [usize; 3]) {
    let mut read = braggfit::pcr::magnetic_cif("t", text).unwrap().phase;
    if let Some(Moments::Atoms(atoms)) = read.magnetic.as_mut().map(|own| &mut own.moments) {
        for atom in atoms {
            atom.form_factor = form_factor();
        }
    }
    let found = arrows::moments(&read).unwrap();
    let mut count = 0;
    for own in arrows::moments(phase).unwrap() {
        for at in 0..cells.iter().product() {
            let r = [
                at / (cells[1] * cells[2]),
                at / cells[2] % cells[1],
                at % cells[2],
            ];
            let r = r.map(|n: usize| n as f64);
            let p: [f64; 3] = std::array::from_fn(|i| (own.position[i] + r[i]) / cells[i] as f64);
            let same = found.iter().find(|other| {
                (0..3).all(|i| {
                    let d = other.position[i] - p[i];
                    (d - d.round()).abs() < 1.0e-5
                })
            });
            let same = same.unwrap_or_else(|| panic!("{p:?}: {text}"));
            let (known, made) = (own.at(r), same.at([0.0; 3]));
            for i in 0..3 {
                assert!(
                    (known[i] - made[i]).abs() < 2.0e-3,
                    "{p:?} {known:?} {made:?}"
                );
            }
            count += 1;
        }
    }
    assert_eq!(found.len(), count, "{text}");

    let pattern = |phase: Phase| match project(phase).execute(Command::Calculate { revision: None })
    {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let (known, made) = (pattern(phase.clone()), pattern(read));
    let highest = |all: &[f64]| all.iter().copied().fold(0.0, f64::max);
    let ratio = highest(&made) / highest(&known);
    assert!(ratio > 0.0);
    for (own, made) in known.iter().zip(&made) {
        let off = (made / ratio - own).abs();
        assert!(off < 1.0e-3 * highest(&known), "{own} {made} {ratio}");
    }
}

#[test]
fn moments_that_alternate_give_a_primed_centring_of_the_doubled_cell() {
    let sites = "Mn Mn 0 0 0 1 0.004\nO O 0.5 0.5 0.5 1 0.01\n";
    let up = [("Mn", "x,y,z", [[0.0, 0.0, 3.0], [0.0; 3]])];
    let cell = [4.0, 4.0, 5.0, 90.0, 90.0, 90.0];
    let phase = phase("P 4/m m m", cell, sites, [0.0, 0.0, 0.5], &up);
    let text = written(&phase).unwrap();
    for line in [
        "_cell_length_a 4",
        "_cell_length_c 10",
        "_cell_formula_units_Z 2",
        "_chemical_formula_sum 'Mn O'",
        "_parent_space_group.IT_number 123",
        "_parent_space_group.child_transform_Pp_abc 'a,b,2c;0,0,0'",
        "k1 '[0 0 0.5]'",
        "Mn 0 0 3",
    ] {
        assert!(text.lines().any(|own| own == line), "{line}: {text}");
    }
    assert_eq!(
        rows(&text, CENTRINGS),
        [["1", "x,y,z,+1"], ["2", "x,y,z+1/2,-1"]]
    );
    let operations = rows(&text, OPERATIONS);
    assert_eq!(operations.len(), 16, "{text}");
    // An axis 2 in the plane turns the moment over, an axis 4 along c and the centre do not.
    let has = |wanted: &str| operations.iter().any(|own| own[1] == wanted);
    assert!(
        has("-y,x,z,+1") && has("-x,-y,-z,+1") && has("x,-y,-z,-1"),
        "{text}"
    );
    assert_eq!(rows(&text, ATOMS).len(), 2, "{text}");
    is_the_same(&phase, &text, [1, 1, 2]);
}

#[test]
fn a_screw_turns_the_moments_with_a_quarter_of_its_cell() {
    let sites = "Fe Fe 0 0 0 1 0.004\nO O 0.25 0.1 0.2 0.5 0.01\n\
                 loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n\
                 _atom_site_aniso_U_33\n_atom_site_aniso_U_23\n_atom_site_aniso_U_13\n\
                 _atom_site_aniso_U_12\nO 0.01 0.02 0.03 0.001 0.002 0.003\n";
    let turning = [("Fe", "x,y,z", [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0]])];
    let cell = [4.0, 4.0, 6.0, 90.0, 90.0, 90.0];
    let phase = phase("P 4", cell, sites, [0.0, 0.0, 0.25], &turning);
    let text = written(&phase).unwrap();
    assert_eq!(
        rows(&text, CENTRINGS),
        [["1", "x,y,z,+1"], ["2", "x,y,z+1/2,-1"]]
    );
    let operations = rows(&text, OPERATIONS);
    assert_eq!(operations.len(), 4, "{text}");
    // From cell to cell the moment turns from a to b, as the axis 4 turns it.
    let quarter = ["-y,x,z+1/4,+1", "-y,x,z+3/4,-1"];
    assert!(
        operations.iter().any(|own| quarter.contains(&own[1])),
        "{text}"
    );
    // Four atoms in each of the four cells, eight operations.
    let atoms = rows(&text, ATOMS);
    let labels: Vec<&str> = atoms.iter().map(|atom| atom[0]).collect();
    assert_eq!(labels, ["Fe", "O_1", "O_2"], "{text}");
    assert_eq!(rows(&text, MOMENTS), [["Fe", "2", "0", "0"]], "{text}");
    is_the_same(&phase, &text, [1, 1, 4]);
}

#[test]
fn moments_at_120_degrees_repeat_after_three_cells_each_way() {
    let sites = "Mn Mn 0 0 0 1 0.004\nO O 0.3333333 0.6666667 0.2 1 0.01\n";
    // b* direction, across a: (a + 2 b)/√3 of unit vectors at 120°.
    let across = [2.0 / 3f64.sqrt(), 4.0 / 3f64.sqrt(), 0.0];
    let turning = [("Mn", "x,y,z", [[2.0, 0.0, 0.0], across])];
    let cell = [3.5, 3.5, 5.0, 90.0, 90.0, 120.0];
    let third = 1.0 / 3.0;
    let phase = phase("P 3", cell, sites, [third, third, 0.0], &turning);
    let text = written(&phase).unwrap();
    // t with (t1 + t2)/3 whole, none of them with time reversal.
    let centrings = rows(&text, CENTRINGS);
    assert_eq!(centrings.len(), 3, "{text}");
    assert!(
        centrings.iter().all(|own| own[1].ends_with(",+1")),
        "{text}"
    );
    assert!(
        centrings.iter().any(|own| own[1] == "x+1/3,y+2/3,z,+1"),
        "{text}"
    );
    assert_eq!(rows(&text, OPERATIONS).len(), 3, "{text}");
    assert_eq!(rows(&text, MOMENTS).len(), 1, "{text}");
    is_the_same(&phase, &text, [3, 3, 1]);
}

#[test]
fn atoms_that_the_moments_tell_apart_are_listed_apart() {
    let sites = "Mn Mn 0 0 0.2 1 0.004\n";
    // The centre keeps a moment, so the two atoms of the site differ.
    let two = [
        ("Mn", "x,y,z", [[1.0, 0.0, 2.0], [0.0; 3]]),
        ("Mn", "-x,-y,-z", [[1.0, 0.0, 1.0], [0.0; 3]]),
    ];
    let cell = [4.0, 5.0, 6.0, 90.0, 100.0, 90.0];
    let phase = phase("P -1", cell, sites, [0.0; 3], &two);
    let text = written(&phase).unwrap();
    assert_eq!(rows(&text, OPERATIONS), [["1", "x,y,z,+1"]], "{text}");
    let moments = rows(&text, MOMENTS);
    assert_eq!(
        moments,
        [["Mn_1", "1", "0", "2"], ["Mn_2", "1", "0", "1"]],
        "{text}"
    );
    is_the_same(&phase, &text, [1, 1, 1]);
}

#[test]
fn what_no_magnetic_space_group_describes_is_refused() {
    let sites = "Mn Mn 0 0 0 1 0.004\n";
    let cell = [4.0, 4.0, 5.0, 90.0, 90.0, 90.0];
    let of = |k: [f64; 3], up: f64| {
        let up = [("Mn", "x,y,z", [[0.0, 0.0, up], [0.0; 3]])];
        phase("P 4/m m m", cell, sites, k, &up)
    };
    let refused = written(&of([0.0, 0.0, 0.31], 3.0)).unwrap_err();
    assert!(
        refused.contains("0 0 0.31") && refused.contains("superspace"),
        "{refused}"
    );
    let refused = written(&of([0.0; 3], 0.0)).unwrap_err();
    assert!(refused.contains("no magnetic moments"), "{refused}");
    let mut bare = of([0.0; 3], 3.0);
    let with = project(bare.clone()).snapshot();
    let plain = structure_file(&with, None, None, Path::new("a.cif")).unwrap();
    let plain = String::from_utf8(plain).unwrap();
    assert_eq!(plain, structure(&with, None, None).unwrap());
    assert!(!plain.contains("moment"), "{plain}");
    bare.magnetic = None;
    let refused = written(&bare).unwrap_err();
    assert!(refused.contains("magnetic moments"), "{refused}");
}
