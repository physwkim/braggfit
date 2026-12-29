//! A CIF in place of an input, and the esds that it gives distances and valences.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::fs;
use std::path::PathBuf;

use braggfit_cli::{open, open_structure};
use braggfit_mcp::Source;
use braggfit_mcp::polyhedra::polyhedra;
use braggfit_mcp::valence::{charges, valences};
use braggfit_mcp::view::geometry;
use braggfit_project::{Command, Project};

fn written(name: &str, group: &str, atoms: &str) -> PathBuf {
    let folder = scratch::folder().join("structure_alone");
    fs::create_dir_all(&folder).unwrap();
    let path = folder.join(name);
    let text = format!(
        "data_x\n_cell_length_a 4.000(4)\n_cell_length_b 10\n_cell_length_c 10\n\
         _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         {atoms}"
    );
    fs::write(&path, text).unwrap();
    path
}

const PAIR: &str = "Na1 Na 0.100(1) 0 0\nCl1 Cl 0.550(2) 0 0\n";

/// Å
const DISTANCE: f64 = 1.8;

/// d = (x₂ − x₁)a
fn spread() -> f64 {
    ((0.45 * 0.004_f64).powi(2) + (4.0 * 0.001_f64).powi(2) + (4.0 * 0.002_f64).powi(2)).sqrt()
}

fn only(project: &Project) -> (f64, Option<f64>) {
    let (_, found) = geometry(project, None, 2.0).unwrap();
    assert!(!found.is_empty());
    assert!(
        found
            .iter()
            .all(|one| one.value == found[0].value && one.esd == found[0].esd)
    );
    (found[0].value, found[0].esd)
}

fn near(own: f64, expected: f64) {
    assert!((own - expected).abs() < 1.0e-9, "{own} {expected}");
}

#[test]
fn esds_of_the_cif_reach_distances_and_valences() {
    let project = open_structure(&written("a pair.cif", "P 1", PAIR)).unwrap();
    assert_eq!(
        project.snapshot().experiment.patterns[0].setup.phases[0].name,
        "a_pair"
    );
    let (value, esd) = only(&project);
    near(value, DISTANCE);
    near(esd.unwrap(), spread());

    let asked = braggfit_engine::Valences {
        charges: charges("Na=1, Cl=-1").unwrap(),
        pairs: vec!["Na+ Cl- 2.0 0.4".parse().unwrap()],
        reach: 2.0,
    };
    let found = valences(&project, None, None, asked).unwrap().found;
    let sum = ((2.0 - DISTANCE) / 0.4_f64).exp();
    for atom in &found.atoms {
        near(atom.sum, sum);
        near(atom.esd.unwrap(), sum * spread() / 0.4);
    }

    let asked = braggfit_engine::Coordination {
        centre: Some("Na".into()),
        corners: Vec::new(),
        reach: 2.0,
    };
    let found = polyhedra(&project, None, None, asked, None).unwrap().found;
    near(found.atoms[0].esd.unwrap(), spread());
}

#[test]
fn an_atom_moves_its_image_too() {
    let atoms = "Na1 Na 0.200(1) 0 0\nCl1 Cl 0.5 0.5 0.5\n";
    let project = open_structure(&written("image.cif", "P -1", atoms)).unwrap();
    let (value, esd) = only(&project);
    near(value, 1.6);
    near(esd.unwrap(), (0.4 * 0.004_f64).hypot(8.0 * 0.001));
}

#[test]
fn another_structure_than_that_of_the_cif_has_none() {
    let project = open_structure(&written("moved.cif", "P 1", PAIR)).unwrap();
    let set = |value| {
        let name = "moved/Cl1/x".into();
        project.execute(Command::Set { name, value }).unwrap();
    };
    set(0.551);
    assert_eq!(only(&project).1, None);
    set(0.55);
    near(only(&project).1.unwrap(), spread());

    let without = PAIR.replace("(1)", "").replace("(2)", "");
    let path = written("exact.cif", "P 1", &without);
    fs::write(&path, fs::read_to_string(&path).unwrap().replace("(4)", "")).unwrap();
    assert_eq!(only(&open_structure(&path).unwrap()).1, None);
}

#[test]
fn its_instrument_is_a_stand_in_that_is_told() {
    let path = written("told.cif", "P 1", PAIR);
    let opened = braggfit_cli::read(Source::File(&path)).unwrap();
    assert!(
        opened
            .notes
            .iter()
            .any(|note| note.contains("no instrument")),
        "{:?}",
        opened.notes
    );
    near(only(&opened.project).0, DISTANCE);
    // Not where a wavelength counts and no note is seen.
    let refused = open(&path).err().unwrap().to_string();
    assert!(refused.contains("structure alone"), "{refused}");
}
