use std::path::Path;

use hrpd_pcr::{cif_notes, structure};

const MAGNETIC: &str = "data_m\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6
_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90
loop_\n_space_group_symop_magn_operation.id\n_space_group_symop_magn_operation.xyz\n1 x,y,z,+1
loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y
_atom_site_fract_z\n_atom_site_U_iso_or_equiv\nMn1 Mn 0 0 0 0.004
loop_\n_atom_site_moment.label\n_atom_site_moment.crystalaxis_x
_atom_site_moment.crystalaxis_y\n_atom_site_moment.crystalaxis_z\nMn1 0 0 4.6\n";

#[test]
fn every_structure_file_tells_the_notes_on_its_cif_once_with_the_phase() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("structure-notes");
    std::fs::create_dir_all(&folder).unwrap();
    let head = MAGNETIC.split("loop_").next().unwrap();
    let plain = format!(
        "{head}_space_group_name_H-M_alt 'P 1'\nloop_\n_atom_site_label\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\nMn1 0 0 0\n"
    );
    for (file, text) in [
        ("a.cif", plain.as_str()),
        ("a.mcif", MAGNETIC),
        (
            "a.res",
            "TITL a\nCELL 0.7 4 5 6 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT -1\nSFAC C\nUNIT 1\n\
             C1 1 0.1 0.2 0.3 11 -0.002\nEND\n",
        ),
        (
            "a.cfl",
            "Title a\nCell 4 5 6 90 90 90\nSpgr P 1\nAtom Ni Ni 0.1 0.2 0.3 -0.5 1.0\n",
        ),
        ("a.cel", "CELL 4 5 6 90 90 90\nNi 28 0.1 0.2 0.3\nRGNR 1\n"),
    ] {
        let path = folder.join(file);
        std::fs::write(&path, text).unwrap();
        let made = structure("g", &path).unwrap();
        let of_cif = made.phase.cif_notes();
        assert!(!of_cif.is_empty(), "{file}");
        for note in of_cif {
            let told = made.notes.iter().filter(|own| own.contains(note));
            assert_eq!(told.collect::<Vec<_>>(), [&format!("g: {note}")], "{file}");
        }
        assert!(made.notes.ends_with(&cif_notes(&made.phase)), "{file}");
    }
}
