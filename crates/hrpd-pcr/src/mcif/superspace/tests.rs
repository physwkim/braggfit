use super::super::{Structure, read as all_of};
use super::*;

/// A helix of Mn on a threefold axis, in the plane, with F beside it.
const HELIX: &str = "data_helix
_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 6
_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120
_cell_modulation_dimension 1
loop_
_cell_wave_vector.seq_id\n_cell_wave_vector.x\n_cell_wave_vector.y\n_cell_wave_vector.z
1 0 0 0.21(1)
loop_
_space_group_symop_magn_ssg_operation.id\n_space_group_symop_magn_ssg_operation.algebraic
1 x1,x2,x3,x4,+1
2 -x2,x1-x2,x3,x4+1/3,+1
3 -x1+x2,-x1,x3,x4+2/3,+1
loop_
_space_group_symop_magn_ssg_centering.id\n_space_group_symop_magn_ssg_centering.algebraic
1 x1,x2,x3,x4,+1
loop_
_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y
_atom_site_fract_z\n_atom_site_U_iso_or_equiv\n_atom_site_occupancy
Mn1 Mn 0 0 0 0.004 1
F1 F 0.3 0.1 0.25 0.01 0.4
loop_
_atom_site_Fourier_wave_vector.seq_id\n_atom_site_Fourier_wave_vector.q1_coeff
1 1\n2 -2
loop_
_atom_site_moment_Fourier.atom_site_label\n_atom_site_moment_Fourier.axis
_atom_site_moment_Fourier.wave_vector_seq_id
_atom_site_moment_Fourier_param.cos\n_atom_site_moment_Fourier_param.sin
Mn1 x 1 4.00(2) 2.31
Mn1 y 1 0 4.62
Mn1 z 1 0 0
";

const SHIFTS: &str = "loop_
_atom_site_displace_Fourier.id\n_atom_site_displace_Fourier.atom_site_label
_atom_site_displace_Fourier.axis\n_atom_site_displace_Fourier.wave_vector_seq_id
a F1 z 2\nb F1 x 1
loop_
_atom_site_displace_Fourier_param.id\n_atom_site_displace_Fourier_param.modulus
_atom_site_displace_Fourier_param.phase
b 0.02 0.25\na 0.01 -0.25
";

const CRENEL: &str = "loop_
_atom_site_occ_special_func.atom_site_label\n_atom_site_occ_special_func.crenel_c
_atom_site_occ_special_func.crenel_w
F1 0.1 0.4
";

fn made(text: &str) -> Structure {
    match all_of("helix", text) {
        Ok(made) => made,
        Err(error) => panic!("{error}"),
    }
}

fn waves(text: &str) -> Modulated {
    made(text).phase.modulated.unwrap()
}

fn is_close(a: [f64; 3], b: [f64; 3], tolerance: f64) -> bool {
    a.iter().zip(b).all(|(a, b)| (a - b).abs() < tolerance)
}

#[test]
fn a_helix_is_read_and_rounding_put_where_the_site_allows_it() {
    // Moments of odd harmonics alone, by time reversal with half a period.
    let reversed = "algebraic\n1 x1,x2,x3,x4,+1\n2 x1,x2,x3,x4+1/2,-1\nloop_";
    let found = made(&HELIX.replace("algebraic\n1 x1,x2,x3,x4,+1\nloop_", reversed));
    assert!(found.phase.magnetic.is_none());
    assert_eq!(found.phase.space_group().operations().len(), 3);
    let own = found.phase.modulated.unwrap();
    assert_eq!(own.wave, [0.0, 0.0, 0.21]);
    assert_eq!(own.period, Period::Incommensurate { order: 1 });
    assert_eq!(own.operations.len(), 5);
    assert_eq!(own.atoms.len(), 1);
    let moment = own.atoms[0].moment.as_ref().unwrap();
    assert_eq!((moment.mean, moment.waves.len()), ([0.0; 3], 1));
    let Harmonic { cosine, sine } = moment.waves[0];
    assert!(is_close(cosine, [4.0, 0.0, 0.0], 0.01));
    assert!(is_close(sine, [2.31, 4.62, 0.0], 0.01));
    // Turned by 120° after a third of the period: b.
    let [c, s] = [(TAU / 3.0).cos(), (TAU / 3.0).sin()];
    let at_third = [0, 1, 2].map(|i| cosine[i] * c + sine[i] * s);
    assert!(
        is_close(at_third, [0.0, cosine[0], 0.0], 1e-12),
        "{at_third:?}"
    );
}

#[test]
fn a_helix_of_the_other_hand_is_against_the_symmetry() {
    let text = HELIX
        .replace("4.00(2) 2.31", "4.00(2) -2.31")
        .replace("0 4.62", "0 -4.62");
    let said = all_of("helix", &text).unwrap_err().to_string();
    assert!(
        said.contains("do not keep its moment, harmonic 1"),
        "{said}"
    );
}

#[test]
fn modulus_and_phase_and_the_multiples_of_the_wave_vector() {
    let own = waves(&format!("{HELIX}{SHIFTS}"));
    // Two waves of the position in an intensity.
    assert_eq!(own.period, Period::Incommensurate { order: 4 });
    let shift = &own
        .atoms
        .iter()
        .find(|atom| atom.site == "F1")
        .unwrap()
        .position;
    // 0.02 cos(2πx₄ + π/2) = −0.02 sin(2πx₄); 0.01 cos(−4πx₄ − π/2) = −0.01 sin(4πx₄).
    assert!(is_close(shift[0].sine, [-0.02, 0.0, 0.0], 1e-12));
    assert!(is_close(shift[0].cosine, [0.0; 3], 1e-12));
    assert!(
        is_close(shift[1].sine, [0.0, 0.0, -0.01], 1e-12),
        "{shift:?}"
    );
    let by_vectors = HELIX.replace(
        "_atom_site_Fourier_wave_vector.q1_coeff\n1 1\n2 -2",
        "_atom_site_Fourier_wave_vector.x
_atom_site_Fourier_wave_vector.y\n_atom_site_Fourier_wave_vector.z\n1 0 0 0.21\n2 0 0 -0.42",
    );
    assert_eq!(waves(&format!("{by_vectors}{SHIFTS}")), own);
}

#[test]
fn a_crenel_holds_the_occupancy_inside() {
    let found = made(&format!("{HELIX}{CRENEL}"));
    let site = |found: &Structure| found.phase.sites()[1].occupancy;
    assert!((site(&found) - 1.0).abs() < 1e-12);
    assert!(
        found
            .notes
            .iter()
            .any(|note| note.contains("mean over a period"))
    );
    let own = found.phase.modulated.unwrap();
    let crenel = own.atoms[1].crenel.as_ref().unwrap();
    assert_eq!([crenel.centre, crenel.width], [0.1, 0.4]);
    // More than a mean can be.
    let whole = made(&format!(
        "{}{CRENEL}",
        HELIX.replace("0.25 0.01 0.4", "0.25 0.01 0.9")
    ));
    assert!((site(&whole) - 0.9).abs() < 1e-12);
}

#[test]
fn a_file_with_its_phase_of_a_section_is_commensurate() {
    let text = HELIX.replace("0.21(1)", "0.25").replace(
        "_cell_modulation_dimension",
        "_atom_sites_modulation.global_phase_t_1 0.125\n_cell_modulation_dimension",
    );
    assert_eq!(waves(&text).period, Period::Commensurate { phase: 0.125 });
}

#[test]
fn what_is_not_followed_is_refused_by_name() {
    let text = format!("{HELIX}{SHIFTS}");
    for (from, to, words) in [
        ("Mn1 x 1", "Mn1 mod 1", "along the axes"),
        ("Mn1 x 1", "Mn2 x 1", "Mn2 is modulated"),
        ("Mn1 x 1", "Mn1 x 3", "does not list wave 3"),
        ("Mn1 y 1", "Mn1 x 1", "given twice"),
        ("\nb 0.02", "\nc 0.02", "a wave of F1 has no"),
        ("2 -2", "2 -2.5", "not 1 to 12"),
        (
            "1 0 0 0.21(1)",
            "1 0 0 0.21(1)\n2 0 0.1 0",
            "one wave vector",
        ),
        ("1 0 0 0.21(1)", "1 0 0 0", "is zero"),
        (
            "x3,x4+1/3",
            "x3,x4+1/3,x5",
            "2 coordinates beyond the third",
        ),
        ("1 x1,x2,x3,x4,+1\n2 -x2", "2 -x2", "lists no identity"),
        (
            "displace_Fourier_param.modulus",
            "displace_legendre.order",
            "Legendre",
        ),
    ] {
        let said = all_of("helix", &text.replacen(from, to, 1))
            .unwrap_err()
            .to_string();
        assert!(said.contains(words), "{to}: {said}");
    }
}
