//! Tables of irreducible representations in input files of BasIreps.

use braggfit::pcr::little_group;
use num_complex::Complex64;

/// Those of a threefold axis with mirrors, the two-dimensional one along the eigenvectors of the
/// axis.
fn table() -> String {
    let mut text = "TITLE own\nSPGR P 3 m 1\nLITTLE_GROUP  6  3  1  1  -2\n".to_owned();
    let rotations = [
        "x,y,z",
        "-y,x-y,z",
        "-x+y,-x,z",
        "-y,-x,z",
        "-x+y,y,z",
        "x,x-y,z",
    ];
    for (at, operation) in rotations.iter().enumerate() {
        let turn = (at % 3) as f64 / 3.0;
        let (sign, sizes, turns) = match at < 3 {
            true => (1, "1 0 0 1", format!("{turn} 0 0 {}", -turn)),
            false => (-1, "0 1 1 0", format!("0 {turn} {} 0", -turn)),
        };
        text += &format!(
            "GK_SYMM{}  {operation}\nIRREPR#1  1\n# the next\nIRREPR#2  {sign}\n\
             IRREPR#3  {sizes}\nIRREPI#3  {turns}\n",
            at + 1
        );
    }
    text + "KVEC  0 0 0 G\n"
}

#[test]
fn a_matrix_has_sizes_and_phases_in_turns() {
    let found = little_group(&table()).unwrap();
    assert_eq!(found.operations[1], "-y,x-y,z");
    let dimensions: Vec<usize> = found.representations.iter().map(|r| r.dimension).collect();
    assert_eq!(dimensions, [1, 1, 2]);
    assert_eq!(
        found.representations[1].matrices[4],
        [Complex64::from(-1.0)]
    );
    let third = &found.representations[2].matrices;
    let turned = Complex64::new(-0.5, 0.75f64.sqrt());
    assert!((third[1][0] - turned).norm() < 1e-12);
    assert!((third[4][2] - turned.conj()).norm() < 1e-12);
    assert_eq!(third[4][0].norm(), 0.0);
}

#[test]
fn what_is_missing_is_named_with_its_line() {
    let refused = |old: &str, new: &str| {
        let text = table();
        assert!(text.contains(old), "{old}");
        little_group(&text.replacen(old, new, 1))
            .unwrap_err()
            .to_string()
    };
    assert!(refused("LITTLE_GROUP  6  3", "! 6  3").contains("no representations of its own"));
    assert!(refused("  1  1  -2", "  1  1").contains("dimension for each"));
    assert!(refused("LITTLE_GROUP  6", "LITTLE_GROUP  7").contains("GK_SYMM7"));
    let short = refused("IRREPR#3  1 0 0 1", "IRREPR#3  1 0 0");
    assert!(
        short.contains("line 8") && short.contains("4 numbers"),
        "{short}"
    );
    assert!(refused("IRREPI#3  0 0 0 -0\n", "").contains("IRREPI#3 is due"));
}
