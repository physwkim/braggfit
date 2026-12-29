//! Molecules of files as Z-matrices; every geometry is made here.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::PathBuf;

use braggfit_crystal::{
    AsBody, AskBody, AskFragment, AskMolecule, Calculate, Calculated, GivenMolecule, Molecule,
    Molecules, calculate, fragment,
};
use braggfit_engine::{Body, Internal, Link};

fn write(name: &str, text: &str) -> PathBuf {
    let folder = scratch::folder().join("molecules");
    std::fs::create_dir_all(&folder).unwrap();
    let path = folder.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

fn asked(asked: AskMolecule) -> Result<Molecules, String> {
    let none = |_: Option<&str>| Err("no project".to_owned());
    match calculate(&Calculate::Molecule(asked), none) {
        Ok(Calculated::Molecule(own)) => Ok(own),
        Ok(_) => panic!("another calculation"),
        Err(error) => Err(error.to_string()),
    }
}

fn all(name: &str, text: &str) -> Result<Molecules, String> {
    asked(AskMolecule {
        file: write(name, text),
        ..AskMolecule::default()
    })
}

fn one(name: &str, text: &str) -> Molecule {
    all(name, text).unwrap().molecule.unwrap()
}

fn cartesian(links: &[Link]) -> Vec<[f64; 3]> {
    Internal::ZMatrix(links.to_vec()).cartesian().unwrap()
}

fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

/// H3C–CH2–CH2–OH with the torsions C–C–C–O and C–C–O–H.
fn propanol(at_carbon: f64, at_oxygen: f64) -> (Vec<&'static str>, Vec<[f64; 3]>) {
    let further = |distance, torsion, to| Link::Further {
        distance,
        angle: 109.5,
        torsion,
        to,
    };
    let links = [
        Link::First,
        Link::Second { distance: 1.53 },
        Link::Third {
            distance: 1.52,
            to: 1,
            angle: 112.0,
        },
        further(1.43, at_carbon, [2, 1, 0]),
        further(0.96, at_oxygen, [3, 2, 1]),
        further(1.09, 60.0, [0, 1, 2]),
        further(1.09, 180.0, [0, 1, 2]),
        further(1.09, -60.0, [0, 1, 2]),
        further(1.09, 60.0, [1, 0, 6]),
        further(1.09, -60.0, [1, 0, 6]),
        further(1.09, at_carbon + 120.0, [2, 1, 0]),
        further(1.09, at_carbon - 120.0, [2, 1, 0]),
    ];
    let elements = ["C", "C", "C", "O", "H", "H", "H", "H", "H", "H", "H", "H"];
    (elements.to_vec(), cartesian(&links))
}

fn xyz(name: &str, elements: &[&str], places: &[[f64; 3]]) -> String {
    let mut text = format!("{}\n{name}\n", elements.len());
    for (own, [x, y, z]) in elements.iter().zip(places) {
        text += &format!("{own} {x:.6} {y:.6} {z:.6}\n");
    }
    text
}

fn table(name: &str, elements: &[&str], places: &[[f64; 3]], bonds: &[[usize; 3]]) -> String {
    let (atoms, count) = (elements.len(), bonds.len());
    let mut text =
        format!("{name}\n  made\n\n{atoms:3}{count:3}  0  0  0  0            999 V2000\n");
    for (own, [x, y, z]) in elements.iter().zip(places) {
        text += &format!("{x:10.4}{y:10.4}{z:10.4} {own:<3} 0  0\n");
    }
    for [a, b, order] in bonds {
        text += &format!("{a:3}{b:3}{order:3}  0\n");
    }
    text + "M  END\n$$$$\n"
}

/// All distances of the matrix are those of the places, and so is the side of a fourth atom.
fn same(own: &Molecule, elements: &[&str], places: &[[f64; 3]]) {
    let made = cartesian(&own.z_matrix);
    // Labels count the elements in the order of the file.
    let row = |at: usize| {
        let number = elements[..=at]
            .iter()
            .filter(|own| **own == elements[at])
            .count();
        let label = format!("{}{number}", elements[at]);
        own.labels.iter().position(|own| *own == label).unwrap()
    };
    let volume = |[a, b, c, d]: [[f64; 3]; 4]| {
        let [a, b, c] = [a, b, c].map(|own| [0, 1, 2].map(|i| own[i] - d[i]));
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
    };
    for i in 0..places.len() {
        for j in 0..i {
            let wanted = apart(places[i], places[j]);
            let found = apart(made[row(i)], made[row(j)]);
            assert!((wanted - found).abs() < 1.0e-3, "{i} {j} {wanted} {found}");
        }
        if i >= 3 {
            let wanted = volume([0, 1, 2, i].map(|own| places[own]));
            let found = volume([0, 1, 2, i].map(|own| made[row(own)]));
            assert!((wanted - found).abs() < 1.0e-2, "{i} {wanted} {found}");
        }
    }
}

#[test]
fn a_z_matrix_gives_the_molecule_back_and_names_its_torsions() {
    let (elements, places) = propanol(65.0, -170.0);
    let own = one("propanol.xyz", &xyz("propanol", &elements, &places));
    same(&own, &elements, &places);
    let about = |a: &str, b: &str| {
        let bond = [a.to_owned(), b.to_owned()];
        let turned = [b.to_owned(), a.to_owned()];
        let found = own
            .torsions
            .iter()
            .find(|own| own.about == bond || own.about == turned);
        found.unwrap()
    };
    assert_eq!(own.torsions.len(), 3, "{:?}", own.torsions);
    let chain = about("C2", "C3");
    assert!((chain.value.abs() - 65.0).abs() < 1.0e-2, "{chain:?}");
    assert!(!chain.only_hydrogen);
    let hydroxyl = about("C3", "O1");
    assert!((hydroxyl.value.abs() - 170.0).abs() < 1.0e-2);
    assert!(hydroxyl.only_hydrogen && about("C1", "C2").only_hydrogen);
}

#[test]
fn a_change_of_a_torsion_turns_the_whole_group() {
    let (elements, places) = propanol(65.0, -170.0);
    let own = asked(AskMolecule {
        file: write("turned.xyz", &xyz("propanol", &elements, &places)),
        first: Some("C1".into()),
        ..AskMolecule::default()
    });
    let mut own = own.unwrap().molecule.unwrap();
    assert_eq!(own.labels[0], "C1");
    let row = own.labels.iter().position(|own| own == "O1").unwrap();
    let Link::Further { torsion, .. } = &mut own.z_matrix[row] else {
        panic!("{:?}", own.z_matrix);
    };
    *torsion += 100.0;
    let (elements, turned) = propanol(165.0, -170.0);
    same(&own, &elements, &turned);
}

#[test]
fn a_linear_molecule_gets_a_point_without_an_atom() {
    let places = [[0.0; 3], [0.0, 0.0, 1.16], [0.0, 0.0, -1.16]];
    let elements = ["C", "O", "O"];
    let own = one("co2.xyz", &xyz("", &elements, &places));
    assert_eq!(own.labels.iter().filter(|own| own.is_empty()).count(), 1);
    same(&own, &elements, &places);
    // H3C–C≡C–CH3: a line of four, and groups at its ends that turn about it.
    let mut places = vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.20],
        [0.0, 0.0, 2.66],
        [0.0, 0.0, -1.46],
    ];
    for turn in 0..3 {
        let (sine, cosine) = (f64::from(turn) * 120.0).to_radians().sin_cos();
        places.push([1.03 * cosine, 1.03 * sine, 3.03]);
        let (sine, cosine) = (f64::from(turn) * 120.0 + 40.0).to_radians().sin_cos();
        places.push([1.03 * cosine, 1.03 * sine, -1.83]);
    }
    let elements = ["C", "C", "C", "C", "H", "H", "H", "H", "H", "H"];
    let own = one("butyne.xyz", &xyz("butyne", &elements, &places));
    same(&own, &elements, &places);
    let two = one("n2.xyz", "2\n\n7 0 0 0\n7 0 0 1.1\n");
    assert_eq!(two.labels, ["N1", "N2"]);
}

#[test]
fn rings_and_double_bonds_have_no_torsions() {
    // Vinylbenzene without hydrogen: a ring, a single and a double bond.
    let mut places: Vec<[f64; 3]> = (0..6)
        .map(|own| (f64::from(own) * 60.0).to_radians().sin_cos())
        .map(|(sine, cosine)| [1.39 * cosine, 1.39 * sine, 0.0])
        .collect();
    places.push([2.87, 0.0, 0.0]);
    places.push([3.54, 1.0, 0.6]);
    let elements = ["C"; 8];
    let mut bonds: Vec<[usize; 3]> = (0..6).map(|own| [own + 1, (own + 1) % 6 + 1, 4]).collect();
    bonds.extend([[1, 7, 1], [7, 8, 2]]);
    let own = one("vinyl.mol", &table("vinyl", &elements, &places, &bonds));
    same(&own, &elements, &places);
    assert_eq!(own.torsions.len(), 1, "{:?}", own.torsions);
    let mut own = own.torsions[0].about.clone();
    own.sort();
    assert_eq!(own, ["C1", "C7"]);
}

#[test]
fn a_file_of_several_molecules_is_a_library() {
    let (elements, places) = propanol(180.0, 60.0);
    let bonds = [
        [1, 2, 1],
        [2, 3, 1],
        [3, 4, 1],
        [4, 5, 1],
        [1, 6, 1],
        [1, 7, 1],
        [1, 8, 1],
        [2, 9, 1],
        [2, 10, 1],
        [3, 11, 1],
        [3, 12, 1],
    ];
    let water = [[0.0; 3], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]];
    let newer = "water\n  made\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\n\
                 M  V30 COUNTS 3 2 0 0 0\nM  V30 BEGIN ATOM\nM  V30 5 O 0 0 0 0\n\
                 M  V30 6 H 0.96 0 -\nM  V30 0 0\nM  V30 9 H -0.24 0.93 0 0\nM  V30 END ATOM\n\
                 M  V30 BEGIN BOND\nM  V30 1 1 5 6\nM  V30 2 1 5 9\nM  V30 END BOND\n\
                 M  V30 END CTAB\nM  END\n$$$$\n";
    let text = table("1-propanol", &elements, &places, &bonds) + newer;
    let file = write("library.sdf", &text);
    let with = |which: Option<&str>| {
        asked(AskMolecule {
            file: file.clone(),
            which: which.map(str::to_owned),
            ..AskMolecule::default()
        })
    };
    let listed = with(None).unwrap();
    assert!(listed.molecule.is_none());
    let formulas: Vec<&str> = listed
        .molecules
        .iter()
        .map(|own| own.formula.as_str())
        .collect();
    assert_eq!(formulas, ["C3 H8 O", "H2 O"]);
    for which in ["2", "Water", "OH2", "wat"] {
        let own = with(Some(which)).unwrap().molecule.unwrap();
        same(&own, &["O", "H", "H"], &water);
    }
    let own = with(Some("C3H8O")).unwrap().molecule.unwrap();
    same(&own, &elements, &places);
    assert!(
        with(Some("benzene"))
            .unwrap_err()
            .contains("none of the 2 molecules")
    );
}

#[test]
fn the_symmetry_of_a_crystal_completes_its_molecules() {
    // Half of C2O4 about a centre at 1/2 1/2 0, in a cell that is not at right angles.
    let head = "data_a\n_cell_length_a 6\n_cell_length_b 7\n_cell_length_c 8\n\
                _cell_angle_alpha 90\n_cell_angle_beta 105\n_cell_angle_gamma 90\n\
                loop_\n_space_group_symop_operation_xyz\nx,y,z\n-x,-y,-z\n\
                loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
                _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n";
    let atoms = "C1 C 0.5 0.61 0 1\nO1 O 0.69 0.69 0.02 1\nO2 O 0.31 0.69 -0.02 1\n\
                 Na1 Na 0 0 0.5 1\nO9 O 0.7 0.75 0.05 0.2\n";
    let found = all("half.cif", &format!("{head}{atoms}")).unwrap();
    let own = found.molecule.unwrap();
    assert_eq!(own.labels.len(), 6, "{own:?}");
    assert_eq!(own.images.len(), 3);
    assert!(found.warnings.iter().any(|own| own.contains("O9")));
    assert!(
        found
            .warnings
            .iter()
            .any(|own| own.contains("1 single atoms"))
    );
    let made = cartesian(&own.z_matrix);
    let row = |label: &str| own.labels.iter().position(|own| own == label).unwrap();
    // 2 × 0.11 × 7 Å
    let distance = apart(made[row("C1")], made[row("C1_2")]);
    assert!((distance - 1.54).abs() < 1.0e-6, "{distance}");
    let chain = "C1 C 0.1 0.5 0 1\nC2 C 0.35 0.55 0 1\nC3 C 0.6 0.5 0 1\nC4 C 0.85 0.55 0 1\n";
    let endless = all("endless.cif", &format!("{head}{chain}")).unwrap_err();
    assert!(endless.contains("without end"), "{endless}");
    let beside = format!("{head}{chain}O1 O 0.1 0.1 0.5 1\nC5 C 0.243 0.1 0.5 1\n");
    let beside = all("beside.cif", &beside).unwrap();
    assert_eq!(beside.molecules.len(), 1);
    assert_eq!(beside.molecules[0].formula, "C O");
    assert!(beside.warnings[0].contains("without end"));
    let part = asked(AskMolecule {
        file: write("part.cif", &format!("{head}{atoms}")),
        atoms: vec!["C1".into(), "O1".into()],
        ..AskMolecule::default()
    });
    assert_eq!(part.unwrap().molecule.unwrap().labels.len(), 4);
}

#[test]
fn a_pdb_file_keeps_the_names_of_its_atoms() {
    let line = |serial: usize, name: &str, other: char, [x, y, z]: [f64; 3], symbol: &str| {
        format!(
            "HETATM{serial:5} {name:<4}{other}LIG A   1    {x:8.3}{y:8.3}{z:8.3}  1.00  0.00          {symbol:>2}\n"
        )
    };
    let text = line(1, " CA ", ' ', [0.0; 3], "")
        + &line(2, " OXT", 'A', [1.43, 0.0, 0.0], " O")
        + &line(3, " OXT", 'B', [1.40, 0.3, 0.0], " O")
        // Too far for a bond, but the file has one.
        + &line(4, "CL1 ", ' ', [-0.8, 2.3, 0.0], "CL")
        + "CONECT    1    4\nEND\n";
    let found = all("ligand.pdb", &text).unwrap();
    let own = found.molecule.unwrap();
    let mut labels = own.labels.clone();
    labels.sort();
    assert_eq!(labels, ["CA", "CL1", "OXT"]);
    assert_eq!(found.molecules[0].formula, "C Cl O");
    assert!(
        found.warnings[0].contains("alternate"),
        "{:?}",
        found.warnings
    );
}

#[test]
fn what_is_no_molecule_in_space_is_refused() {
    let flat = table(
        "flat",
        &["C", "C"],
        &[[0.0; 3], [1.5, 0.0, 0.0]],
        &[[1, 2, 1]],
    );
    let flat = flat.replacen("  made", "  made    12262600002D", 1);
    let cases = [
        ("flat.mol", flat.as_str(), "drawing (2D)"),
        ("query.xyz", "2\n\nR 0 0 0\nC 0 0 1\n", "“R” is no element"),
        ("short.xyz", "3\n\nC 0 0 0\nC 0 0 1\n", "fewer than 3 atoms"),
        (
            "far.xyz",
            "2\n\nC 0 0 0\nC 0 0 9\n",
            "no atoms that are bonded",
        ),
        ("model.dat", "", "is read from an .xyz"),
    ];
    for (name, text, reason) in cases {
        let error = all(name, text).unwrap_err();
        assert!(error.contains(reason), "{name}: {error}");
    }
}

/// The columns are the axes of the cell in Å, a along x.
fn axes([a, b, c, _, beta, _]: [f64; 6]) -> [[f64; 3]; 3] {
    // With α = γ = 90°: z is along c*.
    let (sine, cosine) = beta.to_radians().sin_cos();
    [[a, 0.0, 0.0], [0.0, b, 0.0], [c * cosine, 0.0, c * sine]]
}

/// Where the atoms of the body are, in Å.
fn stands(body: &Body, cell: [f64; 6]) -> Vec<[f64; 3]> {
    let axes = axes(cell);
    let centre = [0, 1, 2].map(|i| (0..3).map(|j| axes[j][i] * body.centre[j]).sum::<f64>());
    let [theta, phi, chi] = body.angles.map(|own| own.to_radians().sin_cos());
    let about_z = |(s, c): (f64, f64), [x, y, z]: [f64; 3]| [c * x - s * y, s * x + c * y, z];
    let about_y = |(s, c): (f64, f64), [x, y, z]: [f64; 3]| [c * x + s * z, y, c * z - s * x];
    let made = body.internal.cartesian().unwrap().into_iter();
    made.map(|own| about_z(phi, about_y(theta, about_z(chi, own))))
        .map(|own| [0, 1, 2].map(|i| centre[i] + own[i]))
        .collect()
}

const SKEW: [f64; 6] = [6.0, 7.0, 8.0, 90.0, 105.0, 90.0];

fn body_of(name: &str, text: &str, body: AskBody) -> Result<(Molecules, AsBody), String> {
    let mut found = asked(AskMolecule {
        file: write(name, text),
        body: Some(body),
        ..AskMolecule::default()
    })?;
    let body = found.body.take().unwrap();
    Ok((found, *body))
}

fn named(name: &str) -> AskBody {
    AskBody {
        name: name.to_owned(),
        ..AskBody::default()
    }
}

#[test]
fn a_body_stands_where_the_molecule_of_a_crystal_is() {
    let head = "data_a\n_cell_length_a 6\n_cell_length_b 7\n_cell_length_c 8\n\
                _cell_angle_alpha 90\n_cell_angle_beta 105\n_cell_angle_gamma 90\n\
                loop_\n_space_group_symop_operation_xyz\nx,y,z\n-x,-y,-z\n\
                loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
                _atom_site_fract_y\n_atom_site_fract_z\n";
    // Hydrogen peroxide, a pair of atoms and three on a line.
    let peroxide = [
        ("O1", [0.21, 0.22, 0.23]),
        ("O2", [0.42, 0.26, 0.31]),
        ("H1", [0.13, 0.31, 0.28]),
        ("H2", [0.50, 0.15, 0.35]),
    ];
    let pair = [("O1", [0.21, 0.22, 0.23]), ("O2", [0.21, 0.42, 0.23])];
    let line = [
        ("C1", [0.2, 0.2, 0.2]),
        ("O1", [0.2, 0.2, 0.34]),
        ("O2", [0.2, 0.2, 0.06]),
    ];
    for atoms in [&peroxide[..], &pair, &line] {
        let rows = (atoms.iter())
            .map(|(label, [x, y, z])| format!("{label} {} {x} {y} {z}\n", &label[..1]))
            .collect::<String>();
        let name = format!("stands{}.cif", atoms.len());
        let (_, made) = body_of(&name, &format!("{head}{rows}"), named("own")).unwrap();
        assert!(made.cif.is_none());
        let places = stands(&made.body, SKEW);
        let axes = axes(SKEW);
        for (label, x) in atoms {
            let row = (made.body.atoms.iter()).position(|own| own.as_deref() == Some(*label));
            let own = [0, 1, 2].map(|i| (0..3).map(|j| axes[j][i] * x[j]).sum::<f64>());
            let away = apart(places[row.unwrap()], own);
            assert!(away < 1.0e-9, "{label}: {away}");
        }
    }
    let half = "C1 C 0.5 0.61 0\nO1 O 0.69 0.69 0.02\n";
    let (found, made) = body_of("image.cif", &format!("{head}{half}"), named("own")).unwrap();
    assert_eq!(made.body.atoms.iter().flatten().count(), 2);
    assert_eq!(made.body.atoms.len(), 4);
    assert!(found.warnings.iter().any(|own| own.contains("C1_2")));
}

#[test]
fn a_body_goes_into_a_cell_with_a_cif_of_its_atoms() {
    let water = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n";
    let new = |cell, group: &str| AskBody {
        phase: Some("ice".into()),
        cell,
        group: Some(group.into()),
        ..named("water")
    };
    let (_, made) = body_of("ice.xyz", water, new(Some(SKEW), "P 21/c")).unwrap();
    assert!(made.input.contains("phase = \"ice\""), "{}", made.input);
    let cif = made.cif.unwrap();
    assert!(cif.contains("'-x,y+1/2,-z+1/2'"), "{cif}");
    let axes = axes(SKEW);
    let places = stands(&made.body, SKEW);
    let rows = cif.lines().filter(|own| own.starts_with('"'));
    assert_eq!(rows.clone().count(), 3);
    for (row, place) in rows.zip(places) {
        let x: Vec<f64> = (row.split(' ').skip(2).take(3))
            .map(|own| own.parse().unwrap())
            .collect();
        let own = [0, 1, 2].map(|i| (0..3).map(|j| axes[j][i] * x[j]).sum::<f64>());
        assert!(apart(place, own) < 1.0e-4, "{row}");
    }
    let refused = |own| body_of("ice.xyz", water, own).unwrap_err();
    assert!(refused(new(Some(SKEW), "P 4")).contains("symmetry of the group"));
    assert!(refused(new(None, "P 4")).contains("needs the cell"));
    assert!(refused(named("a/b")).contains("name"));
    let two = format!("{water}{water}");
    let two = body_of("two-ice.xyz", &two, named("a")).unwrap_err();
    assert!(two.contains("which"), "{two}");
}

const LIBRARY: &str = "rem a library
<water>
RESI WAT
DFIX 0.96 0.02 O1 H1 =
  9 9 9 9 9
FRAG 17 10 10 10 90 90 90
O1 1 0 0 0
H1 2 0.096 0 0
H2 2 -0.024 0.093 0 11.0 0.05
</water>
<carbonyl>
FRAG 17
CO1 -6 1 1 1
O 4 1 1 2.13
H1 1 0 0 0
H2 1 0 0 0
FEND
</carbonyl>
";

#[test]
fn fragments_of_a_library_are_molecules_by_name() {
    let found = all("library.txt", LIBRARY).unwrap();
    let names: Vec<&str> = found.molecules.iter().map(|own| &*own.name).collect();
    assert_eq!(names, ["water", "carbonyl"]);
    let of = |which: &str| {
        asked(AskMolecule {
            file: write("library.txt", LIBRARY),
            which: Some(which.to_owned()),
            ..AskMolecule::default()
        })
        .unwrap()
    };
    let water = of("water").molecule.unwrap();
    assert_eq!(water.labels, ["O1", "H1", "H2"]);
    let places = cartesian(&water.z_matrix);
    assert!((apart(places[0], places[1]) - 0.96).abs() < 1.0e-9);
    let carbonyl = of("carbonyl");
    assert_eq!(carbonyl.molecules[0].formula, "C O");
    assert!(carbonyl.warnings.iter().any(|own| own.contains("0 0 0")));
    // In a structure of SHELXL there is no name.
    let alone = "SFAC C O\nFRAG 21\nC1 1 1 1 1\nO1 2 1 1 2.13\nFEND\nC9 1 0.1 0.2 0.3\n";
    let found = all("alone.res", alone).unwrap();
    assert_eq!(
        (&*found.molecules[0].name, found.molecules[0].atoms),
        ("FRAG 21", 2)
    );
    for (name, text, reason) in [
        ("none.txt", "O1 1 0 0 0\n", "no fragment"),
        ("cell.txt", "FRAG 17 5 5 x\n", "line 1"),
        ("whose.fpdb", "", "not public"),
    ] {
        let refused = asked(AskMolecule {
            file: write(name, text),
            ..AskMolecule::default()
        });
        let refused = refused.unwrap_err();
        assert!(refused.contains(reason), "{refused}");
    }
}

#[test]
fn atoms_at_hand_make_a_molecule_without_a_file() {
    let axes = axes(SKEW);
    let given = |label: &str, x: [f64; 3], image| GivenMolecule {
        label: label.to_owned(),
        element: label[..1].to_owned(),
        place: [0, 1, 2].map(|i| (0..3).map(|j| axes[j][i] * x[j]).sum::<f64>()),
        image,
    };
    let own = AskFragment {
        atoms: vec![
            given("O1", [0.69, 0.69, 0.02], true),
            given("C1", [0.5, 0.61, 0.0], false),
            given("O1", [0.31, 0.69, -0.02], false),
            given("C1", [0.5, 0.39, 0.0], true),
        ],
        cell: Some(SKEW),
        first: Some("C1".into()),
        body: Some(named("own")),
        ..AskFragment::default()
    };
    let found = fragment(&own).unwrap();
    assert_eq!(found.molecule.labels[0], "C1");
    let mut images = found.molecule.images.clone();
    images.sort();
    assert_eq!(images, ["C1_2", "O1_2"]);
    assert_eq!(found.warnings.len(), 1, "{:?}", found.warnings);
    let body = found.body.unwrap().body;
    assert_eq!(body.atoms.iter().flatten().count(), 2);
    let places = stands(&body, SKEW);
    for (label, place) in found.molecule.labels.iter().zip(places) {
        let source = match label.as_str() {
            "O1_2" => 0,
            "C1" => 1,
            "O1" => 2,
            _ => 3,
        };
        assert!(apart(place, own.atoms[source].place) < 1.0e-9, "{label}");
    }

    let bonds = |bonds: &[[usize; 2]]| AskFragment {
        bonds: Some(bonds.to_vec()),
        ..own.clone()
    };
    // Either way round and twice is one bond.
    let chain = fragment(&bonds(&[[1, 0], [0, 1], [2, 1], [3, 0]])).unwrap();
    assert_eq!(chain.molecule.labels.len(), 4);
    assert_eq!(chain.molecule.torsions[0].about, ["C1", "O1_2"]);
    let refused = |own: &AskFragment| fragment(own).unwrap_err().to_string();
    assert!(refused(&bonds(&[[0, 1], [2, 3]])).contains("hang together"));
    assert!(refused(&bonds(&[[0, 4]])).contains("no bond"));
    assert!(refused(&bonds(&[[1, 1]])).contains("no bond"));
    let mut twice = own.clone();
    twice.atoms[0].image = false;
    assert!(refused(&twice).contains("two atoms have the label O1"));
    twice.atoms.truncate(1);
    assert!(refused(&twice).contains("no molecule"));
}
