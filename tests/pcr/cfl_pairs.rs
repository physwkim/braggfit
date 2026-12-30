//! Refinements against G(r) that a crystal file asks for.

use braggfit::pcr::{Conversion, asks_for_pairs, convert_pairs};

const SALT: &str = "Cell 5 5 5 90 90 90\nSpgr P m -3 m\nAtom Cs1 Cs+1 0 0 0 0.8 1.0\n\
                    Atom Cl1 Cl-1 0.5 0.5 0.5 1.6 1.0\n";
const PLATE: &str = "Cell 4 4 6 90 90 90\nSpgr P 4/m m m\nAtom Zr Zr 0 0 0 0.4 1.0\n\
                     Atom O1 O 0 0 0.3 0.8 1.0\nAtom O2 O 0.5 0.5 0.2 0.8 1.0\n";
const HEAD: &str = "PDF_RANGE 1.5 0.01 20\nPDFGETFILE a.gr\nPDFFORMAT ASCII\n";

fn made(text: &str) -> Result<Conversion, String> {
    assert!(asks_for_pairs(text));
    let beside = |name: &str| match name {
        "a.gr" => Some("# r G\nof 2 atoms\n1.0 0.5 0.1\n1.1 0.6 0.2\n".to_owned()),
        "four.gr" => Some("1.0 0.5 0 0.1\n1.1 0.6 0 0.2\n".to_owned()),
        "near.txt" => Some(
            "DFIX 1.80 0.02 Zr O1\nTFIX 10 1 Zr O1 O2 O1\nTFIX 180 2 Zr O1 O2 O1_1.655\n"
                .to_owned(),
        ),
        _ => None,
    };
    convert_pairs("one", text, &beside).map_err(|issue| issue.to_string())
}

fn file<'a>(made: &'a Conversion, name: &str) -> &'a str {
    let own = made.files.iter().find(|own| own.0 == name);
    &own.unwrap_or_else(|| panic!("no {name}")).1
}

fn project(made: &Conversion) -> toml::Table {
    file(made, "project.toml").parse().unwrap()
}

fn told(made: &Conversion, words: &str) -> bool {
    made.notes
        .iter()
        .any(|note| note.to_string().contains(words))
}

fn one(pattern: &str, phase: &str) -> String {
    format!("PATTERN_1 1.0\n{HEAD}{pattern}PHASE_1 1.0\n{phase}")
}

fn value(p: &toml::Table, name: &str) -> f64 {
    let own = &p["parameters"][name];
    let own = own.get("value").unwrap_or(own);
    own.as_float().unwrap_or_else(|| panic!("{name}: {own}"))
}

fn is_free(p: &toml::Table, name: &str) -> bool {
    let own = p["parameters"].get(name).and_then(|own| own.get("refine"));
    own.and_then(toml::Value::as_bool) == Some(true)
}

fn tie<'a>(p: &'a toml::Table, name: &str) -> &'a str {
    p["parameters"][name]["tie"].as_str().unwrap()
}

#[test]
fn a_crystal_alone_is_no_refinement() {
    assert!(!asks_for_pairs(SALT));
}

#[test]
fn one_pattern_and_one_phase_go_over_with_what_is_free() {
    let text = one(
        "QMAX 22\nJOBTYPE N\nSCALE_FACTOR 0.9\nDAMP 0.02\nBROAD 0.01\ngvary scalef qdamp\n",
        &format!("TITLE salt\n{SALT}DELTAS 1.2 0.3\ngvary cell delta1\nvary biso Cl1\n"),
    );
    let made = made(&text).unwrap();
    let p = project(&made);
    assert_eq!(p["data"]["min"].as_float(), Some(1.5));
    assert_eq!(p["data"]["max"].as_float(), Some(20.0));
    let pairs = &p["data"]["pair_distribution"];
    assert_eq!(pairs["qmax"].as_float(), Some(22.0));
    assert_eq!(p["instrument"]["radiation"].as_str(), Some("neutron"));
    for (name, is, frees) in [
        ("salt/scale", 0.9, true),
        ("pattern/qdamp", 0.02, true),
        ("pattern/qbroad", 0.01, false),
        ("salt/delta1", 1.2, true),
        ("salt/delta2", 0.3, false),
    ] {
        assert_eq!(value(&p, name), is, "{name}");
        assert_eq!(is_free(&p, name), frees, "{name}");
    }
    assert!(is_free(&p, "salt/a") && is_free(&p, "salt/Cl1/uiso"));
    assert!(!is_free(&p, "salt/Cs1/uiso"));
    // Ions weigh as their atoms do.
    let cif = file(&made, "salt.cif");
    assert!(cif.contains("Cs1 Cs 0.0") && !cif.contains("+1"), "{cif}");
}

#[test]
fn the_format_says_where_the_esd_stands() {
    let points = |format: &str, name: &str| {
        let text = one("", SALT).replace("ASCII", format).replace("a.gr", name);
        file(&made(&text).unwrap(), "data.gr").to_owned()
    };
    assert_eq!(points("ASCII", "a.gr"), "1.0 0.5 0.1\n1.1 0.6 0.2\n");
    assert_eq!(points("PDFGUI", "four.gr"), "1.0 0.5 0.1\n1.1 0.6 0.2\n");
    assert_eq!(points("PDFGUI", "a.gr"), "1.0 0.5\n1.1 0.6\n");
}

#[test]
fn later_lines_overrule_earlier_ones() {
    let freed = |lines: &str| {
        let p = project(&made(&one("", &format!("{PLATE}{lines}"))).unwrap());
        ["one/O1/z", "one/O2/z"].map(|name| is_free(&p, name))
    };
    assert_eq!(freed("vary xyz\n"), [true, true]);
    assert_eq!(freed("vary xyz\nfix z_O1\n"), [false, true]);
    assert_eq!(freed("fix z_O1\nvary xyz\n"), [true, true]);
    assert_eq!(freed("vary z_O2\n"), [false, true]);
}

#[test]
fn equal_atoms_share_each_coordinate_by_itself() {
    let phase = "Cell 5 6 7 80 90 100\nSpgr P 1\nAtom O1 O 0.1 0.2 0.3 0.8 1.0\n\
                 Atom O2 O 0.1 0.2 0.3 0.8 1.0\nequal xyz O1 O2\n";
    let p = project(&made(&one("", phase)).unwrap());
    let own = p["parameters"].as_table().unwrap();
    let tied = own.iter().filter(|(_, own)| own.get("tie").is_some());
    let tied: Vec<_> = tied
        .map(|(name, own)| (&**name, own["tie"].as_str().unwrap()))
        .collect();
    for (n, (name, to)) in ["x", "y", "z"].iter().zip(&tied) {
        assert!(
            name.ends_with(&format!("/O2/{n}")) && to.ends_with(&format!("/O1/{n}")),
            "{tied:?}"
        );
    }
    assert_eq!(tied.len(), 3);
}

#[test]
fn equal_values_follow_the_first() {
    let made = made(&one(
        "",
        &format!("{PLATE}vary biso\nequal B_O1 B_O2\nvary x_Zr\n"),
    ));
    let made = made.unwrap();
    let p = project(&made);
    assert!(is_free(&p, "one/O1/uiso") && is_free(&p, "one/Zr/uiso"));
    assert_eq!(tie(&p, "one/O2/uiso"), "one/O1/uiso");
    assert!(told(&made, "held by the symmetry"));
}

#[test]
fn patterns_share_the_phases_and_their_fractions() {
    let text = |scale: &str, fraction: &str| {
        format!(
            "PATTERN_1 0.7\n{HEAD}SCALE_FACTOR 2\n{scale}PATTERN_2 0.3\n{HEAD}JOBTYPE N\n\
             SCALE_FACTOR 4\n{scale}PHASE_1 1\nTITLE salt\n{SALT}DELTAS 1 0\n{fraction}\
             PHASE_2 3\nTITLE plate\n{PLATE}"
        )
    };
    let made = |scale: &str, fraction: &str| made(&text(scale, fraction)).unwrap();
    let both = made("gvary scalef\n", "gvary xfract\n");
    let p = project(&both);
    assert_eq!(p["pattern"][0]["weight"].as_float(), Some(0.7));
    assert_eq!(
        p["pattern"][1]["instrument"]["radiation"].as_str(),
        Some("neutron")
    );
    assert_eq!(value(&p, "p1/salt/scale"), 0.5);
    assert_eq!(value(&p, "p1/plate/scale"), 1.5);
    assert_eq!(value(&p, "p2/plate/scale"), 3.0);
    for name in ["p1/salt/scale", "p1/plate/scale", "p2/plate/scale"] {
        assert!(is_free(&p, name), "{name}");
    }
    assert_eq!(
        tie(&p, "p2/salt/scale"),
        "{p1/salt/scale} * {p2/plate/scale} / {p1/plate/scale}"
    );
    assert_eq!(tie(&p, "p2/salt/delta1"), "p1/salt/delta1");
    assert!(told(&both, "a second phase"));

    let p = project(&made("gvary scalef\n", ""));
    assert!(is_free(&p, "p2/plate/scale"));
    assert_eq!(
        tie(&p, "p2/salt/scale"),
        "0.3333333333333333 * ({p2/plate/scale})"
    );

    let p = project(&made("", "gvary xfract\n"));
    assert!(is_free(&p, "p1/salt/scale"));
    assert_eq!(tie(&p, "p1/plate/scale"), "2.0 - {p1/salt/scale}");
}

#[test]
fn spheres_have_the_mean_of_their_distribution() {
    let sized = |line: &str| made(&one("", &format!("{SALT}{line}\ngvary size\n")));
    let p = project(&sized("SPHSIZE 4 10").unwrap());
    let sphere = &p["data"]["pair_distribution"]["diameters"]["one"];
    assert_eq!(sphere["mean"].as_float(), Some(50.0));
    assert_eq!(sphere["degree"].as_integer(), Some(4));
    assert!(is_free(&p, "one/diameter"));
    assert!(told(&sized("SPHSIZE 5 10").unwrap(), "other sign"));
    assert!(told(&sized("SPHSIZE 0 10").unwrap(), "the phase has none"));
    assert!(sized("SPHSIZE 2 10").is_err());
}

#[test]
fn near_pairs_are_sharpened_by_a_factor_or_an_exponent() {
    let sharp = |lines: &str| made(&one("", &format!("{PLATE}{lines}gvary sharpf\n")));
    let factor = sharp("SHARPF 0.7\nMODEL_SHARPF Factor All_Dist\n").unwrap();
    let p = project(&factor);
    assert_eq!(value(&p, "one/ratio"), 0.7);
    let pairs = &p["data"]["pair_distribution"];
    assert_eq!(pairs["molecules"]["one"].as_str(), Some("all"));
    assert!(!told(&factor, "one half"));

    let exponent = "SHARPF 0.7\nMODEL_SHARPF Exponent Restr_Dist\n";
    let made = sharp(&format!("RESTR_FILE near.txt\n{exponent}")).unwrap();
    let p = project(&made);
    assert!(is_free(&p, "one/sharpening"));
    let pairs = &p["data"]["pair_distribution"];
    assert_eq!(pairs["exponential"].as_bool(), Some(true));
    assert_eq!(pairs["molecules"]["one"].to_string(), "[[\"Zr\", \"O1\"]]");
    assert!(told(&made, "one half") && told(&made, "TFIX"));
    assert_eq!(p["restraint"][0]["target"].as_float(), Some(1.8));
    // The turn that is not a half one stays out.
    let restraints = p["restraint"].as_array().unwrap();
    let torsions: Vec<_> = restraints
        .iter()
        .filter_map(|own| own.get("torsion"))
        .collect();
    assert_eq!(torsions.len(), 1);
    assert_eq!(
        torsions[0].as_array().unwrap()[3].as_str(),
        Some("O1 x+1,y,z")
    );

    assert!(sharp(exponent).is_err());
    assert!(sharp("SHARPF 0.7\nMODEL_SHARPF Factor Some_Dist\n").is_err());
}

/// The nearest two atoms, Zr and O1, are 1.8 Å apart.
#[test]
fn a_shortest_pair_without_a_width_is_named() {
    let with = |delta: &str| made(&one("", &format!("{PLATE}DELTAS {delta} 0\n"))).unwrap();
    assert!(told(&with("1.8"), "1.800"));
    assert!(!told(&with("1.5"), "no width"));
}

#[test]
fn a_larger_cell_is_left_out() {
    let whole = one("", SALT);
    let larger = made(&whole.replace("Spgr", "SUPCEL 2 1 1\nSpgr")).unwrap();
    assert!(told(&larger, "SUPCEL"));
    assert_eq!(project(&larger), project(&made(&whole).unwrap()));
}

#[test]
fn what_has_no_counterpart_is_refused_with_its_reason() {
    let whole = one("", SALT);
    for (from, to, reason) in [
        ("PDFGETFILE a.gr\n", "", "PDFGETFILE"),
        ("a.gr", "b.gr", "not beside"),
        ("ASCII", "OTHER", "not known"),
        ("PDFFORMAT", "JOBTYPE Electrons\nPDFFORMAT", "not known"),
        ("PHASE_1 1.0", "PHASE_1 0", "above 0"),
        ("Spgr", "vary q_Cs1\nSpgr", "no parameter"),
        ("Spgr", "gvary scalef\nSpgr", "not known"),
    ] {
        assert!(whole.contains(from));
        let refusal = made(&whole.replace(from, to)).err();
        let refusal = refusal.unwrap_or_else(|| panic!("{to} is taken"));
        assert!(refusal.contains(reason), "{to}: {refusal}");
    }
}
