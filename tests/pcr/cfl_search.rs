//! Searches that a crystal file asks for.

use braggfit::pcr::{Conversion, asks_for_search, convert_search};

const CRYSTAL: &str = "Title made up\nCell 6 7 8 90 90 90\nSpgr P n m a\n\
                       Atom Ni Ni 0 0 0 0.4 0.5\nAtom P P 0.1 0.25 0.4 0.4 0.5\n\
                       Atom O1 O 0.2 0.25 0.6 0.8 0.5\nAtom O2 O 0.3 0.05 0.3 0.8 1.0\n";
const LIST: &str = "! h k l F s\n1 0 1 20.5 0.1\n0 2 0 -1 0\n2 0 0 31.25 0.2\n5 5 5 4.0 0.1\n";

fn made(rest: &str) -> Result<Conversion, String> {
    let text = format!("{CRYSTAL}{rest}");
    assert!(asks_for_search(&text));
    let beside = |name: &str| match name {
        "a.hkl" => Some(LIST.to_owned()),
        "c.hkl" => Some("5 5 5 4.0 0.1\n1 0 1 20.5 0.1\n".to_owned()),
        "a.spr" => Some("points\n".to_owned()),
        "more.txt" => Some("DFIX 1.52 0.02 P O2\n".to_owned()),
        _ => None,
    };
    convert_search("one", &text, &beside).map_err(|issue| issue.to_string())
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

const DATA: &str = "HKL-OBS a.hkl\nWAVE 1.5\nRADIATION Neutrons\nVary xyz 0 1 0 1\n";

#[test]
fn a_crystal_alone_asks_for_no_search() {
    assert!(!asks_for_search(CRYSTAL));
}

#[test]
fn the_cost_says_what_the_list_holds() {
    for (cost, head) in [
        ("Fobs-Fcal 1.0", "1.5 1 0"),
        ("F2obs-F2cal 1.0", "1.5 0 0"),
        ("FoFc-Powder 1.0", "1.5 0 1"),
    ] {
        let made = made(&format!("{DATA}OPTIMIZE {cost}\nMIN-DSPACING 1.5\n")).unwrap();
        let list: Vec<&str> = file(&made, "one.int").lines().collect();
        assert_eq!(list[2], head);
        // The one below the least d is gone.
        assert_eq!(list.len(), 6, "{list:?}");
        assert!(list[4].contains("-1.0"), "{list:?}");
        let text = file(&made, "one.cfl");
        assert!(text.contains("Atom O2") && !text.contains("WAVE"), "{text}");
    }
}

#[test]
fn what_stays_and_what_is_tied() {
    let rest = format!("{DATA}Optimize Fobs-Fcal 1\nFix y_O2 x_P\nEqual z_P z_O1 1.5\n");
    let project = project(&made(&rest).unwrap());
    let fixed = project["search"]["fixed"].as_array().unwrap();
    let fixed: Vec<&str> = fixed.iter().map(|own| own.as_str().unwrap()).collect();
    assert_eq!(fixed, ["one/O2/y", "one/P/x"]);
    let tie = project["parameters"]["one/O1/z"]["tie"].as_str().unwrap();
    assert_eq!(tie, "1.5 * {one/P/z}");
}

#[test]
fn windows_and_limits_become_limits() {
    let data = DATA.replace("Vary xyz 0 1 0 1", "Vary xyz P O2 0 1\nVary x_O1 0.1 0.3");
    let rest = format!("{data}Optimize Fobs-Fcal 1\nRef_Within 0.6\n");
    let project = project(&made(&rest).unwrap());
    let limits = project["search"]["limits"].as_table().unwrap();
    let of = |name: &str| {
        let own = limits[name].as_array().unwrap();
        [0, 1].map(|place| own[place].as_float().unwrap())
    };
    assert_eq!(of("one/P/x"), [0.0, 0.2]);
    assert_eq!(of("one/O2/z"), [0.225, 0.375]);
    assert_eq!(of("one/O1/x"), [0.1, 0.3]);
    assert!(!limits.contains_key("one/P/y"));
    let fixed = project["search"]["fixed"].as_array().unwrap();
    assert_eq!(fixed.len(), 1);
    assert_eq!(fixed[0].as_str(), Some("one/O1/z"));
}

#[test]
fn distances_and_least_distances_become_contacts() {
    let rest = format!(
        "{DATA}Optimize Fobs-Fcal 1 dis-restr 1 Anti_Bump 1\nRestr_File more.txt\n\
         DFIX 1.5 0 P O1\nDFIX 1.48 0.02 P O2\nDamin O O 2.4 6\n"
    );
    let made = made(&rest).unwrap();
    let project = project(&made);
    let contacts = project["search"]["contacts"].as_array().unwrap();
    assert_eq!(contacts.len(), 5);
    let near = contacts[1]["nearest"].as_table().unwrap();
    assert_eq!(near["number"].as_integer(), Some(2));
    assert_eq!(near["distance"].as_float(), Some(1.5));
    assert_eq!(near["sigma"].as_float(), Some(0.05));
    assert_eq!(contacts[4]["apart"]["least"].as_float(), Some(2.4));

    let rest = rest.replace(" dis-restr 1 Anti_Bump 1", " beauty 1");
    let made = self::made(&rest).unwrap();
    assert!(!file(&made, "project.toml").contains("contacts"));
    assert!(told(&made, "beauty: no such cost"));
    assert!(told(&made, "DFIX: no cost asks") && told(&made, "Damin: no cost asks"));
}

fn contacts(made: &Conversion) -> Vec<toml::Table> {
    let search = project(made)["search"].clone();
    let own = search.get("contacts").and_then(toml::Value::as_array);
    let own = own.into_iter().flatten();
    own.map(|own| own.as_table().unwrap().clone()).collect()
}

#[test]
fn angles_become_contacts_and_torsions_that_have_no_sign() {
    let rest = format!(
        "{DATA}Optimize Fobs-Fcal 1 Ang-restr 2 Tor-restr 1\nAFIX 109.5 0.1 O1 P O2_3.555\n\
         TFIX 180 5 Ni O1 P O2\nTFIX 60 5 Ni O2 P O1\n"
    );
    let made = made(&rest).unwrap();
    let contacts = contacts(&made);
    assert_eq!(contacts.len(), 2);
    let angle = &contacts[0]["angle"];
    assert_eq!(angle["atoms"].as_array().unwrap()[2].as_str(), Some("O2"));
    assert_eq!(angle["angle"].as_float(), Some(109.5));
    assert_eq!(angle["sigma"].as_float(), Some(2.0));
    let torsion = &contacts[1]["torsion"];
    assert_eq!(torsion["torsion"].as_float(), Some(180.0));
    assert_eq!(torsion["sigma"].as_float(), Some(5.0));
    assert!(told(&made, "which way round is positive"));
    let weights = &project(&made)["search"]["options"]["weights"];
    assert_eq!(weights["angle"].as_float(), Some(1.0));
    assert_eq!(weights["torsion"].as_float(), Some(0.5));

    let rest = rest.replace(" Ang-restr 2 Tor-restr 1", "");
    let made = self::made(&rest).unwrap();
    assert!(self::contacts(&made).is_empty());
    assert!(told(&made, "AFIX: no cost asks") && told(&made, "TFIX: no cost asks"));
}

/// With a table of made-up parameters beside it, if wanted.
fn charged(rest: &str, has_table: bool) -> Result<Conversion, String> {
    let beside = |name: &str| match name {
        "a.hkl" => Some(LIST.to_owned()),
        "bvparm.cif" if has_table => Some("data_made_up\n".to_owned()),
        _ => None,
    };
    let text = format!("{CRYSTAL}{DATA}{rest}");
    convert_search("one", &text, &beside).map_err(|issue| issue.to_string())
}

#[test]
fn charges_say_who_is_a_neighbour_and_what_a_sum_should_be() {
    let rest = "Charges Ni 2 P 5 O -2\nCoordination 6 4\n\
                Optimize FoFc-Powder 0.8 bvs_coulomb 0.1 0.2 COORDINATION 0.4\n";
    let made = charged(rest, true).unwrap();
    let own = contacts(&made);
    assert_eq!(own.len(), 4);
    let nickel = &own[0]["coordination"];
    assert_eq!(nickel["atom"].as_str(), Some("Ni"));
    assert_eq!(nickel["to"].as_array().unwrap().len(), 2);
    assert_eq!(nickel["number"].as_float(), Some(6.0));
    let valences = &own[2]["valences"];
    assert_eq!(valences["charges"]["O2"].as_integer(), Some(-2));
    assert_eq!(valences["table"].as_str(), Some("bvparm.cif"));
    assert_eq!(file(&made, "bvparm.cif"), "data_made_up\n");
    let weights = &project(&made)["search"]["options"]["weights"];
    assert_eq!(weights["valences"].as_float(), Some(0.25));
    assert_eq!(weights["repulsion"].as_float(), Some(0.5));
    assert_eq!(own[3]["repulsion"]["charges"]["P"].as_integer(), Some(5));
    assert!(told(
        &made,
        "the Coulomb part of bvs_coulomb: ions of like charge"
    ));

    let made = charged(rest, false).unwrap();
    assert_eq!(contacts(&made).len(), 3);
    assert!(told(&made, "with the table of the IUCr as bvparm.cif"));

    let made = charged(&rest.replace("Charges Ni 2 P 5 O -2\n", ""), true).unwrap();
    assert!(contacts(&made).is_empty());
    assert!(told(&made, "not every atom has a charge") && told(&made, "Ni, P: left out"));
    let error = charged(&rest.replace("6 4", "6 4 1 1 1"), true)
        .err()
        .unwrap();
    assert!(error.contains("more numbers than atoms"));
}

#[test]
fn the_charge_of_an_atom_is_that_of_its_line() {
    let text = CRYSTAL
        .replace("Atom Ni Ni 0 0 0 0.4 0.5", "Atom Ni NI+2 0 0 0 0.4 0.5")
        .replace("0.4 0.4 0.5\n", "0.4 0.4 0.5 0 5\n")
        .replace("0.8 0.5\n", "0.8 0.5 0.0 -2.0\n")
        .replace("Atom O2 O ", "Atom O2 O-2 ");
    let text = format!("{text}{DATA}Coordination 6 0 3\nOptimize Fobs-Fcal 1 coordination 1\n");
    let beside = |_: &str| Some(LIST.to_owned());
    let made = convert_search("one", &text, &beside).unwrap();
    let own = contacts(&made);
    assert_eq!(own.len(), 2);
    let to = |place: usize| own[place]["coordination"]["to"].as_array().unwrap().clone();
    assert_eq!(to(0), [toml::Value::from("O1"), "O2".into()]);
    assert_eq!(to(1), [toml::Value::from("Ni"), "P".into()]);
}

#[test]
fn settings_of_the_annealing() {
    let rest = format!(
        "{DATA}Optimize Fobs-Fcal 1\nAlgor_T 0 6 120 0 10\nTemParM 3 0.9 80\nSeedVAL 7\n\
         InitCON RAN\nQuark 3\n"
    );
    let made = made(&rest).unwrap();
    let options = project(&made)["search"]["options"].clone();
    assert_eq!(options["runs"].as_integer(), Some(6));
    assert_eq!(options["cycles"].as_integer(), Some(120));
    assert_eq!(options["cooling"].as_float(), Some(0.9));
    assert!(options.get("temperatures").is_none());
    assert_eq!(options["seed"].as_integer(), Some(7));
    assert!(told(&made, "not known and passed over") && told(&made, "every run starts at random"));
}

const MOLECULE: &str = "PHASE_ring 1\nCELL 9 10 11 90 90 90\nSPGR P 21 21 21\n\
     Atom Ni Ni 0.1 0.2 0.3 0.5 1.0\nMOLEX_mol Z 1\n0.31 0.12 0.27 40 60 120 P ISO\n\
     C1 C 0 0 0 0 0 0 0.5 1.0\nC2 C 1.4 0 0 1 0 0 0.5 1.0\nC3 C 1.5 110 0 2 1 0 0.5 1.0\n\
     N4 N 1.2 100 -70 3 2 1 0.5 1.0\nEND_MOLEX_mol\nEND_PHASE_ring\n";

fn molecule(commands: &str) -> Conversion {
    let text = format!(
        "{MOLECULE}COMMANDS\nPHASE_ring\n{commands}END_PHASE_ring\nEND_COMMANDS\nGLOPSANN\n\
         HKL-OBS a.hkl\nRADIATION X-rays\nOPTIMIZE Fobs-Fcal 1\nEND_GLOPSANN\n"
    );
    convert_search("one", &text, &|_| Some(LIST.to_owned())).unwrap()
}

#[test]
fn a_molecule_moves_as_a_body() {
    let made = molecule(
        "VARY CENTRE MOL1\nVARY THETA PHI CHI MOL1\nVARY TORSION_MOL1 N4\nVARY DIST_MOL1 C3\n\
         LIMITS TORSION_N4_MOL1 -80 -50\nLIMITS THETA_MOL1 30 50\n",
    );
    let project = project(&made);
    assert_eq!(project["instrument"]["wavelength"].as_float(), Some(1.5406));
    let search = &project["search"];
    let limits = search["limits"].as_table().unwrap();
    let of = |end: &str| {
        let own = limits.iter().find(|own| own.0.ends_with(end));
        let own = own.unwrap_or_else(|| panic!("{limits:?}")).1;
        [0, 1].map(|place| own[place].as_float().unwrap())
    };
    // Torsions count the other way round here; Theta there turns about z, which is phi here.
    assert_eq!(of("/N4/torsion"), [50.0, 80.0]);
    assert_eq!(of("/phi"), [30.0, 50.0]);
    assert_eq!(limits.len(), 2);
    assert!(told(&made, "searched only between limits"));
    let fixed = search["fixed"].as_array().unwrap();
    assert_eq!(fixed.len(), 3, "{fixed:?}");
    let text = file(&made, "ring.cfl");
    assert!(text.contains("END_MOLEX_mol\nEND_PHASE_ring"), "{text}");
}

#[test]
fn refusals_say_what_is_missing() {
    for (rest, words) in [
        (
            "OPTIMIZE dis-restr 1\nVary xyz 0 1\n",
            "goes by intensities",
        ),
        (
            "HKL-OBS b.hkl\nOPTIMIZE Fobs-Fcal 1\nVary xyz 0 1\n",
            "b.hkl is not beside",
        ),
        (
            "HKL-OBS a.hkl\nOPTIMIZE Fobs-Fcal 1\n",
            "nothing would move",
        ),
        (
            "HKL-OBS a.hkl\nOPTIMIZE Fobs-Fcal 1\nVary x_Zn 0 1\n",
            "x_Zn",
        ),
        (
            "HKL-OBS a.hkl\nOPTIMIZE Powder_Profile 1\nVary xyz 0 1\n",
            "compared with",
        ),
        (
            "HKL-OBS c.hkl\nPROFILE-OBS a.spr\nMIN-DSPACING 1.5\nOPTIMIZE Powder_Profile 1\n\
             Vary xyz 0 1\n",
            "count them by their place",
        ),
    ] {
        let said = made(rest).unwrap_err();
        assert!(said.contains(words), "{said}");
    }
}

#[test]
fn a_search_by_electrons_has_their_amplitudes() {
    let made = made(
        "HKL-OBS a.hkl\nRADIATION Electrons\nWAVE 0.0197\nOPTIMIZE Fobs-Fcal 1\nVary xyz 0 1\n",
    );
    let project = project(&made.unwrap());
    let instrument = &project["instrument"];
    assert_eq!(instrument["radiation"].as_str(), Some("electron"));
    assert_eq!(instrument["wavelength"].as_float(), Some(0.0197));
}
