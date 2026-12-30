//! A phase in a subgroup of its symmetry is the same crystal, with more that can be refined.

use std::sync::Arc;

use braggfit::engine::{
    Experiment, Formula, FourierMoment, Image, Line, Magnetic, MagneticAtom, MagneticFormFactor,
    Member, Moments, Phase, Quantity, RadialTerm, Radiation, Restraint, Sampling, Setup, State,
};
use braggfit::io::Pattern;
use braggfit::project::{
    Command, End, LowerSymmetry, Method, Project, Reply, Snapshot, structures,
};

const FREE: State = State::Free {
    min: None,
    max: None,
};

const NAMES: &str = "loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
";

fn cif(cell: [f64; 6], symbol: &str, sites: &str) -> String {
    let mut text = "data_g\n".to_owned();
    let names = [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ];
    for (name, value) in names.iter().zip(cell) {
        text.push_str(&format!("_cell_{name} {value}\n"));
    }
    format!("{text}_space_group_name_H-M_alt '{symbol}'\n{NAMES}{sites}")
}

fn perovskite() -> String {
    let aniso = "loop_
_atom_site_aniso_label
_atom_site_aniso_U_11
_atom_site_aniso_U_22
_atom_site_aniso_U_33
_atom_site_aniso_U_23
_atom_site_aniso_U_13
_atom_site_aniso_U_12
O 0.02 0.02 0.006 0 0 0
";
    let sites = "Ba Ba2+ 0 0 0 1 0.005\nTi Ti4+ 0.5 0.5 0.5 1 0.004\nO O2- 0.5 0.5 0 1 0.015\n";
    let cell = [4.0, 4.0, 4.0, 90.0, 90.0, 90.0];
    cif(cell, "P m -3 m", sites) + aniso
}

fn monoclinic() -> String {
    let sites = "Fe Fe3+ 0.1234 0.2345 0.3456 0.9 0.01\nO1 O2- 0.62 0.13 0.81 1 0.015\n\
                 O2 O2- 0 0 0.5 1 0.02\n";
    cif([7.1, 8.3, 9.7, 90.0, 101.3, 90.0], "P 1 21/n 1", sites)
}

fn rutile() -> String {
    let sites = "Mn Mn2+ 0 0 0 1 0.005\nF F- 0.305 0.305 0 1 0.01\n";
    cif([4.87, 4.87, 3.31, 90.0, 90.0, 90.0], "P 42/m n m", sites)
}

fn setup(cif: &str, magnetic: Option<Magnetic>) -> Setup {
    let mut phase = Phase::from_cif_text("g", Arc::from(cif)).unwrap();
    phase.magnetic = magnetic;
    let two_theta: Vec<f64> = (0..2500).map(|i| 10.0 + 0.04 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.5)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 20,
        terms: Vec::new(),
    }
}

fn project(cif: &str, magnetic: Option<Magnetic>) -> Project {
    let project = Project::new(setup(cif, magnetic)).unwrap();
    set(&project, "g/scale", 3.0);
    project
}

fn set(project: &Project, name: &str, value: f64) {
    let name = name.to_owned();
    project.execute(Command::Set { name, value }).unwrap();
}

fn state(project: &Project, name: &str, state: State) {
    let name = name.to_owned();
    project.execute(Command::SetState { name, state }).unwrap();
}

fn tied(text: &str) -> State {
    State::Tied(Formula::parse(text).unwrap())
}

fn is_free(project: &Project, name: &str) -> bool {
    matches!(project.snapshot().params[name].state, State::Free { .. })
}

fn patterns(project: &Project) -> Vec<Vec<f64>> {
    let reply = project
        .execute(Command::Calculate { revision: None })
        .unwrap();
    let Reply::Calculated { patterns: all, .. } = reply else {
        panic!("the reply to this request");
    };
    all.into_iter().map(|own| own.calculated).collect()
}

fn off(before: &[Vec<f64>], after: &[Vec<f64>]) -> f64 {
    let one = |(a, b): (&Vec<f64>, &Vec<f64>)| {
        let highest = a.iter().copied().fold(0.0, f64::max);
        let pairs = a.iter().zip(b).map(|(a, b)| (a - b).abs());
        pairs.fold(0.0, f64::max) / highest
    };
    before.iter().zip(after).map(one).fold(0.0, f64::max)
}

fn asked(operations: &[&str]) -> Command {
    Command::LowerSymmetry(Box::new(LowerSymmetry {
        phase: "g".into(),
        operations: operations.iter().map(|own| (*own).to_owned()).collect(),
    }))
}

#[track_caller]
fn lower(project: &Project, operations: &[&str]) {
    let before = patterns(project);
    project.execute(asked(operations)).unwrap();
    let off = off(&before, &patterns(project));
    assert!(off < 1.0e-9, "{off:e}");
}

#[track_caller]
fn refused(project: &Project, operations: &[&str], reason: &str) {
    let before = project.snapshot().revision;
    let error = project.execute(asked(operations)).err().unwrap();
    assert!(error.to_string().contains(reason), "{error}");
    assert_eq!(project.snapshot().revision, before);
}

fn phase(snapshot: &Snapshot) -> Phase {
    structures(snapshot).unwrap()[0].1[0].clone()
}

fn labels(project: &Project) -> Vec<String> {
    let sites = phase(&project.snapshot()).sites().into_iter();
    sites.map(|own| own.label).collect()
}

const TETRAGONAL: [&str; 3] = ["-y,x,z", "-x,y,z", "x,y,-z"];

#[test]
fn a_cube_becomes_a_tetragonal_cell() {
    let own = project(&perovskite(), None);
    for name in ["g/a", "g/Ti/uiso", "g/O/u33"] {
        state(&own, name, FREE);
    }
    lower(&own, &TETRAGONAL);
    assert_eq!(labels(&own), ["Ba", "Ti", "O_1", "O_2"]);
    let now = own.snapshot();
    assert_eq!(now.params["g/c"].value, 4.0);
    assert!(!now.params.contains_key("g/b"));
    for name in ["g/a", "g/c", "g/Ti/uiso", "g/O_1/u33"] {
        assert!(is_free(&own, name), "{name}");
    }
    // O_1 is above the face across c, so that its short axis is c, and O_2 has it along a or b.
    let short = |name: &str| (now.params[name].value - 0.006).abs() < 1.0e-9;
    assert!(short("g/O_1/u33") && !short("g/O_1/u11"));
    let second = ["g/O_2/u11", "g/O_2/u22"].map(short);
    assert!(second[0] != second[1] && !short("g/O_2/u33"));
    let along = if second[0] { "g/O_2/u11" } else { "g/O_2/u22" };
    assert!(is_free(&own, along) && !is_free(&own, "g/O_2/u33"));

    set(&own, "g/c", 4.05);
    let cell = phase(&own.snapshot()).cell();
    assert_eq!(cell[..3], [4.0, 4.0, 4.05]);
}

/// Without the mirror across c, z of the titanium is a number to be refined.
#[test]
fn what_the_symmetry_held_stays_fixed_at_first() {
    let own = project(&perovskite(), None);
    lower(&own, &TETRAGONAL[..2]);
    let now = own.snapshot();
    assert_eq!(now.params["g/Ti/z"].value, 0.5);
    assert!(matches!(now.params["g/Ti/z"].state, State::Fixed));
    let note = now.notes().join("\n");
    assert!(note.contains("g/Ti/z") && !note.contains("g/c"), "{note}");
    let before = patterns(&own);
    set(&own, "g/Ti/z", 0.52);
    assert!(off(&before, &patterns(&own)) > 1.0e-3);
}

fn place(phase: &Phase, image: &Image) -> [f64; 3] {
    let sites = phase.sites();
    let site = sites.iter().find(|own| own.label == image.label).unwrap();
    std::array::from_fn(|i| {
        let turned = (0..3).map(|j| f64::from(image.rotation[i][j]) * site.xyz[j]);
        turned.sum::<f64>() + image.translation[i]
    })
}

#[test]
fn states_ties_and_restraints_go_to_the_parts() {
    let own = project(&monoclinic(), None);
    state(&own, "g/Fe/x", FREE);
    state(&own, "g/Fe/uiso", FREE);
    state(&own, "g/O1/y", tied("{g/Fe/x} * 0.5 + 0.1"));
    state(&own, "g/O2/uiso", tied("g/Fe/uiso"));
    let atoms = ["Fe", "O1 1/2-x,1/2+y,3/2-z"].map(|own| Image::parse(own).unwrap());
    let sum = vec![(1.0, "g/O1/z".to_owned()), (2.0, "g/Fe/x".to_owned())];
    let quantities = [
        Quantity::Distance {
            phase: "g".into(),
            atoms,
        },
        Quantity::Sum(sum),
    ];
    let all = quantities.map(|quantity| Restraint {
        quantity,
        target: 1.0,
        sigma: 0.1,
    });
    own.execute(Command::SetRestraints(all.to_vec())).unwrap();
    let ends = |snapshot: &Snapshot| {
        let Quantity::Distance { atoms, .. } = &snapshot.experiment.restraints[0].quantity else {
            panic!("the first one");
        };
        atoms.each_ref().map(|own| place(&phase(snapshot), own))
    };
    let before = own.snapshot();
    lower(&own, &["-x,-y,-z"]);
    let now = own.snapshot();
    assert_eq!(
        labels(&own),
        ["Fe_1", "Fe_2", "O1_1", "O1_2", "O2_1", "O2_2"]
    );
    let numbers = |ends: [[f64; 3]; 2]| ends.concat();
    let pairs = numbers(ends(&before)).into_iter().zip(numbers(ends(&now)));
    for (old, new) in pairs {
        assert!((old - new).abs() < 1.0e-9, "{old} {new}");
    }
    let Quantity::Sum(terms) = &now.experiment.restraints[1].quantity else {
        panic!("the second one");
    };
    assert_eq!(terms[1].1, "g/Fe_1/x");

    assert!(is_free(&own, "g/Fe_1/x") && is_free(&own, "g/Fe_2/x"));
    assert!(!is_free(&own, "g/Fe_2/y"));
    let formula = |name: &str| match &now.params[name].state {
        State::Tied(own) => own.to_string(),
        other => panic!("{name}: {other:?}"),
    };
    assert!(formula("g/O1_1/y").contains("{g/Fe_1/x}"));
    assert!(formula("g/O1_2/y").contains("{g/O1_1/y}"));
    assert!(formula("g/Fe_2/uiso").contains("g/Fe_1/uiso"));
    assert_eq!(formula("g/O2_1/uiso"), "g/Fe_1/uiso");
    for (name, value) in [("g/alpha", 90.0), ("g/gamma", 90.0)] {
        assert_eq!(now.params[name].value, value);
        assert!(matches!(now.params[name].state, State::Fixed));
    }
    // The tie keeps the second oxygen where the glide has it.
    set(&own, "g/Fe_1/x", 0.13);
    let sites = phase(&own.snapshot()).sites();
    let y = |label: &str| {
        let site = sites.iter().find(|own| own.label == label);
        site.unwrap().xyz[1]
    };
    let sum = [y("O1_2") - y("O1_1"), y("O1_2") + y("O1_1")];
    let is_half = |v: &f64| (2.0 * v - (2.0 * v).round()).abs() < 1.0e-9;
    assert!(sum.iter().any(is_half), "{sum:?}");
}

fn along_c() -> Magnetic {
    Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: [
            "-y+1/2,x+1/2,z+1/2,-1",
            "-x,-y,-z,1",
            "-x+1/2,y+1/2,-z+1/2,1",
        ]
        .map(str::to_owned)
        .to_vec(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "Mn".into(),
            site: "Mn".into(),
            image: "x,y,z".into(),
            multipoles: Vec::new(),
            form_factor: MagneticFormFactor::from(vec![RadialTerm {
                weight: 1.0,
                order: 0,
                gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
                constant: 0.0,
            }]),
            moments: vec![FourierMoment {
                real: [0.0, 0.0, 4.5],
                imaginary: [0.0; 3],
            }],
            form: braggfit::engine::MomentForm::Components,
        }]),
    }
}

fn carriers(project: &Project) -> Vec<(String, f64)> {
    let phase = phase(&project.snapshot());
    let Moments::Atoms(atoms) = phase.magnetic.unwrap().moments else {
        panic!("moments of atoms");
    };
    let atoms = atoms.into_iter();
    atoms
        .map(|own| (own.site, own.moments[0].real[2]))
        .collect()
}

#[test]
fn a_moment_goes_to_each_part() {
    let own = project(&rutile(), Some(along_c()));
    state(&own, "g/Mn/mz", FREE);
    // The two manganese atoms are related by the screw axis alone, which reverses time.
    lower(&own, &["-x,-y,-z,1", "-x,-y,z,1", "y,x,z,-1"]);
    let found = carriers(&own);
    assert_eq!(found.len(), 2);
    assert!((found[0].1 - 4.5).abs() < 1.0e-9 && (found[1].1 + 4.5).abs() < 1.0e-9);
    assert_eq!([&*found[0].0, &found[1].0], ["Mn_1", "Mn_2"]);
    assert!(is_free(&own, "g/Mn_1/mz") && is_free(&own, "g/Mn_2/mz"));
}

/// The magnetic group is what is left of the space group in most phases with moments.
#[test]
fn a_phase_takes_the_symmetry_of_its_moments() {
    let mut magnetic = along_c();
    magnetic.operations = vec!["-x+1/2,y+1/2,-z+1/2,1".into()];
    let own = project(&rutile(), Some(magnetic));
    lower(&own, &[]);
    let phase = phase(&own.snapshot());
    assert_eq!(phase.space_group().operations().len(), 2);
    assert_eq!(labels(&own), ["Mn", "F_1", "F_2"]);
    assert_eq!(carriers(&own), [("Mn".to_owned(), 4.5)]);
}

#[test]
fn patterns_share_the_parts() {
    let patterns = ["x", "n"].map(|name| Member {
        name: name.into(),
        weight: 1.0,
        setup: setup(&monoclinic(), None),
    });
    let own = Project::new(Experiment {
        patterns: patterns.to_vec(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    for (name, value) in [
        ("x/g/scale", 2.0),
        ("n/g/scale", 5.0),
        ("n/g/O1/x", 0.6),
        ("n/g/O1/y", 0.14),
        ("n/g/O1/z", 0.8),
    ] {
        set(&own, name, value);
    }
    lower(&own, &["-x,-y,-z"]);
    let params = &own.snapshot().params;
    assert!(params.contains_key("n/g/O1_2/x") && params.contains_key("g/O1_2/x"));
    assert!(params.contains_key("g/Fe_2/x") && !params.contains_key("n/g/Fe_2/x"));
}

#[test]
fn a_file_brings_the_subgroup_back() {
    let own = project(&perovskite(), None);
    lower(&own, &TETRAGONAL);
    let path = std::env::temp_dir().join(format!("braggfit-lower-{}.h5", std::process::id()));
    let (save, open) = (path.clone(), path.clone());
    own.execute(Command::Save { path: save }).unwrap();
    let other = project(&monoclinic(), None);
    other.execute(Command::Open { path: open }).unwrap();
    std::fs::remove_file(&path).unwrap();
    assert_eq!(labels(&other), labels(&own));
    assert!(off(&patterns(&own), &patterns(&other)) < 1.0e-12);
}

/// Counts of a tetragonal crystal, given to the cubic one, which does not fit them and then does
/// in the group P 4 m m, from the places and the cell of the cube.
#[test]
fn a_refinement_in_the_subgroup_finds_the_crystal() {
    let sites = "Ba Ba2+ 0 0 0 1 0.005\nTi Ti4+ 0.5 0.5 0.5224 1 0.004\n\
                 O1 O2- 0.5 0.5 -0.0244 1 0.008\nO2 O2- 0.5 0 0.4895 1 0.008\n";
    let cell = [3.995, 3.995, 4.034, 90.0, 90.0, 90.0];
    let truth = project(&cif(cell, "P 4 m m", sites), None);
    set(&truth, "pattern/background/0", 200.0);
    set(&truth, "g/scale", 1.0);
    set(&truth, "pattern/W", 0.09);
    let mut seed = 7u64;
    let mut even = || {
        seed = (seed.wrapping_mul(6_364_136_223_846_793_005)).wrapping_add(1_442_695);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let counts = patterns(&truth).remove(0).into_iter().map(|own| {
        let far = (-2.0 * (1.0 - even()).ln()).sqrt() * (std::f64::consts::TAU * even()).cos();
        own + own.sqrt() * far
    });
    let isotropic = perovskite();
    let isotropic = &isotropic[..isotropic.rfind("loop_").unwrap()];
    let mut own = setup(isotropic, None);
    Arc::make_mut(&mut own.data).intensity = counts.collect();
    own.weighting = Some(braggfit::engine::Weighting::Sqrt);
    own.max_iterations = 60;
    let own = Project::new(own).unwrap();
    set(&own, "g/scale", 1.0);
    set(&own, "pattern/W", 0.09);
    set(&own, "pattern/background/0", 200.0);
    let refined = || {
        let started = own.execute(Command::Refine {
            method: Method::Rietveld,
        });
        match started.unwrap().job().unwrap().wait().end.unwrap() {
            End::Refined { outcome, .. } => outcome,
            _ => panic!("a refinement"),
        }
    };
    for name in [
        "g/scale",
        "pattern/background/0",
        "g/a",
        "g/Ba/uiso",
        "g/Ti/uiso",
        "g/O/uiso",
    ] {
        state(&own, name, FREE);
    }
    let cubic = refined();
    own.execute(asked(&["-y,x,z", "-x,y,z"])).unwrap();
    for (name, value) in [
        ("g/a", 3.99),
        ("g/c", 4.03),
        ("g/Ti/z", 0.51),
        ("g/O_1/z", -0.01),
        ("g/O_2/z", 0.49),
    ] {
        set(&own, name, value);
        state(&own, name, FREE);
    }
    let lowered = refined();
    assert!(cubic.factors.chi2 > 100.0 && lowered.factors.chi2 < 1.15);
    let truth = [
        ("g/a", 3.995),
        ("g/c", 4.034),
        ("g/Ti/z", 0.5224),
        ("g/O_1/z", -0.0244),
        ("g/O_2/z", 0.4895),
        ("g/Ba/uiso", 0.005),
        ("g/Ti/uiso", 0.004),
        ("g/O_1/uiso", 0.008),
        ("g/O_2/uiso", 0.008),
    ];
    for (name, truth) in truth {
        let found = lowered.values.iter().find(|own| own.name == name).unwrap();
        let esds = (found.value - truth) / found.esd.unwrap();
        assert!(
            esds.abs() < 3.5,
            "{name}: {} is {esds} esd off",
            found.value
        );
    }
}

#[test]
fn what_is_no_subgroup_is_refused() {
    let own = project(&monoclinic(), None);
    refused(&own, &["-y,x,z"], "is no operation of g");
    refused(&own, &["x+1/2,y,z"], "is no operation of g");
    refused(&own, &[], "give operations");
    let all = ["-x,-y,-z", "1/2-x,1/2+y,1/2-z"];
    refused(&own, &all, "the whole symmetry");
    let own = project(&rutile(), Some(along_c()));
    refused(&own, &["-x,-y,-z,-1"], "no operation of the magnetic group");
    let mut magnetic = along_c();
    magnetic.waves = vec![[0.0, 0.0, 0.5]];
    magnetic.operations.clear();
    let own = project(&rutile(), Some(magnetic));
    refused(&own, &["-x,-y,-z"], "wave vector 0");
}

#[test]
fn the_atoms_are_placed_whatever_the_least_background() {
    for filter in [None, Some(301)] {
        let project = project(&perovskite(), None);
        project
            .execute(Command::SetBackground {
                pattern: "pattern".into(),
                terms: 2,
                parts: Vec::new(),
                filter,
                least: Some(5.0),
            })
            .unwrap();
        state(&project, "pattern/background/0", tied("0 * {pattern/zero}"));
        set(&project, "g/a", 4.1);
        assert!((phase(&project.snapshot()).cell()[0] - 4.1).abs() < 1.0e-12);
    }
}

#[test]
fn rounded_coordinates_are_put_on_their_special_position() {
    let cell = [3.8227, 3.8227, 6.2607, 90.0, 90.0, 120.0];
    let sites = |places: [&str; 3]| {
        let [zn, s, o] = places;
        let own =
            format!("Zn Zn2+ {zn} 0 1 0.006\nS S2- {s} 0.3748 1 0.006\nO O2- {o} 0.1 0.2 0.01\n");
        cif(cell, "P 63 m c", &own)
    };
    let exact = sites([
        "0.333333333333 0.666666666667",
        "0.666666666667 0.333333333333",
        "0.15 0.30",
    ]);
    let exact = project(&exact, None);
    lower(&exact, &["-x,-y,z+1/2"]);
    for places in [
        ["0.33333 0.66667", "0.66667 0.33333", "0.15 0.30"],
        ["0.3333 0.6667", "0.6667 0.3333", "0.15 0.30"],
        ["0.33333 0.66667", "0.66667 0.33333", "0.15001 0.29999"],
    ] {
        let own = project(&sites(places), None);
        let before = patterns(&own);
        own.execute(asked(&["-x,-y,z+1/2"])).unwrap();
        let notes = own.snapshot().notes().join("\n");
        let is_moved = |label: &str| notes.contains(&format!("{label} of g was put from "));
        assert!(is_moved("Zn") && is_moved("S"), "{notes}");
        assert_eq!(is_moved("O"), places[2] != "0.15 0.30", "{notes}");
        assert!(notes.contains("0.333333333 0.666666667 0"), "{notes}");
        let after = patterns(&own);
        assert!(off(&before, &after) < 1.0e-3);
        if places[2] == "0.15 0.30" {
            assert!(off(&patterns(&exact), &after) < 1.0e-9);
        }
    }
}

#[test]
fn a_tied_coordinate_stays_where_its_formula_puts_it() {
    let own = "Zn Zn2+ 0 0 0 1 0.006\nO O2- 0.15001 0.29999 0.1 1 0.01\n";
    let cell = [3.8227, 3.8227, 6.2607, 90.0, 90.0, 120.0];
    let own = project(&cif(cell, "P 63 m c", own), None);
    set(&own, "g/O/x", 0.15001);
    state(&own, "g/O/x", tied("0.15001 + 0 * {g/scale}"));
    refused(&own, &["-x,-y,z+1/2"], "would change by up to");
}
