//! Magnetic domains of a crystal, made up. What a line does to the moments was found by runs of
//! the program.

use std::f64::consts::TAU;

use braggfit::pcr::{Input, Options, Pcr, convert_with};
use num_complex::Complex64;

const TABLE: &str = r#"{
    "Fe3+": {"j0": [0.4, 12.0, 0.6, 5.0, 0.0, 1.0, 0.0], "j2": [1.0, 15.0, 0.5, 6.0, 0.0, 1.0, 0.0]}
}"#;
const LIST: &str = "Made up
(4i4,2f12.3,i4)
 1.5000 0 0
 2
 1 0.0 0.0 0.3
 2 0.0 0.0 -0.3
   1   0   0   1      90.000       3.000   1
   0   1   1   1     120.000       4.000   1
   1   1   0   2      50.000       3.000   1
";
const PCR: &str = "COMM Made up
! Not from any program or data set.
!Job Npr Nph Nba Nex Nsc Nor Dum Iwg Ilo Ias Res Ste Nre Cry Uni Cor Opt Aut
   1   0   1   0   0   0   0   0   0   0   0   0   0   0   1   0   0   0   1
!Ipr Ppl Ioc Mat Pcr Ls1 Ls2 Ls3 NLI Prf Ins Rpa Sym Hkl Fou Sho Ana
   0   0   1   0   2   0   4   0   0   0   0   0   0   0   0   0   0
!NCY  Eps  R_at  R_an  R_pr  R_gl     Thmin       Step       Thmax    PSD    Sent0
  10  0.01  1.00  1.00  1.00  1.00      5.0000   0.050000   150.0000   0.000   0.000
       3    !Number of refined parameters
Wave
{COMMANDS}!Nat Dis Ang Pr1 Pr2 Pr3 Jbt Irf Isy Str Furth       ATZ    Nvk Npr More
   1   0   0 0.0 0.0 1.0   1   4   {ISY}   0   0        0.000   -1   0   0
P 1                <--Space group symbol
{SYMMETRY}!Atom
Fe MFE3 1 0 0.11 0.23 0.37 0.3 1.0 3.0 1.0 -0.5
 0 0 0 0 0 {COMPONENT} 0 0
 {IMAGINARY} 0 0 0 {PHASE}
 0 0 0 0 0 0 {CODE}
!   Sc1        Sc2         Sc3         Sc4         Sc5         Sc6
   1.0       1.000       0.000       0.000       0.000       0.000
      11.00        0.00        0.00        0.00        0.00        0.00
! Ext1       Ext2       Ext3       Ext4       Ext5       Ext6       Ext7  Ext-Model
  0.0      0.000      0.000      0.000      0.000      0.000      0.000  1
      00.00       0.00       0.00       0.00       0.00       0.00       0.00
!     a          b         c        alpha      beta       gamma
   5.1 5.1 7.3 90 90 90
    0.00000    0.00000    0.00000    0.00000    0.00000    0.00000
! x-Lambda/2  +          Not yet used parameters
     0.00000     0.00000     0.00000     0.00000     0.00000
       00.00        0.00        0.00        0.00        0.00
! Propagation vectors:
 0.0 0.0 0.3
 0 0 0
";
const MATRICES: &str = "!Nsym Cen Laue MagMat
   2   1   1   1
SYMM x,y,z
MSYM u,v,w, 0.0
SYMM x,-y,z
MSYM u,-v,w, 0.17
";
const FUNCTIONS: &str = "!Nsym Cen Laue Ireps N_Bas
   2   1   1   -1   3
! Real(0)-Imaginary(1) indicator for Ci
 0 1 0
SYMM x,y,z
BASR 1 0 0  0 1 0  0 0 1
BASI 0 0.5 0  0 0 0  0.25 0 0
SYMM x,-y,z
BASR 1 0 0  0 -1 0  0 0 1
BASI 0 0 0  0.5 0 0  0 0.25 0
";
const TURN: [[f64; 3]; 3] = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];

type Vector = [Complex64; 3];

struct Given<'a> {
    has_functions: bool,
    phase: f64,
    commands: &'a [&'a str],
}

impl Given<'_> {
    fn with_places(&self) -> String {
        let commands = match self.commands {
            [] => String::new(),
            lines => format!("COMMANDS\n{}\nEND COMMANDS\n", lines.join("\n")),
        };
        let (isy, symmetry, imaginary) = match self.has_functions {
            true => ("-2", FUNCTIONS, "0 0 0"),
            false => ("-1", MATRICES, "0.6 -1.1 0.8"),
        };
        PCR.replace("{COMMANDS}", &commands)
            .replace("{ISY}", isy)
            .replace("{SYMMETRY}", symmetry)
            .replace("{IMAGINARY}", imaginary)
            .replace("{PHASE}", &format!("{:.5}", self.phase))
    }

    fn text(&self) -> String {
        self.refined("0", 0.0)
    }

    /// With codewords of the first component and of `MagPh`.
    fn refined(&self, component: &str, phase: f64) -> String {
        self.with_places()
            .replace("{COMPONENT}", component)
            .replace("{CODE}", &format!("{phase:.2}"))
    }

    fn project(&self) -> toml::Table {
        convert(&self.text()).unwrap_or_else(|reasons| panic!("{reasons}"))
    }
}

fn convert(text: &str) -> Result<toml::Table, String> {
    convert_with_list(text, LIST)
}

fn convert_with_list(text: &str, list: &str) -> Result<toml::Table, String> {
    let pcr = Pcr::parse(text).unwrap().pcr;
    let input = Input {
        list: Some(list.into()),
        magnetic_form_factors: Some(TABLE.into()),
        ..Input::default()
    };
    convert_with(&pcr, &[input], &Options::default())
        .map(|made| made.files[0].1.parse().unwrap())
        .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect())
}

fn refusal_of(text: &str) -> String {
    match convert(text) {
        Ok(_) => panic!("converted"),
        Err(reasons) => reasons,
    }
}

fn matrices<'a>(commands: &'a [&'a str]) -> Given<'a> {
    Given {
        has_functions: false,
        phase: 0.13,
        commands,
    }
}

fn cis(turns: f64) -> Complex64 {
    Complex64::cis(TAU * turns)
}

fn vector(own: &toml::Value) -> Vector {
    std::array::from_fn(|i| {
        let part = |j: usize| own[i][j].as_float().unwrap();
        Complex64::new(part(0), part(1))
    })
}

/// The moments of the images in a domain, 0 for the first.
fn moments(project: &toml::Table, domain: usize) -> Vec<Vector> {
    let of_site = &project["phase"][0]["magnetic"]["moments"]["modes"][0];
    let images = of_site["images"].as_array().unwrap();
    let mut sum = vec![[Complex64::ZERO; 3]; images.len()];
    for mode in of_site["modes"].as_array().unwrap() {
        let part = |name: &str| mode[name].as_float().unwrap();
        let coefficient = Complex64::new(part("real"), part("imaginary"));
        let amplitudes = match domain.checked_sub(1) {
            None => &mode["amplitudes"],
            Some(i) => &mode["domains"][i],
        };
        for (sum, own) in sum.iter_mut().zip(amplitudes.as_array().unwrap()) {
            for (sum, v) in sum.iter_mut().zip(vector(own)) {
                *sum += coefficient * v;
            }
        }
    }
    sum
}

fn same(given: Vec<Vector>, expected: impl AsRef<[Vector]>) {
    let expected = expected.as_ref();
    assert_eq!(given.len(), expected.len());
    let pairs = given.iter().flatten().zip(expected.iter().flatten());
    for (a, b) in pairs {
        assert!((a - b).norm() < 1.0e-6, "{given:?} {expected:?}");
    }
}

fn turned(s: Vector) -> Vector {
    TURN.map(|row| row.iter().zip(&s).map(|(r, v)| v * r).sum())
}

fn conjugate(s: Vector) -> Vector {
    s.map(|v| v.conj())
}

const S: Vector = [
    Complex64::new(3.0, 0.6),
    Complex64::new(1.0, -1.1),
    Complex64::new(-0.5, 0.8),
];

/// Of the operators in `MATRICES`, on what is given for the atom without `MagPh`.
fn of_operators([x, y, z]: Vector) -> [Vector; 2] {
    let first = [x, y, z].map(|v| v * cis(-0.13));
    let second = [x, -y, z].map(|v| v * cis(-0.13 - 0.17));
    [first, second]
}

#[test]
fn a_domain_turns_the_components_of_the_atom_before_the_operators() {
    let project = matrices(&[
        "magdom u,v,w, 0.1 : 0.30 0.20 11.00 21.00",
        "magdom -v,u,w, 0.1 : 0.35 0.15 0.00 0.00",
    ])
    .project();
    same(moments(&project, 0), of_operators(S));
    same(moments(&project, 1), of_operators(conjugate(S)));
    same(moments(&project, 2), of_operators(turned(S)));
    same(moments(&project, 3), of_operators(turned(conjugate(S))));
    assert_eq!(
        project["phase"][0]["magnetic_domains"].to_string(),
        "[{ amplitudes = 1 }, { amplitudes = 2 }, { amplitudes = 3 }]"
    );
}

#[test]
fn a_twin_turns_atoms_and_moments_together() {
    let project = matrices(&[
        "magdom u,v,w, 0.0 : 0.60 0.00",
        "magdom -v,u,w, 0.0 : 0.40 0.00 twin",
    ])
    .project();
    let domains = "[{ rotation = [[0, -1, 0], [1, 0, 0], [0, 0, 1]], turns_atoms = true }]";
    assert_eq!(project["phase"][0]["magnetic_domains"].to_string(), domains);

    let with_opposites = matrices(&[
        "magdom u,v,w, 0.1 : 0.60 0.00 0.00 0.00",
        "magdom -v,u,w, 0.1 : 0.00 0.40 0.00 0.00 twin",
    ])
    .project();
    let last = &with_opposites["phase"][0]["magnetic_domains"][2];
    assert_eq!(last["turns_atoms"].as_bool(), Some(true));
    assert_eq!(last["amplitudes"].as_integer(), Some(2));
    same(moments(&with_opposites, 2), of_operators(conjugate(S)));
}

#[test]
fn the_centre_of_a_domain_carries_the_opposite_phase() {
    let text = matrices(&[
        "magdom u,v,w, 0.0 : 0.60 0.00",
        "magdom -v,u,w, 0.0 : 0.40 0.00",
    ])
    .text();
    let project = convert(&text.replace("   2   1   1   1", "   2   2   1   1"));
    let project = project.unwrap_or_else(|reasons| panic!("{reasons}"));
    let real = S.map(|v| Complex64::from(v.re));
    for (domain, s) in [real, turned(real)].into_iter().enumerate() {
        let [first, second] = of_operators(s);
        let all = [first, second, conjugate(first), conjugate(second)];
        same(moments(&project, domain), all);
    }
}

#[test]
fn an_operator_on_the_atom_moves_it_before_those_of_the_phase() {
    let of = |line: &str| matrices(&["magdomt x,y,z : 0.60 0.00", line]).project();
    let domains = |project: &toml::Table| project["phase"][0]["magnetic_domains"].to_string();

    // To the place of the other image, with the second component the other way.
    let to_other = of("magdomt x,-y,z : 0.40 0.00");
    assert_eq!(domains(&to_other), "[{ amplitudes = 1 }]");
    let [x, y, z] = S;
    let [at_other, back] = of_operators([x, -y, z]);
    same(moments(&to_other, 0), of_operators(S));
    same(moments(&to_other, 1), [back, at_other]);

    // To places of its own, which are those of the arrangement turned as a whole.
    let elsewhere = of("magdomt -x,y,-z+1/2 : 0.40 0.00");
    assert_eq!(
        domains(&elsewhere),
        "[{ amplitudes = 1, rotation = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]], turns_atoms = true }]"
    );
    same(moments(&elsewhere, 1), of_operators(S));

    // The functions are turned where they are.
    let of_functions = |line: &str| {
        let given = Given {
            has_functions: true,
            phase: 0.13,
            commands: &["magdom u,v,w, 0.0 : 0.60 0.00", line],
        };
        given.project()["phase"][0].to_string()
    };
    assert_eq!(
        of_functions("magdomt -y+1/2,x,z : 0.40 0.00"),
        of_functions("magdom -v,u,w, 0.0 : 0.40 0.00")
    );
}

#[test]
fn a_list_of_powder_lines_has_the_same_domains() {
    let text = matrices(&["magdom u,v,w, 0.1 : 0.30 0.70 0.0 0.0"]).text();
    let powder = LIST.replace("1.5000 0 0", "1.5000 0 2");
    let project = convert_with_list(&text, &powder).unwrap_or_else(|e| panic!("{e}"));
    let of_crystal = convert(&text).unwrap();
    let domains = |project: &toml::Table| project["phase"][0]["magnetic_domains"].to_string();
    assert_eq!(domains(&project), domains(&of_crystal));
    let share = entry(&project, "Wave/domain2");
    assert_eq!(share["value"].as_float(), Some(0.7));
}

#[test]
fn the_conjugate_of_basis_functions_keeps_their_coefficients() {
    let given = Given {
        has_functions: true,
        phase: 0.13,
        commands: &["magdom u,v,w, 0.1 : 0.30 0.70 0.0 0.0"],
    };
    let project = given.project();
    let coefficients = [
        Complex64::new(3.0, 0.0),
        Complex64::new(0.0, 1.0),
        Complex64::new(-0.5, 0.0),
    ];
    let c = |re, im| Complex64::new(re, im);
    let zero = Complex64::ZERO;
    let one = Complex64::ONE;
    let functions = [
        [
            [one, c(0.0, 0.5), zero],
            [zero, one, zero],
            [c(0.0, 0.25), zero, one],
        ],
        [
            [one, zero, zero],
            [c(0.0, 0.5), -one, zero],
            [zero, c(0.0, 0.25), one],
        ],
    ];
    let sum = |of: fn(Complex64) -> Complex64| {
        functions.map(|own| {
            std::array::from_fn(|i| {
                let terms = own.iter().zip(coefficients);
                terms.map(|(f, c)| of(f[i]) * c).sum::<Complex64>() * cis(-0.13)
            })
        })
    };
    same(moments(&project, 0), sum(|v| v));
    same(moments(&project, 1), sum(|v| v.conj()));
}

/// The value of an entry, or the value and what it is tied to.
fn entry<'a>(project: &'a toml::Table, name: &str) -> &'a toml::Value {
    &project["parameters"][name]
}

#[test]
fn shares_are_refined_and_the_last_line_follows() {
    let project = matrices(&[
        "magdom -v,u,w, 0.0 : 0.30 11.00",
        "magdom v,-u,w, 0.0 : 0.25 21.00",
        "magdom u,v,w, 0.0 : 0.45 0.00",
    ])
    .project();
    // The last is the first of the project, which follows by itself.
    for (name, value) in [("Wave/domain2", 0.30), ("Wave/domain3", 0.25)] {
        assert_eq!(entry(&project, name)["value"].as_float(), Some(value));
        assert!(entry(&project, name).get("tie").is_none());
    }

    let project = matrices(&[
        "magdom u,v,w, 0.0 : 0.30 11.00",
        "magdom -v,u,w, 0.0 : 0.70 0.00",
    ])
    .project();
    let last = entry(&project, "Wave/domain2");
    assert_eq!(last["value"].as_float(), Some(0.7));
    assert!(last.get("fixed").is_none(), "{last}");
}

#[test]
fn a_codeword_of_the_last_share_counts_for_nothing() {
    for (codes, is_free) in [(["0.0", "11.0"], false), (["11.0", "-11.0"], true)] {
        let project = matrices(&[
            &format!("magdom -v,u,w, 0.0 : 0.30 {}", codes[0]),
            &format!("magdom u,v,w, 0.0 : 0.70 {}", codes[1]),
        ])
        .project();
        let share = entry(&project, "Wave/domain2");
        assert_eq!(share["value"].as_float(), Some(0.3));
        assert_eq!(share.get("refine").is_some(), is_free, "{share}");
    }
}

#[test]
fn what_the_program_would_do_otherwise_is_refused() {
    let of = |commands: &[&str]| refusal_of(&matrices(commands).text());
    let sum = of(&["magdom u,v,w, 0.1 : 0.30 0.30 0.0 0.0"]);
    assert!(sum.contains("sum 1"), "{sum}");
    let twin = of(&["magdom -v,u,w, 0.0 : 1.0 0.0 twin"]);
    assert!(twin.contains("as written"), "{twin}");
    let moved = of(&["magdomt x,y,z : 0.5 0.0", "magdomt -y,x,z : 0.5 0.0 twin"]);
    assert!(moved.contains("beside `twin`"), "{moved}");
    let astray = of(&["magdomt x,y,z : 0.5 0.0", "magdomt -y,x,z : 0.5 0.0"]);
    assert!(astray.contains("turned as a whole"), "{astray}");
    let unread = of(&["magdom u,v,w, 0.1 : 1.0 0.0"]);
    assert!(unread.contains("cannot be read"), "{unread}");
    let text = matrices(&["magdom u,v,w, 0.1 : 0.30 0.70 0.0 0.0"]).refined("21.0", 11.0);
    let phase = refusal_of(&text);
    assert!(phase.contains("other way"), "{phase}");
}

#[test]
fn a_refined_phase_keeps_its_sign_for_the_conjugate() {
    let given = matrices(&["magdom u,v,w, 0.1 : 0.30 0.70 0.0 0.0"]);
    let project = convert(&given.refined("0", 11.0)).unwrap_or_else(|e| panic!("{e}"));
    same(moments(&project, 0), of_operators(S));
    same(moments(&project, 1), of_operators(conjugate(S)));
}

#[test]
fn an_annealing_searches_the_moments_that_have_codewords() {
    let given = Given {
        has_functions: false,
        phase: 0.0,
        commands: &[],
    };
    let control = "   0   0   0   1   0   0   0   1\n!Ipr";
    let text = given.refined("11.00", 0.0);
    assert_eq!(text.matches(control).count(), 1);
    let text = text.replace(control, &control.replacen('1', "3", 1));
    let extinction = "  1\n      00.00 ";
    assert_eq!(text.matches(extinction).count(), 1);
    let text = text.replace(extinction, "  1\n      21.00 ");
    let settings = "6.0 0.9 0.0003 60 0 0\n40 1 10 1 0\n0 1\n";
    let pcr = Pcr::parse(&format!("{text}{settings}")).unwrap().pcr;
    let input = Input {
        list: Some(LIST.into()),
        magnetic_form_factors: Some(TABLE.into()),
        ..Input::default()
    };
    let made = convert_with(&pcr, &[input], &Options::default());
    let made = made.unwrap_or_else(|issues| panic!("{issues:?}"));
    let project: toml::Table = made.files[0].1.parse().unwrap();
    let search = &project["search"];
    let fixed = search["fixed"].as_array().unwrap();
    let is_fixed = |name: &str| fixed.iter().any(|own| own.as_str() == Some(name));
    assert!(!is_fixed("Wave/Fe/c1") && is_fixed("Wave/Fe/c2") && is_fixed("Wave/Fe/s1"));
    assert_eq!(search["moments"]["scale"].as_str(), Some("fitted"));
    assert_eq!(search["options"]["cycles"].as_integer(), Some(40));
    assert!(made.notes.iter().any(|note| note.item == "ISwap"));
    let told = |words: &str| made.notes.iter().any(|note| note.reason.contains(words));
    assert!(told("leaves Wave/extinction as given") && told("`atoms = true`"));
}

#[test]
fn a_list_names_the_vectors_of_the_phase_by_their_number() {
    let text = matrices(&[]).text();
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let made = |list: &str| {
        let input = Input {
            list: Some(list.into()),
            magnetic_form_factors: Some(TABLE.into()),
            ..Input::default()
        };
        let made = convert_with(&pcr, &[input], &Options::default()).unwrap();
        let notes = made.notes.iter().map(|own| format!("{own}\n"));
        let is_noted = notes.collect::<String>().contains("by their number");
        let list = made.files.iter().find(|own| own.1.starts_with("Made up"));
        (list.unwrap().1.clone(), is_noted)
    };
    let vectors = |list: &str| -> Vec<[f64; 4]> {
        let lines = list.lines().skip(4).take(2);
        let numbers = lines.map(|own| own.split_whitespace().map(|v| v.parse().unwrap()));
        numbers
            .map(|own| own.collect::<Vec<f64>>().try_into().unwrap())
            .collect()
    };
    let (own, is_noted) = made(LIST);
    assert!(!is_noted);
    assert_eq!(vectors(&own), [[1.0, 0.0, 0.0, 0.3], [2.0, 0.0, 0.0, -0.3]]);
    let others = LIST
        .replace(" 1 0.0 0.0 0.3", " 1 0.0 0.0 -0.3")
        .replace(" 2 0.0 0.0 -0.3", " 2 0.0 0.0 0.3");
    let (turned, is_noted) = made(&others);
    assert!(is_noted);
    assert_eq!(vectors(&turned), vectors(&own));
}

#[test]
fn a_rotation_beyond_any_lattice_is_refused() {
    let commands = [
        "MAGDOMT x,y,z : 0.60 0.00",
        "MAGDOMT 99999 0 0 0  0 99999 0 0  0 0 1 0 : 0.40 0.00",
    ];
    let reason = refusal_of(&matrices(&commands).text());
    assert!(reason.contains("99999"), "{reason}");
}
