use std::f64::consts::TAU;

use braggfit::engine::{MagneticCurve, MagneticFormFactor};
use braggfit::magnetic::{Helix, Spherical, SphericalAxes};
use braggfit::pcr::{Input, IssueKind, Options, Pcr, convert_with};
use num_complex::Complex64;

const MOMENTS: &str = include_str!("data/magnetic.pcr");
/// Made up; three terms and a constant for each function.
const TABLE: &str = r#"{
    "Fe3+": {"j0": [0.4, 12.0, 0.6, 5.0, 0.0, 1.0, 0.0], "j2": [1.0, 15.0, 0.5, 6.0, 0.0, 1.0, 0.0]},
    "Ho3+": {"j0": [0.5, 18.0, 0.5, 7.0, 0.0, 1.0, 0.0], "j2": [0.3, 18.0, 0.9, 7.0, 0.0, 1.0, 0.0]}
}"#;

const HEADER: &str = "   1   0   0 0.0 0.0 1.0   1  -1  -1   0   0        0.000   1   7   0";
const OPERATORS: &str = "   2   1   1   1
SYMM x,y,z
MSYM u,v,w,0.0
SYMM -x,y+1/2,-z+1/2
MSYM -u,v,-w,0.0
";
const ATOM: &str =
    "Fe      MFE3  1  0  0.21000 0.13000 0.34000 0.30000  1.00000   2.000   1.000  -0.500
                      0.00    0.00    0.00    0.00     0.00   21.00   31.00    0.00
     0.000   0.000   0.000   0.000   0.000   0.000  0.00000
      0.00    0.00    0.00    0.00    0.00    0.00     0.00
";
const VECTOR: &str = "   0.5000000   0.0000000   0.0000000
    0.000000    0.000000    0.000000
";
const NUCLEI: &str = "   2   0   0 0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0
P 21/c                   <--Space group symbol
";

type Vector = [Complex64; 3];

fn with(text: &str, changes: &[(&str, &str)]) -> String {
    changes.iter().fold(text.to_owned(), |text, (old, new)| {
        assert_eq!(text.matches(old).count(), 1, "{old}");
        text.replace(old, new)
    })
}

fn control(jbt: i32, isy: i32, nvk: i32, atoms: usize) -> String {
    format!("   {atoms}   0   0 0.0 0.0 1.0  {jbt}  -1  {isy}   0   0   0.000   {nvk}   7   0")
}

fn vectors(all: &[[f64; 3]]) -> String {
    let lines = all
        .iter()
        .map(|[x, y, z]| format!("{x:12.7}{y:12.7}{z:12.7}\n  0.0  0.0  0.0\n"));
    lines.collect()
}

/// A record of fixed values: number of the matrix, of the vector, R, I and the phase.
fn atom(label: &str, vek: i32, r: [f64; 3], i: [f64; 3], phase: f64) -> String {
    format!(
        "{label} MFE3 1 {vek} 0.21 0.13 0.34 0.3 1.0 {} {} {}\n 0 0 0 0 0 0 0 0\n \
         {} {} {} 0.0 0.0 0.0 {phase}\n 0 0 0 0 0 0 0\n",
        r[0], r[1], r[2], i[0], i[1], i[2]
    )
}

struct Project {
    toml: toml::Table,
    files: Vec<(String, String)>,
    notes: String,
}

fn convert(text: &str, table: Option<&str>) -> Result<Project, String> {
    let input = Input {
        magnetic_form_factors: table.map(String::from),
        ..Input::default()
    };
    supplied(text, input)
}

fn supplied(text: &str, input: Input) -> Result<Project, String> {
    let pcr = Pcr::parse(text).unwrap().pcr;
    let conversion = convert_with(&pcr, &[input], &Options::default())
        .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect::<String>())?;
    Ok(Project {
        toml: conversion.files[0].1.parse().unwrap(),
        files: conversion.files,
        notes: conversion.notes.iter().map(|n| format!("{n}\n")).collect(),
    })
}

#[test]
fn a_command_limits_the_spacing_of_what_the_moments_scatter() {
    let block = "\nMoments\nCOMMANDS\nMDLIM 1 2.5\nEND COMMANDS\n";
    let p = project(&with(MOMENTS, &[("\nMoments\n", block)]));
    let least = &p.toml["data"]["smallest_magnetic_d"];
    assert_eq!(least["Moments"].as_float(), Some(2.5));
    assert!(p.toml["data"].get("smallest_d").is_none());
    assert!(p.notes.contains("purely magnetic phases whole"));
}

#[test]
fn moments_of_a_layer_repeat_along_it_only() {
    let block = "\nMoments\nCOMMANDS\nLAYER_C 4\nEND COMMANDS\n";
    let text = with(MOMENTS, &[("\nMoments\n", block)]);
    let p = project(&text);
    let layers = &p.toml["phase"][1]["turbostratic"];
    assert_eq!(layers["layers"].as_integer(), Some(4));
    assert!(!p.notes.contains("points of rods"));
    let wave = |k: &str| with(&text, &[("   0.5000000   0.0000000   0.0000000", k)]);
    let along = refusal(&wave("   0.0000000   0.0000000   0.5000000"));
    assert!(along.contains("from layer to layer"), "{along}");
}

#[test]
fn shares_of_domains_change_nothing_in_a_pattern() {
    let block = "\nMoments\nCOMMANDS\nmagdom u,v,w, 0.0 : 0.4 11.0\nmagdom u,-v,w, 0.0 : 0.6 0.0\n\
                 END COMMANDS\n";
    let own = project(&with(MOMENTS, &[("\nMoments\n", block)]));
    assert_eq!(own.toml, project(MOMENTS).toml);
    assert!(
        own.notes
            .contains("change nothing in the pattern of a powder")
    );
}

fn project(text: &str) -> Project {
    convert(text, Some(TABLE)).unwrap_or_else(|reasons| panic!("{reasons}"))
}

fn refusal(text: &str) -> String {
    match convert(text, Some(TABLE)) {
        Ok(_) => panic!("converted"),
        Err(reasons) => reasons,
    }
}

fn number(value: &toml::Value) -> f64 {
    let whole = value.as_integer().map(|v| v as f64);
    value.as_float().or(whole).unwrap()
}

fn cis(turns: f64) -> Complex64 {
    Complex64::cis(TAU * turns)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

/// `-x,y+1/2,-z+1/2` at x.
fn place(operation: &str, x: [f64; 3]) -> [f64; 3] {
    let mut rows = operation.split(',').map(|row| {
        let spaced = row.replace('+', " +").replace('-', " -");
        let term = |term: &str| {
            let (sign, body) = match term.strip_prefix('-') {
                Some(body) => (-1.0, body),
                None => (1.0, term.trim_start_matches('+')),
            };
            let value = match body {
                "x" => x[0],
                "y" => x[1],
                "z" => x[2],
                _ => {
                    let (n, d) = body.split_once('/').unwrap_or((body, "1"));
                    n.parse::<f64>().unwrap() / d.parse::<f64>().unwrap()
                }
            };
            sign * value
        };
        spaced.split_whitespace().map(term).sum()
    });
    std::array::from_fn(|_| rows.next().unwrap())
}

const X: [f64; 3] = [0.21, 0.13, 0.34];

impl Project {
    fn parameters(&self) -> &toml::Table {
        self.toml["parameters"].as_table().unwrap()
    }

    fn value(&self, name: &str) -> f64 {
        let parameters = self.parameters();
        number(&parameters.get(name).unwrap_or_else(|| panic!("no {name}"))["value"])
    }

    fn magnetic(&self) -> &toml::Value {
        let phases = self.toml["phase"].as_array().unwrap();
        phases.iter().find_map(|p| p.get("magnetic")).unwrap()
    }

    fn sites(&self) -> &[toml::Value] {
        self.magnetic()["moments"]["modes"].as_array().unwrap()
    }

    fn atoms(&self) -> &[toml::Value] {
        self.magnetic()["moments"]["atoms"].as_array().unwrap()
    }

    fn entry(&self, name: &str) -> &toml::Value {
        &self.parameters()[name]
    }

    /// Master, factor and offset.
    fn tie(&self, name: &str) -> (&str, f64, f64) {
        let entry = self.entry(name);
        let value = |key: &str| entry.get(key).map(number);
        let master = entry["tie"].as_str().unwrap();
        (
            master,
            value("factor").unwrap(),
            value("offset").unwrap_or(0.0),
        )
    }

    fn position(&self, label: &str) -> [f64; 3] {
        let mut files = self.files.iter();
        let (_, cif) = files.find(|(name, _)| name == "Moments.cif").unwrap();
        let mut atoms = cif.lines().map(|line| line.split_whitespace());
        let atom = atoms.find(|line| line.clone().next() == Some(label));
        let mut numbers = atom.unwrap().skip(2).map(|x| x.parse().unwrap());
        std::array::from_fn(|_| numbers.next().unwrap())
    }

    /// Σ occ·S·exp(2πi q·r) over the images, without the form factor and the ½ of a pair.
    fn sum(&self, wave: i64, q: [f64; 3]) -> Vector {
        let mut sum = [Complex64::ZERO; 3];
        for site in self.sites() {
            let name = site["name"].as_str().unwrap();
            let occ = self.value(&format!("Moments/{name}/occ"));
            let position = self.position(name);
            let images = site["images"].as_array().unwrap();
            for mode in site["modes"].as_array().unwrap() {
                if mode["wave"].as_integer() != Some(wave) {
                    continue;
                }
                let of = Complex64::new(number(&mode["real"]), number(&mode["imaginary"]));
                let amplitudes = mode["amplitudes"].as_array().unwrap();
                assert_eq!(amplitudes.len(), images.len());
                for (image, amplitude) in images.iter().zip(amplitudes) {
                    let at = place(image.as_str().unwrap(), position);
                    for (sum, v) in sum.iter_mut().zip(amplitude.as_array().unwrap()) {
                        let v = Complex64::new(number(&v[0]), number(&v[1]));
                        *sum += occ * of * v * cis(dot(q, at));
                    }
                }
            }
        }
        sum
    }
}

/// The same of moments by size and angles, taken from the parameters, in a cell with c at right
/// angles to a and b.
fn sum_of_angles(project: &Project, gamma: f64, wave: usize, q: [f64; 3]) -> Vector {
    let suffix = match wave {
        0 => String::new(),
        _ => format!("_{}", wave + 1),
    };
    let mut sum = [Complex64::ZERO; 3];
    for atom in project.atoms() {
        let form = atom["form"].as_str().unwrap();
        let [name, site, image] =
            ["name", "site", "image"].map(|key| atom[key].as_str().unwrap().to_owned());
        let occ = project.value(&format!("Moments/{site}/occ"));
        let factor = occ * cis(dot(q, place(&image, X)));
        if form == "helix" {
            let [size, isize, theta, phi, chi] = ["size", "isize", "theta", "phi", "chi"]
                .map(|last| project.value(&format!("Moments/{name}/{last}{suffix}")));
            let parts = helical_parts([size, isize, chi], [phi, theta], gamma);
            for (i, sum) in sum.iter_mut().enumerate() {
                *sum += factor * Complex64::new(parts[0][i], parts[1][i]);
            }
            continue;
        }
        assert_eq!(form, "spherical");
        for (letter, unit) in [("", Complex64::ONE), ("i", Complex64::I)] {
            let of = |last: &str| format!("Moments/{name}/{letter}{last}{suffix}");
            if project.parameters().get(&of("size")).is_none() {
                continue;
            }
            let [size, theta, phi] = ["size", "theta", "phi"].map(|last| project.value(&of(last)));
            for (sum, v) in sum.iter_mut().zip(along_axes([size, phi, theta], gamma)) {
                *sum += factor * unit * v;
            }
        }
    }
    sum
}

/// `Hel` 2 of the program: Mr·u and Mi·v, by its three rotations.
fn helical_parts([mr, mi, chi]: [f64; 3], [phi, theta]: [f64; 2], gamma: f64) -> [[f64; 3]; 2] {
    let [sp, cp] = [phi.to_radians().sin(), phi.to_radians().cos()];
    let [st, ct] = [theta.to_radians().sin(), theta.to_radians().cos()];
    let [sc, cc] = [chi.to_radians().sin(), chi.to_radians().cos()];
    let u = [cp * ct * cc - sp * sc, sp * ct * cc + cp * sc, -st * cc];
    let v = [-sp * cc - cp * ct * sc, cp * cc - sp * ct * sc, st * sc];
    let [sg, cg] = [gamma.to_radians().sin(), gamma.to_radians().cos()];
    [(mr, u), (mi, v)].map(|(size, [x, y, z])| {
        let along_b = size * y / sg;
        [size * x - along_b * cg, along_b, size * z]
    })
}

fn along_axes([size, phi, theta]: [f64; 3], gamma: f64) -> [f64; 3] {
    let [phi, theta, gamma] = [phi, theta, gamma].map(f64::to_radians);
    let along_b = size * theta.sin() * phi.sin() / gamma.sin();
    let along_a = size * theta.sin() * phi.cos() - along_b * gamma.cos();
    [along_a, along_b, size * theta.cos()]
}

/// An operator of the control file, with what it makes of the moment.
struct Operator {
    position: &'static str,
    moment: [[f64; 3]; 3],
    phase: f64,
}

fn diagonal(position: &'static str, d: [f64; 3], phase: f64) -> Operator {
    let moment = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { d[i] } else { 0.0 }));
    Operator {
        position,
        moment,
        phase,
    }
}

/// The program's sum over its operators, eq. 3.50 of its manual without p, f and ½:
/// Σ M·(R + iI)·exp 2πi[q·(Sx + t) − φ − MagPh].
fn program(operators: &[Operator], [r, i]: [[f64; 3]; 2], of_atom: f64, q: [f64; 3]) -> Vector {
    let mut sum = [Complex64::ZERO; 3];
    for operator in operators {
        let factor = cis(dot(q, place(operator.position, X)) - operator.phase - of_atom);
        for (sum, row) in sum.iter_mut().zip(operator.moment) {
            *sum += Complex64::new(dot(row, r), dot(row, i)) * factor;
        }
    }
    sum
}

#[track_caller]
fn same(a: Vector, b: Vector) {
    let differ = a.iter().zip(b).any(|(a, b)| (a - b).norm() > 1.0e-6);
    assert!(!differ, "{a:?} for {b:?}");
}

const NODES: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 2.0],
    [-2.0, 1.0, 1.0],
    [0.0, 3.0, -1.0],
];

fn plus(h: [f64; 3], k: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| h[i] + k[i])
}

fn screw() -> [Operator; 2] {
    [
        diagonal("x,y,z", [1.0; 3], 0.0),
        diagonal("-x,y+1/2,-z+1/2", [-1.0, 1.0, -1.0], 0.0),
    ]
}

/// The second phase with its intensities extracted instead of moments, by this Irf.
fn extracted(irf: i32) -> String {
    let header = format!("   0   0   0 0.0 0.0 1.0   2  {irf}   0   0   0   0.000   1   7   0");
    let text = with(
        MOMENTS,
        &[
            (HEADER, &header),
            ("!Nsym Cen Laue MagMat\n", ""),
            (OPERATORS, ""),
            (ATOM, ""),
            (VECTOR, "   0.0 0.31 0.0\n    0.0 21.0 0.0\n"),
        ],
    );
    let (nuclei, moments) = text.split_at(text.find("\nMoments\n").unwrap());
    nuclei.to_owned() + &moments.replace("      11.00000 ", "       0.00000 ")
}

fn beside_a_list(irf: i32, list: Option<&str>) -> Result<toml::Table, String> {
    converted(&extracted(irf), list)
}

fn converted(text: &str, list: Option<&str>) -> Result<toml::Table, String> {
    converted_with_files(text, list).map(|files| files[0].1.parse().unwrap())
}

fn converted_with_files(text: &str, list: Option<&str>) -> Result<Vec<(String, String)>, String> {
    let pcr = Pcr::parse(text).unwrap().pcr;
    let intensities = list.map(|text| (2, text.to_owned()));
    let input = Input {
        intensities: intensities.into_iter().collect(),
        ..Input::default()
    };
    convert_with(&pcr, &[input], &Options::default())
        .map(|made| made.files)
        .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect())
}

#[test]
fn satellites_of_x_rays_are_extracted_too() {
    let text = with(
        &extracted(-1),
        &[("\n   1   7   2   2", "\n   0   7   2   2")],
    );
    let project = converted(&text, None).unwrap_or_else(|reasons| panic!("{reasons}"));
    assert!(project["instrument"].get("radiation").is_none());
    let phase = &project["phase"][1];
    assert_eq!(phase["lebail"].as_bool(), Some(true));
    assert_eq!(phase["magnetic"]["waves"].to_string(), "[[0.0, 0.31, 0.0]]");
}

#[test]
fn satellites_are_extracted_beside_a_structure() {
    let of = |irf, list| beside_a_list(irf, list).unwrap_or_else(|reasons| panic!("{reasons}"));
    let project = of(-1, None);
    let phases = project["phase"].as_array().unwrap();
    assert!(phases[0].get("lebail").is_none());
    assert_eq!(phases[1]["lebail"].as_bool(), Some(true));
    let magnetic = &phases[1]["magnetic"];
    assert_eq!(magnetic["waves"].to_string(), "[[0.0, 0.31, 0.0]]");
    assert!(magnetic["moments"]["atoms"].as_array().unwrap().is_empty());
    let all = project["parameters"].as_table().unwrap();
    assert_eq!(all["Moments/ky"]["refine"].as_bool(), Some(true));
    assert!(all.contains_key("Nuclei/scale") && !all.contains_key("Moments/scale"));

    let has_main = |project: &toml::Table| project["phase"][1]["magnetic"]["nuclear"].as_bool();
    let title =
        "Made up\n 2 0 0.00 SPGr: P -1\nNumber of propagation vectors: 1\n 1 0.0 0.31 0.0\n";
    let satellites = format!("{title} 0 1 0 1 2 5.0\n 0 1 0 -1 2 4.0\n");
    let mixed = format!("{satellites} 0 1 1 0 2 7.0\n");
    assert_eq!(has_main(&project), Some(false));
    assert_eq!(has_main(&of(0, None)), Some(true));
    assert_eq!(has_main(&of(2, Some(&satellites))), Some(false));
    assert_eq!(has_main(&of(2, Some(&mixed))), Some(true));
    let listed = converted_with_files(&extracted(2), Some(&mixed)).unwrap();
    let list = listed.iter().find(|(name, _)| name == "Moments.hkl");
    assert_eq!(list.unwrap().1, "0 1.31 0 5\n0 1 1 7\n");
    let refused = beside_a_list(2, None).unwrap_err();
    assert!(
        refused.contains("Irf") && refused.contains("missing"),
        "{refused}"
    );
}

#[test]
fn printing_loses_nothing() {
    let k = vectors(&[[0.3, 0.0, 0.1]]);
    let general = atom("Fe", 1, [1.0, 2.0, 3.0], [0.5, 0.0, -0.5], 0.125);
    let numeric = " 1 1 1 1\n 1 0 0 0.0 0 1 0 0.0 0 0 1 0.0\n 1 0 0 0 1 0 0 0 1 0.0\n";
    let basis = " 1 1 1 -1 3\n 0 0 1\nSYMM x,y,z\nBASR 1 0 0 0 1 0 0 0 1\nBASI 0 0 0 0 0 0 0 0 0\n";
    let texts = [
        MOMENTS.to_owned(),
        with(
            MOMENTS,
            &[
                (HEADER, &control(1, 1, -1, 1)),
                (OPERATORS, numeric),
                (VECTOR, &k),
            ],
        ),
        with(
            MOMENTS,
            &[
                (HEADER, &control(1, -2, -1, 1)),
                (OPERATORS, basis),
                (ATOM, &general),
                (VECTOR, &k),
            ],
        ),
        with(MOMENTS, &[(HEADER, &control(-1, -1, 1, 1))]),
        mixed("1 1", ""),
    ];
    for text in texts {
        let pcr = Pcr::parse(&text).unwrap().pcr;
        assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);
    }
}

#[test]
fn moments_of_a_doubled_cell() {
    let project = project(MOMENTS);
    let k = [0.5, 0.0, 0.0];
    for h in NODES {
        let q = plus(h, k);
        let expected = program(&screw(), [[2.0, 1.0, -0.5], [0.0; 3]], 0.0, q);
        same(project.sum(0, q), expected);
    }
    let magnetic = project.magnetic();
    assert_eq!(magnetic["nuclear"].as_bool(), Some(false));
    assert_eq!(magnetic["operations"].as_array().unwrap().len(), 0);
    let tie = &project.parameters()["Moments/scale"];
    assert_eq!(tie["tie"].as_str(), Some("{Nuclei/scale}"));
    let is_free = |name: &str| project.parameters()[name].get("refine").is_some();
    assert!(is_free("Moments/Fe/c1") && is_free("Moments/Fe/c2") && !is_free("Moments/Fe/c3"));
    let form_factor = &project.sites()[0]["form_factor"];
    assert_eq!(form_factor["ion"].as_str(), Some("Fe3+"));
    assert_eq!(number(&form_factor["c2"]), 0.0);
    let table = project
        .files
        .iter()
        .find(|(name, _)| name == "magnetic_form_factors.json");
    assert_eq!(table.unwrap().1, TABLE);
}

/// The other part of the coefficient and the vector move nothing where k is half a node.
#[test]
fn what_no_reflection_sees_is_not_a_parameter() {
    let project = project(MOMENTS);
    let names: Vec<&String> = project.parameters().keys().collect();
    let hidden = |n: &&&String| n.starts_with("Moments/Fe/s") || n.starts_with("Moments/k");
    assert_eq!(names.iter().filter(hidden).count(), 0, "{names:?}");
}

#[test]
fn matrices_in_numbers_with_a_phase() {
    let numeric = " 2 1 1 1
 1 0 0 0.0  0 1 0 0.0  0 0 1 0.0
 1 0 0  0 1 0  0 0 1  0.0
 -1 0 0 0.0  0 1 0 0.5  0 0 -1 0.5
 0 1 0  1 0 0  0 0 -1  0.25
";
    let (r, i) = ([1.0, 2.0, 0.0], [0.0, 0.5, 1.5]);
    let k = [0.3, 0.0, 0.1];
    let text = with(
        MOMENTS,
        &[
            (HEADER, &control(1, 1, -1, 1)),
            (OPERATORS, numeric),
            (ATOM, &atom("Fe", -1, r, i, 0.1)),
            (VECTOR, &vectors(&[k])),
        ],
    );
    let project = project(&text);
    let mut second = diagonal("-x,y+1/2,-z+1/2", [0.0, 0.0, -1.0], 0.25);
    second.moment[0] = [0.0, 1.0, 0.0];
    second.moment[1] = [1.0, 0.0, 0.0];
    let operators = [diagonal("x,y,z", [1.0; 3], 0.0), second];
    for h in NODES {
        let q = plus(h, k);
        same(project.sum(0, q), program(&operators, [r, i], 0.1, q));
    }
}

#[test]
fn effective_moments_of_a_wave_and_its_opposite() {
    let command = "\nMoments\nCOMMANDS\n eff_moment\nEND COMMANDS\n";
    let k = [[0.31, 0.0, 0.1], [0.0, 0.0, 0.23]];
    for count in [1, 2] {
        let given = [
            (HEADER, &*control(1, -1, -(count as i32), 1)),
            (VECTOR, &*vectors(&k[..count])),
        ];
        let text = with(MOMENTS, &given);
        let plain = project(&text);
        let effective = project(&with(&text, &[("\nMoments\n", command)]));
        for (wave, &own) in k[..count].iter().enumerate() {
            let q = plus([1.0, 0.0, 2.0], own);
            let size = (2.0 * count as f64).sqrt();
            let expected = plain.sum(wave as i64, q).map(|v| v * size);
            same(effective.sum(wave as i64, q), expected);
        }
    }
    let alone = project(&with(MOMENTS, &[("\nMoments\n", command)]));
    assert!(
        alone.notes.contains("without a negative Nvk"),
        "{}",
        alone.notes
    );
}

#[test]
fn position_and_moment_on_one_line() {
    let shub = "   2   1   1   1
SHUB x,y,z   u,v,w
SHUB -x,y+1/2,-z+1/2   -u,v,-w
";
    let one = project(&with(
        MOMENTS,
        &[(HEADER, &control(1, 2, 1, 1)), (OPERATORS, shub)],
    ));
    assert_eq!(one.toml, project(MOMENTS).toml);
}

/// The operators that `Cen` 2 adds carry the opposite phase, that of the atom too, and the
/// imaginary components do not count.
#[test]
fn a_centre_of_symmetry_with_a_propagation_vector() {
    let r = [2.0, 1.0, -0.5];
    let k = [0.31, 0.17, 0.0];
    let own = "   2   2   1   1
SYMM x,y,z
MSYM u,v,w,0.0
SYMM -x,y+1/2,-z+1/2
MSYM -u,v,-w,0.13
";
    let turned = [-1.0, 1.0, -1.0];
    let text = |phase: f64, code: &str| {
        let atom = atom("Fe", 0, r, [0.5, -1.0, 1.5], phase);
        let last = atom.rfind(" 0").unwrap();
        let atom = format!("{} {code}\n", &atom[..last]);
        with(
            MOMENTS,
            &[
                (HEADER, &control(1, -1, -1, 1)),
                (OPERATORS, own),
                (ATOM, &atom),
                (VECTOR, &vectors(&[k])),
            ],
        )
    };
    for (phase, code) in [(0.0, "0"), (0.2, "0"), (0.2, "51.0")] {
        let operators = [
            diagonal("x,y,z", [1.0; 3], phase),
            diagonal("-x,y+1/2,-z+1/2", turned, phase + 0.13),
            diagonal("-x,-y,-z", [1.0; 3], -phase),
            diagonal("x,-y-1/2,z-1/2", turned, -phase - 0.13),
        ];
        let project = project(&text(phase, code));
        assert!(project.notes.contains("imaginary components"));
        for h in NODES {
            let q = plus(h, k);
            same(
                project.sum(0, q),
                program(&operators, [r, [0.0; 3]], 0.0, q),
            );
        }
    }
}

#[test]
fn basis_functions_with_an_imaginary_coefficient() {
    let basis = "   2   1   1  -1   2
  0  1
SYMM x,y,z
BASR   1  0  0   0  1  0
BASI   0  0  0   0  0  1
SYMM -x,y+1/2,-z+1/2
BASR   1  0  0   0 -1  0
BASI   0  1  0   0  0  1
";
    let (c1, c2, k) = (1.5, -0.7, [0.3, 0.0, 0.1]);
    let text = with(
        MOMENTS,
        &[
            (HEADER, &control(1, -2, -1, 1)),
            (OPERATORS, basis),
            (ATOM, &atom("Fe", 0, [c1, c2, 0.0], [0.0; 3], 0.0)),
            (VECTOR, &vectors(&[k])),
        ],
    );
    let project = project(&text);
    let i = Complex64::I;
    let zero = Complex64::ZERO;
    let one = Complex64::ONE;
    let functions = [
        ("x,y,z", [[one, zero, zero], [zero, one, i]]),
        ("-x,y+1/2,-z+1/2", [[one, i, zero], [zero, -one, i]]),
    ];
    for h in NODES {
        let q = plus(h, k);
        let mut expected = [zero; 3];
        for (position, [first, second]) in functions {
            let factor = cis(dot(q, place(position, X)));
            for (sum, (a, b)) in expected.iter_mut().zip(first.into_iter().zip(second)) {
                *sum += (c1 * a + i * c2 * b) * factor;
            }
        }
        same(project.sum(0, q), expected);
    }

    // A centre of symmetry puts the conjugate at −x, and the program takes the mean of the two.
    let own = basis.replacen("2   1   1", "2   2   1", 1);
    let centred = self::project(&with(&text, &[(basis, &own)]));
    let scale = "Moments/scale";
    assert!((centred.value(scale) / project.value(scale) - 0.25).abs() < 1.0e-9);
    for h in NODES {
        let q = plus(h, k);
        let both = project.sum(0, q).map(|v| Complex64::from(2.0 * v.re));
        same(centred.sum(0, q), both);
    }
}

/// k and −k as two vectors, the second also by a node of the lattice away, are one wave.
#[test]
fn a_pair_given_as_two_vectors() {
    let (r, i, k) = ([1.0, 0.0, 0.5], [0.0, 1.0, 0.0], [0.3, 0.0, 0.1]);
    let away = i.map(|v: f64| -v);
    let text = |second: [f64; 3], i: [f64; 3], phase: f64| {
        with(
            MOMENTS,
            &[
                (HEADER, &control(1, -1, 2, 2)),
                (
                    ATOM,
                    &(atom("Fe1", 1, r, i, 0.1) + &atom("Fe2", 2, r, away, phase)),
                ),
                (VECTOR, &vectors(&[k, second])),
            ],
        )
    };
    for second in [[-0.3, 0.0, -0.1], [0.7, 0.0, 0.9]] {
        let project = project(&text(second, i, -0.1));
        assert_eq!(project.magnetic()["waves"].as_array().unwrap().len(), 1);
        assert_eq!(project.sites().len(), 1);
        for h in NODES {
            let q = plus(h, k);
            same(project.sum(0, q), program(&screw(), [r, i], 0.1, q));
        }
        let reason = refusal(&text(second, i, 0.1));
        assert!(reason.contains("no real moment"), "{reason}");
    }
}

const CELL: &str = "90.000000 102.000000  90.000000";

#[test]
fn spherical_components() {
    let text = with(
        MOMENTS,
        &[
            (HEADER, &control(-1, -1, 1, 1)),
            ("SYMM -x,y+1/2,-z+1/2", "SYMM -x,-y,z+1/2"),
            ("MSYM -u,v,-w,0.0", "MSYM -u,-v,w,0.0"),
            (ATOM, &atom("Fe", 0, [3.0, 40.0, 70.0], [0.0; 3], 0.0)),
            (NUCLEI, &NUCLEI.replace("P 21/c", "P -1  ")),
        ],
    );
    let oblique = with(MOMENTS, &[(HEADER, &control(-1, -1, 1, 1))]);
    let reason = refusal(&oblique);
    assert!(reason.contains("right angles"), "{reason}");
    let project = project(&text.replace(CELL, "90.000000  90.000000 120.000000"));
    // x along a, z along c, and b at γ to a.
    let r = along_axes([3.0, 40.0, 70.0], 120.0);
    let operators = [
        diagonal("x,y,z", [1.0; 3], 0.0),
        diagonal("-x,-y,z+1/2", [-1.0, -1.0, 1.0], 0.0),
    ];
    for h in NODES {
        let q = plus(h, [0.5, 0.0, 0.0]);
        same(
            project.sum(0, q),
            program(&operators, [r, [0.0; 3]], 0.0, q),
        );
    }
}

/// Spherical components with codewords, in a cell with a right angle or `gamma` between a and b.
fn turning(gamma: &str, operators: [&str; 2], atoms: &str, waves: i32) -> String {
    let count = atoms.matches("MFE3").count();
    with(
        MOMENTS,
        &[
            (HEADER, &control(-1, -1, waves, count)),
            ("SYMM -x,y+1/2,-z+1/2", operators[0]),
            ("MSYM -u,v,-w,0.0", operators[1]),
            (ATOM, atoms),
            (NUCLEI, &NUCLEI.replace("P 21/c", "P -1  ")),
        ],
    )
    .replace(CELL, &format!("90.000000  90.000000 {gamma}"))
}

/// The same with the codes of R and I.
fn coded(label: &str, r: [f64; 3], i: [f64; 3], phase: f64, codes: [[f64; 3]; 2]) -> String {
    let text = |v: [f64; 3]| format!("{} {} {}", v[0], v[1], v[2]);
    let [of_r, of_i] = codes.map(text);
    with(
        &atom(label, 0, r, i, phase),
        &[
            ("\n 0 0 0 0 0 0 0 0\n", &format!("\n 0 0 0 0 0 {of_r}\n")),
            ("\n 0 0 0 0 0 0 0\n", &format!("\n {of_i} 0 0 0 0\n")),
        ],
    )
}

#[test]
fn angles_keep_a_fixed_size_and_shared_codewords() {
    let atoms = [
        coded(
            "Fe",
            [3.0, 40.0, 70.0],
            [0.0; 3],
            0.0,
            [[0.0, 21.0, 31.0], [0.0; 3]],
        ),
        coded(
            "Ho",
            [-2.0, 220.0, 50.0],
            [0.0; 3],
            0.0,
            [[41.0, 20.5, 0.0], [0.0; 3]],
        ),
    ]
    .concat();
    let project = project(&turning(
        " 90.000000",
        ["SYMM -x,y+1/2,-z+1/2", "MSYM -u,v,-w,0.0"],
        &atoms,
        1,
    ));
    assert_eq!(project.atoms().len(), 4);
    for name in ["Fe/size", "Fe_2/size", "Ho/theta", "Ho_2/theta"] {
        let entry = project.entry(&format!("Moments/{name}"));
        assert!(
            entry.get("refine").is_none() && entry.get("tie").is_none(),
            "{name}"
        );
    }
    for name in ["Fe/phi", "Fe/theta", "Ho/size"] {
        assert!(
            project
                .entry(&format!("Moments/{name}"))
                .get("refine")
                .is_some(),
            "{name}"
        );
    }
    assert_eq!(
        project.tie("Moments/Fe_2/phi"),
        ("{Moments/Fe/phi}", -1.0, -180.0)
    );
    assert_eq!(
        project.tie("Moments/Fe_2/theta"),
        ("{Moments/Fe/theta}", -1.0, 180.0)
    );
    assert_eq!(
        project.tie("Moments/Ho/phi"),
        ("{Moments/Fe/phi}", 0.5, 200.0)
    );
    assert_eq!(
        project.tie("Moments/Ho_2/size"),
        ("{Moments/Ho/size}", 1.0, 0.0)
    );
    let [fe, ho] = [[3.0, 40.0, 70.0], [-2.0, 220.0, 50.0]].map(|of| along_axes(of, 90.0));
    // Two ions at one place have half of it each.
    let r = std::array::from_fn(|i| 0.5 * (fe[i] + ho[i]));
    for h in NODES {
        let q = plus(h, [0.5, 0.0, 0.0]);
        same(
            sum_of_angles(&project, 90.0, 0, q),
            program(&screw(), [r, [0.0; 3]], 0.0, q),
        );
    }
}

#[test]
fn a_quarter_turn_of_the_phase_gives_one_part_to_the_other() {
    let (r, i) = ([3.0, 40.0, 70.0], [1.5, 130.0, 90.0]);
    let codes = [[41.0, 21.0, 31.0], [41.0, 21.0, 0.0]];
    let text = turning(
        "120.000000",
        ["SYMM -x,-y,z+1/2", "MSYM -u,-v,w,0.25"],
        &coded("Fe", r, i, 0.0, codes),
        -1,
    );
    let text = with(&text, &[(VECTOR, &vectors(&[[0.31, 0.0, 0.0]]))]);
    let project = project(&text);
    let parts = [r, i].map(|of| along_axes(of, 120.0));
    let operators = [
        diagonal("x,y,z", [1.0; 3], 0.0),
        diagonal("-x,-y,z+1/2", [-1.0, -1.0, 1.0], 0.25),
    ];
    for h in NODES {
        let q = plus(h, [0.31, 0.0, 0.0]);
        same(
            sum_of_angles(&project, 120.0, 0, q),
            program(&operators, parts, 0.0, q),
        );
    }
    // −i(R + iI) = I − iR.
    assert_eq!(
        project.tie("Moments/Fe_2/size"),
        ("{Moments/Fe/size}", 1.0, -1.5)
    );
    assert_eq!(
        project.tie("Moments/Fe_2/isize"),
        ("{Moments/Fe/size}", 1.0, 0.0)
    );
    assert_eq!(project.tie("Moments/Fe_2/itheta").1, -1.0);
}

#[test]
fn angles_refined_with_the_phase_of_the_ion_become_components() {
    let r = [3.0, 40.0, 70.0];
    let codes = [[0.0, 21.0, 31.0], [0.0; 3]];
    let of = |phase: &str| {
        let ions = [0.0, 0.1].map(|phase| coded("Fe", r, [0.0; 3], phase, codes));
        let second = ions[1]
            .replacen("Fe ", "Ho ", 1)
            .replace("0 0 0 0 0 0 0\n", &format!("0 0 0 0 0 0 {phase}\n"));
        let text = turning(
            " 90.000000",
            ["SYMM -x,-y,z+1/2", "MSYM -u,-v,w,0.0"],
            &[ions[0].clone(), second].concat(),
            -1,
        );
        convert(
            &with(&text, &[(VECTOR, &vectors(&[[0.31, 0.0, 0.0]]))]),
            Some(TABLE),
        )
        .unwrap()
    };
    assert_eq!(of("0").atoms().len(), 4);
    let components = of("51.0");
    assert_eq!(components.sites().len(), 2);
    assert!(components.entry("Moments/Fe/c1").get("refine").is_some());
}

/// The group of these has its axis along a + c, for which the engine has no cell.
#[test]
fn moments_under_an_operator_that_swaps_axes() {
    let r = [3.0, 40.0, 70.0];
    let of = |codes: [f64; 3]| {
        let ion = coded("Fe", r, [0.0; 3], 0.0, [codes, [0.0; 3]]);
        let ion = ion.replacen("\n 0 0 0 0 0 ", "\n 51.00 0 0 0 0 ", 1);
        let text = turning(
            " 90.000000",
            ["SYMM z,-y+1/2,x", "MSYM w,-v,u,0.0"],
            &ion,
            1,
        );
        let text = with(&text, &[(VECTOR, &vectors(&[[0.0, 0.5, 0.0]]))]);
        // a and c have to be equal.
        assert!(refusal(&text).contains("does not go with the operators"));
        project(&text.replace("7.400000   6.100000", "7.400000   5.200000"))
    };
    let swap = Operator {
        position: "z,-y+1/2,x",
        moment: [[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]],
        phase: 0.0,
    };
    let operators = [diagonal("x,y,z", [1.0; 3], 0.0), swap];
    let check = |sum: &dyn Fn([f64; 3]) -> Vector| {
        for h in NODES {
            let q = plus(h, [0.0, 0.5, 0.0]);
            let expected = program(&operators, [along_axes(r, 90.0), [0.0; 3]], 0.0, q);
            same(sum(q), expected);
        }
    };
    let fixed = of([0.0; 3]);
    assert_eq!(fixed.sites().len(), 1);
    check(&|q| fixed.sum(0, q));

    let turned = of([41.0, 21.0, 31.0]);
    check(&|q| turned.sum(0, q));
    for name in ["Fe/c1", "Fe/c2", "Fe/c3"] {
        let entry = turned.entry(&format!("Moments/{name}"));
        assert!(entry.get("refine").is_some(), "{name}");
    }
}

/// A threefold axis along the diagonal of a cube, which does not turn the angles by a constant.
#[test]
fn angles_that_an_operator_mixes_become_components() {
    let r = [3.0, 40.0, 70.0];
    let operators = "   3   1   1   1
SYMM x,y,z
MSYM u,v,w,0.0
SYMM z,x,y
MSYM w,u,v,0.0
SYMM y,z,x
MSYM v,w,u,0.0
";
    let of = |codes: [f64; 3]| {
        let ion = coded("Fe", r, [0.0; 3], 0.0, [codes, [0.0; 3]]);
        let text = with(
            MOMENTS,
            &[
                (HEADER, &control(-1, -1, 1, 1)),
                (OPERATORS, operators),
                (ATOM, &ion),
                (VECTOR, &vectors(&[[0.5; 3]])),
                (NUCLEI, &NUCLEI.replace("P 21/c", "P -1  ")),
            ],
        );
        let text = text.replace(CELL, "90.000000  90.000000  90.000000");
        project(&text.replace("7.400000   6.100000", "5.200000   5.200000"))
    };
    let turn = |position, columns: [usize; 3]| Operator {
        position,
        moment: columns.map(|j| std::array::from_fn(|i| f64::from(u8::from(i == j)))),
        phase: 0.0,
    };
    let operators = [
        turn("x,y,z", [0, 1, 2]),
        turn("z,x,y", [2, 0, 1]),
        turn("y,z,x", [1, 2, 0]),
    ];
    for codes in [[0.0, 21.0, 31.0], [41.0, 21.0, 31.0]] {
        let project = of(codes);
        assert_eq!(project.sites().len(), 1);
        assert_eq!(project.sites()[0]["images"].as_array().unwrap().len(), 3);
        for name in ["c1", "c2", "c3"] {
            let entry = project.entry(&format!("Moments/Fe/{name}"));
            assert!(entry.get("refine").is_some(), "{name}");
        }
        for h in NODES {
            let q = plus(h, [0.5; 3]);
            let expected = program(&operators, [along_axes(r, 90.0), [0.0; 3]], 0.0, q);
            same(project.sum(0, q), expected);
        }
    }
}

const SINGLE: &str = "   1   1   1   1
SYMM x,y,z
MSYM u,v,w,0.0
";

/// A phase of cones about `axis`, with Irf 0: `Mom Phic Phase` of each atom and its codes.
fn conical(axis: [f64; 2], codes_of_axis: [f64; 2], atoms: &[([f64; 3], [f64; 3])]) -> String {
    let records = atoms
        .iter()
        .zip(["Fe", "Ho"])
        .map(|((cone, codes), label)| {
            let [phi, theta] = axis;
            let [of_phi, of_theta] = codes_of_axis;
            let codes = [*codes, [of_phi, of_theta, 0.0]];
            coded(label, *cone, [phi, theta, 0.0], 0.0, codes)
        });
    let control = control(5, -1, -1, atoms.len()).replace("5  -1  -1", "5   0  -1");
    with(
        MOMENTS,
        &[
            (HEADER, &control),
            (OPERATORS, SINGLE),
            (ATOM, &records.collect::<String>()),
            (VECTOR, &vectors(&[[0.0, 0.12, 0.31]])),
            (NUCLEI, &NUCLEI.replace("P 21/c", "P -1  ")),
        ],
    )
    .replace(CELL, "90.000000  90.000000 120.000000")
}

/// Hastings and Corliss: along the axis `Mom` cos β, across it `Mom` sin β turned by
/// `Phase` + k·(r + L).
#[test]
fn cones_turn_about_their_axis_from_cell_to_cell() {
    let k = [0.0, 0.12, 0.31];
    for axis in [[0.0, 0.0], [0.0, 180.0], [35.0, 70.0]] {
        for cone in [[3.0, 40.0, 0.2], [-2.5, 130.0, 0.0], [2.0, 90.0, 0.7]] {
            let text = conical(axis, [0.0; 2], &[(cone, [0.0; 3])]);
            let pcr = Pcr::parse(&text).unwrap().pcr;
            assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);
            let project = project(&text);
            let of = |name: &str| project.value(&format!("Moments/Fe/{name}"));
            let part = |letter: &str, suffix: &str| {
                let of = |last: &str| of(&format!("{letter}{last}{suffix}"));
                along_axes([of("size"), of("phi"), of("theta")], 120.0)
            };
            let (mean, real, imaginary) = (part("", ""), part("", "_2"), part("i", "_2"));
            let [size, beta, phase] = cone;
            let [phi, theta] = axis;
            let (sin, cos) = f64::to_radians(beta).sin_cos();
            for cell in [[0.0; 3], [0.0, 1.0, 0.0], [2.0, 0.0, 1.0], [0.0, 0.0, 5.0]] {
                let (s, c) = (TAU * dot(k, cell)).sin_cos();
                let turn = TAU * (phase + dot(k, plus(X, cell)));
                let along = along_axes([size * cos, phi, theta], 120.0);
                let first = along_axes([size * sin, phi, theta + 90.0], 120.0);
                let second = along_axes([size * sin, phi + 90.0, 90.0], 120.0);
                for i in 0..3 {
                    let own = mean[i] + c * real[i] + s * imaginary[i];
                    let program = along[i] + turn.cos() * first[i] + turn.sin() * second[i];
                    assert!((own - program).abs() < 1.0e-7, "{own} for {program}");
                }
            }
        }
    }
}

/// With a refined axis, or a phase about one that is not along c, a cone goes as a helix.
#[test]
fn a_cone_turns_with_its_axis_and_about_it() {
    let k = [0.0, 0.12, 0.31];
    let axes = SphericalAxes::new([5.0, 5.0, 5.2, 90.0, 90.0, 120.0]).unwrap();
    for axis in [[35.0, 70.0], [35.0, 120.0]] {
        for cone in [[3.0, 40.0, 0.2], [-2.5, 130.0, 0.1], [2.0, 150.0, 0.7]] {
            let codes = [0.0, 0.0, 61.0];
            let atoms = [(cone, codes), (cone, [0.0; 3])];
            let project = project(&conical(axis, [41.0, 51.0], &atoms));
            let of = |last: &str| project.value(&format!("Moments/Fe/{last}"));
            let mean = axes.components(Spherical {
                size: of("size"),
                theta: of("theta"),
                phi: of("phi"),
            });
            let [real, imaginary] = axes.helix_components(Helix {
                sizes: [of("size_2"), of("isize_2")],
                theta: of("theta_2"),
                phi: of("phi_2"),
                chi: of("chi_2"),
            });
            let [size, beta, phase] = cone;
            let [phi, theta] = axis;
            let (sin, cos) = f64::to_radians(beta).sin_cos();
            for cell in [[0.0; 3], [0.0, 1.0, 0.0], [2.0, 0.0, 1.0]] {
                let (s, c) = (TAU * dot(k, cell)).sin_cos();
                let turn = TAU * (phase + dot(k, plus(X, cell)));
                let along = along_axes([size * cos, phi, theta], 120.0);
                let first = along_axes([size * sin, phi, theta + 90.0], 120.0);
                let second = along_axes([size * sin, phi + 90.0, 90.0], 120.0);
                for i in 0..3 {
                    let own = mean[i] + c * real[i] + s * imaginary[i];
                    let program = along[i] + turn.cos() * first[i] + turn.sin() * second[i];
                    assert!((own - program).abs() < 1.0e-7, "{own} for {program}");
                }
            }
            // One axis for both parts and both atoms.
            let mut free = 0;
            for angle in ["theta", "phi"] {
                for name in ["Fe", "Ho"] {
                    for suffix in ["", "_2"] {
                        let entry = project.entry(&format!("Moments/{name}/{angle}{suffix}"));
                        free += usize::from(entry.get("tie").is_none());
                        assert!(entry.get("tie").is_some() || entry.get("refine").is_some());
                    }
                }
            }
            assert_eq!(free, 2);
            let chi = project.entry("Moments/Fe/chi_2");
            assert!(chi.get("refine").is_some(), "{chi}");
            let still = project.entry("Moments/Ho/chi_2");
            assert!(still.get("refine").is_none() && still.get("tie").is_none());
        }
    }
}

#[test]
fn a_cone_has_effective_moments_and_no_operators() {
    let text = conical([35.0, 70.0], [0.0; 2], &[([3.0, 40.0, 0.2], [0.0; 3])]);
    let plain = project(&text);
    let command = "\nMoments\nCOMMANDS\n eff_moment\nEND COMMANDS\n";
    let effective = project(&with(&text, &[("\nMoments\n", command)]));
    let more = SINGLE.replace("   1   1   1   1", "   2   1   1   1")
        + "SYMM -x,-y,z+1/2\nMSYM -u,-v,w,0.0\n";
    let doubled = project(&with(&text, &[(SINGLE, &more)]));
    assert!(doubled.notes.contains("no operators"), "{}", doubled.notes);
    // As the manual writes it.
    let none = project(&with(&text, &[(SINGLE, "   0   1   1   0\n")]));
    assert!(!none.notes.contains("no operators"), "{}", none.notes);
    assert_eq!(
        none.value("Moments/Fe/phi_2"),
        plain.value("Moments/Fe/phi_2")
    );
    for name in ["size", "phi", "size_2", "theta_2", "iphi_2"] {
        let of = |project: &Project| project.value(&format!("Moments/Fe/{name}"));
        let by = if name.starts_with("size") {
            2.0_f64.sqrt()
        } else {
            1.0
        };
        assert!((of(&effective) - by * of(&plain)).abs() < 1.0e-9, "{name}");
        assert_eq!(of(&doubled), of(&plain), "{name}");
    }
}

#[test]
fn codewords_of_a_cone() {
    let size = |codes| conical([0.0; 2], [0.0; 2], &[([4.0, 60.0, 0.2], codes)]);
    let only_size = project(&size([41.0, 0.0, 51.0]));
    let gains = ["size", "size_2", "isize_2"].map(|last| {
        let entry = only_size.entry(&format!("Moments/Fe/{last}"));
        entry.get("factor").map_or(1.0, number)
    });
    let ratio = f64::to_radians(60.0).tan();
    assert_eq!(gains[0], 1.0);
    assert!((gains[1] - ratio).abs() < 1.0e-9 && (gains[2] - ratio).abs() < 1.0e-9);
    let (master, factor, offset) = only_size.tie("Moments/Fe/iphi_2");
    assert_eq!((master, factor), ("{Moments/Fe/phi_2}", 1.0));
    assert!((offset.rem_euclid(360.0) - 90.0).abs() < 1.0e-9);

    let both = project(&size([41.0, 51.0, 0.0]));
    for last in ["size", "size_2"] {
        let entry = both.entry(&format!("Moments/Fe/{last}"));
        assert!(
            entry.get("refine").is_some() && entry.get("tie").is_none(),
            "{last}"
        );
    }
    assert_eq!(both.tie("Moments/Fe/isize_2").0, "{Moments/Fe/size_2}");

    // Two atoms with the same two codewords stay alike.
    let cone = [4.0, 60.0, 0.2];
    let codes = [41.0, 51.0, 0.0];
    let alike = project(&conical(
        [0.0; 2],
        [0.0; 2],
        &[(cone, codes), (cone, codes)],
    ));
    assert_eq!(
        alike.tie("Moments/Ho/size"),
        ("{Moments/Fe/size}", 1.0, 0.0)
    );
    assert_eq!(
        alike.tie("Moments/Ho/size_2"),
        ("{Moments/Fe/size_2}", 1.0, 0.0)
    );
}

#[test]
fn what_a_cone_cannot_have_is_refused() {
    let plain = conical([0.0; 2], [0.0; 2], &[([4.0, 60.0, 0.2], [0.0; 3])]);
    let one_vector = with(
        &plain.replace("\n   0.000   -1   7   0", ""),
        &[(
            "5   0  -1   0   0   0.000   -1",
            "5   0  -1   0   0   0.000   1",
        )],
    );
    let cases = [(one_vector, "Nvk")];
    for (text, reason) in cases {
        let reasons = refusal(&text);
        assert!(reasons.contains(reason), "{reasons}");
    }
}

/// S·exp(−2πi MagPh) of two equal parts at right angles is the same helix, turned.
#[test]
fn the_phase_of_a_helix_turns_it() {
    let of = |imaginary: [f64; 3], magph: f64| {
        let codes = [[41.0, 0.0, 0.0], [41.0, 0.0, 0.0]];
        let atom = coded("Fe", [3.0, 40.0, 90.0], imaginary, magph, codes);
        let atom = with(&atom, &[("0 0 0 0\n", "0 0 0 21.0\n")]);
        let text = turning(
            "120.000000",
            ["SYMM -x,-y,z+1/2", "MSYM -u,-v,w,0.25"],
            &atom,
            -1,
        );
        project(&with(&text, &[(VECTOR, &vectors(&[[0.31, 0.0, 0.0]]))]))
    };
    let operators = [
        diagonal("x,y,z", [1.0; 3], 0.0),
        diagonal("-x,-y,z+1/2", [-1.0, -1.0, 1.0], 0.25),
    ];
    for (second, sense) in [(130.0, 1.0), (-50.0, -1.0)] {
        let imaginary = [3.0, second, 90.0];
        let parts = [[3.0, 40.0, 90.0], imaginary].map(|of| along_axes(of, 120.0));
        let project = of(imaginary, 0.15);
        for h in NODES {
            let q = plus(h, [0.31, 0.0, 0.0]);
            same(
                sum_of_angles(&project, 120.0, 0, q),
                program(&operators, parts, 0.15, q),
            );
        }
        let entry = project.entry("Moments/Fe/phi");
        assert!(entry.get("refine").is_some());
        let (master, factor, _) = project.tie("Moments/Fe/iphi");
        assert_eq!((master, factor), ("{Moments/Fe/phi}", 1.0));
        // One turn of the phase is one turn of the moment.
        let later = of(imaginary, 0.25).value("Moments/Fe/phi") - project.value("Moments/Fe/phi");
        assert!(
            (later - sense * 36.0)
                .rem_euclid(360.0)
                .min(360.0 - (later - sense * 36.0).rem_euclid(360.0))
                < 1.0e-7
        );
    }
    // Two sizes are an ellipse, which the phase does not only turn.
    assert!(
        of([2.0, 130.0, 90.0], 0.15).toml["phase"]
            .as_array()
            .unwrap()
            .iter()
            .find_map(|p| p.get("magnetic"))
            .unwrap()["moments"]
            .get("modes")
            .is_some()
    );
}

/// One wave along c, with `Hel` and an atom by its values and codes.
fn helical(kind: i32, jbt: i32, operators: [&str; 2], atoms: &str) -> String {
    let count = atoms.matches("MFE3").count();
    let of_file = control(-1, -1, -1, count);
    let more = format!(
        "{}1\n   0   0   {kind}   0   0   0   1.0   1.0   0.0   0.0   1   0   0",
        control(jbt, -1, -1, count).strip_suffix('0').unwrap()
    );
    let text = turning("120.000000", operators, atoms, -1);
    with(
        &text,
        &[(&of_file, &more), (VECTOR, &vectors(&[[0.0, 0.0, 0.31]]))],
    )
    .replace("7.400000", "5.200000")
}

const UPSIDE_DOWN: [&str; 2] = ["SYMM x-y,-y,-z+1/2", "MSYM u-v,-v,-w,0.25"];

fn upside_down() -> [Operator; 2] {
    let over = Operator {
        position: "x-y,-y,-z+1/2",
        moment: [[1.0, -1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]],
        phase: 0.25,
    };
    [diagonal("x,y,z", [1.0; 3], 0.0), over]
}

#[track_caller]
fn helix_as_given(project: &Project, parts: [[f64; 3]; 2], phase: f64) {
    for h in NODES {
        let q = plus(h, [0.0, 0.0, 0.31]);
        let expected = program(&upside_down(), parts, phase, q);
        same(sum_of_angles(project, 120.0, 0, q), expected);
    }
}

#[test]
fn a_helix_keeps_its_right_angle_and_its_codewords() {
    for (sizes, codes, phase) in [
        // Two sizes and all angles.
        ([3.0, 2.0], [[21.0, 31.0, 41.0], [51.0, 61.0, 0.0]], 0.0),
        // A circle by one codeword, its axis tilted, turned by the phase of the atom.
        ([3.0, -3.0], [[21.0, -21.0, 0.0], [51.0, 61.0, 0.0]], 0.13),
        // The axis turns by φ alone.
        ([3.0, 2.0], [[21.0, 31.0, 0.0], [51.0, 0.0, 0.0]], 0.0),
        // Sizes alone.
        ([3.0, 2.0], [[21.0, 31.0, 0.0], [0.0; 3]], 0.0),
    ] {
        let [mr, mi] = sizes;
        let atom = coded("Fe", [mr, mi, 25.0], [35.0, 65.0, 0.0], phase, codes);
        let project = project(&helical(2, -1, UPSIDE_DOWN, &atom));
        let turns = codes[1][0] != 0.0;
        let parts = helical_parts([mr, mi, 25.0], [35.0, 65.0], 120.0);
        if turns {
            for atom in project.atoms() {
                assert_eq!(atom["form"].as_str(), Some("helix"), "{codes:?}");
            }
            helix_as_given(&project, parts, phase);
        } else {
            // Two sizes along directions that stay.
            assert_eq!(project.sites()[0]["modes"].as_array().unwrap().len(), 2);
            for h in NODES {
                let q = plus(h, [0.0, 0.0, 0.31]);
                same(project.sum(0, q), program(&upside_down(), parts, phase, q));
            }
        }
        let free = (project.parameters().iter())
            .filter(|(name, entry)| name.starts_with("Moments/Fe") && entry.get("refine").is_some())
            .count();
        let numbers = codes.as_flattened().iter().filter(|c| **c > 0.0).count();
        assert_eq!(free, numbers, "{codes:?}");
    }
}

#[test]
fn the_axis_of_a_helix_follows_an_operator() {
    let codes = [[21.0, 31.0, 41.0], [51.0, 61.0, 0.0]];
    let given = |chi: f64, phi: f64, theta: f64| {
        let atom = coded("Fe", [3.0, 2.0, chi], [phi, theta, 0.0], 0.0, codes);
        project(&helical(2, -1, UPSIDE_DOWN, &atom))
    };
    // What the ties make of other values is what the program makes of them.
    let (first, second) = (given(25.0, 35.0, 65.0), given(31.0, 47.0, 58.0));
    for name in ["size", "isize", "theta", "phi", "chi"] {
        let tied = format!("Moments/Fe_2/{name}");
        let (master, factor, offset) = first.tie(&tied);
        let master = second.value(master.trim_matches(['{', '}']));
        let off = factor * master + offset - second.value(&tied);
        assert!(
            (off - 360.0 * (off / 360.0).round()).abs() < 1.0e-7,
            "{name}"
        );
    }
}

#[test]
fn a_helix_of_components_is_closed_as_the_program_does() {
    let all = [[21.0, 31.0, 41.0], [51.0, 61.0, 0.0]];
    let (r, i) = ([2.0, 0.5, 1.5], [-0.4, 1.8, 0.0]);
    let project_of = |codes, i| {
        let atom = coded("Fe", r, i, 0.0, codes);
        project(&helical(1, 1, UPSIDE_DOWN, &atom))
    };
    // R·I with a·b = −½ for unit vectors.
    let across = r[0] * i[0] + r[1] * i[1] - 0.5 * (r[0] * i[1] + r[1] * i[0]);
    let computed = [i[0], i[1], -across / r[2]];
    let refined = project_of(all, i);
    helix_as_given(&refined, [r, computed], 0.0);
    for name in ["size", "isize", "theta", "phi", "chi"] {
        let entry = refined.entry(&format!("Moments/Fe/{name}"));
        assert!(entry.get("refine").is_some(), "{name}");
    }
    // The program leaves the values alone where none is refined.
    let fixed = project_of([[0.0; 3]; 2], i);
    for h in NODES {
        let q = plus(h, [0.0, 0.0, 0.31]);
        same(fixed.sum(0, q), program(&upside_down(), [r, i], 0.0, q));
    }
}

#[test]
fn a_helix_that_cannot_be_kept_is_refused() {
    let codes = [[21.0, 31.0, 41.0], [51.0, 61.0, 0.0]];
    let atom = |codes| coded("Fe", [3.0, 2.0, 25.0], [35.0, 65.0, 0.0], 0.1, codes);
    let with_phase = with(&atom(codes), &[("0 0 0 0\n", "0 0 0 71.0\n")]);
    let part = coded(
        "Fe",
        [2.0, 0.5, 1.5],
        [-0.4, 1.8, 0.0],
        0.0,
        [[21.0, 31.0, 41.0], [0.0; 3]],
    );
    for (kind, jbt, atom, reason) in [
        (
            2,
            -1,
            atom(codes),
            "phase of its own between two different sizes",
        ),
        (2, -1, with_phase, "one and the same turn"),
        (1, 1, part, "all five of its values refined"),
        (3, 1, atom([[0.0; 3]; 2]), "3: not supported"),
    ] {
        let said = refusal(&helical(kind, jbt, UPSIDE_DOWN, &atom));
        assert!(said.contains(reason), "{said}");
    }
}

/// The lattice of the symbol multiplies the sum; translations among the operators are terms of it.
#[test]
fn centring_of_the_symbol_and_centring_among_the_operators() {
    let of = |symbol: &str, operators: &str| {
        let atom = atom("Fe", 0, [2.0, 1.0, -0.5], [0.0; 3], 0.0);
        project(&with(
            MOMENTS,
            &[
                (HEADER, &control(1, -1, 0, 1)),
                ("P -1 ", symbol),
                (OPERATORS, operators),
                (ATOM, &atom),
                (&format!("! Propagation vectors\n{VECTOR}"), ""),
            ],
        ))
    };
    let single = "   1   1   1   1\nSYMM x,y,z\nMSYM u,v,w,0.0\n";
    let double =
        "   2   1   1   1\nSYMM x,y,z\nMSYM u,v,w,0.0\nSYMM x+1/2,y+1/2,z\nMSYM u,v,w,0.0\n";
    let expected = |q| {
        let operators = [
            diagonal("x,y,z", [1.0; 3], 0.0),
            diagonal("x+1/2,y+1/2,z", [1.0; 3], 0.0),
        ];
        program(&operators, [[2.0, 1.0, -0.5], [0.0; 3]], 0.0, q)
    };
    for project in [of("C -1 ", single), of("P -1 ", double)] {
        for q in [[1.0, 1.0, 0.0], [2.0, 0.0, 1.0], [1.0, 0.0, 0.0]] {
            same(project.sum(0, q), expected(q));
        }
    }
}

#[test]
fn a_propagation_vector_is_refined_with_a_centred_lattice_too() {
    let at = |k: &str| {
        with(
            MOMENTS,
            &[
                ("0.000   1   7   0", "0.000  -1   7   0"),
                ("P -1  ", "C -1  "),
                (
                    "   0.5000000   0.0000000   0.0000000\n    0.000000    0.000000    0.000000",
                    &format!(" 0.0 {k} 0.0\n 0.0 41.0 0.0"),
                ),
            ],
        )
    };
    let from = |k, words, is_free| {
        let project = project(&at(k));
        let ky = project.parameters().get("Moments/ky").cloned();
        assert_eq!(ky.is_some_and(|ky| ky.get("refine").is_some()), is_free);
        assert!(project.notes.contains(words), "{}", project.notes);
    };
    from("0.2", "keep the phases", true);
    from("0.5", "its own opposite", false);
}

/// The first phase with moments, its operators from the symbol or from the file.
fn mixed(signs: &str, operators: &str) -> String {
    let isy = if operators.is_empty() { 0 } else { -1 };
    let symmetry = if operators.is_empty() {
        format!("P 1 21 1                 <--Space group symbol\n {signs}\n")
    } else {
        format!("P 21/c                   <--Space group symbol\n{operators}")
    };
    let start = MOMENTS.find("Fe      FE ").unwrap();
    let end = MOMENTS.find("!  Scale  ").unwrap();
    let atoms = &MOMENTS[start..end];
    let records = "Fe MFE3 1 0 0.21 0.13 0.34 0.3 1.0 1
 0 0 0 0 0
 2.0 0.0 1.0 0.0 0.0 0.0 0.0
 0 0 0 0 0 0 0
O O 0 0 0.6 0.4 0.1 0.5 1.0 0
 0 0 0 0 0
";
    let control =
        format!("   2   0   0 0.0 0.0 1.0  10   0  {isy}   0   0   0.000   0   7   0\n{symmetry}");
    with(MOMENTS, &[(NUCLEI, &control), (atoms, records)])
}

#[test]
fn nuclei_and_moments_in_one_phase() {
    let own = |cen: i32, more: &str| {
        let count = 2 + more.matches("SYMM").count();
        mixed(
            "",
            &format!(
                "  {count} {cen} 1 1\nSYMM x,y,z\nMSYM u,v,w,0.0\nSYMM -x,y+1/2,-z+1/2\n\
                 MSYM -u,v,-w,0.0\n{more}"
            ),
        )
    };
    let inverted = "SYMM -x,-y,-z\nMSYM u,v,w,0.0\nSYMM x,-y+1/2,z+1/2\nMSYM -u,v,-w,0.0\n";
    let listed = project(&own(1, inverted));
    let halved = project(&own(2, ""));
    // The program sums over half of the operators with Cen 2.
    let ratio = halved.value("Nuclei/scale") / listed.value("Nuclei/scale");
    assert!((ratio - 0.25).abs() < 1.0e-12, "{ratio}");
    assert_eq!(listed.sites().len(), 1);

    // A form factor of the moment does not take the place of the length of the nucleus.
    let control = "   1   7   2   2   0   0   0 ";
    let factor = "mfe3 0.5 0.0 1\n0.5 5.0 0.3 3.0 0.1 1.0 0.1\n       4    !Number";
    let curve = with(
        &own(1, inverted),
        &[
            (control, "   1   7   2   2   0   1   0 "),
            ("       4    !Number", factor),
        ],
    );
    let curve = project(&curve);
    assert!(curve.toml["phase"][0].get("lengths").is_none());
    let moment = &curve.sites()[0]["form_factor"];
    assert_eq!(moment["ion"].as_str(), Some("MFE3"));

    let length = "! Additional scattering factors\nFE 0.5 0.1 0\n!\n       4    !Number";
    let control = "   1   7   2   2   0   0   0 ";
    let changes = [
        (control, "   1   7   2   2   0   1   0 "),
        ("       4    !Number", length),
    ];
    let by_element = project(&with(&own(1, inverted), &changes));
    let lengths = &by_element.toml["phase"][0]["lengths"];
    let parts = lengths["Fe"].as_array().unwrap();
    assert_eq!([&parts[0], &parts[1]].map(number), [5.0, 1.0]);
}

/// The signs go to the operators in the order in which the program lists those of the symbol, the
/// last to the inversion.
#[test]
fn signs_of_time_reversal() {
    let text = |symbol: &str, signs: &str, b: &str, angles: &str| {
        let text = mixed(signs, "").replace("P 1 21 1  ", &format!("{symbol:<10}"));
        let text = text
            .replace("Moments", "Others")
            .replace("Nuclei", "Moments");
        let text = text.replace(" 2.0 0.0 1.0 0.0", " 2.0 1.5 1.0 0.0");
        text.replacen("7.400000", b, 1).replacen(CELL, angles, 1)
    };
    let check = |symbol, signs, b, angles, operators: &[Operator]| {
        let project = project(&text(symbol, signs, b, angles));
        for q in NODES {
            same(
                project.sum(0, q),
                program(operators, [[2.0, 1.5, 1.0], [0.0; 3]], 0.0, q),
            );
        }
    };
    let turned = |position, moment| Operator {
        position,
        moment,
        phase: 0.0,
    };
    let square = "90.000000  90.000000  90.000000";
    let hexagonal = "90.000000  90.000000 120.000000";
    let same_moment = || diagonal("x,y,z", [1.0; 3], 0.0);
    check(
        "P 1 21 1",
        "1 -1",
        "7.400000",
        CELL,
        &[
            same_moment(),
            diagonal("-x,y+1/2,-z", [1.0, -1.0, 1.0], 0.0),
        ],
    );
    // Axes along z, y and x.
    check(
        "P 21 21 21",
        "1 1 -1 -1",
        "7.400000",
        square,
        &[
            same_moment(),
            diagonal("-x+1/2,-y,z+1/2", [-1.0, -1.0, 1.0], 0.0),
            diagonal("-x,y+1/2,-z+1/2", [1.0, -1.0, 1.0], 0.0),
            diagonal("x+1/2,-y+1/2,-z", [-1.0, 1.0, 1.0], 0.0),
        ],
    );
    // Another setting: along z, x and y; the inversion turns the moment round.
    check(
        "P b n m",
        "1 -1 1 -1 -1",
        "7.400000",
        square,
        &[
            same_moment(),
            diagonal("-x,-y,z+1/2", [1.0, 1.0, -1.0], 0.0),
            diagonal("x+1/2,-y+1/2,-z", [1.0, -1.0, -1.0], 0.0),
            diagonal("-x+1/2,y+1/2,-z+1/2", [1.0, -1.0, 1.0], 0.0),
            diagonal("-x,-y,-z", [-1.0; 3], 0.0),
            diagonal("x,y,-z+1/2", [-1.0, -1.0, 1.0], 0.0),
            diagonal("-x+1/2,y+1/2,z", [-1.0, 1.0, 1.0], 0.0),
            diagonal("x+1/2,-y+1/2,z+1/2", [-1.0, 1.0, -1.0], 0.0),
        ],
    );
    check(
        "P 41",
        "1 1 -1 -1",
        "5.200000",
        square,
        &[
            same_moment(),
            diagonal("-x,-y,z+1/2", [-1.0, -1.0, 1.0], 0.0),
            turned(
                "-y,x,z+1/4",
                [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, -1.0]],
            ),
            turned(
                "y,-x,z+3/4",
                [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]],
            ),
        ],
    );
    // With the inversion away from the origin every operator has a sign.
    check(
        "P n n n:1",
        "1 1 -1 -1 -1 -1 1 1",
        "7.400000",
        square,
        &[
            same_moment(),
            diagonal("-x,-y,z", [-1.0, -1.0, 1.0], 0.0),
            diagonal("x,-y,-z", [-1.0, 1.0, 1.0], 0.0),
            diagonal("-x,y,-z", [1.0, -1.0, 1.0], 0.0),
            diagonal("-x+1/2,-y+1/2,-z+1/2", [-1.0; 3], 0.0),
            diagonal("x+1/2,y+1/2,-z+1/2", [1.0, 1.0, -1.0], 0.0),
            diagonal("-x+1/2,y+1/2,z+1/2", [1.0, -1.0, -1.0], 0.0),
            diagonal("x+1/2,-y+1/2,z+1/2", [-1.0, 1.0, -1.0], 0.0),
        ],
    );
    // Without the inversion the turns come before the rest.
    check(
        "P -6",
        "1 1 1 -1 -1 -1",
        "5.200000",
        hexagonal,
        &[
            same_moment(),
            turned(
                "-y,x-y,z",
                [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 1.0]],
            ),
            turned(
                "-x+y,-x,z",
                [[-1.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
            ),
            diagonal("x,y,-z", [1.0, 1.0, -1.0], 0.0),
            turned(
                "-y,x-y,-z",
                [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, -1.0]],
            ),
            turned(
                "-x+y,-x,-z",
                [[-1.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, -1.0]],
            ),
        ],
    );

    let refused = |symbol, signs, b| refusal(&text(symbol, signs, b, square));
    let reason = refused("P 21 21 21", "1 1 1 -1", "7.400000");
    assert!(reason.contains("do not form a group"), "{reason}");
    let reason = refused("P 21 21 21", "1 1 -1", "7.400000");
    assert!(reason.contains("3 signs for 4"), "{reason}");
    let reason = refused("F 4/m m m", "1 1 1 1 -1 -1 -1 -1 1", "5.200000");
    assert!(reason.contains("order"), "{reason}");
}

#[test]
fn a_form_factor_that_is_not_there_is_an_error() {
    let missing = convert(MOMENTS, None).err().unwrap();
    assert!(
        missing.contains("scripts/fetch-magnetic-form-factors.sh"),
        "{missing}"
    );
    assert!(!missing.contains("--"), "{missing}");
    let reason = refusal(&with(MOMENTS, &[("MFE3", "MCO2")]));
    assert!(
        reason.contains("Co2+") && reason.contains("scripts/"),
        "{reason}"
    );
    let project = project(&with(MOMENTS, &[("MFE3", "JHO3")]));
    // g = 5/4 of the ion: c2 = 2/g − 1.
    assert!((number(&project.sites()[0]["form_factor"]["c2"]) - 0.6).abs() < 1.0e-12);
}

#[test]
fn a_form_factor_by_its_coefficients() {
    let own = |nsc: &str, lines: &str| {
        let control = "   1   7   2   2   0   0   0 ";
        with(
            MOMENTS,
            &[
                (control, &format!("   1   7   2   2   0  {nsc}   0 ")),
                (
                    "       4    !Number",
                    &format!("mfe3 0.0 0.0 1\n{lines}\n       4    !Number"),
                ),
            ],
        )
    };
    let term = |lines: &str| {
        let project = convert(&own(" 1", lines), None).unwrap();
        let given = project.sites()[0]["form_factor"].clone();
        let read: MagneticFormFactor = given.try_into().unwrap();
        assert_eq!(read.ion.as_deref(), Some("MFE3"));
        let MagneticCurve::Integrals(terms) = read.curve else {
            panic!("no integrals");
        };
        terms[0]
    };
    let whole = term("0.5 5.0 0.3 3.0 0.1 1.0 0.1");
    assert_eq!((whole.weight, whole.order, whole.constant), (1.0, 0, 0.1));
    assert_eq!(whole.gaussians, [[0.5, 5.0], [0.3, 3.0], [0.1, 1.0]]);
    let first = term("1.0 5.0 0.0 3.0 0.1 1.0 0.1");
    assert_eq!(first.constant, 0.0);
    assert_eq!(first.gaussians, [[1.0, 5.0], [0.0, 0.0], [0.0, 0.0]]);

    let table = own("-1", "0.0 1.0\n500.0 0.8\n1000.0 0.4\n-100");
    let project = convert(&table, None).unwrap();
    let given = project.sites()[0]["form_factor"].clone();
    let read: MagneticFormFactor = given.try_into().unwrap();
    assert_eq!(read.ion.as_deref(), Some("MFE3"));
    let points = vec![[0.0, 1.0], [0.25, 0.8], [0.5, 0.4]];
    assert_eq!(read.curve, MagneticCurve::Table(points));
}

#[test]
fn a_table_that_is_missing_and_one_that_does_not_fit_are_told_apart() {
    let kinds = |text: &str, table: Option<&str>| {
        let input = Input {
            magnetic_form_factors: table.map(String::from),
            ..Input::default()
        };
        let pcr = Pcr::parse(text).unwrap().pcr;
        let issues = convert_with(&pcr, &[input], &Options::default()).unwrap_err();
        issues.iter().map(|issue| issue.kind).collect::<Vec<_>>()
    };
    assert_eq!(kinds(MOMENTS, None), [IssueKind::FormFactorTableMissing]);
    let unfit = [IssueKind::FormFactorTableUnfit];
    assert_eq!(kinds(MOMENTS, Some("{}")), unfit);
    assert_eq!(kinds(MOMENTS, Some("no table")), unfit);
    let unknown = with(MOMENTS, &[("MFE3", "MXX3")]);
    let reasons = kinds(&unknown, Some(TABLE));
    assert!(reasons.iter().all(|kind| *kind == IssueKind::Other));
}

#[test]
fn what_has_no_counterpart_is_refused() {
    let single = with(MOMENTS, &[(VECTOR, &vectors(&[[0.3, 0.0, 0.1]]))]);
    assert!(refusal(&single).contains("−k is missing"));
    let reasons = |changes: &[(&str, &str)]| {
        let error = Pcr::parse(&with(MOMENTS, changes)).unwrap_err();
        error.to_string()
    };
    for jbt in [-5, 15] {
        let reason = reasons(&[(HEADER, &control(jbt, -1, 1, 1))]);
        assert!(reason.contains("Jbt"), "{reason}");
    }
}

const GROUP: &str = "P_a2_1/c  number:14.80     <--Magnetic Space group symbol
Transform to standard: a,b,c;0,0,0
Parent Space Group: P2_1/c  IT_number: 14
Transform from Parent: 2a,b,c;0,0,0
! Nsym Cen N_Clat N_Ant
  2 1 1 2
! Centring vectors
  0.5 0.5 0.0
! Anti-Centring vectors
  0.0 0.0 0.5
  0.5 0.5 0.5
! Symmetry operators
 1 x,y,z,+1
 2 -x,-y,-z,-1
";

fn of_group(lines: &str) -> String {
    let (start, _) = lines.split_once('\n').unwrap();
    let known = mixed("1 1", "").replace(
        "P 1 21 1                 <--Space group symbol\n 1 1\n",
        lines,
    );
    assert!(known.contains(start));
    known.replace(" 10   0  0   0", " 10   0  2   0")
}

/// The operators, once with each translation; those with time reversal turn the moment round.
#[test]
fn centring_and_anti_centring_of_a_magnetic_space_group() {
    let text = of_group(GROUP);
    let pcr = Pcr::parse(&text).unwrap().pcr;
    assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);

    let project = project(&text);
    let signs = [1.0, -1.0].map(|sign| [sign; 3]);
    let operators = [
        ("x,y,z", 0),
        ("x+1/2,y+1/2,z", 0),
        ("x,y,z+1/2", 1),
        ("x+1/2,y+1/2,z+1/2", 1),
        ("-x,-y,-z", 1),
        ("-x+1/2,-y+1/2,-z", 1),
        ("-x,-y,-z+1/2", 0),
        ("-x+1/2,-y+1/2,-z+1/2", 0),
    ];
    let operators = operators.map(|(position, sign)| diagonal(position, signs[sign], 0.0));
    let moment = [[2.0, 0.0, 1.0], [0.0; 3]];
    for h in NODES.into_iter().chain([[1.0, 1.0, 1.0], [2.0, 0.0, 1.0]]) {
        same(project.sum(0, h), program(&operators, moment, 0.0, h));
    }
    assert!(project.sum(0, [1.0, 1.0, 1.0])[0].norm() > 0.1);
}

/// Unlike with SYMM and MSYM, where the program sums over half of them.
#[test]
fn an_inversion_beside_the_operators_of_a_magnetic_space_group() {
    let listed = GROUP
        .replace(
            "-x,-y,-z,-1",
            "-x,y+1/2,-z,+1\n 3 -x,-y,-z,+1\n 4 x,-y+1/2,z,+1",
        )
        .replace("  2 1 1 2", "  4 1 1 2");
    let short = GROUP
        .replace("-x,-y,-z,-1", "-x,y+1/2,-z,+1")
        .replace("  2 1 1 2", "  2 2 1 2");
    let [listed, short] = [listed, short].map(|lines| project(&of_group(&lines)));
    for h in NODES {
        same(short.sum(0, h), listed.sum(0, h));
    }
    let scale = "Nuclei/scale";
    assert!((short.value(scale) / listed.value(scale) - 1.0).abs() < 1.0e-12);
}

/// The sign of Jbt decides, as in the program; N_type −1, which the manual names, it cannot read.
#[test]
fn spherical_components_beside_nuclei() {
    let along = of_group(GROUP).replace(CELL, "90.000000  90.000000  90.000000");
    let size = 5.0_f64.sqrt();
    let turned = with(
        &along,
        &[
            (" 10   0  2   0", " -10  0  2   0"),
            (
                " 2.0 0.0 1.0 0.0",
                &format!(" {size:?} 0.0 {:?} 0.0", 2.0_f64.atan2(1.0).to_degrees()),
            ),
        ],
    );
    let pcr = Pcr::parse(&turned).unwrap().pcr;
    assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);
    let [along, by_angles] = [&along, &turned].map(|text| project(text));
    for h in NODES {
        same(by_angles.sum(0, h), along.sum(0, h));
    }
    let marked = turned.replace("0.34 0.3 1.0 1\n", "0.34 0.3 1.0 -1\n");
    let reason = Pcr::parse(&marked).unwrap_err().to_string();
    assert!(reason.contains("N_t"), "{reason}");
}

#[test]
fn an_operator_of_a_magnetic_space_group_needs_its_sign() {
    let reason = refusal(&of_group(&GROUP.replace("-x,-y,-z,-1", "-x,-y,-z")));
    assert!(reason.contains("1 or -1"), "{reason}");
}

fn by_symbol(symbol: &str, to_standard: &str) -> String {
    of_group(&format!(
        "{symbol}  number: 0.0     <--Magnetic Space group symbol\n\
         Transform to standard: {to_standard}  <--Basis transformation\n"
    ))
}

/// Written out by hand from the general positions of P 1 21/c 1.
#[test]
fn a_magnetic_space_group_by_its_symbol() {
    let listed = |counts: &str, more: &str| {
        let lines = format!("P1  number: 1.1  <--Magnetic Space group symbol\n{counts}\n{more}");
        project(&of_group(&lines))
    };
    let cases = [
        (
            by_symbol("P2_1'/c'", "a,b,c;0,0,0"),
            listed(
                "4 1 0 0",
                " 1 x,y,z,+1\n 2 -x,y+1/2,-z+1/2,-1\n 3 -x,-y,-z,+1\n 4 x,-y+1/2,z+1/2,-1\n",
            ),
        ),
        (
            by_symbol("P2_1'/c'", "c,-b,a;0,1/4,0"),
            listed(
                "4 1 0 0",
                " 1 x,y,z,+1\n 2 -x+1/2,y+1/2,-z,-1\n 3 -x,-y+1/2,-z,+1\n 4 x+1/2,-y,z,-1\n",
            ),
        ),
        (
            by_symbol("P_a2_1/c", "a,b,c;0,0,0"),
            listed(
                "4 1 0 1",
                " 0.5 0.0 0.0\n 1 x,y,z,+1\n 2 -x,y+1/2,-z+1/2,+1\n 3 -x,-y,-z,+1\n \
                 4 x,-y+1/2,z+1/2,+1\n",
            ),
        ),
    ];
    for (symbol, listed) in cases {
        let pcr = Pcr::parse(&symbol).unwrap().pcr;
        assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);
        let symbol = project(&symbol);
        for h in NODES.into_iter().chain([[1.0, 1.0, 1.0], [1.0, 2.0, 0.0]]) {
            same(symbol.sum(0, h), listed.sum(0, h));
        }
        let scale = "Nuclei/scale";
        assert!((symbol.value(scale) / listed.value(scale) - 1.0).abs() < 1.0e-12);
    }
}

#[test]
fn a_magnetic_space_group_that_the_file_does_not_settle_is_refused() {
    let reason = refusal(&by_symbol("P2_1'/q'", "a,b,c;0,0,0"));
    assert!(reason.contains("not a symbol"), "{reason}");
    let reason = refusal(&of_group("P2_1'/c'  <--Magnetic Space group symbol\n"));
    assert!(reason.contains("Transform to standard"), "{reason}");
    let reason = refusal(&by_symbol("P2_1'/c'", "a,b,2c;0,0,0"));
    assert!(reason.contains("not a translation"), "{reason}");
}

const MODE_LINES: &str = "M_MODES 3
 1 Fe mG1+ 0.2 0.0 0.1 0.5
 2 Fe mG1+ 0.0 0.1 0.0 2.0
 2 Co mG1+ 0.0 0.1 0.0 2.0
MA_MODES 2
Max_Amplitude 9.0
";

/// The phase with moments by amplitudes of two modes beside a moment of the atom's own.
fn of_modes(amplitudes: &str, commands: &str) -> String {
    let text = of_group(GROUP);
    let text = with(
        &text,
        &[
            (" 10   0  2   0", " -6   0  2   0"),
            (" 2.0 0.0 1.0 0.0", " 0.3 0.0 0.0 0.0"),
        ],
    );
    let end = text.find("!  Scale  ").unwrap();
    let text = [&text[..end], MODE_LINES, amplitudes, &text[end..]].concat();
    if commands.is_empty() {
        return text;
    }
    let commands = format!("\nNuclei\nCOMMANDS\n{commands}END COMMANDS\n");
    with(&text, &[("\nNuclei\n", &commands)])
}

fn moments(project: &Project) -> [f64; 3] {
    [1, 2, 3].map(|i| {
        let name = format!("Nuclei/Fe/c{i}");
        project
            .parameters()
            .get(&name)
            .map_or(0.0, |entry| number(&entry["value"]))
    })
}

fn close(a: [f64; 3], b: [f64; 3]) {
    for (a, b) in a.into_iter().zip(b) {
        assert!((a - b).abs() < 1.0e-9, "{a} for {b}");
    }
}

#[test]
fn moments_by_amplitudes_of_modes() {
    let text = of_modes(" A1 3.0 0.0\n A2 -0.4 0.0\n", "");
    let pcr = Pcr::parse(&text).unwrap().pcr;
    assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);

    let along = [
        0.3 + 3.0 * 0.2 * 0.5 * 5.2,
        -0.4 * 0.1 * 2.0 * 7.4,
        3.0 * 0.1 * 0.5 * 6.1,
    ];
    let modes = project(&text);
    let record = format!(" {:?} {:?} {:?} 0.0", along[0], along[1], along[2]);
    let plain = project(&with(&of_group(GROUP), &[(" 2.0 0.0 1.0 0.0", &record)]));
    for h in NODES {
        same(modes.sum(0, h), plain.sum(0, h));
    }
    close(moments(&modes), along);
}

/// The vector has a length of one in the reference cell, whatever its coefficient.
#[test]
fn a_reference_cell_sets_the_length_of_magnetic_modes() {
    let cell = "reference_cell 5.0 8.0 6.0 90.0 100.0 90.0\n";
    let project = project(&of_modes(" A1 3.0 0.0\n A2 -0.4 0.0\n", cell));
    let long = (1.0 + 0.36 + 2.0 * 0.6 * 100.0_f64.to_radians().cos()).sqrt();
    let expected = [
        0.3 + 3.0 * 0.2 / long * 5.2,
        -0.4 * 0.1 / 0.8 * 7.4,
        3.0 * 0.1 / long * 6.1,
    ];
    close(moments(&project), expected);
}

#[test]
fn a_refined_magnetic_amplitude_moves_the_components_together() {
    let project = project(&of_modes(" A1 3.0 91.0\n A2 -0.4 0.0\n", ""));
    let is_free = |name: &str| project.entry(name).get("refine").is_some();
    assert!(is_free("Nuclei/amplitude_A1") && !is_free("Nuclei/Fe/c2"));
    for (name, by) in [("Nuclei/Fe/c1", 0.2 * 5.2), ("Nuclei/Fe/c3", 0.1 * 6.1)] {
        let (master, factor, _) = project.tie(name);
        assert_eq!(master, "{Nuclei/amplitude_A1}");
        assert!((factor - 0.5 * by).abs() < 1.0e-5, "{factor}");
    }
    let expected = [0.3 + 1.5 * 0.2 * 5.2, -0.08 * 7.4, 0.15 * 6.1];
    close(moments(&project), expected);
}

/// Without propagation vector and with `restraints` of moments.
fn restrained(text: &str, header: &str, restraints: &str) -> String {
    let count = restraints.lines().count();
    let extra =
        format!("\n   0   0   0   0  {count}   0  1.0  0.0  0.0  0.0    1      0      0      0");
    let with_more = format!("{} 7   1{extra}", header.strip_suffix("7   0").unwrap());
    with(text, &[(header, &with_more), (VECTOR, restraints)])
}

/// The restraints of a project, each of the moment of Fe, by target and sigma.
fn restraints(project: &Project) -> Vec<[f64; 2]> {
    let all = project.toml["restraint"].as_array().unwrap().iter();
    all.map(|restraint| {
        assert_eq!(restraint["moment"].as_str(), Some("Fe"));
        assert_eq!(restraint["phase"].as_str(), Some("Moments"));
        ["target", "sigma"].map(|item| number(&restraint[item]))
    })
    .collect()
}

#[test]
fn restraints_of_moments_by_size() {
    let atoms = coded(
        "Fe",
        [-3.0, 40.0, 70.0],
        [0.0; 3],
        0.0,
        [[21.0, 31.0, 41.0], [0.0; 3]],
    );
    let operators = ["SYMM -x,-y,z+1/2", "MSYM -u,-v,w,0.0"];
    let text = restrained(
        &turning("90.000000", operators, &atoms, 0),
        &control(-1, -1, 0, 1),
        "Fe 2.5 0.02\n",
    );
    let pcr = Pcr::parse(&text).unwrap().pcr;
    assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);
    assert_eq!(restraints(&project(&text)), [[2.5, 0.02]]);

    let header = control(1, -1, 0, 1);
    let atoms = atom("Fe", 0, [1.0, 0.5, 2.0], [0.0; 3], 0.0);
    let text = with(MOMENTS, &[(HEADER, &header), (ATOM, &atoms)]);
    let text = restrained(&text, &header, "Fe 2.5 0.02\n");
    assert_eq!(restraints(&project(&text)), [[2.5, 0.02]]);
    let of = |when: &str, kelvin| {
        let input = Input {
            temperature: kelvin,
            magnetic_form_factors: Some(TABLE.into()),
            ..Input::default()
        };
        supplied(&text.replace("0.02", &format!("0.02  {when}")), input)
    };
    assert_eq!(
        restraints(&of("T>15.0", Some(20.0)).unwrap()),
        [[2.5, 0.02]]
    );
    assert_eq!(restraints(&of("T<15.0", Some(8.0)).unwrap()), [[2.5, 0.02]]);
    let left_out = of("T>15.0", Some(8.0)).unwrap();
    assert!(!left_out.toml.contains_key("restraint"));
    let reason = "restraint of a moment: does not act at 8 K";
    assert!(left_out.notes.contains(reason), "{}", left_out.notes);
    let reason = of("T>15.0", None).err().unwrap();
    assert!(
        reason.contains("give the temperature of the sample"),
        "{reason}"
    );

    let other = text.replace("Fe 2.5 0.02", "FE 2.5 0.02");
    assert!(refusal(&other).contains("no atom is called FE"));
}

/// The program restrains the real part, the project the root mean square over the cells.
#[test]
fn a_restrained_moment_with_a_wave_has_only_a_real_part() {
    let of = |nvk: i32, k: [f64; 3], imaginary: [f64; 3], phase: f64| {
        let header = control(1, -1, nvk, 1);
        let atoms = atom("Fe", 0, [1.0, 0.5, 2.0], imaginary, phase);
        let text = with(MOMENTS, &[(HEADER, &header), (ATOM, &atoms)]);
        let list = format!("{VECTOR}Fe 2.5 0.02\n");
        let text = restrained(&text, &header, &list);
        text.replace(VECTOR, &vectors(&[k]))
            .replace("   0   0   0   0  3 ", "   0   0   0   0  1 ")
    };
    let none = [0.0; 3];
    let of_half = project(&of(1, [0.5, 0.0, 0.0], none, 0.0));
    assert_eq!(restraints(&of_half), [[2.5, 0.02]]);
    for phase in [0.0, 0.15] {
        let found = restraints(&project(&of(-1, [0.3, 0.0, 0.0], none, phase)))[0];
        for (found, expected) in found.iter().zip([2.5, 0.02]) {
            assert!(
                (found * 2.0_f64.sqrt() - expected).abs() < 1.0e-6,
                "{found}"
            );
        }
    }
    let real = |text: &str| {
        let all = project(text).toml["restraint"].as_array().unwrap().clone();
        assert_eq!(all.len(), 1);
        assert_eq!(all[0]["real_part"].as_str(), Some("Fe"));
        assert_eq!(number(&all[0]["target"]), 2.5);
        all[0]["wave"].as_integer().unwrap()
    };
    let turning = [0.0, 0.7, 0.0];
    assert_eq!(real(&of(-1, [0.3, 0.0, 0.0], turning, 0.0)), 1);
    let reason = refusal(&of(-1, [0.3, 0.0, 0.0], turning, 0.15));
    assert!(reason.contains("whose real part"), "{reason}");

    for vek in [-1, -2] {
        let header = control(1, -1, -2, 1);
        let atoms = atom("Fe", vek, [1.0, 0.5, 2.0], none, 0.0);
        let text = with(MOMENTS, &[(HEADER, &header), (ATOM, &atoms)]);
        let text = restrained(&text, &header, &format!("{VECTOR}Fe 2.5 0.02\n"));
        let text = text
            .replace(VECTOR, &vectors(&[[0.3, 0.0, 0.0], [0.0, 0.2, 0.0]]))
            .replace("   0   0   0   0  3 ", "   0   0   0   0  1 ");
        assert_eq!(real(&text), i64::from(-vek));
    }
}

/// The program restrains the coefficients of basis functions, taken as components along the axes.
#[test]
fn a_restraint_of_basis_functions_is_one_of_their_coefficients() {
    let of = |functions: &str, coefficients: [f64; 3]| {
        let count = functions.split_whitespace().count() / 3;
        let zeros = ["0"; 9][..3 * count].join(" ");
        let kinds = ["0"; 3][..count].join(" ");
        let basis =
            format!(" 1 1 1 -1 {count}\n {kinds}\nSYMM x,y,z\nBASR {functions}\nBASI {zeros}\n");
        let header = control(1, -2, 0, 1);
        let atoms = atom("Fe", 0, coefficients, [0.0; 3], 0.0);
        let changes = [
            (HEADER, header.as_str()),
            (OPERATORS, &basis),
            (ATOM, &atoms),
        ];
        restrained(&with(MOMENTS, &changes), &header, "Fe 2.5 0.02\n")
    };
    let same = |text: &str, size: f64| {
        let found = restraints(&project(text));
        let expected = [2.5 * size, 0.02 * size];
        assert_eq!(found.len(), 1);
        for (found, expected) in found[0].iter().zip(expected) {
            assert!((found - expected).abs() < 1.0e-6, "{found} {expected}");
        }
    };
    let general = [1.0, 0.5, 2.0];
    same(&of("1 0 0  0 1 0  0 0 1", general), 1.0);
    same(&of("2 0 0  0 2 0  0 0 2", general), 2.0);
    let length = (5.0 + 4.0 * 102.0_f64.to_radians().cos()).sqrt();
    same(&of("1 0 2", [1.5, 0.0, 0.0]), length);
    let reason = refusal(&of("1 0 2  0 1 0", [1.5, 1.0, 0.0]));
    assert!(reason.contains("not in proportion"), "{reason}");
}

#[test]
fn a_width_may_stand_where_only_the_moments_scatter() {
    let header = control(1, -1, 0, 1).replace("7   0", "7   1");
    let more = "0 0 0 0 0 0 1.0 0 0 0 0 1 0 0\nP 21/c                     <--Space group";
    let text = with(
        MOMENTS,
        &[
            (HEADER, &header),
            ("P -1                     <--Space group", more),
            (
                "! Propagation vectors\n",
                "0 1 0 0 0.02 0 0 0 0 0 0 0 0 0\n",
            ),
            (VECTOR, ""),
            (ATOM, &atom("Fe", 0, [2.0, 1.0, 0.0], [0.0; 3], 0.0)),
        ],
    );
    let made = project(&text);
    let single = made.toml["phase"][1]["single"].to_string();
    assert_eq!(single, "[[0, 1, 0]]");
    assert!(made.value("Moments/variance_0_1_0") > 0.0);
}

#[test]
fn a_listed_vector_of_zeros_beside_nuclei_is_noted() {
    let symmetry = "  4 1 1 1\nSYMM x,y,z\nMSYM u,v,w,0.0\nSYMM -x,y+1/2,-z+1/2\n\
                    MSYM -u,v,-w,0.0\nSYMM -x,-y,-z\nMSYM u,v,w,0.0\n\
                    SYMM x,-y+1/2,z+1/2\nMSYM -u,v,-w,0.0\n";
    let text = mixed("", symmetry);
    assert!(!project(&text).notes.contains("leaves the moments out"));
    let count = "   0.000   0   7   0\nP 21/c                   <--Space group symbol\n  4 1 1 1";
    let scale = "Moments\n!Nat";
    let listed = with(
        &text,
        &[
            (count, &count.replacen("   0   7", "   1   7", 1)),
            (scale, &format!("{}{scale}", vectors(&[[0.0; 3]]))),
        ],
    );
    let listed = project(&listed);
    let notes = &listed.notes;
    assert!(notes.contains("leaves the moments out"), "{notes}");
    assert_eq!(listed.sites().len(), 1);
}

#[test]
fn a_command_that_writes_structure_factors_names_ours() {
    let text = with(
        MOMENTS,
        &[(
            "Moments\n",
            "Moments\nCOMMANDS\nSAVE_MAG_STRF\nEND COMMANDS\n",
        )],
    );
    let notes = project(&text).notes;
    assert!(notes.contains("--out factors.mstf"), "{notes}");
}
