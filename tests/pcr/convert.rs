use std::f64::consts::PI;

use braggfit::pcr::{Conversion, Data, Geometry, Input, Options, Pcr, convert_with};

const SINGLE: &str = include_str!("data/two-phases.pcr");
const MULTI: &str = include_str!("data/two-patterns.pcr");
/// The only atom of `MULTI`.
const NICKEL: &str = "Ni      NI      0.00000  0.00000  0.00000  0.30000   0.02083   0   0   0    0
                  0.00     0.00     0.00    31.00     0.00
";

const VARIANCE: f64 = 0.180_336_880_111_120_4;
const B_TO_U: f64 = 1.0 / (8.0 * PI * PI);

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

struct Project {
    conversion: Conversion,
    toml: toml::Table,
}

impl Project {
    fn file(&self, name: &str) -> &str {
        let mut files = self.conversion.files.iter();
        &files.find(|(n, _)| n == name).expect(name).1
    }

    fn has(&self, name: &str) -> bool {
        self.toml["parameters"].get(name).is_some()
    }

    fn entry(&self, name: &str) -> &toml::Value {
        let parameters = &self.toml["parameters"];
        parameters.get(name).unwrap_or_else(|| panic!("no {name}"))
    }

    fn value(&self, name: &str) -> f64 {
        self.entry(name)["value"].as_float().unwrap()
    }

    fn is_free(&self, name: &str) -> bool {
        self.entry(name).get("refine").is_some()
    }

    /// Master and factor.
    fn tie(&self, name: &str) -> (&str, f64) {
        let entry = self.entry(name);
        let master = entry["tie"].as_str().unwrap();
        let master = master.trim_start_matches('{').trim_end_matches('}');
        (master, entry["factor"].as_float().unwrap())
    }

    /// Where the points of the background are.
    fn points(&self) -> Vec<f64> {
        let points = self.toml["background"]["points"].as_array().unwrap();
        points.iter().map(|point| number(&point[0])).collect()
    }

    fn notes(&self) -> String {
        let notes = self.conversion.notes.iter();
        notes.map(|n| format!("{n}\n")).collect()
    }

    fn background(&self, two_theta: f64) -> f64 {
        self.series(two_theta, |name| self.value(name))
    }

    /// The Chebyshev series with these terms.
    fn series(&self, two_theta: f64, term: impl Fn(&str) -> f64) -> f64 {
        let angles = self.angles();
        let (low, high) = (angles[0], angles[angles.len() - 1]);
        let t = ((2.0 * two_theta - low - high) / (high - low)).acos();
        let terms = self.toml["model"]["background_terms"].as_integer().unwrap();
        (0..terms)
            .map(|k| term(&format!("pattern/background/{k}")) * (k as f64 * t).cos())
            .sum()
    }

    fn angles(&self) -> Vec<f64> {
        let first = |line: &str| line.split(' ').next().unwrap().parse().unwrap();
        self.file("data.xye").lines().map(first).collect()
    }
}

fn attempt(text: &str, options: &Options) -> Result<Project, String> {
    supplied(text, &Input::default(), options)
}

fn supplied(text: &str, input: &Input, options: &Options) -> Result<Project, String> {
    let pcr = Pcr::parse(text).unwrap().pcr;
    let conversion =
        convert_with(&pcr, std::slice::from_ref(input), options).map_err(|issues| {
            let lines = issues.iter().map(|issue| format!("{issue}\n"));
            lines.collect::<String>()
        })?;
    let toml = conversion.files[0].1.parse().unwrap();
    Ok(Project { conversion, toml })
}

fn project(text: &str) -> Project {
    attempt(text, &Options::default()).unwrap_or_else(|reasons| panic!("{reasons}"))
}

fn refusal(text: &str) -> String {
    match attempt(text, &Options::default()) {
        Ok(_) => panic!("converted"),
        Err(reasons) => reasons,
    }
}

fn dropping(text: &str) -> Project {
    let options = Options {
        drop_unsupported: true,
        ..Options::default()
    };
    attempt(text, &options).unwrap_or_else(|reasons| panic!("{reasons}"))
}

#[track_caller]
fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1.0e-9 * b.abs().max(1.0e-6), "{a} for {b}");
}

/// The fixture with `Aut` = 0 and this number of refined parameters.
fn counted(count: &str) -> String {
    let text = with(SINGLE, "0   0   0   0   1\n!Ipr", "0   0   0   0   0\n!Ipr");
    with(
        &text,
        "      16    !Number",
        &format!("  {count}    !Number"),
    )
}

#[test]
fn values_in_the_units_of_a_project() {
    let p = project(SINGLE);
    near(p.value("pattern/zero"), 0.012);
    near(p.value("pattern/displacement"), 0.03 * 200.0 * PI / 360.0);
    near(p.value("pattern/U"), 0.012 * VARIANCE);
    near(p.value("pattern/V"), -0.01 * VARIANCE);
    near(p.value("pattern/W"), 0.009 * VARIANCE);
    near(p.value("pattern/X"), 0.04);
    near(p.value("pattern/Y"), 0.05);
    near(p.value("pattern/S_L"), 0.02);
    near(p.value("pattern/H_L"), 0.03);
    near(p.value("Hexagonal/march"), 0.9);
    near(p.value("Hexagonal/O/uiso"), 0.7 * B_TO_U);
    // Monochromator of cos²2θ = 0.8.
    near(
        p.toml["instrument"]["polarization"].as_float().unwrap(),
        1.0 / 1.8,
    );
    near(p.value("Cubic/scale"), 1.2e-3 * 0.9);
    assert!(p.notes().contains("S_L D_L: the program integrates"));
    assert!(p.notes().contains("radius is taken as 200 mm"));
    let sites = p.file("Cubic.cif");
    assert!(sites.contains("Zr Zr 0.0 0.0 0.0 0.72"), "{sites}");
}

#[test]
fn displacement_scales_with_the_radius_given() {
    let options = Options {
        radius_mm: Some(500.0),
        ..Options::default()
    };
    let p = attempt(SINGLE, &options).ok().unwrap();
    near(p.value("pattern/displacement"), 0.03 * 500.0 * PI / 360.0);
    assert!(!p.notes().contains("radius is taken"));
}

/// The program stops no B at zero; the engine stops one that has no limit of its own.
#[test]
fn a_displacement_may_be_below_zero() {
    let entry = |p: &Project, name: &str, key: &str| {
        let value = p.entry(name).get(key).map(number);
        value.map(|u| u / B_TO_U)
    };
    let site = "Zr      ZR      0.00000  0.00000  0.00000 ";
    let below = with(
        SINGLE,
        &format!("{site} 0.40000"),
        &format!("{site}-0.20000"),
    );
    let p = project(&below);
    near(p.value("Cubic/Zr/uiso"), -0.2 * B_TO_U);
    assert!(entry(&p, "Cubic/Zr/uiso", "min").unwrap() < -0.2);
    assert_eq!(entry(&p, "Cubic/Y/uiso", "min"), None);
    assert!(!p.notes().contains("Biso"), "{}", p.notes());

    let p = project(SINGLE);
    assert!(entry(&p, "Cubic/Zr/uiso", "min").unwrap() < 0.0);
    assert!(entry(&p, "Cubic/Zr/occ", "min").unwrap() < 0.0);
    let limits = "  13    0.3000     0.4500     0.0000    0  Z_O";
    let own = "   4    0.1000     0.9000     0.0000    0  B_Zr";
    let p = project(&with(SINGLE, limits, own));
    near(entry(&p, "Cubic/Zr/uiso", "min").unwrap(), 0.1);
}

#[test]
fn codewords_become_free_and_tied_parameters() {
    let p = project(SINGLE);
    assert!(p.is_free("Cubic/Zr/uiso"));
    assert_eq!(p.tie("Cubic/Y/uiso"), ("Cubic/Zr/uiso", 1.0));
    assert_eq!(p.tie("Cubic/O/uiso"), ("Cubic/Zr/uiso", 0.5));
    near(
        p.entry("Cubic/O/uiso")["offset"].as_float().unwrap(),
        0.4 * B_TO_U,
    );
    let (master, factor) = p.tie("Cubic/Y/occ");
    assert_eq!((master, factor), ("Cubic/Zr/occ", -1.0));
    assert!(p.is_free("Cubic/a"));
    assert!(p.is_free("Hexagonal/a"));
    assert!(p.is_free("Hexagonal/c"));
    assert!(p.entry("pattern/V").get("refine").is_none());
    let z = p.entry("Hexagonal/O/z");
    near(z["min"].as_float().unwrap(), 0.3);
    near(z["max"].as_float().unwrap(), 0.45);
    // The absent codewords leave nothing behind.
    assert!(!p.has("Hexagonal/Zn/z"));
}

#[test]
fn the_number_of_refined_parameters_counts_without_aut_only() {
    let refined = |text: &str| project(text).file("project.toml").contains("refine = true");
    assert!(refined(&with(
        SINGLE,
        "      16    !Number",
        "       0    !Number"
    )));
    assert!(refined(&counted("16")));
    assert!(!refined(&counted(" 0")));
    let notes = project(&counted(" 0")).notes();
    assert_eq!(notes.matches("all stay fixed").count(), 1, "{notes}");
    assert!(!notes.contains("all terms are refined"));
}

#[test]
fn a_parameter_after_the_last_refined_one_stays_fixed() {
    let all = project(&counted("18"));
    let some = project(&counted("16"));
    assert!(all.is_free("Hexagonal/c"));
    let free = |p: &Project| p.file("project.toml").matches("refine = true").count();
    assert_eq!(free(&some) + 2, free(&all));
    assert!(!all.notes().contains("above the number"));
    let notes = some.notes();
    assert_eq!(
        notes
            .matches("above the number of refined parameters, 16;")
            .count(),
        1,
        "{notes}"
    );
}

#[test]
fn a_multiplier_alone_is_a_parameter_with_aut_only() {
    let v = ["        71.00         0.00", "        71.00         1.00"];
    let own = SINGLE.replace(v[0], v[1]);
    assert!(project(&own).is_free("Cubic/V"));
    let p = project(&counted("16").replace(v[0], v[1]));
    assert!(p.entry("pattern/V").get("refine").is_none());
    assert!(p.notes().contains("has a multiplier but no parameter"));
}

#[test]
fn widths_of_one_phase_alone_leave_none_to_the_pattern() {
    let shared = project(SINGLE);
    assert!(!shared.has("Cubic/U"));
    let row = "     0.012000    -0.010000     0.009000";
    let at = SINGLE.rfind(row).unwrap();
    let mut text = SINGLE.to_owned();
    text.replace_range(
        at..at + row.len(),
        "     0.012000    -0.010000     0.008000",
    );
    let own = project(&text);
    for label in ["U", "V", "W", "X", "Y"] {
        assert_eq!(own.value(&format!("pattern/{label}")), 0.0);
        assert!(
            own.entry(&format!("pattern/{label}"))
                .get("refine")
                .is_none()
        );
    }
    near(own.value("Cubic/W"), 0.009 * VARIANCE);
    near(own.value("Hexagonal/W"), 0.008 * VARIANCE);
    assert_eq!(own.tie("Hexagonal/U"), ("Cubic/U", 1.0));
}

#[test]
fn a_gaussian_size_adds_to_u_and_w() {
    let size = |v: &str| SINGLE.replace("0.040000     0.000000", &format!("0.040000     {v}"));
    let p = project(&size("0.002000"));
    near(p.value("pattern/U"), 0.014 * VARIANCE);
    near(p.value("pattern/V"), -0.01 * VARIANCE);
    near(p.value("pattern/W"), 0.011 * VARIANCE);
}

#[test]
fn an_overall_displacement_stands_beside_those_of_the_atoms() {
    let own = |b: &str, code: &str| {
        let text = with(
            SINGLE,
            " 0.1200000E-02   0.00000   0.00000",
            &format!(" 0.1200000E-02   0.00000   {b}"),
        );
        let codes = "      11.00000     0.000     0.000";
        with(&text, codes, &codes.replace("  0.000     0.000", code))
    };
    let p = project(&own("0.20000", "  0.000     0.000"));
    near(p.value("Cubic/b_overall"), 0.2);
    near(p.value("Cubic/Zr/uiso"), 0.4 * B_TO_U);
    assert!(!p.is_free("Cubic/b_overall") && !p.has("Hexagonal/b_overall"));

    // Number 4 is Biso of Zr, here with half its shift.
    let p = project(&own("-0.30000", "  0.000    40.500"));
    let (master, factor) = p.tie("Cubic/b_overall");
    assert_eq!(master, "Cubic/Zr/uiso");
    near(factor, 0.5 / B_TO_U);
    let p = project(&own("0.00000", "  0.000   901.000"));
    assert!(p.is_free("Cubic/b_overall") && p.is_free("Cubic/Zr/uiso"));
}

/// `beta` for the zinc of the hexagonal phase, on a threefold axis.
fn anisotropic(beta: &str, codes: &str, bov: &str) -> String {
    let atom = "Zn      ZN      0.33333  0.66667  0.00000  0.50000   0.16667   0   0   0    0\n";
    let row = "                  0.00     0.00     0.00   121.00     0.00\n";
    let before = [atom, row].concat();
    let after = format!(
        "{}{}   {beta}\n   {codes}\n",
        atom.replace("0   0   0    0\n", "0   0   2    0\n"),
        row.replace("121.00", "  0.00"),
    );
    let text = with(SINGLE, &before, &after);
    with(
        &text,
        " 0.3000000E-03   0.00000   0.00000",
        &format!(" 0.3000000E-03   0.00000   {bov}"),
    )
}

/// U₁₁ U₂₂ U₃₃ U₂₃ U₁₃ U₁₂ of the zinc.
fn tensor(p: &Project) -> Vec<f64> {
    let (_, rows) = p.file("Hexagonal.cif").split_once("_aniso_U_12\n").unwrap();
    let row = rows.strip_prefix("Zn ").unwrap().lines().next().unwrap();
    row.split(' ').map(|v| v.parse().unwrap()).collect()
}

#[test]
fn beta_becomes_a_displacement_tensor() {
    let codes = " 271.00   271.00   281.00   270.50     0.00     0.00";
    let p = project(&anisotropic(
        "0.02 0.02 0.006 0.01 0.0 0.0",
        codes,
        "0.00000",
    ));
    // a* = 2/(a√3), c* = 1/c.
    let along_a = 0.02 * 0.75 * 3.25 * 3.25 / (2.0 * PI * PI);
    let along_c = 0.006 * 5.207 * 5.207 / (2.0 * PI * PI);
    let expected = [along_a, along_a, along_c, 0.0, 0.0, 0.5 * along_a];
    for (u, expected) in tensor(&p).into_iter().zip(expected) {
        near(u, expected);
    }
    assert!(p.is_free("Hexagonal/Zn/u11"));
    assert!(p.is_free("Hexagonal/Zn/u33"));
    assert!(!p.has("Hexagonal/Zn/u22") && !p.has("Hexagonal/Zn/u12"));
    assert!(!p.has("Hexagonal/Zn/uiso"));
    assert!(p.has("Hexagonal/O/uiso"));
    assert!(!p.notes().contains("does not go with the symmetry"));
}

#[test]
fn an_overall_displacement_leaves_a_tensor_alone() {
    let none = " 0 0 0 0 0 0";
    let p = project(&anisotropic("0.02 0.02 0.006 0.01 0 0", none, "0.80000"));
    let without = project(&anisotropic("0.02 0.02 0.006 0.01 0 0", none, "0.00000"));
    assert_eq!(tensor(&p), tensor(&without));
    near(p.value("Hexagonal/b_overall"), 0.8);
}

#[test]
fn a_code_against_the_site_symmetry_is_noted() {
    let codes = " 271.00     0.00     0.00     0.00     0.00     0.00";
    let text = anisotropic("0.02 0.02 0.006 0.01 0.0 0.0", codes, "0.00000");
    let text = with(
        &text,
        "   0   7   2   4   1   1   1   0   0   0   0   0   0   1   0   0   0   0   1",
        "   0   7   2   4   1   1   1   0   0   0   0   0   0   1   0   0   0   0   0",
    );
    let p = project(&with(
        &text,
        "16    !Number of refined parameters",
        "27    !Number of refined parameters",
    ));
    assert!(p.is_free("Hexagonal/Zn/u11"));
    assert!(p.notes().contains("u22 does not go with the symmetry"));
}

#[test]
fn an_occupancy_below_zero_keeps_its_tie() {
    let coded = |occ: &str, code: &str| {
        let zinc = "0.50000   0.16667   0   0   0    0\n                  0.00     0.00     0.00   121.00     0.00";
        let oxygen = "0.70000   0.16667   0   0   0    0\n                  0.00     0.00   131.00     0.00     0.00";
        let text = with(
            SINGLE,
            zinc,
            &zinc.replace("121.00     0.00", "121.00   271.00"),
        );
        let new = (oxygen.replace("0.16667", occ)).replace("131.00     0.00     0.00", code);
        with(&text, oxygen, &new)
    };
    for occ in ["0.01000", "-0.01000"] {
        let p = project(&coded(occ, "131.00     0.00  -271.00"));
        let entry = p.entry("Hexagonal/O/occ");
        assert!(entry.get("tie").is_some());
        assert_eq!(p.value("Hexagonal/O/occ") < 0.0, occ.starts_with('-'));
    }
}

#[test]
fn occupancies_in_any_unit() {
    let occ = |cation: &str, oxygen: &str| {
        let text = SINGLE.replace("0.16667   0   0   0    0", "OCC   0   0   0    0");
        text.replacen("OCC", cation, 1).replacen("OCC", oxygen, 1)
    };
    let plain = project(SINGLE);
    let p = project(&occ("2.00000", "1.00000"));
    near(p.value("Hexagonal/Zn/occ"), 1.0);
    near(p.value("Hexagonal/O/occ"), 0.5);
    near(
        p.value("Hexagonal/scale") / plain.value("Hexagonal/scale"),
        144.0,
    );
    assert!(p.notes().contains("Occ is 12.0000 times m/M"));
    let p = project(&occ("0.08333", "0.08333"));
    near(p.value("Hexagonal/Zn/occ"), 6.0 * 0.08333);
    assert!(p.notes().contains("no site is then full"));
}

#[test]
fn a_rhombohedral_cell_counts_as_the_hexagonal_one() {
    let phase = |symbol: &str, cell: &str| {
        let text = with(SINGLE, "F m -3 m    ", symbol);
        let text = with(
            &text,
            "   5.140000   5.140000   5.140000  90.000000  90.000000  90.000000",
            cell,
        );
        let text = with(&text, "0.40000   0.01500", "0.40000   0.08333");
        let text = with(&text, "0.40000   0.00500", "0.00000   0.00000");
        with(&text, "0.60000   0.04000", "0.60000   0.00000")
    };
    let hexagonal = project(&phase("R -3 m", "  4.0 4.0 10.0 90.0 90.0 120.0"));
    let rhombohedral = project(&phase("R -3 m:R", "  4.0 4.0 4.0 60.5 60.5 60.5"));
    near(hexagonal.value("Cubic/scale"), 1.2e-3 * 0.9);
    near(rhombohedral.value("Cubic/scale"), 9.0 * 1.2e-3 * 0.9);
}

#[test]
fn polarization_and_wavelengths_in_the_scale() {
    let optics = |ilo: &str, line: &str| {
        let text = with(SINGLE, "1   0   0   0   0   0   0   1   0", ilo);
        let text = with(&text, "-0.03000   31.0", " 0.00000    0.0");
        with(
            &text,
            " 1.540600 1.544400  0.50000   50.000  20.000  0.8000  0.0000   60.00    0.0000",
            line,
        )
    };
    let laboratory = "1   0   0   0   0   0   0   1   0";
    let synchrotron = "1   0   0   3   0   0   0   1   0";
    let two = project(SINGLE);
    assert_eq!(two.toml["instrument"]["line"].as_array().unwrap().len(), 2);
    let equal = project(&optics(
        laboratory,
        " 1.5406 1.5406  0.5 50.0 20.0  0.8 0.0 60.0 0.0",
    ));
    near(equal.value("Cubic/scale"), two.value("Cubic/scale"));
    near(
        equal.toml["instrument"]["wavelength"].as_float().unwrap(),
        1.5406,
    );
    let p = project(&optics(
        synchrotron,
        " 0.8 0.8  0.0 50.0 20.0  1.0 0.0 60.0 0.1",
    ));
    near(
        p.toml["instrument"]["polarization"].as_float().unwrap(),
        0.9,
    );
    near(p.value("Cubic/scale"), 1.2e-3 * 0.5);
}

fn with_point(before: &str, own: &str) -> Project {
    let text = with(SINGLE, before, &format!("{own}\n{before}"));
    project(&with(&text, "2   4   1   1   1", "2   5   1   1   1"))
}

/// By calculations with the program, which goes through the points as they are written.
#[test]
fn a_point_of_the_background_behind_the_one_before_it_makes_a_step() {
    let last = "      100.0000        75.0000";
    let name = |i| format!("pattern/background/point{i}");
    let plain = project(SINGLE);
    let p = with_point(last, "       30.0000        50.0000        471.00");
    let points = p.points();
    assert_eq!(points.len(), 5);
    assert!(points[2] < 60.0 && points[2] > 59.999_99);
    assert_eq!(points[3], 60.0);
    near(p.value(&name(3)), plain.value(&name(3)));
    near(p.value(&name(4)), 50.0 + 25.0 * 30.0 / 70.0);
    near(p.value(&name(5)), 75.0);
    assert!(p.is_free(&name(4)));

    let tied = with_point(last, "       30.0000        50.0000        181.00");
    let (master, factor) = tied.tie(&name(4));
    assert_eq!(master, name(2));
    near(factor, 40.0 / 70.0);

    let twice = with_point(last, "       60.0000        50.0000          0.00");
    assert_eq!(twice.points()[3], 60.0);
    near(twice.value(&name(4)), 50.0);
    assert!(!twice.is_free(&name(4)));
}

/// The phase of zinc oxide in a group with free positions, and with modes.
fn of_modes(amplitudes: &str) -> String {
    let changes = [
        ("P 63 m c", "P 3".to_owned()),
        (
            "   2   0   0 0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 3",
            {
                let count = amplitudes.lines().count();
                format!(
                    "   2   0   0 0.0 0.0 1.0   6   0   0   0   {count}        0.000   0   7   0\nP 3"
                )
            },
        ),
        (
            "0.00     0.00   131.00     0.00     0.00",
            "0 0 0 0 0".to_owned(),
        ),
        (
            "  13    0.3000     0.4500     0.0000    0  Z_O",
            "  13   -1.0000     1.0000     0.0000    0  A1".to_owned(),
        ),
        (
            " 0.3000000E-03 ",
            format!(
                "V_MODES 5
 1 O  G1 0.0 0.0 0.1 0.5
 2 O  G2 0.0 0.0 0.2 1.0
 2 O  G2 0.1 0.3 0.0 1.0
 1 Zn G1 0.0 0.0 0.1 1.0
 1 X  G1 0.0 0.0 0.1 1.0
A_MODES {} 1
{amplitudes} 0.3000000E-03 ",
                amplitudes.lines().count()
            ),
        ),
    ];
    let start = SINGLE.find("\nHexagonal\n").unwrap();
    let (before, phase) = SINGLE.split_at(start);
    let phase = changes
        .iter()
        .fold(phase.to_owned(), |text, (old, new)| with(&text, old, new));
    format!("{before}{phase}")
}

fn place(p: &Project, label: &str) -> [f64; 3] {
    let line = p
        .file("Hexagonal.cif")
        .lines()
        .find(|l| l.starts_with(&format!("{label} ")));
    let mut numbers = line.unwrap().split(' ').skip(2).map(|x| x.parse().unwrap());
    std::array::from_fn(|_| numbers.next().unwrap())
}

#[test]
fn only_what_symmetry_holds_is_moved_onto_a_fraction() {
    let text = with(SINGLE, "0.66667  0.38200", "0.66667  0.50002");
    let p = project(&text);
    for (label, z) in [("Zn", 0.0), ("O", 0.50002)] {
        assert_eq!(place(&p, label), [1.0 / 3.0, 2.0 / 3.0, z]);
    }
}

#[test]
fn positions_by_amplitudes_of_modes() {
    let text = of_modes("A1 0.6 0.0\nA2 -0.2 0.0\n");
    let pcr = Pcr::parse(&text).unwrap().pcr;
    assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);
    let p = project(&text);
    let expected = [0.33333 - 0.02, 0.66667 - 0.06, 0.382 + 0.03 - 0.04];
    let oxygen = place(&p, "O").into_iter().zip(expected);
    for (a, b) in oxygen.chain([(place(&p, "Zn")[2], 0.06)]) {
        assert!((a - b).abs() < 1.0e-9, "{a} for {b}");
    }
    assert!(p.notes().contains("no atom is called X"), "{}", p.notes());
    assert!(!p.has("Hexagonal/O/z"));
}

#[test]
fn refined_amplitudes_move_the_coordinates() {
    let p = project(&of_modes("A1 0.6 131.0\nA2 -0.2 190.5\n"));
    let phase = &p.toml["phase"].as_array().unwrap()[1];
    let names = phase["amplitudes"].as_array().unwrap().iter();
    let names: Vec<&str> = names.map(|name| name.as_str().unwrap()).collect();
    assert_eq!(names, ["A1", "A2"]);
    let [first, second] = ["A1", "A2"].map(|a| format!("Hexagonal/amplitude_{a}"));
    for (name, value) in [(&first, 0.6), (&second, -0.2)] {
        assert!(p.is_free(name));
        near(p.value(name), value);
    }
    // A sum of both, and one coordinate for each.
    let z = |a1: f64, a2: f64| tied(&p, "Hexagonal/O/z", &[(&first, a1), (&second, a2)]);
    near(z(0.6, -0.2), 0.382 + 0.03 - 0.04);
    near(z(1.0, 0.5), 0.382 + 0.05 + 0.1);
    for (name, master) in [("Hexagonal/Zn/z", &first), ("Hexagonal/O/x", &second)] {
        let at = |value: f64| tied(&p, name, &[(master, value)]);
        assert!((at(1.0) - at(0.0) - 0.1).abs() < 1.0e-6);
        near(at(p.value(master)), p.value(name));
    }
}

#[test]
fn an_amplitude_that_moves_nothing_stays_fixed() {
    let zinc = " 1 Zn G1 0.0 0.0 0.1 1.0\n";
    let oxygen = " 1 O  G1 0.0 0.0 0.1 0.5\n";
    let modes = of_modes("A1 0.6 131.0\nA2 -0.2 191.0\n");
    let still = with(&modes, zinc, &zinc.replace("0.1", "0.0"));
    let p = project(&with(&still, oxygen, &oxygen.replace("0.1", "0.0")));
    assert!(!p.has("Hexagonal/amplitude_A1") && p.is_free("Hexagonal/amplitude_A2"));
    assert!(p.notes().contains("A1 is refined, but moves no atom"));
}

#[test]
fn multipliers_beside_modes_name_no_parameter_without_aut() {
    let zinc = " 1 Zn G1 0.0 0.0 0.1 1.0\n";
    let modes = of_modes("A1 0.6 131.0\nA2 -0.2 1.0\n");
    let modes = with(&modes, "0   0   0   0   1\n!Ipr", "0   0   0   0   0\n!Ipr");
    let modes = with(&modes, zinc, &zinc.replace("0.1", "0.0"));
    let oxygen = modes.rfind("0.38200").unwrap();
    let (before, after) = modes.split_at(oxygen);
    let given = format!(
        "{before}{}",
        after.replacen(" 0 0 0 0 0\n", " 1 1 1 0 0\n", 1)
    );
    assert_ne!(given, modes);
    let p = project(&given);
    assert!(p.notes().contains("A2 has a multiplier but no parameter"));
    assert!(!p.notes().contains("refined itself and by modes"));
    assert_eq!(p.toml, project(&modes).toml);
    assert!(p.is_free("Hexagonal/amplitude_A1") && !p.has("Hexagonal/amplitude_A2"));
}

/// The value of a tie at these values of others, the rest as in the project.
fn tied(p: &Project, name: &str, at: &[(&str, f64)]) -> f64 {
    let text = p.entry(name)["tie"].as_str().unwrap().replace('-', "+ -");
    let term = |term: &str| match term.split_once('*') {
        None => term.replace("- ", "-").trim().parse().unwrap(),
        Some((factor, master)) => {
            let factor: f64 = factor.replace("- ", "-").trim().parse().unwrap();
            let master = master.trim().trim_matches(['{', '}']);
            let own = at.iter().find(|(name, _)| *name == master);
            factor * own.map_or_else(|| p.value(master), |(_, value)| *value)
        }
    };
    text.split('+')
        .map(str::trim)
        .filter(|t| !t.is_empty())
        .map(term)
        .sum()
}

#[test]
fn a_value_with_the_codeword_of_an_amplitude_moves_with_it() {
    let p = project(&of_modes("A1 0.6 41.0\nA2 -0.2 0.0\n"));
    let (master, factor) = p.tie("Cubic/Zr/uiso");
    assert_eq!(master, "Hexagonal/amplitude_A1");
    near(factor, 1.0 / (8.0 * std::f64::consts::PI.powi(2)));
}

#[test]
fn a_gaussian_size_is_refined_with_the_widths_it_adds_to() {
    let widths = |codes: &str| {
        let old = "        71.00         0.00        61.00        81.00         0.00         0.00         0.00\n";
        assert_eq!(SINGLE.matches(old).count(), 2);
        project(&SINGLE.replace(old, codes))
    };
    // As many values as numbers can move apart.
    let p = widths(" 71.0 0.0 61.0 81.0 0.0 401.0 0.0\n");
    assert!(p.is_free("pattern/U") && p.is_free("pattern/W"));
    let p = widths(" 71.0 0.0 0.0 81.0 0.0 401.0 0.0\n");
    assert!(p.is_free("pattern/U") && p.is_free("pattern/W"));
    // V has the number of U, so that all three hang on two numbers.
    let p = widths(" 71.0 70.5 0.0 81.0 0.0 401.0 0.0\n");
    let (u, v, w) = ("pattern/U", "pattern/V", "pattern/W");
    assert!(p.is_free(u) && p.is_free(v));
    let (from_u, from_v) = (p.value(u) + 0.3, p.value(v) + 0.1);
    near(tied(&p, w, &[]), p.value(w));
    near(tied(&p, w, &[(u, from_u), (v, from_v)]), p.value(w) + 0.1);
}

#[test]
fn limits_hold_beside_a_sum_for_the_value_that_has_the_number_alone() {
    let codes = "        71.00         0.00        61.00        81.00         0.00         0.00         0.00\n";
    let limits = "  13    0.3000     0.4500     0.0000    0  Z_O";
    let limited = |w: &str| {
        let text = SINGLE.replace(codes, " 0.0 0.0 71.0 71.0 0.0 401.0 0.0\n");
        let text = text.replace("0.009000     0.050000", &format!("{w}     0.050000"));
        project(&with(
            &text,
            limits,
            "   7    0.0400     0.2000     0.0000    0  X",
        ))
    };
    let p = limited("0.050000");
    let (linear, w) = (p.entry("pattern/Y"), p.entry("pattern/W"));
    assert!(linear.get("tie").is_some() && w.get("max").is_none());
    near(linear["min"].as_float().unwrap(), 0.04);
    near(linear["max"].as_float().unwrap(), 0.2);

    // The limits are of the first value with the number, which here is only a part of ours.
    let p = limited("0.009000");
    assert!(p.entry("pattern/Y").get("max").is_none());
    assert!(p.notes().contains("those of one part are left out"));
}

fn background(kind: &str, rows: &str) -> Project {
    project(&with_background(kind, rows))
}

/// The fixture with its points replaced by a spline through these.
fn with_spline(points: &[(f64, f64, f64)]) -> String {
    let rows = |points: &[(f64, f64, f64)]| -> String {
        let row = |(x, y, code): &(f64, f64, f64)| format!("  {x}  {y}  {code}\n");
        points.iter().map(row).collect()
    };
    let text = with(
        SINGLE,
        "2   4   1   1   1",
        &format!("2   -{}   1   1   1", points.len()),
    );
    let from = text.find("       20.0000       100.0000").unwrap();
    let to = text.find("! Excluded regions").unwrap();
    [&text[..from], &rows(points), &text[to..]].concat()
}

fn heights(p: &Project) -> Vec<f64> {
    let number = 1..=p.points().len();
    let name = |i| format!("pattern/background/point{i}");
    number.map(|i| p.value(&name(i))).collect()
}

fn between(p: &Project, x: f64) -> f64 {
    let (at, y) = (p.points(), heights(p));
    let i = at.partition_point(|at| *at < x).max(1) - 1;
    y[i] + (x - at[i]) / (at[i + 1] - at[i]) * (y[i + 1] - y[i])
}

/// By calculations with the program, which takes the last height at the end of the data too.
#[test]
fn a_spline_ends_at_the_last_height_with_the_data() {
    let rows = [
        (20.0, 100.0, 0.0),
        (40.0, 90.0, 0.0),
        (45.0, 80.0, 0.0),
        (55.0, 80.0, 0.0),
        (60.0, 78.0, 0.0),
        (70.0, 75.0, 471.0),
    ];
    let p = project(&with_spline(&rows));
    assert_eq!(p.points(), [20.0, 40.0, 45.0, 55.0, 60.0, 70.0, 100.0]);
    let kind = &p.toml["background"]["interpolation"];
    assert_eq!(kind.as_str(), Some("spline"));
    let (master, factor) = p.tie("pattern/background/point7");
    assert_eq!((master, factor), ("pattern/background/point6", 1.0));
}

#[test]
fn a_spline_through_points_that_are_not_in_order_moves_as_its_heights() {
    let text = |height: f64| {
        with_spline(&[
            (30.0, 100.0, 0.0),
            (50.0, 90.0, 0.0),
            (40.0, height, 471.0),
            (60.0, 70.0, 0.0),
            (80.0, 75.0, 0.0),
            (100.0, 80.0, 0.0),
        ])
    };
    let (p, higher) = (project(&text(95.0)), project(&text(105.0)));
    assert!(p.points().windows(2).all(|w| w[0] < w[1]));
    assert!((between(&p, 25.0) - 100.0).abs() < 1.0e-9);
    assert!((between(&p, 80.0) - 75.0).abs() < 1.0e-6);
    assert!(p.notes().contains("the spline of the program"));

    let name = |i: usize| format!("pattern/background/point{i}");
    let points = p.points();
    let free: Vec<usize> = (1..=points.len())
        .filter(|i| p.is_free(&name(*i)))
        .collect();
    let [master] = free[..] else {
        panic!("{free:?}")
    };
    let gain = |x: f64| between(&higher, x) - between(&p, x);
    let step = gain(points[master - 1]);
    assert!(step.abs() >= 10.0 - 0.2, "{step}");
    let mut followers = 0;
    for (i, x) in points.iter().enumerate() {
        let name = name(i + 1);
        if i + 1 == master || p.entry(&name).get("tie").is_none() {
            continue;
        }
        followers += 1;
        let tie = p.entry(&name)["tie"].as_str().unwrap();
        let (_, term) = tie.split_once(' ').unwrap();
        let term = term.replacen("+ ", "", 1).replacen("- ", "-", 1);
        let (factor, tied_to) = term.split_once(" * ").unwrap();
        let factor: f64 = factor.parse().unwrap();
        assert_eq!(tied_to, format!("{{pattern/background/point{master}}}"));
        // Both are straight lines within 0.1 % of their curves.
        assert!((factor * step - gain(*x)).abs() < 0.3, "{factor} at {x}");
    }
    assert!(followers > 10, "{followers}");
}

#[test]
fn a_spline_that_starts_above_the_data_is_level_up_to_there() {
    let rows = [30.0, 40.0, 55.0, 60.0, 80.0, 100.0].map(|x| (x, 120.0 - x, 0.0));
    let p = project(&with_spline(&rows));
    assert!((between(&p, 25.0) - 90.0).abs() < 1.0e-9);
    assert!((between(&p, 47.0) - 73.0).abs() < 0.1);
}

#[test]
fn a_spline_with_two_points_at_one_place_is_refused() {
    let rows = [
        (20.0, 100.0, 0.0),
        (45.0, 80.0, 0.0),
        (45.0, 70.0, 0.0),
        (60.0, 70.0, 0.0),
        (80.0, 70.0, 0.0),
        (100.0, 75.0, 0.0),
    ];
    let reason = refusal(&with_spline(&rows));
    assert!(reason.contains("at one place"), "{reason}");
}

/// The fixture with this kind of background and these rows of it.
fn with_background(kind: &str, rows: &str) -> String {
    let text = with(
        SINGLE,
        "2   4   1   1   1",
        &format!("2   {kind}   1   1   1"),
    );
    let from = text.find("       20.0000       100.0000").unwrap();
    let to = text.find("! Excluded regions").unwrap();
    let after = text.find("  0.01200   21.0").unwrap();
    let after = after + text[after..].find('\n').unwrap() + 1;
    let place = |text: &str| {
        // Coefficients stand after the zero, points before the excluded regions.
        [&text[..from], &text[to..after], rows, &text[after..]].concat()
    };
    place(&text)
}

#[test]
fn every_background_is_the_same_function() {
    let polynomial = background(
        "0",
        "  50.0 -20.0  8.0 0.0 0.0 0.0\n  171.0 0.0 0.0 0.0 0.0 0.0\n",
    );
    for x in [20.0, 47.0, 100.0] {
        let u = x / 50.0 - 1.0;
        near(polynomial.background(x), 50.0 - 20.0 * u + 8.0 * u * u);
    }
    assert!(polynomial.is_free("pattern/background/0"));
    assert!(!polynomial.is_free("pattern/background/2"));

    let rest = "  0 0 0 0 0 0\n  0 0 0 0 0 0\n";
    let chebyshev = format!("  50.0 -20.0  8.0 0 0 0\n  0 0 0 0 0 0\n{rest}{rest}{rest}");
    let p = background("-5", &chebyshev);
    for (x, t) in [(20.0, -1.0), (60.0, 0.0), (80.0, 0.5f64)] {
        near(p.background(x), 50.0 - 20.0 * t + 8.0 * (2.0 * t * t - 1.0));
    }
    let cosine = format!("  50.0 -20.0  8.0 0 0 0\n  0 0 0 0 0 0\n{rest}{rest}");
    let p = background("-4", &cosine);
    for x in [20.0f64, 60.0, 100.0] {
        let expected = 50.0 - 20.0 * x.to_radians().cos() + 8.0 * (2.0 * x).to_radians().cos();
        assert!((p.background(x) - expected).abs() < 0.15);
    }
}

#[test]
fn a_function_of_the_background_below_zero_is_told() {
    let none = "  0 0 0 0 0 0\n";
    let of = |codes: &str, constant: &str| format!("  {constant} 0 0 0 0 0\n  {codes} 0 0 0 0 0\n");
    let rows = |kind: &str, codes: &str| match kind {
        "0" => of(codes, "-30.0"),
        "-5" => of(codes, "-30.0") + &none.repeat(6),
        "-4" => of(codes, "-30.0") + &none.repeat(4),
        "-3" => of(codes, "1.0") + "  0 0 0 -100.0 0 0\n" + none,
        _ => {
            let waves = "  300.0 0 0 0 0 0\n  0 0 0 0 0 0\n  2.5 0 0 0 0 0\n";
            of(codes, "1.0") + waves + none
        }
    };
    let told = "which the program takes as zero";
    for kind in ["0", "-5", "-4", "-3", "-1"] {
        let said = refusal(&with_background(kind, &rows(kind, "0")));
        assert!(said.contains(told), "{kind}: {said}");
        assert!(
            background(kind, &rows(kind, "171.0"))
                .notes()
                .contains(told)
        );
    }
    assert!(!background("0", &of("0", "30.0")).notes().contains(told));
    let points: Vec<_> = (0..8)
        .map(|i| (20.0 + 12.0 * f64::from(i), -30.0, 0.0))
        .collect();
    assert!(!project(&with_spline(&points)).notes().contains(told));
}

#[test]
fn a_measured_or_filtered_background_below_zero_stays() {
    let input = Input {
        background: Some(Data {
            two_theta: vec![20.0, 100.0],
            intensity: vec![-30.0, -30.0],
            ..Data::default()
        }),
        ..Input::default()
    };
    for (kind, rows) in [
        ("1", "  1.0 0.0 0.0 0.0\n  0.0 0 0 0\n"),
        ("-2", "    101\n"),
    ] {
        let text = with_background(kind, rows);
        let p = supplied(&text, &input, &Options::default()).ok().unwrap();
        assert!(!p.notes().contains("as zero"), "{kind}: {}", p.notes());
        assert!(p.toml["background"].get("least").is_none());
    }
}

/// The background at `x` after its free terms are moved, with the others by their ties.
fn moved(p: &Project, by: f64, x: f64) -> f64 {
    let free = |name: &str| p.value(name) + if p.is_free(name) { by } else { 0.0 };
    p.series(x, |name| match p.entry(name).get("tie") {
        None => free(name),
        Some(tie) => {
            let parts = tie.as_str().unwrap().replace(" - ", " + -");
            let part = |part: &str| match part.split_once(" * ") {
                None => part.parse::<f64>().unwrap(),
                Some((factor, name)) => {
                    let name = name.trim_matches(['{', '}']);
                    assert!(p.is_free(name));
                    factor.parse::<f64>().unwrap() * free(name)
                }
            };
            parts.split(" + ").map(part).sum()
        }
    })
}

#[test]
fn a_fixed_term_of_the_background_stays_fixed() {
    // The quadratic term keeps its coefficient: the change is a straight line.
    let rows = "  50.0 -20.0  8.0 3.0 0.0 0.0\n  171.0 181.0 0.0 0.0 0.0 0.0\n";
    let p = background("0", rows);
    let free = (0..4).filter(|k| p.is_free(&format!("pattern/background/{k}")));
    assert_eq!(free.count(), 2);
    let change = |x| moved(&p, 5.0, x) - p.background(x);
    near(moved(&p, 0.0, 47.0), p.background(47.0));
    near(change(30.0) + change(90.0), 2.0 * change(60.0));
    near(change(20.0) + change(100.0), 2.0 * change(60.0));
    assert!((change(100.0) - change(20.0)).abs() > 1.0);

    // Two coefficients with one number move together.
    let rows = "  50.0 -20.0  8.0 0.0 0.0 0.0\n  0.0 171.0 172.0 0.0 0.0 0.0\n";
    let p = background("0", rows);
    let change = |x| moved(&p, 5.0, x) - p.background(x);
    let shape = |x: f64| (x / 50.0 - 1.0) + 2.0 * (x / 50.0 - 1.0).powi(2);
    assert!(change(50.0).abs() < 1.0e-9);
    near(change(100.0) / change(80.0), shape(100.0) / shape(80.0));

    // A cosine that starts at zero is refined as well.
    let none = "  0 0 0 0 0 0\n";
    let rows = format!("  50.0 0 0 0 0 0\n  0 0 171.0 0 0 0\n{none}{none}{none}{none}");
    let p = background("-4", &rows);
    let change = |x| moved(&p, 5.0, x) - p.background(x);
    let ratio = change(100.0) / change(30.0);
    assert!((ratio - 200f64.to_radians().cos() / 60f64.to_radians().cos()).abs() < 1.0e-2);
}

#[test]
fn a_term_of_the_background_follows_what_else_has_its_number() {
    let rows = |codes: &str| format!("  50.0 -20.0  8.0 0.0 0.0 0.0\n  {codes}\n");
    let p = background("0", &rows("20.5 0.0 0.0 0.0 0.0 0.0"));
    let (master, factor) = p.tie("pattern/background/0");
    assert_eq!(master, "pattern/zero");
    near(factor, 0.5);

    // The second coefficient moves the first two terms, so that one of three values follows.
    let p = background("0", &rows("20.5 171.0 0.0 0.0 0.0 0.0"));
    assert!(p.is_free("pattern/background/0") && p.is_free("pattern/background/1"));
    let [start, slope] = ["0", "1"].map(|i| p.value(&format!("pattern/background/{i}")));
    let zero = |start: f64, slope: f64| {
        let at = [
            ("pattern/background/0", start),
            ("pattern/background/1", slope),
        ];
        tied(&p, "pattern/zero", &at)
    };
    near(zero(start, slope), 0.012);
    near(zero(start + 0.5, slope), 1.012);
    // Over 20 to 100 degrees the coefficient makes 0.2 of the first for 0.8 of the second.
    near(zero(start + 0.2, slope + 0.8), 0.012);
}

#[test]
fn negative_powers_end_the_long_polynomial() {
    let none = "  0 0 0 0 0 0\n";
    let p = background(
        "-3",
        &format!("  5.0 0 0 0 0 0\n{none}  0 0 0 0 100.0 0\n  0 0 0 0 171.0 0\n"),
    );
    for x in [20.0, 47.0, 100.0] {
        near(p.background(x), 5.0);
    }
    let inverse = &p.toml["background"]["inverse"];
    assert_eq!(inverse["at"].as_float(), Some(1.0));
    assert_eq!(inverse["terms"].as_integer(), Some(3));
    near(p.value("pattern/background/inverse2"), 100.0);
    assert!(p.is_free("pattern/background/inverse2"));
    assert!(!p.is_free("pattern/background/inverse1"));
}

#[test]
fn a_background_through_points_keeps_them() {
    let p = project(SINGLE);
    let points = p.points();
    assert_eq!(points, [20.0, 45.0, 60.0, 100.0]);
    near(p.value("pattern/background/point2"), 80.0);
    assert!(p.is_free("pattern/background/point2"));
    assert!(!p.is_free("pattern/background/point3"));
}

#[test]
fn lines_through_points_are_level_beyond_the_ends() {
    let p = project(&with(
        &with(
            SINGLE,
            "       20.0000       100.0000",
            "       25.0000       100.0000",
        ),
        "      100.0000        75.0000",
        "       90.0000        75.0000",
    ));
    let points = p.points();
    assert_eq!(points.len(), 6);
    assert!(points[0] <= 20.0 && points[5] >= 100.0, "{points:?}");
    let (master, factor) = p.tie("pattern/background/point2");
    assert_eq!((master, factor), ("pattern/background/point1", 1.0));
    near(p.value("pattern/background/point6"), 75.0);
}

fn number(value: &toml::Value) -> f64 {
    let whole = value.as_integer().map(|v| v as f64);
    value.as_float().or(whole).unwrap()
}

#[test]
fn a_diffuse_background_keeps_its_distances() {
    let none = "  0 0 0 0 0 0\n";
    let rows = format!(
        "  50.0 0 0 0 0 0\n{none}  7.0 0 0 0 0 0\n  271.0 0 0 0 0 0\n  2.5 0 0 0 0 0\n{none}"
    );
    let p = background("-1", &rows);
    let distances = p.toml["background"]["distances"].as_array().unwrap();
    assert_eq!(distances.iter().map(number).collect::<Vec<_>>(), [2.5]);
    near(p.value("pattern/background/debye1"), 7.0);
    assert!(p.is_free("pattern/background/debye1"));
    assert!(!p.is_free("pattern/background/distance1"));
}

#[test]
fn a_filtered_background_keeps_its_least_value() {
    let input = Input {
        background: Some(Data {
            two_theta: vec![20.0, 100.0],
            intensity: vec![5.0, 9.0],
            ..Data::default()
        }),
        least_background: Some(5.0),
        ..Input::default()
    };
    let text = with_background("-2", "    50\n");
    let p = supplied(&text, &input, &Options::default()).ok().unwrap();
    assert!(p.toml["background"].get("filter").is_some());
    near(p.toml["background"]["least"].as_float().unwrap(), 5.0);
}

#[test]
fn a_filter_takes_no_less_than_a_sixth_of_the_points() {
    let points = 601;
    let of = |line: &str| {
        let own = |f: &dyn Fn(usize) -> f64| (0..points).map(f).collect::<Vec<f64>>();
        let input = Input {
            data: Some(Data {
                two_theta: own(&|i| 20.0 + 0.1 * i as f64),
                intensity: own(&|_| 100.0),
                ..Data::default()
            }),
            background: Some(Data {
                two_theta: vec![20.0, 100.0],
                intensity: vec![5.0, 9.0],
                ..Data::default()
            }),
            ..Input::default()
        };
        let text = with_background("-2", line);
        let p = supplied(&text, &input, &Options::default()).ok().unwrap();
        let filter = p.toml["background"]["filter"].as_integer().unwrap();
        (filter, p.notes())
    };
    assert_eq!(of("    101.00  1\n").0, 101);
    let (filter, told) = of("    100\n");
    assert_eq!(filter, 101);
    assert!(told.contains("no less than a sixth"), "{told}");
    assert!(!told.contains("win_cyc") && of("    300 2\n").1.contains("win_cyc"));
}

#[test]
fn a_measured_background_needs_its_file() {
    let text = with_background("1", "  1.2 7.0 0.01 0.5\n  271.0 0 0 0\n");
    assert!(refusal(&text).contains("background"));
    let input = Input {
        background: Some(Data {
            two_theta: vec![20.0, 100.0],
            intensity: vec![5.0, 9.0],
            ..Data::default()
        }),
        ..Input::default()
    };
    let p = supplied(&text, &input, &Options::default()).ok().unwrap();
    let file = p.toml["background"]["file"].as_str().unwrap();
    assert!(p.file(file).starts_with("20.0"));
    near(p.value("pattern/background/file_scale"), 1.2);
    near(p.value("pattern/background/file_offset"), 7.0);
    near(p.value("pattern/background/file_stretch"), 0.01);
    near(p.value("pattern/background/file_shift"), 0.5);
    assert!(p.is_free("pattern/background/file_scale"));
}

#[test]
fn a_resolution_file_goes_along() {
    let text = with(
        SINGLE,
        "   0   7   2   4   1   1   1   0   0   0   0   0",
        "   0   7   2   4   1   1   1   0   0   0   0   1",
    );
    let text = with(&text, "!Ipr", "instrument.irf\n!Ipr");
    assert!(refusal(&text).contains("the resolution file"));
    let input = Input {
        resolution: Some("own\n!\n!\n 0.1 -0.1 0.1 0 0 0\n".into()),
        ..Input::default()
    };
    let p = supplied(&text, &input, &Options::default()).ok().unwrap();
    let resolution = &p.toml["instrument"]["resolution"];
    assert_eq!(resolution["res"].as_integer(), Some(1));
    assert_eq!(resolution["wavelengths"].as_array().unwrap().len(), 2);
    let file = resolution["file"].as_str().unwrap();
    assert_eq!(Some(p.file(file)), input.resolution.as_deref());
}

#[test]
fn widths_of_a_second_wavelength_add_to_those_of_a_resolution_file() {
    let widths = "  0.014 -0.011 0.010\n  0.0 0.0 0.0\n";
    let text = with(SINGLE, "1.544400  0.50000", "1.544400 -0.50000");
    let text = with(&text, "\nHexagonal\n", &format!("\n{widths}Hexagonal\n"));
    let text = with(&text, "! Limits", &format!("{widths}! Limits"));
    let text = with(
        &text,
        "   0   7   2   4   1   1   1   0   0   0   0   0",
        "   0   7   2   4   1   1   1   0   0   0   0   1",
    );
    let text = with(&text, "!Ipr", "instrument.irf\n!Ipr");
    let input = Input {
        resolution: Some("own\n!\n!\n 0.1 -0.1 0.1 0 0 0\n 0.2 -0.1 0.1 0 0 0\n".into()),
        ..Input::default()
    };
    let p = supplied(&text, &input, &Options::default()).ok().unwrap();
    let lines = p.toml["instrument"]["line"].as_array().unwrap();
    assert_eq!(lines[1]["own_widths"].as_bool(), Some(true));
    near(p.value("pattern/U2"), 0.002 * VARIANCE);
}

fn measured() -> Input {
    let two_theta: Vec<f64> = (0..=2800).map(|i| 20.0 + 0.05 * f64::from(i)).collect();
    Input {
        data: Some(Data {
            intensity: two_theta.iter().map(|x| 1000.0 + x).collect(),
            sigma: Some(two_theta.iter().map(|x| 30.0 + 0.1 * x).collect()),
            two_theta,
            ..Data::default()
        }),
        ..Input::default()
    }
}

fn corrected(cor: i32, file: &str) -> Result<Project, String> {
    let old = "   0   7   2   4   1   1   1   0   0   0   0   0   0   1   0   0   0";
    let new = format!("   0   7   2   4   1   1   1   0   0   0   0   0   0   1   0   0   {cor}");
    let input = Input {
        correction: Some(file.into()),
        ..measured()
    };
    supplied(&with(SINGLE, old, &new), &input, &Options::default())
}

#[test]
fn a_file_of_corrections_multiplies_the_integrated_intensities() {
    let curve = |cor, file: &str| {
        let p = corrected(cor, file).ok().unwrap();
        p.toml["instrument"]["intensity_curve"].clone()
    };
    let points = curve(1, "own\n 10 1.5\n 60 1.0\n 170 0.5\n");
    assert_eq!(points["points"].as_array().unwrap().len(), 3);
    let points = curve(1, "own\n 30 1.4\n 60 1.1\n 170 0.5\n");
    let first = &points["points"][0];
    near(number(&first[0]), 20.0);
    near(number(&first[1]), 1.5);
    // One coefficient after the other, on one line or on several.
    for file in [
        "own\n1 1 3\n1.5 -0.01 2e-5\n",
        "own\n1 1 3\n1.5\n-0.01\n2e-5\n",
        "own\n1 2 3\n1.5 -0.01 2e-5\n",
    ] {
        let c = curve(2, file);
        let c = c["polynomial"].as_array().unwrap();
        assert_eq!(c[1].as_float(), Some(-0.01));
    }
    for (cor, file, reason) in [
        (1, "own\n 60 1.5\n 10 1.0\n", "growing places"),
        (2, "own\n1 1 3\n1.5 -0.01\n", "has not 3 coefficients"),
        (2, "own\n1 3 3\n1.5 1 1\n", "function 3"),
        (2, "own\n3 1 1\n1.5\n", "kind 3"),
    ] {
        let refused = corrected(cor, file).err().unwrap();
        assert!(refused.contains(reason), "{refused}");
    }
}

#[test]
fn a_file_of_corrections_divides_the_measured_points() {
    let before = supplied(SINGLE, &measured(), &Options::default())
        .ok()
        .unwrap();
    let after = |file| {
        let after = corrected(2, file).ok().unwrap();
        assert!(after.toml["instrument"].get("intensity_curve").is_none());
        after
    };
    let numbers = |p: &Project| -> Vec<[f64; 3]> {
        let text = p.file(p.toml["data"]["file"].as_str().unwrap());
        let lines = text.lines().map(|line| {
            let words = line.split_whitespace().map_while(|word| word.parse().ok());
            words.collect::<Vec<f64>>()
        });
        lines
            .filter_map(|line| line.first_chunk().copied())
            .collect()
    };
    let before = numbers(&before);
    let spread = |file, factor: &dyn Fn(f64) -> f64, variance: &dyn Fn(f64) -> f64| {
        let after = numbers(&after(file));
        assert!(before.len() > 2 && before.len() == after.len());
        for (one, other) in before.iter().zip(&after) {
            near(other[1], one[1] / factor(one[0]));
            let own = one[2] / factor(one[0]);
            near(other[2], own.hypot((variance(one[0]) / one[1]).sqrt()));
        }
    };
    let divided = |file, factor: &dyn Fn(f64) -> f64| spread(file, factor, &|_| 0.0);
    spread("own\n2 1 2\n1.5 3\n0.01 0.2\n", &|x| 1.5 + 0.01 * x, &|x| {
        9.0 + (0.2 * x).powi(2)
    });
    let maxwellian = |x: f64| 1.5 + 1e7 * (-300.0 / x.powi(2)).exp() / x.powi(5);
    divided("own\n2 2 3\n1.5 0\n1e7 0\n300 0\n", &maxwellian);
    let term = |x: f64| (-300.0 / x.powi(2)).exp() / x.powi(5);
    spread("own\n2 2 3\n1.5 3\n1e7 2e7\n300 900\n", &maxwellian, &|x| {
        9.0 + (2e7 * term(x)).powi(2) + (900.0 * 1e7 * term(x) / x.powi(2)).powi(2)
    });
    let several = "own\n2 2 7\n1.5 0\n1e7 0\n300 0\n2 0\n1e-3 0\n0.5 0\n2e-4 0\n";
    divided(several, &|x| {
        maxwellian(x) + 2.0 * (-1e-3 * x * x).exp() + 0.5 * (-2e-4 * x * x).exp()
    });
    let refused = corrected(2, "own\n2 1 1\n-1 0.1\n").err().unwrap();
    assert!(refused.contains("not above 0"), "{refused}");
}

fn resolved(head: &str, change: impl Fn(&str) -> String) -> Result<Project, String> {
    let old = "   0   7   2   4   1   1   1   0   0   0   0   0";
    let new = "   0   7   2   4   1   1   1   0   0   0   0   1";
    let text = with(&with(SINGLE, old, new), "!Ipr", "instrument.irf\n!Ipr");
    let input = Input {
        resolution: Some(format!("own\n{head}UVWXYZ 0.1 -0.1 0.1 0 0 0\nCTHM 0.1\n")),
        ..Input::default()
    };
    supplied(&change(&text), &input, &Options::default())
}

#[test]
fn a_resolution_file_takes_the_place_of_the_optics() {
    let same = |text: &str| text.to_owned();
    let p = resolved("WAVE 1.6 1.6 0\nCTHM 0.5\n", same).ok().unwrap();
    let instrument = &p.toml["instrument"];
    near(instrument["wavelength"].as_float().unwrap(), 1.6);
    near(instrument["polarization"].as_float().unwrap(), 1.0 / 1.5);
    assert!(p.notes().contains("WAVE, CTHM"));
    let p = resolved("JOBT NEUT\n", same).ok().unwrap();
    assert_eq!(p.toml["instrument"]["radiation"].as_str(), Some("neutron"));
    assert!(resolved("PROF 4\n", same).is_err());
    assert!(resolved("WAVE 1.6 a\n", same).is_err());
}

#[test]
fn the_geometry_of_a_resolution_file_polarizes() {
    let same = |text: &str| text.to_owned();
    let p = resolved("GEOM Debye\nRKK 0.2\n", same).ok().unwrap();
    near(
        p.toml["instrument"]["polarization"].as_float().unwrap(),
        0.8,
    );
    // The program goes on shifting the peaks by the geometry of the control file.
    assert!(p.value("pattern/displacement") > 0.0);
    let inclined = |text: &str| with(text, "0.000   0.000", "8.000   0.000");
    let p = resolved("GEOM PSD\n", inclined).ok().unwrap();
    near(
        number(&p.toml["specimen"]["fixed_incidence"]["incidence"]),
        8.0,
    );
}

#[test]
fn the_axial_divergence_of_a_resolution_file_is_added() {
    let before = resolved("", |text| text.to_owned()).ok().unwrap();
    let after = resolved("ASYM 0.02 0.01\n", |text| text.to_owned())
        .ok()
        .unwrap();
    for (name, more) in [("pattern/S_L", 0.02), ("pattern/H_L", 0.01)] {
        near(after.value(name), before.value(name) + more);
    }
}

/// The program refines the first wavelength alone.
#[test]
fn a_second_wavelength_stays_beside_a_refined_one() {
    let shifts = "0.00000    0.0 0.000000    0.00";
    let text = with(SINGLE, shifts, "0.00000    0.0 1.541000  901.00");
    let p = project(&text);
    assert!(p.is_free("pattern/wavelength") && !p.is_free("pattern/wavelength2"));
    near(p.value("pattern/wavelength"), 1.541);
    near(p.value("pattern/wavelength2"), 1.5444);
    let lines = p.toml["instrument"]["line"].as_array().unwrap();
    assert!(lines[0].get("own_wavelength").is_none());
    assert_eq!(lines[1]["own_wavelength"].as_bool(), Some(true));
}

#[test]
fn a_second_wavelength_with_widths_of_its_own() {
    let widths = "  0.014 -0.011 0.010\n  71.0 0.0 61.0\n";
    let text = with(SINGLE, "1.544400  0.50000", "1.544400 -0.50000");
    let text = with(&text, "\nHexagonal\n", &format!("\n{widths}Hexagonal\n"));
    let text = with(&text, "! Limits", &format!("{widths}! Limits"));
    let p = project(&text);
    let lines = p.toml["instrument"]["line"].as_array().unwrap();
    near(lines[1]["weight"].as_float().unwrap(), 0.5);
    assert_eq!(lines[1]["own_widths"].as_bool(), Some(true));
    assert!(lines[0].get("own_widths").is_none());
    near(p.value("pattern/U"), 0.012 * VARIANCE);
    // U2 to W2 add to U to W; one codeword for both moves the sum alone.
    near(p.value("pattern/U2"), 0.002 * VARIANCE);
    near(p.value("pattern/V2"), -0.001 * VARIANCE);
    near(p.value("pattern/W2"), 0.001 * VARIANCE);
    assert!(p.is_free("pattern/U") && !p.is_free("pattern/U2"));

    let coded = |codes: &str| project(&text.replace("  71.0 0.0 61.0", codes));
    // The width of the second wavelength stays, so what it is wider by falls.
    let fixed = coded("  0.0 0.0 61.0");
    assert_eq!(fixed.tie("pattern/U2").0, "pattern/U");
    near(fixed.tie("pattern/U2").1, -1.0);
    // Twice as fast.
    let faster = coded("  72.0 0.0 61.0");
    near(faster.tie("pattern/U2").1, 1.0);
    let apart = coded("  71.0 0.0 171.0");
    assert!(apart.is_free("pattern/W2") && !apart.is_free("pattern/V2"));

    let place = text.rfind("  0.014 -0.011").unwrap();
    let mut other = text.clone();
    other.replace_range(place..place + 7, "  0.015");
    let own = project(&other);
    let lines = own.toml["instrument"]["line"].as_array().unwrap();
    assert!(lines[1].get("own_widths").is_none() && !own.has("pattern/U2"));
    for phase in own.toml["phase"].as_array().unwrap() {
        assert_eq!(phase["own_line_widths"][0].as_integer(), Some(2));
    }
    near(own.value("Cubic/U2"), 0.002 * VARIANCE);
    near(own.value("Hexagonal/U2"), 0.003 * VARIANCE);
    near(own.value("Hexagonal/V2"), -0.001 * VARIANCE);

    let place = text.rfind("  71.0 0.0 61.0").unwrap();
    let mut apart = text.clone();
    apart.replace_range(place..place + 6, "  0.0 ");
    let apart = project(&apart);
    assert!(!apart.is_free("Cubic/U2"));
    assert_eq!(apart.tie("Hexagonal/U2").0, "pattern/U");
}

#[test]
fn excluded_regions_leave_the_data_whole() {
    let p = project(SINGLE);
    assert_eq!(p.angles().len(), 4001);
    let regions = p.toml["data"]["excluded"].as_array().unwrap();
    assert_eq!(regions.len(), 1);
    assert_eq!(numbers(&regions[0]), [30.0, 31.5]);

    let text = with(SINGLE, "  30.00       31.50", "  31.50       30.00");
    let p = project(&text);
    assert!(p.toml["data"].get("excluded").is_none());
    assert!(p.notes().contains("excluded region: is reversed"));
}

#[test]
fn dispersion_of_the_program_is_told_apart() {
    let notes = project(SINGLE).notes();
    let size = "makes its f′ lower by 0.064 for Zn, the heaviest";
    assert!(notes.contains(size), "{notes}");
    assert!(!notes.contains("Co Kα"));

    let cobalt = with(SINGLE, " 1.540600 1.544400 ", " 1.789000 1.792900 ");
    let notes = project(&cobalt).notes();
    assert!(
        notes.contains("with Co Kα, for which it takes f′ and f″ of Cu Kα"),
        "{notes}"
    );

    let given = "zr     -0.18600    2.24500   2\n";
    let all = "zr -0.18600 2.24500 2\nzn -1.6 0.7 2\no 0.05 0.03 2\ny -0.3 2.0 2\n";
    let cobalt = with(&cobalt, given, all);
    let cobalt = with(
        &cobalt,
        "   0   7   2   4   1   1 ",
        "   0   7   2   4   1   4 ",
    );
    let notes = project(&cobalt).notes();
    assert!(
        !notes.contains("newer table") && !notes.contains("Co Kα"),
        "{notes}"
    );
}

#[test]
fn an_atom_can_have_a_form_factor_of_its_own() {
    let given = "zr     -0.18600    2.24500   2\n";
    let named = with(SINGLE, "Zr      ZR  ", "Zr      ZRX ");
    let own = "zrx    -0.18600    2.24500   0\n 17.0 1.0 10.0 9.0 1.0 0.2 0.5 90.0 11.5\n";
    let p = project(&with(&named, given, own));
    let cubic = &p.toml["phase"][0];
    let terms = &cubic["form_factors"]["Zr"]["gaussians"];
    assert_eq!(terms["constant"].as_float(), Some(11.5));
    assert_eq!(terms["terms"][3][1].as_float(), Some(90.0));
    assert_eq!(cubic["anomalous"]["Zr"][1].as_float(), Some(2.245));
    assert!(p.notes().contains("taken for Zr"));
    assert!(refusal(&named).contains("\"ZRX\" is not a known kind"));

    // A count of tables below 0 asks for pairs of 2000 sinθ/λ and f, up to −100.
    let pairs = "zrx    -0.18600    2.24500   0\n 0.0 40.0\n 2000.0 10.0\n 4000.0 5.0\n -100\n";
    let table = with(&named, given, pairs);
    let control = "   0   7   2   4   1   1   1 ";
    let p = project(&with(&table, control, "   0   7   2   4   1  -1   1 "));
    let own = &p.toml["phase"][0]["form_factors"]["Zr"]["table"];
    assert_eq!(own[1][0].as_float(), Some(1.0));
    assert_eq!(own[2][1].as_float(), Some(5.0));
}

#[test]
fn a_correction_below_a_negative_angle_is_none() {
    let start = "     20.0000   0.020000   100.0000   0.000   0.000";
    let text = with(
        SINGLE,
        start,
        "    -20.0000   0.020000   100.0000   0.000   0.000",
    );
    assert!(!project(&text).notes().contains("Sent0"));
}

#[test]
fn the_choice_of_origin_with_a_centre() {
    let text = with(SINGLE, "F m -3 m    ", "F d -3 m    ");
    let text = with(&text, "0.01500", "0.00000");
    let p = project(&text);
    let cif = p.file("Cubic.cif");
    assert!(cif.contains(":2") || cif.contains("-F 4vw 2vw 3"), "{cif}");
}

#[test]
fn what_cannot_be_held_is_refused_or_left_out() {
    // The first phase has S_L and D_L.
    let both = with(
        SINGLE,
        "  1.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.02000",
        "  1.00000  0.00000  0.10000  0.00000  0.00000  0.00000  0.02000",
    );
    let p = project(&both);
    near(p.value("pattern/asymmetry_1"), -0.1);
    assert_eq!(shape(&p, 1)["axial"].as_bool(), Some(true));
    assert!(!shape(&p, 1).contains_key("asymmetry"));

    // Each phase has one more line with this function.
    let codes = "     0.00     0.00     0.00     0.00     0.00     0.00     0.00     0.00\n";
    let numerical = shaped("8").replace(codes, &format!("{codes} 0.0 0.0 0.0 0.0\n"));
    assert!(refusal(&numerical).contains("Npr: 8: the file of the peak shape is missing"));
    let unknown = with(SINGLE, "Zn      ZN  ", "Zn      QQ  ");
    assert!(refusal(&unknown).contains("line 51: Zn: \"QQ\" is not a known kind"));
}

fn neutrons() -> String {
    let text = with(SINGLE, "   0   7   2   4", "   1   7   2   4");
    let text = with(&text, "-0.18600    2.24500", "-0.18600    0.00000");
    with(&text, "Zn      ZN  ", "Zn      D   ")
}

#[test]
fn shifts_of_a_cylinder_are_offsets_from_the_axis() {
    let p = project(&neutrons());
    // The program turns preferred orientation about the scattering vector in every geometry.
    let march = p.toml["phase"][1]["march"].as_table().unwrap();
    assert_eq!(march["axis"].as_str(), Some("scattering_vector"));
    near(p.value("Hexagonal/march"), 0.9);
    let capillary = p.toml["specimen"]["capillary"].as_table().unwrap();
    assert_eq!(capillary["offset"].as_bool(), Some(true));
    let radius = p.toml["instrument"]["radius_mm"].as_float().unwrap();
    near(
        p.value("pattern/offset_across"),
        -0.03 * radius * std::f64::consts::PI / 180.0,
    );
    near(p.value("pattern/offset_along"), 0.0);
    assert!(p.is_free("pattern/offset_across"));
    assert!(!p.is_free("pattern/offset_along"));
}

#[test]
fn a_plate_in_a_neutron_beam_moves_the_peaks_by_another_rule_and_says_so() {
    let notes = |geometry| held(&neutrons(), geometry).unwrap().notes();
    let rule = "rule for a flat plate off the axis";
    assert!(notes(Geometry::Plate).contains(rule));
    assert!(!notes(Geometry::Capillary).contains("rule for"));
}

#[test]
fn an_occupancy_below_zero_stays_and_has_no_lower_limit_of_the_model() {
    let text = with(SINGLE, "0.40000   0.01500", "0.40000  -0.01500");
    let p = project(&text);
    let of = |text: &str| project(text).value("Cubic/Zr/occ");
    near(p.value("Cubic/Zr/occ"), -of(SINGLE));
    let least = number(&p.toml["parameters"]["Cubic/Zr/occ"]["min"]);
    assert!(least < p.value("Cubic/Zr/occ"));
    assert!(!p.notes().contains("negative"));
}

#[test]
fn the_sign_of_mu_r_does_not_change_the_absorption() {
    let absorbing = |mu_r: &str| {
        let line = "0.8000  0.0000   60.00";
        project(&with(SINGLE, line, &format!("0.8000  {mu_r}   60.00")))
    };
    let (above, below) = (absorbing("0.7"), absorbing("-0.7"));
    assert_eq!(above.toml, below.toml);
    assert_ne!(above.toml, project(SINGLE).toml);
    assert!(below.notes().contains("another formula"));
}

fn seen(sycos: &str, ilo: &str, mu_r: &str, rough: bool) -> String {
    let text = with(
        SINGLE,
        "1   0   0   0   0   0   0   1",
        &format!("1   0   0   {ilo}   0   0   0   1"),
    );
    let text = with(
        &text,
        "0.8000  0.0000   60.00",
        &format!("0.8000  {mu_r}   60.00"),
    );
    let text = with(
        &text,
        " -0.03000   31.0  0.00000",
        &format!(" {sycos}  0.0  0.00000"),
    );
    let text = with(&text, "     16    !", "     15    !");
    let text = text
        .replace(" 171.00\n", " 31.00\n")
        .replace(" 181.00\n", " 0.00\n");
    if !rough {
        return text;
    }
    let more = "0.0 0.000000    0.00   0\n";
    let line = "0.0 0.000000    0.00   1\n 0.0 0.0 0.2 0.0 0.05 0.0\n";
    with(&text, more, line)
}

/// The fixture without shifts, with this geometry, `muR`, `2nd-muR`, `PSD` and `Sent0`.
fn lit(ilo: &str, [mu_r, second]: [&str; 2], [psd, sent0]: [&str; 2]) -> String {
    let text = seen("0.0", ilo, mu_r, false);
    let text = with(&text, "60.00    0.0000", &format!("60.00  0.0  {second}"));
    let text = with(&text, "AsyLim   Rpolarz", "AsyLim   Rpolarz  2nd-muR");
    let old = "100.0000   0.000   0.000";
    with(&text, old, &format!("100.0000   {psd}   {sent0}"))
}

fn scale(p: &Project) -> f64 {
    p.value("Cubic/scale")
}

#[test]
fn the_beam_and_the_plate_are_what_the_geometry_says() {
    let of = |ilo, mu_r, psd| project(&lit(ilo, [mu_r, "0.0"], [psd, "0.0"]));
    let common = of("0", "0.0", "0.0");
    let polarization = |p: &Project| number(&p.toml["instrument"]["polarization"]);

    let fixed = of("1", "0.0", "8.0");
    let table = &fixed.toml["specimen"]["fixed_incidence"];
    near(number(&table["incidence"]), 8.0);
    near(scale(&fixed), 0.5 * scale(&common));
    near(polarization(&fixed), polarization(&common));
    assert!(of("1", "0.0", "0.0").toml.get("specimen").is_none());

    let through = of("2", "0.5", "0.0");
    let table = &through.toml["specimen"]["transmission"];
    near(number(&table["mu_t"]), 0.5);
    assert!(table.get("incidence").is_none());
    near(polarization(&through), 1.0 / (1.0 + 0.8_f64.sqrt()));
    let clear = of("2", "0.0", "0.0");
    assert!(clear.toml.get("specimen").is_none());
    assert!(clear.notes().contains("1 / cos θ"));

    let inclined = of("4", "0.5", "80.0");
    let thick = of("4", "0.8", "80.0");
    near(scale(&thick) / scale(&inclined), 0.8 / 0.5);
    let table = &inclined.toml["specimen"]["transmission"];
    near(number(&table["incidence"]), 80.0);
    near(scale(&inclined), 0.5 * scale(&through));
    assert!(of("4", "0.5", "0.0").notes().contains("calculates nothing"));

    let slit = of("7", "0.5", "0.0");
    let instrument = &slit.toml["instrument"];
    assert_eq!(instrument["variable_slit"].as_bool(), Some(true));
    assert!(slit.toml.get("specimen").is_none());
    assert!(
        slit.notes()
            .contains("has no effect in the program with Ilo = 7")
    );

    let corrected = of("-1", "0.0", "0.0");
    let instrument = &corrected.toml["instrument"];
    assert_eq!(instrument["lorentz"].as_str(), Some("corrected"));
    near(scale(&corrected), scale(&common) / 0.9);
}

#[test]
fn a_beam_longer_than_the_plate_is_taken_over_where_the_program_has_it() {
    let below = |ilo| project(&lit(ilo, ["0.0", "0.0"], ["0.0", "40.0"]));
    let p = below("0");
    near(number(&p.toml["instrument"]["overflow_below"]), 40.0);
    let p = below("3");
    assert!(p.toml["instrument"].get("overflow_below").is_none());
    assert!(p.notes().contains("Ilo = 0 alone"));
}

#[test]
fn the_second_wavelength_has_its_own_absorption_when_it_is_positive() {
    let of = |mu_r, second| project(&lit("0", [mu_r, second], ["0.0", "0.0"]));
    let own = |p: &Project| {
        let lines = p.toml["instrument"]["line"].as_array().unwrap();
        assert!(lines[0].get("mu_r").is_none());
        lines[1].get("mu_r").map(number)
    };
    for mu_r in ["0.5", "0.0"] {
        let p = of(mu_r, "0.8");
        near(own(&p).unwrap(), 0.8);
        let first = number(&p.toml["specimen"]["capillary"]["mu_r"]);
        near(first, mu_r.parse().unwrap());
    }
    for second in ["-0.8", "0.0", "0.5"] {
        assert!(own(&of("0.5", second)).is_none());
    }
}

#[test]
fn a_plate_in_transmission_absorbs_each_wavelength_by_itself() {
    let own = |ilo, mu_r, second| {
        let p = project(&lit(ilo, [mu_r, second], ["80.0", "0.0"]));
        let line = &p.toml["instrument"]["line"].as_array().unwrap()[1];
        assert!(line.get("mu_r").is_none());
        line.get("mu_t")
            .map(|own| (number(own), number(&line["weight"])))
    };
    let (thickness, weight) = own("2", "0.5", "0.8").unwrap();
    near(thickness, 0.8);
    let (thickness, inclined) = own("4", "0.5", "0.8").unwrap();
    near(thickness, 0.8);
    near(inclined / weight, 0.8 / 0.5);
    assert!(own("2", "0.5", "0.5").is_none());
    let alone = lit("2", ["0.0", "0.8"], ["0.0", "0.0"]);
    assert!(refusal(&alone).contains("2nd-muR"));
    for (ilo, psd) in [("-1", "0.0"), ("1", "8.0")] {
        let without = project(&lit(ilo, ["0.0", "0.0"], [psd, "0.0"]));
        let p = project(&lit(ilo, ["0.0", "0.8"], [psd, "0.0"]));
        assert_eq!(p.toml, without.toml);
        assert!(p.notes().contains("2nd-muR"));
    }
}

/// Off the axis a plate that the beam passes moves the lines by the rule of the program.
#[test]
fn a_plate_that_the_beam_passes_stands_off_the_axis() {
    let of = |ilo, mu_r, psd| {
        let text = lit(ilo, [mu_r, "0.0"], [psd, "0.0"]);
        let text = with(&text, "     15    !", "     92    !");
        let shifts = "0.0  0.0  0.00000    0.0 0.000000";
        project(&with(&text, shifts, "-0.03 911.0  0.02  921.0 0.000000"))
    };
    for (table, p) in [
        ("transmission", of("2", "0.5", "0.0")),
        ("fixed_incidence", of("1", "0.0", "8.0")),
        ("capillary", of("2", "0.0", "0.0")),
    ] {
        let own = &p.toml["specimen"][table];
        assert_eq!(own["offset"].as_bool(), Some(true), "{table}");
        let radius = number(&p.toml["instrument"]["radius_mm"]);
        near(p.value("Cubic/shift_cos_theta"), -0.03);
        near(p.value("pattern/offset_across"), 0.0);
        near(p.value("pattern/offset_along"), -0.02 * radius * PI / 180.0);
        assert!(p.is_free("Cubic/shift_cos_theta") && p.is_free("pattern/offset_along"));
        assert!(!p.is_free("pattern/offset_across"));
    }
}

#[test]
fn the_phases_of_a_film_lie_in_the_order_of_the_file() {
    let more = |text: &str, atoms: &str, mu_t: &str| {
        let end = "0        0.000   0   7   ";
        let old = format!("{atoms}   0   0 0.0 0.0 1.0   0   0   0   0   {end}0\n");
        let new = format!(
            "{atoms}   0   0 0.0 0.0 1.0   0   0   0   0   {end}1\n\
             !Jvi Jdi Hel Sol Mom Ter  Brind   RMua    RMub    RMuc   Jtyp  Nsp_Ref Ph_Shift\n \
             0 0 0 0 0 0 1.0 {mu_t} 0.0 0.0 0 0 0\n"
        );
        with(text, &old, &new)
    };
    let film = |upper, lower| {
        let text = lit("5", ["0.0", "0.0"], ["0.0", "0.0"]);
        more(&more(&text, "   3", upper), "   2", lower)
    };
    let p = project(&film("0.3", "0.05"));
    let layers = p.toml["specimen"]["film"]["layers"].as_array().unwrap();
    let of = |layer: &toml::Value| (layer["phase"].clone(), number(&layer["mu_t"]));
    assert_eq!(of(&layers[0]), ("Cubic".into(), 0.3));
    assert_eq!(of(&layers[1]), ("Hexagonal".into(), 0.05));
    assert!(p.notes().contains("leaves the polarization out"));
    assert!(project(&film("0.0", "0.0")).toml.get("specimen").is_none());
    assert!(refusal(&film("-0.1", "0.1")).contains("negative thickness"));
}

#[test]
fn a_phase_has_shifts_of_its_own() {
    let text = |ilo: &str, cosine: &str| {
        let text = lit(ilo, ["0.0", "0.0"], ["0.0", "0.0"]);
        let old = "0        0.000   0   7   0\nP 63 m c";
        let more = "0        0.000   0   7   1\n\
             !Jvi Jdi Hel Sol Mom Ter  Brind   RMua    RMub    RMuc   Jtyp  Nsp_Ref Ph_Shift\n \
             0 0 0 0 0 0 1.0 0.0 0.0 0.0 0 0 1\nP 63 m c";
        let text = with(&text, old, more);
        let codes = "161.00     0.00     0.00     0.00     0.00     0.00     0.00     0.00\n";
        let own = format!("0.03 {cosine} -0.04\n 0.0 0.0 191.0\n");
        with(&text, codes, &format!("{codes}{own}"))
    };
    let p = project(&text("0", "0.05"));
    near(p.value("Hexagonal/zero"), 0.03);
    near(p.value("Hexagonal/shift_cos_theta"), 0.05);
    near(p.value("Hexagonal/shift_sin_2theta"), -0.04);
    assert!(p.is_free("Hexagonal/shift_sin_2theta"));
    assert!(!p.is_free("Hexagonal/zero") && !p.has("Cubic/zero"));
    let read = |text: &str| Pcr::parse(text).unwrap().pcr;
    let pcr = read(&text("0", "0.05"));
    assert_eq!(read(&pcr.to_string()), pcr);

    // `SySin` of the pattern moves the peaks of every phase, whatever its sign, and no more.
    let zero = " 0.0  0.0  0.00000";
    let whole = |sine: &str| with(&text("0", "0.05"), zero, &format!(" 0.0  0.0  {sine}"));
    let p = project(&whole("0.10"));
    near(p.value("Cubic/shift_sin_2theta"), 0.10);
    near(p.value("Cubic/zero"), 0.0);
    near(p.value("Hexagonal/shift_sin_2theta"), 0.06);
    assert!(!p.is_free("Cubic/shift_sin_2theta"));
    assert!(p.is_free("Hexagonal/shift_sin_2theta"));
    assert!(!p.has("pattern/mu"));

    assert!(project(&text("3", "0.0")).is_free("Hexagonal/shift_sin_2theta"));
    let p = project(&text("3", "0.05"));
    near(p.value("Hexagonal/shift_cos_2theta"), 0.05);
    assert!(!p.has("Hexagonal/shift_cos_theta"));
}

fn held(text: &str, geometry: Geometry) -> Result<Project, String> {
    let input = Input {
        geometry: Some(geometry),
        ..Input::default()
    };
    supplied(text, &input, &Options::default())
}

fn is_plate(p: &Project) -> bool {
    p.toml["parameters"].get("pattern/offset_across").is_none()
}

#[test]
fn the_specimen_is_what_the_file_shows_whatever_the_polarization() {
    for ilo in ["0", "3"] {
        let p = project(&seen("-0.03", ilo, "0.0", true));
        assert!(p.toml["specimen"]["plate"].get("roughness").is_some());
        assert!(is_plate(&p));
        assert!(!p.notes().contains("does not say how"), "{}", p.notes());
        assert_eq!(p.notes().contains("refined again"), ilo == "3");

        let p = project(&seen("-0.03", ilo, "0.5", false));
        assert!(p.toml["specimen"]["capillary"].get("mu_r").is_some());
        assert!(!is_plate(&p));
        assert!(!p.notes().contains("does not say how"), "{}", p.notes());
        assert_eq!(p.notes().contains("refined again"), ilo == "0");

        let reason = refusal(&seen("0.0", ilo, "0.5", true));
        assert!(reason.contains("this is the roughness of a flat plate"));
    }
}

#[test]
fn an_x_ray_tube_beside_a_capillary_is_read_as_a_synchrotron() {
    let fraction = "60.00    0.0000";
    for (fraction_given, polarization, noted) in [("0.5", 0.5, false), ("0.0", 1.0, true)] {
        let with_ilo = |ilo| {
            let text = seen("-0.03", ilo, "0.5", false);
            project(&with(&text, fraction, &format!("60.00  {fraction_given}")))
        };
        let (p, other) = (with_ilo("-2"), with_ilo("3"));
        assert_eq!(p.toml, other.toml);
        near(number(&p.toml["instrument"]["polarization"]), polarization);
        assert_eq!(p.notes().contains("an X-ray tube"), noted);
    }
    assert!(refusal(&seen("0.0", "8", "0.0", false)).contains("-2 to 5 and 7"));
}

#[test]
fn a_specimen_that_the_file_leaves_open_is_named_where_it_matters() {
    for (ilo, plate) in [("0", true), ("3", false)] {
        let p = project(&seen("-0.03", ilo, "0.0", false));
        assert_eq!(is_plate(&p), plate);
        assert!(p.notes().contains("does not say how the specimen was held"));
        let p = project(&seen("0.0", ilo, "0.0", false));
        assert!(!p.notes().contains("does not say how"), "{}", p.notes());
        for (geometry, plate) in [(Geometry::Plate, true), (Geometry::Capillary, false)] {
            let p = held(&seen("-0.03", ilo, "0.0", false), geometry)
                .ok()
                .unwrap();
            assert_eq!(is_plate(&p), plate);
            assert!(!p.notes().contains("does not say how"), "{}", p.notes());
        }
    }
    let reason = held(&seen("0.0", "3", "0.5", false), Geometry::Plate)
        .err()
        .unwrap();
    assert!(
        reason.contains("muR: this is the absorption of a capillary"),
        "{reason}"
    );
    let reason = held(&seen("0.0", "3", "0.0", true), Geometry::Capillary)
        .err()
        .unwrap();
    assert!(reason.contains("P0 Cp Tau"), "{reason}");
}

#[test]
fn the_distance_of_the_peaks_under_the_other_rule_is_told() {
    let p = project(&seen("-0.03", "3", "0.0", true));
    // 0.03 (cos 50° - cos 100°).
    assert!(p.notes().contains("up to 0.0245°"), "{}", p.notes());
}

#[test]
fn microabsorption_is_the_roughness_of_a_plate() {
    let more = |line: &str| {
        let text = with(
            SINGLE,
            "0.000000    0.00   0\n",
            &format!("0.000000    0.00   1\n{line}"),
        );
        with(&text, "     16    !", "     18    !")
    };
    let text = more(" 0.2000 0.00 0.8000 171.00 0.0500 181.00\n");
    let p = project(&text);
    let roughness = &p.toml["specimen"]["plate"]["roughness"];
    near(roughness["c"].as_float().unwrap(), 1.0);
    near(p.value("pattern/roughness_c"), 1.0);
    near(p.value("pattern/roughness_tau"), 0.05);
    assert!(p.is_free("pattern/roughness_c") && p.is_free("pattern/roughness_tau"));
    near(
        p.value("Cubic/scale"),
        0.8 * project(SINGLE).value("Cubic/scale"),
    );
    let none = project(&more(" 0.0 0.00 0.0 0.00 0.0500 0.00\n"));
    assert!(none.toml.get("specimen").is_none());
}

#[test]
fn microabsorption_without_effect_in_the_program_is_left_out() {
    for (ilo, table) in [("1", "plate"), ("5", "film"), ("7", "plate")] {
        let p = project(&seen("0.0", ilo, "0.0", true));
        assert!(p.toml.get("specimen").is_none(), "{ilo}");
        let told = format!("no effect in the program with Ilo = {ilo}");
        assert!(p.notes().contains(&told), "{}", p.notes());
        let table = format!("under [specimen.{table}] takes it up");
        assert!(p.notes().contains(&table), "{}", p.notes());
    }
    let p = project(&seen("0.0", "3", "0.0", true));
    assert!(p.toml["specimen"]["plate"].get("roughness").is_some());
}

#[test]
fn a_position_of_the_specimen_without_a_curve_is_refused() {
    assert!(refusal(&seen("0.0", "6", "0.0", false)).contains("no number for any intensity"));
}

#[test]
fn neutrons_have_scattering_lengths_and_no_polarization() {
    let neutrons = with(SINGLE, "   0   7   2   4", "   1   7   2   4");
    let neutrons = with(&neutrons, "-0.03000   31.0", " 0.00000    0.0");
    let absorbing = project(&neutrons);
    let length = &absorbing.toml["phase"][0]["lengths"]["Zr"];
    let [real, imaginary] = numbers(length)[..] else {
        panic!("{length:?}")
    };
    near(real, -1.86);
    near(imaginary, 22.45);
    let neutrons = with(&neutrons, "-0.18600    2.24500", "-0.18600    0.00000");
    let p = project(&with(&neutrons, "Zn      ZN  ", "Zn      D   "));
    let instrument = &p.toml["instrument"];
    assert_eq!(instrument["radiation"].as_str(), Some("neutron"));
    assert!(instrument.get("polarization").is_none());
    let phase = |i: usize| p.toml["phase"].as_array().unwrap()[i].as_table().unwrap();
    near(phase(0)["lengths"]["Zr"].as_float().unwrap(), -1.86);
    assert!(!phase(0).contains_key("anomalous"));
    near(phase(1)["lengths"]["Zn"].as_float().unwrap(), 6.671);
    assert!(p.file("Hexagonal.cif").contains("\nZn H 0.3"));
    let xrays = project(SINGLE);
    let of = |p: &Project| p.value("Cubic/scale");
    near(of(&p), of(&xrays) * 0.005 / polarized());
}

#[test]
fn lengths_of_our_table_are_noted_and_the_disputed_ones_named() {
    let neutrons = with(SINGLE, "   0   7   2   4", "   1   7   2   4");
    let neutrons = with(&neutrons, "-0.03000   31.0", " 0.00000    0.0");
    let notes = project(&neutrons).notes();
    assert!(notes.contains("may differ from those of the program that wrote the control file"));
    assert!(!notes.contains("published values differ"));
    for (kind, own) in [
        ("HO  ", "of Ho is taken as 8.44 ± 0.03 fm"),
        ("AU  ", "of Au is taken as 7.9 ± 0.07 fm"),
    ] {
        let named = project(&with(&neutrons, "Zn      ZN  ", &format!("Zn      {kind}"))).notes();
        assert!(named.contains(own), "{named}");
        assert!(!named.contains("nothing is calculated"));
    }
    let samarium = project(&with(&neutrons, "Zn      ZN  ", "Zn      SM  ")).notes();
    assert!(samarium.contains("of Sm changes with the wavelength"));
    assert!(samarium.contains("nothing is calculated before"));
}

/// Polarization factor at 2θ = 0 with the monochromator of the fixture.
fn polarized() -> f64 {
    0.5 + 0.5 * 0.8
}

#[test]
fn asymmetry_beside_axial_divergence_is_one_shape() {
    let axial = "0.00000  0.00000  0.00000  0.00000  0.00000  0.02000  0.03000";
    assert_eq!(SINGLE.matches(axial).count(), 2);
    let text = SINGLE.replace(axial, &axial.replacen("  0.00000", "  0.10000", 1));
    let p = project(&text);
    let instrument = &p.toml["instrument"];
    assert!(instrument.get("axial").is_some());
    let shape = instrument["shape"].as_table().unwrap();
    assert_eq!(shape["name"].as_str(), Some("thompson_cox_hastings"));
    near(shape["asymmetry_below"].as_float().unwrap(), 60.0);
    near(p.value("pattern/asymmetry_1"), -0.1);
    near(p.value("pattern/asymmetry_3"), 0.0);
    assert!(
        p.toml["phase"]
            .as_array()
            .unwrap()
            .iter()
            .all(|phase| phase.get("shape").is_none())
    );
}

#[test]
fn axial_divergence_of_the_source_alone() {
    let text = SINGLE.replace("0.02000  0.03000", "0.03000  0.00000");
    let free =
        |row: &str| format!("0.00000\n{row}     0.00     0.00     0.00     0.00   171.00     0.00");
    let text = ["     0.00     0.00", "   161.00     0.00"]
        .iter()
        .fold(text, |text, first| {
            let row = free(first);
            with(&text, &row.replace("171.00", "  0.00"), &row)
        });
    let p = project(&text);
    near(p.value("pattern/S_L"), 0.015);
    near(p.value("pattern/H_L"), 0.015);
    assert!(p.is_free("pattern/S_L"));
    assert_eq!(p.tie("pattern/H_L"), ("pattern/S_L", 1.0));
}

#[test]
fn a_pseudo_voigt_function_takes_the_divergence_of_the_source() {
    let own = |sources: [&str; 2]| {
        let mut sources = sources.into_iter();
        let text = shaped("12");
        let lines: Vec<&str> = text.lines().collect();
        let mut made = String::new();
        for (i, line) in lines.iter().enumerate() {
            made += &format!("{line}\n");
            if i > 0 && lines[i - 1].ends_with("0.02000  0.03000") {
                made += &format!("  {}  0.02 0.0\n", sources.next().unwrap());
            }
        }
        made
    };
    let p = project(&own(["0.03 911.0"; 2]));
    assert_eq!(
        p.toml["instrument"]["shape"]["name"].as_str(),
        Some("pseudo_voigt")
    );
    near(p.value("pattern/S_L"), 0.015);
    near(p.value("pattern/H_L"), 0.015);
    assert!(p.is_free("pattern/S_L"));
    near(p.value("pattern/eta_slope"), 0.05);
    assert!(p.notes().contains("SHP2: not used"));
    // The second phase has its own share, which the shape of the pattern has not.
    assert_eq!(shape(&p, 1)["name"].as_str(), Some("pseudo_voigt"));
    assert_eq!(shape(&p, 1)["axial"].as_bool(), Some(true));
    assert!(p.has("Hexagonal/eta"));

    let p = project(&own(["0.03 0.0", "0.0 0.0"]));
    assert_eq!(shape(&p, 1)["name"].as_str(), Some("pseudo_voigt"));
    assert!(p.has("Hexagonal/eta"));

    let text = with(
        &own(["0.03 911.0"; 2]),
        "   0   12   2   4   1   1   1   0   0   0   0   0",
        "   0   12   2   4   1   1   1   0   0   0   0   1",
    );
    let text = with(&text, "!Ipr", "instrument.irf\n!Ipr");
    let input = Input {
        resolution: Some("own\n!\n!\n 0.1 -0.1 0.1 0 0 0\n".into()),
        ..Input::default()
    };
    let p = supplied(&text, &input, &Options::default()).unwrap_or_else(|e| panic!("{e}"));
    near(p.value("pattern/S_L"), 0.015);
    assert!(p.is_free("pattern/S_L"));
}

/// The fixture with another function for both phases.
fn shaped(function: &str) -> String {
    let text = with(
        SINGLE,
        "   0   7   2   4",
        &format!("   0   {function}   2   4"),
    );
    let ours = format!("0.000   0   {function}   0\n");
    assert_eq!(text.matches("0.000   0   7   0\n").count(), 2);
    let text = text.replace("0.000   0   7   0\n", &ours);
    with(&text, "0.1200000E-02   0.00000", "0.1200000E-02   0.30000")
}

fn shape(p: &Project, phase: usize) -> &toml::Table {
    let phase = &p.toml["phase"].as_array().unwrap()[phase];
    phase["shape"].as_table().unwrap()
}

#[test]
fn x_and_y_belong_to_the_function() {
    let p = project(&shaped("5"));
    assert_eq!(shape(&p, 0)["name"].as_str(), Some("pseudo_voigt"));
    near(p.value("Cubic/eta"), 0.3);
    near(p.value("Cubic/eta_slope"), 0.05);
    assert!(p.is_free("Cubic/eta_slope"));
    assert_eq!(p.tie("Hexagonal/eta_slope"), ("Cubic/eta_slope", 1.0));
    near(p.value("pattern/X"), 0.0);
    near(p.value("pattern/Y"), 0.0);

    let p = project(&shaped("6"));
    assert_eq!(shape(&p, 1)["name"].as_str(), Some("pearson_vii"));
    near(p.value("Cubic/m"), 0.3);
    near(p.value("Cubic/m_1"), 5.0);
    near(p.value("Cubic/m_2"), 400.0);
}

#[test]
fn asymmetry_is_combined() {
    let row = "  1.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.02000  0.03000\n     \
               0.00     0.00     0.00     0.00     0.00";
    let asymmetric = |codes: &str| {
        let new = format!(
            "  1.00000  0.00000  0.10  0.02  0.03  0.004  0.0  0.0\n  0.00  0.00 {codes}  0.00"
        );
        project(&with(SINGLE, row, &new))
    };
    let p = asymmetric("261.00  271.00");
    near(p.value("Cubic/asymmetry_1"), -0.16);
    near(p.value("Cubic/asymmetry_2"), -0.02);
    near(p.value("Cubic/asymmetry_3"), -0.042);
    near(p.value("Cubic/asymmetry_4"), -0.004);
    assert!(p.is_free("Cubic/asymmetry_1") && p.is_free("Cubic/asymmetry_2"));
    assert_eq!(shape(&p, 0)["asymmetry_below"].as_float(), Some(60.0));
    // The axial divergence of the other phase stays with that phase.
    assert!(p.toml["instrument"].get("axial").is_some());

    let p = asymmetric(" 0.00  271.00");
    let (master, factor) = p.tie("Cubic/asymmetry_1");
    assert_eq!(master, "Cubic/asymmetry_2");
    near(factor, 3.0);
}

#[test]
fn an_angle_may_be_off_what_the_symmetry_asks() {
    let row = "90.000000  90.000000  90.000000";
    let codes = "   91.00000   91.00000   91.00000    0.00000";
    let cell = |gamma: &str| {
        let text = with(SINGLE, row, &format!("90.000000  90.000000  {gamma}"));
        with(&text, codes, "   91.00000   91.00000   91.00000   41.00000")
    };
    let p = project(&cell("89.200000"));
    let taken = "5.14 5.14 5.14 90 90 90, which the program takes for 5.14 5.14 5.14 90 90 89.2";
    assert!(p.notes().contains(taken), "{}", p.notes());
    assert!(p.notes().contains("the symmetry fixes this angle"));
}

#[test]
fn a_phase_without_axial_divergence_beside_one_with() {
    let row = "  0.90000  0.00000  0.00000  0.00000  0.00000  0.00000  0.02000  0.03000";
    let p = project(&with(
        SINGLE,
        row,
        &row.replace("0.02000  0.03000", "0.0  0.0"),
    ));
    assert!(p.toml["instrument"].get("axial").is_some());
    let name = shape(&p, 1)["name"].as_str();
    assert_eq!(name, Some("thompson_cox_hastings"));
}

#[test]
fn a_phase_has_an_axial_divergence_of_its_own() {
    let row = "0.90000  0.00000  0.00000  0.00000  0.00000  0.00000  ";
    let given = format!("{row}0.02000  0.03000");
    let p = project(&with(SINGLE, &given, &format!("{row}0.01000  0.05000")));
    let numbers = |table: &toml::Table| -> Vec<f64> {
        let axial = table["axial"].as_array().unwrap();
        axial.iter().map(|v| v.as_float().unwrap()).collect()
    };
    assert_eq!(
        numbers(p.toml["instrument"].as_table().unwrap()),
        [0.02, 0.03]
    );
    assert_eq!(numbers(shape(&p, 1)), [0.01, 0.05]);
    near(p.value("Hexagonal/S_L"), 0.01);
    near(p.value("Hexagonal/H_L"), 0.05);

    let p = project(&with(SINGLE, &given, &format!("{row}0.00000  0.05000")));
    assert_eq!(numbers(shape(&p, 1)), [0.025, 0.025]);
}

#[test]
fn parameters_of_the_users_own_are_for_rigid_bodies() {
    let row = "2   0   0 0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63 m c";
    let own = row.replace("0   0        0.000", "0   2        0.000");
    assert_eq!(project(&with(SINGLE, row, &own)).toml, project(SINGLE).toml);
}

#[test]
fn equal_axes_take_the_length_of_the_first() {
    let cell = |b: &str| {
        with(
            SINGLE,
            "5.140000   5.140000   5.140000",
            &format!("5.140000   {b}   5.140000"),
        )
    };
    for b in ["5.139999", "5.100000"] {
        let p = project(&cell(b));
        assert!(
            p.notes()
                .contains("the symmetry asks for 5.14 5.14 5.14 90")
        );
        assert!(p.file("Cubic.cif").contains("_cell_length_b 5.14\n"));
        assert!(p.is_free("Cubic/a"));
    }
}

#[test]
fn one_pattern_of_several() {
    let choose = |pattern| {
        let options = Options {
            pattern: Some(pattern),
            ..Options::default()
        };
        attempt(MULTI, &options)
    };
    let first = choose(1).ok().unwrap();
    near(
        first.toml["instrument"]["wavelength"].as_float().unwrap(),
        0.8,
    );
    near(first.value("Cubic_in_both/scale"), 0.01 * 0.5 * 2.0);
    assert!(!first.has("Cubic_in_the_second/scale"));
    let second = choose(2).ok().unwrap();
    let phases = second.toml["phase"].as_array().unwrap();
    assert!(phases[0].get("lebail").is_none());
    assert_eq!(phases[1]["lebail"].as_bool(), Some(true));
    assert!(choose(3).err().unwrap().contains("no pattern 3"));
    assert!(choose(0).is_err());
}

#[test]
fn profile_matching_of_several_patterns() {
    let p = project(MULTI);
    let phases = p.toml["phase"].as_array().unwrap();
    assert!(phases[0].get("patterns").is_none());
    assert_eq!(phases[1]["lebail"].as_bool(), Some(true));
    assert_eq!(phases[1]["patterns"].to_string(), r#"["p2"]"#);
    assert!(!p.has("p1/Cubic_in_the_second/scale"));
    // The second phase with its control lines and values once more, for the first pattern.
    let (before, second) = MULTI.split_once("\n 0 1\n").unwrap();
    let (control, values) = second.split_once("P m -3 m\n").unwrap();
    let (values, limits) = values.split_once("       5.000      60.000").unwrap();
    let p = project(&format!(
        "{before}\n 1 1\n{control}{control}P m -3 m\n{values}{values}       5.000      60.000{limits}"
    ));
    let phases = p.toml["phase"].as_array().unwrap();
    assert!(phases[0].get("lebail").is_none());
    assert_eq!(phases[1]["lebail"].as_bool(), Some(true));
    assert!(phases[1].get("patterns").is_none());
}

/// The made-up patterns with a structure in place of the profile matching.
fn joint(from: &str, to: &str) -> String {
    let text = with(
        MULTI,
        "   0   0   0   2   0   0",
        "   1   0   0   0   0   0",
    );
    let atom = "Ni      NI      0.00000  0.00000  0.00000  0.30000   0.02083   0   0   0    0\n\
                \x20                 0.00     0.00     0.00    31.00     0.00\n";
    let text = with(&text, "P m -3 m\n", &format!("P m -3 m\n{atom}"));
    with(&text, from, to)
}

#[test]
fn several_patterns_share_the_structure() {
    let p = project(&joint("P m -3 m", "P m -3 m"));
    let patterns = p.toml["pattern"].as_array().unwrap();
    assert_eq!(patterns.len(), 2);
    near(patterns[1]["weight"].as_float().unwrap(), 0.4);
    let wavelength = &patterns[1]["instrument"]["wavelength"];
    near(wavelength.as_float().unwrap(), 1.2);
    assert_eq!(patterns[0]["data"]["file"].as_str(), Some("p1.data.xye"));
    assert!(patterns[1]["background"].get("points").is_some());
    assert_eq!(p.toml["phase"].as_array().unwrap().len(), 2);

    near(p.value("p2/Cubic_in_both/scale"), 0.02 * 0.5 * 2.0);
    assert!(!p.has("p1/Cubic_in_the_second/scale"));
    assert!(p.is_free("p1/Cubic_in_both/scale") && p.is_free("p2/Cubic_in_both/scale"));
    near(p.value("p2/zero"), 0.001);
    // One codeword for the cell of both.
    assert!(p.is_free("Cubic_in_both/a") && !p.has("p2/Cubic_in_both/a"));
    let shared = p.toml["parameters"].as_table().unwrap().keys();
    let shared = shared.filter(|name| name.ends_with("/uiso"));
    assert_eq!(shared.count(), 2);
}

#[test]
fn a_refined_wavelength_keeps_its_codeword() {
    let still = "0.00000    0.0 0.000000    0.00   0\nCubic";
    let text = joint("P m -3 m", "P m -3 m");
    let text = with(&text, still, "0.00000    0.0 1.210000   51.00   0\nCubic");
    let p = project(&text);
    let patterns = p.toml["pattern"].as_array().unwrap();
    near(
        patterns[1]["instrument"]["wavelength"].as_float().unwrap(),
        1.21,
    );
    let refines = |i: usize| patterns[i]["instrument"].get("refine_wavelength").is_some();
    assert!(!refines(0) && refines(1));
    near(p.value("p2/wavelength"), 1.21);
    assert!(p.is_free("p2/wavelength") && !p.has("p1/wavelength"));
}

#[test]
fn an_atom_scatters_differently_in_each_pattern() {
    let text = joint("P m -3 m", "P m -3 m");
    let text = with(
        &text,
        "   0   7   2   1   0   0",
        "   0   7   2   1   1   0",
    );
    let excluded = "        0.00       12.00\n";
    let own = format!("{excluded}ni -3.0 0.5 0\n 12.8 3.9 7.3 0.3 4.4 10.3 2.3 38.5 1.0\n");
    let p = project(&with(&text, excluded, &own));
    let patterns = p.toml["pattern"].as_array().unwrap();
    assert!(patterns[0].get("form_factors").is_none());
    assert!(
        patterns[1]["form_factors"]["Cubic_in_both"]
            .get("Ni")
            .is_some()
    );
    assert!(
        p.toml["phase"].as_array().unwrap()[0]
            .get("form_factors")
            .is_none()
    );

    let neutrons = with(
        &text,
        "   0   7   0   0   0   0   0",
        "   1   7   0   0   0   0   0",
    );
    let neutrons = with(
        &neutrons,
        "   0   7   2   1   1   0",
        "   1   7   2   1   1   0",
    );
    let own = format!("{excluded}NI -0.72 0.05 0\n");
    let p = project(&with(&neutrons, excluded, &own));
    let patterns = p.toml["pattern"].as_array().unwrap();
    assert!(patterns[0].get("lengths").is_none());
    let length = patterns[1]["lengths"]["Cubic_in_both"]["Ni"]
        .as_array()
        .unwrap();
    near(length[0].as_float().unwrap(), -7.2);
    near(length[1].as_float().unwrap(), 0.5);
}

#[test]
fn an_overall_displacement_is_of_one_pattern() {
    let text = joint("P m -3 m", "P m -3 m");
    let own = |second: &str, code: &str| {
        let text = with(
            &text,
            " 0.2000000E-01   0.00000   0.00000 ",
            &format!(" 0.2000000E-01   0.00000   {second} "),
        );
        with(
            &text,
            "      51.00000     0.000     0.000 ",
            &format!("      51.00000     0.000   {code} "),
        )
    };
    for (second, code) in [("0.40000", " 0.000"), ("0.00000", "901.00")] {
        let p = project(&own(second, code));
        let names = ["p1", "p2"].map(|p| format!("{p}/Cubic_in_both/b_overall"));
        let values = names.each_ref().map(|name| p.value(name));
        near(values[0] + values[1], second.parse().unwrap());
        assert!(values.contains(&0.0));
        let free = names.iter().filter(|name| p.is_free(name)).count();
        assert_eq!(free, usize::from(code == "901.00"));
    }
}

#[test]
fn a_pattern_keeps_a_cell_of_its_own() {
    let given = "   3.524000   3.524000   3.524000  90.000000  90.000000  90.000000\n";
    let text = joint("P m -3 m", "P m -3 m");
    let (first, second) = text.split_at(text.rfind(given).unwrap());
    let text = format!("{first}{}", second.replace("3.524000", "3.525000"));
    let p = project(&text);
    near(p.value("Cubic_in_both/a"), 3.524);
    near(p.value("p2/Cubic_in_both/a"), 3.525);
    assert_eq!(p.tie("p2/Cubic_in_both/a"), ("Cubic_in_both/a", 1.0));
}

#[test]
fn a_term_of_one_pattern_has_no_effect_in_the_other() {
    let text = joint("P m -3 m", "P m -3 m");
    let nor = "   0   7   0   0   0   0   0   0   0   0   0   0   0   0\n";
    let text = with(
        &text,
        nor,
        &nor.replacen("   0   0   0   0", "   0   0   0   1", 1),
    );
    let place = text
        .find("  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.00100  0.00100")
        .unwrap();
    let mut text = text;
    text.replace_range(place..place + 9, "  0.80000");
    let p = project(&text);
    near(p.value("p1/Cubic_in_both/march"), 0.8);
    near(p.value("p2/Cubic_in_both/march"), 1.0);
    for pattern in p.toml["pattern"].as_array().unwrap() {
        assert!(pattern.get("specimen").is_none());
    }
}

#[test]
fn satellites_of_a_phase_without_moments_are_named() {
    let end = "   161.00     0.00     0.00     0.00     0.00     0.00     0.00     0.00\n";
    let text = with(SINGLE, HEXAGONAL, "0.000   1   7   0\nP 63 m c");
    let text = with(
        &text,
        end,
        &format!("{end} 0.0 0.0 0.25\n 0.00 0.00 0.00\n"),
    );
    let refused = refusal(&text);
    assert!(refused.contains("Nvk: the satellites"), "{refused}");
}

#[test]
fn profile_matching_needs_no_atoms_and_has_no_scale() {
    let atoms = SINGLE.find("Zn      ZN").unwrap();
    let after = SINGLE.find(" 0.3000000E-03").unwrap();
    let text = [&SINGLE[..atoms], &SINGLE[after..]].concat();
    let text = with(
        &text,
        "   2   0   0 0.0 0.0 1.0   0",
        "   0   0   0 0.0 0.0 1.0   2",
    );
    let text = with(
        &text,
        "   3   0   0 0.0 0.0 1.0   0",
        "   3   0   0 0.0 0.0 1.0   2",
    );
    let p = project(&text);
    assert!(!p.has("Cubic/scale") && !p.has("Hexagonal/scale"));
    assert!(!p.has("Cubic/Zr/uiso") && !p.has("Hexagonal/march"));
    assert!(p.is_free("Cubic/a"));
    assert!(p.notes().contains("run this project as braggfit lebail"));
    assert!(p.notes().contains("atoms: are not used"));

    let held = project(&with_sums(&text, "Long 1 5.200 0.001\n 1.0 15\n"));
    near(off_target(&held, 0), 5.207 - 5.2);
    let by_chi2 = &held.toml["model"]["restraints_by_chi2"];
    assert_eq!(by_chi2.as_bool(), Some(true));
    let note = "the program pulls a length of the cell away from it";
    assert!(held.notes().contains(note), "{}", held.notes());
}

#[test]
fn codeword_below_ten_names_no_parameter_without_aut() {
    let scale = "      11.00000     0.000     0.000";
    let shifts = "0.00000    0.0 0.000000    0.00";
    let given = with(&counted("16"), scale, "      11.00000     0.000     1.000");
    let given = with(&given, shifts, "0.00000    0.0 1.600000    1.00");
    let p = project(&given);
    assert!(!p.notes().contains("refined together"), "{}", p.notes());
    assert_eq!(p.toml, project(&counted("16")).toml);
}

#[test]
fn march_coefficient_of_zero_is_no_texture() {
    let own = "  0.90000  0.00000  0.00000  0.00000  0.00000  0.00000  0.02000  0.03000\n   161.00";
    let of = |new: &str| project(&with(SINGLE, own, &own.replace("  0.90000", new)));
    near(of("  0.00000").value("Hexagonal/march"), 1.0);
    assert!(of("  0.00000").is_free("Hexagonal/march"));
    let fixed = own.replace("  0.90000", "  0.00000").replace("161", "  0");
    let p = project(&with(SINGLE, own, &fixed));
    assert!(p.toml["phase"][1].get("march").is_none());
}

#[test]
fn profile_matching_beside_a_structure() {
    let from = SINGLE.find("Zn      ZN").unwrap();
    let to = SINGLE.find(" 0.3000000E-03").unwrap();
    let text = [&SINGLE[..from], &SINGLE[to..]].concat();
    let text = with(
        &text,
        "   2   0   0 0.0 0.0 1.0   0",
        "   0   0   0 0.0 0.0 1.0   2",
    );
    let p = project(&text);
    let phases = p.toml["phase"].as_array().unwrap();
    assert!(phases[0].get("lebail").is_none());
    assert_eq!(phases[1]["lebail"].as_bool(), Some(true));
    assert!(p.is_free("Cubic/scale") && p.has("Cubic/Zr/uiso"));
    assert!(!p.has("Hexagonal/scale") && p.is_free("Hexagonal/a"));
    assert!(!p.notes().contains("braggfit lebail"));
}

#[test]
fn data_formats() {
    let scan = "title\n10.0 0.5 12.0\n 1 2 3\n 4 5\n";
    let data = Data::parse(scan, 0).unwrap();
    assert_eq!(data.two_theta, [10.0, 10.5, 11.0, 11.5, 12.0]);
    assert_eq!(data.intensity, [1.0, 2.0, 3.0, 4.0, 5.0]);
    let error = Data::parse(&scan.replace(" 4 5\n", " 4\n"), 0).unwrap_err();
    assert!(
        error.to_string().contains("4 values follow where"),
        "{error}"
    );

    let xy = "XYDATA\nINTER 1.0 10.0 0\n\n\n\n\n1.0 5.0 0.5\n1.1 6.0 0.6\n";
    let data = Data::parse(xy, 10).unwrap();
    assert_eq!(data.intensity, [50.0, 60.0]);
    assert_eq!(data.sigma, Some(vec![5.0, 6.0]));
    assert!(data.remarks.is_empty());
    assert_eq!(data.temperature, None);
    let cold = xy.replace(" 0\n\n", " 0\nTEMP 4.9 5.1 5.0\n");
    assert_eq!(Data::parse(&cold, 10).unwrap().temperature, Some(4.9));
    let stepped = Data::parse(&xy.replace("10.0 0", "10.0 1 0.05"), 10).unwrap();
    assert_eq!(stepped.intensity, data.intensity);
    assert!(stepped.remarks[0].contains("as measured"));
    let same = Data::parse(&xy.replace("10.0 0", "10.0 2 0.1"), 10).unwrap();
    assert!(same.remarks.is_empty());
    assert!(Data::parse(&xy.replace("1.1 6.0 0.6", "0.9 6.0 0.6"), 10).is_err());
    assert!(Data::parse(&xy.replace("1.1 6.0 0.6", "1.1 6.0"), 10).is_err());
    assert!(Data::parse(xy, 15).unwrap_err().to_string().contains("Ins"));
}

/// Angles, intensities and variances.
fn scan(text: &str, ins: i32) -> [Vec<f64>; 3] {
    let data = Data::parse(text, ins).unwrap_or_else(|e| panic!("{ins}: {e}"));
    let round = |v: f64| (v * 1.0e6).round() / 1.0e6;
    let sigma = data.sigma.unwrap_or_default();
    [
        data.two_theta.into_iter().map(round).collect(),
        data.intensity,
        sigma.into_iter().map(|s| round(s * s)).collect(),
    ]
}

#[test]
fn scans_with_a_number_of_detectors() {
    let points = " 2   100 4   200 0     0 1    50\n 1  1000\n";
    let expected = [
        vec![5.0, 5.1, 5.2, 5.3, 5.4],
        vec![100.0, 200.0, 1.0, 50.0, 1000.0],
        vec![50.0, 50.0, 1.0, 50.0, 1000.0],
    ];
    assert_eq!(scan(&format!("5.0 0.1 5.4\n{points}"), 1), expected);
    let header = format!(
        "  1\ndate\n  1\n{:13}{:9} {:8.3} {:8.3} {:8.3} {:8.3} {:8.3} {:8.3} {:8.3}\n   5\n",
        1000, 300, 5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.1
    );
    let wide = " 2     100 4     200 0       0 1      50\n 1    1000\n";
    assert_eq!(scan(&format!("{header}{wide}"), 3), expected);
    let line = header.lines().nth(3).unwrap();
    let warm = format!("{line} {:8.3} {:8.3} {:8.3}", 15.0, 16.0, 17.25);
    let warm = format!("{}{wide}", header.replace(line, &warm));
    assert_eq!(scan(&warm, 3), expected);
    let temperature = |text: &str| Data::parse(text, 3).unwrap().temperature;
    assert_eq!(temperature(&warm), Some(17.25));
    assert_eq!(temperature(&format!("{header}{wide}")), None);
    let end = " 0 -1000\n";
    let header = "title\n       1       0   0.100       1\n   5.000\n   2000.   1000.\n";
    for unused in [" 1     7\n".to_owned(), " 1     7".repeat(10) + "\n"] {
        let [x, y, variance] = scan(&format!("{header}{points}{unused}{end}"), 6);
        assert_eq!([x, y], expected[..2]);
        assert_eq!(variance, [100.0, 100.0, 2.0, 100.0, 2000.0]);
    }
}

#[test]
fn forty_lines_of_ten_points() {
    let mut text = String::from("a\nb\n1 1234\nc\nd\n");
    for i in 0..40 {
        text += &format!("{:7.3}", 5.25 + f64::from(i));
        for j in 0..10 {
            text += &format!("{:6}", 100 + 10 * i + j);
        }
        text.push('\n');
    }
    let [x, y, variance] = scan(&text, 2);
    assert_eq!((x.len(), y.len(), variance.len()), (400, 400, 0));
    assert_eq!([x[0], x[1], x[399]], [10.5, 10.7, 90.3]);
    assert_eq!([y[0], y[1], y[2], y[10]], [101.0, 101.0, 102.0, 110.0]);
    assert_eq!([y[398], y[399]], [498.0, 498.0]);
    let short = text.rsplit_once("\n ").unwrap().0;
    assert!(Data::parse(short, 2).is_err());
    let error = Data::parse(&text.replace("  6.250", "  7.250"), 2).unwrap_err();
    assert_eq!(error.line, 7);
}

#[test]
fn scans_with_their_uncertainties_apart() {
    let x = vec![5.0, 5.1, 5.2, 5.3];
    let y = vec![10.0, 20.0, 30.0, 40.0];
    let grid = "5.0 0.1 5.3 1000.0, \"sample\"\n";
    let values = "   10.0    20.0    30.0\n   40.0\n";
    let sigma = "    3.0     4.0     0.0     6.0\n";
    let variance = vec![9.0, 16.0, 1.0, 36.0];
    let expected = [x.clone(), y.clone(), variance];
    assert_eq!(scan(&format!("a\nb\n{grid}{values}{sigma}"), 8), expected);
    let axis = |kind: &str| format!("a\nb\nc\n4 300.0 0.0 {kind}\n{grid}{values}{sigma}");
    assert_eq!(scan(&axis("1 0.0 0.0"), 5), expected);
    let scaled = vec![20.0, 40.0, 60.0, 80.0];
    assert_eq!(scan(&axis("0 200.0 100.0"), 5), [x, y, scaled]);
    let short = format!("a\nb\n{grid}{values}");
    assert!(Data::parse(&short, 8).is_err());
}

#[test]
fn scans_in_triples_and_with_times() {
    let text = "    4  300. text\n   5.00     10.0   2.0   5.10     20.0   4.0   5.25     30.0   6.0\n   5.30     40.0   8.0\n";
    let expected = [
        vec![5.0, 5.1, 5.25, 5.3],
        vec![10.0, 20.0, 30.0, 40.0],
        vec![2.0, 8.0, 18.0, 32.0],
    ];
    assert_eq!(scan(text, 7), expected);
    let text = "a\nb\nc\nd\n5.0 0.1 5.3\n     1       100     3       600\n     2       200     2       100\n";
    let [_, y, variance] = scan(text, 11);
    assert_eq!(y, [200.0, 400.0, 200.0, 100.0]);
    assert!(variance.is_empty());
}

const DISTANCES: &str = "   2   0   0 0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0";

fn restrained(counts: &str, rows: &str) -> String {
    let text = with(SINGLE, DISTANCES, &DISTANCES.replacen("0   0", counts, 1));
    let limits = "! Limits for selected parameters";
    with(&text, limits, &format!("{rows}{limits}"))
}

#[test]
fn restraints_name_the_image_of_each_atom() {
    let rows = "Zn O 25 0.0 0.0 0.0 1.989 0.002\nZn O 28 1.0 1.0-0.5 1.97 0.01\n\
                O Zn O 25 27 0.0 0.0 0.0 1.0 1.0 0.0 109.5 0.3\n";
    let p = project(&restrained("2   1", rows));
    let all = p.toml["restraint"].as_array().unwrap();
    let atoms = |i: usize, what: &str| -> Vec<&str> {
        let list = all[i][what].as_array().unwrap();
        list.iter().map(|atom| atom.as_str().unwrap()).collect()
    };
    assert_eq!(atoms(0, "distance"), ["Zn x,y,z", "O x,y,z"]);
    assert_eq!(atoms(1, "distance"), ["Zn x,y,z", "O -x+1,-y+1,z-1/2"]);
    assert_eq!(
        atoms(2, "angle"),
        ["O x,y,z", "Zn x,y,z", "O -x+y+1,-x+1,z"]
    );
    assert_eq!(all[1]["target"].as_float(), Some(1.97));
    assert_eq!(all[2]["sigma"].as_float(), Some(0.3));
    assert_eq!(all[2]["phase"].as_str(), Some("Hexagonal"));
}

#[test]
fn restraints_that_a_project_cannot_hold() {
    let reasons = |row: &str| refusal(&restrained("1   0", row));
    let wrong = reasons("Zn O 25 0.3 0.0 0.0 1.989 0.002\n");
    assert!(
        wrong.contains("not an operation of the space group"),
        "{wrong}"
    );
    let nameless = reasons("Zn S 25 0.0 0.0 0.0 1.989 0.002\n");
    assert!(nameless.contains("no atom is called S"), "{nameless}");
    let far = reasons("Zn O 25 1e18 0.0 0.0 1.989 0.002\n");
    assert!(far.contains("1000 cells"), "{far}");
    let short = reasons("Zn O 25 0.0 0.0 0.0 1.989\n");
    assert!(short.contains("numbers are missing"), "{short}");
}

const PLOT_RANGE: &str = "!  2Th1/TOF1    2Th2/TOF2  Pattern to plot";

fn with_sums(text: &str, rows: &str) -> String {
    let count = rows.lines().count() / 2;
    let flags = "   0   0   0   1   0   0   0   0   0   1";
    let counted = format!("   0   0   0   1   0   0   0   0   {count}   1");
    let text = with(text, flags, &counted);
    with(&text, PLOT_RANGE, &format!("{rows}{PLOT_RANGE}"))
}

fn restraint(p: &Project, i: usize) -> &toml::Value {
    &p.toml["restraint"][i]
}

/// How far the values of the project are from the target.
fn off_target(p: &Project, i: usize) -> f64 {
    let terms = restraint(p, i)["sum"].as_array().unwrap();
    let sum: f64 = (terms.iter())
        .map(|term| term[0].as_float().unwrap() * p.value(term[1].as_str().unwrap()))
        .sum();
    sum - restraint(p, i)["target"].as_float().unwrap()
}

#[test]
fn linear_restraints_in_the_units_of_a_project() {
    let rows = "Shift 1 0.390 0.004\n 1.0 13\n\
                Both  2 2.0 0.1  -> Current Obs/Calc values: 2.0 / 1.1\n 2.0 12 0.5 13\n\
                Zero  2 0.0 0.02\n 1.0 2 -1.0 13\n";
    let text = with_sums(SINGLE, rows);
    let pcr = Pcr::parse(&text).unwrap().pcr;
    assert_eq!(pcr.sums.len(), 3);
    assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);
    let p = project(&text);
    near(off_target(&p, 0), 0.382 - 0.390);
    near(off_target(&p, 1), 2.0 * 0.5 + 0.5 * 0.382 - 2.0);
    near(off_target(&p, 2), 0.012 - 0.382);
    near(restraint(&p, 1)["sigma"].as_float().unwrap(), 0.1);
    let biso = &restraint(&p, 1)["sum"][1];
    assert_eq!(biso[1].as_str(), Some("Hexagonal/Zn/uiso"));
    near(biso[0].as_float().unwrap(), 2.0 / B_TO_U);
    let by_chi2 = |p: &Project| p.toml["model"]["restraints_by_chi2"].as_bool();
    assert_eq!(by_chi2(&p), Some(true));
    assert!(!p.notes().contains("of the cell away"), "{}", p.notes());

    let row = "Shift 1 1000012 0.004\n 2.0 13\n";
    let follows = project(&with_sums(SINGLE, row));
    near(off_target(&follows, 0), 2.0 * 0.382 - 0.5);
    assert!(follows.notes().contains("which it pulls too"));

    let halved = project(&with(&text, "131.00", "130.50"));
    assert!(halved.notes().contains("the multiplier 0.5"));
    near(off_target(&halved, 0), 0.382 - 0.390);
}

/// The program restrains the first value in the file, here Pref2 of the cubic phase.
#[test]
fn a_restraint_of_a_value_that_is_not_converted_takes_no_other() {
    let text = with_sums(SINGLE, "Shift 1 0.390 0.004\n 1.0 13\n");
    let orientation = "  1.00000  0.00000  0.00000  0.00000  0.00000  0.00000  0.02000";
    let codes = "     0.00     0.00     0.00     0.00     0.00     0.00     0.00     0.00\nHex";
    let text = with(
        &text,
        orientation,
        &orientation.replacen("0.00000  0.0", "0.30000  0.0", 1),
    );
    let text = with(
        &text,
        codes,
        &codes.replacen("     0.00     0.00", "     0.00   131.00", 1),
    );
    let refused = refusal(&text);
    assert!(
        refused.contains("first value with the number 13"),
        "{refused}"
    );
    let p = dropping(&text);
    assert!(p.toml.get("restraint").is_none());
}

#[test]
fn linear_restraints_of_amplitudes_of_modes() {
    let zinc = " 1 Zn G1 0.0 0.0 0.1 1.0\n";
    let rows = "First 1 0.1 0.01\n 1.0 13\nBoth 2 0.0 0.01\n 1.0 13 2.0 19\n";
    let of = |a1: f64, a2: f64| {
        let modes = of_modes(&format!("A1 {a1} 131.0\nA2 {a2} 191.0\n"));
        let still = with(&modes, zinc, &zinc.replace("0.1", "0.0"));
        project(&with_sums(&still, rows))
    };
    let start = of(0.6, -0.2);
    for (a1, a2) in [(0.6, -0.2), (0.7, -0.2), (0.6, 0.1)] {
        let mut p = of(a1, a2);
        p.toml
            .insert("restraint".into(), start.toml["restraint"].clone());
        for (i, expected) in [(0, a1 - 0.1), (1, a1 + 2.0 * a2)] {
            let off = off_target(&p, i);
            assert!((off - expected).abs() < 1.0e-8, "{off} for {expected}");
        }
    }
}

#[test]
fn linear_restraints_that_depend_on_the_temperature() {
    let rows = "Cold 1 0.39 0.004 T<17.5\n 1.0 13\nWarm 1 0.37 0.004 T>17.5\n 1.0 13\n";
    let text = with_sums(SINGLE, rows);
    let pcr = Pcr::parse(&text).unwrap().pcr;
    assert_eq!(Pcr::parse(&pcr.to_string()).unwrap().pcr, pcr);
    let unknown = refusal(&text);
    assert!(unknown.contains("linear restraint Cold"), "{unknown}");
    assert!(
        unknown.contains("give the temperature of the sample"),
        "{unknown}"
    );
    for (kelvin, target, other) in [(8.0, 0.39, "Warm"), (20.0, 0.37, "Cold")] {
        let input = Input {
            data: Some(Data {
                two_theta: vec![20.0, 100.0],
                intensity: vec![5.0, 9.0],
                temperature: Some(kelvin),
                ..Data::default()
            }),
            ..Input::default()
        };
        let p = supplied(&text, &input, &Options::default()).ok().unwrap();
        assert_eq!(p.toml["restraint"].as_array().unwrap().len(), 1);
        near(restraint(&p, 0)["target"].as_float().unwrap(), target);
        let left_out = format!("linear restraint {other}: does not act at {kelvin} K");
        assert!(p.notes().contains(&left_out), "{}", p.notes());
    }

    let said_otherwise = Input {
        data: Some(Data {
            two_theta: vec![20.0, 100.0],
            intensity: vec![5.0, 9.0],
            temperature: Some(20.0),
            ..Data::default()
        }),
        temperature: Some(8.0),
        ..Input::default()
    };
    let p = supplied(&text, &said_otherwise, &Options::default())
        .ok()
        .unwrap();
    near(restraint(&p, 0)["target"].as_float().unwrap(), 0.39);
}

#[test]
fn linear_restraints_that_a_project_cannot_hold() {
    for (rows, reason) in [
        (
            "A 1 0.4 0.01\n 1.0 77\n",
            "nothing here is refined as number 77",
        ),
        ("A 1 0.4 0.0\n 1.0 13\n", "sigma is not above 0"),
        ("A 1 1000012.5 0.1\n 1.0 13\n", "that of parameter 12.5"),
        ("A 1 1000077 0.1\n 1.0 13\n", "refined as number 77"),
        ("A 2 0.4 0.1\n 1.0 13 -1.0 13\n", "its terms cancel"),
    ] {
        let text = with_sums(SINGLE, rows);
        let given = refusal(&text);
        assert!(given.contains("linear restraint A"), "{given}");
        assert!(given.contains(reason), "{given}");
        assert!(dropping(&text).toml.get("restraint").is_none());
    }
    let rows = "A 1 0.4 0.01\n 1.0 13\n";
    let weights = with(
        &with_sums(SINGLE, rows),
        "1   1   1   0   0   0   0   0   0   1",
        "1   1   1   0   2   0   0   0   0   1",
    );
    let p = project(&weights);
    near(off_target(&p, 0), 0.382 - 0.4);
    let issue = |rows: &str| {
        Pcr::parse(&with_sums(SINGLE, rows))
            .unwrap_err()
            .to_string()
    };
    assert!(issue("A 11 0.4 0.01\n 1.0 13\n").contains("1 to 10 coefficients"));
    assert!(issue("A 1 0.4 0.01 X>3\n 1.0 13\n").contains("not a condition"));
}

#[test]
fn a_flag_without_linear_restraints_is_told() {
    let flags = "   0   0   0   1   0   0   0   0   0   1";
    let text = with(SINGLE, flags, "   0   0   0   1   0   0   0   0   1   1");
    let reading = Pcr::parse(&text).unwrap();
    assert!(
        reading.remarks[0]
            .to_string()
            .contains("no linear restraints")
    );
    assert_eq!(project(&text).toml, project(SINGLE).toml);
}

#[test]
fn weights_that_follow_the_calculated_intensity() {
    let control = "1   1   1   0   0   0   0   0   0   1";
    let asked = |iwg: &str, line: &str| {
        let own = format!("1   1   1   0   {iwg}   0   0   0   0   1");
        let text = with(SINGLE, control, &own);
        with(&text, "\n!Ipr", &format!("\n{line}!Ipr"))
    };
    let shelx = |p: &Project, name: &str| {
        let own = &p.toml["data"]["weighting"]["shelx"];
        own.get(name).and_then(toml::Value::as_float)
    };
    let sigmas = |p: &Project| {
        let points = p.file("data.xye").lines().filter(|l| !l.starts_with('#'));
        let sigma = |l: &str| {
            l.split_whitespace()
                .nth(2)
                .map(|s| s.parse::<f64>().unwrap())
        };
        points.map(sigma).collect::<Vec<_>>()
    };
    let even = project(&asked("2", ""));
    assert_eq!(
        [shelx(&even, "a"), shelx(&even, "b")],
        [Some(0.2), Some(0.0)]
    );
    assert!(sigmas(&even).iter().all(|sigma| *sigma == Some(1.0)));

    let bare = project(&asked("3", ""));
    assert_eq!(
        [shelx(&bare, "a"), shelx(&bare, "b")],
        [Some(0.2), Some(0.0)]
    );
    assert_eq!(sigmas(&bare), sigmas(&project(SINGLE)));
    let given = project(&asked("3", "WGHT 0.05 3.0 0.0 7.0 0.0 0.5 fixed\n"));
    let values = ["a", "b", "c", "d", "e", "f"].map(|name| shelx(&given, name));
    let expected = [Some(0.05), Some(3.0), None, Some(7.0), None, Some(0.5)];
    assert_eq!(values, expected);
    assert!(!given.notes().contains("no use in a powder"));
    let more = project(&asked("3", "WGHT 0.05 3.0 1.0 7.0 0.0 0.5 fixed\n"));
    assert!(more.notes().contains("no use in a powder"));
    let short = project(&asked("3", "WGHT 0.05 3.0 0.0 7.0 0.0 0.5\n"));
    assert_eq!(shelx(&short, "a"), Some(0.1));
    assert!(short.notes().contains("does not read a line"));
    let broken = refusal(&asked("3", "WGHT 0.05 3.0 x 0.0 0.0 0.5 fixed\n"));
    assert!(broken.contains("six numbers"), "{broken}");
}

#[test]
fn likelihood_leaves_out_the_errors_of_the_data_but_not_its_counters() {
    let text = |ins: u8| {
        let control = "1   1   1   0   0   0   0   0   0   1";
        let text = with(SINGLE, control, "1   1   1   0   1   0   0   0   0   1");
        with(
            &text,
            "   0   0   0   1   0   0   0   0   0   1   0   0   0   0   0   0   0",
            &format!("0 0 0 1 0 0 0 0 0 1 {ins} 0 0 0 0 0 0"),
        )
    };
    let intensity: Vec<f64> = (0..5000).map(|i| f64::from(100 + i % 7)).collect();
    let of = |ins: u8, variance: fn(usize) -> f64| {
        let sigma = |(i, y): (usize, &f64)| (y * variance(i)).sqrt();
        let data = Data {
            two_theta: (0..5000).map(|i| 5.0 + 0.03 * f64::from(i)).collect(),
            sigma: Some(intensity.iter().enumerate().map(sigma).collect()),
            intensity: intensity.clone(),
            ..Data::default()
        };
        let input = Input {
            data: Some(data),
            ..Input::default()
        };
        let p = supplied(&text(ins), &input, &Options::default())
            .ok()
            .unwrap();
        assert_eq!(p.toml["data"]["weighting"].as_str(), Some("likelihood"));
        let first = p.file("data.xye").lines().find(|l| !l.starts_with('#'));
        let columns = first.unwrap().split_whitespace().count();
        let is_told = p.notes().contains("leaves out the standard uncertainties");
        assert_eq!(is_told, columns == 2, "{}", p.notes());
        columns
    };
    let counters = |i: usize| if i < 2500 { 1.0 } else { 1.0 / 3.0 };
    let errors = |i: usize| if i < 2500 { 1.0 } else { 0.7 };
    let columns = [
        of(10, counters),
        of(10, errors),
        of(6, counters),
        of(12, counters),
        of(12, errors),
    ];
    assert_eq!(columns, [2, 2, 3, 3, 2]);
}

#[test]
fn weights_of_several_patterns() {
    let first = "   0   7   0   0   0   0   0   0";
    let second = "   0   7   2   1   0   0   0   0";
    let weigh = "WGHT 0.07 2.0 0.0 5.0 0.0 0.5 fixed\n";
    let one = with(MULTI, second, "   0   7   2   1   0   0   3   0");
    let one = with(&one, "first.dat\n", &format!("{weigh}first.dat\n"));
    let read = |text: &str| Pcr::parse(text).unwrap();
    let own = |text: &str| {
        let pcr = read(text).pcr;
        [0, 1].map(|p| pcr.patterns[p].weights.as_ref().map(|w| w.item.clone()))
    };
    assert_eq!(own(&one), [None, Some(weigh.trim().to_owned())]);
    assert_eq!(own(&read(&one).pcr.to_string()), own(&one));
    assert!(read(&one).remarks.is_empty());

    let other = weigh.replace("0.07", "0.05");
    let both = with(&one, first, "   0   7   0   0   0   0   3   0");
    let both = with(&both, weigh, &format!("{other}{weigh}"));
    let expected = [&*other, weigh].map(|w| Some(w.trim().to_owned()));
    assert_eq!(own(&both), expected);
    assert_eq!(own(&read(&both).pcr.to_string()), expected);
    assert!(read(&both).remarks[0].to_string().contains("in the order"));
    let extra = with(&both, weigh, &weigh.repeat(2));
    let issue = Pcr::parse(&extra).unwrap_err().to_string();
    assert!(issue.contains("more of them"), "{issue}");
}

#[test]
fn likelihood_weights() {
    let text = with(
        SINGLE,
        "1   1   1   0   0   0   0   0   0   1",
        "1   1   1   0   1   0   0   0   0   1",
    );
    let p = project(&text);
    assert_eq!(p.toml["data"]["weighting"].as_str(), Some("likelihood"));
}

#[test]
fn intensities_of_a_list_in_place_of_the_atoms() {
    let header = "2   0   0 0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63 m c";
    let list = "one\ntwo\n 1 0 0 6 40.0\n 0 0 2 2 25.0\n";
    let input = Input {
        intensities: [(2, list.to_owned())].into(),
        ..Input::default()
    };
    let scale = |name: &str, p: &Project| p.value(&format!("{name}/scale"));
    let of_atoms = project(SINGLE);
    // The areas have the polarisation in them.
    for (jbt, amount, expected) in [(3, "area", 0.0003), (-3, "reduced_amplitude", 0.00027)] {
        let changed = header.replacen("1.0   0   0", &format!("1.0   {jbt}   2"), 1);
        let text = with(SINGLE, header, &changed);
        let missing = refusal(&text);
        assert!(missing.contains("the file of the intensities"), "{missing}");
        let p = supplied(&text, &input, &Options::default()).ok().unwrap();
        let phase = &p.toml["phase"][1];
        assert_eq!(phase["intensities"]["amount"].as_str(), Some(amount));
        let path = phase["intensities"]["path"].as_str().unwrap();
        assert_eq!(p.file(path), list);
        assert!(p.notes().contains("not used in profile matching"));
        near(scale("Cubic", &p), scale("Cubic", &of_atoms));
        near(scale("Hexagonal", &p), expected);
    }
    let single = header.replacen("1.0   0", "1.0   3", 1);
    assert!(refusal(&with(SINGLE, header, &single)).contains("Irf"));
}

#[test]
fn a_named_list_of_intensities_brings_its_group_and_a_cell_far_off() {
    let header = "Hexagonal\n!Nat Dis Ang Pr1 Pr2 Pr3 Jbt Irf Isy Str Furth       ATZ    Nvk Npr More\n   \
                  2   0   0 0.0 0.0 1.0   0   0";
    let named = header.replacen("1.0   0   0", "1.0   -3   2", 1);
    let named = named.replacen('\n', "\nCOMMANDS\nfile_hkl 1 Quant.hkl\nEND_COMMANDS\n", 1);
    let text = with(SINGLE, header, &named);
    let pcr = braggfit::pcr::Pcr::parse(&text).unwrap().pcr;
    assert_eq!(pcr.phases[1].named_list(1), Some("Quant.hkl"));
    assert_eq!(pcr.phases[1].named_list(2), None);
    assert_eq!(pcr.phases[0].named_list(1), None);
    let of = |more: f64| {
        let list = format!(
            "one\n!  SPGR: P 3 m 1;  CELL: {} {} {} 90.0 90.0 120.0\n   h k l Mult S.Factor\n 1 0 0 6 40.0\n",
            3.25 + more,
            3.25 + more,
            5.207 + more
        );
        let input = Input {
            intensities: [(2, list)].into(),
            ..Input::default()
        };
        supplied(&text, &input, &Options::default()).ok().unwrap()
    };
    let near_by = of(1.3);
    near(near_by.value("Hexagonal/a"), 3.25);
    assert!(near_by.file("Hexagonal.cif").contains("P 3 m 1"));
    let far = of(1.4);
    near(far.value("Hexagonal/a"), 4.65);
    near(far.value("Hexagonal/c"), 6.607);
    assert!(far.notes().contains("FILE_HKL"));
    let list = far.file("Hexagonal.int");
    assert_eq!(braggfit::engine::read_intensities(list).unwrap().len(), 1);
    assert!(!far.notes().contains("takes it for a title"));
    let bare = Input {
        intensities: [(2, list.replace("   h k l Mult S.Factor\n", ""))].into(),
        ..Input::default()
    };
    let bare = supplied(&text, &bare, &Options::default()).ok().unwrap();
    assert!(bare.notes().contains("takes it for a title"));
}

#[test]
fn an_extraction_starts_from_the_values_of_its_file() {
    let header = "2   0   0 0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63 m c";
    let of = |jbt: i32, irf: i32, values: [f64; 2]| {
        let text = header.replacen("1.0   0   0", &format!("1.0   {jbt}   {irf}"), 1);
        let [a, b] = values;
        let list = format!("one\ntwo\n 1 0 0 6 {a}\n 0 0 2 2 {b}\n");
        let input = Input {
            intensities: [(2, list)].into(),
            ..Input::default()
        };
        supplied(&with(SINGLE, header, &text), &input, &Options::default())
    };
    let cases = [
        (2, 1, None, "1 0 0\n0 0 2\n"),
        (2, 2, Some("Hexagonal.hkl"), "1 0 0 40\n0 0 2 10\n"),
        (-2, 1, None, "1 0 0\n0 0 2\n"),
        // Multiplicity times |F|².
        (-2, 2, Some("Hexagonal.hkl"), "1 0 0 9600\n0 0 2 200\n"),
    ];
    for (jbt, irf, start, list) in cases {
        let p = of(jbt, irf, [40.0, 10.0]).ok().unwrap();
        let phase = &p.toml["phase"][1];
        assert_eq!(phase["lebail"].as_bool(), Some(true));
        let extraction = &phase["extraction"];
        assert_eq!(extraction["listed"].as_str(), Some("Hexagonal.hkl"));
        assert_eq!(extraction.get("start").and_then(|own| own.as_str()), start);
        assert_eq!(p.file("Hexagonal.hkl"), list);
    }
    let nothing = of(2, 2, [0.0; 2]).ok().unwrap();
    assert!(
        nothing.toml["phase"][1]["extraction"]
            .get("start")
            .is_none()
    );
    assert!(of(2, 2, [40.0, -1.0]).is_err() && of(-2, 2, [40.0, -1.0]).is_ok());
}

#[test]
fn intensities_of_a_list_are_those_of_each_pattern() {
    let i = MULTI.find("Cubic in both").unwrap();
    let j = MULTI.find("Cubic in the second").unwrap();
    let own = MULTI[i..j]
        .replace(
            "   1   0   0   0   0   0   0  ",
            "   0   0   0  -3   0   0   0  ",
        )
        .replace("   0   7    0", "   2   7    0")
        .replace(NICKEL, "");
    let text = MULTI.replace(&MULTI[i..j], &own);
    let list = |value: f64| format!("one\ntwo\n 1 1 1 8 {value:?}\n");
    let input = |value| Input {
        intensities: [(1, list(value))].into(),
        ..Input::default()
    };
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let options = Options::default();
    let made = convert_with(&pcr, &[input(4.0), input(5.0)], &options).unwrap();
    let project: toml::Table = made.files[0].1.parse().unwrap();
    assert!(project["phase"][0].get("intensities").is_none());
    for (place, value) in [4.0, 5.0].into_iter().enumerate() {
        let own = &project["pattern"][place]["intensities"]["Cubic_in_both"];
        assert_eq!(own["amount"].as_str(), Some("reduced_amplitude"));
        let path = own["path"].as_str().unwrap();
        let file = made.files.iter().find(|file| file.0 == path).unwrap();
        assert_eq!(file.1, list(value));
    }
}

/// The second phase of `SINGLE` beside this file of its reflections.
fn beside_reflections(control: &str, list: &str) -> Result<Project, String> {
    let header = "2   0   0 0.0 0.0 1.0   0   0   0   0   0        0.000   0   7   0\nP 63 m c";
    let changed = header.replacen("1.0   0   0", &format!("1.0   {control}"), 1);
    let input = Input {
        intensities: [(2, list.to_owned())].into(),
        ..Input::default()
    };
    let text = with(SINGLE, header, &changed);
    supplied(&text, &input, &Options::default())
}

#[test]
fn reflections_from_a_file_have_factors() {
    let path = |p: &Project| {
        let own = &p.toml["data"]["reflection_factors"]["Hexagonal"];
        assert_eq!(own["only_listed"].as_bool(), Some(true));
        own["list"].as_str().unwrap().to_owned()
    };
    // Half of the reflection, then a line of an equivalent and one of its opposite.
    let list =
        "Made up\nh k l m factor\n 1 0 0 3 0.5\n 0 0 2 1 0.5\n 0 0 -2 1 1.5\nend\n 1 1 0 6 1\n";
    let p = beside_reflections("0   2", list).unwrap();
    assert_eq!(p.file(&path(&p)), "1 0 0 0.25\n0 0 2 1\n");

    let p = beside_reflections("0   1", list).unwrap();
    assert_eq!(p.file(&path(&p)), "1 0 0 0.5\n0 0 2 1\n");

    let list = "Made up\n! h k l m factor\n 1 0 0 6 0.5\n 0 0 2 2 0.5\n";
    let p = beside_reflections("0   2", list).unwrap();
    assert_eq!(p.file(&path(&p)), "1 0 0 0.5\n0 0 2 0.5\n");
    assert!(p.notes().contains("line 3 of the file"), "{}", p.notes());

    let below = beside_reflections("0   2", "a\nb\n 1 0 0 6 -0.5\n")
        .err()
        .unwrap();
    assert!(below.contains("is negative"), "{below}");
    let empty = beside_reflections("0   2", "a\nb\n").err().unwrap();
    assert!(empty.contains("no reflections"), "{empty}");
}

#[test]
fn an_extraction_takes_the_reflections_of_the_file() {
    let list = "Made up\nh k l m start\n 1 0 0 6 20.0\n 0 0 2 2 0.0\n";
    let p = beside_reflections("2   2", list).unwrap();
    let phase = &p.toml["phase"][1];
    let path = phase["extraction"]["listed"].as_str().unwrap();
    assert_eq!(p.file(path), "1 0 0 20\n0 0 2 0\n");
}

const HEXAGONAL: &str = "0.000   0   7   0\nP 63 m c";
const HEXAGONAL_END: &str =
    "   161.00     0.00     0.00     0.00     0.00     0.00     0.00     0.00\n";

fn hexagonal_with(npr: i32, shape: &str) -> String {
    let text = with(SINGLE, HEXAGONAL, &HEXAGONAL.replace('7', &npr.to_string()));
    with(&text, HEXAGONAL_END, &format!("{HEXAGONAL_END}{shape}"))
}

#[test]
fn satellites_of_the_triple_pseudo_voigt() {
    let text = hexagonal_with(4, "  0.00800   191.00   0.00000   0.00\n");
    let p = project(&with(&text, "16    !", "19    !"));
    let shape = &p.toml["phase"][1]["shape"];
    assert_eq!(shape["name"].as_str(), Some("triple_pseudo_voigt"));
    near(shape["offset"].as_float().unwrap(), 0.004);
    let shares = shape["satellites"].as_array().unwrap();
    near(shares[0].as_float().unwrap(), 0.04);
    near(shares[1].as_float().unwrap(), 0.05);
    near(p.value("Hexagonal/satellite_below"), 0.05);
    near(p.value("Hexagonal/satellite_above"), 0.04);
    near(p.value("Hexagonal/satellite_offset"), 0.004);
    assert!(p.is_free("Hexagonal/satellite_offset"));
    assert_eq!(p.tie("Hexagonal/satellite_below"), ("Cubic/Y", 1.0));
    assert!(!p.is_free("Hexagonal/satellite_above"));
    assert!(shape.get("asymmetry").is_none());

    let p = project(&with(&text, HEXAGONAL_SHAPE, LEANING));
    leans(&p);
}

const HEXAGONAL_SHAPE: &str = "  0.90000  0.00000  0.00000  0.00000";
const LEANING: &str = "  0.90000  0.00000  0.10000  0.03000";

fn leans(p: &Project) {
    let shape = &p.toml["phase"][1]["shape"];
    assert!(shape.get("asymmetry").is_some());
    near(p.value("Hexagonal/asymmetry_1"), -0.19);
    near(p.value("Hexagonal/asymmetry_2"), -0.03);
}

#[test]
fn halves_of_the_split_pseudo_voigt() {
    let cell = "   3.250000   3.250000   5.207000";
    let split = |codes: &str| {
        let right = "  0.014 -0.010 0.010 0.30 0.0\n";
        let text = hexagonal_with(11, "");
        project(&with(&text, cell, &format!("{right}{codes}{cell}")))
    };
    let p = split("  71.0 0.0 0.0 0.0 0.0\n");
    near(p.value("Hexagonal/wider_U"), 0.002 * VARIANCE);
    near(p.value("Hexagonal/wider_V"), 0.0);
    assert!(!p.is_free("Hexagonal/wider_U") && !p.is_free("Hexagonal/wider_V"));
    // The right half stays where it is.
    let (master, factor) = p.tie("Hexagonal/wider_W");
    assert!(master.ends_with("/W"), "{master}");
    near(factor, -1.0);
}

#[test]
fn table_of_the_peak_shape() {
    let text = hexagonal_with(8, "  0.00000     0.00   0.00000   0.00\n");
    assert!(refusal(&text).contains("the file of the peak shape is missing"));
    let read = |text: &str, profile: &str| {
        let profile = Some(profile.to_owned());
        let input = Input {
            profile,
            ..Input::default()
        };
        supplied(text, &input, &Options::default())
    };
    let of = |profile| read(&text, profile);
    let triangle = "a triangle\n3 1 50.0\n-1 0 1\n 0 1 0\n 1 0 -1\n";
    let leaning = read(&with(&text, HEXAGONAL_SHAPE, LEANING), triangle);
    leans(&leaning.ok().unwrap());
    let one = of(triangle).ok().unwrap();
    let shape = &one.toml["phase"][1]["shape"];
    assert_eq!(shape["name"].as_str(), Some("numerical"));
    assert_eq!(numbers(&shape["angles"]), [50.0]);
    assert_eq!(numbers(&shape["table"][1]), [0.0, 1.0]);
    assert!(!one.notes().contains("area 1"));
    assert!(shape.get("asymmetry").is_none());

    let two = "two\n5 2 40 80\n-1 0 0 0 0\n-0.5 0.5 0 0.4 0\n 0 1 0 1.2 0\n\
               0.5 0.5 0 0.4 0\n 1 0 0 0 0\n";
    let two = of(two).ok().unwrap();
    let shape = &two.toml["phase"][1]["shape"];
    assert_eq!(numbers(&shape["angles"]), [0.0, 40.0, 80.0]);
    let peak = numbers(&shape["table"][2]);
    near(peak[1], 0.8);
    near(peak[3], 1.2);
    assert!(two.notes().contains("above 80°"));

    let wide = of("height 2\n3 1 50.0\n-1 0 1\n 0 2 0\n 1 0 -1\n")
        .ok()
        .unwrap();
    assert!(wide.notes().contains("area 1"));
    for (broken, reason) in [
        ("x\n3 1 50\n-1 0 1\n", "fewer than 3 rows"),
        ("x\n3 2 50 40\n", "fewer than"),
        ("x\n3 one\n", "not a number"),
        ("x\n", "second line"),
    ] {
        let refused = of(broken).err().unwrap();
        assert!(refused.contains(reason), "{refused}");
    }
}

fn numbers(array: &toml::Value) -> Vec<f64> {
    let values = array.as_array().unwrap().iter();
    values.map(|v| v.as_float().unwrap()).collect()
}

#[test]
fn two_readings_at_one_angle() {
    let twice = "XYDATA\n\n\n\n\n\n20 5 1\n21 6 1\n21 12 2\n22 7 1\n";
    let of = |text: &str, columns: &str| {
        let data = Some(Data::parse(columns, 10).unwrap());
        let input = Input {
            data,
            ..Input::default()
        };
        supplied(text, &input, &Options::default())
    };
    let p = of(SINGLE, twice).ok().unwrap();
    assert!(p.notes().contains("1 readings"));
    let file = p.file(p.toml["data"]["file"].as_str().unwrap());
    let rows: Vec<Vec<f64>> = (file.lines())
        .map(|l| l.split_whitespace().flat_map(str::parse).collect())
        .filter(|row: &Vec<f64>| row.len() == 3)
        .collect();
    assert_eq!(rows.len(), 3);
    near(rows[1][1], 7.2);
    near(rows[1][2], 0.8_f64.sqrt());
    let bare = twice.replace(" 1\n", "\n").replace(" 2\n", "\n");
    assert!(of(SINGLE, &bare).err().unwrap().contains("twice"));
    assert!(Data::parse_background("title\n20 5\n21 6\n21 7\n").is_err());
}

#[test]
fn points_beyond_the_range_of_the_control_file_stay() {
    let data = "10.0 5 1\n50.0 6 1\n100.0 7 1\n170.0 8 1\n";
    let given = Input {
        data: Some(Data::parse(&format!("a\nb\nc\nd\ne\nf\n{data}"), 10).unwrap()),
        ..Input::default()
    };
    let project = supplied(SINGLE, &given, &Options::default()).unwrap();
    let written = &project
        .conversion
        .files
        .iter()
        .find(|f| f.0.ends_with(".xye"))
        .unwrap()
        .1;
    for line in ["10.000000 ", "170.000000 "] {
        assert!(written.lines().any(|l| l.starts_with(line)), "{line}");
    }
}

#[test]
fn banks_of_constant_steps() {
    let x = vec![5.0, 5.1, 5.2];
    let bank = |rest: &str| format!("title\nBANK 1 3 1 CONST 500.0 10.0 0 0 {rest}\n");
    let esd = format!("{}     100      10     -20     4.5      30\n", bank("ESD"));
    let expected = [x.clone(), vec![100.0, -20.0, 30.0], vec![100.0, 20.25, 0.0]];
    assert_eq!(scan(&esd, 12), expected);
    let std = " 2   100     200 4     0\n";
    let expected = [x, vec![100.0, 200.0, 1.0], vec![50.0, 200.0, 0.25]];
    assert_eq!(scan(&format!("{}{std}", bank("STD")), 12), expected);
    assert_eq!(scan(&format!("{}{std}", bank("")), 12), expected);

    let refused = |text: &str| Data::parse(text, 12).unwrap_err().to_string();
    assert!(refused(&esd.replace("BANK", "bank")).contains("BANK"));
    assert!(refused(&esd.replace(" 3 1 ", " 4 1 ")).contains("announces 4"));
    assert!(refused(&esd.replace("ESD", "FXYE")).contains("FXYE"));
    assert!(refused(&esd.replace("CONST", "RALF")).contains("RALF"));
    assert!(refused(&esd.replace("500.0", "18000.0")).contains("beyond 180"));
    let both = format!("{esd}{}", esd.replace("     100 ", "     700 "));
    let data = Data::parse(&both, 12).unwrap();
    assert_eq!(data.intensity[0], 100.0);
    assert!(data.remarks[0].contains("of the 2 banks"));
}

#[test]
fn banks_with_their_times() {
    let line = "   32000    4.0  2.0   32064    8.0  4.0   32192    6.0  2.0\n";
    let text = format!("title\nBANK 1 3 1 RALF 32000 64 32192 0.002 ALT\n{line}");
    let [x, y, variance] = scan(&text, 12);
    assert_eq!(x, [1000.0, 1002.0]);
    assert_eq!(y, [2000.0, 2000.0]);
    assert_eq!(variance, [1.0e6, 1.0e6]);
    let same = text.replace("RALF", "CONST");
    assert_eq!(scan(&same, 12)[1], [4.0, 8.0, 6.0]);
    let no_points = "   32000  40000  200   32064  80000  400   32192  60000  200\n";
    let [_, y, variance] = scan(&same.replace(line, no_points), 12);
    assert_eq!(y, [4.0, 8.0, 6.0]);
    assert_eq!(variance, [4.0, 16.0, 4.0]);
    let refused = |text: &str| Data::parse(text, 12).unwrap_err().to_string();
    assert!(refused(&text.replace("32064", "32000")).contains("do not increase"));
    assert!(refused(&text.replace("RALF", "SLOG")).contains("SLOG"));

    let given = Input {
        data: Some(Data::parse(&same, 12).unwrap()),
        ..Input::default()
    };
    let gsas = with(
        SINGLE,
        "   0   0   0   1   0   0   0   0   0   1   0",
        "   0   0   0   1   0   0   0   0   0   1  12",
    );
    let error = supplied(&gsas, &given, &Options::default()).err().unwrap();
    assert!(error.contains("times of flight"), "{error}");
}

#[test]
fn a_bank_of_channels_is_divided_by_their_widths() {
    let text = "title\n# made up\nBANK 1 4 4 RALF FXYE\n100 4 2\n102 8 4\n106 6 2\n107 1 1\n";
    let data = Data::parse(text, 14).unwrap();
    assert_eq!(data.two_theta, [100.0, 102.0, 106.0]);
    assert_eq!(data.intensity, [2000.0, 2000.0, 6000.0]);
    assert_eq!(data.sigma, Some(vec![1000.0, 1000.0, 2000.0]));

    let plain = text.replace(" RALF", "").replace("made up", "fac_y 10");
    let data = Data::parse(&plain, 14).unwrap();
    assert_eq!(data.intensity, [40.0, 80.0, 60.0, 10.0]);

    let refused = |text: &str| Data::parse(text, 14).unwrap_err().to_string();
    assert!(refused("title\n100 4 2\n").contains("BANK"));
    let two = Data::parse(&format!("{text}BANK 2 4 4\n1 2 3\n"), 14).unwrap();
    assert_eq!(two.two_theta, [100.0, 102.0, 106.0]);
    assert!(two.remarks[0].contains("number 1 (BANK 1"));
    assert!(refused(&text.replace("made up", "fac_y none")).contains("fac_y"));
    assert!(refused(&text.replace("106", "102")).contains("twice"));
}

/// The coordinates of a layer stand in Å across it.
#[test]
fn a_layer_is_a_turbostratic_phase() {
    let layer = |commands: &str, symbol: &str| {
        let block = format!("Hexagonal\nCOMMANDS\n{commands}\nEND_COMMANDS\n");
        let text = with(SINGLE, "Hexagonal\n", &block);
        with(&text, "P 63 m c", symbol)
    };
    let p = project(&layer("layer_c 10", "P 3 m 1"));
    let phases = p.toml["phase"].as_array().unwrap();
    let layers = phases[1]["turbostratic"].as_table().unwrap();
    assert_eq!(layers["stacking"].as_str(), Some("c"));
    assert_eq!(number(&layers["layers"]), 10.0);
    assert_eq!(number(&layers["broadening"]), 2.0);
    assert!(phases[0].get("turbostratic").is_none());
    let z = p.entry("Hexagonal/O/z");
    near(number(&z["value"]), 0.382 / 5.207);
    near(number(&z["min"]), 0.3 / 5.207);
    near(number(&z["max"]), 0.45 / 5.207);
    assert!(p.notes().contains("grows with the refined edge"));
    assert!(!p.notes().contains("square to the others"));
    let oblique = layer("LAYER_A 4", "P 3").replace("P 3", "P 1");
    let notes = dropping(&oblique).notes();
    assert!(notes.contains("square to the others"), "{notes}");

    let refused = |commands: &str, symbol: &str| refusal(&layer(commands, symbol));
    assert!(refused("LAYER_C", "P 3 m 1").contains("number of spacings"));
    assert!(refused("LAYER_C 0", "P 3 m 1").contains("number of spacings"));
    let dropped = dropping(&layer("LAYER_C 0", "P 63 m c")).notes();
    assert!(dropped.contains("cannot be compared"), "{dropped}");
    // Symmetry that moves the layer adds its layers; of two commands the last one counts.
    let last = project(&layer("LAYER_A 4\nLAYER_C 10", "P 63 m c"));
    assert_eq!(
        last.toml["phase"][1]["turbostratic"],
        phases[1]["turbostratic"]
    );
    assert!(last.notes().contains("the last of them"));
}

/// The codewords move 1/d² = Ah² + … + Fhk, in which F = A = B keeps a hexagonal cell.
#[test]
fn an_angle_with_the_codeword_of_an_edge_does_not_follow_it() {
    const HEXAGONAL: &str = "  141.00000  141.00000  151.00000    0.00000    0.00000  141.00000";
    let two = include_str!("data/two-phases.pcr");
    let two = &with(two, "P 63 m c", "P -1");
    let kept = project(two);
    let parameters = kept.toml["parameters"].as_table().unwrap();
    assert!(parameters.contains_key("Hexagonal/a"));
    assert!(!parameters.contains_key("Hexagonal/gamma"));
    let other = with(
        two,
        HEXAGONAL,
        &HEXAGONAL.replace("0.00000  141.00000", "0.00000  140.50000"),
    );
    assert!(refusal(&other).contains("shares its codeword with an edge"));
}

/// One side of a Lorentzian curve beyond 20 widths is ½ − 1/π·atan 40 of it.
#[test]
fn reflections_near_a_gap_stay_out_of_the_lists() {
    let least = |p: &Project| p.toml["data"].get("least_measured").cloned();
    assert_eq!(least(&project(SINGLE)), None);
    let p = project(&with(
        SINGLE,
        "   0   7   2   4   1   1   1   0   0",
        "   0   7   2   4   1   1   1   3   0",
    ));
    near(number(&least(&p).unwrap()), 0.992);
    assert!(p.notes().contains("within 20 widths of an excluded region"));
}

/// Outside ±20 widths a Lorentzian curve holds 1 − 2/π·atan 40 of its area, and that to the power
/// 3/2 the share 1 − t/√(1 + t²) with t = 40·√(2^⅔ − 1).
#[test]
fn the_tails_that_the_program_leaves_out_are_told_with_their_size() {
    let of = |npr: &str| {
        let text = with(SINGLE, "   0   7   2", &format!("   0   {npr}   2"));
        let text = text.replace("0.000   0   7   0", "0.000   0   0   0");
        dropping(&text).notes()
    };
    let line = |notes: String| {
        let line = notes.lines().find(|l| l.contains("Wdt"));
        line.map(str::to_owned)
    };
    let lorentzian = line(of("1")).unwrap();
    assert!(lorentzian.contains("at 20 times its width"), "{lorentzian}");
    assert!(lorentzian.contains("1.6 % of the area"), "{lorentzian}");
    let modified = line(of("3")).unwrap();
    assert!(modified.contains(" 0.053 % of the area"), "{modified}");
    let mixed = line(of("7")).unwrap();
    assert!(mixed.contains("% of the area"), "{mixed}");
    assert_eq!(line(of("0")), None);
}

#[test]
fn an_atom_with_another_form_factor_than_in_the_program_is_named() {
    let of = |kind: &str| {
        let text = SINGLE.replace("O       O    ", &format!("O       {kind:5}"));
        project(&text).notes()
    };
    for (kind, name) in [("O-2", "O2-"), ("H", "H"), ("D", "H")] {
        let notes = of(kind);
        let said = format!("the occupancy and B of {name} in Cubic will refine to other values");
        assert!(notes.contains(&said), "{notes}");
    }
    for kind in ["O", "O-1", "AL+3"] {
        let notes = of(kind);
        assert!(!notes.contains("f₀"), "{notes}");
    }
}

#[test]
fn scans_of_a_laboratory_diffractometer() {
    let head = "; made up\n_SAMPLE = 'x'\n_DRIVE='COUPLED'\n_STEPTIME = 2.0\n_STEPSIZE=0.5\n";
    let one = format!("{head}_THETA = 5\n_2THETA = 10.0\n_COUNTS\n 100 400\n 0\n");
    let [x, y, variance] = scan(&one, 9);
    assert_eq!((x, y), (vec![10.0, 10.5, 11.0], vec![100.0, 400.0, 0.0]));
    assert!(variance.is_empty());

    let [_, y, variance] = scan(&one.replace("_COUNTS", "_CPS"), 9);
    assert_eq!(y, [100.0, 400.0, 0.0]);
    near(variance[0], 50.0);
    near(variance[2], 0.25);

    let pairs = "_2THETACPS\n10.0 100\n10.7 50\n";
    let [x, y, variance] = scan(&format!("{head}{pairs}"), 9);
    assert_eq!((x, y), (vec![10.0, 10.7], vec![200.0, 100.0]));
    assert!(variance.is_empty());
    let error = Data::parse(pairs, 9).unwrap_err();
    assert!(error.to_string().contains("_STEPTIME"), "{error}");

    // Three points of 2 s and two of 7 s: 4 s in the mean. 11° is in both.
    let second = "_STEPTIME = 7.0\n_START = 11.0\n_COUNTS\n 900 700\n";
    let both = format!("{one}{second}");
    let data = Data::parse(&both, 9).unwrap();
    assert_eq!(data.two_theta, [10.0, 10.5, 11.0, 11.5]);
    for (y, wanted) in data.intensity.iter().zip([200.0, 800.0, 400.0, 400.0]) {
        near(*y, wanted);
    }
    let sigma = data.sigma.unwrap();
    near(sigma[0], 20.0);
    near(sigma[2], 30.0 * 4.0 / 9.0);
    assert!(data.remarks[0].contains("4.0000 s"), "{:?}", data.remarks);

    let refusal = |text: &str| Data::parse(text, 9).unwrap_err().to_string();
    let other = both.replace("_START = 11.0", "_START = 11.0\n_DRIVE = 'THETA'");
    assert!(refusal(&other).contains("_DRIVE"));
    assert!(refusal(&both.replace("_STEPTIME = 2.0", "")).contains("_STEPTIME"));
    assert!(refusal(&one.replace("_COUNTS", "_2THETACOUNTS")).contains("3 numbers"));
    assert!(refusal(&one.replace("_COUNTS", "_PSD")).contains("_PSD"));
    assert!(refusal(head).contains("no scan"));
}

#[test]
fn a_simulation_does_not_read_the_data() {
    let text = with(SINGLE, "   0   7   2   4   1", "   2   7   2   4   1");
    let input = Input {
        data: Some(Data {
            two_theta: vec![20.0, 100.0],
            intensity: vec![5.0, 9.0],
            ..Data::default()
        }),
        ..Input::default()
    };
    let done = supplied(&text, &input, &Options::default()).ok().unwrap();
    assert!(done.conversion.notes.iter().any(|note| note.item == "Job"));
    assert!(done.file("data.xye").lines().count() > 4000);
}

#[test]
fn the_sine_shift_of_a_pattern_is_one_number_of_all_its_phases() {
    let old = "  0.01200   21.0 -0.03000   31.0  0.00000    0.0";
    let new = "  0.01200   21.0 -0.03000   31.0 -0.02000  161.0";
    let p = project(&with(SINGLE, old, new));
    near(p.value("Cubic/shift_sin_2theta"), -0.02);
    assert!(p.is_free("Cubic/shift_sin_2theta"));
    let one = ("Cubic/shift_sin_2theta", 1.0);
    assert_eq!(p.tie("Hexagonal/shift_sin_2theta"), one);
    assert!(p.is_free("pattern/displacement"));
    assert!(p.toml.get("specimen").is_none());
}

#[test]
fn a_spline_that_swings_beyond_any_background_is_refused() {
    let rows = [30.0, 40.0, 40.0 + 1.0e-9, 60.0, 80.0, 100.0];
    let rows = rows.map(|x| (x, if x == 40.0 { 500.0 } else { 120.0 - x }, 0.0));
    let reason = refusal(&with_spline(&rows));
    assert!(reason.contains("swings too far"), "{reason}");
}
