//! Atoms under some of the operators of the group.

use std::collections::BTreeSet;

use braggfit::pcr::{Input, Options, Pcr, convert_with};

const FILE: &str = include_str!("data/two-phases.pcr");
/// The atoms of the second phase, on special positions of P 63 m c.
const ATOMS: &str = "\
Zn      ZN      0.33333  0.66667  0.00000  0.50000   0.16667   0   0   0    0
                  0.00     0.00     0.00   121.00     0.00
O       O       0.33333  0.66667  0.38200  0.70000   0.16667   0   0   0    0
                  0.00     0.00   131.00     0.00     0.00
";
const FIXED: &str = "    0.00     0.00     0.00     0.00     0.00\n";

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

struct Project {
    toml: toml::Table,
    cif: String,
    notes: String,
}

/// `count` atoms instead of those of the second phase.
fn file(count: usize, atoms: &str) -> String {
    let text = with(FILE, ATOMS, atoms);
    let text = with(
        &text,
        "   2   0   0 0.0",
        &format!("   {count}   0   0 0.0"),
    );
    let text = with(
        &text,
        "   0   0   1   0   0   0   0   1\n",
        "   0   0   0   0   0   0   0   1\n",
    );
    let limits = text.find("! Limits for").unwrap();
    let range = text.find("!  2Th1/TOF1").unwrap();
    format!("{}{}", &text[..limits], &text[range..])
}

fn converted(text: &str) -> Result<Project, String> {
    let pcr = Pcr::parse(text).map_err(|e| e.to_string())?.pcr;
    let conversion =
        convert_with(&pcr, &[Input::default()], &Options::default()).map_err(|issues| {
            let lines: Vec<String> = issues.iter().map(ToString::to_string).collect();
            lines.join("\n")
        })?;
    let of = |end: &str| {
        let mut files = conversion.files.iter();
        files
            .find(|(name, _)| name.ends_with(end))
            .unwrap()
            .1
            .clone()
    };
    let notes: Vec<String> = conversion.notes.iter().map(ToString::to_string).collect();
    Ok(Project {
        toml: of(".toml").parse().unwrap(),
        cif: of("Hexagonal.cif"),
        notes: notes.join("\n"),
    })
}

impl Project {
    fn of(text: &str) -> Self {
        converted(text).unwrap_or_else(|error| panic!("{error}"))
    }

    fn entry(&self, name: &str) -> &toml::Value {
        let parameters = &self.toml["parameters"];
        (parameters.get(name)).unwrap_or_else(|| panic!("no {name}"))
    }

    fn value(&self, name: &str) -> f64 {
        self.entry(name)["value"].as_float().unwrap()
    }

    /// The labels, coordinates and occupancies of the atoms.
    fn atoms(&self) -> Vec<(String, [f64; 4])> {
        let lines = self
            .cif
            .lines()
            .map(|line| line.split(' ').collect::<Vec<_>>());
        lines
            .filter(|items| items.len() == 7 && items[1].parse::<f64>().is_err())
            .map(|items| {
                let values = [2, 3, 4, 5].map(|i| items[i].parse().unwrap());
                (items[0].to_owned(), values)
            })
            .collect()
    }

    /// The value of a parameter; a coordinate that nothing refines stands with the atoms alone.
    fn of_atom(&self, name: &str) -> f64 {
        let parameters = self.toml["parameters"].as_table().unwrap();
        let (atom, value) = name.rsplit_once('/').unwrap();
        let axis = ["x", "y", "z"].iter().position(|axis| *axis == value);
        let Some(axis) = axis.filter(|_| !parameters.contains_key(name)) else {
            return self.value(name);
        };
        let label = atom.rsplit('/').next().unwrap();
        let atoms = self.atoms();
        atoms.iter().find(|(own, _)| own == label).unwrap().1[axis]
    }

    /// The names that a formula gives, with what it makes of the values of `other`.
    fn formulas(&self, other: &Self) -> Vec<(String, f64)> {
        let mut found = Vec::new();
        for (name, entry) in self.toml["parameters"].as_table().unwrap() {
            let Some(formula) = entry.get("tie").and_then(|tie| tie.as_str()) else {
                continue;
            };
            if formula.starts_with('{') {
                continue;
            }
            let value: f64 = (formula.split(" + "))
                .map(|term| match term.split_once(" * ") {
                    Some((factor, source)) => {
                        let source = source.trim_matches(['{', '}']);
                        factor.parse::<f64>().unwrap() * other.of_atom(source)
                    }
                    None => term.parse().unwrap(),
                })
                .sum();
            found.push((name.clone(), value));
        }
        found
    }
}

/// One general atom under the six operators of P 63, with a tensor, beside one that has the
/// identity alone.
const GENERAL: &str = "\
Zn      ZN      0.33333  0.66667  0.00000  0.50000   0.16667   0   0   0    0
                  0.00     0.00     0.00     0.00     0.00
O       O       0.10000  0.23000  0.38200  0.00000   1.00000   1   6   2    0
                121.00   161.00   131.00     0.00   -51.00
  0.02000  0.01500  0.00700  0.00800  0.00200  0.00100
   -51.00    51.00     0.00   121.00   -51.00   161.00
O2      O       0.40000  0.21000  0.18200  0.70000   0.50000   1   1   0    0
                  0.00     0.00     0.00     0.00     0.00
";

#[test]
fn images_that_the_shared_operators_do_not_give_follow_the_first_atom() {
    let text = file(3, GENERAL);
    let start = Project::of(&text);
    let labels: Vec<String> = start.atoms().into_iter().map(|(label, _)| label).collect();
    assert_eq!(labels.iter().filter(|l| l.starts_with("O_")).count(), 5);
    assert_eq!(labels.iter().filter(|l| l.starts_with("Zn")).count(), 2);
    assert_eq!(labels.iter().filter(|l| *l == "O2").count(), 1);
    assert!(start.notes.contains("O is under 6 of the 12 operators"));
    assert!(start.notes.contains("has 1 of the 12 operators"));

    let text = with(
        &text,
        "0.10000  0.23000  0.38200",
        "0.11000  0.25000  0.38100",
    );
    let text = with(
        &text,
        "0.00000   1.00000   1   6",
        "0.00000   0.80000   1   6",
    );
    let text = with(
        &text,
        "0.02000  0.01500  0.00700  0.00800  0.00200  0.00100",
        "0.02100  0.01700  0.00800  0.00700  0.00100  0.00150",
    );
    let text = with(
        &text,
        "0.33333  0.66667  0.00000  0.50000",
        "0.33333  0.66667  0.00000  0.60000",
    );
    let moved = Project::of(&text);
    let formulas = start.formulas(&moved);
    let names: BTreeSet<&str> = formulas.iter().map(|(name, _)| name.as_str()).collect();
    for i in 2..=6 {
        for value in [
            "x", "y", "z", "occ", "u11", "u22", "u33", "u23", "u13", "u12",
        ] {
            assert!(
                names.contains(format!("Hexagonal/O_{i}/{value}").as_str()),
                "{i} {value}"
            );
        }
    }
    assert!(names.contains("Hexagonal/Zn_2/uiso") && names.contains("Hexagonal/Zn_2/occ"));
    for (name, value) in &formulas {
        let own = moved.value(name);
        assert!((value - own).abs() < 1.0e-9, "{name}: {value} for {own}");
    }
}

#[test]
fn edges_and_angles_that_were_equal_stay_equal() {
    let text = file(3, GENERAL);
    let longer = with(
        &text,
        "3.250000   3.250000   5.207000",
        "3.270000   3.270000   5.207000",
    );
    let one = "O2      O       0.40000  0.21000  0.18200  0.70000   0.50000   1   1   0    0\n";
    let axes = |edge: &str, angle: &str| {
        let text = with(
            &file(1, &format!("{one}{FIXED}")),
            "P 63 m c",
            "R 3:R\n! Nsym Cen Laue MagMat\n   3   1   7   0\nSYMM x,y,z\nSYMM z,x,y\nSYMM y,z,x",
        );
        let text = with(
            &text,
            "   1   0   0 0.0 0.0 1.0   0   0   0",
            "   1   0   0 0.0 0.0 1.0   0   0   1",
        );
        let text = with(
            &text,
            "3.250000   3.250000   5.207000  90.000000  90.000000 120.000000",
            &format!("{edge}   {edge}   {edge}  {angle}  {angle}  {angle}"),
        );
        with(
            &text,
            "  141.00000  141.00000  151.00000    0.00000    0.00000  141.00000",
            "  141.00000  141.00000  141.00000  151.00000  151.00000  151.00000",
        )
    };
    let rhombohedral = [axes("5.100000", "57.000000"), axes("5.150000", "58.000000")];
    let cases: [([String; 2], &[&str]); 2] = [
        ([text, longer], &["b"]),
        (rhombohedral, &["b", "c", "beta", "gamma"]),
    ];
    for ([start, moved], names) in cases {
        let [start, moved] = [start, moved].map(|text| Project::of(&text));
        let formulas = start.formulas(&moved);
        for name in names {
            let name = format!("Hexagonal/{name}");
            let found = formulas.iter().find(|(n, _)| *n == name);
            let (_, value) = found.unwrap_or_else(|| panic!("{name}"));
            let own = moved.value(&name);
            assert!((value - own).abs() < 1.0e-9, "{name}: {value} for {own}");
        }
    }
}

#[test]
fn images_at_one_place_are_one_atom() {
    let special = "O       O       0.33333  0.66667  0.38200  0.70000   0.50000   1   2   0    0\n";
    let single = "O2      O       0.10000  0.20000  0.18200  0.70000   0.50000   1   1   0    0\n";
    let made = Project::of(&file(2, &format!("{special}{FIXED}{single}{FIXED}")));
    let atoms = made.atoms();
    assert_eq!(atoms.len(), 2, "{atoms:?}");
    let ratio = atoms[0].1[3] / atoms[1].1[3];
    assert!((ratio - 2.0).abs() < 1.0e-9, "{ratio}");
}

#[test]
fn an_atom_without_an_operator_scatters_nothing() {
    let text = file(3, GENERAL).replace("0.50000   1   1   0", "0.50000   3   2   0");
    let made = Project::of(&text);
    assert_eq!(made.value("Hexagonal/O2/occ"), 0.0);
    assert!(
        made.notes.contains("no operator from 3 to 2"),
        "{}",
        made.notes
    );
}

#[test]
fn what_cannot_be_written_out_is_refused() {
    let text = file(3, GENERAL);
    let reason = |text: &str| converted(text).err().unwrap();
    let beyond = with(&text, "1.00000   1   6   2", "1.00000   1  13   2");
    assert!(reason(&beyond).contains("1 13 of 12 operators"));

    let size = "0.040000     0.000000     0.000000       0\n        71.00         0.00";
    let place = text.rfind(size).unwrap();
    let mut platelets = text.clone();
    let model = place + size.find("0\n").unwrap();
    platelets.replace_range(model..=model, "1");
    let reason = reason(&platelets);
    assert!(reason.contains("depend on hkl"), "{reason}");
}
