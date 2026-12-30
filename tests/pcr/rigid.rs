use braggfit::engine::{Internal, Link};
use braggfit::pcr::{Options, Pcr, convert_with};

const BODIES: &str = include_str!("data/rigid-bodies.pcr");

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

struct Project {
    toml: toml::Table,
    cif: String,
    notes: String,
}

fn attempt(text: &str) -> Result<Project, String> {
    let pcr = Pcr::parse(text).unwrap().pcr;
    let inputs = [Default::default()];
    let conversion = convert_with(&pcr, &inputs, &Options::default())
        .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect::<String>())?;
    let file = |end: &str| {
        let mut files = conversion.files.iter();
        files
            .find(|(name, _)| name.ends_with(end))
            .unwrap()
            .1
            .clone()
    };
    let toml = file("project.toml").parse().unwrap();
    let cif = file(".cif");
    let notes = conversion.notes.iter().map(|n| format!("{n}\n")).collect();
    Ok(Project { toml, cif, notes })
}

fn refusal(text: &str) -> String {
    match attempt(text) {
        Ok(_) => panic!("converted"),
        Err(reasons) => reasons,
    }
}

type Vector = [f64; 3];

impl Project {
    fn entry(&self, name: &str) -> &toml::Value {
        let name = format!("Molecules/{name}");
        let parameters = &self.toml["parameters"];
        parameters.get(&name).unwrap_or_else(|| panic!("no {name}"))
    }

    /// The first line of the atom has its place, the second its tensor.
    fn numbers(&self, label: &str, nth: usize) -> Vec<f64> {
        let lines = self.cif.lines().map(str::split_whitespace);
        let mut lines = lines.filter(|words| words.clone().next() == Some(label));
        let words = lines.nth(nth).unwrap().skip(1);
        words.filter_map(|w| w.parse().ok()).collect()
    }

    /// In Å, with x along a and y along b.
    fn place(&self, label: &str) -> Vector {
        let at = self.numbers(label, 0);
        let (s, c) = 107.0_f64.to_radians().sin_cos();
        [7.1 * at[0] + 8.2 * at[2] * c, 6.3 * at[1], 8.2 * at[2] * s]
    }

    fn between(&self, a: &str, b: &str) -> Vector {
        let (a, b) = (self.place(a), self.place(b));
        std::array::from_fn(|i| b[i] - a[i])
    }

    fn distance(&self, a: &str, b: &str) -> f64 {
        length(self.between(a, b))
    }

    /// At `b`, in degrees.
    fn angle(&self, a: &str, b: &str, c: &str) -> f64 {
        angle(self.between(b, a), self.between(b, c))
    }
}

fn dot(a: Vector, b: Vector) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn length(a: Vector) -> f64 {
    dot(a, a).sqrt()
}

fn angle(a: Vector, b: Vector) -> f64 {
    (dot(a, b) / (length(a) * length(b))).acos().to_degrees()
}

#[track_caller]
fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1.0e-6, "{a} for {b}");
}

#[test]
fn printing_loses_nothing() {
    let read = |text: &str| Pcr::parse(text).unwrap().pcr;
    let pcr = read(BODIES);
    assert_eq!(read(&pcr.to_string()), pcr);
}

#[test]
fn atoms_stand_where_the_internal_coordinates_put_them() {
    let p = attempt(BODIES).unwrap();
    near(p.distance("Ma1", "Ma2"), 1.25);
    near(p.distance("Ma1", "Ma3"), 1.35);
    near(p.angle("Ma2", "Ma1", "Ma3"), 2.1_f64.to_degrees());
    let main = p.between("Ma1", "Ma2");
    near(angle(main, [0.0, 0.0, 1.0]), 0.7_f64.to_degrees());
    near(main[1].atan2(main[0]), 0.4);
}

#[test]
fn a_free_centre_near_a_fraction_stays() {
    let text = with(
        BODIES,
        "0.21000  0.34000  0.12000",
        "0.50002  0.34000  0.12000",
    );
    let project = attempt(&text).unwrap().toml;
    let centre = project["body"][0]["centre"].as_array().unwrap();
    near(centre[0].as_float().unwrap(), 0.50002);
}

#[test]
fn a_satellite_turns_about_the_line_to_its_centre() {
    let p = attempt(BODIES).unwrap();
    for label in ["Hs1", "Hs2"] {
        near(p.distance("Ma3", label), 1.0);
        near(p.angle("Ma2", "Ma3", label), 120.0);
    }
    near(p.distance("Hs1", "Hs2"), 3.0_f64.sqrt());
    // Without a second atom the line comes from the centre of the main body.
    near(p.distance("Ma2", "Hc1"), 0.9);
    near(p.angle("Ma1", "Ma2", "Hc1"), 180.0 - 1.1_f64.to_degrees());
}

/// The atoms of the axis have their numbers in the phase.
#[test]
fn an_atom_before_the_body_moves_the_numbers_of_its_axis() {
    let free = "S       S       0.95000  0.62000  0.05000  0.90000  1.00000    0   0   0    0
                  0.00   161.00     0.00     0.00     0.00\n";
    let text = with(BODIES, free, "").replacen("Ma1 ", &format!("{free}Ma1 "), 1);
    let refused = attempt(&text).err().unwrap();
    assert!(
        refused.contains("P16: a satellite needs two places"),
        "{refused}"
    );
    let text = with(&text, "15.00000  3.02000", "15.00000  4.03000");
    let text = with(&text, "0.00000  2.00000    0", "0.00000  3.00000    0");
    let p = attempt(&text).unwrap();
    near(p.distance("Ma3", "Hs1"), 1.0);
    near(p.angle("Ma2", "Ma3", "Hs1"), 120.0);
    near(p.distance("Ma2", "Hc1"), 0.9);
}

#[test]
fn a_second_body_does_not_move_with_the_first() {
    let given = "1.00000  1.00000 30.00000 50.00000";
    let p = attempt(&with(BODIES, given, "1.00000  5.00000 30.00000 50.00000")).unwrap();
    let bodies = p.toml["body"].as_array().unwrap();
    let moving = bodies.iter().filter(|body| body.get("tls").is_some());
    assert_eq!(moving.count(), 1);
    assert!(p.notes.contains("gives the TLS to the first"));
}

#[test]
fn torsion_of_a_z_matrix() {
    let p = attempt(BODIES).unwrap();
    near(p.distance("Zm3", "Zm4"), 1.1);
    near(p.angle("Zm2", "Zm3", "Zm4"), 105.0);
    let axis = p.between("Zm3", "Zm2");
    let (near_side, far_side) = (p.between("Zm3", "Zm4"), p.between("Zm2", "Zm1"));
    let (a, b) = (cross(axis, near_side), cross(axis, far_side));
    near(angle(a, b), 50.0);
    assert!(dot(cross(a, b), axis) < 0.0);
}

#[test]
fn codewords_of_a_body() {
    let p = attempt(BODIES).unwrap();
    for name in [
        "theta", "phi", "x", "y", "z", "chi", "t11", "t12", "l11", "s12",
    ] {
        assert!(
            p.entry(&format!("Ma/{name}")).get("refine").is_some(),
            "{name}"
        );
    }
    for name in [
        "Ma/Ma2/distance",
        "Ma/Ma3/angle",
        "Ma/Ma3/torsion",
        "S/y",
        "Zm1/uiso",
    ] {
        assert!(p.entry(name).get("refine").is_some(), "{name}");
    }
    for name in ["distance", "angle"] {
        let entry = p.entry(&format!("Ma/Hs2/{name}"));
        let master = format!("{{Molecules/Ma/Hs1/{name}}}");
        assert_eq!(entry["tie"].as_str(), Some(master.as_str()));
    }
}

#[test]
fn tensors_of_a_body_are_in_degrees_and_the_order_of_the_engine() {
    let p = attempt(BODIES).unwrap();
    let body = &p.toml["body"][0];
    let of = |name: &str| -> Vec<f64> {
        let values = body["tls"][name].as_array().unwrap();
        values.iter().map(|v| v.as_float().unwrap()).collect()
    };
    let degree = 1.0_f64.to_degrees();
    let all = |values: Vec<f64>, expected: &[f64], unit: f64| {
        assert_eq!(values.len(), expected.len());
        for (a, b) in values.iter().zip(expected) {
            near(*a, b * unit);
        }
    };
    all(of("t"), &[0.02, 0.025, 0.03, 0.001, -0.003, 0.002], 1.0);
    let l = [0.01, 0.015, 0.02, -0.003, 0.001, 0.002];
    all(of("l"), &l, degree * degree);
    let s = [
        0.002, 0.003, -0.002, 0.0015, -0.001, 0.001, 0.0025, -0.001, -0.001,
    ];
    all(of("s"), &s, degree);
    // The atom at the centre has the translation alone, along the axes of the cell.
    let tensor = p.numbers("Ma1", 1);
    near(tensor[1], 0.025);
    near(tensor[2], 0.03);
}

#[test]
fn a_displacement_beside_the_tensors_is_added_to_them() {
    let atom = |name: &str, b: &str| {
        format!("{name}     O       0.00000  0.00000  0.00000  {b}  1.00000    0   0   0    0\n")
    };
    let codes = "                  0.00     0.00     0.00     0.00     0.00\n";
    let refined = codes.replacen("0.00     0.00\n", "171.00     0.00\n", 1);
    let text = with(
        BODIES,
        &(atom("Ma2", "0.00000") + codes),
        &(atom("Ma2", "0.80000") + &refined),
    );
    let (plain, p) = (attempt(BODIES).unwrap(), attempt(&text).unwrap());
    let u = 0.8 / (8.0 * std::f64::consts::PI.powi(2));
    let alone = p.toml["body"][0]["tls"]["uiso"].as_table().unwrap();
    assert_eq!(alone.len(), 1);
    near(alone["Ma2"].as_float().unwrap(), u);
    let entry = p.entry("Ma/Ma2/uiso");
    assert!(entry.get("tie").is_some() || entry.get("refine").is_some());
    let (before, after) = (plain.numbers("Ma2", 1), p.numbers("Ma2", 1));
    near(after[1] - before[1], u);
}

#[test]
fn bodies_that_cannot_be_converted() {
    let text = with(
        BODIES,
        "  1.00000  1.00000 30.00000",
        "  1.00000  3.00000 30.00000",
    );
    assert!(refusal(&text).contains("from fractional coordinates"));
    let text = with(BODIES, "15.00000  3.02000", "15.00000  3.03000");
    assert!(refusal(&text).contains("P16"));
    let text = with(BODIES, "1.00000    3   2   1", "1.00000    3   2   4");
    assert!(refusal(&text).contains("two or three earlier ones"));
}

#[test]
fn radians_with_five_decimals_are_the_angle_they_round() {
    let head = "-5.00000  0.70000  0.40000    0";
    let text = with(BODIES, head, "-5.00000  1.57080 -0.78540    0");
    let text = with(
        &text,
        "1.35000  2.10000  0.50000",
        "1.35000  2.18628  0.50000",
    );
    let p = attempt(&text).unwrap();
    let near = |name: &str, degrees: f64| {
        let value = p.entry(name)["value"].as_float().unwrap();
        assert!((value - degrees).abs() < 1e-9, "{name} {value}");
    };
    near("Ma/theta", 90.0);
    near("Ma/phi", -45.0);
    let diagonal = (1.0 / 3.0_f64.sqrt()).acos().to_degrees();
    near("Ma/Ma3/angle", 180.0 - diagonal);
}

#[test]
fn a_marker_scatters_nothing() {
    let atom = "Zm1     C       0.00000  0.00000  0.00000  1.00000  1.00000";
    let p = attempt(&with(BODIES, atom, &atom.replace(" C ", "ZE "))).unwrap();
    let plain = attempt(BODIES).unwrap();
    let line = |p: &Project| {
        let mut lines = p.cif.lines().filter(|line| line.starts_with("Zm1 "));
        lines.next().unwrap().to_owned()
    };
    assert_ne!(line(&p), line(&plain));
    assert_eq!(p.numbers("Zm1", 0)[..3], plain.numbers("Zm1", 0)[..3]);
    assert_eq!(p.entry("Zm1/occ")["value"].as_float(), Some(0.0));
    assert_eq!(p.toml["phase"], plain.toml["phase"]);
}

/// The places that the Z-matrix gives, with the values that are parameters in place.
fn drawn(p: &Project, changes: &[(&str, f64)]) -> Vec<(String, Vector)> {
    let body = &p.toml["body"][0];
    let labels: Vec<&str> = (body["atoms"].as_array().unwrap().iter())
        .map(|label| label.as_str().unwrap())
        .collect();
    let links = body["z_matrix"].as_array().unwrap().iter().enumerate();
    let links = links.map(|(i, line)| {
        let name = match labels[i] {
            "" => i.to_string(),
            label => label.to_owned(),
        };
        let value = |item: &str| {
            let name = format!("{name}/{item}");
            let change = changes.iter().find(|(changed, _)| *changed == name);
            change.map_or_else(|| line[item].as_float().unwrap(), |(_, value)| *value)
        };
        let to = |k: usize| line["to"][k].as_integer().unwrap() as usize;
        match i {
            0 => Link::First,
            1 => Link::Second {
                distance: value("distance"),
            },
            2 => Link::Third {
                distance: value("distance"),
                to: to(0),
                angle: value("angle"),
            },
            _ => Link::Further {
                distance: value("distance"),
                angle: value("angle"),
                torsion: value("torsion"),
                to: [to(0), to(1), to(2)],
            },
        }
    });
    let places = Internal::ZMatrix(links.collect()).cartesian().unwrap();
    let placed = labels.iter().map(|label| label.to_string()).zip(places);
    placed.filter(|(label, _)| !label.is_empty()).collect()
}

/// Whether the Z-matrix has the shape that the places in the crystal have.
#[track_caller]
fn has_the_shape(places: &[(String, Vector)], p: &Project) {
    let minus = |a: Vector, b: Vector| std::array::from_fn(|k| b[k] - a[k]);
    for (a, x) in places {
        for (b, y) in places {
            near(length(minus(*x, *y)), p.distance(a, b));
        }
    }
    let at = |name: &str| places.iter().find(|(label, _)| label == name).unwrap().1;
    let hand = |x: Vector, y: Vector, z: Vector| dot(cross(x, y), z);
    let names = ["Ma2", "Ma3", "Hs1", "Hs2", "Hc1"];
    for k in 0..3 {
        let [a, b, c] = [names[k], names[k + 1], names[k + 2]];
        let own = hand(
            minus(at("Ma1"), at(a)),
            minus(at("Ma1"), at(b)),
            minus(at("Ma1"), at(c)),
        );
        near(
            own,
            hand(
                p.between("Ma1", a),
                p.between("Ma1", b),
                p.between("Ma1", c),
            ),
        );
    }
}

const SATELLITE: &str =
    "0.90000  1.10000  0.70000  0.00000  0.00000  0.00000  0.00000  2.00000    0    0
         0.00     0.00     0.00";

/// With numbers left for more parameters.
fn coded() -> String {
    let count = "      21    !Number";
    with(BODIES, count, "      24    !Number")
}

#[test]
fn a_cartesian_coordinate_in_a_satellite_is_refined() {
    let place = |x: f64, y: f64, z: f64| {
        let new = format!(
            "{x:7.5} {y:8.5} {z:8.5}  0.00000  0.00000  0.00000 25.00000  2.00000    0    1
       221.00   231.00   241.00"
        );
        attempt(&with(&coded(), SATELLITE, &new)).unwrap()
    };
    let (p, moved) = (place(0.3, -0.4, 0.8), place(-0.2, 0.5, -0.6));
    has_the_shape(&drawn(&p, &[]), &p);
    let free: Vec<&str> = (p.toml["parameters"].as_table().unwrap().keys())
        .filter_map(|name| name.strip_prefix("Molecules/Ma/"))
        .filter(|name| name.ends_with("distance") && !name.starts_with("Hs"))
        .collect();
    let value = |name: &str| {
        moved.entry(&format!("Ma/{name}"))["value"]
            .as_float()
            .unwrap()
    };
    let changes: Vec<_> = free.iter().map(|name| (*name, value(name))).collect();
    assert_eq!(changes.len(), 4, "{free:?}");
    has_the_shape(&drawn(&p, &changes), &moved);
}

#[test]
fn an_angle_beside_the_turn_of_its_satellite_is_refined() {
    let old = "       101.00   111.00     0.00     0.00     0.00     0.00   121.00";
    let text = with(
        BODIES,
        old,
        &old.replace(
            "  0.00     0.00     0.00     0.00",
            "231.00     0.00     0.00     0.00",
        ),
    );
    let p = attempt(&text).unwrap();
    has_the_shape(&drawn(&p, &[]), &p);
    let moved = with(
        &text,
        "20.00000  0.00000  0.00000  0.00000 15.00000",
        "50.00000  0.00000  0.00000  0.00000 40.00000",
    );
    let moved = attempt(&moved).unwrap();
    let names = p.toml["parameters"].as_table().unwrap().keys();
    let names: Vec<&str> = (names.filter_map(|name| name.strip_prefix("Molecules/Ma/")))
        .filter(|name| name.ends_with("/torsion") && !name.starts_with("Ma3"))
        .collect();
    assert_eq!(names.len(), 2, "{names:?}");
    assert!(names.contains(&"Hs1/torsion"));
    let value = |name: &str| {
        moved.entry(&format!("Ma/{name}"))["value"]
            .as_float()
            .unwrap()
    };
    let changes: Vec<_> = names.iter().map(|name| (*name, value(name))).collect();
    has_the_shape(&drawn(&p, &changes), &moved);
}

#[test]
fn a_cartesian_coordinate_in_a_body_with_satellites_is_refined() {
    let place = |x: f64, y: f64, z: f64| {
        let text = with(
            BODIES,
            "0.12000  0.30000  0.00000    0    0",
            "0.12000  0.30000  0.00000    1    1",
        );
        let text = with(
            &text,
            "1.25000  0.00000  0.00000\n        71.00     0.00     0.00",
            "0.00000  0.00000  1.25000\n         0.00     0.00    71.00",
        );
        let text = with(
            &text,
            "1.35000  2.10000  0.50000\n         0.00    81.00    91.00",
            &format!("{x:.5} {y:.5} {z:.5}\n       101.00    81.00    91.00"),
        );
        attempt(&text).unwrap()
    };
    let (p, moved) = (place(1.1, 0.6, -0.7), place(-0.9, -0.8, 0.4));
    has_the_shape(&drawn(&p, &[]), &p);
    let names = p.toml["parameters"].as_table().unwrap().keys();
    let names: Vec<&str> = (names.filter_map(|name| name.strip_prefix("Molecules/Ma/")))
        .filter(|name| name.ends_with("/distance") && !name.starts_with("Hs"))
        .collect();
    assert_eq!(names.len(), 4, "{names:?}");
    let value = |name: &str| {
        moved.entry(&format!("Ma/{name}"))["value"]
            .as_float()
            .unwrap()
    };
    let changes: Vec<_> = names.iter().map(|name| (*name, value(name))).collect();
    let moved_places = drawn(&p, &changes);
    let of = |label: &str| moved_places.iter().find(|(l, _)| l == label).unwrap().1;
    let gap: Vector = std::array::from_fn(|k| of("Ma3")[k] - of("Ma2")[k]);
    near(length(gap), moved.distance("Ma2", "Ma3"));
    near(length(of("Ma3")), moved.distance("Ma1", "Ma3"));
}

#[test]
fn x_and_y_with_one_number_are_one_distance() {
    let place = |x: f64| {
        let y = -2.0 * x;
        let new = format!(
            "{x:7.5} {y:8.5}  0.80000  0.00000  0.00000  0.00000 25.00000  2.00000    0    1
       220.50  -221.00     0.00"
        );
        attempt(&with(&coded(), SATELLITE, &new)).unwrap()
    };
    let (p, moved) = (place(-0.3), place(-0.5));
    has_the_shape(&drawn(&p, &[]), &p);
    assert!(p.entry("Ma/Hc1/distance").get("refine").is_some());
    let value = moved.entry("Ma/Hc1/distance")["value"].as_float().unwrap();
    has_the_shape(&drawn(&p, &[("Hc1/distance", value)]), &moved);
}

/// From an atom so far away all others are seen along one line.
#[test]
fn a_satellite_needs_atoms_off_its_axis() {
    let text = with(BODIES, "1.35000  2.10000", "99999.0  2.10000");
    let reason = refusal(&with(&text, "15.00000  3.02000", "15.00000  2.03000"));
    assert!(
        reason.contains("so near the axis of its satellite"),
        "{reason}"
    );
}
