//! Jbt 7 and -7, made up on the cell of a hexagonal phase.

use std::f64::consts::{PI, TAU};

use braggfit::pcr::{At, Conversion, Input, Layout, Number, Options, Pcr, convert_with};

const MADE_UP: &str = include_str!("data/magnetic.pcr");
const TABLE: &str = r#"{
    "Fe3+": {"j0": [0.4, 12.0, 0.6, 5.0, 0.0, 1.0, 0.0], "j2": [1.0, 15.0, 0.5, 6.0, 0.0, 1.0, 0.0]}
}"#;

const THREEFOLD: &str = "generators -y,x-y,z,t+1/3,+1\n";
const INVERSION: &str = "generators -x,-y,-z,-t,1\n";
/// Turning by a third from a cell to the next along c, 3 μB: cosine along a, sine across it.
const TURNING: [&str; 2] = [
    "Mcos-Msin-1: 3.0 0.0 0.0 1.7320508 3.4641016 0.0 <- cos and sin\n 41.0 0.0 0.0 0.0 0.0 0.0\n",
    "Mcos-Msin-1: 3.0 0.0 90.0 3.0 90.0 90.0\n 41.0 0.0 0.0 41.0 0.0 0.0\n",
];

struct Phase {
    jbt: i32,
    symbol: &'static str,
    generators: &'static str,
    harmonics: &'static [&'static str],
    /// Lines of the wave vectors after the first.
    further: &'static str,
    limit: f64,
    size_model: &'static str,
    /// LorSiz.
    long: f64,
    atoms: String,
}

impl Default for Phase {
    fn default() -> Self {
        Self {
            jbt: 7,
            symbol: "P3(0,0,g)t",
            generators: THREEFOLD,
            harmonics: &["1"],
            further: "",
            limit: 1.0,
            size_model: "0",
            long: 0.0,
            atoms: atom([0.0; 3], "1.5 41.0", &[]),
        }
    }
}

/// `mean` is `Mz code`.
fn atom(x: [f64; 3], mean: &str, waves: &[&str]) -> String {
    let (mean, code) = mean.split_once(' ').unwrap();
    format!(
        "Fe MFE3 {} {} {} {} 0.3 1.0 1 0 # comment\n 0.0 0.0 0.0 0.0 0.0\n\
         MagM0-Moment: 0.0 0.0 {mean}\n 0.0 0.0 {code}\n{}",
        waves.len(),
        x[0],
        x[1],
        x[2],
        waves.concat()
    )
}

impl Phase {
    fn text(&self) -> String {
        let start = MADE_UP.find("\nMoments\n").unwrap();
        let from = MADE_UP[start..].find("0.4000000E-01").unwrap() + start - 1;
        let to = MADE_UP[from..].find("! Propagation").unwrap() + from;
        let rest = &MADE_UP[to..];
        let vector = rest.find("   0.5000000 ").unwrap();
        let after = rest[vector..].match_indices('\n').nth(1).unwrap().0 + vector + 1;
        let profile = (MADE_UP[from..to])
            .replace("90.000000 102.000000  90.000000", "90.0 90.0 120.0")
            .replace("5.200000   7.400000", "5.200000   5.200000");
        let mut lines: Vec<String> = profile.lines().map(String::from).collect();
        lines[2] = format!(
            "0.04 -0.03 0.05 0.05 0.04 0.0 {} {}",
            self.long, self.size_model
        );
        let harmonics: String = self.harmonics.iter().map(|n| format!(" {n}\n")).collect();
        let broadening = match self.size_model {
            "8" if self.harmonics.len() > 1 => " 3.5\n 51.0\n",
            _ => "",
        };
        let text = format!(
            "{}\nMoments\n {} 0 0 0.0 0.0 1.0 {} -1 2 0 0 0.000 {} 7 0\n{} <--group\n{}\
             N_qc {}\nQ_coeff\n{harmonics}{}{}\n\
             0.0 0.0 0.31 1 {} <-- vector\n 0.0 0.0 31.0\n{}{broadening}{}",
            &MADE_UP[..start],
            self.atoms.matches('#').count(),
            self.jbt,
            1 + self.further.lines().count() / 2,
            self.symbol,
            self.generators,
            self.harmonics.len(),
            self.atoms,
            lines.join("\n"),
            self.limit,
            self.further,
            &rest[after..]
        );
        text.replace("       4    !Number", "       5    !Number")
    }

    fn convert(&self) -> Result<toml::Table, String> {
        let made = self.conversion()?;
        Ok(made.files[0].1.parse().unwrap())
    }

    fn conversion(&self) -> Result<Conversion, String> {
        let pcr = Pcr::parse(&self.text()).map_err(|e| e.to_string())?.pcr;
        let input = Input {
            magnetic_form_factors: Some(TABLE.to_owned()),
            ..Input::default()
        };
        convert_with(&pcr, &[input], &Options::default())
            .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect())
    }

    fn project(&self) -> toml::Table {
        self.convert().unwrap_or_else(|reasons| panic!("{reasons}"))
    }

    fn refusal(&self) -> String {
        self.convert().expect_err("converted")
    }
}

fn modulated(project: &toml::Table) -> &toml::Value {
    &project["phase"].as_array().unwrap()[1]["modulated"]
}

fn numbers(value: &toml::Value) -> Vec<f64> {
    let each = value.as_array().unwrap().iter();
    each.map(|v| v.as_float().unwrap()).collect()
}

fn near(a: &[f64], b: &[f64]) {
    let differ = a.iter().zip(b).any(|(a, b)| (a - b).abs() > 1.0e-5);
    assert!(!differ && a.len() == b.len(), "{a:?} for {b:?}");
}

/// Names of the free parameters of the magnetic phase, without scale and profile.
fn free(project: &toml::Table) -> Vec<String> {
    let all = project["parameters"].as_table().unwrap();
    let own = |name: &&String| name.starts_with("Moments/Fe/") || name.starts_with("Moments/k");
    let moves = |name: &&String| {
        let entry = &all[name.as_str()];
        entry.get("tie").is_some() || entry.get("refine").and_then(|r| r.as_bool()) == Some(true)
    };
    all.keys().filter(own).filter(moves).cloned().collect()
}

#[test]
fn printing_loses_nothing() {
    let long = "Transform to standard: a1,a2,a3,a4;0,0,0,0\nParent Space Group: P 3\n\
                Transform from Parent: a,b,c;0,0,0\n! Generators\nGenr -y,x-y,z,t+1/3,1\n\
                Genr   -x,-y,-z,-t,1\n";
    let two = "generators -y,x-y,z,t+1/3,1;  -x,-y,-z,-t,1\n";
    let third = "Mcos-Msin-2: 0.0 0.0 0.4 0.0 0.0 0.0\n 0.0 0.0 0.0 0.0 0.0 0.0\n";
    let oxygen = "O O 0 0.1 0.2 0.3 0.5 1.0 0 0 #\n 0.0 0.0 0.0 0.0 0.0\n";
    let given = [long, two].map(|generators| {
        let phase = Phase {
            generators,
            harmonics: &["1", "3"],
            size_model: "8",
            atoms: atom([0.0; 3], "1.5 41.0", &[TURNING[0], third]) + oxygen,
            ..Phase::default()
        };
        Pcr::parse(&phase.text()).unwrap().pcr
    });
    let texts = given.each_ref().map(|pcr| pcr.to_string());
    assert_eq!(texts[0], texts[1]);
    let again = Pcr::parse(&texts[0]).unwrap().pcr;
    assert_eq!(again.to_string(), texts[0]);
    let superspace = again.phases[1].superspace.as_ref().unwrap();
    assert_eq!(superspace.generators.len(), 2);
    let contribution = again.phases[1].contributions[0].as_ref().unwrap();
    assert_eq!(contribution.broadening[0].item.value.get(), 3.5);
    let moment = |i: usize| again.phases[1].atoms[i].moment.as_ref().unwrap();
    assert_eq!([moment(0), moment(1)].map(|m| m.values.len()), [15, 0]);
}

/// The site leaves a turning wave two directions, which the first two cosines stand for.
#[test]
fn mean_and_wave_of_a_threefold_axis() {
    for (jbt, wave) in [7, -7].into_iter().zip(TURNING) {
        let mean = if jbt < 0 { "0.0 0.0" } else { "1.5 51.0" };
        let project = Phase {
            jbt,
            atoms: atom([0.0; 3], mean, &[wave]),
            ..Phase::default()
        }
        .project();
        let made = modulated(&project);
        near(&numbers(&made["wave"]), &[0.0, 0.0, 0.31]);
        let operations = made["operations"].as_array().unwrap();
        assert_eq!(operations[0].as_str(), Some("-y,x-y,z,x4+1/3,+1"));
        let moment = &made["atoms"][0]["moment"];
        let first = &moment["waves"][0];
        near(&numbers(&first["cosine"]), &[3.0, 0.0, 0.0]);
        let across = 3.0 / (TAU / 6.0).sin();
        near(&numbers(&first["sine"]), &[across / 2.0, across, 0.0]);
        let mut expected = vec!["Moments/Fe/mx_c1", "Moments/Fe/mz", "Moments/kz"];
        if jbt < 0 {
            expected.remove(1);
        }
        assert_eq!(free(&project), expected);
    }
}

#[test]
fn the_harmonics_have_widths_of_their_own_in_each_pattern() {
    let phase = Phase {
        harmonics: &["1", "3"],
        size_model: "8",
        ..Phase::default()
    };
    let mut pcr = Pcr::parse(&phase.text()).unwrap().pcr;
    pcr.layout = Layout::Multi;
    pcr.patterns[0].data = Some(At {
        line: 1,
        item: "made-up.dat".into(),
    });
    pcr.patterns.push(pcr.patterns[0].clone());
    for phase in &mut pcr.phases {
        phase.contributions.push(phase.contributions[0].clone());
    }
    let second = pcr.phases[1].contributions[1].as_mut().unwrap();
    second.broadening[0].item.value = Number::new(4.5).unwrap();
    let again = Pcr::parse(&pcr.to_string()).unwrap().pcr;
    let own = again.phases[1].contributions.iter().flatten();
    let widths: Vec<f64> = own.map(|c| c.broadening[0].item.value.get()).collect();
    assert_eq!(widths, [3.5, 4.5]);

    let sized = |models: [i32; 2]| {
        let mut pcr = pcr.clone();
        let own = pcr.phases[1].contributions.iter_mut().flatten();
        for (own, model) in own.zip(models) {
            own.size_model.item = model;
            if models[1] != 8 {
                own.broadening.clear();
            }
        }
        let read = Pcr::parse(&pcr.to_string()).unwrap().pcr;
        assert_eq!(read.to_string(), pcr.to_string());
        let input = || Input {
            magnetic_form_factors: Some(TABLE.to_owned()),
            ..Input::default()
        };
        let made = convert_with(&read, &[input(), input()], &Options::default());
        let made = made.unwrap_or_else(|issues| panic!("{issues:?}"));
        let notes: String = made.notes.iter().map(|n| n.to_string()).collect();
        (made.files[0].1.parse::<toml::Table>().unwrap(), notes)
    };
    let (project, _) = sized([0, 8]);
    let own = &project["parameters"];
    assert!(own.get("p1/Moments/satellite_size3").is_none());
    assert_eq!(
        own["p2/Moments/satellite_size3"]["value"].as_float(),
        Some(4.5)
    );
    let (project, notes) = sized([8, 0]);
    let mut names = project["parameters"].as_table().unwrap().keys();
    assert!(!names.any(|name| name.contains("satellite_size")));
    assert!(notes.contains("in its last pattern too"), "{notes}");
}

#[test]
fn every_harmonic_has_its_width() {
    let given = |harmonics, size_model, long| {
        let project = Phase {
            harmonics,
            size_model,
            long,
            atoms: atom([0.0; 3], "1.5 0.0", &[TURNING[0]]),
            ..Phase::default()
        }
        .project();
        let phase = &project["phase"].as_array().unwrap()[1];
        let on = phase.get("satellite_widths").and_then(|on| on.as_bool());
        let parameter = |i: usize| {
            let own = project["parameters"].get(format!("Moments/satellite_size{i}"))?;
            let refined = own.get("refine").and_then(|r| r.as_bool()) == Some(true);
            Some((own["value"].as_float().unwrap(), refined))
        };
        (on, [parameter(1), parameter(2), parameter(3)])
    };
    let third = Some((3.5, true));
    assert_eq!(
        given(&["1", "3"], "8", 1.4),
        (Some(true), [Some((1.4, false)), None, third])
    );
    assert_eq!(
        given(&["1", "3"], "8", 0.0),
        (Some(true), [None, None, third])
    );
    assert_eq!(
        given(&["1"], "8", 1.4),
        (Some(true), [Some((1.4, false)), None, None])
    );
    assert_eq!(given(&["1"], "8", 0.0), (None, [None; 3]));
}

/// A body centring that shifts the wave by half a turn as well, on a site it moves elsewhere.
#[test]
fn a_centring_is_one_of_the_generators() {
    let notes = |phase: &Phase| {
        let made = phase.conversion().unwrap_or_else(|e| panic!("{e}"));
        let notes: Vec<String> = made.notes.iter().map(|n| n.to_string()).collect();
        (made, notes.concat())
    };
    let centred = Phase {
        symbol: "R3(0,0,g)t",
        generators: "generators -y,x-y,z,t+1/3,+1;  x+2/3,y+1/3,z+1/3,t+1/2,+1\n",
        ..Phase::default()
    };
    let (made, said) = notes(&centred);
    assert!(!said.contains("no centring"), "{said}");
    let project: toml::Table = made.files[0].1.parse().unwrap();
    let operations = modulated(&project)["operations"].as_array().unwrap();
    let written = operations
        .iter()
        .any(|o| o.as_str() == Some("x+2/3,y+1/3,z+1/3,x4+1/2,+1"));
    assert!(written, "{operations:?}");
    let generators = |project: &toml::Table| {
        let phase = &project["phase"].as_array().unwrap()[1];
        phase["symmetry"].as_array().unwrap().len()
    };
    assert_eq!(generators(&project), 2);
    let by_name = Phase {
        symbol: "R3(0,0,g)t",
        ..Phase::default()
    };
    let (made, said) = notes(&by_name);
    assert!(said.contains("no centring"), "{said}");
    let project: toml::Table = made.files[0].1.parse().unwrap();
    assert_eq!(generators(&project), 1);
}

/// N_type 2 and 3 carry a tensor after the moment.
#[test]
fn tensors_of_atoms_in_superspace() {
    let tensor = "Beta_0(i,j): 0.02 0.02 0.01 0.01 0.0 0.0\n 0.0 0.0 0.0 0.0 0.0 0.0\n";
    let iron = atom([0.0; 3], "1.5 41.0", &[TURNING[0]]).replace("1.0 1 0 #", "1.0 3 0 #");
    let oxygen = "O O 0 0.0 0.0 0.3 0.5 1.0 2 0 #\n 0.0 0.0 0.0 0.0 0.0\n";
    let phase = Phase {
        atoms: iron + tensor + oxygen + tensor,
        ..Phase::default()
    };
    let given = Pcr::parse(&phase.text()).unwrap().pcr;
    let printed = given.to_string();
    assert_eq!(Pcr::parse(&printed).unwrap().pcr.to_string(), printed);
    let made = phase.conversion().unwrap_or_else(|e| panic!("{e}"));
    let file = made
        .files
        .iter()
        .find(|(name, _)| name.starts_with("Moments"));
    let (_, rows) = file.unwrap().1.split_once("_aniso_U_12\n").unwrap();
    for (row, label) in rows.lines().zip(["Fe", "O"]) {
        let words: Vec<&str> = row.split_whitespace().collect();
        assert_eq!(words[0], label);
        // U11 = β11/(2π²a*²), a* = 2/(√3·a), a = 5.2.
        let u: f64 = words[1].parse().unwrap();
        near(&[u], &[0.02 * 3.0 * 5.2 * 5.2 / (8.0 * PI * PI)]);
    }
    let without_a_word = phase.text().replacen("Beta_0(i,j): 0.02", "0.02", 1);
    let reason = Pcr::parse(&without_a_word).unwrap_err().to_string();
    assert!(reason.contains("Beta"), "{reason}");
}

#[test]
fn harmonics_that_are_not_given_are_zero() {
    let waves = [
        "Mcos-Msin-1: 1.0 0.5 0.0 0.0 0.0 0.0\n 0.0 41.0 0.0 0.0 0.0 0.0\n",
        "Mcos-Msin-2: 0.2 0.0 0.0 0.0 0.0 0.0\n 51.0 0.0 0.0 0.0 0.0 0.0\n",
    ];
    let phase = Phase {
        symbol: "P-1(0,0,g)",
        generators: INVERSION,
        harmonics: &["1", "3"],
        atoms: atom([0.0; 3], "1.5 0.0", &waves),
        ..Phase::default()
    };
    let project = phase.project();
    let made = modulated(&project);
    assert_eq!(
        made["period"]["incommensurate"]["order"].as_integer(),
        Some(3)
    );
    let waves = made["atoms"][0]["moment"]["waves"].as_array().unwrap();
    let cosines: Vec<_> = waves.iter().map(|w| numbers(&w["cosine"])[0]).collect();
    near(&cosines, &[1.0, 0.0, 0.2]);
    let expected = ["Moments/Fe/mx_c3", "Moments/Fe/my_c1", "Moments/kz"];
    assert_eq!(free(&project), expected);
}

/// A centre at the atom allows no sine there.
#[test]
fn a_codeword_against_the_site_frees_nothing() {
    let sine = "Mcos-Msin-1: 1.0 0.0 0.0 0.0 0.0 0.0\n 0.0 0.0 0.0 41.0 0.0 0.0\n";
    let at = |x| {
        let phase = Phase {
            generators: INVERSION,
            atoms: atom(x, "0.0 0.0", &[sine]),
            ..Phase::default()
        };
        free(&phase.project())
    };
    assert_eq!(at([0.0; 3]), ["Moments/kz"]);
    assert_eq!(at([0.0, 0.0, 0.5]), ["Moments/kz"]);
    assert_eq!(at([0.1, 0.2, 0.3]), ["Moments/Fe/mx_s1", "Moments/kz"]);
}

#[test]
fn a_moment_against_the_site_is_refused() {
    let sine = "Mcos-Msin-1: 1.0 0.0 0.0 0.5 0.0 0.0\n 0.0 0.0 0.0 0.0 0.0 0.0\n";
    let phase = Phase {
        generators: INVERSION,
        atoms: atom([0.0; 3], "0.0 0.0", &[sine]),
        ..Phase::default()
    };
    let reason = phase.refusal();
    assert!(reason.contains("where the site leaves"), "{reason}");
}

#[test]
fn size_and_angle_together_are_two_components() {
    let wave = |codes: &str, theta: f64| {
        let line = format!("Mcos-Msin-1: 2.0 90.0 {theta} 0.0 0.0 90.0\n {codes} 0.0 0.0 0.0\n");
        Phase {
            jbt: -7,
            generators: INVERSION,
            atoms: atom([0.0; 3], "0.0 0.0", &[&line]),
            ..Phase::default()
        }
    };
    let project = wave("41.0 51.0 0.0", 90.0).project();
    let expected = ["Moments/Fe/mx_c1", "Moments/Fe/my_c1", "Moments/kz"];
    assert_eq!(free(&project), expected);
    // γ is 120°, so that 2 μB across a have a component along it.
    let across = 2.0 / (TAU / 6.0).sin();
    let moment = &modulated(&project)["atoms"][0]["moment"];
    let cosine = numbers(&moment["waves"][0]["cosine"]);
    near(&cosine, &[across / 2.0, across, 0.0]);
    for (codes, theta) in [("0.0 41.0 0.0", 90.0), ("41.0 51.0 0.0", 60.0)] {
        let reason = wave(codes, theta).refusal();
        assert!(reason.contains("without the others"), "{reason}");
    }
}

#[test]
fn what_has_no_counterpart_is_refused() {
    let refused = |phase: Phase, what: &str| {
        let reason = phase.refusal();
        assert!(reason.contains(what), "{reason}");
    };
    refused(
        Phase {
            generators: "generators -y,x-y,z,+1\n",
            ..Phase::default()
        },
        "without t",
    );
    refused(
        Phase {
            generators: "generators -y,x-y,z,t+q,1\n",
            ..Phase::default()
        },
        "generators",
    );
    refused(
        Phase {
            harmonics: &["1", "13"],
            ..Phase::default()
        },
        "not a harmonic",
    );
    let spoilt = |old: &str, new: &str| {
        let text = Phase::default().text();
        assert_eq!(text.matches(old).count(), 1, "{old}");
        Pcr::parse(&text.replace(old, new)).unwrap_err().to_string()
    };
    assert!(spoilt("7 -1 2 0 0", "7 -1 -1 0 0").contains("Isy"));
    assert!(spoilt("0.000 1 7 0\nP3", "0.000 4 7 0\nP3").contains("Nvk"));
    assert!(spoilt("0.3 1.0 1 0 #", "0.3 1.0 4 0 #").contains("N_type"));
    assert!(spoilt("Q_coeff", "Q").contains("Q_coeff"));
    assert!(spoilt("MagM0", "Mcos").contains("MagM0"));
}

#[test]
fn extracted_satellites_of_a_superspace_group() {
    let turning = |generators, harmonics| Phase {
        jbt: 2,
        generators,
        harmonics,
        atoms: String::new(),
        ..Phase::default()
    };
    let made = turning(THREEFOLD, &["1", "2"]).conversion();
    let made = made.unwrap_or_else(|reasons| panic!("{reasons}"));
    let project: toml::Table = made.files[0].1.parse().unwrap();
    let phase = &project["phase"][1];
    assert_eq!(phase["lebail"].as_bool(), Some(true));
    assert!(phase.get("symmetry").is_none() && phase.get("magnetic").is_none());
    let modulated = &phase["modulated"];
    assert!(modulated.get("atoms").is_none());
    assert_eq!(numbers(&modulated["wave"]), [0.0, 0.0, 0.31]);
    let order = &modulated["period"]["incommensurate"]["order"];
    assert_eq!(order.as_integer(), Some(2));
    assert_eq!(free(&project), ["Moments/kz"]);
    assert!(modulated.get("satellites").is_none());
    let cif = made.files.iter().find(|(name, _)| name == "Moments.cif");
    assert!(cif.unwrap().1.contains("'P 3'"));

    let halved = "generators -y,x-y,z+1/2,t+1/3,+1\n";
    let made = turning(halved, &["1"]).conversion();
    let made = made.unwrap_or_else(|reasons| panic!("{reasons}"));
    let project: toml::Table = made.files[0].1.parse().unwrap();
    let own = project["phase"][1]["symmetry"].as_array().unwrap();
    assert!(own.contains(&"-y,x-y,z+1/2".into()), "{own:?}");
}

#[test]
fn a_list_gives_the_order_of_a_satellite() {
    let extracted = Phase {
        jbt: 2,
        atoms: String::new(),
        ..Phase::default()
    };
    let text = extracted.text().replace(" 2 -1 2 0 0 ", " 2 2 2 0 0 ");
    let list = "Made up\n 5 0 0.00 SPGr: P3(0,0,g)t\nNumber of propagation vectors: 1\n 1 0.0 0.0 0.31\n \
                0 0 1 0 2 1 1 0.05 5.0\n 0 0 1 -1 2 1 1 0.03 4.0\n 0 0 1 1 2 1 1 0.07 4.0\n \
                1 0 0 1 6 1 1 0.1 4.0\n 0 0 3 -2 2 1 1 0.1 4.0\n";
    let input = Input {
        intensities: [(2, list.to_owned())].into_iter().collect(),
        ..Input::default()
    };
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let made = convert_with(&pcr, &[input], &Options::default()).unwrap();
    let own = made.files.iter().find(|(name, _)| name == "Moments.hkl");
    assert_eq!(
        own.unwrap().1,
        "0 0 1 5\n0 0 0.69 4\n0 0 1.31 4\n1 0 0.31 4\n"
    );
    let left_out = |note: &&braggfit::pcr::Issue| note.to_string().contains("1 lines of the file");
    assert_eq!(made.notes.iter().filter(left_out).count(), 1);

    let vector = " 1 0.0 0.0 0.31\n";
    assert!(list.contains(vector));
    let far = list.replace(vector, &format!(" {} 0.0 0.0 0.31\n", i32::MAX));
    let twice = Phase {
        harmonics: &["1", "2"],
        ..extracted
    };
    let text = twice.text().replace(" 2 -1 2 0 0 ", " 2 2 2 0 0 ");
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let input = Input {
        intensities: [(2, far)].into_iter().collect(),
        ..Input::default()
    };
    let made = convert_with(&pcr, &[input], &Options::default()).unwrap();
    let left_out = |note: &&braggfit::pcr::Issue| note.to_string().contains("4 lines of the file");
    assert_eq!(made.notes.iter().filter(left_out).count(), 1);
}

#[test]
fn an_order_beyond_any_harmonic_is_refused() {
    let phase = Phase {
        harmonics: &["1", "2147483647"],
        ..Phase::default()
    };
    let reason = Pcr::parse(&phase.text()).err().unwrap().to_string();
    assert!(reason.contains("no order of a harmonic"), "{reason}");
}

#[test]
fn a_structure_has_the_satellites_of_its_list_alone() {
    let line = "Dcos-Dsin-1: 0.01 0.0 0.0 0.0 0.0 0.0\n 0.0 0.0 0.0 0.0 0.0 0.0\n";
    let refined = waves("D", GENERAL, 1, line).text();
    let list = "Made up\n 5 0 0.00\nNumber of propagation vectors: 1\n 1 0.0 0.0 0.31\n \
                0 0 3 0 2 1 1 0.05 5.0\n 0 0 3 1 1 1 1 0.07 4.0\n 0 0 -3 -1 1 1 1 0.07 4.0\n \
                1 0 0 1 1 1 1 0.1 0.0\n";
    let attempt = |text: &str, irf: i32| {
        let text = text.replace(" 7 -1 2 0 0 ", &format!(" 7 {irf} 2 0 0 "));
        let input = Input {
            intensities: [(2, list.to_owned())].into_iter().collect(),
            magnetic_form_factors: Some(TABLE.to_owned()),
            ..Input::default()
        };
        let pcr = Pcr::parse(&text).unwrap().pcr;
        convert_with(&pcr, &[input], &Options::default())
            .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect::<String>())
    };
    let text = refined.replace("0.0 0.0 31.0\n", "0.0 0.0 0.0\n");
    for irf in [2, 3] {
        let made = attempt(&text, irf).unwrap_or_else(|reasons| panic!("{reasons}"));
        assert!(made.files[0].1.contains("only_listed = true"));
        let own = made.files.iter().find(|(name, _)| name == "Moments.hkl");
        assert_eq!(own.unwrap().1, "0 0 3 1\n0 0 3.31 1\n1 0 0.31 0.5\n");
    }
    assert!(attempt(&text, 1).unwrap_err().contains("the program stops"));
    let reason = attempt(&refined, 2).unwrap_err();
    assert!(reason.contains("whose wave vector is refined"), "{reason}");
    let moments = Phase::default()
        .text()
        .replace("0.0 0.0 31.0\n", "0.0 0.0 0.0\n");
    let reason = attempt(&moments, 2).unwrap_err();
    assert!(reason.contains("leaves out the moments"), "{reason}");
}

const CENTRED: &str = "generators -x,-y,-z,-t,1\n";

/// An atom without moment, `count` harmonics and the lines of its waves.
fn waving(x: [f64; 3], count: usize, lines: &str) -> String {
    format!(
        "Fe FE -{count} {} {} {} 0.3 0.5 0 0 # comment\n 0.0 0.0 0.0 0.0 0.0\n{lines}",
        x[0], x[1], x[2]
    )
}

fn waves(kinds: &str, x: [f64; 3], count: usize, lines: &str) -> Phase {
    Phase {
        symbol: "P-1(a,b,g)0",
        generators: match kinds {
            "D" => CENTRED,
            "D O B" => "NUC_MOD D O B\ngenerators -x,-y,-z,-t,1\n",
            "O C" => "generators -x,-y,-z,-t,1\nNUC_MOD C O\n",
            "U" => "NUC_MOD U\ngenerators -x,-y,-z,-t,1\n",
            "U B" => "NUC_MOD U B\ngenerators -x,-y,-z,-t,1\n",
            _ => unreachable!(),
        },
        harmonics: if count > 1 { &["1", "2"] } else { &["1"] },
        atoms: waving(x, count, lines),
        ..Phase::default()
    }
}

fn waving_atom(project: &toml::Table) -> toml::Value {
    let atoms = modulated(project)["atoms"].as_array().unwrap();
    assert_eq!(atoms.len(), 1);
    atoms[0].clone()
}

const GENERAL: [f64; 3] = [0.12, 0.21, 0.33];

#[test]
fn waves_of_positions_occupancies_and_displacements() {
    let lines = "Dcos-Dsin-1: 0.02 0.01 0.03 0.0 0.01 -0.02\n 41.0 0.0 0.0 0.0 0.0 0.0\n\
                 Dcos-Dsin-2: 0.002 0.0 0.0 0.0 0.0 0.003\n 0.0 0.0 0.0 0.0 0.0 0.0\n\
                 Ocos-Osin-1: 0.1 0.05\n 0.0 51.0\nOcos-Osin-2: 0.0 0.02\n 0.0 0.0\n\
                 Bcos-Bsin-1: 0.2 0.1\n 0.0 0.0\nBcos-Bsin-2: 0.0 0.0\n 0.0 0.0\n";
    let phase = waves("D O B", GENERAL, 2, lines);
    let project = phase.project();
    let atom = waving_atom(&project);
    let position = atom["position"].as_array().unwrap();
    near(&numbers(&position[0]["cosine"]), &[0.02, 0.01, 0.03]);
    near(&numbers(&position[0]["sine"]), &[0.0, 0.01, -0.02]);
    near(&numbers(&position[1]["sine"]), &[0.0, 0.0, 0.003]);
    let occupancy = atom["occupancy"].as_array().unwrap();
    let [first, second] = [0, 1].map(|n| numbers(&occupancy[n]));
    assert!((first[0] - 2.0 * first[1]).abs() < 1.0e-9 && first[0] > 0.0);
    assert!((second[1] - 0.2 * first[0]).abs() < 1.0e-9);
    let displacement = atom["displacement"].as_array().unwrap();
    near(
        &numbers(&displacement[0]["cosine"]),
        &[0.2 / (8.0 * PI * PI)],
    );
    assert!(atom.get("moment").is_none());
    let free = free(&project);
    assert!(
        free.iter().any(|name| name == "Moments/Fe/x_c1"),
        "{free:?}"
    );
    assert!(
        free.iter().any(|name| name == "Moments/Fe/occ_s1"),
        "{free:?}"
    );
}

#[test]
fn lines_of_waves_come_back_as_they_were() {
    let lines = "Ocos-Osin-1: 0.1 0.05\n 0.0 0.0\nCrenel: 0.4 0.6 2 1\n 0.0 0.0 0 0\n\
                 Leg-1: 0.01 0.02 0.03\n 0.0 0.0 0.0\nLeg-2: 0.001 0.002 0.003\n 0.0 0.0 0.0\n\
                 LegU-1: 0.001 0.002 0.003 0.0001 0.0002 0.0003\n 0.0 0.0 0.0 0.0 0.0 0.0\n";
    let phase = waves("O C", GENERAL, 1, lines);
    let first = Pcr::parse(&phase.text()).unwrap().pcr;
    let text = first.to_string();
    assert!(
        text.contains("\n!Atom") && text.contains("NUC_MOD O C"),
        "{text}"
    );
    let again = Pcr::parse(&text).unwrap().pcr;
    assert_eq!(first, again);

    let crenel = waving_atom(&phase.project())["crenel"].clone();
    assert_eq!(crenel["centre"].as_float(), Some(0.4));
    assert_eq!(crenel["width"].as_float(), Some(0.6));
    near(&numbers(&crenel["position"][1]), &[0.001, 0.002, 0.003]);
    // u11, u22, u33, u23, u13, u12.
    let tensor = [0.001, 0.002, 0.003, 0.0003, 0.0002, 0.0001];
    near(&numbers(&crenel["displacement"][0]), &tensor);
}

#[test]
fn a_wave_of_a_tensor_makes_the_atom_anisotropic() {
    let tensor = "Ucos-Usin-1: 0.001 0.002 0.003 0.0001 0.0002 0.0003 0 0 0 0 0 0.004\n \
                  0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n";
    let made = waves("U", GENERAL, 1, tensor).conversion().unwrap();
    let project: toml::Table = made.files[0].1.parse().unwrap();
    let atom = waving_atom(&project);
    let wave = &atom["displacement"][0];
    let cosine = [0.001, 0.002, 0.003, 0.0003, 0.0002, 0.0001];
    near(&numbers(&wave["cosine"]), &cosine);
    near(&numbers(&wave["sine"]), &[0.0, 0.0, 0.0, 0.004, 0.0, 0.0]);
    let is_tensor = |(_, text): &&(String, String)| text.contains("_atom_site_aniso_label");
    assert!(made.files.iter().any(|file| is_tensor(&file)));

    // On hexagonal axes a round tensor has U12 = U11 / 2.
    let none = tensor.replace(
        "0.001 0.002 0.003 0.0001 0.0002 0.0003 0 0 0 0 0 0.004",
        "0 0 0 0 0 0 0 0 0 0 0 0",
    );
    let both = format!("Bcos-Bsin-1: 0.0 0.3\n 0.0 0.0\n{none}");
    let project = waves("U B", GENERAL, 1, &both).project();
    let u = 0.3 / (8.0 * PI * PI);
    let sine = waving_atom(&project)["displacement"][0]["sine"].clone();
    near(&numbers(&sine), &[u, u, u, 0.0, 0.0, 0.5 * u]);
}

#[test]
fn a_centre_leaves_sines_of_positions_and_cosines_of_the_rest() {
    let wrong = "Dcos-Dsin-1: 0.02 0.0 0.0 0.0 0.01 0.0\n 0.0 0.0 0.0 0.0 0.0 0.0\n";
    let phase = waves("D", [0.0; 3], 1, wrong);
    assert!(phase.refusal().contains("where the site leaves"));

    let wrong = "Crenel: 0.4 0.6 0 0\n 0.0 0.0 0 0\n";
    let lines = format!("Ocos-Osin-1: 0.1 0.0\n 0.0 0.0\n{wrong}");
    let project = waves("O C", [0.0; 3], 1, &lines).project();
    let crenel = waving_atom(&project)["crenel"].clone();
    assert_eq!(crenel["centre"].as_float(), Some(0.4));

    let more = "Dcos-Dsin-1: 0.0 0.0 0.0 0.0 0.01 0.0\n 0.0 0.0 0.0 0.0 0.0 0.0\n".repeat(2);
    let phase = Phase {
        harmonics: &["1"],
        ..waves("D", [0.0; 3], 2, &more)
    };
    assert!(phase.refusal().contains("more amplitudes than harmonics"));
}

/// The names free after `words` behind the name of the phase or in a block of commands.
fn varied(words: &str, block: &str, x: [f64; 3]) -> Vec<String> {
    let lines = "Dcos-Dsin-1: 0.02 0.0 0.0 0.0 0.01 0.0\n 0.0 0.0 0.0 0.0 0.0 0.0\n\
                 Ocos-Osin-1: 0.1 0.0\n 0.0 0.0\nBcos-Bsin-1: 0.1 0.0\n 0.0 0.0\n";
    let text = waves("D O B", x, 1, lines).text();
    let name = format!("\nMoments {words}\n{block}");
    let text = text.replacen("\nMoments\n", &name, 1);
    let mut pcr = Pcr::parse(&text).unwrap().pcr;
    pcr.control.item.aut = 1;
    let input = Input {
        magnetic_form_factors: Some(TABLE.to_owned()),
        ..Input::default()
    };
    let made = convert_with(&pcr, &[input], &Options::default()).unwrap();
    let project: toml::Table = made.files[0].1.parse().unwrap();
    // The words stay a part of the name of the phase.
    let is_free = |(_, entry): &(&String, &toml::Value)| {
        entry.get("refine").and_then(toml::Value::as_bool) == Some(true)
    };
    let all = project["parameters"].as_table().unwrap().iter();
    let own = all
        .filter(is_free)
        .filter_map(|(name, _)| Some(name.split_once("/Fe/")?.1.to_owned()));
    own.filter(|name| name.contains('_')).collect()
}

#[test]
fn words_that_free_waves() {
    let sorted = |mut names: Vec<String>| {
        names.sort();
        names.join(" ")
    };
    let own = sorted(varied("VARY DcosDsin OcosOsin BcosBsin", "", [0.0; 3]));
    assert_eq!(own, "occ_c1 uiso_c1 x_s1 y_s1 z_s1");
    let own = sorted(varied("VARY OcosOsin BcosBsin FIX BcosBsin", "", GENERAL));
    assert_eq!(own, "occ_c1 occ_s1");
    let block = "COMMANDS\nVARY DcosDsin OcosOsin\nEND_COMMANDS\n";
    let own = sorted(varied("", block, GENERAL));
    assert_eq!(own, "x_c1 x_s1 y_c1 y_s1 z_c1 z_s1");
}

#[test]
fn an_operation_that_moves_the_wave_alone_repeats_every_atom() {
    let scale = |generators| {
        let project = Phase {
            generators,
            atoms: atom([0.0; 3], "0.0 0.0", &[TURNING[0]]),
            ..Phase::default()
        }
        .project();
        (project["parameters"]["Moments/scale"]["value"].as_float()).unwrap()
    };
    let once = scale(THREEFOLD);
    let twice = scale("generators -y,x-y,z,t+1/3,+1;  x,y,z,t+1/2,-1\n");
    assert!((twice / once - 4.0).abs() < 1.0e-9, "{twice} for {once}");
}

#[test]
fn a_width_of_satellites_over_times() {
    let banks = include_str!("data/flight.pcr");
    let phase = banks.find("Cubic in the second").unwrap();
    let head = banks[..phase].to_owned();
    let profile = &banks[banks[phase..].find("   10.000 ").unwrap() + phase..];
    let profile = profile.replacen(
        "0.0000        0.0000    0\n",
        "0.0000        1.5000    8\n",
        1,
    );
    let text = format!(
        "{head}Moments\n 1 0 0 7 2 0 0 0.000 1 0\n 0 1\n 0 9 -1 0 0\n\
         0.0 0.0 1.0 1.0 0.0 0.0 0.0\nP3(0,0,g)t <--group\n{THREEFOLD}N_qc 1\nQ_coeff\n 1\n{}{profile}\
         0.0 0.0 0.31 1 1.0 <-- vector\n 0.0 0.0 0.0\n",
        atom([0.0; 3], "1.5 0.0", &[])
    );
    let pcr = Pcr::parse(&text).unwrap_or_else(|e| panic!("{e}")).pcr;
    let input = || Input {
        magnetic_form_factors: Some(TABLE.to_owned()),
        ..Input::default()
    };
    let made = convert_with(&pcr, &[input(), input()], &Options::default());
    let made = made.unwrap_or_else(|issues| panic!("{issues:?}"));
    let project: toml::Table = made.files[0].1.parse().unwrap();
    let phase = &project["phase"].as_array().unwrap()[1];
    assert_eq!(phase["satellite_widths"].as_bool(), Some(true));
    let width = &project["parameters"]["p2/Moments/satellite_size1"];
    assert_eq!(width["value"].as_float(), Some(1.5));
}

const TWO: [&str; 2] = [
    "Mcos-Msin-1: 1.0 0.5 0.2 0.0 0.3 1.1\n 0.0 0.0 0.0 0.0 0.0 61.0\n",
    "Mcos-Msin-2: 0.0 0.0 0.7 0.0 0.4 0.0\n 0.0 0.0 0.0 0.0 0.0 0.0\n",
];

fn two() -> Phase {
    Phase {
        symbol: "P-1(a,b,g)(a,b,g)0",
        generators: "generators -x,-y,-z,-t,-u,+1\n",
        harmonics: &["1 0", "0 1"],
        further: " 0.0 0.27 0.05 1 0.4\n 0.0 71.0 0.0\n",
        atoms: atom(GENERAL, "0.0 0.0", &TWO),
        ..Phase::default()
    }
}

#[test]
fn a_phase_with_two_wave_vectors() {
    let phase = Phase {
        size_model: "8",
        ..two()
    };
    let first = Pcr::parse(&phase.text()).unwrap().pcr;
    assert_eq!(first, Pcr::parse(&first.to_string()).unwrap().pcr);

    let project = phase.project();
    let made = modulated(&project);
    near(&numbers(&made["wave"]), &[0.0, 0.0, 0.31]);
    near(&numbers(&made["further_waves"][0]), &[0.0, 0.27, 0.05]);
    let harmonics = made["harmonics"].to_string();
    assert_eq!(harmonics.replace(' ', ""), "[[1,0],[0,1]]");
    let operations = made["operations"].as_array().unwrap();
    assert_eq!(operations[0].as_str(), Some("-x,-y,-z,-x4,-x5,+1"));
    let waves = made["atoms"][0]["moment"]["waves"].as_array().unwrap();
    near(&numbers(&waves[0]["sine"]), &[0.0, 0.3, 1.1]);
    near(&numbers(&waves[1]["cosine"]), &[0.0, 0.0, 0.7]);
    let expected = ["Moments/Fe/mz_s1", "Moments/ky_2", "Moments/kz"];
    assert_eq!(free(&project), expected);
    // The program gives the first harmonic the size of the phase and the second its own.
    let size = &project["parameters"]["Moments/satellite_size2"]["value"];
    assert_eq!(size.as_float(), Some(3.5));
}

/// The program has the satellites of Q_coeff alone.
#[test]
fn orders_that_are_left_out_have_no_satellites() {
    let phase = Phase {
        harmonics: &["1", "3"],
        ..Phase::default()
    };
    let project = phase.project();
    let made = modulated(&project)["satellites"].to_string();
    assert_eq!(made.replace(' ', ""), "[[1],[3]]");
    let project = two().project();
    assert!(modulated(&project).get("satellites").is_none());
}

#[test]
fn satellites_end_at_the_limit_of_their_vector() {
    let of = |limit| {
        let phase = Phase {
            limit,
            ..Phase::default()
        };
        let project = phase.project();
        let least = project["data"].get("smallest_satellite_d");
        least.map(|own| own["Moments"].as_float().unwrap())
    };
    assert_eq!(of(0.2), Some(2.5));
    assert_eq!(of(1.0), None);
}

/// The threefold axis takes (1, 0) to (0, -1) and that to (-1, 1).
#[test]
fn wave_vectors_that_an_axis_exchanges() {
    let wave = |n: usize, sine: f64, code: &str| {
        format!("Mcos-Msin-{n}: 0.0 0.0 0.5 0.0 0.0 {sine}\n 0.0 0.0 {code} 0.0 0.0 0.0\n")
    };
    let given = |harmonics, sines: &[f64]| {
        let waves: Vec<String> = (sines.iter().enumerate())
            .map(|(i, sine)| wave(i + 1, *sine, "61.0"))
            .collect();
        let waves: Vec<&str> = waves.iter().map(String::as_str).collect();
        let phase = Phase {
            symbol: "P3(a,0,0)(0,a,0)0",
            generators: "generators -y,x-y,z,-u,t-u,+1\n",
            harmonics,
            further: " 0.0 0.21 0.0 1 1.0\n 0.0 71.0 0.0\n",
            atoms: atom([0.0; 3], "0.0 0.0", &waves),
            ..Phase::default()
        };
        let text = phase.text();
        let text = text.replace("0.0 0.0 0.31 1", "0.21 0.0 0.0 1");
        let text = text.replace("0.0 0.0 31.0\n", "71.0 0.0 0.0\n");
        let input = Input {
            magnetic_form_factors: Some(TABLE.to_owned()),
            ..Input::default()
        };
        let pcr = Pcr::parse(&text).unwrap().pcr;
        let made = convert_with(&pcr, &[input], &Options::default());
        made.map(|made| made.files[0].1.parse::<toml::Table>().unwrap())
            .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect::<String>())
    };
    let all = &["1 0", "0 1", "1 -1"];
    let project = given(all, &[0.2, -0.2, -0.2]).unwrap();
    let waves = modulated(&project)["atoms"][0]["moment"]["waves"].clone();
    for (wave, sine) in waves.as_array().unwrap().iter().zip([0.2, -0.2, -0.2]) {
        near(&numbers(&wave["cosine"]), &[0.0, 0.0, 0.5]);
        near(&numbers(&wave["sine"]), &[0.0, 0.0, sine]);
    }
    let free = free(&project);
    assert!(free.contains(&"Moments/Fe/mz_c1".into()), "{free:?}");
    assert!(free.contains(&"Moments/kx".into()), "{free:?}");

    let reason = given(all, &[0.2, 0.2, -0.2]).unwrap_err();
    assert!(reason.contains("where the site leaves"), "{reason}");
    let reason = given(&["1 0", "0 1"], &[0.2, -0.2]).unwrap_err();
    assert!(reason.contains("which is not there"), "{reason}");
}

#[test]
fn operators_need_a_coordinate_for_every_wave_vector() {
    let phase = Phase {
        generators: CENTRED,
        ..two()
    };
    let reason = phase.refusal();
    assert!(reason.contains("generators"), "{reason}");
}

/// The program reads the line and fits as without it.
#[test]
fn a_restraint_of_a_modulated_moment_is_left_out() {
    let phase = Phase {
        atoms: atom([0.0; 3], "1.5 41.0", &[TURNING[0]]),
        ..Phase::default()
    };
    let text = phase.text();
    let more = "7 1\n 0 0 0 0 1 0 1.0 0.0 0.0 0.0 1 0 0 0\n";
    let at = text.find(" 7 0\nP3(0,0,g)t").unwrap();
    let text = format!("{} {more}{}", &text[..at], &text[at + 5..]);
    let at = text.find(" 0.0 0.0 31.0\n").unwrap() + 14;
    let text = format!("{} Fe 2.0 0.01\n{}", &text[..at], &text[at..]);
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let input = Input {
        magnetic_form_factors: Some(TABLE.to_owned()),
        ..Input::default()
    };
    let made = convert_with(&pcr, &[input], &Options::default())
        .unwrap_or_else(|issues| panic!("{}", issues[0]));
    assert!(!made.files[0].1.contains("[[restraint]]"));
    let notes: Vec<_> = made.notes.iter().map(ToString::to_string).collect();
    let said = notes
        .iter()
        .any(|note| note.contains("not used by the program in a superspace"));
    assert!(said, "{notes:?}");
}

#[test]
fn a_generator_without_an_operator_is_refused() {
    let text = Phase::default().text();
    let empty = text.replace(THREEFOLD, "GENR -y,x-y,z,t+1/3,+1\nGENR\n");
    assert_ne!(empty, text);
    let issue = Pcr::parse(&empty).unwrap_err().to_string();
    assert!(
        issue.contains("where a generator or N_qc belongs"),
        "{issue}"
    );
}

#[test]
fn a_code_of_a_number_of_orders_refines_nothing() {
    let lines = "Ocos-Osin-1: 0.1 0.05\n 0.0 0.0\nCrenel: 0.4 0.6 0 0\n 0.0 0.0 0 991.0\n";
    let first = Pcr::parse(&waves("O C", GENERAL, 1, lines).text())
        .unwrap()
        .pcr;
    assert_eq!(first, Pcr::parse(&first.to_string()).unwrap().pcr);
}
