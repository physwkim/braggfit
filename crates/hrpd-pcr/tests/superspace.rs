//! Jbt 7 and -7, made up on the cell of a hexagonal phase.

use std::f64::consts::{PI, TAU};

use hrpd_pcr::{At, Conversion, Input, Layout, Number, Options, Pcr, convert_with};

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
    harmonics: &'static [i32],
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
            harmonics: &[1],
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
            "{}\nMoments\n {} 0 0 0.0 0.0 1.0 {} -1 2 0 0 0.000 1 7 0\n{} <--group\n{}\
             N_qc {}\nQ_coeff\n{harmonics}{}{}\n\
             0.0 0.0 0.31 1 {} <-- vector\n 0.0 0.0 31.0\n{broadening}{}",
            &MADE_UP[..start],
            self.atoms.matches('#').count(),
            self.jbt,
            self.symbol,
            self.generators,
            self.harmonics.len(),
            self.atoms,
            lines.join("\n"),
            self.limit,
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
            harmonics: &[1, 3],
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
        harmonics: &[1, 3],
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

    let some = pcr.phases[1].contributions[1].as_mut().unwrap();
    some.size_model.item = 0;
    some.broadening.clear();
    let refused = Pcr::parse(&pcr.to_string()).unwrap_err().to_string();
    assert!(refused.contains("8 in some patterns only"), "{refused}");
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
        given(&[1, 3], "8", 1.4),
        (Some(true), [Some((1.4, false)), None, third])
    );
    assert_eq!(given(&[1, 3], "8", 0.0), (Some(true), [None, None, third]));
    assert_eq!(
        given(&[1], "8", 1.4),
        (Some(true), [Some((1.4, false)), None, None])
    );
    assert_eq!(given(&[1], "8", 0.0), (None, [None; 3]));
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
        harmonics: &[1, 3],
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
            limit: 0.2,
            ..Phase::default()
        },
        "sintl_lim",
    );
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
            harmonics: &[1, 13],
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
    assert!(spoilt("0.000 1 7 0\nP3", "0.000 2 7 0\nP3").contains("Nvk"));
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
    let made = turning(THREEFOLD, &[1]).conversion();
    let made = made.unwrap_or_else(|reasons| panic!("{reasons}"));
    let project: toml::Table = made.files[0].1.parse().unwrap();
    let phase = &project["phase"][1];
    assert_eq!(phase["lebail"].as_bool(), Some(true));
    assert!(phase.get("symmetry").is_none() && phase.get("modulated").is_none());
    assert_eq!(phase["magnetic"]["nuclear"].as_bool(), Some(true));
    assert_eq!(numbers(&phase["magnetic"]["waves"][0]), [0.0, 0.0, 0.31]);
    assert_eq!(free(&project), ["Moments/kz"]);
    let cif = made.files.iter().find(|(name, _)| name == "Moments.cif");
    assert!(cif.unwrap().1.contains("'P 3'"));

    let refused = turning(THREEFOLD, &[1, 2]).refusal();
    assert!(refused.contains("harmonics"), "{refused}");
    let halved = "generators -y,x-y,z+1/2,t+1/3,+1\n";
    let refused = turning(halved, &[1]).refusal();
    assert!(refused.contains("standard setting"), "{refused}");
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
                0 0 1 0 2 5.0\n 0 0 1 -1 2 4.0\n 0 0 1 1 2 4.0\n 1 0 0 1 6 4.0\n 0 0 3 -2 2 4.0\n";
    let input = Input {
        intensities: [(2, list.to_owned())].into_iter().collect(),
        ..Input::default()
    };
    let pcr = Pcr::parse(&text).unwrap().pcr;
    let made = convert_with(&pcr, &[input], &Options::default()).unwrap();
    let own = made.files.iter().find(|(name, _)| name == "Moments.hkl");
    assert_eq!(own.unwrap().1, "0 0 1\n0 0 0.69\n0 0 1.31\n1 0 0.31\n");
    let left_out = |note: &&hrpd_pcr::Issue| note.to_string().contains("1 lines of the file");
    assert_eq!(made.notes.iter().filter(left_out).count(), 1);
}
