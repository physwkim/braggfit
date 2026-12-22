use hrpd_pcr::{Options, Pcr, convert_with};

const BODIES: &str = include_str!("data/rigid-bodies.pcr");

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

/// The fixture with operators after a symbol.
fn own(symbol: &str, isy: i32, cen: i32, operators: &[&str]) -> String {
    let header = BODIES
        .lines()
        .position(|l| l.contains("Jbt Irf Isy"))
        .unwrap();
    let mut lines: Vec<String> = BODIES.lines().map(String::from).collect();
    let mut words: Vec<&str> = BODIES
        .lines()
        .nth(header + 1)
        .unwrap()
        .split_whitespace()
        .collect();
    let isy = isy.to_string();
    words[8] = &isy;
    lines[header + 1] = words.join(" ");
    let text = lines.join("\n") + "\n";
    let old = text
        .lines()
        .find(|l| l.starts_with("P 21/c"))
        .unwrap()
        .to_string();
    let count = operators.len();
    let list = operators.join("\n");
    let block = format!("{symbol}\n! Nsym Cen Laue MagMat\n {count} {cen} 2 0\n!\n{list}");
    with(&text, &old, &block)
}

fn symmetry(text: &str) -> Result<Vec<String>, String> {
    let pcr = Pcr::parse(text).unwrap().pcr;
    let conversion = convert_with(&pcr, &[Default::default()], &Options::default())
        .map_err(|issues| issues.iter().map(|i| format!("{i}\n")).collect::<String>())?;
    let mut files = conversion.files.iter();
    let project = files
        .find(|(name, _)| name.ends_with("project.toml"))
        .unwrap();
    let toml: toml::Table = project.1.parse().unwrap();
    let entries = toml["phase"][0]["symmetry"].as_array().unwrap();
    Ok(entries.iter().map(|e| e.as_str().unwrap().into()).collect())
}

#[test]
fn operators_in_letters_and_in_numbers() {
    let expected = ["x,y,z", "-x,y+1/2,-z+1/2", "-x,-y,-z"];
    let letters = ["SYMM x,y,z", "SYMM -X, Y+1/2, 1/2-Z"];
    assert_eq!(symmetry(&own("P 21/c", -1, 2, &letters)).unwrap(), expected);
    let numbers = [
        "1 0 0 0.0  0 1 0 0.0  0 0 1 0.0",
        "-1 0 0 0.0  0 1 0 0.5  0 0 -1 0.5",
    ];
    assert_eq!(symmetry(&own("P 21/c", 1, 2, &numbers)).unwrap(), expected);
}

#[test]
fn lattice_of_the_symbol_joins_the_operators() {
    let operators = ["SYMM x,y,z", "SYMM -x,y,-z", "SYMM -x,-y,-z", "SYMM x,-y,z"];
    let entries = symmetry(&own("C 2/m", -1, 1, &operators)).unwrap();
    assert_eq!(entries, ["C", "x,y,z", "-x,y,-z", "-x,-y,-z", "x,-y,z"]);
}

#[test]
fn operators_the_program_would_sum_over_in_another_way() {
    let refusal = |symbol: &str, cen: i32, operators: &[&str]| {
        symmetry(&own(symbol, -1, cen, operators)).unwrap_err()
    };
    let generator = refusal("P 21/c", 2, &["SYMM -x,y+1/2,-z+1/2"]);
    assert!(generator.contains("sums over 2 operations"), "{generator}");
    let twice = [
        "SYMM x,y,z",
        "SYMM -x,y,-z",
        "SYMM x+1/2,y+1/2,z",
        "SYMM 1/2-x,y+1/2,-z",
    ];
    let twice = refusal("C 2/m", 2, &twice);
    assert!(twice.contains("sums over 16 operations"), "{twice}");
    let lower = refusal("P 2/m", 2, &["SYMM x,y,z"]);
    assert!(lower.contains("reflections come from"), "{lower}");
    let absences = refusal("P 21/c", 2, &["SYMM x,y,z", "SYMM -x,y,-z"]);
    assert!(absences.contains("reflections come from"), "{absences}");
}

#[test]
fn nuclei_with_an_axis_along_a_diagonal() {
    let text = own("P -1", -1, 1, &["SYMM x,y,z", "SYMM y,x,-z"]);
    let mut lines: Vec<String> = text.lines().map(String::from).collect();
    let header = lines.iter().position(|l| l.contains("alpha")).unwrap();
    lines[header + 1] = " 5.4 5.4 9.3 90.0 90.0 90.0".into();
    let refusal = symmetry(&(lines.join("\n") + "\n")).unwrap_err();
    assert!(refusal.contains("no rule for the cell"), "{refusal}");
}

#[test]
fn triclinic_symbol_of_a_centred_lattice() {
    let text = with(BODIES, "P 21/c ", "C 1 ");
    assert_eq!(symmetry(&text).unwrap(), ["C"]);
}
