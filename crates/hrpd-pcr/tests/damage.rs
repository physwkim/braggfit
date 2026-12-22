//! A damaged file is read or refused; it never stops the program.

use std::path::Path;

use hrpd_pcr::Pcr;

const REPLACEMENTS: &[&str] = &[
    "",
    "-1",
    "0",
    "7",
    "2147483647",
    "-2147483648",
    "99999999999999999999",
    "1e308",
    "NaN",
    "x",
    "é",
    "!",
];

fn read(text: &str) {
    if let Ok(reading) = Pcr::parse(text) {
        let again = Pcr::parse(&reading.pcr.to_string());
        assert!(again.is_ok_and(|a| a.pcr == reading.pcr), "{text}");
    }
}

/// Every `step`th prefix, item replaced and line left out or doubled.
fn damage(text: &str, step: usize) {
    for end in (0..text.len()).step_by(step) {
        if let Some(prefix) = text.get(..end) {
            read(prefix);
        }
    }
    let lines: Vec<&str> = text.lines().collect();
    let around = |index: usize, middle: &str| {
        [
            &lines[..index].join("\n"),
            middle,
            &lines[index + 1..].join("\n"),
        ]
        .join("\n")
    };
    for index in 0..lines.len() {
        if index % step == 0 {
            read(&around(index, "!"));
            read(&around(index, &[lines[index]; 2].join("\n")));
        }
        let items: Vec<&str> = lines[index].split_whitespace().collect();
        for item in 0..items.len() {
            if (index + item) % step == 0 {
                let new = REPLACEMENTS[(index + item) / step % REPLACEMENTS.len()];
                let mut items = items.clone();
                items[item] = new;
                read(&around(index, &items.join(" ")));
            }
        }
    }
}

/// Every character replaced by one of the replacements in turn.
fn garble(text: &str) {
    let turn = REPLACEMENTS.iter().cycle();
    for ((start, old), new) in text.match_indices(|c: char| !c.is_whitespace()).zip(turn) {
        read(&[&text[..start], new, &text[start + old.len()..]].concat());
    }
}

#[test]
fn single_pattern() {
    let text = include_str!("data/two-phases.pcr");
    damage(text, 1);
    garble(text);
}

#[test]
fn several_patterns() {
    let text = include_str!("data/two-patterns.pcr");
    damage(text, 1);
    garble(text);
}

/// Set by `scripts/check-examples.sh`.
#[test]
#[ignore = "needs a directory of control files in HRPD_PCR_EXAMPLES"]
fn files_of_a_directory() {
    let directory = std::env::var("HRPD_PCR_EXAMPLES").unwrap();
    let mut directories = vec![Path::new(&directory).to_owned()];
    let mut count = 0;
    while let Some(directory) = directories.pop() {
        for entry in std::fs::read_dir(directory).unwrap() {
            let entry = entry.unwrap();
            let path = entry.path();
            if entry.file_type().unwrap().is_dir() {
                directories.push(path);
            } else if (path.extension()).is_some_and(|e| e.eq_ignore_ascii_case("pcr")) {
                let bytes = std::fs::read(&path).unwrap();
                damage(&String::from_utf8_lossy(&bytes), 7);
                count += 1;
            }
        }
    }
    println!("{count} files");
}
