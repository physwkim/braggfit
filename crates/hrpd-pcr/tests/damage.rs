//! A damaged file is read and converted, or refused; it never stops the program.

use std::path::Path;

use hrpd_pcr::{Data, Input, Options, Pcr, convert, convert_with};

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
        for (pattern, of) in (1..).zip(&reading.pcr.patterns) {
            let unit = if of.flight.is_some() { 100.0 } else { 1.0 };
            let two_theta: Vec<f64> = (1..160).map(|i| unit * f64::from(i)).collect();
            let data = Data {
                intensity: vec![1.0; two_theta.len()],
                two_theta,
                temperature: Some(10.0),
                ..Data::default()
            };
            for drop_unsupported in [false, true] {
                let options = Options {
                    pattern: Some(pattern),
                    radius_mm: None,
                    drop_unsupported,
                };
                if let Err(reasons) = convert(&reading.pcr, Some(&data), &options) {
                    assert!(!reasons.is_empty(), "{text}");
                }
            }
        }
    }
}

fn read_all(texts: &[String]) {
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get().min(8));
    std::thread::scope(|scope| {
        for first in 0..threads {
            scope.spawn(move || {
                for text in texts.iter().skip(first).step_by(threads) {
                    read(text);
                }
            });
        }
    });
}

/// Every `step`th prefix, item replaced and line left out or doubled.
fn damage(text: &str, step: usize) -> Vec<String> {
    let mut texts = Vec::new();
    for end in (0..text.len()).step_by(step) {
        if let Some(prefix) = text.get(..end) {
            texts.push(prefix.to_owned());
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
            texts.push(around(index, "!"));
            texts.push(around(index, &[lines[index]; 2].join("\n")));
        }
        let items: Vec<&str> = lines[index].split_whitespace().collect();
        for item in 0..items.len() {
            if (index + item) % step == 0 {
                let new = REPLACEMENTS[(index + item) / step % REPLACEMENTS.len()];
                let mut items = items.clone();
                items[item] = new;
                texts.push(around(index, &items.join(" ")));
            }
        }
    }
    texts
}

/// Every character replaced by one of the replacements in turn.
fn garble(text: &str) -> Vec<String> {
    let turn = REPLACEMENTS.iter().cycle();
    let characters = text.match_indices(|c: char| !c.is_whitespace());
    (characters.zip(turn))
        .map(|((start, old), new)| [&text[..start], new, &text[start + old.len()..]].concat())
        .collect()
}

const LIST: &str = "Made up\n(3i4,i4,2f8.1,i4)\n 1.5000 0 1\n 1\n   1 0.5 0.0 0.0\n   \
                    1   0   0   0   -90.0     3.0   1\n   \
                    0   1   0   1    90.0     3.0   2\n";

#[test]
fn intensities() {
    let text = include_str!("data/list.pcr");
    read_all(&damage(text, 1));
    read_all(&garble(text));
    let pcr = Pcr::parse(text).unwrap().pcr;
    let wide = "18446744073709551615";
    let formats = [format!("(3i{wide},i4)"), format!("({wide}i4,f8.1)")];
    let formats = formats.map(|format| LIST.replace("(3i4,i4,2f8.1,i4)", &format));
    for list in [damage(LIST, 1), garble(LIST), formats.to_vec()].concat() {
        let input = Input {
            list: Some(list),
            ..Input::default()
        };
        if let Err(reasons) = convert_with(&pcr, &[input], &Options::default()) {
            assert!(!reasons.is_empty());
        }
    }
}

#[test]
fn single_pattern() {
    let text = include_str!("data/two-phases.pcr");
    read_all(&damage(text, 1));
    read_all(&garble(text));
}

#[test]
fn linear_restraints() {
    let rows = "A 2 0.4 0.01 T<17.5 -> Current Obs/Calc values: 0.4 / 0.38\n 1.0 13 -2.0 12\n\
                B 1 -0.4 0.01 T>1.5\n 1.0 2\n";
    let text = include_str!("data/two-phases.pcr");
    let flags = "0   0   0   1   0   0   0   0   0   1";
    let range = "!  2Th1/TOF1";
    let whole = |rows: String| {
        let text = text.replacen(flags, "0   0   0   1   0   0   0   0   2   1", 1);
        text.replacen(range, &format!("{rows}\n{range}"), 1)
    };
    let sums = Pcr::parse(&whole(rows.to_owned())).unwrap().pcr.sums;
    assert_eq!(sums.len(), 2);
    let damaged = [damage(rows, 1), garble(rows)].concat();
    read_all(&damaged.into_iter().map(whole).collect::<Vec<_>>());
}

#[test]
fn several_patterns() {
    let text = include_str!("data/two-patterns.pcr");
    read_all(&damage(text, 1));
    read_all(&garble(text));
}

#[test]
fn times_of_flight() {
    let text = include_str!("data/flight.pcr");
    read_all(&damage(text, 1));
    read_all(&garble(text));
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
                read_all(&damage(&String::from_utf8_lossy(&bytes), 7));
                count += 1;
            }
        }
    }
    println!("{count} files");
}
