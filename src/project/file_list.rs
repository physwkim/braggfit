use std::path::{Path, PathBuf};

use crate::project::sequence::{FilesOf, XAxis};

/// The data files of a sequence as a text file names them, one line for each pattern, with what
/// was different between them.
///
/// ```text
/// # file      temperature
/// run_1.xye   T=5K
/// run_2.xye   T = 10 K
/// ```
///
/// A value alone is a temperature in K. A line for several patterns that change together names a
/// file of each.
#[derive(Clone, Debug, PartialEq)]
pub struct FileList {
    /// The first files of all lines, then the second ones, and so on.
    columns: Vec<Vec<PathBuf>>,
    pub x_axis: Option<XAxis>,
}

struct Value {
    name: String,
    unit: Option<String>,
    value: f64,
}

struct Word<'a> {
    text: &'a str,
    quoted: bool,
    /// Where it begins in its line.
    at: usize,
}

impl FileList {
    /// The files are looked for beside the list.
    pub fn read(path: &Path) -> Result<Self, String> {
        let of = |reason: String| format!("{}: {reason}", path.display());
        let bytes = std::fs::read(path).map_err(|error| of(error.to_string()))?;
        let text = String::from_utf8(bytes).map_err(|_| of("not a list of files".into()))?;
        let folder = path.parent().unwrap_or(Path::new(""));
        Self::parse(&text, folder).map_err(of)
    }

    fn parse(text: &str, folder: &Path) -> Result<Self, String> {
        let mut lines: Vec<(usize, Vec<PathBuf>, Option<Value>)> = Vec::new();
        for (index, line) in text.trim_start_matches('\u{feff}').lines().enumerate() {
            let number = index + 1;
            let wrong = |reason: String| format!("line {number}: {reason}");
            let words = words(line).map_err(wrong)?;
            if words.is_empty() {
                continue;
            }
            // The first word is a file, whatever it looks like.
            let count = (1..words.len())
                .find(|at| begins_value(&words[*at..]))
                .unwrap_or(words.len());
            let files: Vec<PathBuf> = (words[..count].iter())
                .map(|word| folder.join(word.text))
                .collect();
            let value = (words.get(count))
                .map(|word| value(line, &words[count..], word.at))
                .transpose()
                .map_err(wrong)?;
            if let Some((first, own, given)) = lines.first() {
                if own.len() != files.len() {
                    let (all, here) = (own.len(), files.len());
                    return Err(wrong(format!(
                        "files: {here}, but {all} in line {first}; a name with blanks goes in \
                         quotes, a remark after #"
                    )));
                }
                match (given, &value) {
                    (None, None) => {}
                    (Some(given), Some(value))
                        if given.name == value.name && given.unit == value.unit => {}
                    (Some(_), None) => {
                        return Err(wrong(format!("no value, but line {first} has one")));
                    }
                    (None, Some(_)) => {
                        return Err(wrong(format!("a value, but line {first} has none")));
                    }
                    (Some(given), Some(value)) => {
                        let (given, own) = (given.title(), value.title());
                        return Err(wrong(format!("{own}, but {given} in line {first}")));
                    }
                }
            }
            lines.push((number, files, value));
        }
        let Some((_, first, _)) = lines.first() else {
            return Err("names no files".into());
        };
        let mut columns = vec![Vec::new(); first.len()];
        let mut x_axis: Option<XAxis> = None;
        for (_, files, value) in lines {
            for (column, file) in columns.iter_mut().zip(files) {
                column.push(file);
            }
            if let Some(Value { name, unit, value }) = value {
                let axis = x_axis.get_or_insert_with(|| XAxis {
                    name,
                    unit,
                    values: Vec::new(),
                });
                axis.values.push(value);
            }
        }
        // As of a data file taken for the list.
        if !columns.iter().flatten().any(|file| file.exists()) {
            let first = columns[0][0].display();
            return Err(format!("none of its files is there, such as {first}"));
        }
        Ok(Self { columns, x_axis })
    }

    /// The files of the first of `patterns` and of the others, a column of the list for each.
    pub fn of_patterns(&self, patterns: &[String]) -> Result<(Vec<PathBuf>, Vec<FilesOf>), String> {
        let (columns, count) = (self.columns.len(), patterns.len().max(1));
        if columns != count {
            return Err(format!(
                "the list names {columns} files in a line, for {count} patterns"
            ));
        }
        let others = patterns.iter().zip(&self.columns).skip(1);
        let others = others.map(|(pattern, files)| FilesOf {
            pattern: pattern.clone(),
            files: files.clone(),
        });
        Ok((self.columns[0].clone(), others.collect()))
    }

    /// For how many patterns a line has files.
    #[must_use]
    pub fn width(&self) -> usize {
        self.columns.len()
    }
}

impl Value {
    fn title(&self) -> String {
        match &self.unit {
            Some(unit) => format!("{} ({unit})", self.name),
            None => self.name.clone(),
        }
    }
}

/// Up to a remark.
fn words(line: &str) -> Result<Vec<Word<'_>>, String> {
    let between = |c: char| c.is_whitespace() || c == ',' || c == ';';
    let mut words = Vec::new();
    let mut at = 0;
    while let Some(c) = line[at..].chars().next() {
        if between(c) {
            at += c.len_utf8();
        } else if c == '#' || c == '!' {
            break;
        } else if c == '"' || c == '\'' {
            let inner = &line[at + 1..];
            let end = inner.find(c).ok_or("a quote that does not end")?;
            words.push(Word {
                text: &inner[..end],
                quoted: true,
                at,
            });
            at += end + 2;
        } else {
            let rest = &line[at..];
            let end = rest.find(between).unwrap_or(rest.len());
            words.push(Word {
                text: &rest[..end],
                quoted: false,
                at,
            });
            at += end;
        }
    }
    Ok(words)
}

fn begins_value(words: &[Word<'_>]) -> bool {
    let named = words.get(1).is_some_and(|next| next.text.starts_with('='));
    let word = &words[0];
    !word.quoted && (named || word.text.contains('=') || number(word.text).is_some())
}

/// A number and the unit right after it.
fn number(text: &str) -> Option<(f64, &str)> {
    if !text.starts_with(|c: char| c.is_ascii_digit() || "+-.".contains(c)) {
        return None;
    }
    let ends = text.char_indices().map(|(at, c)| at + c.len_utf8());
    let (value, unit) = ends
        .rev()
        .find_map(|end| Some((text[..end].parse::<f64>().ok()?, &text[end..])))?;
    let is_unit = unit.is_empty()
        || unit.starts_with(|c: char| c.is_alphabetic() || "°%".contains(c)) && !unit.contains('.');
    (value.is_finite() && is_unit).then_some((value, unit))
}

/// From `at` of the line on, whose words are `words`.
fn value(line: &str, words: &[Word<'_>], at: usize) -> Result<Value, String> {
    let end = words.last().map_or(at, |last| last.at + last.text.len());
    let text = &line[at..end.min(line.len())];
    let (name, rest) = text.split_once('=').unwrap_or(("temperature", text));
    let mut parts = rest.split_whitespace();
    let first = parts.next().unwrap_or_default();
    let wrong = || format!("“{text}” is not a value with its unit, such as T=300K");
    let (value, joined) = number(first).ok_or_else(wrong)?;
    let unit = match (joined, parts.next()) {
        ("", None) => None,
        ("", Some(unit)) if number(unit).is_none() => Some(unit),
        (unit, None) => Some(unit),
        _ => return Err(wrong()),
    };
    if parts.next().is_some() {
        return Err(wrong());
    }
    let unit = unit.map(|unit| unit.trim_matches(['(', ')', '[', ']']).to_owned());
    let name = name.trim();
    if name.is_empty() {
        return Err(wrong());
    }
    let temperature = ["t", "temp", "temperature"].contains(&&*name.to_lowercase());
    Ok(Value {
        name: if temperature { "temperature" } else { name }.into(),
        unit: unit.or_else(|| temperature.then(|| "K".into())),
        value,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn here(text: &str) -> Result<FileList, String> {
        FileList::parse(text, Path::new(env!("CARGO_MANIFEST_DIR")))
    }

    fn files(names: &[&str]) -> Vec<PathBuf> {
        let folder = Path::new(env!("CARGO_MANIFEST_DIR"));
        names.iter().map(|name| folder.join(name)).collect()
    }

    fn axis(name: &str, unit: Option<&str>, values: &[f64]) -> Option<XAxis> {
        Some(XAxis {
            name: name.into(),
            unit: unit.map(Into::into),
            values: values.to_vec(),
        })
    }

    #[test]
    fn temperatures_are_read_as_people_write_them() {
        for text in [
            "Cargo.toml T=5K\nb.xye T = 10 K\n",
            "\u{feff}# file temperature\r\nCargo.toml 5\r\n\r\nb.xye 10 ! warm\r\n",
            "Cargo.toml,5\nb.xye;10",
            "'Cargo.toml'\tTemp= 5 K\n\"b.xye\"\ttemperature =10 (K)",
        ] {
            let list = here(text).unwrap();
            assert_eq!(list.x_axis, axis("temperature", Some("K"), &[5.0, 10.0]));
            let (own, others) = list.of_patterns(&[]).unwrap();
            assert_eq!(own, files(&["Cargo.toml", "b.xye"]), "{text}");
            assert!(others.is_empty());
        }
    }

    #[test]
    fn other_quantities_and_none() {
        let list = here("Cargo.toml P=1.5GPa\n001 P=-2e-1GPa").unwrap();
        assert_eq!(list.x_axis, axis("P", Some("GPa"), &[1.5, -0.2]));
        let list = here("Cargo.toml field = 3").unwrap();
        assert_eq!(list.x_axis, axis("field", None, &[3.0]));
        assert_eq!(
            here("Cargo.toml\nmy run.xye").unwrap_err().lines().count(),
            1
        );
        assert_eq!(here("Cargo.toml\n'my run.xye'").unwrap().x_axis, None);
    }

    #[test]
    fn a_line_has_a_file_of_each_pattern() {
        let list = here("Cargo.toml 1b.xye 300K\n2a.xye 2b.xye 290K").unwrap();
        assert_eq!(list.width(), 2);
        let (own, others) = list.of_patterns(&["edge".into(), "far".into()]).unwrap();
        assert_eq!(own, files(&["Cargo.toml", "2a.xye"]));
        assert_eq!(others[0].pattern, "far");
        assert_eq!(others[0].files, files(&["1b.xye", "2b.xye"]));
        assert!(list.of_patterns(&["edge".into()]).is_err());
    }

    #[test]
    fn what_is_not_a_list_is_told_with_its_line() {
        for (text, part) in [
            ("", "names no files"),
            ("# only\n", "names no files"),
            ("10.0 5.3\n10.1 5.4", "none of its files"),
            ("Cargo.toml 5\nb.xye", "line 2: no value"),
            ("Cargo.toml\nb.xye 5", "line 2: a value"),
            (
                "Cargo.toml 5K\nb.xye P=5GPa",
                "line 2: P (GPa), but temperature (K)",
            ),
            ("Cargo.toml 5K\nb.xye 5 C", "temperature (C)"),
            ("Cargo.toml 5 K cold", "line 1"),
            ("Cargo.toml 4,2", "line 1"),
            ("Cargo.toml T=cold", "line 1"),
            ("Cargo.toml T=nan", "line 1"),
            ("Cargo.toml =5", "line 1"),
            ("'Cargo.toml 5", "quote"),
        ] {
            let reason = here(text).unwrap_err();
            assert!(reason.contains(part), "{text:?}: {reason}");
        }
    }
}
