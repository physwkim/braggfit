//! Radii of ions from a table that the user has.

use std::fmt::{Result as Written, Write};
use std::path::PathBuf;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::ion::Species;
use crate::crystal::{CrystalError, refuse};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskRadii {
    /// A line for each radius: the ion, its coordination, a spin state where there is one, the
    /// radius in Å and, if known, a second radius: `Fe3+ VI HS 0.65 0.79`. None is built in.
    pub file: PathBuf,
    /// `Fe3+`, or `Fe` for all its charges; with a coordination and a spin state, `Fe3+ 6 HS`, only
    /// those. Two get the sums of their radii too.
    pub ions: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Radius {
    pub ion: String,
    /// In Arabic numbers, with what follows it in the file, as `4PL`.
    pub coordination: String,
    pub state: Option<String>,
    /// Å
    pub radius: f64,
    /// The second radius of the line, Å.
    pub other: Option<f64>,
    #[serde(skip)]
    species: Species,
}

/// Of a radius of the first ion and one of the second.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Sum {
    pub coordinations: [String; 2],
    /// Å
    pub distance: f64,
    /// Of the second radii.
    pub other: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Radii {
    pub radii: Vec<Radius>,
    pub sums: Vec<Sum>,
}

fn roman(text: &str) -> Option<u32> {
    let value = |c| match c {
        'I' => Some(1),
        'V' => Some(5),
        'X' => Some(10),
        _ => None,
    };
    let own: Option<Vec<u32>> = text.chars().map(value).collect();
    let own = own.filter(|own| !own.is_empty())?;
    let smaller = |i: usize| own.get(i + 1).is_some_and(|next| *next > own[i]);
    let signed = (0..own.len()).partition::<Vec<_>, _>(|i| smaller(*i));
    let sum = |at: Vec<usize>| at.iter().map(|i| own[*i]).sum::<u32>();
    sum(signed.1).checked_sub(sum(signed.0))
}

/// `VI`, `6`, `IVPL` and `4pl`, as `6` and `4PL`.
fn coordination(word: &str) -> Option<String> {
    let word = word.to_ascii_uppercase();
    let end = |own: &dyn Fn(char) -> bool| word.find(|c| !own(c)).unwrap_or(word.len());
    let digits = end(&|c| c.is_ascii_digit());
    let (number, rest) = if digits > 0 {
        (word[..digits].parse().ok()?, &word[digits..])
    } else {
        let letters = end(&|c| "IVX".contains(c));
        (roman(&word[..letters])?, &word[letters..])
    };
    let plain = (1..=24).contains(&number) && rest.chars().all(|c| c.is_ascii_alphabetic());
    plain.then(|| format!("{number}{rest}"))
}

fn words(line: &str) -> Vec<&str> {
    let parts = line.split(|c: char| c.is_whitespace() || matches!(c, ',' | ';'));
    parts.filter(|own| !own.is_empty()).collect()
}

fn row(line: &str) -> Option<Radius> {
    let words = words(line);
    let [ion, number, rest @ ..] = &words[..] else {
        return None;
    };
    let species = Species::read(ion).filter(|own| own.charge != 0)?;
    let (state, values) = match rest {
        [state, values @ ..] if state.parse::<f64>().is_err() => (Some(*state), values),
        _ => (None, rest),
    };
    let values: Option<Vec<f64>> = values.iter().map(|own| own.parse().ok()).collect();
    let (radius, other) = match values?[..] {
        [radius] => (radius, None),
        [radius, other] => (radius, Some(other)),
        _ => return None,
    };
    // A radius may be below zero, as that of a proton is.
    let sound = |own: f64| own.is_finite() && own.abs() < 5.0;
    (sound(radius) && other.is_none_or(sound)).then_some(())?;
    Some(Radius {
        ion: species.to_string(),
        coordination: coordination(number)?,
        state: state.map(str::to_ascii_uppercase),
        radius,
        other,
        species,
    })
}

fn table(text: &str) -> Result<Vec<Radius>, String> {
    let lines = text.trim_start_matches('\u{feff}').lines().enumerate();
    let lines = lines.filter(|(_, line)| {
        let line = line.trim();
        !line.is_empty() && !line.starts_with(['#', '!'])
    });
    lines
        .map(|(i, line)| {
            row(line).ok_or_else(|| {
                format!(
                    "line {}: an ion, its coordination and its radius are needed, as in \
                     “Fe3+ VI HS 0.65”",
                    i + 1
                )
            })
        })
        .collect()
}

fn chosen<'a>(table: &'a [Radius], asked: &str) -> Result<Vec<&'a Radius>, CrystalError> {
    let words = words(asked);
    let [ion, rest @ ..] = &words[..] else {
        return refuse("an ion is needed, as Fe3+");
    };
    let species = Species::asked(ion)?;
    let (number, state) = match rest {
        [] => (None, None),
        [number] => (Some(*number), None),
        [number, state] => (Some(*number), Some(state.to_ascii_uppercase())),
        _ => {
            return refuse(format!(
                "“{asked}” has more than ion, coordination and state"
            ));
        }
    };
    let number = match number.map(|own| (own, coordination(own))) {
        None => None,
        Some((_, Some(own))) => Some(own),
        Some((word, None)) => return refuse(format!("“{word}” is no coordination as 6 or VI")),
    };
    let fits = |own: &&Radius| {
        own.species.number == species.number
            && (species.charge == 0 || own.species.charge == species.charge)
            && number.as_ref().is_none_or(|number| {
                let plain = number.chars().all(|c| c.is_ascii_digit());
                let of_file = own.coordination.trim_end_matches(char::is_alphabetic);
                *number == own.coordination || (plain && number == of_file)
            })
            && (state.is_none() || own.state == state)
    };
    let found: Vec<_> = table.iter().filter(fits).collect();
    if found.is_empty() {
        return refuse(format!("the file has no radius of {asked}"));
    }
    Ok(found)
}

pub fn radii(asked: &AskRadii) -> Result<Radii, CrystalError> {
    if asked.ions.is_empty() {
        return refuse("no ion: give one as Fe3+");
    }
    let text = crate::io::text(&asked.file).map_err(|error| error.to_string());
    let table = text.and_then(|text| table(&text));
    let table = table.or_else(|why| refuse(format!("{}: {why}", asked.file.display())))?;
    let found: Result<Vec<_>, _> = asked.ions.iter().map(|own| chosen(&table, own)).collect();
    let found = found?;
    let mut sums = Vec::new();
    if let [first, second] = &found[..] {
        for a in first {
            sums.extend(second.iter().map(|b| Sum {
                coordinations: [a, b].map(|own| own.place()),
                distance: a.radius + b.radius,
                other: a.other.zip(b.other).map(|(a, b)| a + b),
            }));
        }
    }
    Ok(Radii {
        radii: found.into_iter().flatten().cloned().collect(),
        sums,
    })
}

impl Radius {
    fn place(&self) -> String {
        let state = self.state.iter().map(|own| format!(" {own}"));
        format!("{} {}", self.ion, self.coordination) + &state.collect::<String>()
    }
}

fn value(own: Option<f64>) -> String {
    own.map_or(String::new(), |own| format!("{own:>9.3}"))
}

impl Radii {
    pub(crate) fn write(&self, text: &mut String) -> Written {
        writeln!(text, "radii, Å")?;
        for own in &self.radii {
            let line = format!("{:14}{:>9.3}{}", own.place(), own.radius, value(own.other));
            writeln!(text, "{}", line.trim_end())?;
        }
        if !self.sums.is_empty() {
            writeln!(text, "\nsums, Å")?;
        }
        for own in &self.sums {
            let [a, b] = &own.coordinations;
            let (distance, other) = (own.distance, value(own.other));
            writeln!(text, "{a:14}{b:14}{distance:>9.3}{other}")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Made up, not of any table.
    const TABLE: &str = "\
# ion coordination state radius other
Fe3+ IV HS 0.5 0.6
Fe3+ VI LS 0.55 0.65
Fe+3,VI,HS,0.7,0.8
Fe2+ 6 HS 0.9 1
Cu2+ IVPL 0.6
O2- VI 1.5 1.4
";

    fn of(ions: &[&str]) -> Result<Vec<String>, CrystalError> {
        let table = table(TABLE).unwrap();
        let mut found = Vec::new();
        for own in ions {
            found.extend(chosen(&table, own)?.iter().map(|own| own.place()));
        }
        Ok(found)
    }

    #[test]
    fn coordinations_go_by_both_numbers() {
        for (roman, own) in [
            ("I", 1),
            ("IV", 4),
            ("VI", 6),
            ("IX", 9),
            ("XII", 12),
            ("XIV", 14),
        ] {
            assert_eq!(coordination(roman), Some(own.to_string()));
        }
        assert_eq!(coordination("IVPL").as_deref(), Some("4PL"));
        assert_eq!(coordination("4pl").as_deref(), Some("4PL"));
        for own in ["", "0", "HS", "6.5", "-6"] {
            assert_eq!(coordination(own), None, "{own}");
        }
    }

    #[test]
    fn an_ion_is_found_by_what_was_said_of_it() {
        assert_eq!(of(&["Fe"]).unwrap().len(), 4);
        assert_eq!(of(&["Fe3+"]).unwrap().len(), 3);
        assert_eq!(of(&["Fe3+ 6"]).unwrap(), ["Fe3+ 6 LS", "Fe3+ 6 HS"]);
        assert_eq!(of(&["Fe+3 VI hs"]).unwrap(), ["Fe3+ 6 HS"]);
        assert_eq!(of(&["Cu2+ 4"]).unwrap(), ["Cu2+ 4PL"]);
        for own in ["Cu2+ 4PY", "Cu3+", "Mn", "Fe3+ x", "Fe3+ 6 HS 1", ""] {
            assert!(of(&[own]).is_err(), "{own}");
        }
    }

    #[test]
    fn two_ions_get_their_distance() {
        let folder = std::env::temp_dir().join(format!("braggfit-radii-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let file = folder.join("radii.txt");
        std::fs::write(&file, TABLE).unwrap();
        let ions = vec!["Fe3+ 6 HS".into(), "O2-".into()];
        let found = radii(&AskRadii { file, ions }).unwrap();
        std::fs::remove_dir_all(&folder).unwrap();
        assert_eq!(found.sums.len(), 1);
        assert!((found.sums[0].distance - 2.2).abs() < 1.0e-12);
        assert!((found.sums[0].other.unwrap() - 2.2).abs() < 1.0e-12);
    }

    #[test]
    fn a_line_that_is_none_is_named() {
        for line in ["Fe3+ VI", "Fe VI 0.6", "Fe3+ VI HS LS 0.6", "Fe3+ VI 60"] {
            let text = format!("O2- VI 1.4\n{line}\n");
            assert!(table(&text).unwrap_err().starts_with("line 2"), "{line}");
        }
    }
}
