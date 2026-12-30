//! Bond valence sums as text and for a client.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;
use std::str::FromStr;

pub use crate::engine::Bond;
use crate::engine::{
    BondValences, Charges, Choice, Instability, Pair, Species, ValenceTable, Valences,
};
use crate::project::{Command, Project, Reply};
use serde_json::{Value, json};

use crate::mcp::view::{phase_of, words};

/// A bond of a smaller valence is counted and not listed.
pub const LISTED: f64 = 0.02;

pub const CHARGES: &str = "La=3, B1=-1";
pub const PAIRS: &str = "La3+ O2- 2.172 0.37; Al3+ O2- 1.651";

/// Reads `La=3, B1=-1`: an element or the label of an atom, and its charge.
pub fn charges(text: &str) -> Result<BTreeMap<String, i32>, String> {
    named(text, "La=3")
}

pub(crate) fn named<T: FromStr>(text: &str, example: &str) -> Result<BTreeMap<String, T>, String> {
    let one = |part: &str| {
        let form = || format!("“{part}” is not of the form {example}");
        let (name, value) = part.split_once('=').ok_or_else(form)?;
        let value = value.trim().parse().map_err(|_| form())?;
        Ok((name.trim().to_owned(), value))
    };
    let parts = text.split([',', ';']).map(str::trim);
    parts.filter(|part| !part.is_empty()).map(one).collect()
}

/// Reads pairs with a `;` between them.
pub fn pairs(text: &str) -> Result<Vec<Pair>, String> {
    let parts = text.split(';').map(str::trim);
    let parts = parts.filter(|part| !part.is_empty());
    parts
        .map(|part| part.parse().map_err(|error| format!("{error}")))
        .collect()
}

/// A CIF of the IUCr, or lines of ions and pairs.
pub fn read(path: &Path) -> Result<ValenceTable, String> {
    let told = |error: String| format!("{}: {error}", path.display());
    let text = crate::io::text(path).map_err(|error| told(error.to_string()))?;
    ValenceTable::read(&text).map_err(|error| told(error.to_string()))
}

#[derive(Clone, Debug, PartialEq)]
pub struct Summed {
    pub revision: u64,
    pub found: BondValences,
}

/// Of `phase`, which may be left out when there is only one.
pub fn valences(
    project: &Project,
    revision: Option<u64>,
    phase: Option<&str>,
    asked: Valences,
) -> Result<Summed, String> {
    let snapshot = crate::mcp::view::shown(project, revision)?;
    let request = Command::Valences {
        revision: Some(snapshot.revision),
        phase: phase_of(&snapshot, phase)?.name,
        asked: Box::new(asked),
    };
    let Reply::Valences { snapshot, found } = project.execute(request).map_err(words)? else {
        unreachable!("the reply to this request");
    };
    Ok(Summed {
        revision: snapshot.revision,
        found,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct Charged {
    pub revision: u64,
    pub found: Charges,
}

/// `asked` has the charges that are known, and the pairs if the sums are to choose.
pub fn find_charges(
    project: &Project,
    revision: Option<u64>,
    phase: Option<&str>,
    asked: Valences,
) -> Result<Charged, String> {
    let snapshot = crate::mcp::view::shown(project, revision)?;
    let request = Command::Charges {
        revision: Some(snapshot.revision),
        phase: phase_of(&snapshot, phase)?.name,
        asked: Box::new(asked),
    };
    let Reply::Charges { snapshot, found } = project.execute(request).map_err(words)? else {
        unreachable!("the reply to this request");
    };
    Ok(Charged {
        revision: snapshot.revision,
        found,
    })
}

/// As [`charges`] reads them.
pub fn line(choice: &Choice) -> String {
    let parts: Vec<String> = (choice.named.iter())
        .map(|(name, charge)| format!("{name}={charge}"))
        .collect();
    parts.join(", ")
}

impl Charged {
    /// Each choice with what speaks for it.
    pub fn choices(&self) -> impl Iterator<Item = (&Choice, String)> {
        self.found.choices.iter().map(|own| {
            let mut words = match self.found.neutral {
                true => "neutral".to_owned(),
                false => format!("not neutral, {:+.2} in the cell", own.net),
            };
            if let Some(index) = own.instability {
                let _ = write!(words, ", instability index {index:.4}");
            }
            (own, words)
        })
    }

    pub fn mobile(&self) -> String {
        match &self.found.mobile {
            Some(ion) => format!("the ion that may move, a guess: {ion}"),
            None => "no ion is likely to move".to_owned(),
        }
    }

    pub fn text(&self) -> String {
        let mut text = format!("# charges of {}, the likeliest first\n", self.found.phase);
        for (own, words) in self.choices() {
            let _ = writeln!(text, "{}  # {words}", line(own));
        }
        let _ = writeln!(text, "# {}", self.mobile());
        text
    }

    pub fn shown(&self) -> Value {
        let choices = self.found.choices.iter().map(|own| {
            json!({
                "charges": own.named,
                "net_charge_of_the_cell": (own.net * 1.0e4).round() / 1.0e4,
                "global_instability_index": own.instability,
            })
        });
        json!({
            "revision": self.revision,
            "phase": self.found.phase,
            "neutral": self.found.neutral,
            "choices": choices.collect::<Vec<_>>(),
            "mobile_ion": self.found.mobile.as_ref().map(ToString::to_string),
        })
    }
}

pub fn source(pair: &Pair) -> String {
    match &*pair.source {
        "" => "given by hand".to_owned(),
        source => format!("source {source}"),
    }
}

/// Each form of the instability index with what it is.
pub fn indices(own: &Instability) -> [(String, &'static str); 4] {
    [
        (
            format!("{:.4}", own.cell),
            "root mean square over the atoms of the cell",
        ),
        (
            format!("{:.4}", own.list),
            "root mean square over the atoms of the list",
        ),
        (
            format!("{:.4}", own.mean),
            "mean of |sum − charge| over the atoms of the cell",
        ),
        (
            format!("{:.2} %", 100.0 * own.relative),
            "the same as a share of the charge",
        ),
    ]
}

impl Summed {
    pub fn text(&self) -> String {
        let BondValences {
            phase,
            atoms,
            pairs,
            instability,
        } = &self.found;
        let mut text = format!("# bond valence sums of {phase}, in valence units\n");
        for pair in pairs {
            let Pair {
                cation,
                anion,
                r0,
                b,
                ..
            } = pair;
            let source = source(pair);
            let _ = writeln!(text, "# {cation} {anion}: r0 {r0} Å, b {b} Å, {source}");
        }
        for atom in atoms {
            let esd = (atom.esd).map_or_else(|| "-".to_owned(), |esd| format!("{esd:.4}"));
            let _ = writeln!(
                text,
                "{:<8} charge {:+}  sum {:.4}  esd {esd}",
                atom.atom, atom.charge, atom.sum
            );
            let (listed, weak): (Vec<_>, Vec<_>) =
                (atom.bonds.iter()).partition(|bond| bond.valence >= LISTED);
            for bond in listed {
                let _ = writeln!(
                    text,
                    "  {:.4} at {:.4} Å  {}",
                    bond.valence, bond.length, bond.to
                );
            }
            if !weak.is_empty() {
                let sum: f64 = weak.iter().map(|bond| bond.valence).sum();
                let _ = writeln!(
                    text,
                    "  {sum:.4} in {} bonds below {LISTED} each",
                    weak.len()
                );
            }
        }
        for (value, what) in indices(instability) {
            let _ = writeln!(text, "global instability index {value}  {what}");
        }
        text
    }

    pub fn shown(&self) -> Value {
        let round = |value: f64| (value * 1.0e4).round() / 1.0e4;
        let species = |own: &Species| own.to_string();
        let index = &self.found.instability;
        let atoms = self.found.atoms.iter().map(|atom| {
            let listed = atom.bonds.iter().filter(|bond| bond.valence >= LISTED);
            let listed: Vec<Value> = listed
                .map(|bond| {
                    json!({
                        "to": bond.to.to_string(),
                        "length": round(bond.length),
                        "valence": round(bond.valence),
                    })
                })
                .collect();
            json!({
                "atom": atom.atom,
                "charge": atom.charge,
                "sum": round(atom.sum),
                "esd": atom.esd,
                "weaker_bonds": atom.bonds.len() - listed.len(),
                "bonds": listed,
            })
        });
        let pairs = self.found.pairs.iter().map(|pair| {
            json!({
                "cation": species(&pair.cation),
                "anion": species(&pair.anion),
                "r0": pair.r0,
                "b": pair.b,
                "source": source(pair),
            })
        });
        json!({
            "revision": self.revision,
            "phase": self.found.phase,
            "atoms": atoms.collect::<Vec<_>>(),
            "pairs": pairs.collect::<Vec<_>>(),
            "global_instability_index": round(index.cell),
            "other_forms_of_the_index": {
                "root_mean_square_over_the_list": round(index.list),
                "mean_miss_over_the_cell": round(index.mean),
                "mean_miss_as_share_of_the_charge": round(index.relative),
            },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn charges_and_pairs_are_read_from_a_line() {
        let read = charges("La=3, B1 = -1;").unwrap();
        assert_eq!(read, [("La".into(), 3), ("B1".into(), -1)].into());
        assert!(charges("La3").is_err() && charges("La=x").is_err());
        assert_eq!(charges(CHARGES).unwrap().len(), 2);
        assert_eq!(pairs(PAIRS).unwrap().len(), 2);
        assert!(pairs("").unwrap().is_empty());
        assert!(pairs("La O 2.1").is_err());
    }
}
