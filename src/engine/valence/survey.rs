//! The same questions on bond valences to a structure as its file has it, for comparing many.

use serde::{Deserialize, Serialize};

use super::{Energies, Instability, Ion, Probe, Species, ValenceTable, Valences};
use crate::engine::model::Phase;
use crate::engine::restraints::{as_given, volume};
use crate::engine::valence::charges::charges;
use crate::engine::{EngineError, unsupported};

/// The map of an ion, as [`Probe`] has it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Passing {
    /// That which may move by [`crate::engine::Charges::mobile`] if left out.
    pub ion: Option<Species>,
    /// What they lack is taken from [`Inquiry::ions`].
    pub energies: Option<Energies>,
    /// Longest distance that counts (Å)
    pub reach: f64,
    pub step: f64,
    pub above: f64,
}

/// What is asked of each structure.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Inquiry {
    /// Charges of atoms that a structure does not have are left out of account; those that neither
    /// this nor its file gives are looked for.
    pub valences: Valences,
    pub ions: Vec<Ion>,
    pub map: Option<Passing>,
}

/// How an ion gets through, as [`crate::engine::Landscape`] has it.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Passage {
    pub ion: Species,
    pub unit: &'static str,
    pub lowest: f64,
    /// As [`Passing::above`].
    pub above: f64,
    /// Share of the cell at most `above` over `lowest`, and its volume (Å³).
    pub share: f64,
    pub volume: f64,
    /// Over `lowest`.
    pub along: [f64; 3],
    /// Over `lowest`.
    pub directions: [f64; 3],
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Answer {
    /// As [`Valences::charges`] takes them.
    pub charges: std::collections::BTreeMap<String, i32>,
    /// What remains in the cell, and whether that counts as nothing.
    pub net: f64,
    pub neutral: bool,
    /// Of the atoms that [`Inquiry::valences`] names.
    pub named: Vec<String>,
    pub mobile: Option<Species>,
    /// `None` if there are no parameters of pairs.
    pub instability: Option<Result<Instability, String>>,
    pub passage: Option<Result<Passage, String>>,
}

impl Inquiry {
    /// Of the structure in the file of `phase`, whatever a refinement made of it.
    pub fn answer(&self, phase: &Phase) -> Result<Answer, EngineError> {
        let params = as_given(phase)?;
        let mut asked = self.valences.clone();
        let sites = &phase.structure.sites;
        (asked.charges).retain(|name, _| {
            (sites.iter()).any(|site| [&site.site_id, &site.element_symbol].contains(&name))
        });
        let named = asked.charges.keys().cloned().collect();
        let found = charges(phase, &params, &asked)?;
        let chosen = &found.choices[0];
        asked.charges.clone_from(&chosen.named);
        let told = |error: EngineError| error.to_string();
        let instability = (!asked.pairs.is_empty()).then(|| {
            let summed = asked.sums(phase, &params);
            summed.map(|(sums, _)| sums.instability).map_err(told)
        });
        let passage = self.map.as_ref().map(|map| {
            let ion = map.ion.clone().or_else(|| found.mobile.clone());
            let ion = ion.ok_or("no ion is likely to move: name one")?;
            let mut energies = map.energies.clone();
            if let Some(energies) = &mut energies {
                let table = ValenceTable {
                    pairs: Vec::new(),
                    ions: self.ions.clone(),
                };
                let species = asked.species(phase).map_err(told)?;
                table.complete(energies, &ion, phase, &species);
            }
            let probe = Probe {
                ion,
                valences: Valences {
                    reach: map.reach,
                    ..asked.clone()
                },
                energies,
                step: map.step,
                above: map.above,
            };
            let own = probe.map(phase, &params).map_err(told)?;
            Ok(Passage {
                ion: own.ion,
                unit: own.unit,
                lowest: own.lowest,
                above: own.above,
                share: own.share,
                volume: own.share * volume(phase, &params).map_err(told)?.value,
                along: own.along,
                directions: own.directions,
            })
        });
        Ok(Answer {
            net: chosen.net,
            neutral: found.neutral,
            named,
            mobile: found.mobile,
            charges: asked.charges,
            instability,
            passage,
        })
    }

    /// What no structure could answer.
    pub fn check(&self) -> Result<(), EngineError> {
        if let Some(map) = &self.map {
            if self.valences.pairs.is_empty() {
                return Err(unsupported("a map needs parameters of pairs".into()));
            }
            let sizes = [
                ("step", map.step),
                ("above", map.above),
                ("reach", map.reach),
            ];
            for (what, value) in sizes {
                if !(value.is_finite() && value > 0.0) {
                    return Err(unsupported(format!("{what} {value}: it has to be above 0")));
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::restraints::tests::phase;

    fn asked(pairs: &[&str]) -> Inquiry {
        Inquiry {
            valences: Valences {
                // No fluorite has the first two.
                charges: [("Zr", 4), ("O1", -2), ("F", -1)]
                    .map(|(name, charge)| (name.to_owned(), charge))
                    .into(),
                pairs: pairs.iter().map(|own| own.parse().unwrap()).collect(),
                ..Valences::default()
            },
            ..Inquiry::default()
        }
    }

    #[test]
    fn a_structure_is_judged_from_its_file_alone() {
        let phase = phase("fluorite");
        let bond = phase.cell()[0] * 3f64.sqrt() / 4.0;
        let without = asked(&[]).answer(&phase).unwrap();
        assert_eq!(without.charges["Ca"], 2);
        assert_eq!(without.named, ["F"]);
        assert_eq!((without.instability, without.passage), (None, None));
        // Each of the eight bonds is worth a quarter; the next fluorine lies farther than 4.5 Å.
        let r0 = bond + 0.37 * 0.25f64.ln();
        let mut wanted = asked(&[&format!("Ca2+ F- {r0} 0.37")]);
        wanted.map = Some(Passing {
            ion: None,
            energies: None,
            reach: 4.5,
            step: 0.3,
            above: 0.2,
        });
        let found = wanted.answer(&phase).unwrap();
        assert!(found.neutral && found.net.abs() < 1.0e-9);
        let own = found.instability.unwrap().unwrap();
        assert!(own.cell < 0.02, "{own:?}");
        let passage = found.passage.unwrap().unwrap();
        assert_eq!(passage.ion.to_string(), "F-");
        let volume = phase.cell()[0].powi(3);
        assert!((passage.volume - passage.share * volume).abs() < 1.0e-6 * volume);
        assert_eq!(passage.along[0], passage.along[2]);
    }

    #[test]
    fn what_is_lacking_is_said_and_the_rest_stays() {
        let phase = phase("fluorite");
        let mut wanted = asked(&["Li+ F- 1.36 0.37"]);
        wanted.map = Some(Passing {
            ion: "Li+".parse().ok(),
            energies: None,
            reach: 4.5,
            step: 0.5,
            above: 0.2,
        });
        let found = wanted.answer(&phase).unwrap();
        let reason = found.instability.unwrap().unwrap_err();
        assert!(reason.contains("Ca2+ F-"), "{reason}");
        assert!(found.passage.unwrap().is_ok());
        wanted.valences.pairs.clear();
        assert!(wanted.check().is_err());
    }
}
