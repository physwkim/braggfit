//! Bond valence parameters from what is known of single ions, for the pairs that no table has.

use phasesmith_crystallography::xray_species_metadata;
use serde::{Deserialize, Serialize};

use super::{Energies, Pair, Species, Well, read_pairs};
use crate::engine::model::Phase;
use crate::engine::{EngineError, unsupported};

/// The softness differences that the polynomials are used for: beyond them the one of fifth order
/// turns back or runs away.
const FITTED: std::ops::RangeInclusive<f64> = -0.05..=0.3;

/// A line of a table of ions, such as `Li+ 0.1 0.59 4` or `O2- 0.2 1.4`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Ion {
    pub species: Species,
    /// Absolute softness (1/eV)
    pub softness: f64,
    /// Å; those of an anion and a cation add up to the usual length of a bond.
    pub radius: f64,
    /// The usual number of bonds of a cation; an anion needs none.
    pub coordination: Option<f64>,
}

/// What a user's file has on bond valences.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ValenceTable {
    /// Those that the file gives, then those that follow from its ions.
    pub pairs: Vec<Pair>,
    pub ions: Vec<Ion>,
}

/// Electrons of the outer shell of an element of the p block.
fn of_p_block(element: &str) -> Option<i32> {
    let number = i32::from(xray_species_metadata(element)?.atomic_number);
    let blocks = [(5, 9), (13, 17), (31, 35), (49, 53), (81, 85)];
    let block = blocks.iter().find(|(a, b)| (*a..=*b).contains(&number))?;
    Some(number - block.0 + 3)
}

/// b (Å) from the softness of the anion less that of the cation (1/eV): Chen & Adams, IUCrJ 4
/// (2017) 614, section 1.3.
fn from_softness(cation: &Species, anion: &Species, difference: f64) -> f64 {
    let chalcogenide = anion.charge == -2 && of_p_block(&anion.element) == Some(6);
    let highest = of_p_block(&cation.element) == Some(cation.charge);
    let polynomial: &[f64] = match highest && chalcogenide {
        true => &[0.2946, 0.8287, 1.9108],
        false => &[0.5009, -2.1316, 10.428, 198.75, -1384.2, 2479.6],
    };
    let raised = |sum: f64, term: &f64| sum * difference + term;
    polynomial.iter().rev().fold(0.0, raised)
}

impl Ion {
    fn read(words: &[&str]) -> Option<Self> {
        let (species, numbers) = words.split_first()?;
        let species: Species = species.parse().ok()?;
        let numbers = numbers.iter().map(|word| word.parse::<f64>());
        let numbers = numbers.collect::<Result<Vec<_>, _>>().ok()?;
        let (softness, radius, coordination) = match numbers[..] {
            [softness, radius] if species.charge < 0 => (softness, radius, None),
            [softness, radius, coordination] => (softness, radius, Some(coordination)),
            _ => return None,
        };
        let sizes = [softness, radius, coordination.unwrap_or(1.0)];
        let sound = sizes.iter().all(|v| v.is_finite() && *v > 0.0);
        sound.then_some(Self {
            species,
            softness,
            radius,
            coordination,
        })
    }

    /// The usual length has the share of the charge that falls on each of the usual bonds.
    fn pair(&self, anion: &Self) -> Option<Pair> {
        let difference = anion.softness - self.softness;
        let coordination = self.coordination?;
        if !FITTED.contains(&difference) {
            return None;
        }
        let b = from_softness(&self.species, &anion.species, difference);
        let share = f64::from(self.species.charge) / coordination;
        let r0 = self.radius + anion.radius + b * share.ln();
        let round = |value: f64| (value * 1.0e4).round() / 1.0e4;
        (r0 > 0.0).then(|| Pair {
            cation: self.species.clone(),
            anion: anion.species.clone(),
            r0: round(r0),
            b: round(b),
            source: "softness and radii of the ions".into(),
        })
    }
}

impl ValenceTable {
    /// A CIF as the IUCr publishes it, or lines of ions, `Li+ 0.1 0.59 4`, and of pairs,
    /// `Li+ O2- 1.17 0.52`.
    pub fn read(text: &str) -> Result<Self, EngineError> {
        let is_cif = |line: &str| {
            let line = line.trim_start().to_lowercase();
            ["data_", "loop_", "_"]
                .iter()
                .any(|own| line.starts_with(own))
        };
        if text.lines().any(is_cif) {
            return Ok(Self {
                pairs: read_pairs(text)?,
                ions: Vec::new(),
            });
        }
        let mut table = Self::default();
        for (number, line) in text.lines().enumerate() {
            let line = line.split('#').next().unwrap_or_default();
            let words: Vec<&str> = line.split_whitespace().collect();
            if words.is_empty() {
                continue;
            }
            let wrong = |why: &str| {
                let line = number + 1;
                unsupported(format!("bond valence parameters, line {line}: {why}"))
            };
            if words.get(1).is_some_and(|w| w.parse::<Species>().is_ok()) {
                let mut pair: Pair =
                    (line.parse()).map_err(|error: EngineError| wrong(&error.to_string()))?;
                pair.source = "table".into();
                table.pairs.push(pair);
                continue;
            }
            let ion = Ion::read(&words).ok_or_else(|| {
                wrong(
                    "an ion is written as Li+ 0.1 0.59 4: softness (1/eV), radius (Å) and, of a \
                     cation, the number of its bonds, all above 0",
                )
            })?;
            if table.ions.iter().any(|own| own.species == ion.species) {
                return Err(wrong(&format!("{} is there twice", ion.species)));
            }
            table.ions.push(ion);
        }
        let (cations, anions): (Vec<&Ion>, Vec<&Ion>) =
            table.ions.iter().partition(|own| own.species.charge > 0);
        let made = (cations.iter()).flat_map(|own| anions.iter().filter_map(|to| own.pair(to)));
        let made: Vec<Pair> = made.collect();
        table.pairs.extend(made);
        match table.pairs.is_empty() {
            true => Err(unsupported("no bond valence parameters in the file".into())),
            false => Ok(table),
        }
    }

    /// Adds to `energies` what the table has and they lack for an ion that goes through `phase`,
    /// whose atoms are `species`: the lowest energy is at the usual length of a bond.
    pub fn complete(
        &self,
        energies: &mut Energies,
        ion: &Species,
        phase: &Phase,
        species: &[Species],
    ) {
        let radius = |asked: &Species| {
            let own = self.ions.iter().find(|own| own.species == *asked);
            own.map(|own| own.radius)
        };
        let Some(own) = radius(ion) else {
            return;
        };
        energies.radii.entry(ion.element.clone()).or_insert(own);
        for (site, other) in phase.sites().iter().zip(species) {
            let Some(theirs) = radius(other) else {
                continue;
            };
            if other.charge.signum() != ion.charge.signum() {
                if !(energies.wells.iter()).any(|well| well.counterion == *other) {
                    energies.wells.push(Well {
                        counterion: other.clone(),
                        length: own + theirs,
                        depth: None,
                    });
                }
            } else if other.element != ion.element && !energies.radii.contains_key(&site.element) {
                // An element can be there with two charges.
                let radii = &mut energies.radii;
                radii.entry(site.label.clone()).or_insert(theirs);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::restraints::tests::phase;

    // Round numbers, made up.
    const IONS: &str = "# made up\nLi+ 0.1 0.6 4\nP5+ 0.15 0.2 4 # tetrahedra\nNa+ 0.1 1 6\n\
                        O2- 0.2 1.4\nCl- 0.2 1.8\nTe2- 0.9 2.2\nNa+ O2- 1.7 0.4\n";

    #[test]
    fn a_bond_of_the_usual_length_has_its_share_of_the_charge() {
        let table = ValenceTable::read(IONS).unwrap();
        let find = |cation: &str, anion: &str| {
            let [cation, anion] = [cation, anion].map(|own| own.parse::<Species>().unwrap());
            let mut own = table.pairs.iter();
            own.find(|own| own.cation == cation && own.anion == anion)
        };
        let at = |pair: &Pair, length: f64| ((pair.r0 - length) / pair.b).exp();
        let lithium = find("Li+", "O2-").unwrap();
        assert!((at(lithium, 2.0) - 0.25).abs() < 1.0e-3, "{lithium}");
        // The polynomial at 0.1 by hand: 0.5009 − 0.21316 + 0.10428 + 0.19875 − 0.13842 + 0.0248.
        assert!((lithium.b - 0.4771).abs() < 1.0e-4, "{lithium}");
        let phosphorus = find("P5+", "O2-").unwrap();
        assert!((at(phosphorus, 1.6) - 1.25).abs() < 5.0e-3, "{phosphorus}");
        // 0.2946 + 0.0414 + 0.0048 with an oxide only.
        assert!((phosphorus.b - 0.3408).abs() < 1.0e-4, "{phosphorus}");
        let chloride = find("P5+", "Cl-").unwrap();
        assert!((chloride.b - 0.4374).abs() < 2.0e-4, "{chloride}");
        assert_eq!(find("Na+", "O2-").unwrap().to_string(), "Na+ O2- 1.7 0.4");
        assert_eq!(find("Li+", "Te2-"), None);
    }

    #[test]
    fn a_wrong_line_is_named() {
        for (text, part) in [
            ("O2- 0.2 1.4\nLi+ 0.1 0.6\n", "line 2"),
            ("O2- 0.2 1.4\nO2- 0.2 1.3\n", "O2- is there twice"),
            ("Li+ -0.1 0.6 4\n", "line 1"),
            ("Li+ O2- x\n", "line 1"),
            ("O2- 0.2 1.4\n", "no bond valence parameters"),
            ("data_x\n", "_valence_param"),
        ] {
            let told = ValenceTable::read(text).unwrap_err().to_string();
            assert!(told.contains(part), "{part} in {told}");
        }
    }

    #[test]
    fn a_table_fills_in_what_an_energy_lacks() {
        let table = ValenceTable::read("Ca2+ 0.05 1.1 8\nF- 0.1 1.3\nLi+ 0.1 0.6 4\n").unwrap();
        let phase = phase("fluorite");
        let of = |site: &str| match site {
            "Ca" => "Ca2+".parse().unwrap(),
            _ => "F-".parse::<Species>().unwrap(),
        };
        let sites = phase.sites().into_iter();
        let species: Vec<Species> = sites.map(|site| of(&site.element)).collect();
        let mut energies = Energies {
            wells: Vec::new(),
            radii: [("Li".to_owned(), 0.7)].into(),
            screening: None,
        };
        table.complete(&mut energies, &"Li+".parse().unwrap(), &phase, &species);
        let [well] = &energies.wells[..] else {
            panic!("{energies:?}")
        };
        assert!((well.length - 1.9).abs() < 1.0e-12 && well.depth.is_none());
        // What is given by hand stays.
        assert_eq!(energies.radii["Li"], 0.7);
        assert!(energies.radii.values().any(|own| *own == 1.1));
    }
}
