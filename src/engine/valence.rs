//! Bond valence sums.

pub(crate) mod charges;
pub(crate) mod ions;
pub(crate) mod landscape;
pub(crate) mod survey;

use std::collections::BTreeMap;
use std::fmt;
use std::str::FromStr;

use phasesmith_io::CifAtomSite;
use serde::{Deserialize, Serialize};

use self::ions::{Ion, ValenceTable};
use self::landscape::{Energies, Probe, Well};
use crate::engine::model::{Params, Phase};
use crate::engine::restraints::{Estimate, Image, bonds, value};
use crate::engine::{EngineError, unsupported, upstream};

/// b (Å) of a pair given without one: Brown & Altermatt, Acta Cryst. B41 (1985) 244.
const SOFTNESS: f64 = 0.37;
/// The charge that the table of the IUCr gives where a source names none.
const ANY: i32 = 9;

/// Written as `La3+`, `Cl-`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Species {
    pub element: String,
    pub charge: i32,
}

impl fmt::Display for Species {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let sign = if self.charge < 0 { "-" } else { "+" };
        match self.charge.unsigned_abs() {
            1 => write!(f, "{}{sign}", self.element),
            size => write!(f, "{}{size}{sign}", self.element),
        }
    }
}

impl FromStr for Species {
    type Err = EngineError;

    fn from_str(text: &str) -> Result<Self, EngineError> {
        let wrong = || unsupported(format!("{text} is no ion: write it as La3+ or O2-"));
        let end = text.find(|c: char| !c.is_ascii_alphabetic());
        let (element, charge) = text.split_at(end.ok_or_else(wrong)?);
        let (digits, sign) = match charge.strip_suffix('+') {
            Some(digits) => (digits, 1),
            None => (charge.strip_suffix('-').ok_or_else(wrong)?, -1),
        };
        let size = match digits {
            "" => 1,
            _ => digits.parse::<u8>().map_err(|_| wrong())?,
        };
        if element.is_empty() || size == 0 {
            return Err(wrong());
        }
        Ok(Self {
            element: element.to_owned(),
            charge: sign * i32::from(size),
        })
    }
}

/// The valence of a bond of the length d is exp((r0 − d) / b): Brown & Altermatt, Acta Cryst. B41
/// (1985) 244.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Pair {
    pub cation: Species,
    pub anion: Species,
    /// Å
    pub r0: f64,
    /// Å
    pub b: f64,
    /// What the table says of its source; empty for one given by hand.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub source: String,
}

impl fmt::Display for Pair {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let Self {
            cation,
            anion,
            r0,
            b,
            ..
        } = self;
        write!(f, "{cation} {anion} {r0} {b}")
    }
}

/// `La3+ O2- 2.172 0.37`; without the last number b is 0.37.
impl FromStr for Pair {
    type Err = EngineError;

    fn from_str(text: &str) -> Result<Self, EngineError> {
        let wrong = || {
            unsupported(format!(
                "“{text}” is not of the form La3+ O2- 2.172 0.37: cation, anion, r0 and b in Å"
            ))
        };
        let number = |text: &str| text.parse::<f64>().map_err(|_| wrong());
        let words: Vec<&str> = text.split_whitespace().collect();
        let (cation, anion, r0, b) = match words[..] {
            [cation, anion, r0] => (cation, anion, r0, SOFTNESS),
            [cation, anion, r0, b] => (cation, anion, r0, number(b)?),
            _ => return Err(wrong()),
        };
        let pair = Self {
            cation: cation.parse()?,
            anion: anion.parse()?,
            r0: number(r0)?,
            b,
            source: String::new(),
        };
        pair.check()?;
        Ok(pair)
    }
}

impl Pair {
    fn check(&self) -> Result<(), EngineError> {
        let sizes = [self.r0, self.b];
        let (cation, anion) = (self.cation.charge, self.anion.charge);
        if sizes.iter().all(|v| v.is_finite() && *v > 0.0) && cation > 0 && anion < 0 {
            return Ok(());
        }
        Err(unsupported(format!(
            "bond valence parameters {self}: a cation, an anion and two lengths above 0 are needed"
        )))
    }
}

/// The words of a line of a CIF; a quote ends where white space follows it.
fn words(line: &str) -> Vec<&str> {
    let mut found = Vec::new();
    let mut rest = line.trim_start();
    while let Some(first) = rest.chars().next().filter(|c| *c != '#') {
        let end = match first {
            '\'' | '"' => (rest[1..].char_indices())
                .map(|(i, c)| (i + 1, c))
                .find(|(i, c)| {
                    *c == first && !rest[i + 1..].starts_with(|c: char| !c.is_whitespace())
                })
                .map_or(rest.len(), |(i, _)| i + 1),
            _ => rest.find(char::is_whitespace).unwrap_or(rest.len()),
        };
        found.push(&rest[..end]);
        rest = rest[end..].trim_start();
    }
    found
}

/// Reads the pairs of a CIF with the loop `_valence_param_…`, a line for each, as the IUCr
/// publishes them.
fn read_pairs(text: &str) -> Result<Vec<Pair>, EngineError> {
    const NAMES: [&str; 6] = [
        "_valence_param_atom_1",
        "_valence_param_atom_1_valence",
        "_valence_param_atom_2",
        "_valence_param_atom_2_valence",
        "_valence_param_ro",
        "_valence_param_b",
    ];
    let mut lines = (text.lines().enumerate())
        .map(|(i, line)| (i + 1, words(line)))
        .filter(|(_, words)| !words.is_empty())
        .skip_while(|(_, words)| !words[0].to_lowercase().starts_with("_valence_param_"))
        .peekable();
    let mut columns = Vec::new();
    while let Some((_, words)) = lines.next_if(|(_, words)| words[0].starts_with('_')) {
        columns.push(words[0].to_lowercase());
    }
    let place = |name: &str| columns.iter().position(|own| own == name);
    let missing = |name| unsupported(format!("no {name} in the bond valence parameters"));
    let mut places = [0; 6];
    for (place_of, name) in places.iter_mut().zip(NAMES) {
        *place_of = place(name).ok_or_else(|| missing(name))?;
    }
    let sources = ["_valence_param_ref_id", "_valence_param_details"].map(place);
    let mut pairs = Vec::new();
    for (number, words) in lines {
        if words[0].starts_with('_') || ["loop_", "data_"].iter().any(|w| words[0].starts_with(w)) {
            break;
        }
        let wrong =
            |why: &str| unsupported(format!("bond valence parameters, line {number}: {why}"));
        let word = |i: usize| {
            words
                .get(i)
                .copied()
                .ok_or_else(|| wrong("too few columns"))
        };
        let size = |i: usize| -> Result<f64, EngineError> {
            let text = word(i)?;
            let text = text.split('(').next().unwrap_or_default();
            text.parse().map_err(|_| wrong("a length is no number"))
        };
        let species = |element: usize, charge: usize| -> Result<Species, EngineError> {
            let charge = word(charge)?.trim_start_matches('+');
            Ok(Species {
                element: word(element)?.to_owned(),
                charge: charge.parse().map_err(|_| wrong("a charge is no number"))?,
            })
        };
        let [one, one_charge, other, other_charge, r0, b] = places;
        let source = (sources.iter().flatten())
            .filter_map(|&i| words.get(i))
            .filter(|word| !matches!(**word, "?" | "."))
            .map(|word| word.trim_matches(['\'', '"']))
            .collect::<Vec<_>>()
            .join(", ");
        pairs.push(Pair {
            cation: species(one, one_charge)?,
            anion: species(other, other_charge)?,
            r0: size(r0)?,
            b: size(b)?,
            source,
        });
    }
    if pairs.is_empty() {
        return Err(unsupported("no bond valence parameters in the file".into()));
    }
    Ok(pairs)
}

/// What bond valence sums need beside the structure.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Valences {
    /// By the label of an atom or by its element; the label goes first, and the CIF last. An atom
    /// with 0 takes no part.
    pub charges: BTreeMap<String, i32>,
    /// The first that fits counts. One for a charge that its source does not name fits if no other
    /// does.
    pub pairs: Vec<Pair>,
    /// Longest bond (Å)
    pub reach: f64,
}

impl Default for Valences {
    fn default() -> Self {
        Self {
            charges: BTreeMap::new(),
            pairs: Vec::new(),
            reach: 4.5,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Bond {
    pub to: Image,
    /// Å
    pub length: f64,
    /// As the neighbour fills its place, so that the sum is that of the bonds.
    pub valence: f64,
}

/// Of an atom that fills its place, whatever its occupancy.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ValenceSum {
    pub atom: String,
    pub charge: i32,
    pub sum: f64,
    /// From the structure alone: the parameters of the pairs count as exact.
    pub esd: Option<f64>,
    /// Shortest first.
    pub bonds: Vec<Bond>,
}

/// How far the sums miss the charges as a whole: Salinas-Sanchez et al., J. Solid State Chem. 100
/// (1992) 201, and the other forms that programs print. The atoms of the cell count as they fill
/// their places.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Instability {
    /// Root mean square over the atoms of the cell, the usual global instability index.
    pub cell: f64,
    /// Root mean square over the atoms of the list, each once.
    pub list: f64,
    /// Mean size of the misses over the atoms of the cell.
    pub mean: f64,
    /// The same with each miss as a share of the charge.
    pub relative: f64,
}

/// The sums of a phase.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BondValences {
    pub phase: String,
    pub atoms: Vec<ValenceSum>,
    /// Those that were used.
    pub pairs: Vec<Pair>,
    pub instability: Instability,
}

/// The charge of an atom, and the numbers of its partners with their pairs.
pub type Partners<'a> = (i32, Vec<(usize, &'a Pair)>);

fn no_parameters(lacking: &[String]) -> EngineError {
    unsupported(format!(
        "no bond valence parameters are given for {}",
        lacking.join(", ")
    ))
}

/// How much of each atom of the list is in the cell.
fn amounts(phase: &Phase, params: &Params) -> Result<Vec<f64>, EngineError> {
    let one = |site: &CifAtomSite| {
        let label = site.site_id.replace('/', "_");
        let cell = (phase.structure.space_group)
            .expand_sites(&[site.fractional_xyz], 1.0e-4)
            .map_err(upstream)?;
        let occupancy = value(params, &format!("{}/{label}/occ", phase.name))?;
        Ok(occupancy * cell.fractional_xyz.len() as f64)
    };
    phase.structure.sites.iter().map(one).collect()
}

impl Valences {
    fn charge(&self, label: &str, element: &str, of_cif: Option<i32>) -> Option<i32> {
        let given = self
            .charges
            .get(label)
            .or_else(|| self.charges.get(element));
        given.copied().or(of_cif)
    }

    fn pair(&self, cation: &Species, anion: &Species) -> Option<&Pair> {
        // Hydrogen and deuterium bond alike.
        let plain = |element: &str| if element == "D" { "H" } else { element }.to_lowercase();
        let same = |own: &Species, asked: &Species, any: bool| {
            plain(&own.element) == plain(&asked.element)
                && (own.charge == asked.charge || any && own.charge.abs() == ANY)
        };
        [false, true].into_iter().find_map(|any| {
            let fits =
                |pair: &&Pair| same(&pair.cation, cation, any) && same(&pair.anion, anion, any);
            self.pairs.iter().find(fits)
        })
    }

    fn check_names(&self, phase: &Phase) -> Result<(), EngineError> {
        let sites = &phase.structure.sites;
        let known = |name: &String| {
            (sites.iter()).any(|site| [&site.site_id, &site.element_symbol].contains(&name))
        };
        if let Some(name) = self.charges.keys().find(|name| !known(name)) {
            return Err(unsupported(format!("{} has no atom {name}", phase.name)));
        }
        Ok(())
    }

    /// Of each atom of the list.
    pub fn species(&self, phase: &Phase) -> Result<Vec<Species>, EngineError> {
        self.check_names(phase)?;
        let sites = &phase.structure.sites;
        let mut species = Vec::new();
        let mut unknown = Vec::new();
        for site in sites {
            match self.charge(&site.site_id, &site.element_symbol, site.charge) {
                Some(charge) => species.push(Species {
                    element: site.element_symbol.clone(),
                    charge,
                }),
                None => unknown.push(site.site_id.as_str()),
            }
        }
        if !unknown.is_empty() {
            return Err(unsupported(format!(
                "the charge of {} is not known: the CIF gives none",
                unknown.join(", ")
            )));
        }
        Ok(species)
    }

    /// Of each atom, in the order of [`Phase::sites`]: its charge, and the atoms of the opposite
    /// charge by number, with what a bond to them is worth.
    pub fn partners(&self, phase: &Phase) -> Result<Vec<Partners<'_>>, EngineError> {
        let species = self.species(phase)?;
        let mut lacking: Vec<String> = Vec::new();
        let mut found = Vec::new();
        for own in &species {
            let mut partners = Vec::new();
            for (at, other) in species.iter().enumerate() {
                if own.charge.signum() * other.charge.signum() != -1 {
                    continue;
                }
                let [cation, anion] = match own.charge > 0 {
                    true => [own, other],
                    false => [other, own],
                };
                match self.pair(cation, anion) {
                    Some(pair) => partners.push((at, pair)),
                    None => {
                        let name = format!("{cation} {anion}");
                        if !lacking.contains(&name) {
                            lacking.push(name);
                        }
                    }
                }
            }
            found.push((own.charge, partners));
        }
        match lacking.is_empty() {
            true => Ok(found),
            false => Err(no_parameters(&lacking)),
        }
    }

    /// The sums with their derivatives. `params` with the tied ones calculated.
    pub(crate) fn sums(
        &self,
        phase: &Phase,
        params: &Params,
    ) -> Result<(BondValences, Vec<Estimate>), EngineError> {
        if !(self.reach > 0.0 && self.reach <= 6.0) {
            return Err(unsupported(format!(
                "bonds up to {} Å: above 0 and up to 6 can be summed",
                self.reach
            )));
        }
        let sites = &phase.structure.sites;
        let species = self.species(phase)?;
        let index: BTreeMap<&str, usize> = (sites.iter().enumerate())
            .map(|(i, site)| (site.site_id.as_str(), i))
            .collect();
        let occupancies = (sites.iter())
            .map(|site| {
                let label = site.site_id.replace('/', "_");
                let name = format!("{}/{label}/occ", phase.name);
                Ok((value(params, &name)?, name))
            })
            .collect::<Result<Vec<_>, EngineError>>()?;
        let mut used: Vec<Pair> = Vec::new();
        let mut lacking: Vec<String> = Vec::new();
        let (mut atoms, mut slopes) = (Vec::new(), Vec::new());
        for ((site, own), around) in
            (sites.iter().zip(&species)).zip(bonds(phase, params, self.reach)?)
        {
            if own.charge == 0 {
                continue;
            }
            let mut sum = Estimate {
                value: 0.0,
                by: BTreeMap::new(),
            };
            let mut list = Vec::new();
            for (to, length) in around {
                let at = index[to.label.as_str()];
                let other = &species[at];
                if own.charge.signum() * other.charge.signum() != -1 {
                    continue;
                }
                let [cation, anion] = if own.charge > 0 {
                    [own, other]
                } else {
                    [other, own]
                };
                let Some(pair) = self.pair(cation, anion) else {
                    let name = format!("{cation} {anion}");
                    if !lacking.contains(&name) {
                        lacking.push(name);
                    }
                    continue;
                };
                if !used.contains(pair) {
                    used.push(pair.clone());
                }
                let whole = ((pair.r0 - length.value) / pair.b).exp();
                let (occupancy, name) = &occupancies[at];
                let valence = occupancy * whole;
                *sum.by.entry(name.clone()).or_insert(0.0) += whole;
                for (name, slope) in length.by {
                    *sum.by.entry(name).or_insert(0.0) -= valence * slope / pair.b;
                }
                sum.value += valence;
                list.push(Bond {
                    to,
                    length: length.value,
                    valence,
                });
            }
            atoms.push(ValenceSum {
                atom: site.site_id.clone(),
                charge: own.charge,
                sum: sum.value,
                esd: None,
                bonds: list,
            });
            slopes.push(sum);
        }
        if !lacking.is_empty() {
            return Err(no_parameters(&lacking));
        }
        if atoms.is_empty() {
            return Err(unsupported(format!(
                "no atom of {} has a charge",
                phase.name
            )));
        }
        let weights = amounts(phase, params)?;
        let mean = |weight: &dyn Fn(&ValenceSum) -> f64, of: &dyn Fn(f64, f64) -> f64| {
            let (mut sum, mut count) = (0.0, 0.0);
            for atom in &atoms {
                let charge = f64::from(atom.charge.abs());
                sum += weight(atom) * of((atom.sum - charge).abs(), charge);
                count += weight(atom);
            }
            sum / count
        };
        let in_cell = |atom: &ValenceSum| weights[index[atom.atom.as_str()]];
        let square = |missed: f64, _| missed.powi(2);
        let instability = Instability {
            cell: mean(&in_cell, &square).sqrt(),
            list: mean(&|_| 1.0, &square).sqrt(),
            mean: mean(&in_cell, &|missed, _| missed),
            relative: mean(&in_cell, &|missed, charge| missed / charge),
        };
        let found = BondValences {
            phase: phase.name.clone(),
            atoms,
            pairs: used,
            instability,
        };
        Ok((found, slopes))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::model::Param;
    use crate::engine::restraints::tests::{params, phase};

    fn valences(pairs: &[&str], charges: &[(&str, i32)]) -> Valences {
        Valences {
            charges: (charges.iter())
                .map(|(name, charge)| ((*name).to_owned(), *charge))
                .collect(),
            pairs: pairs.iter().map(|pair| pair.parse().unwrap()).collect(),
            ..Valences::default()
        }
    }

    /// Those of a phase with the occupancies, 1 unless given.
    fn at(phase: &Phase, occupancies: &[(&str, f64)]) -> Params {
        let mut all = params(phase);
        for site in &phase.structure.sites {
            let given = occupancies.iter().find(|(label, _)| *label == site.site_id);
            let own = Param {
                value: given.map_or(1.0, |(_, value)| *value),
                ..all.values().next().unwrap().clone()
            };
            all.insert(format!("p/{}/occ", site.site_id), own);
        }
        all
    }

    fn sums(asked: &Valences, phase: &Phase, params: &Params) -> BondValences {
        asked.sums(phase, params).unwrap().0
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1.0e-9 * b.abs().max(1.0), "{a} {b}");
    }

    #[test]
    fn fluorite_has_the_sums_of_its_eight_and_four_bonds() {
        let phase = phase("fluorite");
        let asked = valences(&["Ca2+ F- 1.842"], &[("Ca", 2), ("F1", -1)]);
        let found = sums(&asked, &phase, &at(&phase, &[]));
        let length = 5.4649 * 3.0_f64.sqrt() / 4.0;
        let bond = ((1.842 - length) / 0.37).exp();
        let [ca, f] = &found.atoms[..] else {
            panic!("{found:?}")
        };
        assert_eq!([ca.bonds.len(), f.bonds.len()], [8, 4]);
        close(ca.bonds[0].length, length);
        close(ca.sum, 8.0 * bond);
        close(f.sum, 4.0 * bond);
        let [ca_off, f_off] = [8.0 * bond - 2.0, 4.0 * bond - 1.0];
        let mean = (ca_off.powi(2) + 2.0 * f_off.powi(2)) / 3.0;
        close(found.instability.cell, mean.sqrt());
        let list = (ca_off.powi(2) + f_off.powi(2)) / 2.0;
        close(found.instability.list, list.sqrt());
        let [ca_off, f_off] = [ca_off.abs(), f_off.abs()];
        close(found.instability.mean, (ca_off + 2.0 * f_off) / 3.0);
        close(
            found.instability.relative,
            (ca_off / 2.0 + 2.0 * f_off) / 3.0,
        );
        assert_eq!(found.pairs, asked.pairs);
    }

    #[test]
    fn a_partly_filled_place_weakens_the_bonds_to_it_and_not_its_own() {
        let phase = phase("fluorite");
        let asked = valences(&["Ca2+ F- 1.842"], &[("Ca", 2), ("F", -1)]);
        let full = sums(&asked, &phase, &at(&phase, &[]));
        let part = sums(&asked, &phase, &at(&phase, &[("F1", 0.75)]));
        close(part.atoms[0].sum, 0.75 * full.atoms[0].sum);
        close(part.atoms[1].sum, full.atoms[1].sum);
        let off = |own: &BondValences, i: usize| {
            (own.atoms[i].sum - f64::from(own.atoms[i].charge.abs())).powi(2)
        };
        let mean = (off(&part, 0) + 1.5 * off(&part, 1)) / 2.5;
        close(part.instability.cell, mean.sqrt());
    }

    /// Every bond counts at both of its ends.
    #[test]
    fn cations_and_anions_of_a_cell_share_one_sum() {
        for (file, pairs, charges, many) in [
            (
                "corundum",
                &["Al3+ O2- 1.651"][..],
                &[("Al", 3), ("O", -2)][..],
                &[12.0, 18.0][..],
            ),
            (
                "general",
                &["Pb2+ O2- 2.112", "S6+ O2- 1.624 0.4"],
                &[("Pb", 2), ("S", 6), ("O", -2)],
                &[1.0, 1.0, 1.0],
            ),
        ] {
            let phase = phase(file);
            let last = phase.structure.sites.last().unwrap().site_id.clone();
            let filled = [(&*last, 0.6)];
            let found = sums(&valences(pairs, charges), &phase, &at(&phase, &filled));
            let mut whole = [0.0; 2];
            for (atom, many) in found.atoms.iter().zip(many) {
                let filled = if atom.atom == last { 0.6 } else { 1.0 };
                whole[usize::from(atom.charge < 0)] += many * filled * atom.sum;
            }
            assert!(whole[0] > 0.0, "{file}");
            close(whole[0], whole[1]);
        }
    }

    #[test]
    fn slopes_are_those_of_finite_differences() {
        for (file, pairs, charges) in [
            (
                "corundum",
                &["Al3+ O2- 1.651"][..],
                &[("Al", 3), ("O", -2)][..],
            ),
            (
                "general",
                &["Pb2+ O2- 2.112", "S6+ O2- 1.624 0.4"],
                &[("Pb", 2), ("S", 6), ("O", -2)],
            ),
        ] {
            let phase = phase(file);
            let asked = valences(pairs, charges);
            let params = at(&phase, &[("O1", 0.7)]);
            let (found, slopes) = asked.sums(&phase, &params).unwrap();
            for name in params.keys() {
                let at = |step: f64| {
                    let mut moved = params.clone();
                    moved.get_mut(name).unwrap().value += step;
                    sums(&asked, &phase, &moved)
                };
                let step = 1.0e-5;
                let (up, down) = (at(step), at(-step));
                for (i, atom) in found.atoms.iter().enumerate() {
                    let numeric = (up.atoms[i].sum - down.atoms[i].sum) / (2.0 * step);
                    let own = slopes[i].by.get(name).copied().unwrap_or(0.0);
                    assert!(
                        (own - numeric).abs() < 1.0e-5 * numeric.abs().max(1.0),
                        "{file} {} by {name}: {own} {numeric}",
                        atom.atom
                    );
                }
            }
        }
    }

    #[test]
    fn what_is_not_known_is_named() {
        let phase = phase("general");
        let params = at(&phase, &[]);
        let told = |asked: &Valences| asked.sums(&phase, &params).unwrap_err().to_string();
        let all = [("Pb", 2), ("S", 6), ("O", -2)];
        let of_pb = valences(&["Pb2+ O2- 2.112"], &all);
        assert!(told(&of_pb).contains("S6+ O2-"), "{}", told(&of_pb));
        let few = valences(&["Pb2+ O2- 2.112"], &all[..1]);
        assert!(
            told(&few).contains("the charge of S1, O1"),
            "{}",
            told(&few)
        );
        let none = valences(&[], &[("Fe", 3)]);
        assert!(told(&none).contains("no atom Fe"), "{}", told(&none));
        let without = valences(&["Pb2+ O2- 2.112"], &[("Pb", 2), ("S", 0), ("O", -2)]);
        assert_eq!(sums(&without, &phase, &params).atoms.len(), 2);
    }

    const TABLE: &str = "\
data_made_up\r
loop_\r
_valence_ref_id\r
_valence_ref_reference\r
a 'Made up, for a test'\r
loop_\r
_valence_param_atom_1\r
_valence_param_atom_1_valence\r
_valence_param_atom_2\r
_valence_param_atom_2_valence\r
_valence_param_Ro\r
_valence_param_B\r
_valence_param_ref_id\r
_valence_param_details\r
Pb 9 O -2 2.0 0.37 a ?\r
Pb 2 O -2 2.112(4) 0.35 b 'O'Neil's, long bonds' # a note\r
Pb 2 O -2 2.5 0.5 c .\r
H 1 O -2 0.9 0.4 a ?\r
\r
#END\r
";

    #[test]
    fn a_table_is_read_and_its_first_fitting_line_counts() {
        let pairs = read_pairs(TABLE).unwrap();
        assert_eq!(pairs.len(), 4);
        assert_eq!(pairs[1].to_string(), "Pb2+ O2- 2.112 0.35");
        assert_eq!(pairs[1].source, "b, O'Neil's, long bonds");
        assert_eq!([&*pairs[0].source, &*pairs[2].source], ["a", "c"]);
        let table = Valences {
            pairs,
            ..Valences::default()
        };
        let r0 = |cation: &str| {
            let [cation, anion] = [cation, "O2-"].map(|text| text.parse().unwrap());
            table.pair(&cation, &anion).map(|pair| pair.r0)
        };
        assert_eq!(r0("Pb2+"), Some(2.112));
        assert_eq!(r0("Pb4+"), Some(2.0));
        assert_eq!(r0("D+"), Some(0.9));
        assert_eq!(r0("S6+"), None);
        assert!(read_pairs("data_x\n").is_err());
        let short = TABLE.replace("H 1 O -2 0.9 0.4 a ?", "H 1 O");
        assert!(
            read_pairs(&short)
                .unwrap_err()
                .to_string()
                .contains("line 18")
        );
    }

    #[test]
    fn a_pair_is_written_as_it_is_read() {
        for text in ["La3+ O2- 2.172 0.37", "Na+ Cl- 2.15 0.4"] {
            assert_eq!(text.parse::<Pair>().unwrap().to_string(), text);
        }
        assert_eq!("Na+ Cl- 2.15".parse::<Pair>().unwrap().b, SOFTNESS);
        for wrong in [
            "La O2- 2.1",
            "O2- La3+ 2.1",
            "La3+ O2-",
            "La3+ O2- 0",
            "La3+ O2- 2.1 x",
            "La0+ O2- 2",
        ] {
            assert!(wrong.parse::<Pair>().is_err(), "{wrong}");
        }
    }
}
