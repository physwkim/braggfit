//! The charges of the atoms from what they are and what is around them.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::{Species, Valences};
use crate::engine::model::{Params, Phase};
use crate::engine::restraints::{bonds, value};
use crate::engine::{EngineError, unsupported};

/// Known positive charges of the elements, the most frequent first.
const POSITIVE: &str = "H 1;Li 1;Na 1;K 1;Rb 1;Cs 1;Fr 1;Be 2;Mg 2;Ca 2;Sr 2;Ba 2;Ra 2;B 3;Al 3;\
    Ga 3;In 3 1;Tl 1 3;C 4 3 2 1;Si 4;Ge 4 2;Sn 4 2;Pb 2 4;N 5 3;P 5 3;As 5 3;Sb 3 5;Bi 3 5;S 6 4;\
    Se 4 6;Te 4 6;Cl 7 5 3 1;Br 5 7;I 5 7;Xe 2 4 6;Sc 3;Ti 4 3 2;V 5 4 3 2;Cr 3 6 2 4;\
    Mn 2 4 3 7;Fe 3 2;Co 2 3 4;Ni 2 3 4;Cu 2 1 3;Ag 1;Au 1 3;Zn 2;Cd 2;Hg 2 1;Y 3;Zr 4;Hf 4;\
    Nb 5 4 3;Ta 5;Mo 6 4 5 3;W 6 4 5;Tc 4 7;Re 7 6 4 5;Ru 4 3 5 6;Rh 3 4;Pd 2 4;Os 4 6 8;Ir 4 3 5;\
    Pt 2 4;La 3;Ce 3 4;Pr 3 4;Nd 3;Pm 3;Sm 3 2;Eu 3 2;Gd 3;Tb 3 4;Dy 3;Ho 3;Er 3;Tm 3;Yb 3 2;\
    Lu 3;Ac 3;Th 4;Pa 5 4;U 6 4 5;Np 5 4 6;Pu 4 3;Am 3;Cm 3";

/// Elements that are also anions: the charge, the electronegativity (Pauling) and the covalent
/// radius (Å; Cordero et al., Dalton Trans. (2008) 2832).
const NEGATIVE: [(&str, i32, f64, f64); 16] = [
    ("F", -1, 3.98, 0.57),
    ("O", -2, 3.44, 0.66),
    ("Cl", -1, 3.16, 1.02),
    ("N", -3, 3.04, 0.71),
    ("Br", -1, 2.96, 1.20),
    ("I", -1, 2.66, 1.39),
    ("S", -2, 2.58, 1.05),
    ("C", -4, 2.55, 0.76),
    ("Se", -2, 2.55, 1.20),
    ("H", -1, 2.20, 0.31),
    ("P", -3, 2.19, 1.07),
    ("As", -3, 2.18, 1.19),
    ("Te", -2, 2.10, 1.38),
    ("Sb", -3, 2.05, 1.39),
    ("Bi", -3, 2.02, 1.48),
    ("Si", -4, 1.90, 1.11),
];
/// Not an anion, and bonded to hydrogen it leaves it the negative charge.
const BORON: (f64, f64) = (2.04, 0.84);

/// Those that go through crystals, the likeliest first.
const MOBILE: [(&str, i32); 16] = [
    ("Li", 1),
    ("Na", 1),
    ("Ag", 1),
    ("Cu", 1),
    ("K", 1),
    ("F", -1),
    ("Cl", -1),
    ("Br", -1),
    ("I", -1),
    ("Rb", 1),
    ("Cs", 1),
    ("Mg", 2),
    ("Zn", 2),
    ("Ca", 2),
    ("O", -2),
    ("S", -2),
];

/// Bonded are atoms nearer than this many sums of their covalent radii.
const BONDED: f64 = 1.2;
/// The longest distance (Å) that is looked at.
const REACH: f64 = 3.5;
/// What may remain of the positive charge in a neutral crystal, for occupancies are rounded.
const NEUTRAL: f64 = 0.01;
const MOST: usize = 100_000;
/// So many neutral choices are tried with bond valences, and so many choices are told of.
const TRIED: usize = 40;
const TOLD: usize = 5;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Choice {
    /// Of each atom, in the order of [`Phase::sites`].
    pub charges: Vec<i32>,
    /// The same as [`Valences::charges`] takes them.
    pub named: BTreeMap<String, i32>,
    /// What remains in the cell; the occupancies count.
    pub net: f64,
    /// The usual global instability index, if pairs with all parameters are given.
    pub instability: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Charges {
    pub phase: String,
    /// The first is the one to take.
    pub choices: Vec<Choice>,
    /// Whether anything of [`Self::choices`] is neutral.
    pub neutral: bool,
    /// A guess for the first choice, by the element and its bonds alone.
    pub mobile: Option<Species>,
}

fn is(element: &str, name: &str) -> bool {
    let own = if element.eq_ignore_ascii_case("D") {
        "H"
    } else {
        element
    };
    own.eq_ignore_ascii_case(name)
}

fn positive(element: &str) -> Vec<i32> {
    let own = POSITIVE
        .split(';')
        .map(|entry| entry.split_whitespace().collect::<Vec<_>>())
        .find(|words| is(element, words[0]));
    own.map_or_else(Vec::new, |words| {
        words[1..].iter().filter_map(|n| n.parse().ok()).collect()
    })
}

fn negative(element: &str) -> Option<(i32, f64, f64)> {
    let own = NEGATIVE.iter().find(|own| is(element, own.0));
    own.map(|&(_, charge, attraction, radius)| (charge, attraction, radius))
}

/// Attraction of electrons and radius of those between which a bond decides the sign.
fn covalent(element: &str) -> Option<(f64, f64)> {
    match is(element, "B") {
        true => Some(BORON),
        false => negative(element).map(|(_, attraction, radius)| (attraction, radius)),
    }
}

struct Site {
    element: String,
    /// How much of it is in the cell.
    amount: f64,
    /// The most frequent first.
    allowed: Vec<i32>,
    /// Whether it is bonded to a cation such as S in a sulphate.
    held: bool,
    nearest: f64,
}

fn sites(phase: &Phase, params: &Params) -> Result<Vec<Site>, EngineError> {
    let all = &phase.structure.sites;
    let amounts = super::amounts(phase, params)?;
    let occupancy = |label: &str| {
        let label = label.replace('/', "_");
        value(params, &format!("{}/{label}/occ", phase.name))
    };
    let mut found = Vec::new();
    for ((site, around), amount) in (all.iter().zip(bonds(phase, params, REACH)?)).zip(amounts) {
        let element = &site.element_symbol;
        let own = covalent(element);
        // The other atoms of the same element that it is bonded to, and whether it is bonded to one
        // that attracts electrons more, or less.
        let (mut alike, mut gives, mut takes) = (0, false, false);
        let mut nearest = f64::INFINITY;
        let here = occupancy(&site.site_id)?;
        for (to, length) in around {
            let there = all.iter().find(|site| site.site_id == to.label);
            let Some(there) = there else { continue };
            // Places of which only one is filled at a time.
            if length.value < 1.0 && here + occupancy(&there.site_id)? <= 1.0 + NEUTRAL {
                continue;
            }
            nearest = nearest.min(length.value);
            let (Some(own), Some(other)) = (own, covalent(&there.element_symbol)) else {
                continue;
            };
            if length.value > BONDED * (own.1 + other.1) {
                continue;
            }
            match is(element, &there.element_symbol) || own.0 == other.0 {
                true => alike += 1,
                false if other.0 > own.0 => gives = true,
                false => takes = true,
            }
        }
        let allowed = match negative(element) {
            Some((charge, ..)) if !gives => vec![(charge + alike).min(0)],
            _ => positive(element),
        };
        if allowed.is_empty() {
            return Err(unsupported(format!(
                "no charge is known for {element} of {}: give it",
                site.site_id
            )));
        }
        // P in a pair of PS3 has one bond to its like.
        let shared = match own {
            Some(_) if gives && !is(element, "C") && !is(element, "B") => alike,
            _ => 0,
        };
        found.push(Site {
            element: element.clone(),
            amount,
            allowed: (allowed.iter().map(|charge| charge - shared)).collect(),
            held: takes,
            nearest,
        });
    }
    Ok(found)
}

/// Each way to give the atoms their charges, those with the same number of `group` the same one:
/// what remains, how unusual it is, and the charges.
fn choices(sites: &[Site], group: &[usize]) -> Option<Vec<(f64, f64, Vec<i32>)>> {
    let count = group.iter().max()? + 1;
    let first: Vec<&Site> = (0..count)
        .filter_map(|own| group.iter().position(|one| *one == own))
        .map(|at| &sites[at])
        .collect();
    let mut ways = 1_usize;
    for own in &first {
        ways = ways.checked_mul(own.allowed.len()).filter(|n| *n <= MOST)?;
    }
    let all = (0..ways).map(|way| {
        let mut left = way;
        let of_group: Vec<usize> = (first.iter())
            .map(|own| {
                let at = left % own.allowed.len();
                left /= own.allowed.len();
                at
            })
            .collect();
        let charges: Vec<i32> = (sites.iter().zip(group))
            .map(|(site, own)| site.allowed[of_group[*own]])
            .collect();
        let net = (sites.iter().zip(&charges))
            .map(|(site, charge)| site.amount * f64::from(*charge))
            .sum();
        let unusual = of_group.iter().sum::<usize>() as f64;
        (net, unusual, charges)
    });
    Some(all.collect())
}

fn is_neutral(sites: &[Site], net: f64, charges: &[i32]) -> bool {
    let positive: f64 = (sites.iter().zip(charges))
        .map(|(site, charge)| site.amount * f64::from((*charge).max(0)))
        .sum();
    net.abs() <= NEUTRAL * positive
}

/// `asked` has the charges that are known and the pairs, if any, by which neutral choices are told
/// apart. `params` with the tied ones calculated.
pub(crate) fn charges(
    phase: &Phase,
    params: &Params,
    asked: &Valences,
) -> Result<Charges, EngineError> {
    asked.check_names(phase)?;
    let mut sites = sites(phase, params)?;
    if sites.is_empty() {
        return Err(unsupported(format!("{} has no atoms", phase.name)));
    }
    for (own, site) in sites.iter_mut().zip(&phase.structure.sites) {
        if let Some(charge) = asked.charge(&site.site_id, &site.element_symbol, site.charge) {
            own.allowed = vec![charge];
        }
    }
    // First with one charge for all atoms of an element, then with one for each atom.
    let mut kinds: Vec<(&str, &[i32])> = Vec::new();
    let by_element: Vec<usize> = (sites.iter())
        .map(|site| {
            let kind = (&*site.element, &*site.allowed);
            let at = kinds.iter().position(|own| *own == kind);
            at.unwrap_or_else(|| {
                kinds.push(kind);
                kinds.len() - 1
            })
        })
        .collect();
    let by_atom: Vec<usize> = (0..sites.len()).collect();
    let neutral = |(net, _, charges): &(f64, f64, Vec<i32>)| is_neutral(&sites, *net, charges);
    let mut found = choices(&sites, &by_element).ok_or_else(|| {
        unsupported(format!(
            "{} has too many elements of several charges: give some",
            phase.name
        ))
    })?;
    if !found.iter().any(neutral)
        && let Some(finer) = choices(&sites, &by_atom)
        && finer.iter().any(neutral)
    {
        found = finer;
    }
    let is_one = found.iter().any(neutral);
    if is_one {
        found.retain(neutral);
    }
    // Of atoms of one element the one with the shorter bonds has the higher charge.
    let stretched = |charges: &[i32]| -> f64 {
        (sites.iter().zip(charges))
            .filter(|(site, _)| site.nearest.is_finite())
            .map(|(site, charge)| site.amount * f64::from(*charge) * site.nearest)
            .sum()
    };
    let size = |net: f64| if is_one { 0.0 } else { net.abs() };
    found.sort_by(|a, b| {
        (size(a.0).total_cmp(&size(b.0)))
            .then(a.1.total_cmp(&b.1))
            .then_with(|| stretched(&a.2).total_cmp(&stretched(&b.2)))
    });
    found.truncate(TRIED);
    let mut choices = Vec::new();
    for (net, _, charges) in found {
        let mut instability = None;
        if is_one && !asked.pairs.is_empty() {
            let labels = phase.structure.sites.iter().map(|site| &site.site_id);
            let asked = Valences {
                charges: labels.cloned().zip(charges.iter().copied()).collect(),
                ..asked.clone()
            };
            // One whose pairs lack parameters goes behind the others.
            let lacks = asked.partners(phase).is_err();
            if !lacks {
                instability = Some(asked.sums(phase, params)?.0.instability.cell);
            }
        }
        choices.push(Choice {
            named: named(phase, &charges),
            charges,
            net,
            instability,
        });
    }
    choices.sort_by(|a, b| {
        let key = |own: &Choice| own.instability.unwrap_or(f64::INFINITY);
        key(a).total_cmp(&key(b))
    });
    choices.truncate(TOLD);
    let best = &choices[0].charges;
    let mobile = MOBILE.iter().find_map(|(name, charge)| {
        let own = (sites.iter().zip(best))
            .filter(|(site, _)| is(&site.element, name) && site.amount > 0.0);
        let mut own = own.peekable();
        let element = own.peek()?.0.element.clone();
        let free = own.all(|(site, own)| own == charge && !site.held);
        free.then_some(Species {
            element,
            charge: *charge,
        })
    });
    Ok(Charges {
        phase: phase.name.clone(),
        neutral: is_one,
        mobile,
        choices,
    })
}

/// As [`Valences::charges`] takes them: by element where its atoms are alike.
fn named(phase: &Phase, charges: &[i32]) -> BTreeMap<String, i32> {
    let sites = &phase.structure.sites;
    let mut named = BTreeMap::new();
    for (site, charge) in sites.iter().zip(charges) {
        let element = &site.element_symbol;
        let alike = (sites.iter().zip(charges))
            .all(|(other, own)| other.element_symbol != *element || own == charge);
        let name = if alike { element } else { &site.site_id };
        named.insert(name.clone(), *charge);
    }
    named
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::restraints::tests::params;

    fn phase(cell: &str, group: &str, atoms: &str) -> Phase {
        let lengths: Vec<&str> = cell.split_whitespace().collect();
        let [a, b, c] = lengths[..] else {
            panic!("{cell}")
        };
        let gamma = if group.starts_with("P 63") { 120 } else { 90 };
        let text = format!(
            "data_x\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
             _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma {gamma}\n\
             _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
             _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
             _atom_site_occupancy\n{atoms}\n"
        );
        Phase::from_cif_text("p", text.into()).unwrap()
    }

    fn of(phase: &Phase, asked: &Valences) -> Charges {
        charges(phase, &params(phase), asked).unwrap()
    }

    fn best(phase: &Phase) -> (String, bool, Option<String>) {
        let found = of(phase, &Valences::default());
        let named = &found.choices[0].named;
        let named: Vec<String> = named
            .iter()
            .map(|(name, q)| format!("{name}={q}"))
            .collect();
        let mobile = found.mobile.map(|own| own.to_string());
        (named.join(" "), found.neutral, mobile)
    }

    /// The coordinates are rounded ones of the minerals.
    #[test]
    fn what_is_around_an_atom_decides_its_sign() {
        let olivine = phase(
            "10.332 6.010 4.692",
            "P n m a",
            "Li1 Li 0 0 0 1\nFe1 Fe 0.2822 0.25 0.9747 1\nP1 P 0.0949 0.25 0.4182 1\n\
             O1 O 0.0968 0.25 0.7428 1\nO2 O 0.4571 0.25 0.2060 1\nO3 O 0.1656 0.0465 0.2848 1",
        );
        let told = best(&olivine);
        assert_eq!(told.0, "Fe=2 Li=1 O=-2 P=5");
        assert_eq!((told.1, told.2.as_deref()), (true, Some("Li+")));

        // S2 pairs.
        let pyrite = phase(
            "5.416 5.416 5.416",
            "P a -3",
            "Fe1 Fe 0 0 0 1\nS1 S 0.385 0.385 0.385 1",
        );
        assert_eq!(best(&pyrite), ("Fe=2 S=-1".into(), true, None));

        // The oxygen of a sulphate does not move.
        let barite = phase(
            "8.884 5.457 7.157",
            "P n m a",
            "Ba1 Ba 0.1845 0.25 0.1585 1\nS1 S 0.4372 0.75 0.1908 1\nO1 O 0.5870 0.75 0.1060 1\n\
             O2 O 0.3176 0.75 0.0497 1\nO3 O 0.4194 0.9704 0.3119 1",
        );
        assert_eq!(best(&barite), ("Ba=2 O=-2 S=6".into(), true, None));
    }

    #[test]
    fn an_element_may_have_two_charges_on_two_sites() {
        // The metal of the tetrahedra has the shorter bonds, yet only this way is it neutral.
        let spinel = phase(
            "8.396 8.396 8.396",
            "F d -3 m",
            "Fe1 Fe 0.125 0.125 0.125 1\nFe2 Fe 0.5 0.5 0.5 1\nO1 O 0.2549 0.2549 0.2549 1",
        );
        let (named, neutral, mobile) = best(&spinel);
        assert_eq!(named, "Fe1=2 Fe2=3 O=-2");
        assert!(neutral);
        assert_eq!(mobile.as_deref(), Some("O2-"));
    }

    #[test]
    fn occupancies_count_and_what_remains_is_told() {
        let rock_salt = |lithium: &str| {
            let atoms = format!("Li1 Li 0 0 0 {lithium}\nCo1 Co 0 0 0 0.5\nO1 O 0.5 0.5 0.5 1");
            phase("4.2 4.2 4.2", "F m -3 m", &atoms)
        };
        let full = best(&rock_salt("0.5"));
        assert_eq!((&*full.0, full.1), ("Co=3 Li=1 O=-2", true));
        let phase = rock_salt("0.3");
        let found = of(&phase, &Valences::default());
        assert!(!found.neutral);
        // 4 (0.3 + 0.5 · 3 − 2) and 4 (0.3 + 0.5 · 4 − 2).
        let near: Vec<f64> = found.choices.iter().map(|own| own.net).collect();
        assert!((near[0] + 0.8).abs() < 1.0e-9 && (near[1] - 1.2).abs() < 1.0e-9);
        let given = Valences {
            charges: [("Co".to_owned(), 4)].into(),
            ..Valences::default()
        };
        let found = of(&phase, &given);
        assert_eq!(found.choices[0].charges, [1, 4, -2]);
    }

    #[test]
    fn bond_valences_choose_between_neutral_ones() {
        // Fe and Mn: 3+ and 3+, 2+ and 4+ are all neutral in the perovskite-like cell.
        let mixed = phase(
            "3.90 3.90 7.60",
            "P 4/m m m",
            "Fe1 Fe 0 0 0 1\nMn1 Mn 0 0 0.5 1\nLa1 La 0.5 0.5 0.25 1\n\
             O1 O 0 0 0.265 1\nO2 O 0.5 0 0 1\nO3 O 0.5 0 0.5 1",
        );
        let usual = of(&mixed, &Valences::default());
        let pairs = [
            "La3+ O2- 2.172",
            "Fe3+ O2- 1.6",
            "Mn3+ O2- 1.6",
            "Fe2+ O2- 1.70",
            "Mn4+ O2- 1.85",
        ];
        let asked = Valences {
            pairs: pairs.iter().map(|pair| pair.parse().unwrap()).collect(),
            ..Valences::default()
        };
        let found = of(&mixed, &asked);
        assert_eq!(usual.choices[0].instability, None);
        let index: Vec<f64> = (found.choices.iter())
            .filter_map(|own| own.instability)
            .collect();
        assert_eq!(index.len(), 2, "{found:?}");
        assert!(index[0] < index[1]);
        let mut same = asked.clone();
        same.charges.clone_from(&found.choices[0].named);
        let sums = same.sums(&mixed, &params(&mixed)).unwrap().0;
        assert!((sums.instability.cell - index[0]).abs() < 1.0e-12);
        assert_ne!(found.choices[0].charges, usual.choices[0].charges);
    }
}
