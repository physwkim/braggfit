//! Electrons and magnetic moments of free atoms and ions.

use std::fmt::{Display, Formatter, Result as Written, Write};

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::{CrystalError, refuse};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskIons {
    /// `Fe`, `Fe3+` or `Fe+3`, `O2-`.
    pub ions: Vec<String>,
}

/// An element with its charge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Species {
    pub number: usize,
    pub charge: i32,
}

impl Species {
    pub fn read(text: &str) -> Option<Self> {
        let end = text.find(|c: char| !c.is_ascii_alphabetic());
        let (symbol, charge) = text.split_at(end.unwrap_or(text.len()));
        let number = braggfit_pcr::atomic_number(symbol)?;
        if braggfit_pcr::element(number) != Some(symbol) {
            return None;
        }
        let digits = charge.trim_matches(['+', '-']);
        let size = match (charge.is_empty(), digits) {
            (true, _) => 0,
            (_, "") if charge.len() == 1 => 1,
            _ if charge.len() == digits.len() + 1 => digits.parse::<u8>().ok()?.into(),
            _ => return None,
        };
        let charge = if charge.contains('-') { -size } else { size };
        Some(Self { number, charge })
    }

    pub fn asked(text: &str) -> Result<Self, CrystalError> {
        match Self::read(text.trim()) {
            Some(own) => Ok(own),
            None => refuse(format!("“{text}” is no element or ion as Fe, Fe3+ or O2-")),
        }
    }
}

impl Display for Species {
    fn fmt(&self, f: &mut Formatter<'_>) -> Written {
        f.write_str(braggfit_pcr::element(self.number).unwrap_or("?"))?;
        let sign = if self.charge < 0 { '-' } else { '+' };
        match self.charge.unsigned_abs() {
            0 => Ok(()),
            1 => f.write_char(sign),
            own => write!(f, "{own}{sign}"),
        }
    }
}

/// n, l and the electrons.
type Shell = (u32, u32, u32);

const NOBLE: [usize; 6] = [2, 10, 18, 36, 54, 86];

/// Atoms whose ground state is not that of the order n + l: n, l of the shell that gives, of the
/// one that takes, and how many electrons.
const MOVED: [(usize, [u32; 2], [u32; 2], u32); 19] = [
    (24, [4, 0], [3, 2], 1),
    (29, [4, 0], [3, 2], 1),
    (41, [5, 0], [4, 2], 1),
    (42, [5, 0], [4, 2], 1),
    (44, [5, 0], [4, 2], 1),
    (45, [5, 0], [4, 2], 1),
    (46, [5, 0], [4, 2], 2),
    (47, [5, 0], [4, 2], 1),
    (57, [4, 3], [5, 2], 1),
    (58, [4, 3], [5, 2], 1),
    (64, [4, 3], [5, 2], 1),
    (78, [6, 0], [5, 2], 1),
    (79, [6, 0], [5, 2], 1),
    (89, [5, 3], [6, 2], 1),
    (90, [5, 3], [6, 2], 2),
    (91, [5, 3], [6, 2], 1),
    (92, [5, 3], [6, 2], 1),
    (93, [5, 3], [6, 2], 1),
    (96, [5, 3], [6, 2], 1),
];

fn room(l: u32) -> u32 {
    2 * (2 * l + 1)
}

/// In the order in which they are filled.
fn order() -> impl Iterator<Item = [u32; 2]> {
    (1..=8).flat_map(|sum| {
        let own = (0..sum).rev().map(move |l| [sum - l, l]);
        own.filter(|[n, l]| l < n)
    })
}

fn add(shells: &mut Vec<Shell>, mut electrons: u32) {
    for [n, l] in order() {
        let at = shells.iter().position(|own| [own.0, own.1] == [n, l]);
        let at = at.unwrap_or_else(|| {
            shells.push((n, l, 0));
            shells.len() - 1
        });
        let more = electrons.min(room(l) - shells[at].2);
        shells[at].2 += more;
        electrons -= more;
    }
}

fn core(number: usize) -> usize {
    let own = NOBLE.iter().rev().find(|own| **own < number);
    own.copied().unwrap_or(0)
}

fn shells(own: Species) -> Result<Vec<Shell>, CrystalError> {
    let left = i32::try_from(own.number).map_or(0, |z| z - own.charge);
    if left < 0 {
        return refuse(format!("{own} would have fewer than no electrons"));
    }
    let mut inner = Vec::new();
    add(&mut inner, core(own.number) as u32);
    let mut found = Vec::new();
    add(&mut found, own.number as u32);
    if let Some((_, from, to, count)) = MOVED.iter().find(|row| row.0 == own.number) {
        for shell in &mut found {
            if [shell.0, shell.1] == *from {
                shell.2 -= count;
            } else if [shell.0, shell.1] == *to {
                shell.2 += count;
            }
        }
    }
    if own.charge < 0 {
        add(&mut found, own.charge.unsigned_abs());
    }
    let kept = |shell: &Shell| {
        inner
            .iter()
            .any(|own| own.2 > 0 && own.0 == shell.0 && own.1 == shell.1)
    };
    found.sort_by_key(|shell| (!kept(shell), shell.0, shell.1));
    let mut lost = u32::try_from(own.charge).unwrap_or(0);
    for shell in found.iter_mut().rev() {
        let gone = lost.min(shell.2);
        shell.2 -= gone;
        lost -= gone;
    }
    found.retain(|shell| shell.2 > 0);
    found.sort_by_key(|shell| (shell.0, shell.1));
    Ok(found)
}

fn written(own: Species, shells: &[Shell]) -> String {
    let symbol = core(own.number);
    let mut inner = Vec::new();
    add(&mut inner, symbol as u32);
    inner.retain(|shell| shell.2 > 0);
    let whole = !inner.is_empty() && inner.iter().all(|shell| shells.contains(shell));
    let mut words = Vec::new();
    if let (true, Some(symbol)) = (whole, braggfit_pcr::element(symbol)) {
        words.push(format!("[{symbol}]"));
    }
    let outer = shells.iter().filter(|own| !(whole && inner.contains(own)));
    let letters = ['s', 'p', 'd', 'f'];
    words.extend(outer.map(|(n, l, count)| format!("{n}{}{count}", letters[*l as usize])));
    match words.is_empty() {
        true => "none".into(),
        false => words.join(" "),
    }
}

/// Of the ground state by Hund's rules, with S, L and J coupled as in Russell and Saunders.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Term {
    /// 2S + 1, the letter of L, and J.
    pub symbol: String,
    pub s: f64,
    pub l: f64,
    pub j: f64,
    /// Landé's factor, with 2 for the spin; none where J is 0.
    pub g: Option<f64>,
    /// g J, μB: the most that an ordered moment can be.
    pub ordered: f64,
    /// g √(J(J+1)), μB
    pub effective: f64,
    /// 2S, μB
    pub ordered_of_spin: f64,
    /// 2 √(S(S+1)), μB
    pub effective_of_spin: f64,
    /// S in an octahedron whose field pairs the electrons, for d⁴ to d⁷.
    pub low_spin: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Ion {
    pub ion: String,
    pub atomic_number: usize,
    pub electrons: u32,
    pub configuration: String,
    /// Shells that are neither empty nor full.
    pub open_shells: usize,
    /// With one open shell or none.
    pub term: Option<Term>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Ions {
    pub ions: Vec<Ion>,
}

fn half(value: f64) -> String {
    match value.fract() == 0.0 {
        true => format!("{value}"),
        false => format!("{}/2", 2.0 * value),
    }
}

fn effective(s: f64) -> f64 {
    2.0 * (s * (s + 1.0)).sqrt()
}

fn term(l: u32, count: u32) -> Term {
    let states = 2 * l + 1;
    let up = count.min(states);
    let down = count - up;
    let s = f64::from(up - down) / 2.0;
    // The highest projections first: l, l − 1, …
    let sum = |own: u32| f64::from(own * l) - f64::from(own * own.saturating_sub(1)) / 2.0;
    let of_orbit = sum(up) + sum(down);
    let j = match count < states {
        true => (of_orbit - s).abs(),
        false => of_orbit + s,
    };
    let square = |own: f64| own * (own + 1.0);
    let g = (j > 0.0).then(|| 1.5 + (square(s) - square(of_orbit)) / (2.0 * square(j)));
    let letter = ['S', 'P', 'D', 'F', 'G', 'H', 'I'][of_orbit as usize];
    Term {
        symbol: format!("{}{letter}{}", 2.0 * s + 1.0, half(j)),
        s,
        l: of_orbit,
        j,
        g,
        ordered: g.unwrap_or(0.0) * j,
        effective: g.unwrap_or(0.0) * square(j).sqrt(),
        ordered_of_spin: 2.0 * s,
        effective_of_spin: effective(s),
        low_spin: match (l, count) {
            (2, 4) => Some(1.0),
            (2, 5 | 7) => Some(0.5),
            (2, 6) => Some(0.0),
            _ => None,
        },
    }
}

pub fn ions(asked: &AskIons) -> Result<Ions, CrystalError> {
    if asked.ions.is_empty() {
        return refuse("no ion: give one as Fe3+");
    }
    let ions = asked.ions.iter().map(|text| {
        let own = Species::asked(text)?;
        let shells = shells(own)?;
        let open: Vec<_> = (shells.iter())
            .filter(|(_, l, count)| *count < room(*l))
            .collect();
        Ok(Ion {
            ion: own.to_string(),
            atomic_number: own.number,
            electrons: shells.iter().map(|shell| shell.2).sum(),
            configuration: written(own, &shells),
            open_shells: open.len(),
            term: match open[..] {
                [] => Some(term(0, 2)),
                [(_, l, count)] => Some(term(*l, *count)),
                _ => None,
            },
        })
    });
    Ok(Ions {
        ions: ions.collect::<Result<_, CrystalError>>()?,
    })
}

impl Ions {
    pub(crate) fn write(&self, text: &mut String) -> Written {
        for (i, own) in self.ions.iter().enumerate() {
            if i > 0 {
                writeln!(text)?;
            }
            writeln!(text, "{}: {}", own.ion, own.configuration)?;
            writeln!(text, "Z {}, {} electrons", own.atomic_number, own.electrons)?;
            let Some(term) = &own.term else {
                writeln!(text, "{} open shells: no term given", own.open_shells)?;
                continue;
            };
            if own.open_shells == 0 {
                writeln!(text, "all shells are full: no moment")?;
                continue;
            }
            writeln!(
                text,
                "{}: S = {}, L = {}, J = {}",
                term.symbol,
                half(term.s),
                term.l,
                half(term.j)
            )?;
            match term.g {
                Some(g) => writeln!(
                    text,
                    "g {g:.4}  gJ {:.3} μB  g√(J(J+1)) {:.3} μB",
                    term.ordered, term.effective
                )?,
                None => writeln!(text, "J = 0: no moment of the ground state")?,
            }
            writeln!(
                text,
                "spin alone: 2S {:.3} μB  2√(S(S+1)) {:.3} μB",
                term.ordered_of_spin, term.effective_of_spin
            )?;
            if let Some(low) = term.low_spin {
                writeln!(
                    text,
                    "low spin: S = {}, 2S {:.3} μB  2√(S(S+1)) {:.3} μB",
                    half(low),
                    2.0 * low,
                    effective(low)
                )?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(ion: &str) -> Ion {
        let asked = AskIons {
            ions: vec![ion.into()],
        };
        ions(&asked).unwrap().ions.remove(0)
    }

    #[test]
    fn configurations_of_atoms_and_ions() {
        for (ion, configuration) in [
            ("H", "1s1"),
            ("H+", "none"),
            ("H-", "1s2"),
            ("O2-", "[He] 2s2 2p6"),
            ("Na2+", "1s2 2s2 2p5"),
            ("Ca2+", "[Ar]"),
            ("Cr", "[Ar] 3d5 4s1"),
            ("Fe", "[Ar] 3d6 4s2"),
            ("Fe3+", "[Ar] 3d5"),
            ("Cu+2", "[Ar] 3d9"),
            ("Pd", "[Kr] 4d10"),
            ("Ce", "[Xe] 4f1 5d1 6s2"),
            ("Pr3+", "[Xe] 4f2"),
            ("Eu2+", "[Xe] 4f7"),
            ("Tl3+", "[Xe] 4f14 5d10"),
            ("Pb2+", "[Xe] 4f14 5d10 6s2"),
            ("U", "[Rn] 5f3 6d1 7s2"),
            ("U4+", "[Rn] 5f2"),
        ] {
            assert_eq!(of(ion).configuration, configuration, "{ion}");
        }
    }

    #[test]
    fn every_atom_has_as_many_electrons_as_its_number() {
        for number in 1..=96 {
            let symbol = braggfit_pcr::element(number).unwrap();
            assert_eq!(of(symbol).electrons as usize, number, "{symbol}");
        }
    }

    #[test]
    fn ground_states_of_the_rare_earths() {
        // J and g from Hund's rules, as every textbook of magnetism has them.
        for (ion, symbol, g, effective) in [
            ("Ce3+", "2F5/2", 6.0 / 7.0, 2.535),
            ("Pr3+", "3H4", 0.8, 3.578),
            ("Nd3+", "4I9/2", 8.0 / 11.0, 3.618),
            ("Gd3+", "8S7/2", 2.0, 7.937),
            ("Dy3+", "6H15/2", 4.0 / 3.0, 10.646),
            ("Ho3+", "5I8", 1.25, 10.607),
            ("Yb3+", "2F7/2", 8.0 / 7.0, 4.536),
        ] {
            let term = of(ion).term.unwrap();
            assert_eq!(term.symbol, symbol);
            assert!((term.g.unwrap() - g).abs() < 1.0e-9, "{ion}");
            assert!((term.effective - effective).abs() < 1.0e-3, "{ion}");
        }
        let none = of("Eu3+").term.unwrap();
        assert_eq!((none.symbol.as_str(), none.g), ("7F0", None));
    }

    #[test]
    fn moments_of_iron() {
        let own = of("Fe3+").term.unwrap();
        assert_eq!((own.symbol.as_str(), own.ordered), ("6S5/2", 5.0));
        assert!((own.effective_of_spin - 35.0_f64.sqrt()).abs() < 1.0e-12);
        assert_eq!(own.low_spin, Some(0.5));
        assert_eq!(of("Fe2+").term.unwrap().symbol, "5D4");
        assert_eq!(of("Zn2+").open_shells, 0);
        assert_eq!(of("U").term, None);
    }

    #[test]
    fn what_is_no_ion_is_refused() {
        for own in ["", "fe", "Xx", "Fe3", "Fe++", "Fe+3+", "H2+", "3+"] {
            let asked = AskIons {
                ions: vec![own.into()],
            };
            assert!(ions(&asked).is_err(), "{own}");
        }
    }
}
