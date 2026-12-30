//! What a file for bond valences asks for, as the commands of this program that give it.

use super::{Crystal, Statement, charge, species};
use crate::pcr::text::Issue;

pub const KEYWORDS: [&str; 5] = ["BVEL", "BVPAR", "BVPARM", "PERCOLATION", "SOFTBVS"];
/// Å: the longest distance that a map takes.
const FARTHEST: f64 = 12.0;

/// As `La3+`.
fn ion(line: &Statement, place: usize) -> Result<String, Issue> {
    let word = line.word(place, "an ion")?;
    let own = species(word).zip(charge(word));
    let own = own.filter(|(_, charge)| charge.fract() == 0.0 && *charge != 0.0);
    let (kind, charge) = own.ok_or_else(|| line.refuse(format!("{word} is no ion")))?;
    let element = kind.trim_end_matches(|c: char| !c.is_ascii_alphabetic());
    let sign = if charge < 0.0 { '-' } else { '+' };
    Ok(format!("{element}{:.0}{sign}", charge.abs()))
}

/// One note for the sums and one for each map.
pub fn commands(crystal: &Crystal, lines: &[&Statement]) -> Result<Vec<Issue>, Issue> {
    let of = |names: &[&str]| {
        let own = lines.iter().filter(|line| names.contains(&&*line.keyword));
        own.copied().collect::<Vec<_>>()
    };
    let own = of(&KEYWORDS);
    let Some(first) = own.iter().min_by_key(|line| line.line) else {
        return Ok(Vec::new());
    };

    let mut asked = String::new();
    let charges = crystal.atoms.iter().filter_map(|atom| {
        let charge = atom.charge?;
        Some(format!("{}={charge}", atom.label))
    });
    let charges: Vec<String> = charges.collect();
    if !charges.is_empty() {
        asked += &format!(" --charges \"{}\"", charges.join(","));
    }
    let given = of(&["BVPAR", "BVPARM"]);
    for line in &given {
        let (cation, anion) = (ion(line, 0)?, ion(line, 1)?);
        let r0 = line.number(2, "r0")?;
        let b = match line.words.get(3) {
            Some(_) => format!(" {}", line.number(3, "b")?),
            None => String::new(),
        };
        asked += &format!(" --pair \"{cation} {anion} {r0}{b}\"");
    }
    let table = "; other pairs come from your own table with --table";

    let mut notes = Vec::new();
    let maps = of(&["BVEL"]);
    if maps.is_empty() || !given.is_empty() {
        let line = given.first().unwrap_or(first);
        notes.push(line.refuse(format!(
            "`braggfit valences` gives the sums, with{asked}{table}"
        )));
    }
    for line in maps {
        let steps: [f64; 3] = line.numbers(0, "the steps")?;
        if steps.iter().any(|&steps| steps < 1.0) {
            return Err(line.refuse("the steps along an axis are 1 or more"));
        }
        let cell = crystal.cell;
        let widest = [
            cell.a_angstrom / steps[0],
            cell.b_angstrom / steps[1],
            cell.c_angstrom / steps[2],
        ];
        let step = widest.into_iter().fold(0.0, f64::max);
        let ion = ion(line, 3)?;
        let mut own = format!(" --ion {ion} --step {step:.3}");
        if line.words.len() > 4 {
            let reach = line.number(4, "the longest distance")?.min(FARTHEST);
            own += &format!(" --reach {reach}");
        }
        let above = match line.words.get(5) {
            Some(_) => format!(" and --above {}", line.number(5, "the height")?),
            None => String::new(),
        };
        notes.push(line.refuse(format!(
            "`braggfit valence-map` gives the map and how far the ion has to rise to go through, with\
             {own}{asked}; in eV with --well, --radii and --screening of your own{above}{table}"
        )));
    }
    Ok(notes)
}
