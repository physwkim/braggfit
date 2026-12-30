//! Restraints as one line of text.

use crate::engine::{Image, Quantity, Restraint, Soft};
use crate::project::{Command, Project, Reply};

use crate::mcp::result::parse_value;

pub const EXAMPLE: &str = "A: Si - O 1-x,y,z = 1.61 ± 0.01 is a distance in phase A, three atoms \
                           make an angle at the second, four a torsion about the middle two, \
                           positive clockwise; A: Si - O minus Al - O = 0 ± 0.02 is a \
                           difference of two distances; A: moment Fe1 = 4 ± 0.1 is the size \
                           of a magnetic moment in μ_B and A: real part of wave 1 of Fe1 = 3 ± 0.1 \
                           that of the real part of its Fourier component; sum: 1 A/x + 2 A/y = 1 ± 0.01";

pub fn text(restraint: &Restraint) -> String {
    let sum = match restraint.quantity {
        Quantity::Sum(_) => "sum: ",
        _ => "",
    };
    let Restraint {
        quantity,
        target,
        sigma,
    } = restraint;
    format!("{sum}{quantity} = {target} ± {sigma}")
}

/// Reads what [`text`] writes; `-` and `+-` do for `–` and `±`.
pub fn parse(text: &str) -> Result<Restraint, String> {
    let form = || format!("“{text}” is not of the form {EXAMPLE}");
    let (quantity, wanted) = text.rsplit_once('=').ok_or_else(form)?;
    let (target, sigma) = wanted
        .split_once('±')
        .or_else(|| wanted.split_once("+-"))
        .ok_or_else(form)?;
    let (kind, rest) = quantity.split_once(':').ok_or_else(form)?;
    let kind = kind.trim();
    let quantity = if kind == "sum" {
        let term = |term: &str| {
            let (factor, name) = term.trim().split_once(' ').ok_or_else(form)?;
            Ok::<_, String>((parse_value(factor)?, name.trim().to_owned()))
        };
        Quantity::Sum(rest.split(" + ").map(term).collect::<Result<_, _>>()?)
    } else {
        let rest = rest.replace('–', "-");
        let atoms = |text: &str| {
            let atoms = text.split(" - ").map(Image::parse);
            let atoms: Result<Vec<Image>, _> = atoms.collect();
            atoms.map_err(|error| error.to_string())
        };
        let phase = kind.to_owned();
        if let Some(atom) = rest.trim().strip_prefix("moment ") {
            let atom = atom.trim().to_owned();
            Quantity::Moment { phase, atom }
        } else if let Some(of) = rest.trim().strip_prefix("real part of wave ") {
            let (wave, atom) = of.split_once(" of ").ok_or_else(form)?;
            let wave = wave.trim().parse().map_err(|_| form())?;
            let atom = atom.trim().to_owned();
            Quantity::RealPart { phase, atom, wave }
        } else if let Some((one, other)) = rest.split_once(" minus ") {
            let pair = |text| atoms(text)?.try_into().map_err(|_| form());
            let atoms = [pair(one)?, pair(other)?];
            Quantity::Difference { phase, atoms }
        } else {
            match <[Image; 2]>::try_from(atoms(&rest)?) {
                Ok(atoms) => Quantity::Distance { phase, atoms },
                Err(atoms) => match <[Image; 3]>::try_from(atoms) {
                    Ok(atoms) => Quantity::Angle { phase, atoms },
                    Err(atoms) => Quantity::Torsion {
                        phase,
                        atoms: atoms.try_into().map_err(|_| form())?,
                    },
                },
            }
        }
    };
    Ok(Restraint {
        quantity,
        target: parse_value(target)?,
        sigma: parse_value(sigma)?,
    })
}

/// The σ of a distance (Å) when nobody says another.
pub const DISTANCES: f64 = 0.02;
/// The σ of an angle (degrees) when nobody says another.
pub const ANGLES: f64 = 2.0;

/// Restraints to the distances and angles of the atoms, whatever the project has of them already.
pub fn made(
    project: &Project,
    revision: Option<u64>,
    soft: Soft,
) -> Result<Vec<Restraint>, String> {
    let request = Command::Restraints { revision, soft };
    match project
        .execute(request)
        .map_err(|error| error.to_string())?
    {
        Reply::Restraints { found, .. } => Ok(found),
        _ => unreachable!("the reply to this request"),
    }
}

/// `own` and those of `more` that are of something else.
#[must_use]
pub fn joined(own: &[Restraint], more: Vec<Restraint>) -> Vec<Restraint> {
    let new = |one: &Restraint| own.iter().all(|own| own.quantity != one.quantity);
    let more: Vec<Restraint> = more.into_iter().filter(new).collect();
    own.iter().cloned().chain(more).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_written_is_read_again() {
        for line in [
            "A: Si – O 1-x,y,z = 1.61 ± 0.01",
            "A: O – Si – O x,-y,z+1/2 = 109.5 ± 1",
            "A: O – Si – O x,-y,z+1/2 – Si x,-y,z+1/2 = -170 ± 5",
            "A: Si – O 1-x,y,z minus Al – O x,y,z+1 = 0 ± 0.02",
            "A: moment Fe-1 = 4 ± 0.1",
            "A: real part of wave 2 of Fe-1 = 4 ± 0.1",
            "sum: 1 A/x + -2 A/y = 1 ± 0.01",
        ] {
            let read = parse(line).unwrap();
            assert_eq!(parse(&text(&read)).unwrap(), read, "{line}");
        }
        let plain = parse("A: Si - O = 1.61 +- 0.01").unwrap();
        assert_eq!(text(&plain), "A: Si – O = 1.61 ± 0.01");
    }

    #[test]
    fn what_is_no_restraint_is_refused() {
        for line in [
            "",
            "A: Si = 1 ± 1",
            "A: Si - O = 1",
            "A: Si - O - Si - O - Si = 1 ± 1",
            "Si - O = 1 ± 1",
            "sum: A/x = 1 ± 1",
        ] {
            assert!(parse(line).is_err(), "{line}");
        }
    }
}
