//! Restraints as one line of text.

use hrpd_engine::{Image, Quantity, Restraint};

use crate::cells;

pub const EXAMPLE: &str = "A: Si - O 1-x,y,z = 1.61 ± 0.01 is a distance in phase A, three atoms \
                           make an angle at the second; sum: 1 A/x + 2 A/y = 1 ± 0.01";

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
            Ok::<_, String>((cells::parse_value(factor)?, name.trim().to_owned()))
        };
        Quantity::Sum(rest.split(" + ").map(term).collect::<Result<_, _>>()?)
    } else {
        let rest = rest.replace('–', "-");
        let atoms = rest.split(" - ").map(Image::parse);
        let atoms: Vec<Image> = atoms
            .collect::<Result<_, _>>()
            .map_err(|error| error.to_string())?;
        let phase = kind.to_owned();
        match <[Image; 2]>::try_from(atoms) {
            Ok(atoms) => Quantity::Distance { phase, atoms },
            Err(atoms) => Quantity::Angle {
                phase,
                atoms: atoms.try_into().map_err(|_| form())?,
            },
        }
    };
    Ok(Restraint {
        quantity,
        target: cells::parse_value(target)?,
        sigma: cells::parse_value(sigma)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_written_is_read_again() {
        for line in [
            "A: Si – O 1-x,y,z = 1.61 ± 0.01",
            "A: O – Si – O x,-y,z+1/2 = 109.5 ± 1",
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
            "Si - O = 1 ± 1",
            "sum: A/x = 1 ± 1",
        ] {
            assert!(parse(line).is_err(), "{line}");
        }
    }
}
