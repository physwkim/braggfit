//! The vectors that the operations of a space group make of a propagation vector.

use std::fmt::{Result as Written, Write};

use crate::magnetic::Operation;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::calculate::{plain, two_theta};
use crate::crystal::geometry::{Position, position, refused};
use crate::crystal::lattice::{Vector, any_metric, cell, inverse, laue, metric, times};
use crate::crystal::symmetry::{Operator, operator, operators, read};
use crate::crystal::{CrystalError, refuse};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskStar {
    /// A symbol, a number, or operations as "-x,-y,-z; x+1/2,y,-z".
    pub group: String,
    /// In a*, b* and c*; a special value to 0.0001.
    pub k: Vector,
    /// a b c α β γ, Å and degrees, for the lengths.
    #[serde(default)]
    pub cell: Option<[f64; 6]>,
    /// Å, for 2θ.
    #[serde(default)]
    pub wavelength: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Arm {
    pub k: Vector,
    /// Takes the k given to this one.
    pub operation: String,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct StarOf {
    /// Without those that differ from another by a vector of the reciprocal lattice.
    pub arms: Vec<Arm>,
    /// −k differs from k by a vector of the reciprocal lattice or not at all.
    pub own_opposite: bool,
    /// −k is an arm of the star.
    pub opposite_in_star: bool,
    /// One operation for each rotation that leaves k as it is.
    pub little_group: Vec<Operator>,
    /// Of the satellite of 0 0 0, the same for all arms.
    pub position: Option<Position>,
}

pub fn star(asked: &AskStar) -> Result<StarOf, CrystalError> {
    if !asked.k.iter().all(|v| v.is_finite()) {
        return refuse("k has three numbers");
    }
    let (group, _) = read(&asked.group)?;
    let operations = group.operations().iter().map(|own| Operation {
        rotation: own.rotation(),
        translation: own.translation().map(|t| t.as_f64()),
        reverses_time: false,
        extra: Vec::new(),
    });
    let operations: Vec<_> = operations.collect();
    let of = asked
        .cell
        .unwrap_or_else(|| cell(&any_metric(&laue(&group))));
    let found = crate::magnetic::SpaceGroup::new(of, &operations).map_err(refused)?;
    let found = found.star(asked.k);
    let own = |own: &Operation| -> Result<Operator, CrystalError> {
        let exact = crate::engine::operation(own.rotation, own.translation).map_err(refused)?;
        Ok(operator(&exact))
    };
    let arms = found.arms.iter().map(|arm| {
        Ok(Arm {
            k: arm.k.map(|v| v + 0.0),
            operation: own(&arm.operation)?.operation,
        })
    });
    let little = found.little_group.iter().map(own);
    let length = match asked.cell {
        Some(cell) => {
            let turned = times(&inverse(&metric(cell)?), asked.k);
            let square: f64 = (0..3).map(|i| turned[i] * asked.k[i]).sum();
            (square > 0.0).then(|| square.sqrt())
        }
        None => None,
    };
    let position = length.map(|own| position(1.0 / own, asked.wavelength));
    Ok(StarOf {
        arms: arms.collect::<Result<_, CrystalError>>()?,
        own_opposite: found.opposite == Some(0),
        opposite_in_star: found.opposite.is_some(),
        little_group: little.collect::<Result<_, _>>()?,
        position: position.transpose()?,
    })
}

impl StarOf {
    pub(crate) fn write(&self, text: &mut String) -> Written {
        let count = self.arms.len();
        writeln!(text, "{count} arm{}", if count == 1 { "" } else { "s" })?;
        for (i, arm) in self.arms.iter().enumerate() {
            let k = plain(arm.k);
            writeln!(text, "{:>4}  {k:<24}  {}", i + 1, arm.operation)?;
        }
        let said = match (self.own_opposite, self.opposite_in_star) {
            (true, _) => "−k is equal to k",
            (false, true) => "−k is another arm",
            (false, false) => "−k is not in the star",
        };
        writeln!(text, "{said}")?;
        if let Some(own) = &self.position {
            writeln!(text, "d {:.5} Å  Q {:.5} Å⁻¹", own.d, own.q)?;
            if own.two_theta.is_some() {
                writeln!(text, "2θ {}°", two_theta(own.two_theta))?;
            }
        }
        writeln!(text, "little group:")?;
        operators(text, &self.little_group)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(group: &str, k: Vector) -> StarOf {
        let asked = AskStar {
            group: group.into(),
            k,
            cell: None,
            wavelength: None,
        };
        star(&asked).unwrap()
    }

    #[test]
    fn arms_and_little_group_fill_the_point_group() {
        for (group, k, arms, order) in [
            ("P m -3 m", [0.0, 0.0, 0.5], 3, 48),
            ("P m -3 m", [0.1, 0.2, 0.3], 48, 48),
            // The points L and X of a face-centred lattice.
            ("F m -3 m", [0.5, 0.5, 0.5], 4, 48),
            ("F m -3 m", [0.0, 0.0, 1.0], 3, 48),
            ("P 63/m", [0.3333, 0.3333, 0.0], 2, 12),
            ("R 3 c", [0.0, 0.0, 1.5], 1, 6),
            ("-x,-y,-z", [0.5, 0.2, 0.0], 2, 2),
        ] {
            let found = of(group, k);
            assert_eq!(found.arms.len(), arms, "{group}");
            assert_eq!(found.arms.len() * found.little_group.len(), order);
        }
    }

    #[test]
    fn the_opposite_is_told_apart() {
        let own = of("P m -3 m", [0.0, 0.0, 0.5]);
        assert!(own.own_opposite && own.opposite_in_star);
        let own = of("P 4/m", [0.0, 0.0, 0.3]);
        assert!(!own.own_opposite && own.opposite_in_star);
        let own = of("P 4", [0.0, 0.0, 0.3]);
        assert!(!own.own_opposite && !own.opposite_in_star);
    }

    #[test]
    fn the_length_is_that_of_the_cell() {
        let mut asked = AskStar {
            group: "P 4/m".into(),
            k: [0.0, 0.0, 0.5],
            cell: Some([4.0, 4.0, 6.0, 90.0, 90.0, 90.0]),
            wavelength: Some(12.0),
        };
        let own = star(&asked).unwrap().position.unwrap();
        assert!((own.d - 12.0).abs() < 1.0e-9);
        assert!((own.two_theta.unwrap() - 60.0).abs() < 1.0e-9);
        asked.cell = Some([4.0, 5.0, 6.0, 90.0, 90.0, 90.0]);
        assert!(star(&asked).is_err());
    }
}
