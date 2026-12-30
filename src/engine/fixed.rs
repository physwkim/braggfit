//! A phase whose reflections have given intensities, of which only a common scale is refined.

use std::collections::BTreeMap;

use phasesmith_crystallography::SpaceGroup;
use serde::{Deserialize, Serialize};

use crate::engine::model::Phase;
use crate::engine::symmetry::{centring_vectors, inversion_centre};
use crate::engine::{EngineError, upstream};

/// What the numbers of a list are.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Amount {
    /// Areas of the reference line, as Le Bail extraction gives them: the Lorentz factor and the
    /// other corrections are in them.
    Area,
    /// Multiplicity × |F|²: the corrections come on top.
    Strength,
    /// |F| of the conventional cell.
    Amplitude,
    /// |F| of the primitive cell, and of one half of it where there is a centre of symmetry.
    ReducedAmplitude,
}

/// One line of a list.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Listed {
    pub hkl: [i32; 3],
    /// How many equivalent reflections the line stands for, Friedel mates among them.
    pub multiplicity: u32,
    pub value: f64,
}

/// What stands in the place of the atoms of a phase.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Listing {
    pub amount: Amount,
    pub reflections: Vec<Listed>,
}

/// Reads two title lines and then h, k, l, multiplicity and value on each line; what follows on
/// a line is ignored. Behind a second line that starts with `!` may stand the heading of the columns.
pub fn read_intensities(text: &str) -> Result<Vec<Listed>, EngineError> {
    let has_heading = text
        .lines()
        .nth(1)
        .is_some_and(|line| line.starts_with('!'));
    let mut list = Vec::new();
    for (i, line) in text.lines().enumerate().skip(2) {
        let mut fields = (line.split(|c: char| c == ',' || c.is_whitespace()))
            .filter(|field| !field.is_empty())
            .map(|field| field.replace(['d', 'D'], "e").parse::<f64>().ok());
        let mut next = || fields.next().flatten().filter(|value| value.is_finite());
        if line.trim().is_empty() {
            continue;
        }
        let whole = |value: f64| (value.fract() == 0.0 && value.abs() < 1.0e4).then_some(value);
        let read = || {
            let mut index = || next().and_then(whole);
            let hkl = [index()? as i32, index()? as i32, index()? as i32];
            let multiplicity = index().filter(|m| *m >= 1.0)? as u32;
            Some(Listed {
                hkl,
                multiplicity,
                value: next()?,
            })
        };
        let read = { read }();
        if i == 2 && has_heading && read.is_none() {
            continue;
        }
        list.push(read.ok_or_else(|| {
            EngineError::Unsupported(format!(
                "line {} of the list of intensities is not h k l multiplicity intensity: {line}",
                i + 1
            ))
        })?);
    }
    if list.is_empty() {
        return Err(EngineError::Unsupported(
            "the list of intensities has no reflection".into(),
        ));
    }
    Ok(list)
}

/// The intensities of a phase by family of equivalent reflections.
#[derive(Clone, Debug, PartialEq)]
pub struct FixedIntensities {
    group: SpaceGroup,
    areas: bool,
    families: BTreeMap<[i32; 3], f64>,
}

impl FixedIntensities {
    /// The lines of one family are added up, and have to stand for all its reflections.
    pub fn new(phase: &Phase, amount: Amount, list: &[Listed]) -> Result<Self, EngineError> {
        let group = phase.space_group().clone();
        let factor = match amount {
            Amount::ReducedAmplitude => {
                let halves = if inversion_centre(&group).is_some() {
                    2
                } else {
                    1
                };
                ((1 + centring_vectors(&group).len()) * halves) as f64
            }
            _ => 1.0,
        };
        let mut sums: BTreeMap<[i32; 3], (u32, usize, f64)> = BTreeMap::new();
        for listed in list {
            let [h, k, l] = listed.hkl;
            let refuse = |reason: &str| {
                EngineError::Unsupported(format!("{}: reflection {h} {k} {l} {reason}", phase.name))
            };
            if listed.value < 0.0 || !listed.value.is_finite() {
                return Err(refuse("has a negative intensity"));
            }
            if listed.hkl == [0; 3] {
                return Err(refuse("is no reflection"));
            }
            if group
                .is_systematically_absent(listed.hkl)
                .map_err(upstream)?
            {
                if listed.value > 0.0 {
                    return Err(refuse("has an intensity but is absent by symmetry"));
                }
                continue;
            }
            let family = group
                .reflection_family(listed.hkl, true)
                .map_err(upstream)?;
            let value = match amount {
                Amount::Area | Amount::Strength => listed.value,
                Amount::Amplitude | Amount::ReducedAmplitude => {
                    f64::from(listed.multiplicity) * (factor * listed.value).powi(2)
                }
            };
            let sum = sums.entry(family.canonical_hkl);
            let (count, _, total) = sum.or_insert((0, family.multiplicity, 0.0));
            *count += listed.multiplicity;
            *total += value;
        }
        for ([h, k, l], (count, expected, _)) in &sums {
            if *count as usize != *expected {
                return Err(EngineError::Unsupported(format!(
                    "{}: the list has {count} reflections equivalent to {h} {k} {l}, and the \
                     space group {expected}",
                    phase.name
                )));
            }
        }
        Ok(Self {
            group,
            areas: amount == Amount::Area,
            families: (sums.into_iter())
                .map(|(hkl, (_, _, total))| (hkl, total))
                .collect(),
        })
    }

    /// Whether the values are areas of the reference line, to which no correction is applied,
    /// rather than multiplicity × |F|².
    #[must_use]
    pub fn areas(&self) -> bool {
        self.areas
    }

    /// The value of the family of `hkl`; `None` when the list does not have it.
    pub fn get(&self, hkl: [i32; 3]) -> Result<Option<f64>, EngineError> {
        let family = self.group.reflection_family(hkl, true).map_err(upstream)?;
        Ok(self.families.get(&family.canonical_hkl).copied())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn phase(file: &str) -> Phase {
        let path = format!(
            "{}/tests/engine/data/{file}.cif",
            env!("CARGO_MANIFEST_DIR")
        );
        Phase::from_cif("p", path.as_ref()).unwrap()
    }

    fn listed(hkl: [i32; 3], multiplicity: u32, value: f64) -> Listed {
        Listed {
            hkl,
            multiplicity,
            value,
        }
    }

    #[test]
    fn a_list_is_read_after_its_titles() {
        let text = "Pattern 1\n 1 2 3 title\n 1 1 1 8 1000.5 12.5 28.5 0.1\n\n\
                    2,0,0,6,1.5D2\n -2 2 0 12 0\n";
        let expected = [
            listed([1, 1, 1], 8, 1000.5),
            listed([2, 0, 0], 6, 150.0),
            listed([-2, 2, 0], 12, 0.0),
        ];
        assert_eq!(read_intensities(text).unwrap(), expected);
        for line in [
            "1 1 1 8",
            "1 1 0.5 8 10",
            "1 1 1 0 10",
            "1 1 1 8 x",
            "k 1 1 8 1",
        ] {
            let error = read_intensities(&format!("a\nb\n{line}\n")).unwrap_err();
            assert!(error.to_string().contains("line 3"), "{error}");
        }
        assert!(read_intensities("a\nb\n").is_err());
    }

    #[test]
    fn equivalent_reflections_share_the_value() {
        let phase = phase("fluorite");
        let list = [listed([1, 1, 1], 8, 40.0), listed([0, 0, 2], 6, 7.0)];
        let own = FixedIntensities::new(&phase, Amount::Area, &list).unwrap();
        assert!(own.areas());
        assert_eq!(own.get([-1, 1, -1]).unwrap(), Some(40.0));
        assert_eq!(own.get([2, 0, 0]).unwrap(), Some(7.0));
        assert_eq!(own.get([2, 2, 0]).unwrap(), None);
        // One line for every reflection is the same.
        let apart: Vec<_> = (0..8)
            .map(|i| listed([0, 1, 2].map(|k| 1 - 2 * (i >> k & 1)), 1, 5.0))
            .chain([listed([0, 2, 0], 6, 7.0)])
            .collect();
        assert_eq!(
            FixedIntensities::new(&phase, Amount::Area, &apart).unwrap(),
            own
        );
    }

    #[test]
    fn amplitudes_become_strengths() {
        let phase = phase("fluorite");
        let of = |amount, value| {
            let list = [listed([1, 1, 1], 8, value)];
            let own = FixedIntensities::new(&phase, amount, &list).unwrap();
            assert!(!own.areas());
            own.get([1, 1, 1]).unwrap().unwrap()
        };
        assert_eq!(of(Amount::Strength, 50.0), 50.0);
        assert_eq!(of(Amount::Amplitude, 24.0), 8.0 * 576.0);
        // Four lattice points and a centre of symmetry.
        assert_eq!(of(Amount::ReducedAmplitude, 3.0), 8.0 * 576.0);
    }

    #[test]
    fn a_list_of_another_symmetry_is_refused() {
        let phase = phase("fluorite");
        for (list, reason) in [
            (vec![listed([1, 1, 1], 2, 1.0)], "2 reflections equivalent"),
            (
                vec![listed([1, 1, 1], 8, 1.0); 2],
                "16 reflections equivalent",
            ),
            (vec![listed([1, 0, 0], 6, 1.0)], "absent"),
            (vec![listed([1, 1, 1], 8, -1.0)], "negative"),
            (vec![listed([0, 0, 0], 1, 1.0)], "no reflection"),
        ] {
            let error = FixedIntensities::new(&phase, Amount::Area, &list).unwrap_err();
            assert!(error.to_string().contains(reason), "{error}");
        }
        let empty = [listed([1, 0, 0], 6, 0.0), listed([1, 1, 1], 8, 1.0)];
        assert!(FixedIntensities::new(&phase, Amount::Area, &empty).is_ok());
    }
}
