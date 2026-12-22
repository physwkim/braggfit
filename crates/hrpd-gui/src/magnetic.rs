//! What a wave vector allows the moments of a site to do.

use hrpd_engine::Phase;
use hrpd_magnetic::{Amplitudes, Complex64, Operation, Orbit, SpaceGroup};
use hrpd_mcp::view;

/// The representations of a wave vector with their basis vectors on the atoms of one site.
pub struct Choices {
    /// The given wave vector first.
    pub arms: Vec<[f64; 3]>,
    pub opposite: bool,
    /// Those that keep the wave vector.
    pub operations: Vec<String>,
    /// Atoms that these make of each other; one set of coefficients belongs to each.
    pub orbits: Vec<Orbit>,
    pub representations: Vec<Choice>,
}

pub struct Choice {
    pub dimension: usize,
    /// In the order of [`Choices::operations`].
    pub characters: Vec<Complex64>,
    pub vectors: Vec<Vector>,
}

pub struct Vector {
    /// Which of [`Choices::orbits`].
    pub orbit: usize,
    pub amplitudes: Amplitudes,
}

pub fn choices(phase: &Phase, position: [f64; 3], k: [f64; 3]) -> Result<Choices, String> {
    let words = |error: &dyn std::error::Error| error.to_string();
    let operations = phase.space_group().operations().iter();
    let operations: Vec<Operation> = operations
        .map(|operation| Operation {
            rotation: operation.rotation(),
            translation: operation.translation().map(|t| t.as_f64()),
            reverses_time: false,
            extra: Vec::new(),
        })
        .collect();
    let group = SpaceGroup::new(phase.cell(), &operations).map_err(|error| words(&error))?;
    let star = group.star(k);
    let orbits = star.orbits(position);
    let representations = star.representations().into_iter().map(|representation| {
        let vectors = orbits.iter().enumerate().flat_map(|(orbit, atoms)| {
            let found = star.basis(atoms, &representation).into_iter().flatten();
            found.map(move |amplitudes| Vector { orbit, amplitudes })
        });
        Choice {
            dimension: representation.dimension,
            characters: representation.characters(),
            vectors: vectors.collect(),
        }
    });
    let representations = representations.collect();
    let operations = star.little_group.iter().map(|o| {
        let operation = hrpd_engine::operation(o.rotation, o.translation);
        operation.map(view::operation_text)
    });
    Ok(Choices {
        arms: star.arms.iter().map(|arm| arm.k).collect(),
        opposite: star.opposite.is_some(),
        operations: operations
            .collect::<Result<_, _>>()
            .map_err(|error| words(&error))?,
        orbits,
        representations,
    })
}

/// Three components, which may be fractions as 1/3.
pub fn parse_wave(text: &str) -> Result<[f64; 3], String> {
    let refuse = || format!("“{text}” is not a wave vector, such as 0 0 1/2");
    let number = |text: &str| -> Option<f64> {
        let value = match text.split_once('/') {
            Some((top, bottom)) => top.parse::<f64>().ok()? / bottom.parse::<f64>().ok()?,
            None => text.parse().ok()?,
        };
        value.is_finite().then_some(value)
    };
    let parts = text.split(|c: char| c == ',' || c.is_whitespace());
    let parts: Option<Vec<f64>> = parts.filter(|part| !part.is_empty()).map(number).collect();
    let parts = parts.ok_or_else(refuse)?;
    parts.try_into().map_err(|_| refuse())
}

/// To three decimal places: `0`, `-0.5`, `0.5 - 0.866i`.
pub fn complex(value: Complex64) -> String {
    let short = |x: f64| ((1000.0 * x).round() / 1000.0 + 0.0).to_string();
    let (re, im) = (short(value.re), short(value.im));
    let minus = im.strip_prefix('-');
    let size = match minus.unwrap_or(&im) {
        "1" => "",
        size => size,
    };
    match (&*re, &*im, minus) {
        (_, "0", _) => re,
        ("0", _, None) => format!("{size}i"),
        ("0", _, Some(_)) => format!("-{size}i"),
        (_, _, None) => format!("{re} + {size}i"),
        (_, _, Some(_)) => format!("{re} - {size}i"),
    }
}

pub fn wave(k: [f64; 3]) -> String {
    let short = |x: f64| ((1.0e4 * x).round() / 1.0e4 + 0.0).to_string();
    let [a, b, c] = k.map(short);
    format!("({a} {b} {c})")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn every_basis_vector_is_in_one_representation() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"));
        let path = path.join("../hrpd-engine/tests/data/general.cif");
        let mut phase = Phase::from_cif("g", &path).unwrap();
        let general = phase.sites()[0].xyz;
        for (k, dimensions, arms) in [
            // The four of 222, and at the zone boundary the pair that its screw axes join.
            ([0.0; 3], vec![1, 1, 1, 1], 1),
            ([0.0, 0.0, 0.5], vec![2], 1),
            ([0.0, 0.0, 0.31], vec![1, 1], 2),
            ([0.11, 0.23, 0.31], vec![1], 4),
        ] {
            let found = choices(&phase, general, k).unwrap();
            let all = &found.representations;
            let of: Vec<usize> = all.iter().map(|r| r.dimension).collect();
            assert_eq!((of, found.arms.len()), (dimensions, arms), "{k:?}");
            assert_eq!(all.iter().map(|r| r.vectors.len()).sum::<usize>(), 12);
            for r in all {
                assert_eq!(r.characters.len(), found.operations.len());
                for vector in &r.vectors {
                    let atoms = &found.orbits[vector.orbit].positions;
                    assert_eq!(vector.amplitudes.len(), atoms.len());
                }
            }
        }
        let found = choices(&phase, general, [0.0; 3]).unwrap();
        assert_eq!(found.operations[0], "x,y,z");
        assert!(found.operations.contains(&"-x+1/2,-y,z+1/2".to_owned()));
        // A centring translation belongs to the group and not to the list.
        phase
            .set_symmetry(&["I".into(), "-x,-y,-z".into()])
            .unwrap();
        let found = choices(&phase, [0.0; 3], [0.0; 3]).unwrap();
        assert_eq!(found.operations, ["x,y,z", "-x,-y,-z"]);
        // The centring fixes the second atom by the first, and a moment does not change under
        // inversion, so one of the two representations cannot be here.
        let mut counts: Vec<usize> = found
            .representations
            .iter()
            .map(|r| r.vectors.len())
            .collect();
        counts.sort_unstable();
        assert_eq!(counts, [0, 3]);
    }

    #[test]
    fn a_wave_vector_may_have_fractions() {
        assert_eq!(parse_wave("1/3, -1/2 0.25"), Ok([1.0 / 3.0, -0.5, 0.25]));
        for text in ["", "0 0", "0 0 0 0", "1/0 0 0", "a 0 0", "0 0 nan"] {
            assert!(parse_wave(text).is_err(), "{text}");
        }
    }

    #[test]
    fn a_complex_number_is_short() {
        for (re, im, text) in [
            (0.0, 0.0, "0"),
            (-0.0001, 0.0, "0"),
            (-1.0, 0.0, "-1"),
            (0.0, 1.0, "i"),
            (0.0, -1.0, "-i"),
            (0.5, -0.866_025, "0.5 - 0.866i"),
            (1.0, 1.0, "1 + i"),
        ] {
            assert_eq!(complex(Complex64::new(re, im)), text);
        }
    }
}
