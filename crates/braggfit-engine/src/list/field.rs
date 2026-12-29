//! The field that a list of flipping ratios was measured in.

use braggfit_io::Ratios;

type Vector = [f64; 3];
type Matrix = [Vector; 3];

/// By how much sin² of the angle between a reflection and the field may miss the listed one, which
/// some reflections of a list do.
const TOLERANCE: f64 = 0.005;

/// Fractional coordinates in axes with x along a and z along c*, and back.
pub fn cell_axes([a, b, c, alpha, beta, gamma]: [f64; 6]) -> (Matrix, Matrix) {
    let [ca, cb, cg] = [alpha, beta, gamma].map(|v: f64| v.to_radians().cos());
    let sg = gamma.to_radians().sin();
    let yz = (ca - cb * cg) / sg;
    let zz = (1.0 - cb * cb - yz * yz).sqrt();
    let to = [
        [a, b * cg, c * cb],
        [0.0, b * sg, c * yz],
        [0.0, 0.0, c * zz],
    ];
    let columns: Matrix = std::array::from_fn(|j| to.map(|row| row[j]));
    let volume = dot(columns[0], cross(columns[1], columns[2]));
    let back =
        [(1, 2), (2, 0), (0, 1)].map(|(i, j)| cross(columns[i], columns[j]).map(|v| v / volume));
    (to, back)
}

/// The unit vector along the field by its components on a, b and c, and how many reflections
/// have another angle in the list.
pub fn field_of(ratios: &Ratios, cell: [f64; 6]) -> Result<(Vector, usize), String> {
    let (to, back) = cell_axes(cell);
    if !to.iter().chain(&back).flatten().all(|v| v.is_finite()) {
        return Err("a cell without a volume".into());
    }
    let turned = |v: Vector| to.map(|row| dot(row, v));
    if let Some(along) = ratios.vertical {
        let length = dot(turned(along), turned(along)).sqrt();
        if !(length > 0.0 && length.is_finite()) {
            return Err("a UB matrix without its third row".into());
        }
        return Ok((along.map(|v| v / length), 0));
    }
    // Reciprocal vectors have the rows of `back` as their axes.
    let listed: Vec<([f64; 3], f64)> = (ratios.reflections.iter())
        .filter_map(|own| Some((own.hkl, own.across?)))
        .map(|(hkl, across)| {
            let q: [f64; 3] =
                std::array::from_fn(|i| (0..3).map(|j| f64::from(hkl[j]) * back[j][i]).sum());
            let length = dot(q, q).sqrt();
            match length > 0.0 && length.is_finite() && across.is_finite() {
                true => Ok((q.map(|v| v / length), across)),
                false => {
                    let [h, k, l] = hkl;
                    Err(format!("{h} {k} {l} makes no angle with the field"))
                }
            }
        })
        .collect::<Result<_, String>>()?;
    let miss = |n: [f64; 3]| {
        listed
            .iter()
            .map(move |(q, s)| 1.0 - dot(*q, n).powi(2) - s)
    };
    // Bounded for each, so that the wrong ones do not pull.
    let sum = |n: [f64; 3]| {
        let squares = miss(n).map(|d| (d / TOLERANCE).powi(2));
        squares.map(|d| d / (d + 4.0)).sum::<f64>()
    };
    let mut best = [0.0, 0.0, 1.0];
    for i in 0..=90 {
        let (across, up) = f64::from(i).to_radians().sin_cos();
        for turn in 0..180 {
            let (sin, cos) = f64::from(2 * turn).to_radians().sin_cos();
            let n = [across * cos, across * sin, up];
            if sum(n) < sum(best) {
                best = n;
            }
        }
    }
    let mut step = 0.02;
    while step > 1.0e-10 {
        let mut is_nearer = false;
        for i in 0..3 {
            for by in [step, -step] {
                let mut n = best;
                n[i] += by;
                let length = dot(n, n).sqrt();
                let n = n.map(|v| v / length);
                if sum(n) < sum(best) {
                    (best, is_nearer) = (n, true);
                }
            }
        }
        if !is_nearer {
            step /= 2.0;
        }
    }
    let missed = miss(best).filter(|d| d.abs() > TOLERANCE).count();
    if 4 * missed > listed.len() {
        return Err(format!(
            "no direction of the field has the angles listed for the reflections: the best \
             leaves {missed} of {}",
            listed.len()
        ));
    }
    let along = back.map(|row| dot(row, best));
    Ok((
        along.map(|v| if v.abs() < 1.0e-9 { 0.0 } else { v }),
        missed,
    ))
}

fn dot(a: Vector, b: Vector) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn cross(a: Vector, b: Vector) -> Vector {
    [(1, 2), (2, 0), (0, 1)].map(|(i, j)| a[i] * b[j] - a[j] * b[i])
}

#[cfg(test)]
mod tests {
    use braggfit_io::{Ratio, Ratios};

    use super::*;

    #[test]
    fn what_has_no_direction_is_refused() {
        let of = |hkl, across| Ratios {
            wavelength: 0.8,
            polarizations: [1.0, 1.0],
            vertical: None,
            reflections: vec![Ratio {
                hkl,
                ratio: 1.0,
                sigma: 0.01,
                across: Some(across),
                nuclear: None,
            }],
        };
        let cell = [4.0, 5.0, 6.0, 90.0, 90.0, 90.0];
        assert!(field_of(&of([0, 0, 1], 0.5), cell).is_ok());
        for (ratios, cell, why) in [
            (of([0; 3], 0.5), cell, "0 0 0 makes no angle"),
            (of([0, 0, 1], f64::NAN), cell, "0 0 1 makes no angle"),
            (
                of([0, 0, 1], 0.5),
                [4.0, 5.0, 6.0, 20.0, 90.0, 150.0],
                "volume",
            ),
            (
                of([0, 0, 1], 0.5),
                [0.0, 5.0, 6.0, 90.0, 90.0, 90.0],
                "volume",
            ),
        ] {
            let refused = field_of(&ratios, cell).unwrap_err();
            assert!(refused.contains(why), "{refused}");
        }
    }
}
