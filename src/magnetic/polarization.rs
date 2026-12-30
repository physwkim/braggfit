use crate::magnetic::Error;
use crate::magnetic::cell::{Cell, apply, dot, form};
use num_complex::Complex64;

/// The amplitude of a moment of 1 along ±`direction`, given in the axes a, b, c. With it a wave is
/// a sine wave, `cos(2πk·R)` in the cell at R.
pub fn sine_wave(cell: [f64; 6], direction: [f64; 3]) -> Result<[Complex64; 3], Error> {
    let cell = Cell::new(cell)?;
    let unit = unit(&cell, direction).ok_or(Error::Direction(direction))?;
    Ok(std::array::from_fn(|a| {
        Complex64::from(unit[a] * cell.lengths[a])
    }))
}

/// The amplitude of a moment of 1 that turns across `axis`, given in the axes a, b, c, by
/// 2πk·R in the cell at R, counterclockwise as seen from the tip of `axis`. With `axis` along k
/// this is a right-handed screw; with `axis` across k it is a cycloid. The complex conjugate
/// has the other hand.
///
/// The moment starts in the plane of `axis` and a, or b if a is along `axis`; a coefficient
/// `exp(−iφ)` turns it by φ.
pub fn helix(cell: [f64; 6], axis: [f64; 3]) -> Result<[Complex64; 3], Error> {
    let refuse = || Error::Direction(axis);
    let cell = Cell::new(cell)?;
    let normal = unit(&cell, axis).ok_or_else(refuse)?;
    let along = apply(&cell.metric, normal);
    let across = |edge: usize| {
        let part = along[edge];
        let vector: [f64; 3] =
            std::array::from_fn(|a| f64::from(u8::from(a == edge)) - part * normal[a]);
        let is_long = form(&cell.metric, vector) > 1.0e-6 * cell.metric[edge][edge];
        is_long.then_some(vector)
    };
    let start = across(0).or_else(|| across(1)).ok_or_else(refuse)?;
    let start = unit(&cell, start).ok_or_else(refuse)?;
    let next = cross(&cell, normal, start);
    Ok(std::array::from_fn(|a| {
        Complex64::new(start[a], next[a]) * cell.lengths[a]
    }))
}

fn unit(cell: &Cell, v: [f64; 3]) -> Option<[f64; 3]> {
    let length = form(&cell.metric, v).sqrt();
    (length > 0.0 && length.is_finite()).then(|| v.map(|c| c / length))
}

fn cross(cell: &Cell, p: [f64; 3], q: [f64; 3]) -> [f64; 3] {
    let g = &cell.metric;
    let minor = |i: usize, a: [f64; 3], b: [f64; 3]| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    };
    let volume = dot(g[0], std::array::from_fn(|i| minor(i, g[1], g[2]))).sqrt();
    let reciprocal = std::array::from_fn(|i| volume * minor(i, p, q));
    apply(&cell.reciprocal, reciprocal)
}
