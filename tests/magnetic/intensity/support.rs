//! Diffraction by an explicit block of cells, written apart from the crate: atoms and moments in
//! Cartesian axes, one term for each atom.

use braggfit::magnetic::{
    Displacement, FormFactor, LENGTH_PER_MAGNETON, ModeStructure, Model, RadialIntegral,
    Reflection, Strength, Structure,
};
use std::f64::consts::{PI, TAU};

pub type V = [f64; 3];
pub type M = [[f64; 3]; 3];

pub fn dot(a: V, b: V) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

pub fn cross(a: V, b: V) -> V {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    })
}

pub fn of(m: &M, v: V) -> V {
    m.map(|row| dot(row, v))
}

/// The cell vectors as rows.
pub fn axes(cell: [f64; 6]) -> M {
    let [a, b, c, alpha, beta, gamma] = cell;
    let [ca, cb, cg] = [alpha, beta, gamma].map(|x| x.to_radians().cos());
    let sg = gamma.to_radians().sin();
    let cy = (ca - cb * cg) / sg;
    [
        [a, 0.0, 0.0],
        [b * cg, b * sg, 0.0],
        [c * cb, c * cy, c * (1.0 - cb * cb - cy * cy).sqrt()],
    ]
}

pub fn reciprocal(axes: &M) -> M {
    let volume = dot(axes[0], cross(axes[1], axes[2]));
    std::array::from_fn(|i| cross(axes[(i + 1) % 3], axes[(i + 2) % 3]).map(|x| x / volume))
}

pub fn combine(axes: &M, v: V) -> V {
    std::array::from_fn(|c| (0..3).map(|i| v[i] * axes[i][c]).sum())
}

/// The primitive cell a, (a + b)/2, c of a C-centred cell with edges 5.3, 8 and 6.2: the twofold
/// axis along a mixes two axes of different lengths.
pub fn halved() -> [f64; 6] {
    let side = 2.65_f64.hypot(4.0);
    [
        5.3,
        side,
        6.2,
        90.0,
        90.0,
        (2.65 / side).acos().to_degrees(),
    ]
}

/// Written out in full for the tests: a point goes to `rotation`·x + `translation`, x₄ to
/// `index`·x + `sign`·x₄ + `shift` with x₄ = k·x, the moment to ±det·rotation·m.
#[derive(Clone, Copy)]
pub struct Op {
    pub text: &'static str,
    pub rotation: M,
    pub translation: V,
    pub time: f64,
    pub index: V,
    pub sign: f64,
    pub shift: f64,
}

pub struct Point {
    pub place: V,
    pub moment: V,
    pub atom: usize,
    /// U in Cartesian axes.
    pub spread: M,
    pub weight: f64,
}

/// All atoms of `size` cells for a model with one wave and the whole group `ops`.
pub fn block(model: &Model, ops: &[Op], size: [i32; 3]) -> Vec<Point> {
    let axes = axes(model.cell);
    let inverse = reciprocal(&axes);
    let edges: V = std::array::from_fn(|i| dot(axes[i], axes[i]).sqrt());
    let k = model.waves[0];
    let mut sites = Vec::new();
    for (number, atom) in model.atoms.iter().enumerate() {
        let spread: M = match atom.displacement {
            Displacement::Isotropic(u) => {
                std::array::from_fn(|i| std::array::from_fn(|j| if i == j { u } else { 0.0 }))
            }
            Displacement::Anisotropic(u) => {
                let full = [[u[0], u[5], u[4]], [u[5], u[1], u[3]], [u[4], u[3], u[2]]];
                std::array::from_fn(|c| {
                    std::array::from_fn(|d| {
                        let mut sum = 0.0;
                        for i in 0..3 {
                            for j in 0..3 {
                                let stars = [i, j].map(|n| dot(inverse[n], inverse[n]).sqrt());
                                sum += axes[i][c] * axes[j][d] * full[i][j] * stars[0] * stars[1];
                            }
                        }
                        sum
                    })
                })
            }
        };
        let wave = &atom.moments[0];
        for op in ops {
            // Cartesian matrix: columns are the images of the Cartesian axes.
            let turn = |v: V| {
                let fractional: V = std::array::from_fn(|i| dot(inverse[i], v));
                combine(&axes, of(&op.rotation, fractional))
            };
            let determinant = dot(op.rotation[0], cross(op.rotation[1], op.rotation[2]));
            let columns: M = std::array::from_fn(|i| {
                turn(std::array::from_fn(|c| if c == i { 1.0 } else { 0.0 }))
            });
            let turned_spread: M = std::array::from_fn(|c| {
                std::array::from_fn(|d| {
                    let mut sum = 0.0;
                    for (i, row) in spread.iter().enumerate() {
                        for (j, u) in row.iter().enumerate() {
                            sum += columns[i][c] * u * columns[j][d];
                        }
                    }
                    sum
                })
            });
            for n in 0..size[0] * size[1] * size[2] {
                let cell = [n % size[0], n / size[0] % size[1], n / (size[0] * size[1])];
                let x: V = std::array::from_fn(|i| f64::from(cell[i]) + atom.position[i]);
                let moved = of(&op.rotation, x);
                let new: V = std::array::from_fn(|i| moved[i] + op.translation[i]);
                let fourth = op.sign * (dot(k, new) - dot(op.index, x) - op.shift);
                let angle = TAU * (fourth - dot(k, atom.position));
                let component =
                    |i: usize| wave.real[i] * angle.cos() + wave.imaginary[i] * angle.sin();
                let moment = combine(&axes, std::array::from_fn(|i| component(i) / edges[i]));
                sites.push(Point {
                    place: combine(&axes, new),
                    moment: turn(moment).map(|m| m * determinant * op.time),
                    atom: number,
                    spread: turned_spread,
                    weight: atom.occupancy,
                });
            }
        }
    }
    sites
}

/// |F⊥|² in fm² for one cell of the model, at q in 1/Å.
pub fn intensity(sites: &[Point], cells: i32, factors: &[FormFactor], q: V) -> f64 {
    let square = dot(q, q);
    let factors: Vec<f64> = factors.iter().map(|f| f.at(square / 4.0).0).collect();
    let mut sum = [[0.0; 3]; 2];
    for site in sites {
        let along = dot(q, site.moment) / square;
        let across: V = std::array::from_fn(|i| site.moment[i] - along * q[i]);
        let damping = (-2.0 * PI * PI * dot(q, of(&site.spread, q))).exp();
        let (sine, cosine) = (TAU * dot(q, site.place)).sin_cos();
        let weight = site.weight * damping * factors[site.atom];
        for i in 0..3 {
            sum[0][i] += weight * cosine * across[i];
            sum[1][i] += weight * sine * across[i];
        }
    }
    let scale = (LENGTH_PER_MAGNETON / f64::from(cells)).powi(2);
    scale * (dot(sum[0], sum[0]) + dot(sum[1], sum[1]))
}

/// Lines (1/d², intensity) of the powder of the block with 1/d² up to `radius`², from every
/// vector of its reciprocal lattice.
pub fn powder(model: &Model, ops: &[Op], size: [i32; 3], smallest: f64) -> Vec<(f64, f64)> {
    let factors: Vec<FormFactor> = model.atoms.iter().map(|a| a.form_factor.clone()).collect();
    scan(
        model.cell,
        &block(model, ops, size),
        &factors,
        size,
        smallest,
    )
}

pub fn scan(
    cell: [f64; 6],
    sites: &[Point],
    factors: &[FormFactor],
    size: [i32; 3],
    smallest: f64,
) -> Vec<(f64, f64)> {
    let axes = axes(cell);
    let stars = reciprocal(&axes);
    let ends: [i32; 3] = std::array::from_fn(|i| {
        (dot(axes[i], axes[i]).sqrt() * f64::from(size[i]) / smallest).ceil() as i32
    });
    let mut lines = Vec::new();
    for h in -ends[0]..=ends[0] {
        for k in -ends[1]..=ends[1] {
            for l in -ends[2]..=ends[2] {
                let index = [h, k, l];
                let q = combine(
                    &stars,
                    std::array::from_fn(|i| f64::from(index[i]) / f64::from(size[i])),
                );
                let square = dot(q, q);
                if index != [0; 3] && square <= smallest.powi(-2) {
                    let cells = size.iter().product();
                    lines.push((square, intensity(sites, cells, factors, q)));
                }
            }
        }
    }
    merge(lines)
}

/// The same lines from the crate.
pub fn lines(structure: &Structure, smallest: f64) -> Vec<(f64, f64)> {
    let list = structure.reflections(smallest).unwrap();
    collect(&list, |r| structure.evaluate(r))
}

pub fn mode_lines(structure: &ModeStructure, smallest: f64) -> Vec<(f64, f64)> {
    let list = structure.reflections(smallest).unwrap();
    collect(&list, |r| structure.evaluate(r))
}

fn collect(list: &[Reflection], evaluate: impl Fn(&Reflection) -> Strength) -> Vec<(f64, f64)> {
    let line = |r| {
        let strength = evaluate(r);
        assert!((strength.spacing - r.spacing).abs() < 1.0e-12 * r.spacing);
        (strength.spacing.powi(-2), strength.intensity)
    };
    merge(list.iter().map(line).collect())
}

pub fn merge(mut lines: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    lines.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (square, intensity) in lines {
        match merged.last_mut() {
            Some(last) if square - last.0 < 1.0e-9 * square => last.1 += intensity,
            _ => merged.push((square, intensity)),
        }
    }
    let strongest = merged.iter().map(|l| l.1).fold(0.0, f64::max);
    merged.retain(|l| l.1 > 1.0e-12 * strongest);
    merged
}

/// Relative 1e-9 for every line, with 1e-12 of the strongest for the rounding of the sums.
pub fn assert_same(found: &[(f64, f64)], expected: &[(f64, f64)]) {
    assert!(
        expected.len() > 5,
        "too few lines to test: {}",
        expected.len()
    );
    let strongest = expected.iter().map(|l| l.1).fold(0.0, f64::max);
    assert_eq!(found.len(), expected.len());
    for (f, e) in found.iter().zip(expected) {
        assert!((f.0 - e.0).abs() < 1.0e-9 * e.0, "{f:?} {e:?}");
        assert!(
            (f.1 - e.1).abs() < 1.0e-9 * e.1 + 1.0e-12 * strongest,
            "{f:?} {e:?}"
        );
    }
}

/// Made-up coefficients.
pub fn factor(width: f64) -> FormFactor {
    let integral = |order, gaussians, constant| RadialIntegral {
        order,
        gaussians,
        constant,
    };
    FormFactor::dipole(
        integral(0, [[0.4, width], [0.35, 0.5 * width], [0.27, 2.0]], -0.02),
        integral(
            2,
            [[1.2, 0.9 * width], [0.8, 0.4 * width], [0.3, 1.5]],
            0.004,
        ),
        0.3,
    )
}
