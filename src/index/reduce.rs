//! Reduced cells, by which two lattices are compared.

use crate::index::Lattice;
use crate::index::form::direct;

/// The primitive cell of a centred one.
fn primitive(cell: [f64; 6], lattice: Lattice) -> [f64; 6] {
    let [g11, g22, g33, g23, g13, g12] = direct(cell);
    let g = [[g11, g12, g13], [g12, g22, g23], [g13, g23, g33]];
    let v = lattice.primitive();
    let dot = |a: [f64; 3], b: [f64; 3]| -> f64 {
        (0..3)
            .map(|i| (0..3).map(|j| a[i] * g[i][j] * b[j]).sum::<f64>())
            .sum()
    };
    [
        dot(v[0], v[0]),
        dot(v[1], v[1]),
        dot(v[2], v[2]),
        dot(v[1], v[2]),
        dot(v[0], v[2]),
        dot(v[0], v[1]),
    ]
}

/// Edges and angles of the Niggli cell (Křivý & Gruber, Acta Cryst. A32 (1976) 297), with the
/// comparisons loosened as Grosse-Kunstleve, Sauter & Adams have it (Acta Cryst. A60 (2004) 1).
pub fn niggli(cell: [f64; 6], lattice: Lattice) -> [f64; 6] {
    niggli_axes(cell, lattice).0
}

/// With the edges of the reduced cell along those of the primitive one, in rows.
pub(crate) fn niggli_axes(cell: [f64; 6], lattice: Lattice) -> ([f64; 6], [[i32; 3]; 3]) {
    let mut axes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let turn = |axes: &mut [[i32; 3]; 3], signs: [i32; 3]| {
        for (own, sign) in axes.iter_mut().zip(signs) {
            *own = own.map(|n| sign * n);
        }
    };
    let add = |axes: &mut [[i32; 3]; 3], to: usize, from: usize, times: i32| {
        let other = axes[from];
        for (own, n) in axes[to].iter_mut().zip(other) {
            *own += times * n;
        }
    };
    let [mut a, mut b, mut c, d, e, f] = primitive(cell, lattice);
    let (mut x, mut y, mut z) = (2.0 * d, 2.0 * e, 2.0 * f);
    let eps = 1.0e-5 * (a * b * c).cbrt();
    let sign = |v: f64| {
        if v > eps {
            1
        } else if v < -eps {
            -1
        } else {
            0
        }
    };
    for _ in 0..1000 {
        let equal = |p: f64, q: f64| (p - q).abs() <= eps;
        if a > b + eps || equal(a, b) && x.abs() > y.abs() + eps {
            (a, b, x, y) = (b, a, y, x);
            axes.swap(0, 1);
            turn(&mut axes, [-1; 3]);
        }
        if b > c + eps || equal(b, c) && y.abs() > z.abs() + eps {
            (b, c, y, z) = (c, b, z, y);
            axes.swap(1, 2);
            turn(&mut axes, [-1; 3]);
            continue;
        }
        let signs = [sign(x), sign(y), sign(z)];
        if signs.iter().product::<i32>() > 0 {
            turn(&mut axes, signs);
            (x, y, z) = (x.abs(), y.abs(), z.abs());
        } else {
            let mut turns = signs.map(|sign| if sign > 0 { -1 } else { 1 });
            if turns.iter().product::<i32>() < 0
                && let Some(right) = signs.iter().position(|sign| *sign == 0)
            {
                turns[right] = -1;
            }
            turn(&mut axes, turns);
            (x, y, z) = (-x.abs(), -y.abs(), -z.abs());
        }
        if x.abs() > b + eps || equal(x, b) && 2.0 * y < z - eps || equal(x, -b) && z < -eps {
            let s = if x > 0.0 { 1.0 } else { -1.0 };
            add(&mut axes, 2, 1, if x > 0.0 { -1 } else { 1 });
            (c, x, y) = (b + c - x * s, x - 2.0 * b * s, y - z * s);
        } else if y.abs() > a + eps || equal(y, a) && 2.0 * x < z - eps || equal(y, -a) && z < -eps
        {
            let s = if y > 0.0 { 1.0 } else { -1.0 };
            add(&mut axes, 2, 0, if y > 0.0 { -1 } else { 1 });
            (c, x, y) = (a + c - y * s, x - z * s, y - 2.0 * a * s);
        } else if z.abs() > a + eps || equal(z, a) && 2.0 * x < y - eps || equal(z, -a) && y < -eps
        {
            let s = if z > 0.0 { 1.0 } else { -1.0 };
            add(&mut axes, 1, 0, if z > 0.0 { -1 } else { 1 });
            (b, x, z) = (a + b - z * s, x - y * s, z - 2.0 * a * s);
        } else if x + y + z + a + b < -eps
            || (x + y + z + a + b).abs() <= eps && 2.0 * (a + y) + z > eps
        {
            add(&mut axes, 2, 0, 1);
            add(&mut axes, 2, 1, 1);
            (c, x, y) = (a + b + c + x + y + z, 2.0 * b + x + z, 2.0 * a + y + z);
        } else {
            break;
        }
    }
    (edges([a, b, c, 0.5 * x, 0.5 * y, 0.5 * z]), axes)
}

/// Edges and angles from the products a·a, b·b, c·c, b·c, a·c and a·b.
pub(crate) fn edges([a, b, c, bc, ac, ab]: [f64; 6]) -> [f64; 6] {
    let angle = |v: f64, p: f64, q: f64| (v / (p * q).sqrt()).clamp(-1.0, 1.0).acos().to_degrees();
    [
        a.sqrt(),
        b.sqrt(),
        c.sqrt(),
        angle(bc, b, c),
        angle(ac, a, c),
        angle(ab, a, b),
    ]
}

/// Whether two cells are the same lattice, to `share` of the edges.
pub fn same_lattice(one: ([f64; 6], Lattice), other: ([f64; 6], Lattice), share: f64) -> bool {
    // The reduced cells of nearly equal lattices can differ by a step of the reduction, but the
    // squares of their shortest vectors cannot.
    let lengths = |(cell, lattice): ([f64; 6], Lattice)| {
        let [a, b, c, d, e, f] = direct(niggli(cell, lattice));
        let mut all = Vec::new();
        for h in 0..=2 {
            for k in -2..=2 {
                for l in -2..=2 {
                    if h > 0 || h == 0 && (k > 0 || k == 0 && l > 0) {
                        let [h, k, l] = [h, k, l].map(f64::from);
                        let square = h * h * a + k * k * b + l * l * c;
                        all.push((square + 2.0 * (k * l * d + h * l * e + h * k * f)).sqrt());
                    }
                }
            }
        }
        all.sort_by(f64::total_cmp);
        all.truncate(13);
        all
    };
    let volume = |(cell, lattice): ([f64; 6], Lattice)| {
        crate::index::form::inverse(cell).map_or(0.0, crate::index::form::volume) / lattice.points()
    };
    (volume(one) / volume(other) - 1.0).abs() < 3.0 * share
        && lengths(one)
            .iter()
            .zip(lengths(other))
            .all(|(a, b)| (a / b - 1.0).abs() < 1.5 * share)
}

/// The monoclinic cell with b the axis and a and c the shortest two of the net across it, β
/// obtuse, and the letter of the centring that this makes of `lattice`.
pub fn monoclinic(cell: [f64; 6], lattice: Lattice) -> ([f64; 6], Lattice) {
    let [a, b, c, _, e, _] = direct(cell);
    let mut u = [1i32, 0];
    let mut v = [0i32, 1];
    let dot = |p: [i32; 2], q: [i32; 2]| {
        let [p, q] = [p, q].map(|v| v.map(f64::from));
        p[0] * q[0] * a + p[1] * q[1] * c + (p[0] * q[1] + p[1] * q[0]) * e
    };
    for _ in 0..100 {
        if dot(u, u) > dot(v, v) * (1.0 + 1.0e-9) {
            (u, v) = (v, u);
        }
        let n = (dot(u, v) / dot(u, u)).round() as i32;
        if n == 0 {
            break;
        }
        v = [v[0] - n * u[0], v[1] - n * u[1]];
    }
    if dot(u, v) > 0.0 {
        v = v.map(|n| -n);
    }
    // The centring vector is half b with half of one, the other or both of the net.
    let half = match lattice {
        Lattice::C => Some([1, 0]),
        Lattice::A => Some([0, 1]),
        Lattice::I => Some([1, 1]),
        _ => None,
    };
    let lattice_of = |u: [i32; 2], v: [i32; 2]| {
        let Some(half) = half else { return lattice };
        // half = p u + q v, modulo 2; the determinant is ±1.
        let p = (half[0] * v[1] - half[1] * v[0]).rem_euclid(2);
        let q = (half[1] * u[0] - half[0] * u[1]).rem_euclid(2);
        match (p, q) {
            (1, 0) => Lattice::C,
            (0, 1) => Lattice::A,
            _ => Lattice::I,
        }
    };
    let mut letter = lattice_of(u, v);
    if letter == Lattice::A {
        (u, v) = (v, u);
        letter = Lattice::C;
    } else if letter == Lattice::I {
        // The diagonal instead of one edge makes the usual C of it.
        let sum = [u[0] + v[0], u[1] + v[1]];
        (u, v) = if dot(u, u) <= dot(v, v) {
            (sum, u)
        } else {
            (sum, v)
        };
        if dot(u, v) > 0.0 {
            v = v.map(|n| -n);
        }
        letter = lattice_of(u, v);
    }
    let (a, c) = (dot(u, u).sqrt(), dot(v, v).sqrt());
    let beta = (dot(u, v) / (a * c)).clamp(-1.0, 1.0).acos().to_degrees();
    ([a, b.sqrt(), c, 90.0, beta, 90.0], letter)
}
