//! The conventional cells of a lattice that is given by any of its cells: its two-fold axes (Le
//! Page, J. Appl. Cryst. 15 (1982) 255) generate the rotations, and the axes of those are the edges.

use crate::index::form::{Lattice, System, direct};
use crate::index::reduce::{edges, niggli_axes};
use crate::index::{IndexError, refuse};

type Ints = [i32; 3];
type Whole = [Ints; 3];
type Matrix = [[f64; 3]; 3];

#[derive(Clone, Debug, PartialEq)]
pub struct Conventional {
    pub system: System,
    pub lattice: Lattice,
    /// With the edges and angles that the given cell leads to.
    pub measured: [f64; 6],
    /// With those that the system asks for, the mean over its rotations.
    pub cell: [f64; 6],
    /// Rows: its edges along those of the given cell.
    pub axes: Matrix,
    /// The largest angle, in degrees, between an axis of the lattice and the plane normal that
    /// would be parallel to it.
    pub off: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Conventionals {
    /// The primitive cell of Niggli.
    pub reduced: [f64; 6],
    /// Rows: its edges along those of the given cell.
    pub axes: Matrix,
    /// The highest symmetry first; the last is triclinic.
    pub cells: Vec<Conventional>,
    /// One for each two-fold axis, and where that is C-centred the I-centred one of the same axis
    /// after it.
    pub monoclinic: Vec<Conventional>,
}

/// A two-fold axis in the reduced cell.
struct Axis {
    along: Ints,
    /// The lattice plane across it.
    plane: Ints,
    off: f64,
}

fn dot(g: &Matrix, a: [f64; 3], b: [f64; 3]) -> f64 {
    let row = |i: usize| (0..3).map(|j| g[i][j] * b[j]).sum::<f64>();
    (0..3).map(|i| a[i] * row(i)).sum()
}

fn real(v: Ints) -> [f64; 3] {
    v.map(f64::from)
}

fn cross(a: Ints, b: Ints) -> Ints {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn along(a: Ints, b: Ints) -> i32 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn determinant([a, b, c]: Whole) -> i32 {
    along(a, cross(b, c))
}

fn negative(v: Ints) -> Ints {
    v.map(|n| -n)
}

fn add(a: Ints, b: Ints) -> Ints {
    [0, 1, 2].map(|i| a[i] + b[i])
}

/// Without a common factor, the first index that is not zero positive.
fn shortest(v: Ints) -> Ints {
    let common = v.into_iter().fold(0, |a, b| {
        let (mut a, mut b): (i32, i32) = (a, b.abs());
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    });
    let v = v.map(|n| n / common.max(1));
    match v.iter().find(|n| **n != 0) {
        Some(n) if *n < 0 => negative(v),
        _ => v,
    }
}

/// Indices up to 2 are enough in a reduced cell.
fn small() -> Vec<Ints> {
    let all = (0..125).map(|n| [n / 25 - 2, n / 5 % 5 - 2, n % 5 - 2]);
    all.filter(|v| *v != [0; 3] && shortest(*v) == *v).collect()
}

fn two_folds(g: &Matrix, within: f64) -> Vec<Axis> {
    let reciprocal = |h: Ints| {
        let [a, b, c] = *g;
        let of = |p: [f64; 3], q: [f64; 3]| {
            [
                p[1] * q[2] - p[2] * q[1],
                p[2] * q[0] - p[0] * q[2],
                p[0] * q[1] - p[1] * q[0],
            ]
        };
        let h = real(h);
        let parts = [of(b, c), of(c, a), of(a, b)];
        [0, 1, 2].map(|i| (0..3).map(|j| h[j] * parts[j][i]).sum::<f64>())
    };
    let small = small();
    let mut axes: Vec<Axis> = Vec::new();
    for own in &small {
        for plane in &small {
            let product = along(*own, *plane);
            if !matches!(product.abs(), 1 | 2) {
                continue;
            }
            // Both in the axes of the lattice, so that one product tells their angle.
            let (u, n) = (
                real(*own),
                reciprocal(*plane).map(|x| x * f64::from(product)),
            );
            let sizes = dot(g, u, u) * dot(g, n, n);
            let share = dot(g, u, n) / sizes.sqrt();
            // The sine is exact for a small angle, where the cosine is not.
            let rest =
                [0, 1, 2].map(|i| n[i] / dot(g, n, n).sqrt() - share * u[i] / dot(g, u, u).sqrt());
            let off = dot(g, rest, rest).max(0.0).sqrt().atan2(share).to_degrees();
            if off <= within {
                let plane = if product < 0 {
                    negative(*plane)
                } else {
                    *plane
                };
                axes.push(Axis {
                    along: *own,
                    plane,
                    off,
                });
            }
        }
    }
    axes.sort_by(|a, b| a.off.total_cmp(&b.off));
    let mut known = Vec::new();
    axes.retain(|axis| {
        let new = !known.contains(&axis.along);
        known.push(axis.along);
        new
    });
    axes
}

/// Turns a vector of the reduced cell, a column.
fn turned(m: &Whole, v: Ints) -> Ints {
    m.map(|row| along(row, v))
}

fn times(a: &Whole, b: &Whole) -> Whole {
    let columns = [0, 1, 2].map(|j| turned(a, b.map(|row| row[j])));
    [0, 1, 2].map(|i| columns.map(|column| column[i]))
}

const ONE: Whole = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

fn two_fold(axis: &Axis) -> Whole {
    let share = 2 / along(axis.along, axis.plane);
    [0, 1, 2].map(|i| [0, 1, 2].map(|j| share * axis.along[i] * axis.plane[j] - ONE[i][j]))
}

/// All products; `None` where they are no group of a lattice.
fn group(of: &[Whole]) -> Option<Vec<Whole>> {
    let mut all = vec![ONE];
    let mut next = 0;
    while next < all.len() {
        for own in of {
            let made = times(own, &all[next]);
            if !all.contains(&made) {
                all.push(made);
            }
        }
        next += 1;
        if all.len() > 24 {
            return None;
        }
    }
    Some(all)
}

fn order(m: &Whole) -> i32 {
    let trace: i32 = (0..3).map(|i| m[i][i]).sum();
    match trace {
        3 => 1,
        -1 => 2,
        0 => 3,
        1 => 4,
        _ => 6,
    }
}

fn axis_of(m: &Whole) -> Ints {
    let mut power = ONE;
    let mut sum = [[0; 3]; 3];
    for _ in 0..order(m) {
        sum = [0, 1, 2].map(|i| add(sum[i], power[i]));
        power = times(&power, m);
    }
    let columns = [0, 1, 2].map(|j| sum.map(|row| row[j]));
    let own = columns.into_iter().find(|column| *column != [0; 3]);
    shortest(own.expect("a rotation leaves its axis"))
}

fn axes_of(group: &[Whole], fold: i32) -> Vec<Ints> {
    let mut all: Vec<Ints> = Vec::new();
    for m in group.iter().filter(|m| order(m) == fold) {
        let own = axis_of(m);
        if !all.contains(&own) {
            all.push(own);
        }
    }
    all
}

/// The centring of a cell whose rows are along the reduced one, if it has a letter.
fn letter(axes: Whole) -> Option<Lattice> {
    use Lattice::{A, B, C, F, I, P, R};
    let points = determinant(axes).abs();
    [P, A, B, C, I, F, R].into_iter().find(|lattice| {
        lattice.points() == f64::from(points)
            && lattice.primitive().iter().all(|v| {
                let own =
                    [0, 1, 2].map(|j| (0..3).map(|i| v[i] * f64::from(axes[i][j])).sum::<f64>());
                own.iter().all(|x| (x - x.round()).abs() < 1.0e-6)
            })
    })
}

struct Lengths<'a>(&'a Matrix);

impl Lengths<'_> {
    fn of(&self, v: Ints) -> f64 {
        dot(self.0, real(v), real(v))
    }

    fn between(&self, a: Ints, b: Ints) -> f64 {
        dot(self.0, real(a), real(b))
    }

    fn sorted(&self, mut all: Vec<Ints>) -> Vec<Ints> {
        all.sort_by(|a, b| self.of(*a).total_cmp(&self.of(*b)));
        all
    }
}

fn right_handed(axes: Whole) -> Whole {
    match determinant(axes) < 0 {
        true => axes.map(negative),
        false => axes,
    }
}

/// Edges along the axes of the group, and the letter that this gives the lattice.
fn setting(g: &Matrix, group: &[Whole]) -> Option<(System, Whole)> {
    let size = Lengths(g);
    let about = |c: Ints, fold: i32| {
        let turns = |m: &&Whole| order(m) == fold && axis_of(m) == c;
        *group.iter().find(turns).expect("the axis has its turn")
    };
    let across = |c: Ints| {
        let twos = axes_of(group, 2).into_iter();
        size.sorted(twos.filter(|own| *own != c).collect())
    };
    Some(match group.len() {
        1 => (System::Triclinic, ONE),
        2 => {
            let axis = axes_of(group, 2)[0];
            (
                System::Monoclinic,
                monoclinic(g, &group[1], axis, &[Lattice::P, Lattice::C])?,
            )
        }
        4 => {
            let [a, b, c]: Whole = size.sorted(axes_of(group, 2)).try_into().ok()?;
            let axes = match letter([a, b, c])? {
                Lattice::A => [b, c, a],
                Lattice::B => [a, c, b],
                _ => [a, b, c],
            };
            (System::Orthorhombic, right_handed(axes))
        }
        6 => {
            let c = *axes_of(group, 3).first()?;
            let a = *across(c).first()?;
            let b = turned(&about(c, 3), a);
            let mut axes = [a, b, c];
            if determinant(axes) < 0 {
                axes = [a, b, negative(c)];
            }
            if letter(axes).is_none() {
                // The reverse setting: half a turn about c makes the obverse one of it.
                axes = [negative(axes[0]), negative(axes[1]), axes[2]];
            }
            (System::Trigonal, axes)
        }
        8 => {
            let c = *axes_of(group, 4).first()?;
            let a = *across(c).first()?;
            let axes = [a, turned(&about(c, 4), a), c];
            (System::Tetragonal, right_handed_along(axes))
        }
        12 => {
            let c = *axes_of(group, 6).first()?;
            let a = *across(c).first()?;
            let axes = [a, turned(&about(c, 3), a), c];
            (System::Hexagonal, right_handed_along(axes))
        }
        24 => {
            let axes: Whole = axes_of(group, 4).try_into().ok()?;
            (System::Cubic, right_handed(axes))
        }
        _ => return None,
    })
}

fn right_handed_along([a, b, c]: Whole) -> Whole {
    match determinant([a, b, c]) < 0 {
        true => [a, b, negative(c)],
        false => [a, b, c],
    }
}

/// b along the axis, a and c the shortest across it that give the lattice one of the letters, β
/// not acute.
fn monoclinic(g: &Matrix, two: &Whole, b: Ints, letters: &[Lattice]) -> Option<Whole> {
    let size = Lengths(g);
    // What the turn reverses lies across the axis.
    let across = |v: &Ints| turned(two, *v) == negative(*v);
    let mut net: Vec<Ints> = Vec::new();
    let reach = 4;
    let side = 2 * reach + 1;
    for n in 0..side * side * side {
        let v = [n / (side * side), n / side % side, n % side].map(|n| n - reach);
        if v != [0; 3] && across(&v) && shortest(v) == v {
            net.push(v);
        }
    }
    let net = size.sorted(net);
    let mut best: Option<(f64, Whole)> = None;
    for (at, first) in net.iter().enumerate() {
        for second in &net[at + 1..] {
            let sum = size.of(*first) + size.of(*second);
            if best.is_some_and(|(least, _)| sum >= least * (1.0 - 1.0e-9)) {
                continue;
            }
            for [a, c] in [[*first, *second], [*second, *first]] {
                let c = match size.between(a, c) > 0.0 {
                    true => negative(c),
                    false => c,
                };
                let axes = [a, b, c];
                if letter(axes).is_some_and(|own| letters.contains(&own)) {
                    best = Some((sum, axes));
                    break;
                }
            }
        }
    }
    let [a, b, c] = best?.1;
    Some(match determinant([a, b, c]) < 0 {
        true => [a, negative(b), c],
        false => [a, b, c],
    })
}

/// The mean of the lengths and angles over the rotations.
fn mean(g: &Matrix, group: &[Whole]) -> Matrix {
    let columns = |m: &Whole| [0, 1, 2].map(|j| real(m.map(|row| row[j])));
    let mut sum = [[0.0; 3]; 3];
    for m in group {
        let own = columns(m);
        for i in 0..3 {
            for j in 0..3 {
                sum[i][j] += dot(g, own[i], own[j]) / group.len() as f64;
            }
        }
    }
    sum
}

fn cell_along(g: &Matrix, axes: Whole) -> [f64; 6] {
    let own = |i: usize, j: usize| dot(g, real(axes[i]), real(axes[j]));
    edges([
        own(0, 0),
        own(1, 1),
        own(2, 2),
        own(1, 2),
        own(0, 2),
        own(0, 1),
    ])
}

/// The angles that the system fixes, without the rounding of the mean.
fn exact(system: System, [a, b, c, alpha, beta, gamma]: [f64; 6]) -> [f64; 6] {
    match system {
        System::Triclinic => [a, b, c, alpha, beta, gamma],
        System::Monoclinic => [a, b, c, 90.0, beta, 90.0],
        System::Orthorhombic => [a, b, c, 90.0, 90.0, 90.0],
        System::Tetragonal => [a, a, c, 90.0, 90.0, 90.0],
        System::Trigonal | System::Hexagonal => [a, a, c, 90.0, 90.0, 120.0],
        System::Cubic => [a, a, a, 90.0, 90.0, 90.0],
    }
}

/// The conventional cells of the lattice of `cell`, with axes that are off by up to `within`
/// degrees.
pub fn conventional(
    cell: [f64; 6],
    lattice: Lattice,
    within: f64,
) -> Result<Conventionals, IndexError> {
    if !(0.0..=10.0).contains(&within) {
        return refuse(format!("{within}° is not a tolerance between 0 and 10°"));
    }
    let [a, b, c, ..] = cell;
    let share = crate::index::inverse(cell)
        .map_or(0.0, |own| crate::index::form::volume(own) / (a * b * c));
    // Of a cell that is all but flat, rounding decides the symmetry.
    if [a, b, c].iter().any(|edge| *edge <= 0.0) || share.is_nan() || share < 1.0e-3 {
        return refuse("no lattice has a cell with these edges and angles");
    }
    let (reduced, reduction) = niggli_axes(cell, lattice);
    let [aa, bb, cc, bc, ac, ab] = direct(reduced);
    let g = [[aa, ab, ac], [ab, bb, bc], [ac, bc, cc]];
    let start = lattice.primitive();
    let given = |own: Ints| -> [f64; 3] {
        let primitive = [0, 1, 2].map(|j| (0..3).map(|i| own[i] * reduction[i][j]).sum::<i32>());
        [0, 1, 2].map(|j| (0..3).map(|i| f64::from(primitive[i]) * start[i][j]).sum())
    };
    // Two axes a rounding apart belong together.
    let axes = two_folds(&g, within.max(1.0e-4));
    let along = |group: &[Whole], off: f64, (system, own): (System, Whole)| {
        let lattice = letter(own)?;
        Some(Conventional {
            system,
            lattice,
            measured: cell_along(&g, own),
            cell: exact(system, cell_along(&mean(&g, group), own)),
            axes: own.map(given),
            off,
        })
    };
    let made = |group: &[Whole], off: f64| along(group, off, setting(&g, group)?);
    let mut cells: Vec<Conventional> = Vec::new();
    let mut last = 0;
    for count in 0..=axes.len() {
        let near = |next: &Axis| count > 0 && next.off - axes[count - 1].off < 1.0e-4;
        if axes.get(count).is_some_and(near) {
            continue;
        }
        let of: Vec<Whole> = axes[..count].iter().map(two_fold).collect();
        let Some(group) = group(&of) else { break };
        // Of an axis that the others imply but that is off by more, there is no cell.
        let off = |own: &Ints| {
            axes.iter()
                .find(|axis| axis.along == *own)
                .map(|axis| axis.off)
        };
        let offs: Option<Vec<f64>> = axes_of(&group, 2).iter().map(off).collect();
        let Some(offs) = offs.filter(|_| group.len() != last) else {
            continue;
        };
        last = group.len();
        cells.extend(made(&group, offs.into_iter().fold(0.0, f64::max)));
    }
    cells.reverse();
    let monoclinic = axes.iter().flat_map(|axis| {
        let group = [ONE, two_fold(axis)];
        let body = monoclinic(&g, &group[1], axis.along, &[Lattice::I]);
        let body = body.and_then(|own| along(&group, axis.off, (System::Monoclinic, own)));
        made(&group, axis.off).into_iter().chain(body)
    });
    Ok(Conventionals {
        reduced,
        axes: ONE.map(given),
        monoclinic: monoclinic.collect(),
        cells,
    })
}
