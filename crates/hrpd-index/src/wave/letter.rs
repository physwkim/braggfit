//! The letters of the special points and lines of the Brillouin zones, as Cracknell, Davies, Miller
//! and Love gave them and the tables of Y. Hinuma et al., Comput. Mater. Sci. 128, 140 (2017) list
//! them. Those tables count along the axes of the conventional cell of the reciprocal lattice.

use super::lattice::{Space, over};
use super::zone::{Matrix, Stratum, Vector, times};

type Row = [i32; 3];
type Whole = [Row; 3];

const ONE: Whole = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
/// Vectors k that are apart by less are one.
const SAME: f64 = 1.0e-5;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum System {
    Triclinic,
    Monoclinic,
    Orthorhombic,
    Tetragonal,
    Hexagonal,
    Cubic,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Centring {
    P,
    C,
    I,
    F,
    R,
}

struct Point(&'static str, Vector);

struct Line {
    name: &'static str,
    at: Vector,
    along: Vector,
    /// Only the part with the parameter above zero has the name.
    ahead: bool,
}

const fn line(name: &'static str, at: Vector, along: Vector) -> Line {
    let ahead = false;
    Line {
        name,
        at,
        along,
        ahead,
    }
}

const fn ahead(name: &'static str, at: Vector, along: Vector) -> Line {
    let ahead = true;
    Line {
        name,
        at,
        along,
        ahead,
    }
}

const X: Vector = [1.0, 0.0, 0.0];
const Y: Vector = [0.0, 1.0, 0.0];
const Z: Vector = [0.0, 0.0, 1.0];
const O: Vector = [0.0; 3];
const H: f64 = 0.5;
const Q: f64 = 0.25;
const S: f64 = 1.0 / 6.0;
const T: f64 = 1.0 / 3.0;

struct Table {
    /// a*, b*, c* of the tables in those of the cell.
    axes: Whole,
    points: &'static [Point],
    lines: &'static [Line],
}

const TRICLINIC: Table = Table {
    axes: ONE,
    points: &[
        Point("Z", [0.0, 0.0, H]),
        Point("Y", [0.0, H, 0.0]),
        Point("X", [H, 0.0, 0.0]),
        Point("V", [H, H, 0.0]),
        Point("U", [H, 0.0, H]),
        Point("T", [0.0, H, H]),
        Point("R", [H, H, H]),
    ],
    lines: &[],
};

const MONOCLINIC_P: Table = Table {
    axes: ONE,
    points: &[
        Point("Z", [0.0, H, 0.0]),
        Point("B", [0.0, 0.0, H]),
        Point("Y", [H, 0.0, 0.0]),
        Point("C", [H, H, 0.0]),
        Point("D", [0.0, H, H]),
        Point("A", [-H, 0.0, H]),
        Point("E", [-H, H, H]),
    ],
    lines: &[
        line("Λ", O, Y),
        line("W", [H, 0.0, 0.0], Y),
        line("V", [0.0, 0.0, H], Y),
        line("U", [-H, 0.0, H], Y),
    ],
};

const MONOCLINIC_C: Table = Table {
    axes: [[2, 0, 0], [0, 2, 0], [0, 0, 1]],
    points: &[
        Point("Y", [0.0, H, 0.0]),
        Point("A", [0.0, 0.0, H]),
        Point("M", [0.0, H, H]),
        Point("V", [Q, Q, 0.0]),
        Point("L", [Q, Q, H]),
    ],
    lines: &[line("Λ", O, Y), line("U", [0.0, 0.0, H], Y)],
};

const ORTHORHOMBIC_P: Table = Table {
    axes: ONE,
    points: &[
        Point("X", [H, 0.0, 0.0]),
        Point("Z", [0.0, 0.0, H]),
        Point("U", [H, 0.0, H]),
        Point("Y", [0.0, H, 0.0]),
        Point("S", [H, H, 0.0]),
        Point("T", [0.0, H, H]),
        Point("R", [H, H, H]),
    ],
    lines: &[
        line("Σ", O, X),
        line("A", [0.0, 0.0, H], X),
        line("C", [0.0, H, 0.0], X),
        line("E", [0.0, H, H], X),
        line("Δ", O, Y),
        line("B", [0.0, 0.0, H], Y),
        line("D", [H, 0.0, 0.0], Y),
        line("P", [H, 0.0, H], Y),
        line("Λ", O, Z),
        line("H", [0.0, H, 0.0], Z),
        line("G", [H, 0.0, 0.0], Z),
        line("Q", [H, H, 0.0], Z),
    ],
};

/// For all three shapes of the zone.
const ORTHORHOMBIC_F: Table = Table {
    axes: [[2, 0, 0], [0, 2, 0], [0, 0, 2]],
    points: &[
        Point("T", [0.0, H, H]),
        Point("Z", [0.0, 0.0, H]),
        Point("Y", [0.0, H, 0.0]),
        Point("L", [Q, Q, Q]),
    ],
    lines: &[
        line("Σ", O, X),
        line("U", [0.0, H, H], X),
        line("A", [0.0, 0.0, H], X),
        line("C", [0.0, H, 0.0], X),
        line("Δ", O, Y),
        line("B", [0.0, 0.0, H], Y),
        line("D", [H, 0.0, 0.0], Y),
        line("Λ", O, Z),
        line("Q", [H, H, 0.0], Z),
        line("G", [H, 0.0, 0.0], Z),
        line("H", [0.0, H, 0.0], Z),
    ],
};

/// For all three shapes of the zone.
const ORTHORHOMBIC_I: Table = Table {
    axes: [[2, 0, 0], [0, 2, 0], [0, 0, 2]],
    points: &[
        Point("X", [0.0, 0.0, H]),
        Point("S", [0.0, Q, Q]),
        Point("R", [Q, 0.0, Q]),
        Point("T", [Q, Q, 0.0]),
        Point("W", [Q, Q, Q]),
    ],
    lines: &[
        line("Σ", O, X),
        line("F", [0.0, 0.0, H], X),
        line("F", [0.0, H, 0.0], X),
        line("Δ", O, Y),
        line("U", [0.0, 0.0, H], Y),
        line("U", [H, 0.0, 0.0], Y),
        line("Λ", O, Z),
        line("G", [0.0, H, 0.0], Z),
        line("G", [H, 0.0, 0.0], Z),
        line("P", [Q, Q, 0.0], Z),
        line("Q", [Q, 0.0, Q], Y),
        line("D", [0.0, Q, Q], X),
    ],
};

/// For both shapes of the zone.
const ORTHORHOMBIC_C: Table = Table {
    axes: [[2, 0, 0], [0, 2, 0], [0, 0, 1]],
    points: &[
        Point("Y", [0.0, H, 0.0]),
        Point("T", [0.0, H, H]),
        Point("Z", [0.0, 0.0, H]),
        Point("S", [Q, Q, 0.0]),
        Point("R", [Q, Q, H]),
    ],
    lines: &[
        line("Σ", O, X),
        line("C", [0.0, H, 0.0], X),
        line("A", [0.0, 0.0, H], X),
        line("E", [0.0, H, H], X),
        line("Δ", O, Y),
        line("F", [H, 0.0, 0.0], Y),
        line("B", [0.0, 0.0, H], Y),
        line("G", [H, 0.0, H], Y),
        line("Λ", O, Z),
        line("H", [0.0, H, 0.0], Z),
        line("D", [Q, Q, 0.0], Z),
    ],
};

const TETRAGONAL_P: Table = Table {
    axes: ONE,
    points: &[
        Point("Z", [0.0, 0.0, H]),
        Point("M", [H, H, 0.0]),
        Point("A", [H, H, H]),
        Point("R", [0.0, H, H]),
        Point("X", [0.0, H, 0.0]),
    ],
    lines: &[
        line("Λ", O, Z),
        line("V", [H, H, 0.0], Z),
        line("W", [0.0, H, 0.0], Z),
        line("Σ", O, [1.0, 1.0, 0.0]),
        line("S", [0.0, 0.0, H], [1.0, 1.0, 0.0]),
        line("Δ", O, Y),
        line("U", [0.0, 0.0, H], Y),
        line("Y", [0.0, H, 0.0], X),
        line("T", [0.0, H, H], X),
    ],
};

/// For both shapes of the zone.
const TETRAGONAL_I: Table = Table {
    axes: [[1, 1, 0], [-1, 1, 0], [0, 0, 2]],
    points: &[
        Point("M", [H, H, 0.0]),
        Point("X", [0.0, H, 0.0]),
        Point("P", [0.0, H, Q]),
        Point("N", [Q, Q, Q]),
    ],
    lines: &[
        line("Λ", O, Z),
        line("V", [H, H, 0.0], Z),
        line("W", [0.0, H, 0.0], Z),
        line("Σ", O, [1.0, 1.0, 0.0]),
        line("F", [0.0, 0.0, H], [1.0, 1.0, 0.0]),
        line("Δ", O, Y),
        line("Y", [0.0, H, 0.0], X),
        line("U", [0.0, 0.0, H], Y),
        line("Q", [0.0, H, Q], [1.0, -1.0, 0.0]),
    ],
};

const HEXAGONAL: Table = Table {
    axes: [[1, 0, 0], [-1, 1, 0], [0, 0, 1]],
    points: &[
        Point("A", [0.0, 0.0, H]),
        Point("K", [2.0 * T, T, 0.0]),
        Point("H", [2.0 * T, T, H]),
        Point("M", [H, 0.0, 0.0]),
        Point("L", [H, 0.0, H]),
    ],
    lines: &[
        line("Δ", O, Z),
        ahead("P", [2.0 * T, T, 0.0], Z),
        ahead("PA", [2.0 * T, T, 0.0], [0.0, 0.0, -1.0]),
        line("U", [H, 0.0, 0.0], Z),
        line("Σ", O, X),
        line("R", [0.0, 0.0, H], X),
        line("Λ", O, [1.0, H, 0.0]),
        line("T", [H, 0.0, 0.0], [1.0, 2.0, 0.0]),
        line("Q", [0.0, 0.0, H], [1.0, H, 0.0]),
        line("S", [H, 0.0, H], [1.0, 2.0, 0.0]),
    ],
};

/// For both shapes of the zone.
const RHOMBOHEDRAL: Table = Table {
    axes: [[-1, -1, 0], [2, -1, 0], [0, 0, 3]],
    points: &[
        Point("T", [0.0, 0.0, H]),
        Point("L", [T, S, S]),
        Point("F", [H, 0.0, 0.0]),
    ],
    lines: &[
        line("Λ", O, Z),
        line("P", [T, -T, 0.0], Z),
        line("Σ", O, X),
        line("Q", [S, -S, T], [1.0, 1.0, 0.0]),
        line("Y", [T, 0.0, S], Y),
        line("B", [0.0, 0.0, H], X),
    ],
};

const CUBIC_P: Table = Table {
    axes: ONE,
    points: &[
        Point("R", [H, H, H]),
        Point("M", [H, H, 0.0]),
        Point("X", [0.0, H, 0.0]),
    ],
    lines: &[
        line("Δ", O, Y),
        line("T", [H, H, 0.0], Z),
        line("Λ", O, [1.0; 3]),
        line("Z", [0.0, H, 0.0], X),
        line("ZA", [H, 0.0, 0.0], Y),
        line("Σ", O, [1.0, 1.0, 0.0]),
        line("S", [0.0, H, 0.0], [1.0, 0.0, 1.0]),
    ],
};

const CUBIC_F: Table = Table {
    axes: [[2, 0, 0], [0, 2, 0], [0, 0, 2]],
    points: &[
        Point("X", [0.0, H, 0.0]),
        Point("L", [Q, Q, Q]),
        Point("W", [Q, H, 0.0]),
    ],
    lines: &[
        line("Δ", O, Y),
        line("Λ", O, [1.0; 3]),
        line("V", [0.0, H, 0.0], X),
        line("VA", [H, 0.0, 0.0], Y),
        line("Σ", O, [1.0, 1.0, 0.0]),
        line("S", [0.0, H, 0.0], [1.0, 0.0, 1.0]),
        line("Q", [Q, H, 0.0], [0.0, -1.0, 1.0]),
    ],
};

const CUBIC_I: Table = Table {
    axes: [[2, 0, 0], [0, 2, 0], [0, 0, 2]],
    points: &[
        Point("H", [0.0, H, 0.0]),
        Point("P", [Q, Q, Q]),
        Point("N", [Q, Q, 0.0]),
    ],
    lines: &[
        line("Δ", O, Y),
        line("Λ", O, [1.0; 3]),
        line("F", [0.0, H, 0.0], [1.0, -1.0, 1.0]),
        line("D", [Q, Q, 0.0], Z),
        line("Σ", O, [1.0, 1.0, 0.0]),
        line("G", [0.0, H, 0.0], [1.0, -1.0, 0.0]),
    ],
};

fn table(system: System, centring: Centring) -> Option<&'static Table> {
    use Centring::{C, F, I, P, R};
    Some(match (system, centring) {
        (System::Triclinic, P) => &TRICLINIC,
        (System::Monoclinic, P) => &MONOCLINIC_P,
        (System::Monoclinic, C) => &MONOCLINIC_C,
        (System::Orthorhombic, P) => &ORTHORHOMBIC_P,
        (System::Orthorhombic, C) => &ORTHORHOMBIC_C,
        (System::Orthorhombic, I) => &ORTHORHOMBIC_I,
        (System::Orthorhombic, F) => &ORTHORHOMBIC_F,
        (System::Tetragonal, P) => &TETRAGONAL_P,
        (System::Tetragonal, I) => &TETRAGONAL_I,
        (System::Hexagonal, P) => &HEXAGONAL,
        (System::Hexagonal, R) => &RHOMBOHEDRAL,
        (System::Cubic, P) => &CUBIC_P,
        (System::Cubic, F) => &CUBIC_F,
        (System::Cubic, I) => &CUBIC_I,
        _ => return None,
    })
}

/// The letters for one lattice, in the axes of its primitive reciprocal cell.
pub struct Letters {
    points: Vec<(&'static str, Vector)>,
    lines: Vec<(&'static Line, Vector, Vector)>,
}

impl Letters {
    /// None of a lattice whose conventional cell is not found.
    pub fn of(space: &Space) -> Self {
        let made = standard(space).and_then(|(system, axes)| {
            let table = table(system, centring(&axes)?)?;
            // k·a, k·b, k·c of the standard cell are what the tables count.
            let into = super::lattice::inverted(&axes.map(|row| row.map(f64::from)))?;
            let own = |v: Vector| {
                let along = |j: usize| (0..3).map(|i| v[i] * f64::from(table.axes[i][j])).sum();
                over(&into, std::array::from_fn(along))
            };
            let mut points = vec![("Γ", O)];
            points.extend(table.points.iter().map(|Point(name, at)| (*name, own(*at))));
            let line = |line: &'static Line| (line, own(line.at), own(line.along));
            Some(Self {
                points,
                lines: table.lines.iter().map(line).collect(),
            })
        });
        made.unwrap_or(Self {
            points: vec![("Γ", O)],
            lines: Vec::new(),
        })
    }

    /// Of the vector k of a stratum, the shortest of its star: planes and the other vectors have
    /// none here.
    pub fn name(
        &self,
        operations: &[Matrix],
        stratum: &Stratum,
        k: Vector,
    ) -> Option<&'static str> {
        let at = |(_, at): &&(_, Vector)| operations.iter().any(|m| whole(less(times(m, *at), k)));
        let point = || self.points.iter().find(at).map(|own| own.0);
        // Outside the zone the tables go on with a line of another letter.
        let line = |shifted| self.line(operations, stratum, k, shifted);
        match stratum.along.len() {
            0 => point(),
            1 => point().or_else(|| line(false)).or_else(|| line(true)),
            _ => None,
        }
    }

    fn line(
        &self,
        operations: &[Matrix],
        stratum: &Stratum,
        k: Vector,
        shifted: bool,
    ) -> Option<&'static str> {
        let own = stratum.along[0].map(f64::from);
        let turned: Vec<Vector> = operations.iter().map(|m| times(m, own)).collect();
        let on = |(line, at, along): &&(&Line, Vector, Vector)| {
            operations.iter().any(|m| {
                let along = times(m, *along);
                if !turned.iter().any(|v| parallel(*v, along)) {
                    return false;
                }
                let from = less(k, times(m, *at));
                let steps = if shifted { 5_i32.pow(3) } else { 1 };
                (0..steps).any(|n| {
                    let step = if shifted {
                        [n / 25, n / 5 % 5, n % 5].map(|x| f64::from(x - 2))
                    } else {
                        O
                    };
                    let from = less(from, step);
                    let ahead = (0..3).map(|i| from[i] * along[i]).sum::<f64>() > 0.0;
                    parallel(from, along) && (ahead || !line.ahead)
                })
            })
        };
        self.lines.iter().find(on).map(|(line, ..)| line.name)
    }
}

fn less(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

fn whole(v: Vector) -> bool {
    v.iter().all(|x| (x - x.round()).abs() < SAME)
}

fn parallel(a: Vector, b: Vector) -> bool {
    let cross = |i: usize, j: usize| (a[i] * b[j] - a[j] * b[i]).abs() < SAME;
    cross(0, 1) && cross(1, 2) && cross(0, 2)
}

/// The rotations on the vectors x of the lattice, which stand before the matrix.
fn turned(m: &Matrix, x: Row) -> Row {
    std::array::from_fn(|j| (0..3).map(|i| x[i] * m[i][j]).sum())
}

fn determinant([a, b, c]: &Whole) -> i32 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

fn centring(axes: &Whole) -> Option<Centring> {
    let within = |by: Row, over: i32| {
        (0..3).all(|j| (0..3).map(|i| by[i] * axes[i][j]).sum::<i32>() % over == 0)
    };
    Some(match determinant(axes).abs() {
        1 => Centring::P,
        2 if within([1, 1, 1], 2) => Centring::I,
        2 if within([1, 1, 0], 2) => Centring::C,
        3 if within([2, 1, 1], 3) => Centring::R,
        4 if within([1, 1, 0], 2) && within([0, 1, 1], 2) => Centring::F,
        _ => return None,
    })
}

/// a, b, c of the standard cell of the lattice, in its primitive axes: the given ones where they
/// are standard.
fn standard(space: &Space) -> Option<(System, Whole)> {
    let turns: Vec<Matrix> = (space.operations.iter())
        .filter(|m| determinant(m) == 1)
        .copied()
        .collect();
    let trace = |m: &Matrix| m[0][0] + m[1][1] + m[2][2];
    let of = |n: i32| turns.iter().filter(move |m| trace(m) == n);
    let system = match (of(0).count(), of(1).count(), of(-1).count()) {
        (8, ..) => System::Cubic,
        (2, ..) => System::Hexagonal,
        (_, 1.., _) => System::Tetragonal,
        (.., 0) => System::Triclinic,
        (.., 1) => System::Monoclinic,
        (.., 3) => System::Orthorhombic,
        _ => return None,
    };
    let still = |m: &Matrix, x: Row| turned(m, x) == x;
    let back = |m: &Matrix, x: Row| turned(m, x) == x.map(|x| -x);
    let fits = |axes: &Whole| {
        let [a, b, c] = *axes;
        let made = match system {
            System::Triclinic => true,
            System::Monoclinic => of(-1).all(|m| still(m, b) && back(m, a) && back(m, c)),
            System::Orthorhombic => (axes.iter()).all(|x| of(-1).any(|m| still(m, *x))),
            System::Tetragonal => {
                of(1).all(|m| still(m, c) && turned(m, turned(m, a)) == a.map(|x| -x))
                    && of(1).any(|m| turned(m, a) == b)
            }
            System::Hexagonal => of(0).all(|m| still(m, c)) && of(0).any(|m| turned(m, a) == b),
            System::Cubic => {
                of(0).any(|m| turned(m, a) == b && turned(m, b) == c) && of(-1).any(|m| still(m, a))
            }
        };
        // A hexagonal lattice can be described with three times its volume, too.
        let whole = centring(axes).filter(|own| table(system, *own).is_some());
        made && whole.is_some()
    };
    let given = space.given();
    if fits(&given) {
        return Some((system, given));
    }
    if system == System::Triclinic {
        return None;
    }
    let mut near: Vec<(f64, Row)> = (0..9_i32.pow(3))
        .map(|n| [n / 81, n / 9 % 9, n % 9].map(|x| x - 4))
        .filter(|x| *x != [0; 3])
        .map(|x| (space.across(x), x))
        .collect();
    near.sort_by(|a, b| a.0.total_cmp(&b.0));
    let short = |keep: &dyn Fn(Row) -> bool| {
        let own = near.iter().find(|(_, x)| keep(*x));
        own.map(|(_, x)| *x)
    };
    // The primitive axes may be left-handed, the given ones are not.
    let hand = determinant(&given).signum();
    let right = |[a, b, c]: Whole| {
        if determinant(&[a, b, c]) * hand < 0 {
            [a, b, c.map(|x| -x)]
        } else {
            [a, b, c]
        }
    };
    let twofold: Vec<Row> = (of(-1)).filter_map(|m| short(&|x| still(m, x))).collect();
    let mut tried: Vec<Whole> = Vec::new();
    match system {
        System::Triclinic => {}
        System::Monoclinic => {
            let b = twofold[0];
            let two = of(-1).next()?;
            let flat: Vec<Row> = (near.iter().map(|(_, x)| *x))
                .filter(|x| back(two, *x))
                .take(12)
                .collect();
            for a in &flat {
                tried.extend(flat.iter().map(|c| right([*a, b, *c])));
            }
        }
        System::Orthorhombic => {
            let [a, b, c] = twofold[..] else { return None };
            tried.extend([[a, b, c], [b, c, a], [c, a, b]].map(right));
        }
        System::Tetragonal => {
            let four = of(1).next()?;
            let c = short(&|x| still(four, x))?;
            let a = short(&|x| turned(four, turned(four, x)) == x.map(|x| -x))?;
            tried.push(right([a, turned(four, a), c]));
        }
        System::Hexagonal => {
            let three = of(0).next()?;
            let c = short(&|x| still(three, x))?;
            let flat = |x: Row| {
                let (y, z) = (turned(three, x), turned(three, turned(three, x)));
                (0..3).all(|i| x[i] + y[i] + z[i] == 0)
            };
            let a = short(&flat)?;
            let b = turned(three, a);
            // The obverse setting of a rhombohedral lattice, or the other one turned to it.
            tried.push(right([a, b, c]));
            tried.push(right([a.map(|x| -x), b.map(|x| -x), c]));
        }
        System::Cubic => {
            let a = *twofold
                .iter()
                .min_by(|a, b| space.across(**a).total_cmp(&space.across(**b)))?;
            for m in of(0) {
                let b = turned(m, a);
                tried.push([a, b, turned(m, b)]);
            }
        }
    }
    let own = (tried.into_iter()).find(|own| determinant(own) * hand > 0 && fits(own))?;
    Some((system, own))
}

#[cfg(test)]
mod tests {
    use super::super::lattice::{Basic, inverted};
    use super::super::zone::strata;
    use super::*;

    const TWO: Matrix = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]];
    const TWO_X: Matrix = [[1, 0, 0], [0, -1, 0], [0, 0, -1]];
    const FOUR: Matrix = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
    const THREE: Matrix = [[0, 0, 1], [1, 0, 0], [0, 1, 0]];
    const TURN: Matrix = [[0, -1, 0], [1, -1, 0], [0, 0, 1]];
    const SIX: Matrix = [[1, -1, 0], [1, 0, 0], [0, 0, 1]];
    const DIAGONAL: Matrix = [[0, 1, 0], [1, 0, 0], [0, 0, -1]];
    const I: &[Vector] = &[[0.5, 0.5, 0.5]];
    const F: &[Vector] = &[[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]];
    const C: &[Vector] = &[[0.5, 0.5, 0.0]];
    const R: &[Vector] = &[[2.0 * T, T, T], [T, 2.0 * T, 2.0 * T]];

    fn space(cell: [f64; 6], centrings: &[Vector], own: &[Matrix]) -> Space {
        Space::of(&Basic::new(cell, centrings, own.to_vec())).unwrap()
    }

    /// The letters of all points and lines, each at a vector of it.
    fn all(space: &Space) -> [Vec<&'static str>; 2] {
        let letters = Letters::of(space);
        let mut found = [Vec::new(), Vec::new()];
        for own in strata(&space.operations) {
            let free = own.along.len();
            if free < 2 {
                let k = space.near(own.vector(&[0.13][..free])).own;
                let name = letters.name(&space.operations, &own, k);
                found[free].push(name.unwrap_or("?"));
            }
        }
        for own in &mut found {
            own.sort_unstable();
        }
        found
    }

    /// From a*, b*, c* of the cell.
    fn inward(space: &Space, k: Vector) -> Vector {
        over(&inverted(&space.out).unwrap(), k)
    }

    fn named(cell: [f64; 6], centrings: &[Vector], own: &[Matrix]) -> [String; 2] {
        all(&space(cell, centrings, own)).map(|names| names.join(" "))
    }

    #[test]
    fn every_point_and_line_of_a_lattice_has_its_letter() {
        let right = |a, b, c| [a, b, c, 90.0, 90.0, 90.0];
        let cubic = right(5.0, 5.0, 5.0);
        let tetragonal = [right(4.0, 4.0, 9.0), right(9.0, 9.0, 4.0)];
        let hexagonal = [4.0, 4.0, 7.0, 90.0, 90.0, 120.0];
        let flat = [9.0, 9.0, 4.0, 90.0, 90.0, 120.0];
        let ortho = [
            right(5.0, 6.0, 7.0),
            right(7.0, 5.0, 6.0),
            right(6.0, 7.0, 5.0),
        ];
        let mono = [5.0, 6.0, 7.0, 90.0, 100.0, 90.0];

        assert_eq!(
            named(cubic, &[], &[FOUR, THREE]),
            ["M R X Γ", "S T Z Δ Λ Σ"]
        );
        assert_eq!(named(cubic, &[], &[TWO, THREE]), ["M R X Γ", "T Z ZA Δ Λ"]);
        assert_eq!(named(cubic, F, &[FOUR, THREE])[0], "L W X Γ");
        assert_eq!(named(cubic, I, &[FOUR, THREE])[0], "H N P Γ");
        let [points, lines] = named(tetragonal[0], &[], &[FOUR, TWO]);
        assert_eq!(points, "A M R X Z Γ");
        assert_eq!(lines, "S T U V W Y Δ Λ Σ");
        for cell in tetragonal {
            assert_eq!(named(cell, I, &[FOUR, TWO])[0], "M N P X Γ");
        }
        assert_eq!(named(hexagonal, &[], &[SIX, DIAGONAL])[0], "A H K L M Γ");
        // K and H of a group without other rotations are of the line P only.
        assert_eq!(named(hexagonal, &[], &[TURN]), ["A L M Γ", "P Δ"]);
        for cell in [hexagonal, flat] {
            assert_eq!(named(cell, R, &[TURN, DIAGONAL])[0], "F L T Γ");
        }
        for cell in ortho {
            let two = &[TWO, TWO_X];
            assert_eq!(named(cell, &[], two)[0], "R S T U X Y Z Γ");
            assert_eq!(named(cell, C, two)[0], "R S T Y Z Γ");
            assert_eq!(named(cell, I, two)[0], "R S T W X Γ");
            assert_eq!(named(cell, F, two)[0], "L T Y Z Γ");
        }
        assert_eq!(named(mono, &[], &[TWO]), ["A B C D E Y Z Γ", "U V W Λ"]);
        assert_eq!(named(mono, C, &[TWO]), ["A L M V Y Γ", "U Λ"]);
        let skew = [5.0, 6.0, 7.0, 80.0, 100.0, 95.0];
        assert_eq!(named(skew, &[], &[])[0], "R T U V X Y Z Γ");
    }

    #[test]
    fn no_line_of_a_lattice_is_without_a_letter() {
        let right = |a, b, c| [a, b, c, 90.0, 90.0, 90.0];
        let hexagonal = |a, c| [a, a, c, 90.0, 90.0, 120.0];
        let two: &[Matrix] = &[TWO, TWO_X];
        let mut tried: Vec<([f64; 6], &[Vector], &[Matrix])> = vec![
            (right(5.0, 5.0, 5.0), F, &[FOUR, THREE]),
            (right(5.0, 5.0, 5.0), I, &[FOUR, THREE]),
            (right(5.0, 5.0, 5.0), F, &[TWO, THREE]),
            (right(4.0, 4.0, 9.0), I, &[FOUR, TWO]),
            (right(9.0, 9.0, 4.0), I, &[FOUR, TWO]),
            (hexagonal(4.0, 7.0), &[], &[SIX, DIAGONAL]),
            (hexagonal(4.0, 7.0), &[], &[TURN]),
            (hexagonal(4.0, 9.0), R, &[TURN, DIAGONAL]),
            (hexagonal(9.0, 4.0), R, &[TURN, DIAGONAL]),
        ];
        for centring in [&[], C, I, F] {
            for cell in [
                right(5.0, 6.0, 7.0),
                right(7.0, 5.0, 6.0),
                right(3.0, 7.0, 9.0),
            ] {
                tried.push((cell, centring, two));
            }
        }
        for (cell, centring, own) in tried {
            let names = all(&space(cell, centring, own));
            assert!(
                !names.concat().contains(&"?"),
                "{cell:?} {centring:?}: {names:?}"
            );
        }
    }

    #[test]
    fn a_cell_in_other_axes_has_the_letters_of_the_standard_ones() {
        let right = |a, b, c| [a, b, c, 90.0, 90.0, 90.0];
        let at = |space: &Space, k: Vector| {
            let own = space.near(inward(space, k));
            let point = strata(&space.operations)
                .into_iter()
                .find(|s| s.along.is_empty() && space.same(s.at(), own.own, 1.0e-6))
                .unwrap();
            Letters::of(space).name(&space.operations, &point, own.own)
        };
        // A-centred: the zone boundary along the centred axes is Y, along the other one Z.
        let a = space(right(5.0, 6.0, 7.0), &[[0.0, 0.5, 0.5]], &[TWO, TWO_X]);
        assert_eq!(at(&a, [0.5, 0.0, 0.0]), Some("Z"));
        assert_eq!(at(&a, [0.0, 1.0, 0.0]), Some("Y"));
        // The C cell of a tetragonal P lattice, whose M is (1, 0, 0) of it.
        let c = space(right(8.0, 8.0, 5.0), C, &[FOUR, TWO]);
        assert_eq!(at(&c, [1.0, 0.0, 0.0]), Some("M"));
        assert_eq!(at(&c, [0.5, 0.5, 0.0]), Some("X"));
        // Rhombohedral axes: one of the three is half of a reflection L, the diagonal is T.
        let own = space([5.0, 5.0, 5.0, 70.0, 70.0, 70.0], &[], &[THREE]);
        assert_eq!(at(&own, [0.5, 0.0, 0.0]), Some("L"));
        assert_eq!(at(&own, [0.5, 0.5, 0.0]), Some("F"));
        assert_eq!(at(&own, [0.5; 3]), Some("T"));
        // Unique axis c, and a body-centred monoclinic cell.
        let unique = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]];
        let own = space([5.0, 6.0, 7.0, 90.0, 90.0, 100.0], &[], &[unique]);
        assert_eq!(at(&own, [0.0, 0.0, 0.5]), Some("Z"));
        let body = space([5.0, 6.0, 7.0, 90.0, 95.0, 90.0], I, &[TWO]);
        assert_eq!(at(&body, [0.0, 1.0, 0.0]), Some("Y"));
    }

    #[test]
    fn a_line_beyond_the_zone_has_the_letter_of_the_part_within() {
        let name = |a: f64, c: f64, k: Vector| {
            let own = space([a, a, c, 90.0, 90.0, 90.0], I, &[FOUR, TWO]);
            let near = own.near(inward(&own, k)).own;
            let on = |s: &Stratum| {
                let mut all = (0..1000).map(|n| s.vector(&[f64::from(n) / 1000.0]));
                s.along.len() == 1 && all.any(|v| own.same(v, near, 1.0e-6))
            };
            let line = strata(&own.operations).into_iter().find(on).unwrap();
            Letters::of(&own).name(&own.operations, &line, near)
        };
        // A long c* ends the zone before (0, 0, 1), and (0, 0, 0.9) is (1, 0, 0.1) in it.
        assert_eq!(name(9.0, 4.0, [0.0, 0.0, 0.2]), Some("Λ"));
        assert_eq!(name(9.0, 4.0, [0.0, 0.0, 0.9]), Some("V"));
        assert_eq!(name(4.0, 9.0, [0.0, 0.0, 0.9]), Some("Λ"));
    }

    #[test]
    fn the_two_sides_of_a_trigonal_corner_have_their_own_letters() {
        let own = space([4.0, 4.0, 7.0, 90.0, 90.0, 120.0], &[], &[TURN]);
        let letters = Letters::of(&own);
        let line = (strata(&own.operations).into_iter())
            .find(|s| s.along.len() == 1 && own.same(s.at(), inward(&own, [T, T, 0.0]), 1.0e-6))
            .unwrap();
        let name = |z: f64| {
            let near = own.near(inward(&own, [T, T, z])).own;
            letters.name(&own.operations, &line, near)
        };
        let two = [name(0.2), name(-0.2)];
        assert!(
            two == [Some("P"), Some("PA")] || two == [Some("PA"), Some("P")],
            "{two:?}"
        );
    }
}
