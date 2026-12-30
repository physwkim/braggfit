//! Vectors k in the axes of the cell and of a primitive one.

use super::zone::{Matrix, Stratum, Vector, closed, times};
use crate::index::{IndexError, form, refuse};

/// The cell that the lines are left over by.
#[derive(Clone, Debug, PartialEq)]
pub struct Basic {
    pub cell: [f64; 6],
    /// The vectors of a primitive cell in the axes of it.
    pub primitive: [[f64; 3]; 3],
    /// The rotations of the space group, as they act on x, y, z.
    pub rotations: Vec<Matrix>,
}

impl Basic {
    /// From the translations of the lattice other than those by whole cells.
    #[must_use]
    pub fn new(cell: [f64; 6], centrings: &[Vector], rotations: Vec<Matrix>) -> Self {
        let mut points = Vec::new();
        for shift in centrings.iter().chain([&[0.0; 3]]) {
            for n in 0..27 {
                let whole = [n / 9, n / 3 % 3, n % 3].map(|x| f64::from(x - 1));
                points.push(std::array::from_fn(|i| shift[i] + whole[i]));
            }
        }
        let square = |v: &Vector| v.iter().map(|x| x * x).sum::<f64>();
        points.retain(|v: &Vector| square(v) > 1.0e-6);
        points.sort_by(|a, b| square(a).total_cmp(&square(b)));
        let volume = 1.0 / (centrings.len() + 1) as f64;
        let mut all = (points.iter())
            .flat_map(|a| (points.iter()).flat_map(|b| points.iter().map(|c| [*a, *b, *c])));
        let small = |own: &[Vector; 3]| (determinant(own).abs() - volume).abs() < 1.0e-6;
        Self {
            cell,
            primitive: all.find(small).unwrap_or([[0.0; 3]; 3]),
            rotations,
        }
    }
}

fn determinant([a, b, c]: &[Vector; 3]) -> f64 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

pub struct Space {
    /// What takes a vector from the axes of the primitive reciprocal cell to a*, b*, c*.
    pub out: [Vector; 3],
    /// a*, b*, c* of the primitive cell in Å⁻¹ at right angles, by columns.
    axes: [Vector; 3],
    /// Of the Laue group, on the vectors k in the primitive axes.
    pub operations: Vec<Matrix>,
    pub form: [f64; 6],
}

/// The shortest of the vectors that are the same for a powder, and what made it of the one asked.
pub struct Near {
    /// In a*, b*, c* of the cell and in the primitive axes.
    pub k: Vector,
    pub own: Vector,
    by: Matrix,
    shift: Vector,
}

pub fn over(m: &[Vector; 3], v: Vector) -> Vector {
    m.map(|row| (0..3).map(|i| row[i] * v[i]).sum())
}

pub fn inverted(m: &[[f64; 3]; 3]) -> Option<[Vector; 3]> {
    let minor = |i: usize, j: usize| {
        let [a, b] = [(i + 1) % 3, (i + 2) % 3];
        let [c, d] = [(j + 1) % 3, (j + 2) % 3];
        m[a][c] * m[b][d] - m[a][d] * m[b][c]
    };
    let det: f64 = (0..3).map(|j| m[0][j] * minor(0, j)).sum();
    (det.abs() > 1.0e-9)
        .then(|| std::array::from_fn(|i| std::array::from_fn(|j| minor(j, i) / det)))
}

impl Space {
    pub fn of(basic: &Basic) -> Result<Self, IndexError> {
        let not = || IndexError("the cell and its symmetry do not make a lattice".into());
        let into = &basic.primitive;
        let out = inverted(into).ok_or_else(not)?;
        let mut operations = Vec::new();
        for own in &basic.rotations {
            // k' = k·W, between the axes of the primitive cell.
            let turned = |j: usize| {
                let k = out.map(|row| row[j]);
                let turned = |i| (0..3).map(|n| f64::from(own[n][i]) * k[n]).sum();
                over(into, std::array::from_fn(turned))
            };
            let columns = [turned(0), turned(1), turned(2)];
            let whole = |x: &f64| (x - x.round()).abs() < 1.0e-6;
            if !columns.iter().flatten().all(whole) {
                return refuse("the lattice does not have the symmetry of the group");
            }
            let made = std::array::from_fn(|i| columns.map(|column| column[i].round() as i32));
            operations.push(made);
        }
        let operations = closed(&operations);
        if operations.len() > 48 {
            return Err(not());
        }
        let star = form::inverse(basic.cell).ok_or_else(not)?;
        // The rows of the root of the metric tensor of the reciprocal cell.
        let [a, b, c, d, e, f] = star;
        let [d, e, f] = [d, e, f].map(|x| 0.5 * x);
        let x = a.sqrt();
        let (y, z) = (f / x, e / x);
        let p = (b - y * y).sqrt();
        let q = (d - y * z) / p;
        let root = [
            [x, y, z],
            [0.0, p, q],
            [0.0, 0.0, (c - z * z - q * q).sqrt()],
        ];
        let axes: [Vector; 3] = std::array::from_fn(|i| {
            std::array::from_fn(|j| (0..3).map(|n| root[i][n] * out[n][j]).sum())
        });
        let g = |i: usize, j: usize| (0..3).map(|n| axes[n][i] * axes[n][j]).sum::<f64>();
        let own = Self {
            form: [
                g(0, 0),
                g(1, 1),
                g(2, 2),
                2.0 * g(1, 2),
                2.0 * g(0, 2),
                2.0 * g(0, 1),
            ],
            out,
            axes,
            operations,
        };
        let fits = own.operations.iter().all(|m| {
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0; 3]]
                .iter()
                .all(|v| {
                    let square = |v| own.straight(v).iter().map(|x| x * x).sum::<f64>();
                    (square(times(m, *v)) / square(*v) - 1.0).abs() < 1.0e-4
                })
        });
        if !fits {
            return refuse("the cell does not have the symmetry of the group");
        }
        Ok(own)
    }

    /// The hkl in a*, b*, c* of the cell.
    pub fn whole(&self, hkl: Vector) -> [i32; 3] {
        over(&self.out, hkl).map(|x| x.round() as i32)
    }

    /// a, b, c of the cell in the axes of the primitive one.
    pub fn given(&self) -> [[i32; 3]; 3] {
        self.out.map(|row| row.map(|x| x.round() as i32))
    }

    /// Å of a vector of the lattice in the primitive axes.
    pub fn across(&self, x: [i32; 3]) -> f64 {
        let own = inverted(&self.axes).unwrap_or([[0.0; 3]; 3]);
        let along = |j: usize| (0..3).map(|i| f64::from(x[i]) * own[i][j]).sum::<f64>();
        (0..3).map(|j| along(j).powi(2)).sum::<f64>().sqrt()
    }

    /// In Å⁻¹ at right angles.
    pub fn straight(&self, k: Vector) -> Vector {
        over(&self.axes, k)
    }

    pub fn length(&self, k: Vector) -> f64 {
        self.straight(k).iter().map(|x| x * x).sum::<f64>().sqrt()
    }

    pub fn near(&self, k: Vector) -> Near {
        self.best(k, |near| {
            let down = near.k.iter().filter(|x| **x < -1.0e-9).count();
            (down, near.k.map(|x| -millionths(x)))
        })
    }

    /// As [`Space::near`], but of the shortest ones the farthest toward a place at right angles.
    pub fn toward(&self, k: Vector, to: Vector) -> Near {
        self.best(k, |near| {
            let at = self.straight(near.own);
            -millionths((0..3).map(|i| at[i] * to[i]).sum())
        })
    }

    fn best<O: Ord>(&self, k: Vector, order: impl Fn(&Near) -> O) -> Near {
        let all = self.operations.iter().flat_map(|by| {
            let turned = times(by, k);
            steps(turned).map(move |shift| (by, turned, shift))
        });
        let made = all.map(|(by, turned, shift)| {
            let own: Vector = std::array::from_fn(|i| turned[i] + shift[i]);
            Near {
                // Without a −0.
                k: over(&self.out, own).map(|x| x + 0.0),
                own,
                by: *by,
                shift,
            }
        });
        let best = made.min_by_key(|near| (millionths(self.length(near.own)), order(near)));
        best.expect("a group has the identity")
    }

    /// Where the operation of `near` takes another vector, in a*, b*, c* of the cell.
    pub fn moved(&self, near: &Near, k: Vector) -> Vector {
        let turned = times(&near.by, k);
        over(
            &self.out,
            std::array::from_fn(|i| turned[i] + near.shift[i]),
        )
    }

    /// The vector of the reciprocal lattice that is nearest to k.
    pub fn nearest(&self, k: Vector) -> Vector {
        let far = |shift: &Vector| self.length(std::array::from_fn(|i| k[i] + shift[i]));
        let best = steps(k).min_by(|a, b| far(a).total_cmp(&far(b)));
        best.expect("there are 27").map(|x| -x)
    }

    /// In Å⁻¹, between the nearest of the vectors that a powder has the same satellites of.
    pub fn apart(&self, a: Vector, b: Vector) -> f64 {
        let all = self.operations.iter().map(|m| {
            let to = times(m, a);
            self.length(std::array::from_fn(|i| {
                let apart = to[i] - b[i];
                apart - apart.round()
            }))
        });
        all.fold(f64::INFINITY, f64::min)
    }

    /// Whether a powder has the same satellites of both within `off` of the reciprocal cell.
    pub fn same(&self, a: Vector, b: Vector, off: f64) -> bool {
        self.operations.iter().any(|m| {
            let to = times(m, a);
            (0..3).all(|i| {
                let apart = to[i] - b[i];
                (apart - apart.round()).abs() <= off
            })
        })
    }

    /// The esd's of the components, of a stratum with the covariances `of` its free parameters.
    pub fn esd(&self, near: &Near, stratum: &Stratum, of: &[f64]) -> Vector {
        let along = self.along(near, stratum);
        let n = along.len();
        std::array::from_fn(|i| {
            let mut sum = 0.0;
            for (a, one) in along.iter().enumerate() {
                for (b, two) in along.iter().enumerate() {
                    sum += one[i] * two[i] * of[a * n + b];
                }
            }
            sum.max(0.0).sqrt()
        })
    }

    fn along(&self, near: &Near, stratum: &Stratum) -> Vec<Vector> {
        let turned = |v: &[i32; 3]| over(&self.out, times(&near.by, v.map(f64::from)));
        stratum.along.iter().map(turned).collect()
    }

    pub fn form(&self, near: &Near, stratum: &Stratum) -> String {
        let at = times(&near.by, stratum.at());
        let mut at = over(&self.out, std::array::from_fn(|i| at[i] + near.shift[i]));
        let mut along = self.along(near, stratum);
        let mut done = 0;
        for i in 0..3 {
            let Some(own) = (done..along.len()).find(|j| along[*j][i].abs() > 1.0e-6) else {
                continue;
            };
            along.swap(done, own);
            let scale = along[done][i];
            along[done] = along[done].map(|x| x / scale);
            let line = along[done];
            for (_, other) in (along.iter_mut().enumerate()).filter(|(j, _)| *j != done) {
                let n = other[i];
                *other = std::array::from_fn(|a| other[a] - n * line[a]);
            }
            let n = at[i];
            at = std::array::from_fn(|a| at[a] - n * line[a]);
            done += 1;
        }
        let parts = [0, 1, 2].map(|i| {
            let mut text = String::new();
            for (letter, line) in ['u', 'v', 'w'].iter().zip(&along) {
                if line[i].abs() > 1.0e-6 {
                    let sign = match (line[i] < 0.0, text.is_empty()) {
                        (true, _) => "−",
                        (false, true) => "",
                        (false, false) => "+",
                    };
                    let times = match fraction(line[i].abs()) {
                        one if one == "1" => String::new(),
                        other => other,
                    };
                    text += &format!("{sign}{times}{letter}");
                }
            }
            if text.is_empty() || at[i].abs() > 1.0e-6 {
                let sign = match (at[i] < -1.0e-6, text.is_empty()) {
                    (true, _) => "−",
                    (false, true) => "",
                    (false, false) => "+",
                };
                text += &format!("{sign}{}", fraction(at[i].abs()));
            }
            text
        });
        format!("({})", parts.join(", "))
    }
}

fn millionths(x: f64) -> i64 {
    (x * 1.0e6).round() as i64
}

/// The vectors of the lattice that bring k near to the origin.
fn steps(k: Vector) -> impl Iterator<Item = Vector> {
    (0..27).map(move |n| {
        let step = [n / 9, n / 3 % 3, n % 3].map(|x| f64::from(x - 1));
        std::array::from_fn(|i| step[i] - k[i].round())
    })
}

fn fraction(x: f64) -> String {
    for below in 1..=24 {
        let above = x * f64::from(below);
        if (above - above.round()).abs() < 1.0e-6 {
            return match below {
                1 => format!("{}", above.round()),
                _ => format!("{}/{below}", above.round()),
            };
        }
    }
    format!("{x:.4}")
}
