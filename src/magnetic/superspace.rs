//! The operations of a structure whose waves run along x₄, x₅ and x₆, all of them.

use crate::magnetic::cell::dot;
use crate::magnetic::modulated::MOST_WAVES;
use crate::magnetic::operation::{
    Rotation, TOLERANCE, among_waves, generate, inverse, is_lattice, moment_sign, rotate, snap,
    turn,
};
use crate::magnetic::{Error, Operation};

/// Of x₄, x₅ and x₆, with 0 for each of those that are not there.
pub type Along = [f64; MOST_WAVES];

/// A point (x, y), with y = (x₄, x₅, x₆), goes to (`rotation`·x + `translation`,
/// `index`·x + `waves`·y + `shift`).
#[derive(Clone, Debug)]
pub struct Member {
    pub rotation: Rotation,
    pub translation: [f64; 3],
    pub reverses_time: bool,
    /// By rows, as the next.
    pub index: [[i32; 3]; MOST_WAVES],
    pub waves: Rotation,
    pub shift: Along,
}

impl Member {
    fn new(number: usize, operation: &Operation, waves: &[[f64; 3]]) -> Result<Self, Error> {
        let extra = &operation.extra;
        if extra.len() != waves.len() {
            return Err(Error::ExtraCoordinates {
                operation: number,
                found: extra.len(),
                expected: waves.len(),
            });
        }
        let follows = extra.iter().zip(waves).all(|(own, k)| {
            let turned = turn(*k, &operation.rotation);
            (0..3).all(|a| {
                let parts = own.waves.iter().zip(waves);
                let expected: f64 = parts.map(|(c, k)| f64::from(*c) * k[a]).sum();
                (turned[a] - expected - f64::from(own.index[a])).abs() < TOLERANCE
            })
        });
        if !follows {
            return Err(Error::ExtraCoordinate { operation: number });
        }
        Ok(Self {
            rotation: operation.rotation,
            translation: operation.translation.map(first_cell),
            reverses_time: operation.reverses_time,
            index: std::array::from_fn(|i| extra.get(i).map_or([0; 3], |own| own.index)),
            waves: among_waves(extra),
            shift: std::array::from_fn(|i| {
                extra.get(i).map_or(0.0, |own| first_cell(own.translation))
            }),
        })
    }

    fn after(&self, first: &Self) -> Self {
        let moved = rotate(&self.rotation, first.translation);
        let along = rotate(&self.index, first.translation);
        let delayed = rotate(&self.waves, first.shift);
        let [of_space, of_waves] = [
            product(&self.index, &first.rotation),
            product(&self.waves, &first.index),
        ];
        Self {
            rotation: product(&self.rotation, &first.rotation),
            translation: std::array::from_fn(|a| first_cell(moved[a] + self.translation[a])),
            reverses_time: self.reverses_time != first.reverses_time,
            index: std::array::from_fn(|i| {
                std::array::from_fn(|j| of_space[i][j] + of_waves[i][j])
            }),
            waves: product(&self.waves, &first.waves),
            shift: std::array::from_fn(|i| first_cell(along[i] + delayed[i] + self.shift[i])),
        }
    }

    fn is_same(&self, other: &Self) -> bool {
        let between = |a: &[f64; 3], b: &[f64; 3]| is_lattice(std::array::from_fn(|i| a[i] - b[i]));
        self.rotation == other.rotation
            && self.reverses_time == other.reverses_time
            && self.index == other.index
            && self.waves == other.waves
            && between(&self.shift, &other.shift)
            && between(&self.translation, &other.translation)
    }

    /// The indices, for the starting point, of the wave with these at the new one.
    pub fn turn(&self, (hkl, orders): Indices) -> Indices {
        let of = |v: [i32; 3], m: &Rotation, j: usize| (0..3).map(|i| v[i] * m[i][j]).sum::<i32>();
        (
            std::array::from_fn(|j| of(hkl, &self.rotation, j) + of(orders, &self.index, j)),
            std::array::from_fn(|j| of(orders, &self.waves, j)),
        )
    }

    /// Where the combination of the waves goes that has these coefficients.
    pub fn image(&self, combination: [i32; MOST_WAVES]) -> [i32; MOST_WAVES] {
        let back = inverse(&self.waves);
        std::array::from_fn(|j| (0..3).map(|i| combination[i] * back[i][j]).sum())
    }

    /// How far x₄, x₅ and x₆ move at a point that stays.
    pub fn delay(&self, at: [f64; 3]) -> Along {
        let along = rotate(&self.index, at);
        std::array::from_fn(|i| along[i] + self.shift[i])
    }

    /// The phase, as a part of a turn, that goes with [`Self::turn`].
    pub fn phase(&self, (hkl, orders): Indices) -> f64 {
        dot(hkl.map(f64::from), self.translation) + dot(orders.map(f64::from), self.shift)
    }

    /// ±1: the sign a moment takes besides the rotation.
    pub fn moment_sign(&self) -> f64 {
        moment_sign(&self.rotation, self.reverses_time)
    }
}

fn product(a: &Rotation, b: &Rotation) -> Rotation {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|m| a[i][m] * b[m][j]).sum()))
}

/// hkl and m of hkl + Σ mᵢ·kᵢ.
pub type Indices = ([i32; 3], [i32; MOST_WAVES]);

/// All products of the operations, the identity first.
pub fn close(operations: &[Operation], waves: &[[f64; 3]]) -> Result<Vec<Member>, Error> {
    let one = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let identity = Member {
        rotation: one,
        translation: [0.0; 3],
        reverses_time: false,
        index: [[0; 3]; MOST_WAVES],
        waves: one,
        shift: [0.0; MOST_WAVES],
    };
    let given = operations.iter().enumerate();
    generate(
        identity,
        given.map(|(number, operation)| Member::new(number, operation, waves)),
        Member::after,
        Member::is_same,
    )
}

fn first_cell(value: f64) -> f64 {
    snap(value - (value + TOLERANCE).floor())
}
