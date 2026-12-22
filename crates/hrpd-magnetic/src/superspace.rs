use crate::cell::dot;
use crate::operation::{
    Rotation, TOLERANCE, generate, is_lattice, is_whole, moment_sign, rotate, snap, turn,
};
use crate::{Error, Operation};

/// A point (x, x₄) goes to (`rotation`·x + `translation`, `index`·x + `sign`·x₄ + `shift`).
#[derive(Clone, Debug)]
pub(crate) struct Member {
    pub rotation: Rotation,
    pub translation: [f64; 3],
    pub reverses_time: bool,
    pub index: [i32; 3],
    pub sign: i32,
    pub shift: f64,
}

impl Member {
    fn new(number: usize, operation: &Operation, k: [f64; 3]) -> Result<Self, Error> {
        let [extra] = operation.extra[..] else {
            return Err(Error::ExtraCoordinates {
                operation: number,
                found: operation.extra.len(),
                expected: 1,
            });
        };
        let turned = turn(k, &operation.rotation);
        let follows = (0..3).all(|a| {
            let expected = f64::from(extra.sign) * k[a] + f64::from(extra.index[a]);
            (turned[a] - expected).abs() < TOLERANCE
        });
        if !follows {
            return Err(Error::ExtraCoordinate { operation: number });
        }
        Ok(Self {
            rotation: operation.rotation,
            translation: operation.translation.map(first_cell),
            reverses_time: operation.reverses_time,
            index: extra.index,
            sign: extra.sign,
            shift: first_cell(extra.translation),
        })
    }

    fn after(&self, first: &Self) -> Self {
        let [r, s] = [&self.rotation, &first.rotation];
        let moved = rotate(r, first.translation);
        let index = self.index.map(f64::from);
        Self {
            rotation: std::array::from_fn(|i| {
                std::array::from_fn(|j| (0..3).map(|m| r[i][m] * s[m][j]).sum())
            }),
            translation: std::array::from_fn(|a| first_cell(moved[a] + self.translation[a])),
            reverses_time: self.reverses_time != first.reverses_time,
            index: std::array::from_fn(|j| {
                let turned: i32 = (0..3).map(|i| self.index[i] * s[i][j]).sum();
                turned + self.sign * first.index[j]
            }),
            sign: self.sign * first.sign,
            shift: first_cell(
                dot(index, first.translation) + f64::from(self.sign) * first.shift + self.shift,
            ),
        }
    }

    fn is_same(&self, other: &Self) -> bool {
        self.rotation == other.rotation
            && self.reverses_time == other.reverses_time
            && self.index == other.index
            && self.sign == other.sign
            && is_whole(self.shift - other.shift)
            && is_lattice(std::array::from_fn(|a| {
                self.translation[a] - other.translation[a]
            }))
    }

    /// The indices, for the starting point, of the wave with these at the new one.
    pub fn turn(&self, (hkl, order): Indices) -> Indices {
        let turned = std::array::from_fn(|j| {
            let turned: i32 = (0..3).map(|i| hkl[i] * self.rotation[i][j]).sum();
            turned + order * self.index[j]
        });
        (turned, order * self.sign)
    }

    /// The phase, as a part of a turn, that goes with [`Self::turn`].
    pub fn phase(&self, (hkl, order): Indices) -> f64 {
        dot(hkl.map(f64::from), self.translation) + f64::from(order) * self.shift
    }

    /// ±1: the sign a moment takes besides the rotation.
    pub fn moment_sign(&self) -> f64 {
        moment_sign(&self.rotation, self.reverses_time)
    }
}

/// hkl and m of hkl + m·k.
pub(crate) type Indices = ([i32; 3], i32);

/// All products of the operations, the identity first.
pub(crate) fn close(operations: &[Operation], k: [f64; 3]) -> Result<Vec<Member>, Error> {
    let identity = Member {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
        reverses_time: false,
        index: [0; 3],
        sign: 1,
        shift: 0.0,
    };
    let given = operations.iter().enumerate();
    generate(
        identity,
        given.map(|(number, operation)| Member::new(number, operation, k)),
        Member::after,
        Member::is_same,
    )
}

fn first_cell(value: f64) -> f64 {
    snap(value - (value + TOLERANCE).floor())
}
