use crate::Error;
use crate::cell::{Cell, Matrix, apply, matrix, multiply};

/// Below this sine of `theta` a moment is along the pole. A turn about the pole then moves it by
/// less than a millionth of its size.
const POLE: f64 = 1.0e-6;

/// A moment, or the real or imaginary part of an amplitude, by its size and direction. A negative
/// size is the opposite direction.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Spherical {
    pub size: f64,
    /// From z, in degrees.
    pub theta: f64,
    /// From x towards y, in degrees.
    pub phi: f64,
}

/// The derivatives of the components along a, b and c. An angle that has no meaning has none: it
/// must be held, and has no esd.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Slopes {
    pub size: [f64; 3],
    /// By degree. None where the size is 0.
    pub theta: Option<[f64; 3]>,
    /// By degree. None where the size is 0 or the moment is along z.
    pub phi: Option<[f64; 3]>,
    /// By α, β and γ, by degree, for a moment that keeps its size and angles.
    pub cell: [[f64; 3]; 3],
}

/// The axes of [`Spherical`] in a cell: x along a, y in the plane of a and b, z across it. z is
/// along c where α = β = 90°.
///
/// The slope by any of the three is the sum over the components of the slope by a component times
/// that of [`Slopes`]. At the pole `theta` still tilts the moment, but only towards `phi`, and the
/// esd of `theta` is that of this tilt alone; components along the axes have no such limit. Near
/// the pole the esd of `phi` grows as 1/sin `theta` and says nothing once it nears 100°, the
/// standard deviation of an angle of which nothing is known.
#[derive(Clone, Debug)]
pub struct SphericalAxes {
    /// Components along x, y, z from those along a, b, c, and back.
    to: Matrix,
    from: Matrix,
    /// Of `from` by α, β and γ, by degree.
    from_by: [Matrix; 3],
}

impl SphericalAxes {
    pub fn new(cell: [f64; 6]) -> Result<Self, Error> {
        Cell::new(cell)?;
        let [(sa, ca), (sb, cb), (sg, cg)] =
            [cell[3], cell[4], cell[5]].map(|angle| angle.to_radians().sin_cos());
        let y = (ca - cb * cg) / sg;
        let z = (1.0 - cb * cb - y * y).sqrt();
        let to = [[1.0, cg, cb], [0.0, sg, y], [0.0, 0.0, z]];
        let from = [
            [1.0, -cg / sg, (cg * y / sg - cb) / z],
            [0.0, 1.0 / sg, -y / (sg * z)],
            [0.0, 0.0, 1.0 / z],
        ];
        let last = |x_by: f64, y_by: f64| [x_by, y_by, -(cb * x_by + y * y_by) / z];
        let by = [
            ([0.0; 3], last(0.0, -sa / sg)),
            ([0.0; 3], last(-sb, sb * cg / sg)),
            ([-sg, cg, 0.0], last(0.0, cb - y * cg / sg)),
        ];
        let from_by = by.map(|(b, c)| {
            let to_by = matrix(|i, j| [0.0, b[i], c[i]][j].to_radians());
            let product = multiply(&multiply(&from, &to_by), &from);
            matrix(|i, j| -product[i][j])
        });
        Ok(Self { to, from, from_by })
    }

    /// Along unit vectors parallel to a, b and c.
    pub fn components(&self, moment: Spherical) -> [f64; 3] {
        apply(&self.from, moment.direction().map(|x| x * moment.size))
    }

    /// The size is not negative, `theta` is from 0 to 180 and `phi` above −180 up to 180. An angle
    /// that has no meaning is 0.
    pub fn spherical(&self, components: [f64; 3]) -> Spherical {
        let [x, y, z] = apply(&self.to, components);
        let across = x.hypot(y);
        let size = across.hypot(z);
        let phi = if across > POLE * size {
            y.atan2(x)
        } else {
            0.0
        };
        Spherical {
            size,
            theta: across.atan2(z).to_degrees(),
            phi: phi.to_degrees(),
        }
    }

    pub fn slopes(&self, moment: Spherical) -> Slopes {
        let direction = moment.direction();
        let (sin_theta, cos_theta) = moment.theta.to_radians().sin_cos();
        let (sin_phi, cos_phi) = moment.phi.to_radians().sin_cos();
        let by_degree = moment.size.to_radians();
        let turned = |v: [f64; 3]| apply(&self.from, v.map(|x| x * by_degree));
        let has_size = moment.size != 0.0;
        Slopes {
            size: apply(&self.from, direction),
            theta: has_size.then(|| turned([cos_theta * cos_phi, cos_theta * sin_phi, -sin_theta])),
            phi: (has_size && sin_theta.abs() > POLE)
                .then(|| turned([-sin_theta * sin_phi, sin_theta * cos_phi, 0.0])),
            cell: (self.from_by).map(|by| apply(&by, direction.map(|x| x * moment.size))),
        }
    }
}

impl Spherical {
    fn direction(self) -> [f64; 3] {
        let (sin_theta, cos_theta) = self.theta.to_radians().sin_cos();
        let (sin_phi, cos_phi) = self.phi.to_radians().sin_cos();
        [sin_theta * cos_phi, sin_theta * sin_phi, cos_theta]
    }
}
