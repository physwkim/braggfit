use crate::magnetic::Error;
use crate::magnetic::cell::{Cell, Matrix, apply, matrix, multiply};

/// Below this sine of `theta` a moment is along the pole. A turn about the pole then moves it by
/// less than a millionth of its size.
const POLE: f64 = 1.0e-6;

/// The cosine between the two parts of a helix that rounding to three decimals makes.
const SKEW: f64 = 3.0e-3;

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

/// The real and the imaginary part of an amplitude at right angles, by their sizes and the
/// directions u and v of a frame u, v, w: `sizes[0]`·u and `sizes[1]`·v, so that the moment runs
/// on an ellipse across w, from u towards v.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Helix {
    pub sizes: [f64; 2],
    /// Of w, as in [`Spherical`].
    pub theta: f64,
    pub phi: f64,
    /// Of u and v about w, in degrees. At 0 u points to where w goes with a larger `theta`.
    pub chi: f64,
}

/// Of one part, for a size of 1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HelixSlopes {
    pub size: [f64; 3],
    /// By degree.
    pub theta: [f64; 3],
    pub phi: [f64; 3],
    pub chi: [f64; 3],
    /// By α, β and γ, by degree.
    pub cell: [[f64; 3]; 3],
}

fn upward(v: [f64; 3]) -> [f64; 3] {
    let least = POLE * dot(v, v).sqrt();
    let first = [v[2], v[0], v[1]].into_iter().find(|x| x.abs() > least);
    if first.is_some_and(|x| x < 0.0) {
        v.map(|x| -x)
    } else {
        v
    }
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
        angles(apply(&self.to, components))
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

    /// The scalar product of two vectors by their components.
    pub fn product(&self, one: [f64; 3], two: [f64; 3]) -> f64 {
        dot(apply(&self.to, one), apply(&self.to, two))
    }

    /// A real and an imaginary part as a helix, across the given `theta` and `phi` or else across
    /// both parts, where w points up (z, or else x, or else y) and the sign of the second size
    /// tells the way round. None where they are not at right angles. The first size is not negative.
    pub fn helix(&self, parts: [[f64; 3]; 2], across: Option<[f64; 2]>) -> Option<Helix> {
        let [real, imaginary] = parts.map(|part| apply(&self.to, part));
        let [size, other] = [real, imaginary].map(|v| dot(v, v).sqrt());
        if dot(real, imaginary).abs() > SKEW * size * other {
            return None;
        }
        let [theta, phi] = across.unwrap_or_else(|| {
            let normal = match (size > 0.0, other > 0.0) {
                (true, true) => upward(cross(real, imaginary)),
                (false, false) => [0.0, 0.0, 1.0],
                (is_real, _) => {
                    // As near to z as a plane with the one part has it.
                    let one = if is_real { real } else { imaginary };
                    let square = dot(one, one);
                    let up = one.map(|x| -x * one[2] / square);
                    let up = [up[0], up[1], up[2] + 1.0];
                    if dot(up, up).sqrt() > POLE {
                        up
                    } else {
                        [1.0, 0.0, 0.0]
                    }
                }
            };
            let Spherical { theta, phi, .. } = angles(normal);
            [theta, phi]
        });
        let [along, beside, _] = frame(theta, phi);
        let chi = if size > 0.0 {
            dot(real, beside).atan2(dot(real, along))
        } else if other > 0.0 {
            (-dot(imaginary, along)).atan2(dot(imaginary, beside))
        } else {
            0.0
        };
        let (sin, cos) = chi.sin_cos();
        let v = turned(along, beside, -sin, cos);
        Some(Helix {
            sizes: [size, dot(imaginary, v)],
            theta,
            phi,
            chi: chi.to_degrees(),
        })
    }

    /// The real and the imaginary part.
    pub fn helix_components(&self, helix: Helix) -> [[f64; 3]; 2] {
        let slopes = self.helix_slopes(helix);
        std::array::from_fn(|part| slopes[part].size.map(|x| helix.sizes[part] * x))
    }

    /// The directions of the real and the imaginary part with their slopes.
    pub fn helix_slopes(&self, helix: Helix) -> [HelixSlopes; 2] {
        let [along, beside, normal] = frame(helix.theta, helix.phi);
        let (sin, cos) = helix.chi.to_radians().sin_cos();
        let u = turned(along, beside, cos, sin);
        let v = turned(along, beside, -sin, cos);
        let by_degree = |v: [f64; 3]| apply(&self.from, v.map(f64::to_radians));
        [(u, v, -cos), (v, u.map(|x| -x), sin)].map(|(own, next, tilt)| HelixSlopes {
            size: apply(&self.from, own),
            theta: by_degree(normal.map(|x| tilt * x)),
            phi: by_degree([-own[1], own[0], 0.0]),
            chi: by_degree(next),
            cell: (self.from_by).map(|by| apply(&by, own)),
        })
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    })
}

fn turned(one: [f64; 3], two: [f64; 3], a: f64, b: f64) -> [f64; 3] {
    std::array::from_fn(|i| a * one[i] + b * two[i])
}

/// Unit vectors to larger `theta`, to larger `phi` and along the direction itself.
fn frame(theta: f64, phi: f64) -> [[f64; 3]; 3] {
    let (st, ct) = theta.to_radians().sin_cos();
    let (sp, cp) = phi.to_radians().sin_cos();
    [
        [ct * cp, ct * sp, -st],
        [-sp, cp, 0.0],
        [st * cp, st * sp, ct],
    ]
}

fn angles([x, y, z]: [f64; 3]) -> Spherical {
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

impl Spherical {
    fn direction(self) -> [f64; 3] {
        let (sin_theta, cos_theta) = self.theta.to_radians().sin_cos();
        let (sin_phi, cos_phi) = self.phi.to_radians().sin_cos();
        [sin_theta * cos_phi, sin_theta * sin_phi, cos_theta]
    }
}
