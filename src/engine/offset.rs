//! A capillary beside the axis of the diffractometer.

use crate::engine::terms::{Effect, PER_DEGREE, Parameter, Ray, Term, TermSpec};
use crate::engine::{EngineError, unsupported};

/// A specimen `pattern/offset_across` (mm) off the axis at right angles to the beam, on the side
/// where 2θ is counted, and `pattern/offset_along` in the direction of the beam. Its diffracted ray
/// meets the circle of the detector, of radius R, at 2θ + (across cos 2θ − along sin 2θ) / R: the
/// part of the offset at right angles to that ray, to third order in offset/R. FullProf manual
/// (2001), eqs. (3.40) and (3.41), which count `along` against the beam and print cos θ.
#[derive(Debug)]
pub struct Offset {
    radius_mm: f64,
}

impl Offset {
    pub fn new(radius_mm: f64) -> Result<Self, EngineError> {
        if !(radius_mm.is_finite() && radius_mm > 0.0) {
            return Err(unsupported(format!(
                "the offset of a capillary with a detector at {radius_mm} mm"
            )));
        }
        Ok(Self { radius_mm })
    }
}

impl Term for Offset {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Offset {
            radius_mm: self.radius_mm,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        ["pattern/offset_across", "pattern/offset_along"]
            .map(|name| Parameter::new(name, 0.0))
            .into()
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let (sin, cos) = ray.two_theta.to_radians().sin_cos();
        let unit = (1.0 / self.radius_mm).to_degrees();
        let (across, along) = (values[0], values[1]);
        Some(Effect {
            value: unit * (across * cos - along * sin),
            by_two_theta: -2.0 * PER_DEGREE * unit * (across * sin + along * cos),
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![unit * cos, -unit * sin],
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::terms::tests::{RAY, check};

    #[test]
    fn an_offset_matches_finite_differences() {
        let offset = Offset::new(500.0).unwrap();
        check("offset", &[0.3, -0.2], &|two_theta, values| {
            offset.shift(&Ray { two_theta, ..RAY }, values).unwrap()
        });
    }

    /// Where the ray from the displaced specimen meets the circle. Tolerance set before the first
    /// run: (offset / R)³, 1.3e-10 rad here.
    #[test]
    fn an_offset_is_where_the_ray_meets_the_circle() {
        const RADIUS: f64 = 1000.0;
        let offset = Offset::new(RADIUS).unwrap();
        for two_theta in [2.0f64, 40.0, 90.0, 135.0, 178.0] {
            for [across, along] in [[0.5, 0.0], [0.0, 0.5], [-0.3, 0.4]] {
                let (sin, cos) = two_theta.to_radians().sin_cos();
                let forward = along * cos + across * sin;
                let square: f64 = across * across + along * along;
                let path = (forward * forward + RADIUS * RADIUS - square).sqrt() - forward;
                let hit = (across + path * sin).atan2(along + path * cos);
                let ray = Ray { two_theta, ..RAY };
                let shift = offset.shift(&ray, &[across, along]).unwrap().value;
                let off = hit - (two_theta + shift).to_radians();
                assert!(off.abs() < 1.3e-10, "{two_theta} {across} {along} {off:e}");
            }
        }
    }
}
