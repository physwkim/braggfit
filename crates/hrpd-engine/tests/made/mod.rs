use super::{Effect, Parameter, Ray, Term, Widths};

/// Every role at once, each depending on the reflection or the cell.
#[derive(Debug)]
pub struct Made;

impl Term for Made {
    fn parameters(&self) -> Vec<Parameter> {
        [("g/made/k", 0.0), ("g/made/shift", 0.0), ("g/made/s", 0.0)]
            .map(|(name, default)| Parameter {
                limits: [-1.0, 1.0],
                ..Parameter::new(name, default)
            })
            .into()
    }

    /// 1 + k l² (a/c) sin² θ
    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let [a, _, c, ..] = ray.cell;
        let l2 = ray.hkl[2] * ray.hkl[2];
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        let unit = l2 * a / c * sin * sin;
        let part = values[0] * unit;
        Some(Effect {
            value: 1.0 + part,
            by_two_theta: values[0] * l2 * a / c * sin * cos * 1f64.to_radians(),
            by_wavelength: 0.0,
            by_cell: [part / a, 0.0, -part / c, 0.0, 0.0, 0.0],
            by_parameters: vec![unit, 0.0, 0.0],
        })
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let (sin, cos) = ray.two_theta.to_radians().sin_cos();
        Some(Effect {
            value: values[1] * sin,
            by_two_theta: values[1] * cos * 1f64.to_radians(),
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![0.0, sin, 0.0],
        })
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        let h = ray.hkl[0].abs();
        let constant = |value, by| Effect {
            value,
            by_two_theta: 0.0,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![0.0, 0.0, by],
        };
        Some(Widths {
            variance: constant(0.0, 0.0),
            lorentzian: constant(values[2] * h, h),
            form: None,
        })
    }
}
