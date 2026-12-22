/// ⟨jₙ⟩ as Σ A·exp(−a·s²) + D, times s² for n > 0, with s = sin θ/λ in Å⁻¹.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RadialIntegral {
    /// n: 0, 2, 4 or 6.
    pub order: u8,
    /// A and a (Å²).
    pub gaussians: [[f64; 2]; 3],
    /// D.
    pub constant: f64,
}

/// A weighted sum of radial integrals.
#[derive(Clone, Debug, PartialEq)]
pub struct FormFactor(pub Vec<(f64, RadialIntegral)>);

impl FormFactor {
    /// ⟨j₀⟩ + c₂⟨j₂⟩, where c₂ is the part of the moment that is orbital: 2/g − 1 for a rare
    /// earth with the Landé factor g, 1 − 2/g for a d shell with the measured g.
    pub fn dipole(j0: RadialIntegral, j2: RadialIntegral, c2: f64) -> Self {
        Self(vec![(1.0, j0), (c2, j2)])
    }

    /// The value at s² and its derivative by s².
    pub fn at(&self, square: f64) -> (f64, f64) {
        let mut sum = (0.0, 0.0);
        for (weight, integral) in &self.0 {
            let (value, slope) = integral.at(square);
            sum.0 += weight * value;
            sum.1 += weight * slope;
        }
        sum
    }
}

impl RadialIntegral {
    fn at(&self, square: f64) -> (f64, f64) {
        let (mut value, mut slope) = (self.constant, 0.0);
        for [amplitude, width] in self.gaussians {
            let term = amplitude * (-width * square).exp();
            value += term;
            slope -= width * term;
        }
        if self.order == 0 {
            (value, slope)
        } else {
            (square * value, value + square * slope)
        }
    }
}
