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

#[derive(Clone, Debug, PartialEq)]
pub enum FormFactor {
    /// A weighted sum of radial integrals.
    Integrals(Vec<(f64, RadialIntegral)>),
    /// Cubics one after the other, each with the s² where it starts, in increasing order, and its
    /// coefficients by the power of the distance from there. The first and the last go on beyond
    /// their ends: whoever makes them has to know how far they hold.
    Cubics(Vec<(f64, [f64; 4])>),
}

impl FormFactor {
    /// ⟨j₀⟩ + c₂⟨j₂⟩, where c₂ is the part of the moment that is orbital: 2/g − 1 for a rare
    /// earth with the Landé factor g, 1 − 2/g for a d shell with the measured g.
    pub fn dipole(j0: RadialIntegral, j2: RadialIntegral, c2: f64) -> Self {
        Self::Integrals(vec![(1.0, j0), (c2, j2)])
    }

    /// The value at s² and its derivative by s².
    pub fn at(&self, square: f64) -> (f64, f64) {
        match self {
            Self::Integrals(terms) => {
                let mut sum = (0.0, 0.0);
                for (weight, integral) in terms {
                    let (value, slope) = integral.at(square);
                    sum.0 += weight * value;
                    sum.1 += weight * slope;
                }
                sum
            }
            Self::Cubics(pieces) => {
                let after = pieces.partition_point(|(start, _)| *start <= square);
                let (start, [a, b, c, d]) = pieces[after.saturating_sub(1)];
                let x = square - start;
                (
                    a + x * (b + x * (c + x * d)),
                    b + x * (2.0 * c + x * 3.0 * d),
                )
            }
        }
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
