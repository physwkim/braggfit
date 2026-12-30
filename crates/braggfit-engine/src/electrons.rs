//! Elastic scattering of electrons by neutral atoms: I. Lobato and D. Van Dyck, Acta Cryst. A70
//! (2014) 636. From `electron.rs` and `scattering.rs` of PhaseSmith, MIT, Copyright (c) 2026
//! PhaseSmith contributors; see THIRD-PARTY-NOTICES.md.

use std::collections::BTreeMap;
use std::sync::OnceLock;

/// Å
pub(crate) const BOHR_RADIUS: f64 = 0.529_177_210_544;
/// keV
const REST_ENERGY: f64 = 510.998_950_69;
/// keV Å
const HC: f64 = 12.398_419_843_320_026;

pub(crate) struct Atom {
    pub atomic_number: u8,
    a: [f64; 5],
    b: [f64; 5],
}

fn atoms() -> &'static BTreeMap<&'static str, Atom> {
    static TABLE: OnceLock<BTreeMap<&'static str, Atom>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let text = include_str!("../data/electrons.txt");
        let atom = |line: &'static str| {
            let mut fields = line.split(' ');
            let z = fields.next().and_then(|z| z.parse().ok());
            let symbol = fields.next().expect("a symbol");
            let mut numbers = fields.map(|v| v.parse().expect("a number in the table"));
            let mut five = || std::array::from_fn(|_| numbers.next().expect("ten coefficients"));
            let atom = Atom {
                atomic_number: z.expect("an atomic number"),
                a: five(),
                b: five(),
            };
            (symbol, atom)
        };
        let lines = text.lines().filter(|line| !line.starts_with('#'));
        lines.map(atom).collect()
    })
}

impl Atom {
    pub fn of(element: &str) -> Option<&'static Self> {
        atoms().get(element)
    }

    /// Amplitude (Å) at rest and its slope by s = sin θ/λ (Å⁻¹).
    pub fn amplitude(&self, s: f64) -> [f64; 2] {
        let g2 = 4.0 * s * s;
        let [mut value, mut weighted] = [0.0; 2];
        for (a, b) in self.a.iter().zip(&self.b) {
            let part = 1.0 / (1.0 + b * g2);
            value += a * part * (1.0 + part);
            weighted += a * b * (part * part) * (1.0 + 2.0 * part);
        }
        [value, -8.0 * (s * weighted)]
    }
}

/// Mass over rest mass of the electrons of a wavelength (Å), which has to be above 0.
pub(crate) fn relative_mass(wavelength: f64) -> Option<f64> {
    let momentum = HC / wavelength;
    let kinetic = momentum * (momentum / (REST_ENERGY.hypot(momentum) + REST_ENERGY));
    let mass = 1.0 + kinetic / REST_ENERGY;
    (wavelength > 0.0 && wavelength.is_finite() && mass.is_finite()).then_some(mass)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_table_has_every_element_up_to_lawrencium() {
        let mut z: Vec<u8> = atoms().values().map(|atom| atom.atomic_number).collect();
        z.sort_unstable();
        assert_eq!(z, (1..=103).collect::<Vec<_>>());
        for (symbol, z) in [("H", 1), ("Ti", 22), ("La", 57), ("U", 92), ("Lr", 103)] {
            assert_eq!(Atom::of(symbol).unwrap().atomic_number, z);
        }
        assert!(Atom::of("Ti4+").is_none());
    }

    /// Far out only the nucleus is left: Z / (8π² a₀ s²), Mott and Bethe.
    #[test]
    fn far_out_the_bare_nucleus_scatters() {
        let s: f64 = 1.0e3;
        for (symbol, atom) in atoms() {
            let scale = 8.0 * std::f64::consts::PI.powi(2) * BOHR_RADIUS * s * s;
            let charge = atom.amplitude(s)[0] * scale;
            let z = f64::from(atom.atomic_number);
            assert!((charge / z - 1.0).abs() < 1.0e-7, "{symbol}: {charge}");
        }
    }

    #[test]
    fn the_slope_is_that_of_the_amplitude() {
        for (symbol, atom) in atoms() {
            assert_eq!(atom.amplitude(0.0)[1], 0.0);
            for s in [0.05, 0.3, 1.0, 4.0] {
                let step = 1.0e-5 * s;
                let [low, high] = [s - step, s + step].map(|s| atom.amplitude(s)[0]);
                let slope = (high - low) / (2.0 * step);
                let found = atom.amplitude(s)[1];
                assert!((found / slope - 1.0).abs() < 1.0e-6, "{symbol} {s}");
            }
        }
    }

    /// The hydrogen atom is known in closed form: f₀ = (1 + (2π a₀ s)²)⁻², of which Mott and Bethe
    /// make a₀/2 (2 + u) / (1 + u)², u = (2π a₀ s)².
    #[test]
    fn hydrogen_is_that_of_its_wave_function() {
        let atom = Atom::of("H").unwrap();
        for s in [0.0, 0.1, 0.3, 0.6, 1.0, 2.0] {
            let u = (2.0 * std::f64::consts::PI * BOHR_RADIUS * s).powi(2);
            let exact = BOHR_RADIUS * (2.0 + u) / (1.0 + u).powi(2) / 2.0;
            let found = atom.amplitude(s)[0];
            assert!((found / exact - 1.0).abs() < 1.0e-8, "{s}: {found} {exact}");
        }
    }

    /// 200 kV and 100 kV: 1 + U / 510.99895.
    #[test]
    fn fast_electrons_are_heavier() {
        for (wavelength, volts) in [(0.025_079_34, 200.0), (0.037_014_36, 100.0)] {
            let mass = relative_mass(wavelength).unwrap();
            assert!((mass - 1.0 - volts / REST_ENERGY).abs() < 1.0e-6, "{mass}");
        }
        for wavelength in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(relative_mass(wavelength), None);
        }
    }
}
