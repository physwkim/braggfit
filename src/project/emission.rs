//! The other wavelengths of an X-ray tube, at which one plane reflects a second time.

use crate::engine::{Radiation, Setup};

use crate::project::axis::{Axis, Places};
use crate::project::instrument::Second;

/// Wavelengths (Å) of Kα1, Kα2 and Kβ, as measured.
struct Anode {
    element: &'static str,
    alpha: [f64; 2],
    beta: f64,
}

const fn anode(element: &'static str, alpha: [f64; 2], beta: f64) -> Anode {
    Anode {
        element,
        alpha,
        beta,
    }
}

const ANODES: [Anode; 9] = [
    anode("Cr", [2.289726, 2.293651], 2.084881),
    anode("Fe", [1.936041, 1.939973], 1.756604),
    anode("Co", [1.788996, 1.792835], 1.620826),
    anode("Ni", [1.657930, 1.661756], 1.500152),
    anode("Cu", [1.5405929, 1.5444274], 1.392234),
    anode("Ga", [1.340127, 1.344026], 1.207930),
    anode("Mo", [0.7093172, 0.713607], 0.632303),
    anode("Rh", [0.6132937, 0.6176458], 0.5456189),
    anode("Ag", [0.5594218, 0.5638131], 0.4970817),
];

/// Of Kα2 to Kα1, as the two lower levels have 2 and 4 electrons.
const DOUBLET: f64 = 0.5;

/// The elements of the tubes that [`tube`] knows.
pub fn tubes() -> impl Iterator<Item = &'static str> {
    ANODES.iter().map(|anode| anode.element)
}

/// Kα1 and Kα2 of the tube with an anode of `element`.
pub fn tube(element: &str) -> Result<(f64, Second), String> {
    let own = (ANODES.iter()).find(|anode| anode.element.eq_ignore_ascii_case(element.trim()));
    let [first, wavelength] = own.map(|anode| anode.alpha).ok_or_else(|| {
        let known: Vec<_> = tubes().collect();
        format!(
            "no lines are known of a tube of “{element}”, only {}",
            known.join(", ")
        )
    })?;
    let ratio = DOUBLET;
    Ok((first, Second { wavelength, ratio }))
}

/// Lα1 of the filament, which an old tube has on its anode.
const TUNGSTEN: f64 = 1.476311;

/// How far a wavelength may be from Kα1 as a share of it: the mean of Kα1 and Kα2 belongs to the
/// anode as well.
const NEAR: f64 = 0.003;

#[derive(Clone, Debug, PartialEq)]
pub struct Emission {
    pub name: String,
    /// In Å.
    pub wavelength: f64,
}

/// Kα2, Kβ and W Lα of the tube whose Kα1 the pattern was measured with, and those of `own` (Å).
pub fn others(setup: &Setup, own: &[f64]) -> Result<Vec<Emission>, String> {
    if Axis::of(setup) != Axis::Angle {
        return Err("other lines have places only on an axis of 2θ".into());
    }
    if let Some(wrong) = own.iter().find(|own| !(own.is_finite() && **own > 0.0)) {
        return Err(format!("{wrong} is not a wavelength"));
    }
    let first = setup.lines.first().ok_or("no wavelength")?.wavelength;
    let xray = matches!(setup.radiation, Radiation::XRay { .. });
    let of_first = |anode: &&Anode| (first / anode.alpha[0] - 1.0).abs() < NEAR;
    let emission = |name: String, wavelength| Emission { name, wavelength };
    let mut lines = Vec::new();
    if let Some(tube) = ANODES.iter().find(of_first).filter(|_| xray) {
        lines = vec![
            emission(format!("{} Kα2", tube.element), tube.alpha[1]),
            emission(format!("{} Kβ", tube.element), tube.beta),
            emission("W Lα".into(), TUNGSTEN),
        ];
    } else if own.is_empty() {
        return Err(format!(
            "{first} Å is not the Kα line of an X-ray tube, so give the other wavelengths"
        ));
    }
    let given = |own: &f64| emission(format!("{own} Å"), *own);
    lines.extend(own.iter().map(given));
    Ok(lines)
}

impl Places {
    /// Where the planes whose reflection of the first line stands at `at` reflect another
    /// wavelength (Å).
    pub fn beside(&self, at: f64, other: f64) -> Option<f64> {
        let Self::Angle {
            zero,
            displacement,
            radius,
            ..
        } = *self
        else {
            return None;
        };
        let d = self.spacing(self.unshifted(at))?;
        let places = Self::Angle {
            wavelength: other,
            zero,
            displacement,
            radius,
        };
        (other < 2.0 * d).then(|| places.place(d))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn copper(zero: f64) -> Places {
        Places::Angle {
            wavelength: 1.5405929,
            zero,
            displacement: 0.0,
            radius: None,
        }
    }

    #[test]
    fn a_plane_reflects_each_wavelength_at_its_own_angle() {
        // Si 111: d = 3.1356 Å.
        let angle = |wavelength: f64| 2.0 * (wavelength / (2.0 * 3.1356)).asin().to_degrees();
        let places = copper(0.05);
        for other in [1.5444274, 1.392234, TUNGSTEN] {
            let at = places.beside(angle(1.5405929) + 0.05, other).unwrap();
            assert!((at - angle(other) - 0.05).abs() < 1e-9, "{other}: {at}");
        }
    }

    #[test]
    fn a_longer_wavelength_has_no_place_past_backscattering() {
        assert_eq!(
            copper(0.0).beside(170.0, 1.5444274).map(|at| at > 170.0),
            Some(true)
        );
        assert_eq!(copper(0.0).beside(179.0, 1.5444274), None);
    }
}
