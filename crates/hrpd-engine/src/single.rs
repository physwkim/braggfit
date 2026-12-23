//! Width and place of single reflections and of the magnetic ones.

use std::collections::HashMap;

use crate::harmonics::Metric;
use crate::magnetic::MagneticModel;
use crate::model::Phase;
use crate::modulated::Waves;
use crate::terms::{Effect, Parameter, Ray, Term, TermSpec, Widths};
use crate::{EngineError, upstream};

/// `<phase>/variance_h_k_l` (deg²) adds to the Gaussian variance of a reflection and its
/// equivalents, `<phase>/lorentzian_h_k_l` (degrees) to its Lorentzian FWHM and
/// `<phase>/shift_h_k_l` (degrees) to its 2θ. The widths may be negative as long as those of the
/// reflection are not in total. With [`Single::of_axis`] all three are in the unit of the axis.
/// A reflection the space group extinguishes can be one of the magnetic structure.
#[derive(Debug)]
pub struct Single {
    spec: TermSpec,
    phase: usize,
    names: Vec<String>,
    /// Which of the chosen reflections one is.
    chosen: HashMap<[i32; 3], usize>,
    of_axis: bool,
}

impl Single {
    /// `index` is the position of `phase` in [`crate::Setup::phases`].
    pub fn new(index: usize, phase: &Phase, reflections: &[[i32; 3]]) -> Result<Self, EngineError> {
        let group = &phase.structure.space_group;
        let mut names = Vec::new();
        let mut chosen = HashMap::new();
        for (i, &hkl) in reflections.iter().enumerate() {
            let [h, k, l] = hkl;
            let refuse =
                |why: &str| EngineError::Unsupported(format!("{}: {h} {k} {l} {why}", phase.name));
            let orbit = group.reflection_orbit(hkl, true).map_err(upstream)?;
            let is_absent = hkl == [0; 3]
                || (group.is_systematically_absent(hkl).map_err(upstream)?
                    && !is_magnetic(phase, &orbit)?);
            if is_absent {
                return Err(refuse("is no reflection of this phase"));
            }
            for member in orbit {
                if chosen.insert(member, i).is_some_and(|other| other != i) {
                    return Err(refuse("is equivalent to another single reflection"));
                }
            }
            let name = |what| format!("{}/{what}_{h}_{k}_{l}", phase.name);
            names.extend(["variance", "lorentzian", "shift"].map(name));
        }
        Ok(Self {
            spec: TermSpec::Single {
                phase: index,
                reflections: reflections.to_vec(),
                of_axis: false,
            },
            phase: index,
            names,
            chosen,
            of_axis: false,
        })
    }

    /// With values in µs or keV, a positive shift to the later time or the higher energy.
    #[must_use]
    pub fn of_axis(mut self) -> Self {
        self.of_axis = true;
        if let TermSpec::Single { of_axis, .. } = &mut self.spec {
            *of_axis = true;
        }
        self
    }

    fn effect(&self, ray: &Ray, values: &[f64], which: usize) -> Option<Effect> {
        let i = 3 * self
            .chosen
            .get(&ray.whole()?)
            .filter(|_| ray.phase == self.phase)?
            + which;
        let mut effect = Effect::constant(values[i], values.len());
        effect.by_parameters[i] = 1.0;
        Some(effect)
    }
}

impl Term for Single {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        let any = [f64::NEG_INFINITY, f64::INFINITY];
        let shift = if self.of_axis { any } else { [-1.0, 1.0] };
        let limits = [any, any, shift];
        (self.names.iter().zip(limits.into_iter().cycle()))
            .map(|(name, limits)| Parameter {
                limits,
                ..Parameter::new(name, 0.0)
            })
            .collect()
    }

    fn is_of_axis(&self) -> bool {
        self.of_axis
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        self.effect(ray, values, 2)
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        Some(Widths {
            variance: self.effect(ray, values, 0)?,
            lorentzian: self.effect(ray, values, 1)?,
        })
    }
}

/// Whether the symmetry of the magnetic structure lets one of these reflections, all at one
/// d-spacing, have an intensity.
fn is_magnetic(phase: &Phase, orbit: &[[i32; 3]]) -> Result<bool, EngineError> {
    let Some(spec) = &phase.magnetic else {
        return Ok(false);
    };
    let nuclear = phase.nuclear()?;
    let waves = Waves::Magnetic(MagneticModel::new(spec, &nuclear)?);
    let own: Vec<f64> = waves.own().iter().map(|own| own.default).collect();
    let now = waves.at(nuclear.cell, &nuclear.sites, &own)?;
    let (square, _) = Metric::new(nuclear.cell).q_squared(orbit[0].map(f64::from));
    let found = now.reflections((1.0 - 1.0e-6) / square.sqrt())?;
    Ok(found.iter().any(|satellite| {
        let along = waves.along(satellite, &own);
        let at = |hkl: &[i32; 3]| {
            (0..3).all(|i| (f64::from(satellite.hkl[i] - hkl[i]) + along[i]).abs() < 1.0e-6)
        };
        waves.is_of_lattice(satellite, &own) && orbit.iter().any(at)
    }))
}

/// What the magnetic reflections of a phase have beyond the widths and shifts of all its
/// reflections, as from magnetic domains smaller than the crystallites: `<phase>/magnetic_U` and
/// `_W` add U tan² θ + W to the Gaussian variance (deg²), `_X` and `_Y` X / cos θ + Y tan θ to the
/// Lorentzian FWHM (degrees), and `_shift` (degrees) is added to 2θ.
#[derive(Debug)]
pub struct MagneticLines {
    phase: usize,
    names: [String; 5],
}

impl MagneticLines {
    /// `index` is the position of `phase` in [`crate::Setup::phases`].
    pub fn new(index: usize, phase: &Phase) -> Result<Self, EngineError> {
        if phase.magnetic.is_none() {
            return Err(EngineError::Unsupported(format!(
                "{}: widths of magnetic lines without a magnetic structure",
                phase.name
            )));
        }
        let name = |what| format!("{}/magnetic_{what}", phase.name);
        Ok(Self {
            phase: index,
            names: ["U", "W", "X", "Y", "shift"].map(name),
        })
    }

    fn is_for(&self, ray: &Ray) -> bool {
        ray.kind.magnetic && ray.phase == self.phase
    }
}

impl Term for MagneticLines {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::MagneticLines { phase: self.phase })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let limits = |name: &str| match name.ends_with("shift") {
            true => [-1.0, 1.0],
            false => [0.0, f64::INFINITY],
        };
        (self.names.iter())
            .map(|name| Parameter {
                limits: limits(name),
                ..Parameter::new(name, 0.0)
            })
            .collect()
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let mut shift = Effect::constant(values[4], values.len());
        shift.by_parameters[4] = 1.0;
        self.is_for(ray).then_some(shift)
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        let theta = (0.5 * ray.two_theta).to_radians();
        let (sin, cos) = theta.sin_cos();
        let tan = sin / cos;
        let by_angle = 0.5_f64.to_radians();
        let [u, w, x, y] = [values[0], values[1], values[2], values[3]];
        let mut variance = Effect::constant(u * tan * tan + w, values.len());
        variance.by_two_theta = 2.0 * u * tan / (cos * cos) * by_angle;
        variance.by_parameters[..2].copy_from_slice(&[tan * tan, 1.0]);
        let mut lorentzian = Effect::constant(x / cos + y * tan, values.len());
        lorentzian.by_two_theta = (x * sin + y) / (cos * cos) * by_angle;
        lorentzian.by_parameters[2..4].copy_from_slice(&[cos.recip(), tan]);
        self.is_for(ray).then_some(Widths {
            variance,
            lorentzian,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::terms::tests::{RAY, check};

    fn phase() -> Phase {
        let cif = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/corundum.cif");
        Phase::from_cif("g", cif.as_ref()).unwrap()
    }

    #[test]
    fn it_acts_on_the_equivalents_of_its_reflections_alone() {
        let single = Single::new(0, &phase(), &[[0, 1, 2], [1, 1, 0]]).unwrap();
        let values = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06];
        let at = |phase, hkl: [i32; 3]| {
            let hkl = hkl.map(f64::from);
            let ray = Ray { phase, hkl, ..RAY };
            let widths = single.widths(&ray, &values)?;
            let shift = single.shift(&ray, &values).unwrap();
            Some([widths.variance, widths.lorentzian, shift].map(|effect| effect.value))
        };
        for hkl in [[0, 1, 2], [-1, 0, 2], [1, 0, -2]] {
            assert_eq!(at(0, hkl), Some([0.01, 0.02, 0.03]), "{hkl:?}");
        }
        assert_eq!(at(0, [1, -2, 0]), Some([0.04, 0.05, 0.06]));
        // 1 0 2 is absent, as is its family.
        assert_eq!(at(0, [1, 0, 2]), None);
        assert_eq!(at(1, [0, 1, 2]), None);
        let satellite = Ray {
            hkl: [0.0, 1.0, 2.5],
            ..RAY
        };
        assert!(single.widths(&satellite, &values).is_none());
        let ray = |two_theta| Ray {
            hkl: [1.0, 1.0, 0.0],
            two_theta,
            ..RAY
        };
        check("variance", &values, &|t, v| {
            single.widths(&ray(t), v).unwrap().variance
        });
        check("lorentzian", &values, &|t, v| {
            single.widths(&ray(t), v).unwrap().lorentzian
        });
        check("shift", &values, &|t, v| single.shift(&ray(t), v).unwrap());
    }

    #[test]
    fn what_is_no_reflection_or_there_twice_is_refused() {
        let error = |hkl: &[[i32; 3]]| {
            let refused = Single::new(0, &phase(), hkl).unwrap_err();
            refused.to_string()
        };
        assert!(error(&[[1, 0, 2]]).contains("1 0 2 is no reflection"));
        assert!(error(&[[0, 0, 0]]).contains("0 0 0 is no reflection"));
        let twice = error(&[[0, 1, 2], [1, 0, -2]]);
        assert!(twice.contains("1 0 -2 is equivalent"), "{twice}");
    }

    #[test]
    fn magnetic_lines_have_their_own_widths_and_shift() {
        let mut phase = phase();
        assert!(MagneticLines::new(0, &phase).is_err());
        phase.magnetic = Some(crate::Magnetic {
            nuclear: true,
            waves: vec![[0.0; 3]],
            operations: Vec::new(),
            moments: crate::Moments::Atoms(Vec::new()),
        });
        let term = MagneticLines::new(0, &phase).unwrap();
        let values = [0.03, 0.01, 0.2, 0.15, 0.04];
        assert!(term.widths(&RAY, &values).is_none() && term.shift(&RAY, &values).is_none());
        let at = |two_theta| Ray {
            kind: crate::RayKind {
                magnetic: true,
                satellite: None,
            },
            two_theta,
            ..RAY
        };
        let elsewhere = Ray {
            phase: 1,
            ..at(60.0)
        };
        assert!(term.widths(&elsewhere, &values).is_none());
        check("shift", &values, &|t, v| term.shift(&at(t), v).unwrap());
        check("variance", &values, &|t, v| {
            term.widths(&at(t), v).unwrap().variance
        });
        check("lorentzian", &values, &|t, v| {
            term.widths(&at(t), v).unwrap().lorentzian
        });
        let widths = term.widths(&at(60.0), &values).unwrap();
        assert!((widths.variance.value - 0.02).abs() < 1.0e-12);
        let tan = 3.0_f64.sqrt().recip();
        assert!((widths.lorentzian.value - (0.4 + 0.15) * tan).abs() < 1.0e-12);
    }
}
