//! Width and place of single reflections and of the magnetic ones.

use std::collections::HashMap;

use crate::engine::harmonics::Metric;
use crate::engine::magnetic::MagneticModel;
use crate::engine::model::Phase;
use crate::engine::modulated::Waves;
use crate::engine::terms::{Effect, Parameter, Ray, Tails, Term, TermSpec, Widths};
use crate::engine::{EngineError, upstream};

/// `<phase>/variance_h_k_l` (deg²) adds to the Gaussian variance of a reflection and its
/// equivalents, `<phase>/lorentzian_h_k_l` (degrees) to its Lorentzian FWHM and
/// `<phase>/shift_h_k_l` (degrees) to its 2θ. The widths may be negative as long as those of the
/// reflection are not in total. With [`Single::of_axis`] all three are in the unit of the axis.
/// With [`Single::with_pulse`] `<phase>/rise_h_k_l` and `<phase>/fall_h_k_l` (1/µs) add to the
/// rates of the pulse, which have to stay positive in total.
/// With [`Single::with_sides`] `<phase>/fwhm_h_k_l` and `<phase>/eta_h_k_l` add to the FWHM of a
/// pseudo-Voigt function and to its η, which stays between 0 and 1; those of the high half of a
/// split one are `<phase>/fwhm_right_h_k_l` and `<phase>/eta_right_h_k_l`.
/// A reflection the space group extinguishes can be one of the magnetic structure.
#[derive(Debug)]
pub struct Single {
    spec: TermSpec,
    phase: usize,
    names: Vec<String>,
    /// Those of the rates.
    pulse: Vec<String>,
    /// FWHM and η by reflection, for one or both halves.
    form: Vec<String>,
    sides: usize,
    /// Which of the chosen reflections one is.
    chosen: HashMap<[i32; 3], usize>,
    of_axis: bool,
}

impl Single {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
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
                pulse: false,
                sides: 0,
            },
            phase: index,
            names,
            pulse: Vec::new(),
            form: Vec::new(),
            sides: 0,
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

    /// With rates of the pulse too, in a pattern by time of flight.
    #[must_use]
    pub fn with_pulse(mut self) -> Self {
        if let TermSpec::Single {
            pulse, reflections, ..
        } = &mut self.spec
        {
            *pulse = true;
            let first = self.names.first().map_or("", |name| name);
            let phase = first.split('/').next().unwrap_or_default();
            let of = |[h, k, l]: &[i32; 3]| {
                ["rise", "fall"].map(|what| format!("{phase}/{what}_{h}_{k}_{l}"))
            };
            self.pulse = reflections.iter().flat_map(of).collect();
        }
        self
    }

    /// With the FWHM and the η of a pseudo-Voigt function: 1, or 2 for the halves of a split one.
    pub fn with_sides(mut self, count: usize) -> Result<Self, EngineError> {
        if count > 2 {
            return Err(EngineError::Unsupported(format!(
                "single reflections with {count} sides; a peak has 1, or 2 when it is split"
            )));
        }
        if let TermSpec::Single {
            sides, reflections, ..
        } = &mut self.spec
        {
            *sides = count;
            let first = self.names.first().map_or("", |name| name);
            let phase = first.split('/').next().unwrap_or_default();
            let of = |[h, k, l]: &[i32; 3]| {
                let whats = ["fwhm", "eta", "fwhm_right", "eta_right"];
                let names = whats.map(|what| format!("{phase}/{what}_{h}_{k}_{l}"));
                names.into_iter().take(2 * count)
            };
            self.form = reflections.iter().flat_map(of).collect();
        }
        self.sides = count;
        Ok(self)
    }

    fn form(&self, place: usize, values: &[f64]) -> Option<Box<[Effect; 4]>> {
        let first = self.names.len() + self.pulse.len() + 2 * self.sides * place;
        (self.sides > 0).then(|| {
            Box::new(std::array::from_fn(|i| match i < 2 * self.sides {
                true => Self::value(first + i, values),
                false => Effect::constant(0.0, values.len()),
            }))
        })
    }

    fn place(&self, ray: &Ray) -> Option<usize> {
        let found = self.chosen.get(&ray.whole()?)?;
        (ray.phase == self.phase).then_some(*found)
    }

    fn effect(&self, ray: &Ray, values: &[f64], which: usize) -> Option<Effect> {
        Some(Self::value(3 * self.place(ray)? + which, values))
    }

    fn value(i: usize, values: &[f64]) -> Effect {
        let mut effect = Effect::constant(values[i], values.len());
        effect.by_parameters[i] = 1.0;
        effect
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
            .chain((self.pulse.iter().chain(&self.form)).map(|name| Parameter::new(name, 0.0)))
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
            form: self.form(self.place(ray)?, values),
        })
    }

    fn may_narrow(&self, ray: &Ray) -> bool {
        self.place(ray).is_some()
    }

    fn is_of_reflections(&self) -> bool {
        true
    }

    fn tails(&self, ray: &Ray, values: &[f64]) -> Option<Tails> {
        let first = self.names.len() + 2 * self.place(ray)?;
        (!self.pulse.is_empty()).then(|| Tails {
            rise: Self::value(first, values),
            fall: Self::value(first + 1, values),
            share: Effect::constant(0.0, values.len()),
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
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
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
            form: None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::terms::tests::{RAY, check};

    fn phase() -> Phase {
        let cif = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/engine/data/corundum.cif"
        );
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
        phase.magnetic = Some(crate::engine::Magnetic {
            nuclear: true,
            waves: vec![[0.0; 3]],
            operations: Vec::new(),
            moments: crate::engine::Moments::Atoms(Vec::new()),
        });
        let term = MagneticLines::new(0, &phase).unwrap();
        let values = [0.03, 0.01, 0.2, 0.15, 0.04];
        assert!(term.widths(&RAY, &values).is_none() && term.shift(&RAY, &values).is_none());
        let at = |two_theta| Ray {
            kind: crate::engine::RayKind {
                magnetic: true,
                satellite: None,
                main: None,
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
