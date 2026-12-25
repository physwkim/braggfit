//! The peak widths of an instrument, fitted to the list of peaks of a pattern.

use std::path::PathBuf;

use hrpd_project::Snapshot;
use hrpd_project::resolution::{Asked, Constant, Kind, PART_NAMES, Resolution};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Map, Value, json};

use crate::view::pattern_name;

#[derive(Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FitResolution {
    /// The latest if left out.
    pub revision: Option<u64>,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// Of angles, which of U, V, W, X, Y and axial are fitted. If left out: all widths, and axial
    /// if the pattern has axial divergence. Of times of flight, which of the pattern's own
    /// parameters sigma0 sigma1 sigma2 sigma_over_d2 sigma_times_d, gamma0 gamma1 gamma2, alpha0
    /// alpha1 alphaQ and beta0 beta1 betaQ; if left out, those it has, and one of each kind of
    /// which it has none.
    pub refine: Option<Vec<String>>,
    /// Values at which others stay, such as {"V": 0}. One that is neither here nor in `refine`
    /// stays as the pattern has it. U V W are in deg² of variance, X Y in deg, axial is S/L + H/L.
    /// Those of times are the parameters of the pattern.
    #[serde(default)]
    pub hold: Map<String, Value>,
    /// The error of the measured places, in steps to the next point. Above 0 the fit is one of
    /// orthogonal distances: for sharp peaks on few points, or an axis that is not exact.
    #[serde(default)]
    pub place_error: f64,
    /// Of times of flight: those of "sigma", "gamma", "alpha" and "beta" of which every peak gets a
    /// value of its own after the fit of the law. The file and the pattern then get the list by
    /// d-spacing in place of the law.
    #[serde(default)]
    pub each: Vec<String>,
    /// Writes the widths to this new file: a FullProf resolution file (.irf, read with Res = 1, or
    /// 5 for times) or, of angles, values of an instrument (.json).
    pub path: Option<PathBuf>,
    /// Gives the widths to the pattern, in place of its own and of a resolution file; that is a
    /// change of the project at this revision, the latest.
    pub apply_at_revision: Option<u64>,
}

impl FitResolution {
    pub fn asked(&self, snapshot: &Snapshot) -> Result<Asked, String> {
        let pattern = pattern_name(snapshot, self.pattern.as_deref())?;
        let mut asked = Asked::of(snapshot, &pattern);
        let names = asked.kind.names();
        if asked.kind == Kind::Angles && !self.each.is_empty() {
            return Err("each is for times of flight".into());
        }
        for name in &self.each {
            let of = PART_NAMES.map(|own| own.trim_end_matches('²'));
            let part = of.iter().position(|own| own == name);
            asked.own[part.ok_or_else(|| format!("{name} is none of {}", of.join(", ")))?] = true;
        }
        asked.place_error = self.place_error;
        let index = |name: &str| {
            let found = names.iter().position(|own| *own == name);
            found.ok_or_else(|| format!("{name} is none of {}", names.join(", ")))
        };
        if let Some(refine) = &self.refine {
            asked.constants.fill(Constant::Held(None));
            for name in refine {
                asked.constants[index(name)?] = Constant::Free;
            }
        }
        for (name, value) in &self.hold {
            if (self.refine.iter().flatten()).any(|own| own == name) {
                return Err(format!("{name} is in both refine and hold"));
            }
            let value = value.as_f64();
            let value = value.ok_or_else(|| format!("{name} has to be held at a number"))?;
            asked.constants[index(name)?] = Constant::Held(Some(value));
        }
        Ok(asked)
    }
}

/// Of the curve that the window draws.
#[must_use]
pub fn told(found: &Resolution) -> Value {
    let finite = |value: f64| value.is_finite().then_some(value);
    let constants = found.fit.constants();
    let constants: Map<String, Value> = (constants.into_iter())
        .map(|(name, value, esd)| {
            (
                name.to_owned(),
                json!({ "value": value, "esd": finite(esd) }),
            )
        })
        .collect();
    let shapes = found.fit.shapes();
    let peaks = found.fit.peaks();
    let peaks = peaks.iter().zip(&found.own).enumerate();
    let peaks = peaks.map(|(i, (peak, own))| {
        let mut told = json!({
            "at": peak.at,
            "at_esd": finite(peak.at_esd),
            "area": peak.area,
            "area_esd": finite(peak.area_esd),
            "fwhm": peak.fwhm,
            "own_fwhm": own[1],
        });
        if let Some(shape) = shapes.get(i) {
            told["d"] = json!(shape.spacing);
            for ((name, value), esd) in PART_NAMES.iter().zip(shape.parts).zip(shape.esds) {
                let name = name.trim_end_matches('²');
                told[name] = json!(value);
                if esd != 0.0 {
                    told[format!("{name}_esd")] = json!(finite(esd));
                }
            }
        }
        told
    });
    let (rwp, chi2, points) = found.fit.quality();
    json!({
        "pattern": found.pattern,
        "constants": constants,
        "rwp": rwp,
        "chi2": chi2,
        "points": points,
        "peaks": peaks.collect::<Vec<_>>(),
        "irf": found.irf(),
        "notes": found.notes,
    })
}
