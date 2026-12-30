//! The peak widths of an instrument, fitted to the list of peaks of a pattern.

use std::path::PathBuf;

use crate::project::Snapshot;
use crate::project::resolution::{Asked, Constant, Kind, Resolution, plain};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Map, Value, json};

use crate::mcp::view::pattern_name;

#[derive(Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FitResolution {
    /// The latest if left out.
    pub revision: Option<u64>,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// Of angles, which of U, V, W, X, Y and axial are fitted. If left out: all widths, and axial
    /// if the pattern has axial divergence. Of times of flight, which of the pattern's own
    /// parameters: sigma0 sigma1 sigma2 sigma_over_d2 sigma_times_d and gamma0 gamma1 gamma2;
    /// with the pulse back_to_back alpha0 alpha1 alphaQ and beta0 beta1 betaQ, and alpha_over_d2
    /// and beta_over_d, which only a list by d-spacing can take to the pattern; with
    /// ikeda_carpenter alpha0 alpha1 beta0 kappa; with crossover alpha0_e alpha1_e alpha0_t
    /// alpha1_t, the same of beta, crossover and crossover_width. If left out, those it has, and
    /// one of each kind of which it has none.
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
    /// Of times of flight: those of "sigma", "gamma", "alpha", "beta" and, of ikeda_carpenter,
    /// "kappa" of which every peak gets a value of its own after the fit of the law. The file and
    /// the pattern then get the list by d-spacing in place of the law; of another pulse than
    /// back_to_back they take such a list of sigma and gamma only, whose alpha and beta are
    /// told as times.
    #[serde(default)]
    pub each: Vec<String>,
    /// Writes the widths to this new file: a FullProf resolution file (.irf, read with Res = 1, for
    /// times 5, or 6 for the pulse crossover) or, of angles, values of an instrument (.json).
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
            let of: Vec<&str> = asked
                .kind
                .part_names()
                .iter()
                .map(|own| plain(own))
                .collect();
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
            for ((name, value), esd) in found
                .fit
                .part_names()
                .iter()
                .zip(shape.parts)
                .zip(shape.esds)
            {
                // As the times that they are, not rates.
                let name = name.replace("1/", "time_").replace('²', "");
                told[&name] = json!(value);
                if esd != 0.0 {
                    told[format!("{name}_esd")] = json!(finite(esd));
                }
            }
        }
        told
    });
    let (rwp, chi2, points) = found.fit.quality();
    let file = found.irf();
    let mut notes = found.notes.clone();
    notes.extend(file.as_ref().err().cloned());
    json!({
        "pattern": found.pattern,
        "constants": constants,
        "rwp": rwp,
        "chi2": chi2,
        "points": points,
        "peaks": peaks.collect::<Vec<_>>(),
        "irf": file.ok(),
        "notes": notes,
    })
}
