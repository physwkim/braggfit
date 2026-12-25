//! The peak widths of an instrument, fitted to the list of peaks of a pattern.

use std::path::PathBuf;

use hrpd_project::Snapshot;
use hrpd_project::resolution::{Asked, Constant, LETTERS, Resolution};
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
    /// Which of U, V, W, X, Y and axial are fitted. If left out: all widths, and axial if the
    /// pattern has axial divergence.
    pub refine: Option<Vec<String>>,
    /// Values at which others stay, such as {"V": 0}. One that is neither here nor in `refine`
    /// stays as the pattern has it. U V W are in deg² of variance, X Y in deg, axial is S/L + H/L.
    #[serde(default)]
    pub hold: Map<String, Value>,
    /// The error of the measured places, in steps to the next point. Above 0 the fit is one of
    /// orthogonal distances: for sharp peaks on few points, or an axis that is not exact.
    #[serde(default)]
    pub place_error: f64,
    /// Writes the widths to this new file: a FullProf resolution file (.irf, read with Res = 1) or
    /// values of an instrument (.json).
    pub path: Option<PathBuf>,
    /// Gives the widths to the pattern, in place of its own and of a resolution file; that is a
    /// change of the project at this revision, the latest.
    pub apply_at_revision: Option<u64>,
}

impl FitResolution {
    pub fn asked(&self, snapshot: &Snapshot) -> Result<Asked, String> {
        let pattern = pattern_name(snapshot, self.pattern.as_deref())?;
        let mut asked = Asked::of(snapshot, &pattern);
        asked.place_error = self.place_error;
        let index = |name: &str| {
            let found = LETTERS.iter().position(|own| *own == name);
            found.ok_or_else(|| format!("{name} is none of {}", LETTERS.join(", ")))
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
    let fit = &found.found;
    let law = &fit.law;
    let values = law.widths.into_iter().chain([law.axial[0] + law.axial[1]]);
    let esds = fit.esds.map(|esd| esd.is_finite().then_some(esd));
    let constants: Map<String, Value> = (LETTERS.iter().zip(values).zip(esds))
        .map(|((name, value), esd)| ((*name).to_owned(), json!({ "value": value, "esd": esd })))
        .collect();
    let peaks = fit.peaks.iter().zip(&found.own).map(|(peak, own)| {
        json!({
            "at": peak.at,
            "at_esd": peak.at_esd.is_finite().then_some(peak.at_esd),
            "area": peak.area,
            "area_esd": peak.area_esd.is_finite().then_some(peak.area_esd),
            "fwhm": peak.fwhm,
            "own_fwhm": own[1],
        })
    });
    json!({
        "pattern": found.pattern,
        "constants": constants,
        "rwp": fit.rwp,
        "chi2": fit.chi2,
        "points": fit.points,
        "peaks": peaks.collect::<Vec<_>>(),
        "irf": found.irf().text(),
        "notes": found.notes,
    })
}
