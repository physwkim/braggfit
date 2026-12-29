//! The tool that gives the Brillouin zone of a phase.

use std::sync::Arc;

use braggfit_project::zone::{Mark, Zone};
use braggfit_project::{Project, Snapshot};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::structure::{Along, Sight};
use crate::tools::sight;
use crate::view::shown;
use crate::waves::special;

#[derive(Clone, Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BrillouinZone {
    /// The current snapshot if left out.
    pub revision: Option<u64>,
    /// Not needed when there is only one.
    pub phase: Option<String>,
    /// Vectors k in a*, b* and c* of the phase that are marked beside its own.
    #[serde(default)]
    pub vectors: Vec<[f64; 3]>,
    /// The axis that points at the eye; a little beside a if no view is given.
    pub along: Option<Along>,
    /// [u, v, w] of the direction that points at the eye.
    pub direction: Option<[f64; 3]>,
    /// [h, k, l] of the planes that are seen from above.
    pub plane: Option<[f64; 3]>,
    /// Pixels, 200 to 2000; 900 if left out.
    pub width: Option<u32>,
    /// Pixels, 200 to 2000; 700 if left out.
    pub height: Option<u32>,
}

impl BrillouinZone {
    pub fn sight(&self) -> Result<Sight, String> {
        sight(
            [self.width, self.height],
            (self.along, self.direction, self.plane),
        )
    }
}

pub fn zone(project: &Project, asked: &BrillouinZone) -> Result<(Arc<Snapshot>, Zone), String> {
    let snapshot = shown(project, asked.revision)?;
    let zone = Zone::of(&snapshot, asked.phase.as_deref(), &asked.vectors)?;
    Ok((snapshot, zone))
}

/// `line Λ`
#[must_use]
pub fn stands(mark: &Mark) -> String {
    match &mark.letter {
        Some(letter) => format!("{} {letter}", special(mark.kind)),
        None if mark.kind == braggfit_project::waves::Kind::General => {
            "any place in the zone".into()
        }
        None => special(mark.kind).into(),
    }
}

/// `14 faces, 24 corners, 0.03125 Å⁻³`
#[must_use]
pub fn summary(zone: &Zone) -> String {
    let own = &zone.shape;
    let (faces, corners) = (own.faces.len(), own.corners.len());
    format!("{faces} faces, {corners} corners, {:.5} Å⁻³", own.volume)
}

#[must_use]
pub fn told(zone: &Zone) -> Value {
    let own = &zone.shape;
    let points = own
        .points
        .iter()
        .map(|point| json!({ "letter": point.letter, "form": point.form, "at": point.at }));
    let lines = own.lines.iter().map(|line| {
        json!({
            "letter": line.letter, "form": line.form, "at": line.at, "between": zone.ends(line),
        })
    });
    let marks = zone
        .marks
        .iter()
        .map(|mark| json!({ "k": mark.k, "at": mark.at, "stands": stands(mark) }));
    json!({
        "phase": zone.phase,
        "axes": own.axes,
        "volume": own.volume,
        "corners": own.corners,
        "faces": own.faces,
        "points": points.collect::<Vec<_>>(),
        "lines": lines.collect::<Vec<_>>(),
        "vectors": marks.collect::<Vec<_>>(),
    })
}
