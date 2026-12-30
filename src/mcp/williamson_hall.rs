//! Size and strain from the breadths of the list of peaks of a pattern.

use std::path::PathBuf;

use crate::project::Snapshot;
use crate::project::williamson_hall::{Kind, WilliamsonHall};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Map, Value, json};

use crate::mcp::view::pattern_name;

#[derive(Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskWilliamsonHall {
    /// The latest if left out.
    pub revision: Option<u64>,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// Takes off the widths that the pattern has now, with its resolution file; they have to be
    /// those of the instrument, from a standard. For scans of angles only.
    #[serde(default)]
    pub without_instrument: bool,
    /// Writes the points to this new file of WinPLOTR: 1/d and 1000 β* (.whp), or β* d² and
    /// (β* d)² (.ass), each with h k l.
    pub path: Option<PathBuf>,
}

impl AskWilliamsonHall {
    pub fn run(&self, snapshot: &Snapshot) -> Result<WilliamsonHall, String> {
        let pattern = pattern_name(snapshot, self.pattern.as_deref())?;
        WilliamsonHall::of(snapshot, &pattern, self.without_instrument)
    }
}

/// Of the picture that the window draws.
#[must_use]
pub fn told(found: &WilliamsonHall) -> Value {
    let with =
        |[value, esd]: [f64; 2]| json!({ "value": value, "esd": esd.is_finite().then_some(esd) });
    let lines: Map<String, Value> = (Kind::ALL.into_iter())
        .map(|kind| {
            let line = found.line(kind);
            let own = found.specimen(kind);
            let all = json!({
                "x": kind.titles()[0],
                "y": kind.titles()[1],
                "intercept": with(line.intercept),
                "slope": with(line.slope),
                "chi2": line.chi2,
                "size_angstrom": own.size.map(with),
                "strain": own.strain.map(with),
            });
            (kind.name().to_owned(), all)
        })
        .collect();
    let points = found.points.iter().map(|point| {
        let (phase, hkl) = point.reflection.clone().unzip();
        json!({
            "at": point.at,
            "phase": phase,
            "hkl": hkl,
            "s": point.s,
            "breadth": point.breadth,
            "breadth_esd": point.esd,
        })
    });
    json!({
        "pattern": found.pattern,
        "without_instrument": found.without_instrument,
        "lines": lines,
        "points": points.collect::<Vec<_>>(),
        "notes": found.notes,
    })
}
