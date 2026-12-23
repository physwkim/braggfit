//! Fourier maps of a snapshot: the peaks as text and the map as a file.

use std::fmt::Write as _;
use std::path::Path;

use hrpd_engine::{Density, Member, Phase, Synthesis};
use hrpd_project::numbers::number;
use hrpd_project::{Command, Project, Reply};
use serde_json::{Value, json};

use crate::view::{one, words};

#[derive(Clone, Debug, PartialEq)]
pub struct Drawn {
    pub revision: u64,
    pub pattern: String,
    pub phase: String,
    pub density: Density,
}

/// Of `phase` in `pattern`, each of which may be left out when there is only one.
pub fn density(
    project: &Project,
    revision: Option<u64>,
    pattern: Option<&str>,
    phase: Option<&str>,
    synthesis: Synthesis,
) -> Result<Drawn, String> {
    let snapshot = crate::view::shown(project, revision)?;
    let member = one(
        snapshot.experiment.patterns.clone(),
        pattern,
        "pattern",
        |own: &Member| &own.name,
    )?;
    let phase = one(
        member.setup.phases.clone(),
        phase,
        "phase",
        |own: &Phase| &own.name,
    )?;
    let (pattern, phase) = (member.name.clone(), phase.name.clone());
    let request = Command::Density {
        revision: Some(snapshot.revision),
        pattern: pattern.clone(),
        phase: phase.clone(),
        synthesis,
    };
    let Reply::Density { snapshot, density } = project.execute(request).map_err(words)? else {
        unreachable!("the reply to this request");
    };
    Ok(Drawn {
        revision: snapshot.revision,
        pattern,
        phase,
        density: *density,
    })
}

impl Drawn {
    pub fn title(&self) -> String {
        let Density { kind, unit, .. } = &self.density;
        let (phase, pattern) = (&self.phase, &self.pattern);
        format!("{} map of {phase} in {pattern}, {unit}/Å³", kind.name())
    }

    /// What the sum holds, for a reader of the peaks.
    pub fn summary(&self) -> String {
        let own = &self.density;
        let [low, high] = own.d;
        let mut text = format!(
            "{} reflections, d {low:.3} to {high:.3} Å; mean {:.4}, rms {:.4} {}/Å³",
            own.reflections, own.mean, own.rms, own.unit
        );
        if own.unmeasured > 0 {
            let _ = write!(text, "; {} not measured are left out", own.unmeasured);
        }
        text
    }

    pub fn text(&self) -> String {
        let mut text = format!("# {}\n# {}\n", self.title(), self.summary());
        text.push_str(match self.density.kind.is_patterson() {
            true => "# x y z height height/rms pair distance length\n",
            false => "# x y z height height/rms atom distance\n",
        });
        for peak in &self.density.peaks {
            let [x, y, z] = peak.xyz;
            let _ = write!(text, "{x:.5} {y:.5} {z:.5} ");
            let _ = write!(text, "{} {:.2}", number(peak.height), peak.sigmas);
            let _ = match &peak.nearest {
                Some((label, distance)) => write!(text, " {label} {distance:.3}"),
                None => write!(text, " - nan"),
            };
            if let Some(length) = peak.length {
                let _ = write!(text, " {length:.3}");
            }
            text.push('\n');
        }
        text
    }

    /// The peaks if the name ends in .txt, the map if in .ccp4, .map or .mrc.
    pub fn file(&self, path: &Path) -> Result<Vec<u8>, String> {
        let end = path.extension().and_then(|end| end.to_str());
        match end.unwrap_or("").to_ascii_lowercase().as_str() {
            "txt" => Ok(self.text().into_bytes()),
            "ccp4" | "map" | "mrc" => {
                let own = &self.density;
                let title = self.title().replace("Å³", "A^3");
                Ok(hrpd_io::mrc(own.cell, own.size, &own.values, &title))
            }
            _ => Err(format!(
                "{}: a map is written as .ccp4, .map or .mrc, its peaks as .txt",
                path.display()
            )),
        }
    }

    pub fn shown(&self) -> Value {
        let round = |value: f64, digits: i32| {
            let unit = 10f64.powi(digits);
            (value * unit).round() / unit
        };
        let peaks = self.density.peaks.iter().map(|peak| {
            let mut told = json!({
                "xyz": peak.xyz.map(|x| round(x, 5)),
                "height": round(peak.height, 4),
                "height_over_rms": round(peak.sigmas, 2),
            });
            if let Some((label, distance)) = &peak.nearest {
                let name = match self.density.kind.is_patterson() {
                    true => "nearest_pair",
                    false => "nearest_atom",
                };
                told[name] = json!(label);
                told["distance"] = json!(round(*distance, 3));
            }
            if let Some(length) = peak.length {
                told["length"] = json!(round(length, 3));
            }
            told
        });
        let own = &self.density;
        json!({
            "map": own.kind,
            "pattern": self.pattern,
            "phase": self.phase,
            "revision": self.revision,
            "unit": format!("{}/Å³", own.unit),
            "mean": round(own.mean, 4),
            "rms": round(own.rms, 4),
            "reflections": own.reflections,
            "not_measured": own.unmeasured,
            "d": own.d.map(|d| round(d, 4)),
            "grid": own.size,
            "peaks": peaks.collect::<Vec<_>>(),
        })
    }
}
