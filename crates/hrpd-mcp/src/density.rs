//! Fourier maps of a snapshot: the peaks as text and the map as a file.

use std::fmt::Write as _;
use std::path::Path;

use hrpd_engine::{Density, Member, Phase, Plane, Section, Synthesis};
use hrpd_project::numbers::number;
use hrpd_project::{Command, Project, Reply};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::plot::{Format, contours};
use crate::view::{one, words};

/// Atoms this near to a plane are marked in it (Å).
const NEAR: f64 = 0.5;
/// Contour lines on each side of the mean: about as many as an own choice gives, and the most.
const USUAL: f64 = 20.0;
const MOST: f64 = 200.0;

#[derive(Clone, Debug, PartialEq)]
pub struct Drawn {
    pub revision: u64,
    pub pattern: String,
    pub phase: String,
    pub density: Density,
}

/// A plane through a map.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskedSection {
    /// The indices of the plane, seen from the side to which hkl points.
    pub hkl: [i32; 3],
    /// h x + k y + l z of its points: 0 through the origin, 1 the next plane at a distance of
    /// d(hkl); 0 if left out.
    #[serde(default)]
    pub height: f64,
    /// Between contour lines, in rms of the map; chosen for the map if left out.
    pub contour: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Cut {
    pub revision: u64,
    pub title: String,
    pub unit: &'static str,
    pub rms: f64,
    pub section: Section,
    /// Between contour lines, which start at the mean (rms).
    pub contour: f64,
    /// The heights of the lines above the mean and of those below it.
    pub levels: [Vec<f64>; 2],
    /// Of the same, in the picture (Å).
    pub lines: [Vec<Vec<[f64; 2]>>; 2],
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

/// 1, 2, 5, 10 and so on, the first that is not below `least`.
fn round_step(least: f64) -> f64 {
    let power = 10f64.powf(least.log10().floor());
    let steps = [1.0, 2.0, 5.0].map(|step| step * power);
    let found = steps
        .into_iter()
        .find(|step| *step >= least * (1.0 - 1.0e-9));
    found.unwrap_or(10.0 * power)
}

impl Drawn {
    pub fn section(&self, asked: AskedSection) -> Result<Cut, String> {
        let AskedSection {
            hkl,
            height,
            contour,
        } = asked;
        let own = &self.density;
        let section = own.section(Plane { hkl, height }, NEAR);
        let section = section.map_err(|error| error.to_string())?;
        if own.rms <= 0.0 {
            return Err("the map is the same everywhere".into());
        }
        let far = |sign: f64| {
            let values = section.values.iter();
            values.fold(0.0_f64, |far, v| far.max(sign * (f64::from(*v) - own.mean))) / own.rms
        };
        let far = [far(1.0), far(-1.0)];
        let most = far[0].max(far[1]);
        let contour = match contour {
            None => round_step((most / USUAL).max(1.0)),
            Some(step) if step > 0.0 && most / step <= MOST => step,
            Some(step) => {
                return Err(format!(
                    "contour lines {step} rms apart: the map goes to {most:.1} rms here, and \
                     there may be {MOST} lines"
                ));
            }
        };
        let levels = |far: f64, sign: f64| -> Vec<f64> {
            let count = (far / contour).floor() as usize;
            let steps = (1..=count).map(|n| n as f64 * sign * contour);
            steps.map(|step| own.mean + step * own.rms).collect()
        };
        let levels = [levels(far[0], 1.0), levels(far[1], -1.0)];
        let lines = |levels: &Vec<f64>| {
            let lines = levels.iter().flat_map(|level| section.contours(*level));
            lines.collect()
        };
        Ok(Cut {
            revision: self.revision,
            title: self.title(),
            unit: own.unit,
            rms: own.rms,
            contour,
            lines: levels.each_ref().map(lines),
            levels,
            section,
        })
    }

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

impl Cut {
    pub fn plane(&self) -> String {
        let Plane { hkl, height } = self.section.plane;
        let [h, k, l] = hkl;
        format!("plane ({h} {k} {l}) at {}", number(height))
    }

    pub fn summary(&self) -> String {
        let [above, below] = self.levels.each_ref().map(Vec::len);
        format!(
            "contour lines every {} rms = {:.4} {}/Å³ from the mean: {above} above, {below} below",
            number(self.contour),
            self.contour * self.rms,
            self.unit
        )
    }

    pub fn text(&self) -> String {
        let own = &self.section;
        let [right, up] = own.axes.map(|[u, v, w]| format!("[{u} {v} {w}]"));
        let mut text = format!(
            "# {}
# {}; right along {right}, up towards {up}
# right_A up_A x y z density
",
            self.title,
            self.plane()
        );
        for (value, at) in own.values.iter().zip(own.places()) {
            // Without the sign of a zero.
            let round = |x: f64| (x * 1.0e5).round() / 1.0e5 + 0.0;
            let ([right, up], [x, y, z]) = (at.map(round), own.fractional(at).map(round));
            let _ = write!(text, "{right:.4} {up:.4} ");
            let _ = writeln!(text, "{x:.5} {y:.5} {z:.5} {}", number(f64::from(*value)));
        }
        text
    }

    /// A picture if the name ends in .png or .svg, the values if in .txt.
    pub fn file(&self, path: &Path) -> Result<Vec<u8>, String> {
        let end = path.extension().and_then(|end| end.to_str());
        match end.unwrap_or("").to_ascii_lowercase().as_str() {
            "txt" => Ok(self.text().into_bytes()),
            "png" | "svg" => contours(self, Format::of(path)?),
            _ => Err(format!(
                "{}: a plane of a map is written as .png or .svg, its values as .txt",
                path.display()
            )),
        }
    }
}
