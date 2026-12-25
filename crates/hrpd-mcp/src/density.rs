//! Fourier maps of a snapshot: the peaks as text and the map as a file.

use std::fmt::Write as _;
use std::path::Path;

use hrpd_engine::{Density, MapKind, MapOf, Member, Phase, Plane, Section, Synthesis};
use hrpd_project::given::Given;
use hrpd_project::numbers::number;
use hrpd_project::{Command, Project, Reply};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::charge_flipping::stem;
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
    /// The name of the file, for a map of [`MapKind::Given`].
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

pub fn map_of(moment: bool, along: Option<[f64; 3]>) -> Result<MapOf, String> {
    match (moment, along) {
        (true, along) => Ok(MapOf::Moment { along }),
        (false, None) => Ok(MapOf::Scattering),
        (false, Some(_)) => Err("only a map of the moment has a direction".into()),
    }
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

/// Of coefficients in a file, in the cell of `phase`, which may be left out when there is only one.
/// Such a map is of no `pattern`.
pub fn given(
    project: &Project,
    revision: Option<u64>,
    pattern: Option<&str>,
    phase: Option<&str>,
    given: &Given,
    synthesis: Synthesis,
) -> Result<Drawn, String> {
    if pattern.is_some() {
        return Err("a map from a file is of a phase, not of a pattern".into());
    }
    let snapshot = crate::view::shown(project, revision)?;
    let mut phases: Vec<Phase> = Vec::new();
    for phase in (snapshot.experiment.patterns.iter()).flat_map(|own| &own.setup.phases) {
        if phases.iter().all(|other| other.name != phase.name) {
            phases.push(phase.clone());
        }
    }
    let phase = one(phases, phase, "phase", |own: &Phase| &own.name)?.name;
    let file = given.path.file_name().unwrap_or_default();
    Ok(Drawn {
        revision: snapshot.revision,
        pattern: file.to_string_lossy().into_owned(),
        density: given.density(&snapshot, &phase, synthesis)?,
        phase,
    })
}

/// At least `points`, and no coarser than 0.1 Å: a multiple of 12, for the translations of every
/// symmetry, with no prime factor above 7, for a fast transform.
fn entropy_grid(edge: f64, points: usize) -> usize {
    let least = points.max((edge / 0.1).ceil() as usize);
    let is_smooth = |n: &usize| {
        let mut rest = *n;
        for prime in [2, 3, 5, 7] {
            while rest.is_multiple_of(prime) {
                rest /= prime;
            }
        }
        rest == 1
    };
    let mut all = (1..).map(|n| 12 * n).filter(is_smooth);
    all.find(|n| *n >= least).unwrap_or(least)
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

    pub fn name(&self) -> String {
        if self.density.kind == MapKind::Given {
            return format!("map of {} from {}", self.phase, self.pattern);
        }
        let kind = self.density.kind.name();
        let of = match self.along() {
            Some(along) => format!("the moment along [{}] of ", along.map(number).join(" ")),
            None => String::new(),
        };
        format!("{kind} map of {of}{} in {}", self.phase, self.pattern)
    }

    /// The direction of a map of the moment.
    fn along(&self) -> Option<[f64; 3]> {
        match self.density.of {
            MapOf::Moment { along } => along,
            MapOf::Scattering => None,
        }
    }

    pub fn title(&self) -> String {
        format!("{}, {}/Å³", self.name(), self.density.unit)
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
        if own.weak > 0 {
            let _ = write!(text, "; {} too weak are left out", own.weak);
        }
        if own.cells != [1; 3] {
            let [a, b, c] = own.cells;
            let _ = write!(
                text,
                "; the map holds {a} × {b} × {c} cells, and x, y, z and h, k, l are of all of it"
            );
        }
        text
    }

    pub fn text(&self) -> String {
        let mut text = format!("# {}\n# {}\n", self.title(), self.summary());
        text.push_str(match self.density.kind.is_patterson() {
            true => "# x y z height height/rms pair distance length\n",
            false => "# x y z height height/rms atom distance other_peaks:distances\n",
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
            } else {
                let others = peak.others.iter();
                let others = others.map(|own| format!("{}:{:.3}", own.peak + 1, own.distance));
                let others = others.collect::<Vec<_>>().join(",");
                text.push(' ');
                text.push_str(if others.is_empty() { "-" } else { &others });
            }
            text.push('\n');
        }
        text
    }

    /// The peaks if the name ends in .txt, the map if in .ccp4, .map, .mrc or .grd.
    pub fn file(&self, path: &Path) -> Result<Vec<u8>, String> {
        let end = path.extension().and_then(|end| end.to_str());
        let end = end.unwrap_or("").to_ascii_lowercase();
        match end.as_str() {
            "txt" => Ok(self.text().into_bytes()),
            "mem" => self.structure_factors().map(String::into_bytes),
            "prf" => self.entropy_settings(path).map(String::into_bytes),
            "fou" => Ok(self.coefficients().into_bytes()),
            "inp" => self.fourier_input(path).map(String::into_bytes),
            _ => {
                let own = &self.density;
                let title = self.title().replace("Å³", "A^3").replace("μB", "muB");
                hrpd_io::volume(&end, own.cell, own.size, &own.values, &title).ok_or_else(|| {
                    format!(
                        "{}: a map is written as .ccp4, .map or .mrc, or as .grd for VESTA, its \
                         peaks as .txt, for Dysnomia its structure factors as .mem and the settings \
                         as .prf, and for GFourier its coefficients as .fou and the input as .inp",
                        path.display()
                    )
                })
            }
        }
    }

    /// For Dysnomia (Momma et al., Powder Diffr. 28 (2013) 184). The reflections of the whole
    /// sphere in P1, which is right for every setting of every group.
    fn structure_factors(&self) -> Result<String, String> {
        let own = self.for_entropy()?;
        // The program takes neutrons in 10⁻¹² cm.
        let unit = if own.unit == "fm" { 0.1 } else { 1.0 };
        let title: String = self.title().chars().take(70).collect();
        let mut text = format!("# title\n{title}\n# a b c alpha beta gamma\n");
        for value in own.cell {
            let _ = write!(text, " {value:.6}");
        }
        let [nx, ny, nz] = [0, 1, 2].map(|i| entropy_grid(own.cell[i], own.size[i]));
        // By the manual a second one stands there only when the settings announce it.
        let [up, down] = own.scattering.map(|sum| sum * unit);
        let sums = match down < 0.0 {
            true => format!("{up:.4} {down:.4}"),
            false => format!("{up:.4}"),
        };
        let _ = writeln!(
            text,
            "\n# preferred orientation: none\n 0.0 0.0 -1 0 0 0 P\n\
             # space group, its setting, points along a, b and c\n 1 1 {nx} {ny} {nz}\n\
             # scattering amplitude of the cell, a negative one if there is any, multiplier\n\
             \x20{sums} 0.001\n# reflections\n {}\n# h k l, F: real, imaginary, esd",
            own.amplitudes().count()
        );
        for term in own.amplitudes() {
            let esd = term.esd.filter(|esd| *esd > 0.0).ok_or(
                "the data have no standard uncertainties, and a density of maximum entropy \
                 needs them",
            )?;
            let ([h, k, l], [a, b]) = (term.hkl, term.factor.map(|f| f * unit));
            let _ = writeln!(
                text,
                "{h:4}{k:4}{l:4} {a:13.6} {b:13.6} {:13.6}",
                esd * unit
            );
        }
        Ok(text)
    }

    /// For the program Fourier (its manual, `FORMAT` and `FOURIER AABB`): one of each h and −h of
    /// the whole sphere, for P 1, which is right for every setting of every group.
    fn coefficients(&self) -> String {
        let mut text = String::new();
        for term in self.density.amplitudes() {
            let ([h, k, l], [a, b]) = (term.hkl, term.factor);
            let _ = writeln!(text, "{h:4} {k:4} {l:4} {a:14.6} {b:14.6}");
        }
        text
    }

    /// What reads a file of this name that ends in .fou.
    fn fourier_input(&self, path: &Path) -> Result<String, String> {
        let own = &self.density;
        let stem = stem(path)?;
        let title = self.title().replace("Å³", "A^3").replace("μB", "muB");
        let mut text = format!("TITLE {title}\nCELL");
        for value in own.cell {
            let _ = write!(text, " {value:.6}");
        }
        text.push_str("\n! all of the cell is in the files\nSPGR P 1\n");
        for (label, [x, y, z]) in own.atoms() {
            let label: String = label.chars().take(4).collect();
            let _ = writeln!(text, "ATOM {label} {x:.6} {y:.6} {z:.6}");
        }
        let [a, b, c, angles @ ..] = own.cell;
        let cosines = angles.map(|angle| angle.to_radians().cos());
        let square = 1.0 - cosines.iter().map(|c| c * c).sum::<f64>()
            + 2.0 * cosines.iter().product::<f64>();
        let whole = own.mean * a * b * c * square.sqrt();
        let [nx, ny, nz] = own.size;
        let _ = writeln!(
            text,
            "! the program counts h and -h as one term: half of F(000) and the factor 2 give the \
             density\nF000 {:.6} 2.0\nGRID {nx} {ny} {nz}\nFILE fou {stem}.fou\nFORMAT h k l A B\n\
             FOURIER AABB\nSCAN 20\nEND",
            0.5 * whole
        );
        Ok(text)
    }

    fn for_entropy(&self) -> Result<&Density, String> {
        match self.density.kind {
            _ if self.density.of != MapOf::Scattering => {
                Err("a density of maximum entropy is not made of the moments here".into())
            }
            MapKind::Observed | MapKind::Difference => Ok(&self.density),
            _ => Err("a density of maximum entropy needs an observed or a difference map".into()),
        }
    }

    /// Of the same calculation, for the data that [`Self::structure_factors`] gives, in a file of
    /// this name that ends in .mem.
    fn entropy_settings(&self, path: &Path) -> Result<String, String> {
        let own = self.for_entropy()?;
        let stem = path.file_stem().and_then(|own| own.to_str());
        let stem = stem.ok_or_else(|| format!("{}: no name", path.display()))?;
        let has_negative = u8::from(own.scattering[1] < 0.0);
        Ok(format!(
            "$PREFERENCES\n# data, report, density, differences, errors\n{stem}.mem\n{stem}.out\n\
             {stem}.pgrid\n{stem}.fba\n{stem}_eps.raw\n\
             # 1 if an element scatters neutrons with a negative length\n{has_negative}\n\
             # start from 0 a uniform density\n0\n\
             # algorithm: 1 limited-memory BFGS\n1\n# not used\n1\n\
             # first multiplier: 1 the program finds it\n1\n\
             # its value if given, and the power of d in the weights\n0.001 0\n\
             # step of the multiplier\n0.05\n# factor on the esds\n1\n\
             # feedback file: 2 none\n2\n# file of the errors: 1 none\n1\n\
             # most cycles\n2000\n# not used\n1\n\
             # weights of the moments of the errors, orders 2 to 16\n1 0 0 0 0 0 0 0\n\
             # prior: 0 a uniform density\n0\n"
        ))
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
            } else {
                let others = peak
                    .others
                    .iter()
                    .map(|own| json!({ "peak": own.peak + 1, "distance": round(own.distance, 3) }));
                told["other_peaks"] = others.collect();
            }
            told
        });
        let own = &self.density;
        let source = match own.kind {
            MapKind::Given => "file",
            _ => "pattern",
        };
        let mut told = json!({
            "map": own.kind,
            source: self.pattern,
            "phase": self.phase,
            "revision": self.revision,
            "unit": format!("{}/Å³", own.unit),
            "mean": round(own.mean, 4),
            "rms": round(own.rms, 4),
            "reflections": own.reflections,
            "not_measured": own.unmeasured,
            "too_weak": own.weak,
            "d": own.d.map(|d| round(d, 4)),
            "grid": own.size,
            "peaks": peaks.collect::<Vec<_>>(),
        });
        if let Some(along) = self.along() {
            told["moment_along"] = json!(along);
            told["cells"] = json!(own.cells);
        }
        told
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
