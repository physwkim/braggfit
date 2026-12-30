//! Pictures of the planes of the reciprocal lattice.

use std::path::{Path, PathBuf};

use crate::crystal::{AskPlane, ReciprocalPlane, Vector, indices, reciprocal_plane};
use crate::engine::Phase;
use crate::io::{CrystalData, CrystalFile};
use crate::project::Project;
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};

use crate::mcp::groups::spelled_out;
use crate::mcp::groups::superspace::of_phase;
use crate::mcp::plot::{Canvas, Format, Shape};
use crate::mcp::reflections::{place, reflections};
use crate::mcp::stack::Paper;
use crate::mcp::{cif, magnetic};

/// Room for the words above and below.
const EDGE: f32 = 58.0;

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Shown {
    #[default]
    Observed,
    Calculated,
}

/// How a plane is seen.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct View {
    /// Degrees about the upright axis of the picture.
    #[serde(default)]
    pub turn: f64,
    /// Degrees about its level axis, after `turn`.
    #[serde(default)]
    pub tilt: f64,
}

/// A plane of the reciprocal lattice of a phase of the project, or of `plane.cell`.
#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskedPlane {
    #[serde(default)]
    pub plane: AskPlane,
    /// A phase of the project, whose cell, group and propagation vectors are taken where `plane`
    /// has none. Left out, the only one, unless `plane` has a cell or `file` one.
    pub phase: Option<String>,
    /// F² of the phase in this pattern as intensities, `observed` or `calculated`.
    pub shown: Option<Shown>,
    /// The pattern of `shown`, if the project has several.
    pub pattern: Option<String>,
    /// Or measured intensities of a crystal.
    pub file: Option<PathBuf>,
    /// How to read `file`.
    pub format: Option<CrystalFile>,
    /// Settings of the diffractometer, a line of ω χ φ or 2θ ω χ φ each, after `plane.angles`, with x y
    /// before them if `plane` has a `distance`.
    pub angles: Option<PathBuf>,
    #[serde(default)]
    pub view: View,
    /// A .png, .bmp, .svg, .eps or .ps file to write in the project folder or the export folder. Left out, the
    /// picture comes with the answer.
    pub path: Option<PathBuf>,
    /// Pixels, both ways.
    pub size: Option<u32>,
}

impl AskedPlane {
    /// Whether the project has to say what is not given.
    #[must_use]
    pub fn needs_phase(&self) -> bool {
        self.phase.is_some()
            || self.shown.is_some()
            || (self.plane.cell.is_none() && self.plane.ub.is_none() && self.file.is_none())
    }

    fn takes_phase(&mut self, phase: &Phase) {
        let plane = &mut self.plane;
        if plane.ub.is_none() && plane.cell.is_none() {
            plane.cell = Some(phase.cell());
        }
        if plane.waves.is_empty() {
            let magnetic = phase
                .magnetic
                .iter()
                .flat_map(|own| own.waves.iter().copied());
            let modulated = phase.modulated.iter().flat_map(|own| own.waves());
            plane.waves = magnetic
                .chain(modulated)
                .filter(|wave| *wave != [0.0; 3])
                .collect();
        }
    }

    /// `project` for a question about a phase.
    pub fn answer(&self, project: Option<&Project>) -> Result<ReciprocalPlane, String> {
        if self.shown.is_some() && self.file.is_some() {
            return Err("intensities are of a phase or of a file, not of both".into());
        }
        if self.format.is_some() && self.file.is_none() {
            return Err("a format is for a file".into());
        }
        if self.pattern.is_some() && self.shown.is_none() {
            return Err("a pattern is for the intensities shown of a phase".into());
        }
        let mut own = self.clone();
        let mut remarks = Vec::new();
        let mut list = Vec::new();
        let mut name = None;
        if self.needs_phase() {
            let project = project.ok_or("a cell or a project is needed")?;
            let phase = magnetic::phase(&project.snapshot(), self.phase.as_deref())?;
            own.takes_phase(&phase);
            if own.plane.group.is_none() {
                own.plane.group = Some(of_phase(&phase));
                name = Some(cif::space_group(&phase));
            }
            if let Some(shown) = self.shown {
                let pattern = self.pattern.as_deref();
                list = of_project(project, pattern, &phase.name, shown)?;
            }
        }
        if let Some(path) = &self.file {
            let format = self.format.as_ref().ok_or("the file needs its format")?;
            let data = CrystalData::read(path, format).map_err(|error| error.to_string())?;
            let plane = &mut own.plane;
            if plane.cell.is_none() && plane.ub.is_none() {
                plane.cell = data.cell;
            }
            plane.wavelength = plane.wavelength.or(data.wavelength);
            let left;
            (list, left) = of_file(&data, &plane.waves)?;
            if left > 0 {
                remarks.push(format!(
                    "{left} of the file are sums or of other domains, and left out"
                ));
            }
        }
        if let Some(path) = &self.angles {
            let text = crate::io::text(path);
            let text = text.map_err(|error| format!("{}: {error}", path.display()))?;
            own.plane.angles.extend(settings(&text)?);
        }
        if let Some(group) = &own.plane.group {
            let whole = spelled_out(group)?;
            if whole != *group {
                name = Some(group.clone());
                own.plane.group = Some(whole);
            }
        }
        let mut found = reciprocal_plane(&own.plane, &list).map_err(|error| error.to_string())?;
        if name.is_some() {
            found.group = name;
        }
        found.remarks.extend(remarks);
        Ok(found)
    }
}

fn of_project(
    project: &Project,
    pattern: Option<&str>,
    phase: &str,
    shown: Shown,
) -> Result<Vec<(Vector, f64)>, String> {
    let found = reflections(project, None, pattern, Some(phase))?;
    let list: Vec<_> = match found.merged {
        Some(merged) => {
            let own = merged?.into_iter().filter(|own| own.phase == phase);
            let value = |own: &crate::engine::Mean| match shown {
                Shown::Observed => own.observed,
                Shown::Calculated => own.calculated,
            };
            own.flat_map(|own| own.list)
                .map(|own| (place(&own), value(&own)))
                .collect()
        }
        None => {
            let own = found.list.iter().filter_map(|own| {
                let value = match shown {
                    Shown::Observed => own.squared_observed,
                    Shown::Calculated => own.squared_calculated,
                };
                Some((own.hkl, value?))
            });
            own.collect()
        }
    };
    match list.is_empty() {
        true => Err(format!("{phase} has no such intensities in this pattern")),
        false => Ok(list),
    }
}

/// With how many of the file have no place of their own.
fn of_file(data: &CrystalData, waves: &[Vector]) -> Result<(Vec<(Vector, f64)>, usize), String> {
    let waves = match data.waves.is_empty() {
        true => waves,
        false => &data.waves,
    };
    let mut list = Vec::new();
    for own in &data.measured {
        let [spot] = &own.spots[..] else { continue };
        if spot.domain > 0 {
            continue;
        }
        if spot.orders.len() > waves.len() && spot.orders.iter().any(|order| *order != 0) {
            return Err("the file has satellites; give their propagation vectors".into());
        }
        let mut hkl = spot.q;
        for (order, wave) in spot.orders.iter().zip(waves) {
            for i in 0..3 {
                hkl[i] += f64::from(*order) * wave[i];
            }
        }
        list.push((hkl, own.value));
    }
    let left = data.measured.len() - list.len();
    Ok((list, left))
}

/// ω χ φ or 2θ ω χ φ in each line; `#` and `!` begin a remark.
pub fn settings(text: &str) -> Result<Vec<Vec<f64>>, String> {
    let mut found = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.split(['#', '!']).next().unwrap_or_default();
        let parts = line.split(|c: char| c.is_whitespace() || c == ',');
        let parts: Vec<_> = parts.filter(|part| !part.is_empty()).collect();
        if parts.is_empty() {
            continue;
        }
        let own: Result<Vec<f64>, _> = parts.iter().map(|part| part.parse()).collect();
        match own {
            Ok(own) if (3..=6).contains(&own.len()) => found.push(own),
            _ => {
                return Err(format!(
                    "line {}: a setting is ω χ φ or 2θ ω χ φ, with x y before them on a detector",
                    i + 1
                ));
            }
        }
    }
    Ok(found)
}

/// Where the parts of a plane lie in a picture.
struct Drawn {
    middle: (f32, f32),
    /// Pixels to 1/Å.
    scale: f64,
    turn: (f64, f64),
    tilt: (f64, f64),
}

impl Drawn {
    fn new(plane: &ReciprocalPlane, view: &View, [width, height]: [f32; 2]) -> Self {
        let room = 0.5 * (width - 24.0).min(height - 2.0 * EDGE);
        Self {
            middle: (0.5 * width, 0.5 * height),
            scale: f64::from(room.max(10.0)) * plane.d_min,
            turn: view.turn.to_radians().sin_cos(),
            tilt: view.tilt.to_radians().sin_cos(),
        }
    }

    /// Pixels, and the height towards the viewer in 1/Å.
    fn at(&self, [x, y, z]: Vector) -> ((f32, f32), f64) {
        let (sin, cos) = self.turn;
        let (x, z) = (x * cos + z * sin, z * cos - x * sin);
        let (sin, cos) = self.tilt;
        let (y, z) = (y * cos - z * sin, y * sin + z * cos);
        let right = self.middle.0 + (x * self.scale) as f32;
        let down = self.middle.1 - (y * self.scale) as f32;
        ((right, down), z)
    }

    /// Between the nearest nodes, as far as they lie apart in the picture.
    fn spacing(&self, plane: &ReciprocalPlane) -> f32 {
        let size = |own: &Vector| own.iter().map(|part| part * part).sum::<f64>().sqrt();
        let least = plane
            .nodes
            .iter()
            .filter(|own| !own.satellite && own.at[2].abs() < 1.0e-9);
        let least = least.map(|own| size(&own.at)).fold(f64::INFINITY, f64::min);
        let least = match least.is_finite() {
            true => least,
            false => plane.axes.iter().map(size).fold(f64::INFINITY, f64::min),
        };
        (least * self.scale) as f32
    }
}

fn circle((x, y): (f32, f32), radius: f32) -> impl Iterator<Item = (f32, f32)> {
    let parts = if radius > 20.0 { 180 } else { 32 };
    (0..=parts).map(move |i| {
        let (sin, cos) = (i as f32 * std::f32::consts::TAU / parts as f32).sin_cos();
        (x + radius * cos, y + radius * sin)
    })
}

/// The lattice as dots, what the group forbids as crosses, intensities as discs whose area goes
/// with |F|, settings as rings.
pub fn shapes(
    plane: &ReciprocalPlane,
    view: &View,
    paper: &Paper,
    size: [f32; 2],
) -> Result<Vec<Shape>, String> {
    let mut canvas = Canvas::new((size[0].ceil() as u32, size[1].ceil() as u32))?;
    let drawn = Drawn::new(plane, view, size);
    let spacing = drawn.spacing(plane);
    let around = (drawn.scale / plane.d_min) as f32;
    canvas.line(circle(drawn.middle, around), paper.axis, 1.0);
    let largest = plane.intensities.iter().map(|own| own.intensity);
    let largest = largest.fold(0.0, f64::max);
    let widest = (0.42 * spacing).clamp(3.0, 18.0);
    let beyond = if largest > 0.0 { widest } else { 0.0 };
    let mut names = Vec::new();
    for (at, label) in plane.axes.iter().zip(["a*", "b*", "c*"]) {
        let ((x, y), _) = drawn.at(*at);
        let (right, down) = (x - drawn.middle.0, y - drawn.middle.1);
        if right.hypot(down) < 2.0 {
            continue;
        }
        canvas.line([drawn.middle, (x, y)], paper.muted, 1.5);
        let away = 1.0 + (14.0 + beyond) / right.hypot(down);
        let (x, y) = (drawn.middle.0 + right * away, drawn.middle.1 + down * away);
        names.push((label, x, y + 5.0));
    }

    let discs = plane.intensities.iter().filter(|own| own.intensity > 0.0);
    let mut discs: Vec<_> = discs
        .map(|own| (drawn.at(own.at), (own.intensity / largest).powf(0.25)))
        .collect();
    discs.sort_by(|a, b| a.0.1.total_cmp(&b.0.1));
    for ((at, _), share) in discs {
        let radius = (widest * share as f32).max(1.2);
        canvas.dots([at], paper.shade(share), radius);
    }

    let node = (0.06 * spacing).clamp(0.8, 2.5);
    let place = |own: &crate::crystal::Node| drawn.at(own.at).0;
    for own in plane.nodes.iter().filter(|own| own.absent) {
        let ((x, y), arm) = (place(own), node + 1.0);
        canvas.line([(x - arm, y - arm), (x + arm, y + arm)], paper.muted, 1.0);
        canvas.line([(x - arm, y + arm), (x + arm, y - arm)], paper.muted, 1.0);
    }
    let allowed = |satellite: bool| {
        let own = plane.nodes.iter();
        own.filter(move |own| !own.absent && own.satellite == satellite)
            .map(place)
    };
    canvas.dots(allowed(false), paper.ink, node);
    canvas.dots(allowed(true), paper.line, 0.7 * node);
    canvas.dots([drawn.middle], paper.ink, node + 1.5);
    for own in &plane.settings {
        let at = drawn.at(own.at).0;
        canvas.line(circle(at, (0.2 * spacing).clamp(3.0, 8.0)), paper.line, 1.5);
    }
    for (label, x, y) in names {
        canvas.text_middle(label, x, y, paper.ink);
    }
    let is_flat = plane.level.is_some() && *view == View::default();
    if is_flat {
        for own in plane
            .nodes
            .iter()
            .filter(|own| !own.absent && !own.satellite)
        {
            let text = indices(own.hkl);
            if canvas.width(&text) < 0.9 * spacing {
                let (x, y) = place(own);
                canvas.text_middle(&text, x, y + widest + 14.0, paper.muted);
            }
        }
    }

    let mut title = plane.name();
    if let Some(group) = &plane.group {
        title += &format!("; {group}");
    }
    canvas.text(&title, 12.0, 22.0, paper.ink);
    let mut legend = format!("to d = {:.3} Å; • node", plane.d_min);
    if plane.nodes.iter().any(|own| own.absent) {
        legend += "  × forbidden";
    }
    if !plane.settings.is_empty() {
        legend += "  ○ setting";
    }
    if !plane.intensities.is_empty() {
        legend += &format!("  largest intensity {largest:.4}");
    }
    canvas.text(&legend, 12.0, size[1] - 14.0, paper.muted);
    Ok(canvas.shapes)
}

/// What is nearest to a place in the picture.
#[must_use]
pub fn under(
    plane: &ReciprocalPlane,
    view: &View,
    size: [f32; 2],
    pointer: (f32, f32),
) -> Option<String> {
    let drawn = Drawn::new(plane, view, size);
    let far = |at: Vector| {
        let ((x, y), height) = drawn.at(at);
        ((x - pointer.0).hypot(y - pointer.1), -height)
    };
    let near = |own: &(f32, f64)| own.0 <= 9.0;
    let settings = plane.settings.iter().map(|own| {
        let text = format!("setting {}: {}", own.number, indices(own.hkl));
        (far(own.at), text)
    });
    let intensities = plane.intensities.iter().map(|own| {
        let text = format!("{}: intensity {:.4}", indices(own.hkl), own.intensity);
        (far(own.at), text)
    });
    let nodes = plane.nodes.iter().map(|own| {
        let what = match (own.absent, own.satellite) {
            (true, _) => ", forbidden",
            (_, true) => ", satellite",
            _ => "",
        };
        (far(own.at), format!("{}{what}", indices(own.hkl)))
    });
    let nearest = |all: &mut dyn Iterator<Item = ((f32, f64), String)>| {
        let own = all.filter(|(own, _)| near(own));
        own.min_by(|(a, _), (b, _)| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)))
            .map(|(_, text)| text)
    };
    let found = [
        nearest(&mut intensities.into_iter()).or_else(|| nearest(&mut nodes.into_iter())),
        nearest(&mut settings.into_iter()),
    ];
    let found: Vec<_> = found.into_iter().flatten().collect();
    (!found.is_empty()).then(|| found.join("; "))
}

pub fn picture(
    plane: &ReciprocalPlane,
    view: &View,
    size: Option<u32>,
    format: Format,
) -> Result<Vec<u8>, String> {
    let size = size.unwrap_or(900).clamp(300, 3000);
    let mut canvas = Canvas::new((size, size))?;
    canvas.shapes = shapes(plane, view, &Paper::LIGHT, [size as f32; 2])?;
    canvas.file(format)
}

/// The list as .txt, or the picture.
pub fn file(plane: &ReciprocalPlane, view: &View, path: &Path) -> Result<Vec<u8>, String> {
    match path.extension().is_some_and(|own| own == "txt") {
        true => Ok(plane.text().into_bytes()),
        false => picture(plane, view, None, Format::of(path)?),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plane() -> ReciprocalPlane {
        let asked = AskPlane {
            cell: Some([4.0, 4.0, 4.0, 90.0, 90.0, 90.0]),
            group: Some("F m -3 m".into()),
            d_min: Some(1.0),
            ..AskPlane::default()
        };
        reciprocal_plane(&asked, &[([2.0, 0.0, 0.0], 7.0)]).unwrap()
    }

    #[test]
    fn the_pointer_finds_what_is_drawn() {
        let own = plane();
        let size = [516.0, 516.0];
        // 200 pixels are 1/Å: half of it to 2 0 0, and a quarter to 1 0 0.
        let tell = |view: &View, x: f32, y: f32| under(&own, view, size, (x, y));
        let flat = View::default();
        assert_eq!(
            tell(&flat, 358.0, 258.0).unwrap(),
            "2 0 0: intensity 7.0000"
        );
        assert_eq!(tell(&flat, 258.0, 208.0).unwrap(), "0 1 0, forbidden");
        assert_eq!(tell(&flat, 283.0, 258.0), None);
        // Half a turn about the upright axis brings the other side.
        let behind = View {
            turn: 180.0,
            tilt: 0.0,
        };
        assert_eq!(tell(&behind, 208.0, 258.0).unwrap(), "1 0 0, forbidden");
        let lying = View {
            turn: 0.0,
            tilt: 90.0,
        };
        assert_eq!(tell(&lying, 258.0, 208.0), None);
    }

    #[test]
    fn a_picture_has_the_lattice_and_the_intensities() {
        let own = plane();
        let made = shapes(&own, &View::default(), &Paper::LIGHT, [600.0, 600.0]).unwrap();
        let texts = made.iter().filter_map(|own| match own {
            Shape::Text { text, .. } => Some(text.as_str()),
            _ => None,
        });
        let texts = texts.collect::<Vec<_>>().join("\n");
        for part in [
            "[0 0 1], l = 0",
            "a*",
            "× forbidden",
            "largest intensity 7.0",
        ] {
            assert!(texts.contains(part), "{part} in {texts}");
        }
        for format in [Format::Png, Format::Bmp, Format::Svg, Format::Ps] {
            assert!(
                !picture(&own, &View::default(), None, format)
                    .unwrap()
                    .is_empty()
            );
        }
    }

    #[test]
    fn a_list_of_settings() {
        let read = settings("# ω χ φ\n10, 20 30\n\n20 10 0 5 ! again\n").unwrap();
        assert_eq!(read, [vec![10.0, 20.0, 30.0], vec![20.0, 10.0, 0.0, 5.0]]);
        assert!(settings("1 2 3\n1 2").unwrap_err().starts_with("line 2"));
    }
}
