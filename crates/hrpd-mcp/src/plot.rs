use std::fmt::Write as _;
use std::path::Path;
use std::sync::Arc;

use ab_glyph::{Font, FontRef, PxScale, ScaleFont, point};
use tiny_skia::{
    Color, FillRule, LineCap, LineJoin, Mask, Paint, PathBuilder, Pixmap, PremultipliedColorU8,
    Rect, Stroke, Transform,
};

use hrpd_project::Project;
use hrpd_project::axis::{Across, Axis, Places, Ruler};
use hrpd_project::peaks::Smoothing;
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;

use crate::curves::{MarkRow, Scattering};
use crate::density::Cut;
use crate::peaks::Smooth;
use crate::postscript::postscript;
use crate::view::{
    FILE_ALONE, ONE_OF, curves, curves_at, excluded, job_status, mark_rows, of_file, of_job, one,
    overlay, reached, refines, shown,
};

const INK: [u8; 3] = [0x19, 0x19, 0x19];
const SECOND_INK: [u8; 3] = [0x66, 0x66, 0x66];
const GRID: [u8; 3] = [0xe7, 0xe7, 0xe7];
/// Behind what is left out of the fit.
const EXCLUDED: [u8; 3] = [0xe0, 0xe0, 0xe0];
const AXIS: [u8; 3] = [0xc2, 0xc2, 0xc2];
const OBSERVED: [u8; 3] = [0x25, 0x7d, 0xe0];
const CALCULATED: [u8; 3] = [0xf4, 0x72, 0x30];
const BACKGROUND: [u8; 3] = [0x00, 0xb8, 0x94];
const MAGNETIC: [u8; 3] = [0x6a, 0x4c, 0xe2];
/// Far from the other lines for every kind of colour vision; near the blue, which is dots.
const OTHER: [u8; 3] = MAGNETIC;

pub const TEXT: f32 = 15.0;
const LEFT: f32 = 110.0;
const RIGHT: f32 = 24.0;
const TOP: f32 = 72.0;
const BOTTOM: f32 = 52.0;
const DIFFERENCE: f32 = 130.0;
const MARK_ROW: f32 = 20.0;
const GAP: f32 = 14.0;
/// Above the difference, for its title.
const TITLE: f32 = 24.0;

/// What a picture shows; the curves are those inside the range. Of a list of intensities it is the
/// observed ones and the differences against the calculated ones.
#[derive(Debug)]
struct Figure<'a> {
    title: &'a str,
    range: [f64; 2],
    axis: Axis,
    ruler: Ruler,
    two_theta: &'a [f64],
    observed: &'a [f64],
    calculated: &'a [f64],
    background: &'a [f64],
    /// The observed ones after smoothing.
    smoothed: Option<&'a [f64]>,
    marks: &'a [MarkRow],
    /// Regions left out of the fit, apart from each other.
    excluded: &'a [[f64; 2]],
    /// Of another snapshot, drawn below that of this one.
    other: Option<Other<'a>>,
    /// Square roots of the intensities, which show weak peaks beside strong ones.
    square_root: bool,
    /// The lowest and highest intensity in the picture; chosen for the curves if left out.
    heights: Option<[f64; 2]>,
    width: u32,
    height: u32,
}

#[derive(Debug)]
struct Other<'a> {
    name: String,
    two_theta: &'a [f64],
    observed: &'a [f64],
    calculated: &'a [f64],
}

/// What is drawn, in the order of drawing. Every format is made of the same shapes.
#[derive(Clone, Debug)]
pub enum Shape {
    Line {
        points: Vec<(f32, f32)>,
        color: [u8; 3],
        width: f32,
    },
    Dots {
        points: Vec<(f32, f32)>,
        color: [u8; 3],
        radius: f32,
    },
    Bars {
        bars: Vec<Rect>,
        color: [u8; 3],
    },
    /// Faces side by side, without a seam between them.
    Faces(Vec<Face>),
    /// From its left end on the baseline.
    Text {
        text: String,
        at: (f32, f32),
        color: [u8; 3],
    },
    /// Of the shapes that follow, only what is inside is drawn.
    Clip(Option<Rect>),
}

#[derive(Clone, Copy, Debug)]
pub struct Face {
    pub corners: [(f32, f32); 4],
    pub color: [u8; 3],
}

pub(crate) struct Canvas<'a> {
    size: (u32, u32),
    font: FontRef<'a>,
    pub(crate) shapes: Vec<Shape>,
}

impl Canvas<'_> {
    pub(crate) fn new(size: (u32, u32)) -> Result<Self, String> {
        let font = FontRef::try_from_slice(epaint_default_fonts::HACK_REGULAR);
        Ok(Self {
            size,
            font: font.map_err(|error| error.to_string())?,
            shapes: Vec::new(),
        })
    }

    pub(crate) fn file(&self, format: Format) -> Result<Vec<u8>, String> {
        match format {
            Format::Png => encoded(&self.pixels()?, format),
            Format::Bmp => encoded(&self.pixels()?, format),
            Format::Svg => Ok(self.svg().into_bytes()),
            Format::Ps | Format::Eps => {
                let on_page = format == Format::Ps;
                Ok(postscript(self.size, &self.font, &self.shapes, on_page).into_bytes())
            }
            Format::Tikz => Ok(self.tikz().into_bytes()),
        }
    }

    pub(crate) fn line(
        &mut self,
        points: impl IntoIterator<Item = (f32, f32)>,
        color: [u8; 3],
        width: f32,
    ) {
        let points = points.into_iter().collect();
        self.shapes.push(Shape::Line {
            points,
            color,
            width,
        });
    }

    /// A line for each run of neighbouring points; `runs` are their lengths.
    fn runs(&mut self, mut points: &[(f32, f32)], runs: &[usize], color: [u8; 3], width: f32) {
        for length in runs {
            let (run, rest) = points.split_at(*length);
            self.line(run.iter().copied(), color, width);
            points = rest;
        }
    }

    pub(crate) fn dots(
        &mut self,
        points: impl IntoIterator<Item = (f32, f32)>,
        color: [u8; 3],
        radius: f32,
    ) {
        let points = points.into_iter().collect();
        self.shapes.push(Shape::Dots {
            points,
            color,
            radius,
        });
    }

    pub(crate) fn width(&self, text: &str) -> f32 {
        let font = self.font.as_scaled(PxScale::from(TEXT));
        text.chars().map(|c| font.h_advance(font.glyph_id(c))).sum()
    }

    /// `text` from `x`, on the baseline `y`.
    pub(crate) fn text(&mut self, text: &str, x: f32, y: f32, color: [u8; 3]) {
        self.shapes.push(Shape::Text {
            text: text.to_owned(),
            at: (x, y),
            color,
        });
    }

    pub(crate) fn text_middle(&mut self, text: &str, x: f32, y: f32, color: [u8; 3]) {
        self.text(text, x - 0.5 * self.width(text), y, color);
    }

    pub(crate) fn text_right(&mut self, text: &str, x: f32, y: f32, color: [u8; 3]) {
        self.text(text, x - self.width(text), y, color);
    }

    /// `text` cut to what fits in `room`.
    fn fitted(&self, text: &str, room: f32) -> String {
        if self.width(text) <= room {
            return text.to_owned();
        }
        let mut cut: String = text.to_owned();
        while cut.pop().is_some() && self.width(&cut) + self.width("…") > room {}
        cut + "…"
    }

    fn pixels(&self) -> Result<Pixmap, String> {
        let (width, height) = self.size;
        let mut pixels = Pixmap::new(width, height).ok_or("no picture of this size")?;
        pixels.fill(Color::WHITE);
        let at = Transform::identity();
        let mut mask = None;
        for shape in &self.shapes {
            let mut path = PathBuilder::new();
            match shape {
                Shape::Line {
                    points,
                    color,
                    width,
                } => {
                    for (index, (x, y)) in points.iter().enumerate() {
                        match index {
                            0 => path.move_to(*x, *y),
                            _ => path.line_to(*x, *y),
                        }
                    }
                    let stroke = Stroke {
                        width: *width,
                        line_cap: LineCap::Round,
                        line_join: LineJoin::Round,
                        ..Stroke::default()
                    };
                    if let Some(path) = path.finish() {
                        pixels.stroke_path(&path, &paint(*color), &stroke, at, mask.as_ref());
                    }
                    continue;
                }
                Shape::Dots { points, radius, .. } => {
                    for (x, y) in points {
                        path.push_circle(*x, *y, *radius);
                    }
                }
                Shape::Bars { bars, .. } => bars.iter().for_each(|bar| path.push_rect(*bar)),
                Shape::Faces(faces) => {
                    for face in faces {
                        let mut paint = paint(face.color);
                        paint.anti_alias = false;
                        if let Some(path) = quad(face.corners) {
                            let rule = FillRule::Winding;
                            pixels.fill_path(&path, &paint, rule, at, mask.as_ref());
                        }
                    }
                    continue;
                }
                Shape::Text {
                    text,
                    at: (x, y),
                    color,
                } => self.write(&mut pixels, text, (*x, *y), *color),
                Shape::Clip(inside) => {
                    mask = match inside {
                        None => None,
                        Some(inside) => {
                            let mut mask = Mask::new(width, height).ok_or("no picture")?;
                            let path = PathBuilder::from_rect(*inside);
                            mask.fill_path(&path, FillRule::Winding, true, at);
                            Some(mask)
                        }
                    }
                }
            }
            if let Shape::Dots { color, .. } | Shape::Bars { color, .. } = shape
                && let Some(path) = path.finish()
            {
                let rule = FillRule::Winding;
                pixels.fill_path(&path, &paint(*color), rule, at, mask.as_ref());
            }
        }
        Ok(pixels)
    }

    fn write(&self, pixels: &mut Pixmap, text: &str, (x, y): (f32, f32), color: [u8; 3]) {
        let scale = PxScale::from(TEXT);
        let mut pen = x;
        for c in text.chars() {
            let id = self.font.glyph_id(c);
            let glyph = id.with_scale_and_position(scale, point(pen, y));
            pen += self.font.as_scaled(scale).h_advance(id);
            let Some(outline) = self.font.outline_glyph(glyph) else {
                continue;
            };
            let bounds = outline.px_bounds();
            let (width, height) = (pixels.width(), pixels.height());
            let pixels = pixels.pixels_mut();
            outline.draw(|dx, dy, coverage| {
                let (px, py) = (bounds.min.x + dx as f32, bounds.min.y + dy as f32);
                if px < 0.0 || py < 0.0 || px >= width as f32 || py >= height as f32 {
                    return;
                }
                let pixel = &mut pixels[(py as u32 * width + px as u32) as usize];
                let cover = coverage.clamp(0.0, 1.0);
                let mix = |ink: u8, under: u8| {
                    (f32::from(ink) * cover + f32::from(under) * (1.0 - cover)).round() as u8
                };
                let mixed = PremultipliedColorU8::from_rgba(
                    mix(color[0], pixel.red()),
                    mix(color[1], pixel.green()),
                    mix(color[2], pixel.blue()),
                    255,
                );
                if let Some(mixed) = mixed {
                    *pixel = mixed;
                }
            });
        }
    }

    /// Text stays text, so that a drawing program can change it.
    fn svg(&self) -> String {
        let (width, height) = self.size;
        let mut out = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{height}\" \
             viewBox=\"0 0 {width} {height}\">\n\
             <rect width=\"{width}\" height=\"{height}\" fill=\"#ffffff\"/>\n"
        );
        let mut clips = 0;
        let mut clipped = false;
        for shape in &self.shapes {
            let _ = match shape {
                Shape::Line { points, .. } if points.is_empty() => Ok(()),
                Shape::Line {
                    points,
                    color,
                    width,
                } => {
                    let color = hex(*color);
                    let points: Vec<_> = points
                        .iter()
                        .map(|(x, y)| format!("{x:.2},{y:.2}"))
                        .collect();
                    writeln!(
                        out,
                        "<polyline fill=\"none\" stroke=\"{color}\" stroke-width=\"{width}\" \
                         stroke-linecap=\"round\" stroke-linejoin=\"round\" points=\"{}\"/>",
                        points.join(" ")
                    )
                }
                Shape::Dots {
                    points,
                    color,
                    radius,
                } => {
                    let _ = writeln!(out, "<g fill=\"{}\">", hex(*color));
                    for (x, y) in points {
                        let _ =
                            writeln!(out, "<circle cx=\"{x:.2}\" cy=\"{y:.2}\" r=\"{radius}\"/>");
                    }
                    writeln!(out, "</g>")
                }
                Shape::Bars { bars, color } => {
                    let _ = write!(out, "<path fill=\"{}\" d=\"", hex(*color));
                    for bar in bars {
                        let (x, y) = (bar.x(), bar.y());
                        let (width, height) = (bar.width(), bar.height());
                        let _ = write!(out, "M{x:.2} {y:.2}h{width:.2}v{height:.2}h-{width:.2}z");
                    }
                    writeln!(out, "\"/>")
                }
                Shape::Faces(faces) => {
                    // The lines of a face cover the seam to the next.
                    let _ = writeln!(out, "<g stroke-width=\"0.5\" stroke-linejoin=\"round\">");
                    for face in faces {
                        let [a, b, c, d] = face.corners;
                        let color = hex(face.color);
                        let _ = writeln!(
                            out,
                            "<path fill=\"{color}\" stroke=\"{color}\" d=\"M{:.1} {:.1}L{:.1} \
                             {:.1}L{:.1} {:.1}L{:.1} {:.1}z\"/>",
                            a.0, a.1, b.0, b.1, c.0, c.1, d.0, d.1
                        );
                    }
                    writeln!(out, "</g>")
                }
                Shape::Text {
                    text,
                    at: (x, y),
                    color,
                } => writeln!(
                    out,
                    "<text x=\"{x:.2}\" y=\"{y:.2}\" fill=\"{}\" font-size=\"{:.2}\" \
                     font-family=\"Hack, 'DejaVu Sans Mono', monospace\" textLength=\"{:.2}\" \
                     xml:space=\"preserve\">{}</text>",
                    hex(*color),
                    self.em(),
                    self.width(text),
                    escaped(text)
                ),
                Shape::Clip(inside) => {
                    if std::mem::replace(&mut clipped, inside.is_some()) {
                        out.push_str("</g>\n");
                    }
                    match inside {
                        None => Ok(()),
                        Some(inside) => {
                            clips += 1;
                            writeln!(
                                out,
                                "<clipPath id=\"inside{clips}\"><rect x=\"{:.2}\" y=\"{:.2}\" \
                                 width=\"{:.2}\" height=\"{:.2}\"/></clipPath>\n\
                                 <g clip-path=\"url(#inside{clips})\">",
                                inside.x(),
                                inside.y(),
                                inside.width(),
                                inside.height()
                            )
                        }
                    }
                }
            };
        }
        if clipped {
            out.push_str("</g>\n");
        }
        out.push_str("</svg>\n");
        out
    }

    fn tikz(&self) -> String {
        let (width, height) = self.size;
        let mut out = format!(
            "\\begin{{tikzpicture}}[x=1pt,y=-1pt,line cap=round,line join=round]\n\
             \\useasboundingbox (0,0) rectangle ({width},{height});\n"
        );
        let colored = |out: &mut String, [r, g, b]: [u8; 3]| {
            let _ = writeln!(out, "\\definecolor{{own}}{{RGB}}{{{r},{g},{b}}}");
        };
        let corners = |r: &Rect| {
            let (x, y) = (r.x(), r.y());
            let (right, low) = (x + r.width(), y + r.height());
            format!("({x:.2},{y:.2}) rectangle ({right:.2},{low:.2})")
        };
        let mut clipped = false;
        for shape in &self.shapes {
            match shape {
                Shape::Line {
                    points,
                    color,
                    width,
                } => {
                    if points.is_empty() {
                        continue;
                    }
                    colored(&mut out, *color);
                    let points: Vec<_> = (points.iter())
                        .map(|(x, y)| format!("({x:.2},{y:.2})"))
                        .collect();
                    let _ = writeln!(
                        out,
                        "\\draw[own,line width={width}pt] {};",
                        points.join("--\n")
                    );
                }
                Shape::Dots {
                    points,
                    color,
                    radius,
                } => {
                    colored(&mut out, *color);
                    for (x, y) in points {
                        let _ =
                            writeln!(out, "\\fill[own] ({x:.2},{y:.2}) circle[radius={radius}];");
                    }
                }
                Shape::Bars { bars, color } => {
                    colored(&mut out, *color);
                    for bar in bars {
                        let _ = writeln!(out, "\\fill[own] {};", corners(bar));
                    }
                }
                Shape::Faces(faces) => {
                    for face in faces {
                        colored(&mut out, face.color);
                        let points = face.corners.map(|(x, y)| format!("({x:.1},{y:.1})"));
                        let _ = writeln!(
                            out,
                            "\\filldraw[own,line width=0.5pt] {}--cycle;",
                            points.join("--")
                        );
                    }
                }
                Shape::Text {
                    text,
                    at: (x, y),
                    color,
                } => {
                    colored(&mut out, *color);
                    let _ = writeln!(
                        out,
                        "\\node[own,anchor=base west,inner sep=0pt] at ({x:.2},{y:.2}) \
                         {{\\resizebox{{{:.2}pt}}{{!}}{{\\ttfamily {}}}}};",
                        self.width(text),
                        crate::paper::in_latex(text)
                    );
                }
                Shape::Clip(inside) => {
                    if std::mem::replace(&mut clipped, inside.is_some()) {
                        out.push_str("\\end{scope}\n");
                    }
                    if let Some(inside) = inside {
                        let _ = writeln!(out, "\\begin{{scope}}\n\\clip {};", corners(inside));
                    }
                }
            }
        }
        if clipped {
            out.push_str("\\end{scope}\n");
        }
        out.push_str("\\end{tikzpicture}\n");
        out
    }

    /// The size of the letters as SVG counts it: [`TEXT`] is the height of a line.
    fn em(&self) -> f32 {
        let units = self.font.units_per_em().unwrap_or(1.0);
        TEXT * units / self.font.height_unscaled()
    }
}

fn quad([first, rest @ ..]: [(f32, f32); 4]) -> Option<tiny_skia::Path> {
    let mut path = PathBuilder::new();
    path.move_to(first.0, first.1);
    for (x, y) in rest {
        path.line_to(x, y);
    }
    path.close();
    path.finish()
}

fn paint(color: [u8; 3]) -> Paint<'static> {
    let mut paint = Paint::default();
    paint.set_color_rgba8(color[0], color[1], color[2], 255);
    paint
}

fn hex([r, g, b]: [u8; 3]) -> String {
    format!("#{r:02x}{g:02x}{b:02x}")
}

/// Letters that XML has a use for, and those that it cannot hold.
fn escaped(text: &str) -> String {
    let mut out = String::new();
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            c if c.is_control() => out.push(' '),
            c => out.push(c),
        }
    }
    out
}

/// Round numbers from `low` to `high`, at most `count` or so.
pub fn ticks(low: f64, high: f64, count: f64) -> (Vec<f64>, usize) {
    let rough = (high - low) / count.max(1.0);
    let power = 10f64.powf(rough.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0]
        .map(|factor| factor * power)
        .into_iter()
        .find(|step| *step >= rough)
        .unwrap_or(10.0 * power);
    let first = (low / step - 1e-9).ceil() as i64;
    let last = (high / step + 1e-9).floor() as i64;
    let decimals = (-(step * 1.000_001).log10().floor()).max(0.0) as usize;
    ((first..=last).map(|i| i as f64 * step).collect(), decimals)
}

pub fn number(value: f64, decimals: usize) -> String {
    if value.abs() >= 1e6 {
        return format!("{value:.2e}");
    }
    let value = if value == 0.0 { 0.0 } else { value };
    format!("{value:.decimals$}")
}

#[derive(Clone, Copy)]
pub(crate) struct Scale {
    pub(crate) values: [f64; 2],
    pub(crate) pixels: [f32; 2],
}

impl Scale {
    pub(crate) fn at(&self, value: f64) -> f32 {
        let [low, high] = self.values;
        let share = ((value - low) / (high - low)) as f32;
        self.pixels[0] + share * (self.pixels[1] - self.pixels[0])
    }
}

/// What is in the picture of a pattern.
#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Plot {
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// Lowest 2θ in degrees, time of flight in µs, energy in keV or number of a reflection.
    pub min: Option<f64>,
    /// Highest 2θ in degrees, time of flight in µs, energy in keV or number of a reflection.
    pub max: Option<f64>,
    /// What the curves are drawn over; `min` and `max` stay on the axis of the data.
    #[serde(default)]
    pub over: Over,
    /// Square roots of the intensities, to see weak peaks beside strong ones.
    #[serde(default)]
    pub square_root: bool,
    /// The lowest and the highest intensity in the picture, themselves and not their square roots;
    /// chosen for the curves if left out.
    pub intensities: Option<[f64; 2]>,
    /// The result of this refinement, also when it did not converge; while it runs, its latest
    /// step.
    pub job: Option<u64>,
    /// With `job`, that of a sequence: the number of one of its files, from 1, whose own data and
    /// refined values are drawn.
    pub file: Option<usize>,
    /// This snapshot. Without `job` and `revision` it is the current one.
    pub revision: Option<u64>,
    /// Also draws the calculated curve of this snapshot, and its difference from the data.
    pub against: Option<u64>,
    /// Also draws the observed intensities after smoothing.
    pub smoothing: Option<Smooth>,
    /// In pixels, 480 to 3000.
    pub width: Option<u32>,
    /// In pixels, 400 to 3000, to which the rows of the reflection marks are added.
    pub height: Option<u32>,
}

/// The quantity on the horizontal axis.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Over {
    /// That of the data: 2θ, time of flight or energy.
    #[default]
    Measured,
    /// The spacing d in Å, by the first wavelength or the calibration of the detector.
    D,
    /// Q = 2π/d in 1/Å.
    Q,
    /// s = 1/d in 1/Å.
    S,
}

impl From<Over> for Across {
    fn from(over: Over) -> Self {
        match over {
            Over::Measured => Self::Measured,
            Over::D => Self::D,
            Over::Q => Self::Q,
            Over::S => Self::S,
        }
    }
}

impl From<Across> for Over {
    fn from(across: Across) -> Self {
        match across {
            Across::Measured => Self::Measured,
            Across::D => Self::D,
            Across::Q => Self::Q,
            Across::S => Self::S,
        }
    }
}

#[derive(Debug)]
pub struct Picture {
    pub file: Vec<u8>,
    /// What it shows.
    pub words: String,
    pub revision: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Png,
    Bmp,
    Svg,
    /// A page to print.
    Ps,
    /// A drawing to put into a text.
    Eps,
    /// A `tikzpicture` for a LaTeX document.
    Tikz,
}

impl Format {
    /// By the ending of the name.
    pub fn of(path: &Path) -> Result<Self, String> {
        let ending = path.extension().map(|e| e.to_ascii_lowercase());
        match ending.as_ref().and_then(|ending| ending.to_str()) {
            Some("png") => Ok(Self::Png),
            Some("bmp") => Ok(Self::Bmp),
            Some("svg") => Ok(Self::Svg),
            Some("ps") => Ok(Self::Ps),
            Some("eps") => Ok(Self::Eps),
            _ => Err(format!(
                "{}: the name of a picture ends in .png, .bmp, .svg, .eps or .ps",
                path.display()
            )),
        }
    }
}

/// Of what is no drawing of lines: a picture in 3D or an image.
pub(crate) fn encoded(pixels: &Pixmap, format: Format) -> Result<Vec<u8>, String> {
    match format {
        Format::Png => pixels.encode_png().map_err(|error| error.to_string()),
        Format::Bmp => Ok(bitmap(pixels)),
        _ => Err("a picture made of pixels is written as .png or .bmp".into()),
    }
}

/// The picture that the graphics card made, in the format of the name.
pub fn converted(png: &[u8], path: &Path) -> Result<Vec<u8>, String> {
    let format = Format::of(path)?;
    if format == Format::Png {
        return Ok(png.to_vec());
    }
    let pixels = Pixmap::decode_png(png).map_err(|error| error.to_string())?;
    encoded(&pixels, format)
}

/// 24 bits for each pixel, the lowest row first, each filled up to four bytes; on white.
fn bitmap(pixels: &Pixmap) -> Vec<u8> {
    const HEAD: u32 = 54;
    let (width, height) = (pixels.width(), pixels.height());
    let row = (3 * width).next_multiple_of(4);
    let size = row * height;
    let mut out = Vec::with_capacity((HEAD + size) as usize);
    out.extend(b"BM");
    for own in [HEAD + size, 0, HEAD, 40, width, height] {
        out.extend(own.to_le_bytes());
    }
    out.extend([1, 0, 24, 0]);
    // 3780 pixels in a metre are 96 in an inch.
    for own in [0, size, 3780, 3780, 0, 0] {
        out.extend(own.to_le_bytes());
    }
    for line in pixels.pixels().chunks(width as usize).rev() {
        for own in line {
            let clear = 255 - own.alpha();
            out.extend([own.blue(), own.green(), own.red()].map(|own| own + clear));
        }
        out.resize(out.len() + (row - 3 * width) as usize, 0);
    }
    out
}

/// The one way to a picture, for the tools and for the window.
pub fn picture(project: &Project, asked: &Plot, format: Format) -> Result<Picture, String> {
    let (snapshot, params, all, title) = match (asked.job, asked.file, asked.revision) {
        (Some(_), _, Some(_)) => return Err(ONE_OF.into()),
        (None, Some(_), _) => return Err(FILE_ALONE.into()),
        (Some(id), None, None) if refines(project, id) => {
            let reached = reached(project)?;
            let curves = curves_at(&reached)?;
            let file = reached.file.map(|file| format!("file {file}, "));
            let (file, step) = (file.unwrap_or_default(), reached.step.iteration);
            let title = format!("job {id}, RUNNING, {file}step {step}");
            let params = reached.values.params.clone();
            (reached.values, params, curves, title)
        }
        (Some(id), file, None) => {
            let (found, title) = match file {
                None => (of_job(&job_status(project, id)?)?, format!("job {id}")),
                Some(file) => (
                    of_file(project, id, file)?,
                    format!("job {id}, file {file}"),
                ),
            };
            let title = match found.judged.converged {
                true => title,
                false => format!("{title}, NOT CONVERGED"),
            };
            (found.snapshot, found.params, found.curves, title)
        }
        (None, None, revision) => {
            let snapshot = shown(project, revision)?;
            let curves = curves(project, &snapshot)?;
            let title = format!("snapshot {}", snapshot.revision);
            let params = snapshot.params.clone();
            (Arc::clone(&snapshot), params, curves, title)
        }
    };
    let curves = one(all, asked.pattern.as_deref(), "pattern", |c| &c.pattern)?;
    // Reflections stand at their intensity, where a region of their numbers has no place.
    let excluded = match curves.axis {
        Axis::Number => Vec::new(),
        _ => excluded(&snapshot, &curves.pattern),
    };
    let measured = snapshot.measured(&curves.pattern);
    let measured = measured.filter(|_| !excluded.is_empty());
    let places = measured.map_or(&curves.two_theta, |data| &data.two_theta);
    let ends = [
        places.first().copied().unwrap_or_default(),
        places.last().copied().unwrap_or_default(),
    ];
    let range = [
        asked.min.unwrap_or(ends[0]).max(ends[0]),
        asked.max.unwrap_or(ends[1]).min(ends[1]),
    ];
    let start = curves.two_theta.partition_point(|t| *t < range[0]);
    let end = curves.two_theta.partition_point(|t| *t <= range[1]);
    if range[0] >= range[1] || end < start + 2 {
        return Err(format!(
            "fewer than two points in this range: the pattern goes from {}",
            curves.axis.range(ends)
        ));
    }
    if let Some([low, high]) = asked.intensities
        && !(low.is_finite() && high.is_finite() && low < high)
    {
        return Err(format!("intensities from {low} to {high}"));
    }
    let size = |asked: Option<u32>, least: u32, usual: u32| {
        let size = asked.unwrap_or(usual);
        match (least..=3000).contains(&size) {
            true => Ok(size),
            false => Err(format!("{size} pixels are not within {least} to 3000")),
        }
    };
    let (width, height) = (size(asked.width, 480, 1200)?, size(asked.height, 400, 760)?);
    let rows = mark_rows(&snapshot, &params, &curves.pattern, range)?;
    let title = match snapshot.experiment.patterns.len() {
        1 => title,
        _ => format!("{}, {title}", curves.pattern),
    };
    let beside = match asked.against {
        None => None,
        Some(revision) => Some((
            revision,
            self::curves(project, &*shown(project, Some(revision))?)?,
        )),
    };
    let other = match &beside {
        None => None,
        Some((revision, all)) => {
            let own = overlay(all, *revision, &curves.pattern, curves.axis)?;
            let start = own.two_theta.partition_point(|t| *t < range[0]);
            let end = own.two_theta.partition_point(|t| *t <= range[1]);
            if end < start + 2 {
                return Err(format!(
                    "snapshot {revision} has fewer than two points in this range"
                ));
            }
            Some(Other {
                name: format!("snapshot {revision}"),
                two_theta: &own.two_theta[start..end],
                observed: &own.observed[start..end],
                calculated: &own.calculated[start..end],
            })
        }
    };
    let title = match &other {
        None => title,
        Some(other) => format!("{title} against {}", other.name),
    };
    let smoothed = match asked.smoothing {
        None => None,
        Some(_) if curves.axis == Axis::Number => {
            return Err("a list of intensities is not smoothed".into());
        }
        Some(asked) => {
            let smoothed = Smoothing::from(asked).curve(&curves.two_theta, &curves.observed);
            Some(smoothed.map_err(|error| error.to_string())?)
        }
    };
    let ruler = match asked.over {
        Over::Measured => Ruler::default(),
        over => {
            let mut patterns = snapshot.experiment.patterns.iter();
            let own = patterns.find(|own| own.name == curves.pattern);
            let own = own.ok_or("no such pattern")?;
            let places = Places::of(&own.setup, &params, &curves.pattern)?;
            Ruler::new(over.into(), Some(Arc::new(places)))
        }
    };
    let drawn = match ruler.across() {
        Across::Measured => String::new(),
        across => format!(", drawn over {}", across.title(curves.axis)),
    };
    let figure = Figure {
        title: &title,
        range,
        axis: curves.axis,
        ruler,
        two_theta: &curves.two_theta[start..end],
        observed: &curves.observed[start..end],
        calculated: &curves.calculated[start..end],
        background: &curves.background[start..end],
        smoothed: smoothed.as_ref().map(|all| &all[start..end]),
        marks: &rows,
        excluded: &excluded,
        other,
        square_root: asked.square_root,
        heights: asked.intensities,
        width,
        height,
    };
    Ok(Picture {
        file: draw(&figure, format)?,
        words: format!(
            "{title}: {}, {} points{drawn}",
            curves.axis.named_range(range),
            end - start
        ),
        revision: snapshot.revision,
    })
}

/// The lengths of the lines through these points, which stop where data are left out.
fn runs(two_theta: &[f64]) -> Vec<usize> {
    let steps = two_theta.windows(2).map(|pair| pair[1] - pair[0]);
    let mut steps: Vec<f64> = steps.collect();
    let middle = two_theta.len() / 2 - 1;
    let usual = *steps.select_nth_unstable_by(middle, f64::total_cmp).1;
    let runs = two_theta.chunk_by(|a, b| b - a <= 10.0 * usual);
    runs.map(<[f64]>::len).collect()
}

/// The file of a figure.
fn draw(figure: &Figure, format: Format) -> Result<Vec<u8>, String> {
    canvas(figure)?.file(format)
}

/// The longer side of the picture of a plane.
const SIDE: f64 = 760.0;

/// The plane to scale, with its contour lines, one cell of its lattice and the atoms near it.
pub(crate) fn contours(cut: &Cut, format: Format) -> Result<Vec<u8>, String> {
    let own = &cut.section;
    let sides = own.sides();
    let scale = SIDE / sides[0].max(sides[1]);
    let [wide, high] = sides.map(|side| (side * scale) as f32);
    // Room for the words above a narrow plane.
    let width = (LEFT + wide + RIGHT).max(780.0);
    let height = TOP + high + BOTTOM;
    let mut canvas = Canvas::new((width.ceil() as u32, height.ceil() as u32))?;
    let bottom = TOP + high;
    let across = Scale {
        values: [own.corner[0], own.corner[0] + sides[0]],
        pixels: [LEFT, LEFT + wide],
    };
    let upward = Scale {
        values: [own.corner[1], own.corner[1] + sides[1]],
        pixels: [bottom, TOP],
    };
    let place = |[x, y]: [f64; 2]| (across.at(x), upward.at(y));

    let count = |pixels: f32| f64::from(pixels / 90.0).max(2.0);
    let (values, decimals) = ticks(across.values[0], across.values[1], count(wide));
    for value in values {
        let at = across.at(value);
        canvas.line([(at, bottom), (at, bottom + 5.0)], AXIS, 1.0);
        let label = number(value, decimals);
        let half = 0.5 * canvas.width(&label);
        canvas.text(&label, at - half, bottom + 20.0, SECOND_INK);
    }
    let (values, decimals) = ticks(upward.values[0], upward.values[1], count(high));
    for value in values {
        let at = upward.at(value);
        canvas.line([(LEFT - 5.0, at), (LEFT, at)], AXIS, 1.0);
        canvas.text_right(&number(value, decimals), LEFT - 9.0, at + 5.0, SECOND_INK);
    }
    let right = LEFT + wide;
    let frame = [
        (LEFT, TOP),
        (right, TOP),
        (right, bottom),
        (LEFT, bottom),
        (LEFT, TOP),
    ];
    canvas.line(frame, AXIS, 1.0);

    let area = Rect::from_ltrb(LEFT, TOP, right, bottom);
    canvas.shapes.push(Shape::Clip(area));
    canvas.line(own.outline().map(place), AXIS, 2.0);
    for (lines, color) in cut.lines.iter().zip([OBSERVED, CALCULATED]) {
        for line in lines {
            canvas.line(line.iter().copied().map(place), color, 1.2);
        }
    }
    canvas.shapes.push(Shape::Clip(None));
    canvas.dots(own.atoms.iter().map(|atom| place(atom.at)), INK, 3.0);
    for atom in &own.atoms {
        let (x, y) = place(atom.at);
        let label = atom.words();
        // At the right side there is no room behind the atom.
        let room = x + 6.0 + canvas.width(&label) < width;
        let x = match room {
            true => x + 6.0,
            false => x - 6.0 - canvas.width(&label),
        };
        canvas.text(&label, x, y - 5.0, INK);
    }

    let title = format!("{}, snapshot {}", cut.title, cut.revision);
    let mut pen = width - RIGHT;
    for (name, color) in [("below", CALCULATED), ("above", OBSERVED)] {
        pen -= canvas.width(name);
        canvas.text(name, pen, 24.0, SECOND_INK);
        canvas.line([(pen - 28.0, 19.0), (pen - 8.0, 19.0)], color, 2.0);
        pen -= 48.0;
    }
    let title = canvas.fitted(&title, pen - 16.0);
    canvas.text(&title, 16.0, 24.0, INK);
    let words = format!("{}; {}", cut.plane(), cut.summary());
    let words = canvas.fitted(&words, width - 32.0);
    canvas.text(&words, 16.0, 48.0, SECOND_INK);
    let [u, v, w] = own.axes[0];
    let label = format!("Å along [{u} {v} {w}]");
    let middle = 0.5 * (LEFT + right - canvas.width(&label));
    canvas.text(&label, middle, height - 12.0, SECOND_INK);
    canvas.file(format)
}

fn canvas(figure: &Figure) -> Result<Canvas<'static>, String> {
    if figure.two_theta.len() < 2 {
        return Err("fewer than two points in this range".into());
    }
    let root = |value: f64| match figure.square_root {
        true => value.signum() * value.abs().sqrt(),
        false => value,
    };
    let marks = MARK_ROW * figure.marks.len() as f32;
    let (width, height) = (figure.width as f32, figure.height as f32 + marks);
    let mut canvas = Canvas::new((figure.width, height as u32))?;

    let drawn = |at: f64| figure.ruler.drawn(at);
    // A pattern from zero on has no spacing at its start.
    let first = figure.two_theta.iter().map(|at| drawn(*at));
    let ends = figure.ruler.range(figure.range);
    let ends = match ends.iter().all(|end| end.is_finite()) {
        true => ends,
        false => {
            let finite = first.filter(|at| at.is_finite());
            finite.fold([f64::MAX, f64::MIN], |[low, high], at| {
                [low.min(at), high.max(at)]
            })
        }
    };
    let x = Scale {
        values: ends,
        pixels: [LEFT, width - RIGHT],
    };
    let bottom = height - BOTTOM;
    let difference_top = bottom - DIFFERENCE;
    let marks_top = difference_top - TITLE - marks;
    let is_list = figure.axis == Axis::Number;
    let places = |two_theta: &[f64], calculated: &[f64]| -> Vec<f64> {
        match is_list {
            true => calculated.iter().map(|v| root(*v)).collect(),
            false => two_theta.iter().map(|at| drawn(*at)).collect(),
        }
    };
    let own = places(figure.two_theta, figure.calculated);
    let other =
        (figure.other.as_ref()).map(|other| (other, places(other.two_theta, other.calculated)));
    let curves = figure.observed.iter().chain(figure.calculated);
    let curves = curves.chain(other.iter().flat_map(|(other, _)| other.calculated));
    let (mut low, mut high) = (f64::MAX, f64::MIN);
    for value in curves.chain(figure.background).map(|v| root(*v)) {
        (low, high) = (low.min(value), high.max(value));
    }
    if !(low.is_finite() && high.is_finite()) {
        return Err("the curves hold values that are not numbers".into());
    }
    // Zero is in the picture when it is near, so that heights can be compared.
    if low > 0.0 && low < 0.5 * high {
        low = 0.0;
    }
    let spread = (high - low).max(1e-9 * high.abs()).max(1e-9);
    let y = Scale {
        values: match figure.heights {
            Some(heights) => heights.map(root),
            None => [low - 0.02 * spread, high + 0.04 * spread],
        },
        pixels: [marks_top - GAP, TOP],
    };
    let x = match is_list {
        true => {
            let all = own
                .iter()
                .chain(other.iter().flat_map(|(_, places)| places));
            let ends = all.fold([f64::MAX, f64::MIN], |[low, high], v| {
                [low.min(*v), high.max(*v)]
            });
            let margin = (0.02 * (ends[1] - ends[0]))
                .max(1e-9 * ends[1].abs())
                .max(1e-9);
            let from = if ends[0] < 0.5 * ends[1] {
                0.0_f64.min(ends[0])
            } else {
                ends[0]
            };
            Scale {
                values: [from - margin, ends[1] + margin],
                ..x
            }
        }
        false => x,
    };
    let distance = |observed: &[f64], calculated: &[f64]| -> Vec<f64> {
        let pairs = observed.iter().zip(calculated);
        pairs.map(|(o, c)| o - c).collect()
    };
    let differences = distance(figure.observed, figure.calculated);
    let others = other.map(|(other, places)| {
        let differences = distance(other.observed, other.calculated);
        (other, places, differences)
    });
    let all = differences.iter();
    let all = all.chain(others.iter().flat_map(|(_, _, differences)| differences));
    let largest = all.fold(1e-9_f64, |a, b| a.max(b.abs()));
    let difference = Scale {
        values: [-1.08 * largest, 1.08 * largest],
        pixels: [bottom, difference_top],
    };

    let [first, last] = x.values;
    let seen = figure
        .excluded
        .iter()
        .map(|region| figure.ruler.range(*region));
    let seen = seen.filter(|[low, high]| *low <= last && *high >= first);
    let shades: Vec<Rect> = seen
        .flat_map(|[low, high]| {
            let (from, to) = (x.at(low.max(first)), x.at(high.min(last)));
            // One excluded point has no width.
            let wider = ((2.0 - (to - from)) / 2.0).max(0.0);
            let parts = [(TOP, marks_top + marks), (difference_top, bottom)];
            parts.map(|(top, end)| Rect::from_ltrb(from - wider, top, to + wider, end))
        })
        .flatten()
        .collect();
    let shaded = !shades.is_empty();
    if shaded {
        canvas.shapes.push(Shape::Bars {
            bars: shades,
            color: EXCLUDED,
        });
    }

    let (across, decimals) = ticks(x.values[0], x.values[1], f64::from(width) / 110.0);
    for value in &across {
        let at = x.at(*value);
        canvas.line([(at, TOP), (at, y.pixels[0])], GRID, 1.0);
        canvas.line([(at, difference_top), (at, bottom)], GRID, 1.0);
        let label = number(*value, decimals);
        let half = 0.5 * canvas.width(&label);
        canvas.text(&label, at - half, bottom + 20.0, SECOND_INK);
    }
    for (scale, count) in [
        (y, ((y.pixels[0] - TOP) / 60.0).max(3.0)),
        (difference, 5.0),
    ] {
        let (up, decimals) = ticks(scale.values[0], scale.values[1], f64::from(count));
        for value in up {
            let at = scale.at(value);
            canvas.line([(LEFT, at), (width - RIGHT, at)], GRID, 1.0);
            canvas.text_right(&number(value, decimals), LEFT - 8.0, at + 5.0, SECOND_INK);
        }
    }
    for scale in [y, difference] {
        let floor = scale.pixels[0];
        canvas.line([(LEFT, floor), (width - RIGHT, floor)], AXIS, 1.0);
    }

    let at = |places: &[f64], scale: Scale, values: Vec<f64>| -> Vec<(f32, f32)> {
        let pairs = places.iter().zip(values);
        pairs.map(|(t, v)| (x.at(*t), scale.at(v))).collect()
    };
    let points = |scale: Scale, values: Vec<f64>| at(&own, scale, values);
    let runs = runs(figure.two_theta);
    if figure.heights.is_some() {
        let area = Rect::from_ltrb(LEFT, TOP, width - RIGHT, y.pixels[0]);
        canvas.shapes.push(Shape::Clip(area));
    }
    let rooted = |values: &[f64]| values.iter().map(|v| root(*v)).collect::<Vec<_>>();
    if !is_list {
        let background = points(y, rooted(figure.background));
        canvas.runs(&background, &runs, BACKGROUND, 2.0);
    }
    let observed = points(y, rooted(figure.observed));
    if let (false, Some((other, places, _))) = (is_list, &others) {
        let calculated = at(places, y, rooted(other.calculated));
        canvas.runs(&calculated, &self::runs(other.two_theta), OTHER, 1.5);
    }
    if is_list {
        let ends = [x.values[0].max(y.values[0]), x.values[1].min(y.values[1])];
        canvas.line(ends.map(|v| (x.at(v), y.at(v))), CALCULATED, 1.5);
        if let Some((other, places, _)) = &others {
            canvas.dots(at(places, y, rooted(other.observed)), OTHER, 2.5);
        }
        canvas.dots(observed, OBSERVED, 2.5);
    } else {
        canvas.dots(observed, OBSERVED, 2.0);
        let calculated = points(y, rooted(figure.calculated));
        canvas.runs(&calculated, &runs, CALCULATED, 1.5);
        if let Some(smoothed) = figure.smoothed {
            canvas.runs(&points(y, rooted(smoothed)), &runs, INK, 1.2);
        }
    }
    if figure.heights.is_some() {
        canvas.shapes.push(Shape::Clip(None));
    }
    let zero = difference.at(0.0);
    canvas.line([(LEFT, zero), (width - RIGHT, zero)], AXIS, 1.0);
    let beside = others.map(|(other, places, differences)| {
        let name = other.name.clone();
        let points = at(&places, difference, differences);
        match is_list {
            true => canvas.dots(points, OTHER, 2.0),
            false => canvas.runs(&points, &self::runs(other.two_theta), OTHER, 1.2),
        }
        name
    });
    match is_list {
        true => canvas.dots(points(difference, differences), INK, 2.0),
        false => canvas.runs(&points(difference, differences), &runs, INK, 1.2),
    }

    for (row, shown) in figure.marks.iter().enumerate() {
        let top = marks_top + MARK_ROW * row as f32;
        let ending = shown.scattering.ending();
        let room = LEFT - 16.0 - canvas.width(ending);
        let label = canvas.fitted(&shown.phase, room) + ending;
        canvas.text_right(&label, LEFT - 8.0, top + 14.0, SECOND_INK);
        let color = match shown.scattering {
            Scattering::Nuclear => SECOND_INK,
            Scattering::Magnetic | Scattering::Satellites => MAGNETIC,
        };
        let bars = shown.marks.iter().filter_map(|mark| {
            Rect::from_xywh(
                x.at(drawn(mark.two_theta)) - 0.75,
                top + 3.0,
                1.5,
                MARK_ROW - 6.0,
            )
        });
        let bars = bars.collect();
        canvas.shapes.push(Shape::Bars { bars, color });
    }

    let title = canvas.fitted(figure.title, width - 32.0);
    canvas.text(&title, 16.0, 24.0, INK);
    let quantity = match figure.square_root {
        true => "√intensity",
        false => "Intensity",
    };
    canvas.text(quantity, 16.0, 52.0, SECOND_INK);
    canvas.text(
        "Observed - calculated",
        16.0,
        difference_top - 8.0,
        SECOND_INK,
    );
    let mut pen = width - RIGHT;
    let named = beside.iter().map(|name| (&**name, OTHER));
    let shaded = shaded.then_some(("excluded", EXCLUDED));
    let smoothed = figure.smoothed.map(|_| ("smoothed", INK));
    for (name, color) in named.chain(shaded).chain(smoothed).chain([
        ("background", BACKGROUND),
        ("calculated", CALCULATED),
        ("observed", OBSERVED),
    ]) {
        let name = match (is_list, name) {
            (true, "background") => continue,
            (true, "calculated") => "observed = calculated",
            _ => name,
        };
        pen -= canvas.width(name);
        canvas.text(name, pen, 52.0, SECOND_INK);
        pen -= 8.0;
        match name {
            _ if name == "observed" || is_list && color == OTHER => {
                canvas.dots([(pen - 10.0, 47.0)], color, 4.0)
            }
            "excluded" => canvas.line([(pen - 14.0, 47.0), (pen - 6.0, 47.0)], color, 12.0),
            _ => canvas.line([(pen - 20.0, 47.0), (pen, 47.0)], color, 2.0),
        }
        pen -= 40.0;
    }
    let label = match (is_list, figure.square_root) {
        (true, true) => "√(calculated intensity)",
        (true, false) => "calculated intensity",
        _ => figure.ruler.across().title(figure.axis),
    };
    let middle = 0.5 * (LEFT + width - RIGHT - canvas.width(label));
    canvas.text(label, middle, height - 12.0, SECOND_INK);
    Ok(canvas)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curves::{Added, Mark};

    #[test]
    fn magnetic_marks_have_a_colour_of_their_own() {
        let row = |scattering, two_theta| MarkRow {
            phase: "a phase with a long name".into(),
            scattering,
            marks: vec![Mark {
                two_theta,
                hkl: [1, 0, 0],
                added: Added::Nothing,
                d: 1.0,
            }],
        };
        let marks = [
            row(Scattering::Nuclear, 20.0),
            row(Scattering::Magnetic, 40.0),
        ];
        let count = |marks: &[MarkRow]| {
            let figure = Figure {
                title: "",
                range: [10.0, 50.0],
                axis: Axis::Angle,
                ruler: Ruler::default(),
                two_theta: &[10.0, 50.0],
                observed: &[1.0, 2.0],
                calculated: &[1.0, 2.0],
                background: &[0.0, 0.0],
                smoothed: None,
                marks,
                excluded: &[],
                other: None,
                square_root: false,
                heights: None,
                width: 640,
                height: 480,
            };
            let png = draw(&figure, Format::Png);
            let picture = Pixmap::decode_png(&png.unwrap()).unwrap();
            let [r, g, b] = MAGNETIC;
            let magnetic = |p: &&PremultipliedColorU8| [p.red(), p.green(), p.blue()] == [r, g, b];
            picture.pixels().iter().filter(magnetic).count()
        };
        assert_eq!(count(&marks[..1]), 0);
        assert!(count(&marks) >= MARK_ROW as usize - 6);
    }

    fn drawn() -> Canvas<'static> {
        let mut canvas = Canvas::new((101, 60)).unwrap();
        canvas.line([(0.0, 10.0), (101.0, 10.0)], CALCULATED, 2.0);
        canvas
            .shapes
            .push(Shape::Clip(Rect::from_ltrb(0.0, 0.0, 50.0, 60.0)));
        canvas.dots([(20.0, 40.0)], OBSERVED, 2.5);
        canvas.shapes.push(Shape::Clip(None));
        canvas.text("θθ Å", 5.0, 50.0, INK);
        canvas
    }

    #[test]
    fn a_bitmap_holds_the_pixels_of_the_png() {
        let canvas = drawn();
        let png = canvas.file(Format::Png).unwrap();
        let pixels = Pixmap::decode_png(&png).unwrap();
        let file = canvas.file(Format::Bmp).unwrap();
        let word = |at: usize| u32::from_le_bytes(file[at..at + 4].try_into().unwrap());
        assert_eq!(&file[..2], b"BM");
        assert_eq!(
            [word(2) as usize, word(18) as usize, word(22) as usize],
            [file.len(), 101, 60]
        );
        // 303 bytes and one to fill up.
        assert_eq!(file.len(), 54 + 304 * 60);
        for (x, y) in [(3, 10), (20, 40), (100, 0), (100, 59), (9, 47)] {
            let at = 54 + 304 * (59 - y) + 3 * x;
            let own = pixels.pixel(x as u32, y as u32).unwrap();
            assert_eq!(file[at..at + 3], [own.blue(), own.green(), own.red()]);
        }
        let named = |name: &str| converted(&png, Path::new(name));
        assert_eq!(named("a.BMP").unwrap(), file);
        assert!(named("a.eps").unwrap_err().contains(".png or .bmp"));
    }

    #[test]
    fn postscript_counts_from_below() {
        let text = |format| String::from_utf8(drawn().file(format).unwrap()).unwrap();
        let eps = text(Format::Eps);
        assert!(eps.starts_with("%!PS-Adobe-3.0 EPSF-3.0\n%%BoundingBox: 0 0 101 60\n"));
        for part in [
            "0.957 0.447 0.188 c 2 setlinewidth\nnewpath\n0.00 50.00 m\n101.00 50.00 l\nstroke\n",
            "gsave 0.00 0.00 50.00 60.00 rectclip\n",
            "20.00 20.00 2.5 o\ngrestore\n",
            "gsave 5.00 10.00 translate g",
        ] {
            assert!(eps.contains(part), "{part}");
        }
        assert!(eps.is_ascii());
        // One of each letter, and the gap has nothing to draw.
        assert_eq!(eps.matches("\n/g").count(), 2);
        let page = text(Format::Ps);
        assert!(page.starts_with("%!PS-Adobe-3.0\n%%BoundingBox: 0 0 595 842\n"));
        assert!(
            page.contains("%%Orientation: Landscape") && page.contains("90 rotate\n7.62376 dup")
        );
        for text in [eps, page] {
            let words = |own: &str| text.split_whitespace().filter(|w| *w == own).count();
            assert_eq!(words("gsave"), words("grestore"));
        }
    }

    #[test]
    fn a_long_line_is_cut_for_old_printers() {
        let mut canvas = Canvas::new((100, 100)).unwrap();
        canvas.line((0..2001).map(|i| (i as f32 / 20.0, 5.0)), INK, 1.0);
        let text = String::from_utf8(canvas.file(Format::Eps).unwrap()).unwrap();
        assert_eq!(text.matches("stroke\n").count(), 2);
        // The second begins where the first ends.
        assert!(text.contains("50.00 95.00 l\nstroke\nnewpath\n50.00 95.00 m\n"));
    }
}
