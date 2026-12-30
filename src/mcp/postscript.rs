use std::collections::BTreeMap;
use std::fmt::Write as _;

use ab_glyph::{Font, FontRef, GlyphId, OutlineCurve, Point, PxScale, ScaleFont};

use crate::mcp::plot::{Shape, TEXT};

/// A4 upright, in points.
const PAGE: [f32; 2] = [595.0, 842.0];
const MARGIN: f32 = 36.0;
/// Old printers refuse a path of more than 1500 points.
const PATH: usize = 1000;

/// The shapes as PostScript: a drawing of its own size to put into a text, or `on_page` to print.
/// Letters are outlines, as no printer has a Greek one in its own upright type.
pub(crate) fn postscript(
    size: (u32, u32),
    font: &FontRef<'_>,
    shapes: &[Shape],
    on_page: bool,
) -> String {
    let (width, height) = (size.0 as f32, size.1 as f32);
    let lying = on_page && width > height;
    let mut out = match on_page {
        true => String::from("%!PS-Adobe-3.0\n"),
        false => String::from("%!PS-Adobe-3.0 EPSF-3.0\n"),
    };
    let _ = match on_page {
        true => writeln!(
            out,
            "%%BoundingBox: 0 0 {} {}\n%%Orientation: {}",
            PAGE[0],
            PAGE[1],
            if lying { "Landscape" } else { "Portrait" }
        ),
        false => writeln!(out, "%%BoundingBox: 0 0 {width} {height}"),
    };
    out.push_str("%%LanguageLevel: 2\n%%Pages: 1\n%%EndComments\n%%BeginProlog\n");
    if !on_page {
        out.push_str("40 dict begin\n");
    }
    out.push_str(
        "/c {setrgbcolor} bind def\n/m {moveto} bind def\n/l {lineto} bind def\n\
         /o {newpath 0 360 arc closepath fill} bind def\n",
    );
    let letters = letters(font, shapes);
    for (id, name) in &letters {
        let _ = writeln!(out, "/{name} {{{}}} bind def", outline(font, *id));
    }
    out.push_str("%%EndProlog\n%%Page: 1 1\ngsave\n");
    if on_page {
        let room = PAGE.map(|edge| edge - 2.0 * MARGIN);
        let (across, up) = if lying {
            (room[1], room[0])
        } else {
            (room[0], room[1])
        };
        let scale = (across / width).min(up / height);
        let _ = writeln!(out, "{} {} translate", 0.5 * PAGE[0], 0.5 * PAGE[1]);
        if lying {
            out.push_str("90 rotate\n");
        }
        let _ = writeln!(
            out,
            "{scale:.5} dup scale {} {} translate",
            -0.5 * width,
            -0.5 * height
        );
    }
    out.push_str("1 setlinecap 1 setlinejoin\n");

    let paint = |[r, g, b]: [u8; 3]| {
        let part = |own: u8| f32::from(own) / 255.0;
        format!("{:.3} {:.3} {:.3} c", part(r), part(g), part(b))
    };
    let mut clipped = false;
    for shape in shapes {
        match shape {
            Shape::Line {
                points,
                color,
                width,
            } => {
                let _ = writeln!(out, "{} {width} setlinewidth", paint(*color));
                let last = points.len().saturating_sub(1);
                for start in (0..last).step_by(PATH) {
                    out.push_str("newpath\n");
                    for (index, (x, y)) in
                        points[start..=(start + PATH).min(last)].iter().enumerate()
                    {
                        let to = if index == 0 { 'm' } else { 'l' };
                        let _ = writeln!(out, "{x:.2} {:.2} {to}", height - y);
                    }
                    out.push_str("stroke\n");
                }
            }
            Shape::Dots {
                points,
                color,
                radius,
            } => {
                let _ = writeln!(out, "{}", paint(*color));
                for (x, y) in points {
                    let _ = writeln!(out, "{x:.2} {:.2} {radius} o", height - y);
                }
            }
            Shape::Bars { bars, color } => {
                let _ = writeln!(out, "{}", paint(*color));
                for bar in bars {
                    let _ = writeln!(
                        out,
                        "{:.2} {:.2} {:.2} {:.2} rectfill",
                        bar.x(),
                        height - bar.bottom(),
                        bar.width(),
                        bar.height()
                    );
                }
            }
            Shape::Faces(faces) => {
                out.push_str("0.5 setlinewidth\n");
                for face in faces {
                    let _ = write!(out, "{} newpath", paint(face.color));
                    for (index, (x, y)) in face.corners.iter().enumerate() {
                        let to = if index == 0 { 'm' } else { 'l' };
                        let _ = write!(out, " {x:.1} {:.1} {to}", height - y);
                    }
                    // The lines of a face cover the seam to the next.
                    out.push_str(" closepath gsave fill grestore stroke\n");
                }
            }
            Shape::Text {
                text,
                at: (x, y),
                color,
            } => {
                let scaled = font.as_scaled(PxScale::from(TEXT));
                let _ = writeln!(out, "{}", paint(*color));
                let mut pen = *x;
                for id in text.chars().map(|c| font.glyph_id(c)) {
                    if let Some(name) = letters.get(&id) {
                        let _ = writeln!(
                            out,
                            "gsave {pen:.2} {:.2} translate {name} grestore",
                            height - y
                        );
                    }
                    pen += scaled.h_advance(id);
                }
            }
            Shape::Clip(inside) => {
                if std::mem::replace(&mut clipped, inside.is_some()) {
                    out.push_str("grestore\n");
                }
                if let Some(inside) = inside {
                    let _ = writeln!(
                        out,
                        "gsave {:.2} {:.2} {:.2} {:.2} rectclip",
                        inside.x(),
                        height - inside.bottom(),
                        inside.width(),
                        inside.height()
                    );
                }
            }
        }
    }
    if clipped {
        out.push_str("grestore\n");
    }
    out.push_str("grestore\nshowpage\n%%Trailer\n");
    if !on_page {
        out.push_str("end\n");
    }
    out.push_str("%%EOF\n");
    out
}

/// Those with something to draw, by the name of their procedure.
fn letters(font: &FontRef<'_>, shapes: &[Shape]) -> BTreeMap<GlyphId, String> {
    let texts = shapes.iter().filter_map(|shape| match shape {
        Shape::Text { text, .. } => Some(text),
        _ => None,
    });
    let ids = texts.flat_map(|text| text.chars().map(|c| font.glyph_id(c)));
    ids.filter(|id| font.outline(*id).is_some())
        .map(|id| (id, format!("g{}", id.0)))
        .collect()
}

fn outline(font: &FontRef<'_>, id: GlyphId) -> String {
    let mut out = String::from("newpath");
    let scale = TEXT / font.height_unscaled();
    let mut line = |points: &[Point], what: &str| {
        for own in points {
            let _ = write!(out, " {:.3} {:.3}", own.x * scale, own.y * scale);
        }
        let _ = write!(out, " {what}");
    };
    let mut pen = None;
    for curve in font.outline(id).into_iter().flat_map(|own| own.curves) {
        let (OutlineCurve::Line(from, _)
        | OutlineCurve::Quad(from, ..)
        | OutlineCurve::Cubic(from, ..)) = curve;
        if pen != Some(from) {
            line(&[from], "m");
        }
        pen = Some(match curve {
            OutlineCurve::Line(_, to) => {
                line(&[to], "l");
                to
            }
            OutlineCurve::Quad(from, by, to) => {
                let near = |end: Point| {
                    let part = |end: f32, by: f32| (end + 2.0 * by) / 3.0;
                    ab_glyph::point(part(end.x, by.x), part(end.y, by.y))
                };
                line(&[near(from), near(to), to], "curveto");
                to
            }
            OutlineCurve::Cubic(_, first, second, to) => {
                line(&[first, second, to], "curveto");
                to
            }
        });
    }
    out + " fill"
}
