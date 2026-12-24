use egui::{
    Align2, Button, CollapsingHeader, ComboBox, FontId, Grid, Rect, Sense, Stroke, StrokeKind,
    TextEdit, Ui, vec2,
};
use hrpd_engine::MapKind;
use hrpd_mcp::density::{AskedSection, Cut, Drawn};
use hrpd_mcp::plot::{number, ticks};
use hrpd_mcp::view::parse_list;

use super::desk::{Desk, colored, name};
use crate::cells;
use crate::session::{Action, Subject};

/// The tallest that the drawing of a plane becomes (points).
const TALLEST: f64 = 460.0;
/// What is around it, for the numbers.
const LEFT: f32 = 40.0;
const RIGHT: f32 = 12.0;
const TOP: f32 = 16.0;
const BOTTOM: f32 = 38.0;

/// The maps of the phases, and planes through them.
pub struct Maps {
    kind: MapKind,
    /// The number of the phase among those of all patterns.
    of: usize,
    /// Indices, height and distance of the contour lines, as they are typed.
    typed: [String; 3],
}

fn text(kind: MapKind) -> &'static str {
    match kind {
        MapKind::Difference => "Fo − Fc",
        MapKind::Observed => "Fo",
        MapKind::Calculated => "Fc",
        MapKind::Double => "2Fo − Fc",
        MapKind::Patterson => "Patterson, Fo²",
        MapKind::PattersonCalculated => "Patterson, Fc²",
    }
}

impl Default for Maps {
    fn default() -> Self {
        Self {
            kind: MapKind::default(),
            of: 0,
            typed: ["0 0 1", "0", ""].map(String::from),
        }
    }
}

impl Maps {
    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        CollapsingHeader::new("Density").show(ui, |ui| {
            self.choice(ui, desk);
            let place = desk.session.place();
            let Some(drawn) = &place.density else {
                return;
            };
            let revision = desk.view.snapshot.revision;
            let text = format!("{}, snapshot {}", drawn.title(), drawn.revision);
            ui.label(colored(text, desk.colors.muted));
            if drawn.revision != revision {
                let text = format!("⚠ the project has changed since: it is at {revision}");
                ui.label(colored(text, desk.colors.warning));
            }
            ui.label(colored(drawn.summary(), desk.colors.muted));
            self.section(ui, desk);
            if let Some(cut) = &place.section {
                Self::plane(ui, desk, cut);
            }
            peaks(ui, desk, drawn);
        });
    }

    fn choice(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let snapshot = &desk.view.snapshot;
        let members = snapshot.experiment.patterns.iter();
        let all: Vec<[&str; 2]> = members
            .flat_map(|member| {
                let phases = member.setup.phases.iter();
                phases.map(|phase| [&*member.name, &*phase.name])
            })
            .collect();
        self.of = self.of.min(all.len().saturating_sub(1));
        let Some(&[pattern, phase]) = all.get(self.of) else {
            return;
        };
        ui.horizontal_wrapped(|ui| {
            let combo = ComboBox::from_id_salt("map").selected_text(text(self.kind));
            let response = combo.show_ui(ui, |ui| {
                for each in MapKind::ALL {
                    ui.selectable_value(&mut self.kind, each, text(each));
                }
            });
            name(ui.ctx(), response.response.id, "kind of map");
            if all.len() > 1 {
                let words = |[pattern, phase]: [&str; 2]| format!("{phase} in {pattern}");
                let chosen = words([pattern, phase]);
                let combo = ComboBox::from_id_salt("map of").selected_text(chosen);
                let response = combo.show_ui(ui, |ui| {
                    for (i, each) in all.iter().enumerate() {
                        ui.selectable_value(&mut self.of, i, words(*each));
                    }
                });
                name(ui.ctx(), response.response.id, "phase of the map");
            }
            if ui.button("Calculate map").clicked() {
                let action = Action::Density {
                    pattern: pattern.to_owned(),
                    phase: phase.to_owned(),
                    kind: self.kind,
                };
                desk.session
                    .send(action, snapshot.revision, Subject::Window);
            }
        });
    }

    fn asked(&self) -> Result<AskedSection, String> {
        let [plane, height, contour] = &self.typed;
        let indices: Vec<_> = parse_list(plane)?;
        let whole = indices.iter().all(|h| h.fract() == 0.0 && h.abs() < 1.0e6);
        let hkl: Option<[f64; 3]> = indices.try_into().ok().filter(|_| whole);
        Ok(AskedSection {
            hkl: hkl
                .ok_or("a plane is three whole numbers such as 1 -1 0")?
                .map(|h| h as i32),
            height: cells::parse_value(height)?,
            contour: match contour.trim() {
                "" => None,
                step => Some(cells::parse_value(step)?),
            },
        })
    }

    fn section(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        ui.horizontal_wrapped(|ui| {
            let [plane, height, contour] = &mut self.typed;
            for (before, text, hint, wide, label, about) in [
                (
                    "Plane",
                    plane,
                    "h k l",
                    64.0,
                    "indices of the plane",
                    "h k l; the plane is seen from the side to which hkl points",
                ),
                (
                    "at",
                    height,
                    "0",
                    40.0,
                    "height of the plane",
                    "hx + ky + lz of its points: 0 through the origin, 1 one d(hkl) further",
                ),
                (
                    "lines every",
                    contour,
                    "auto",
                    40.0,
                    "distance of the contour lines",
                    "In rms of the map, from its mean; chosen for the map if empty",
                ),
            ] {
                ui.label(before);
                let edit = TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(edit.desired_width(wide));
                name(ui.ctx(), response.id, label);
                response.on_hover_text(about);
            }
            ui.label("rms");
            let asked = self.asked();
            let button = ui.add_enabled(asked.is_ok(), Button::new("Draw plane"));
            let reason = asked.as_ref().err().cloned().unwrap_or_default();
            if let (true, Ok(asked)) = (button.on_disabled_hover_text(reason).clicked(), asked) {
                let base = desk.view.snapshot.revision;
                desk.session
                    .send(Action::Section(asked), base, Subject::Window);
            }
        });
    }

    fn plane(ui: &mut Ui, desk: &Desk<'_>, cut: &Cut) {
        let colors = desk.colors;
        ui.label(colored(cut.plane(), colors.muted));
        ui.horizontal_wrapped(|ui| {
            ui.label(colored(cut.summary(), colors.muted));
            ui.label(colored("— above", colors.observed));
            ui.label(colored("— below", colors.calculated));
        });
        let own = &cut.section;
        let sides = own.sides();
        let room = ui.available_width() - LEFT - RIGHT;
        let scale = (f64::from(room.max(120.0)) / sides[0]).min(TALLEST / sides[1]);
        let [wide, high] = sides.map(|side| (side * scale) as f32);
        let size = vec2(LEFT + wide + RIGHT, TOP + high + BOTTOM);
        let (response, painter) = ui.allocate_painter(size, Sense::hover());
        let corner = response.rect.min + vec2(LEFT, TOP);
        let area = Rect::from_min_size(corner, vec2(wide, high));
        let place = |[x, y]: [f64; 2]| {
            let right = ((x - own.corner[0]) * scale) as f32;
            let up = ((y - own.corner[1]) * scale) as f32;
            area.left_bottom() + vec2(right, -up)
        };

        let axis = Stroke::new(1.0, colors.muted);
        let font = FontId::proportional(12.0);
        let write = |at, align, text: String, color| {
            painter.text(at, align, text, font.clone(), color);
        };
        painter.rect_stroke(area, 0.0, axis, StrokeKind::Inside);
        let count = |points: f32| f64::from(points / 70.0).max(2.0);
        let [left, low] = own.corner;
        let (values, decimals) = ticks(left, left + sides[0], count(wide));
        for value in values {
            let at = place([value, low]);
            painter.line_segment([at, at + vec2(0.0, 4.0)], axis);
            let text = number(value, decimals);
            let below = at + vec2(0.0, 5.0);
            write(below, Align2::CENTER_TOP, text, colors.muted);
        }
        let (values, decimals) = ticks(low, low + sides[1], count(high));
        for value in values {
            let at = place([left, value]);
            painter.line_segment([at - vec2(4.0, 0.0), at], axis);
            let text = number(value, decimals);
            let before = at - vec2(6.0, 0.0);
            write(before, Align2::RIGHT_CENTER, text, colors.muted);
        }
        let [u, v, w] = own.axes[0];
        let foot = area.center_bottom() + vec2(0.0, 20.0);
        let text = format!("Å along [{u} {v} {w}]");
        write(foot, Align2::CENTER_TOP, text, colors.muted);

        let inside = painter.with_clip_rect(painter.clip_rect().intersect(area));
        let outline = own.outline().map(place).to_vec();
        inside.line(outline, Stroke::new(1.5, colors.muted));
        for (lines, color) in cut.lines.iter().zip([colors.observed, colors.calculated]) {
            for line in lines {
                let line = line.iter().copied().map(place).collect();
                inside.line(line, Stroke::new(1.2, color));
            }
        }
        for atom in &own.atoms {
            let at = place(atom.at);
            painter.circle_filled(at, 3.0, colors.ink);
            let text = painter.layout_no_wrap(atom.words(), font.clone(), colors.ink);
            let right = at.x + 5.0 + text.size().x < response.rect.right();
            let x = match right {
                true => 5.0,
                false => -5.0 - text.size().x,
            };
            painter.galley(at + vec2(x, -2.0 - text.size().y), text, colors.ink);
        }
        if let Some(at) = response.hover_pos().filter(|at| area.contains(*at)) {
            let from = (at - area.left_bottom()) / scale as f32;
            let [right, up] = [f64::from(from.x), f64::from(-from.y)];
            let place = [left + right, low + up];
            let [x, y, z] = own.fractional(place);
            let words = format!(
                "{:.3} {}\nat {x:.3} {y:.3} {z:.3}",
                own.near(place),
                cut.unit
            );
            response.on_hover_text_at_pointer(words);
        }
    }
}

fn peaks(ui: &mut Ui, desk: &Desk<'_>, drawn: &Drawn) {
    let grid = Grid::new("peaks").striped(true).spacing([14.0, 4.0]);
    grid.show(ui, |ui| {
        let is_patterson = drawn.density.kind.is_patterson();
        let nearest = if is_patterson { "pair" } else { "atom" };
        for title in ["x", "y", "z", "height", "/ rms", nearest, "Å"] {
            ui.label(colored(title, desk.colors.muted));
        }
        if is_patterson {
            ui.label(colored("length", desk.colors.muted));
        }
        ui.end_row();
        for peak in &drawn.density.peaks {
            for x in peak.xyz {
                ui.label(format!("{x:.4}"));
            }
            ui.label(format!("{:.3}", peak.height));
            ui.label(format!("{:+.1}", peak.sigmas));
            if let Some((label, distance)) = &peak.nearest {
                ui.label(label);
                ui.label(format!("{distance:.2}"));
            }
            if let Some(length) = peak.length {
                ui.label(format!("{length:.3}"));
            }
            ui.end_row();
        }
    });
}
