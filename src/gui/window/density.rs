use std::path::PathBuf;

use crate::engine::{MapKind, MapOf, Synthesis};
use crate::mcp::density::{AskedSection, Cut, Drawn};
use crate::mcp::plot::{number, ticks};
use crate::mcp::view::parse_list;
use crate::project::given::Given;
use egui::{
    Align2, Button, CollapsingHeader, ComboBox, FontId, Grid, Rect, Sense, Stroke, StrokeKind,
    TextEdit, Ui, vec2,
};

use super::desk::{Desk, colored, fold, name};
use super::{Purpose, Request};
use crate::gui::cells;
use crate::gui::session::{Action, SnapshotId, Subject};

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
    /// Of the magnetic moment, along the direction that is typed, if any.
    moment: bool,
    along: String,
    /// The smallest and the largest d and the least |F| / σ, as they are typed.
    range: [String; 3],
    /// Of which the map is made in place of the pattern, with their columns, F(000) and scale as they
    /// are typed.
    from: Option<(PathBuf, [String; 3])>,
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
        MapKind::Given => "given",
    }
}

impl Default for Maps {
    fn default() -> Self {
        Self {
            kind: MapKind::default(),
            moment: false,
            along: String::new(),
            range: Default::default(),
            from: None,
            of: 0,
            typed: ["0 0 1", "0", ""].map(String::from),
        }
    }
}

impl Maps {
    /// A file of coefficients that was chosen.
    pub fn read(&mut self, path: PathBuf) {
        self.from = Some((path, Default::default()));
    }

    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        fold(ui, CollapsingHeader::new("Density"), |ui| {
            self.file(ui, requests);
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
        let all: Vec<([&str; 2], bool)> = members
            .flat_map(|member| {
                let phases = member.setup.phases.iter();
                phases.map(|phase| ([&*member.name, &*phase.name], phase.magnetic.is_some()))
            })
            .collect();
        self.of = self.of.min(all.len().saturating_sub(1));
        let Some(&([pattern, phase], is_magnetic)) = all.get(self.of) else {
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
                        ui.selectable_value(&mut self.of, i, words(each.0));
                    }
                });
                name(ui.ctx(), response.response.id, "phase of the map");
            }
            let is_magnetic = is_magnetic && self.from.is_none();
            if is_magnetic {
                ui.checkbox(&mut self.moment, "of the moment along");
                let edit = TextEdit::singleline(&mut self.along).hint_text("largest");
                let response = ui.add_enabled(self.moment, edit.desired_width(64.0));
                name(ui.ctx(), response.id, "direction of the moment");
                response.on_hover_text("u v w in the cell; that of the largest moment if empty");
            }
            let [least, most, sigmas] = &mut self.range;
            for (before, text, label, about) in [
                ("d", least, "smallest d of the map", "Å; all if empty"),
                ("to", most, "largest d of the map", "Å; all if empty"),
                (
                    "|F| ≥",
                    sigmas,
                    "least F of the map in esds",
                    "weaker reflections are left out; the data need σ",
                ),
            ] {
                ui.label(before);
                let response = ui.add(TextEdit::singleline(text).desired_width(32.0));
                name(ui.ctx(), response.id, label);
                response.on_hover_text(about);
            }
            ui.label("σ");
            let synthesis =
                (self.synthesis(is_magnetic)).and_then(|synthesis| Ok((synthesis, self.given()?)));
            let button = ui.add_enabled(synthesis.is_ok(), Button::new("Calculate map"));
            let reason = synthesis.as_ref().err().cloned().unwrap_or_default();
            let clicked = button.on_disabled_hover_text(reason).clicked();
            if let (true, Ok((synthesis, given))) = (clicked, synthesis) {
                let phase = phase.to_owned();
                let action = match given {
                    None => Action::Density {
                        pattern: pattern.to_owned(),
                        phase,
                        synthesis,
                    },
                    Some(given) => Action::GivenDensity {
                        phase,
                        given: Box::new(given),
                        synthesis,
                    },
                };
                desk.session
                    .send(action, SnapshotId::of(snapshot), Subject::Window);
            }
        });
    }

    fn file(&mut self, ui: &mut Ui, requests: &mut Vec<Request>) {
        ui.horizontal_wrapped(|ui| {
            let button = ui.button("Map from a file…").on_hover_text(
                "of the coefficients F = A + iB of your own, a line for each reflection, or a map \
                 itself: .pgrid, .ggrid, .grd, .ccp4, .map, .mrc",
            );
            if button.clicked() {
                requests.push(Request::Files(Purpose::Coefficients));
            }
            let Some((path, typed)) = &mut self.from else {
                return;
            };
            let remove = ui.button("×");
            name(ui.ctx(), remove.id, "Use the pattern for the map");
            ui.label(path.file_name().unwrap_or_default().to_string_lossy());
            let [columns, whole, scale] = typed;
            for (before, text, hint, wide, label, about) in [
                (
                    "columns",
                    columns,
                    "h k l A B",
                    110.0,
                    "columns of the coefficients",
                    "h, k, l, A, B, Fo, Fc, phase (degrees), sigma, and - for one that is not \
                     used; with Fo or Fc the kind of map says what is summed",
                ),
                (
                    "F(000)",
                    whole,
                    "0",
                    48.0,
                    "F(000) of the coefficients",
                    "0 if empty",
                ),
                (
                    "scale",
                    scale,
                    "1",
                    48.0,
                    "scale of the coefficients",
                    "what F(000) and all of them are times",
                ),
            ] {
                ui.label(before);
                let edit = TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(edit.desired_width(wide));
                name(ui.ctx(), response.id, label);
                response.on_hover_text(about);
            }
            if remove.clicked() {
                self.from = None;
            }
        });
    }

    fn given(&self) -> Result<Option<Given>, String> {
        let Some((path, [columns, whole, scale])) = &self.from else {
            return Ok(None);
        };
        let or = |text: &str, usual: f64| match text.trim() {
            "" => Ok(usual),
            text => cells::parse_value(text),
        };
        Ok(Some(Given {
            path: path.clone(),
            columns: Some(columns.trim().to_owned()).filter(|own| !own.is_empty()),
            whole: or(whole, 0.0)?,
            scale: or(scale, 1.0)?,
        }))
    }

    fn synthesis(&self, is_magnetic: bool) -> Result<Synthesis, String> {
        let typed = |text: &String| match text.trim() {
            "" => Ok(None),
            text => cells::parse_value(text).map(Some),
        };
        let [d_min, d_max, sigmas] = self.range.each_ref().map(typed);
        Ok(Synthesis {
            of: match is_magnetic && self.moment {
                true => MapOf::Moment {
                    along: self.direction()?,
                },
                false => MapOf::Scattering,
            },
            kind: self.kind,
            d_min: d_min?,
            d_max: d_max?,
            sigmas: sigmas?,
            ..Synthesis::default()
        })
    }

    fn direction(&self) -> Result<Option<[f64; 3]>, String> {
        if self.along.trim().is_empty() {
            return Ok(None);
        }
        let found: Vec<_> = parse_list(&self.along)?;
        let found = found.try_into().ok();
        found
            .map(Some)
            .ok_or("a direction is three numbers such as 1 -1 0".into())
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
                let base = desk.view.now();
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
    let grid = Grid::new("peaks").striped(true).spacing([10.0, 4.0]);
    let scroll = egui::ScrollArea::horizontal().id_salt("peaks");
    let table = |ui: &mut Ui| {
        let is_patterson = drawn.density.kind.is_patterson();
        let nearest = if is_patterson { "pair" } else { "atom" };
        for title in ["", "x", "y", "z", "height", "/ rms", nearest, "Å"] {
            ui.label(colored(title, desk.colors.muted));
        }
        let last = if is_patterson {
            "length"
        } else {
            "other peaks, Å"
        };
        ui.label(colored(last, desk.colors.muted));
        ui.end_row();
        for (n, peak) in drawn.density.peaks.iter().enumerate() {
            ui.label(colored((n + 1).to_string(), desk.colors.muted));
            for x in peak.xyz {
                ui.label(format!("{x:.4}"));
            }
            ui.label(format!("{:.3}", peak.height));
            ui.label(format!("{:+.1}", peak.sigmas));
            let (label, distance) = match &peak.nearest {
                Some((label, distance)) => (label.as_str(), format!("{distance:.2}")),
                None => ("–", String::new()),
            };
            ui.label(label);
            ui.label(distance);
            if let Some(length) = peak.length {
                ui.label(format!("{length:.3}"));
            }
            let others = |most: usize| {
                let others = peak.others.iter().take(most);
                let words = others.map(|own| format!("{}: {:.2}", own.peak + 1, own.distance));
                words.collect::<Vec<_>>().join("   ")
            };
            if !peak.others.is_empty() {
                let shown = ui.label(others(3));
                shown.on_hover_text(format!("Peaks within 3.5 Å: {}", others(usize::MAX)));
            }
            ui.end_row();
        }
    };
    scroll.show(ui, |ui| grid.show(ui, table));
}
