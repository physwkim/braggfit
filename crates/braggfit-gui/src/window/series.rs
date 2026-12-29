//! The files of a series side by side, in the middle of the window.

use std::path::PathBuf;
use std::sync::Arc;

use braggfit_mcp::plot::Shape;
use braggfit_mcp::stack::{Form, Look, Paper, ends, plane, shapes, under, words};
use braggfit_mcp::view::parse_list;
use braggfit_project::axis::Axis;
use braggfit_project::combine::{Combination, How, Scaling};
use braggfit_project::stack::Stack;
use braggfit_project::{Frames, XAxis};
use egui::epaint::{Mesh, PathStroke, Vertex, WHITE_UV};
use egui::{Align2, Color32, ComboBox, FontId, Pos2, Rect, Sense, Ui, pos2, vec2};

use super::crystal::Answer;
use super::desk::{colored, name};
use super::{Purpose, Request};
use crate::cells;
use crate::plot::Colors;

/// What is read for the picture.
pub(super) type Asked = (Vec<PathBuf>, Option<Frames>, Option<XAxis>);

#[derive(PartialEq)]
struct Key {
    look: Look,
    axis: Axis,
    dark: bool,
    size: egui::Vec2,
}

#[derive(Default)]
pub struct Series {
    look: Look,
    /// The ends of the range, as they are typed.
    range: [String; 2],
    asked: Option<Asked>,
    stack: Answer<Arc<Stack>>,
    drawn: Option<(Key, Result<Vec<Shape>, String>)>,
    how: How,
    by_monitor: bool,
    factors: String,
    monitors: String,
    /// The monitor count that all are scaled to.
    monitor: String,
    /// Where a range that is being dragged began.
    from: Option<f64>,
}

impl Series {
    pub(super) fn bar(&mut self, ui: &mut Ui, files: usize, requests: &mut Vec<Request>) {
        if ui.button("Choose files…").clicked() {
            requests.push(Request::Files(Purpose::SequenceFiles));
        }
        if files < 2 && self.stack.get().is_none() {
            return;
        }
        for (form, word) in Form::ALL {
            ui.selectable_value(&mut self.look.form, form, word);
        }
        ui.separator();
        ui.toggle_value(&mut self.look.square_root, "√ intensity");
        ui.label("from");
        for (text, about) in self
            .range
            .iter_mut()
            .zip(["start of range", "end of range"])
        {
            let edit = egui::TextEdit::singleline(text).hint_text("all");
            let response = ui.add(edit.desired_width(52.0));
            name(ui.ctx(), response.id, about);
            if about == "start of range" {
                ui.label("to");
            }
        }
        let known: Vec<String> = self.stack.get().map_or_else(Vec::new, |stack| {
            let own = stack.quantities();
            own.iter().map(ToString::to_string).collect()
        });
        if !known.is_empty() {
            ui.label("against");
            let chosen = self.look.against.as_deref().unwrap_or("pattern");
            let combo = ComboBox::from_id_salt("series against").selected_text(chosen);
            let response = combo.show_ui(ui, |ui| {
                ui.selectable_value(&mut self.look.against, None, "pattern");
                for name in known {
                    ui.selectable_value(&mut self.look.against, Some(name.clone()), name);
                }
            });
            name(ui.ctx(), response.response.id, "order of the patterns");
        }
    }

    /// New data of the patterns that are shown.
    pub(super) fn combine(&mut self, ui: &mut Ui, requests: &mut Vec<Request>) {
        let (Some((files, frames, _)), Some(stack)) = (&self.asked, self.stack.get()) else {
            return;
        };
        ui.label("Combine");
        let two = stack.layers.len() == 2;
        if !two && self.how == How::Difference {
            self.how = How::Sum;
        }
        for (how, word) in How::ALL {
            let choice = egui::Button::selectable(self.how == how, word);
            let response = ui.add_enabled(two || how != How::Difference, choice);
            if response
                .on_hover_text(match how {
                    How::Difference => "The first pattern less the second",
                    _ => "Of all patterns, whatever range is shown",
                })
                .on_disabled_hover_text("Of two patterns: the first less the second")
                .clicked()
            {
                self.how = how;
            }
        }
        ui.selectable_value(&mut self.by_monitor, false, "times");
        ui.selectable_value(&mut self.by_monitor, true, "by monitor");
        let mut field = |text: &mut String, hint: &str, width: f32, of: &str, told: &str| {
            let edit = egui::TextEdit::singleline(text).hint_text(hint);
            let response = ui.add(edit.desired_width(width)).on_hover_text(told);
            name(ui.ctx(), response.id, of);
        };
        if self.by_monitor {
            let told =
                "The counts of the beam monitor, in the order of the patterns: \"1000 1200\"";
            let of = "monitor counts of the patterns";
            field(&mut self.monitors, "counts", 120.0, of, told);
            let told = "The monitor count that all are scaled to; the mean of all if left empty";
            field(
                &mut self.monitor,
                "to mean",
                70.0,
                "common monitor count",
                told,
            );
        } else {
            let told = "What each pattern is multiplied by first, in their order: \"1 0.5\", such \
                        as the ratio of the counting times";
            field(
                &mut self.factors,
                "1",
                120.0,
                "factors of the patterns",
                told,
            );
        }
        if ui.button("Write data…").clicked() {
            requests.push(match self.scaling() {
                Ok(scaling) => Request::Files(Purpose::Combine(Combination {
                    files: files.clone(),
                    frames: *frames,
                    how: self.how,
                    scaling,
                })),
                Err(reason) => Request::Refuse(reason),
            });
        }
    }

    fn scaling(&self) -> Result<Scaling, String> {
        if !self.by_monitor {
            let factors = parse_list(&self.factors);
            let wrong = |reason| format!("Factors of the patterns: {reason}");
            return factors.map(Scaling::Factors).map_err(wrong);
        }
        let wrong = |reason| format!("Monitor counts of the patterns: {reason}");
        let to = (!self.monitor.trim().is_empty()).then(|| cells::parse_value(&self.monitor));
        Ok(Scaling::Monitors {
            counts: parse_list(&self.monitors).map_err(wrong)?,
            to: to.transpose().map_err(wrong)?,
        })
    }

    pub(super) fn show(
        &mut self,
        ui: &mut Ui,
        colors: &Colors,
        asked: Result<Asked, String>,
        axis: Axis,
    ) {
        let asked = match asked {
            Ok(asked) => asked,
            Err(reason) => {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
                return;
            }
        };
        if asked.0.is_empty() {
            ui.centered_and_justified(|ui| {
                ui.label("Choose the files of a series to see them side by side.");
            });
            return;
        }
        if self.asked.as_ref() != Some(&asked) {
            self.asked = Some(asked.clone());
            self.drawn = None;
            // One's own axis is what the patterns were given it for.
            self.look.against = asked.2.as_ref().map(XAxis::title);
            let (files, frames, x_axis) = asked;
            self.stack.ask(ui.ctx(), move || {
                Stack::read(&files, frames, x_axis.as_ref()).map(Arc::new)
            });
        }
        let Some(stack) = self.stack.ready(ui, colors).cloned() else {
            return;
        };
        let mut typed = [None; 2];
        for (text, value) in self.range.iter().zip(&mut typed) {
            if text.trim().is_empty() {
                continue;
            }
            match cells::parse_value(text) {
                Ok(own) => *value = Some(own),
                Err(reason) => {
                    ui.label(colored(format!("⚠ {reason}"), colors.critical));
                    return;
                }
            }
        }
        [self.look.min, self.look.max] = typed;
        let foot = 22.0;
        let size = (ui.available_size() - vec2(0.0, foot)).max(vec2(320.0, 220.0));
        let (area, response) = ui.allocate_exact_size(size, Sense::click_and_drag());
        name(ui.ctx(), response.id, "picture of the series");
        if self.look.form != Form::Contour && response.dragged() {
            let by = response.drag_delta();
            self.look.turn = (self.look.turn - 0.4 * f64::from(by.x)).rem_euclid(360.0);
            self.look.tilt = (self.look.tilt + 0.4 * f64::from(by.y)).clamp(0.0, 90.0);
        }
        let key = Key {
            look: self.look.clone(),
            axis,
            dark: ui.visuals().dark_mode,
            size,
        };
        if self.drawn.as_ref().is_none_or(|(own, _)| *own != key) {
            let made = shapes(&stack, &key.look, &paper(ui), axis.title(), size.into());
            self.drawn = Some((key, made));
        }
        let Some((_, made)) = &self.drawn else { return };
        match made {
            Err(reason) => {
                let text = format!("⚠ {reason}");
                let font = FontId::proportional(14.0);
                let painter = ui.painter();
                painter.text(
                    area.center(),
                    Align2::CENTER_CENTER,
                    text,
                    font,
                    colors.critical,
                );
                return;
            }
            Ok(shapes) => paint(ui, area, shapes),
        }
        let told = match self.look.form {
            Form::Contour => self.read_off(ui, area, &response, &stack, axis, colors),
            _ => None,
        };
        let text = told.unwrap_or_else(|| words(&stack, &self.look));
        let label = egui::Label::new(colored(text, colors.muted)).truncate();
        ui.add(label);
    }

    /// A range that is dragged is the one that is shown next, and a double click shows all.
    fn read_off(
        &mut self,
        ui: &Ui,
        area: Rect,
        response: &egui::Response,
        stack: &Stack,
        axis: Axis,
        colors: &Colors,
    ) -> Option<String> {
        if response.double_clicked() {
            self.range = Default::default();
        }
        let [x, along] = ends(stack, &self.look).ok()?;
        let [low, high] = plane(area.size().into());
        let inner = Rect::from_min_max(area.min + low.into(), area.min + high.into());
        let at = response.interact_pointer_pos().or(response.hover_pos());
        let at = at.filter(|at| self.from.is_some() || inner.contains(*at));
        let share = at.map(|at| inner.clamp(at) - inner.min);
        let value = |share: f32| x[0] + (x[1] - x[0]) * f64::from(share / inner.width());
        let place =
            |x_value: f64| inner.left() + ((x_value - x[0]) / (x[1] - x[0])) as f32 * inner.width();
        if response.drag_started() {
            let began = ui.input(|input| input.pointer.press_origin());
            let began = began.filter(|at| inner.contains(*at));
            self.from = began.map(|at| value(at.x - inner.left()));
        }
        let here = share.map(|share| value(share.x));
        if let (Some(from), Some(to)) = (self.from, here) {
            let [a, b] = [place(from), place(to)];
            let chosen = Rect::from_x_y_ranges(a.min(b)..=a.max(b), inner.y_range());
            ui.painter()
                .rect_filled(chosen, 0.0, colors.ink.gamma_multiply(0.15));
            if response.drag_stopped() {
                self.from = None;
                if chosen.width() > 4.0 {
                    let ends = [from.min(to), from.max(to)];
                    self.range = ends.map(|value| format!("{value:.4}"));
                    ui.ctx().request_repaint();
                }
            }
        }
        let share = share?;
        let up = f64::from(1.0 - share.y / inner.height());
        let along = along[0] + (along[1] - along[0]) * up;
        let (index, x, intensity) = under(stack, &self.look, here?, along)?;
        let layer = &stack.layers[index];
        let mut text = format!(
            "{}: {} {x:.4}, intensity {intensity:.1}",
            layer.item.short(),
            axis.title()
        );
        for (quantity, value) in &layer.values {
            text += &format!(", {quantity} {value}");
        }
        Some(text)
    }
}

pub(super) fn paper(ui: &Ui) -> Paper {
    let visuals = ui.visuals();
    let [r, g, b, _] = visuals.panel_fill.to_array();
    Paper {
        surface: [r, g, b],
        ..match visuals.dark_mode {
            true => Paper::DARK,
            false => Paper::LIGHT,
        }
    }
}

/// The shapes of a picture, moved to `area`.
pub(super) fn paint(ui: &Ui, area: Rect, shapes: &[Shape]) {
    let painter = ui.painter_at(area);
    let place = |(x, y): (f32, f32)| area.min + vec2(x, y);
    let solid = |[r, g, b]: [u8; 3]| Color32::from_rgb(r, g, b);
    for shape in shapes {
        match shape {
            Shape::Line {
                points,
                color,
                width,
            } => {
                let points: Vec<Pos2> = points.iter().copied().map(place).collect();
                let stroke = PathStroke::new(*width, solid(*color));
                painter.add(egui::Shape::line(points, stroke));
            }
            Shape::Faces(faces) => {
                let mut mesh = Mesh::default();
                for face in faces {
                    let first = mesh.vertices.len() as u32;
                    let color = solid(face.color);
                    mesh.vertices.extend(face.corners.map(|at| Vertex {
                        pos: place(at),
                        uv: WHITE_UV,
                        color,
                    }));
                    mesh.add_triangle(first, first + 1, first + 2);
                    mesh.add_triangle(first, first + 2, first + 3);
                }
                painter.add(mesh);
            }
            Shape::Text { text, at, color } => {
                let font = FontId::monospace(braggfit_mcp::plot::TEXT);
                let galley = painter.layout_no_wrap(text.clone(), font, solid(*color));
                let ascent = galley
                    .rows
                    .first()
                    .and_then(|row| row.glyphs.first())
                    .map_or(0.0, |glyph| glyph.pos.y);
                let at = place(*at);
                painter.galley(pos2(at.x, at.y - ascent), galley, solid(*color));
            }
            Shape::Dots {
                points,
                color,
                radius,
            } => {
                for own in points {
                    painter.circle_filled(place(*own), *radius, solid(*color));
                }
            }
            Shape::Bars { .. } | Shape::Clip(_) => {}
        }
    }
}
