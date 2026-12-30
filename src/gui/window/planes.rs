//! The page of the planes of the reciprocal lattice.

use std::path::PathBuf;
use std::sync::Arc;

use crate::crystal::{AskPlane, ReciprocalPlane, input};
use crate::io::CrystalFile;
use crate::mcp::planes::{AskedPlane, Shown, View, settings, shapes, under};
use egui::{Button, ComboBox, Sense, TextEdit, Ui, vec2};

use super::crystal::{Answer, each, field, given};
use super::desk::{Desk, caption, colored, name};
use super::series::{paint, paper};
use super::{Purpose, Request};
use crate::gui::cells::parse_optional;
use crate::gui::session::Export;

const OF: &str = "the plane";

#[derive(Clone, Copy, PartialEq)]
enum Source {
    Nothing,
    Phase(Shown),
    /// The file of the page of single-crystal data.
    File,
}

const SOURCES: [(Source, &str); 4] = [
    (Source::Nothing, "none"),
    (Source::Phase(Shown::Observed), "observed F²"),
    (Source::Phase(Shown::Calculated), "calculated F²"),
    (Source::File, "single-crystal file"),
];

pub struct Planes {
    axis: String,
    level: String,
    all_levels: bool,
    /// Of `cell` and not of a phase.
    by_cell: bool,
    /// The first of the pattern where it has none of this name.
    phase: String,
    cell: String,
    group: String,
    d_min: String,
    waves: String,
    source: Source,
    as_measured: bool,
    angles: String,
    distance: String,
    wavelength: String,
    ub: String,
    view: View,
    answer: Answer<Arc<ReciprocalPlane>>,
}

impl Default for Planes {
    fn default() -> Self {
        Self {
            axis: "0 0 1".into(),
            level: "0".into(),
            all_levels: false,
            by_cell: false,
            phase: String::new(),
            cell: String::new(),
            group: String::new(),
            d_min: String::new(),
            waves: String::new(),
            source: Source::Nothing,
            as_measured: false,
            angles: String::new(),
            distance: String::new(),
            wavelength: String::new(),
            ub: String::new(),
            view: View::default(),
            answer: Answer::default(),
        }
    }
}

impl Planes {
    fn read(
        &self,
        phase: Option<&str>,
        pattern: Option<&str>,
        file: impl FnOnce() -> Result<(PathBuf, CrystalFile), String>,
    ) -> Result<AskedPlane, String> {
        let axis: Vec<&str> = self.axis.split_whitespace().collect();
        let [u, v, w] = axis[..] else {
            return Err("the direction is three whole numbers".into());
        };
        let whole = |text: &str| {
            let own = text.parse::<i32>();
            own.map_err(|_| format!("{text}: a direction has whole numbers"))
        };
        let shown = match self.source {
            Source::Phase(shown) => Some(shown),
            _ => None,
        };
        if shown.is_some() && phase.is_none() {
            return Err("F² is of a phase: choose one".into());
        }
        let (file, format) = match self.source {
            Source::File => file().map(|(path, format)| (Some(path), Some(format)))?,
            _ => (None, None),
        };
        let cell = match phase {
            None => given(&self.cell).map(input::cell).transpose()?,
            Some(_) => None,
        };
        let ub = given(&self.ub).map(input::matrix).transpose()?;
        if phase.is_none() && cell.is_none() && ub.is_none() && file.is_none() {
            return Err("give a cell or an orientation matrix".into());
        }
        Ok(AskedPlane {
            plane: AskPlane {
                cell,
                ub,
                group: given(&self.group).map(str::to_owned),
                axis: [whole(u)?, whole(v)?, whole(w)?],
                level: match self.all_levels {
                    true => 0.0,
                    false => parse_optional(&self.level)?.unwrap_or(0.0),
                },
                all_levels: self.all_levels,
                d_min: parse_optional(&self.d_min)?,
                waves: each(&self.waves, input::vector)?,
                wavelength: parse_optional(&self.wavelength)?,
                angles: settings(&self.angles)?,
                distance: parse_optional(&self.distance)?,
                as_measured: self.as_measured,
                ..AskPlane::default()
            },
            phase: phase.map(str::to_owned),
            shown,
            pattern: pattern.filter(|_| shown.is_some()).map(str::to_owned),
            file,
            format,
            ..AskedPlane::default()
        })
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        pattern: usize,
        file: impl FnOnce() -> Result<(PathBuf, CrystalFile), String>,
        requests: &mut Vec<Request>,
    ) {
        let member = desk.view.snapshot.experiment.patterns.get(pattern);
        let phases = member.map_or(&[][..], |member| &member.setup.phases);
        let phase = match self.by_cell {
            true => None,
            false => (phases.iter().find(|own| own.name == self.phase)).or(phases.first()),
        };
        let phase = phase.map(|own| own.name.as_str());
        self.fields(ui, desk, phases.iter().map(|own| own.name.as_str()), phase);
        ui.horizontal(|ui| {
            if ui.button("Draw the plane").clicked() {
                match self.read(phase, member.map(|own| own.name.as_str()), file) {
                    Ok(asked) => {
                        let project = desk.session.project();
                        self.view = match asked.plane.all_levels {
                            true => View {
                                turn: 25.0,
                                tilt: 20.0,
                            },
                            false => View::default(),
                        };
                        self.answer.ask(ui.ctx(), move || {
                            asked.answer(project.as_ref()).map(Arc::new)
                        });
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            let found = self.answer.get().cloned();
            let write = ui.add_enabled(found.is_some(), Button::new("Write the plane…"));
            if let Some(found) = found
                && write.clicked()
            {
                let export = Export::Plane(found, self.view);
                requests.push(Request::Files(Purpose::Export(export)));
            }
        });
        self.picture(ui, desk);
    }

    fn fields<'a>(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        phases: impl Iterator<Item = &'a str>,
        phase: Option<&str>,
    ) {
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "lattice");
            let combo = ComboBox::from_id_salt("lattice of the plane");
            let combo = combo.selected_text(phase.unwrap_or("a cell"));
            let combo = combo.show_ui(ui, |ui| {
                for own in phases {
                    if ui.selectable_label(phase == Some(own), own).clicked() {
                        (self.phase, self.by_cell) = (own.to_owned(), false);
                    }
                }
                ui.selectable_value(&mut self.by_cell, true, "a cell");
            });
            name(ui.ctx(), combo.response.id, "lattice of the plane");
        });
        if phase.is_none() {
            let hint = "a b c α β γ";
            field(ui, desk, ("cell", hint, OF), &mut self.cell);
        }
        let hint = match phase {
            Some(_) => "that of the phase if left out",
            None => "F m -3 m",
        };
        field(ui, desk, ("group", hint, OF), &mut self.group);
        let label = ("perpendicular to", "u v w", OF);
        field(ui, desk, label, &mut self.axis);
        ui.checkbox(&mut self.all_levels, "all planes, as a body");
        if !self.all_levels {
            let label = ("level", "h·u + k·v + l·w", OF);
            field(ui, desk, label, &mut self.level);
        }
        let label = ("down to d", "Å; that of the reflections", OF);
        field(ui, desk, label, &mut self.d_min);
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "intensities");
            let own = SOURCES.iter().find(|own| own.0 == self.source);
            let combo = ComboBox::from_id_salt("intensities of the plane");
            let combo = combo.selected_text(own.map_or("", |own| own.1));
            let combo = combo.show_ui(ui, |ui| {
                for (own, label) in SOURCES {
                    ui.selectable_value(&mut self.source, own, label);
                }
            });
            name(ui.ctx(), combo.response.id, "intensities of the plane");
            combo
                .response
                .on_hover_text("The file is that of Single-crystal data");
            ui.checkbox(&mut self.as_measured, "not at equivalents");
        });
        ui.collapsing("Satellites and diffractometer settings", |ui| {
            let hint = match phase {
                Some(_) => "those of the phase if left out",
                None => "0 0 0.31, one in a line",
            };
            for (label, hint, text) in [
                ("waves", hint, &mut self.waves),
                (
                    "settings",
                    "ω χ φ or 2θ ω χ φ, one in a line",
                    &mut self.angles,
                ),
            ] {
                ui.horizontal(|ui| {
                    caption(ui, desk.colors, label);
                    let field = TextEdit::multiline(text).hint_text(hint).desired_rows(1);
                    let response = ui.add(field.desired_width(210.0));
                    name(ui.ctx(), response.id, &format!("{label} of {OF}"));
                });
            }
            let label = ("wavelength", "Å, for the settings", OF);
            field(ui, desk, label, &mut self.wavelength);
            let hint = "mm; the settings then begin with x y on it";
            field(ui, desk, ("detector at", hint, OF), &mut self.distance);
            let label = ("UB", "1/Å, by rows: 0.2 0 0; 0 0.2 0; 0 0 0.1", OF);
            field(ui, desk, label, &mut self.ub);
        });
    }

    fn picture(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let Some(plane) = self.answer.ready(ui, desk.colors).cloned() else {
            return;
        };
        for remark in &plane.remarks {
            ui.label(colored(remark, desk.colors.muted));
        }
        let room = ui.available_size() - vec2(0.0, 22.0);
        let side = room.x.min(room.y).max(320.0);
        let size = [room.x.max(320.0), side];
        let (area, response) = ui.allocate_exact_size(size.into(), Sense::click_and_drag());
        name(ui.ctx(), response.id, "picture of the plane");
        if plane.level.is_none() && response.dragged() {
            let by = response.drag_delta();
            self.view.turn = (self.view.turn + 0.4 * f64::from(by.x)).rem_euclid(360.0);
            self.view.tilt = (self.view.tilt + 0.4 * f64::from(by.y)).clamp(-90.0, 90.0);
        }
        match shapes(&plane, &self.view, &paper(ui), size) {
            Ok(shapes) => paint(ui, area, &shapes),
            Err(reason) => {
                ui.label(colored(format!("⚠ {reason}"), desk.colors.critical));
            }
        }
        let at = response.hover_pos().map(|at| at - area.min);
        let told = at.and_then(|at| under(&plane, &self.view, size, (at.x, at.y)));
        let hint = match plane.level {
            None => "Drag to turn; point at a node for its indices",
            Some(_) => "Point at a node for its indices",
        };
        let text = told.unwrap_or_else(|| hint.into());
        ui.add(egui::Label::new(colored(text, desk.colors.muted)).truncate());
    }
}
