//! A cell that is moved by sliders while its reflections follow under the curves.

use braggfit_mcp::trial::Tried;
use braggfit_mcp::view::{MarkRow, Scattering};
use braggfit_project::trial::{CONSTANTS, Group, Tie, commands, present};
use braggfit_project::{AddCell, Snapshot};
use egui::{Button, ComboBox, DragValue, Slider, SliderClamping, TextEdit, Ui};

use super::desk::{Desk, caption, colored, name};
use super::index::lebail;
use crate::session::SnapshotId;

const SIGNS: [&str; 6] = ["a Å", "b Å", "c Å", "α °", "β °", "γ °"];

pub struct Trying {
    /// Its name; none for a cell that is typed.
    phase: Option<String>,
    symbol: String,
    /// Of the symbol or the phase, with what it was made from.
    group: Option<(Origin, Result<Group, String>)>,
    /// The cell where the sliders are, and the one in their middle.
    cell: [f64; 6],
    middle: [f64; 6],
    /// Of the phase, as the project had it.
    start: [f64; 6],
    /// How far a slider goes to either side: % of an edge, degrees of an angle.
    reach: f64,
    tried: Option<Last>,
    name: String,
}

/// The last answer, with its snapshot, pattern and cell.
struct Last {
    of: (SnapshotId, String, [f64; 6]),
    answer: Result<Tried, String>,
}

#[derive(Clone, PartialEq)]
enum Origin {
    Typed(String),
    /// Snapshot, pattern and phase.
    Phase(SnapshotId, String, String),
}

impl Default for Trying {
    fn default() -> Self {
        let cell = [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];
        Self {
            phase: None,
            symbol: "P m -3 m".into(),
            group: None,
            cell,
            middle: cell,
            start: cell,
            reach: 2.0,
            tried: None,
            name: "trial".into(),
        }
    }
}

impl Trying {
    /// The row under the curves.
    pub fn row(&mut self, snapshot: &Snapshot, pattern: &str) -> Option<MarkRow> {
        self.follow(snapshot, pattern);
        let marks = self.answer()?.as_ref().ok()?.marks.clone();
        Some(MarkRow {
            phase: "trial cell".into(),
            scattering: Scattering::Nuclear,
            marks,
        })
    }

    fn answer(&self) -> Option<&Result<Tried, String>> {
        self.tried.as_ref().map(|last| &last.answer)
    }

    fn known(&self) -> Option<&Group> {
        self.group.as_ref()?.1.as_ref().ok()
    }

    /// Brings group, start and reflections up to what is asked and to the project.
    fn follow(&mut self, snapshot: &Snapshot, pattern: &str) {
        let members = &snapshot.experiment.patterns;
        let member = members.iter().find(|own| own.name == pattern);
        let phases = member.map_or(&[][..], |own| &own.setup.phases);
        let phase = (self.phase.as_ref()).and_then(|phase| {
            let mut phases = phases.iter();
            phases.find(|own| own.name == *phase)
        });
        if phase.is_none() {
            self.phase = None;
        }
        let origin = match phase {
            Some(own) => Origin::Phase(SnapshotId::of(snapshot), pattern.into(), own.name.clone()),
            None => Origin::Typed(self.symbol.trim().into()),
        };
        if self.group.as_ref().is_none_or(|(own, _)| *own != origin) {
            let group = match (phase, &origin) {
                (Some(own), _) => Group::of(own),
                (None, _) => Group::named(self.symbol.trim()),
            };
            if let (Some(own), Ok(group)) = (phase, &group)
                && let Ok(cell) = present(snapshot, [pattern, &own.name], group)
            {
                let same = matches!(&self.group, Some((Origin::Phase(of, before, name), _))
                    if of.opening == snapshot.opening && before == pattern && *name == own.name);
                // A change elsewhere in the project leaves the sliders where they are.
                if !same || cell != self.start {
                    (self.start, self.cell, self.middle) = (cell, cell, cell);
                }
            }
            self.group = Some((origin, group));
            self.tried = None;
        }
        let Some((_, Ok(group))) = &self.group else {
            return;
        };
        self.cell = group.tied(self.cell);
        let of = (SnapshotId::of(snapshot), pattern.to_owned(), self.cell);
        if self.tried.as_ref().is_none_or(|last| last.of != of) {
            let answer = Tried::of(snapshot, pattern, group, self.cell);
            self.tried = Some(Last { of, answer });
        }
    }

    fn source(&mut self, ui: &mut Ui, desk: &Desk<'_>, phases: &[String]) {
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "the cell of");
            let words = |phase: Option<&String>| match phase {
                Some(phase) => phase.clone(),
                None => "a cell that is typed".to_owned(),
            };
            let id = "source of the trial cell";
            let combo = ComboBox::from_id_salt(id).selected_text(words(self.phase.as_ref()));
            let combo = combo.show_ui(ui, |ui| {
                for own in [None].into_iter().chain(phases.iter().map(Some)) {
                    if (ui.selectable_label(self.phase.as_ref() == own, words(own))).clicked() {
                        self.phase = own.cloned();
                    }
                }
            });
            name(ui.ctx(), combo.response.id, id);
        });
        if self.phase.is_none() {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, "space group");
                let field = TextEdit::singleline(&mut self.symbol).desired_width(120.0);
                let field = ui.add(field);
                name(ui.ctx(), field.id, "space group of the trial cell");
            });
        }
    }

    fn sliders(&mut self, ui: &mut Ui, desk: &Desk<'_>, ties: [Tie; 6]) {
        for (i, tie) in ties.into_iter().enumerate() {
            if tie != Tie::Free {
                continue;
            }
            let middle = self.middle[i];
            let most = if i < 3 { f64::MAX } else { 179.0 };
            let wide = if i < 3 {
                0.01 * self.reach * middle
            } else {
                self.reach
            };
            let range = (middle - wide).max(0.01)..=(middle + wide).min(most);
            ui.horizontal(|ui| {
                caption(ui, desk.colors, SIGNS[i]);
                ui.spacing_mut().slider_width = (ui.available_width() - 100.0).max(80.0);
                let slider = Slider::new(&mut self.cell[i], range).show_value(false);
                let slider = ui.add(slider.clamping(SliderClamping::Never));
                name(ui.ctx(), slider.id, &format!("slider of {}", CONSTANTS[i]));
                let field = DragValue::new(&mut self.cell[i]).range(0.01..=most);
                let field = ui.add(field.speed(0.0005).max_decimals(5));
                name(ui.ctx(), field.id, &format!("trial {}", CONSTANTS[i]));
                if field.changed() && !(field.dragged() || slider.dragged()) {
                    self.middle[i] = self.cell[i];
                }
            });
        }
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "sliders ±");
            let field = DragValue::new(&mut self.reach).range(0.01..=50.0);
            let field = ui.add(field.speed(0.02).max_decimals(2).suffix(" %"));
            let field = field.on_hover_text("Of an edge; for an angle the same number of degrees");
            name(ui.ctx(), field.id, "reach of the sliders");
            let centre = ui.button("Centre the sliders");
            if (centre.on_hover_text("They go on from where they are now")).clicked() {
                self.middle = self.cell;
            }
            let moved = self.phase.is_some() && self.cell != self.start;
            if (ui.add_enabled(moved, Button::new("Back to the phase"))).clicked() {
                (self.cell, self.middle) = (self.start, self.start);
            }
        });
    }

    fn found(&self, ui: &mut Ui, desk: &Desk<'_>) {
        let colors = desk.colors;
        let tried = match self.answer() {
            Some(Ok(tried)) => tried,
            Some(Err(reason)) => {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
                return;
            }
            None => return,
        };
        ui.label(format!("{} reflections in the pattern", tried.marks.len()));
        let all = tried.nearest.len();
        if all == 0 {
            let text = "With a list of peaks, those without a reflection are told here.";
            ui.label(colored(text, colors.muted));
            return;
        }
        let text = format!(
            "{} of {all} peaks have a reflection within half their width",
            tried.explained()
        );
        ui.label(text);
        let left = tried.nearest.iter().filter(|own| !own.explained);
        let left: Vec<String> = left.map(|own| format!("{:.3}", own.at)).collect();
        if !left.is_empty() {
            let more = left.len().saturating_sub(12);
            let mut text = format!("without one: {}", left[..left.len() - more].join(", "));
            if more > 0 {
                text += &format!(" and {more} more");
            }
            ui.label(colored(text, colors.muted));
        }
    }

    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, pattern: usize) {
        let colors = desk.colors;
        let snapshot = &desk.view.snapshot;
        let about = "Move the cell and see its reflections in the last row under the curves. The \
                     project stays as it is until you take the cell over.";
        ui.label(colored(about, colors.muted));
        let Some(member) = snapshot.experiment.patterns.get(pattern) else {
            return;
        };
        let phases = member.setup.phases.iter().map(|own| own.name.clone());
        let phases: Vec<String> = phases.collect();
        self.source(ui, desk, &phases);
        self.follow(snapshot, &member.name);
        if let Some((_, Err(reason))) = &self.group {
            ui.label(colored(format!("⚠ {reason}"), colors.critical));
        }
        let Some(ties) = self.known().map(|group| group.ties) else {
            return;
        };
        self.sliders(ui, desk, ties);
        self.follow(snapshot, &member.name);
        self.found(ui, desk);
        ui.separator();
        let Some(group) = self.known() else {
            return;
        };
        if let Some(phase) = &self.phase {
            let ready = desk.view.running().is_none() && self.cell != self.start;
            let take = ui.add_enabled(ready, Button::new("Give the phase this cell"));
            let take = take.on_hover_text("Sets the free constants; one undo takes them back");
            if take.clicked() {
                match commands(snapshot, [&member.name, phase], group, self.cell) {
                    Ok(commands) => desk.change(commands),
                    Err(reason) => {
                        ui.label(colored(reason, colors.critical));
                    }
                }
            }
            return;
        }
        match group.trial(self.cell) {
            Ok(cell) => {
                let add = AddCell {
                    name: self.name.clone(),
                    cell,
                    group: group.hall().map(str::to_owned),
                    pattern: Some(member.name.clone()),
                };
                lebail(ui, desk, &mut self.name, "of the trial cell", add);
            }
            Err(reason) => {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
            }
        }
    }
}
