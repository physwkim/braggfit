//! What an AI client does while a person works here.

use crate::project::beside::{Call, Pointed, Seen, Target};
use crate::project::{Author, JobStatus, Kind};
use egui::{Align, Label, Layout, Ui};

use super::desk::{colored, name};
use super::find::Go;
use super::{App, Drawer, Side};
use crate::gui::plot::Colors;
use crate::gui::session::{Action, CallState, Place, View};
use crate::gui::table::Only;

/// The job of an AI that runs.
fn job(view: &View) -> Option<&JobStatus> {
    view.running().filter(|job| job.author == Author::Ai)
}

fn called(call: &Call) -> String {
    format!("{} {}", call.tool, call.about).trim_end().into()
}

/// Whether it does something now, and what, or what it did last.
fn doing(view: &View, place: &Place) -> (bool, String) {
    let calls = &view.beside.calls;
    if let Some(job) = job(view) {
        let what = match job.kind {
            Kind::Search => "searching",
            Kind::Index => "looking for the cell",
            Kind::Waves => "looking for a propagation vector",
            Kind::Compare => "comparing cells",
            Kind::Survey => "looking at the structures of files",
            Kind::Sequence => "refining a series",
            Kind::Refinement => "refining",
        };
        return (true, format!("{what} (job {})", job.id));
    }
    if let Some(call) = calls
        .iter()
        .rev()
        .find(|call| view.state_of(call) == CallState::Runs)
    {
        return (true, called(call));
    }
    let text = match calls.back() {
        _ if place.server.is_none() => "switched off".into(),
        None => "has not called yet".into(),
        Some(call) => match view.state_of(call) {
            CallState::Refused(_) => format!("{}, refused", called(call)),
            CallState::Failed(_) => format!("{}, failed", called(call)),
            _ => format!("last: {}", called(call)),
        },
    };
    (false, text)
}

fn changed(count: usize, model: bool) -> String {
    let parameters = match count {
        0 => "",
        1 => "1 parameter",
        _ => &format!("{count} parameters"),
    };
    let what = match (count, model) {
        (0, _) => "the model",
        (_, false) => parameters,
        (_, true) => &format!("{parameters} and the model"),
    };
    format!("AI changed {what} since your last action")
}

/// The switch that an AI cannot turn.
pub fn read_only(ui: &mut Ui, view: &View, session: &crate::gui::session::Session) {
    let mut on = view.beside.read_only;
    let switch = ui.checkbox(&mut on, "Read only");
    let about = "The AI may look, plot and point, and change nothing. A job that runs goes on.";
    if switch.on_hover_text(about).changed() {
        session.read_only(on);
    }
}

/// The last calls, the newest first.
pub fn calls(ui: &mut Ui, view: &View, colors: &Colors) {
    ui.strong("What it did");
    if view.beside.calls.is_empty() {
        ui.label(colored("Nothing yet", colors.muted));
    }
    for call in view.beside.calls.iter().rev() {
        let state = view.state_of(call);
        let (sign, color) = match state {
            CallState::Runs => ("●", colors.notice),
            CallState::Done => ("✔", colors.muted),
            CallState::Refused(_) | CallState::Failed(_) => ("⚠", colors.warning),
            CallState::Unknown => ("–", colors.muted),
        };
        ui.horizontal(|ui| {
            ui.label(colored(sign, color));
            ui.label(&call.tool);
            let text = match &state {
                CallState::Refused(reason) | CallState::Failed(reason) => {
                    format!("{} · {reason}", call.about)
                }
                CallState::Unknown => format!("{} · not seen how it ended", call.about),
                _ => call.about.clone(),
            };
            let text = text.trim_start_matches(" · ");
            let label = Label::new(colored(text, colors.muted)).truncate();
            ui.add(label).on_hover_text(text);
        });
    }
}

impl App {
    /// One line, so that nothing below it moves when an AI does something.
    pub(super) fn ai(&mut self, ui: &mut Ui, view: &View, place: &Place, colors: &Colors) {
        if place.server.is_none() && view.theirs.is_none() {
            return;
        }
        ui.horizontal(|ui| {
            let (busy, text) = doing(view, place);
            let color = if busy { colors.notice } else { colors.muted };
            let mark = ui.link(colored("AI ●", color));
            name(ui.ctx(), mark.id, "What the AI did");
            if mark.on_hover_text("Lists what the AI did").clicked() {
                self.look_into(Side::Ai);
            }
            let text = match text.char_indices().nth(48) {
                Some((end, _)) => format!("{}…", &text[..end]),
                None => text,
            };
            ui.label(colored(text, color));
            let theirs = job(view).is_some();
            if !theirs {
                // The buttons on the right keep their names, and so a click that has begun.
                ui.skip_ahead_auto_ids(1);
            } else if ui.button("Stop").clicked() {
                self.session.cancel();
            }
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                read_only(ui, view, &self.session);
                let Some(change) = &view.theirs else {
                    return;
                };
                ui.separator();
                let own = view.running().is_some() && !theirs;
                let undo = ui.add_enabled(!own, egui::Button::new("Undo AI changes"));
                let about = "Goes back to how you left it. This is a step of its own, which \
                             Undo takes back";
                if undo.on_hover_text(about).clicked() {
                    self.send(Action::UndoAi);
                }
                if ui.button("Show").clicked() {
                    self.show_theirs(view);
                }
                let text = changed(change.names.len(), change.model);
                ui.add(Label::new(colored(text, colors.notice)).truncate());
            });
        });
    }

    fn show_theirs(&mut self, view: &View) {
        if view.rows.iter().any(|row| row.by_ai) {
            self.parameters.filter.clear();
            self.parameters.only = Only::Ai;
            self.look_into(Side::All);
        } else {
            self.drawer = Drawer::History;
            self.set_drawer(true);
        }
    }

    pub(super) fn pointed(&mut self, ui: &mut Ui, view: &View, pointed: &Pointed, colors: &Colors) {
        let patterns = &view.snapshot.experiment.patterns;
        let place = match &pointed.target {
            Target::Parameter(name) => view.snapshot.params.contains_key(name).then(|| {
                let shown = self.settings.notation.of(&view.snapshot.experiment, name);
                shown.name.replace('/', " ▸ ")
            }),
            Target::Range { pattern, range } => {
                let known = patterns.iter().any(|known| known.name == *pattern);
                known.then(|| format!("{pattern} {} to {}", range[0], range[1]))
            }
        };
        ui.horizontal(|ui| {
            let close = ui.button("×");
            name(ui.ctx(), close.id, "Dismiss what the AI pointed at");
            if close.clicked() {
                self.session.point_at_nothing();
            }
            let there = ui.add_enabled(place.is_some(), egui::Button::new("Go there"));
            if let Some(place) = &place {
                let there = there.on_hover_text(place);
                if there.clicked() {
                    self.go_to(ui.ctx(), view, &pointed.target, 1.0);
                }
            }
            let text = colored(format!("AI: {}", pointed.words), colors.notice);
            ui.add(Label::new(text).wrap());
        });
    }

    /// Shows a range with `around` times its width on both sides.
    pub(super) fn go_to(&mut self, ctx: &egui::Context, view: &View, target: &Target, around: f64) {
        match target {
            Target::Parameter(name) => self.go(ctx, view, Go::Parameter(name.clone())),
            Target::Range { pattern, range } => {
                let mut patterns = view.snapshot.experiment.patterns.iter();
                if let Some(index) = patterns.position(|known| known.name == *pattern) {
                    let beside = around * (range[1] - range[0]);
                    self.plot.go_to(index, range[0] - beside, range[1] + beside);
                }
            }
        }
        ctx.request_repaint();
    }

    /// Tells what is in sight, for an AI that asks.
    pub(super) fn tell(&mut self, view: &View, shown: bool) {
        let patterns = &view.snapshot.experiment.patterns;
        let pattern = patterns.get(self.plot.pattern).filter(|_| shown);
        let (from, to) = self.plot.range();
        let field = self.edits.typing();
        let field = field.and_then(|key| Some(key.rsplit_once(' ')?.0));
        let seen = Seen {
            step: self.title().into(),
            pattern: pattern.map(|pattern| pattern.name.clone()),
            range: pattern.map(|_| [from, to]),
            parameter: field
                .filter(|name| view.snapshot.params.contains_key(*name))
                .map(String::from),
            notation: self.settings.notation.word().into(),
        };
        if self.seen.as_ref() != Some(&seen) {
            self.session.look(seen.clone());
            self.seen = Some(seen);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_words_name_what_an_ai_changed() {
        let words = |count, model| changed(count, model);
        assert!(words(1, false).starts_with("AI changed 1 parameter since"));
        assert!(words(3, false).starts_with("AI changed 3 parameters since"));
        assert!(words(3, true).starts_with("AI changed 3 parameters and the model since"));
        assert!(words(0, true).starts_with("AI changed the model since"));
    }
}
