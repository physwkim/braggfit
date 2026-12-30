use crate::engine::State;
use crate::project::Command;
use egui::{Align, Layout, Ui};
use egui_extras::{Column, TableBuilder};

use super::Request;
use super::desk::{Desk, colored, name, parameter_name};
use crate::gui::cells;
use crate::gui::notation::Notation;
use crate::gui::session::Place;
use crate::gui::steps::Turn;
use crate::gui::table::{self, Only, Row};
use crate::gui::words;

#[derive(Default)]
pub struct Parameters {
    pub filter: String,
    pub only: Only,
}

const ROW: f32 = 22.0;

impl Parameters {
    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        place: &Place,
        requests: &mut Vec<Request>,
    ) {
        let rows = &desk.view.rows;
        let theirs = desk.view.theirs.is_some();
        if self.only == Only::Ai && !theirs {
            self.only = Only::All;
        }
        ui.horizontal(|ui| {
            let edit = egui::TextEdit::singleline(&mut self.filter);
            let edit = edit.hint_text("name, or * pattern").desired_width(170.0);
            let response = ui.add(edit);
            name(ui.ctx(), response.id, "filter");
            if ui.button("×").on_hover_text("Show all names").clicked() {
                self.filter.clear();
            }
            for (only, text) in [
                (Only::All, "all"),
                (Only::Free, "refined"),
                (Only::Remarked, "⚠ remarks"),
            ] {
                ui.selectable_value(&mut self.only, only, text);
            }
            if theirs {
                let choice = ui.selectable_value(&mut self.only, Only::Ai, "by AI");
                choice.on_hover_text("What an AI changed since your last action");
            }
        });
        let experiment = &desk.view.snapshot.experiment;
        let found = table::filter(rows, &self.filter, self.only, experiment, desk.notation);
        ui.horizontal(|ui| {
            let free = |row: &&Row| matches!(row.state, State::Free { .. });
            let count = rows.iter().filter(free).count();
            let text = format!("{} of {} shown, {count} refined", found.len(), rows.len());
            ui.label(colored(text, desk.colors.muted));
            turn_all(ui, desk, place, &found, ["Refine shown", "Fix shown"]);
        });
        if desk.notation != Notation::BraggFit {
            head(ui, desk, desk.notation.widths());
        }
        ui.add_space(4.0);
        let height = ui.available_height();
        Self::table(ui, desk, place, &found, "parameters", height, requests);
    }

    /// The rows at the positions `found`.
    pub fn table(
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        place: &Place,
        found: &[usize],
        salt: &str,
        height: f32,
        requests: &mut Vec<Request>,
    ) {
        let view = desk.view;
        // The last column is the only one that grows with the panel.
        let at = |name: &str| {
            found
                .iter()
                .position(|index| view.rows[*index].name == name)
        };
        let marked = desk.found.and_then(|(name, _)| at(name));
        let pointed = desk.pointed().and_then(|(name, _)| at(name));
        let mut table = TableBuilder::new(ui);
        if let (Some(row), Some((_, true))) = (marked, desk.found) {
            table = table.scroll_to_row(row, Some(Align::Center));
        }
        table
            .id_salt(salt)
            .striped(true)
            .auto_shrink([false, true])
            .max_scroll_height(height)
            .cell_layout(Layout::left_to_right(Align::Center))
            .column(Column::exact(22.0))
            .column(
                Column::initial(120.0)
                    .at_least(80.0)
                    .clip(true)
                    .resizable(true),
            )
            .column(Column::exact(90.0))
            .column(Column::exact(56.0))
            .column(Column::exact(90.0))
            .column(Column::remainder().clip(true))
            .header(20.0, |mut header| {
                for text in ["", "name", "value", "esd", "limits or =", "remarks"] {
                    header.col(|ui| {
                        ui.label(colored(text, desk.colors.muted));
                    });
                }
            })
            .body(|body| {
                body.rows(ROW, found.len(), |mut line| {
                    line.set_selected([marked, pointed].contains(&Some(line.index())));
                    let row = &view.rows[found[line.index()]];
                    Self::row(&mut line, row, desk, place, requests);
                });
            });
    }

    fn row(
        line: &mut egui_extras::TableRow<'_, '_>,
        row: &Row,
        desk: &mut Desk<'_>,
        place: &Place,
        requests: &mut Vec<Request>,
    ) {
        let shown = desk.shown(&row.name);
        let parameter = &shown.name;
        line.col(|ui| {
            if let State::Tied(formula) = &row.state {
                ui.label("=").on_hover_text(format!("tied: = {formula}"));
                return;
            }
            let mut free = matches!(row.state, State::Free { .. });
            let response = ui.checkbox(&mut free, "");
            name(ui.ctx(), response.id, &format!("refine {parameter}"));
            if response
                .on_hover_text(words::REFINE.text(desk.language))
                .changed()
            {
                let next = match free {
                    true => table::freed(&desk.view.history, &place.stages, &row.name),
                    false => State::Fixed,
                };
                desk.change(vec![state(row, next)]);
            }
        });
        line.col(|ui| {
            let response = parameter_name(ui, desk, &row.name, egui::Sense::click());
            response.context_menu(|ui| Self::menu(ui, row, desk, requests));
        });
        // The key says which parameter it is, whatever it is called now.
        let value = format!("{} value", row.name);
        let limits = format!("{} limits", row.name);
        line.col(|ui| {
            let label = format!("{parameter} value");
            let text = cells::value(shown.value(row.value), shown.esd(row.esd));
            desk.edit(ui, &value, &label, &text, f32::INFINITY, |text| {
                Ok(vec![Command::Set {
                    name: row.name.clone(),
                    value: shown.ours(cells::parse_value(text)?),
                }])
            });
        });
        line.col(|ui| {
            ui.label(cells::uncertainty(shown.esd(row.esd)));
        });
        line.col(|ui| {
            let label = format!("{parameter} limits");
            let text = cells::limits(&shown.state(&row.state));
            let response = desk.edit(ui, &limits, &label, &text, f32::INFINITY, |text| {
                let next = cells::parse_limits(text, &row.state)?;
                Ok(vec![state(row, shown.our_state(&next))])
            });
            response.on_hover_text(words::LIMITS.text(desk.language));
        });
        line.col(|ui| {
            if let Some((_, words)) = desk.pointed().filter(|(name, _)| *name == row.name) {
                let label = egui::Label::new(colored(format!("AI: {words}"), desk.colors.notice));
                ui.add(label.truncate()).on_hover_text(words);
                return;
            }
            if let Some(theirs) = desk.view.theirs.as_ref().filter(|_| row.by_ai) {
                let mark = ui.label(colored("AI", desk.colors.notice).strong());
                mark.on_hover_text(match theirs.before.params.get(&row.name) {
                    None => "An AI added this".to_owned(),
                    Some(before) => {
                        let value = cells::value(shown.value(before.value), None);
                        let state = cells::limits(&shown.state(&before.state));
                        let state = match before.state == row.state {
                            true => String::new(),
                            false => format!(", {state}"),
                        };
                        format!("An AI changed this. Before: {value}{state}")
                    }
                });
            }
            let refused = [&value, &limits];
            let refused = refused.iter().find_map(|key| desk.edits.refused(key));
            let (text, color) = match refused {
                Some(refused) => (refused.reason.clone(), desk.colors.critical),
                None => {
                    let remarks = row.remarks(|name| desk.shown(name).name);
                    (remarks.join("; "), desk.colors.warning)
                }
            };
            if !text.is_empty() {
                let label = egui::Label::new(colored(format!("⚠ {text}"), color)).truncate();
                ui.add(label).on_hover_text(text);
            }
        });
    }

    fn menu(ui: &mut Ui, row: &Row, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        if ui.button("Copy the name").clicked() {
            ui.ctx().copy_text(row.name.clone());
            ui.close();
        }
        if let Some((group, _)) = row.name.rsplit_once('/')
            && ui.button(format!("Show {group}/*")).clicked()
        {
            requests.push(Request::Parameters(format!("{group}/*")));
            ui.close();
        }
        for own in table::own_names(&desk.view.snapshot, &row.name) {
            let (pattern, _) = own.split_once('/').unwrap_or_default();
            if ui
                .button(format!("Give {pattern} a value of its own"))
                .clicked()
            {
                desk.change(vec![Command::Set {
                    name: own.clone(),
                    value: row.value,
                }]);
                ui.close();
            }
        }
        if table::is_own(&desk.view.snapshot, &row.name)
            && ui.button("Share the value of the others again").clicked()
        {
            desk.change(vec![Command::Share {
                name: row.name.clone(),
            }]);
            ui.close();
        }
    }
}

/// The notation of the values below, and what it leaves as it is.
pub fn head(ui: &mut Ui, desk: &Desk<'_>, text: &str) {
    let label = ui.add(egui::Label::new(colored(text, desk.colors.muted)).wrap());
    if let Some(texts) = desk.notation.texts() {
        label.on_hover_text(texts);
    }
}

/// The buttons that free and fix all rows at the positions `shown`.
pub fn turn_all(
    ui: &mut Ui,
    desk: &Desk<'_>,
    place: &Place,
    shown: &[usize],
    [refine, fix]: [&str; 2],
) {
    let those = |wanted: fn(&State) -> bool| -> Vec<usize> {
        let found = shown.iter().copied();
        let found = found.filter(|index| wanted(&desk.view.rows[*index].state));
        found.collect()
    };
    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
        let free = those(|state| matches!(state, State::Free { .. }));
        let fixed = those(|state| matches!(state, State::Fixed));
        for (text, turned) in [(fix, Turn::Fix(free)), (refine, Turn::Refine(fixed))] {
            let (Turn::Fix(rows) | Turn::Refine(rows)) = &turned;
            let button = egui::Button::new(text);
            if ui.add_enabled(!rows.is_empty(), button).clicked() {
                turn(desk, place, &turned);
            }
        }
    });
}

pub fn turn(desk: &Desk<'_>, place: &Place, turn: &Turn) {
    let row = |index: &usize| &desk.view.rows[*index];
    let commands = match turn {
        Turn::Fix(rows) => rows.iter().map(|i| state(row(i), State::Fixed)).collect(),
        Turn::Refine(rows) => {
            let freed = |row: &Row| table::freed(&desk.view.history, &place.stages, &row.name);
            let rows = rows.iter().map(row);
            rows.map(|row| state(row, freed(row))).collect()
        }
    };
    desk.change(commands);
}

fn state(row: &Row, state: State) -> Command {
    Command::SetState {
        name: row.name.clone(),
        state,
    }
}
