use egui::{Align, Layout, Ui};
use egui_extras::{Column, TableBuilder};
use hrpd_engine::State;
use hrpd_project::Command;

use super::desk::{Desk, colored, name};
use crate::cells;
use crate::session::Place;
use crate::table::{self, Only, Row};

#[derive(Default)]
pub struct Parameters {
    pub filter: String,
    pub only: Only,
}

const ROW: f32 = 22.0;

impl Parameters {
    pub fn show(&mut self, ui: &mut Ui, desk: &mut Desk<'_>, place: &Place) {
        let rows = &desk.view.rows;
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
        });
        let found = table::filter(rows, &self.filter, self.only);
        ui.horizontal(|ui| {
            let free = |row: &&Row| matches!(row.state, State::Free { .. });
            let count = rows.iter().filter(free).count();
            let text = format!("{} of {} shown, {count} refined", found.len(), rows.len());
            ui.label(colored(text, desk.colors.muted));
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                let shown = || found.iter().map(|index| &rows[*index]);
                let text = "Fix shown";
                let some = shown().any(|row| free(&row));
                if ui.add_enabled(some, egui::Button::new(text)).clicked() {
                    let fixed = shown().filter(free).map(|row| state(row, State::Fixed));
                    desk.change(fixed.collect());
                }
                let is_fixed = |row: &&Row| matches!(row.state, State::Fixed);
                let some = shown().any(|row| is_fixed(&row));
                if ui
                    .add_enabled(some, egui::Button::new("Refine shown"))
                    .clicked()
                {
                    let freed = shown().filter(is_fixed).map(|row| {
                        let state_ = table::freed(&desk.view.history, &place.stages, &row.name);
                        state(row, state_)
                    });
                    desk.change(freed.collect());
                }
            });
        });
        ui.add_space(4.0);
        let height = ui.available_height();
        // The last column is the only one that grows with the panel.
        TableBuilder::new(ui)
            .id_salt("parameters")
            .striped(true)
            .auto_shrink(false)
            .max_scroll_height(height)
            .cell_layout(Layout::left_to_right(Align::Center))
            .column(Column::exact(22.0))
            .column(
                Column::initial(150.0)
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
                    let row = &rows[found[line.index()]];
                    self.row(&mut line, row, desk, place);
                });
            });
    }

    fn row(
        &mut self,
        line: &mut egui_extras::TableRow<'_, '_>,
        row: &Row,
        desk: &mut Desk<'_>,
        place: &Place,
    ) {
        let parameter = &row.name;
        line.col(|ui| {
            if let State::Tied(formula) = &row.state {
                ui.label("=").on_hover_text(format!("tied: = {formula}"));
                return;
            }
            let mut free = matches!(row.state, State::Free { .. });
            let response = ui.checkbox(&mut free, "");
            name(ui.ctx(), response.id, &format!("refine {parameter}"));
            if response.on_hover_text("refine").changed() {
                let next = match free {
                    true => table::freed(&desk.view.history, &place.stages, parameter),
                    false => State::Fixed,
                };
                desk.change(vec![state(row, next)]);
            }
        });
        line.col(|ui| {
            let label = egui::Label::new(parameter).truncate();
            let response = ui.add(label.sense(egui::Sense::click()));
            response.context_menu(|ui| self.menu(ui, row, desk));
        });
        let value = format!("{parameter} value");
        let limits = format!("{parameter} limits");
        line.col(|ui| {
            let shown = cells::value(row.value, row.esd);
            desk.edit(ui, &value, &value, &shown, f32::INFINITY, |text| {
                Ok(vec![Command::Set {
                    name: parameter.clone(),
                    value: cells::parse_value(text)?,
                }])
            });
        });
        line.col(|ui| {
            ui.label(cells::uncertainty(row.esd));
        });
        line.col(|ui| {
            let shown = cells::limits(&row.state);
            let response = desk.edit(ui, &limits, &limits, &shown, f32::INFINITY, |text| {
                Ok(vec![state(row, cells::parse_limits(text, &row.state)?)])
            });
            response.on_hover_text(
                "0 to 1, from 0 or to 1 limits the refined value.\n\
                 A uiso stops at 0 unless it has a limit below it, as in from -0.02.\n\
                 = 2 * {LaB6/a} + 1 ties it to other parameters.\n\
                 Nothing takes the limits or the formula away.",
            );
        });
        line.col(|ui| {
            let refused = [&value, &limits];
            let refused = refused.iter().find_map(|key| desk.edits.refused(key));
            let (text, color) = match refused {
                Some(refused) => (refused.reason.clone(), desk.colors.critical),
                None => (row.remarks().join("; "), desk.colors.warning),
            };
            if !text.is_empty() {
                let label = egui::Label::new(colored(format!("⚠ {text}"), color)).truncate();
                ui.add(label).on_hover_text(text);
            }
        });
    }

    fn menu(&mut self, ui: &mut Ui, row: &Row, desk: &Desk<'_>) {
        if ui.button("Copy the name").clicked() {
            ui.ctx().copy_text(row.name.clone());
            ui.close();
        }
        if let Some((group, _)) = row.name.rsplit_once('/')
            && ui.button(format!("Show {group}/*")).clicked()
        {
            self.filter = format!("{group}/*");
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

fn state(row: &Row, state: State) -> Command {
    Command::SetState {
        name: row.name.clone(),
        state,
    }
}
