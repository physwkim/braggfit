use crate::project::Command;
use egui::accesskit::Role;
use egui::{Align, ComboBox, Grid, Layout, Ui, WidgetInfo};
use egui_extras::{Column, TableBuilder};

use super::desk::{Desk, colored, name};
use crate::gui::session::{SnapshotId, Source};
use crate::gui::table::{self, Line};

#[derive(Default)]
pub struct History {
    /// `None` for the current one.
    pub chosen: Option<SnapshotId>,
    /// `None` for the one before `chosen`.
    pub against: Option<SnapshotId>,
}

impl History {
    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        ui.columns(2, |columns| {
            self.list(&mut columns[0], desk);
            self.compare(&mut columns[1], desk);
        });
    }

    fn list(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let current = desk.view.now();
        let id = |line: &Line| SnapshotId {
            revision: line.revision,
            ..current
        };
        let known = |id: &SnapshotId| desk.view.at(*id).is_some();
        self.chosen = self.chosen.filter(known);
        self.against = self.against.filter(known);
        let chosen = self.chosen.unwrap_or(current);
        let height = ui.available_height() - 28.0;
        TableBuilder::new(ui)
            .id_salt("history")
            .striped(true)
            .sense(egui::Sense::click())
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .auto_shrink(false)
            .cell_layout(Layout::left_to_right(Align::Center))
            .column(Column::exact(34.0))
            .column(Column::exact(54.0))
            .column(Column::remainder().clip(true))
            .column(Column::exact(58.0))
            .column(Column::exact(58.0))
            .header(20.0, |mut header| {
                for text in ["", "by", "what", "Rwp %", "Chi2"] {
                    header.col(|ui| {
                        ui.label(colored(text, desk.colors.muted));
                    });
                }
            })
            .body(|body| {
                let lines = &desk.view.lines;
                body.rows(20.0, lines.len(), |mut row| {
                    // The latest is on top.
                    let line = &lines[lines.len() - 1 - row.index()];
                    row.set_selected(id(line) == chosen);
                    let number = |value: Option<f64>| {
                        value.map_or_else(String::new, |value| format!("{value:.2}"))
                    };
                    let cells = [
                        line.revision.to_string(),
                        table::author(line.author).into(),
                        line.what(desk.notation),
                        number(line.rwp_percent),
                        number(line.chi2),
                    ];
                    for text in cells {
                        row.col(|ui| {
                            let label = egui::Label::new(&text).truncate().selectable(false);
                            ui.add(label);
                        });
                    }
                    let response = row.response();
                    response.widget_info(|| {
                        let label = format!("snapshot {}", line.revision);
                        let selected = id(line) == chosen;
                        WidgetInfo::selected(Role::Row, true, selected, label)
                    });
                    if response
                        .on_hover_ui(|ui| {
                            ui.label(line.all(desk.notation));
                        })
                        .clicked()
                    {
                        self.chosen = (id(line) != current).then_some(id(line));
                    }
                });
            });
    }

    fn compare(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let current = desk.view.now();
        let id = |revision| SnapshotId {
            revision,
            ..current
        };
        let chosen = self.chosen.unwrap_or(current);
        let source = |id| match id == current {
            true => Source::Current,
            false => Source::Revision(id),
        };
        ui.horizontal(|ui| {
            ui.strong(format!("Snapshot {}", chosen.revision));
            if ui.button("Show its curves").clicked() {
                desk.session.show(source(chosen));
            }
            let back = egui::Button::new("Go back to it");
            if ui.add_enabled(chosen != current, back).clicked() {
                desk.change(vec![Command::Restore {
                    revision: chosen.revision,
                }]);
                self.chosen = None;
            }
        });
        let before = desk.view.lines.iter().map(|line| line.revision);
        let before = before
            .take_while(|revision| *revision < chosen.revision)
            .last();
        let against = self.against.or(before.map(id)).unwrap_or(chosen);
        ui.horizontal(|ui| {
            ui.label("Changes since");
            let combo = ComboBox::from_id_salt("against").width(70.0);
            let response = combo
                .selected_text(against.revision.to_string())
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut self.against, None, "the one before");
                    for line in &desk.view.lines {
                        let text = line.revision.to_string();
                        ui.selectable_value(&mut self.against, Some(id(line.revision)), text);
                    }
                });
            name(ui.ctx(), response.response.id, "compare with");
            let overlay = ui.add_enabled(against != chosen, egui::Button::new("Overlay"));
            let overlay = overlay.on_hover_text("Draws the calculated curves of both");
            if overlay.clicked() {
                desk.session.show(source(chosen));
                desk.session.overlay(Some(against));
            }
        });
        let (Some(from), Some(to)) = (desk.view.at(against), desk.view.at(chosen)) else {
            return;
        };
        let differences = table::differences(from, to, desk.notation);
        if differences.is_empty() {
            ui.label(colored("no difference", desk.colors.muted));
            return;
        }
        egui::ScrollArea::both().auto_shrink(false).show(ui, |ui| {
            Grid::new("differences")
                .striped(true)
                .spacing([14.0, 4.0])
                .show(ui, |ui| {
                    for text in [
                        "".into(),
                        format!("in {}", against.revision),
                        format!("in {}", chosen.revision),
                    ] {
                        ui.label(colored(text, desk.colors.muted));
                    }
                    ui.end_row();
                    for change in differences {
                        ui.label(change.name);
                        ui.label(change.before);
                        ui.label(change.after);
                        ui.end_row();
                    }
                });
        });
    }
}
