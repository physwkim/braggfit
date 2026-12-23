use std::path::PathBuf;

use egui::{ComboBox, Grid, ScrollArea, Ui, vec2};
use egui_extras::{Column, TableBuilder};
use hrpd_project::{End, Frames, Method, Sequence as Order, Start};
use rsplot::{CurveSpec, ErrorBars, LineStyle, Plot1D, Symbol, YAxis};

use super::desk::{Desk, colored, long_name, name};
use super::{Purpose, Request, method_choice};
use crate::notation::Notation;
use crate::plot;
use crate::runs;
use crate::session::{Action, Subject};
use crate::table;

pub struct Sequence {
    files: Vec<PathBuf>,
    /// In the files together.
    patterns: usize,
    /// Of each file with more than one, as [`Frames`] reads them.
    frames: String,
    pub pattern: Option<String>,
    pub method: Method,
    pub start: Start,
    pub table: Option<PathBuf>,
    /// Drawn against the number of the file.
    pub parameter: Option<String>,
    trend: Plot1D,
    drawn: Option<(u64, usize, String, Notation, bool)>,
}

impl Sequence {
    pub fn new(render: &egui_wgpu::RenderState) -> Self {
        let mut trend = plot::new_plot(render, 3);
        trend.set_graph_x_label("file");
        Self {
            files: Vec::new(),
            patterns: 0,
            frames: String::new(),
            pattern: None,
            method: Method::Rietveld,
            start: Start::Last,
            table: None,
            parameter: None,
            trend,
            drawn: None,
        }
    }

    pub fn set_files(&mut self, files: Vec<PathBuf>) {
        // One that cannot be read fails in its turn.
        let counts = files.iter().map(|path| hrpd_io::frames(path).unwrap_or(1));
        self.patterns = counts.sum();
        self.files = files;
    }

    fn chosen_frames(&self) -> Result<Option<Frames>, String> {
        match self.frames.trim() {
            _ if self.patterns == self.files.len() => Ok(None),
            "" => Ok(None),
            text => text.parse().map(Some),
        }
    }

    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        ui.columns(3, |columns| {
            let [form, table, trend] = columns else {
                return;
            };
            // Columns stretch what is in them.
            form.vertical(|ui| self.form(ui, desk, requests));
            self.results(table, trend, desk);
        });
    }

    fn form(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let patterns = &desk.view.snapshot.experiment.patterns;
        self.pattern = self
            .pattern
            .take()
            .filter(|chosen| patterns.iter().any(|member| member.name == *chosen))
            .or_else(|| patterns.first().map(|member| member.name.clone()));
        Grid::new("sequence form")
            .num_columns(2)
            .spacing([10.0, 6.0])
            .show(ui, |ui| {
                ui.label("Files");
                ui.horizontal(|ui| {
                    if ui.button("Choose files…").clicked() {
                        requests.push(Request::Files(Purpose::SequenceFiles));
                    }
                    let list: Vec<_> = self.files.iter().map(|p| p.display().to_string()).collect();
                    ui.label(format!("{} chosen", list.len()))
                        .on_hover_text(list.join("\n"));
                });
                ui.end_row();
                if self.patterns > self.files.len() {
                    ui.label("Frames");
                    ui.horizontal(|ui| {
                        let edit = egui::TextEdit::singleline(&mut self.frames);
                        let edit = edit.hint_text("all, or 1 to 500 by 10");
                        let response = ui.add(edit.desired_width(150.0));
                        name(ui.ctx(), response.id, "frames of the series");
                        let count = format!("of {}", self.patterns);
                        ui.label(colored(count, desk.colors.muted));
                    });
                    ui.end_row();
                }
                if patterns.len() > 1 {
                    ui.label("In place of");
                    let chosen = self.pattern.clone().unwrap_or_default();
                    let combo = ComboBox::from_id_salt("sequence pattern").selected_text(chosen);
                    let response = combo.show_ui(ui, |ui| {
                        for member in patterns {
                            let value = Some(member.name.clone());
                            ui.selectable_value(&mut self.pattern, value, &member.name);
                        }
                    });
                    name(ui.ctx(), response.response.id, "pattern of the series");
                    ui.end_row();
                }
                ui.label("Method");
                method_choice(ui, "sequence method", &mut self.method);
                ui.end_row();
                ui.label("Each starts at");
                ui.horizontal(|ui| {
                    let last = "the last good result";
                    ui.radio_value(&mut self.start, Start::Last, last);
                    ui.radio_value(&mut self.start, Start::Initial, "the present model");
                });
                ui.end_row();
                ui.label("Table");
                ui.horizontal(|ui| {
                    if ui.button("Write to…").clicked() {
                        requests.push(Request::Files(Purpose::SequenceTable));
                    }
                    match &self.table {
                        None => {
                            ui.label(colored("not written", desk.colors.muted));
                        }
                        Some(path) => {
                            let file = path.file_name().unwrap_or_default().to_string_lossy();
                            let shown = path.display().to_string();
                            let file = table::shortened(&file, |text| text.chars().count() <= 24);
                            ui.label(file.as_ref()).on_hover_text(shown);
                            if ui.button("×").clicked() {
                                self.table = None;
                            }
                        }
                    }
                });
                ui.end_row();
            });
        let frames = self.chosen_frames();
        if let Err(reason) = &frames {
            ui.label(colored(format!("⚠ {reason}"), desk.colors.critical));
        }
        let ready = desk.view.running().is_none() && !self.files.is_empty() && frames.is_ok();
        if let (true, Ok(frames)) = (
            ui.add_enabled(ready, egui::Button::new("Refine all files"))
                .clicked(),
            frames,
        ) {
            let order = Order {
                method: self.method,
                pattern: self.pattern.clone(),
                files: self.files.clone(),
                frames,
                start: self.start,
                table: self.table.clone(),
            };
            let base = desk.view.snapshot.revision;
            let action = Action::Sequence(order);
            desk.session.send(action, base, Subject::Window);
        }
    }

    fn results(&mut self, ui: &mut Ui, trend: &mut Ui, desk: &Desk<'_>) {
        let Some(job) = &desk.view.sequence else {
            ui.label(colored("No series was refined yet.", desk.colors.muted));
            return;
        };
        let rows = runs::rows(job);
        let accepted = rows.iter().filter(|row| row.accepted).count();
        let done = format!(
            "{} of {} {}, {accepted} accepted",
            rows.len(),
            job.file_count,
            runs::what(job)
        );
        match &job.end {
            Some(End::Sequence {
                cancelled: true, ..
            }) => {
                let text = format!("⚠ cancelled after {done}");
                ui.label(colored(text, desk.colors.critical));
            }
            Some(End::Failed(reason)) => {
                ui.label(colored(format!("⚠ {reason}"), desk.colors.critical));
            }
            Some(End::Sequence {
                table: Some(reason),
                ..
            }) => {
                let text = format!("⚠ {done}; the table was not written: {reason}");
                ui.label(colored(text, desk.colors.critical));
            }
            _ => {
                ui.label(done);
            }
        }
        let names = runs::names(job);
        let known = |name: &String| names.contains(name);
        self.parameter = self.parameter.take().filter(known);
        let chosen = self.parameter.clone().or_else(|| names.first().cloned());
        let height = ui.available_height() - 28.0;
        TableBuilder::new(ui)
            .id_salt("files")
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .auto_shrink(false)
            .column(Column::exact(30.0))
            .column(Column::initial(100.0).clip(true).resizable(true))
            .column(Column::exact(58.0))
            .column(Column::exact(58.0))
            .column(Column::exact(90.0))
            .column(Column::remainder().clip(true))
            .header(20.0, |mut header| {
                let parameter = chosen.as_deref().map(|name| desk.shown(name).name);
                let parameter = parameter.as_deref().unwrap_or("");
                for text in ["", "file", "Rwp %", "Chi2", parameter, ""] {
                    header.col(|ui| {
                        let text = colored(text, desk.colors.muted);
                        ui.add(egui::Label::new(text).truncate());
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, rows.len(), |mut line| {
                    let index = line.index();
                    let row = &rows[index];
                    let number = |value: Option<f64>| {
                        value.map_or_else(String::new, |value| format!("{value:.2}"))
                    };
                    let value = chosen
                        .as_deref()
                        .and_then(|c| runs::value(&job.files[index], c));
                    line.col(|ui| {
                        ui.label((index + 1).to_string());
                    });
                    line.col(|ui| {
                        long_name(ui, &row.name, egui::Sense::hover());
                    });
                    let texts = [
                        number(row.rwp_percent),
                        number(row.chi2),
                        value.map_or_else(String::new, |(value, esd)| {
                            let shown = desk.shown(chosen.as_deref().unwrap_or(""));
                            crate::cells::value(shown.value(value), shown.esd(esd))
                        }),
                    ];
                    for text in texts {
                        line.col(|ui| {
                            ui.add(egui::Label::new(text).truncate());
                        });
                    }
                    line.col(|ui| {
                        if let Some(reason) = &row.reason {
                            let text = colored(format!("⚠ {reason}"), desk.colors.critical);
                            ui.add(egui::Label::new(text).truncate())
                                .on_hover_text(reason);
                        } else if !row.notes.is_empty() {
                            let notes = row.notes.join("\n");
                            let text = colored(notes.replace('\n', "; "), desk.colors.notice);
                            ui.add(egui::Label::new(text).truncate())
                                .on_hover_text(notes);
                        }
                    });
                });
            });
        let Some(chosen) = chosen else {
            return;
        };
        let ui = trend;
        let shown = desk.shown(&chosen);
        ui.horizontal(|ui| {
            ui.label("Plot");
            let combo = ComboBox::from_id_salt("trend").width(150.0);
            let response = combo.selected_text(&shown.name).show_ui(ui, |ui| {
                ScrollArea::vertical().show(ui, |ui| {
                    for name in &names {
                        if ui
                            .selectable_label(*name == chosen, desk.shown(name).name)
                            .clicked()
                        {
                            self.parameter = Some(name.clone());
                        }
                    }
                });
            });
            name(ui.ctx(), response.response.id, "parameter to plot");
            ui.label("against the file, with its esd");
        });
        let mut series = runs::series(job, &chosen);
        for value in series.value.iter_mut().chain(&mut series.esd) {
            *value = shown.value(*value);
        }
        let dark = ui.visuals().dark_mode;
        let wanted = (job.id, job.files.len(), shown.name, desk.notation, dark);
        if self.drawn.as_ref() != Some(&wanted) {
            plot::paint(&mut self.trend, desk.colors);
            self.trend.clear();
            let color = desk.colors.observed;
            let mut spec = CurveSpec::new(&series.file, &series.value, color);
            spec.line_style = LineStyle::None;
            spec.symbol = Some(Symbol::Circle);
            spec.symbol_size = 7.0;
            spec.y_error = Some(ErrorBars::PerPoint(series.esd.clone()));
            self.trend.add_curve_spec(spec);
            self.trend
                .set_graph_x_limits(0.5, job.file_count as f64 + 0.5);
            if let Some((low, high)) = runs::height(&series) {
                self.trend.set_graph_y_limits(low, high, YAxis::Left);
            }
            self.trend.set_graph_y_label(&wanted.2, YAxis::Left);
            self.drawn = Some(wanted);
        }
        let size = vec2(ui.available_width(), ui.available_height().max(120.0));
        let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
        let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rect));
        plot::fit_margins(&mut self.trend, size, plot::LEFT, 40.0);
        self.trend.show(&mut inner);
    }
}
