use std::path::PathBuf;

use crate::mcp::view::parse_list;
use crate::project::{
    End, FileEnd, FileList, FilesOf, Frames, Method, NUMBER, RWP, RWP_FACTOR, Sequence as Order,
    Start, XAxis,
};
use egui::{ComboBox, Grid, ScrollArea, Ui, vec2};
use egui_extras::{Column, TableBuilder};
use rsplot::{CurveSpec, ErrorBars, LineStyle, Plot1D, Symbol, YAxis};

use super::desk::{Desk, colored, long_name, name};
use super::{Purpose, Request, method_choice};
use crate::gui::cells;
use crate::gui::notation::Notation;
use crate::gui::picture::span;
use crate::gui::plot;
use crate::gui::runs;
use crate::gui::session::{Action, Export, Source, Subject};
use crate::gui::table;

pub struct Sequence {
    files: Vec<PathBuf>,
    /// In the files together.
    patterns: usize,
    /// Of each file with more than one, as [`Frames`] reads them.
    frames: String,
    pub pattern: Option<String>,
    /// Of further patterns, refined together with the files above.
    others: Vec<FilesOf>,
    pub method: Method,
    pub start: Start,
    /// As it is typed.
    rwp_factor: String,
    /// Name, unit and values of what the files do not say, as they are typed.
    x_axis: [String; 3],
    pub table: Option<PathBuf>,
    /// Whether every iteration of every file is kept.
    cycles: bool,
    /// Drawn against the number of the file.
    pub parameter: Option<String>,
    /// What the files say or was given for them, in place of that number.
    pub against: Option<String>,
    trend: Plot1D,
    drawn: Option<(u64, usize, [String; 2], Notation, bool)>,
}

impl Sequence {
    pub fn new(render: &egui_wgpu::RenderState) -> Self {
        let trend = plot::new_plot(render, 3);
        Self {
            files: Vec::new(),
            patterns: 0,
            frames: String::new(),
            pattern: None,
            others: Vec::new(),
            method: Method::Rietveld,
            start: Start::Last,
            rwp_factor: RWP_FACTOR.to_string(),
            x_axis: Default::default(),
            table: None,
            cycles: false,
            parameter: None,
            against: None,
            trend,
            drawn: None,
        }
    }

    pub fn set_files(&mut self, files: Vec<PathBuf>) {
        // One that cannot be read fails in its turn.
        let counts = files
            .iter()
            .map(|path| crate::io::frames(path).unwrap_or(1));
        self.patterns = counts.sum();
        self.files = files;
    }

    /// A line for several patterns has the file of [`Self::pattern`] first, then those of the
    /// others in the order of `patterns`.
    pub fn set_list(&mut self, list: &FileList, patterns: Vec<String>) -> Result<(), String> {
        let first = self.pattern.clone().or_else(|| patterns.first().cloned());
        let others = patterns
            .into_iter()
            .filter(|name| first.as_ref() != Some(name));
        let mut names: Vec<String> = first.clone().into_iter().chain(others).collect();
        // Those after are not in it and keep their data.
        names.truncate(list.width());
        let (files, others) = list.of_patterns(&names)?;
        self.set_files(files);
        self.others = others;
        self.x_axis = list.x_axis.as_ref().map_or_else(Default::default, |axis| {
            let values: Vec<String> = axis.values.iter().map(ToString::to_string).collect();
            let unit = axis.unit.clone().unwrap_or_default();
            [axis.name.clone(), unit, values.join(" ")]
        });
        Ok(())
    }

    /// Without any the pattern keeps its data.
    pub fn set_files_of(&mut self, pattern: String, files: Vec<PathBuf>) {
        self.others.retain(|other| other.pattern != pattern);
        if !files.is_empty() {
            self.others.push(FilesOf { pattern, files });
        }
    }

    fn chosen_frames(&self) -> Result<Option<Frames>, String> {
        match self.frames.trim() {
            _ if self.patterns == self.files.len() => Ok(None),
            "" => Ok(None),
            text => text.parse().map(Some),
        }
    }

    /// What is to be read of the files.
    pub(super) fn asked(&self) -> Result<super::series::Asked, String> {
        Ok((
            self.files.clone(),
            self.chosen_frames()?,
            self.typed_axis()?.filter(|_| !self.files.is_empty()),
        ))
    }

    pub(super) fn patterns(&self) -> usize {
        self.patterns
    }

    fn typed_axis(&self) -> Result<Option<XAxis>, String> {
        let [name, unit, values] = self.x_axis.each_ref().map(|text| text.trim());
        if [name, unit, values].iter().all(|text| text.is_empty()) {
            return Ok(None);
        }
        let values = parse_list(values)?;
        // The project counts those of chosen frames.
        if self.frames.trim().is_empty() && values.len() != self.patterns {
            let (own, all) = (values.len(), self.patterns);
            return Err(format!("the x axis has {own} values for {all} patterns"));
        }
        if name.is_empty() {
            return Err("the x axis needs a name".into());
        }
        Ok(Some(XAxis {
            name: name.into(),
            unit: (!unit.is_empty()).then(|| unit.into()),
            values,
        }))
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
                    let list = ui.button("List…").on_hover_text(
                        "A text file that names them, one in each line, with its temperature: \
                         run_1.xye T=5K. For several patterns together a line names a file of each",
                    );
                    if list.clicked() {
                        requests.push(Request::Files(Purpose::SequenceList));
                    }
                    let list: Vec<_> = self.files.iter().map(|p| p.display().to_string()).collect();
                    ui.label(format!("{} chosen", list.len()))
                        .on_hover_text(list.join("\n"));
                    let beside = ui.button("Side by side");
                    if beside.on_hover_text("Draws the files together").clicked() {
                        requests.push(Request::SideBySide);
                    }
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
                    self.others_form(ui, patterns, requests);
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
                ui.label("Warn above");
                ui.horizontal(|ui| {
                    let edit = egui::TextEdit::singleline(&mut self.rwp_factor);
                    let response = ui.add(edit.desired_width(40.0));
                    name(ui.ctx(), response.id, "factor of Rwp for a warning");
                    ui.label("times the lowest Rwp so far");
                });
                ui.end_row();
                ui.label("X axis");
                ui.horizontal(|ui| {
                    let [quantity, unit, values] = &mut self.x_axis;
                    for (text, hint, width, about) in [
                        (quantity, "temperature", 96.0, "name of the x axis"),
                        (unit, "K", 28.0, "unit of the x axis"),
                        (values, "paste values", 130.0, "values of the x axis"),
                    ] {
                        let edit = egui::TextEdit::singleline(text).hint_text(hint);
                        let response = ui.add(edit.desired_width(width));
                        name(ui.ctx(), response.id, about);
                        response.on_hover_text(
                            "What the files do not say of themselves: name, unit, and a value for \
                             each file in their order",
                        );
                    }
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
                ui.label("Iterations");
                ui.checkbox(&mut self.cycles, "keep those of every file")
                    .on_hover_text("To export them, choose the file on the right");
                ui.end_row();
            });
        let frames = self.chosen_frames();
        let rwp_factor = cells::parse_value(&self.rwp_factor);
        let x_axis = self.typed_axis();
        let faults = [
            frames.as_ref().err(),
            rwp_factor.as_ref().err(),
            x_axis.as_ref().err().filter(|_| !self.files.is_empty()),
        ];
        for reason in faults.into_iter().flatten() {
            ui.label(colored(format!("⚠ {reason}"), desk.colors.critical));
        }
        let ready = desk.view.running().is_none() && !self.files.is_empty() && frames.is_ok();
        let ready = ready && rwp_factor.is_ok() && x_axis.is_ok();
        let clicked = ui.horizontal(|ui| {
            let refine = egui::Button::new("Refine all files");
            let refine = ui.add_enabled(ready, refine).clicked();
            let ended = desk.view.sequence.as_ref().filter(|job| job.end.is_some());
            let save = ui.add_enabled(ended.is_some(), egui::Button::new("Save table…"));
            let save = save.on_hover_text("The results on the right, as CSV and HDF5");
            if let (true, Some(job)) = (save.clicked(), ended) {
                requests.push(Request::Files(Purpose::TableOf { job: job.id }));
            }
            refine
        });
        self.iterations(ui, desk, requests);
        if let (true, Ok(frames), Ok(rwp_factor), Ok(x_axis)) =
            (clicked.inner, frames, rwp_factor, x_axis)
        {
            self.against = x_axis.as_ref().map(XAxis::title);
            let order = Order {
                method: self.method,
                pattern: self.pattern.clone(),
                files: self.files.clone(),
                others: self.others.clone(),
                frames,
                start: self.start,
                rwp_factor,
                x_axis,
                table: self.table.clone(),
                cycles: self.cycles,
            };
            let base = desk.view.now();
            let action = Action::Sequence(order);
            desk.session.send(action, base, Subject::Window);
        }
    }

    /// Of the file that is shown.
    fn iterations(&self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let Source::File { job, file } = desk.session.wanted().source else {
            return;
        };
        let own = desk.view.sequence.as_ref();
        if !own.is_some_and(|own| own.id == job && own.keeps_cycles) {
            return;
        }
        for member in &desk.view.snapshot.experiment.patterns {
            let pattern = member.name.clone();
            if ui
                .button(format!("Iterations of file {file} in {pattern}…"))
                .clicked()
            {
                let export = Export::CyclesOfFile { job, file, pattern };
                requests.push(Request::Files(Purpose::Export(export)));
            }
        }
    }

    fn others_form(
        &mut self,
        ui: &mut Ui,
        patterns: &[crate::engine::Member],
        requests: &mut Vec<Request>,
    ) {
        let own = self.pattern.clone();
        let further =
            |name: &String| patterns.iter().any(|m| m.name == *name) && own.as_ref() != Some(name);
        self.others.retain(|other| further(&other.pattern));
        for member in patterns.iter().filter(|member| further(&member.name)) {
            ui.label(format!("With files of {}", member.name));
            ui.horizontal(|ui| {
                let pattern = member.name.clone();
                let button = ui.button("Choose…");
                name(ui.ctx(), button.id, &format!("files of {pattern}"));
                if button.clicked() {
                    let pattern = pattern.clone();
                    requests.push(Request::Files(Purpose::SequenceFilesOf { pattern }));
                }
                let chosen = self.others.iter().find(|other| other.pattern == pattern);
                let count = chosen.map(|other| other.files.len());
                match count {
                    None => {
                        ui.label("keeps its data");
                    }
                    Some(count) => {
                        ui.label(format!("{count} chosen"));
                        if ui.button("×").clicked() {
                            self.set_files_of(pattern, Vec::new());
                        }
                    }
                }
            });
            ui.end_row();
        }
    }

    fn results(&mut self, ui: &mut Ui, trend: &mut Ui, desk: &Desk<'_>) {
        let Some(job) = &desk.view.sequence else {
            ui.label(colored("No series was refined yet.", desk.colors.muted));
            return;
        };
        let rows = runs::rows(job);
        let tally = job.tally();
        let done = tally.verdict(job.file_count);
        match &job.end {
            Some(End::Sequence {
                cancelled: true, ..
            }) => {
                let text = format!("Cancelled after {done}");
                ui.label(colored(text, desk.colors.notice));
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
            _ if rows.iter().any(|row| !row.accepted) => {
                ui.label(colored(format!("⚠ {done}"), desk.colors.critical));
            }
            _ if !tally.warned.is_empty() => {
                ui.label(colored(format!("⚠ {done}"), desk.colors.warning));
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
        // The Rwp has a column of its own.
        let beside = chosen.as_deref().filter(|name| *name != RWP);
        let mut table = TableBuilder::new(ui)
            .id_salt(("files", beside.is_some()))
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .auto_shrink(false)
            .column(Column::exact(24.0))
            .column(Column::initial(88.0).clip(true).resizable(true))
            .column(Column::exact(44.0))
            .column(Column::exact(52.0));
        if beside.is_some() {
            table = table.column(Column::exact(78.0));
        }
        table
            .column(Column::remainder().clip(true))
            .header(20.0, |mut header| {
                let fixed = ["", "file", "Rwp %", "Chi2"].map(String::from);
                let parameter = beside.map(|name| desk.shown(name).name);
                for text in fixed.into_iter().chain(parameter).chain([String::new()]) {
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
                    let source = Source::File {
                        job: job.id,
                        file: index + 1,
                    };
                    line.set_selected(desk.session.wanted().source == source);
                    let number = |value: Option<f64>| value.map_or_else(String::new, runs::short);
                    line.col(|ui| {
                        ui.label((index + 1).to_string());
                    });
                    line.col(|ui| {
                        if let FileEnd::Failed(_) = job.files[index].end {
                            long_name(ui, &row.name, egui::Sense::hover());
                            return;
                        }
                        let file = long_name(ui, &row.name, egui::Sense::click());
                        let file = file.on_hover_cursor(egui::CursorIcon::PointingHand);
                        let about = "A click shows its curves and its result";
                        if file.on_hover_text(about).clicked() {
                            desk.session.show(source);
                        }
                    });
                    line.col(|ui| {
                        let text = egui::RichText::new(number(row.rwp_percent));
                        let text = match row.risen {
                            true => text.color(desk.colors.warning).strong(),
                            false => text,
                        };
                        ui.add(egui::Label::new(text).truncate());
                    });
                    let value = beside.map(|name| {
                        let value = runs::value(&job.files[index], name);
                        value.map_or_else(String::new, |(value, esd)| {
                            let shown = desk.shown(name);
                            cells::value(shown.value(value), shown.esd(esd))
                        })
                    });
                    for text in [number(row.chi2)].into_iter().chain(value) {
                        line.col(|ui| {
                            ui.add(egui::Label::new(text).truncate());
                        });
                    }
                    line.col(|ui| {
                        if let Some(reason) = &row.reason {
                            let text = colored(format!("⚠ {reason}"), desk.colors.critical);
                            ui.add(egui::Label::new(text).truncate())
                                .on_hover_text(reason);
                        } else if !row.warnings.is_empty() {
                            let text = format!("⚠ {}", row.warnings.join("; "));
                            ui.add(
                                egui::Label::new(colored(&text, desk.colors.warning)).truncate(),
                            )
                            .on_hover_text(row.warnings.join("\n"));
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
        let mut against = None;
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
            ui.label("against");
            let given = runs::given(job);
            // Before the first file is done nothing is known, and the wish has to outlast that.
            against = self.against.clone().filter(|name| given.contains(name));
            let shown = against.as_deref().unwrap_or(NUMBER);
            let combo = ComboBox::from_id_salt("trend against").width(130.0);
            let response = combo.selected_text(shown).show_ui(ui, |ui| {
                ui.selectable_value(&mut self.against, None, NUMBER);
                for name in given {
                    ui.selectable_value(&mut self.against, Some(name.clone()), name);
                }
            });
            name(ui.ctx(), response.response.id, "what to plot against");
        });
        let against = against.as_deref();
        // By what is drawn, whatever was given.
        let summary = job.summary(Some(against.unwrap_or(NUMBER)));
        if let Ok(summary) = summary {
            let mut all = summary.quantities.iter();
            if let Some(own) = all.find(|own| own.name == chosen && own.count > 1) {
                let text = own.scaled(shown.factor).text(&summary.against);
                ui.label(colored(text, desk.colors.muted)).on_hover_text(
                    "Of the accepted files. Chi2 near 1: the values scatter as their esds say, \
                     as a constant or as a straight line.",
                );
            }
        }
        let mut series = runs::series(job, &chosen, against);
        for value in series.value.iter_mut().chain(&mut series.esd) {
            *value = shown.value(*value);
        }
        let dark = ui.visuals().dark_mode;
        let names = [shown.name, against.unwrap_or(NUMBER).to_owned()];
        let wanted = (job.id, job.files.len(), names, desk.notation, dark);
        if self.drawn.as_ref() != Some(&wanted) {
            plot::paint(&mut self.trend, desk.colors);
            self.trend.clear();
            for (warned, color) in [(false, desk.colors.observed), (true, desk.colors.warning)] {
                let own = series.of(warned);
                let mut spec = CurveSpec::new(&own.at, &own.value, color);
                spec.line_style = LineStyle::None;
                spec.symbol = Some(match warned {
                    true => Symbol::Triangle,
                    false => Symbol::Circle,
                });
                spec.symbol_size = 7.0;
                spec.y_error = Some(ErrorBars::PerPoint(own.esd.clone()));
                self.trend.add_curve_spec(spec);
            }
            for start in &series.starts {
                self.trend.add_x_marker(*start, desk.colors.warning);
            }
            let count = job.file_count as f64;
            let width = match against {
                None => Some((0.5, count + 0.5)),
                Some(_) => span(&series.at),
            };
            if let Some((low, high)) = width {
                self.trend.set_graph_x_limits(low, high);
            }
            if let Some((low, high)) = runs::height(&series) {
                self.trend.set_graph_y_limits(low, high, YAxis::Left);
            }
            self.trend.set_graph_y_label(&wanted.2[0], YAxis::Left);
            self.trend.set_graph_x_label(&wanted.2[1]);
            self.drawn = Some(wanted);
        }
        let size = vec2(ui.available_width(), ui.available_height().max(120.0));
        let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
        let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rect));
        let left = plot::left_margin(ui, &self.trend, size, 40.0);
        plot::fit_margins(&mut self.trend, size, left, 40.0);
        self.trend.show(&mut inner);
    }
}
