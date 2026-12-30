//! Size and strain from the breadths of the peaks of the list.

use std::sync::Arc;

use crate::project::numbers::with_esd;
use crate::project::peaks::Listed;
use crate::project::williamson_hall::{Kind, WilliamsonHall};
use egui::{Checkbox, Grid, Ui, vec2};
use rsplot::{CurveSpec, ErrorBars, LineStyle, Plot1D, Symbol, YAxis};

use super::crystal::Answer;
use super::desk::{Desk, colored};
use super::{Purpose, Request};
use crate::gui::plot;
use crate::gui::session::Export;

pub struct Breadths {
    without_instrument: bool,
    kind: Kind,
    answer: Answer<Arc<WilliamsonHall>>,
    pattern: String,
    /// The peaks that the answer is of.
    peaks: Vec<Listed>,
    plot: Plot1D,
    drawn: Option<(Arc<WilliamsonHall>, Kind, bool)>,
}

fn title(kind: Kind) -> &'static str {
    match kind {
        Kind::WilliamsonHall => "Williamson-Hall",
        Kind::Average => "Average of size and strain",
    }
}

impl Breadths {
    pub fn new(render: &egui_wgpu::RenderState) -> Self {
        Self {
            without_instrument: false,
            kind: Kind::default(),
            answer: Answer::default(),
            pattern: String::new(),
            peaks: Vec::new(),
            plot: plot::new_plot(render, 12),
            drawn: None,
        }
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        pattern: usize,
        requests: &mut Vec<Request>,
    ) {
        let colors = desk.colors;
        let snapshot = &desk.view.snapshot;
        let about = "A line through the breadths of the peaks in use gives the size of the \
                     crystallites and the strain in them, without a structure.";
        ui.label(colored(about, colors.muted));
        let Some(member) = snapshot.experiment.patterns.get(pattern) else {
            return;
        };
        if self.pattern != member.name {
            self.pattern.clone_from(&member.name);
            self.answer = Answer::default();
        }
        let listed = snapshot.peaks(&member.name);
        let used = listed.iter().filter(|own| own.used).count();
        ui.horizontal(|ui| {
            ui.label(format!("{used} peaks in use"));
            if ui.button("Show the peaks").clicked() {
                requests.push(Request::Peaks);
            }
            if used == 0 {
                ui.label(colored("Find the peaks first.", desk.colors.muted));
            }
        });
        let tick = Checkbox::new(&mut self.without_instrument, "Take off the instrument");
        let tick = ui.add(tick).on_hover_text(
            "The widths that the pattern has now, with its resolution file. They have to come \
             from a standard; for scans of angles only.",
        );
        if tick.changed() {
            self.answer = Answer::default();
        }
        let ready = used > 0 && !self.answer.waits();
        let draw = ui.add_enabled(ready, egui::Button::new("Draw the line"));
        let draw = draw.on_disabled_hover_text("Find the peaks first, with the tool Peaks");
        if draw.clicked() {
            let (snapshot, name) = (snapshot.clone(), member.name.clone());
            let without = self.without_instrument;
            self.peaks = listed.to_vec();
            (self.answer).ask(ui.ctx(), move || {
                WilliamsonHall::of(&snapshot, &name, without).map(Arc::new)
            });
        }
        let Some(found) = self.answer.ready(ui, colors).cloned() else {
            return;
        };
        if self.peaks != listed {
            let text = "⚠ The list of peaks has changed since this line";
            ui.label(colored(text, colors.warning));
        }
        ui.horizontal_wrapped(|ui| {
            for kind in Kind::ALL {
                let about = match kind {
                    Kind::WilliamsonHall => "β* = 1/D + 2ε/d: both breadths are added",
                    Kind::Average => {
                        "(β* d)² = β* d²/D + (2ε)²: Lorentzian of the size, Gaussian of the strain"
                    }
                };
                let choice = ui.selectable_value(&mut self.kind, kind, title(kind));
                choice.on_hover_text(about);
            }
        });
        let own = found.specimen(self.kind);
        let line = found.line(self.kind);
        let shown = |value: Option<[f64; 2]>| {
            value.map_or("none above 0".into(), |[value, esd]| {
                with_esd(value, Some(esd))
            })
        };
        Grid::new("size and strain").striped(true).show(ui, |ui| {
            let rows = [
                ("Size D (Å)", shown(own.size)),
                ("Strain ε = Δd/d", shown(own.strain)),
                (
                    "chi² of the line",
                    line.chi2.map_or("-".into(), |chi2| format!("{chi2:.2}")),
                ),
            ];
            for (label, value) in rows {
                ui.label(label);
                ui.label(value);
                ui.end_row();
            }
        });
        self.draw(ui, desk, &found);
        for note in &found.notes {
            ui.label(colored(note, colors.muted));
        }
        let write = ui.button("Write a file…");
        let write = write.on_hover_text(
            "The points for WinPLOTR: of this plot (.whp) or of the average of size and strain \
             (.ass)",
        );
        if write.clicked() {
            let export = Export::WilliamsonHall(found);
            requests.push(Request::Files(Purpose::Export(export)));
        }
    }

    fn draw(&mut self, ui: &mut Ui, desk: &Desk<'_>, found: &Arc<WilliamsonHall>) {
        let (kind, dark) = (self.kind, ui.visuals().dark_mode);
        let same = |(own, by, was): &(Arc<WilliamsonHall>, Kind, bool)| {
            Arc::ptr_eq(own, found) && *by == kind && *was == dark
        };
        if !self.drawn.as_ref().is_some_and(same) {
            plot::paint(&mut self.plot, desk.colors);
            self.plot.clear();
            let points = found.points.iter().map(|point| point.of(kind));
            let (x, y): (Vec<f64>, Vec<f64>) = points.map(|[x, y]| (x, y)).unzip();
            let errors = found.points.iter().map(|point| point.error(kind));
            let mut spec = CurveSpec::new(&x, &y, desk.colors.observed);
            spec.line_style = LineStyle::None;
            spec.symbol = Some(Symbol::Circle);
            spec.symbol_size = 6.0;
            let errors = errors.map(|esd| esd.unwrap_or(0.0)).collect();
            spec.y_error = Some(ErrorBars::PerPoint(errors));
            self.plot.add_curve_spec(spec);
            let line = found.line(kind);
            let far = 1.05 * x.iter().copied().fold(0.0, f64::max);
            let places = [0.0, far];
            let ends = places.map(|x| line.intercept[0] + line.slope[0] * x);
            let drawn = CurveSpec::new(&places, &ends, desk.colors.calculated);
            self.plot.add_curve_spec(drawn);
            let all = y.iter().chain(&ends).copied();
            let [low, high] = [all.clone().fold(0.0, f64::min), all.fold(0.0, f64::max)];
            self.plot.set_graph_x_limits(0.0, far);
            let room = 0.1 * (high - low);
            let low = if low < 0.0 { low - room } else { 0.0 };
            self.plot.set_graph_y_limits(low, high + room, YAxis::Left);
            let [x, y] = kind.titles();
            self.plot.set_graph_x_label(x);
            self.plot.set_graph_y_label(y, YAxis::Left);
            self.drawn = Some((found.clone(), kind, dark));
        }
        let size = vec2(ui.available_width(), 220.0);
        let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
        let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rect));
        plot::fit_margins(&mut self.plot, size, plot::LEFT, 40.0);
        self.plot.show(&mut inner);
    }
}
