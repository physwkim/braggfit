//! The peak widths of the instrument, fitted to all peaks of the list together.

use std::sync::Arc;

use egui::{Checkbox, DragValue, Grid, Ui, vec2};
use hrpd_project::peaks::Listed;
use hrpd_project::resolution::{Asked, Constant, LETTERS, Resolution};
use rsplot::{CurveSpec, ErrorBars, LineStyle, Plot1D, Symbol, YAxis};

use super::crystal::Answer;
use super::desk::{Desk, colored, name};
use super::{Purpose, Request};
use crate::cells;
use crate::picture::span;
use crate::plot;
use crate::session::Export;

const WORDS: [&str; 6] = [
    "U tan² θ of the Gaussian variance, deg²",
    "V tan θ of the Gaussian variance, deg²",
    "W of the Gaussian variance, deg²",
    "X / cos θ of the Lorentzian width, deg",
    "Y tan θ of the Lorentzian width, deg",
    "S/L + H/L, the axial divergence, which draws out the peaks at low angles",
];
/// A peak this much broader than the law is told.
const BROAD: f64 = 1.25;

pub struct Resolving {
    asked: Option<Asked>,
    answer: Answer<Arc<Resolution>>,
    /// The peaks that the answer is of.
    peaks: Vec<Listed>,
    plot: Plot1D,
    drawn: Option<(Arc<Resolution>, bool)>,
}

impl Resolving {
    pub fn new(render: &egui_wgpu::RenderState) -> Self {
        Self {
            asked: None,
            answer: Answer::default(),
            peaks: Vec::new(),
            plot: plot::new_plot(render, 9),
            drawn: None,
        }
    }

    fn constants(ui: &mut Ui, desk: &Desk<'_>, asked: &mut Asked) {
        let params = &desk.view.snapshot.params;
        let of = |name: &str| {
            let own = params.get(&format!("{}/{name}", asked.pattern));
            own.map_or(0.0, |own| own.value)
        };
        let present: [f64; 6] = std::array::from_fn(|i| match i {
            5 => of("S_L") + of("H_L"),
            _ => of(LETTERS[i]),
        });
        Grid::new("constants of the widths").show(ui, |ui| {
            for (i, constant) in asked.constants.iter_mut().enumerate() {
                let mut free = *constant == Constant::Free;
                let tick = ui.add(Checkbox::new(&mut free, LETTERS[i]));
                if tick.on_hover_text(WORDS[i]).changed() {
                    *constant = match free {
                        true => Constant::Free,
                        false => Constant::Held(None),
                    };
                }
                if let Constant::Held(held) = constant {
                    let mut value = held.unwrap_or(present[i]);
                    let least = if i < 3 { f64::MIN } else { 0.0 };
                    let field = DragValue::new(&mut value).speed(1.0e-5);
                    let field = ui.add(field.range(least..=f64::MAX).max_decimals(8));
                    name(ui.ctx(), field.id, &format!("{} is held at", LETTERS[i]));
                    if field.changed() {
                        *held = Some(value);
                    }
                    ui.label(colored("held", desk.colors.muted));
                } else {
                    ui.label(colored("fitted", desk.colors.muted));
                }
                ui.end_row();
            }
        });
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
        let about = "All peaks of the list are fitted together with one law of their widths; \
                     their places and areas are free, so no cell is needed. Use the pattern of a \
                     standard whose grains are large and free of strain.";
        ui.label(colored(about, colors.muted));
        let Some(member) = snapshot.experiment.patterns.get(pattern) else {
            return;
        };
        if (self.asked.as_ref()).is_none_or(|asked| asked.pattern != member.name) {
            self.asked = Some(Asked::of(snapshot, &member.name));
            self.answer = Answer::default();
        }
        let Some(asked) = &mut self.asked else {
            return;
        };
        let listed = snapshot.peaks(&member.name);
        let used = listed.iter().filter(|own| own.used).count();
        ui.label(format!("{used} peaks in use"));
        Self::constants(ui, desk, asked);
        ui.horizontal(|ui| {
            let field = DragValue::new(&mut asked.place_error).speed(0.01);
            let field = ui.add(field.range(0.0..=10.0).max_decimals(3));
            name(ui.ctx(), field.id, "error of the places");
            ui.label("steps, the error of the places").on_hover_text(
                "Above 0 the distance of every point to the curve is made least along both axes \
                 (orthogonal distance regression): for sharp peaks on few points, or an axis that \
                 is not exact",
            );
        });
        let ready = used > 0 && !self.answer.waits();
        let fit = ui.add_enabled(ready, egui::Button::new("Fit the widths"));
        let fit = fit.on_disabled_hover_text("Find the peaks first, with the tool Peaks");
        if fit.clicked() {
            let (asked, snapshot) = (asked.clone(), snapshot.clone());
            self.peaks = listed.to_vec();
            (self.answer).ask(ui.ctx(), move || asked.run(&snapshot).map(Arc::new));
        }
        let Some(found) = self.answer.ready(ui, colors).cloned() else {
            return;
        };
        if self.peaks != listed {
            let text = "⚠ The list of peaks has changed since this fit";
            ui.label(colored(text, colors.warning));
        }
        let law = &found.found.law;
        let values = law.widths.into_iter().chain([law.axial[0] + law.axial[1]]);
        Grid::new("fitted widths").striped(true).show(ui, |ui| {
            for ((letter, value), esd) in LETTERS.iter().zip(values).zip(found.found.esds) {
                ui.label(*letter);
                ui.label(match esd {
                    0.0 => format!("{value:.6}"),
                    esd if esd.is_finite() => cells::value(value, Some(esd)),
                    _ => "not determined".into(),
                });
                ui.end_row();
            }
        });
        let fit = &found.found;
        let text = format!("Rwp {:.2} %, chi² {:.2}", 100.0 * fit.rwp, fit.chi2);
        ui.label(text);
        self.draw(ui, desk, &found);
        let broad = found
            .own
            .iter()
            .zip(&fit.peaks)
            .filter(|(own, peak)| peak.fwhm > 0.0 && own[1] - 3.0 * own[2] > BROAD * peak.fwhm);
        let broad: Vec<String> = broad.map(|(own, _)| format!("{:.3}", own[0])).collect();
        if !broad.is_empty() {
            let text = format!(
                "⚠ broader than the law: {}. Two peaks in one, or not of the standard?",
                broad.join(", ")
            );
            ui.label(colored(text, colors.warning));
        }
        for note in &found.notes {
            ui.label(colored(note, colors.muted));
        }
        ui.horizontal_wrapped(|ui| {
            let write = ui.button("Write a file…");
            let write = write.on_hover_text(
                "A resolution file of FullProf (.irf, Res = 1) or values of an instrument (.json)",
            );
            if write.clicked() {
                let export = Export::Resolution(found.clone());
                requests.push(Request::Files(Purpose::Export(export)));
            }
            let ready = desk.view.running().is_none();
            let give = ui.add_enabled(ready, egui::Button::new("Give the pattern these widths"));
            let give = give.on_hover_text(
                "In place of its own and of a resolution file; one undo takes them back",
            );
            if give.clicked() {
                match found.commands(snapshot) {
                    Ok(commands) => desk.change(commands),
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
        });
    }

    /// The width of each peak by itself and that of the law.
    fn draw(&mut self, ui: &mut Ui, desk: &Desk<'_>, found: &Arc<Resolution>) {
        let about = "points: each peak by itself; line: the law";
        ui.label(colored(about, desk.colors.muted));
        let dark = ui.visuals().dark_mode;
        let same = |(own, was): &(Arc<Resolution>, bool)| Arc::ptr_eq(own, found) && *was == dark;
        if !self.drawn.as_ref().is_some_and(same) {
            plot::paint(&mut self.plot, desk.colors);
            self.plot.clear();
            let at: Vec<f64> = found.own.iter().map(|own| own[0]).collect();
            let wide: Vec<f64> = found.own.iter().map(|own| own[1]).collect();
            let errors = found.own.iter().map(|own| own[2]);
            let errors = errors.map(|esd| if esd.is_finite() { esd } else { 0.0 });
            let mut spec = CurveSpec::new(&at, &wide, desk.colors.observed);
            spec.line_style = LineStyle::None;
            spec.symbol = Some(Symbol::Circle);
            spec.symbol_size = 6.0;
            spec.y_error = Some(ErrorBars::PerPoint(errors.collect()));
            self.plot.add_curve_spec(spec);
            let mut heights = wide.clone();
            if let Some((from, to)) = span(&at) {
                let places = (0..=200).map(|i| from + (to - from) * f64::from(i) / 200.0);
                let law = &found.found.law;
                let law = places.filter_map(|x| law.fwhm(x).map(|own| (x, own)));
                let (x, y): (Vec<f64>, Vec<f64>) = law.unzip();
                let line = CurveSpec::new(&x, &y, desk.colors.calculated);
                self.plot.add_curve_spec(line);
                self.plot.set_graph_x_limits(from, to);
                heights.extend(y);
            }
            let top = heights.iter().fold(0.0, |a: f64, b| a.max(*b));
            self.plot.set_graph_y_limits(0.0, 1.1 * top, YAxis::Left);
            self.plot.set_graph_x_label("2θ (°)");
            self.plot.set_graph_y_label("FWHM (°)", YAxis::Left);
            self.drawn = Some((found.clone(), dark));
        }
        let size = vec2(ui.available_width(), 200.0);
        let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
        let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rect));
        plot::fit_margins(&mut self.plot, size, plot::LEFT, 40.0);
        self.plot.show(&mut inner);
    }
}
