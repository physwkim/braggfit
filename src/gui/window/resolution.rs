//! The peak widths of the instrument, fitted to all peaks of the list together.

use std::sync::Arc;

use crate::project::peaks::Listed;
use crate::project::resolution::{Asked, Constant, Kind, Resolution, flight, present as now};
use egui::{Checkbox, DragValue, Grid, Ui, vec2};
use rsplot::{CurveSpec, ErrorBars, LineStyle, Plot1D, Symbol, YAxis};

use super::crystal::Answer;
use super::desk::{Desk, colored, name};
use super::{Purpose, Request};
use crate::gui::cells;
use crate::gui::picture::span;
use crate::gui::plot;
use crate::gui::session::Export;

const WORDS: [&str; 6] = [
    "U tan² θ of the Gaussian variance, deg²",
    "V tan θ of the Gaussian variance, deg²",
    "W of the Gaussian variance, deg²",
    "X / cos θ of the Lorentzian width, deg",
    "Y tan θ of the Lorentzian width, deg",
    "S/L + H/L, the axial divergence, which draws out the peaks at low angles",
];
/// Of times of flight, by the name of the constant.
fn meaning(name: &str) -> &'static str {
    match name {
        "sigma0" => "σ² of the Gaussian part, µs²",
        "sigma1" => "σ² by d², µs²/Å²",
        "sigma2" => "σ² by d⁴, µs²/Å⁴",
        "sigma_over_d2" => "σ² by 1/d², µs² Å²",
        "sigma_times_d" => "σ² by d, µs²/Å",
        "gamma0" => "Lorentzian width, µs",
        "gamma1" => "Lorentzian width by d, µs/Å",
        "gamma2" => "Lorentzian width by d², µs/Å²",
        "alpha1" => "rate of the rise by 1/d, Å/µs",
        "alphaQ" => "rate of the rise by 1/√d, √Å/µs",
        "alpha_over_d2" => {
            "rate of the rise by 1/d², Å²/µs. No parameter of the pattern: it gets a list by \
             d-spacing"
        }
        "beta1" => "rate of the fall by 1/d⁴, Å⁴/µs",
        "betaQ" => "rate of the fall by 1/d², Å²/µs",
        "beta_over_d" => {
            "rate of the fall by 1/d, Å/µs. No parameter of the pattern: it gets a list by \
             d-spacing"
        }
        "kappa" => "how fast the slow neutrons lose their share with the energy, meV",
        "alpha0_e" => "time of the rise of epithermal neutrons, µs",
        "alpha1_e" => "time of the rise of epithermal neutrons by d, µs/Å",
        "beta0_e" => "time of the fall of epithermal neutrons, µs",
        "beta1_e" => "time of the fall of epithermal neutrons by d, µs/Å",
        "alpha0_t" => "time of the rise of thermal neutrons, µs",
        "alpha1_t" => "time of the rise of thermal neutrons by -1/d, µs Å",
        "beta0_t" => "time of the fall of thermal neutrons, µs",
        "beta1_t" => "time of the fall of thermal neutrons by -1/d, µs Å",
        "crossover" => "1/d at which half of the neutrons are epithermal, 1/Å",
        "crossover_width" => "how sharply the epithermal neutrons end, Å",
        _ => "",
    }
}

fn unit(part: &str) -> &'static str {
    match part {
        "sigma²" => "µs²",
        "alpha" | "beta" => "1/µs",
        "kappa" => "meV",
        _ => "µs",
    }
}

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
        let of = |name: &str| now(&desk.view.snapshot, &asked.pattern, name);
        let kind = asked.kind;
        let names = kind.names();
        let words = |i: usize| match (kind, names[i]) {
            (Kind::Angles, _) => WORDS[i],
            (Kind::Times(flight::Kind::IkedaCarpenter), "alpha0") => "time of the rise, µs",
            (Kind::Times(flight::Kind::IkedaCarpenter), "alpha1") => {
                "time of the rise by the wavelength, µs/Å"
            }
            (Kind::Times(flight::Kind::IkedaCarpenter), "beta0") => "time of the slow fall, µs",
            (Kind::Times(_), "alpha0") => "rate of the rise, 1/µs",
            (Kind::Times(_), "beta0") => "rate of the fall, 1/µs",
            (Kind::Times(_), name) => meaning(name),
        };
        let present = |i: usize| match (kind, i) {
            (Kind::Angles, 5) => of("S_L") + of("H_L"),
            _ => of(names[i]),
        };
        Grid::new("constants of the widths").show(ui, |ui| {
            for (i, constant) in asked.constants.iter_mut().enumerate() {
                let mut free = *constant == Constant::Free;
                let tick = ui.add(Checkbox::new(&mut free, names[i]));
                if tick.on_hover_text(words(i)).changed() {
                    *constant = match free {
                        true => Constant::Free,
                        false => Constant::Held(None),
                    };
                }
                if let Constant::Held(held) = constant {
                    let mut value = held.unwrap_or_else(|| present(i));
                    let least = kind.least(i).max(f64::MIN);
                    let speed = (1.0e-3 * value.abs()).max(1.0e-5);
                    let field = DragValue::new(&mut value).speed(speed);
                    let field = ui.add(field.range(least..=f64::MAX).max_decimals(8));
                    name(ui.ctx(), field.id, &format!("{} is held at", names[i]));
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
        if !kind.part_names().is_empty() {
            ui.horizontal(|ui| {
                ui.label("of its own for every peak:").on_hover_text(
                    "After the fit of the law. The file and the pattern then get the list of \
                     these values by d-spacing in place of the law; of another pulse than \
                     back-to-back exponentials that is for σ² and γ only",
                );
                for (own, name) in asked.own.iter_mut().zip(kind.part_names()) {
                    ui.checkbox(own, *name);
                }
            });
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
        let about = "All peaks of the list are fitted together with one law of their widths; \
                     their places and areas are free, so no cell is needed. Use the pattern of a \
                     standard whose grains are large and free of strain.";
        ui.label(colored(about, colors.muted));
        let Some(member) = snapshot.experiment.patterns.get(pattern) else {
            return;
        };
        if (self.asked.as_ref()).is_none_or(|asked| {
            let kind = Kind::of(&member.setup);
            asked.pattern != member.name || kind.is_some_and(|kind| kind != asked.kind)
        }) {
            self.asked = Some(Asked::of(snapshot, &member.name));
            self.answer = Answer::default();
        }
        let Some(asked) = &mut self.asked else {
            return;
        };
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
        let constants = found.fit.constants();
        let told = constants.iter().filter(|(_, value, esd)| {
            // Of times most are 0 in most patterns.
            asked.kind == Kind::Angles || *value != 0.0 || *esd != 0.0
        });
        Grid::new("fitted widths").striped(true).show(ui, |ui| {
            for &(letter, value, esd) in told {
                ui.label(letter);
                ui.label(match esd {
                    0.0 => format!("{value:.6}"),
                    esd if esd.is_finite() => cells::value(value, Some(esd)),
                    _ => "not determined".into(),
                });
                ui.end_row();
            }
        });
        let (rwp, chi2, _) = found.fit.quality();
        let text = format!("Rwp {:.2} %, chi² {chi2:.2}", 100.0 * rwp);
        ui.label(text);
        let kind = asked.kind;
        self.draw(ui, desk, &found);
        Self::shapes(ui, &found);
        let digits = if kind == Kind::Angles { 3 } else { 1 };
        let peaks = found.fit.peaks();
        let broad = found
            .own
            .iter()
            .zip(&peaks)
            .filter(|(own, peak)| peak.fwhm > 0.0 && own[1] - 3.0 * own[2] > BROAD * peak.fwhm);
        let broad: Vec<String> = broad
            .map(|(own, _)| format!("{:.digits$}", own[0]))
            .collect();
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
            let write = write.on_hover_text(match kind {
                Kind::Angles => {
                    "A resolution file of FullProf (.irf, Res = 1) or values of an instrument \
                         (.json)"
                }
                Kind::Times(flight::Kind::Crossover) => {
                    "A resolution file of FullProf (.irf, Res = 6)"
                }
                Kind::Times(_) => "A resolution file of FullProf (.irf, Res = 5)",
            });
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

    /// Where the peaks have values of their own.
    fn shapes(ui: &mut Ui, found: &Resolution) {
        let shapes = found.fit.shapes();
        if !shapes
            .iter()
            .any(|own| own.esds.iter().any(|esd| *esd != 0.0))
        {
            return;
        }
        let table = Grid::new("shapes of the peaks").striped(true);
        egui::ScrollArea::vertical()
            .id_salt("shapes of the peaks")
            .max_height(180.0)
            .min_scrolled_height(180.0)
            .show(ui, |ui| {
                table.show(ui, |ui| {
                    ui.label("d (Å)");
                    let names = found.fit.part_names();
                    for name in names {
                        ui.label(format!("{name} ({})", unit(name)));
                    }
                    ui.end_row();
                    for own in shapes {
                        ui.label(format!("{:.4}", own.spacing));
                        for (value, esd) in own.parts.iter().zip(own.esds).take(names.len()) {
                            ui.label(match esd {
                                0.0 => format!("{value:.4}"),
                                esd if esd.is_finite() => cells::value(*value, Some(esd)),
                                _ => "not determined".into(),
                            });
                        }
                        ui.end_row();
                    }
                });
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
                let (x, y): (Vec<f64>, Vec<f64>) =
                    found.curve.iter().map(|own| (own[0], own[1])).unzip();
                let line = CurveSpec::new(&x, &y, desk.colors.calculated);
                self.plot.add_curve_spec(line);
                self.plot.set_graph_x_limits(from, to);
                heights.extend(y);
            }
            let top = heights.iter().fold(0.0, |a: f64, b| a.max(*b));
            self.plot.set_graph_y_limits(0.0, 1.1 * top, YAxis::Left);
            let [x, y] = match found.fit.shapes() {
                [] => ["2θ (°)", "FWHM (°)"],
                _ => ["time (µs)", "FWHM (µs)"],
            };
            self.plot.set_graph_x_label(x);
            self.plot.set_graph_y_label(y, YAxis::Left);
            self.drawn = Some((found.clone(), dark));
        }
        let size = vec2(ui.available_width(), 200.0);
        let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
        let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rect));
        plot::fit_margins(&mut self.plot, size, plot::LEFT, 40.0);
        self.plot.show(&mut inner);
    }
}
