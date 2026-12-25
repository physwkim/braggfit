//! One pattern made into other data, which are drawn and written to a file.

use std::path::PathBuf;
use std::sync::Arc;

use egui::{DragValue, Ui, vec2};
use hrpd_io::Pattern;
use hrpd_project::Axis;
use hrpd_project::change::{Change, Changed, Source};
use rsplot::{CurveSpec, Plot1D, YAxis};

use super::crystal::Answer;
use super::desk::{Desk, colored, name};
use super::{Purpose, Request};
use crate::picture::span;
use crate::plot;
use crate::session::Export;

/// The points that a result was made of.
#[derive(Clone)]
enum Of {
    File(PathBuf, usize),
    Shown(String, Option<Arc<Pattern>>),
}

impl PartialEq for Of {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::File(file, frame), Self::File(own, one)) => file == own && frame == one,
            (Self::Shown(name, Some(data)), Self::Shown(own, Some(one))) => {
                name == own && Arc::ptr_eq(data, one)
            }
            _ => false,
        }
    }
}

struct Made {
    changed: Arc<Changed>,
    axis: Option<Axis>,
}

pub struct Changing {
    /// In place of the pattern that is shown.
    pub file: Option<PathBuf>,
    frame: usize,
    points: usize,
    asked: Option<(Of, Change)>,
    answer: Answer<Arc<Made>>,
    plot: Plot1D,
    drawn: Option<(Arc<Made>, bool)>,
}

impl Changing {
    pub fn new(render: &egui_wgpu::RenderState) -> Self {
        Self {
            file: None,
            frame: 1,
            points: 3,
            asked: None,
            answer: Answer::default(),
            plot: plot::new_plot(render, 10),
            drawn: None,
        }
    }

    fn choose(&mut self, ui: &mut Ui, shown: Option<&str>, requests: &mut Vec<Request>) {
        ui.horizontal_wrapped(|ui| {
            ui.label("Of");
            let word = shown.map_or("the pattern shown".into(), |own| format!("{own}, as shown"));
            if ui.selectable_label(self.file.is_none(), word).clicked() {
                self.file = None;
            }
            let word = match &self.file {
                Some(file) => file
                    .file_name()
                    .unwrap_or(file.as_os_str())
                    .to_string_lossy(),
                None => "a file…".into(),
            };
            if ui.selectable_label(self.file.is_some(), word).clicked() {
                requests.push(Request::Files(Purpose::ChangeData));
            }
            if (self.file.as_deref()).is_some_and(|file| hrpd_io::is_hdf5(file).unwrap_or(false)) {
                ui.label("frame");
                let field = ui.add(DragValue::new(&mut self.frame).range(1..=usize::MAX));
                name(ui.ctx(), field.id, "frame of the file");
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
        let snapshot = &desk.view.snapshot;
        let member = snapshot.experiment.patterns.get(pattern);
        self.choose(ui, member.map(|own| &*own.name), requests);
        ui.horizontal_wrapped(|ui| {
            ui.label("Slope at each point, from a parabola through");
            let field = DragValue::new(&mut self.points).range(3..=501);
            let field = ui.add(field.custom_parser(|text| {
                let points: usize = text.trim().parse().ok()?;
                Some((points | 1) as f64)
            }));
            name(ui.ctx(), field.id, "points of the parabola");
            self.points |= 1;
            ui.label("points");
        });
        let change = Change::Derivative {
            points: self.points,
        };
        let of = match (&self.file, member) {
            (Some(file), _) => Of::File(file.clone(), self.frame),
            (None, Some(member)) => {
                let data = snapshot.measured(&member.name).cloned();
                Of::Shown(member.name.clone(), data)
            }
            (None, None) => return,
        };
        let asked = Some((of, change));
        if self.asked != asked && !self.answer.waits() {
            let snapshot = snapshot.clone();
            let (of, change) = asked.clone().expect("it was just made");
            self.asked = asked;
            self.answer.ask(ui.ctx(), move || {
                let source = match of {
                    Of::File(file, frame) => {
                        let hdf5 = hrpd_io::is_hdf5(&file).unwrap_or(false);
                        Source::read(&file, hdf5.then_some(frame))?
                    }
                    Of::Shown(name, _) => Source::of(&snapshot, &name)?,
                };
                let changed = Arc::new(change.run(&source)?);
                let axis = source.axis;
                Ok(Arc::new(Made { changed, axis }))
            });
        }
        let Some(made) = self.answer.ready(ui, desk.colors).cloned() else {
            return;
        };
        self.draw(ui, desk, &made);
        for note in &made.changed.notes {
            ui.label(colored(note, desk.colors.muted));
        }
        if ui.button("Write data…").clicked() {
            let export = Export::Changed(made.changed.clone());
            requests.push(Request::Files(Purpose::Export(export)));
        }
    }

    fn draw(&mut self, ui: &mut Ui, desk: &Desk<'_>, made: &Arc<Made>) {
        let dark = ui.visuals().dark_mode;
        let same = |(own, was): &(Arc<Made>, bool)| Arc::ptr_eq(own, made) && *was == dark;
        if !self.drawn.as_ref().is_some_and(same) {
            plot::paint(&mut self.plot, desk.colors);
            self.plot.clear();
            let Pattern {
                two_theta: x,
                intensity: y,
                ..
            } = &made.changed.pattern;
            self.plot
                .add_curve_spec(CurveSpec::new(x, y, desk.colors.observed));
            if let Some(((from, to), (low, high))) = span(x).zip(span(y)) {
                self.plot.set_graph_x_limits(from, to);
                self.plot.set_graph_y_limits(low, high, YAxis::Left);
            }
            let title = made.axis.map_or("x of the file", Axis::title);
            self.plot.set_graph_x_label(title);
            self.plot
                .set_graph_y_label(made.changed.column, YAxis::Left);
            self.drawn = Some((made.clone(), dark));
        }
        let size = vec2(ui.available_width(), 240.0);
        let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
        let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rect));
        plot::fit_margins(&mut self.plot, size, plot::LEFT, 40.0);
        self.plot.show(&mut inner);
    }
}
