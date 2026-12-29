//! One pattern made into other data, which are drawn and written to a file, or integrated.

use std::borrow::Cow;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use braggfit_io::Pattern;
use braggfit_project::Axis;
use braggfit_project::area::{Area, Limits};
use braggfit_project::change::{Adjust, Change, Changed, Ground, Layout, Scale, Source};
use braggfit_project::peaks::{Filter, Smoothing};
use egui::{DragValue, Ui, vec2};
use rsplot::{CurveSpec, Plot1D, YAxis};

use super::crystal::{Answer, field};
use super::desk::{Desk, colored, name};
use super::{Purpose, Request};
use crate::picture::span;
use crate::plot;
use crate::session::Export;

/// The points that a result was made of.
#[derive(Clone)]
enum Of {
    File(PathBuf, usize, Option<Layout>),
    Shown(String, Option<Arc<Pattern>>),
}

impl PartialEq for Of {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::File(file, frame, layout), Self::File(own, one, other)) => {
                (file, frame, layout) == (own, one, other)
            }
            (Self::Shown(name, Some(data)), Self::Shown(own, Some(one))) => {
                name == own && Arc::ptr_eq(data, one)
            }
            _ => false,
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Slope,
    Axis,
    Efficiency,
    Adjust,
    Area,
}

#[derive(Clone, PartialEq)]
enum Asked {
    Change(Change),
    Area(Limits),
}

enum Made {
    Changed(Arc<Changed>),
    Area(Box<Area>, Pattern),
}

struct Drawn {
    made: Made,
    axis: Option<Axis>,
}

struct OnAxis {
    word: usize,
    constants: String,
}

impl OnAxis {
    fn new(word: usize) -> Self {
        Self {
            word,
            constants: String::new(),
        }
    }

    /// `of`: which of the two axes it is.
    fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, label: &str, of: &str) {
        ui.horizontal_wrapped(|ui| {
            ui.label(label);
            for (word, (_, title)) in Scale::WORDS.iter().zip(TITLES).enumerate() {
                let chosen = ui.selectable_label(self.word == word, title);
                name(ui.ctx(), chosen.id, &format!("{title} of {of}"));
                if chosen.clicked() {
                    *self = Self::new(word);
                }
            }
        });
        let (_, needs) = Scale::WORDS[self.word];
        if !needs.is_empty() {
            field(ui, desk, ("constants", needs, of), &mut self.constants);
        }
    }

    fn scale(&self) -> Result<Scale, String> {
        let (word, _) = Scale::WORDS[self.word];
        format!("{word}:{}", self.constants).parse()
    }
}

/// Those of [`Scale::WORDS`].
const TITLES: [&str; 7] = ["2θ", "time", "energy", "d", "Q", "1/d", "sin θ/λ"];

fn file_name(file: &Path) -> Cow<'_, str> {
    file.file_name()
        .unwrap_or(file.as_os_str())
        .to_string_lossy()
}

fn limit(text: &str) -> Result<Option<f64>, String> {
    let text = text.trim();
    let place = text.parse().map_err(|_| format!("{text} is no place"));
    (!text.is_empty()).then_some(place).transpose()
}

/// What is typed for [`Adjust`].
struct Adjusting {
    /// Those of [`NUMBERS`].
    numbers: [String; 7],
    /// 0: not smoothed.
    smooth: usize,
    /// 0: the background stays.
    parts: usize,
}

/// The label of each number with what stands there if nothing is typed.
const NUMBERS: [(&str, &str); 7] = [
    ("places ×", "1"),
    ("places +", "z1, z2, z3 of z1 + z2 cos θ + z3 sin θ"),
    ("from", "the first point"),
    ("to", "the last point"),
    ("values ×", "1"),
    ("values +", "0"),
    ("step", "as they are"),
];

impl Adjusting {
    fn asked(&self) -> Result<Adjust, String> {
        let number = |at: usize| {
            let text = self.numbers[at].trim();
            let (label, _) = NUMBERS[at];
            let read = text.parse::<f64>();
            let read = read.map_err(|_| format!("{label}: {text} is no number"));
            (!text.is_empty()).then_some(read).transpose()
        };
        let mut shift = [0.0; 3];
        let typed = self.numbers[1].trim();
        if !typed.is_empty() {
            let given = typed.split(',').map(|own| own.trim().parse().ok());
            let given = given.collect::<Option<Vec<f64>>>();
            let given = given.filter(|own| own.len() < 4);
            let given = given.ok_or("places +: one to three numbers with commas")?;
            shift[..given.len()].copy_from_slice(&given);
        }
        Ok(Adjust {
            stretch: number(0)?.unwrap_or(1.0),
            shift,
            from: number(2)?,
            to: number(3)?,
            smoothing: (self.smooth > 0).then_some(Smoothing {
                by: Filter::Polynomial,
                points: self.smooth,
            }),
            background: (self.parts > 0).then_some(Ground::Found(self.parts)),
            factor: number(4)?.unwrap_or(1.0),
            offset: number(5)?.unwrap_or(0.0),
            step: number(6)?,
        })
    }
}

pub struct Changing {
    /// In place of the pattern that is shown.
    pub file: Option<PathBuf>,
    frame: usize,
    /// How the file is laid out, if anything is typed: a [`Layout`].
    layout: String,
    adjusting: Adjusting,
    kind: Kind,
    points: usize,
    limits: [String; 2],
    ends: usize,
    /// Of the source, if it does not say its axis, and of the result: one of [`Scale::WORDS`].
    axes: [OnAxis; 2],
    /// How the efficiency is made of the source; `None`: the source is divided by one of a file.
    smooth: Option<Smoothing>,
    pub efficiency: Option<PathBuf>,
    asked: Option<(Of, Asked)>,
    answer: Answer<Arc<Drawn>>,
    plot: Plot1D,
    drawn: Option<(Arc<Drawn>, bool)>,
}

impl Changing {
    pub fn new(render: &egui_wgpu::RenderState) -> Self {
        Self {
            file: None,
            frame: 1,
            layout: String::new(),
            adjusting: Adjusting {
                numbers: Default::default(),
                smooth: 0,
                parts: 0,
            },
            kind: Kind::Slope,
            points: 3,
            limits: Default::default(),
            ends: 3,
            axes: [OnAxis::new(0), OnAxis::new(3)],
            smooth: None,
            efficiency: None,
            asked: None,
            answer: Answer::default(),
            plot: plot::new_plot(render, 11),
            drawn: None,
        }
    }

    fn choose(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        shown: Option<&str>,
        requests: &mut Vec<Request>,
    ) {
        ui.horizontal_wrapped(|ui| {
            ui.label("Of");
            let word = shown.map_or("the pattern shown".into(), |own| format!("{own}, as shown"));
            if ui.selectable_label(self.file.is_none(), word).clicked() {
                self.file = None;
            }
            let word = match &self.file {
                Some(file) => file_name(file),
                None => "a file…".into(),
            };
            if ui.selectable_label(self.file.is_some(), word).clicked() {
                requests.push(Request::Files(Purpose::ChangeData));
            }
            if (self.file.as_deref())
                .is_some_and(|file| braggfit_io::is_hdf5(file).unwrap_or(false))
            {
                ui.label("frame");
                let field = ui.add(DragValue::new(&mut self.frame).range(1..=usize::MAX));
                name(ui.ctx(), field.id, "frame of the file");
            }
        });
        // Always there, or what is below would move under the mouse once a file is chosen.
        ui.add_enabled_ui(self.file.is_some(), |ui| {
            let hint = "what it says itself, or fullprof:3, gsas-times:1, columns:1,3";
            field(ui, desk, ("read as", hint, "the file"), &mut self.layout);
        });
    }

    fn slope(&mut self, ui: &mut Ui) -> Asked {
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
        Asked::Change(Change::Derivative {
            points: self.points,
        })
    }

    /// `known`: whether the source says its own axis.
    fn axis(&mut self, ui: &mut Ui, desk: &Desk<'_>, known: bool) -> Result<Asked, String> {
        let [from, to] = &mut self.axes;
        if !known {
            from.show(ui, desk, "The file is over", "the file");
        }
        to.show(ui, desk, "Put it over", "the result");
        Ok(Asked::Change(Change::Convert {
            from: (!known).then(|| from.scale()).transpose()?,
            to: to.scale()?,
        }))
    }

    fn efficiency(&mut self, ui: &mut Ui, requests: &mut Vec<Request>) -> Option<Asked> {
        ui.horizontal_wrapped(|ui| {
            let divide = ui.selectable_label(self.smooth.is_none(), "Divide by that of");
            if divide.clicked() {
                self.smooth = None;
            }
            let file = self.efficiency.as_ref().map(|own| file_name(own));
            let file = file.unwrap_or("an efficiency file…".into());
            if ui.button(file).clicked() {
                self.smooth = None;
                requests.push(Request::Files(Purpose::Efficiency));
            }
        });
        ui.horizontal_wrapped(|ui| {
            let make = ui.selectable_label(self.smooth.is_some(), "Make it from these points");
            if make.clicked() {
                self.smooth = Some(Smoothing {
                    by: Filter::Polynomial,
                    points: 101,
                });
            }
            if let Some(smooth) = &mut self.smooth {
                ui.label("by a smooth curve over");
                let field = DragValue::new(&mut smooth.points).range(5..=501);
                let field = ui.add(field.custom_parser(|text| {
                    let points: usize = text.trim().parse().ok()?;
                    Some((points | 1) as f64)
                }));
                name(ui.ctx(), field.id, "points of the smooth curve");
                smooth.points |= 1;
                ui.label("points");
            }
        });
        let change = match self.smooth {
            Some(smoothing) => Change::Efficiency { smoothing },
            None => Change::Correct {
                by: self.efficiency.clone()?,
            },
        };
        Some(Asked::Change(change))
    }

    fn adjust(&mut self, ui: &mut Ui, desk: &Desk<'_>) -> Result<Asked, String> {
        let own = &mut self.adjusting;
        for ((label, hint), text) in NUMBERS.into_iter().zip(&mut own.numbers) {
            field(ui, desk, (label, hint, "the result"), text);
        }
        ui.horizontal_wrapped(|ui| {
            ui.label("Smooth over");
            let odd = |text: &str| {
                let points: usize = text.trim().parse().ok()?;
                Some(if points == 0 {
                    0.0
                } else {
                    (points | 1).max(5) as f64
                })
            };
            let field = DragValue::new(&mut own.smooth).range(0..=501);
            let field = ui.add(field.custom_parser(odd));
            name(ui.ctx(), field.id, "points to smooth over");
            if own.smooth > 0 {
                own.smooth = (own.smooth | 1).max(5);
            }
            ui.label("points; take off the background found in");
            let field = ui.add(DragValue::new(&mut own.parts).range(0..=100));
            name(ui.ctx(), field.id, "parts of the background");
            if own.parts == 1 {
                own.parts = 2;
            }
            ui.label("parts (0: neither)");
        });
        Ok(Asked::Change(Change::Adjust(own.asked()?)))
    }

    fn area(&mut self, ui: &mut Ui, desk: &Desk<'_>, seen: (f64, f64)) -> Result<Asked, String> {
        let hints = ["the first point", "the last point"];
        for ((label, hint), text) in ["from", "to"].into_iter().zip(hints).zip(&mut self.limits) {
            field(ui, desk, (label, hint, "the integral"), text);
        }
        ui.horizontal_wrapped(|ui| {
            if self.file.is_none() && ui.button("As zoomed in").clicked() {
                self.limits = [seen.0, seen.1].map(|at| format!("{at:.4}"));
            }
            ui.label("Background through the mean of");
            let field = ui.add(DragValue::new(&mut self.ends).range(0..=1000));
            name(ui.ctx(), field.id, "points at each limit");
            ui.label("points at each limit (0: none)");
        });
        Ok(Asked::Area(Limits {
            from: limit(&self.limits[0])?,
            to: limit(&self.limits[1])?,
            ends: self.ends,
        }))
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        (pattern, seen): (usize, (f64, f64)),
        requests: &mut Vec<Request>,
    ) {
        let snapshot = &desk.view.snapshot;
        let member = snapshot.experiment.patterns.get(pattern);
        self.choose(ui, desk, member.map(|own| &*own.name), requests);
        ui.horizontal_wrapped(|ui| {
            for (kind, word) in [
                (Kind::Slope, "Slope"),
                (Kind::Axis, "Another axis"),
                (Kind::Efficiency, "Detector efficiency"),
                (Kind::Adjust, "Shift, scale, steps"),
                (Kind::Area, "Area between limits"),
            ] {
                ui.selectable_value(&mut self.kind, kind, word);
            }
        });
        let task = match self.kind {
            Kind::Slope => Ok(self.slope(ui)),
            Kind::Axis => {
                let hdf5 = |file: &PathBuf| braggfit_io::is_hdf5(file).unwrap_or(false);
                self.axis(ui, desk, self.file.as_ref().is_none_or(hdf5))
            }
            Kind::Efficiency => match self.efficiency(ui, requests) {
                Some(task) => Ok(task),
                None => return,
            },
            Kind::Adjust => self.adjust(ui, desk),
            Kind::Area => self.area(ui, desk, seen),
        };
        let typed = self.layout.trim();
        let layout = (self.file.is_some() && !typed.is_empty()).then(|| typed.parse::<Layout>());
        let task = task.and_then(|task| Ok((task, layout.transpose()?)));
        let (task, layout) = match task {
            Ok(task) => task,
            Err(reason) => {
                ui.label(colored(&reason, desk.colors.critical));
                return;
            }
        };
        let of = match (&self.file, member) {
            (Some(file), _) => Of::File(file.clone(), self.frame, layout),
            (None, Some(member)) => {
                let data = snapshot.measured(&member.name).cloned();
                Of::Shown(member.name.clone(), data)
            }
            (None, None) => return,
        };
        let asked = Some((of, task));
        if self.asked != asked && !self.answer.waits() {
            let snapshot = snapshot.clone();
            let (of, task) = asked.clone().expect("it was just made");
            self.asked = asked;
            self.answer.ask(ui.ctx(), move || {
                let source = match of {
                    Of::File(file, _, Some(layout)) => Source::laid_out(&file, layout)?,
                    Of::File(file, frame, None) => {
                        let hdf5 = braggfit_io::is_hdf5(&file).unwrap_or(false);
                        Source::read(&file, hdf5.then_some(frame))?
                    }
                    Of::Shown(name, _) => Source::of(&snapshot, &name)?,
                };
                let made = match task {
                    Asked::Change(change) => Made::Changed(Arc::new(change.run(&source)?)),
                    Asked::Area(limits) => {
                        let area = limits.area(&source)?;
                        Made::Area(Box::new(area), source.pattern.clone())
                    }
                };
                let axis = source.axis;
                Ok(Arc::new(Drawn { made, axis }))
            });
        }
        let Some(made) = self.answer.ready(ui, desk.colors).cloned() else {
            return;
        };
        self.draw(ui, desk, &made);
        let notes = match &made.made {
            Made::Changed(changed) => &changed.notes,
            Made::Area(area, _) => {
                egui::Grid::new("area").num_columns(2).show(ui, |ui| {
                    for (what, value) in area.lines() {
                        ui.label(colored(what, desk.colors.muted));
                        ui.label(value);
                        ui.end_row();
                    }
                });
                &area.notes
            }
        };
        for note in notes {
            ui.label(colored(note, desk.colors.muted));
        }
        if let Made::Changed(changed) = &made.made
            && ui.button("Write data…").clicked()
        {
            let export = Export::Changed(changed.clone());
            requests.push(Request::Files(Purpose::Export(export)));
        }
    }

    fn draw(&mut self, ui: &mut Ui, desk: &Desk<'_>, made: &Arc<Drawn>) {
        let dark = ui.visuals().dark_mode;
        let same = |(own, was): &(Arc<Drawn>, bool)| Arc::ptr_eq(own, made) && *was == dark;
        if !self.drawn.as_ref().is_some_and(same) {
            plot::paint(&mut self.plot, desk.colors);
            self.plot.clear();
            let Pattern {
                two_theta: x,
                intensity: y,
                ..
            } = made.pattern();
            let (x, y) = made.part(x, y);
            self.plot
                .add_curve_spec(CurveSpec::new(x, y, desk.colors.observed));
            if let Made::Area(area, _) = &made.made {
                let line = [area.from, area.to];
                let line = CurveSpec::new(&line, &area.line, desk.colors.background);
                self.plot.add_curve_spec(line);
            }
            if let Some(((from, to), (low, high))) = span(x).zip(span(y)) {
                self.plot.set_graph_x_limits(from, to);
                self.plot.set_graph_y_limits(low, high, YAxis::Left);
            }
            let title = made.title();
            self.plot.set_graph_x_label(title);
            self.plot.set_graph_y_label(made.column(), YAxis::Left);
            self.drawn = Some((made.clone(), dark));
        }
        let size = vec2(ui.available_width(), 240.0);
        let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
        let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rect));
        plot::fit_margins(&mut self.plot, size, plot::LEFT, 40.0);
        self.plot.show(&mut inner);
    }
}

impl Drawn {
    fn pattern(&self) -> &Pattern {
        match &self.made {
            Made::Changed(changed) => &changed.pattern,
            Made::Area(_, pattern) => pattern,
        }
    }

    /// Of an area what is between its limits and half as much on either side.
    fn part<'a>(&self, x: &'a [f64], y: &'a [f64]) -> (&'a [f64], &'a [f64]) {
        let Made::Area(area, _) = &self.made else {
            return (x, y);
        };
        let beside = 0.5 * (area.to - area.from);
        let start = x.partition_point(|x| *x < area.from - beside);
        let end = x.partition_point(|x| *x <= area.to + beside);
        (&x[start..end], &y[start..end])
    }

    fn title(&self) -> &str {
        let own = match &self.made {
            Made::Changed(changed) => changed.x.map(|(_, title)| title),
            Made::Area(..) => None,
        };
        own.unwrap_or_else(|| self.axis.map_or("x of the file", Axis::title))
    }

    fn column(&self) -> &str {
        match &self.made {
            Made::Changed(changed) => changed.column,
            Made::Area(..) => "intensity",
        }
    }
}
