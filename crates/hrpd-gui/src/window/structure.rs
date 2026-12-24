//! The structure in 3D, in the place of the curves.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::sync::mpsc::{Receiver, TryRecvError, channel};

use eframe::egui::{self, DragValue, Sense, Ui};
use eframe::egui_wgpu::RenderState;
use hrpd_mcp::structure::{self as model, Along, Neighbour, Structure};
use hrpd_project::Snapshot;

use super::desk::{colored, name};
use crate::plot::Colors;
use crate::scene::{IN_WINDOW, Scene};
use crate::session::{Shown, View};

/// Å
const LONGEST: f64 = 2.5;
/// Of a length of the cell: more is another structure, which is brought into view anew.
const ANOTHER: f64 = 0.05;

/// Points: less has no room for the text beside the structure.
const NARROW: f32 = 400.0;

/// What a structure is made from.
#[derive(Clone)]
struct Wanted {
    snapshot: Arc<Snapshot>,
    /// In the place of those of the snapshot.
    values: BTreeMap<String, f64>,
    phase: String,
    longest: Option<f64>,
}

impl PartialEq for Wanted {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.snapshot, &other.snapshot)
            && self.values == other.values
            && self.phase == other.phase
            && self.longest == other.longest
    }
}

type Made = Result<Structure, String>;

pub struct Solid {
    scene: Scene,
    phase: String,
    longest: Option<f64>,
    /// The best run of the last search instead of the model.
    searched: bool,
    /// Its number in the structure.
    picked: Option<usize>,
    around: Vec<Neighbour>,
    made: Option<(Wanted, Made)>,
    making: Option<(Wanted, Receiver<Made>)>,
    /// Whether the scene was filled in dark colors; `None` when it has to be filled.
    filled: Option<bool>,
}

/// The values that a job has reached and that no snapshot has.
fn reached(view: &View) -> Option<(Arc<Snapshot>, BTreeMap<String, f64>)> {
    let search = view.search.as_ref()?;
    let best = model::best(search)?;
    Some((Arc::clone(&search.snapshot), best.values.clone()))
}

fn far([a, b, c, ..]: [f64; 6], [d, e, f, ..]: [f64; 6]) -> bool {
    let mut pairs = [(a, d), (b, e), (c, f)].into_iter();
    pairs.any(|(one, two)| (one - two).abs() > ANOTHER * one)
}

/// The ball of that label that is nearest to where `ball` was.
fn again(before: &Structure, ball: usize, now: &Structure) -> Option<usize> {
    let was = &before.balls[ball];
    let from = |position: [f64; 3]| -> f64 {
        let pairs = position.iter().zip(was.position);
        pairs.map(|(a, b)| (a - b).powi(2)).sum()
    };
    let balls = now.balls.iter().enumerate();
    let same = balls.filter(|(_, ball)| ball.label == was.label);
    let nearest = same.min_by(|(_, a), (_, b)| from(a.position).total_cmp(&from(b.position)));
    nearest.map(|(number, _)| number)
}

/// The view that was asked for: `Some(None)` is the one of the start.
fn views(ui: &mut Ui) -> Option<Option<Along>> {
    let mut look = None;
    ui.label("Look along");
    egui::Grid::new("views in 3D")
        .num_columns(3)
        .show(ui, |ui| {
            for row in Along::ALL.chunks(3) {
                for (along, text) in row {
                    let button = egui::Button::new(*text).min_size(egui::vec2(36.0, 0.0));
                    if ui.add(button).clicked() {
                        look = Some(Some(*along));
                    }
                }
                ui.end_row();
            }
        });
    let whole = ui.button("Reset view");
    if whole
        .on_hover_text("A little beside a, with c up")
        .clicked()
    {
        look = Some(None);
    }
    look
}

impl Solid {
    pub fn new(render: &RenderState) -> Self {
        Self {
            scene: Scene::new(render, IN_WINDOW),
            phase: String::new(),
            longest: None,
            searched: false,
            picked: None,
            around: Vec::new(),
            made: None,
            making: None,
            filled: None,
        }
    }

    pub fn structure(&self) -> Option<&Structure> {
        self.made.as_ref()?.1.as_ref().ok()
    }

    /// The atom that was clicked, by its number in the structure.
    pub fn picked(&self) -> Option<usize> {
        self.picked
    }

    fn pick(&mut self, ball: Option<usize>) {
        self.picked = ball;
        self.around = match (self.structure(), ball) {
            (Some(structure), Some(ball)) => structure.around(ball),
            _ => Vec::new(),
        };
        self.filled = None;
    }

    /// What was asked last is made after what is being made.
    fn follow(&mut self, ctx: &egui::Context, wanted: Wanted) {
        if let Some((of, given)) = self.making.take() {
            let made = match given.try_recv() {
                Ok(made) => Some(made),
                Err(TryRecvError::Disconnected) => Some(Err("the structure cannot be made".into())),
                Err(TryRecvError::Empty) => None,
            };
            match made {
                None => self.making = Some((of, given)),
                Some(made) => self.take(of, made),
            }
        }
        let done = self.made.as_ref().is_some_and(|(of, _)| *of == wanted);
        if done || self.making.is_some() {
            return;
        }
        let (give, given) = channel();
        let (of, ctx) = (wanted.clone(), ctx.clone());
        std::thread::spawn(move || {
            let phase = model::placed(&of.snapshot, &of.values, Some(&of.phase));
            let _ = give.send(phase.and_then(|phase| model::structure(&phase, of.longest)));
            ctx.request_repaint();
        });
        self.making = Some((wanted, given));
    }

    fn take(&mut self, of: Wanted, made: Made) {
        let before = self.made.take().and_then(|(_, before)| before.ok());
        let picked = match (&before, &made) {
            (Some(before), Ok(now)) => {
                if before.phase != now.phase || far(before.cell, now.cell) {
                    self.scene.anew();
                }
                self.picked.and_then(|ball| again(before, ball, now))
            }
            _ => None,
        };
        self.made = Some((of, made));
        self.pick(picked);
    }

    /// The part of the bar that belongs to the structure.
    pub fn bar(&mut self, ui: &mut Ui, view: &View, shown: &Shown) {
        let patterns = shown.values.experiment.patterns.iter();
        let phases = patterns.flat_map(|member| &member.setup.phases);
        let phases: BTreeSet<&str> = phases.map(|phase| phase.name.as_str()).collect();
        if !phases.contains(self.phase.as_str())
            && let Some(first) = phases.first()
        {
            self.phase = (*first).to_owned();
        }
        if phases.len() > 1 {
            let combo = egui::ComboBox::from_id_salt("phase in 3D").width(80.0);
            let response = combo.selected_text(&self.phase).show_ui(ui, |ui| {
                for phase in phases {
                    ui.selectable_value(&mut self.phase, phase.to_owned(), phase);
                }
            });
            name(ui.ctx(), response.response.id, "phase in 3D");
        }
        let reached = reached(view);
        if reached.is_some() {
            ui.checkbox(&mut self.searched, "Best run")
                .on_hover_text("What the last search found so far, in the place of the model");
        }
        let mut by_hand = self.longest.is_some();
        let choice = ui.checkbox(&mut by_hand, "Longest bond");
        if choice
            .on_hover_text("Otherwise the covalent radii say what is a bond")
            .changed()
        {
            self.longest = by_hand.then_some(LONGEST);
        }
        if let Some(longest) = &mut self.longest {
            let field = DragValue::new(longest).range(0.0..=10.0).speed(0.02);
            let response = ui.add(field.suffix(" Å").max_decimals(3));
            name(ui.ctx(), response.id, "longest bond");
        }

        let (snapshot, values) = match reached.filter(|_| self.searched) {
            Some(reached) => reached,
            None => (Arc::clone(&shown.values), BTreeMap::new()),
        };
        let wanted = Wanted {
            snapshot,
            values,
            phase: self.phase.clone(),
            longest: self.longest,
        };
        self.follow(ui.ctx(), wanted);
    }

    pub fn show(&mut self, ui: &mut Ui, colors: &Colors) {
        let structure = match &self.made {
            None => {
                ui.centered_and_justified(|ui| ui.spinner());
                return;
            }
            Some((_, Err(reason))) => {
                ui.centered_and_justified(|ui| ui.label(reason));
                return;
            }
            Some((_, Ok(structure))) => structure,
        };
        let dark = ui.visuals().dark_mode;
        if self.filled != Some(dark) {
            self.scene.fill(structure, self.picked, dark);
            self.filled = Some(dark);
        }
        let mut look = None;
        let panel = match ui.available_width() < NARROW {
            true => egui::Panel::bottom("atom under 3D").exact_size(190.0),
            false => egui::Panel::right("atom in 3D").exact_size(176.0),
        };
        panel.resizable(false).show(ui, |ui| {
            egui::ScrollArea::vertical()
                .auto_shrink(false)
                .show(ui, |ui| {
                    look = views(ui);
                    ui.separator();
                    self.beside(ui, structure, colors);
                });
        });
        if let Some(along) = look {
            self.scene.look(structure, along);
        }
        let mut clicked = None;
        let frame = egui::CentralPanel::default().frame(egui::Frame::NONE);
        frame.show(ui, |ui| {
            let response = self.scene.widget().show(ui);
            name(ui.ctx(), response.id, "structure in 3D");
            if response.clicked() {
                let size = (response.rect.width(), response.rect.height());
                let at = self.scene.widget().scene_click();
                clicked = Some(at.and_then(|at| self.scene.pick(structure, at, size)));
            }
        });
        if let Some(ball) = clicked {
            self.pick(ball);
        }
    }

    fn beside(&self, ui: &mut Ui, structure: &Structure, colors: &Colors) {
        for element in &structure.elements {
            ui.horizontal(|ui| {
                let (rect, _) = ui.allocate_exact_size(egui::vec2(12.0, 12.0), Sense::hover());
                let [r, g, b] = element.color;
                let color = egui::Color32::from_rgb(r, g, b);
                ui.painter().circle_filled(rect.center(), 5.0, color);
                ui.label(&element.name);
            });
        }
        ui.separator();
        let Some(ball) = self.picked else {
            let text = "Click an atom for its place and its distances. Drag to turn, Ctrl and drag to move, wheel to zoom.";
            ui.label(colored(text, colors.muted));
            return;
        };
        let ball = &structure.balls[ball];
        ui.strong(format!("{} ({})", ball.label, ball.element));
        for (axis, x) in ["x", "y", "z"].iter().zip(ball.position) {
            ui.label(format!("{axis}  {x:.5}"));
        }
        ui.label(format!("occupancy  {:.4}", ball.occupancy));
        ui.separator();
        ui.label(colored(format!("Within {} Å", model::AROUND), colors.muted));
        let same = |a: &Neighbour, b: &Neighbour| {
            a.label == b.label && (a.distance - b.distance).abs() < 5.0e-4
        };
        for shell in self.around.chunk_by(same) {
            let one = &shell[0];
            let count = match shell.len() {
                1 => String::new(),
                more => format!("  × {more}"),
            };
            ui.label(match one.distance > 0.0 {
                true => format!("{}  {:.4} Å{count}", one.label, one.distance),
                false => format!("{}  in the same place", one.label),
            });
        }
    }
}
