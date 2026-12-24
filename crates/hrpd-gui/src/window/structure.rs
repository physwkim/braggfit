//! The structure in 3D, in the place of the curves.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::sync::mpsc::{Receiver, TryRecvError, channel};

use eframe::egui::{self, DragValue, Sense, Ui};
use eframe::egui_wgpu::RenderState;
use hrpd_mcp::drawing::Arrows;
use hrpd_mcp::structure::{self as model, Along, Ball, Choice, Neighbour, Structure};
use hrpd_project::Snapshot;

use super::desk::{colored, name};
use crate::plot::Colors;
use crate::scene::{IN_WINDOW, Scene, arrow_color};
use crate::session::{Shown, View};

/// Å
const LONGEST: f64 = 2.5;
/// Of a length of the cell: more is another structure, which is brought into view anew.
const ANOTHER: f64 = 0.05;

/// Points: less has no room for the text beside the structure.
const NARROW: f32 = 400.0;
/// Elements that are corners of polyhedra and not in the middle.
const CORNERS: [&str; 9] = ["H", "D", "N", "O", "F", "S", "Cl", "Br", "I"];
const MOST_CELLS: usize = 20;

/// What a structure is made from.
#[derive(Clone)]
struct Wanted {
    snapshot: Arc<Snapshot>,
    /// In the place of those of the snapshot.
    values: BTreeMap<String, f64>,
    phase: String,
    choice: Choice,
}

impl PartialEq for Wanted {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.snapshot, &other.snapshot)
            && self.values == other.values
            && self.phase == other.phase
            && self.choice == other.choice
    }
}

type Made = Result<Structure, String>;

pub struct Solid {
    scene: Scene,
    phase: String,
    choice: Choice,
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

/// A length in Å for a unit of what the arrows show; the longest has 2 Å when none is given.
fn arrows(ui: &mut Ui, label: &str, unit: &str, own: &mut Option<f64>, now: f64) {
    ui.horizontal(|ui| {
        ui.add_space(18.0);
        let mut length = own.unwrap_or(now);
        let field = DragValue::new(&mut length).range(0.001..=1000.0);
        let field = field.speed(0.01 * now).max_decimals(3).suffix(unit);
        let response = ui.add(field);
        name(ui.ctx(), response.id, label);
        if response.changed() {
            *own = Some(length);
        }
    });
}

fn dot(ui: &mut Ui, color: egui::Color32) {
    let (rect, _) = ui.allocate_exact_size(egui::vec2(12.0, 12.0), Sense::hover());
    ui.painter().circle_filled(rect.center(), 5.0, color);
}

/// What is drawn, with its colors.
fn contents(ui: &mut Ui, structure: &Structure, choice: &mut Choice) {
    for element in &structure.elements {
        ui.horizontal(|ui| {
            let [r, g, b] = element.color;
            dot(ui, egui::Color32::from_rgb(r, g, b));
            ui.label(&element.name);
            if CORNERS.contains(&element.name.as_str()) {
                return;
            }
            let known = choice.polyhedra.iter().position(|own| *own == element.name);
            let mut drawn = known.is_some();
            let response = ui.checkbox(&mut drawn, "polyhedra");
            name(
                ui.ctx(),
                response.id,
                &format!("polyhedra of {}", element.name),
            );
            if response.changed() {
                match known {
                    Some(known) => _ = choice.polyhedra.remove(known),
                    None => choice.polyhedra.push(element.name.clone()),
                }
            }
        });
    }
    if !structure.pairs.is_empty() {
        ui.separator();
        ui.label("Bonds, Å");
    }
    for pair in &structure.pairs {
        let [one, two] = &pair.between;
        let same = |[a, b]: &[String; 2]| a == one && b == two || a == two && b == one;
        let mut drawn = !choice.without.iter().any(same);
        let (short, long) = (pair.shortest, pair.longest);
        let text = match long - short < 5.0e-3 {
            true => format!("{one}–{two}  {short:.2}"),
            false => format!("{one}–{two}  {short:.2}–{long:.2}"),
        };
        let response = ui.checkbox(&mut drawn, text);
        name(ui.ctx(), response.id, &format!("bonds {one}-{two}"));
        if response.changed() {
            match drawn {
                true => choice.without.retain(|own| !same(own)),
                false => choice.without.push(pair.between.clone()),
            }
        }
    }
    ui.separator();
    ui.label("Cells");
    ui.horizontal(|ui| {
        // What is drawn may be older than the choice.
        let mut cells = choice.cells.unwrap_or(structure.cells);
        let mut changed = false;
        for (own, axis) in cells.iter_mut().zip(["a", "b", "c"]) {
            let field = DragValue::new(own).range(1..=MOST_CELLS).speed(0.05);
            let response = ui.add(field);
            name(ui.ctx(), response.id, &format!("cells along {axis}"));
            changed |= response.changed();
        }
        if changed {
            choice.cells = Some(cells);
        }
    });
    ui.separator();
    ui.checkbox(&mut choice.ellipsoids, "Ellipsoids 50 %")
        .on_hover_text("What holds an atom half of the time");
    ui.label("Ball size");
    ui.add_enabled_ui(!choice.ellipsoids, |ui| {
        ui.horizontal(|ui| {
            ui.spacing_mut().slider_width = 90.0;
            let slider = egui::Slider::new(&mut choice.size, model::SIZES).show_value(false);
            let response = ui.add(slider);
            name(ui.ctx(), response.id, "slider of the ball size");
            let field = DragValue::new(&mut choice.size).range(model::SIZES);
            let response = ui.add(field.speed(0.01).max_decimals(2));
            name(ui.ctx(), response.id, "ball size");
        });
    });
    if structure.moment_length.is_some() || structure.displacement_length.is_some() {
        ui.separator();
    }
    if let Some(now) = structure.moment_length {
        ui.horizontal(|ui| {
            dot(ui, arrow_color(Arrows::Moments));
            ui.checkbox(&mut choice.moments, "Moments");
        });
        if choice.moments {
            let own = &mut choice.moment_length;
            arrows(ui, "length of 1 μB", " Å/μB", own, now);
        }
        if structure.turns && choice.moments {
            ui.checkbox(&mut choice.envelopes, "Envelopes")
                .on_hover_text("What a turning moment goes along from cell to cell");
        }
    }
    if let Some(now) = structure.displacement_length {
        ui.horizontal(|ui| {
            dot(ui, arrow_color(Arrows::Displacements));
            ui.checkbox(&mut choice.displacements, "Displacements")
                .on_hover_text("From the average places, where the atoms are drawn then");
        });
        if choice.displacements {
            let own = &mut choice.displacement_length;
            arrows(ui, "length of 1 Å", " Å/Å", own, now);
        }
    }
}

/// What the picture shows of an atom besides its place.
fn told(ui: &mut Ui, structure: &Structure, ball: &Ball, ellipsoids: bool) {
    if ball.shares.len() > 1 {
        let shares = ball
            .shares
            .iter()
            .map(|(own, part)| format!("{own} {part:.3}"));
        ui.label(format!(
            "shared by  {}",
            shares.collect::<Vec<_>>().join(", ")
        ));
    }
    for (what, own, unit) in [
        ("moment", ball.moment, "μB"),
        ("displacement", ball.displacement, "Å"),
    ] {
        let Some(own) = own else { continue };
        ui.label(format!("{what}  {:.3} {unit}", structure.length(own)));
        let [a, b, c] = own.map(|x| format!("{:.3}", if x.abs() < 5.0e-4 { 0.0 } else { x }));
        ui.label(format!("   {a}, {b}, {c}"))
            .on_hover_text("Along a, b and c");
    }
    if ellipsoids {
        let mut half = ball.half.map(model::length);
        half.sort_by(f64::total_cmp);
        ui.label(match ball.flat {
            true => "no ellipsoid: U is not positive".to_owned(),
            false => format!(
                "half axes  {:.3}, {:.3}, {:.3} Å",
                half[0], half[1], half[2]
            ),
        });
    }
}

impl Solid {
    pub fn new(render: &RenderState) -> Self {
        Self {
            scene: Scene::new(render, IN_WINDOW),
            phase: String::new(),
            choice: Choice::default(),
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
            let _ = give.send(phase.and_then(|phase| model::structure(&phase, &of.choice)));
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
            self.choice.cells = None;
        }
        if phases.len() > 1 {
            let combo = egui::ComboBox::from_id_salt("phase in 3D").width(80.0);
            let response = combo.selected_text(&self.phase).show_ui(ui, |ui| {
                for phase in phases {
                    let other = ui.selectable_value(&mut self.phase, phase.to_owned(), phase);
                    if other.changed() {
                        self.choice.cells = None;
                    }
                }
            });
            name(ui.ctx(), response.response.id, "phase in 3D");
        }
        let reached = reached(view);
        if reached.is_some() {
            ui.checkbox(&mut self.searched, "Best run")
                .on_hover_text("What the last search found so far, in the place of the model");
        }
        let mut by_hand = self.choice.longest.is_some();
        let choice = ui.checkbox(&mut by_hand, "Longest bond");
        if choice
            .on_hover_text("Otherwise the covalent radii say what is a bond")
            .changed()
        {
            self.choice.longest = by_hand.then_some(LONGEST);
        }
        if let Some(longest) = &mut self.choice.longest {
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
            choice: self.choice.clone(),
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
                    contents(ui, structure, &mut self.choice);
                    ui.separator();
                    let (picked, choice) = (self.picked, &self.choice);
                    beside(ui, structure, picked, &self.around, choice, colors);
                });
        });
        if let Some(along) = look {
            self.scene.look(structure, along);
        }
        let mut clicked = None;
        let frame = egui::CentralPanel::default().frame(egui::Frame::NONE);
        frame.show(ui, |ui| {
            let response = self.scene.show(ui);
            name(ui.ctx(), response.id, "structure in 3D");
            if response.clicked() {
                let size = (response.rect.width(), response.rect.height());
                let at = response.interact_pointer_pos();
                let at = at.map(|at| (at - response.rect.min).into());
                clicked = Some(at.and_then(|at| self.scene.pick(structure, at, size)));
            }
        });
        if let Some(ball) = clicked {
            self.pick(ball);
        }
    }
}

/// The atom that was clicked.
fn beside(
    ui: &mut Ui,
    structure: &Structure,
    picked: Option<usize>,
    around: &[Neighbour],
    choice: &Choice,
    colors: &Colors,
) {
    let Some(ball) = picked else {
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
    told(ui, structure, ball, choice.ellipsoids);
    ui.separator();
    ui.label(colored(format!("Within {} Å", model::AROUND), colors.muted));
    let same = |a: &Neighbour, b: &Neighbour| {
        a.label == b.label && (a.distance - b.distance).abs() < 5.0e-4
    };
    for shell in around.chunk_by(same) {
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
