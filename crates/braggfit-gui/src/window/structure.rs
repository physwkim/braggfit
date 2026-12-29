//! The structure in 3D, in the place of the curves.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::time::{Duration, Instant};

use braggfit_engine::Synthesis;
use braggfit_mcp::density::Drawn;
use braggfit_mcp::drawing::{Arrows, Look};
use braggfit_mcp::landscape::Mapped;
use braggfit_mcp::plot::number;
use braggfit_mcp::structure::{
    self as model, Along, Ball, Choice, Eye, Mode, Neighbour, Part, Structure, Volume,
};
use braggfit_mcp::view::parse_list;
use braggfit_project::Snapshot;
use eframe::egui::{self, DragValue, Sense, Ui};
use eframe::egui_wgpu::RenderState;

use super::desk::{colored, name};
use super::fragment::{Fragmenting, Pick};
use crate::plot::Colors;
use crate::scene::{IN_WINDOW, Marked, Scene, Shell, arrow_color, shell_color, shells};
use crate::session::{Action, At, Export, Pace, Session, Shown, SnapshotId, Subject, View};

/// Å
const LONGEST: f64 = 2.5;
/// Of a length of the cell: more is another structure, which is brought into view anew.
const ANOTHER: f64 = 0.05;

/// Points: less has no room for the text beside the structure.
const NARROW: f32 = 400.0;
/// Elements that are corners of polyhedra and not in the middle.
const CORNERS: [&str; 9] = ["H", "D", "N", "O", "F", "S", "Cl", "Br", "I"];
const MOST_CELLS: usize = 20;

/// Fractional: the least that is drawn along an axis.
const THIN: f64 = 0.05;

#[derive(Clone, Copy, Default, PartialEq)]
enum Which {
    #[default]
    None,
    Density,
    Ways,
}

const MAPS: [(Which, &str); 3] = [
    (Which::None, "none"),
    (Which::Density, "Fourier map"),
    (Which::Ways, "bond valence map"),
];

/// A map that was calculated.
#[derive(Clone)]
enum Map {
    Density(Arc<Drawn>),
    Ways(Arc<Mapped>),
}

impl Map {
    fn volume(&self) -> Volume {
        match self {
            Self::Density(own) => Volume::of_density(own),
            Self::Ways(own) => Volume::of_landscape(own),
        }
    }
}

impl PartialEq for Map {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Density(one), Self::Density(two)) => Arc::ptr_eq(one, two),
            (Self::Ways(one), Self::Ways(two)) => Arc::ptr_eq(one, two),
            _ => false,
        }
    }
}

/// What a structure is made from.
#[derive(Clone)]
struct Wanted {
    snapshot: Arc<Snapshot>,
    /// In the place of those of the snapshot.
    values: BTreeMap<String, f64>,
    phase: String,
    mode: Option<Mode>,
    choice: Choice,
    /// With the level that was chosen.
    map: Option<(Map, Option<f64>)>,
    /// Of a running fit, the job and the step the values are from.
    step: Option<At>,
}

impl PartialEq for Wanted {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.snapshot, &other.snapshot)
            && self.values == other.values
            && self.asks_as(other)
    }
}

impl Wanted {
    /// Whether nothing but the values of the model differs.
    fn asks_as(&self, other: &Self) -> bool {
        self.phase == other.phase
            && self.mode == other.mode
            && self.choice == other.choice
            && self.map == other.map
    }
}

struct Built {
    structure: Structure,
    shells: Vec<Shell>,
    /// Why there is no surface.
    refused: Option<String>,
}

impl Wanted {
    fn build(&self) -> Made {
        let phase = Some(self.phase.as_str());
        let (values, mode) = (&self.values, self.mode.as_ref());
        let mut structure = model::drawn(&self.snapshot, values, phase, mode, &self.choice)?;
        let drawn = self.map.as_ref().map(|(map, level)| {
            structure.draw(Arc::new(map.volume()), *level)?;
            shells(&structure)
        });
        let (shells, refused) = match drawn.transpose() {
            Ok(shells) => (shells.unwrap_or_default(), None),
            Err(reason) => (Vec::new(), Some(reason)),
        };
        Ok(Built {
            structure,
            shells,
            refused,
        })
    }
}

type Made = Result<Built, String>;

pub struct Solid {
    scene: Scene,
    phase: String,
    /// What this alone does to the atoms instead of the structure of the model.
    mode: Option<Mode>,
    choice: Choice,
    /// Of the balls, if it was chosen.
    size: Option<f64>,
    /// The best run of the last search instead of the model.
    searched: bool,
    /// By their numbers in the structure.
    marked: Marked,
    around: Vec<Neighbour>,
    made: Option<(Wanted, Made)>,
    making: Option<(Wanted, Receiver<(Made, Duration)>)>,
    /// Of the steps of a running fit.
    pace: Pace,
    /// Why what is drawn is not what is chosen.
    refused: Option<String>,
    which: Which,
    level: Option<f64>,
    /// The direction of view as it is typed.
    direction: String,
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

/// A choice where there are several; whether it is another one now.
pub fn phase_of(ui: &mut Ui, snapshot: &Snapshot, own: &mut String, label: &str) -> bool {
    let patterns = snapshot.experiment.patterns.iter();
    let phases = patterns.flat_map(|member| &member.setup.phases);
    let phases: BTreeSet<&str> = phases.map(|phase| phase.name.as_str()).collect();
    let mut changed = false;
    if !phases.contains(own.as_str())
        && let Some(first) = phases.first()
    {
        (*first).clone_into(own);
        changed = true;
    }
    if phases.len() > 1 {
        let combo = egui::ComboBox::from_id_salt(label).width(80.0);
        let response = combo.selected_text(own.as_str()).show_ui(ui, |ui| {
            for phase in phases {
                changed |= ui.selectable_value(own, phase.to_owned(), phase).changed();
            }
        });
        name(ui.ctx(), response.response.id, label);
    }
    changed
}

/// The view that was asked for: `Some(None)` is the one of the start.
pub fn views(ui: &mut Ui, typed: &mut String) -> Option<Option<Eye>> {
    let mut look = None;
    ui.label("Look along");
    egui::Grid::new("views in 3D")
        .num_columns(3)
        .show(ui, |ui| {
            for row in Along::ALL.chunks(3) {
                for (along, text) in row {
                    let button = egui::Button::new(*text).min_size(egui::vec2(36.0, 0.0));
                    if ui.add(button).clicked() {
                        look = Some(Some(Eye::Axis(*along)));
                    }
                }
                ui.end_row();
            }
        });
    ui.horizontal(|ui| {
        let edit = egui::TextEdit::singleline(typed).hint_text("1 1 0");
        let response = ui.add(edit.desired_width(46.0));
        name(ui.ctx(), response.id, "direction of view");
        let own = parse_list(typed).ok();
        let own = own.and_then(|own: Vec<f64>| <[f64; 3]>::try_from(own).ok());
        for (text, about, planes) in [
            ("[uvw]", "Along this direction of the cell", false),
            ("(hkl)", "From above these planes", true),
        ] {
            let eye = if planes { Eye::Plane } else { Eye::Direction };
            let eye = own.and_then(|own| eye(own).check().ok());
            let button = ui.add_enabled(eye.is_some(), egui::Button::new(text));
            let reason = "Type three numbers such as 1 1 0";
            if (button.on_hover_text(about).on_disabled_hover_text(reason)).clicked() {
                look = Some(eye);
            }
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
    // What is drawn may be older than the choice.
    let now = structure
        .cells()
        .map_or(Part::Range(structure.range), Part::Cells);
    let mut part = choice.part.unwrap_or(now);
    let mut ends = matches!(part, Part::Range(_));
    let mut changed = false;
    if ui.checkbox(&mut ends, "From … to …").changed() {
        changed = true;
        part = match part {
            Part::Cells(cells) => Part::Range(cells.map(|own| [0.0, own as f64])),
            Part::Range(range) => {
                let whole = |[from, to]: [f64; 2]| (to - from).ceil().max(1.0) as usize;
                Part::Cells(range.map(|own| whole(own).min(MOST_CELLS)))
            }
        };
    }
    let axes = ["a", "b", "c"];
    match &mut part {
        Part::Cells(cells) => {
            ui.horizontal(|ui| {
                for (own, axis) in cells.iter_mut().zip(axes) {
                    let field = DragValue::new(own).range(1..=MOST_CELLS).speed(0.05);
                    let response = ui.add(field);
                    name(ui.ctx(), response.id, &format!("cells along {axis}"));
                    changed |= response.changed();
                }
            });
        }
        Part::Range(range) => {
            let most = MOST_CELLS as f64;
            for ([from, to], axis) in range.iter_mut().zip(axes) {
                ui.horizontal(|ui| {
                    ui.label(axis);
                    let limits = [-most..=*to - THIN, *from + THIN..=most];
                    for ((own, limits), end) in
                        [from, to].into_iter().zip(limits).zip(["from", "to"])
                    {
                        let field = DragValue::new(own).range(limits).speed(0.01);
                        let response = ui.add(field.max_decimals(3));
                        name(ui.ctx(), response.id, &format!("{axis} {end}"));
                        changed |= response.changed();
                    }
                });
            }
        }
    }
    if changed {
        choice.part = Some(part);
    }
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

/// The pattern of the project that a phase is in.
fn shown_in(session: &Session, phase: &str) -> String {
    let snapshot = &session.view().snapshot;
    let mut all = snapshot.experiment.patterns.iter();
    let has = |own: &braggfit_engine::Phase| own.name == phase;
    let found = all.find(|own| own.setup.phases.iter().any(has));
    found.map_or_else(String::new, |own| own.name.clone())
}

/// The choice of a map and where it has its surface; whether to calculate the Fourier map.
fn surface(
    ui: &mut Ui,
    structure: &Structure,
    (which, level): (&mut Which, &mut Option<f64>),
    colors: &Colors,
    revision: u64,
) -> bool {
    ui.label("Surface of");
    let chosen = MAPS.iter().find(|own| own.0 == *which);
    let combo = egui::ComboBox::from_id_salt("map in 3D").width(130.0);
    let combo = combo.selected_text(chosen.map_or("", |own| own.1));
    let response = combo.show_ui(ui, |ui| {
        for (own, text) in MAPS {
            if ui.selectable_value(which, own, text).changed() {
                *level = None;
            }
        }
    });
    name(ui.ctx(), response.response.id, "surface of");
    let mut calculate = false;
    let mut button = |ui: &mut Ui, text: &str| calculate |= ui.button(text).clicked();
    let Some(own) = &structure.surface else {
        match which {
            Which::None => {}
            Which::Density => {
                let text =
                    "None is there for this phase. Other kinds are under Density of the Result.";
                ui.label(colored(text, colors.muted));
                button(ui, "Calculate Fo − Fc");
            }
            Which::Ways => {
                let text = "None is there for this phase. It is calculated under Bond valence map of the atoms.";
                ui.label(colored(text, colors.muted));
            }
        }
        return calculate;
    };
    let map = &own.map;
    ui.label(&map.title);
    if map.revision != revision {
        let text = format!(
            "⚠ of snapshot {}, the project is at {revision}",
            map.revision
        );
        ui.label(colored(text, colors.warning));
    }
    ui.horizontal(|ui| {
        let mut now = level.unwrap_or(own.level);
        let far = match map.both() {
            true => map.highest.max(-map.lowest),
            false => own.level - map.lowest,
        };
        let limits = match map.both() {
            true => 0.0..=far,
            false => map.lowest..=map.highest,
        };
        let field = DragValue::new(&mut now).range(limits).max_decimals(4);
        let response = ui.add(field.speed(0.005 * far.abs().max(1.0e-6)));
        name(ui.ctx(), response.id, "level of the surface");
        if response.changed() {
            *level = Some(now);
        }
        ui.label(&map.unit);
    });
    if level.is_some() && ui.button("Usual level").clicked() {
        *level = None;
    }
    if !own.about.is_empty() {
        ui.label(colored(&own.about, colors.muted));
    }
    for at in own.levels() {
        ui.horizontal(|ui| {
            let [r, g, b] = shell_color(map.both(), at);
            dot(ui, egui::Color32::from_rgb(r, g, b));
            ui.label(format!("at {}", number(at, 3)));
        });
    }
    ui.label(colored(
        format!(
            "map {} to {}",
            number(map.lowest, 3),
            number(map.highest, 3)
        ),
        colors.muted,
    ));
    calculate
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
            mode: None,
            choice: Choice::default(),
            size: None,
            searched: false,
            marked: Marked::default(),
            around: Vec::new(),
            made: None,
            making: None,
            pace: Pace::new(),
            refused: None,
            which: Which::None,
            level: None,
            direction: String::new(),
            filled: None,
        }
    }

    pub fn draw(&mut self, phase: String, mode: Mode) {
        self.phase = phase;
        self.set_mode(Some(mode));
    }

    fn set_mode(&mut self, mode: Option<Mode>) {
        self.choice.displacements = mode.is_some();
        self.choice.displacement_length = None;
        self.choice.part = None;
        self.mode = mode;
    }

    /// The model, or some of its modes, or the representation that was asked for elsewhere.
    fn moved_by(&mut self, ui: &mut Ui, snapshot: &Snapshot) {
        let known = model::amplitudes(snapshot, &self.phase);
        if known.is_empty() && self.mode.is_none() {
            return;
        }
        let mut chosen = match &self.mode {
            Some(Mode::Amplitudes(names)) => names.clone(),
            _ => Vec::new(),
        };
        let shown = match &self.mode {
            None => "the model".to_owned(),
            Some(Mode::Amplitudes(names)) => format!("{} alone", names.join(", ")),
            Some(Mode::Representation(own)) => {
                let k = braggfit_mcp::magnetic::wave(own.wave);
                format!("representation {} of {k}", own.number)
            }
        };
        let mut wanted = None;
        let combo = egui::ComboBox::from_id_salt("modes in 3D").width(90.0);
        let combo = combo.close_behavior(egui::PopupCloseBehavior::CloseOnClickOutside);
        let response = combo.selected_text(shown).show_ui(ui, |ui| {
            if (ui.selectable_label(self.mode.is_none(), "the model")).clicked() {
                wanted = Some(None);
                ui.close();
            }
            for name in known {
                let mut on = chosen.contains(&name);
                if ui.checkbox(&mut on, &name).changed() {
                    match on {
                        true => chosen.push(name),
                        false => chosen.retain(|own| *own != name),
                    }
                    let own = (!chosen.is_empty()).then(|| Mode::Amplitudes(chosen.clone()));
                    wanted = Some(own);
                }
            }
        });
        let button = response.response;
        name(ui.ctx(), button.id, "what moves the atoms in 3D");
        button.on_hover_text(
            "The structure of the model, or arrows for what one of its modes alone does to the \
             atoms; one that is 0 is drawn as 1",
        );
        if let Some(mode) = wanted {
            self.set_mode(mode);
        }
    }

    pub fn structure(&self) -> Option<&Structure> {
        Some(&self.built()?.structure)
    }

    fn built(&self) -> Option<&Built> {
        self.made.as_ref()?.1.as_ref().ok()
    }

    /// What is shown now as a PNG.
    pub fn picture(&mut self) -> Result<Vec<u8>, String> {
        self.filled = None;
        let Some((_, Ok(built))) = &self.made else {
            return Err("there is no structure in 3D yet".into());
        };
        let Built {
            structure, shells, ..
        } = built;
        (self.scene).picture(|scene| scene.fill(structure, shells, &Marked::default(), false))
    }

    /// The map that was calculated last for this phase.
    fn map(&self, session: &Session) -> Option<Map> {
        let place = session.place();
        match self.which {
            Which::None => None,
            Which::Density => {
                let own = place.density.as_ref().filter(|own| own.phase == self.phase);
                own.map(|own| Map::Density(Arc::clone(own)))
            }
            Which::Ways => {
                let own = place.landscape.as_ref();
                let own = own.filter(|own| own.found.phase == self.phase);
                own.map(|own| Map::Ways(Arc::clone(own)))
            }
        }
    }

    /// The atom that was clicked, by its number in the structure.
    pub fn picked(&self) -> Option<usize> {
        self.marked.picked
    }

    /// Which bonds are drawn, among other things.
    pub fn choice(&self) -> &Choice {
        &self.choice
    }

    fn pick(&mut self, ball: Option<usize>) {
        self.marked.picked = ball;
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
                Ok((made, took)) => {
                    self.pace.drawn(took);
                    Some(made)
                }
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
        let only_step = (self.made.as_ref()).is_some_and(|(of, _)| of.asks_as(&wanted));
        if let Some(At { job, .. }) = wanted.step.filter(|_| only_step) {
            let early = self.pace.early(job);
            if !early.is_zero() {
                ctx.request_repaint_after(early);
                return;
            }
        }
        let (give, given) = channel();
        let (of, ctx) = (wanted.clone(), ctx.clone());
        std::thread::spawn(move || {
            let began = Instant::now();
            let made = of.build();
            let _ = give.send((made, began.elapsed()));
            ctx.request_repaint();
        });
        self.making = Some((wanted, given));
    }

    fn take(&mut self, of: Wanted, made: Made) {
        let before = self.made.take().and_then(|(_, before)| before.ok());
        self.refused = None;
        let (picked, made) = match (before, made) {
            (Some(before), Ok(now)) => {
                let (was, is) = (&before.structure, &now.structure);
                if was.phase != is.phase || far(was.cell, is.cell) {
                    self.scene.anew();
                }
                (
                    self.marked.picked.and_then(|ball| again(was, ball, is)),
                    Ok(now),
                )
            }
            // What was drawn stays, with what to choose beside it.
            (Some(before), Err(reason)) if before.structure.phase == of.phase => {
                self.refused = Some(reason);
                (self.marked.picked, Ok(before))
            }
            (_, made) => (None, made),
        };
        self.made = Some((of, made));
        self.pick(picked);
    }

    /// The file that shows in another program what is drawn of a mode alone.
    pub fn alone(&self) -> Option<Export> {
        let mode = Some(self.mode.clone()?);
        let look = Box::new(Look {
            mode,
            ..Look::default()
        });
        let phase = Some(self.phase.clone());
        Some(Export::Drawing { phase, look })
    }

    /// The part of the bar that belongs to the structure.
    pub fn bar(&mut self, ui: &mut Ui, view: &View, shown: &Shown, session: &Session) {
        if phase_of(ui, &shown.values, &mut self.phase, "phase in 3D") {
            self.choice.part = None;
            if self.mode.is_some() {
                self.set_mode(None);
            }
        }
        self.moved_by(ui, &shown.values);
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

        let ((snapshot, values), map) = match reached.filter(|_| self.searched) {
            // The map is of the model.
            Some(reached) => (reached, None),
            None => {
                let model = (Arc::clone(&shown.values), BTreeMap::new());
                (model, self.map(session))
            }
        };
        self.choice.size = model::ball_size(self.size, map.is_some());
        let wanted = Wanted {
            snapshot,
            values,
            phase: self.phase.clone(),
            mode: self.mode.clone(),
            choice: self.choice.clone(),
            map: map.map(|map| (map, self.level)),
            step: shown.wanted.step,
        };
        self.follow(ui.ctx(), wanted);
    }

    /// Whether the fragment shall be shown.
    pub fn show(
        &mut self,
        ui: &mut Ui,
        colors: &Colors,
        session: &Session,
        now: SnapshotId,
        fragment: &mut Fragmenting,
    ) -> bool {
        let (step, built) = match &self.made {
            None => {
                ui.centered_and_justified(|ui| ui.spinner());
                return false;
            }
            Some((_, Err(reason))) => {
                ui.centered_and_justified(|ui| ui.label(reason));
                return false;
            }
            Some((of, Ok(built))) => (of.step, built),
        };
        let structure = &built.structure;
        let dark = ui.visuals().dark_mode;
        let chosen = fragment.balls(structure);
        if chosen != self.marked.chosen {
            self.marked.chosen = chosen;
            self.filled = None;
        }
        if self.filled != Some(dark) {
            (self.scene).fill(structure, &built.shells, &self.marked, dark);
            self.filled = Some(dark);
        }
        let mut look = None;
        let mut pick = None;
        let panel = match ui.available_width() < NARROW {
            true => egui::Panel::bottom("atom under 3D").exact_size(190.0),
            false => egui::Panel::right("atom in 3D").exact_size(176.0),
        };
        panel.resizable(false).show(ui, |ui| {
            egui::ScrollArea::vertical()
                .auto_shrink(false)
                .show(ui, |ui| {
                    if let Some(at) = step {
                        ui.label(colored(at.text(), colors.muted));
                    }
                    look = views(ui, &mut self.direction);
                    ui.separator();
                    for reason in [&self.refused, &built.refused].into_iter().flatten() {
                        ui.label(colored(format!("⚠ {reason}"), colors.warning));
                    }
                    let size = self.choice.size;
                    contents(ui, structure, &mut self.choice);
                    if self.choice.size != size {
                        self.size = Some(self.choice.size);
                    }
                    ui.separator();
                    let chosen = (&mut self.which, &mut self.level);
                    if surface(ui, structure, chosen, colors, now.revision) {
                        let pattern = shown_in(session, &self.phase);
                        let action = Action::Density {
                            pattern,
                            phase: self.phase.clone(),
                            synthesis: Synthesis::default(),
                        };
                        session.send(action, now, Subject::Window);
                    }
                    ui.separator();
                    let ball = self.marked.picked;
                    pick = chosen_atoms(ui, &self.marked, fragment.refused(), colors);
                    beside(ui, structure, ball, &self.around, &self.choice, colors);
                });
        });
        if let Some(eye) = look {
            self.scene.look(&structure.axes, eye);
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
        if let Some(Some(ball)) = clicked
            && ui.input(|input| input.modifiers.shift)
        {
            pick = Some(Pick::Turn(ball));
        }
        if let (Some(structure), Some(pick)) = (self.structure(), pick) {
            fragment.pick(structure, pick);
        }
        if let Some(ball) = clicked {
            self.pick(ball);
        }
        pick == Some(Pick::Open)
    }
}

/// What there is of a fragment, and what the atom that was clicked can do for it.
fn chosen_atoms(
    ui: &mut Ui,
    marked: &Marked,
    refused: Option<&str>,
    colors: &Colors,
) -> Option<Pick> {
    let mut pick = None;
    if let Some(ball) = marked.picked {
        let turn = match marked.chosen.contains(&ball) {
            true => "Take out of fragment",
            false => "Add to fragment",
        };
        let about = "Also Shift and click on an atom";
        if ui.button(turn).on_hover_text(about).clicked() {
            pick = Some(Pick::Turn(ball));
        }
        let about = "All atoms that the drawn bonds lead to from this one";
        if ui.button("Whole molecule").on_hover_text(about).clicked() {
            pick = Some(Pick::Whole(ball));
        }
    }
    if let Some(reason) = refused {
        ui.label(colored(format!("⚠ {reason}"), colors.warning));
    }
    if !marked.chosen.is_empty() {
        let count = marked.chosen.len();
        let atoms = if count == 1 { "atom" } else { "atoms" };
        ui.label(format!("{count} {atoms} chosen"));
        ui.horizontal(|ui| {
            let about = "The Z-matrix, the torsions and a rigid body of these atoms";
            if ui.button("Z-matrix").on_hover_text(about).clicked() {
                pick = Some(Pick::Open);
            }
            let clear = ui.button("Clear");
            name(ui.ctx(), clear.id, "Clear the chosen atoms");
            if clear.clicked() {
                pick = Some(Pick::Clear);
            }
        });
    }
    if marked.picked.is_some() || !marked.chosen.is_empty() {
        ui.separator();
    }
    pick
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
        let text = "Click an atom for its place and its distances. Shift and click: choose it for a Z-matrix. Drag to turn, Ctrl and drag to move, wheel to zoom.";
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
