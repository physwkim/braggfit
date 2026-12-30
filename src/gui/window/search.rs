use std::sync::Arc;

use crate::engine::{Experiment, Param, Params, State};
use crate::mcp::search::{doubts, still_fixed};
use crate::mcp::valence;
use crate::project::search::{Candidate, Found, SpreadIn, is_wave, moment_names};
use crate::project::{Command, End, JobStatus, Snapshot};
use crate::search::{Cost, Scale};
use egui::{
    Align2, Button, CollapsingHeader, Color32, ComboBox, FontId, Grid, ProgressBar, ScrollArea,
    Sense, Stroke, TextEdit, Ui, pos2, vec2,
};
use egui_extras::{Column, TableBuilder};

use super::desk::{Desk, caption, colored, fact, heading, long_name, name};
use super::{Purpose, Request, search_waves};
use crate::gui::cells::{limits, number, parse_optional};
use crate::gui::plot::Colors;
use crate::gui::search::{
    Another, Drawing, Form, KINDS, Near, Run, Sought, Target, Vector, distance, drawing_of,
    is_list, parts, taken,
};
use crate::gui::session::{Action, Subject};

pub struct Search {
    pub form: Form,
    /// Why the form was not sent.
    refused: Option<String>,
    /// The search that `chosen` is of.
    job: Option<u64>,
    chosen: usize,
    /// Job and candidate that `drawing` is of.
    drawn: Option<(u64, usize)>,
    drawing: Option<Drawing>,
    turn: [Vector; 3],
    /// Å below which two atoms are joined by a line.
    joined: String,
}

impl Default for Search {
    fn default() -> Self {
        Self {
            form: Form::default(),
            refused: None,
            job: None,
            chosen: 0,
            drawn: None,
            drawing: None,
            turn: START,
            joined: "2".into(),
        }
    }
}

/// Along a, a little from the side and from above.
const START: [Vector; 3] = [
    [-0.3420, 0.9397, 0.0],
    [-0.2432, -0.0885, 0.9659],
    [0.9077, 0.3304, 0.2588],
];

fn text(ui: &mut Ui, label: &str, text: &mut String, wide: f32) {
    let response = ui.add(TextEdit::singleline(text).desired_width(wide));
    name(ui.ctx(), response.id, label);
}

pub fn line(ui: &mut Ui, colors: &Colors, label: &str, about: &str, value: &mut String) {
    line_of(ui, colors, "the search", label, about, value);
}

fn line_of(
    ui: &mut Ui,
    colors: &Colors,
    whose: &str,
    label: &str,
    about: &str,
    value: &mut String,
) {
    ui.horizontal(|ui| {
        caption(ui, colors, label);
        text(ui, &format!("{label} of {whose}"), value, 70.0);
        ui.label(colored(about, colors.muted));
    });
}

fn choice<'a>(
    ui: &mut Ui,
    label: &str,
    now: &mut String,
    options: impl IntoIterator<Item = &'a str>,
    wide: f32,
) {
    let combo = ComboBox::from_id_salt(label.to_owned()).width(wide);
    let response = combo.selected_text(now.as_str()).show_ui(ui, |ui| {
        for option in options {
            ui.selectable_value(now, option.to_owned(), option);
        }
    });
    name(ui.ctx(), response.response.id, label);
}

/// The atoms that are chosen one by one, with a dash between them.
fn chain(ui: &mut Ui, what: &str, atoms: &mut [String], labels: &[String]) {
    for (place, atom) in atoms.iter_mut().enumerate() {
        if place > 0 {
            ui.label("–");
        }
        let label = format!("atom {} of {what}", place + 1);
        choice(ui, &label, atom, labels.iter().map(String::as_str), 50.0);
    }
}

/// What the search is told of the structure.
fn known(
    ui: &mut Ui,
    colors: &Colors,
    form: &mut Form,
    snapshot: &Snapshot,
    requests: &mut Vec<Request>,
) {
    heading(ui, "Known geometry");
    let labels: Vec<String> = (form.phase(&snapshot.experiment).into_iter())
        .flat_map(|phase| phase.sites())
        .map(|site| site.label)
        .collect();
    let atoms = || labels.iter().map(String::as_str);
    let mut gone = None;
    for (index, near) in form.contacts.iter_mut().enumerate() {
        let whole = format!("{} {}", near.noun(), index + 1);
        let own = |what: &str| format!("{what} of {whole}");
        let on_its_first_line = matches!(near, Near::Valences { .. } | Near::Repulsion { .. });
        let mut remove = |ui: &mut Ui| {
            let remove = ui.button("×");
            name(ui.ctx(), remove.id, &format!("Remove {whole}"));
            if remove.clicked() {
                gone = Some(index);
            }
        };
        ui.horizontal_wrapped(|ui| {
            match near {
                Near::Nearest {
                    atom,
                    number,
                    to,
                    distance,
                    sigma,
                } => {
                    choice(ui, &own("atom"), atom, atoms(), 50.0);
                    ui.label("has");
                    text(ui, &own("number"), number, 24.0);
                    ui.label("of");
                    text(ui, &own("neighbours"), to, 100.0);
                    ui.label("at");
                    text(ui, &own("length"), distance, 45.0);
                    ui.label("±");
                    text(ui, &own("tolerance"), sigma, 40.0);
                    ui.label("Å");
                }
                Near::Apart {
                    atoms: [one, other],
                    least,
                    sigma,
                } => {
                    choice(ui, &own("atom"), one, atoms(), 50.0);
                    ui.label("and");
                    choice(ui, &own("other atom"), other, atoms(), 50.0);
                    ui.label("not nearer than");
                    text(ui, &own("length"), least, 45.0);
                    ui.label("±");
                    text(ui, &own("tolerance"), sigma, 40.0);
                    ui.label("Å");
                }
                Near::Angle {
                    atoms,
                    angle,
                    sigma,
                } => {
                    chain(ui, &whole, atoms, &labels);
                    ui.label("at");
                    text(ui, &own("degrees"), angle, 55.0);
                    ui.label("±");
                    text(ui, &own("tolerance"), sigma, 40.0);
                    ui.label("°");
                }
                Near::Torsion {
                    atoms,
                    torsion,
                    sigma,
                } => {
                    chain(ui, &whole, atoms, &labels);
                    ui.label("turned by");
                    text(ui, &own("degrees"), torsion, 55.0);
                    ui.label("±");
                    text(ui, &own("tolerance"), sigma, 40.0);
                    ui.label("°");
                }
                Near::Coordination {
                    atom,
                    number,
                    to,
                    sigma,
                } => {
                    choice(ui, &own("atom"), atom, atoms(), 50.0);
                    ui.label("is coordinated by");
                    text(ui, &own("number"), number, 40.0);
                    ui.label("±");
                    text(ui, &own("tolerance"), sigma, 40.0);
                    ui.label("of");
                    text(ui, &own("neighbours"), to, 100.0);
                }
                Near::Valences {
                    charges,
                    pairs,
                    table,
                    sigma,
                    alive,
                } => {
                    ui.label("bond valence sums are the charges ±");
                    text(ui, &own("tolerance"), sigma, 40.0);
                    remove(ui);
                    for (what, hint, text) in [
                        ("charges", valence::CHARGES, charges),
                        ("pairs", valence::PAIRS, pairs),
                    ] {
                        ui.end_row();
                        ui.label(colored(what, colors.muted));
                        let field = TextEdit::singleline(text).hint_text(hint);
                        let response = ui.add(field.desired_width(260.0));
                        name(ui.ctx(), response.id, &own(what));
                    }
                    ui.end_row();
                    ui.label(colored("table", colors.muted));
                    let button = ui.button("Choose a table…");
                    if button.clicked() {
                        requests.push(Request::Files(Purpose::SearchValences(Arc::downgrade(
                            alive,
                        ))));
                    }
                    let file = table.as_ref().and_then(|path| path.file_name());
                    let file = file.map_or("none".into(), |file| file.to_string_lossy());
                    ui.label(file);
                    if table.is_some() && ui.button("No table").clicked() {
                        *table = None;
                    }
                }
                Near::Repulsion {
                    charges,
                    reach,
                    sigma,
                } => {
                    ui.label("ions of like charge push each other within");
                    text(ui, &own("length"), reach, 40.0);
                    ui.label("Å, ±");
                    text(ui, &own("tolerance"), sigma, 40.0);
                    ui.label("e²/Å");
                    remove(ui);
                    ui.end_row();
                    ui.label(colored("charges", colors.muted));
                    let field = TextEdit::singleline(charges).hint_text(valence::CHARGES);
                    let response = ui.add(field.desired_width(260.0));
                    name(ui.ctx(), response.id, &own("charges"));
                }
            }
            if !on_its_first_line {
                remove(ui);
            }
        });
    }
    if let Some(index) = gone {
        form.contacts.remove(index);
    }
    ui.horizontal_wrapped(|ui| {
        for (label, new) in [
            (
                "Add neighbours at a distance",
                Near::nearest as fn() -> Near,
            ),
            ("Add a least distance", Near::apart),
            ("Add an angle", Near::angle),
            ("Add a torsion", Near::torsion),
            ("Add a coordination number", Near::coordination),
            ("Add bond valence sums", Near::valences),
            ("Add the repulsion of ions", Near::repulsion),
        ] {
            if ui.button(label).clicked() {
                form.contacts.push(new());
            }
        }
    });
    let used: Vec<usize> = form.contacts.iter().map(Near::kind).collect();
    for (place, weight) in form.weights.iter_mut().enumerate() {
        if used.contains(&place) || weight != "1" {
            line(
                ui,
                colors,
                KINDS[place],
                "weight against the other kinds",
                weight,
            );
        }
    }
}

fn is_extinction(name: &str) -> bool {
    let last = name.rsplit('/').next().unwrap_or(name);
    last.starts_with("extinction")
}

/// The positions with the range in which each is searched.
fn places(ui: &mut Ui, form: &mut Form, id: &str, positions: &[(&String, &Param)]) {
    Grid::new(id).striped(true).show(ui, |ui| {
        for (position, param) in positions {
            ui.scope(|ui| {
                ui.set_width(210.0);
                long_name(ui, position, Sense::hover());
            });
            if let State::Tied(_) = param.state {
                ui.label(limits(&param.state));
                ui.end_row();
                continue;
            }
            let inside = param.state == State::Fixed;
            let fixed = form.fixed.contains(*position);
            let hint = match (&param.state, inside || fixed) {
                (_, true) => number(param.value),
                (State::Free { min: None, .. }, _) => "anywhere".into(),
                (
                    State::Free {
                        min: Some(low),
                        max: Some(high),
                    },
                    _,
                ) => {
                    // As much as the field has room for.
                    let short = |value: f64| number((value * 1.0e3).round() / 1.0e3);
                    format!("{} to {}", short(*low), short(*high))
                }
                (state, _) => limits(state),
            };
            let typed = form.limits.entry((*position).clone()).or_default();
            let edit = TextEdit::singleline(typed).hint_text(hint);
            let response = ui.add_enabled(!fixed, edit.min_size(vec2(130.0, 0.0)));
            name(ui.ctx(), response.id, &format!("range of {position}"));
            if !inside {
                let mut held = fixed;
                let tick = ui.checkbox(&mut held, "fixed");
                name(ui.ctx(), tick.id, &format!("fix {position}"));
                if tick.changed() {
                    match held {
                        true => form.fixed.insert((*position).clone()),
                        false => form.fixed.remove(*position),
                    };
                }
            } else {
                ui.label("");
            }
            if form.limited(position, &param.state) {
                let mut joined = form.periodic.contains(*position);
                let tick = ui.checkbox(&mut joined, "periodic").on_hover_text(
                    "The two ends are one place: a move beyond the one goes on from the other",
                );
                name(ui.ctx(), tick.id, &format!("join the limits of {position}"));
                if tick.changed() {
                    match joined {
                        true => form.periodic.insert((*position).clone()),
                        false => form.periodic.remove(*position),
                    };
                }
            }
            ui.end_row();
        }
    });
}

/// Which rigid bodies are moved as a whole, and how far.
fn moved(ui: &mut Ui, colors: &Colors, form: &mut Form, experiment: &Experiment) {
    let bodies = &experiment.bodies;
    if let Some(own) = &form.bodies {
        let names: Vec<&str> = own.iter().map(|body| body.name.as_str()).collect();
        let text = match names.is_empty() {
            true => "every atom is moved for itself, as the input file says".into(),
            false => format!("rigid bodies of the input file: {}", names.join(", ")),
        };
        ui.label(text);
        if ui.button("Use the rigid bodies of the model").clicked() {
            form.bodies = None;
        }
    }
    let own = form.bodies.is_some();
    for body in bodies
        .iter()
        .filter(|body| !own && body.phase == form.phase)
    {
        let mut whole = !form.apart.contains(&body.name);
        let label = format!("move {} as one rigid body", body.name);
        if ui.checkbox(&mut whole, label).changed() {
            match whole {
                true => form.apart.remove(&body.name),
                false => form.apart.insert(body.name.clone()),
            };
        }
    }
    let note = "Without limits a position is searched everywhere in the cell. A group of known \
                shape is best made a rigid body first, in the step Phases.";
    ui.label(colored(note, colors.muted));
    ui.horizontal(|ui| {
        caption(ui, colors, "near the start");
        let [distance, angle] = &mut form.around;
        ui.label("±");
        text(ui, "distance from the start", distance, 50.0);
        ui.label("Å ±");
        text(ui, "angle from the start", angle, 50.0);
        ui.label("°");
        ui.label(colored("empty to search everywhere", colors.muted));
    });
}

/// A choice among `all`, on a line of the form.
fn one_of<T: Copy + PartialEq>(
    ui: &mut Ui,
    colors: &Colors,
    whose: &str,
    label: &str,
    about: &str,
    now: &mut T,
    all: &[(T, &str)],
) {
    ui.horizontal(|ui| {
        caption(ui, colors, label);
        let whole = format!("{label} of {whose}");
        let shown = all.iter().find(|(own, _)| own == now);
        let combo = ComboBox::from_id_salt(&whole).width(200.0);
        let combo = combo.selected_text(shown.map_or("", |(_, words)| words));
        let shown = combo.show_ui(ui, |ui| {
            for (own, words) in all {
                ui.selectable_value(now, *own, *words);
            }
        });
        name(ui.ctx(), shown.response.on_hover_text(about).id, &whole);
    });
}

const FITTED: (Option<Scale>, &str) = (Some(Scale::Fitted), "fitted to each trial");
const KEPT: (Option<Scale>, &str) = (Some(Scale::Kept), "that of the project");

/// How large the moments may be, and what sets their size.
fn size(ui: &mut Ui, colors: &Colors, form: &mut Form) {
    let about = "μB, on either side of 0, where there are no limits";
    line(ui, colors, "largest moment", about, &mut form.largest);
    moment_scale(ui, colors, "the search", &mut form.target.scale);
}

/// Sums of parameters that are held during the search.
fn sums(ui: &mut Ui, colors: &Colors, form: &mut Form) {
    let mut gone = None;
    for (index, sum) in form.sums.iter_mut().enumerate() {
        let own = |what: &str| format!("{what} of held sum {}", index + 1);
        ui.horizontal_wrapped(|ui| {
            text(ui, &own("terms"), &mut sum.terms, 260.0);
            ui.label("=");
            text(ui, &own("value"), &mut sum.value, 50.0);
            ui.label("±");
            text(ui, &own("tolerance"), &mut sum.sigma, 50.0);
            let remove = ui.button("×");
            name(
                ui.ctx(),
                remove.id,
                &format!("Remove held sum {}", index + 1),
            );
            if remove.clicked() {
                gone = Some(index);
            }
        });
    }
    if let Some(index) = gone {
        form.sums.remove(index);
    }
    ui.horizontal_wrapped(|ui| {
        if ui.button("Add a held sum").clicked() {
            form.sums.push(Default::default());
        }
        let about = "of parameters, such as 1 A/O1/x + -2 A/O2/x = 0.1 ± 0.01";
        ui.label(colored(about, colors.muted));
    });
}

/// How far single parameters move at first.
fn steps(ui: &mut Ui, colors: &Colors, form: &mut Form, names: &[String]) {
    let mut gone = None;
    for (index, [parameter, step]) in form.steps.iter_mut().enumerate() {
        let own = |what: &str| format!("{what} of first step {}", index + 1);
        ui.horizontal(|ui| {
            let names = names.iter().map(String::as_str);
            choice(ui, &own("parameter"), parameter, names, 180.0);
            ui.label("±");
            text(ui, &own("size"), step, 60.0);
            let remove = ui.button("×");
            name(
                ui.ctx(),
                remove.id,
                &format!("Remove first step {}", index + 1),
            );
            if remove.clicked() {
                gone = Some(index);
            }
        });
    }
    if let Some(index) = gone {
        form.steps.remove(index);
    }
    ui.horizontal_wrapped(|ui| {
        if ui.button("Add a first step").clicked() {
            form.steps.push(Default::default());
        }
        let about = "of one parameter; the others begin with half their range";
        ui.label(colored(about, colors.muted));
    });
    ui.checkbox(&mut form.fixed_steps, "keep the first steps")
        .on_hover_text("Otherwise they follow the share of the moves that are taken");
}

/// Pairs of parameters of which one at a time is not 0.
fn pairs(ui: &mut Ui, colors: &Colors, form: &mut Form, moments: &Params) {
    let names = moments.keys().map(String::as_str);
    let mut gone = None;
    for (index, pair) in form.either.iter_mut().enumerate() {
        ui.horizontal(|ui| {
            let [one, other] = pair;
            let own = |what: &str| format!("{what} of pair {}", index + 1);
            choice(ui, &own("first"), one, names.clone(), 150.0);
            ui.label("or");
            choice(ui, &own("second"), other, names.clone(), 150.0);
            let remove = ui.button("×");
            name(ui.ctx(), remove.id, &format!("Remove pair {}", index + 1));
            if remove.clicked() {
                gone = Some(index);
            }
        });
    }
    if let Some(index) = gone {
        form.either.remove(index);
    }
    ui.horizontal_wrapped(|ui| {
        if ui.button("Add one or the other").clicked() {
            form.either.push(Default::default());
        }
        let every = ui.button("Every real or imaginary part");
        let every = every.on_hover_text("Each coefficient is one or the other, not both");
        if every.clicked() {
            form.either = parts(moments.keys());
        }
        ui.label(colored("of a pair one is 0", colors.muted));
    });
}

/// How a run cools down, moves and ends.
fn annealing(ui: &mut Ui, colors: &Colors, form: &mut Form, names: &[String]) {
    for (label, about, value) in [
        ("temperatures", "at most", &mut form.temperatures),
        (
            "cooling",
            "of one temperature to the next",
            &mut form.cooling,
        ),
        (
            "first temperature",
            "in units of the cost; empty: found by itself",
            &mut form.first_temperature,
        ),
        (
            "last step",
            "of the range: a run with smaller steps is over",
            &mut form.last_step,
        ),
        (
            "least taken",
            "0 to 1: a run that takes fewer moves is over",
            &mut form.least_accepted,
        ),
        (
            "settling cycles",
            "at each temperature, not counted in that share",
            &mut form.settling,
        ),
    ] {
        line(ui, colors, label, about, value);
    }
    steps(ui, colors, form, names);
}

/// What the structures are compared with in the pattern `of`, or in the first one.
fn target(
    ui: &mut Ui,
    colors: &Colors,
    of: Option<&str>,
    target: &mut Target,
    of_list: bool,
    sought: Sought,
    requests: &mut Vec<Request>,
) {
    let whose = of.unwrap_or("the search");
    // The same words stand once for each pattern.
    let told = |words: &str| match of {
        None => words.to_owned(),
        Some(of) => format!("{words} of {of}"),
    };
    ui.horizontal(|ui| {
        caption(ui, colors, "from");
        if sought == Sought::Atoms {
            let button = ui.button("Choose a list…");
            name(ui.ctx(), button.id, &told("Choose a list…"));
            if button.clicked() {
                let purpose = Purpose::SearchList(of.map(Into::into));
                requests.push(Request::Files(purpose));
            }
        }
        match target.list.as_ref().filter(|_| sought == Sought::Atoms) {
            None => {
                ui.label(match of_list {
                    true => "the list that the pattern is",
                    false => "the Le Bail fit of the pattern",
                });
            }
            Some(path) => {
                let remove = ui.button("×");
                name(ui.ctx(), remove.id, &told("Use those of the pattern"));
                let file = path.file_name().unwrap_or_default().to_string_lossy();
                ui.add(egui::Label::new(file.as_ref()).truncate())
                    .on_hover_text(path.display().to_string());
                if remove.clicked() {
                    (target.list, target.points) = (None, None);
                }
            }
        }
    });
    if target.has_list(of_list, sought) {
        ui.horizontal(|ui| {
            caption(ui, colors, "points");
            let button = ui.button("Choose a profile…");
            name(ui.ctx(), button.id, &told("Choose a profile…"));
            if button.clicked() {
                let purpose = Purpose::SearchPoints(of.map(Into::into));
                requests.push(Request::Files(purpose));
            }
            let Some(path) = &target.points else {
                ui.label("none, the values of the list");
                return;
            };
            let remove = ui.button("×");
            name(ui.ctx(), remove.id, &told("Use the values of the list"));
            let file = path.file_name().unwrap_or_default().to_string_lossy();
            ui.add(egui::Label::new(file.as_ref()).truncate())
                .on_hover_text(path.display().to_string());
            if remove.clicked() {
                target.points = None;
            }
        });
    }
    let words = format!("compare every point of {}", of.unwrap_or("the pattern"));
    ui.checkbox(&mut target.profile, words).on_hover_text(
        "In place of the intensities of the fit: slower, but nothing is lost where reflections \
         overlap",
    );
    let overlap = [
        (
            "overlap",
            "peak widths within which two count as one",
            &mut target.overlap_within,
        ),
        (
            "added error",
            "of each intensity, as a part of it",
            &mut target.overlap_error,
        ),
    ];
    if !target.profile {
        for (label, about, value) in overlap {
            line_of(ui, colors, whose, label, about, value);
        }
        let equal = ui.checkbox(&mut target.equal, "every intensity counts alike");
        name(ui.ctx(), equal.id, &told("every intensity counts alike"));
        equal.on_hover_text(
            "Whatever its error: for a list whose weak reflections have errors too small for a \
             rough model",
        );
        let about = "What tells how far a structure is from the data";
        let all = [
            (None, "squares, but the R of flipping ratios"),
            (Some(Cost::Squares), "squares over the errors"),
            (Some(Cost::Absolute), "R, whatever the errors"),
        ];
        one_of(
            ui,
            colors,
            whose,
            "compared by",
            about,
            &mut target.cost,
            &all,
        );
    }
    if target.counts(of_list, sought) {
        let about = "count, from the start of the list; empty: all";
        line_of(
            ui,
            colors,
            whose,
            "first intensities",
            about,
            &mut target.first,
        );
    }
    if sought == Sought::Atoms {
        let about = "That of the project must be right";
        let before = target.scale == Some(Scale::Kept);
        let mut kept = before;
        let all = [(false, FITTED.1), (true, KEPT.1)];
        one_of(ui, colors, whose, "scale", about, &mut kept, &all);
        if kept != before {
            target.scale = kept.then_some(Scale::Kept);
        }
    } else if sought.moments() && of.is_some() {
        moment_scale(ui, colors, whose, &mut target.scale);
    }
}

pub fn moment_scale(ui: &mut Ui, colors: &Colors, whose: &str, scale: &mut Option<Scale>) {
    let about = "Moments alone do not tell the scale from their size: then it must be right in \
                 the project";
    let all = [(None, "fitted where nuclei scatter too"), FITTED, KEPT];
    one_of(ui, colors, whose, "scale", about, scale, &all);
}

impl Search {
    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let experiment = &desk.view.snapshot.experiment;
        self.form.follow(experiment);
        ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
            if self.form.phase.is_empty() {
                let text = "A search needs a pattern and a phase with its atoms.";
                ui.label(colored(text, desk.colors.muted));
                return;
            }
            self.ask(ui, desk, requests);
            ui.separator();
            self.results(ui, desk);
        });
    }

    fn ask(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let colors = desk.colors;
        let experiment = &desk.view.snapshot.experiment;
        let about = "Looks for the atoms or moments of a phase that explain its integrated \
                     intensities. They come from a Le Bail fit of the pattern, so first refine \
                     background, cell and peak shape by Le Bail until the curve fits. A list \
                     of a crystal is taken as it is.";
        ui.label(colored(about, colors.muted));
        ui.horizontal(|ui| {
            caption(ui, colors, "phase");
            let member = (experiment.patterns.iter()).find(|m| m.name == self.form.pattern);
            let phases = member.into_iter().flat_map(|member| &member.setup.phases);
            let phases = phases.map(|phase| phase.name.as_str());
            choice(ui, "phase to solve", &mut self.form.phase, phases, 180.0);
        });
        ui.horizontal(|ui| {
            caption(ui, colors, "pattern");
            let patterns = experiment.patterns.iter().map(|m| m.name.as_str());
            choice(
                ui,
                "pattern to solve from",
                &mut self.form.pattern,
                patterns,
                180.0,
            );
        });
        self.form.follow(experiment);
        if self.form.sought != Sought::Waves {
            self.together(ui, colors, experiment);
        }
        let modulated = (self.form.phase(experiment)).is_some_and(|own| own.modulated.is_some());
        let magnetic = !self.form.moments(experiment).is_empty();
        if self.form.sought != Sought::Atoms || modulated || magnetic {
            ui.horizontal(|ui| {
                caption(ui, colors, "looks for");
                let sought = &mut self.form.sought;
                ui.radio_value(sought, Sought::Atoms, "atoms");
                if magnetic || sought.moments() {
                    ui.radio_value(sought, Sought::Moments, "magnetic moments");
                    ui.radio_value(sought, Sought::Both, "both together")
                        .on_hover_text(
                            "And the extinction of each single crystal, where it is given a range",
                        );
                }
                if modulated || *sought == Sought::Waves {
                    search_waves::choice(ui, sought);
                }
            });
        }
        CollapsingHeader::new("More about the search").show(ui, |ui| self.more(ui, desk, requests));
        ui.horizontal(|ui| {
            let ready = desk.view.running().is_none();
            if ui
                .add_enabled(ready, Button::new("Start the search"))
                .clicked()
            {
                match self.form.read(&desk.view.snapshot) {
                    Ok(search) => {
                        self.refused = None;
                        let base = desk.view.now();
                        let action = Action::Search(Box::new(search));
                        desk.session.send(action, base, Subject::Window);
                    }
                    Err(reason) => self.refused = Some(reason),
                }
            }
            ui.label(colored("The model stays as it is.", colors.muted));
        });
        if let Some(reason) = &self.refused {
            ui.label(colored(format!("⚠ {reason}"), colors.critical));
        }
    }

    /// The other patterns that the same structure is to explain.
    fn together(&mut self, ui: &mut Ui, colors: &Colors, experiment: &Experiment) {
        let form = &mut self.form;
        for (i, pattern) in form.others(experiment).iter().enumerate() {
            let place = form.beside.iter().position(|own| own.pattern == *pattern);
            ui.horizontal(|ui| {
                caption(ui, colors, if i == 0 { "together with" } else { "" });
                let mut chosen = place.is_some();
                let check = ui.checkbox(&mut chosen, pattern).on_hover_text(
                    "One structure is to explain all patterns: the cost is the mean of their \
                     misfits by weight",
                );
                name(
                    ui.ctx(),
                    check.id,
                    &format!("search together with {pattern}"),
                );
                match place {
                    Some(place) if chosen => {
                        ui.label(colored("weight", colors.muted)).on_hover_text(
                            "Beside 1 of the first pattern. Each misfit is 1 where the structure \
                             explains nothing, so that equal weights make the patterns count \
                             alike, whatever their numbers of points",
                        );
                        let own = &mut form.beside[place];
                        text(ui, &format!("weight of {pattern}"), &mut own.weight, 50.0);
                    }
                    Some(place) => {
                        form.beside.remove(place);
                    }
                    None if chosen => form.beside.push(Another::new(pattern)),
                    None => {}
                }
            });
        }
    }

    fn more(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let colors = desk.colors;
        let snapshot = &desk.view.snapshot;
        let form = &mut self.form;
        for (label, about, value) in [
            ("runs", "each from another random start", &mut form.runs),
            (
                "cycles",
                "moves of each position at one temperature",
                &mut form.cycles,
            ),
            (
                "random numbers",
                "the same number, the same result",
                &mut form.seed,
            ),
        ] {
            line(ui, colors, label, about, value);
        }

        let sought = form.sought;
        heading(
            ui,
            match sought {
                Sought::Atoms => "Positions",
                Sought::Moments => "Moments",
                Sought::Both => "Positions and moments",
                Sought::Waves => "Waves",
            },
        );
        if sought.atoms() {
            moved(ui, colors, form, &snapshot.experiment);
        }
        if sought == Sought::Waves {
            search_waves::sizes(ui, colors, form);
        }
        if sought.moments() {
            size(ui, colors, form);
            if form.shares || form.has_domains(snapshot) {
                ui.checkbox(&mut form.shares, "shares of the magnetic domains")
                    .on_hover_text("None falls below 0, and together they are 1");
            }
        }
        let mut names = Vec::new();
        match form.positions(snapshot) {
            Err(reason) => {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
            }
            Ok(positions) => {
                let moves = positions.iter();
                let moves = moves.filter(|(_, param)| !matches!(param.state, State::Tied(_)));
                names.extend(moves.map(|(name, _)| name.clone()));
                let (weakens, rest): (Vec<_>, Vec<_>) =
                    (positions.iter()).partition(|(name, _)| is_extinction(name));
                let (inner, outer): (Vec<_>, Vec<_>) =
                    (rest.into_iter()).partition(|(_, param)| param.state == State::Fixed);
                places(ui, form, "positions", &outer);
                if !weakens.is_empty() {
                    let note = "An extinction stays at its value, unless it has a range.";
                    ui.label(colored(note, colors.muted));
                    places(ui, form, "extinction", &weakens);
                }
                if !inner.is_empty() {
                    CollapsingHeader::new("Inside the rigid bodies").show(ui, |ui| {
                        let note = "The shape is fixed. What has a range is searched too.";
                        ui.label(colored(note, colors.muted));
                        places(ui, form, "inside", &inner);
                    });
                }
                let note = "A range is written as 0 to 0.5.";
                ui.label(colored(note, colors.muted));
                if sought.moments() {
                    let own = form.moments(&snapshot.experiment);
                    let mut positions = positions;
                    positions.retain(|name, _| own.contains(name));
                    pairs(ui, colors, form, &positions);
                }
            }
        }

        if sought.atoms() {
            known(ui, colors, form, snapshot, requests);
        }
        sums(ui, colors, form);

        match form.beside.is_empty() || sought == Sought::Waves {
            true => heading(ui, "Intensities"),
            false => heading(ui, &format!("Intensities of {}", form.pattern)),
        };
        let of_list = is_list(&snapshot.experiment, &form.pattern);
        target(
            ui,
            colors,
            None,
            &mut form.target,
            of_list,
            sought,
            requests,
        );
        let beside = form.beside.iter_mut();
        for own in beside.filter(|_| sought != Sought::Waves) {
            heading(ui, &format!("Intensities of {}", own.pattern));
            let of_list = is_list(&snapshot.experiment, &own.pattern);
            let of = Some(&*own.pattern);
            target(ui, colors, of, &mut own.target, of_list, sought, requests);
        }

        heading(ui, "Annealing");
        let all = [
            (Run::Anywhere, "anneals from random values"),
            (Run::Present, "anneals from the present values"),
            (Run::Trials, "draws at random, refines the best"),
        ];
        let about = "Only annealing goes on from what it has found";
        one_of(
            ui,
            colors,
            "the search",
            "each run",
            about,
            &mut form.run,
            &all,
        );
        if form.run == Run::Trials {
            let about = "drawn at random in each run";
            line(ui, colors, "structures", about, &mut form.trials);
        } else {
            annealing(ui, colors, form, &names);
        }
        let within = match sought {
            Sought::Moments => "μB: runs that count as the same",
            Sought::Atoms | Sought::Both => "Å: runs that count as the same",
            Sought::Waves => search_waves::WITHIN,
        };
        for (label, about, value) in [
            (
                "weight of geometry",
                "of all that is known, against the misfit",
                &mut form.contact_weight,
            ),
            (
                "one structure within",
                within,
                match sought {
                    Sought::Waves => &mut form.waves.same_within,
                    _ => &mut form.same_within,
                },
            ),
            ("threads", "0 for all processors", &mut form.threads),
        ] {
            line(ui, colors, label, about, value);
        }
    }

    fn results(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let colors = desk.colors;
        self.free(ui, desk);
        let Some(job) = &desk.view.search else {
            ui.label(colored("Nothing was searched yet.", colors.muted));
            return;
        };
        if self.job != Some(job.id) {
            self.job = Some(job.id);
            self.chosen = 0;
        }
        let done = job.runs.len();
        let of = format!("{done} of {} runs", job.run_count);
        match &job.end {
            None => {
                let lowest = job.runs.iter().map(|run| run.cost).reduce(f64::min);
                let text = match lowest {
                    None => format!("{of} done"),
                    Some(cost) => format!("{of} done, lowest cost {cost:.2}"),
                };
                let part = done as f32 / job.run_count as f32;
                ui.add(ProgressBar::new(part).text(text).desired_width(360.0));
                if ui.button("Stop the search").clicked() {
                    desk.session.cancel();
                }
            }
            Some(End::Failed(reason)) => {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
            }
            Some(End::Search { found, cancelled }) => {
                if *cancelled {
                    ui.label(colored(format!("⚠ stopped after {of}"), colors.critical));
                }
                self.found(ui, desk, job, found);
            }
            Some(_) => {}
        }
    }

    fn found(&mut self, ui: &mut Ui, desk: &Desk<'_>, job: &JobStatus, found: &Found) {
        let colors = desk.colors;
        let (doubts, notes) = doubts(job, found);
        for doubt in doubts {
            ui.label(colored(format!("⚠ {doubt}"), colors.warning));
        }
        for note in notes {
            ui.label(colored(note, colors.muted));
        }
        for own in &found.patterns {
            let count = own.observed;
            let from = match &own.factors {
                None => format!("{count} intensities of the list"),
                Some(fit) => format!(
                    "{count} intensities of a Le Bail fit with Rwp {:.2} %, Chi2 {:.2}",
                    100.0 * fit.rwp,
                    fit.chi2
                ),
            };
            ui.label(match found.patterns.len() {
                1 => from,
                _ => format!("{}: {from}, weight {}", own.pattern, own.weight),
            });
        }
        if found.candidates.is_empty() {
            ui.label("No run came to an end.");
            return;
        }
        self.chosen = self.chosen.min(found.candidates.len() - 1);
        let runs = found.runs.len();
        let atoms_stay = found.candidates[0].atoms.is_empty();
        TableBuilder::new(ui)
            .id_salt("solutions")
            .striped(true)
            .sense(Sense::click())
            .max_scroll_height(150.0)
            .auto_shrink([false, true])
            .columns(Column::exact(80.0), 2)
            .column(Column::exact(90.0))
            .column(Column::remainder())
            .header(20.0, |mut header| {
                for (text, about) in [
                    ("solution", "The lowest cost first"),
                    ("runs", "How many runs ended here: the more, the safer"),
                    (
                        "cost",
                        "Misfit of the intensities and of the known distances",
                    ),
                    match found.candidates[0].spread_in {
                        SpreadIn::Magneton => {
                            ("spread μB", "How far the moments of these runs are apart")
                        }
                        SpreadIn::Angstrom => {
                            ("spread Å", "How far the atoms of these runs are apart")
                        }
                        SpreadIn::Range => search_waves::SPREAD,
                    },
                ] {
                    header.col(|ui| {
                        ui.label(colored(text, colors.muted)).on_hover_text(about);
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, found.candidates.len(), |mut row| {
                    let index = row.index();
                    let one = &found.candidates[index];
                    row.set_selected(index == self.chosen);
                    row.col(|ui| {
                        let label = egui::Label::new((index + 1).to_string());
                        let label = ui.add(label.selectable(false).sense(Sense::click()));
                        name(ui.ctx(), label.id, &format!("Solution {}", index + 1));
                        if label.clicked() {
                            self.chosen = index;
                        }
                    });
                    let texts = [
                        format!("{} of {runs}", one.runs.len()),
                        format!("{:.3}", one.cost),
                        match one.runs.len() {
                            1 => "–".into(),
                            _ => format!("{:.3}", one.spread),
                        },
                    ];
                    for text in texts {
                        row.col(|ui| {
                            ui.add(egui::Label::new(text).selectable(false));
                        });
                    }
                    if row.response().clicked() {
                        self.chosen = index;
                    }
                });
            });
        let one = &found.candidates[self.chosen];
        ui.horizontal(|ui| {
            let label = format!("Take over solution {}", self.chosen + 1);
            let ready = desk.view.running().is_none();
            if ui.add_enabled(ready, Button::new(label)).clicked() {
                desk.change(vec![Command::TakeSolution(one.solved.clone())]);
            }
            let text = "History takes all of it back in one step.";
            ui.label(colored(text, colors.muted));
        });
        let misfits: Vec<String> = (found.misfits(one))
            .map(|(pattern, misfit)| format!("{misfit:.3} for {pattern}"))
            .collect();
        if !misfits.is_empty() {
            ui.label(format!("Cost {}", misfits.join(", ")));
        }
        if !one.moments.is_empty() {
            moments(ui, colors, one);
        }
        if atoms_stay {
            return;
        }
        let wanted = (job.id, self.chosen);
        if self.drawn != Some(wanted) {
            self.drawing = drawing_of(&job.snapshot, one);
            self.drawn = Some(wanted);
        }
        self.structure(ui, colors);
        self.coordinates(ui, colors, one);
    }

    fn coordinates(&self, ui: &mut Ui, colors: &Colors, one: &Candidate) {
        CollapsingHeader::new("Coordinates").show(ui, |ui| {
            Grid::new("coordinates")
                .striped(true)
                .spacing([18.0, 4.0])
                .show(ui, |ui| {
                    for text in ["atom", "x", "y", "z"] {
                        ui.label(colored(text, colors.muted));
                    }
                    ui.end_row();
                    for (label, xyz) in &one.atoms {
                        ui.label(label);
                        for value in xyz {
                            ui.label(format!("{value:.4}"));
                        }
                        ui.end_row();
                    }
                });
        });
    }

    fn structure(&mut self, ui: &mut Ui, colors: &Colors) {
        let Some(drawing) = &self.drawing else {
            return;
        };
        let kinds = [
            colors.observed,
            colors.calculated,
            colors.background,
            colors.magnetic,
        ];
        let color = |element: usize| kinds.get(element).copied().unwrap_or(colors.muted);
        ui.horizontal_wrapped(|ui| {
            for (index, element) in drawing.elements.iter().enumerate() {
                let size = vec2(12.0, ui.spacing().interact_size.y);
                let (rect, _) = ui.allocate_exact_size(size, Sense::hover());
                ui.painter().circle_filled(rect.center(), 5.0, color(index));
                ui.label(element);
            }
            ui.separator();
            ui.label("lines up to");
            text(ui, "length of lines", &mut self.joined, 40.0);
            ui.label("Å");
            if ui.button("Turn back").clicked() {
                self.turn = START;
            }
        });
        let size = vec2(ui.available_width(), 280.0);
        let (rect, response) = ui.allocate_exact_size(size, Sense::drag());
        name(ui.ctx(), response.id, "structure");
        if response.dragged() {
            let by = response.drag_delta() * 0.01;
            self.turn = turned(self.turn, f64::from(by.x), f64::from(by.y));
        }
        let turn = self.turn;
        let seen = |at: Vector| turn.map(|row| (0..3).map(|k| row[k] * at[k]).sum::<f64>());
        // The same for every direction, so that turning does not change the size.
        let corners = drawing.edges.iter().flatten();
        let balls = drawing.balls.iter().map(|ball| &ball.at);
        let radius = (corners.chain(balls))
            .map(|at| distance(*at, [0.0; 3]))
            .fold(1.0, f64::max);
        let scale = 0.48 * f64::from(rect.width().min(1.35 * rect.height())) / radius;
        let screen = |at: Vector| {
            let [x, y, _] = seen(at);
            rect.center() + vec2((x * scale) as f32, (-y * scale) as f32)
        };
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, 4.0, colors.surface);
        for [from, to] in &drawing.edges {
            painter.line_segment([screen(*from), screen(*to)], Stroke::new(1.0, colors.muted));
        }
        // Farther away is nearer to the colour of the surface.
        let faded = |color: Color32, depth: f64| {
            let share = (0.7 + 0.3 * depth / radius).clamp(0.4, 1.0);
            colors.surface.lerp_to_gamma(color, share as f32)
        };
        let joined = parse_optional(&self.joined).ok().flatten().unwrap_or(0.0);
        let mut marks: Vec<(f64, Mark)> = Vec::new();
        for (index, ball) in drawing.balls.iter().enumerate() {
            marks.push((seen(ball.at)[2], Mark::Ball(index)));
            for (other, far) in drawing.balls.iter().enumerate().skip(index + 1) {
                let far = far.at;
                let length = distance(ball.at, far);
                if length > 0.1 && length <= joined {
                    let depth = 0.5 * (seen(ball.at)[2] + seen(far)[2]);
                    marks.push((depth, Mark::Line(index, other)));
                }
            }
        }
        marks.sort_by(|a, b| a.0.total_cmp(&b.0));
        let pointer = response.hover_pos();
        let mut under = None;
        for (depth, mark) in marks {
            match mark {
                Mark::Line(a, b) => {
                    let ends = [a, b].map(|i| screen(drawing.balls[i].at));
                    painter.line_segment(ends, Stroke::new(2.0, faded(colors.ink, depth)));
                }
                Mark::Ball(index) => {
                    let ball = &drawing.balls[index];
                    let at = screen(ball.at);
                    let size = 6.0 + (1.5 * depth / radius) as f32;
                    painter.circle(
                        at,
                        size,
                        faded(color(ball.element), depth),
                        Stroke::new(1.5, colors.surface),
                    );
                    if pointer.is_some_and(|p| p.distance(at) <= size + 2.0) {
                        under = Some((at, &ball.label));
                    }
                }
            }
        }
        let corner = pos2(rect.left() + 6.0, rect.bottom() - 6.0);
        let font = FontId::proportional(12.0);
        let hint = match under {
            Some((at, label)) => {
                painter.circle_stroke(at, 9.0, Stroke::new(1.5, colors.ink));
                label.as_str()
            }
            None => "drag to turn, point at an atom for its name",
        };
        painter.text(corner, Align2::LEFT_BOTTOM, hint, font, colors.muted);
        let shortest = drawing.shortest.iter().take(4);
        let shortest = shortest.map(|(pair, far)| format!("{pair} {far:.2}"));
        let shortest: Vec<String> = shortest.collect();
        fact(ui, colors, "shortest, Å", &shortest.join(", "));
    }

    /// The solution that was taken over stays fixed until somebody frees it.
    fn free(&self, ui: &mut Ui, desk: &Desk<'_>) {
        let snapshot = &desk.view.snapshot;
        let Some(solved) = taken(&desk.view.history, snapshot) else {
            return;
        };
        let fixed = still_fixed(snapshot, solved);
        if fixed.is_empty() {
            return;
        }
        heading(ui, "The solution is in the model");
        let experiment = &snapshot.experiment;
        let phases = experiment.patterns.iter().flat_map(|m| &m.setup.phases);
        let moments: Vec<String> = phases.flat_map(moment_names).collect();
        let magnetic = fixed.iter().filter(|name| moments.contains(name)).count();
        let mut others = fixed.iter().filter(|name| !moments.contains(name));
        let waves = others.any(|name| is_wave(name));
        let what = match magnetic {
            _ if waves => "waves",
            0 => "positions",
            n if n == fixed.len() => "moments",
            _ => "positions and moments",
        };
        let about = format!(
            "Its {what} are fixed. Refine the scale by Rietveld first, then free them and refine \
             again."
        );
        ui.label(about);
        let count = fixed.len();
        let label = match magnetic {
            _ if waves => format!("Free the {count} coefficients of the waves"),
            0 => format!("Free the {count} positions"),
            n if n == count => format!("Free the {count} components of the moments"),
            _ => format!("Free the {count} positions and components of the moments"),
        };
        let ready = desk.view.running().is_none();
        let button = ui.add_enabled(ready, Button::new(label));
        if button.on_hover_text(fixed.join("\n")).clicked() {
            let free = |name| Command::SetState {
                name,
                state: State::Free {
                    min: None,
                    max: None,
                },
            };
            desk.change(fixed.into_iter().map(free).collect());
        }
        ui.separator();
    }
}

fn moments(ui: &mut Ui, colors: &Colors, one: &Candidate) {
    let waves = one.spread_in == SpreadIn::Range;
    heading(ui, if waves { "Waves" } else { "Moments" });
    let grid = Grid::new("moments found").striped(true);
    grid.spacing([18.0, 4.0]).show(ui, |ui| {
        for text in ["of", "largest μB", "components and amplitudes"] {
            ui.label(colored(text, colors.muted));
        }
        ui.end_row();
        for own in &one.moments {
            ui.label(&own.name);
            ui.label(own.largest.map_or("–".into(), |size| format!("{size:.3}")));
            let values = own.values.iter();
            let values = values.map(|(name, value)| format!("{name}\u{a0}{value:.3}"));
            ui.add(egui::Label::new(values.collect::<Vec<_>>().join("   ")).wrap());
            ui.end_row();
        }
    });
}

enum Mark {
    Ball(usize),
    Line(usize, usize),
}

/// Turned about the axes of the screen, by the angles in radians that a drag stands for.
fn turned(rows: [Vector; 3], right: f64, down: f64) -> [Vector; 3] {
    let mix = |a: Vector, b: Vector, angle: f64| -> [Vector; 2] {
        let (sine, cosine) = angle.sin_cos();
        [
            std::array::from_fn(|i| cosine * a[i] + sine * b[i]),
            std::array::from_fn(|i| cosine * b[i] - sine * a[i]),
        ]
    };
    let [x, y, z] = rows;
    let [x, z] = mix(x, z, right);
    let [z, y] = mix(z, y, down);
    [x, y, z]
}
