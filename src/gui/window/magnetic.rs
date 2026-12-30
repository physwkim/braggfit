//! The magnetic structure of a phase: wave vectors, what symmetry allows with them, moments.

use std::collections::{BTreeMap, BTreeSet};

use crate::engine::{
    Magnetic, MagneticFormFactor, MomentForm, Moments, Multipole, Phase, Radiation,
};
use crate::mcp::magnetic::{self as shared, Choices, Irreps, Moment, Own, Quantity, Wanted};
use crate::mcp::structure::{Basis, Mode};
use crate::project::{Command, Snapshot, forms, random_moments};
use egui::{CollapsingHeader, ComboBox, Grid, TextEdit, Ui};

use super::desk::{Desk, caption, colored, fact, heading, name};
use super::form_factor::{self, Whose};
use super::{Purpose, Request};
use crate::gui::cells;
use crate::gui::magnetic::{self, Number, set};
use crate::gui::session::SnapshotId;

#[derive(Default)]
pub struct Structures {
    /// Name and content of the table of form factors.
    pub table: Option<(String, String)>,
    phases: BTreeMap<String, State>,
}

struct State {
    /// Wave vectors for a phase without a structure, with a semicolon between them.
    k: String,
    wave: usize,
    site: usize,
    representation: usize,
    /// Whose the representation, those to use.
    vectors: BTreeSet<usize>,
    /// The one whose amplitudes are shown.
    vector: usize,
    start: String,
    random: RandomStart,
    /// Displacements are only shown.
    quantity: Quantity,
    /// A table of the user's own with the name of its file.
    irreps: Option<(String, Irreps)>,
    /// Positions of the atoms in the order wanted, with a semicolon between them.
    sublattices: String,
    /// What the choices were worked out from, and they.
    found: Option<(Asked, Result<Choices, String>)>,
    /// The structure in a snapshot.
    now: Option<(SnapshotId, Result<Option<Now>, String>)>,
}

impl Default for State {
    fn default() -> Self {
        Self {
            k: String::new(),
            wave: 0,
            site: 0,
            representation: 0,
            vectors: BTreeSet::new(),
            vector: 0,
            quantity: Quantity::Moment,
            irreps: None,
            sublattices: String::new(),
            start: "1".into(),
            random: RandomStart::default(),
            found: None,
            now: None,
        }
    }
}

#[derive(Clone, PartialEq)]
struct Asked {
    of: SnapshotId,
    site: usize,
    k: [f64; 3],
    quantity: Quantity,
    own: Result<Own, String>,
}

#[derive(Clone)]
struct Now {
    phase: Phase,
    magnetic: Magnetic,
    /// By entry of the structure.
    moments: Vec<(String, Vec<Moment>)>,
}

impl Now {
    fn of(snapshot: &Snapshot, phase: &str) -> Result<Option<Self>, String> {
        let Some(phase) = shared::placed(snapshot, phase)? else {
            return Ok(None);
        };
        let Some(magnetic) = phase.magnetic.clone() else {
            return Ok(None);
        };
        let moments = shared::moments(&phase, &magnetic)?;
        Ok(Some(Self {
            phase,
            magnetic,
            moments,
        }))
    }
}

impl Structures {
    /// The representations of a file for a phase, or of the program again.
    pub fn set_irreps(&mut self, phase: &str, irreps: Option<(String, Irreps)>) {
        self.phases.entry(phase.to_owned()).or_default().irreps = irreps;
    }

    /// For a phase without a structure, as if the vectors had been typed.
    pub fn offer(&mut self, phase: &str, waves: &[[f64; 3]]) {
        let state = self.phases.entry(phase.to_owned()).or_default();
        let waves: Vec<String> = waves.iter().copied().map(magnetic::shown).collect();
        state.k = waves.join("; ");
        state.wave = 0;
    }

    /// For a phase of a neutron pattern.
    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        phase: &Phase,
        unfold: bool,
        requests: &mut Vec<Request>,
    ) {
        let title = format!("Magnetic structure of {}", phase.name);
        let open = unfold || phase.magnetic.is_some();
        let section = CollapsingHeader::new(title).default_open(open);
        let table = &self.table;
        let state = self.phases.entry(phase.name.clone()).or_default();
        section.show(ui, |ui| match state.now(&desk.view.snapshot, phase) {
            Err(reason) => {
                ui.label(colored(reason, desk.colors.critical));
                remove(ui, desk, phase);
            }
            Ok(None) => {
                let words = "along a*, b* and c*, a second one after a semicolon. The model \
                             changes when a representation or a moment is given below";
                if let Some(start) = state.typed_waves(ui, desk, phase, words) {
                    state.representations(ui, desk, phase, &start, requests);
                    heading(ui, "Moments by atom");
                    if start.waves.len() > 1 {
                        let words = "The moment is that of the first wave vector; the others \
                                     start at zero";
                        ui.label(colored(words, desk.colors.muted));
                    }
                    another_atom(ui, desk, phase, &start);
                }
            }
            Ok(Some(now)) => {
                waves(ui, desk, &now);
                moments(ui, desk, &now, table.as_ref(), requests);
                state.random.show(ui, desk, &phase.name);
                let words = format!("Representations of {}", phase.name);
                let next = without_moment(&now.magnetic);
                let section = CollapsingHeader::new(words).default_open(next.is_some());
                section.show(ui, |ui| {
                    state.representations(ui, desk, &now.phase, &now.magnetic, requests);
                });
                remove(ui, desk, phase);
            }
        });
    }
}

/// Random moments to start a refinement from.
pub struct RandomStart {
    size: String,
    /// How many were given.
    seed: u64,
    refused: Option<String>,
}

impl Default for RandomStart {
    fn default() -> Self {
        Self {
            size: "3".into(),
            seed: 0,
            refused: None,
        }
    }
}

impl RandomStart {
    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, phase: &str) {
        let clicked = ui.horizontal(|ui| {
            caption(ui, desk.colors, "up to (μB)");
            let edit = TextEdit::singleline(&mut self.size).desired_width(60.0);
            let response = ui.add(edit);
            name(
                ui.ctx(),
                response.id,
                &format!("largest random moment {phase}"),
            );
            let words = "Moments to start a refinement from: the refined parameters of the \
                         moments change, or all where none is refined. Each click gives others.";
            let button = ui.button("Random moments").on_hover_text(words);
            name(ui.ctx(), button.id, &format!("Random moments {phase}"));
            button.clicked()
        });
        if clicked.inner {
            self.seed += 1;
            let size = self.size.trim().parse::<f64>();
            let size = size.map_err(|_| format!("\"{}\" is no size", self.size));
            let made =
                size.and_then(|size| random_moments(&desk.view.snapshot, phase, size, self.seed));
            self.refused = made.map(|changes| desk.change(changes)).err();
        }
        if let Some(reason) = &self.refused {
            ui.label(colored(reason, desk.colors.critical));
        }
    }
}

impl Structures {
    /// For a phase that takes no moments here.
    pub fn displacements(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        phase: &Phase,
        requests: &mut Vec<Request>,
    ) {
        let state = self.phases.entry(phase.name.clone()).or_default();
        state.quantity = Quantity::Displacement;
        let title = format!("Displacements by symmetry of {}", phase.name);
        CollapsingHeader::new(title).show(ui, |ui| {
            let words = "along a*, b* and c*, a second one after a semicolon. What symmetry \
                         allows is drawn in 3D and leaves the model as it is";
            if let Some(start) = state.typed_waves(ui, desk, phase, words) {
                state.representations(ui, desk, phase, &start, requests);
            }
        });
    }
}

impl State {
    /// Working the values out builds the model, so it is done once for a snapshot.
    fn now(&mut self, snapshot: &Snapshot, phase: &Phase) -> Result<Option<Now>, String> {
        if phase.magnetic.is_none() {
            return Ok(None);
        }
        match &self.now {
            Some((of, now)) if *of == SnapshotId::of(snapshot) => now.clone(),
            _ => {
                let now = Now::of(snapshot, &phase.name);
                self.now = Some((SnapshotId::of(snapshot), now.clone()));
                now
            }
        }
    }

    /// A structure with the wave vectors that are typed and no moments yet.
    fn typed_waves(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        phase: &Phase,
        about: &str,
    ) -> Option<Magnetic> {
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "wave vector k");
            let edit = TextEdit::singleline(&mut self.k).desired_width(150.0);
            let response = ui.add(edit.hint_text("0 0 1/2"));
            let words = format!("wave vector k {}", phase.name);
            name(ui.ctx(), response.id, &words);
        });
        ui.label(colored(about, desk.colors.muted));
        if self.k.trim().is_empty() {
            return None;
        }
        match shared::parse_waves(&self.k) {
            Ok(waves) => Some(shared::started(waves)),
            Err(reason) => {
                ui.label(colored(reason, desk.colors.critical));
                None
            }
        }
    }

    fn representations(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        phase: &Phase,
        before: &Magnetic,
        requests: &mut Vec<Request>,
    ) {
        let waves: Vec<String> = before.waves.iter().copied().map(shared::wave).collect();
        self.wave = self.wave.min(waves.len() - 1);
        if waves.len() > 1 {
            pick(ui, desk, "for", &of(phase), &waves, &mut self.wave);
        }
        let k = before.waves[self.wave];
        let sites = phase.sites();
        let labels: Vec<String> = sites.iter().map(|site| site.label.clone()).collect();
        if labels.is_empty() {
            ui.label("this phase has no atoms");
            return;
        }
        pick(ui, desk, "atom", &of(phase), &labels, &mut self.site);
        let mut shifts = self.quantity == Quantity::Displacement;
        let moments =
            phase.modulated.is_none() && radiation(desk, phase) == Some(Radiation::Neutron);
        if moments {
            let response = ui.checkbox(&mut shifts, "displacements in place of moments");
            let words = format!("displacements in place of moments {}", phase.name);
            name(ui.ctx(), response.id, &words);
        }
        self.quantity = match shifts {
            true => Quantity::Displacement,
            false => Quantity::Moment,
        };
        self.own(ui, desk, &phase.name, requests);
        self.find(desk.view.now(), phase, sites[self.site].xyz, k);
        let Some((_, found)) = &self.found else {
            return;
        };
        let choices = match found {
            Ok(choices) => choices,
            Err(reason) => {
                ui.label(colored(reason, desk.colors.critical));
                return;
            }
        };
        star(ui, desk, choices);
        let words = choices.representations.iter().enumerate();
        let words = words.map(|(i, r)| {
            let count = match r.vectors.len() {
                0 => "no basis vector here".to_owned(),
                1 => "1 basis vector".to_owned(),
                count => format!("{count} basis vectors"),
            };
            format!("{}: dimension {}, {count}", i + 1, r.dimension)
        });
        let words: Vec<String> = words.collect();
        let was = self.representation;
        pick(
            ui,
            desk,
            "representation",
            &of(phase),
            &words,
            &mut self.representation,
        );
        let chosen = &choices.representations[self.representation];
        if was != self.representation {
            self.vectors = chosen.first().into_iter().collect();
        }
        characters(ui, desk, &phase.name, choices, self.representation);
        if chosen.vectors.is_empty() {
            return;
        }
        vectors(
            ui,
            desk,
            &phase.name,
            choices,
            self.representation,
            &mut self.vector,
        );
        ui.horizontal_wrapped(|ui| {
            caption(ui, desk.colors, "use basis vectors");
            for index in 0..chosen.vectors.len() {
                let mut on = self.vectors.contains(&index);
                let number = index + 1;
                let response = ui.checkbox(&mut on, number.to_string());
                let words = format!("use basis vector {number} {}", phase.name);
                name(ui.ctx(), response.id, &words);
                match on {
                    true => self.vectors.insert(index),
                    false => self.vectors.remove(&index),
                };
            }
        });
        if shifts {
            let button = egui::Button::new("Draw this representation");
            let button = ui.add_enabled(!self.vectors.is_empty(), button);
            let words = format!("Draw this representation {}", phase.name);
            name(ui.ctx(), button.id, &words);
            let about = "The chosen basis vectors alone, each with the coefficient 1, as arrows \
                         on the atoms in 3D. The model stays as it is";
            let button = button.on_hover_text(about);
            if button
                .on_disabled_hover_text("Choose a basis vector")
                .clicked()
                && let Some((Asked { own: Ok(own), .. }, _)) = &self.found
            {
                let basis = Basis {
                    wave: k,
                    number: self.representation + 1,
                    atoms: vec![labels[self.site].clone()],
                    vectors: self.vectors.iter().map(|index| index + 1).collect(),
                    own: own.clone(),
                };
                let mode = Mode::Representation(basis);
                requests.push(Request::Draw(phase.name.clone(), mode));
            }
            return;
        }
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "first coefficient");
            let edit = TextEdit::singleline(&mut self.start).desired_width(60.0);
            let response = ui.add(edit);
            let words = format!("first coefficient {}", phase.name);
            name(ui.ctx(), response.id, &words);
            let button = ui.button("Use this representation");
            let words = format!("Use this representation {}", phase.name);
            name(ui.ctx(), button.id, &words);
            if !button.clicked() {
                return;
            }
            let label = &labels[self.site];
            let made = cells::parse_value(&self.start).and_then(|start| {
                let vectors: Vec<usize> = self.vectors.iter().copied().collect();
                let (form_factor, multipoles) = density_of(before, label).unzip();
                let wanted = Wanted {
                    site: label,
                    wave: self.wave,
                    choices,
                    representation: self.representation,
                    vectors: &vectors,
                    form_factor,
                    multipoles: multipoles.unwrap_or_default(),
                    start,
                };
                shared::with_representation(phase, Some(before), wanted)
            });
            match made {
                Ok(made) => {
                    self.wave = without_moment(&made).unwrap_or(self.wave);
                    desk.change(vec![set(&phase.name, Some(made))]);
                }
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        });
        if matches!(before.moments, Moments::Atoms(_)) {
            let words = "The moments that are given by atom are lost with it, for all atoms. \
                         Undo brings them back";
            ui.label(colored(words, desk.colors.warning));
        }
    }

    fn own(&mut self, ui: &mut Ui, desk: &Desk<'_>, phase: &str, requests: &mut Vec<Request>) {
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "representations");
            let button = ui.button("Choose file…");
            let words = format!("representations from a file {phase}");
            name(ui.ctx(), button.id, &words);
            if button.clicked() {
                let phase = phase.to_owned();
                requests.push(Request::Files(Purpose::Irreps { phase }));
            }
            let Some((file, _)) = &self.irreps else {
                ui.label("of this program");
                return;
            };
            ui.label(file);
            let button = ui.button("Leave out");
            let words = format!("representations of this program {phase}");
            name(ui.ctx(), button.id, &words);
            if button.clicked() {
                self.irreps = None;
            }
        });
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "order of the atoms");
            let edit = TextEdit::singleline(&mut self.sublattices).desired_width(220.0);
            let response = ui.add(edit.hint_text("0 0 1/2; 1/4 3/4 3/4"));
            let words = "Positions of the atom and its equivalents in the order and the cells \
                         wanted. Those left out come after them";
            name(
                ui.ctx(),
                response.id,
                &format!("order of the atoms {phase}"),
            );
            response.on_hover_text(words);
        });
    }

    fn find(&mut self, of: SnapshotId, phase: &Phase, position: [f64; 3], k: [f64; 3]) {
        let asked = Asked {
            of,
            site: self.site,
            k,
            quantity: self.quantity,
            own: shared::parse_positions(&self.sublattices).map(|sublattices| Own {
                irreps: self.irreps.as_ref().map(|(_, irreps)| irreps.clone()),
                sublattices,
            }),
        };
        let before = self.found.as_ref().map(|(asked, _)| asked.clone());
        if before.as_ref() == Some(&asked) {
            return;
        }
        let found = asked.own.clone();
        let found = found.and_then(|own| shared::choices(phase, position, k, self.quantity, &own));
        let choice = |own: &Asked| (own.of.opening, own.site, own.k, own.quantity);
        let same = before.is_some_and(|before| choice(&before) == choice(&asked));
        if let (Ok(choices), false) = (&found, same) {
            let mut all = choices.representations.iter();
            self.vector = 0;
            self.representation = all.position(|r| !r.vectors.is_empty()).unwrap_or(0);
            let chosen = choices.representations.get(self.representation);
            let first = chosen.map(|chosen| chosen.first()).unwrap_or_default();
            self.vectors = first.into_iter().collect();
        }
        self.found = Some((asked, found));
    }
}

/// The first wave vector that no basis vector belongs to yet.
fn without_moment(magnetic: &Magnetic) -> Option<usize> {
    let Moments::Modes(sites) = &magnetic.moments else {
        return None;
    };
    let modes = sites.iter().flat_map(|site| &site.modes);
    (0..magnetic.waves.len()).find(|wave| !modes.clone().any(|mode| mode.wave == *wave))
}

/// That of the same atom, which stays when its moments are given in another way.
fn density_of(magnetic: &Magnetic, label: &str) -> Option<(MagneticFormFactor, Vec<Multipole>)> {
    match &magnetic.moments {
        Moments::Atoms(atoms) => atoms.iter().find(|own| own.site == label),
        Moments::Modes(_) => None,
    }
    .map(|own| (own.form_factor.clone(), own.multipoles.clone()))
}

fn radiation(desk: &Desk<'_>, phase: &Phase) -> Option<Radiation> {
    let mut all = desk.view.snapshot.experiment.patterns.iter();
    let has = |own: &Phase| own.name == phase.name;
    let found = all.find(|own| own.setup.phases.iter().any(has));
    found.map(|own| own.setup.radiation)
}

fn remove(ui: &mut Ui, desk: &Desk<'_>, phase: &Phase) {
    let words = format!("Remove the magnetic structure of {}", phase.name);
    if ui.button(words).clicked() {
        desk.change(vec![set(&phase.name, None)]);
    }
}

fn waves(ui: &mut Ui, desk: &mut Desk<'_>, now: &Now) {
    let phase = &now.phase.name;
    let all = &now.magnetic.waves;
    for (index, k) in all.iter().enumerate() {
        let number = index + 1;
        let key = format!("{phase}: wave vector {number}");
        ui.horizontal(|ui| {
            caption(ui, desk.colors, &format!("wave vector k{number}"));
            let label = format!("wave vector k{number} {phase}");
            desk.edit(ui, &key, &label, &magnetic::shown(*k), 150.0, |text| {
                let wanted = kept(*k, shared::parse_wave(text)?);
                let mut changed = now.magnetic.clone();
                changed.waves[index] = wanted;
                let named = |i: usize| format!("k{}{}", AXES[i], magnetic::suffix(index));
                let numbers = numbers(named, *k, wanted);
                let made = magnetic::values(
                    &desk.view.snapshot.params,
                    phase,
                    &numbers,
                    set(phase, Some(changed)),
                );
                let whole = made.iter().any(crate::gui::model::composed);
                if whole && matches!(now.magnetic.moments, Moments::Modes(_)) {
                    return Err(format!(
                        "the basis vectors belong to {}; add the other wave vector, choose its \
                         representation and remove this one",
                        shared::wave(*k)
                    ));
                }
                Ok(made)
            });
            if all.len() > 1 {
                let remove = ui.button("Remove");
                name(ui.ctx(), remove.id, &format!("Remove k{number} of {phase}"));
                if remove.clicked() {
                    let left = magnetic::without_wave(now.magnetic.clone(), index);
                    desk.change(vec![set(phase, left)]);
                }
            }
        });
        desk.reason(ui, &key);
    }
    let key = format!("{phase}: another wave vector");
    desk.line(ui, &key, "another k", "", |text| {
        let k = shared::parse_wave(text)?;
        let made = magnetic::with_wave(now.magnetic.clone(), k);
        Ok(vec![set(phase, Some(made))])
    });
}

const AXES: [&str; 3] = ["x", "y", "z"];

/// What is shown has fewer digits: a component that was not touched stays as it is.
pub fn kept(was: [f64; 3], wanted: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| kept_number(was[i], wanted[i]))
}

pub fn kept_number(was: f64, wanted: f64) -> f64 {
    let shown = cells::parse_value(&cells::number(was));
    if shown == Ok(wanted) { was } else { wanted }
}

pub fn numbers(name: impl Fn(usize) -> String, was: [f64; 3], wanted: [f64; 3]) -> Vec<Number> {
    let number = |i: usize| Number {
        name: name(i),
        was: was[i],
        wanted: wanted[i],
    };
    (0..3).map(number).collect()
}

/// Whether every cell has the moment or its opposite, so that there is no sine part.
fn commensurate(k: [f64; 3]) -> bool {
    let halves = |c: f64| (2.0 * c - (2.0 * c).round()).abs() < 1.0e-6;
    k.into_iter().all(halves)
}

fn moments(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    now: &Now,
    table: Option<&(String, String)>,
    requests: &mut Vec<Request>,
) {
    let phase = &now.phase.name;
    let words = ["nuclear and magnetic", "magnetic alone"].map(str::to_owned);
    let shown = &words[usize::from(!now.magnetic.nuclear)];
    let key = format!("{phase}: reflections");
    desk.choice(ui, &key, "reflections", shown, &words, |index| {
        let nuclear = index == 0;
        let made = Magnetic {
            nuclear,
            ..now.magnetic.clone()
        };
        Ok(vec![set(phase, Some(made))])
    });
    let by_atom = matches!(now.magnetic.moments, Moments::Atoms(_));
    if by_atom {
        let shown = now.magnetic.operations.join("; ");
        let key = format!("{phase}: magnetic symmetry");
        desk.line(ui, &key, "magnetic symmetry", &shown, |text| {
            let operations = text.split(';').map(|part| part.trim().to_owned());
            let made = Magnetic {
                operations: operations.filter(|part| !part.is_empty()).collect(),
                ..now.magnetic.clone()
            };
            Ok(vec![set(phase, Some(made))])
        });
        let words = "generators such as x,-y+1/2,z,-1, with −1 for time reversal; empty for the \
                     given atoms alone";
        ui.label(colored(words, desk.colors.muted));
    }
    table_choice(ui, desk, phase, table, requests);
    for (index, (own, found)) in now.moments.iter().enumerate() {
        ui.horizontal(|ui| {
            heading(ui, &format!("Moment {own}"));
            if now.moments.len() > 1 {
                let remove = ui.button("Remove");
                name(ui.ctx(), remove.id, &format!("Remove moment {phase}/{own}"));
                if remove.clicked() {
                    let left = magnetic::without_atom(now.magnetic.clone(), index);
                    desk.change(vec![set(phase, left)]);
                }
            }
        });
        match by_atom {
            true => components(ui, desk, now, index, &found[0]),
            false => coefficients(ui, desk, now, index),
        }
        computed(ui, desk, now, &format!("{phase}/{own}"), found);
        let (form_factor, terms) = match &now.magnetic.moments {
            Moments::Atoms(atoms) => (&atoms[index].form_factor, &atoms[index].multipoles),
            Moments::Modes(sites) => (&sites[index].form_factor, &sites[index].multipoles),
        };
        let table = table.map(|(_, text)| &**text);
        let of = Whose {
            phase,
            atom: own,
            form_factor,
            table,
        };
        let with = |form_factor| {
            let mut changed = now.magnetic.clone();
            match &mut changed.moments {
                Moments::Atoms(atoms) => atoms[index].form_factor = form_factor,
                Moments::Modes(sites) => sites[index].form_factor = form_factor,
            }
            set(phase, Some(changed))
        };
        ion(ui, desk, of, with);
        form_factor::density(ui, desk, of, with);
        form_factor::multipoles(ui, desk, of, terms, |terms| {
            let mut changed = now.magnetic.clone();
            match &mut changed.moments {
                Moments::Atoms(atoms) => atoms[index].multipoles = terms,
                Moments::Modes(sites) => sites[index].multipoles = terms,
            }
            set(phase, Some(changed))
        });
    }
    if by_atom {
        another_atom(ui, desk, &now.phase, &now.magnetic);
        return;
    }
    let words = "The representation and its coefficients are lost with it: each atom keeps the \
                 moment above and is free from the others. Undo brings them back";
    ui.add_space(4.0);
    if ui
        .button(format!("Give the moments of {phase} by atom"))
        .clicked()
    {
        match shared::as_components(&now.phase, &now.magnetic) {
            Ok(made) => desk.change(vec![set(phase, Some(made))]),
            Err(reason) => requests.push(Request::Refuse(reason)),
        }
    }
    ui.label(colored(words, desk.colors.warning));
}

pub fn table_choice(
    ui: &mut Ui,
    desk: &Desk<'_>,
    phase: &str,
    table: Option<&(String, String)>,
    requests: &mut Vec<Request>,
) {
    ui.horizontal(|ui| {
        caption(ui, desk.colors, "form factors");
        let button = ui.button("Choose table…");
        let words = format!("Choose table… {phase}");
        name(ui.ctx(), button.id, &words);
        if button.clicked() {
            requests.push(Request::Files(Purpose::Ions));
        }
        ui.label(table.map_or("no table chosen", |(name, _)| name));
    });
}

/// The fields of an atom whose moment is given.
fn components(ui: &mut Ui, desk: &mut Desk<'_>, now: &Now, index: usize, found: &Moment) {
    let Moments::Atoms(atoms) = &now.magnetic.moments else {
        return;
    };
    let phase = &now.phase.name;
    let own = &atoms[index];
    if own.image != "x,y,z" {
        fact(ui, desk.colors, "image", &own.image);
    }
    const FORMS: [MomentForm; 3] = [
        MomentForm::Components,
        MomentForm::Spherical,
        MomentForm::Helix,
    ];
    let words = ["components", "size and angles", "helix"].map(str::to_owned);
    let shown = FORMS.iter().position(|form| *form == own.form);
    let shown = &words[shown.unwrap_or(0)];
    let key = format!("{phase}/{}: given by", own.name);
    desk.choice(ui, &key, "given by", shown, &words, |chosen| {
        let made = magnetic::with_form(now.magnetic.clone(), index, FORMS[chosen]);
        Ok(forms::switched(
            &now.phase,
            &desk.view.snapshot.params,
            made,
        ))
    });
    if own.form != MomentForm::Components {
        size_and_angles(ui, desk, now, &own.name, own.form);
        return;
    }
    for (wave, k) in now.magnetic.waves.iter().enumerate() {
        let of = match now.magnetic.waves.len() {
            1 => String::new(),
            _ => format!(" k{}", wave + 1),
        };
        let mut part = |ui: &mut Ui, label: &str, sine: bool| {
            let was = match sine {
                true => found.moments[wave].imaginary,
                false => found.moments[wave].real,
            };
            let letter = if sine { "i" } else { "m" };
            let key = format!("{phase}/{}{of}: {label}", own.name);
            let label = format!("{label}{of}");
            desk.line(ui, &key, &label, &magnetic::shown(was), |text| {
                let wanted = kept(was, magnetic::vector(text)?);
                let mut changed = now.magnetic.clone();
                if let Moments::Atoms(atoms) = &mut changed.moments {
                    let moment = &mut atoms[index].moments[wave];
                    match sine {
                        true => moment.imaginary = wanted,
                        false => moment.real = wanted,
                    }
                }
                let suffix = magnetic::suffix(wave);
                let named = |i: usize| format!("{}/{letter}{}{suffix}", own.name, AXES[i]);
                let numbers = numbers(named, was, wanted);
                let params = &desk.view.snapshot.params;
                Ok(magnetic::values(
                    params,
                    phase,
                    &numbers,
                    set(phase, Some(changed)),
                ))
            });
        };
        if commensurate(*k) {
            part(ui, "moment (μB)", false);
        } else {
            part(ui, "cosine part (μB)", false);
            part(ui, "sine part (μB)", true);
        }
    }
}

/// The fields of an atom that is refined by sizes and angles: those that symmetry leaves free, so
/// that each has a parameter. The table below them has the direction.
fn size_and_angles(ui: &mut Ui, desk: &mut Desk<'_>, now: &Now, atom: &str, form: MomentForm) {
    let is_helix = form == MomentForm::Helix;
    let phase = &now.phase.name;
    let snapshot = std::sync::Arc::clone(&desk.view.snapshot);
    let waves = &now.magnetic.waves;
    for (wave, k) in waves.iter().enumerate() {
        let of = match waves.len() {
            1 => String::new(),
            _ => format!(" k{}", wave + 1),
        };
        let parts: &[(&str, &str)] = match commensurate(*k) || is_helix {
            true => &[("", "")],
            false => &[("cosine part, ", ""), ("sine part, ", "i")],
        };
        for (part, letter) in parts {
            let suffix = magnetic::suffix(wave);
            let all: &[(&str, &str)] = match is_helix {
                true => &[
                    ("size", "size cos (μB)"),
                    ("isize", "sin (μB)"),
                    ("theta", "θ (°)"),
                    ("phi", "φ (°)"),
                    ("chi", "χ (°)"),
                ],
                false => &[("size", "size (μB)"), ("theta", "θ (°)"), ("phi", "φ (°)")],
            };
            let own = all.iter().filter_map(|(last, title)| {
                let name = format!("{atom}/{letter}{last}{suffix}");
                let was = snapshot.params.get(&format!("{phase}/{name}"))?.value;
                Some((*title, name, was))
            });
            let own: Vec<(&str, String, f64)> = own.collect();
            if own.is_empty() {
                let words = "none: symmetry forbids a moment here";
                fact(ui, desk.colors, &format!("{part}size{of}"), words);
                continue;
            }
            let titles: Vec<&str> = own.iter().map(|(title, ..)| *title).collect();
            let label = format!("{part}{}{of}", titles.join(", "));
            let key = format!("{phase}/{atom}: {label}");
            allowed(ui, desk, phase, &key, &label, &own);
        }
    }
    let words = match is_helix {
        true => {
            "θ and φ are of the axis across both parts, χ turns both about it; for one atom of a \
             circular helix χ is only the phase: keep it fixed"
        }
        false => {
            "x is along a, y in the plane of a and b, z across it; θ is from z, φ from x \
             towards y"
        }
    };
    ui.label(colored(words, desk.colors.muted));
}

/// A field for numbers that have a parameter each: title, name after the phase and value.
pub fn allowed(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    phase: &str,
    key: &str,
    label: &str,
    own: &[(&str, String, f64)],
) {
    let shown: Vec<String> = own.iter().map(|(.., was)| cells::number(*was)).collect();
    desk.line(ui, key, label, &shown.join(" "), |text| {
        let typed = magnetic::numbers(text)?;
        if typed.len() != own.len() {
            let titles: Vec<&str> = own.iter().map(|(title, ..)| *title).collect();
            return Err(format!("“{text}” is not {}", titles.join(", ")));
        }
        let pairs = own.iter().zip(typed);
        let numbers = pairs.map(|((_, name, was), wanted)| Number {
            name: name.clone(),
            was: *was,
            wanted: kept_number(*was, wanted),
        });
        Ok(magnetic::moved(phase, &numbers.collect::<Vec<_>>()))
    });
}

/// The fields of an atom whose moments come from basis vectors.
fn coefficients(ui: &mut Ui, desk: &mut Desk<'_>, now: &Now, index: usize) {
    let Moments::Modes(sites) = &now.magnetic.moments else {
        return;
    };
    let phase = &now.phase.name;
    let own = &sites[index];
    let params = std::sync::Arc::clone(&desk.view.snapshot);
    let params = &params.params;
    for (at, mode) in own.modes.iter().enumerate() {
        let number = at + 1;
        let [cosine, sine] = ["c", "s"].map(|part| format!("{}/{part}{number}", own.name));
        let both = params.contains_key(&format!("{phase}/{sine}")) || mode.imaginary != 0.0;
        let shown = match both {
            true => [mode.real, mode.imaginary].map(cells::number).join(" "),
            false => cells::number(mode.real),
        };
        let key = format!("{phase}/{}: coefficient {number}", own.name);
        let label = match now.magnetic.waves.len() {
            1 => format!("vector {number}"),
            _ => format!("vector {number}, k{}", mode.wave + 1),
        };
        desk.line(ui, &key, &label, &shown, |text| {
            let typed = magnetic::numbers(text)?;
            let (real, imaginary) = match (&typed[..], both) {
                ([real], false) => (*real, 0.0),
                ([real, imaginary], _) => (*real, *imaginary),
                _ => {
                    let words = if both { "two numbers" } else { "one number" };
                    return Err(format!("“{text}” is not {words}"));
                }
            };
            let was = [mode.real, mode.imaginary, 0.0];
            let wanted = kept(was, [real, imaginary, 0.0]);
            let mut changed = now.magnetic.clone();
            if let Moments::Modes(sites) = &mut changed.moments {
                let mode = &mut sites[index].modes[at];
                [mode.real, mode.imaginary, _] = wanted;
            }
            let names = [cosine, sine, String::new()];
            let numbers = numbers(|i| names[i].clone(), was, wanted);
            Ok(magnetic::values(
                params,
                phase,
                &numbers,
                set(phase, Some(changed)),
            ))
        });
    }
    let words = "coefficients of the basis vectors; two numbers are the cosine and the sine part";
    ui.label(colored(words, desk.colors.muted));
}

/// What the moments are now, which nobody types.
fn computed(ui: &mut Ui, desk: &Desk<'_>, now: &Now, id: &str, found: &[Moment]) {
    let waves = &now.magnetic.waves;
    let sines = !waves.iter().all(|k| commensurate(*k));
    Grid::new(("moments", id)).striped(true).show(ui, |ui| {
        let titles = ["atom at", "along a", "along b", "along c", "size (μB)"];
        for title in titles {
            ui.label(colored(title, desk.colors.muted));
        }
        ui.end_row();
        for atom in found {
            for (wave, moment) in atom.moments.iter().enumerate() {
                let position = atom.position.map(short).join(" ");
                ui.label(match waves.len() {
                    1 => position,
                    _ => format!("{position}, k{}", wave + 1),
                });
                for i in 0..3 {
                    ui.label(match sines {
                        true => {
                            format!("{}, {}", short(moment.real[i]), short(moment.imaginary[i]))
                        }
                        false => short(moment.real[i]),
                    });
                }
                ui.label(short(atom.sizes[wave]));
                ui.end_row();
            }
        }
    });
    if sines {
        let words = "cosine part, sine part: with φ = 2πk·R the cell at R has cosine part · cos φ \
                     + sine part · sin φ";
        ui.label(colored(words, desk.colors.muted));
    }
}

fn short(value: f64) -> String {
    ((1000.0 * value).round() / 1000.0 + 0.0).to_string()
}

pub fn ion(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    of: Whose<'_>,
    with: impl FnOnce(MagneticFormFactor) -> Command,
) {
    let Whose {
        phase,
        atom: own,
        form_factor,
        table,
    } = of;
    let shown = magnetic::form_factor(form_factor);
    fact(ui, desk.colors, "form factor", &shown);
    let key = format!("{phase}/{own}: ion");
    desk.line(ui, &key, "ion", "", |text| {
        let form_factor = magnetic::ion(text, table)?;
        Ok(vec![with(form_factor)])
    });
    if *form_factor == shared::constant() {
        let words = format!("⚠ no form factor given for {own}: its moment comes out wrong");
        ui.label(colored(words, desk.colors.critical));
    }
    let words = "an ion of the table, such as Mn3+, or Mn3+, 0.2 with the coefficient of ⟨j2⟩; or \
                 a curve of your own, such as Mn3+: table 0 1, 0.25 0.7, 0.5 0.3, with pairs of \
                 sin θ/λ in Å⁻¹ and value as far as the magnetic reflections go";
    ui.label(colored(words, desk.colors.muted));
}

fn another_atom(ui: &mut Ui, desk: &mut Desk<'_>, phase: &Phase, before: &Magnetic) {
    let key = format!("{}: moment of an atom", phase.name);
    desk.line(ui, &key, "moment of an atom", "", |text| {
        let atom = magnetic::atom(text)?;
        let mut made = shared::with_atom(
            phase,
            Some(before),
            before.waves[0],
            atom.label,
            atom.moment,
            None,
        )?;
        if let (Some(image), Moments::Atoms(atoms)) = (atom.image, &mut made.moments)
            && let Some(last) = atoms.last_mut()
        {
            last.image = image.to_owned();
        }
        Ok(vec![set(&phase.name, Some(made))])
    });
    let words = "such as Mn1: 0 0 3.8 in μB along a, b and c, or Mn1 -x,y+1/2,-z: 0 0 3.8 for the \
                 atom that the operation makes of it";
    ui.label(colored(words, desk.colors.muted));
}

fn star(ui: &mut Ui, desk: &Desk<'_>, choices: &Choices) {
    let arms: Vec<String> = choices.arms.iter().copied().map(shared::wave).collect();
    fact(ui, desk.colors, "star of k", &arms.join(" "));
    let opposite = match choices.opposite {
        true => "in the star",
        false => "not in the star",
    };
    fact(ui, desk.colors, "−k", opposite);
}

fn characters(ui: &mut Ui, desk: &Desk<'_>, phase: &str, choices: &Choices, chosen: usize) {
    let grid = Grid::new(("characters", phase)).striped(true);
    grid.show(ui, |ui| {
        for title in ["operation", "element", "character", "matrix"] {
            ui.label(colored(title, desk.colors.muted));
        }
        ui.end_row();
        let characters = &choices.representations[chosen].characters;
        let matrices = &choices.table.matrices[chosen];
        for (place, operation) in choices.operations.iter().enumerate() {
            ui.label(operation);
            ui.label(&choices.table.elements[place]);
            ui.label(shared::complex(characters[place]));
            ui.label(&matrices[place]);
            ui.end_row();
        }
    });
    for line in choices.constants().lines() {
        ui.label(line);
    }
    let words = "The number is that of this program; compare the characters with a table";
    ui.label(colored(words, desk.colors.muted));
    let words = "all representations with their matrices and constants, as columns for a table";
    if (ui.button("Copy the table").on_hover_text(words)).clicked() {
        ui.ctx().copy_text(choices.symbolic());
    }
}

fn vectors(
    ui: &mut Ui,
    desk: &Desk<'_>,
    phase: &str,
    choices: &Choices,
    chosen: usize,
    now: &mut usize,
) {
    let chosen = &choices.representations[chosen];
    let all = &chosen.vectors;
    let words = (0..all.len()).map(|i| format!("{} of {}", i + 1, all.len()));
    let words: Vec<String> = words.collect();
    pick(
        ui,
        desk,
        "basis vector",
        &format!("{phase} magnetic"),
        &words,
        now,
    );
    let vector = &all[*now];
    if chosen.dimension > 1 {
        let words = format!("{} of {}", vector.partner + 1, chosen.dimension);
        fact(ui, desk.colors, "dimension", &words);
    }
    let positions = &choices.orbits[vector.orbit].positions;
    let grid = Grid::new(("basis vector", phase)).striped(true);
    grid.show(ui, |ui| {
        for title in ["atom at", "along a", "along b", "along c"] {
            ui.label(colored(title, desk.colors.muted));
        }
        ui.end_row();
        for (position, amplitude) in positions.iter().zip(&vector.amplitudes) {
            ui.label(position.map(cells::number).join(" "));
            for part in amplitude {
                ui.label(shared::complex(*part));
            }
            ui.end_row();
        }
    });
    let what = match choices.quantity {
        Quantity::Moment => "moment",
        Quantity::Displacement => "displacement",
    };
    let words =
        format!("the {what} in the cell at R goes as the real part of amplitude · exp(−2πi k·R)");
    ui.label(colored(words, desk.colors.muted));
}

fn of(phase: &Phase) -> String {
    format!("{} magnetic", phase.name)
}

/// A choice that the window keeps; `of` tells it from others with the same label.
pub fn pick(
    ui: &mut Ui,
    desk: &Desk<'_>,
    label: &str,
    of: &str,
    words: &[String],
    now: &mut usize,
) {
    *now = (*now).min(words.len() - 1);
    ui.horizontal(|ui| {
        caption(ui, desk.colors, label);
        let combo = ComboBox::from_id_salt((label, of))
            .width(230.0)
            .height(400.0);
        let response = combo.selected_text(&words[*now]).show_ui(ui, |ui| {
            for (index, word) in words.iter().enumerate() {
                ui.selectable_value(now, index, word);
            }
        });
        name(ui.ctx(), response.response.id, &format!("{label} {of}"));
    });
}
