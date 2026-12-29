//! Atoms chosen in the picture of the structure as a Z-matrix and a rigid body.

use std::collections::BTreeSet;
use std::sync::Arc;

use braggfit_engine::{Image, Link};
use braggfit_mcp::structure::fragment::{Fragment, FragmentOf, fragment_of};
use braggfit_mcp::structure::{Ball, Choice, Structure};
use braggfit_project::Snapshot;
use egui::{Button, ComboBox, Grid, Label, ScrollArea, TextEdit, Ui};
use serde_json::{Value, json};

use super::desk::{Desk, caption, colored, heading, name};
use super::structure::phase_of;
use crate::session::{Action, SnapshotId, Subject};

struct Made {
    snapshot: Arc<Snapshot>,
    asked: FragmentOf,
    found: Result<Fragment, String>,
    /// Why there is no body though there is a Z-matrix.
    no_body: Option<String>,
}

pub struct Fragmenting {
    phase: String,
    /// One in each line, as [`FragmentOf`] takes them.
    atoms: String,
    without_hydrogens: bool,
    first: Option<String>,
    body: String,
    made: Option<Made>,
    /// Why atoms could not be chosen in the picture.
    refused: Option<String>,
}

impl Default for Fragmenting {
    fn default() -> Self {
        Self {
            phase: String::new(),
            atoms: String::new(),
            without_hydrogens: false,
            first: None,
            body: "molecule".into(),
            made: None,
            refused: None,
        }
    }
}

/// What a person wants of the atom that was clicked or of all that are chosen.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pick {
    /// Into the fragment, or out of it.
    Turn(usize),
    /// With all that bonds lead to.
    Whole(usize),
    Clear,
    Open,
}

impl Fragmenting {
    fn listed(&self) -> impl Iterator<Item = &str> {
        let lines = self.atoms.lines().flat_map(|line| line.split(';'));
        lines.map(str::trim).filter(|own| !own.is_empty())
    }

    /// As they are written.
    pub fn chosen(&self) -> Vec<String> {
        self.listed().map(str::to_owned).collect()
    }

    pub fn found(&self) -> Option<&Fragment> {
        self.made.as_ref()?.found.as_ref().ok()
    }

    /// Those of the picture that are chosen.
    pub fn balls(&self, structure: &Structure) -> Vec<usize> {
        if structure.phase != self.phase {
            return Vec::new();
        }
        let images = self.listed().filter_map(|own| Image::parse(own).ok());
        structure.drawn(&images.collect::<Vec<_>>())
    }

    pub fn refused(&self) -> Option<&str> {
        self.refused.as_deref()
    }

    pub fn pick(&mut self, structure: &Structure, pick: Pick) {
        self.refused = None;
        if structure.phase != self.phase {
            self.phase.clone_from(&structure.phase);
            self.atoms.clear();
            self.first = None;
        }
        let ball = |own: usize| -> &Ball { &structure.balls[own] };
        match pick {
            Pick::Open => {}
            Pick::Clear => {
                self.atoms.clear();
                self.first = None;
            }
            Pick::Turn(own) => {
                let image = structure.image(ball(own));
                let same = |text: &str| {
                    let other = Image::parse(text).ok();
                    other.is_some_and(|other| structure.find(&other) == structure.find(&image))
                };
                let mut atoms = self.chosen();
                let before = atoms.len();
                atoms.retain(|text| !same(text));
                if atoms.len() == before {
                    atoms.push(image.to_string());
                }
                self.atoms = atoms.join("\n");
            }
            Pick::Whole(own) => match structure.whole(ball(own)) {
                Ok(atoms) => {
                    let atoms: Vec<String> = atoms.iter().map(Image::to_string).collect();
                    self.atoms = atoms.join("\n");
                }
                Err(reason) => self.refused = Some(reason),
            },
        }
    }

    fn make(&mut self, snapshot: &Arc<Snapshot>, bonds: &Choice) {
        let body = self.body.trim();
        let asked = FragmentOf {
            phase: Some(self.phase.clone()),
            atoms: self.chosen(),
            longest_bond: bonds.longest,
            without_bonds: bonds.without.clone(),
            without_hydrogens: self.without_hydrogens,
            first: self.first.clone(),
            body: (!body.is_empty()).then(|| body.to_owned()),
            ..FragmentOf::default()
        };
        let same = |made: &Made| Arc::ptr_eq(&made.snapshot, snapshot) && made.asked == asked;
        if self.made.as_ref().is_some_and(same) {
            return;
        }
        let mut no_body = None;
        let mut found = fragment_of(snapshot, &asked);
        if let (Err(reason), Some(_)) = (&found, &asked.body) {
            let bare = FragmentOf {
                body: None,
                ..asked.clone()
            };
            if let Ok(own) = fragment_of(snapshot, &bare) {
                no_body = Some(reason.clone());
                found = Ok(own);
            }
        }
        self.made = Some(Made {
            snapshot: Arc::clone(snapshot),
            asked,
            found,
            no_body,
        });
    }

    /// The bonds are those of the picture.
    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, bonds: &Choice) {
        let snapshot = &desk.view.snapshot;
        let colors = desk.colors;
        if phase_of(ui, snapshot, &mut self.phase, "phase of the fragment") {
            self.first = None;
        }
        let about = "Shift and click atoms in the picture of the structure, or write one in each \
                     line: C1, or O2 -x+1,y,z for an image by symmetry. The bonds are those of \
                     the picture.";
        ui.label(colored(about, colors.muted));
        ScrollArea::vertical()
            .id_salt("atoms of the fragment")
            .max_height(130.0)
            .show(ui, |ui| {
                let field = TextEdit::multiline(&mut self.atoms).hint_text("C1");
                let response = ui.add(field.desired_rows(4).desired_width(f32::INFINITY));
                name(ui.ctx(), response.id, "atoms of the fragment");
            });
        ui.horizontal(|ui| {
            ui.checkbox(&mut self.without_hydrogens, "Without hydrogen");
            let any = self.listed().next().is_some();
            if ui.add_enabled(any, Button::new("Clear")).clicked() {
                self.atoms.clear();
                self.first = None;
            }
        });
        if self.listed().next().is_none() {
            return;
        }
        self.make(snapshot, bonds);
        let Some(made) = &self.made else { return };
        let members = made.found.iter().flat_map(|own| &own.atoms);
        ui.horizontal(|ui| {
            caption(ui, colors, "first atom");
            let auto = "chosen by itself";
            let now = self.first.clone().unwrap_or_else(|| auto.to_owned());
            let combo = ComboBox::from_id_salt("first atom of the fragment").selected_text(now);
            let combo = combo.show_ui(ui, |ui| {
                ui.selectable_value(&mut self.first, None, auto);
                for own in members {
                    let value = Some(own.atom.clone());
                    ui.selectable_value(&mut self.first, value, &own.atom);
                }
            });
            name(ui.ctx(), combo.response.id, "first atom of the fragment");
        });
        let found = match &made.found {
            Ok(found) => found,
            Err(reason) => {
                ui.label(colored(format!("⚠ {reason}"), colors.warning));
                return;
            }
        };
        z_matrix(ui, desk, found);
        torsions(ui, desk, found);
        heading(ui, "Rigid body");
        ui.horizontal(|ui| {
            caption(ui, colors, "name");
            let field = TextEdit::singleline(&mut self.body).desired_width(130.0);
            let response = ui.add(field);
            name(ui.ctx(), response.id, "name of the body of the fragment");
            let about = "The atoms stay where they are; the place, the turn, the distances, the \
                         angles and the torsions become parameters";
            let button = ui.add_enabled(found.body.is_some(), Button::new("Add to the model"));
            if button.on_hover_text(about).clicked()
                && let Some(body) = &found.body
            {
                let own = snapshot.experiment.bodies.iter().map(|own| json!(own));
                let asked: Vec<Value> = own.chain([json!(body.body)]).collect();
                let of = SnapshotId::of(snapshot);
                let action = Action::Bodies { asked, of };
                desk.session.send(action, of, Subject::Window);
            }
        });
        for reason in found.warnings.iter().chain(&made.no_body) {
            ui.label(colored(format!("⚠ {reason}"), colors.warning));
        }
    }
}

/// Atoms by their number in the table, as the names of images are long.
fn z_matrix(ui: &mut Ui, desk: &Desk<'_>, found: &Fragment) {
    let colors = desk.colors;
    let molecule = &found.molecule;
    let point = |own: &String| if own.is_empty() { "(point)" } else { own }.to_owned();
    heading(ui, &format!("Z-matrix, {} atoms", found.atoms.len()));
    let table = |ui: &mut Ui| {
        for head in ["", "atom", "to", "Å", "to", "angle °", "to", "torsion °"] {
            ui.label(colored(head, colors.muted));
        }
        ui.end_row();
        for (own, link) in molecule.z_matrix.iter().enumerate() {
            ui.label(colored((own + 1).to_string(), colors.muted));
            ui.label(point(&molecule.labels[own]));
            let (distance, angle, torsion) = match *link {
                Link::First => (None, None, None),
                Link::Second { distance } => (Some((0, distance)), None, None),
                Link::Third {
                    distance,
                    to,
                    angle,
                } => (Some((to, distance)), Some((1 - to, angle)), None),
                Link::Further {
                    distance,
                    angle,
                    torsion,
                    to: [a, b, c],
                } => (Some((a, distance)), Some((b, angle)), Some((c, torsion))),
            };
            for (value, digits) in [(distance, 4), (angle, 2), (torsion, 2)] {
                if let Some((to, value)) = value {
                    ui.label(colored((to + 1).to_string(), colors.muted));
                    ui.label(format!("{value:.digits$}"));
                }
            }
            ui.end_row();
        }
    };
    ScrollArea::both()
        .id_salt("Z-matrix of the fragment")
        .max_height(260.0)
        .show(ui, |ui| {
            Grid::new("Z-matrix of the fragment")
                .striped(true)
                .spacing([8.0, 2.0])
                .show(ui, table);
        });
}

fn torsions(ui: &mut Ui, desk: &Desk<'_>, found: &Fragment) {
    let all = &found.molecule.torsions;
    if all.is_empty() {
        return;
    }
    heading(ui, "Torsions about bonds outside rings");
    for own in all {
        let [a, b] = &own.about;
        let turn: BTreeSet<&String> = own.turns.iter().collect();
        let words = match own.only_hydrogen {
            true => "hydrogen only".to_owned(),
            false if turn.len() == 1 => "1 atom turns".to_owned(),
            false => format!("{} atoms turn", turn.len()),
        };
        ui.horizontal(|ui| {
            ui.label(format!("{a}–{b}  {:.2}°", own.value));
            ui.add(Label::new(colored(words, desk.colors.muted)).truncate());
        });
    }
}
