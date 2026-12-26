//! What is known of the atoms beside the data: rigid bodies, curves, distances and angles.

use std::collections::BTreeMap;
use std::path::PathBuf;

use egui::{TextEdit, Ui};
use hrpd_engine::{Anomalous, Body, Coordination, Member, Phase, Radiation, Soft, TermSpec};
use hrpd_mcp::drawing::Look;
use hrpd_mcp::view::{self, Form};
use hrpd_mcp::{landscape, polyhedra, restraints, survey, valence};
use hrpd_project::{Command, End, JobStatus, Survey};
use serde_json::{Value, json};

use super::desk::{Desk, caption, colored, fact, heading, name};
use super::{Purpose, Request};
use crate::model::{self, NewBody};
use crate::session::{Action, Export, Geometry, Subject};
use crate::{cells, curves};

const FORMS: [(Form, &str); 3] = [
    (Form::Cartesian, "x, y, z"),
    (Form::Spherical, "r, θ, φ"),
    (Form::ZMatrix, "distances and angles"),
];

pub struct Atoms {
    new_body: NewBody,
    reach: String,
    /// σ of the restraints to be made: of distances (Å) and of angles (degrees).
    sigmas: [String; 2],
    centre: String,
    corners: String,
    /// Of the distribution of the distances (Å).
    step: String,
    drawn_map: String,
    drawn_envelopes: bool,
    drawn_domain: String,
    /// Bond valence parameters.
    pub table: Option<PathBuf>,
    phase: String,
    charges: String,
    pairs: String,
    ion: String,
    wells: String,
    radii: String,
    screening: String,
    /// What the map lacks for an energy is taken from the table.
    energy: bool,
    /// Files of structures to be compared.
    pub surveyed: Vec<PathBuf>,
    with_maps: bool,
}

impl Default for Atoms {
    fn default() -> Self {
        Self {
            new_body: NewBody::default(),
            reach: cells::number(view::REACH),
            sigmas: [restraints::DISTANCES, restraints::ANGLES].map(cells::number),
            centre: String::new(),
            corners: String::new(),
            step: String::new(),
            drawn_map: String::new(),
            drawn_envelopes: false,
            drawn_domain: String::new(),
            table: None,
            phase: String::new(),
            charges: String::new(),
            pairs: String::new(),
            ion: String::new(),
            wells: String::new(),
            radii: String::new(),
            screening: String::new(),
            energy: false,
            surveyed: Vec::new(),
            with_maps: false,
        }
    }
}

/// "O1: 0.005, O2: 0.01"
fn own_u(text: &str) -> Result<BTreeMap<String, f64>, String> {
    let entries = text.split(',').map(str::trim).filter(|own| !own.is_empty());
    let entries = entries.map(|own| {
        let (label, u) =
            (own.rsplit_once(':')).ok_or_else(|| format!("“{own}” is not as O1: 0.005"))?;
        Ok((label.trim().to_owned(), cells::parse_value(u.trim())?))
    });
    entries.collect()
}

impl Atoms {
    pub fn bodies(&mut self, ui: &mut Ui, desk: &mut Desk<'_>, requests: &mut Vec<Request>) {
        let snapshot = std::sync::Arc::clone(&desk.view.snapshot);
        let all = &snapshot.experiment.bodies;
        for (index, body) in all.iter().enumerate() {
            let shown = format!("{}/{}", body.phase, body.name);
            ui.horizontal(|ui| {
                heading(ui, &shown);
                let remove = ui.button("Remove");
                name(ui.ctx(), remove.id, &format!("Remove body {shown}"));
                if remove.clicked() {
                    let mut left = all.clone();
                    left.remove(index);
                    desk.change(vec![Command::SetBodies(left)]);
                }
            });
            fact(ui, desk.colors, "atoms", &model::atoms_of(body));
            let words = match body.tls {
                Some(_) => "T, L and S",
                None => "of each atom",
            };
            fact(ui, desk.colors, "displacements", words);
            if let Some(tls) = &body.tls {
                let own = tls.uiso.iter();
                let own = own.map(|(label, u)| format!("{label}: {}", cells::number(*u)));
                let own = own.collect::<Vec<_>>().join(", ");
                let label = "own U (Å²)";
                desk.line(ui, &format!("body {shown}"), label, &own, |text| {
                    let mut all = all.clone();
                    let mut tls = tls.clone();
                    tls.uiso = own_u(text)?;
                    all[index].tls = Some(tls);
                    Ok(vec![Command::SetBodies(all)])
                });
            }
            if ui.button(format!("Parameters of {shown}")).clicked() {
                requests.push(Request::Parameters(format!("{shown}/*")));
            }
            desk.json(ui, &format!("body {shown}"), &json!(body), |spec| {
                let mut all: Vec<Body> = all.clone();
                all[index] = view::body(spec)?;
                Ok(vec![Command::SetBodies(all)])
            });
        }
        if !all.is_empty() {
            let note = "The numbers of the text are where a changed body starts. The own U of \
                        single atoms, as O1: 0.005, O2: 0.01, is added to T, L and S. Another set of \
                        atoms fixes all of it again.";
            ui.label(colored(note, desk.colors.muted));
        }
        self.new_body(ui, desk);
    }

    fn new_body(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        heading(ui, "Another body");
        let new = &mut self.new_body;
        for (label, hint, text) in [
            ("name", "", &mut new.name),
            ("phase", "the only one", &mut new.phase),
            ("atoms", "S O1 O2 O3 O4", &mut new.atoms),
            ("centre", "S, or 0.1 0.2 0.3", &mut new.centre),
            ("first axis to", "O1", &mut new.along),
            ("second towards", "O2", &mut new.beside),
        ] {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let response = ui.add(
                    TextEdit::singleline(text)
                        .hint_text(hint)
                        .desired_width(220.0),
                );
                name(ui.ctx(), response.id, &format!("{label} of the new body"));
            });
        }
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "written as");
            for (form, words) in FORMS {
                ui.radio_value(&mut new.form, form, words);
            }
        });
        ui.checkbox(&mut new.tls, "moves as a whole (T, L and S)");
        if ui.button("Make body").clicked() {
            let snapshot = &desk.view.snapshot;
            let mut asked: Vec<Value> = snapshot
                .experiment
                .bodies
                .iter()
                .map(|b| json!(b))
                .collect();
            asked.push(new.asked());
            let of = snapshot.revision;
            desk.session
                .send(Action::Bodies { asked, of }, of, Subject::Window);
        }
    }

    pub fn geometry(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let now = desk.view.snapshot.revision;
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "up to (Å)");
            let response = ui.add(TextEdit::singleline(&mut self.reach).desired_width(60.0));
            name(ui.ctx(), response.id, "longest distance");
            if ui.button("Calculate distances and angles").clicked() {
                match cells::parse_value(&self.reach) {
                    Ok(reach) => {
                        let action = Action::Geometry { reach };
                        desk.session.send(action, now, Subject::Window);
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
        });
        let modulated = hrpd_mcp::modulated::phases(&desk.view.snapshot);
        if !modulated.is_empty() {
            let names = modulated.into_iter().collect::<Vec<_>>().join(", ");
            let words = format!("of {names} in the average structure, without the waves");
            ui.label(colored(words, desk.colors.muted));
        }
        let place = desk.session.place();
        if let Some(geometry) = &place.geometry {
            distances(ui, desk, geometry);
        }
        self.restrain(ui, desk, requests);
        self.polyhedra(ui, desk, requests);
        self.valences(ui, desk, requests);
        self.valence_map(ui, desk, requests);
        self.survey(ui, desk, requests);
    }

    fn polyhedra(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        heading(ui, "Coordination polyhedra");
        for (label, hint, text) in [
            ("phase", "the only one", &mut self.phase),
            ("centre", "every atom", &mut self.centre),
            ("corners", "every neighbour", &mut self.corners),
            ("step (Å)", "no distribution", &mut self.step),
        ] {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let field = TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(field.desired_width(120.0));
                name(ui.ctx(), response.id, &format!("{label} of the polyhedra"));
            });
        }
        let words = "atoms by label or element, up to the distance above; with a step the distances \
                     of each pair of elements are counted in intervals of it";
        ui.label(colored(words, desk.colors.muted));
        let coordination = |own: &Self| {
            cells::parse_value(&own.reach).map(|reach| Coordination {
                centre: filled(&own.centre),
                corners: polyhedra::names(&own.corners),
                reach,
            })
        };
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "map");
            let field = TextEdit::singleline(&mut self.drawn_map).hint_text("none");
            let response = ui.add(field.desired_width(120.0));
            name(ui.ctx(), response.id, "map of the drawing");
            response.on_hover_text(
                "for VESTA: name of a .grd file, exported before into the folder of the drawing",
            );
        });
        let patterns = &desk.view.snapshot.experiment.patterns;
        let mut phases = patterns.iter().flat_map(|own| &own.setup.phases);
        if phases.any(|own| own.magnetic.is_some()) {
            let own = ui.checkbox(&mut self.drawn_envelopes, "Envelopes in the drawing");
            own.on_hover_text(
                "for FullProf Studio: the ellipses that moments go round from cell to cell",
            );
        }
        let mut terms = patterns.iter().flat_map(|own| &own.setup.terms);
        if terms.any(|own| matches!(own.spec(), Some(TermSpec::MagneticDomains { .. }))) {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, "domain");
                let field = TextEdit::singleline(&mut self.drawn_domain).hint_text("1");
                let response = ui.add(field.desired_width(40.0));
                name(ui.ctx(), response.id, "domain of the drawing");
                response.on_hover_text("the magnetic domain whose moments are drawn, from 1");
            });
        }
        ui.horizontal(|ui| {
            if ui.button("Calculate polyhedra").clicked() {
                let step = filled(&self.step).map(|text| cells::parse_value(&text));
                match coordination(self).and_then(|asked| Ok((asked, step.transpose()?))) {
                    Ok((asked, step)) => {
                        let phase = filled(&self.phase);
                        let action = Action::Polyhedra { phase, asked, step };
                        let now = desk.view.snapshot.revision;
                        desk.session.send(action, now, Subject::Window);
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            let button = ui.button("Export a drawing…");
            let about = "for VESTA, FullProf Studio or as magnetic CIF: atoms, moments, these bonds, \
                         and polyhedra around the centre if it is named";
            if button.on_hover_text(about).clicked() {
                let domain = filled(&self.drawn_domain).map(|text| {
                    text.parse()
                        .map_err(|_| format!("{text} is no number of a domain"))
                });
                match coordination(self).and_then(|own| Ok((own, domain.transpose()?))) {
                    Ok((bonds, domain)) => {
                        let look = Look {
                            bonds: Some(bonds),
                            map: filled(&self.drawn_map),
                            envelopes: self.drawn_envelopes,
                            domain,
                            ..Look::default()
                        };
                        let phase = filled(&self.phase);
                        let export = Export::Drawing { phase, look: Box::new(look) };
                        requests.push(Request::Files(Purpose::Export(export)));
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
        });
        let button = ui.button("Export for SHAPE…");
        let about = "the polyhedra around the centre as input of the program SHAPE; all of them \
                     must have the same number of corners";
        if button.on_hover_text(about).clicked() {
            match coordination(self) {
                Ok(asked) => {
                    let phase = filled(&self.phase);
                    let export = Export::Shape { phase, asked };
                    requests.push(Request::Files(Purpose::Export(export)));
                }
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        if let Some(shown) = &desk.session.place().polyhedra {
            solids(ui, desk, shown);
        }
    }

    /// Restraints to what is there now.
    fn restrain(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let labels = ["σ of distances (Å)", "σ of angles (degrees)"];
        for (label, text) in labels.into_iter().zip(&mut self.sigmas) {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let field = TextEdit::singleline(text).hint_text("none");
                let response = ui.add(field.desired_width(60.0));
                name(ui.ctx(), response.id, label);
            });
        }
        if ui.button("Restrain to the present values").clicked() {
            let sigma = |text: &String| match text.trim() {
                "" => Ok(None),
                text => cells::parse_value(text).map(Some),
            };
            let soft = (|| {
                Ok::<_, String>(Soft {
                    reach: cells::parse_value(&self.reach)?,
                    distances: sigma(&self.sigmas[0])?,
                    angles: sigma(&self.sigmas[1])?,
                })
            })();
            match soft {
                Ok(soft) => {
                    let of = desk.view.snapshot.revision;
                    let action = Action::Restrain(soft);
                    desk.session.send(action, of, Subject::Window);
                }
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        let count = desk.view.snapshot.experiment.restraints.len();
        let text = format!("{count} restraints in the model; edit them in Restraints");
        ui.label(colored(text, desk.colors.muted));
    }

    fn valences(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let now = desk.view.snapshot.revision;
        heading(ui, "Bond valence sums");
        for (label, hint, text) in [
            ("phase", "the only one", &mut self.phase),
            ("charges", valence::CHARGES, &mut self.charges),
            ("pairs", valence::PAIRS, &mut self.pairs),
        ] {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let field = TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(field.desired_width(320.0));
                name(ui.ctx(), response.id, &format!("{label} of the bonds"));
            });
        }
        let words = "charges that the CIF lacks; pairs as cation, anion, r0 and b in Å; the table is \
                     the CIF of the IUCr or has lines with ions, Li+ 0.1 0.59 4: softness (1/eV), \
                     radius (Å) and number of bonds";
        ui.label(colored(words, desk.colors.muted));
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "table");
            if ui.button("Table of bond valences…").clicked() {
                requests.push(Request::Files(Purpose::ValenceTable));
            }
            let chosen = self.table.as_ref().and_then(|path| path.file_name());
            let shown = chosen.map_or("none".into(), |name| name.to_string_lossy());
            ui.label(colored(shown, desk.colors.muted));
        });
        if ui.button("Find the charges").clicked() {
            let action = Action::Charges {
                phase: filled(&self.phase),
                charges: self.charges.clone(),
                pairs: self.pairs.clone(),
                table: self.table.clone(),
            };
            desk.session.send(action, now, Subject::Window);
        }
        if let Some(found) = &desk.session.place().charges {
            self.found_charges(ui, desk, found);
        }
        if ui.button("Calculate bond valence sums").clicked() {
            let action = Action::Valences {
                phase: filled(&self.phase),
                charges: self.charges.clone(),
                pairs: self.pairs.clone(),
                table: self.table.clone(),
            };
            desk.session.send(action, now, Subject::Window);
        }
        let place = desk.session.place();
        if let Some(summed) = &place.valences {
            sums(ui, desk, summed);
        }
    }

    fn found_charges(&mut self, ui: &mut Ui, desk: &Desk<'_>, found: &valence::Charged) {
        let words = format!("of {} in snapshot {}", found.found.phase, found.revision);
        ui.label(colored(words, desk.colors.muted));
        is_of(ui, desk, found.revision);
        for (i, (choice, words)) in found.choices().enumerate() {
            let line = valence::line(choice);
            ui.horizontal(|ui| {
                let response = ui.button("Take");
                name(ui.ctx(), response.id, &format!("take charges {}", i + 1));
                if response.clicked() {
                    self.charges.clone_from(&line);
                    if let Some(ion) = (found.found.mobile.as_ref()).filter(|_| i == 0) {
                        self.ion = ion.to_string();
                    }
                }
                ui.label(line);
                ui.label(colored(words, desk.colors.muted));
            });
        }
        ui.label(colored(found.mobile(), desk.colors.muted));
    }

    fn valence_map(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        heading(ui, "Bond valence map");
        for (label, hint, text) in [
            ("ion", "Li+", &mut self.ion),
            ("lowest energy", landscape::WELLS, &mut self.wells),
            ("radii (Å)", landscape::RADII, &mut self.radii),
            ("screening", "none", &mut self.screening),
        ] {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let field = TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(field.desired_width(320.0));
                name(ui.ctx(), response.id, &format!("{label} of the map"));
            });
        }
        let label = "energy, with what is lacking from the ions of the table";
        ui.checkbox(&mut self.energy, label);
        let words = "what the ion meets in the whole cell, with the phase, charges, pairs and table \
                     above; the last three are for a map of energy: counterion, distance (Å) and \
                     depth (eV), radii of like charges, and over how much of their sum they repel";
        ui.label(colored(words, desk.colors.muted));
        let place = desk.session.place();
        ui.horizontal(|ui| {
            if ui.button("Calculate valence map").clicked() {
                match self.asked_map() {
                    Ok(asked) => {
                        let now = desk.view.snapshot.revision;
                        let action = Action::ValenceMap(Box::new(asked));
                        desk.session.send(action, now, Subject::Window);
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            let button = egui::Button::new("Export valence map…");
            if ui.add_enabled(place.landscape.is_some(), button).clicked() {
                requests.push(Request::Files(Purpose::Export(Export::ValenceMap)));
            }
        });
        if let Some(found) = &place.landscape {
            ways(ui, desk, found);
        }
    }

    fn asked_map(&self) -> Result<landscape::Asked, String> {
        Ok(landscape::Asked {
            phase: filled(&self.phase),
            ion: self.ion.clone(),
            charges: valence::charges(&self.charges)?,
            pairs: vec![self.pairs.clone()],
            table: self.table.clone(),
            wells: landscape::wells(&self.wells),
            energy: self.energy,
            radii: landscape::radii(&self.radii)?,
            screening: filled(&self.screening)
                .map(|text| cells::parse_value(&text))
                .transpose()?,
            ..landscape::Asked::default()
        })
    }

    fn asked_survey(&self) -> Result<Survey, String> {
        let asked = match self.with_maps {
            true => self.asked_map()?,
            false => landscape::Asked {
                charges: valence::charges(&self.charges)?,
                pairs: vec![self.pairs.clone()],
                table: self.table.clone(),
                ..landscape::Asked::default()
            },
        };
        survey::survey(self.surveyed.clone(), &asked, self.with_maps)
    }

    fn survey(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        heading(ui, "Many structures");
        let words = "bond valences of the structures in other files, side by side, with the charges, \
                     pairs and table above; the project stays as it is";
        ui.label(colored(words, desk.colors.muted));
        ui.horizontal(|ui| {
            if ui.button("Structures to look at…").clicked() {
                requests.push(Request::Files(Purpose::SurveyFiles));
            }
            let shown = match self.surveyed.len() {
                0 => "none".to_owned(),
                1 => "1 file".to_owned(),
                count => format!("{count} files"),
            };
            ui.label(colored(shown, desk.colors.muted));
        });
        let label = "with a map of each, of the ion above or the one that may move";
        ui.checkbox(&mut self.with_maps, label);
        let ready = desk.view.running().is_none() && !self.surveyed.is_empty();
        ui.horizontal(|ui| {
            let button = egui::Button::new("Look at the structures");
            if ui.add_enabled(ready, button).clicked() {
                match self.asked_survey() {
                    Ok(survey) => {
                        let now = desk.view.snapshot.revision;
                        let action = Action::Survey(Box::new(survey));
                        desk.session.send(action, now, Subject::Window);
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            let ended = desk
                .view
                .survey
                .as_ref()
                .is_some_and(|job| job.end.is_some());
            let button = egui::Button::new("Export the survey…");
            if ui.add_enabled(ended, button).clicked() {
                requests.push(Request::Files(Purpose::Export(Export::Survey)));
            }
        });
        if let Some(job) = &desk.view.survey {
            structures(ui, desk, job);
        }
    }
}

fn structures(ui: &mut Ui, desk: &Desk<'_>, job: &JobStatus) {
    let colors = desk.colors;
    match &job.end {
        None => {
            ui.horizontal(|ui| {
                ui.spinner();
                let (done, count) = (job.surveyed.len(), job.survey_count);
                ui.label(format!("{done} of {count} structures done"));
                if ui.button("Stop looking").clicked() {
                    desk.session.cancel();
                }
            });
        }
        Some(End::Failed(reason)) => {
            ui.label(colored(format!("⚠ {reason}"), colors.critical));
        }
        Some(End::Survey { unused, .. }) => {
            for line in survey::summary(&job.surveyed, job.survey_count, unused) {
                ui.label(line);
            }
        }
        Some(_) => {}
    }
    let rows: Vec<_> = job.surveyed.iter().map(|row| survey::cells(row)).collect();
    if rows.is_empty() {
        return;
    }
    let columns = survey::columns(&rows);
    let grid = egui::Grid::new("survey of structures").striped(true);
    egui::ScrollArea::horizontal()
        .id_salt("survey of structures")
        .show(ui, |ui| {
            grid.show(ui, |ui| {
                for &i in &columns {
                    ui.label(colored(survey::HEADS[i], colors.muted));
                }
                ui.end_row();
                for (row, cells) in job.surveyed.iter().zip(&rows) {
                    for &i in &columns {
                        match (i, row.file.file_name()) {
                            (0, Some(file)) => {
                                let label = ui.label(file.to_string_lossy());
                                label.on_hover_text(&cells[0]);
                            }
                            _ => {
                                ui.label(&cells[i]);
                            }
                        }
                    }
                    let troubles = survey::troubles(row);
                    if !troubles.is_empty() {
                        let words = format!("⚠ {}", troubles.join("; "));
                        ui.label(colored(words, colors.warning));
                    }
                    ui.end_row();
                }
            });
        });
    for line in survey::legend(&job.surveyed) {
        ui.label(colored(line, colors.muted));
    }
}

fn is_of(ui: &mut Ui, desk: &Desk<'_>, of: u64) {
    let now = desk.view.snapshot.revision;
    if of != now {
        let text = format!("⚠ the project has changed since: it is at {now}");
        ui.label(colored(text, desk.colors.warning));
    }
}

fn filled(text: &str) -> Option<String> {
    Some(text.trim().to_owned()).filter(|text| !text.is_empty())
}

fn solids(ui: &mut Ui, desk: &Desk<'_>, shown: &polyhedra::Shown) {
    let words = format!("of {} in snapshot {}", shown.found.phase, shown.revision);
    ui.label(colored(words, desk.colors.muted));
    is_of(ui, desk, shown.revision);
    for own in &shown.found.atoms {
        ui.label(format!("{} with {} corners", own.atom, own.corners.len()));
        for line in polyhedra::measures(own) {
            ui.label(colored(format!("   {line}"), desk.colors.muted));
        }
        egui::CollapsingHeader::new(format!("corners of {}", own.atom))
            .id_salt(("polyhedron of", &own.atom))
            .show(ui, |ui| {
                for corner in &own.corners {
                    ui.label(format!("{:.4} Å, {}", corner.length, corner.to));
                }
            });
    }
    for (own, spread) in shown.contacts() {
        ui.label(polyhedra::contact(own));
        for one in spread {
            let words = format!("   {}", polyhedra::interval(*one));
            ui.label(colored(words, desk.colors.muted));
        }
    }
}

fn sums(ui: &mut Ui, desk: &Desk<'_>, summed: &valence::Summed) {
    let words = format!("of {} in snapshot {}", summed.found.phase, summed.revision);
    ui.label(colored(words, desk.colors.muted));
    is_of(ui, desk, summed.revision);
    for (value, what) in valence::indices(&summed.found.instability) {
        let words = format!("instability index {value}, {what}");
        ui.label(colored(words, desk.colors.muted));
    }
    for atom in &summed.found.atoms {
        let esd = atom.esd.map_or_else(String::new, |esd| {
            format!(" ± {}", cells::uncertainty(Some(esd)))
        });
        let sum = match atom.esd {
            Some(_) => cells::value(atom.sum, atom.esd),
            None => format!("{:.3}", atom.sum),
        };
        let title = format!("{} {:+}: {sum}{esd}", atom.atom, atom.charge);
        egui::CollapsingHeader::new(title)
            .id_salt(("valence of", &atom.atom))
            .show(ui, |ui| {
                let listed = (atom.bonds.iter()).filter(|bond| bond.valence >= valence::LISTED);
                for bond in listed {
                    let valence::Bond {
                        to,
                        length,
                        valence,
                    } = bond;
                    ui.label(format!("{valence:.3} at {length:.4} Å, {to}"));
                }
            });
    }
    for pair in &summed.found.pairs {
        let words = format!("{pair} ({})", valence::source(pair));
        ui.label(colored(words, desk.colors.muted));
    }
}

fn ways(ui: &mut Ui, desk: &Desk<'_>, mapped: &landscape::Mapped) {
    let words = format!("{}, in snapshot {}", mapped.title(), mapped.revision);
    ui.label(words);
    is_of(ui, desk, mapped.revision);
    for line in mapped.summary() {
        ui.label(colored(line, desk.colors.muted));
    }
    if mapped.found.basins.is_empty() {
        return;
    }
    egui::CollapsingHeader::new("minima of the map").show(ui, |ui| {
        for own in &mapped.found.basins {
            let [x, y, z] = own.xyz;
            let (label, distance) = &own.nearest;
            ui.label(format!(
                "{:.3} at {x:.4} {y:.4} {z:.4}, {distance:.3} Å from {label}",
                own.value
            ));
        }
    });
}

fn distances(ui: &mut Ui, desk: &Desk<'_>, geometry: &Geometry) {
    let (of, count) = (geometry.revision, geometry.found.len());
    let text = format!("{count} in snapshot {of}, as restraints name them");
    ui.label(colored(text, desk.colors.muted));
    is_of(ui, desk, of);
    let high = ui.text_style_height(&egui::TextStyle::Body);
    egui::ScrollArea::vertical()
        .id_salt("geometry")
        .max_height(12.0 * high)
        .min_scrolled_height(12.0 * high)
        .auto_shrink([false, true])
        .show_rows(ui, high, count, |ui, range| {
            for one in &geometry.found[range] {
                ui.label(model::measured(one));
            }
        });
}

/// What is given for single atoms in place of the table: curves for X-rays, lengths for neutrons.
pub fn scattering(ui: &mut Ui, desk: &mut Desk<'_>, member: &Member, phase: &Phase) {
    let at = format!("{}/{}", member.name, phase.name);
    let neutrons = member.setup.radiation == Radiation::Neutron;
    if neutrons {
        let of = Given {
            all: &phase.lengths,
            text: |label, length| curves::length_text(label, *length),
            parse: curves::parse_length,
            set: |lengths| Command::SetScatteringLengths {
                pattern: member.name.clone(),
                phase: phase.name.clone(),
                lengths,
            },
        };
        let words = ["length", "scattering length"];
        of.show(ui, desk, &phase.name, words, &format!("{at}: length"));
    } else {
        let of = Given {
            all: &phase.form_factors,
            text: curves::text,
            parse: curves::parse,
            set: |form_factors| Command::SetFormFactors {
                pattern: member.name.clone(),
                phase: phase.name.clone(),
                form_factors,
            },
        };
        let words = ["curve", "scattering curve"];
        of.show(ui, desk, &phase.name, words, &format!("{at}: scattering"));
        if member.setup.radiation.is_x_ray() {
            anomalous(ui, desk, member, phase, &at);
        }
    }
    let of = Given {
        all: &phase.shells,
        text: curves::cloud_text,
        parse: curves::parse_cloud,
        set: |shells| Command::SetShells {
            phase: phase.name.clone(),
            shells,
        },
    };
    let words = ["sphere", "sphere or body"];
    of.show(ui, desk, &phase.name, words, &format!("{at}: sphere"));
}

fn anomalous(ui: &mut Ui, desk: &mut Desk<'_>, member: &Member, phase: &Phase, at: &str) {
    let Anomalous { table, sites } = &phase.anomalous;
    let set = |table, sites| Command::SetAnomalous {
        pattern: member.name.clone(),
        phase: phase.name.clone(),
        anomalous: Anomalous { table, sites },
    };
    let words = ["0 unless given", "from the table"].map(str::to_owned);
    let now = &words[usize::from(*table)];
    let key = format!("{at}: anomalous");
    desk.choice(ui, &key, "f′ and f″", now, &words, |index| {
        Ok(vec![set(index == 1, sites.clone())])
    });
    let of = Given {
        all: sites,
        text: |label, pairs| curves::anomalous_text(label, pairs),
        parse: curves::parse_anomalous,
        set: |sites| set(*table, sites),
    };
    let words = ["f′ and f″", "f′ f″ of an atom"];
    of.show(ui, desk, &phase.name, words, &format!("{at}: f′ f″"));
}

struct Given<'a, T, S> {
    all: &'a BTreeMap<String, T>,
    text: fn(&str, &T) -> String,
    parse: fn(&str) -> Result<(String, T), String>,
    set: S,
}

impl<T: Clone, S: Fn(BTreeMap<String, T>) -> Command> Given<'_, T, S> {
    fn show(&self, ui: &mut Ui, desk: &mut Desk<'_>, phase: &str, words: [&str; 2], key: &str) {
        let [what, caption] = words;
        for (label, one) in self.all {
            ui.horizontal(|ui| {
                let remove = ui.button("Remove");
                let words = format!("Remove {what} of {label} in {phase}");
                name(ui.ctx(), remove.id, &words);
                if remove.clicked() {
                    let mut left = self.all.clone();
                    left.remove(label);
                    desk.change(vec![(self.set)(left)]);
                }
                ui.add(egui::Label::new((self.text)(label, one)).truncate());
            });
        }
        desk.line(ui, key, caption, "", |text| {
            let (label, one) = (self.parse)(text)?;
            let mut more = self.all.clone();
            more.insert(label, one);
            Ok(vec![(self.set)(more)])
        });
    }
}
