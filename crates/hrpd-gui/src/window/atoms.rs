//! What is known of the atoms beside the data: rigid bodies, curves, distances and angles.

use egui::{TextEdit, Ui};
use hrpd_engine::{Body, Member, Phase};
use hrpd_mcp::view::{self, Form};
use hrpd_project::Command;
use serde_json::{Value, json};

use super::Request;
use super::desk::{Desk, caption, colored, fact, heading, name};
use crate::model::{self, NewBody};
use crate::session::{Action, Subject};
use crate::{cells, curves};

const FORMS: [(Form, &str); 3] = [
    (Form::Cartesian, "x, y, z"),
    (Form::Spherical, "r, θ, φ"),
    (Form::ZMatrix, "distances and angles"),
];

pub struct Atoms {
    new_body: NewBody,
    reach: String,
}

impl Default for Atoms {
    fn default() -> Self {
        Self {
            new_body: NewBody::default(),
            reach: cells::number(view::REACH),
        }
    }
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
            let tls = if body.tls.is_some() {
                "T, L and S"
            } else {
                "of each atom"
            };
            fact(ui, desk.colors, "displacements", tls);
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
            let note = "The numbers of the text are where a changed body starts.";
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
        let place = desk.session.place();
        let Some(geometry) = &place.geometry else {
            return;
        };
        let (of, count) = (geometry.revision, geometry.found.len());
        let text = format!("{count} in snapshot {of}, as restraints name them");
        ui.label(colored(text, desk.colors.muted));
        if of != now {
            let text = format!("⚠ the project has changed since: it is at {now}");
            ui.label(colored(text, desk.colors.warning));
        }
        let high = ui.text_style_height(&egui::TextStyle::Body);
        egui::ScrollArea::vertical()
            .id_salt("geometry")
            .max_height(12.0 * high)
            .auto_shrink([false, true])
            .show_rows(ui, high, count, |ui, range| {
                for one in &geometry.found[range] {
                    ui.label(model::measured(one));
                }
            });
    }
}

pub fn form_factors(ui: &mut Ui, desk: &mut Desk<'_>, member: &Member, phase: &Phase) {
    let set = |form_factors| {
        vec![Command::SetFormFactors {
            pattern: member.name.clone(),
            phase: phase.name.clone(),
            form_factors,
        }]
    };
    for (label, curve) in &phase.form_factors {
        ui.horizontal(|ui| {
            let remove = ui.button("Remove");
            let words = format!("Remove curve of {label} in {}", phase.name);
            name(ui.ctx(), remove.id, &words);
            if remove.clicked() {
                let mut left = phase.form_factors.clone();
                left.remove(label);
                desk.change(set(left));
            }
            ui.add(egui::Label::new(curves::text(label, curve)).truncate());
        });
    }
    let key = format!("{}/{}: scattering", member.name, phase.name);
    desk.line(ui, &key, "scattering curve", "", |text| {
        let (label, curve) = curves::parse(text)?;
        let mut more = phase.form_factors.clone();
        more.insert(label, curve);
        Ok(set(more))
    });
}
