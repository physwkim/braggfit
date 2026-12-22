//! The magnetic structures that symmetry allows with a wave vector.

use egui::{ComboBox, Grid, TextEdit, Ui};
use hrpd_engine::{Member, Phase, Site};

use super::desk::{Desk, caption, colored, fact, name};
use crate::cells;
use crate::magnetic::{self, Choices};

#[derive(Default)]
pub struct Magnetic {
    phase: usize,
    site: usize,
    wave: String,
    representation: usize,
    vector: usize,
    /// What the choices were worked out from, and they.
    found: Option<(Asked, Result<Choices, String>)>,
}

#[derive(PartialEq)]
struct Asked {
    revision: u64,
    phase: String,
    site: usize,
    wave: String,
}

impl Magnetic {
    /// Nothing here changes the model.
    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, member: &Member) {
        let phases = &member.setup.phases;
        self.phase = self.phase.min(phases.len().saturating_sub(1));
        let Some(phase) = phases.get(self.phase) else {
            return;
        };
        if phases.len() > 1 {
            let names: Vec<String> = phases.iter().map(|phase| phase.name.clone()).collect();
            pick(ui, desk, "phase", &names, &mut self.phase);
        }
        let sites = phase.sites();
        self.site = self.site.min(sites.len().saturating_sub(1));
        let Some(site) = sites.get(self.site) else {
            ui.label("this phase has no atoms");
            return;
        };
        let labels: Vec<String> = sites.iter().map(|site| site.label.clone()).collect();
        pick(ui, desk, "atom", &labels, &mut self.site);
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "wave vector k");
            let edit = TextEdit::singleline(&mut self.wave).desired_width(150.0);
            let response = ui.add(edit.hint_text("0 0 1/2"));
            name(ui.ctx(), response.id, "wave vector k magnetic");
        });
        if self.wave.trim().is_empty() {
            let words = "along a*, b* and c*; shows what symmetry allows and changes nothing";
            ui.label(colored(words, desk.colors.muted));
            return;
        }
        self.find(desk.view.snapshot.revision, phase, site);
        let Some((_, found)) = &self.found else {
            return;
        };
        match found {
            Err(reason) => {
                ui.label(colored(reason, desk.colors.critical));
            }
            Ok(choices) => {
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
                pick(ui, desk, "representation", &words, &mut self.representation);
                let chosen = &choices.representations[self.representation.min(words.len() - 1)];
                Grid::new("characters").striped(true).show(ui, |ui| {
                    ui.label(colored("operation", desk.colors.muted));
                    ui.label(colored("character", desk.colors.muted));
                    ui.end_row();
                    for (operation, character) in choices.operations.iter().zip(&chosen.characters)
                    {
                        ui.label(operation);
                        ui.label(magnetic::complex(*character));
                        ui.end_row();
                    }
                });
                vectors(ui, desk, choices, self.representation, &mut self.vector);
            }
        }
    }

    fn find(&mut self, revision: u64, phase: &Phase, site: &Site) {
        let asked = Asked {
            revision,
            phase: phase.name.clone(),
            site: self.site,
            wave: self.wave.clone(),
        };
        if self.found.as_ref().is_some_and(|(of, _)| *of == asked) {
            return;
        }
        let found = magnetic::parse_wave(&self.wave);
        let found = found.and_then(|k| magnetic::choices(phase, site.xyz, k));
        (self.representation, self.vector) = (0, 0);
        if let Ok(choices) = &found {
            let mut all = choices.representations.iter();
            self.representation = all.position(|r| !r.vectors.is_empty()).unwrap_or(0);
        }
        self.found = Some((asked, found));
    }
}

fn star(ui: &mut Ui, desk: &Desk<'_>, choices: &Choices) {
    let arms: Vec<String> = choices.arms.iter().copied().map(magnetic::wave).collect();
    fact(ui, desk.colors, "star of k", &arms.join(" "));
    let opposite = match choices.opposite {
        true => "in the star",
        false => "not in the star",
    };
    fact(ui, desk.colors, "−k", opposite);
}

fn vectors(ui: &mut Ui, desk: &Desk<'_>, choices: &Choices, chosen: usize, now: &mut usize) {
    let all = &choices.representations[chosen].vectors;
    if all.is_empty() {
        return;
    }
    let words = (0..all.len()).map(|i| format!("{} of {}", i + 1, all.len()));
    let words: Vec<String> = words.collect();
    pick(ui, desk, "basis vector", &words, now);
    let vector = &all[*now];
    let positions = &choices.orbits[vector.orbit].positions;
    Grid::new("basis vector").striped(true).show(ui, |ui| {
        for title in ["atom at", "along a", "along b", "along c"] {
            ui.label(colored(title, desk.colors.muted));
        }
        ui.end_row();
        for (position, amplitude) in positions.iter().zip(&vector.amplitudes) {
            ui.label(position.map(cells::number).join(" "));
            for part in amplitude {
                ui.label(magnetic::complex(*part));
            }
            ui.end_row();
        }
    });
    let words = "the moment in the cell at R goes as the real part of amplitude · exp(−2πi k·R)";
    ui.label(colored(words, desk.colors.muted));
}

fn pick(ui: &mut Ui, desk: &Desk<'_>, label: &str, words: &[String], now: &mut usize) {
    *now = (*now).min(words.len() - 1);
    ui.horizontal(|ui| {
        caption(ui, desk.colors, label);
        let combo = ComboBox::from_id_salt(label).width(230.0).height(400.0);
        let response = combo.selected_text(&words[*now]).show_ui(ui, |ui| {
            for (index, word) in words.iter().enumerate() {
                ui.selectable_value(now, index, word);
            }
        });
        name(ui.ctx(), response.response.id, &format!("{label} magnetic"));
    });
}
