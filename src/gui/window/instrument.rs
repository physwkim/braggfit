//! The file of an instrument, and what a person has to add to it to read it.

use std::path::{Path, PathBuf};

use crate::project::instrument::{Choice, Given, needs_res};
use egui::{Button, ComboBox, Grid, Ui};

use super::desk::{colored, name};
use crate::gui::cells::parse_whole;
use crate::gui::plot::Colors;

/// Of `crate::io::Form` those for angles, by Res.
const LAWS: [(i32, &str); 6] = [
    (1, "U V W, and X tan θ + Y / cos θ"),
    (2, "U V W, and powers of 2θ"),
    (3, "all in powers of 2θ"),
    (4, "table of widths"),
    (8, "table of widths and asymmetry"),
    (-1, "U V W and the mixing η"),
];

pub struct Source {
    pub path: PathBuf,
    res: Option<i32>,
    bank: String,
    pub reason: Option<String>,
    pub notes: Vec<String>,
}

impl Source {
    /// `None` for a file that BraggFit wrote, which needs nothing more.
    pub fn of(path: &Path) -> Option<Self> {
        let own = path.extension().is_some_and(|end| end == "json");
        (!own).then(|| Self {
            path: path.to_owned(),
            res: None,
            bank: String::new(),
            reason: None,
            notes: Vec::new(),
        })
    }

    pub fn waits(&self) -> bool {
        self.res.is_none() && needs_res(&self.path)
    }

    pub fn choice(&self) -> Result<Choice, String> {
        let bank = match self.bank.trim() {
            "" => None,
            text => Some(parse_whole(text).map_err(|reason| format!("Bank: {reason}"))?),
        };
        Ok(Choice {
            res: self.res,
            bank,
        })
    }

    /// The values, unless something has to be chosen first; `reason` says what is wrong with them.
    pub fn read(&mut self) -> Option<Given> {
        if self.waits() {
            return None;
        }
        let read = (self.choice()).and_then(|choice| Given::read(&self.path, choice));
        self.reason = (read.as_ref().err()).map(|reason| briefly(&self.path, reason));
        let given = read.ok()?;
        self.notes.clone_from(&given.notes);
        Some(given)
    }

    /// For a new refinement.
    pub fn read_for_angles(&mut self) -> Option<Given> {
        let given = self.read()?.of_angles();
        self.reason = (given.as_ref().err()).map(|reason| briefly(&self.path, reason));
        given.ok()
    }

    /// Whether something was chosen anew.
    pub fn rows(&mut self, ui: &mut Ui, colors: &Colors) -> bool {
        let mut changed = false;
        if needs_res(&self.path) {
            ui.label("Res").on_hover_text(
                "The number in the control file that says how to read a resolution file",
            );
            ui.horizontal(|ui| {
                let own = LAWS.iter().find(|(res, _)| Some(*res) == self.res);
                let text = own.map_or("not chosen".to_owned(), |(res, law)| {
                    format!("{res}: {law}")
                });
                let combo = ComboBox::from_id_salt("res")
                    .width(280.0)
                    .selected_text(text);
                let response = combo.show_ui(ui, |ui| {
                    for (res, law) in LAWS {
                        let text = format!("{res}: {law}");
                        changed |= ui
                            .selectable_value(&mut self.res, Some(res), text)
                            .changed();
                    }
                });
                name(ui.ctx(), response.response.id, "Res of the file");
                if self.res.is_none() {
                    ui.label(colored("the file does not say it", colors.critical));
                }
            });
            ui.end_row();
        }
        ui.label("Bank");
        let edit = egui::TextEdit::singleline(&mut self.bank).hint_text("if several");
        let response = ui.add(edit.desired_width(90.0));
        name(ui.ctx(), response.id, "Bank of the instrument");
        ui.end_row();
        changed | response.changed()
    }
}

/// The reason alone, for a place that shows the file.
pub fn without<'a>(path: &Path, reason: &'a str) -> &'a str {
    (reason.strip_prefix(&path.display().to_string()))
        .and_then(|rest| rest.strip_prefix(": "))
        .unwrap_or(reason)
}

/// With the name of the file alone.
pub fn briefly(path: &Path, reason: &str) -> String {
    let file = path.file_name().unwrap_or_default().to_string_lossy();
    format!("{file}: {}", without(path, reason))
}

/// Puts the values on a pattern of the open project.
pub struct Onto {
    source: Source,
    pattern: String,
    pub reason: Option<String>,
    pub sent: bool,
}

pub enum Wanted {
    Import {
        given: Box<Given>,
        path: PathBuf,
        pattern: String,
    },
    Close,
}

impl Onto {
    pub fn new(path: &Path, pattern: String) -> Option<Self> {
        let mut source = Source::of(path)?;
        source.read();
        Some(Self {
            source,
            pattern,
            reason: None,
            sent: false,
        })
    }

    pub fn show(
        &mut self,
        ctx: &egui::Context,
        colors: &Colors,
        patterns: &[String],
    ) -> Option<Wanted> {
        let mut wanted = None;
        let modal = egui::Modal::new(egui::Id::unique("onto")).show(ctx, |ui| {
            ui.set_width(480.0);
            ui.heading("Import the values of an instrument");
            ui.add(egui::Label::new(self.source.path.display().to_string()).wrap());
            Grid::new("onto form")
                .num_columns(2)
                .spacing([10.0, 8.0])
                .show(ui, |ui| {
                    ui.label("For the pattern");
                    let combo = ComboBox::from_id_salt("onto").selected_text(&self.pattern);
                    let response = combo.show_ui(ui, |ui| {
                        for own in patterns {
                            ui.selectable_value(&mut self.pattern, own.clone(), own);
                        }
                    });
                    name(ui.ctx(), response.response.id, "For the pattern");
                    ui.end_row();
                    if self.source.rows(ui, colors) {
                        self.source.notes.clear();
                        self.source.read();
                    }
                });
            let words = "Wavelength, polarization, zero, widths and axial divergence of the file, \
                         or calibration, pulse and widths of a bank of times of flight, take the place of those of the pattern. One undo takes it back.";
            ui.label(colored(words, colors.muted));
            for note in &self.source.notes {
                ui.label(colored(format!("• {note}"), colors.muted));
            }
            for reason in self.source.reason.iter().chain(&self.reason) {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
            }
            ui.horizontal(|ui| {
                let ready = !self.sent && !self.source.waits() && self.source.reason.is_none();
                let button = ui.add_enabled(ready, Button::new("Import values"));
                if button.clicked()
                    && let Some(given) = self.source.read()
                {
                    self.sent = true;
                    self.reason = None;
                    wanted = Some(Wanted::Import {
                        given: Box::new(given),
                        path: self.source.path.clone(),
                        pattern: self.pattern.clone(),
                    });
                }
                if ui.button("Do not import").clicked() {
                    wanted = Some(Wanted::Close);
                }
            });
        });
        match wanted {
            None if super::left(&modal) => Some(Wanted::Close),
            wanted => wanted,
        }
    }
}
