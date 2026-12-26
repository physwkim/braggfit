//! The search for the cell of an unknown phase.

use std::path::Path;

use egui::{Align, Button, CollapsingHeader, ComboBox, Layout, ScrollArea, Sense, TextEdit, Ui};
use egui_extras::{Column, TableBuilder};
use hrpd_mcp::cells::{FIRST, constants, method, stage, system};
use hrpd_project::compare::{Candidate, Compared, Trial};
use hrpd_project::index::{
    Cell, Content, Found, Index, Known, Limits, Method, Options, PlaceKind, Places, System,
    cells_of,
};
use hrpd_project::peaks::{Listed, PeakEdit};
use hrpd_project::{AddCell, Command, Compare, End, JobStatus, Method as Fit};

use super::desk::{Desk, caption, colored, name};
use crate::cells::{number, parse_optional, parse_value, parse_whole};
use crate::plot::PeakMark;
use crate::session::{Action, Subject};

/// What is asked for beside the search.
pub enum Next {
    Peaks,
    /// The file with the cells to try.
    Summary,
}

const TRY: &str = "try only";

pub struct Cells {
    systems: [bool; System::ALL.len()],
    methods: [bool; Method::ALL.len()],
    lines: String,
    impurities: String,
    zero: String,
    volume: String,
    given: String,
    zones: String,
    spans: String,
    least_volume: String,
    longest: String,
    beta: String,
    weight: String,
    density: String,
    density_error: String,
    minutes: String,
    /// What the numbers of the plain list are, and the list.
    kind: PlaceKind,
    wavelength: String,
    error: String,
    places: String,
    refused: Option<String>,
    /// Of the job whose cells are shown.
    job: Option<u64>,
    chosen: usize,
    count: String,
    /// Of the comparison that is shown, with the row of it and the group in the row.
    compared: Option<u64>,
    row: usize,
    group: usize,
    /// Of the new phase.
    phase: String,
}

impl Default for Cells {
    fn default() -> Self {
        let usual = Options::default();
        Self {
            systems: [true; System::ALL.len()],
            methods: Method::ALL.map(|own| Method::USUAL.contains(&own)),
            lines: number(usual.lines as f64),
            impurities: number(usual.impurities as f64),
            zero: String::new(),
            volume: String::new(),
            given: String::new(),
            zones: String::new(),
            spans: String::new(),
            least_volume: String::new(),
            longest: String::new(),
            beta: String::new(),
            weight: String::new(),
            density: String::new(),
            density_error: String::new(),
            minutes: String::new(),
            kind: PlaceKind::D,
            wavelength: String::new(),
            error: String::new(),
            places: String::new(),
            refused: None,
            job: None,
            chosen: 0,
            count: number(FIRST as f64),
            compared: None,
            row: 0,
            group: 0,
            phase: "phase".into(),
        }
    }
}

fn ticked<T: Copy>(all: &[T], ticks: &[bool]) -> Vec<T> {
    let pairs = all.iter().zip(ticks);
    pairs.filter(|(_, on)| **on).map(|(own, _)| *own).collect()
}

impl Cells {
    fn limits(&self) -> Result<Limits, String> {
        let all = |text: &str| {
            text.split([',', ' '])
                .filter(|s| !s.is_empty())
                .map(parse_value)
                .collect::<Result<Vec<f64>, _>>()
        };
        let content =
            [&self.weight, &self.density, &self.density_error].map(|own| parse_optional(own));
        let [weight, density, within] = content;
        Ok(Limits {
            volume: parse_optional(&self.least_volume)?,
            longest: match all(&self.longest)?[..] {
                [] => None,
                [edge] => Some([edge; 3]),
                [a, b, c] => Some([a, b, c]),
                _ => return Err("longest a, b, c takes one number or three".into()),
            },
            beta: match all(&self.beta)?[..] {
                [] => None,
                [from, to] => Some([from, to]),
                _ => return Err("β takes the least and the greatest: 90, 125".into()),
            },
            content: match (weight?, density?) {
                (None, None) => None,
                (Some(weight), Some(density)) => Some(Content {
                    weight,
                    density,
                    within: within?,
                }),
                _ => return Err("weight and density go together".into()),
            },
        })
    }

    /// The cells to refine, one after another with a semicolon between.
    fn given(&self) -> Result<Vec<[f64; 6]>, String> {
        several(&self.given, "a cell is a, b, c, α, β, γ")
    }

    fn known_zones(&self) -> Result<Known, String> {
        Ok(Known {
            zones: several(&self.zones, "a zone is two spacings and the angle between")?,
            pairs: several(&self.spans, "a zone is spanned by the places of two peaks")?,
        })
    }

    fn plain(&self) -> Result<Option<Places>, String> {
        if self.places.trim().is_empty() {
            return Ok(None);
        }
        let wavelength = match self.kind {
            PlaceKind::TwoTheta => parse_optional(&self.wavelength)?,
            _ => None,
        };
        let mut places = Places::parse(self.kind, wavelength, &self.places)?;
        if let Some(error) = parse_optional(&self.error)?
            && places.errors.is_empty()
        {
            places.errors = vec![error];
        }
        Ok(Some(places))
    }

    fn read(&self, pattern: &str) -> Result<Index, String> {
        let places = self.plain()?;
        Ok(Index {
            pattern: places.is_none().then(|| pattern.to_owned()),
            places,
            options: Options {
                systems: ticked(&System::ALL, &self.systems),
                methods: ticked(&Method::ALL, &self.methods),
                lines: parse_whole(&self.lines)?,
                impurities: parse_whole(&self.impurities)?,
                zero: parse_optional(&self.zero)?,
                volume: parse_optional(&self.volume)?,
                limits: self.limits()?,
                zones: self.known_zones()?,
                ..Options::default()
            },
            cells: self.given()?,
            threads: 0,
            minutes: parse_optional(&self.minutes)?,
        })
    }

    fn cell<'a>(&self, desk: &'a Desk<'_>) -> Option<(&'a Found, &'a Cell)> {
        let found = desk.view.indexed()?;
        Some((found, found.cells.get(self.chosen)?))
    }

    /// The peaks as marks in the curves: hollow where the chosen cell does not explain one,
    /// or where one is not in use once the list is another than the search had.
    pub fn marks(&self, found: Option<&Found>, pattern: &str, peaks: &[Listed]) -> Vec<PeakMark> {
        let found = found.filter(|found| found.pattern.as_deref() == Some(pattern));
        let cell = found.and_then(|found| found.cells.get(self.chosen));
        let dropped = |own: &Listed| {
            let mut lines = cell.into_iter().flat_map(|cell| &cell.lines);
            !own.used && lines.any(|line| line.place == own.peak.at)
        };
        let cell = cell.filter(|_| !peaks.iter().any(dropped));
        let explained = |own: &Listed| {
            let mut lines = cell.into_iter().flat_map(|cell| &cell.lines);
            let line = lines.find(|line| line.place == own.peak.at);
            line.map_or(own.used, |line| line.hkl.is_some())
        };
        let mark = |own: &Listed| PeakMark {
            at: own.peak.at,
            top: own.peak.base[0] + own.peak.height,
            used: explained(own),
            chosen: false,
        };
        peaks.iter().map(mark).collect()
    }

    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, pattern: usize) -> Option<Next> {
        let member = desk.view.snapshot.experiment.patterns.get(pattern)?;
        let mut next = None;
        ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
            next = self.ask(ui, desk, &member.name);
            ui.separator();
            self.results(ui, desk);
        });
        next
    }

    /// Takes the cells of a summary of CRYSFIRE as the ones to try.
    pub fn take(&mut self, path: &Path) {
        match cells_of(path) {
            Ok(cells) => {
                let text = |cell: &[f64; 6]| cell.map(|own| own.to_string()).join(" ");
                self.given = cells.iter().map(text).collect::<Vec<_>>().join("; ");
                self.refused = None;
            }
            Err(reason) => self.refused = Some(reason),
        }
    }

    fn ask(&mut self, ui: &mut Ui, desk: &Desk<'_>, pattern: &str) -> Option<Next> {
        let colors = desk.colors;
        let peaks = desk.view.snapshot.peaks(pattern);
        let used = peaks.iter().filter(|own| own.used).count();
        let mut next = None;
        ui.horizontal(|ui| {
            ui.label(format!("{used} peaks of {pattern} in use"));
            if ui.button("Show the peaks").clicked() {
                next = Some(Next::Peaks);
            }
        });
        ui.horizontal(|ui| caption(ui, colors, "crystal systems"));
        ui.horizontal_wrapped(|ui| {
            for (own, on) in System::ALL.into_iter().zip(&mut self.systems) {
                ui.checkbox(on, system(own));
            }
        });
        ui.horizontal(|ui| {
            caption(ui, colors, "methods");
            for (own, on) in Method::ALL.into_iter().zip(&mut self.methods) {
                let about = match own {
                    Method::Trial => "Small indices are tried on a few of the first lines",
                    Method::Dichotomy => "Ranges of the cell edges are halved until few are left",
                    Method::Zones => {
                        "Planes of the reciprocal lattice are looked for and put together: for a \
                         cell with one short axis"
                    }
                };
                ui.checkbox(on, method(own)).on_hover_text(about);
            }
        });
        for (label, hint, about, value) in [
            (
                "lines",
                "20",
                "How many of the first peaks in use the cell has to explain",
                &mut self.lines,
            ),
            (
                "left over",
                "5",
                "How many of them may belong to something else",
                &mut self.impurities,
            ),
            (
                "zero shift",
                "from the widths",
                "The largest, in the unit of the axis; 0 for none",
                &mut self.zero,
            ),
            (
                "volume Å³",
                "from the peaks",
                "The largest of a cell",
                &mut self.volume,
            ),
            (
                "minutes",
                "5",
                "Then the search ends with what it has; 0 for no limit",
                &mut self.minutes,
            ),
        ] {
            ui.horizontal(|ui| {
                caption(ui, colors, label);
                let field = TextEdit::singleline(value).hint_text(hint);
                let field = ui.add(field.desired_width(110.0)).on_hover_text(about);
                name(ui.ctx(), field.id, &format!("cell {label}"));
            });
        }
        CollapsingHeader::new("What is known of the cell").show(ui, |ui| {
            if self.known(ui, desk) {
                next = Some(Next::Summary);
            }
        });
        CollapsingHeader::new("A list of places instead").show(ui, |ui| self.list(ui, desk));
        let plain = !self.places.trim().is_empty();
        ui.horizontal(|ui| {
            let enough = plain || used >= Options::LEAST_LINES;
            let ready = desk.view.running().is_none() && enough;
            let start = ui.add_enabled(ready, Button::new("Look for the cell"));
            if start.clicked() {
                match self.read(pattern) {
                    Ok(index) => {
                        self.refused = None;
                        let base = desk.view.snapshot.revision;
                        let action = Action::Index(Box::new(index));
                        desk.session.send(action, base, Subject::Window);
                    }
                    Err(reason) => self.refused = Some(reason),
                }
            }
            let text = match (peaks.is_empty(), used < Options::LEAST_LINES) {
                _ if plain => "The list of places is used, not the peaks.",
                (true, _) => "Find the peaks first.",
                (_, true) => "Five peaks at least have to be in use.",
                _ => "The model stays as it is.",
            };
            ui.label(colored(text, colors.muted));
        });
        if let Some(reason) = &self.refused {
            ui.label(colored(format!("⚠ {reason}"), colors.critical));
        }
        next
    }

    fn list(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "numbers are");
            for (kind, label) in [
                (PlaceKind::D, "d Å"),
                (PlaceKind::Q, "Q Å⁻¹"),
                (PlaceKind::TwoTheta, "2θ °"),
            ] {
                ui.radio_value(&mut self.kind, kind, label);
            }
        });
        let angles = self.kind == PlaceKind::TwoTheta;
        for (label, hint, about, value) in [
            (
                "wavelength Å",
                "",
                "Of the angles",
                angles.then_some(&mut self.wavelength),
            ),
            (
                "error",
                "usual",
                "How far a cell may put its reflection from a place, in the same unit; 0.02° or \
                 0.0015 Å⁻¹ of Q without it",
                Some(&mut self.error),
            ),
        ] {
            let Some(value) = value else { continue };
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let field = TextEdit::singleline(value).hint_text(hint);
                let field = ui.add(field.desired_width(110.0)).on_hover_text(about);
                name(ui.ctx(), field.id, &format!("list {label}"));
            });
        }
        let field = TextEdit::multiline(&mut self.places)
            .hint_text("a place on each line, with its error behind it or not")
            .desired_rows(5);
        let field = ui.add(field.desired_width(f32::INFINITY));
        name(ui.ctx(), field.id, "list of places");
    }

    /// Whether a file with cells to try is asked for.
    fn known(&mut self, ui: &mut Ui, desk: &Desk<'_>) -> bool {
        let mut file = false;
        for (label, hint, about, value) in [
            (
                TRY,
                "a b c α β γ; …",
                "These cells are refined on the peaks and judged, without a search",
                &mut self.given,
            ),
            (
                "known zones",
                "d₁ d₂ angle; …",
                "Of the reciprocal lattice, that the method of zones puts together instead of \
                 looking for them: the d of two reflections in Å and the angle between their \
                 vectors",
                &mut self.zones,
            ),
            (
                "zones by peaks",
                "place place; …",
                "The same by the places of two peaks that span the zone",
                &mut self.spans,
            ),
            (
                "least volume Å³",
                "none",
                "The smallest of a cell",
                &mut self.least_volume,
            ),
            (
                "longest a, b, c Å",
                "none",
                "Of the setting in the list, where a ≤ b ≤ c if orthorhombic: three numbers, or one for all",
                &mut self.longest,
            ),
            (
                "β from, to °",
                "any",
                "Of a monoclinic cell, from 90 on: 90, 125",
                &mut self.beta,
            ),
            (
                "weight g/mol",
                "unknown",
                "Of a formula unit or molecule with its solvent: the cell holds a whole number of them",
                &mut self.weight,
            ),
            (
                "density g/cm³",
                "unknown",
                "Goes with the weight",
                &mut self.density,
            ),
            (
                "density error",
                "a tenth",
                "By how much the density may be off, in g/cm³",
                &mut self.density_error,
            ),
        ] {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let field = TextEdit::singleline(value).hint_text(hint);
                let field = ui.add(field.desired_width(110.0)).on_hover_text(about);
                name(ui.ctx(), field.id, &format!("cell {label}"));
                if label == TRY {
                    let button = ui.button("From .sum…");
                    file = button
                        .on_hover_text("The cells of a summary of CRYSFIRE")
                        .clicked();
                }
            });
        }
        file
    }

    fn results(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let colors = desk.colors;
        let Some(job) = &desk.view.index else {
            ui.label(colored("No cell was looked for yet.", colors.muted));
            if let Some(job) = desk.view.compared() {
                self.comparison(ui, desk, job);
            }
            return;
        };
        if self.job != Some(job.id) {
            self.job = Some(job.id);
            self.chosen = 0;
        }
        match &job.end {
            None => {
                ui.horizontal(|ui| {
                    ui.spinner();
                    if let Some(last) = job.stages.last() {
                        ui.label(stage(last));
                    }
                });
                if let Some(best) = job.stages.last().and_then(|last| last.best) {
                    ui.label(format!("best M so far {best:.1}"));
                }
                if ui.button("Stop looking").clicked() {
                    desk.session.cancel();
                }
            }
            Some(End::Failed(reason)) => {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
            }
            Some(End::Index { found, cancelled }) => {
                if *cancelled {
                    let text = "⚠ stopped before all was tried";
                    ui.label(colored(text, colors.critical));
                }
                for doubt in found.doubts() {
                    ui.label(colored(format!("⚠ {doubt}"), colors.warning));
                }
                if !found.zones.is_empty() {
                    zones(ui, desk, found);
                }
                if !found.cells.is_empty() {
                    self.found(ui, desk, found);
                }
            }
            Some(_) => {}
        }
    }

    fn found(&mut self, ui: &mut Ui, desk: &Desk<'_>, found: &Found) {
        let colors = desk.colors;
        let heads = [
            ("cell", "The best first"),
            (
                "rank",
                "ln of the odds against so good an agreement by chance, for as many cells as were \
                 possible: below 10 the cell is not sure",
            ),
            (
                "M",
                "de Wolff's figure of merit: above 10 with at most two lines left over a cell is \
                 mostly right",
            ),
            ("F", "The figure of merit of Smith and Snyder"),
            ("lines", "Explained, of those that were to be explained"),
            ("volume Å³", ""),
            ("system", ""),
        ];
        TableBuilder::new(ui)
            .id_salt("cells")
            .striped(true)
            .sense(Sense::click())
            .max_scroll_height(170.0)
            .auto_shrink([false, true])
            .column(Column::exact(34.0))
            .columns(Column::exact(46.0), 3)
            .column(Column::exact(48.0))
            .column(Column::exact(70.0))
            .column(Column::remainder())
            .header(20.0, |mut header| {
                for (text, about) in heads {
                    header.col(|ui| {
                        let label = ui.label(colored(text, colors.muted));
                        if !about.is_empty() {
                            label.on_hover_text(about);
                        }
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, found.cells.len(), |mut row| {
                    let index = row.index();
                    let cell = &found.cells[index];
                    row.set_selected(index == self.chosen);
                    row.col(|ui| {
                        let label = egui::Label::new((index + 1).to_string());
                        let label = ui.add(label.selectable(false).sense(Sense::click()));
                        name(ui.ctx(), label.id, &format!("Cell {}", index + 1));
                        if label.clicked() {
                            self.chosen = index;
                        }
                    });
                    for text in [
                        format!("{:.1}", cell.rank),
                        format!("{:.1}", cell.m),
                        format!("{:.1}", cell.f),
                        format!("{}/{}", cell.explained, found.lines),
                        format!("{:.1}", cell.volume),
                        format!("{} {}", system(cell.system), cell.lattice.letter()),
                    ] {
                        row.col(|ui| {
                            ui.add(egui::Label::new(text).truncate().selectable(false));
                        });
                    }
                    if row.response().clicked() {
                        self.chosen = index;
                    }
                });
            });
        ui.add_space(6.0);
        if let Some(pattern) = &found.pattern {
            self.compare(ui, desk, found, pattern);
        }
        if let Some(job) = desk.view.compared() {
            self.comparison(ui, desk, job);
        } else if let Some((found, cell)) = self.cell(desk) {
            let add = AddCell {
                name: self.phase.clone(),
                cell: Trial::from(cell),
                group: None,
                pattern: found.pattern.clone(),
            };
            lebail(ui, desk, &mut self.phase, &of_cell(self.chosen), add);
        }
        self.rest(ui, desk);
        if let Some((_, cell)) = self.cell(desk) {
            ui.separator();
            details(ui, desk, self.chosen, cell);
        }
    }
}

impl Cells {
    /// Offers to go on with the peaks that the chosen cell leaves.
    fn rest(&self, ui: &mut Ui, desk: &Desk<'_>) {
        let Some((found, cell)) = self.cell(desk) else {
            return;
        };
        let Some(pattern) = &found.pattern else {
            return;
        };
        ui.horizontal(|ui| {
            let ready = desk.view.running().is_none();
            let button = ui.add_enabled(ready, Button::new("Go on with the rest"));
            let button = button.on_hover_text(
                "For a mixture: takes the peaks that this cell explains out of use, so that the \
                 cell of the next phase can be looked for in the others",
            );
            if button.clicked() {
                let command = Command::EditPeaks {
                    pattern: pattern.clone(),
                    edit: PeakEdit::Rest { cell: cell.into() },
                };
                let base = desk.view.snapshot.revision;
                let action = Action::Change(vec![command]);
                desk.session.send(action, base, Subject::Window);
            }
            let left = found.lines - cell.explained;
            let text = format!("cell {} leaves {left} of the lines", self.chosen + 1);
            ui.label(colored(text, desk.colors.muted));
        });
    }

    fn compare(&mut self, ui: &mut Ui, desk: &Desk<'_>, found: &Found, pattern: &str) {
        ui.horizontal(|ui| {
            let ready = desk.view.running().is_none();
            let start = ui.add_enabled(ready, Button::new("Compare the cells"));
            let start = start.on_hover_text(
                "Fits the pattern with each of the first cells and with each space group of it, \
                 without a structure; the model stays as it is",
            );
            ui.label("first");
            let field = ui.add(TextEdit::singleline(&mut self.count).desired_width(30.0));
            name(ui.ctx(), field.id, "cells to compare");
            if start.clicked() {
                match parse_whole(&self.count) {
                    Ok(count) => {
                        self.refused = None;
                        let compare = Compare {
                            pattern: Some(pattern.to_owned()),
                            cells: found.cells.iter().take(count).map(Trial::from).collect(),
                            threads: 0,
                        };
                        let base = desk.view.snapshot.revision;
                        let action = Action::Compare(Box::new(compare));
                        desk.session.send(action, base, Subject::Window);
                    }
                    Err(reason) => self.refused = Some(reason),
                }
            }
        });
    }

    fn comparison(&mut self, ui: &mut Ui, desk: &Desk<'_>, job: &JobStatus) {
        let colors = desk.colors;
        if self.compared != Some(job.id) {
            self.compared = Some(job.id);
            (self.row, self.group) = (0, 0);
        }
        match &job.end {
            None => {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(format!("{} of {} cells done", job.compared, job.cell_count));
                });
                if ui.button("Stop comparing").clicked() {
                    desk.session.cancel();
                }
            }
            Some(End::Failed(reason)) => {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
            }
            Some(End::Compare {
                compared,
                cancelled,
            }) => {
                if *cancelled {
                    let text = "⚠ stopped before all cells were compared";
                    ui.label(colored(text, colors.critical));
                }
                for doubt in compared.doubts() {
                    ui.label(colored(format!("⚠ {doubt}"), colors.warning));
                }
                if !compared.candidates.is_empty() {
                    self.candidates(ui, desk, compared);
                }
            }
            Some(_) => {}
        }
    }

    fn candidates(&mut self, ui: &mut Ui, desk: &Desk<'_>, compared: &Compared) {
        let colors = desk.colors;
        let heads = [
            ("cell", "Its number among the cells that were compared"),
            (
                "behind",
                "ln of the odds of the first row against this one: below 5 the pattern does not \
                 decide",
            ),
            ("Rwp %", "Of the fit without a structure"),
            (
                "space groups",
                "Those in one row forbid the same reflections",
            ),
        ];
        TableBuilder::new(ui)
            .id_salt("space groups")
            .striped(true)
            .sense(Sense::click())
            .min_scrolled_height(0.0)
            .max_scroll_height(96.0)
            .auto_shrink([false, true])
            .column(Column::exact(34.0))
            .columns(Column::exact(52.0), 2)
            .column(Column::remainder())
            .header(20.0, |mut header| {
                for (text, about) in heads {
                    header.col(|ui| {
                        ui.label(colored(text, colors.muted)).on_hover_text(about);
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, compared.candidates.len(), |mut row| {
                    let index = row.index();
                    let own = &compared.candidates[index];
                    row.set_selected(index == self.row);
                    let mut clicked = false;
                    for text in [
                        (own.cell + 1).to_string(),
                        format!("{:.1}", own.behind),
                        format!("{:.2}", 100.0 * own.rwp),
                    ] {
                        row.col(|ui| {
                            ui.add(egui::Label::new(text).truncate().selectable(false));
                        });
                    }
                    row.col(|ui| {
                        let label = egui::Label::new(symbols(own)).truncate().selectable(false);
                        let label = ui.add(label.sense(Sense::click()));
                        name(ui.ctx(), label.id, &format!("Space groups {}", index + 1));
                        clicked = label.clicked();
                    });
                    if clicked || row.response().clicked() {
                        (self.row, self.group) = (index, 0);
                    }
                });
            });
        let Some(own) = compared.candidates.get(self.row) else {
            return;
        };
        if !own.seen.is_empty() {
            let seen = own.seen.iter().map(|own| {
                let [h, k, l] = own.hkl;
                format!("{h} {k} {l} ({:.0} esd)", own.signal)
            });
            let seen = seen.collect::<Vec<_>>().join(", ");
            let text = format!("⚠ forbidden, but seen: {seen}");
            ui.label(colored(text, colors.warning));
        }
        ui.horizontal(|ui| {
            caption(ui, colors, "space group");
            let chosen = own.groups.get(self.group);
            let list = ComboBox::from_id_salt("space group")
                .selected_text(chosen.map_or("", |group| &group.symbol))
                .show_ui(ui, |ui| {
                    for (index, group) in own.groups.iter().enumerate() {
                        let about = format!("number {}, Hall symbol {}", group.number, group.hall);
                        ui.selectable_value(&mut self.group, index, &group.symbol)
                            .on_hover_text(about);
                    }
                });
            name(ui.ctx(), list.response.id, "space group of the cell");
        });
        let (Some(group), Some(Ok(tried))) =
            (own.groups.get(self.group), compared.cells.get(own.cell))
        else {
            return;
        };
        let add = AddCell {
            name: self.phase.clone(),
            cell: tried.trial,
            group: Some(group.hall.clone()),
            pattern: Some(compared.pattern.clone()),
        };
        lebail(ui, desk, &mut self.phase, &of_cell(own.cell), add);
    }
}

pub(super) fn of_cell(index: usize) -> String {
    format!("of cell {}", index + 1)
}

pub(super) fn lebail(ui: &mut Ui, desk: &Desk<'_>, phase: &mut String, of: &str, add: AddCell) {
    ui.horizontal(|ui| {
        caption(ui, desk.colors, "name of the phase");
        let field = ui.add(TextEdit::singleline(phase).desired_width(110.0));
        name(ui.ctx(), field.id, "phase of the cell");
        let ready = desk.view.running().is_none();
        let start = ui.add_enabled(ready, Button::new("Le Bail fit"));
        let start = start.on_hover_text(
            "Adds a phase without atoms that has this cell and refines cell, zero shift, \
             widths and background; one undo takes the phase away again",
        );
        if start.clicked() {
            let commands = vec![Command::AddCell(Box::new(add))];
            let base = desk.view.snapshot.revision;
            let action = Action::Stage(commands, Fit::LeBail);
            desk.session.send(action, base, Subject::Window);
        }
        ui.label(colored(of, desk.colors.muted));
    });
}

fn symbols(own: &Candidate) -> String {
    let symbols = own.groups.iter().map(|group| &*group.symbol);
    symbols.collect::<Vec<_>>().join(", ")
}

fn zones(ui: &mut Ui, desk: &Desk<'_>, found: &Found) {
    let head = CollapsingHeader::new(format!("Zones: {}", found.zones.len()));
    head.id_salt("zones").show(ui, |ui| {
        let about = "Planes of the reciprocal lattice: the d of two reflections, the angle between \
                     their vectors, and ln of the odds against so many of the lines by chance";
        ui.label(colored("d Å, angle °, lines, odds", desk.colors.muted))
            .on_hover_text(about);
        for zone in &found.zones {
            let [one, two, angle] = zone.mesh();
            let (held, odds) = (zone.explained(), zone.rank);
            let of = found.lines;
            ui.label(format!(
                "{one:.3}  {two:.3}  {angle:.2}   {held}/{of}   {odds:.1}"
            ));
        }
    });
}

/// Rows of numbers with a semicolon between.
fn several<const N: usize>(text: &str, what: &str) -> Result<Vec<[f64; N]>, String> {
    let one = |text: &str| {
        let numbers = text.split([',', ' ']).filter(|own| !own.is_empty());
        let numbers: Vec<f64> = numbers.map(parse_value).collect::<Result<_, _>>()?;
        let numbers = numbers.try_into();
        numbers.map_err(|_| format!("“{}”: {what}", text.trim()))
    };
    let all = text.split(';').filter(|own| !own.trim().is_empty());
    all.map(one).collect()
}

fn details(ui: &mut Ui, desk: &Desk<'_>, index: usize, cell: &Cell) {
    let colors = desk.colors;
    ui.strong(format!("Cell {}", index + 1));
    let [a, b, c, alpha, beta, gamma] = constants(cell);
    ui.label(format!("a {a}  b {b}  c {c} Å"));
    ui.label(format!("α {alpha}  β {beta}  γ {gamma} °"));
    let methods: Vec<&str> = cell.methods.iter().map(|own| method(*own)).collect();
    let from = match &methods[..] {
        [] => "refined from the cell given".into(),
        all => format!("found by {}", all.join(" and ")),
    };
    ui.label(format!("zero shift {:.4}, {from}", cell.zero));
    TableBuilder::new(ui)
        .id_salt("lines of the cell")
        .striped(true)
        .vscroll(false)
        .auto_shrink([false, true])
        .cell_layout(Layout::left_to_right(Align::Center))
        .columns(Column::exact(80.0), 3)
        .column(Column::remainder())
        .header(20.0, |mut header| {
            for text in ["place", "d Å", "h k l", "difference"] {
                header.col(|ui| {
                    ui.label(colored(text, colors.muted));
                });
            }
        })
        .body(|body| {
            body.rows(18.0, cell.lines.len(), |mut row| {
                let line = &cell.lines[row.index()];
                let texts = [
                    format!("{:.4}", line.place),
                    format!("{:.4}", line.q.sqrt().recip()),
                    line.hkl
                        .map_or("–".into(), |[h, k, l]| format!("{h} {k} {l}")),
                    line.difference
                        .map_or("not explained".into(), |own| format!("{own:.4}")),
                ];
                for text in texts {
                    row.col(|ui| {
                        let text = match line.hkl {
                            Some(_) => egui::RichText::new(text),
                            None => colored(text, colors.warning),
                        };
                        ui.add(egui::Label::new(text).selectable(false));
                    });
                }
            });
        });
}
