//! The search for the cell of an unknown phase.

use egui::{Align, Button, Layout, ScrollArea, Sense, TextEdit, Ui};
use egui_extras::{Column, TableBuilder};
use hrpd_mcp::cells::{constants, method, stage, system};
use hrpd_project::End;
use hrpd_project::index::{Cell, Found, Index, Method, Options, System};
use hrpd_project::peaks::Listed;

use super::desk::{Desk, caption, colored, name};
use crate::cells::{number, parse_optional, parse_whole};
use crate::plot::PeakMark;
use crate::session::{Action, Subject};

pub struct Cells {
    systems: [bool; System::ALL.len()],
    methods: [bool; Method::ALL.len()],
    lines: String,
    impurities: String,
    zero: String,
    volume: String,
    minutes: String,
    refused: Option<String>,
    /// Of the job whose cells are shown.
    job: Option<u64>,
    chosen: usize,
}

impl Default for Cells {
    fn default() -> Self {
        let usual = Options::default();
        Self {
            systems: [true; System::ALL.len()],
            methods: [true; Method::ALL.len()],
            lines: number(usual.lines as f64),
            impurities: number(usual.impurities as f64),
            zero: String::new(),
            volume: String::new(),
            minutes: String::new(),
            refused: None,
            job: None,
            chosen: 0,
        }
    }
}

fn ticked<T: Copy>(all: &[T], ticks: &[bool]) -> Vec<T> {
    let pairs = all.iter().zip(ticks);
    pairs.filter(|(_, on)| **on).map(|(own, _)| *own).collect()
}

impl Cells {
    fn read(&self, pattern: &str) -> Result<Index, String> {
        Ok(Index {
            pattern: Some(pattern.to_owned()),
            options: Options {
                systems: ticked(&System::ALL, &self.systems),
                methods: ticked(&Method::ALL, &self.methods),
                lines: parse_whole(&self.lines)?,
                impurities: parse_whole(&self.impurities)?,
                zero: parse_optional(&self.zero)?,
                volume: parse_optional(&self.volume)?,
                ..Options::default()
            },
            threads: 0,
            minutes: parse_optional(&self.minutes)?,
        })
    }

    fn cell<'a>(&self, desk: &'a Desk<'_>) -> Option<(&'a Found, &'a Cell)> {
        let found = desk.view.indexed()?;
        Some((found, found.cells.get(self.chosen)?))
    }

    /// The peaks as marks in the curves: hollow where the chosen cell does not explain one.
    pub fn marks(&self, found: Option<&Found>, pattern: &str, peaks: &[Listed]) -> Vec<PeakMark> {
        let found = found.filter(|found| found.pattern == pattern);
        let cell = found.and_then(|found| found.cells.get(self.chosen));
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

    /// Whether the list of peaks is asked for.
    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, pattern: usize) -> bool {
        let Some(member) = desk.view.snapshot.experiment.patterns.get(pattern) else {
            return false;
        };
        let mut to_peaks = false;
        ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
            to_peaks = self.ask(ui, desk, &member.name);
            ui.separator();
            self.results(ui, desk);
        });
        to_peaks
    }

    fn ask(&mut self, ui: &mut Ui, desk: &Desk<'_>, pattern: &str) -> bool {
        let colors = desk.colors;
        let peaks = desk.view.snapshot.peaks(pattern);
        let used = peaks.iter().filter(|own| own.used).count();
        let mut to_peaks = false;
        ui.horizontal(|ui| {
            ui.label(format!("{used} peaks of {pattern} in use"));
            to_peaks = ui.button("Show the peaks").clicked();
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
                "2",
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
        ui.horizontal(|ui| {
            let ready = desk.view.running().is_none() && used >= Options::LEAST_LINES;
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
            let text = match used < Options::LEAST_LINES {
                true => "Find the peaks first.",
                false => "The model stays as it is.",
            };
            ui.label(colored(text, colors.muted));
        });
        if let Some(reason) = &self.refused {
            ui.label(colored(format!("⚠ {reason}"), colors.critical));
        }
        to_peaks
    }

    fn results(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let colors = desk.colors;
        let Some(job) = &desk.view.index else {
            ui.label(colored("No cell was looked for yet.", colors.muted));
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
            .columns(Column::exact(46.0), 2)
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
        if let Some((_, cell)) = self.cell(desk) {
            ui.add_space(6.0);
            details(ui, desk, self.chosen, cell);
        }
    }
}

fn details(ui: &mut Ui, desk: &Desk<'_>, index: usize, cell: &Cell) {
    let colors = desk.colors;
    ui.strong(format!("Cell {}", index + 1));
    let [a, b, c, alpha, beta, gamma] = constants(cell);
    ui.label(format!("a {a}  b {b}  c {c} Å"));
    ui.label(format!("α {alpha}  β {beta}  γ {gamma} °"));
    let methods: Vec<&str> = cell.methods.iter().map(|own| method(*own)).collect();
    ui.label(format!(
        "zero shift {:.4}, found by {}",
        cell.zero,
        methods.join(" and ")
    ));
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
