//! The search for the propagation vector of the peaks that no phase explains.

use crate::engine::{Magnetic, Moments, Radiation};
use crate::mcp::waves::{place, satellite, vector, vectors};
use crate::project::peaks::Listed;
use crate::project::waves::{Found, Kind, Options, Solution, Supercell, multiples, written};
use crate::project::{End, Waves};
use egui::{Button, ComboBox, ScrollArea, Sense, TextEdit, Ui};
use egui_extras::{Column, TableBuilder};

use super::desk::{Desk, caption, colored, name};
use crate::gui::cells::{number, parse_optional, parse_value, parse_whole};
use crate::gui::magnetic::set;
use crate::gui::plot::PeakMark;
use crate::gui::session::{Action, Subject};

pub struct Vectors {
    phase: String,
    all: bool,
    /// Whether a multiple of the cell is looked for, and not a vector.
    supercell: bool,
    times: String,
    /// By how much the cell may be off.
    within: String,
    lines: String,
    upto: Kind,
    commensurate: bool,
    orders: String,
    impurities: String,
    two: Option<bool>,
    points: String,
    minutes: String,
    refused: Option<String>,
    /// Of the job whose vectors are shown.
    job: Option<u64>,
    chosen: usize,
}

/// What someone goes on to from here.
pub enum Next {
    Peaks,
    /// The magnetic structure of a phase, with these wave vectors.
    Moments(String, Vec<[f64; 3]>),
    /// The zone of a phase with these vectors.
    Zone(String, Vec<[f64; 3]>),
}

impl Default for Vectors {
    fn default() -> Self {
        Self {
            phase: String::new(),
            all: false,
            supercell: false,
            times: "4".into(),
            within: String::new(),
            lines: number(Waves::LINES as f64),
            upto: Kind::General,
            commensurate: false,
            orders: "1".into(),
            impurities: String::new(),
            two: None,
            points: String::new(),
            minutes: String::new(),
            refused: None,
            job: None,
            chosen: 0,
        }
    }
}

fn kinds(upto: Kind) -> &'static str {
    match upto {
        Kind::Point => "special points",
        Kind::Line => "points and lines",
        Kind::Plane => "points, lines and planes",
        Kind::General => "any vector",
    }
}

fn count(two: Option<bool>) -> &'static str {
    match two {
        None => "two where one does not do",
        Some(false) => "one",
        Some(true) => "one or two",
    }
}

impl Vectors {
    fn read(&self, pattern: &str) -> Result<Waves, String> {
        let left = self.impurities.trim();
        let whole = |text: &str| parse_whole(text).map(|n| i32::try_from(n).unwrap_or(i32::MAX));
        let times = self.times.split([',', ' ']).filter(|own| !own.is_empty());
        let supercell = match times.collect::<Vec<_>>()[..] {
            _ if !self.supercell => None,
            [all] => Some([whole(all)?; 3]),
            [a, b, c] => Some([whole(a)?, whole(b)?, whole(c)?]),
            _ => return Err("times up to: one number, or one for each edge".into()),
        };
        let within = self.within.split([',', ' ']).filter(|own| !own.is_empty());
        let within: Vec<f64> = within.map(parse_value).collect::<Result<_, _>>()?;
        let cell_within = match within[..] {
            [] => None,
            _ if !self.supercell => None,
            ref given => Some(Waves::within(given)?),
        };
        Ok(Waves {
            pattern: Some(pattern.to_owned()),
            phase: (!self.phase.is_empty()).then(|| self.phase.clone()),
            all: self.all,
            lines: parse_whole(&self.lines)?,
            options: Options {
                upto: self.upto,
                commensurate: self.commensurate,
                orders: u8::try_from(parse_whole(&self.orders)?).unwrap_or(u8::MAX),
                impurities: match left {
                    "" => None,
                    left => Some(parse_whole(left)?),
                },
                two: self.two,
                points: parse_optional(&self.points)?,
            },
            supercell,
            cell_within,
            threads: 0,
            minutes: parse_optional(&self.minutes)?,
        })
    }

    /// The peaks as marks in the curves: those that the chosen vectors do not explain are hollow,
    /// and so is every one that is not in use.
    pub fn marks(&self, found: Option<&Found>, pattern: &str, peaks: &[Listed]) -> Vec<PeakMark> {
        let found = found.filter(|found| found.pattern == pattern);
        let own = found.and_then(|found| found.solutions.get(self.chosen));
        let explained = |own: &Solution, at: f64| {
            let line = own.lines.iter().find(|line| line.place == at);
            line.is_none_or(|line| line.of.is_some())
        };
        let mark = |peak: &Listed| PeakMark {
            at: peak.peak.at,
            top: peak.peak.base[0] + peak.peak.height,
            used: peak.used && own.is_none_or(|own| explained(own, peak.peak.at)),
            chosen: false,
        };
        peaks.iter().map(mark).collect()
    }

    pub fn show(&mut self, ui: &mut Ui, desk: &mut Desk<'_>, pattern: usize) -> Option<Next> {
        let member = desk.view.snapshot.experiment.patterns.get(pattern)?;
        let phases = member.setup.phases.iter().map(|own| own.name.clone());
        let phases: Vec<String> = phases.collect();
        let name = member.name.clone();
        let mut next = None;
        ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
            if self.ask(ui, desk, &name, &phases) {
                next = Some(Next::Peaks);
            }
            ui.separator();
            next = self.results(ui, desk).or(next.take());
        });
        next
    }

    /// Whether the list of peaks is asked for.
    fn ask(&mut self, ui: &mut Ui, desk: &Desk<'_>, pattern: &str, phases: &[String]) -> bool {
        let colors = desk.colors;
        let peaks = desk.view.snapshot.peaks(pattern);
        let used = peaks.iter().filter(|own| own.used).count();
        let mut to_peaks = false;
        ui.horizontal(|ui| {
            ui.label(format!("{used} peaks of {pattern} in use"));
            to_peaks = ui.button("Show the peaks").clicked();
        });
        if !phases.contains(&self.phase) {
            self.phase = phases.first().cloned().unwrap_or_default();
        }
        ui.horizontal(|ui| {
            caption(ui, colors, "satellites of");
            let list = ComboBox::from_id_salt("phase of the vector").selected_text(&self.phase);
            let list = list.show_ui(ui, |ui| {
                for own in phases {
                    ui.selectable_value(&mut self.phase, own.clone(), own);
                }
            });
            name(ui.ctx(), list.response.id, "phase of the vector");
        });
        ui.checkbox(&mut self.all, "every peak is a satellite")
            .on_hover_text(
                "Also a peak where a phase has a reflection: for the difference of a cold and a \
                 warm pattern",
            );
        ui.horizontal(|ui| {
            caption(ui, colors, "look for");
            ui.radio_value(&mut self.supercell, false, "a vector");
            ui.radio_value(&mut self.supercell, true, "a supercell")
                .on_hover_text(
                    "Whole multiples of the edges whose reflections meet the extra peaks",
                );
        });
        if self.supercell {
            entry(
                ui,
                desk,
                "times up to",
                "4",
                "The longest multiple: one number, or one for each edge, at most 12",
                &mut self.times,
            );
            entry(
                ui,
                desk,
                "cell within",
                "as given",
                "By how much the cell may be off: one number for the edges (Å), two for edges and \
                 angles (degrees), or six. It is refined on the peaks for each multiple",
                &mut self.within,
            );
        } else {
            self.vectors(ui, desk);
        }
        entry(
            ui,
            desk,
            "extra peaks",
            "24",
            "How many of the first peaks that no phase explains are used",
            &mut self.lines,
        );
        entry(
            ui,
            desk,
            "left over",
            "a fifth",
            "How many of them may belong to something else",
            &mut self.impurities,
        );
        entry(
            ui,
            desk,
            "minutes",
            "5",
            "Then the search ends with what it has; 0 for no limit",
            &mut self.minutes,
        );
        ui.horizontal(|ui| {
            let ready = desk.view.running().is_none() && used > 0 && !phases.is_empty();
            let start = ui.add_enabled(
                ready,
                Button::new(match self.supercell {
                    true => "Look for the supercell",
                    false => "Look for the vector",
                }),
            );
            if start.clicked() {
                match self.read(pattern) {
                    Ok(waves) => {
                        self.refused = None;
                        let base = desk.view.now();
                        let action = Action::Waves(Box::new(waves));
                        desk.session.send(action, base, Subject::Window);
                    }
                    Err(reason) => self.refused = Some(reason),
                }
            }
            let text = match (phases.is_empty(), used) {
                (true, _) => "Needs a phase with its cell.",
                (_, 0) => "Find the peaks first.",
                _ => "The model stays as it is.",
            };
            ui.label(colored(text, colors.muted));
        });
        if let Some(reason) = &self.refused {
            ui.label(colored(format!("⚠ {reason}"), colors.critical));
        }
        to_peaks
    }

    /// Which vectors are tried.
    fn vectors(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let colors = desk.colors;
        ui.horizontal(|ui| {
            caption(ui, colors, "look among");
            let list = ComboBox::from_id_salt("kinds of vectors").selected_text(kinds(self.upto));
            let list = list.show_ui(ui, |ui| {
                for own in Kind::ALL {
                    ui.selectable_value(&mut self.upto, own, kinds(own));
                }
            });
            let about = "Of the Brillouin zone of the phase; the special ones come first";
            let response = list.response.on_hover_text(about);
            name(ui.ctx(), response.id, "kinds of vectors");
        });
        ui.checkbox(&mut self.commensurate, "only fractions up to eighths");
        ui.horizontal(|ui| {
            caption(ui, colors, "vectors");
            let list = ComboBox::from_id_salt("count of vectors").selected_text(count(self.two));
            let list = list.show_ui(ui, |ui| {
                for own in [None, Some(false), Some(true)] {
                    ui.selectable_value(&mut self.two, own, count(own));
                }
            });
            name(ui.ctx(), list.response.id, "count of vectors");
        });
        entry(
            ui,
            desk,
            "points from %",
            "not tried",
            "If one, two or three special points together explain at least so many percent of the \
             peaks, the smallest such sets are the answer",
            &mut self.points,
        );
        entry(
            ui,
            desk,
            "orders",
            "1",
            "The highest order of the satellites: 2 for those at 2k as well",
            &mut self.orders,
        );
    }

    fn results(&mut self, ui: &mut Ui, desk: &mut Desk<'_>) -> Option<Next> {
        let colors = desk.colors;
        let mut next = None;
        let view = desk.view;
        let Some(job) = &view.waves else {
            let text = "No propagation vector was looked for yet.";
            ui.label(colored(text, colors.muted));
            return None;
        };
        if self.job != Some(job.id) {
            self.job = Some(job.id);
            self.chosen = 0;
        }
        match &job.end {
            None => {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(format!("{} tried", job.tried));
                });
                if ui.button("Stop looking").clicked() {
                    desk.session.cancel();
                }
            }
            Some(End::Failed(reason)) => {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
            }
            Some(End::Waves { found, cancelled }) => {
                if *cancelled {
                    let text = "⚠ stopped before all was tried";
                    ui.label(colored(text, colors.critical));
                }
                ui.label(format!(
                    "{} peaks at reflections of the phases, {} extra",
                    found.known,
                    found.extra.len()
                ));
                for doubt in found.doubts() {
                    ui.label(colored(format!("⚠ {doubt}"), colors.warning));
                }
                if !found.solutions.is_empty() {
                    self.table(ui, desk, found);
                }
                if let Some(cells) = &found.supercells {
                    self.supercells(ui, desk, found, cells);
                }
                if let Some(own) = found.solutions.get(self.chosen) {
                    next = take(ui, desk, found, own);
                    ui.separator();
                    details(ui, desk, self.chosen, own);
                }
            }
            Some(_) => {}
        }
        next
    }

    fn supercells(&mut self, ui: &mut Ui, desk: &Desk<'_>, found: &Found, cells: &[Supercell]) {
        let heads = [
            ("", "The best first"),
            (
                "F.O.M.",
                "100 over R and the number of reflections: only how far it is ahead of the next \
                 says something",
            ),
            (
                "R",
                "The sum over the peaks of the distance in 1/d to the nearest reflection, as a \
                 part of 1/d",
            ),
            ("peaks", "Explained, of the extra ones"),
            ("lines", "Reflections up to the last peak"),
            ("cell", "Times a, b and c"),
        ];
        TableBuilder::new(ui)
            .id_salt("supercells")
            .striped(true)
            .sense(Sense::click())
            .max_scroll_height(170.0)
            .auto_shrink([false, true])
            .column(Column::exact(26.0))
            .columns(Column::exact(56.0), 2)
            .columns(Column::exact(44.0), 2)
            .column(Column::remainder())
            .header(20.0, |mut header| {
                for (text, about) in heads {
                    header.col(|ui| {
                        let label = ui.label(colored(text, desk.colors.muted));
                        label.on_hover_text(about);
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, cells.len(), |mut row| {
                    let index = row.index();
                    let own = &cells[index];
                    row.set_selected(index == self.chosen);
                    let mut clicked = false;
                    row.col(|ui| {
                        let label = egui::Label::new((index + 1).to_string());
                        let label = ui.add(label.selectable(false).sense(Sense::click()));
                        name(ui.ctx(), label.id, &format!("Supercell {}", index + 1));
                        clicked = label.clicked();
                    });
                    for text in [
                        format!("{:.0}", own.merit),
                        format!("{:.4}", own.misfit),
                        format!("{}/{}", own.explained, found.extra.len()),
                        own.possible.to_string(),
                        multiples(&own.times),
                    ] {
                        row.col(|ui| {
                            ui.add(egui::Label::new(text).truncate().selectable(false));
                        });
                    }
                    if clicked || row.response().clicked() {
                        self.chosen = index;
                    }
                });
            });
        let Some(own) = cells.get(self.chosen) else {
            return;
        };
        ui.add_space(6.0);
        ui.strong(format!(
            "Supercell {}: {}",
            self.chosen + 1,
            multiples(&own.times)
        ));
        let [a, b, c, alpha, beta, gamma] = own.cell;
        ui.label(format!(
            "{a:.4}  {b:.4}  {c:.4} Å  {alpha:.2}  {beta:.2}  {gamma:.2}°"
        ));
        egui::Grid::new("lines of the supercell")
            .striped(true)
            .show(ui, |ui| {
                for text in ["place", "h k l", "difference"] {
                    ui.label(colored(text, desk.colors.muted));
                }
                ui.end_row();
                for (place, near) in found.extra.iter().zip(&own.lines) {
                    let [h, k, l] = near.hkl;
                    for text in [
                        format!("{place:.4}"),
                        format!("{h} {k} {l}"),
                        format!("{:.4}", near.difference),
                    ] {
                        match near.explained {
                            true => ui.label(text),
                            false => ui.label(colored(text, desk.colors.warning)),
                        };
                    }
                    if !near.explained {
                        ui.label(colored("not explained", desk.colors.warning));
                    }
                    ui.end_row();
                }
            });
    }

    fn table(&mut self, ui: &mut Ui, desk: &Desk<'_>, found: &Found) {
        let heads = [
            ("", "The best first"),
            (
                "rank",
                "ln of one over the number of vectors that would do as well by chance: below 3 \
                 the vector is not sure",
            ),
            ("peaks", "Explained, of the extra ones"),
            ("k", "In a*, b* and c*, with the esd of what was refined"),
        ];
        TableBuilder::new(ui)
            .id_salt("vectors")
            .striped(true)
            .sense(Sense::click())
            .max_scroll_height(150.0)
            .auto_shrink([false, true])
            .column(Column::exact(26.0))
            .columns(Column::exact(48.0), 2)
            .column(Column::remainder())
            .header(20.0, |mut header| {
                for (text, about) in heads {
                    header.col(|ui| {
                        let label = ui.label(colored(text, desk.colors.muted));
                        label.on_hover_text(about);
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, found.solutions.len(), |mut row| {
                    let index = row.index();
                    let own = &found.solutions[index];
                    row.set_selected(index == self.chosen);
                    let mut clicked = false;
                    row.col(|ui| {
                        let label = egui::Label::new((index + 1).to_string());
                        let label = ui.add(label.selectable(false).sense(Sense::click()));
                        name(ui.ctx(), label.id, &format!("Vector {}", index + 1));
                        clicked = label.clicked();
                    });
                    for text in [
                        format!("{:.1}", own.rank),
                        format!("{}/{}", own.explained, found.extra.len()),
                        vectors(own),
                    ] {
                        row.col(|ui| {
                            ui.add(egui::Label::new(text).truncate().selectable(false));
                        });
                    }
                    if clicked || row.response().clicked() {
                        self.chosen = index;
                    }
                });
            });
        ui.add_space(6.0);
    }
}

fn entry(ui: &mut Ui, desk: &Desk<'_>, label: &str, hint: &str, about: &str, value: &mut String) {
    ui.horizontal(|ui| {
        caption(ui, desk.colors, label);
        let field = TextEdit::singleline(value).hint_text(hint);
        let field = ui.add(field.desired_width(110.0)).on_hover_text(about);
        name(ui.ctx(), field.id, &format!("vector {label}"));
    });
}

/// What the vectors can be given to.
enum Taker {
    /// A phase whose intensities are extracted: the vectors alone say where satellites are.
    Extracted,
    /// A phase with atoms, which need moments as well.
    Atoms,
}

fn taker(desk: &Desk<'_>, found: &Found) -> Result<Taker, String> {
    let patterns = &desk.view.snapshot.experiment.patterns;
    let member = patterns.iter().find(|own| own.name == found.pattern);
    let phase = member.and_then(|member| {
        let mut phases = member.setup.phases.iter();
        phases.find(|own| own.name == found.phase)
    });
    let (Some(member), Some(phase)) = (member, phase) else {
        return Err("the pattern has this phase no more".into());
    };
    if phase.magnetic.is_some() || phase.modulated.is_some() {
        return Err(format!("{} already has wave vectors", phase.name));
    }
    if phase.intensities.is_some() {
        return Err(format!("{} is a list of intensities", phase.name));
    }
    if phase.lebail {
        return Ok(Taker::Extracted);
    }
    if member.setup.radiation != Radiation::Neutron {
        return Err("moments need a neutron pattern".into());
    }
    match phase.sites().is_empty() {
        true => Err(format!("{} needs its atoms, or a Le Bail fit", phase.name)),
        false => Ok(Taker::Atoms),
    }
}

/// Where to go on, if somewhere else.
fn take(ui: &mut Ui, desk: &mut Desk<'_>, found: &Found, own: &Solution) -> Option<Next> {
    let taker = taker(desk, found);
    let mut next = None;
    ui.horizontal(|ui| {
        let (words, about) = match taker {
            Ok(Taker::Atoms) => (
                match own.waves.len() {
                    1 => "Moments with this vector",
                    _ => "Moments with these vectors",
                },
                "Goes to the magnetic structure of the phase, for its representations",
            ),
            _ => (
                "Give it to the phase",
                "The satellites are marked in the pattern and their intensities extracted",
            ),
        };
        let ready = desk.view.running().is_none() && taker.is_ok();
        let button = ui.add_enabled(ready, Button::new(words));
        let button = button.on_hover_text(about);
        if button.clicked() {
            let waves = own.waves.iter().map(|own| own.k).collect();
            match taker {
                Ok(Taker::Atoms) => {
                    next = Some(Next::Moments(found.phase.clone(), waves));
                }
                _ => {
                    let magnetic = Magnetic {
                        nuclear: true,
                        waves,
                        operations: Vec::new(),
                        moments: Moments::Atoms(Vec::new()),
                    };
                    desk.change(vec![set(&found.phase, Some(magnetic))]);
                }
            }
        }
        let zone = ui.button("Brillouin zone");
        if zone
            .on_hover_text("Where the vector lies in it, in 3D")
            .clicked()
        {
            let waves = own.waves.iter().map(|own| own.k).collect();
            next = Some(Next::Zone(found.phase.clone(), waves));
        }
        if let Err(reason) = taker {
            ui.label(colored(reason, desk.colors.muted));
        }
    });
    next
}

fn details(ui: &mut Ui, desk: &Desk<'_>, index: usize, own: &Solution) {
    let colors = desk.colors;
    ui.strong(format!("Vector {}", index + 1));
    for wave in &own.waves {
        ui.label(format!("k = {}, {}", vector(wave), place(wave)));
    }
    if !own.alike.is_empty() {
        let others: Vec<String> = own.alike.iter().map(written).collect();
        ui.label(format!("the same places: {}", others.join(", ")));
    }
    TableBuilder::new(ui)
        .id_salt("lines of the vector")
        .striped(true)
        .vscroll(false)
        .auto_shrink([false, true])
        .column(Column::exact(80.0))
        .column(Column::exact(130.0))
        .column(Column::remainder())
        .header(20.0, |mut header| {
            for text in ["place", "satellite", "difference"] {
                header.col(|ui| {
                    ui.label(colored(text, colors.muted));
                });
            }
        })
        .body(|body| {
            body.rows(18.0, own.lines.len(), |mut row| {
                let line = &own.lines[row.index()];
                let texts = [
                    format!("{:.4}", line.place),
                    satellite(line, own.waves.len()).unwrap_or_else(|| "–".into()),
                    line.of.map_or("not explained".into(), |own| {
                        format!("{:.4}", own.difference)
                    }),
                ];
                for text in texts {
                    row.col(|ui| {
                        let text = match line.of {
                            Some(_) => egui::RichText::new(text),
                            None => colored(text, colors.warning),
                        };
                        ui.add(egui::Label::new(text).selectable(false));
                    });
                }
            });
        });
}
