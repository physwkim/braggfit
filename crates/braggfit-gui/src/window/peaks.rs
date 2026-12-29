//! The peaks of a pattern, one by one.

use braggfit_engine::Setup;
use braggfit_project::Command;
use braggfit_project::emission::{self, Emission};
use braggfit_project::peaks::{Filter, Listed, PeakEdit, Search, Smoothing, spacings};
use egui::{Align, Button, Layout, TextEdit, Ui};
use egui_extras::{Column, TableBuilder};

use super::Request;
use super::desk::{Desk, caption, colored, name};
use crate::cells::{number, parse_optional, parse_value, value};
use crate::plot::{PeakMark, PeakPick};
use crate::session::Export;

pub struct Peaks {
    significance: String,
    width: String,
    from: String,
    to: String,
    smooth: Option<Filter>,
    points: String,
    others: bool,
    /// More wavelengths, with commas between.
    wavelengths: String,
    refused: Option<String>,
    /// By its place in a pattern, as the numbers change with the list.
    chosen: Option<(String, f64)>,
    /// Whether the table still has to go to it.
    unseen: bool,
}

impl Default for Peaks {
    fn default() -> Self {
        Self {
            significance: number(Search::default().significance),
            width: String::new(),
            from: String::new(),
            to: String::new(),
            smooth: None,
            points: "7".into(),
            others: false,
            wavelengths: String::new(),
            refused: None,
            chosen: None,
            unseen: false,
        }
    }
}

fn esd(of: f64) -> Option<f64> {
    of.is_finite().then_some(of)
}

impl Peaks {
    fn search(&self) -> Result<Search, String> {
        Ok(Search {
            significance: parse_value(&self.significance)?,
            width: parse_optional(&self.width)?,
            from: parse_optional(&self.from)?,
            to: parse_optional(&self.to)?,
            smoothing: self.smoothing()?,
        })
    }

    /// Of the curve that is drawn and of the counts that peaks are looked for in.
    pub fn smoothing(&self) -> Result<Option<Smoothing>, String> {
        let Some(by) = self.smooth else {
            return Ok(None);
        };
        let points = self.points.trim();
        let points = points
            .parse()
            .map_err(|_| "smoothing takes a whole number of points");
        let smoothing = Smoothing {
            by,
            points: points?,
        };
        smoothing.check().map_err(|error| error.to_string())?;
        Ok(Some(smoothing))
    }

    /// The lines whose places the curves show.
    pub fn emissions(&self, setup: &Setup) -> Result<Vec<Emission>, String> {
        if !self.others {
            return Ok(Vec::new());
        }
        let own = self.wavelengths.split(',').map(str::trim);
        let own = own.filter(|own| !own.is_empty()).map(parse_value);
        emission::others(setup, &own.collect::<Result<Vec<f64>, _>>()?)
    }

    fn is_chosen(&self, pattern: &str, own: &Listed) -> bool {
        (self.chosen.as_ref()).is_some_and(|(of, at)| of == pattern && *at == own.peak.at)
    }

    /// What the curves mark.
    pub fn marks(&self, pattern: &str, peaks: &[Listed]) -> Vec<PeakMark> {
        let mark = |own: &Listed| PeakMark {
            at: own.peak.at,
            top: own.peak.base[0] + own.peak.height,
            used: own.used,
            chosen: self.is_chosen(pattern, own),
        };
        peaks.iter().map(mark).collect()
    }

    /// What a click in the curves asks for.
    pub fn picked(&mut self, pattern: &str, peaks: &[Listed], pick: PeakPick) -> Option<Command> {
        let edit = match pick {
            PeakPick::Add(at) => PeakEdit::Add { places: vec![at] },
            PeakPick::Remove(index) => PeakEdit::Remove {
                peaks: vec![index + 1],
            },
            PeakPick::Choose(index) => {
                self.chosen = (peaks.get(index)).map(|own| (pattern.to_owned(), own.peak.at));
                self.unseen = true;
                return None;
            }
        };
        let pattern = pattern.to_owned();
        Some(Command::EditPeaks { pattern, edit })
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        pattern: usize,
        requests: &mut Vec<Request>,
    ) {
        let colors = desk.colors;
        let snapshot = &desk.view.snapshot;
        let Some(member) = snapshot.experiment.patterns.get(pattern) else {
            return;
        };
        let pattern = member.name.clone();
        let peaks = snapshot.peaks(&pattern).to_vec();
        let unit = braggfit_mcp::view::Axis::of(&member.setup).title();
        for (label, hint, about, value) in [
            (
                "stands out by",
                "5",
                "Standard deviations. Fewer find weaker peaks, and more false ones",
                &mut self.significance,
            ),
            (
                "width",
                "from the data",
                "Full width at half maximum, about",
                &mut self.width,
            ),
        ] {
            ui.horizontal(|ui| {
                caption(ui, colors, label);
                let field = TextEdit::singleline(value).hint_text(hint);
                let field = ui.add(field.desired_width(110.0)).on_hover_text(about);
                name(ui.ctx(), field.id, &format!("peak {label}"));
            });
        }
        ui.horizontal(|ui| {
            caption(ui, colors, "range");
            for (label, hint, value) in [
                ("search from", "start", &mut self.from),
                ("search to", "end", &mut self.to),
            ] {
                let field = TextEdit::singleline(value).hint_text(hint);
                let field = ui.add(field.desired_width(70.0));
                name(ui.ctx(), field.id, label);
            }
            ui.label(colored(unit, colors.muted));
        });
        ui.horizontal(|ui| {
            caption(ui, colors, "smoothing");
            let about = "Of the curve shown and of the counts that peaks are looked for in. \
                         They are fitted to the measured ones, and so is the model";
            for (word, by) in [
                ("None", None),
                ("Polynomial", Some(Filter::Polynomial)),
                ("Fourier", Some(Filter::Fourier)),
            ] {
                ui.selectable_value(&mut self.smooth, by, word)
                    .on_hover_text(about);
            }
            let about = match self.smooth {
                None => return,
                Some(Filter::Polynomial) => {
                    "How many points a parabola is fitted to, an odd number"
                }
                Some(Filter::Fourier) => "The shortest period that is left",
            };
            let field = TextEdit::singleline(&mut self.points).desired_width(40.0);
            let field = ui.add(field).on_hover_text(about);
            name(ui.ctx(), field.id, "smoothing points");
            ui.label(colored("points", colors.muted));
        });
        if let Err(reason) = self.smoothing() {
            ui.label(colored(format!("⚠ {reason}"), colors.critical));
        }
        ui.horizontal(|ui| {
            caption(ui, colors, "other lines");
            let about = "Where the planes of the place under the pointer, or of the chosen peak, \
                         reflect Kα2, Kβ and W Lα of the tube. A weak peak there is not of the \
                         sample";
            let toggle = ui.checkbox(&mut self.others, "").on_hover_text(about);
            name(ui.ctx(), toggle.id, "Show other lines");
            if self.others {
                let field = TextEdit::singleline(&mut self.wavelengths).hint_text("more, in Å");
                let field = ui.add(field.desired_width(110.0));
                let field = field.on_hover_text("Such as half of the wavelength: 0.7703, 0.5135");
                name(ui.ctx(), field.id, "more wavelengths");
            }
        });
        if let Err(reason) = self.emissions(&member.setup) {
            ui.label(colored(format!("⚠ {reason}"), colors.critical));
        }
        ui.horizontal(|ui| {
            let find = ui.button("Find the peaks");
            let about = "Peaks outside of the range stay as they are";
            if find.on_hover_text(about).clicked() {
                match self.search() {
                    Ok(search) => {
                        self.refused = None;
                        let pattern = pattern.clone();
                        desk.change(vec![Command::FindPeaks { pattern, search }]);
                    }
                    Err(reason) => self.refused = Some(reason),
                }
            }
            let edit = |edit| {
                let pattern = pattern.clone();
                desk.change(vec![Command::EditPeaks { pattern, edit }]);
            };
            let some = !peaks.is_empty();
            let fit = ui.add_enabled(some, Button::new("Fit them again"));
            if fit
                .on_hover_text("Also those whose place was typed")
                .clicked()
            {
                edit(PeakEdit::Fit);
            }
            if ui.add_enabled(some, Button::new("Clear")).clicked() {
                edit(PeakEdit::Clear);
            }
            if ui.add_enabled(some, Button::new("Export…")).clicked() {
                let pattern = pattern.clone();
                requests.push(Request::Files(super::Purpose::Export(Export::Peaks {
                    pattern,
                })));
            }
        });
        if let Some(reason) = &self.refused {
            ui.label(colored(format!("⚠ {reason}"), colors.critical));
        }
        ui.separator();
        if peaks.is_empty() {
            ui.label(colored("No peaks yet.", colors.muted));
            return;
        }
        let used = peaks.iter().filter(|own| own.used).count();
        ui.label(format!("{} peaks, {used} used", peaks.len()));
        let chosen = peaks.iter().position(|own| self.is_chosen(&pattern, own));
        if let Some(index) = chosen {
            let (own, n) = (&peaks[index], index + 1);
            ui.horizontal(|ui| {
                let about = "How far a cell may place its reflection from it";
                ui.label(format!("Peak {n} within ±")).on_hover_text(about);
                let shown = digits(
                    own.tolerance(braggfit_mcp::view::Axis::of(&member.setup)),
                    3,
                );
                let key = format!("error of {n} of {pattern}");
                let label = format!("Error of peak {n}");
                desk.edit(ui, &key, &label, &shown, 74.0, |text| {
                    Ok(vec![Command::EditPeaks {
                        pattern: pattern.clone(),
                        edit: PeakEdit::Within {
                            peaks: vec![n],
                            within: parse_optional(text)?,
                        },
                    }])
                });
                let from = match own.within {
                    Some(_) => "typed; nothing for that of the fit",
                    None => "from the fit",
                };
                ui.label(colored(from, colors.muted));
            });
        }
        let spacings = spacings(snapshot, &pattern);
        self.table(ui, desk, &pattern, &peaks, &spacings);
    }

    fn table(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        pattern: &str,
        peaks: &[Listed],
        spacings: &[Option<f64>],
    ) {
        let colors = desk.colors;
        let mut change = None;
        let chosen = peaks.iter().position(|own| self.is_chosen(pattern, own));
        let mut table = TableBuilder::new(ui)
            .id_salt("peaks")
            .striped(true)
            .sense(egui::Sense::click())
            .auto_shrink(false)
            .cell_layout(Layout::left_to_right(Align::Center))
            .column(Column::exact(22.0))
            .column(Column::exact(26.0))
            .column(Column::exact(82.0))
            .columns(Column::exact(58.0), 3)
            .column(Column::remainder().clip(true))
            .column(Column::exact(24.0));
        if let Some(row) = chosen.filter(|_| std::mem::take(&mut self.unseen)) {
            table = table.scroll_to_row(row, Some(Align::Center));
        }
        let heads = [
            ("", "Whether the cell has to explain it"),
            ("", ""),
            ("place", "The top of the first emission line"),
            ("esd", ""),
            ("d Å", "With the shifts that the model has now taken off"),
            ("width", "Full width at half maximum"),
            ("height", "Above the background"),
            ("", ""),
        ];
        table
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
                body.rows(22.0, peaks.len(), |mut row| {
                    let index = row.index();
                    let (own, n) = (&peaks[index], index + 1);
                    let peak = &own.peak;
                    row.set_selected(chosen == Some(index));
                    row.col(|ui| {
                        let mut used = own.used;
                        let toggle = ui.checkbox(&mut used, "");
                        name(ui.ctx(), toggle.id, &format!("Use peak {n}"));
                        if toggle.changed() {
                            let peaks = vec![n];
                            change = Some(PeakEdit::Use { peaks, used });
                        }
                    });
                    row.col(|ui| {
                        ui.label(colored(n.to_string(), colors.muted));
                    });
                    row.col(|ui| {
                        let shown = value(peak.at, esd(peak.at_esd));
                        // A place that was refused stays with its peak when the numbers change.
                        let key = format!("peak at {} of {pattern}", peak.at);
                        let label = format!("Place of peak {n}");
                        desk.edit(ui, &key, &label, &shown, 74.0, |text| {
                            let (peak, at) = (n, parse_value(text)?);
                            Ok(vec![Command::EditPeaks {
                                pattern: pattern.to_owned(),
                                edit: PeakEdit::Place { peak, at },
                            }])
                        });
                    });
                    let texts = [
                        match own.by_hand {
                            true => "typed".into(),
                            false => esd(peak.at_esd).map_or("–".into(), |esd| digits(esd, 2)),
                        },
                        spacings[index].map_or("–".into(), |d| format!("{d:.4}")),
                        digits(peak.fwhm, 4),
                        digits(peak.height, 4),
                    ];
                    for text in texts {
                        row.col(|ui| {
                            let text = match own.used {
                                true => egui::RichText::new(text),
                                false => colored(text, colors.muted),
                            };
                            ui.add(egui::Label::new(text).truncate().selectable(false));
                        });
                    }
                    row.col(|ui| {
                        let remove = ui.small_button("×");
                        name(ui.ctx(), remove.id, &format!("Remove peak {n}"));
                        if remove.clicked() {
                            change = Some(PeakEdit::Remove { peaks: vec![n] });
                        }
                    });
                    if row.response().clicked() {
                        self.chosen = Some((pattern.to_owned(), peak.at));
                    }
                });
            });
        if let Some(edit) = change {
            let pattern = pattern.to_owned();
            desk.change(vec![Command::EditPeaks { pattern, edit }]);
        }
    }
}

/// With `count` digits that tell something, zeros among them, or all those before the point.
fn digits(value: f64, count: i32) -> String {
    let before = value.abs().max(1.0e-9).log10().floor() as i32 + 1;
    format!("{value:.*}", (count - before).max(0) as usize)
}
