//! The form for a new refinement.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use egui::{Button, ComboBox, Grid, ScrollArea, Ui};
use hrpd_engine::{Weighting, bin_width_of, check_bins};
use hrpd_io::Loaded;
use hrpd_project::create::{
    Beam, Data, Geometry, Instrument, Monochromator, New, Polarization, Resolution, Sampling,
    Structure, Told, Widths, look, read_structure,
};
use hrpd_project::emission;
use hrpd_project::instrument::{Given, Second};

use super::Purpose;
use super::desk::{colored, name};
use super::instrument::{Source, briefly, without};
use crate::cells::{number, parse_optional};
use crate::files;
use crate::plot::Colors;

/// Why a field has a word instead of a number.
const UNKNOWN: &str = "not known";
const FROM_FILE: &str = "from the data file";
const FROM_STEP: &str = "the step of the data";
const FROM_INSTRUMENT: &str = "from the file of the instrument";

#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Polarized {
    #[default]
    Unknown,
    Fraction,
    Monochromator,
    Corrected,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Points {
    #[default]
    Unknown,
    Point,
    Bins,
}

#[derive(Default)]
struct Fields {
    name: String,
    radiation: Option<Beam>,
    geometry: Option<Geometry>,
    polarized: Polarized,
    polarization: String,
    /// 2θ and the mosaic share.
    monochromator: [String; 2],
    points: Points,
    bin_width: String,
    axial: [String; 2],
    radius: String,
    capillary: String,
    zero: Option<f64>,
    widths: Option<Widths>,
    resolution: Option<Resolution>,
}

impl Fields {
    fn of(instrument: Instrument) -> Self {
        let text = |value: Option<f64>| value.map(|value| value.to_string()).unwrap_or_default();
        let (polarized, polarization) = match instrument.polarization {
            None => (Polarized::Unknown, None),
            Some(Polarization::Fraction(p)) => (Polarized::Fraction, Some(p)),
            Some(Polarization::Monochromator(_)) => (Polarized::Monochromator, None),
            Some(Polarization::Applied(_)) => (Polarized::Corrected, None),
        };
        let crystal = match instrument.polarization {
            Some(Polarization::Monochromator(own)) => [Some(own.monochromator), Some(own.mosaic)],
            _ => [None; 2],
        };
        let (points, width) = match instrument.sampling {
            None => (Points::Unknown, None),
            Some(Sampling::Point) => (Points::Point, None),
            Some(Sampling::Bins { bin_width }) => (Points::Bins, Some(bin_width)),
        };
        let axial = |index: usize| text(instrument.axial.map(|both| both[index]));
        Self {
            radiation: instrument.radiation,
            geometry: instrument.geometry,
            polarized,
            polarization: text(polarization),
            monochromator: crystal.map(text),
            points,
            bin_width: text(width),
            axial: [axial(0), axial(1)],
            radius: text(instrument.radius_mm),
            capillary: text(instrument.capillary_radius_mm),
            name: instrument.name,
            zero: instrument.zero,
            widths: instrument.widths,
            resolution: instrument.resolution,
        }
    }

    /// Whether the bin width is that of the data, or waits for it.
    fn takes_step(&self, step: Option<&String>) -> bool {
        let own = &self.bin_width;
        self.points == Points::Bins && (own.trim().is_empty() || Some(own) == step)
    }

    fn width_of(told: &Told) -> Option<String> {
        match told.sampling {
            Some(Sampling::Bins { bin_width }) => Some(bin_width.to_string()),
            _ => None,
        }
    }

    /// Takes back what the files said in `before`, and gives what is still unknown from `now`.
    fn told(&mut self, before: &Told, now: &Told) {
        if self.radiation.is_some() && self.radiation == before.radiation {
            self.radiation = None;
        }
        self.radiation = self.radiation.or(now.radiation);
        if before.polarization.is_some() && self.polarized == Polarized::Corrected {
            self.polarized = Polarized::Unknown;
        }
        if now.polarization.is_some() && self.polarized == Polarized::Unknown {
            self.polarized = Polarized::Corrected;
        }
        let width = Self::width_of;
        if self.points == Points::Bins && width(before).is_some_and(|own| own == self.bin_width) {
            self.points = Points::Unknown;
            self.bin_width.clear();
        }
        if let (Points::Unknown, Some(width)) = (self.points, width(now)) {
            self.points = Points::Bins;
            self.bin_width = width;
        }
    }

    fn read(&self) -> Result<Instrument, String> {
        let number = |label: &str, text: &str| {
            parse_optional(text).map_err(|reason| format!("{label}: {reason}"))
        };
        let axial = match (
            number("S/L", &self.axial[0])?,
            number("H/L", &self.axial[1])?,
        ) {
            (Some(s), Some(h)) => Some([s, h]),
            (None, None) => None,
            _ => return Err("Axial divergence: give both S/L and H/L, or neither".into()),
        };
        let is_xray = matches!(self.radiation, None | Some(Beam::Xray));
        Ok(Instrument {
            name: self.name.trim().to_owned(),
            radiation: self.radiation,
            geometry: self.geometry,
            polarization: match self.polarized {
                Polarized::Corrected => Some(Polarization::CORRECTED),
                Polarized::Fraction => {
                    number("Polarization", &self.polarization)?.map(Polarization::Fraction)
                }
                Polarized::Monochromator => {
                    let [angle, mosaic] = &self.monochromator;
                    let mosaic = number("Mosaic share", mosaic)?;
                    let crystal = number("Monochromator", angle)?.map(|angle| Monochromator {
                        monochromator: angle,
                        mosaic: mosaic.unwrap_or(Monochromator::whole()),
                    });
                    if let Some(own) = crystal {
                        own.fraction()?;
                    }
                    crystal.map(Polarization::Monochromator)
                }
                Polarized::Unknown => None,
            }
            .filter(|_| is_xray),
            sampling: match self.points {
                Points::Unknown => None,
                Points::Point => Some(Sampling::Point),
                Points::Bins => {
                    let width = number("Bin width", &self.bin_width)?;
                    width.map(|bin_width| Sampling::Bins { bin_width })
                }
            },
            axial,
            radius_mm: number("Detector radius", &self.radius)?,
            capillary_radius_mm: number("Capillary radius", &self.capillary)?,
            zero: self.zero,
            widths: self.widths,
            resolution: self.resolution.clone(),
        })
    }
}

/// Å: the pairs of atoms grow with the cube of the distance.
const LONG: f64 = 50.0;

#[derive(Default)]
pub struct Form {
    /// For the answers to its questions for files.
    pub alive: Arc<()>,
    /// With the angles, which are empty for G(r) and for a file that was not read.
    patterns: Vec<(PathBuf, Result<Data, String>, Vec<f64>)>,
    /// Of the files with more than one.
    frame: String,
    step_of_data: Option<String>,
    /// What the files say of the experiment, which fills only what is empty.
    told: Told,
    structures: Vec<(PathBuf, Result<(), String>)>,
    /// The files of instruments that were kept.
    kept: Vec<PathBuf>,
    fields: Fields,
    /// Of another program.
    source: Option<Source>,
    /// The wavelength in its file.
    proposed: Option<f64>,
    wavelength: String,
    /// Wavelength and relative intensity.
    second: Option<[String; 2]>,
    mu: String,
    /// Of the files of G(r).
    qmax: String,
    /// The first and the last distance of them.
    distances: [String; 2],
    weighting: Option<Weighting>,
    pub reason: Option<String>,
    pub sent: bool,
}

/// What the person wants of the window.
pub enum Wanted {
    Files(Purpose),
    Create(Box<New>),
    Close,
}

/// Where the window keeps instruments, in the folder of its settings.
pub fn instruments(home: &Path) -> PathBuf {
    home.join("instruments")
}

impl Form {
    pub fn new(home: Option<&Path>) -> Self {
        let mut form = Self::default();
        form.look_for_kept(home);
        form
    }

    fn look_for_kept(&mut self, home: Option<&Path>) {
        let entries = home.and_then(|home| std::fs::read_dir(instruments(home)).ok());
        let paths = entries.into_iter().flatten().flatten().map(|e| e.path());
        self.kept = (paths.filter(|p| p.extension().is_some_and(|e| e == "json"))).collect();
        self.kept.sort();
    }

    pub fn add_patterns(&mut self, paths: Vec<PathBuf>) {
        for path in paths {
            if self.patterns.iter().all(|(own, ..)| *own != path) {
                let data = look(&path);
                let has_angles = data.as_ref().is_ok_and(|own| !own.is_pairs);
                let read = has_angles.then(|| Loaded::read(&path, Some(1)).ok());
                let angles = read.flatten().map(|read| read.pattern.two_theta);
                self.patterns.push((path, data, angles.unwrap_or_default()));
            }
        }
        if self.frame.is_empty() {
            self.frame = "1".into();
        }
        self.listen();
    }

    /// Fills in what the files say, after a change of them.
    fn listen(&mut self) {
        let files = self.patterns.iter();
        let told = files.map(|(_, data, _)| data.as_ref().map(|own| own.told).unwrap_or_default());
        let before = std::mem::replace(&mut self.told, Told::by_all(told));
        let text = |told: &Told| told.wavelength.map(|value| value.to_string());
        if text(&before).is_some_and(|own| own == self.wavelength) {
            self.wavelength.clear();
        }
        if let (true, Some(own)) = (self.wavelength.trim().is_empty(), text(&self.told)) {
            self.wavelength = own;
        }
        let step = self.step();
        let step_before = std::mem::replace(&mut self.step_of_data, step);
        // What a file says of its bins goes before the step.
        let is_step = self.fields.takes_step(step_before.as_ref());
        if is_step && before.sampling.is_none() {
            self.fields.points = Points::Unknown;
            self.fields.bin_width.clear();
        }
        self.fields.told(&before, &self.told);
        if is_step && self.fields.points == Points::Unknown {
            self.fields.points = Points::Bins;
            self.fields.bin_width = self.step_of_data.clone().unwrap_or_default();
        }
        let text = |told: &Told| told.qmax.map(|value| value.to_string());
        if text(&before).is_some_and(|own| own == self.qmax) {
            self.qmax.clear();
        }
        if let (true, Some(own)) = (self.qmax.trim().is_empty(), text(&self.told)) {
            self.qmax = own;
        }
    }

    /// The width that fits all of the data.
    fn step(&self) -> Option<String> {
        let widths = self.patterns.iter().filter_map(|own| bin_width_of(&own.2));
        widths.reduce(f64::min).map(|width| width.to_string())
    }

    /// What the engine says of the bin width: a refusal, or a remark.
    fn bins(&self) -> Result<Option<String>, String> {
        let width = match self.fields.points {
            Points::Bins => parse_optional(&self.fields.bin_width).ok().flatten(),
            Points::Unknown | Points::Point => None,
        };
        let Some(width) = width else {
            return Ok(None);
        };
        let mut remark = None;
        let files = self.patterns.iter().filter(|own| !own.2.is_empty());
        let several = files.clone().count() > 1;
        for (path, _, angles) in files {
            let whose = |text: String| match path.file_name() {
                Some(file) if several => format!("{}: {text}", file.to_string_lossy()),
                _ => text,
            };
            let said = check_bins(angles, width, "°").map_err(|error| whose(error.to_string()))?;
            remark = remark.or(said.map(whose));
        }
        Ok(remark)
    }

    /// The files that are G(r), or those that are not.
    fn data(&self, pairs: bool) -> Vec<PathBuf> {
        let is = |data: &Result<Data, String>| data.as_ref().is_ok_and(|own| own.is_pairs);
        let files = self
            .patterns
            .iter()
            .filter(|(_, data, _)| is(data) == pairs);
        files.map(|(path, ..)| path.clone()).collect()
    }

    fn is_pairs(&self) -> bool {
        !self.patterns.is_empty() && self.data(false).is_empty()
    }

    fn distances(&self) -> Result<[Option<f64>; 2], String> {
        let [from, to] = &self.distances;
        let read = [("First distance", from), ("Last distance", to)].map(|(label, text)| {
            parse_optional(text).map_err(|reason| format!("{label}: {reason}"))
        });
        let [from, to] = read;
        Ok([from?, to?])
    }

    /// The most in one file.
    fn frames(&self) -> usize {
        let read = self
            .patterns
            .iter()
            .filter_map(|(_, data, _)| data.as_ref().ok());
        read.map(|data| data.frames).max().unwrap_or(1)
    }

    pub fn add_structures(&mut self, paths: Vec<PathBuf>) {
        for path in paths {
            if self.structures.iter().all(|(own, _)| *own != path) {
                let read = read_structure("phase", &path).map(drop);
                self.structures
                    .push((path, read.map_err(|error| error.to_string())));
            }
        }
    }

    pub fn open_instrument(&mut self, path: &Path) {
        self.reason = None;
        self.source = Source::of(path);
        if self.source.is_some() {
            self.read_source();
            return;
        }
        match Instrument::read(path) {
            Ok(instrument) => self.take(Given {
                instrument,
                ..Given::default()
            }),
            Err(reason) => self.reason = Some(briefly(path, &reason)),
        }
    }

    fn read_source(&mut self) {
        if let Some(given) = self.source.as_mut().and_then(Source::read_for_angles) {
            self.take(given);
        }
    }

    fn take(&mut self, given: Given) {
        self.fields = Fields::of(given.instrument);
        self.fields.told(&Told::default(), &self.told);
        let before = std::mem::replace(&mut self.proposed, given.wavelength);
        if before.is_some_and(|own| own.to_string() == self.wavelength) {
            self.wavelength.clear();
        }
        if let (true, Some(own)) = (self.wavelength.trim().is_empty(), given.wavelength) {
            self.wavelength = own.to_string();
        }
        let is_own = (given.wavelength).is_some_and(|own| own.to_string() == self.wavelength);
        let second = given.second.filter(|_| is_own);
        self.second = second.map(|own| [own.wavelength, own.ratio].map(|v| v.to_string()));
    }

    pub fn keep_instrument(&mut self, path: PathBuf, home: Option<&Path>) {
        let kept = self.fields.read().and_then(|mut instrument| {
            let path = files::as_instrument(path)?;
            if instrument.name.is_empty() {
                let stem = path.file_stem().unwrap_or_default();
                instrument.name = stem.to_string_lossy().into_owned();
            }
            std::fs::write(&path, instrument.text())
                .map_err(|error| format!("{}: {error}", path.display()))?;
            Ok(instrument.name)
        });
        match kept {
            Ok(name) => {
                self.fields.name = name;
                self.reason = None;
            }
            Err(reason) => self.reason = Some(reason),
        }
        self.look_for_kept(home);
    }

    fn read(&self) -> Result<New, String> {
        let number = |label: &str, text: &str| {
            parse_optional(text).map_err(|reason| format!("{label}: {reason}"))
        };
        let structures = self.structures.iter().map(|(path, _)| Structure {
            path: path.clone(),
            name: None,
        });
        if self.is_pairs() {
            return Ok(New {
                pairs: self.data(true),
                structures: structures.collect(),
                instrument: Instrument {
                    radiation: self.fields.radiation,
                    ..Instrument::default()
                },
                qmax: number("Qmax", &self.qmax)?,
                distances: self.distances()?,
                ..New::default()
            });
        }
        let frame = match self.frames() {
            1 => None,
            _ => Some(
                self.frame
                    .trim()
                    .parse()
                    .map_err(|_| "Frame: give its number, from 1")?,
            ),
        };
        Ok(New {
            patterns: self.data(false),
            pairs: self.data(true),
            frame,
            structures: structures.collect(),
            instrument: self.fields.read()?,
            wavelength: number("Wavelength", &self.wavelength)?,
            second: match &self.second {
                None => None,
                Some([wavelength, ratio]) => match (
                    number("Second line", wavelength)?,
                    number("Ratio of the lines", ratio)?,
                ) {
                    (Some(wavelength), Some(ratio)) => Some(Second { wavelength, ratio }),
                    _ => return Err("Second line: give its wavelength and ratio".into()),
                },
            },
            weighting: self.weighting.filter(|_| self.has_no_sigma()),
            mu_per_cm: number("Absorption", &self.mu)?,
            qmax: number("Qmax", &self.qmax)?,
            distances: self.distances()?,
        })
    }

    fn has_no_sigma(&self) -> bool {
        let mut read = self
            .patterns
            .iter()
            .filter_map(|(_, data, _)| data.as_ref().ok());
        read.any(|data| !data.has_sigma && !data.is_pairs)
    }

    pub fn show(
        &mut self,
        ctx: &egui::Context,
        colors: &Colors,
        last_wavelength: Option<f64>,
    ) -> Option<Wanted> {
        let mut wanted = None;
        let room = (ctx.content_rect().height() - 170.0).max(120.0);
        let modal = egui::Modal::new(egui::Id::unique("new")).show(ctx, |ui| {
            ui.set_width(600.0);
            ui.heading("New refinement");
            ui.add_space(4.0);
            ScrollArea::vertical().max_height(room).show(ui, |ui| {
                Grid::new("new form")
                    .num_columns(2)
                    .min_col_width(130.0)
                    .spacing([10.0, 7.0])
                    .show(ui, |ui| {
                        self.files(ui, colors, &mut wanted);
                        if !self.data(true).is_empty() {
                            self.qmax(ui, colors);
                        }
                        if self.is_pairs() {
                            self.radiation(ui, colors);
                        } else {
                            self.wavelength(ui, colors, last_wavelength);
                            self.second(ui, colors);
                            self.instrument(ui, colors, &mut wanted);
                        }
                    });
            });
            ui.separator();
            let new = self.read();
            let mut needed = match &new {
                Ok(new) => new.needed(),
                Err(_) => Vec::new(),
            };
            if self.weighting.is_none() && self.has_no_sigma() {
                needed.push("weights");
            }
            let source = self.source.as_ref().filter(|_| !self.is_pairs());
            if source.is_some_and(Source::waits) {
                needed.push("Res");
            }
            let unread = source.and_then(|own| own.reason.clone());
            let is_read = unread.is_none();
            let bins = self.bins();
            let trouble = match (&new, &bins) {
                (Err(reason), _) | (Ok(_), Err(reason)) => Some(reason.clone()),
                (Ok(_), Ok(_)) => unread.or_else(|| self.reason.clone()),
            };
            if let Some(reason) = trouble {
                refusal(ui, &format!("⚠ {reason}"), colors);
            }
            if let Ok(Some(remark)) = &bins {
                wrapped(ui, &format!("⚠ {remark}"), colors.notice);
            }
            if !needed.is_empty() {
                let text = format!("Missing: {}", needed.join(", "));
                ui.label(colored(text, colors.critical));
            }
            ui.horizontal(|ui| {
                let ready = !self.sent && needed.is_empty() && is_read && bins.is_ok();
                if let (true, Ok(new)) = (
                    ui.add_enabled(ready && new.is_ok(), Button::new("Create"))
                        .clicked(),
                    new,
                ) {
                    self.sent = true;
                    self.reason = None;
                    wanted = Some(Wanted::Create(Box::new(new)));
                }
                if ui.button("Do not create").clicked() {
                    wanted = Some(Wanted::Close);
                }
                ui.label(colored(
                    if self.is_pairs() {
                        "Starts with only the scale refined"
                    } else {
                        "Starts with only the scale and the background refined"
                    },
                    colors.muted,
                ));
            });
        });
        match wanted {
            None if super::left(&modal) => Some(Wanted::Close),
            wanted => wanted,
        }
    }

    fn files(&mut self, ui: &mut Ui, colors: &Colors, wanted: &mut Option<Wanted>) {
        let short = |path: &Path| {
            let name = path.file_name().unwrap_or_default();
            name.to_string_lossy().into_owned()
        };
        ui.label("Data");
        ui.vertical(|ui| {
            let mut gone = None;
            for (index, (path, data, _)) in self.patterns.iter().enumerate() {
                ui.horizontal(|ui| {
                    ui.label(short(path))
                        .on_hover_text(path.display().to_string());
                    match data {
                        Ok(data) => {
                            let sigma = if data.has_sigma {
                                "with σ"
                            } else {
                                "without σ"
                            };
                            let (what, unit) = if data.is_pairs {
                                ("G(r), ", " Å")
                            } else {
                                ("", "°")
                            };
                            let text = format!(
                                "{what}{} points, {:.2}–{:.2}{unit}, {sigma}",
                                data.points, data.from, data.to
                            );
                            ui.label(colored(text, colors.muted));
                        }
                        Err(_) => {
                            ui.label(colored("⚠ not read", colors.critical));
                        }
                    }
                    let button = ui.small_button("Remove");
                    name(ui.ctx(), button.id, &format!("Remove {}", short(path)));
                    if button.clicked() {
                        gone = Some(index);
                    }
                });
                if let Err(reason) = data {
                    refusal(ui, without(path, reason), colors);
                }
            }
            if let Some(index) = gone {
                drop(self.patterns.remove(index));
                self.listen();
            }
            let frames = self.frames();
            if frames > 1 {
                ui.horizontal(|ui| {
                    ui.label("Frame");
                    field(ui, "Frame of the data files", "", &mut self.frame);
                    let text = format!("of {frames}; Series refines the others one by one");
                    ui.label(colored(text, colors.muted));
                });
            }
            ui.horizontal(|ui| {
                if ui.button("Choose data files…").clicked() {
                    *wanted = Some(Wanted::Files(Purpose::NewData));
                }
                if self.patterns.len() > 1 {
                    let text = "Refined together. For one by one, open one and use Series.";
                    ui.label(colored(text, colors.muted));
                }
                if self.patterns.is_empty() {
                    let text = "without any only to simulate data";
                    ui.label(colored(text, colors.muted));
                }
            });
        });
        ui.end_row();

        if self.has_no_sigma() {
            ui.label("Weights");
            let words = |weighting| match weighting {
                Some(Weighting::Sqrt) => "σ = √I, for raw counts",
                Some(Weighting::Unit) => "the same for every point",
                Some(Weighting::Likelihood) => "likelihood of raw counts",
                _ => "not chosen",
            };
            ui.horizontal(|ui| {
                let combo = ComboBox::from_id_salt("weights").width(190.0);
                let response = combo
                    .selected_text(words(self.weighting))
                    .show_ui(ui, |ui| {
                        for choice in [Weighting::Sqrt, Weighting::Unit, Weighting::Likelihood] {
                            ui.selectable_value(
                                &mut self.weighting,
                                Some(choice),
                                words(Some(choice)),
                            );
                        }
                    });
                name(ui.ctx(), response.response.id, "weights");
                if self.weighting.is_none() {
                    ui.label(colored("the data have no σ", colors.critical));
                }
            });
            ui.end_row();
        }

        ui.label("Structures");
        ui.vertical(|ui| {
            let mut gone = None;
            for (index, (path, read)) in self.structures.iter().enumerate() {
                ui.horizontal(|ui| {
                    ui.label(short(path))
                        .on_hover_text(path.display().to_string());
                    if read.is_err() {
                        ui.label(colored("⚠ not read", colors.critical));
                    }
                    let button = ui.small_button("Remove");
                    name(ui.ctx(), button.id, &format!("Remove {}", short(path)));
                    if button.clicked() {
                        gone = Some(index);
                    }
                });
                if let Err(reason) = read {
                    refusal(ui, without(path, reason), colors);
                }
            }
            if let Some(index) = gone {
                drop(self.structures.remove(index));
            }
            ui.horizontal(|ui| {
                let choose = ui.button("Choose CIF files…");
                if choose.on_hover_text(super::STRUCTURES_ARE).clicked() {
                    *wanted = Some(Wanted::Files(Purpose::NewStructures));
                }
                if self.structures.is_empty() && !self.is_pairs() {
                    ui.label(colored("none yet is possible too", colors.muted));
                }
            });
        });
        ui.end_row();
    }

    fn qmax(&mut self, ui: &mut Ui, colors: &Colors) {
        ui.label("Qmax of G(r) (1/Å)")
            .on_hover_text("Where the measurement in Q was cut off");
        ui.horizontal(|ui| {
            field(ui, "Qmax", UNKNOWN, &mut self.qmax);
            let own = self.told.qmax.map(|value| value.to_string());
            if own.is_some_and(|own| own == self.qmax) {
                ui.label(colored(FROM_FILE, colors.muted));
            } else if self.qmax.trim().is_empty() {
                let text = format!("{UNKNOWN}: no ripples of the cut-off are calculated");
                ui.label(colored(text, colors.notice));
            }
        });
        ui.end_row();

        let read = self
            .patterns
            .iter()
            .filter_map(|(_, data, _)| data.as_ref().ok());
        let ends = read.filter(|own| own.is_pairs).map(|own| own.to);
        let end = ends.reduce(f64::max).unwrap_or_default();
        let last = self.distances().ok().and_then(|[_, last]| last);
        ui.label("Distances (Å)");
        ui.horizontal(|ui| {
            let [from, to] = &mut self.distances;
            field(ui, "First distance", "from", from);
            field(ui, "Last distance", "to", to);
            if last.map_or(end, |last| last.min(end)) > LONG {
                let text = "many pairs of atoms: every step of a fit will be slow";
                ui.label(colored(text, colors.notice));
            }
        });
        ui.end_row();
    }

    fn radiation(&mut self, ui: &mut Ui, colors: &Colors) {
        let fields = &mut self.fields;
        ui.label("Radiation");
        ui.horizontal(|ui| {
            ui.radio_value(&mut fields.radiation, Some(Beam::Xray), "X-rays");
            ui.radio_value(&mut fields.radiation, Some(Beam::Neutron), "Neutrons");
            ui.radio_value(&mut fields.radiation, Some(Beam::Electron), "Electrons");
            if fields.radiation.is_none() {
                ui.label(colored(UNKNOWN, colors.critical));
            }
            if self.told.radiation.is_some() && self.told.radiation == fields.radiation {
                ui.label(colored(FROM_FILE, colors.muted));
            }
        });
        ui.end_row();
    }

    fn wavelength(&mut self, ui: &mut Ui, colors: &Colors, last: Option<f64>) {
        ui.label("Wavelength (Å)");
        ui.horizontal(|ui| {
            field(ui, "Wavelength", UNKNOWN, &mut self.wavelength);
            let mut tube = None;
            let xray = matches!(self.fields.radiation, None | Some(Beam::Xray));
            if xray {
                let combo = ComboBox::from_id_salt("tube").width(110.0);
                let shown = combo.selected_text("X-ray tube").show_ui(ui, |ui| {
                    for element in emission::tubes() {
                        ui.selectable_value(
                            &mut tube,
                            Some(element),
                            format!("{element} Kα1 + Kα2"),
                        );
                    }
                });
                name(ui.ctx(), shown.response.id, "X-ray tube");
            }
            let lines = tube.and_then(|tube| emission::tube(tube).ok());
            if let Some((first, Second { wavelength, ratio })) = lines {
                self.wavelength = first.to_string();
                self.second = Some([wavelength, ratio].map(|value| value.to_string()));
                self.fields.radiation = Some(Beam::Xray);
            }
            match last {
                Some(last) if self.wavelength.trim().is_empty() => {
                    if ui.button(format!("Use {last} of last time")).clicked() {
                        self.wavelength = last.to_string();
                    }
                }
                _ => {
                    let own = self.told.wavelength.map(|value| value.to_string());
                    let proposed = self.proposed.map(|value| value.to_string());
                    let is = |own: Option<String>| own.is_some_and(|own| own == self.wavelength);
                    let text = if is(own) {
                        FROM_FILE
                    } else if is(proposed) {
                        FROM_INSTRUMENT
                    } else if self.wavelength.trim().is_empty() {
                        "not in a file of 2θ and intensity"
                    } else {
                        ""
                    };
                    ui.label(colored(text, colors.muted));
                }
            }
        });
        ui.end_row();
    }

    fn second(&mut self, ui: &mut Ui, colors: &Colors) {
        let Some([wavelength, ratio]) = &mut self.second else {
            return;
        };
        ui.label("Second line (Å)");
        let mut gone = false;
        ui.horizontal(|ui| {
            field(ui, "Second line", UNKNOWN, wavelength);
            ui.label("ratio")
                .on_hover_text("Its intensity over that of the first line");
            field(ui, "Ratio of the lines", UNKNOWN, ratio);
            gone = remove(ui, "Remove the second line");
            if (self.proposed).is_some_and(|own| own.to_string() == self.wavelength) {
                ui.label(colored(FROM_INSTRUMENT, colors.muted));
            }
        });
        ui.end_row();
        if gone {
            self.second = None;
        }
    }

    /// What only a file gives: nobody types a set of widths here.
    fn starts(&mut self, ui: &mut Ui, colors: &Colors) {
        let fields = &mut self.fields;
        if let Some(own) = &fields.resolution {
            ui.label("Resolution file");
            let file = own.file.file_name().unwrap_or_default().to_string_lossy();
            let mut gone = false;
            ui.horizontal(|ui| {
                ui.label(file).on_hover_text(own.file.display().to_string());
                gone = remove(ui, "Remove the resolution file");
                ui.label(colored("its widths are added to those below", colors.muted));
            });
            ui.end_row();
            if gone {
                fields.resolution = None;
                fields.widths = None;
            }
        }
        if let Some(own) = &fields.widths {
            ui.label("Starting widths")
                .on_hover_text("U V W: Gaussian variance (deg²); X Y: Lorentzian FWHM (deg)");
            let all = [
                ("U", own.u),
                ("V", own.v),
                ("W", own.w),
                ("X", own.x),
                ("Y", own.y),
            ];
            let all = all.map(|(name, value)| format!("{name} {}", number(value)));
            let mut gone = false;
            ui.horizontal(|ui| {
                ui.label(all.join("   "));
                gone = remove(ui, "Remove the starting widths");
            });
            ui.end_row();
            if gone {
                fields.widths = None;
            }
        }
        if let Some(own) = fields.zero {
            ui.label("Zero (°)");
            let mut gone = false;
            ui.horizontal(|ui| {
                ui.label(number(own));
                gone = remove(ui, "Remove the zero");
            });
            ui.end_row();
            if gone {
                fields.zero = None;
            }
        }
    }

    fn instrument(&mut self, ui: &mut Ui, colors: &Colors, wanted: &mut Option<Wanted>) {
        ui.strong("Instrument");
        ui.horizontal(|ui| {
            let mut chosen = None;
            let some = !self.kept.is_empty();
            ui.add_enabled_ui(some, |ui| {
                let text = if some {
                    "Choose a saved one"
                } else {
                    "None saved yet"
                };
                ui.menu_button(text, |ui| {
                    for path in &self.kept {
                        let stem = path.file_stem().unwrap_or_default().to_string_lossy();
                        if ui.button(stem).clicked() {
                            chosen = Some(path.clone());
                        }
                    }
                });
            });
            if let Some(path) = chosen {
                self.open_instrument(&path);
            }
            let open = ui.button("From file…");
            let open = open.on_hover_text(
                "A saved one, or that of GSAS-II (.instprm), GSAS (.prm, .ins) or FullProf (.irf)",
            );
            if open.clicked() {
                *wanted = Some(Wanted::Files(Purpose::Instrument));
            }
            let save = ui.button("Save instrument…");
            if save
                .on_hover_text("Keeps these values under a name; what is not known stays empty")
                .clicked()
            {
                let name = self.fields.name.trim().to_owned();
                *wanted = Some(Wanted::Files(Purpose::KeepInstrument { name }));
            }
        });
        ui.end_row();

        let mut gone = false;
        if let Some(source) = &mut self.source {
            ui.label("Its file");
            ui.vertical(|ui| {
                let file = source.path.file_name().unwrap_or_default();
                ui.horizontal(|ui| {
                    ui.label(file.to_string_lossy())
                        .on_hover_text(source.path.display().to_string());
                    gone = remove(ui, "Remove the file of the instrument");
                });
                for note in &source.notes {
                    ui.add(egui::Label::new(colored(format!("• {note}"), colors.muted)).wrap());
                }
            });
            ui.end_row();
            if source.rows(ui, colors) {
                self.read_source();
            }
        }
        if gone {
            (self.source, self.proposed) = (None, None);
        }

        let without = |what: &'static str| {
            let missing = Instrument {
                geometry: self.fields.geometry,
                ..Instrument::default()
            };
            let missing = missing.missing().into_iter().find(|own| own.what == what);
            missing.and_then(|own| own.without).unwrap_or(what)
        };
        let notes = [
            without("geometry"),
            without("axial divergence"),
            without("detector radius"),
        ];
        let told = self.told;
        let from_file = |ui: &mut Ui, is: bool| {
            if is {
                ui.label(colored(FROM_FILE, colors.muted));
            }
        };
        let fields = &mut self.fields;

        ui.label("Name");
        field(ui, "Instrument name", "", &mut fields.name);
        ui.end_row();

        self.radiation(ui, colors);
        let fields = &mut self.fields;
        if matches!(fields.radiation, None | Some(Beam::Xray)) {
            ui.label("Polarization")
                .on_hover_text("p of the factor p + (1 - p)cos²2θ");
            ui.horizontal(|ui| {
                ui.radio_value(&mut fields.polarized, Polarized::Fraction, "Fraction");
                if fields.polarized == Polarized::Fraction {
                    field(ui, "Polarized fraction", UNKNOWN, &mut fields.polarization);
                }
                ui.radio_value(
                    &mut fields.polarized,
                    Polarized::Monochromator,
                    "Monochromator",
                )
                .on_hover_text("A crystal in the beam of an unpolarized tube");
                if fields.polarized == Polarized::Monochromator {
                    let [angle, mosaic] = &mut fields.monochromator;
                    ui.label("2θ");
                    field(ui, "Monochromator 2θ (°)", "degrees", angle);
                    ui.label("mosaic");
                    field(ui, "Mosaic share", "share, 1", mosaic);
                }
                let text = "Data are corrected";
                ui.radio_value(&mut fields.polarized, Polarized::Corrected, text);
                if fields.polarized == Polarized::Unknown {
                    ui.label(colored(UNKNOWN, colors.critical));
                }
                let own = fields.polarized == Polarized::Corrected;
                from_file(ui, own && told.polarization.is_some());
            });
            ui.end_row();
        }

        ui.label("Sampling: one point is");
        ui.horizontal(|ui| {
            let text = "the intensity at its 2θ";
            ui.radio_value(&mut fields.points, Points::Point, text)
                .on_hover_text("As in a step scan");
            let bins = ui
                .radio_value(&mut fields.points, Points::Bins, "the mean of a bin")
                .on_hover_text("As from a position-sensitive detector");
            if let (true, true, Some(step)) = (
                bins.clicked(),
                fields.bin_width.trim().is_empty(),
                &self.step_of_data,
            ) {
                fields.bin_width.clone_from(step);
            }
            match fields.points {
                Points::Bins => {
                    field(ui, "Bin width (°)", "width (°)", &mut fields.bin_width);
                    let own = Fields::width_of(&told);
                    let is_told = own.is_some_and(|own| own == fields.bin_width);
                    from_file(ui, is_told);
                    if !is_told && self.step_of_data.as_ref() == Some(&fields.bin_width) {
                        ui.label(colored(FROM_STEP, colors.muted));
                    }
                }
                Points::Unknown if !self.patterns.is_empty() => {
                    ui.label(colored(UNKNOWN, colors.critical));
                }
                Points::Point | Points::Unknown => {}
            }
        });
        ui.end_row();

        ui.label("Geometry");
        ui.horizontal(|ui| {
            ui.radio_value(&mut fields.geometry, Some(Geometry::Capillary), "Capillary");
            ui.radio_value(&mut fields.geometry, Some(Geometry::Plate), "Flat plate");
            if fields.geometry.is_none() {
                ui.label(colored(format!("{UNKNOWN}: {}", notes[0]), colors.notice));
            }
        });
        ui.end_row();

        ui.label("Axial divergence");
        ui.horizontal(|ui| {
            let [s, h] = &mut fields.axial;
            field(ui, "S/L", "S/L", s);
            field(ui, "H/L", "H/L", h);
            if s.trim().is_empty() && h.trim().is_empty() {
                ui.label(colored(format!("{UNKNOWN}: {}", notes[1]), colors.notice));
            }
        });
        ui.end_row();

        ui.label("Detector radius (mm)");
        ui.horizontal(|ui| {
            field(ui, "Detector radius", UNKNOWN, &mut fields.radius);
            if fields.radius.trim().is_empty() {
                ui.label(colored(notes[2], colors.notice));
            }
        });
        ui.end_row();

        if fields.geometry == Some(Geometry::Capillary) {
            ui.label("Capillary radius (mm)");
            field(ui, "Capillary radius", UNKNOWN, &mut fields.capillary);
            ui.end_row();
        }

        self.starts(ui, colors);
        if self.fields.geometry.is_some() {
            ui.label("Absorption µ (1/cm)")
                .on_hover_text("Of the packed powder; it belongs to the specimen");
            ui.horizontal(|ui| {
                field(ui, "Absorption", UNKNOWN, &mut self.mu);
                if self.mu.trim().is_empty() {
                    ui.label(colored("not corrected", colors.notice));
                }
            });
            ui.end_row();
        }
    }
}

/// Whether it was clicked.
fn remove(ui: &mut Ui, label: &str) -> bool {
    let button = ui.small_button("Remove");
    name(ui.ctx(), button.id, label);
    button.clicked()
}

fn field(ui: &mut Ui, label: &str, hint: &str, text: &mut String) {
    let width = if label == "Instrument name" {
        240.0
    } else {
        90.0
    };
    let edit = egui::TextEdit::singleline(text).hint_text(hint);
    let response = ui.add(edit.desired_width(width));
    name(ui.ctx(), response.id, label);
}

fn refusal(ui: &mut Ui, reason: &str, colors: &Colors) {
    wrapped(ui, reason, colors.critical);
}

/// One may hold a path, which is longer than the window is wide.
fn wrapped(ui: &mut Ui, text: &str, color: egui::Color32) {
    ui.scope(|ui| {
        ui.set_max_width(480.0);
        ui.add(egui::Label::new(colored(text, color)).wrap());
    });
}
