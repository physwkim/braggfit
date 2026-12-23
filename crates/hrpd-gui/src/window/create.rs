//! The form for a new refinement.

use std::path::{Path, PathBuf};

use egui::{Button, ComboBox, Grid, ScrollArea, Ui};
use hrpd_engine::Weighting;
use hrpd_project::create::{
    Beam, Data, Geometry, Instrument, New, Polarization, Sampling, Structure, Told, look,
};

use super::Purpose;
use super::desk::{colored, name};
use crate::cells::parse_optional;
use crate::files;
use crate::plot::Colors;

/// Why a field has a word instead of a number.
const UNKNOWN: &str = "not known";
const FROM_FILE: &str = "from the data file";

#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Polarized {
    #[default]
    Unknown,
    Fraction,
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
    points: Points,
    bin_width: String,
    axial: [String; 2],
    radius: String,
    capillary: String,
}

impl Fields {
    fn of(instrument: Instrument) -> Self {
        let text = |value: Option<f64>| value.map(|value| value.to_string()).unwrap_or_default();
        let (polarized, polarization) = match instrument.polarization {
            None => (Polarized::Unknown, None),
            Some(Polarization::Fraction(p)) => (Polarized::Fraction, Some(p)),
            Some(Polarization::Applied(_)) => (Polarized::Corrected, None),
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
            points,
            bin_width: text(width),
            axial: [axial(0), axial(1)],
            radius: text(instrument.radius_mm),
            capillary: text(instrument.capillary_radius_mm),
            name: instrument.name,
        }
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
        let is_xray = self.radiation != Some(Beam::Neutron);
        Ok(Instrument {
            name: self.name.trim().to_owned(),
            radiation: self.radiation,
            geometry: self.geometry,
            polarization: match self.polarized {
                Polarized::Corrected => Some(Polarization::CORRECTED),
                Polarized::Fraction => {
                    number("Polarization", &self.polarization)?.map(Polarization::Fraction)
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
        })
    }
}

#[derive(Default)]
pub struct Form {
    patterns: Vec<(PathBuf, Result<Data, String>)>,
    /// Of the files with more than one.
    frame: String,
    /// What the files say of the experiment, which fills only what is empty.
    told: Told,
    structures: Vec<PathBuf>,
    /// The files of instruments that were kept.
    kept: Vec<PathBuf>,
    fields: Fields,
    wavelength: String,
    mu: String,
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
            if self.patterns.iter().all(|(own, _)| *own != path) {
                let data = look(&path);
                self.patterns.push((path, data));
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
        let told = files.map(|(_, data)| data.as_ref().map(|own| own.told).unwrap_or_default());
        let before = std::mem::replace(&mut self.told, Told::by_all(told));
        let text = |told: &Told| told.wavelength.map(|value| value.to_string());
        if text(&before).is_some_and(|own| own == self.wavelength) {
            self.wavelength.clear();
        }
        if let (true, Some(own)) = (self.wavelength.trim().is_empty(), text(&self.told)) {
            self.wavelength = own;
        }
        self.fields.told(&before, &self.told);
    }

    /// The most in one file.
    fn frames(&self) -> usize {
        let read = self
            .patterns
            .iter()
            .filter_map(|(_, data)| data.as_ref().ok());
        read.map(|data| data.frames).max().unwrap_or(1)
    }

    pub fn add_structures(&mut self, paths: Vec<PathBuf>) {
        for path in paths {
            if !self.structures.contains(&path) {
                self.structures.push(path);
            }
        }
    }

    pub fn open_instrument(&mut self, path: &Path) {
        match Instrument::read(path) {
            Ok(instrument) => {
                self.fields = Fields::of(instrument);
                self.fields.told(&Told::default(), &self.told);
                self.reason = None;
            }
            Err(reason) => self.reason = Some(reason),
        }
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
        let structures = self.structures.iter().map(|path| Structure {
            path: path.clone(),
            name: None,
        });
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
            patterns: self.patterns.iter().map(|(path, _)| path.clone()).collect(),
            frame,
            structures: structures.collect(),
            instrument: self.fields.read()?,
            wavelength: number("Wavelength", &self.wavelength)?,
            weighting: self.weighting.filter(|_| self.has_no_sigma()),
            mu_per_cm: number("Absorption", &self.mu)?,
        })
    }

    fn has_no_sigma(&self) -> bool {
        let mut read = self
            .patterns
            .iter()
            .filter_map(|(_, data)| data.as_ref().ok());
        read.any(|data| !data.has_sigma)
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
                        self.wavelength(ui, colors, last_wavelength);
                        self.instrument(ui, colors, &mut wanted);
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
            let trouble = match &new {
                Err(reason) => Some(reason.clone()),
                Ok(_) => self.reason.clone(),
            };
            if let Some(reason) = trouble {
                refusal(ui, &format!("⚠ {reason}"), colors);
            }
            if !needed.is_empty() {
                let text = format!("Missing: {}", needed.join(", "));
                ui.label(colored(text, colors.critical));
            }
            ui.horizontal(|ui| {
                let ready = !self.sent && needed.is_empty();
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
                    "Starts with only the scale and the background refined",
                    colors.muted,
                ));
            });
        });
        match wanted {
            None if modal.should_close() => Some(Wanted::Close),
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
            for (index, (path, data)) in self.patterns.iter().enumerate() {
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
                            let text = format!(
                                "{} points, {:.2}–{:.2}°, {sigma}",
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
                    let place = format!("{}: ", path.display());
                    let reason = reason.strip_prefix(&place).unwrap_or(reason);
                    refusal(ui, reason, colors);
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
            for (index, path) in self.structures.iter().enumerate() {
                ui.horizontal(|ui| {
                    ui.label(short(path))
                        .on_hover_text(path.display().to_string());
                    let button = ui.small_button("Remove");
                    name(ui.ctx(), button.id, &format!("Remove {}", short(path)));
                    if button.clicked() {
                        gone = Some(index);
                    }
                });
            }
            if let Some(index) = gone {
                self.structures.remove(index);
            }
            if ui.button("Choose CIF files…").clicked() {
                *wanted = Some(Wanted::Files(Purpose::NewStructures));
            }
        });
        ui.end_row();
    }

    fn wavelength(&mut self, ui: &mut Ui, colors: &Colors, last: Option<f64>) {
        ui.label("Wavelength (Å)");
        ui.horizontal(|ui| {
            field(ui, "Wavelength", UNKNOWN, &mut self.wavelength);
            match last {
                Some(last) if self.wavelength.trim().is_empty() => {
                    if ui.button(format!("Use {last} of last time")).clicked() {
                        self.wavelength = last.to_string();
                    }
                }
                _ => {
                    let own = self.told.wavelength.map(|value| value.to_string());
                    let text = match own.is_some_and(|own| own == self.wavelength) {
                        true => FROM_FILE,
                        false => "not in a file of 2θ and intensity",
                    };
                    ui.label(colored(text, colors.muted));
                }
            }
        });
        ui.end_row();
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
            if ui.button("From file…").clicked() {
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

        ui.label("Radiation");
        ui.horizontal(|ui| {
            ui.radio_value(&mut fields.radiation, Some(Beam::Xray), "X-rays");
            ui.radio_value(&mut fields.radiation, Some(Beam::Neutron), "Neutrons");
            if fields.radiation.is_none() {
                ui.label(colored(UNKNOWN, colors.critical));
            }
            from_file(
                ui,
                told.radiation.is_some() && told.radiation == fields.radiation,
            );
        });
        ui.end_row();

        if fields.radiation != Some(Beam::Neutron) {
            ui.label("Polarization")
                .on_hover_text("p of the factor p + (1 - p)cos²2θ");
            ui.horizontal(|ui| {
                ui.radio_value(&mut fields.polarized, Polarized::Fraction, "Fraction");
                if fields.polarized == Polarized::Fraction {
                    field(ui, "Polarized fraction", UNKNOWN, &mut fields.polarization);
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

        ui.label("One point is");
        ui.horizontal(|ui| {
            let text = "the intensity at its 2θ";
            ui.radio_value(&mut fields.points, Points::Point, text)
                .on_hover_text("As in a step scan");
            ui.radio_value(&mut fields.points, Points::Bins, "the mean of a bin")
                .on_hover_text("As from a position-sensitive detector");
            match fields.points {
                Points::Bins => {
                    field(ui, "Bin width (°)", "width (°)", &mut fields.bin_width);
                    let own = Fields::width_of(&told);
                    from_file(ui, own.is_some_and(|own| own == fields.bin_width));
                }
                Points::Point => {}
                Points::Unknown => {
                    ui.label(colored(UNKNOWN, colors.critical));
                }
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

        if fields.geometry.is_some() {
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

/// One may hold a path, which is longer than the window is wide.
fn refusal(ui: &mut Ui, reason: &str, colors: &Colors) {
    ui.scope(|ui| {
        ui.set_max_width(480.0);
        ui.add(egui::Label::new(colored(reason, colors.critical)).wrap());
    });
}
