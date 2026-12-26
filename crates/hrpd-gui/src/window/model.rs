use std::collections::BTreeMap;
use std::sync::Arc;
use std::sync::mpsc::{Receiver, channel};

use egui::{CollapsingHeader, Ui};
use hrpd_engine::{
    Amount, EnergyDispersive, Experiment, Extraction, Flipping, Formula, IntensityFormat, Least,
    Line, ListFile, ListKind, Member, Molecule, Overlap, PairDistribution, Phase, PulseShape,
    Radiation, Sampling, Sheet, Sphere, StackCount, StackLayer, StackSpread, StackTransition,
    Stacked, State, Tie, TimeOfFlight, Weighting,
};
use hrpd_mcp::view::{self, Axis};
use hrpd_project::change::Layout;
use hrpd_project::create::Monochromator;
use hrpd_project::groups::Group;
use hrpd_project::{Command, Snapshot, calibration, mirror};
use serde_json::{Value, json};

use super::atoms::{Atoms, scattering};
use super::desk::{Desk, colored, fact, heading, name};
use super::layers::Stacking;
use super::magnetic::Structures;
use super::modulated::Waves;
use super::{Other, Purpose, Request};
use crate::cells;
use crate::model::{self, Background};

pub struct Model {
    /// Range that new data are cut to.
    pub range: String,
    /// Of a file with more than one, for new data.
    frame: String,
    /// How the file of new data is laid out, if anything is typed: a [`Layout`].
    layout: String,
    loads: Option<Loads>,
    bank: BankForm,
    /// The scattering angle of the detector of the energies to load.
    energies: String,
    pairs: PairsForm,
    list: ListForm,
    pub phase_name: String,
    pub resolution: Resolution,
    pub atoms: Atoms,
    pub magnetic: Structures,
    waves: Waves,
    structures: Now,
    layers: Stacking,
}

type Phases = Result<Vec<view::PhaseNow>, String>;

/// The structures where the parameters have them. Working them out builds the model, so it is done
/// once for a revision and not while a frame waits.
#[derive(Default)]
struct Now {
    of: Option<Arc<Snapshot>>,
    coming: Option<Receiver<Phases>>,
    found: Option<Phases>,
}

impl Now {
    fn follow(&mut self, ctx: &egui::Context, snapshot: &Arc<Snapshot>) {
        let same = |of: &Arc<Snapshot>| Arc::ptr_eq(of, snapshot);
        if !self.of.as_ref().is_some_and(same) {
            let (sender, receiver) = channel();
            let (ctx, snapshot) = (ctx.clone(), Arc::clone(snapshot));
            self.of = Some(Arc::clone(&snapshot));
            self.coming = Some(receiver);
            std::thread::spawn(move || {
                // Nobody waits for it once there is a newer revision.
                let _ = sender.send(view::phases(&snapshot));
                ctx.request_repaint();
            });
        }
        if let Some(found) = self
            .coming
            .as_ref()
            .and_then(|coming| coming.try_recv().ok())
        {
            self.found = Some(found);
            self.coming = None;
        }
    }

    /// Nothing while it is worked out for the first time.
    fn of(&self, pattern: &str, phase: &str) -> Result<Option<&view::PhaseNow>, &str> {
        match &self.found {
            None => Ok(None),
            Some(Err(reason)) => Err(reason),
            Some(Ok(all)) => {
                let mut all = all.iter();
                Ok(all.find(|one| one.pattern == pattern && one.name == phase))
            }
        }
    }
}

pub struct Resolution {
    pub res: String,
    pub bank: String,
}

/// The form that is open for data that are not angles.
#[derive(Clone, Copy, PartialEq)]
enum Loads {
    Times,
    Energies,
    Pairs,
    List,
}

/// The detector bank of the times of flight to load.
struct BankForm {
    two_theta: String,
    dif_c: String,
    bins: String,
    pulse: PulseShape,
}

const PULSES: [(PulseShape, &str); 4] = [
    (PulseShape::BackToBack, "back to back exponentials"),
    (PulseShape::IkedaCarpenter, "Ikeda and Carpenter"),
    (PulseShape::Crossover, "epithermal and thermal"),
    (PulseShape::Symmetric, "none, symmetric peaks"),
];

const MOMENTS: &str = "A phase with waves has its moments among them, under Modulated structures; for a magnetic structure \
                       remove the modulation first";

/// A field that the file cannot be read without, and what is typed in it.
const ANGLE: (&str, &str) = ("angle", "2θ in degrees");
const DIF_C: (&str, &str) = ("difC", "µs/Å");

/// `Oxide 3; Film 0`
fn by_phase(text: &str, label: &str) -> Result<BTreeMap<String, f64>, String> {
    let parts = text
        .split(';')
        .map(str::trim)
        .filter(|part| !part.is_empty());
    let one = |part: &str| {
        let (name, value) = part.rsplit_once(char::is_whitespace)?;
        Some((name.trim().to_owned(), value.parse().ok()?))
    };
    parts
        .map(|part| one(part).ok_or_else(|| format!("{label}: {part}: a phase and a number")))
        .collect()
}

fn needed(text: &str, (label, what): (&str, &str)) -> Result<f64, String> {
    match text.trim() {
        "" => Err(format!("type the {label} first: {what}")),
        own => cells::parse_value(own).map_err(|_| format!("{label}: “{own}” is not a number")),
    }
}

impl BankForm {
    fn read(&self) -> Result<TimeOfFlight, String> {
        let angle = needed(&self.two_theta, ANGLE)?;
        let dif_c = needed(&self.dif_c, DIF_C)?;
        let bins = match self.bins.trim() {
            "" => None,
            text => Some(needed(text, ("bin width Δt/t", ""))?),
        };
        Ok(TimeOfFlight {
            relative_bins: bins,
            ..TimeOfFlight::new(angle, dif_c, self.pulse)
        })
    }

    /// The bank once its file is to be chosen.
    fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>) -> Option<Result<TimeOfFlight, String>> {
        for ((label, hint), text) in [
            (ANGLE, &mut self.two_theta),
            (DIF_C, &mut self.dif_c),
            (("bin width Δt/t", "none: single points"), &mut self.bins),
        ] {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, label);
                let edit = egui::TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(edit.desired_width(150.0));
                name(ui.ctx(), response.id, &format!("{label} of the bank"));
            });
        }
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "pulse");
            let now = PULSES.iter().find(|(pulse, _)| *pulse == self.pulse);
            let combo = egui::ComboBox::from_id_salt("pulse of the bank");
            let combo = combo.selected_text(now.map_or("", |(_, text)| text));
            let response = combo.width(200.0).show_ui(ui, |ui| {
                for (pulse, text) in PULSES {
                    ui.selectable_value(&mut self.pulse, pulse, text);
                }
            });
            name(ui.ctx(), response.response.id, "pulse of the bank");
        });
        let mut chosen = None;
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "");
            if ui.button("Choose the times…").clicked() {
                chosen = Some(self.read());
            }
        });
        chosen
    }
}

/// The detector of the energies in a file once that is to be chosen.
fn energies(
    ui: &mut Ui,
    desk: &Desk<'_>,
    angle: &mut String,
) -> Option<Result<EnergyDispersive, String>> {
    ui.horizontal(|ui| {
        let (label, hint) = ANGLE;
        super::desk::caption(ui, desk.colors, label);
        let edit = egui::TextEdit::singleline(angle).hint_text(hint);
        let response = ui.add(edit.desired_width(150.0));
        name(ui.ctx(), response.id, "angle of the detector");
    });
    let words = "X-rays in keV; the spectrum of the beam and the absorption come afterwards, under \
                 Corrections";
    ui.label(colored(words, desk.colors.muted));
    let mut chosen = None;
    ui.horizontal(|ui| {
        super::desk::caption(ui, desk.colors, "");
        if ui.button("Choose the energies…").clicked() {
            chosen = Some(needed(angle, ANGLE).map(EnergyDispersive::new));
        }
    });
    chosen
}

/// What G(r) in a file needs beside its points, once that is to be chosen.
#[derive(Default)]
struct PairsForm {
    qmax: String,
    within: String,
    molecules: String,
    exponential: bool,
    diameters: String,
    thicknesses: String,
}

impl PairsForm {
    fn read(&self, phases: &[String]) -> Result<PairDistribution, String> {
        let number = |text: &str, what: &str| {
            cells::parse_optional(text).map_err(|error| format!("{what}: {error}"))
        };
        let named = |what: &str, name: &str| {
            (phases.iter().position(|phase| phase == name.trim()))
                .ok_or_else(|| format!("{what}: no phase is named {}", name.trim()))
        };
        let molecule = |own: &str| {
            let (name, atoms) = own
                .rsplit_once(':')
                .ok_or_else(|| format!("molecules: “{own}” is not as urea: all"))?;
            Ok::<_, String>(Molecule {
                phase: named("molecules", name)?,
                atoms: crate::forms::atoms(atoms),
            })
        };
        let molecules = self.molecules.split(';').map(str::trim);
        let molecules = molecules.filter(|own| !own.is_empty()).map(molecule);
        let sphere = |own: &str| {
            let (name, diameter) = own
                .rsplit_once(':')
                .ok_or_else(|| format!("diameters: “{own}” is not as NaCl: 50"))?;
            let phase = named("diameters", name)?;
            let (diameter, degree) = match diameter.split_once(" of degree ") {
                Some((diameter, degree)) => (diameter, Some(degree.trim())),
                None => (diameter, None),
            };
            let diameter = cells::parse_value(diameter.trim())
                .map_err(|error| format!("diameters: {error}"))?;
            let degree = (degree.map(str::parse).transpose())
                .map_err(|_| format!("diameters: “{own}” is not as NaCl: 50 of degree 4"))?;
            Ok::<_, String>(Sphere {
                phase,
                diameter,
                degree,
            })
        };
        let spheres = self.diameters.split(',').map(str::trim);
        let spheres = spheres.filter(|own| !own.is_empty()).map(sphere);
        let sheet = |own: &str| {
            let (name, thickness) = own
                .rsplit_once(':')
                .ok_or_else(|| format!("thicknesses: “{own}” is not as clay: 20"))?;
            Ok::<_, String>(Sheet {
                phase: named("thicknesses", name)?,
                thickness: cells::parse_value(thickness.trim())
                    .map_err(|error| format!("thicknesses: {error}"))?,
            })
        };
        let sheets = self.thicknesses.split(',').map(str::trim);
        let sheets = sheets.filter(|own| !own.is_empty()).map(sheet);
        Ok(PairDistribution {
            qmax: number(&self.qmax, "Qmax")?,
            within: number(&self.within, "near pairs")?.unwrap_or(0.0),
            molecules: molecules.collect::<Result<_, _>>()?,
            exponential: self.exponential,
            spheres: spheres.collect::<Result<_, _>>()?,
            sheets: sheets.collect::<Result<_, _>>()?,
        })
    }

    fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        phases: &[String],
    ) -> Option<Result<PairDistribution, String>> {
        let fields = [
            ("Qmax", &mut self.qmax, "1/Å; empty: as the file states"),
            (
                "near pairs",
                &mut self.within,
                "Å, with widths of their own",
            ),
            (
                "molecules",
                &mut self.molecules,
                "so have their pairs: urea: all or urea: C1 | O1 | N1 -x,-y,z",
            ),
            (
                "diameters",
                &mut self.diameters,
                "Å, of spheres, as NaCl: 50 or NaCl: 50 of degree 4",
            ),
            (
                "thicknesses",
                &mut self.thicknesses,
                "Å, of sheets, as clay: 20",
            ),
        ];
        for (caption, text, hint) in fields {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, caption);
                let edit = egui::TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(edit.desired_width(300.0));
                name(ui.ctx(), response.id, &format!("{caption} of G(r)"));
            });
        }
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "");
            let words = "widths of near pairs times 1 − exp(−s r), not a ratio";
            ui.checkbox(&mut self.exponential, words);
        });
        let words = "G(r) in 1/Å² over r in Å, with the radiation of the pattern; what is empty \
                     is left out";
        ui.label(colored(words, desk.colors.muted));
        let mut chosen = None;
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "");
            if ui.button("Choose the G(r)…").clicked() {
                chosen = Some(self.read(phases));
            }
        });
        chosen
    }
}

const FORMATS: [(IntensityFormat, &str); 6] = [
    (IntensityFormat::Hklf4, "SHELX HKLF 4: F²"),
    (IntensityFormat::Hklf3, "SHELX HKLF 3: F"),
    (IntensityFormat::Hklf5, "SHELX HKLF 5: F², twins"),
    (IntensityFormat::Fullprof, "FullProf reflection file"),
    (IntensityFormat::White, "FullProf, white beam: a λ for each"),
    (IntensityFormat::Columns, "columns h k l F² σ"),
];

const KINDS: [(Option<ListKind>, &str); 3] = [
    (None, "as the file says"),
    (Some(ListKind::Crystal), "crystal"),
    (Some(ListKind::Powder), "powder"),
];

/// How to read the list of intensities to load.
#[derive(Default)]
struct ListForm {
    /// Position in [`FORMATS`].
    format: usize,
    /// Position in [`KINDS`].
    kind: usize,
    phase: Option<String>,
    wavelength: String,
    weakest: String,
    weights: String,
    partial: String,
    twins: String,
    flipping: String,
    half_wavelength: bool,
    domain_scales: bool,
    transmission: bool,
}

impl ListForm {
    fn read(&self, phases: &[String]) -> Result<Other, String> {
        let number = |text: &str, what: &str| {
            cells::parse_optional(text).map_err(|error| format!("{what}: {error}"))
        };
        let matrices = self.twins.split(';').filter(|text| !text.trim().is_empty());
        let matrix = |text: &str| {
            let words = text.split([' ', ',']).filter(|word| !word.is_empty());
            let numbers: Result<Vec<f64>, _> = words.map(cells::parse_value).collect();
            match numbers.ok().as_deref() {
                Some(&[a, b, c, d, e, f, g, h, i]) => Ok([[a, b, c], [d, e, f], [g, h, i]]),
                _ => Err(format!("twins: “{text}” is not nine numbers, row by row")),
            }
        };
        let beam: Vec<&str> = self.flipping.split(';').map(str::trim).collect();
        let flipping = match beam[..] {
            [""] => None,
            [field, ref rest @ ..] => {
                let (angles, shares): (Vec<&str>, Vec<&str>) =
                    (rest.iter()).partition(|text| text.starts_with("angle"));
                let angle = match angles[..] {
                    [] => None,
                    [text] => number(&text["angle".len()..], "flipping ratios")?,
                    _ => return Err("flipping ratios: more than one angle".into()),
                };
                let axes = |field: &str| {
                    let words = field.split([' ', ',']).filter(|word| !word.is_empty());
                    let axes: Result<Vec<f64>, _> = words.map(cells::parse_value).collect();
                    match axes.as_deref() {
                        Ok(&[a, b, c]) => Ok([a, b, c]),
                        _ => Err(format!("flipping ratios: “{field}” is not three numbers")),
                    }
                };
                let share = |place: usize| {
                    let text = shares.get(place).copied().unwrap_or_default();
                    number(text, "flipping ratios").map(|share| share.unwrap_or(1.0))
                };
                Some(Flipping {
                    field: axes(field)?,
                    polarization: share(0)?,
                    flipper: share(1)?,
                    listed_nuclei: false,
                    twin_fields: (shares.iter().skip(2))
                        .map(|field| axes(field))
                        .collect::<Result<_, _>>()?,
                    angle,
                })
            }
            [] => None,
        };
        Ok(Other::List {
            list: Box::new(ListFile {
                phase: self.phase.clone().filter(|name| phases.contains(name)),
                kind: KINDS[self.kind].0,
                twins: matrices.map(matrix).collect::<Result<_, _>>()?,
                half_wavelength: self.half_wavelength,
                domain_scales: self.domain_scales,
                flipping,
                min_over_sigma: match number(&self.weakest, "weakest I/σ") {
                    Ok(least) => least.map(Least::All),
                    Err(_) => Some(Least::ByPhase(by_phase(&self.weakest, "weakest I/σ")?)),
                },
                weights: by_phase(&self.weights, "weights of phases")?,
                partial: number(&self.partial, "partial F")?,
                transmission: self.transmission,
                ..ListFile::new(FORMATS[self.format].0)
            }),
            wavelength: number(&self.wavelength, "wavelength")?,
        })
    }

    /// How to read the list once its file is to be chosen.
    fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        phases: &[String],
    ) -> Option<Result<Other, String>> {
        for (label, chosen, words) in [
            (
                "format",
                &mut self.format,
                &FORMATS.map(|(_, text)| text)[..],
            ),
            ("kind", &mut self.kind, &KINDS.map(|(_, text)| text)),
        ] {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, label);
                let combo = egui::ComboBox::from_id_salt(("list", label));
                let combo = combo.selected_text(words[*chosen]).width(200.0);
                let response = combo.show_ui(ui, |ui| {
                    for (index, text) in words.iter().enumerate() {
                        ui.selectable_value(chosen, index, *text);
                    }
                });
                let label = format!("{label} of the list");
                name(ui.ctx(), response.response.id, &label);
            });
        }
        if phases.len() > 1 {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, "phase");
                let combo = egui::ComboBox::from_id_salt("phase of the list");
                let none = "named in the file";
                let combo = combo.selected_text(self.phase.as_deref().unwrap_or(none));
                let response = combo.width(200.0).show_ui(ui, |ui| {
                    ui.selectable_value(&mut self.phase, None, none);
                    for phase in phases {
                        ui.selectable_value(&mut self.phase, Some(phase.clone()), phase);
                    }
                });
                name(ui.ctx(), response.response.id, "phase of the list");
            });
        }
        for (label, text, hint) in [
            (
                "wavelength (Å)",
                &mut self.wavelength,
                "of the file or as before",
            ),
            (
                "weakest I/σ",
                &mut self.weakest,
                "all, or a number, or by phase: Oxide 3; Film 0",
            ),
            (
                "weights of phases",
                &mut self.weights,
                "1, or by phase: Film 4",
            ),
            ("twins", &mut self.twins, "none, or 9 numbers; 9 numbers"),
            (
                "partial F ×",
                &mut self.partial,
                "not taken; 1 or 10; in flipping ratios all of the nuclei",
            ),
            (
                "flipping ratios",
                &mut self.flipping,
                "no, or field; polarization; flipper; its fields in twins; of a powder: angle 90",
            ),
        ] {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, label);
                let edit = egui::TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(edit.desired_width(200.0));
                name(ui.ctx(), response.id, &format!("{label} of the list"));
            });
        }
        let mut chosen = None;
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "");
            ui.checkbox(&mut self.half_wavelength, "λ/2 in the beam");
        });
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "");
            ui.checkbox(&mut self.domain_scales, "a scale for each domain");
        });
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "");
            let words = "calculated × absorption column (white beam)";
            ui.checkbox(&mut self.transmission, words);
        });
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "");
            if ui.button("Choose the list…").clicked() {
                chosen = Some(self.read(phases));
            }
        });
        chosen
    }
}

/// What is chosen about the model, apart from the values of parameters.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Part {
    Data,
    /// Forms for data that are not angles.
    OtherData,
    Corrections,
    Phases,
    /// What a phase has of its own in place of that of the pattern or of its CIF.
    Own,
    Scattering,
    Magnetic,
    Modulated,
    Restraints,
    Bodies,
    Geometry,
    Background,
    Shape,
}

impl Part {
    /// Not every refinement needs them, so they open from Tools, and are in their step once used.
    pub const TOOLS: [Self; 9] = [
        Self::OtherData,
        Self::Corrections,
        Self::Own,
        Self::Scattering,
        Self::Magnetic,
        Self::Modulated,
        Self::Restraints,
        Self::Bodies,
        Self::Geometry,
    ];

    const fn all_of(step: Group) -> &'static [Self] {
        match step {
            Group::Data => &[Self::Data, Self::OtherData, Self::Corrections],
            Group::Phases => &[
                Self::Phases,
                Self::Own,
                Self::Scattering,
                Self::Magnetic,
                Self::Modulated,
                Self::Restraints,
                Self::Bodies,
            ],
            Group::Scale => &[Self::Background],
            Group::Widths => &[Self::Shape],
            Group::Zero | Group::Cell | Group::Atoms | Group::More => &[],
        }
    }

    pub fn of(step: Group, member: &Member, experiment: &Experiment) -> Vec<Self> {
        let all = Self::all_of(step).iter().copied();
        all.filter(|part| part.used(member, experiment)).collect()
    }

    /// Whether the data or the model have to do with it.
    fn used(self, member: &Member, experiment: &Experiment) -> bool {
        let setup = &member.setup;
        let axis = Axis::of(setup);
        let any = |has: fn(&Phase) -> bool| setup.phases.iter().any(has);
        match self {
            Self::Data | Self::Phases | Self::Background | Self::Shape => true,
            Self::OtherData => axis == Axis::Number,
            Self::Corrections => {
                matches!(axis, Axis::Time | Axis::Energy | Axis::Distance)
                    || !model::corrections(member).is_empty()
            }
            Self::Own => any(|phase| {
                phase.shape.is_some()
                    || phase.own_widths
                    || phase.lebail
                    || phase.intensities.is_some()
                    || phase.particle_um.is_some()
                    || !phase.symmetry().is_empty()
            }),
            Self::Scattering => {
                setup.radiation == Radiation::Neutron
                    || any(|phase| {
                        phase.anomalous.table
                            || !phase.anomalous.sites.is_empty()
                            || !phase.form_factors.is_empty()
                            || !phase.shells.is_empty()
                    })
            }
            Self::Magnetic => setup.radiation == Radiation::Neutron,
            Self::Modulated => any(|phase| phase.modulated.is_some()),
            Self::Restraints => !experiment.restraints.is_empty(),
            Self::Bodies => !experiment.bodies.is_empty(),
            Self::Geometry => false,
        }
    }

    pub const fn title(self) -> &'static str {
        match self {
            Self::Data => "Data and radiation",
            Self::OtherData => "Times, energies and lists",
            Self::Corrections => "Corrections",
            Self::Phases => "Phases",
            Self::Own => "Special settings of a phase",
            Self::Scattering => "Scattering of single atoms",
            Self::Magnetic => "Magnetic structures",
            Self::Modulated => "Modulated structures",
            Self::Restraints => "Restraints",
            Self::Bodies => "Rigid bodies",
            Self::Geometry => "Distances, angles and bond valences",
            Self::Background => "Background",
            Self::Shape => "Peak shape",
        }
    }
}

impl Model {
    pub fn new(render: &egui_wgpu::RenderState) -> Self {
        Self {
            range: String::new(),
            frame: String::new(),
            layout: String::new(),
            loads: None,
            energies: String::new(),
            pairs: PairsForm::default(),
            list: ListForm::default(),
            bank: BankForm {
                two_theta: String::new(),
                dif_c: String::new(),
                bins: String::new(),
                pulse: PulseShape::BackToBack,
            },
            phase_name: "phase2".into(),
            resolution: Resolution {
                res: "1".into(),
                bank: "0".into(),
            },
            atoms: Atoms::default(),
            magnetic: Structures::default(),
            waves: Waves::default(),
            structures: Now::default(),
            layers: Stacking::new(render),
        }
    }
}

impl Model {
    /// The parts of a step, the first without a title. Files that are asked for go to `requests`.
    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        parts: &[Part],
        requests: &mut Vec<Request>,
    ) {
        for (index, part) in parts.iter().enumerate() {
            // These have a title for each phase.
            if index == 0 || matches!(part, Part::Magnetic | Part::Modulated) {
                self.part(ui, desk, member, *part, false, requests);
                continue;
            }
            let header = CollapsingHeader::new(part.title()).default_open(true);
            header.show(ui, |ui| self.part(ui, desk, member, *part, false, requests));
        }
    }

    /// `unfold`s what has a title of its own, for someone who asked for this part.
    pub fn part(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        part: Part,
        unfold: bool,
        requests: &mut Vec<Request>,
    ) {
        let axis = Axis::of(&member.setup);
        let phases = &member.setup.phases;
        let takes_shape = takes_shape(member);
        let none = match (part, axis) {
            (Part::Shape, Axis::Time) if !takes_shape => {
                "that of the pulse, under Corrections of the step Data. Others go with the pulse \
                 symmetric"
            }
            (Part::Shape, Axis::Number) => {
                "none: the reflections of a list have an intensity and no width"
            }
            (Part::Shape, Axis::Distance) => "that of the pairs: qdamp to delta2 above",
            (Part::Background, Axis::Number | Axis::Distance) => "none",
            (Part::OtherData, Axis::Distance) => "the G(r) in use is replaced in the step Data",
            (Part::OtherData, Axis::Time) => "the times in use are replaced in the step Data",
            (Part::OtherData, Axis::Energy) => "the energies in use are replaced in the step Data",
            _ => "",
        };
        if !none.is_empty() {
            ui.label(colored(none, desk.colors.muted));
            if (part, axis) == (Part::Shape, Axis::Time) {
                self.resolution(ui, desk, member, requests);
            }
            return;
        }
        match part {
            Part::Data => self.data(ui, desk, member, requests),
            Part::OtherData => self.other_data(ui, desk, member, requests),
            Part::Shape => {
                self.shape(ui, desk, member, None);
                if axis == Axis::Energy {
                    return;
                }
                self.resolution(ui, desk, member, requests);
            }
            Part::Background => self.background(ui, desk, member, requests),
            Part::Corrections => self.corrections(ui, desk, member),
            Part::Phases => self.phases(ui, desk, member, requests),
            Part::Own => self.own(ui, desk, member, requests),
            Part::Scattering => scattering_of(ui, desk, member),
            Part::Magnetic => {
                let neutrons = member.setup.radiation == Radiation::Neutron;
                if !neutrons {
                    let words = "moments for neutrons only: the radiation is in the step Data";
                    ui.label(colored(words, desk.colors.muted));
                }
                for phase in phases {
                    if !neutrons || phase.modulated.is_some() {
                        self.magnetic.displacements(ui, desk, phase, requests);
                    }
                    match phase.modulated {
                        _ if !neutrons => {}
                        None => self.magnetic.show(ui, desk, phase, unfold, requests),
                        Some(_) => drop(ui.label(colored(MOMENTS, desk.colors.muted))),
                    }
                }
            }
            Part::Modulated => {
                for phase in phases {
                    if phase.magnetic.is_some() {
                        let words =
                            format!("{} has a magnetic structure: remove that first", phase.name);
                        ui.label(colored(words, desk.colors.muted));
                        continue;
                    }
                    let table = self.magnetic.table.as_ref();
                    (self.waves).show(ui, desk, (member, phase), unfold, table, requests);
                }
            }
            Part::Restraints => {
                let snapshot = Arc::clone(&desk.view.snapshot);
                restraints(ui, desk, &snapshot.experiment);
            }
            Part::Bodies => self.atoms.bodies(ui, desk, requests),
            Part::Geometry => self.atoms.geometry(ui, desk, requests),
        }
    }

    fn loading(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        let setup = &member.setup;
        let axis = Axis::of(setup);
        let mut load = None;
        // In the place of a list comes another list or the data of a detector.
        let hint = match axis {
            Axis::Angle => Some("all, or 10 to 120"),
            Axis::Time => Some("all, or 5000 to 20000"),
            Axis::Energy => Some("all, or 20 to 80"),
            Axis::Distance => Some("all, or 1.5 to 20"),
            Axis::Number => None,
        };
        if let Some(hint) = hint {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, "");
                if ui.button("Load data…").clicked() {
                    load = Some(Ok(None));
                }
                self.range(ui, hint);
                if axis == Axis::Angle {
                    let edit = egui::TextEdit::singleline(&mut self.frame);
                    let response = ui.add(edit.hint_text("frame").desired_width(50.0));
                    let about = "Which pattern of an NXazint1d file with more than one, from 1";
                    let response = response.on_hover_text(about);
                    name(ui.ctx(), response.id, "frame of new data");
                }
            });
            self.read_as(ui, desk);
        }
        if let Some(other) = load {
            self.load(member, other, requests);
        }
    }

    fn read_as(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, "read as");
            let edit = egui::TextEdit::singleline(&mut self.layout);
            let hint = "what it shows, or fullprof:14,2";
            let response = ui.add(edit.hint_text(hint).desired_width(210.0));
            let about = format!(
                "How the file is laid out, where it does not show it: {}. INS is FullProf's number \
                 of the format, 14 for the banks of times, intensities and σ of ISIS",
                Layout::FORMS
            );
            let response = response.on_hover_text(about);
            name(ui.ctx(), response.id, "layout of new data");
        });
    }

    fn range(&mut self, ui: &mut Ui, hint: &str) {
        let edit = egui::TextEdit::singleline(&mut self.range);
        let response = ui.add(edit.hint_text(hint).desired_width(150.0));
        name(ui.ctx(), response.id, "range of new data");
    }

    fn other_data(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        let setup = &member.setup;
        for forms in [
            &[
                (Loads::Times, "Load times of flight…"),
                (Loads::Energies, "Load energies…"),
            ][..],
            &[
                (Loads::List, "Load a list of intensities…"),
                (Loads::Pairs, "Load G(r)…"),
            ],
        ] {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, "");
                for (form, text) in forms {
                    let mut open = self.loads == Some(*form);
                    if ui.toggle_value(&mut open, *text).clicked() {
                        self.loads = open.then_some(*form);
                    }
                }
            });
        }
        let hint = match self.loads {
            Some(Loads::Times) => Some("all, or 5000 to 20000"),
            Some(Loads::Energies) => Some("all, or 20 to 80"),
            Some(Loads::Pairs) => Some("all, or 1.5 to 20"),
            Some(Loads::List) | None => None,
        };
        if let Some(hint) = hint {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, "range");
                self.range(ui, hint);
            });
            self.read_as(ui, desk);
        }
        let phases: Vec<_> = setup.phases.iter().map(|p| p.name.clone()).collect();
        let chosen = match self.loads {
            Some(Loads::Times) => {
                let bank = self.bank.show(ui, desk);
                bank.map(|bank| bank.map(|bank| Other::Times(Box::new(bank))))
            }
            Some(Loads::Energies) => {
                let detector = energies(ui, desk, &mut self.energies);
                detector.map(|detector| detector.map(Other::Energies))
            }
            Some(Loads::Pairs) => {
                let pairs = self.pairs.show(ui, desk, &phases);
                pairs.map(|pairs| pairs.map(|own| Other::Pairs(Box::new(own))))
            }
            Some(Loads::List) => self.list.show(ui, desk, &phases),
            None => None,
        };
        if let Some(other) = chosen {
            self.load(member, other.map(Some), requests);
        }
    }

    fn load(
        &self,
        member: &Member,
        other: Result<Option<Other>, String>,
        requests: &mut Vec<Request>,
    ) {
        let axis = Axis::of(&member.setup);
        let wanted = other.and_then(|other| {
            // It is loaded whole, and with a list in use no range can be typed.
            let whole = axis == Axis::Number || matches!(other, Some(Other::List { .. }));
            let range = if whole { "" } else { &self.range };
            let frame = match self.frame.trim() {
                "" => None,
                _ if axis != Axis::Angle || other.is_some() => None,
                text => Some(
                    text.parse()
                        .map_err(|_| format!("frame: {text} is no number"))?,
                ),
            };
            let layout = match self.layout.trim() {
                "" => None,
                _ if whole => None,
                text => Some(text.parse::<Layout>()?),
            };
            Ok((other, (frame, layout), model::range(range)?))
        });
        requests.push(match wanted {
            Ok((other, (frame, layout), [min, max])) => Request::Files(Purpose::Data {
                pattern: member.name.clone(),
                frame,
                layout,
                min,
                max,
                other,
            }),
            Err(reason) => Request::Refuse(reason),
        });
    }

    fn data(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        let setup = &member.setup;
        let pattern = || member.name.clone();
        let axis = Axis::of(setup);
        let has_data = desk.view.snapshot.has_data();
        let angles = &setup.data.two_theta;
        if !has_data {
            fact(ui, desk.colors, "data in use", "none");
        } else if let (Some(first), Some(last)) = (angles.first(), angles.last()) {
            let range = axis.named_range([*first, *last].map(|at| axis.round(at)));
            let text = format!("{} points, {range}", angles.len());
            fact(ui, desk.colors, "data in use", &text);
        }
        if has_data {
            if axis != Axis::Number {
                self.loading(ui, desk, member, requests);
            }
            excluded(ui, desk, member);
        }
        let key = |what: &str| format!("{}: {what}", member.name);
        match axis {
            Axis::Angle => {
                let about =
                    "Wavelengths, polarization and widths of an .instprm, .prm or .irf file";
                load_instrument(ui, desk, requests, about);
                lines(ui, desk, member);
            }
            Axis::Number => {
                let key = key("wavelength");
                let lines = mirror::lines(&desk.view.snapshot, &member.name);
                let shown = lines.first().map(|line| line.wavelength.to_string());
                let shown = shown.unwrap_or_default();
                desk.line(ui, &key, "wavelength (Å)", &shown, |text| {
                    let wavelength = cells::parse_value(text)?;
                    Ok(vec![Command::SetLines {
                        pattern: pattern(),
                        lines: vec![Line::sharp(wavelength)],
                    }])
                });
            }
            Axis::Time => {
                let about =
                    "Calibration, pulse and widths of a bank in a .prm or .ins file of GSAS";
                load_instrument(ui, desk, requests, about);
            }
            Axis::Energy | Axis::Distance => {}
        }

        let kinds = ["X-rays", "neutrons", "electrons"].map(str::to_owned);
        let (now, polarization) = match setup.radiation {
            Radiation::XRay { polarization } => (0, Some(polarization)),
            Radiation::Neutron => (1, None),
            Radiation::Electron => (2, None),
        };
        let radiation = |radiation| {
            Ok(vec![Command::SetRadiation {
                pattern: pattern(),
                radiation,
            }])
        };
        let at_one_angle = matches!(axis, Axis::Time | Axis::Energy);
        if !at_one_angle {
            desk.choice(
                ui,
                &key("radiation"),
                "radiation",
                &kinds[now],
                &kinds,
                |i| {
                    radiation(match i {
                        0 => Radiation::XRay {
                            polarization: polarization.unwrap_or(0.5),
                        },
                        1 => Radiation::Neutron,
                        _ => Radiation::Electron,
                    })
                },
            );
        } else {
            fact(ui, desk.colors, "radiation", &kinds[now]);
        }
        if let Some(polarization) =
            polarization.filter(|_| matches!(axis, Axis::Angle | Axis::Number))
        {
            let shown = cells::number(polarization);
            desk.line(ui, &key("polarization"), "polarization", &shown, |text| {
                radiation(Radiation::XRay {
                    polarization: cells::parse_value(text)?,
                })
            });
        }
        if polarization.is_some() && axis == Axis::Angle {
            let caption = "monochromator 2θ (°)";
            desk.line(ui, &key("monochromator"), caption, "", |text| {
                let mut words = text.split_whitespace();
                let monochromator = cells::parse_value(words.next().unwrap_or_default())?;
                let mosaic = (words.next()).map_or(Ok(Monochromator::whole()), cells::parse_value);
                if words.next().is_some() {
                    return Err("give the angle and, if you like, the mosaic share".into());
                }
                let own = Monochromator {
                    monochromator,
                    mosaic: mosaic?,
                };
                radiation(Radiation::XRay {
                    polarization: own.fraction()?,
                })
            });
            let hint = "sets the polarization for a crystal in the beam of an unpolarized tube; \
                        a second number is its mosaic share, 1 without";
            ui.label(colored(hint, desk.colors.muted));
        }
        if axis == Axis::Angle {
            let shown = setup.radius_mm.map_or_else(String::new, cells::number);
            desk.line(ui, &key("radius"), "radius (mm)", &shown, |text| {
                Ok(vec![Command::SetRadius {
                    pattern: pattern(),
                    radius_mm: cells::parse_optional(text)?,
                }])
            });
            let hint = "of a Bragg-Brentano goniometer, brings in the displacement; empty without";
            ui.label(colored(hint, desk.colors.muted));
        }
        if !has_data {
            return;
        }
        if axis.has_places() {
            let shown = match setup.sampling {
                Sampling::Point => String::new(),
                Sampling::Bins { width } => cells::number(width),
            };
            let caption = format!("bin width ({})", axis.unit());
            desk.line(ui, &key("sampling"), &caption, &shown, |text| {
                let width = cells::parse_optional(text)?;
                Ok(vec![Command::SetSampling {
                    pattern: pattern(),
                    sampling: width.map_or(Sampling::Point, |width| Sampling::Bins { width }),
                }])
            });
            let hint = "each point is the mean over a bin that wide; empty for a step scan";
            ui.label(colored(hint, desk.colors.muted));
        }
        let shelx = Weighting::Shelx {
            a: 0.1,
            b: 0.0,
            c: 0.0,
            d: 0.0,
            e: 0.0,
            f: 1.0 / 3.0,
        };
        let choices: &[Weighting] = match (axis, setup.data.sigma.is_some()) {
            (Axis::Number, true) => &[Weighting::Common, Weighting::Chi2, shelx],
            (Axis::Number, false) => &[Weighting::Sqrt, Weighting::Unit],
            (Axis::Distance, _) => &[Weighting::Unit],
            _ => &[
                Weighting::Sqrt,
                Weighting::Unit,
                Weighting::Likelihood,
                shelx,
            ],
        };
        let words: Vec<String> = (choices.iter())
            .map(|weighting| model::weighting(*weighting).to_owned())
            .collect();
        let now = match (setup.weighting, setup.data.sigma.is_some()) {
            (Some(weighting), _) => model::weighting(weighting),
            (None, true) => "σ in the data",
            (None, false) => "default",
        };
        desk.choice(ui, &key("weighting"), "weighting", now, &words, |index| {
            Ok(vec![Command::SetWeighting {
                pattern: pattern(),
                weighting: choices[index],
            }])
        });
        if let Some(Weighting::Shelx { a, b, c, d, e, f }) = setup.weighting {
            let form = match axis {
                Axis::Number => json!({ "a": a, "b": b, "c": c, "d": d, "e": e, "f": f }),
                _ => json!({ "a": a, "b": b, "d": d, "f": f }),
            };
            let form = json!({ "shelx": form });
            desk.form(ui, &key("weights"), &form, &[], |form| {
                let weighting = serde_json::from_value(form).map_err(|error| error.to_string())?;
                Ok(vec![Command::SetWeighting {
                    pattern: pattern(),
                    weighting,
                }])
            });
            let hint = match axis {
                Axis::Number => {
                    "1/w = σ² + (aP)² + bP + d + e sin θ/λ, P = f max(I, 0) + (1 - f) I calc; \
                     c as in WGHT of SHELXL; with a and b at 0 the σ of the data"
                }
                _ => {
                    "1/w = σ² + (aP)² + bP + d, P = f max(I, 0) + (1 - f) I calc; \
                     with a and b at 0 the σ of the data"
                }
            };
            ui.label(colored(hint, desk.colors.muted));
        }
        if desk.view.snapshot.experiment.patterns.len() > 1 {
            let shown = cells::number(member.weight);
            desk.line(ui, &key("weight"), "weight", &shown, |text| {
                Ok(vec![Command::SetWeight {
                    pattern: pattern(),
                    weight: cells::parse_value(text)?,
                }])
            });
        }
        let shown = setup.max_iterations.to_string();
        desk.line(ui, &key("iterations"), "most iterations", &shown, |text| {
            Ok(vec![Command::SetMaxIterations {
                pattern: pattern(),
                max_iterations: cells::parse_whole(text)?,
            }])
        });
    }

    fn shape(&mut self, ui: &mut Ui, desk: &mut Desk<'_>, member: &Member, phase: Option<usize>) {
        let phase = phase.map(|index| &member.setup.phases[index]);
        let own = match phase {
            Some(phase) => &phase.shape,
            None => &member.setup.shape,
        };
        let shape = json!(own);
        let key = match phase {
            Some(phase) => format!("{}/{}: shape", member.name, phase.name),
            None => format!("{}: shape", member.name),
        };
        let set = |shape| model::set_shape(member, phase.map(|p| p.name.as_str()), shape);
        let axis = Axis::of(&member.setup);
        let mut examples = view::shapes_by(axis);
        if phase.is_some() && axis == Axis::Angle {
            examples.extend(view::diverging_shapes());
        }
        let absent = match phase {
            Some(_) => "that of the pattern",
            None => "default",
        };
        let snapshot = Arc::clone(&desk.view.snapshot);
        let mut measured = vec![false; examples.len()];
        for (example, measured) in examples.iter_mut().zip(&mut measured) {
            if let Some(own) = model::with_present_instrument(example, &snapshot, member) {
                (*example, *measured) = (own, true);
            }
        }
        let folded = |shape: &Value| shape["instrument"].is_object();
        let words = examples.iter().map(model::shape_name);
        let words: Vec<String> = std::iter::once(absent.to_owned()).chain(words).collect();
        let now = match own {
            Some(_) => model::shape_name(&shape),
            None => absent.to_owned(),
        };
        desk.choice(ui, &key, "shape", &now, &words, |index| {
            if index == 0 {
                return set(Value::Null);
            }
            let next = &model::shape_after(&shape, &examples[index - 1]);
            let mut commands = set(next.clone())?;
            if phase.is_none() && measured[index - 1] {
                commands.extend(model::narrow_sample(&snapshot, member));
            }
            Ok(commands)
        });
        if own.is_some() {
            if folded(&shape) {
                let widths = match axis {
                    Axis::Angle => "U to Y",
                    _ => "sigma and gamma",
                };
                let words = match (phase, json!(member.setup.shape)["instrument"].is_object()) {
                    (Some(_), false) => format!(
                        "The instrument below is folded in for this phase alone, and the parameters \
                         {widths} of the pattern count as its sample. Give the pattern the same \
                         instrument if other phases are in it"
                    ),
                    _ => format!(
                        "The instrument below stays as it is. The parameters {widths} of the \
                         pattern are the widths of the sample alone"
                    ),
                };
                ui.label(colored(words, desk.colors.muted));
            }
            desk.form(ui, &key, &shape, &[], set);
            desk.json(ui, &key, &shape, set);
        }
        if phase.is_none() && axis == Axis::Angle {
            let axial = member.setup.axial.map(|axial| axial.map(cells::number));
            let shown = axial.map_or_else(String::new, |axial| axial.join(" "));
            let key = format!("{}: axial", member.name);
            desk.line(ui, &key, "axial divergence", &shown, |text| {
                model::set_axial(member, text)
            });
            let [s, h] = ["S_L", "H_L"].map(|own| format!("{}/{own}", member.name));
            if let Some(param) = desk.view.snapshot.params.get(&h) {
                let is_tied =
                    matches!(&param.state, State::Tied(formula) if formula.to_string() == s);
                let mut tied = is_tied;
                let response = ui.checkbox(&mut tied, "H/L = S/L");
                name(ui.ctx(), response.id, &format!("H/L = S/L {}", member.name));
                response.on_hover_text(
                    "Refines one number for both. The peaks show nearly only their sum, so a \
                     refinement of both often does not converge",
                );
                if tied != is_tied {
                    let state = match Formula::parse(&s) {
                        Ok(formula) if tied => State::Tied(formula),
                        _ => State::Fixed,
                    };
                    desk.change(vec![Command::SetState { name: h, state }]);
                }
            }
            let words = "S/L and H/L, such as 0.01 0.012: half the heights of the sample and of the \
                         receiving slit over the radius. Only with the default shape, \
                         thompson cox hastings and pseudo voigt";
            ui.label(colored(words, desk.colors.muted));
        }
    }

    fn resolution(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        ui.horizontal(|ui| {
            if ui.button("Load resolution file…").clicked() {
                let Resolution { res, bank } = &self.resolution;
                let res = res.trim().parse::<i32>();
                let res = res.map_err(|_| "the kind (Res) of the file is a whole number".into());
                let read = res.and_then(|res| Ok((res, cells::parse_whole(bank)?)));
                requests.push(match read {
                    Ok((res, bank)) => Request::Files(Purpose::Resolution {
                        pattern: member.name.clone(),
                        res,
                        bank,
                    }),
                    Err(reason) => Request::Refuse(reason),
                });
            }
            for (label, text) in [
                ("Res", &mut self.resolution.res),
                ("bank", &mut self.resolution.bank),
            ] {
                ui.label(label);
                let response = ui.add(egui::TextEdit::singleline(text).desired_width(30.0));
                name(
                    ui.ctx(),
                    response.id,
                    &format!("{label} of the resolution file"),
                );
            }
        });
        let Some(offer) = calibration::offered(&desk.view.snapshot, &member.name) else {
            return;
        };
        let refined = offer.values.iter().any(|value| value.refined);
        let angle = offer.two_theta.map(|both| ("angle of the bank", both));
        let values = offer.values.iter();
        let values = values.map(|value| (value.name.as_str(), [value.in_file, value.own]));
        let others: Vec<String> = (angle.into_iter().chain(values))
            .map(|(name, [in_file, own])| format!("{name} {in_file}, not {own}"))
            .collect();
        ui.label(format!("The resolution file has {}", others.join("; ")));
        let words = match refined {
            true => "Take its calibration, in place of refined values too",
            false => "Take its calibration",
        };
        if ui.button(words).clicked() {
            desk.change(vec![Command::TakeCalibration {
                pattern: member.name.clone(),
                refined,
            }]);
        }
    }

    fn background(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        let now = model::background(member);
        let key = format!("{}: background", member.name);
        let set = |change: Background| model::set_background(member, change);
        let shown = now.terms.to_string();
        desk.line(
            ui,
            &format!("{key} terms"),
            "polynomial terms",
            &shown,
            |text| {
                set(Background {
                    terms: cells::parse_whole(text)?,
                    ..now.clone()
                })
            },
        );
        let shown = now.filter.map(|filter| filter.to_string());
        let shown = shown.unwrap_or_default();
        desk.line(
            ui,
            &format!("{key} filter"),
            "Fourier filter",
            &shown,
            |text| {
                let filter = match text.trim() {
                    "" => None,
                    text => Some(cells::parse_whole(text)?),
                };
                set(Background {
                    filter,
                    ..now.clone()
                })
            },
        );
        let shown = now.least.map(|least| least.to_string());
        let shown = shown.unwrap_or_default();
        desk.line(ui, &format!("{key} least"), "least value", &shown, |text| {
            let least = match text.trim() {
                "" => None,
                text => Some(cells::parse_value(text)?),
            };
            set(Background {
                least,
                ..now.clone()
            })
        });
        let snapshot = &desk.view.snapshot;
        let fitted = |example: &Value| model::fitted(example, snapshot, member);
        let parts = |parts| {
            set(Background {
                parts,
                ..now.clone()
            })
        };
        list(ui, desk, &key, [&now.parts, &[]], &[], parts);
        let mut offered = view::background_parts();
        offered.retain(|example| model::offered(example, member));
        ui.horizontal(|ui| {
            add(ui, desk, "Add part", &now.parts, &offered, fitted, parts);
            if ui.button("Load measured background…").clicked() {
                requests.push(Request::Files(Purpose::Background {
                    pattern: member.name.clone(),
                }));
            }
        });
    }

    fn corrections(&mut self, ui: &mut Ui, desk: &mut Desk<'_>, member: &Member) {
        let now = model::corrections(member);
        let phases = member.setup.phases.iter().map(|phase| phase.name.clone());
        let phases: Vec<String> = phases.collect();
        let key = format!("{}: correction", member.name);
        let set = |terms| model::set_corrections(member, terms);
        if now.is_empty() {
            ui.label(colored("none", desk.colors.muted));
        }
        let snapshot = Arc::clone(&desk.view.snapshot);
        let fitted = |example: &Value| model::fitted(example, &snapshot, member);
        let mut offered = view::corrections();
        let parted = offered.iter().filter(|example| {
            let parts = crate::forms::PARTS.iter();
            let kind = crate::forms::kind(example);
            parts.clone().any(|part| example.pointer(part).is_some())
                || crate::corrections::list(kind).is_some()
        });
        let examples: Vec<Value> = parted.map(fitted).collect();
        offered.retain(|example| model::offered(example, member));
        list(ui, desk, &key, [&now, &examples], &phases, set);
        add(ui, desk, "Add correction", &now, &offered, fitted, set);
    }

    fn phases(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        let snapshot = Arc::clone(&desk.view.snapshot);
        self.structures.follow(ui.ctx(), &snapshot);
        for phase in &member.setup.phases {
            heading(ui, &phase.name);
            match self.structures.of(&member.name, &phase.name) {
                Ok(found) => structure(ui, desk, phase, found),
                Err(reason) => drop(ui.label(colored(reason, desk.colors.critical))),
            }
            if ui.button(format!("Parameters of {}", phase.name)).clicked() {
                requests.push(Request::Parameters(format!("{}/*", phase.name)));
            }
        }
        heading(ui, "Another phase");
        ui.horizontal(|ui| {
            ui.label("name");
            let edit = egui::TextEdit::singleline(&mut self.phase_name).desired_width(110.0);
            let response = ui.add(edit);
            name(ui.ctx(), response.id, "name of the new phase");
            let add = ui.button("Add from CIF…");
            if add.on_hover_text(super::STRUCTURES_ARE).clicked() {
                let name = self.phase_name.trim().to_owned();
                requests.push(Request::Files(Purpose::Phase { name }));
            }
        });
    }

    fn own(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        requests: &mut Vec<Request>,
    ) {
        for (index, phase) in member.setup.phases.iter().enumerate() {
            heading(ui, &phase.name);
            let axis = Axis::of(&member.setup);
            if takes_shape(member) {
                self.shape(ui, desk, member, Some(index));
            }
            let shown = phase.symmetry().join("; ");
            let key = format!("{}: symmetry", phase.name);
            desk.line(ui, &key, "symmetry instead", &shown, |text| {
                let operations = text.split(';').map(|part| part.trim().to_owned());
                Ok(vec![Command::SetSymmetry {
                    phase: phase.name.clone(),
                    operations: operations.filter(|part| !part.is_empty()).collect(),
                }])
            });
            if axis.has_places() {
                let words = ["those of the pattern", "own ones, added to those"];
                let words = words.map(str::to_owned);
                let key = format!("{}/{}: widths", member.name, phase.name);
                let now = &words[usize::from(phase.own_widths)];
                desk.choice(ui, &key, "widths", now, &words, |index| {
                    Ok(vec![Command::SetOwnWidths {
                        pattern: member.name.clone(),
                        phase: phase.name.clone(),
                        own_widths: index == 1,
                    }])
                });
            }
            if axis.has_places() {
                let words = ["its structure", "the data, by Le Bail"].map(str::to_owned);
                let key = format!("{}/{}: intensities from", member.name, phase.name);
                let now = &words[usize::from(phase.lebail)];
                desk.choice(ui, &key, "intensities from", now, &words, |index| {
                    Ok(vec![Command::SetLeBail {
                        pattern: member.name.clone(),
                        phase: phase.name.clone(),
                        lebail: index == 1,
                    }])
                });
                if phase.lebail || !phase.extraction.is_whole() {
                    extraction(ui, desk, &member.name, phase);
                }
            }
            if axis != Axis::Distance {
                self.intensities(ui, desk, member, index, requests);
                faults(ui, desk, phase);
                if phase.faults.is_some() {
                    (self.layers).show(ui, desk, &member.name, phase, requests);
                }
            }
        }
        let phases = &member.setup.phases;
        let x_rays = member.setup.radiation.is_x_ray();
        // Sizes from before a change to neutrons stop a fit until they are removed.
        let sized = x_rays && Axis::of(&member.setup) == Axis::Angle;
        if sized && !phases.is_empty() || phases.iter().any(|phase| phase.particle_um.is_some()) {
            heading(ui, "Microabsorption");
            let key = format!("{}: particles", member.name);
            let shown = model::particles(member);
            desk.line(ui, &key, "particles (µm)", &shown, |text| {
                model::set_particles(member, text)
            });
            let words = "Diameters of the particles of every phase, such as g: 28, k: 5. They \
                         correct the weight fractions and change no fit";
            ui.label(colored(words, desk.colors.muted));
        }
    }

    fn intensities(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        member: &Member,
        index: usize,
        requests: &mut Vec<Request>,
    ) {
        let phase = &member.setup.phases[index];
        if let Some(listing) = &phase.intensities {
            ui.horizontal(|ui| {
                super::desk::caption(ui, desk.colors, "intensities");
                ui.label(format!("{} given in a list", listing.reflections.len()));
                if ui.button("Use the atoms").clicked() {
                    desk.change(vec![Command::SetIntensities {
                        pattern: member.name.clone(),
                        phase: phase.name.clone(),
                        intensities: None,
                    }]);
                }
            });
            return;
        }
        ui.menu_button("Load intensities…", |ui| {
            for (amount, text) in [
                (Amount::Area, "areas"),
                (Amount::Strength, "multiplicity × |F|²"),
                (Amount::Amplitude, "|F| of the cell"),
                (Amount::ReducedAmplitude, "|F| of the primitive cell"),
            ] {
                if ui.button(text).clicked() {
                    requests.push(Request::Files(Purpose::Intensities {
                        pattern: member.name.clone(),
                        phase: phase.name.clone(),
                        amount,
                    }));
                }
            }
        });
    }
}

/// One field and a button to remove it for each of `shown`; `at` makes the command from the text of
/// a field and `less` the one without it.
fn fields(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    [key, caption, what]: [&str; 3],
    shown: &[String],
    at: impl Fn(usize, &str) -> Result<Vec<Command>, String>,
    less: impl Fn(usize) -> Vec<Command>,
) {
    for (index, shown) in shown.iter().enumerate() {
        let number = index + 1;
        let key = format!("{key} {number}");
        ui.horizontal(|ui| {
            super::desk::caption(ui, desk.colors, if index == 0 { caption } else { "" });
            desk.edit(ui, &key, &key, shown, 150.0, |text| at(index, text));
            let remove = ui.button("Remove");
            let label = format!("Remove {what} {number}");
            name(ui.ctx(), remove.id, &label);
            if remove.clicked() {
                desk.change(less(index));
            }
        });
        desk.reason(ui, &key);
    }
}

/// Values as they are now; they are changed among the parameters.
/// Takes the same height before the values are `found`, so that nothing moves under the pointer.
fn structure(ui: &mut Ui, desk: &Desk<'_>, phase: &Phase, found: Option<&view::PhaseNow>) {
    let waiting = || "…".to_owned();
    let cell = found.map_or_else(waiting, |found| {
        let [a, b, c, alpha, beta, gamma] = found.cell.map(cells::number);
        format!("{a} {b} {c} Å   {alpha} {beta} {gamma} degrees")
    });
    let group = found.map_or_else(waiting, |found| found.space_group.clone());
    fact(ui, desk.colors, "cell", &cell);
    fact(ui, desk.colors, "space group", &group);
    let sites = phase.sites();
    if sites.is_empty() {
        fact(ui, desk.colors, "atoms", "none");
        return;
    }
    let id = ("atoms of", &phase.name);
    let grid = egui::Grid::new(id).num_columns(6).striped(true);
    grid.spacing([14.0, 4.0]).show(ui, |ui| {
        for title in ["atom", "element", "x", "y", "z", "occupancy"] {
            ui.label(colored(title, desk.colors.muted));
        }
        ui.end_row();
        for (index, site) in sites.iter().enumerate() {
            ui.label(&site.label);
            ui.label(&site.element);
            let now = found.and_then(|found| found.sites.get(index));
            let now = now.map(|site| [site.xyz[0], site.xyz[1], site.xyz[2], site.occupancy]);
            for i in 0..4 {
                ui.label(now.map_or_else(waiting, |now| cells::number(now[i])));
            }
            ui.end_row();
        }
    });
}

fn scattering_of(ui: &mut Ui, desk: &mut Desk<'_>, member: &Member) {
    for phase in &member.setup.phases {
        heading(ui, &phase.name);
        scattering(ui, desk, member, phase);
    }
    ui.label(colored(crate::curves::SHELL, desk.colors.muted));
    if member.setup.radiation == Radiation::Neutron {
        ui.label(colored(crate::curves::LENGTH, desk.colors.muted));
        return;
    }
    ui.label(colored(crate::curves::EXAMPLE, desk.colors.muted));
    if !member.setup.radiation.is_x_ray() {
        return;
    }
    let anomalous = match Axis::of(&member.setup) {
        Axis::Energy => crate::curves::ANOMALOUS_OF_ENERGIES,
        _ => crate::curves::ANOMALOUS,
    };
    ui.label(colored(anomalous, desk.colors.muted));
}

fn lines(ui: &mut Ui, desk: &mut Desk<'_>, member: &Member) {
    let lines = &mirror::lines(&desk.view.snapshot, &member.name);
    let set = |lines| {
        vec![Command::SetLines {
            pattern: member.name.clone(),
            lines,
        }]
    };
    let key = format!("{}: line", member.name);
    let shown: Vec<_> = lines.iter().map(model::line_text).collect();
    fields(
        ui,
        desk,
        [&key, "wavelengths (Å)", "line"],
        &shown,
        |index, text| {
            let mut changed = lines.clone();
            changed[index] = model::line(text, lines[index])?;
            Ok(set(changed))
        },
        |index| set(model::without(lines, index)),
    );
    desk.line(ui, &key, "another line", "", |text| {
        let mut more = lines.clone();
        more.push(model::line(text, Line::sharp(1.0))?);
        Ok(set(more))
    });
    let text = "wavelength, weight and width; the first line is the reference";
    ui.label(colored(text, desk.colors.muted));
}

fn load_instrument(ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>, about: &str) {
    ui.horizontal(|ui| {
        super::desk::caption(ui, desk.colors, "instrument");
        let button = ui.button("Load instrument…");
        if button.on_hover_text(about).clicked() {
            requests.push(Request::Files(Purpose::InstrumentOnto));
        }
    });
}

fn excluded(ui: &mut Ui, desk: &mut Desk<'_>, member: &Member) {
    let snapshot = Arc::clone(&desk.view.snapshot);
    let regions = snapshot.excluded(&member.name);
    let set = |regions| {
        vec![Command::SetExcluded {
            pattern: member.name.clone(),
            regions,
        }]
    };
    let axis = Axis::of(&member.setup);
    let caption = match axis.unit() {
        "" => "excluded numbers".into(),
        unit => format!("excluded ({unit})"),
    };
    let key = format!("{}: excluded", member.name);
    let shown = regions.iter().map(|[low, high]| format!("{low} to {high}"));
    let shown: Vec<_> = shown.collect();
    fields(
        ui,
        desk,
        [&key, &caption, "excluded region"],
        &shown,
        |index, text| {
            let mut changed = regions.to_vec();
            changed[index] = model::region(text)?;
            Ok(set(changed))
        },
        |index| set(model::without(regions, index)),
    );
    desk.line(ui, &key, "exclude", "", |text| {
        let mut more = regions.to_vec();
        more.push(model::region(text)?);
        Ok(set(more))
    });
    let measured = snapshot.measured(&member.name);
    let left_out =
        measured.map_or(0, |all| all.two_theta.len()) - member.setup.data.two_theta.len();
    let text = match regions.is_empty() {
        true => {
            let example = match axis {
                Axis::Angle => "20 to 21.5",
                Axis::Time => "8000 to 8200",
                Axis::Energy => "40 to 41.5",
                Axis::Distance => "1 to 1.5",
                Axis::Number => {
                    return drop(ui.label(colored(
                        "numbers of reflections, as 12 to 15",
                        desk.colors.muted,
                    )));
                }
            };
            format!("as {example}, or press exclude above the curves and drag")
        }
        false => format!("{left_out} points are excluded and count nowhere"),
    };
    ui.label(colored(text, desk.colors.muted));
}

fn restraints(ui: &mut Ui, desk: &mut Desk<'_>, experiment: &Experiment) {
    let all = &experiment.restraints;
    let set = |all| vec![Command::SetRestraints(all)];
    for (index, restraint) in all.iter().enumerate() {
        ui.horizontal(|ui| {
            let remove = ui.button("Remove");
            name(
                ui.ctx(),
                remove.id,
                &format!("Remove restraint {}", index + 1),
            );
            if remove.clicked() {
                let mut left = all.to_vec();
                left.remove(index);
                desk.change(set(left));
            }
            ui.label(hrpd_mcp::restraints::text(restraint));
        });
    }
    desk.line(ui, "restraint", "add", "", |text| {
        let mut more = all.to_vec();
        more.push(hrpd_mcp::restraints::parse(text)?);
        Ok(set(more))
    });
    ui.label(colored(hrpd_mcp::restraints::EXAMPLE, desk.colors.muted));
    let mut by_chi2 = experiment.restraints_by_chi2;
    let words = "weighted by the reduced χ² of the patterns, as FullProf does";
    if ui.checkbox(&mut by_chi2, words).changed() {
        desk.change(vec![Command::SetRestraintsByChi2(by_chi2)]);
    }
}

/// Each with its fields and a way to take it out. The kinds of [`crate::forms::PARTS`] and the
/// entries of [`crate::corrections::list`] come from `examples`.
fn list(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    key: &str,
    [all, examples]: [&[Value]; 2],
    phases: &[String],
    set: impl Fn(Vec<Value>) -> model::Commands,
) {
    let has = |kinds: &[&str]| {
        let mut own = all.iter().map(crate::forms::kind);
        own.any(|kind| kinds.contains(&kind))
    };
    let is_rough = has(&["roughness", "pitschke"]);
    let has_mu_r = has(&["capillary"]);
    for (index, spec) in all.iter().enumerate() {
        let key = format!("{key} {}", index + 1);
        let kind = crate::forms::kind(spec);
        let named = match kind {
            "capillary" if is_rough => Some(crate::corrections::MU_R_OF_A_PLATE),
            _ => crate::corrections::named(spec),
        };
        let title = match named {
            Some(named) => named.title.to_owned(),
            None => kind.replace('_', " "),
        };
        ui.horizontal(|ui| {
            let heading = heading(ui, &title);
            if let Some(named) = named {
                let words = format!("{}\n{kind} in a project file", named.hint);
                heading.on_hover_text(words);
            }
            // These go with their data.
            if matches!(kind, "time_of_flight" | "energy_dispersive" | "intensities") {
                return;
            }
            let remove = ui.button("Remove");
            name(ui.ctx(), remove.id, &format!("Remove {title}"));
            if remove.clicked() {
                match set(model::without(all, index)) {
                    Ok(commands) => desk.change(commands),
                    Err(_) => unreachable!("what is left was there before"),
                }
            }
        });
        let whole = spec;
        let spec = &model::fillable(whole);
        let changed = |spec| set(model::replaced(all, index, model::filled(spec, whole)));
        for pointer in crate::forms::PARTS {
            let Some(now) = spec.pointer(pointer) else {
                continue;
            };
            let known = examples.iter().filter_map(|one| one.pointer(pointer));
            let mut known: Vec<Value> = known.filter(|part| !part.is_null()).cloned().collect();
            known.insert(0, Value::Null);
            let word = |part: &Value| crate::forms::part_kind(part).to_owned();
            let words: Vec<String> = known.iter().map(word).collect();
            let label = pointer.rsplit('/').next().unwrap_or_default();
            let field = format!("{key}{pointer} kind");
            desk.choice(ui, &field, label, &word(now), &words, |chosen| {
                let part = crate::forms::part_after(now, &known[chosen]);
                changed(crate::forms::with(spec, pointer, part))
            });
        }
        desk.form(ui, &key, &crate::forms::with_signs(spec), phases, changed);
        desk.more(ui, &key, spec, examples, changed);
        if matches!(kind, "roughness" | "pitschke") && !has_mu_r {
            let words = "Multiplies the intensities by the absorption of a capillary, as FullProf \
                         does with muR";
            let button = ui.button("Add μR").on_hover_text(words);
            if button.clicked()
                && let Ok(commands) =
                    set(model::added(all, &json!({ "capillary": { "mu_r": 0.0 } })))
            {
                desk.change(commands);
            }
        }
        if let Some(peaks) = spec["peaks"].as_array().filter(|peaks| peaks.len() > 1) {
            ui.horizontal_wrapped(|ui| {
                for peak in 0..peaks.len() {
                    if ui.button(format!("Remove peak {}", peak + 1)).clicked()
                        && let Ok(commands) =
                            changed(json!({ "peaks": model::without(peaks, peak) }))
                    {
                        desk.change(commands);
                    }
                }
            });
        }
        // What a file holds is not shown, so it cannot be typed either.
        if !matches!(kind, "resolution file" | "measured" | "intensities") {
            desk.json(ui, &key, spec, changed);
        }
    }
}

fn add(
    ui: &mut Ui,
    desk: &Desk<'_>,
    title: &str,
    all: &[Value],
    examples: &[Value],
    fitted: impl Fn(&Value) -> Value,
    set: impl Fn(Vec<Value>) -> model::Commands,
) {
    // More corrections than a small window is high.
    let room = 0.8 * ui.ctx().content_rect().height();
    ui.menu_button(title, |ui| {
        egui::ScrollArea::vertical()
            .max_height(room)
            .show(ui, |ui| {
                for (heading, examples) in crate::corrections::grouped(examples) {
                    if let Some(heading) = heading {
                        ui.label(colored(heading, desk.colors.muted));
                    }
                    for example in examples {
                        let mut button = ui.button(model::example_name(example));
                        if let Some(named) = crate::corrections::named(example) {
                            button = button.on_hover_text(named.hint);
                        }
                        if button.clicked()
                            && let Ok(commands) = set(model::added(all, &fitted(example)))
                        {
                            desk.change(commands);
                        }
                    }
                }
            });
    });
}

/// The order of the layers of a phase.
fn faults(ui: &mut Ui, desk: &mut Desk<'_>, phase: &Phase) {
    let set = |faults| {
        vec![Command::SetFaults {
            phase: phase.name.clone(),
            faults,
        }]
    };
    let Some(now) = &phase.faults else {
        let button = ui.button("Layers with faults…");
        name(
            ui.ctx(),
            button.id,
            &format!("Layers with faults of {}", phase.name),
        );
        if button.clicked() {
            desk.change(set(Some(perfect(phase))));
        }
        return;
    };
    let now = now.with_values(&phase.name, &desk.view.snapshot.params);
    let all = [json!({ "stack_of_layers": now })];
    let key = format!("{}: faults", phase.name);
    list(ui, desk, &key, [&all, &[]], &[], |mut specs| {
        let own = specs.pop().map(|mut spec| spec["stack_of_layers"].take());
        let own = own.map(serde_json::from_value).transpose();
        Ok(set(own.map_err(|error| error.to_string())?))
    });
    let words = format!(
        "More layers and transitions go in under “as text”. A transition without a probability \
         takes what the others from the same layer leave. Transition 1 has the parameters {}/stacking_1_…. \
         \"spread\": [0.01, 0.004] in a transition is the mean square deviation in Å² from its shift, in the plane and \
         normal to it; six numbers are U11, U22, U33, U23, U13 and U12. \
         \"average\": {{\"cycle\": [1, 1, 1], \"group\": \"R -3 m\"}}, or with a \"cell\" of six numbers in \
         place of the cycle, marks the reflections of that crystal under the pattern. \"width\": [120, 80] gives the \
         layers mean widths in Å, along a and normal to it. \"texture\": {{\"axis\": \"spindle\", \"march\": 0.8}} is for \
         layers that lie flat in a capillary, \"scattering_vector\" for those of a flat plate.",
        phase.name
    );
    ui.label(colored(words, desk.colors.muted));
}

/// One layer of all atoms that repeats along c, and a fault that never happens yet.
fn perfect(phase: &Phase) -> Stacked {
    let sites = phase.sites().into_iter();
    let follows = |probability, shift| StackTransition {
        from: "A".into(),
        to: "A".into(),
        probability,
        shift,
        spread: StackSpread::default(),
    };
    Stacked {
        layers: vec![StackLayer {
            name: "A".into(),
            atoms: sites.map(|site| site.label).collect(),
        }],
        transitions: vec![
            follows(None, [0.0, 0.0, 1.0]),
            follows(Some(0.0), [1.0 / 3.0, 2.0 / 3.0, 1.0]),
        ],
        count: StackCount::Infinite,
        average: None,
        width: None,
        texture: None,
    }
}

/// What an extraction leaves as it is, and how it divides overlaps.
fn extraction(ui: &mut Ui, desk: &mut Desk<'_>, pattern: &str, phase: &Phase) {
    let now = &phase.extraction;
    let key = |what: &str| format!("{pattern}/{}: {what}", phase.name);
    let set = |extraction: Extraction| {
        Ok(vec![Command::SetExtraction {
            pattern: pattern.to_owned(),
            phase: phase.name.clone(),
            extraction,
        }])
    };
    let region = now.region.map(|[low, high]| format!("{low} to {high}"));
    let region = region.unwrap_or_default();
    desk.line(ui, &key("extracted from"), "only from", &region, |text| {
        let region = model::pair_of(text, "20 to 60")?;
        set(Extraction {
            region,
            ..now.clone()
        })
    });
    let words = [
        "all",
        "main ones",
        "satellites and magnetic ones",
        "magnetic ones, joined ones too",
    ]
    .map(str::to_owned);
    let shown = match now.only {
        None => 0,
        Some(hrpd_engine::Part::Main) => 1,
        Some(hrpd_engine::Part::Satellites) => 2,
        Some(hrpd_engine::Part::Magnetic) => 3,
    };
    let own = key("reflections");
    desk.choice(ui, &own, "reflections", &words[shown], &words, |index| {
        set(Extraction {
            only: [
                None,
                Some(hrpd_engine::Part::Main),
                Some(hrpd_engine::Part::Satellites),
                Some(hrpd_engine::Part::Magnetic),
            ][index],
            ..now.clone()
        })
    });
    let listed = model::indices(&now.listed);
    let own = key("reflections listed");
    desk.line(ui, &own, "only these", &listed, |text| {
        set(Extraction {
            listed: model::indices_of(text)?,
            ..now.clone()
        })
    });
    let held = model::held(&now.held);
    desk.line(ui, &key("held areas"), "held areas", &held, |text| {
        set(Extraction {
            held: model::held_of(text)?,
            ..now.clone()
        })
    });
    let start = model::held(&now.start);
    let own = key("starting areas");
    desk.line(ui, &own, "starting areas", &start, |text| {
        set(Extraction {
            start: model::held_of(text)?,
            ..now.clone()
        })
    });
    let alike = now.overlap.map(|Overlap { within, tie }| match tie {
        Tie::Spread(spread) => format!("{within} and {spread}"),
        Tie::Weight(weight) => format!("{within} weight {weight}"),
    });
    let (own, alike) = (key("overlaps alike"), alike.unwrap_or_default());
    desk.line(ui, &own, "overlaps alike", &alike, |text| {
        set(Extraction {
            overlap: model::overlap_of(text)?,
            ..now.clone()
        })
    });
    let words = "Only these, such as 1 0 0; 1 1 0, leaves the others out, and nothing takes all. \
                 Reflections that are not taken keep the area held for them, or none, such as 1 0 0: 25.5; 1 1 0: 3. Starting areas, of the same form, set the ratio of reflections \
                 at one place, which the data cannot. Overlaps alike 0.3 and 1.4: neighbours within 0.3 \
                 FWHM have |F|² that differ by about 1.4 times their mean. 0.3 weight 1: the \
                 closer they are the more alike, against what the data say of each";
    ui.label(colored(words, desk.colors.muted));
}

/// Whether peak shapes with rules of their own go with the data.
fn takes_shape(member: &Member) -> bool {
    match Axis::of(&member.setup) {
        Axis::Angle | Axis::Energy => true,
        Axis::Time => {
            TimeOfFlight::of(&member.setup).is_some_and(|bank| bank.pulse == PulseShape::Symmetric)
        }
        Axis::Number | Axis::Distance => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn beam(typed: &str) -> Result<Option<Flipping>, String> {
        let form = ListForm {
            flipping: typed.into(),
            ..ListForm::default()
        };
        match form.read(&[])? {
            Other::List { list, .. } => Ok(list.flipping),
            _ => unreachable!(),
        }
    }

    #[test]
    fn the_beam_of_flipping_ratios_is_read() {
        let of = |polarization, flipper| {
            Some(Flipping {
                field: [0.0, 0.0, 1.0],
                polarization,
                flipper,
                listed_nuclei: false,
                twin_fields: Vec::new(),
                angle: None,
            })
        };
        assert_eq!(beam(" "), Ok(None));
        assert_eq!(beam("0 0 1"), Ok(of(1.0, 1.0)));
        assert_eq!(beam("0, 0, 1; 0.95"), Ok(of(0.95, 1.0)));
        assert_eq!(beam("0 0 1; 0.95; 0.98"), Ok(of(0.95, 0.98)));
        let twins = beam("0 0 1; 0.95; ; 0 1 0; 1 0 0").unwrap().unwrap();
        assert_eq!(twins.twin_fields, [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]]);
        let powder = beam("0 0 1; 0.95; angle 60").unwrap().unwrap();
        assert_eq!((powder.angle, powder.flipper), (Some(60.0), 1.0));
        for wrong in ["0 1", "0 0 1; angle x", "0 0 1; x", "0 0 1; 1; 1; 1"] {
            assert!(beam(wrong).is_err(), "{wrong}");
        }
    }
}
