//! The window. Panels read the last view of the project and send commands; what they have to
//! work out is in the modules next to this one.

mod absences;
mod atoms;
mod beside;
mod calculate;
mod change;
mod control_file;
mod create;
mod crystal;
pub mod density;
pub mod desk;
pub mod find;
mod flipping;
mod form_factor;
pub mod fragment;
mod groups;
pub mod history;
pub mod index;
mod instrument;
mod lattice;
mod layers;
mod magnetic;
pub mod model;
mod modulated;
pub mod parameters;
pub mod peaks;
mod planes;
mod reflections;
mod resolution;
mod restraints;
pub mod result;
pub mod search;
mod search_waves;
pub mod sequence;
mod series;
pub mod server;
mod simulate;
pub mod steps;
pub mod structure;
mod trial;
mod waves;
mod williamson_hall;
mod zone;

use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, Sender, TryRecvError, channel};
use std::sync::{Arc, Weak};
use std::time::{Duration, Instant, SystemTime};

use egui::{
    Align, Button, FontDefinitions, FontFamily, Key, Layout, Modifiers, RichText, Ui,
    ViewportCommand,
};
use hrpd_engine::{
    Amount, EnergyDispersive, IntensityList, ListFile, Member, PairDistribution, Radiation, State,
    TimeOfFlight,
};
use hrpd_mcp::Reader;
use hrpd_mcp::magnetic::Irreps;
use hrpd_mcp::structure::Mode;
use hrpd_mcp::view::{Across, Axis, Grade, counted};
use hrpd_project::background;
use hrpd_project::beside::{Pointed, Seen, Target};
use hrpd_project::change::Layout as FileLayout;
use hrpd_project::combine::Combination;
use hrpd_project::control::{self, Beside, Geometry, Options, Questions};
use hrpd_project::groups::Group;
use hrpd_project::{Command, FileList, Kind, Method, Opening, Snapshot};

use crate::edits::Edits;
use crate::files::{self, Chooser, Question};
use crate::notation::Notation;
use crate::picture::Scale;
use crate::plot::{Colors, Drag, PatternPlot, colors};
use crate::scene::painter;
use crate::search::Near;
use crate::session::{
    Action, Export, Pcr, Place, Session, Shown, SnapshotId, Source, Subject, View,
};
use crate::settings::{self, Settings};
use crate::words::{self, Language};
use crate::{cells, summary, table};
use desk::{Desk, colored, name};
use find::{Find, Go};
pub use model::Part;

/// Data that are not angles.
#[derive(Clone, Debug, PartialEq)]
pub enum Other {
    Times(Box<TimeOfFlight>),
    Energies(EnergyDispersive),
    Pairs(Box<PairDistribution>),
    List {
        list: Box<ListFile>,
        wavelength: Option<f64>,
    },
}

/// What files are asked for.
#[derive(Clone, Debug)]
pub enum Purpose {
    Open,
    SaveAs,
    Export(Export),
    /// What goes into the archive that is then asked for: a CIF with further items, a picture.
    ArchiveFiles,
    /// Of FullProf, of what its form shows.
    ControlFile,
    /// New data of these, which are not of the project.
    Combine(Combination),
    /// For a new refinement.
    NewData,
    NewStructures,
    Instrument,
    KeepInstrument {
        name: String,
    },
    /// Onto the pattern that is shown.
    InstrumentOnto,
    Pcr,
    PcrData,
    PcrIons,
    SequenceFiles,
    /// Names them, with their temperatures.
    SequenceList,
    /// Of a further pattern.
    SequenceFilesOf {
        pattern: String,
    },
    SequenceTable,
    /// After its end.
    TableOf {
        job: u64,
    },
    /// Of a pattern that is searched together with the first one, or of the first.
    SearchList(Option<String>),
    SearchPoints(Option<String>),
    /// Of what is known, by what lives as long as its line.
    SearchValences(Weak<()>),
    /// To be merged.
    CrystalData,
    /// Of a fit without a structure.
    ExtractedList,
    /// A summary of CRYSFIRE.
    TrialCells,
    CalculatorCif,
    /// Of the map of a phase.
    Coefficients,
    CalculatorMolecule,
    /// Of whatever the calculator calculates.
    CalculatorFile,
    /// The pattern to make other data of.
    ChangeData,
    /// Of the detector, to divide that pattern by.
    Efficiency,
    Data {
        pattern: String,
        frame: Option<usize>,
        layout: Option<FileLayout>,
        min: Option<f64>,
        max: Option<f64>,
        other: Option<Other>,
    },
    Resolution {
        pattern: String,
        res: i32,
        bank: usize,
    },
    Background {
        pattern: String,
    },
    /// Without a name it gets that of the file.
    Phase {
        name: String,
    },
    Intensities {
        pattern: String,
        phase: String,
        amount: Amount,
    },
    /// The table of magnetic form factors.
    Ions,
    /// Irreducible representations of the user's own.
    Irreps {
        phase: String,
    },
    /// The table of bond valence parameters.
    ValenceTable,
    SurveyFiles,
}

/// What a panel wants of the window.
pub enum Request {
    Files(Purpose),
    Refuse(String),
    /// Shows the parameters that match.
    Parameters(String),
    SideBySide,
    /// Shows the list of peaks.
    Peaks,
    /// Shows a phase in 3D with what this alone does to it.
    Draw(String, Mode),
}

/// Whom an answer is for: it is dropped once one of these is gone.
struct Asker {
    /// Lives as long as the form or the line of it that asked.
    form: Option<Weak<()>>,
    /// As [`View::project`] has it.
    project: Option<Opening>,
}

struct Picked {
    purpose: Purpose,
    asker: Asker,
    /// What the person saw when they asked.
    base: SnapshotId,
    paths: Vec<PathBuf>,
    /// Counts as open until the window has taken the answer.
    _open: Arc<()>,
}

/// What the right side shows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Step(Group),
    /// All parameters.
    All,
    Search,
    Peaks,
    Index,
    Waves,
    Lattice,
    Trial,
    /// Atoms of a phase as a Z-matrix.
    Fragment,
    Resolution,
    WilliamsonHall,
    Change,
    Groups,
    Simulate,
    /// The intensities of a single crystal.
    Crystal,
    Planes,
    Reflections,
    Twins,
    Calculator,
    Ai,
    /// What a step does not show until it is used.
    Part(Part),
}

/// What is in the middle of the window.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Middle {
    Pattern,
    Structure,
    Zone,
    Series,
}

/// Whether a form is left by a key. A click beside it is not meant for that, and what is filled in
/// would be lost.
fn left<T>(form: &egui::ModalResponse<T>) -> bool {
    !form.backdrop_response.clicked() && form.should_close()
}

/// Of a tool without a part that scrolls by itself: its end is reached in a low window too.
fn whole(ui: &mut Ui, show: impl FnOnce(&mut Ui)) {
    let scroll = egui::ScrollArea::vertical().auto_shrink(false);
    scroll.show(ui, show);
}

impl Middle {
    fn choose(&mut self, ui: &mut Ui) {
        ui.selectable_value(self, Self::Pattern, "Pattern");
        ui.selectable_value(self, Self::Structure, "Structure");
        // The bar above the curves has no room for a third at 960 px; the lower part and the tools
        // lead there.
        for (own, text) in [(Self::Zone, "Zone"), (Self::Series, "Side by side")] {
            if *self == own {
                ui.selectable_value(self, own, text);
            }
        }
        ui.separator();
    }
}

/// What not every refinement needs, by what it is about: the word in the menu, and the one above
/// the panel.
fn tools() -> [Vec<(Side, &'static str, &'static str)>; 6] {
    let same = |side, text| (side, text, text);
    let part = |part: Part| same(Side::Part(part), part.title());
    [
        vec![
            (Side::Peaks, "Peaks of the pattern", "Peaks"),
            same(Side::Index, "Cell from the peaks"),
            (
                Side::Reflections,
                "Reflections",
                "Reflections of the pattern",
            ),
            (
                Side::Waves,
                "Propagation vector",
                "Propagation vector from the extra peaks",
            ),
            (Side::Trial, "Trial cell", "Reflections of a trial cell"),
            (
                Side::Resolution,
                "Instrument widths",
                "Peak widths of the instrument",
            ),
            (
                Side::WilliamsonHall,
                "Size and strain",
                "Size and strain from the peaks",
            ),
            same(Side::Change, "Pattern operations"),
            same(Side::Simulate, "Simulated data"),
        ],
        vec![
            (Side::Search, "Search for a structure", "Search"),
            same(Side::Fragment, "Fragment of a structure"),
            part(Part::Geometry),
            part(Part::Restraints),
            part(Part::Bodies),
        ],
        vec![
            part(Part::Magnetic),
            part(Part::Modulated),
            part(Part::Scattering),
            part(Part::Own),
            part(Part::Corrections),
            part(Part::OtherData),
        ],
        vec![
            (Side::Groups, "Space groups", "Space and magnetic groups"),
            same(Side::Lattice, "Conventional cell"),
        ],
        vec![
            same(Side::Crystal, "Single-crystal data"),
            (
                Side::Planes,
                "Reciprocal planes",
                "Planes of the reciprocal lattice",
            ),
            same(Side::Twins, "Twin laws"),
        ],
        vec![
            same(Side::Calculator, "Calculator"),
            (Side::Ai, "AI client", "AI"),
        ],
    ]
}

const KEYS: [Key; 7] = [
    Key::Num1,
    Key::Num2,
    Key::Num3,
    Key::Num4,
    Key::Num5,
    Key::Num6,
    Key::Num7,
];

/// The curves keep at least this much where the window allows it.
/// The endings that `hrpd_pcr::phase` reads.
const STRUCTURES: &[&str] = &[
    "cif", "CIF", "mcif", "MCIF", "ins", "INS", "res", "RES", "cfl", "CFL", "cel", "CEL",
];
/// hrpd's own, then those of other programs.
const INSTRUMENTS_AND_OWN: &[&str] = &[
    "json", "instprm", "instparm", "prm", "PRM", "ins", "INS", "inst", "iparm", "irf",
];
const STRUCTURES_ARE: &str =
    "CIF or magnetic CIF, SHELX (.ins, .res), FullProf .cfl or PowderCell .cel";
/// What is done sooner needs no word.
const AT_ONCE: Duration = Duration::from_millis(400);
const PLOT_HEIGHT: f32 = 330.0;
const DRAWER_HEIGHT: f32 = 130.0;
/// What the lower part needs; below it, it scrolls.
const DRAWER_CONTENT: f32 = 230.0;

/// What can be opened below the curves.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Drawer {
    Result,
    History,
    Series,
}

/// The formats of a plot, for the choice of a file.
const DRAWINGS: &[(&str, &[&str])] = &[
    ("PNG picture", &["png"]),
    ("bitmap", &["bmp"]),
    ("SVG drawing", &["svg"]),
    ("EPS drawing", &["eps"]),
    ("PostScript page", &["ps"]),
];

const DRAWERS: [(Drawer, &str); 3] = [
    (Drawer::Result, "Result"),
    (Drawer::History, "History"),
    (Drawer::Series, "Series"),
];

/// What would lose the project that is open.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Leaving {
    Close,
    Open,
    /// The first of what was kept.
    Recover,
    New,
}

#[derive(Default)]
struct PcrForm {
    /// For the answers to its questions for files.
    alive: Arc<()>,
    path: PathBuf,
    data: Option<PathBuf>,
    /// The data beside the file are not wanted either.
    without_data: bool,
    /// What lies beside the file, for each pattern.
    beside: Vec<Option<PathBuf>>,
    ions: Option<PathBuf>,
    pattern: String,
    radius: String,
    geometry: Option<Geometry>,
    temperature: String,
    drop_unsupported: bool,
    open: Questions,
    /// The first answer has come.
    known: bool,
    asked: Option<Asked>,
    asking: Option<Receiver<(Vec<Option<PathBuf>>, Questions)>>,
    reason: Option<String>,
    sent: bool,
}

/// What the questions of a file depend on: the data, the table, the pattern and the radius.
type Asked = (
    Option<PathBuf>,
    bool,
    Option<PathBuf>,
    Option<usize>,
    Option<f64>,
);

impl PcrForm {
    fn of(path: PathBuf) -> Self {
        Self {
            path,
            ..Self::default()
        }
    }

    /// The data that are read, in words.
    fn data_words(&self) -> String {
        let name = |path: &Path| {
            let name = path.file_name().unwrap_or_default();
            name.to_string_lossy().into_owned()
        };
        let beside = match self.without_data {
            true => &[],
            false => self.beside.as_slice(),
        };
        let given = self.data.as_deref();
        let mut files: Vec<_> = beside
            .iter()
            .map(|path| path.as_deref().map(|path| name(path) + ", beside the file"))
            .collect();
        if let Some(given) = given {
            files.resize(files.len().max(1), None);
            files[0] = Some(name(given));
        }
        match files.as_slice() {
            files if files.iter().all(Option::is_none) => {
                "none: the observed intensities are zero".into()
            }
            [Some(one)] => one.clone(),
            files => {
                let each = files.iter().enumerate().map(|(index, file)| {
                    format!("{}: {}", index + 1, file.as_deref().unwrap_or("none"))
                });
                each.collect::<Vec<_>>().join("\n")
            }
        }
    }

    fn options(&self) -> Result<Options, String> {
        let pattern = match self.pattern.trim() {
            "" => None,
            text => Some(cells::parse_whole(text)?),
        };
        Ok(Options {
            pattern,
            radius_mm: optional(&self.radius)?,
            drop_unsupported: self.drop_unsupported,
        })
    }

    /// What is to be sent. An answer to a question that is no longer open does not count.
    fn pcr(&self) -> Result<Pcr, String> {
        let temperature = match self.open.temperature.is_empty() {
            true => None,
            false => optional(&self.temperature)?,
        };
        Ok(Pcr {
            path: self.path.clone(),
            data: self.data.clone(),
            seek: !self.without_data,
            magnetic_form_factors: self.ions.clone(),
            geometry: self.geometry.filter(|_| !self.open.geometry.is_empty()),
            temperature,
            options: self.options()?,
        })
    }

    /// Looks again for what the file leaves open if something it depends on is new.
    fn ask(&mut self, ctx: &egui::Context) {
        if let Some(asking) = &self.asking {
            match asking.try_recv() {
                Ok((beside, open)) => {
                    self.beside = beside;
                    self.open = open;
                }
                Err(TryRecvError::Empty) => return,
                Err(TryRecvError::Disconnected) => {}
            }
            self.asking = None;
        }
        let Ok(options) = self.options() else {
            return;
        };
        let (data, ions) = (self.data.clone(), self.ions.clone());
        let without_data = self.without_data;
        let now = Some((data, without_data, ions, options.pattern, options.radius_mm));
        if self.asked == now {
            return;
        }
        self.asked = now;
        let (sender, receiver) = channel();
        self.asking = Some(receiver);
        let (path, data, ions) = (self.path.clone(), self.data.clone(), self.ions.clone());
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let beside = Beside {
                data: data.as_slice(),
                seek: !without_data,
                magnetic_form_factors: ions.as_deref(),
                ..Beside::default()
            };
            // Why a file cannot be read is told when it is imported.
            let open = control::questions(&path, beside, &options).unwrap_or_default();
            let _ = sender.send((control::data_beside(&path, &options), open));
            ctx.request_repaint();
        });
    }
}

fn optional(text: &str) -> Result<Option<f64>, String> {
    match text.trim() {
        "" => Ok(None),
        text => cells::parse_value(text).map(Some),
    }
}

pub struct App {
    pub session: Session,
    /// For a control file, which is read back.
    reader: Reader,
    chooser: Chooser,
    picked: Receiver<Picked>,
    picks: Sender<Picked>,
    /// Shared with every question for files that is not answered yet.
    dialogs: Arc<()>,
    pub plot: PatternPlot,
    middle: Middle,
    series: series::Series,
    pub solid: structure::Solid,
    pub zone: zone::Body,
    pub side: Side,
    /// The right side is closed.
    folded: bool,
    pub drawer: Drawer,
    pub drawer_open: bool,
    edits: Edits,
    parameters: parameters::Parameters,
    model: model::Model,
    history: history::History,
    sequence: sequence::Sequence,
    maps: density::Maps,
    search: search::Search,
    peaks: peaks::Peaks,
    index: index::Cells,
    waves: waves::Vectors,
    simulate: simulate::Simulate,
    reduction: crystal::Reduction,
    lattice: lattice::Conversion,
    trial: trial::Trying,
    pub fragment: fragment::Fragmenting,
    resolution: resolution::Resolving,
    breadths: williamson_hall::Breadths,
    change: change::Changing,
    groups: groups::Browser,
    planes: planes::Planes,
    reflections: reflections::Table,
    twins: crystal::Twins,
    calculator: calculate::Calculator,
    server: server::Server,
    method: Method,
    /// What the last action came to: whether it failed, and the words.
    notice: Option<(bool, String)>,
    notes: Vec<String>,
    /// Since when something that was asked for is being done.
    busy: Option<Instant>,
    /// Only their number is shown.
    notes_folded: bool,
    /// How many points of the background are looked for.
    found_points: usize,
    /// Why the settings could not be read, for the notes of the project of the command line.
    unread: Option<String>,
    pcr: Option<PcrForm>,
    onto: Option<instrument::Onto>,
    new: Option<create::Form>,
    /// Waits until what was sent is done, as that may change the project.
    wish: Option<Leaving>,
    /// Asks what to do with changes that no file holds.
    asking: Option<Leaving>,
    /// All problems and notes are listed below the verdict.
    problems: bool,
    /// Goes on once the project is saved.
    after_save: Option<Leaving>,
    closing: bool,
    settings: Settings,
    /// What other windows could not save, with the time of it.
    kept: Vec<(PathBuf, SystemTime)>,
    /// The folder of the settings; without one they are forgotten.
    home: Option<PathBuf>,
    find: Option<Find>,
    control_file: Option<control_file::Form>,
    /// The parameter that was found, and whether it still has to come into sight.
    found: Option<(String, bool)>,
    /// What the project was last told is in sight.
    seen: Option<Seen>,
}

pub fn method_choice(ui: &mut Ui, id: &str, method: &mut Method) {
    let combo = egui::ComboBox::from_id_salt(id).width(80.0);
    let combo = combo.selected_text(table::method(*method));
    let response = combo.show_ui(ui, |ui| {
        for choice in [Method::Rietveld, Method::LeBail] {
            ui.selectable_value(method, choice, table::method(choice));
        }
    });
    name(ui.ctx(), response.response.id, id);
}

impl App {
    pub fn new(
        cc: &eframe::CreationContext<'_>,
        input: Option<PathBuf>,
        folder: PathBuf,
        reader: Reader,
        chooser: Chooser,
        home: Option<PathBuf>,
    ) -> Result<Self, String> {
        let render = cc.wgpu_render_state.as_ref();
        let render = render.ok_or("the window has no graphics device")?;
        let ctx = cc.egui_ctx.clone();
        // The font of the window has no ′ or ″, which refusals about f′ and f″ hold.
        let mut fonts = FontDefinitions::default();
        if let Some(window) = fonts.families.get_mut(&FontFamily::Proportional) {
            window.push("Hack".to_owned());
        }
        ctx.set_fonts(fonts);
        let session = Session::start(
            folder.clone(),
            Arc::clone(&reader),
            Some(painter(render)),
            move || ctx.request_repaint(),
        )?;
        let input = input.map(|input| files::to_open(&folder, input));
        let (control, input) = match input {
            Some(input) if control::converts(&input) => (Some(input), None),
            input => (None, input),
        };
        if let Some(input) = input {
            session.send(Action::Open(input), session.view().now(), Subject::Window);
        }
        let (picks, picked) = channel();
        let (settings, unread) = match home.as_deref().map(settings::read) {
            None => (Settings::default(), None),
            Some(Ok(settings)) => (settings, None),
            Some(Err(reason)) => (Settings::default(), Some(reason)),
        };
        Ok(Self {
            session,
            reader,
            chooser,
            picked,
            picks,
            dialogs: Arc::default(),
            plot: PatternPlot::new(render),
            middle: Middle::Pattern,
            series: series::Series::default(),
            solid: structure::Solid::new(render),
            zone: zone::Body::new(render),
            side: Side::Step(Group::Data),
            folded: false,
            drawer: Drawer::Result,
            drawer_open: false,
            edits: Edits::default(),
            parameters: parameters::Parameters::default(),
            model: model::Model::new(render),
            history: history::History::default(),
            sequence: sequence::Sequence::new(render),
            maps: density::Maps::default(),
            search: search::Search::default(),
            peaks: peaks::Peaks::default(),
            index: index::Cells::default(),
            waves: waves::Vectors::default(),
            simulate: simulate::Simulate::default(),
            reduction: crystal::Reduction::default(),
            lattice: lattice::Conversion::default(),
            trial: trial::Trying::default(),
            fragment: fragment::Fragmenting::default(),
            resolution: resolution::Resolving::new(render),
            breadths: williamson_hall::Breadths::new(render),
            change: change::Changing::new(render),
            groups: groups::Browser::default(),
            planes: planes::Planes::default(),
            reflections: reflections::Table::default(),
            twins: crystal::Twins::default(),
            calculator: calculate::Calculator::default(),
            server: server::Server::default(),
            method: Method::Rietveld,
            notice: None,
            notes: unread.iter().cloned().collect(),
            notes_folded: false,
            found_points: background::Find::default().points,
            busy: None,
            unread,
            pcr: control.map(PcrForm::of),
            onto: None,
            new: None,
            wish: None,
            asking: None,
            problems: false,
            after_save: None,
            closing: false,
            settings,
            kept: home.as_deref().map(settings::kept).unwrap_or_default(),
            home,
            find: None,
            control_file: None,
            found: None,
            seen: None,
        })
    }

    /// The angles in sight.
    pub fn range(&self) -> (f64, f64) {
        self.plot.range()
    }

    pub fn look_at(&mut self, from: f64, to: f64) {
        self.plot.zoom(from, to);
    }

    /// Whether nothing more is asked before the window closes.
    pub fn closing(&self) -> bool {
        self.closing
    }

    fn send(&self, action: Action) {
        let base = self.session.view().now();
        self.session.send(action, base, Subject::Window);
    }

    /// Whether a question for files is still open.
    pub fn asks_for_files(&self) -> bool {
        Arc::strong_count(&self.dialogs) > 1
    }

    fn asker(&self, purpose: &Purpose) -> Asker {
        let of_form = |alive: Option<&Arc<()>>| Asker {
            form: Some(alive.map(Arc::downgrade).unwrap_or_default()),
            project: None,
        };
        let project = Some(self.session.view().project());
        match purpose {
            Purpose::NewData
            | Purpose::NewStructures
            | Purpose::Instrument
            | Purpose::KeepInstrument { .. } => of_form(self.new.as_ref().map(|form| &form.alive)),
            Purpose::PcrData | Purpose::PcrIons => {
                of_form(self.pcr.as_ref().map(|form| &form.alive))
            }
            Purpose::ControlFile => of_form(self.control_file.as_ref().map(|form| &form.alive)),
            Purpose::SearchValences(line) => Asker {
                form: Some(line.clone()),
                project,
            },
            // These tools are always there and work on files of their own.
            Purpose::CalculatorCif
            | Purpose::CalculatorMolecule
            | Purpose::CalculatorFile
            | Purpose::ChangeData
            | Purpose::Efficiency
            | Purpose::CrystalData => Asker {
                form: None,
                project: None,
            },
            Purpose::Open
            | Purpose::SaveAs
            | Purpose::Export(_)
            | Purpose::ArchiveFiles
            | Purpose::Combine(_)
            | Purpose::InstrumentOnto
            | Purpose::Pcr
            | Purpose::SequenceFiles
            | Purpose::SequenceList
            | Purpose::SequenceFilesOf { .. }
            | Purpose::SequenceTable
            | Purpose::TableOf { .. }
            | Purpose::SearchList(_)
            | Purpose::SearchPoints(_)
            | Purpose::ExtractedList
            | Purpose::TrialCells
            | Purpose::Coefficients
            | Purpose::Data { .. }
            | Purpose::Resolution { .. }
            | Purpose::Background { .. }
            | Purpose::Phase { .. }
            | Purpose::Intensities { .. }
            | Purpose::Ions
            | Purpose::Irreps { .. }
            | Purpose::ValenceTable
            | Purpose::SurveyFiles => Asker {
                form: None,
                project,
            },
        }
    }

    fn is_there(&self, asker: &Asker) -> bool {
        let form = asker.form.as_ref();
        form.is_none_or(|form| form.strong_count() > 0)
            && asker
                .project
                .is_none_or(|project| project == self.session.view().project())
    }

    fn ask(&self, ctx: &egui::Context, purpose: Purpose) {
        let place = self.session.place();
        let folder = match &purpose {
            Purpose::Instrument | Purpose::KeepInstrument { .. } => self.instruments(),
            _ => place.folder.clone(),
        };
        let question = question(&purpose, &folder, self.session.file().as_deref());
        let base = self.session.view().now();
        let wait = (self.chooser)(question);
        let (picks, ctx) = (self.picks.clone(), ctx.clone());
        let (open, asker) = (Arc::clone(&self.dialogs), self.asker(&purpose));
        let thread = std::thread::Builder::new().name("files".into());
        // Nobody waits for a dialog that is still open when the window closes.
        let _ = thread.spawn(move || {
            let picked = Picked {
                purpose,
                asker,
                base,
                paths: wait(),
                _open: open,
            };
            let _ = picks.send(picked);
            ctx.request_repaint();
        });
    }

    /// The folder for the files of instruments; that of the data if there are no settings.
    fn instruments(&self) -> PathBuf {
        let own = self.home.as_deref().map(create::instruments);
        let own = own.filter(|own| std::fs::create_dir_all(own).is_ok());
        own.unwrap_or_else(|| self.session.place().folder.clone())
    }

    fn take(&mut self, ctx: &egui::Context, picked: Picked) {
        let Picked {
            purpose,
            asker,
            base,
            paths,
            _open,
        } = picked;
        let path = paths.first().filter(|_| self.is_there(&asker)).cloned();
        let Some(path) = path else {
            if matches!(purpose, Purpose::SaveAs) {
                self.after_save = None;
            }
            if let Some(name) = paths.first().and_then(|path| path.file_name()) {
                let name = name.to_string_lossy();
                let text = format!("{name} was not used: what it was chosen for is closed");
                self.notice = Some((true, text));
            }
            return;
        };
        let change = |command| Action::Change(vec![command]);
        let action = match purpose {
            Purpose::Open if control::converts(&path) => {
                self.pcr = Some(PcrForm::of(path));
                return;
            }
            Purpose::Open => Action::Open(path),
            Purpose::SaveAs => match files::as_project(path) {
                Ok(path) => Action::Save(path),
                Err(reason) => {
                    self.after_save = None;
                    self.notice = Some((true, reason));
                    return;
                }
            },
            Purpose::Export(export) => Action::Export(export, path),
            Purpose::ControlFile => {
                let Some(form) = self.control_file.take() else {
                    return;
                };
                match files::as_control_file(path) {
                    Ok(path) => Action::ControlFile(form.of, path),
                    Err(reason) => {
                        self.notice = Some((true, reason));
                        return;
                    }
                }
            }
            Purpose::ArchiveFiles => {
                let is_cif = |path: &PathBuf| {
                    let ending = path.extension();
                    ending.is_some_and(|ending| ending.eq_ignore_ascii_case("cif"))
                };
                let (mut items, mut pictures): (Vec<_>, Vec<_>) =
                    paths.into_iter().partition(is_cif);
                if items.len() > 1 || pictures.len() > 1 {
                    let text = "An archive takes one CIF and one picture";
                    self.notice = Some((true, text.into()));
                    return;
                }
                let (items, picture) = (items.pop(), pictures.pop());
                self.ask(ctx, Purpose::Export(Export::Archive { items, picture }));
                return;
            }
            Purpose::Combine(asked) => Action::Combine(asked, path),
            Purpose::TableOf { job } => Action::Table { job, path },
            Purpose::NewData => {
                if let Some(form) = &mut self.new {
                    form.add_patterns(paths);
                }
                return;
            }
            Purpose::NewStructures => {
                if let Some(form) = &mut self.new {
                    form.add_structures(paths);
                }
                return;
            }
            Purpose::Instrument => {
                if let Some(form) = &mut self.new {
                    form.open_instrument(&path);
                }
                return;
            }
            Purpose::KeepInstrument { .. } => {
                if let Some(form) = &mut self.new {
                    form.keep_instrument(path, self.home.as_deref());
                }
                return;
            }
            Purpose::InstrumentOnto => {
                let view = self.session.view();
                let patterns = &view.snapshot.experiment.patterns;
                let shown = patterns.get(self.plot.pattern).or(patterns.first());
                let pattern = shown.map(|own| own.name.clone()).unwrap_or_default();
                self.onto = instrument::Onto::new(&path, pattern);
                if self.onto.is_none() {
                    let text = "A saved instrument (.json) is for a new refinement";
                    self.notice = Some((true, text.into()));
                }
                return;
            }
            Purpose::Pcr => {
                self.pcr = Some(PcrForm::of(path));
                return;
            }
            Purpose::PcrData => {
                if let Some(form) = &mut self.pcr {
                    form.data = Some(path);
                    form.without_data = false;
                }
                return;
            }
            Purpose::PcrIons => {
                if let Some(form) = &mut self.pcr {
                    form.ions = Some(path);
                }
                return;
            }
            Purpose::SequenceFiles => {
                self.sequence.set_files(paths);
                return;
            }
            Purpose::SequenceList => {
                let patterns = &self.session.view().snapshot.experiment.patterns;
                let names = patterns.iter().map(|member| member.name.clone()).collect();
                let read = FileList::read(&path);
                let taken = read.and_then(|list| self.sequence.set_list(&list, names));
                if let Err(reason) = taken {
                    self.notice = Some((true, reason));
                }
                return;
            }
            Purpose::SequenceFilesOf { pattern } => {
                self.sequence.set_files_of(pattern, paths);
                return;
            }
            Purpose::SequenceTable => {
                self.sequence.table = Some(path);
                return;
            }
            Purpose::SurveyFiles => {
                self.model.atoms.surveyed = paths;
                return;
            }
            Purpose::ValenceTable => {
                self.model.atoms.table = Some(path);
                return;
            }
            Purpose::ExtractedList => {
                self.groups.reflections.file = Some(path);
                return;
            }
            Purpose::TrialCells => {
                self.index.take(&path);
                return;
            }
            Purpose::CrystalData => {
                self.reduction.file = Some(path);
                return;
            }
            Purpose::CalculatorCif => {
                self.calculator.cif = Some(path);
                return;
            }
            Purpose::Coefficients => {
                self.maps.read(path);
                return;
            }
            Purpose::CalculatorFile => {
                self.calculator.file = Some(path);
                return;
            }
            Purpose::CalculatorMolecule => {
                self.calculator.molecule = Some(path);
                return;
            }
            Purpose::ChangeData => {
                self.change.file = Some(path);
                return;
            }
            Purpose::Efficiency => {
                self.change.efficiency = Some(path);
                return;
            }
            Purpose::SearchList(pattern) => {
                if let Some(target) = self.search.form.target_of(pattern.as_deref()) {
                    target.list = Some(path);
                }
                return;
            }
            Purpose::SearchValences(line) => {
                for known in &mut self.search.form.contacts {
                    if let Near::Valences { table, alive, .. } = known
                        && std::ptr::eq(line.as_ptr(), Arc::as_ptr(alive))
                    {
                        *table = Some(path.clone());
                    }
                }
                return;
            }
            Purpose::SearchPoints(pattern) => {
                if let Some(target) = self.search.form.target_of(pattern.as_deref()) {
                    target.points = Some(path);
                }
                return;
            }
            Purpose::Data {
                pattern,
                frame,
                layout,
                min,
                max,
                other,
            } => change(match other {
                Some(Other::List { list, wavelength }) => Command::LoadIntensityList {
                    pattern,
                    path,
                    list: *list,
                    wavelength,
                },
                Some(Other::Energies(detector)) => Command::LoadEnergies {
                    pattern,
                    path,
                    layout,
                    min,
                    max,
                    detector,
                },
                Some(Other::Pairs(pairs)) => Command::LoadPairs {
                    pattern,
                    path,
                    layout,
                    min,
                    max,
                    pairs: *pairs,
                },
                Some(Other::Times(bank)) => Command::LoadData {
                    pattern,
                    path,
                    layout,
                    frame,
                    min,
                    max,
                    time_of_flight: Some(*bank),
                },
                None => Command::LoadData {
                    pattern,
                    path,
                    layout,
                    frame,
                    min,
                    max,
                    time_of_flight: None,
                },
            }),
            Purpose::Resolution { pattern, res, bank } => change(Command::LoadResolution {
                pattern,
                path,
                res,
                bank,
                wavelengths: None,
            }),
            Purpose::Background { pattern } => change(Command::LoadBackground { pattern, path }),
            Purpose::Phase { name } => {
                let stem = path.file_stem().unwrap_or_default().to_string_lossy();
                let name = match name.is_empty() {
                    true => stem.replace(['/', ' '], "_"),
                    false => name,
                };
                change(Command::AddPhase { name, path })
            }
            Purpose::Intensities {
                pattern,
                phase,
                amount,
            } => change(Command::LoadIntensities {
                pattern,
                phase,
                path,
                amount,
            }),
            Purpose::Irreps { phase } => {
                let name = path.file_name().unwrap_or_default().to_string_lossy();
                let read = hrpd_io::text(&path).map_err(|error| error.to_string());
                match read.and_then(|text| Irreps::parse(&text)) {
                    Ok(irreps) => {
                        let irreps = Some((name.into_owned(), irreps));
                        self.model.magnetic.set_irreps(&phase, irreps);
                        self.notice = None;
                    }
                    Err(error) => self.notice = Some((true, format!("{name}: {error}"))),
                }
                return;
            }
            Purpose::Ions => {
                let name = path.file_name().unwrap_or_default().to_string_lossy();
                match hrpd_project::magnetic::ion_table(&path) {
                    Ok(text) => {
                        self.model.magnetic.table = Some((name.into_owned(), text));
                        self.notice = None;
                    }
                    Err(error) => self.notice = Some((true, error)),
                }
                return;
            }
        };
        self.session.send(action, base, Subject::Window);
    }

    fn answers(&mut self) {
        for answer in self.session.answers() {
            let failed = answer.result.is_err();
            match (answer.subject, answer.result) {
                (Subject::Field(edit), Ok(done)) => {
                    self.edits.accept(&edit.key);
                    if !done.notes.is_empty() {
                        self.set_notes(done.notes);
                    }
                }
                (Subject::Field(edit), Err(reason)) => {
                    self.notice = Some((true, format!("{}: {reason}", edit.key)));
                    self.edits.refuse(edit, reason);
                }
                (Subject::Form, Err(reason)) => {
                    if let Some(form) = &mut self.pcr {
                        form.reason = Some(reason);
                        form.sent = false;
                    } else if let Some(form) = &mut self.onto {
                        form.reason = Some(reason);
                        form.sent = false;
                    } else if let Some(form) = &mut self.new {
                        form.reason = Some(reason);
                        form.sent = false;
                    }
                }
                (Subject::Form | Subject::Window, Ok(done)) => {
                    if let Some(form) = done.opened {
                        self.search.form = *form;
                        self.edits.clear();
                        let unread = self.unread.take().into_iter();
                        self.set_notes(unread.chain(done.notes).collect());
                        self.history = history::History::default();
                        self.session.show(Source::Current);
                    } else if !done.notes.is_empty() {
                        self.set_notes(done.notes);
                    }
                    self.pcr = self.pcr.take().filter(|form| !form.sent);
                    self.onto = self.onto.take().filter(|form| !form.sent);
                    self.new = self.new.take().filter(|form| !form.sent);
                    self.notice = done.words.map(|words| (false, words));
                }
                (Subject::Window, Err(reason)) => self.notice = Some((true, reason)),
            }
            if failed {
                self.after_save = None;
            }
        }
    }

    fn save(&mut self, ctx: &egui::Context) {
        match files::project_file(self.session.file().as_deref()) {
            Some(path) => self.send(Action::Save(path)),
            None => self.ask(ctx, Purpose::SaveAs),
        }
    }

    fn leave(&mut self, ctx: &egui::Context, leaving: Leaving) {
        match leaving {
            Leaving::Close => {
                self.closing = true;
                ctx.send_viewport_cmd(ViewportCommand::Close);
            }
            Leaving::Open => self.ask(ctx, Purpose::Open),
            Leaving::Recover => {
                let (path, _) = self.kept.remove(0);
                self.send(Action::Recover(path));
            }
            Leaving::New => self.new = Some(create::Form::new(self.home.as_deref())),
        }
    }

    /// Closing and opening ask first when something would be lost.
    fn consider(&mut self, ctx: &egui::Context) {
        if self.session.pending() {
            return;
        }
        let Some(leaving) = self.wish.take() else {
            return;
        };
        let running = self.session.view().running().is_some();
        match self.session.unsaved() || (leaving == Leaving::Close && running) {
            true => self.asking = Some(leaving),
            false => self.leave(ctx, leaving),
        }
    }

    fn requests(&mut self, ctx: &egui::Context, requests: Vec<Request>) {
        for request in requests {
            match request {
                Request::Files(purpose) => self.ask(ctx, purpose),
                Request::Refuse(reason) => self.notice = Some((true, reason)),
                Request::Parameters(filter) => {
                    self.parameters.filter = filter;
                    self.parameters.only = table::Only::All;
                    self.look_into(Side::All);
                }
                Request::SideBySide => self.go_beside(),
                Request::Peaks => self.look_into(Side::Peaks),
                Request::Draw(phase, mode) => {
                    self.solid.draw(phase, mode);
                    self.middle = Middle::Structure;
                }
            }
        }
    }

    /// The notes make room for what is opened.
    fn set_drawer(&mut self, open: bool) {
        self.notes_folded |= open && !self.drawer_open;
        self.drawer_open = open;
    }

    fn set_notes(&mut self, notes: Vec<String>) {
        self.notes = notes;
        self.notes_folded = false;
    }

    /// The view needs the height of the lower part.
    fn go_beside(&mut self) {
        self.middle = Middle::Series;
        self.set_drawer(false);
    }

    fn look_into(&mut self, side: Side) {
        self.side = side;
        self.folded = false;
        self.found = None;
    }

    fn set(&mut self, settings: Settings) {
        if settings == self.settings {
            return;
        }
        if settings.notation != self.settings.notation {
            // What was typed is in the notation of before.
            self.edits.clear();
        }
        self.settings = settings;
        let kept = (self.home.as_deref()).map(|home| settings::write(home, &self.settings));
        if let Some(Err(reason)) = kept {
            self.notice = Some((true, reason));
        }
    }

    fn go(&mut self, ctx: &egui::Context, view: &View, go: Go) {
        match go {
            Go::New => self.wish = Some(Leaving::New),
            Go::Open => self.wish = Some(Leaving::Open),
            Go::Save => self.save(ctx),
            Go::SaveAs => self.ask(ctx, Purpose::SaveAs),
            Go::Pcr => self.ask(ctx, Purpose::Pcr),
            Go::Refine => self.send(Action::Refine(self.method)),
            Go::Cancel => self.session.cancel(),
            Go::Undo => self.send(Action::Undo),
            Go::Redo => self.send(Action::Redo),
            Go::Whole => self.plot.whole(),
            Go::Side(side) => self.look_into(side),
            Go::Structure => self.middle = Middle::Structure,
            Go::Zone => self.middle = Middle::Zone,
            Go::SideBySide => self.go_beside(),
            Go::Drawer(drawer) => {
                self.drawer = drawer;
                self.set_drawer(true);
            }
            Go::Notation(notation) => self.set(Settings {
                notation,
                ..self.settings.clone()
            }),
            Go::Language(language) => self.set(Settings {
                language,
                ..self.settings.clone()
            }),
            Go::Parameter(name) => {
                if let Some(row) = view.rows.iter().find(|row| row.name == name) {
                    self.look_into(Side::Step(row.group));
                    self.found = Some((name, true));
                }
            }
        }
        ctx.request_repaint();
    }

    fn finding(&mut self, ctx: &egui::Context, view: &View, colors: &Colors) {
        let Some(find) = &mut self.find else {
            return;
        };
        let words = (self.settings.notation, self.settings.language);
        let (chosen, open) = find.show(ctx, view, words, colors);
        if !open {
            self.find = None;
        }
        if let Some(go) = chosen {
            self.go(ctx, view, go);
        }
    }

    fn notation(&mut self, ui: &mut Ui) {
        let mut settings = self.settings.clone();
        let text = format!("Notation: {}", settings.notation.word());
        let menu = ui.menu_button(text, |ui| {
            for notation in Notation::ALL {
                let choice = ui.radio_value(&mut settings.notation, notation, notation.word());
                choice.on_hover_text(notation.widths());
            }
            ui.label("Files and the AI client keep hrpd.");
            ui.separator();
            ui.label("Explanations in");
            for language in Language::ALL {
                ui.radio_value(&mut settings.language, language, language.word());
            }
        });
        let about = "Names and units of the values on the screen";
        menu.response.on_hover_text(about);
        self.set(settings);
    }

    fn bar(&mut self, ui: &mut Ui, view: &View, place: &Place, colors: &Colors) {
        let ctx = ui.ctx().clone();
        let patterns = &view.snapshot.experiment.patterns;
        let some = !patterns.is_empty();
        let running = view.running();
        ui.horizontal(|ui| {
            let new = ui.button("New…");
            if new
                .on_hover_text("From data and structures (Ctrl+N)")
                .clicked()
            {
                self.wish = Some(Leaving::New);
                ctx.request_repaint();
            }
            if ui.button("Open…").clicked() {
                self.wish = Some(Leaving::Open);
                ctx.request_repaint();
            }
            if ui.add_enabled(some, Button::new("Save")).clicked() {
                self.save(&ctx);
            }
            if ui.add_enabled(some, Button::new("Save as…")).clicked() {
                self.ask(&ctx, Purpose::SaveAs);
            }
            ui.menu_button("Import", |ui| {
                if ui.button("FullProf PCR…").clicked() {
                    self.ask(&ctx, Purpose::Pcr);
                }
                if ui
                    .add_enabled(some, Button::new("Instrument (.instprm, .prm, .irf)…"))
                    .clicked()
                {
                    self.ask(&ctx, Purpose::InstrumentOnto);
                }
                if ui
                    .add_enabled(some, Button::new("CIF as a phase…"))
                    .on_hover_text(STRUCTURES_ARE)
                    .clicked()
                {
                    self.ask(
                        &ctx,
                        Purpose::Phase {
                            name: String::new(),
                        },
                    );
                }
            });
            ui.add_enabled_ui(some, |ui| {
                ui.menu_button("Export", |ui| {
                    if ui.button("Report…").clicked() {
                        self.ask(&ctx, Purpose::Export(Export::Report));
                    }
                    let about = "The whole refinement as one CIF for an archive or a journal: \
                                 phases with bonds and angles, data, curves, reflections; a \
                                 name in .html or .tex gives a report to read and print";
                    if ui.button("Archive or structure report…").on_hover_text(about).clicked() {
                        let (items, picture) = (None, None);
                        self.ask(&ctx, Purpose::Export(Export::Archive { items, picture }));
                    }
                    let about = "First choose a CIF with what is not known here, such as the \
                                 authors, the temperature and the instrument, for a report also \
                                 or only a picture of the structure. A block of the CIF named \
                                 like a pattern or a phase goes to the block of that";
                    let button = ui.button("The same with items of a CIF or a picture…");
                    if button.on_hover_text(about).clicked() {
                        self.ask(&ctx, Purpose::ArchiveFiles);
                    }
                    let about = "The project for FullProf, with its data beside it; first it is \
                                 told what such a file cannot say";
                    if ui.button("PCR file for FullProf…").on_hover_text(about).clicked() {
                        let of = Arc::clone(&view.snapshot);
                        self.control_file = Some(control_file::Form::new(&ctx, of, Arc::clone(&self.reader)));
                    }
                    if ui.button("Correlation matrix…").clicked() {
                        self.ask(&ctx, Purpose::Export(Export::Correlations));
                    }
                    let drawn = self.session.place().density.clone();
                    let text = match &drawn {
                        Some(drawn) => format!("Density: {}…", drawn.name()),
                        None => "Density map…".to_owned(),
                    };
                    let about = "The map calculated under Density of the Result, or its peaks as \
                                 text";
                    let button = ui.add_enabled(drawn.is_some(), Button::new(text));
                    if (button.on_hover_text(about))
                        .on_disabled_hover_text("Calculate one under Density of the Result first")
                        .clicked()
                    {
                        self.ask(&ctx, Purpose::Export(Export::Density));
                    }
                    let cut = self.session.place().section.clone();
                    let text = match &cut {
                        Some(cut) => format!("Density: {}…", cut.plane()),
                        None => "Density: plane…".to_owned(),
                    };
                    let button = ui.add_enabled(cut.is_some(), Button::new(text));
                    let about = "The contour lines drawn under Density of the Result, or the \
                                 values in the plane as text";
                    if (button.on_hover_text(about))
                        .on_disabled_hover_text("Draw a plane under Density of the Result first")
                        .clicked()
                    {
                        self.ask(&ctx, Purpose::Export(Export::Section));
                    }
                    let shown = self.session.shown();
                    // It may still be of the project before.
                    let shown = (shown.as_ref())
                        .filter(|shown| shown.snapshot.opening == view.project());
                    let seen = shown.and_then(|shown| self.plot.seen(shown));
                    let button = ui.add_enabled(seen.is_some(), egui::Button::new("Plot image…"));
                    let about =
                        "The pattern, range and scale that the plot shows now, as a picture or a drawing of lines";
                    if button.on_hover_text(about).clicked()
                        && let Some(seen) = seen
                    {
                        self.ask(&ctx, Purpose::Export(Export::Plot(seen)));
                    }
                    for (index, member) in patterns.iter().enumerate() {
                        let pattern = &member.name;
                        ui.separator();
                        let curves = Export::Curves {
                            pattern: pattern.clone(),
                        };
                        let data = Export::Data {
                            pattern: pattern.clone(),
                        };
                        if ui.button(format!("Curves of {pattern}…")).clicked() {
                            self.ask(&ctx, Purpose::Export(curves));
                        }
                        let text = format!("Iterations of {pattern}…");
                        let about = "The calculated pattern at the start and after every iteration \
                                     of the last refinement, one column each";
                        if ui.button(text).on_hover_text(about).clicked() {
                            let cycles = Export::Cycles {
                                pattern: pattern.clone(),
                            };
                            self.ask(&ctx, Purpose::Export(cycles));
                        }
                        let is_list = IntensityList::of(&member.setup).is_some();
                        for phase in member.setup.phases.iter().filter(|_| is_list) {
                            let name = &phase.name;
                            let text = format!("Merged reflections of {name} in {pattern}…");
                            let about = "The means over the equivalent reflections, as a table or as \
                                         a list to load again";
                            if ui.button(text).on_hover_text(about).clicked() {
                                let merged = Export::Merged {
                                    pattern: pattern.clone(),
                                    phase: name.clone(),
                                };
                                self.ask(&ctx, Purpose::Export(merged));
                            }
                        }
                        if !is_list && Axis::of(&member.setup) != Axis::Distance {
                            let text = format!("Reflections of {pattern}…");
                            let about = "Positions, widths, F² observed and calculated, size and strain, \
                                         as a table or as CIF, or the magnetic structure factors";
                            if ui.button(text).on_hover_text(about).clicked() {
                                let reflections = Export::Reflections {
                                    pattern: pattern.clone(),
                                    phase: None,
                                };
                                self.ask(&ctx, Purpose::Export(reflections));
                            }
                            for phase in &member.setup.phases {
                                let name = &phase.name;
                                let own = view.snapshot.extracted().get(index);
                                if own.is_some_and(|own| own.iter().any(|r| r.phase == *name)) {
                                    let text =
                                        format!("Overlapping intensities: {name} in {pattern}…");
                                    let about = "The intensities of the Le Bail fit, summed where \
                                                 reflections overlap: a list for a search";
                                    if ui.button(text).on_hover_text(about).clicked() {
                                        let overlapping = Export::Overlapping {
                                            pattern: pattern.clone(),
                                            phase: name.clone(),
                                        };
                                        self.ask(&ctx, Purpose::Export(overlapping));
                                    }
                                }
                                let text = format!("Structure solution: {name} in {pattern}…");
                                let about = "The observed F² of this phase as input of Superflip, with \
                                             what EDMA needs to find the atoms in its result, or \
                                             of SHELXS";
                                if ui.button(text).on_hover_text(about).clicked() {
                                    let reflections = Export::Reflections {
                                        pattern: pattern.clone(),
                                        phase: Some(name.clone()),
                                    };
                                    self.ask(&ctx, Purpose::Export(reflections));
                                }
                                if Axis::of(&member.setup) == Axis::Angle {
                                    let text =
                                        format!("XLENS as from FullProf: {name} in {pattern}…");
                                    let about = "The intensities in the .pow that FullProf itself \
                                                 writes, which differs from the manual of XLENS: \
                                                 the sum of a group and not its root, the groups \
                                                 numbered from 1, no widths. The .pow of Structure \
                                                 solution keeps to the manual";
                                    if ui.button(text).on_hover_text(about).clicked() {
                                        let pow = Export::FullProfPow {
                                            pattern: pattern.clone(),
                                            phase: name.clone(),
                                        };
                                        self.ask(&ctx, Purpose::Export(pow));
                                    }
                                }
                            }
                        }
                        if ui.button(format!("Data of {pattern}…")).clicked() {
                            self.ask(&ctx, Purpose::Export(data));
                        }
                        let by_angle = |own: &Member| {
                            matches!(own.setup.radiation, Radiation::XRay { .. })
                                && Axis::of(&own.setup) == Axis::Angle
                        };
                        let others = patterns.iter().filter(|other| {
                            other.name != *pattern && by_angle(member) && by_angle(other)
                        });
                        for other in others {
                            let reference = &other.name;
                            let text = format!("Resonance in {pattern} against {reference}…");
                            let about = "What f′ and f″ change in the first, near an absorption \
                                         edge, taken from the model and from the data of the second";
                            if ui.button(text).on_hover_text(about).clicked() {
                                let difference = Export::AnomalousDifference {
                                    pattern: pattern.clone(),
                                    reference: reference.clone(),
                                };
                                self.ask(&ctx, Purpose::Export(difference));
                            }
                        }
                        if !view.snapshot.peaks(pattern).is_empty()
                            && ui.button(format!("Peaks of {pattern}…")).clicked()
                        {
                            let pattern = pattern.clone();
                            self.ask(&ctx, Purpose::Export(Export::Peaks { pattern }));
                        }
                        if matches!(Axis::of(&member.setup), Axis::Angle | Axis::Time) {
                            let button = ui.button(format!("Widths of {pattern}…"));
                            let about = "What the instrument gives, without the sizes and strains \
                                         of the phases, as a resolution file for other samples";
                            if button.on_hover_text(about).clicked() {
                                let pattern = pattern.clone();
                                self.ask(&ctx, Purpose::Export(Export::Widths { pattern }));
                            }
                        }
                        if Axis::of(&member.setup) == Axis::Distance {
                            let button = ui.button(format!("Pairs of {pattern}…"));
                            let about = "The pairs of atoms whose peaks make the G(r): distance, \
                                         atoms, number, area and width, up to the distance you give";
                            if button.on_hover_text(about).clicked() {
                                self.look_into(Side::Reflections);
                            }
                        }
                        for phase in &member.setup.phases {
                            let average = match phase.modulated {
                                Some(_) => ", average structure",
                                None => "",
                            };
                            let text = format!("CIF of {} in {pattern}{average}…", phase.name);
                            if ui.button(text).clicked() {
                                let structure = Export::Structure {
                                    pattern: pattern.clone(),
                                    phase: phase.name.clone(),
                                };
                                self.ask(&ctx, Purpose::Export(structure));
                            }
                        }
                    }
                });
            });
            ui.separator();
            let steps = view.steps();
            for (word, sign, action, to, about) in [
                ("Undo", "↶", Action::Undo, steps.undo, Some(steps.at)),
                ("Redo", "↷", Action::Redo, steps.redo, steps.redo),
            ] {
                let button = ui.add_enabled(to.is_some() && running.is_none(), Button::new(sign));
                name(ui.ctx(), button.id, word);
                let line = view.lines.iter().find(|line| Some(line.revision) == about);
                let keys = match action {
                    Action::Undo => "Ctrl+Z",
                    _ => "Ctrl+Shift+Z",
                };
                let button = button.on_hover_ui(|ui| {
                    let about = line.map(|line| line.all(self.settings.notation));
                    let about = about.unwrap_or_default();
                    ui.label(format!("{word} ({keys}): {about}"));
                });
                if button.clicked() {
                    self.send(action);
                }
            }
            ui.separator();
            method_choice(ui, "method", &mut self.method);
            let ready = some && running.is_none();
            let refine = ui.add_enabled(ready, Button::new("Refine"));
            if refine.on_hover_text("Ctrl+R").clicked() {
                self.send(Action::Refine(self.method));
            }
            if !place.stages.is_empty() && place.opened.is_some_and(|id| view.at(id).is_some()) {
                ui.add_enabled_ui(ready, |ui| {
                    ui.menu_button("Stages", |ui| {
                        ui.label("Frees what the input file says and refines");
                        let free = |stage: &Vec<(String, State)>| {
                            let states = stage.iter().cloned();
                            let free =
                                states.map(|(name, state)| Command::SetState { name, state });
                            free.collect::<Vec<_>>()
                        };
                        if place.stages.len() > 1 && ui.button("All in order").clicked() {
                            let all = place.stages.iter().map(free).collect();
                            self.send(Action::Stages(all, self.method));
                        }
                        for (index, stage) in place.stages.iter().enumerate() {
                            let text = format!("{}: {}", index + 1, summary::stage(stage));
                            if ui.button(text).clicked() {
                                self.send(Action::Stage(free(stage), self.method));
                            }
                        }
                    });
                });
            }
            let find = ui.button("Find").on_hover_text(
                "Parameters and commands by any name, also those of FullProf and GSAS-II (Ctrl+K)",
            );
            if find.clicked() {
                self.find = Some(Find::default());
            }
            self.notation(ui);
            ui.menu_button("Tools", |ui| {
                if ui.button("Structure in 3D").clicked() {
                    self.middle = Middle::Structure;
                }
                if ui.button("Brillouin zone").clicked() {
                    self.middle = Middle::Zone;
                }
                for tools in tools() {
                    ui.separator();
                    for (tool, text, _) in tools {
                        if ui.button(text).clicked() {
                            self.look_into(tool);
                        }
                    }
                }
            });
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                let (text, color) = match &place.server {
                    None => ("AI: off".to_owned(), colors.muted),
                    Some(serving) => (format!("AI: port {}", serving.port), colors.good),
                };
                if ui.link(colored(text, color)).clicked() {
                    self.look_into(Side::Ai);
                }
                let file = self.session.file();
                let file = file.as_ref().and_then(|file| file.file_name());
                let file = file.map(|file| file.to_string_lossy()).unwrap_or_default();
                let mark = if self.session.unsaved() {
                    " (not saved)"
                } else {
                    ""
                };
                ui.add(egui::Label::new(format!("{file}{mark}")).truncate());
                match self.session.pending() {
                    false => self.busy = None,
                    true => {
                        let since = *self.busy.get_or_insert_with(Instant::now);
                        match AT_ONCE.checked_sub(since.elapsed()) {
                            Some(left) => ui.ctx().request_repaint_after(left),
                            None => _ = ui.label("Working…"),
                        }
                    }
                }
            });
        });
    }

    /// What the last refinement is worth, before any number.
    fn state(&mut self, ui: &mut Ui, view: &View, shown: Option<&Shown>, colors: &Colors) {
        if let Some(job) = view.running() {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label(summary::progress(job));
                if ui.button("Cancel").on_hover_text("Esc").clicked() {
                    self.session.cancel();
                }
            });
            return;
        }
        let judged = match shown.and_then(|shown| shown.judged.as_ref()) {
            None => {
                ui.label(colored("Not refined yet", colors.muted));
                return;
            }
            Some(Err(reason)) => {
                let place = self.session.place();
                let mut params = view.snapshot.params.values();
                let staged = !place.stages.is_empty()
                    && place.opened.is_some_and(|id| view.at(id).is_some())
                    && !params.any(|param| matches!(param.state, State::Free { .. }));
                let next = match staged {
                    true => ". The input file says what to free: press Stages",
                    false => "",
                };
                ui.label(colored(format!("⚠ {reason}{next}"), colors.critical));
                return;
            }
            Some(Ok(judged)) => judged,
        };
        let verdict = &judged.verdict;
        let cancelled = summary::cancelled(judged, view.refinement.as_ref());
        ui.horizontal_wrapped(|ui| {
            let sign = if self.problems { "▾" } else { "▸" };
            let mut list = |ui: &mut Ui, text: &str, color| {
                let link = ui.link(colored(format!("{text} {sign}"), color));
                if link.on_hover_text("Lists all problems and notes").clicked() {
                    self.problems = !self.problems;
                }
            };
            let color = summary::color(verdict.kind, colors);
            match verdict.kind {
                _ if cancelled => {
                    ui.label(colored(summary::CANCELLED, colors.notice));
                }
                Grade::Problems => list(ui, &verdict.text, color),
                _ => {
                    ui.label(colored(&verdict.text, color));
                }
            }
            if let Some(count) = summary::count(judged).filter(|_| !cancelled) {
                ui.label("·");
                list(ui, &count, color);
            }
            if !judged.notes.is_empty() {
                ui.label("·");
                list(ui, &counted(judged.notes.len(), "note"), colors.muted);
            }
            let (rwp, chi2) = summary::values(judged);
            let language = self.settings.language;
            let (of, ink) = match summary::rejected(judged) {
                true => ("rejected run: ", colors.muted),
                false => ("", colors.ink),
            };
            ui.label(colored(format!("· {of}{rwp}"), ink))
                .on_hover_text(words::RWP.text(language));
            if let Some(chi2) = chi2 {
                ui.label(colored(format!("· {chi2}"), ink))
                    .on_hover_text(words::CHI2.text(language));
            }
            if shown.is_some_and(|shown| shown.moved) {
                let text = "· of the last fit: the model was changed since";
                ui.label(colored(text, colors.warning));
            }
        });
        let mut wanted = None;
        if self.problems {
            if let Some(texts) = self.settings.notation.texts() {
                ui.label(colored(texts, colors.muted));
            }
            for problem in judged.problems.iter().filter(|_| !cancelled) {
                let text = RichText::new(format!("• {}", problem.text));
                let there = result::leading(ui, view, self.settings.notation, problem, text);
                wanted = there.or(wanted);
            }
            for note in &judged.notes {
                ui.label(colored(format!("• {note}"), colors.muted));
            }
        }
        if let Some(target) = wanted {
            self.go_to(ui.ctx(), view, &target, 0.0);
        }
    }

    /// True if a refinement is to start, once the fields have sent what was typed.
    fn shortcuts(&mut self, ctx: &egui::Context, view: &View) -> bool {
        let asked = self.asking.is_some()
            || self.pcr.is_some()
            || self.onto.is_some()
            || self.new.is_some()
            || self.find.is_some()
            || self.control_file.is_some();
        if asked || egui::Popup::is_any_open(ctx) {
            return false;
        }
        let some = !view.snapshot.experiment.patterns.is_empty();
        let idle = view.running().is_none();
        let pressed = |modifiers, key| ctx.input_mut(|input| input.consume_key(modifiers, key));
        if some && pressed(Modifiers::COMMAND, Key::S) {
            self.save(ctx);
        }
        if pressed(Modifiers::COMMAND, Key::N) {
            self.wish = Some(Leaving::New);
        }
        if pressed(Modifiers::COMMAND, Key::O) {
            self.wish = Some(Leaving::Open);
        }
        if pressed(Modifiers::COMMAND, Key::K) {
            self.find = Some(Find::default());
        }
        for (step, key) in crate::steps::NUMBERED.into_iter().zip(KEYS) {
            if pressed(Modifiers::COMMAND, key) {
                self.look_into(Side::Step(step));
            }
        }
        if pressed(Modifiers::COMMAND, Key::J) {
            self.set_drawer(!self.drawer_open);
        }
        // A text field has its own undo, Home and Escape.
        if !ctx.text_edit_focused() {
            let steps = view.steps();
            // The one with more modifiers first: the other would take it too.
            if pressed(Modifiers::COMMAND | Modifiers::SHIFT, Key::Z) {
                if idle && steps.redo.is_some() {
                    self.send(Action::Redo);
                }
            } else if pressed(Modifiers::COMMAND, Key::Z) && idle && steps.undo.is_some() {
                self.send(Action::Undo);
            }
            if pressed(Modifiers::NONE, Key::Home) {
                self.plot.whole();
            }
            if !idle && pressed(Modifiers::NONE, Key::Escape) {
                self.session.cancel();
            }
        }
        let refine = some && idle && pressed(Modifiers::COMMAND, Key::R);
        if refine && let Some(field) = ctx.memory(|memory| memory.focused()) {
            ctx.memory_mut(|memory| memory.surrender_focus(field));
        }
        refine
    }

    /// At the foot of the window: they come and go by themselves, and nothing above may move away
    /// from under the pointer.
    fn messages(&mut self, ui: &mut Ui, colors: &Colors) {
        if let Some((failed, words)) = self.notice.clone() {
            ui.horizontal(|ui| {
                let close = ui.button("×");
                name(ui.ctx(), close.id, "Dismiss");
                if close.clicked() {
                    self.notice = None;
                }
                let text = match failed {
                    true => colored(format!("⚠ {words}"), colors.critical),
                    false => colored(words, colors.muted),
                };
                ui.add(egui::Label::new(text).wrap());
            });
        }
        if let Some((path, written)) = self.kept.first() {
            let name = path.file_stem().unwrap_or_default().to_string_lossy();
            let name = name.rsplit_once('-').map_or(&*name, |(name, _)| name);
            let text = format!(
                "hrpd ended without being closed {}. What was not saved of “{name}” is kept.",
                ago(*written)
            );
            ui.horizontal_wrapped(|ui| {
                ui.label(colored(format!("⚠ {text}"), colors.warning));
                if ui.button("Open what was kept").clicked() {
                    self.wish = Some(Leaving::Recover);
                }
                let later = ui.button("Later");
                if later
                    .on_hover_text("It is offered again at the next start.")
                    .clicked()
                {
                    self.kept.remove(0);
                }
            });
        }
        if !self.notes.is_empty() {
            ui.horizontal(|ui| {
                ui.strong("Notes");
                let words = match self.notes_folded {
                    true => format!("Show {}", counted(self.notes.len(), "note")),
                    false => "Fold".into(),
                };
                if ui.button(words).clicked() {
                    self.notes_folded = !self.notes_folded;
                }
                if ui.button("Close the notes").clicked() {
                    self.notes.clear();
                    self.unread = None;
                }
            });
            if self.notes_folded {
                return;
            }
            let scroll = egui::ScrollArea::vertical().max_height(110.0);
            scroll.show(ui, |ui| {
                ui.set_min_width(ui.available_width());
                for note in &self.notes {
                    ui.label(format!("• {note}"));
                }
            });
        }
    }

    /// Whether another snapshot was asked for beside the one that is shown.
    fn overlay(&self, ui: &mut Ui, shown: &Shown) -> bool {
        let Some(SnapshotId { revision, .. }) = shown.wanted.against else {
            return false;
        };
        let refused = match &shown.overlay {
            Some(Err(reason)) => Some(reason),
            _ => self.plot.no_other.as_ref(),
        };
        ui.label(match refused {
            Some(reason) => format!("Snapshot {revision} is not drawn: {reason}"),
            None => format!("Overlaid with snapshot {revision}"),
        });
        if ui.button("End the overlay").clicked() {
            self.session.overlay(None);
        }
        true
    }

    fn save_picture(&mut self, ctx: &egui::Context) {
        let made = match self.middle {
            Middle::Zone => self.zone.picture(),
            _ => self.solid.picture(),
        };
        match made {
            Ok(file) => self.ask(ctx, Purpose::Export(Export::Picture(file))),
            Err(reason) => self.notice = Some((true, reason)),
        }
    }

    fn curves(&mut self, ui: &mut Ui, view: &View, shown: Option<&Arc<Shown>>, colors: &Colors) {
        let Some(shown) = shown else {
            ui.centered_and_justified(|ui| ui.spinner());
            return;
        };
        let patterns = &shown.snapshot.experiment.patterns;
        if patterns.is_empty() {
            self.middle = Middle::Pattern;
            ui.centered_and_justified(|ui| {
                ui.label("Start a new refinement, open an input file or a project, or import a FullProf PCR file.");
            });
            return;
        }
        self.plot.pattern = self.plot.pattern.min(patterns.len() - 1);
        if self.middle == Middle::Series {
            let mut requests = Vec::new();
            ui.horizontal_wrapped(|ui| {
                self.middle.choose(ui);
                self.series.bar(ui, self.sequence.patterns(), &mut requests);
            });
            ui.horizontal_wrapped(|ui| {
                self.series.combine(ui, &mut requests);
            });
            let axis = Axis::of(&patterns[self.plot.pattern].setup);
            self.series.show(ui, colors, self.sequence.asked(), axis);
            self.requests(ui.ctx(), requests);
            return;
        }
        if self.middle == Middle::Structure {
            ui.horizontal_wrapped(|ui| {
                self.middle.choose(ui);
                self.solid.bar(ui, view, shown, &self.session);
                if ui.button("Save picture…").clicked() {
                    self.save_picture(ui.ctx());
                }
                if let Some(export) = self.solid.alone() {
                    let button = ui.button("Export these arrows…");
                    let about = "for VESTA or FullProf Studio: the atoms and what this mode does";
                    if button.on_hover_text(about).clicked() {
                        self.ask(ui.ctx(), Purpose::Export(export));
                    }
                }
            });
            let now = view.now();
            let (session, fragment) = (&self.session, &mut self.fragment);
            if (self.solid).show(ui, colors, session, now, fragment) {
                self.side = Side::Fragment;
                self.folded = false;
            }
            return;
        }
        if self.middle == Middle::Zone {
            ui.horizontal_wrapped(|ui| {
                self.middle.choose(ui);
                self.zone.bar(ui, &shown.values);
                if ui.button("Save picture…").clicked() {
                    self.save_picture(ui.ctx());
                }
            });
            self.zone.show(ui, colors);
            return;
        }
        ui.horizontal_wrapped(|ui| {
            self.middle.choose(ui);
            if patterns.len() > 1 {
                let combo = egui::ComboBox::from_id_salt("pattern").width(60.0);
                let combo = combo.selected_text(&patterns[self.plot.pattern].name);
                let response = combo.show_ui(ui, |ui| {
                    for (index, member) in patterns.iter().enumerate() {
                        ui.selectable_value(&mut self.plot.pattern, index, &member.name);
                    }
                });
                name(ui.ctx(), response.response.id, "pattern");
            }
            let is_list = Axis::of(&patterns[self.plot.pattern].setup) == Axis::Number;
            let series = [
                ("observed", colors.observed),
                ("calculated", colors.calculated),
                ("background", colors.background),
            ];
            let series = series.map(|(word, color)| (word.to_owned(), color));
            let other = self.plot.other.as_ref();
            let other = other.map(|(id, _)| (format!("snapshot {}", id.revision), colors.other));
            let series = series.into_iter().chain(other);
            for (visible, (word, color)) in self.plot.visible.iter_mut().zip(series) {
                if is_list && word == "background" {
                    continue;
                }
                let size = egui::vec2(12.0, ui.spacing().interact_size.y);
                let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
                let painter = ui.painter();
                match &*word {
                    _ if word == "observed" || is_list && color == colors.other => {
                        painter.circle_filled(rect.center(), 3.0, color);
                    }
                    _ => {
                        let line = egui::Stroke::new(2.0, color);
                        painter.hline(rect.x_range(), rect.center().y, line);
                    }
                }
                ui.toggle_value(visible, word);
            }
            if !is_list && self.plot.smoothing.is_some() {
                // One word, so that the line stays with its name where the bar breaks.
                ui.label("—\u{a0}smoothed");
            }
            if !is_list
                && !shown
                    .snapshot
                    .excluded(&patterns[self.plot.pattern].name)
                    .is_empty()
            {
                let size = egui::vec2(16.0, ui.spacing().interact_size.y);
                let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
                let square = egui::Rect::from_center_size(rect.center(), egui::Vec2::splat(14.0));
                ui.painter().rect_filled(square, 0.0, colors.shade);
                ui.painter()
                    .circle_filled(square.center(), 3.0, colors.excluded);
                ui.label("excluded points");
            }
            ui.separator();
            let mut root = self.plot.scale == Scale::SquareRoot;
            if ui.toggle_value(&mut root, "√ scale").changed() {
                self.plot.scale = match root {
                    true => Scale::SquareRoot,
                    false => Scale::Linear,
                };
            }
            if self.plot.has_spacings() {
                let axis = self.plot.data.axis;
                let combo = egui::ComboBox::from_id_salt("plot axis").width(50.0);
                let combo = combo.selected_text(self.plot.across.word(axis));
                let chosen = combo.show_ui(ui, |ui| {
                    for across in Across::ALL {
                        let word = across.title(axis);
                        ui.selectable_value(&mut self.plot.across, across, word);
                    }
                });
                let about = "What the curves are drawn over";
                let response = chosen.response.on_hover_text(about);
                name(ui.ctx(), response.id, "plot axis");
            }
            // What is marked has to be marked in what is changed.
            let present = shown.wanted.source == Source::Current;
            let regions = present && !is_list;
            let marks = |drag| {
                matches!(
                    drag,
                    Drag::Exclude | Drag::Points | Drag::Broad | Drag::Peaks
                )
            };
            let listed = self.side == Side::Peaks && !self.folded;
            let hidden = self.plot.drag == Drag::Peaks && !listed;
            if !regions && marks(self.plot.drag) || hidden {
                self.plot.drag = Drag::Zoom;
            }
            for (drag, word, about) in [
                (
                    Drag::Move,
                    "move",
                    "Dragging moves the curves; otherwise it zooms",
                ),
                (
                    Drag::Exclude,
                    "exclude",
                    "Dragging marks a region whose points count nowhere",
                ),
                (
                    Drag::Points,
                    "background points",
                    "A click places a point of the background, dragging moves it, Shift+click \
                     removes it. The first two take the place of the polynomial",
                ),
                (
                    Drag::Broad,
                    "broad peak",
                    "Dragging from one foot of a broad peak to the other, as amorphous material \
                     makes it, adds it to the background",
                ),
                (
                    Drag::Peaks,
                    "peaks",
                    "A click adds a peak to the list or chooses the one that is there, \
                     Shift+click removes it",
                ),
            ] {
                if is_list && matches!(drag, Drag::Points | Drag::Broad)
                    || drag == Drag::Peaks && !listed
                {
                    continue;
                }
                let mut on = self.plot.drag == drag;
                let toggle = egui::Button::selectable(on, word);
                let toggle = ui.add_enabled(regions || !marks(drag), toggle);
                if toggle.on_hover_text(about).clicked() {
                    on = !on;
                    self.plot.drag = if on { drag } else { Drag::Zoom };
                }
            }
            if ui.button("Whole pattern").clicked() {
                self.plot.whole();
            }
            if ui.button("Fit height").clicked() {
                self.plot.fit_height();
            }
        });
        ui.horizontal(|ui| {
            let wanted = self.session.wanted();
            let source = match shown.wanted.source {
                Source::Current => None,
                Source::Revision(id) => Some(format!("Snapshot {}", id.revision)),
                Source::Fit => Some("The last refinement".into()),
                Source::File { file, .. } => Some(format!("File {file} of the series")),
            };
            if let Some(source) = source {
                ui.label(colored(
                    format!("⚠ {source}, not the present model"),
                    colors.warning,
                ));
                if ui.button("Show the present model").clicked() {
                    self.session.show(Source::Current);
                }
                self.overlay(ui, shown);
            } else if let Some(at) = shown.wanted.step {
                let text = at.text();
                ui.label(colored(text, colors.muted));
                self.overlay(ui, shown);
            } else if self.overlay(ui, shown) {
            } else if view.refinement.as_ref().is_some_and(rejected) {
                let text = "Show the refinement that was not kept";
                if ui.button(text).clicked() {
                    self.session.show(Source::Fit);
                }
                let freed = match &shown.judged {
                    Some(Ok(judged)) if !summary::cancelled(judged, view.refinement.as_ref()) => {
                        still_free(&judged.last_freed, &view.snapshot)
                    }
                    _ => Vec::new(),
                };
                if !freed.is_empty() && view.running().is_none() {
                    let button = ui.button("Fix the last freed parameters");
                    let button = button.on_hover_ui(|ui| {
                        let experiment = &view.snapshot.experiment;
                        let shown = |name| self.settings.notation.of(experiment, name).name;
                        let names: Vec<String> = freed.iter().map(|name| shown(name)).collect();
                        ui.label(names.join("\n"));
                    });
                    if button.clicked() {
                        let fix = freed.into_iter().map(|name| Command::SetState {
                            name,
                            state: State::Fixed,
                        });
                        self.send(Action::Change(fix.collect()));
                    }
                }
            }
            let failed = |job: &hrpd_project::JobStatus| {
                job.snapshot.opening == view.project()
                    && matches!(job.end, Some(hrpd_project::End::Failed(_)))
            };
            let refused = shown.curves.is_err() || view.job.as_ref().is_some_and(failed);
            if shown.lacks_length && refused && ui.button("Give the scattering length").clicked() {
                self.look_into(Side::Part(Part::Scattering));
            }
            if wanted.at_rest() != shown.wanted.at_rest() {
                ui.spinner();
                ui.label("calculating");
            }
            if self.plot.drag == Drag::Points {
                let most = egui::DragValue::new(&mut self.found_points).range(2..=100);
                let most = ui.add(most.prefix("up to "));
                name(ui.ctx(), most.id, "most background points");
                let about = "Replaces the points by the lowest places of the data in the range \
                             that is shown, one for each of as many parts of it, without those \
                             where a part lies within a peak";
                if ui.button("Find points").on_hover_text(about).clicked() {
                    let (from, to) = self.plot.range();
                    let how = background::Find {
                        from: Some(from),
                        to: Some(to),
                        points: self.found_points,
                        ..background::Find::default()
                    };
                    let snapshot = &view.snapshot;
                    let pattern = &snapshot.experiment.patterns[self.plot.pattern].name;
                    match background::pick_found(snapshot, pattern, how) {
                        Ok(commands) => self.send(Action::Change(commands)),
                        Err(reason) => self.notice = Some((true, reason)),
                    }
                }
                let text = match self.plot.first {
                    Some(_) => "One more point starts the background; Esc drops this one",
                    // The place under the pointer needs the room.
                    None if self.plot.readout.is_empty() => {
                        "Click: new point · drag: move · Shift+click: remove"
                    }
                    None => "",
                };
                if !text.is_empty() {
                    ui.label(colored(text, colors.muted));
                }
            }
            if self.plot.drag == Drag::Broad && self.plot.readout.is_empty() {
                let text = "Drag from one foot of the broad peak to the other";
                ui.label(colored(text, colors.muted));
            }
            if self.plot.drag == Drag::Peaks && self.plot.readout.is_empty() {
                let text = "Click: new peak, or choose it · Shift+click: remove";
                ui.label(colored(text, colors.muted));
            }
            if self.plot.left_view {
                let text = "⚠ The calculated curve left the view";
                ui.label(colored(text, colors.warning));
                if ui.button("Fit height").clicked() {
                    self.plot.fit_height();
                }
            }
            let text = match self.plot.readout.as_str() {
                "" => " ",
                text => text,
            };
            ui.add(egui::Label::new(text).truncate());
        });
        self.plot.pointed = match &view.beside.pointed {
            Some(Pointed {
                target: Target::Range { pattern, range },
                words,
                ..
            }) if *pattern == patterns[self.plot.pattern].name => Some((*range, words.clone())),
            _ => None,
        };
        let pattern = &patterns[self.plot.pattern].name;
        if self.plot.drag == Drag::Points {
            let points = background::points(&view.snapshot, pattern);
            self.plot.set_points(points.unwrap_or_default());
        }
        let peaks = view.snapshot.peaks(pattern);
        let marked = !self.folded && shown.wanted.source == Source::Current;
        self.plot.peaks = match self.side {
            Side::Peaks if marked => self.peaks.marks(pattern, peaks),
            Side::Index if marked => self.index.marks(view.indexed(), pattern, peaks),
            Side::Waves if marked => self.waves.marks(view.vectors(), pattern, peaks),
            _ => Vec::new(),
        };
        self.plot.smoothing = match self.side {
            Side::Peaks if !self.folded => self.peaks.smoothing().ok().flatten(),
            _ => None,
        };
        let member = &view.snapshot.experiment.patterns[self.plot.pattern];
        self.plot.emissions = match self.side {
            Side::Peaks if !self.folded => {
                (self.peaks.emissions(&member.setup)).unwrap_or_default()
            }
            _ => Vec::new(),
        };
        self.plot.trial = match self.side {
            Side::Trial if !self.folded => self.trial.row(&view.snapshot, &member.name),
            _ => None,
        };
        self.plot.show(ui, shown);
        if let Some(pick) = self.plot.peak.take()
            && let Some(command) = self.peaks.picked(pattern, peaks, pick)
        {
            let action = Action::Change(vec![command]);
            let base = view.now();
            self.session.send(action, base, Subject::Window);
        }
        if let Some(pick) = self.plot.picked.take() {
            let snapshot = &view.snapshot;
            match background::pick(snapshot, pattern, pick) {
                Ok(commands) if commands.is_empty() => {}
                Ok(commands) => {
                    let action = Action::Change(commands);
                    self.session
                        .send(action, SnapshotId::of(snapshot), Subject::Window);
                }
                Err(reason) => self.notice = Some((true, reason)),
            }
        }
        if let Some(region) = self.plot.marked.take() {
            let snapshot = &view.snapshot;
            let commands = match self.plot.drag {
                Drag::Broad => background::add_peak(snapshot, pattern, region),
                _ => {
                    let mut regions = snapshot.excluded(pattern).to_vec();
                    regions.push(region);
                    let pattern = pattern.clone();
                    Ok(vec![Command::SetExcluded { pattern, regions }])
                }
            };
            match commands {
                Ok(commands) => {
                    let action = Action::Change(commands);
                    self.session
                        .send(action, SnapshotId::of(snapshot), Subject::Window);
                }
                Err(reason) => self.notice = Some((true, reason)),
            }
        }
    }

    fn steps(&mut self, ui: &mut Ui, view: &View, place: &Place, colors: &Colors) {
        let desk = Desk {
            session: &self.session,
            edits: &mut self.edits,
            view,
            colors,
            notation: self.settings.notation,
            language: self.settings.language,
            found: self.found.as_ref().map(|(name, new)| (&**name, *new)),
        };
        let mut requests = Vec::new();
        if steps::list(ui, &desk, place, &mut self.side, &mut requests) {
            self.folded = false;
            self.found = None;
        }
        self.requests(&ui.ctx().clone(), requests);
    }

    fn title(&self) -> &'static str {
        let tool = tools()
            .into_iter()
            .flatten()
            .find(|(tool, ..)| *tool == self.side);
        match self.side {
            Side::Step(step) => crate::steps::words(step).1,
            Side::All => "Every parameter",
            Side::Search
            | Side::Peaks
            | Side::Index
            | Side::Waves
            | Side::Lattice
            | Side::Trial
            | Side::Fragment
            | Side::Resolution
            | Side::WilliamsonHall
            | Side::Change
            | Side::Groups
            | Side::Simulate
            | Side::Crystal
            | Side::Planes
            | Side::Reflections
            | Side::Twins
            | Side::Calculator
            | Side::Ai
            | Side::Part(_) => tool.map_or("", |(.., text)| text),
        }
    }

    fn side(&mut self, ui: &mut Ui, view: &View, place: &Place, colors: &Colors) {
        ui.horizontal(|ui| {
            ui.strong(self.title());
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                let fold = ui.button("⏵");
                name(ui.ctx(), fold.id, "Close the side");
                self.folded = fold.on_hover_text("More room for the curves").clicked();
            });
        });
        ui.separator();
        let mut desk = Desk {
            session: &self.session,
            edits: &mut self.edits,
            view,
            colors,
            notation: self.settings.notation,
            language: self.settings.language,
            found: self.found.as_ref().map(|(name, new)| (&**name, *new)),
        };
        let mut requests = Vec::new();
        let mut target = None;
        match self.side {
            Side::Step(step) => {
                let pattern = self.plot.pattern;
                let model = &mut self.model;
                steps::show(ui, &mut desk, place, step, model, pattern, &mut requests);
            }
            Side::All => self.parameters.show(ui, &mut desk, place, &mut requests),
            Side::Search => self.search.show(ui, &desk, &mut requests),
            Side::Peaks => {
                let pattern = self.plot.pattern;
                self.peaks.show(ui, &mut desk, pattern, &mut requests);
            }
            Side::Index => match self.index.show(ui, &desk, self.plot.pattern) {
                None => {}
                Some(index::Next::Peaks) => self.side = Side::Peaks,
                Some(index::Next::Summary) => requests.push(Request::Files(Purpose::TrialCells)),
            },
            Side::Waves => match self.waves.show(ui, &mut desk, self.plot.pattern) {
                None => {}
                Some(waves::Next::Peaks) => self.side = Side::Peaks,
                Some(waves::Next::Moments(phase, waves)) => {
                    self.model.magnetic.offer(&phase, &waves);
                    self.side = Side::Part(Part::Magnetic);
                }
                Some(waves::Next::Zone(phase, waves)) => {
                    self.zone.offer(&phase, waves);
                    self.middle = Middle::Zone;
                }
            },
            Side::Simulate => {
                let pattern = self.plot.pattern;
                whole(ui, |ui| {
                    self.simulate.show(ui, &desk, pattern, &mut requests)
                });
            }
            Side::Crystal => self.reduction.show(ui, &desk, &mut requests),
            Side::Lattice => {
                let pattern = self.plot.pattern;
                whole(ui, |ui| {
                    self.lattice.show(ui, &desk, pattern, &mut requests)
                });
            }
            Side::Resolution => {
                let pattern = self.plot.pattern;
                whole(ui, |ui| {
                    self.resolution.show(ui, &desk, pattern, &mut requests)
                });
            }
            Side::WilliamsonHall => {
                let pattern = self.plot.pattern;
                whole(ui, |ui| {
                    self.breadths.show(ui, &desk, pattern, &mut requests)
                });
            }
            Side::Change => {
                let seen = (self.plot.pattern, self.plot.range());
                whole(ui, |ui| self.change.show(ui, &desk, seen, &mut requests));
            }
            Side::Fragment => whole(ui, |ui| {
                self.fragment.show(ui, &desk, self.solid.choice());
            }),
            Side::Trial => whole(ui, |ui| self.trial.show(ui, &desk, self.plot.pattern)),
            Side::Groups => {
                let pattern = self.plot.pattern;
                self.groups.show(ui, &desk, pattern, &mut requests);
            }
            Side::Planes => {
                let (pattern, reduction) = (self.plot.pattern, &self.reduction);
                let planes = &mut self.planes;
                whole(ui, |ui| {
                    planes.show(ui, &desk, pattern, || reduction.file(), &mut requests);
                });
            }
            Side::Reflections => {
                let seen = (self.plot.pattern, self.plot.range());
                target = self.reflections.show(ui, &desk, seen, &mut requests);
            }
            Side::Twins => self.twins.show(ui, &desk, &mut requests),
            Side::Calculator => self.calculator.show(ui, &desk, &mut requests),
            Side::Ai => self.server.show(ui, &desk, place),
            Side::Part(part) => {
                let (pattern, model) = (self.plot.pattern, &mut self.model);
                steps::part(ui, &mut desk, part, model, pattern, &mut requests);
            }
        }
        if let Some(target) = target {
            self.go_to(ui.ctx(), view, &target, 0.0);
        }
        if let Some((_, new)) = &mut self.found {
            *new = false;
        }
        self.requests(&ui.ctx().clone(), requests);
    }

    fn drawers(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            for (drawer, text) in DRAWERS {
                let open = self.drawer_open && self.drawer == drawer;
                let word = ui.selectable_label(open, text);
                if word.on_hover_text("Ctrl+J opens and closes it").clicked() {
                    self.drawer = drawer;
                    self.set_drawer(!open);
                }
            }
        });
    }

    fn drawer(&mut self, ui: &mut Ui, view: &View, shown: Option<&Arc<Shown>>, colors: &Colors) {
        let desk = Desk {
            session: &self.session,
            edits: &mut self.edits,
            view,
            colors,
            notation: self.settings.notation,
            language: self.settings.language,
            found: self.found.as_ref().map(|(name, new)| (&**name, *new)),
        };
        let mut requests = Vec::new();
        match self.drawer {
            Drawer::Result => {
                let wanted = {
                    let shown = shown.map(|shown| &**shown);
                    result::show(ui, &desk, shown, &mut self.maps, &mut requests)
                };
                if let Some(target) = wanted {
                    self.go_to(ui.ctx(), view, &target, 0.0);
                }
            }
            Drawer::History => self.history.show(ui, &desk),
            Drawer::Series => self.sequence.show(ui, &desk, &mut requests),
        }
        self.requests(&ui.ctx().clone(), requests);
    }

    fn import(&mut self, ctx: &egui::Context, colors: &Colors) {
        let Some(mut form) = self.pcr.take() else {
            return;
        };
        form.ask(ctx);
        // What the file leaves open changes the height, and a click would miss.
        if form.asking.is_some() && !form.known {
            self.pcr = Some(form);
            return;
        }
        form.known = true;
        let mut open = true;
        let mut wanted = None;
        let modal = egui::Modal::new(egui::Id::unique("pcr")).show(ctx, |ui| {
            ui.set_width(520.0);
            ui.heading("Import a FullProf PCR file");
            let file = form.path.file_name().unwrap_or_default();
            ui.add(egui::Label::new(file.to_string_lossy()).truncate())
                .on_hover_text(form.path.display().to_string());
            egui::Grid::new("pcr form")
                .num_columns(2)
                .spacing([10.0, 8.0])
                .show(ui, |ui| {
                    ui.label("Data file");
                    ui.horizontal(|ui| {
                        if ui.button("Choose data…").clicked() {
                            wanted = Some(Purpose::PcrData);
                        }
                        ui.label(form.data_words());
                        let some = form.beside.iter().any(Option::is_some);
                        if (form.data.is_some() || some && !form.without_data)
                            && ui.button("Without data").clicked()
                        {
                            form.data = None;
                            form.without_data = true;
                        }
                    });
                    ui.end_row();
                    ui.label("Magnetic form factors");
                    ui.horizontal(|ui| {
                        if ui.button("Choose table…").clicked() {
                            wanted = Some(Purpose::PcrIons);
                        }
                        let file = form.ions.as_ref().and_then(|path| path.file_name());
                        let file = file.map(|file| file.to_string_lossy().into_owned());
                        ui.label(file.unwrap_or("for phases with moments".into()));
                    });
                    ui.end_row();
                    for (label, hint, text) in [
                        ("Pattern number", "all", &mut form.pattern),
                        ("Radius (mm)", "not given", &mut form.radius),
                    ] {
                        ui.label(label);
                        let edit = egui::TextEdit::singleline(text).hint_text(hint);
                        let response = ui.add(edit.desired_width(100.0));
                        name(ui.ctx(), response.id, label);
                        ui.end_row();
                    }
                    let remarks = |ui: &mut Ui, remarks: &[String]| {
                        for remark in remarks {
                            ui.label("");
                            ui.add(egui::Label::new(colored(remark, colors.muted)).wrap());
                            ui.end_row();
                        }
                    };
                    if !form.open.geometry.is_empty() {
                        ui.label("How the sample was held");
                        ui.horizontal(|ui| {
                            for (geometry, text) in [
                                (None, "not given"),
                                (Some(Geometry::Plate), "flat plate"),
                                (Some(Geometry::Capillary), "capillary"),
                            ] {
                                ui.radio_value(&mut form.geometry, geometry, text);
                            }
                        });
                        ui.end_row();
                        remarks(ui, &form.open.geometry);
                    }
                    if !form.open.temperature.is_empty() {
                        let label = "Sample temperature (K)";
                        ui.label(label);
                        let edit = egui::TextEdit::singleline(&mut form.temperature);
                        let edit = edit.hint_text("not given").desired_width(100.0);
                        let response = ui.add(edit);
                        name(ui.ctx(), response.id, label);
                        ui.end_row();
                        remarks(ui, &form.open.temperature);
                    }
                });
            ui.checkbox(
                &mut form.drop_unsupported,
                "Leave out what is not supported, and say so in the notes",
            );
            if let Some(reason) = &form.reason {
                ui.label(colored(format!("⚠ {reason}"), colors.critical));
            }
            ui.horizontal(|ui| {
                if ui
                    .add_enabled(!form.sent, Button::new("Import file"))
                    .clicked()
                {
                    match form.pcr() {
                        Ok(pcr) => {
                            form.sent = true;
                            form.reason = None;
                            let base = self.session.view().now();
                            self.session.send(Action::Pcr(pcr), base, Subject::Form);
                        }
                        Err(reason) => form.reason = Some(reason),
                    }
                }
                if ui.button("Do not import").clicked() {
                    open = false;
                }
            });
        });
        if open && !left(&modal) {
            self.pcr = Some(form);
        }
        if let Some(purpose) = wanted {
            self.ask(ctx, purpose);
        }
    }

    fn write_control_file(&mut self, ctx: &egui::Context, colors: &Colors) {
        let Some(form) = &mut self.control_file else {
            return;
        };
        match form.show(ctx, colors) {
            control_file::Step::Stay => {}
            control_file::Step::Write => self.ask(ctx, Purpose::ControlFile),
            control_file::Step::Close => self.control_file = None,
        }
    }

    fn onto(&mut self, ctx: &egui::Context, colors: &Colors) {
        let Some(form) = &mut self.onto else {
            return;
        };
        let snapshot = &self.session.view().snapshot;
        let patterns = snapshot.experiment.patterns.iter();
        let patterns: Vec<String> = patterns.map(|own| own.name.clone()).collect();
        match form.show(ctx, colors, &patterns) {
            None => {}
            Some(instrument::Wanted::Close) => self.onto = None,
            Some(instrument::Wanted::Import {
                given,
                path,
                pattern,
            }) => {
                let action = Action::Instrument {
                    given,
                    path,
                    pattern,
                };
                self.session
                    .send(action, SnapshotId::of(snapshot), Subject::Form);
            }
        }
    }

    fn create(&mut self, ctx: &egui::Context, colors: &Colors) {
        let Some(form) = &mut self.new else {
            return;
        };
        match form.show(ctx, colors, self.settings.wavelength) {
            None => {}
            Some(create::Wanted::Close) => self.new = None,
            Some(create::Wanted::Files(purpose)) => self.ask(ctx, purpose),
            Some(create::Wanted::Create(new)) => {
                self.set(Settings {
                    wavelength: new.wavelength,
                    ..self.settings.clone()
                });
                let base = self.session.view().now();
                self.session.send(Action::New(new), base, Subject::Form);
            }
        }
    }

    fn question(&mut self, ctx: &egui::Context) {
        let Some(leaving) = self.asking else {
            return;
        };
        let mut answer = None;
        let modal = egui::Modal::new(egui::Id::unique("unsaved")).show(ctx, |ui| {
            ui.set_width(380.0);
            ui.heading(match leaving {
                Leaving::Close => "Close hrpd?",
                Leaving::Open => "Open another project?",
                Leaving::Recover => "Open what was kept?",
                Leaving::New => "Start a new refinement?",
            });
            if let Some(job) = self.session.view().running() {
                let what = match job.kind {
                    Kind::Refinement | Kind::Sequence => "refinement",
                    Kind::Search | Kind::Index | Kind::Waves => "search",
                    Kind::Compare => "comparison",
                    Kind::Survey => "survey of structures",
                };
                ui.label(format!(
                    "A {what} is running. It is cancelled and its result is lost."
                ));
            }
            if self.session.unsaved() {
                ui.label("Changes since the last save are lost unless you save them.");
            }
            ui.add_space(6.0);
            ui.horizontal(|ui| {
                let unsaved = self.session.unsaved();
                if unsaved && ui.button("Save first").clicked() {
                    answer = Some(true);
                }
                let text = match unsaved {
                    true => "Do not save",
                    false => "Go on",
                };
                if ui.button(text).clicked() {
                    answer = Some(false);
                }
                if ui.button("Stay here").clicked() {
                    self.asking = None;
                }
            });
        });
        match answer {
            Some(true) => {
                self.asking = None;
                self.after_save = Some(leaving);
                self.save(ctx);
            }
            Some(false) => {
                self.asking = None;
                self.leave(ctx, leaving);
            }
            None if modal.should_close() => self.asking = None,
            None => {}
        }
    }
}

fn still_free(names: &[String], snapshot: &Snapshot) -> Vec<String> {
    let free = |name: &&String| {
        let param = snapshot.params.get(*name);
        param.is_some_and(|param| matches!(param.state, State::Free { .. }))
    };
    names.iter().filter(free).cloned().collect()
}

fn rejected(job: &hrpd_project::JobStatus) -> bool {
    use hrpd_project::End::Refined;
    matches!(
        &job.end,
        Some(Refined {
            committed: None,
            ..
        })
    )
}

fn question(purpose: &Purpose, folder: &Path, opened: Option<&Path>) -> Question {
    let new = |rest: &str| Some(files::new_name(opened, rest));
    let ask = |title, new| Question {
        title,
        folder: folder.to_owned(),
        new,
        ..Question::default()
    };
    match purpose {
        Purpose::Open => Question {
            kinds: vec![
                ("project or input file", files::OPENED),
                ("any file", &["*"]),
            ],
            ..ask("Open a project", None)
        },
        Purpose::SaveAs => Question {
            kinds: vec![("project", files::PROJECT)],
            ..ask("Save the project", new(".h5"))
        },
        Purpose::Export(Export::Report) => ask("Export the report", new("-report.txt")),
        Purpose::Export(Export::Archive { .. }) => Question {
            kinds: vec![
                ("CIF", &["cif"]),
                ("report in HTML", &["html"]),
                ("report in LaTeX", &["tex"]),
            ],
            ..ask("Export the archive or report", new("-archive.cif"))
        },
        Purpose::ControlFile => Question {
            kinds: vec![("PCR file", &["pcr"])],
            ..ask("Write a PCR file", new(".pcr"))
        },
        Purpose::ArchiveFiles => Question {
            kinds: vec![
                (
                    "CIF or picture",
                    &["cif", "png", "jpg", "jpeg", "svg", "pdf"],
                ),
                ("any file", &["*"]),
            ],
            many: true,
            ..ask("Choose the CIF of further items, a picture or both", None)
        },
        Purpose::Export(Export::Correlations) => {
            ask("Export the correlation matrix", new("-correlations.txt"))
        }
        Purpose::Export(Export::Density) => Question {
            kinds: vec![
                ("map", &["ccp4", "map", "mrc"]),
                ("VESTA", &["grd"]),
                ("peaks", &["txt"]),
                ("Dysnomia, structure factors", &["mem"]),
                ("Dysnomia, settings", &["prf"]),
                ("GFourier, input", &["inp"]),
                ("GFourier, coefficients", &["fou"]),
            ],
            ..ask("Export the density", new("-density.ccp4"))
        },
        Purpose::Export(Export::Survey) => Question {
            kinds: vec![("table", &["csv"])],
            ..ask("Write the survey of structures", new("-survey.csv"))
        },
        Purpose::Export(Export::ValenceMap) => Question {
            kinds: vec![
                ("map", &["ccp4", "map", "mrc"]),
                ("VESTA", &["grd"]),
                ("minima", &["txt"]),
            ],
            ..ask("Export the bond valence map", new("-valence-map.ccp4"))
        },
        Purpose::Export(Export::Section) => Question {
            kinds: [DRAWINGS, &[("values", &["txt"])]].concat(),
            ..ask("Export the plane", new("-plane.png"))
        },
        Purpose::Export(Export::Reflections {
            phase: Some(phase), ..
        }) => Question {
            kinds: vec![
                ("Superflip", &["inflip"]),
                ("EDMA", &["edma"]),
                ("SHELXS, crystal", &["ins"]),
                ("SIR97, crystal", &["sir"]),
                ("SHELXS and SIR97, |F|²", &["hkl"]),
                ("XLENS, crystal", &["cdr"]),
                ("XLENS, intensities", &["pow"]),
            ],
            ..ask(
                "Export to solve the structure",
                new(&format!("-{phase}.inflip")),
            )
        },
        Purpose::Export(Export::FullProfPow { phase, .. }) => Question {
            kinds: vec![("XLENS, intensities", &["pow"])],
            ..ask(
                "Export for XLENS as FullProf does",
                new(&format!("-{phase}.pow")),
            )
        },
        Purpose::Export(Export::Overlapping { phase, .. }) => Question {
            kinds: vec![("intensities", &["int"])],
            ..ask(
                "Export the overlapping intensities",
                new(&format!("-{phase}-overlapping.int")),
            )
        },
        Purpose::Export(Export::Merged { phase, .. }) => Question {
            kinds: vec![
                ("table", &["txt"]),
                ("intensities", &["int"]),
                ("SHELXS, crystal", &["ins"]),
                ("SIR97, crystal", &["sir"]),
                ("SHELXS and SIR97, |F|²", &["hkl"]),
            ],
            ..ask(
                "Export the merged reflections",
                new(&format!("-{phase}-merged.txt")),
            )
        },
        Purpose::Export(Export::Reflections { pattern, .. }) => Question {
            kinds: vec![
                ("table", &["txt"]),
                ("CIF", &["cif"]),
                ("magnetic structure factors", &["mstf"]),
            ],
            ..ask(
                "Export the reflections",
                new(&format!("-{pattern}-reflections.txt")),
            )
        },
        Purpose::Export(Export::Curves { pattern }) => Question {
            kinds: vec![
                ("table", &["txt"]),
                ("Igor", &["itx"]),
                ("KaleidaGraph", &["tsv"]),
            ],
            ..ask("Export the curves", new(&format!("-{pattern}-curves.txt")))
        },
        Purpose::Export(Export::Cycles { pattern }) => ask(
            "Export the iterations",
            new(&format!("-{pattern}-iterations.txt")),
        ),
        Purpose::Export(Export::CyclesOfFile { file, pattern, .. }) => ask(
            "Export the iterations of a file",
            new(&format!("-{pattern}-file-{file}-iterations.txt")),
        ),
        Purpose::Export(Export::Data { pattern }) => {
            ask("Export the data", new(&format!("-{pattern}.xye")))
        }
        Purpose::Export(Export::Simulated { pattern, .. }) => ask(
            "Write simulated data",
            new(&format!("-{pattern}-simulated.xye")),
        ),
        Purpose::Export(Export::SimulatedCrystal { pattern, .. }) => ask(
            "Write simulated reflections",
            new(&format!("-{pattern}-simulated.hkl")),
        ),
        Purpose::Export(Export::AnomalousDifference { pattern, reference }) => ask(
            "Export the anomalous difference",
            new(&format!("-{pattern}-against-{reference}.txt")),
        ),
        Purpose::Export(Export::Peaks { pattern }) => Question {
            kinds: vec![
                ("table", &["txt"]),
                ("DICVOL", &["dic"]),
                ("TREOR", &["tre"]),
                ("ITO", &["ito"]),
                ("McMaille", &["mcm"]),
                ("CRYSFIRE", &["cdt"]),
            ],
            ..ask("Export the peaks", new(&format!("-{pattern}-peaks.txt")))
        },
        Purpose::Export(Export::Pairs { pattern, .. }) => {
            ask("Export the pairs", new(&format!("-{pattern}-pairs.txt")))
        }
        Purpose::Export(Export::Widths { pattern }) => Question {
            kinds: vec![("FullProf", &["irf"])],
            ..ask("Export the widths", new(&format!("-{pattern}.irf")))
        },
        Purpose::Export(Export::Drawing { .. }) => Question {
            kinds: vec![
                ("VESTA", &["vesta"]),
                ("FullProf Studio", &["fst"]),
                ("magnetic CIF", &["mcif"]),
                ("SCHAKAL", &["sch"]),
                ("STRUPLO", &["dat"]),
            ],
            ..ask("Export a drawing", new("-structure.vesta"))
        },
        Purpose::Export(Export::Shape { .. }) => Question {
            kinds: vec![("SHAPE", &["dat"])],
            ..ask("Export polyhedra for SHAPE", new("-shape.dat"))
        },
        Purpose::Export(Export::Structure { phase, .. }) => Question {
            kinds: vec![
                ("CIF", &["cif"]),
                ("magnetic CIF", &["mcif"]),
                ("CaRIne", &["ace"]),
                ("PowderCell", &["cel"]),
                ("STRUCTURE TIDY", &["stin"]),
            ],
            ..ask("Export the structure", new(&format!("-{phase}.cif")))
        },
        Purpose::Export(Export::Plot(_)) => Question {
            kinds: DRAWINGS.to_vec(),
            ..ask("Export the plot", new("-plot.png"))
        },
        Purpose::NewData => Question {
            many: true,
            ..ask("Choose the data", None)
        },
        Purpose::NewStructures => Question {
            kinds: vec![("structure", STRUCTURES), ("any file", &["*"])],
            many: true,
            ..ask("Choose the structures", None)
        },
        Purpose::Instrument => Question {
            kinds: vec![("instrument", INSTRUMENTS_AND_OWN), ("any file", &["*"])],
            ..ask("Open an instrument", None)
        },
        Purpose::InstrumentOnto => Question {
            kinds: vec![
                ("instrument", &INSTRUMENTS_AND_OWN[1..]),
                ("any file", &["*"]),
            ],
            ..ask("Import the values of an instrument", None)
        },
        Purpose::KeepInstrument { name } => {
            let name = match &**name {
                "" => "instrument".to_owned(),
                name => name.replace(['/', '\\'], "_"),
            };
            Question {
                kinds: vec![("instrument", &["json"])],
                ..ask("Save the instrument", Some(format!("{name}.json")))
            }
        }
        Purpose::Pcr => Question {
            kinds: vec![
                ("FullProf PCR", &["pcr", "PCR"]),
                ("search or refinement", &["cfl", "CFL"]),
                ("any file", &["*"]),
            ],
            ..ask("Import a FullProf PCR file", None)
        },
        Purpose::Phase { .. } => Question {
            kinds: vec![("structure", STRUCTURES), ("any file", &["*"])],
            ..ask("Add a phase", None)
        },
        Purpose::PcrData | Purpose::Data { .. } | Purpose::ChangeData => {
            ask("Choose the data", None)
        }
        Purpose::Efficiency => ask("Choose the efficiencies", None),
        Purpose::SurveyFiles => Question {
            many: true,
            kinds: vec![("structure", &["cif", "CIF"]), ("any file", &["*"])],
            ..ask("Choose the structures", None)
        },
        Purpose::SequenceFiles | Purpose::SequenceFilesOf { .. } => Question {
            many: true,
            ..ask("Choose the files of the series", None)
        },
        Purpose::SequenceList => ask("Choose the list of the data files", None),
        Purpose::SequenceTable | Purpose::TableOf { .. } => {
            ask("Write the results to", new("-sequence.csv"))
        }
        Purpose::Resolution { .. } => ask("Choose the resolution file", None),
        Purpose::Background { .. } => ask("Choose the measured background", None),
        Purpose::Export(Export::Picture(_)) => Question {
            kinds: vec![("PNG picture", &["png"]), ("bitmap", &["bmp"])],
            ..ask("Save the picture", new("-3d.png"))
        },
        Purpose::Export(Export::Cif(_)) => ask("Write the structure", new("-molecule.cif")),
        Purpose::Export(Export::Stack { .. }) => Question {
            kinds: vec![
                ("CIF", &["cif"]),
                ("VESTA", &["vesta"]),
                ("FullProf Studio", &["fst"]),
            ],
            ..ask("Write the structure", new("-stack.cif"))
        },
        Purpose::Export(Export::Rod(_)) => Question {
            kinds: vec![("text", &["txt"]), ("table", &["csv"])],
            ..ask("Write the rod", new("-rod.txt"))
        },
        Purpose::Export(Export::Layers(_)) => Question {
            kinds: vec![
                ("PNG picture", &["png"]),
                ("bitmap", &["bmp"]),
                ("intensities", &["txt"]),
            ],
            ..ask("Write the picture", new("-plane.png"))
        },
        Purpose::Export(Export::Plane(..)) => Question {
            kinds: [DRAWINGS, &[("reflections", &["txt"])]].concat(),
            ..ask("Write the plane", new("-reciprocal.png"))
        },
        Purpose::Export(Export::Resolution(_)) => Question {
            kinds: vec![("resolution file", &["irf"]), ("instrument", &["json"])],
            ..ask("Write the widths", new("-resolution.irf"))
        },
        Purpose::Export(Export::WilliamsonHall(_)) => Question {
            kinds: vec![
                ("Williamson-Hall", &["whp"]),
                ("average of size and strain", &["ass"]),
            ],
            ..ask("Write the points", new(".whp"))
        },
        Purpose::Export(Export::Changed(_)) => ask("Write the new data", new("-changed.xye")),
        Purpose::Combine(asked) => {
            let title = "Write the new data";
            let hdf5 = |file: &PathBuf| hrpd_io::is_hdf5(file).unwrap_or(false);
            let nexus = ("NXazint1d with the wavelength", &["h5"][..]);
            let text = ("text", &["xye"][..]);
            match asked.files.iter().any(hdf5) {
                true => Question {
                    kinds: vec![nexus, text],
                    ..ask(title, new("-combined.h5"))
                },
                false => ask(title, new("-combined.xye")),
            }
        }
        Purpose::Export(Export::CrystalList(_)) => ask("Write the merged list", new("-merged.txt")),
        Purpose::Export(Export::PowderList(_)) => ask("Write as a powder", new("-powder.int")),
        Purpose::Intensities { .. }
        | Purpose::SearchList(_)
        | Purpose::CrystalData
        | Purpose::ExtractedList => ask("Choose the list of intensities", None),
        Purpose::SearchPoints(_) => ask("Choose the points of the profile", None),
        Purpose::Coefficients => ask("Choose the coefficients or the map", None),
        Purpose::TrialCells => Question {
            kinds: vec![("CRYSFIRE", &["sum", "SUM"]), ("any file", &["*"])],
            ..ask("Choose the summary with the cells", None)
        },
        Purpose::CalculatorCif => Question {
            kinds: vec![("CIF", &["cif", "CIF"]), ("any file", &["*"])],
            ..ask("Choose the structure", None)
        },
        Purpose::CalculatorFile => Question {
            kinds: vec![("any file", &["*"])],
            ..ask("Choose the file", None)
        },
        Purpose::CalculatorMolecule => Question {
            kinds: vec![
                (
                    "molecule",
                    &[
                        "xyz", "mol", "sdf", "pdb", "cif", "CIF", "txt", "res", "ins",
                    ],
                ),
                ("any file", &["*"]),
            ],
            ..ask("Choose the molecule", None)
        },
        Purpose::ValenceTable | Purpose::SearchValences(_) => Question {
            kinds: vec![
                ("CIF or text", &["cif", "CIF", "txt"]),
                ("any file", &["*"]),
            ],
            ..ask("Choose the table of bond valence parameters", None)
        },
        Purpose::Irreps { .. } => ask("Choose the representations", None),
        Purpose::Ions | Purpose::PcrIons => ask("Choose the table of magnetic form factors", None),
    }
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut Ui, _: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        self.answers();
        // What was sent before may put another project here.
        while !self.session.pending()
            && let Ok(picked) = self.picked.try_recv()
        {
            self.take(&ctx, picked);
        }
        if ctx.input(|input| input.viewport().close_requested()) && !self.closing {
            ctx.send_viewport_cmd(ViewportCommand::CancelClose);
            self.wish = Some(Leaving::Close);
        }
        if let Some(leaving) = self.after_save
            && !self.session.unsaved()
        {
            self.after_save = None;
            self.leave(&ctx, leaving);
        }
        let view = self.session.view();
        let place = self.session.place();
        let shown = self.session.shown();
        let colors = colors(ui.visuals().dark_mode);
        let refine = self.shortcuts(&ctx, &view);

        egui::Panel::top("bar").show(ui, |ui| {
            ui.add_space(4.0);
            self.bar(ui, &view, &place, &colors);
            self.ai(ui, &view, &place, &colors);
            self.state(ui, &view, shown.as_deref(), &colors);
            ui.add_space(2.0);
        });
        match self.drawer_open {
            false => {
                let closed = egui::Panel::bottom("drawer closed").resizable(false);
                closed.show(ui, |ui| self.drawers(ui));
            }
            true => {
                let most = (ui.available_height() - PLOT_HEIGHT).max(DRAWER_HEIGHT);
                let open = egui::Panel::bottom("drawer").resizable(true);
                let open = open.default_size(290.0).size_range(DRAWER_HEIGHT..=most);
                open.show(ui, |ui| {
                    self.drawers(ui);
                    ui.separator();
                    // What is in it must not change its height.
                    let rest = ui.available_rect_before_wrap();
                    let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rest));
                    inner.shrink_clip_rect(rest);
                    let scroll = egui::ScrollArea::vertical().id_salt(self.drawer);
                    scroll.auto_shrink(false).show(&mut inner, |ui| {
                        ui.set_max_height(rest.height().max(DRAWER_CONTENT));
                        self.drawer(ui, &view, shown.as_ref(), &colors);
                    });
                    ui.advance_cursor_after_rect(rest);
                });
            }
        }
        // Messages come and go by themselves, and so must lie above what is clicked at the bottom.
        let pointed = view.beside.pointed.is_some();
        if pointed || self.notice.is_some() || !self.kept.is_empty() || !self.notes.is_empty() {
            let foot = egui::Panel::bottom("messages").resizable(false);
            foot.show(ui, |ui| {
                ui.add_space(2.0);
                if let Some(pointed) = &view.beside.pointed {
                    self.pointed(ui, &view, pointed, &colors);
                }
                self.messages(ui, &colors);
                ui.add_space(2.0);
            });
        } else {
            // egui counts what it names, and a click whose release finds another name is lost.
            ui.skip_ahead_auto_ids(1);
        }
        let steps = egui::Panel::left("steps").resizable(false);
        steps.exact_size(168.0).show(ui, |ui| {
            ui.add_space(4.0);
            egui::ScrollArea::vertical().show(ui, |ui| {
                self.steps(ui, &view, &place, &colors);
            });
        });
        match self.folded {
            true => {
                let folded = egui::Panel::right("side closed").resizable(false);
                folded.exact_size(34.0).show(ui, |ui| {
                    ui.add_space(4.0);
                    let open = ui.button("⏴");
                    name(ui.ctx(), open.id, "Open the side");
                    if open.clicked() {
                        self.folded = false;
                    }
                });
            }
            false => {
                let side = egui::Panel::right("side");
                side.default_size(500.0).min_size(360.0).show(ui, |ui| {
                    ui.add_space(4.0);
                    self.side(ui, &view, &place, &colors);
                });
            }
        }
        egui::CentralPanel::default().show(ui, |ui| {
            self.curves(ui, &view, shown.as_ref(), &colors);
        });
        self.import(&ctx, &colors);
        self.write_control_file(&ctx, &colors);
        self.create(&ctx, &colors);
        self.onto(&ctx, &colors);
        self.question(&ctx);
        self.finding(&ctx, &view, &colors);

        let focused = ctx.memory(|memory| memory.focused());
        if let Some(key) = self.edits.typing()
            && focused != Some(desk::field_id(key))
        {
            self.edits.leave();
        }
        self.edits.settle();
        self.tell(&view, shown.is_some());
        if refine {
            self.send(Action::Refine(self.method));
        }
        // After the fields, as one of them may have sent a change in this frame.
        self.consider(&ctx);
    }

    fn on_exit(&mut self) {
        self.part();
        self.session.close();
    }
}

impl App {
    /// Nothing unsaved goes unless the person gave it up.
    fn part(&self) {
        if self.closing {
            return self.session.forget_recovered();
        }
        let folder = match &self.home {
            Some(home) => settings::recovered(home),
            None => self.session.place().folder.clone(),
        };
        match self.session.rescue(&folder) {
            None => {}
            Some(Ok(path)) => eprintln!(
                "hrpd-gui: what was not saved is in {}; the next window offers it",
                path.display()
            ),
            Some(Err(reason)) => eprintln!("hrpd-gui: what was not saved is lost: {reason}"),
        }
    }
}

/// The window owns the project, so a panic of a frame, wherever it is drawn, comes by here.
impl Drop for App {
    fn drop(&mut self) {
        self.part();
    }
}

fn ago(time: SystemTime) -> String {
    let minutes = time.elapsed().unwrap_or_default().as_secs() / 60;
    match minutes {
        0 => "just now".into(),
        1..60 => format!("{minutes} min ago"),
        60..1440 => format!("{} h ago", minutes / 60),
        _ => format!("{} days ago", minutes / 1440),
    }
}
