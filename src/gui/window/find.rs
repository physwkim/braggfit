//! Parameters and commands by any of their names.

use crate::project::groups::Group;
use egui::{Align, Key, Layout, Modifiers, TextEdit, Ui};

use super::desk::{colored, name, parameter_text};
use super::model::Part;
use super::{Drawer, Side};
use crate::gui::notation::Notation;
use crate::gui::plot::Colors;
use crate::gui::session::View;
use crate::gui::steps::{NUMBERED, words};
use crate::gui::table::{self, Only};
use crate::gui::words::{self, About, Language};

#[derive(Clone, Debug, PartialEq)]
pub enum Go {
    New,
    Open,
    Save,
    SaveAs,
    Pcr,
    Refine,
    Cancel,
    Undo,
    Redo,
    Whole,
    Side(Side),
    /// The structure in the middle of the window.
    Structure,
    Zone,
    SideBySide,
    Drawer(Drawer),
    Notation(Notation),
    Language(Language),
    Parameter(String),
}

pub struct Entry {
    pub text: String,
    /// The keys, the step or the value.
    pub beside: String,
    pub go: Go,
}

#[derive(Default)]
pub struct Find {
    text: String,
    /// Which of those that were found Enter takes.
    at: usize,
    begun: bool,
}

/// What can be done now, with other words for it.
fn commands(view: &View) -> Vec<(Entry, Vec<&'static str>, Option<&'static About>)> {
    let some = !view.snapshot.experiment.patterns.is_empty();
    let idle = view.running().is_none();
    let steps = view.steps();
    let mut all = Vec::new();
    let mut add = |there: bool, text: &str, beside: &str, go: Go, others: &[&'static str]| {
        if there {
            let entry = Entry {
                text: text.to_owned(),
                beside: beside.to_owned(),
                go,
            };
            all.push((entry, others.to_vec(), None));
        }
    };
    add(
        true,
        "New refinement",
        "Ctrl+N",
        Go::New,
        &["project", "create"],
    );
    add(true, "Open", "Ctrl+O", Go::Open, &["load", "project"]);
    add(some, "Save", "Ctrl+S", Go::Save, &["project"]);
    add(some, "Save as", "", Go::SaveAs, &["project"]);
    add(
        true,
        "Import FullProf PCR",
        "",
        Go::Pcr,
        &["pcr", "glopsann", "pawley"],
    );
    let refine = ["fit", "run", "least squares"];
    add(some && idle, "Refine", "Ctrl+R", Go::Refine, &refine);
    add(!idle, "Cancel", "Esc", Go::Cancel, &["stop"]);
    let (undo, redo) = (steps.undo.is_some(), steps.redo.is_some());
    add(undo && idle, "Undo", "Ctrl+Z", Go::Undo, &["back"]);
    add(redo && idle, "Redo", "Ctrl+Shift+Z", Go::Redo, &[]);
    add(some, "Whole pattern", "Home", Go::Whole, &["zoom"]);
    for (index, step) in NUMBERED.into_iter().enumerate() {
        let others: &[&'static str] = match step {
            Group::Data => &["wavelength", "excluded regions"],
            Group::Phases => &["cif", "structure"],
            Group::Scale => &["background", "bkg"],
            Group::Zero => &["displacement", "shift"],
            Group::Cell => &["lattice"],
            Group::Widths => &["profile", "size", "strain", "resolution"],
            Group::Atoms => &["coordinates", "biso", "uiso", "occupancy"],
            Group::More => &[],
        };
        let keys = format!("Ctrl+{}", index + 1);
        let go = Go::Side(Side::Step(step));
        add(true, &format!("Step {}", words(step).0), &keys, go, others);
    }
    let every = ["list", "table", "tie", "constraint", "codeword"];
    add(true, "All parameters", "", Go::Side(Side::All), &every);
    for (tool, text, _) in super::tools().into_iter().flatten() {
        let others: &[&'static str] = match tool {
            Side::Search => &["annealing", "solve"],
            Side::Peaks => &["peak search", "positions", "K-beta", "tungsten line"],
            Side::Index => &[
                "indexing",
                "unit cell",
                "lattice",
                "dicvol",
                "treor",
                "space group",
                "absences",
            ],
            Side::Waves => &[
                "k search",
                "supercell",
                "superstructure",
                "magnetic peaks",
                "satellites",
                "wave vector",
                "brillouin zone",
            ],
            Side::Crystal => &[
                "merge",
                "equivalents",
                "laue class",
                "absences",
                "space group",
                "rint",
                "datared",
            ],
            Side::Lattice => &[
                "reduced cell",
                "niggli",
                "primitive cell",
                "centring",
                "lattice symmetry",
                "get_conv_cell",
            ],
            Side::Fragment => &[
                "molecule",
                "z-matrix",
                "torsion",
                "rigid body",
                "chosen atoms",
            ],
            Side::Trial => &[
                "lattice constants",
                "sliders",
                "reflection positions",
                "hkl gen",
            ],
            Side::Resolution => &[
                "resolution file",
                "irf",
                "fwhm",
                "caglioti",
                "u v w x y",
                "instrument profile",
                "standard",
                "sigma gamma alpha beta",
                "time of flight widths",
                "orthogonal distance regression",
            ],
            Side::WilliamsonHall => &[
                "williamson",
                "hall",
                "halder",
                "wagner",
                "crystallite",
                "microstrain",
                "integral breadth",
                "scherrer",
                "whp",
                "ass",
            ],
            Side::Change => &["derivative", "slope of a pattern"],
            Side::Groups => &[
                "magnetic space group",
                "shubnikov",
                "bns",
                "symmetry operations",
                "wyckoff",
                "subgroups",
                "time reversal",
                "systematic absences",
                "extinction symbol",
                "reflection conditions",
            ],
            Side::Reflections => &[
                "hkl",
                "f2 obs",
                "structure factors",
                "merged",
                "pairs",
                "distances",
                "neighbours",
                "g(r)",
            ],
            Side::Planes => &[
                "reciprocal lattice",
                "layer",
                "ewald",
                "zone axis",
                "indexing a crystal",
            ],
            Side::Twins => &["twinning", "merohedry", "coincidence lattice", "obliquity"],
            Side::Calculator => &[
                "d spacing",
                "two theta",
                "angle",
                "distance",
                "density",
                "absorption",
                "structure factor",
                "transform",
                "wyckoff",
                "subgroup",
                "symmetry",
            ],
            Side::Simulate => &[
                "poisson",
                "noise",
                "calculated pattern",
                "single crystal",
                "hkl list",
            ],
            Side::Part(part) => match part {
                Part::OtherData => &["tof", "time of flight", "energy dispersive", "hkl", "shelx"],
                Part::Corrections => &[
                    "absorption",
                    "texture",
                    "march",
                    "extinction",
                    "b factor",
                    "strain",
                    "size",
                    "stephens",
                    "roughness",
                    "lorentz factor",
                    "stacking faults",
                    "turbostratic",
                    "displacement of the specimen",
                    "magnetic domains",
                ],
                Part::Own => &[
                    "shape",
                    "widths",
                    "symmetry",
                    "intensities",
                    "microabsorption",
                ],
                Part::Scattering => &[
                    "form factor",
                    "anomalous",
                    "scattering length",
                    "sphere",
                    "shell",
                    "c60",
                ],
                Part::Magnetic => &["moment", "propagation vector", "neutrons"],
                Part::Modulated => &["wave", "incommensurate", "superspace"],
                Part::Restraints => &["distance", "angle", "soft"],
                Part::Bodies => &["rigid", "tls"],
                Part::Geometry => &[
                    "bond",
                    "angle",
                    "valence",
                    "polyhedron",
                    "volume",
                    "diffusion",
                ],
                _ => &[],
            },
            _ => &["mcp", "server", "claude"],
        };
        add(true, text, "Tools", Go::Side(tool), others);
    }
    let others = ["atoms", "bonds", "cell", "crystal", "studio"];
    add(true, "Structure in 3D", "Tools", Go::Structure, &others);
    let others = ["reciprocal", "special points", "propagation vector", "k"];
    add(true, "Brillouin zone", "Tools", Go::Zone, &others);
    let others = ["stack", "waterfall", "surface", "contour", "sequence"];
    add(
        true,
        "Files of a series side by side",
        "Series",
        Go::SideBySide,
        &others,
    );
    let series = ["sequence", "temperature", "batch"];
    for (drawer, text) in super::DRAWERS {
        let others: &[&'static str] = match drawer {
            Drawer::Result => &["report", "esd", "agreement"],
            Drawer::History => &["compare", "snapshot"],
            Drawer::Series => &series,
        };
        add(true, text, "Ctrl+J", Go::Drawer(drawer), others);
    }
    for notation in Notation::ALL {
        let text = format!("Notation: {}", notation.word());
        add(true, &text, "", Go::Notation(notation), &["units", "biso"]);
    }
    for language in Language::ALL {
        let text = format!("Explanations: {}", language.word());
        let others = ["language", "korean", "english", "한국어"];
        add(true, &text, "", Go::Language(language), &others);
    }
    for (text, about) in [
        ("Rwp", &words::RWP),
        ("Rp", &words::RP),
        ("Rexp", &words::REXP),
        ("Chi2 (GOF²)", &words::CHI2),
    ] {
        let entry = Entry {
            text: text.to_owned(),
            beside: "Result".to_owned(),
            go: Go::Drawer(Drawer::Result),
        };
        all.push((entry, Vec::new(), Some(about)));
    }
    all
}

/// Commands first, then parameters; without a text only the commands.
pub fn found(view: &View, notation: Notation, text: &str) -> Vec<Entry> {
    let text = text.trim().to_lowercase();
    let mut found = Vec::new();
    for (entry, others, about) in commands(view) {
        let called = |word: &str| {
            let word = word.to_lowercase();
            word.starts_with(&text) || word.split([' ', ':']).any(|part| part.starts_with(&text))
        };
        let known = called(&entry.text)
            || others.iter().any(|other| called(other))
            || about.is_some_and(|about| about.is_called(&text));
        if text.is_empty() || known {
            found.push(entry);
        }
    }
    if text.is_empty() {
        return found;
    }
    let experiment = &view.snapshot.experiment;
    for index in table::filter(&view.rows, &text, Only::All, experiment, notation) {
        let row = &view.rows[index];
        let shown = notation.of(experiment, &row.name);
        found.push(Entry {
            text: shown.spaced(),
            beside: format!(
                "{}  {}",
                crate::gui::cells::value(shown.value(row.value), shown.esd(row.esd)),
                words(row.group).0
            ),
            go: Go::Parameter(row.name.clone()),
        });
    }
    found
}

const LINE: f32 = 24.0;

impl Find {
    /// What was chosen, and whether it is still open.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        view: &View,
        (notation, language): (Notation, Language),
        colors: &Colors,
    ) -> (Option<Go>, bool) {
        let keys = |key| ctx.input_mut(|input| input.consume_key(Modifiers::NONE, key));
        let (up, down) = (keys(Key::ArrowUp), keys(Key::ArrowDown));
        let mut chosen = None;
        let modal = egui::Modal::new(egui::Id::unique("find")).show(ctx, |ui| {
            ui.set_width(520.0);
            ui.heading("Find");
            let field = TextEdit::singleline(&mut self.text);
            let hint = "a parameter or a command, also as FullProf or GSAS-II call it: biso, gof";
            let field = ui.add(field.hint_text(hint).desired_width(f32::INFINITY));
            name(ui.ctx(), field.id, "find");
            if !std::mem::replace(&mut self.begun, true) {
                field.request_focus();
            }
            if field.changed() {
                self.at = 0;
            }
            let found = found(view, notation, &self.text);
            let last = found.len().saturating_sub(1);
            self.at = match (up, down) {
                (true, _) => self.at.saturating_sub(1),
                (_, true) => self.at + 1,
                _ => self.at,
            }
            .min(last);
            if field.lost_focus() && ui.input(|input| input.key_pressed(Key::Enter)) {
                chosen = found.get(self.at).map(|entry| entry.go.clone());
            }
            ui.add_space(4.0);
            if found.is_empty() {
                ui.label(colored("Nothing has that name.", colors.muted));
            }
            let scroll = egui::ScrollArea::vertical().max_height(LINE * 14.0);
            let spaced = LINE + ui.spacing().item_spacing.y;
            let scroll = match up || down {
                // The chosen one stays in sight.
                true => scroll.vertical_scroll_offset((self.at as f32 - 6.0).max(0.0) * spaced),
                false => scroll,
            };
            scroll.show_rows(ui, LINE, found.len(), |ui, rows| {
                for index in rows {
                    let entry = &found[index];
                    if line(ui, entry, index == self.at, colors, |ui| {
                        if let Go::Parameter(name) = &entry.go {
                            let experiment = &view.snapshot.experiment;
                            ui.label(parameter_text(experiment, name, notation, language));
                        }
                    }) {
                        chosen = Some(entry.go.clone());
                    }
                }
            });
        });
        let open = chosen.is_none() && !modal.should_close();
        (chosen, open)
    }
}

/// True if it was clicked.
fn line(
    ui: &mut Ui,
    entry: &Entry,
    at: bool,
    colors: &Colors,
    about: impl FnOnce(&mut Ui),
) -> bool {
    let size = egui::vec2(ui.available_width(), LINE);
    let layout = Layout::right_to_left(Align::Center);
    let shown = ui.allocate_ui_with_layout(size, layout, |ui| {
        ui.label(colored(&entry.beside, colors.muted));
        let button = egui::Button::selectable(at, (&*entry.text, egui::Atom::grow()));
        let button = button.truncate().min_size(ui.available_size());
        let button = ui.add(button);
        name(ui.ctx(), button.id, &format!("go to {}", entry.text));
        match entry.go {
            Go::Parameter(_) => button.on_hover_ui(about),
            _ => button,
        }
        .clicked()
    });
    shown.inner
}
