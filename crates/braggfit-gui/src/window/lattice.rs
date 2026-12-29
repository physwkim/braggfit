//! The conventional cells of a lattice.

use std::sync::Arc;

use braggfit_crystal::input::{cell as read_cell, rows};
use braggfit_mcp::cells::LatticeName;
use braggfit_mcp::conventional::{
    Cells, ConventionalCell, WITHIN, axes_for, constants, conventional_cell, coordinates, kind,
};
use braggfit_project::compare::Trial;
use braggfit_project::index::{Conventional, Lattice};
use braggfit_project::{
    AddCell, ChangeAxes, Command, RandomDisplacements, Snapshot, StackLayers, random_displacements,
};
use egui::{Button, ComboBox, Sense, TextEdit, Ui};
use egui_extras::{Column, TableBuilder};

use super::Request;
use super::crystal::{Answer, field};
use super::desk::{Desk, caption, colored, name};
use super::index::{lebail, of_cell};
use crate::cells::{number, parse_optional};
use crate::session::{Action, Subject};

const OF: &str = "the lattice";

pub struct Conversion {
    /// The pattern and the phase; none for the cell that is typed.
    phase: Option<[String; 2]>,
    cell: String,
    lattice: LatticeName,
    within: String,
    answer: Answer<Cells>,
    /// The question about a phase, and the project that it was answered for.
    asked: Option<(ConventionalCell, Arc<Snapshot>)>,
    chosen: usize,
    /// Of the new phase.
    phase_name: String,
    disorder: Disorder,
    /// Element or label of the atoms that mark the layers.
    origin: String,
}

/// Random displacements of the atoms of a phase.
struct Disorder {
    supercell: String,
    edge: String,
    /// How many were given.
    seed: u64,
}

impl Default for Conversion {
    fn default() -> Self {
        Self {
            phase: None,
            cell: String::new(),
            lattice: LatticeName::P,
            within: number(WITHIN),
            answer: Answer::default(),
            asked: None,
            chosen: 0,
            phase_name: "conventional".into(),
            disorder: Disorder {
                supercell: "2 2 2".into(),
                edge: "0.1".into(),
                seed: 0,
            },
            origin: String::new(),
        }
    }
}

impl Disorder {
    fn read(&self, phase: &str) -> Result<RandomDisplacements, String> {
        let words = self
            .supercell
            .split([' ', ','])
            .filter(|own| !own.is_empty());
        let cells = words.map(str::parse).collect::<Result<Vec<u32>, _>>();
        let cells = cells.ok().and_then(|own| <[u32; 3]>::try_from(own).ok());
        let supercell = cells.ok_or_else(|| {
            format!(
                "\"{}\" is no supercell: three numbers, as 2 2 2",
                self.supercell
            )
        })?;
        let edge =
            (self.edge.trim().parse()).map_err(|_| format!("\"{}\" is no box", self.edge))?;
        Ok(RandomDisplacements {
            phase: phase.to_owned(),
            supercell,
            edge,
            seed: self.seed,
        })
    }

    fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, phase: &str, requests: &mut Vec<Request>) {
        let about = "The phase becomes a supercell without symmetry, and each atom goes anywhere \
                     in a cube with this edge round its place, for the pattern of such a \
                     disorder. One undo takes it back";
        ui.horizontal(|ui| {
            for (words, value) in [
                ("supercell", &mut self.supercell),
                ("box (Å)", &mut self.edge),
            ] {
                caption(ui, desk.colors, words);
                let edit = ui.add(TextEdit::singleline(value).desired_width(60.0));
                name(
                    ui.ctx(),
                    edit.id,
                    &format!("{words} of random displacements"),
                );
            }
            let ready = desk.view.running().is_none();
            let button = ui.add_enabled(ready, Button::new("Displace at random"));
            if button.on_hover_text(about).clicked() {
                self.seed += 1;
                let asked = self.read(phase);
                let made =
                    asked.and_then(|asked| random_displacements(&desk.view.snapshot, &asked));
                match made {
                    Ok(changes) => desk.change(changes),
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
        });
    }
}

impl Conversion {
    fn read(&self) -> Result<ConventionalCell, String> {
        let within = parse_optional(&self.within)?;
        Ok(match &self.phase {
            Some([pattern, phase]) => ConventionalCell {
                pattern: Some(pattern.clone()),
                phase: Some(phase.clone()),
                within,
                ..ConventionalCell::default()
            },
            None => ConventionalCell {
                cell: Some(read_cell(&self.cell)?),
                lattice: Some(self.lattice),
                within,
                ..ConventionalCell::default()
            },
        })
    }

    fn source(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let patterns = &desk.view.snapshot.experiment.patterns;
        let phases: Vec<[String; 2]> = (patterns.iter())
            .flat_map(|member| {
                let phases = member.setup.phases.iter();
                phases.map(|phase| [member.name.clone(), phase.name.clone()])
            })
            .collect();
        if (self.phase.as_ref()).is_some_and(|phase| !phases.contains(phase)) {
            self.phase = None;
        }
        let words = |phase: Option<&[String; 2]>| match phase {
            None => "a cell that is typed".to_owned(),
            Some([_, phase]) if patterns.len() == 1 => phase.clone(),
            Some([pattern, phase]) => format!("{phase} of {pattern}"),
        };
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "the cell of");
            let id = format!("source of {OF}");
            let combo = ComboBox::from_id_salt(&id).selected_text(words(self.phase.as_ref()));
            let combo = combo.show_ui(ui, |ui| {
                for own in [None].into_iter().chain(phases.iter().map(Some)) {
                    if (ui.selectable_label(self.phase.as_ref() == own, words(own))).clicked() {
                        self.phase = own.cloned();
                    }
                }
            });
            name(ui.ctx(), combo.response.id, &id);
        });
        if self.phase.is_some() {
            return;
        }
        let hint = "a b c α β γ";
        field(ui, desk, ("cell", hint, OF), &mut self.cell);
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "centring");
            let id = format!("centring of {OF}");
            let now = Lattice::from(self.lattice);
            let combo = ComboBox::from_id_salt(&id).selected_text(now.letter().to_string());
            let combo = combo.show_ui(ui, |ui| {
                for own in LatticeName::ALL {
                    let text = match Lattice::from(own) {
                        Lattice::R => "R, hexagonal axes".to_owned(),
                        lattice => lattice.letter().to_string(),
                    };
                    if (ui.selectable_label(Lattice::from(own) == now, text)).clicked() {
                        self.lattice = own;
                    }
                }
            });
            name(ui.ctx(), combo.response.id, &id);
        });
    }

    fn ask(&mut self, ui: &Ui, desk: &Desk<'_>, asked: ConventionalCell) {
        let snapshot = Arc::clone(&desk.view.snapshot);
        self.asked = (asked.phase.is_some()).then(|| (asked.clone(), Arc::clone(&snapshot)));
        (self.answer).ask(ui.ctx(), move || conventional_cell(&asked, || Ok(snapshot)));
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        pattern: usize,
        requests: &mut Vec<Request>,
    ) {
        let colors = desk.colors;
        let about = "Any cell of a lattice leads to its reduced cell and to the usual cell of \
                     each symmetry that the lattice has.";
        ui.label(colored(about, colors.muted));
        self.source(ui, desk);
        ui.horizontal(|ui| {
            caption(ui, colors, "tolerance °");
            let edit = ui.add(TextEdit::singleline(&mut self.within).desired_width(60.0));
            let edit = edit.on_hover_text(
                "By how much an axis may miss the direction that a symmetry asks for",
            );
            name(ui.ctx(), edit.id, &format!("tolerance of {OF}"));
        });
        if ui.add(Button::new("Find the cells")).clicked() {
            match self.read() {
                Ok(asked) => {
                    self.chosen = 0;
                    self.ask(ui, desk, asked);
                }
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        if let Some([_, phase]) = &self.phase {
            let button = ui.button(format!("{phase} to its standard setting"));
            let about = "The axes and the origin that the tables have for the space group. The \
                         atoms go along and the calculated pattern stays as it is";
            if button.on_hover_text(about).clicked() {
                match axes_for(&desk.view.snapshot, phase, "standard", None) {
                    Ok(change) => desk.change(vec![Command::ChangeAxes(Box::new(change))]),
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
        }
        if let Some([_, phase]) = &self.phase {
            self.disorder.show(ui, desk, phase, requests);
            layers(ui, desk, phase, &mut self.origin);
        }
        // The axes start from those of the phase, which may have changed since.
        let old = (self.asked).take_if(|(_, of)| !Arc::ptr_eq(of, &desk.view.snapshot));
        if let Some((asked, _)) = old {
            self.ask(ui, desk, asked);
        }
        let Some(cells) = self.answer.ready(ui, colors) else {
            return;
        };
        let of = cells.phase.as_deref().unwrap_or("the typed cell");
        ui.label(format!("{of}, lattice {}", cells.lattice.letter()));
        let more = match cells.found.monoclinic.len() {
            0 | 1 => &[][..],
            _ => &cells.found.monoclinic[..],
        };
        let all: Vec<&Conventional> = cells.found.cells.iter().chain(more).collect();
        if let Some(chosen) = table(ui, desk, &all, self.chosen) {
            self.chosen = chosen;
        }
        let Some(own) = all.get(self.chosen) else {
            return;
        };
        ui.add_space(6.0);
        if let Some(phase) = &cells.phase {
            turned(ui, desk, phase, self.chosen, own);
        }
        let patterns = &desk.view.snapshot.experiment.patterns;
        let member = (self.phase.as_ref().map(|[pattern, _]| pattern.clone()))
            .or_else(|| patterns.get(pattern).map(|member| member.name.clone()));
        if member.is_some() {
            let add = AddCell {
                name: self.phase_name.clone(),
                cell: Trial {
                    system: own.system,
                    lattice: own.lattice,
                    cell: own.cell,
                    zero: 0.0,
                },
                group: None,
                pattern: member,
            };
            lebail(ui, desk, &mut self.phase_name, &of_cell(self.chosen), add);
        }
        ui.separator();
        details(ui, desk, self.chosen, own);
        ui.separator();
        ui.strong("Reduced cell of Niggli");
        lengths(ui, &cells.found.reduced);
        matrix(ui, desk, "axes", &rows(&cells.found.axes));
    }
}

fn layers(ui: &mut Ui, desk: &Desk<'_>, phase: &str, origin: &mut String) {
    ui.horizontal(|ui| {
        caption(ui, desk.colors, "layers at the atoms");
        let edit = ui.add(TextEdit::singleline(origin).desired_width(60.0));
        name(ui.ctx(), edit.id, "atoms that mark the layers");
        let ready = desk.view.running().is_none() && !origin.trim().is_empty();
        let button = ui.add_enabled(ready, Button::new("Make layers"));
        let button = button.on_hover_text(
            "Each plane of these atoms along c becomes a layer with the atoms nearest to it, and \
             the phase a stack of them without a fault. “Layers with faults…” then takes the faults. \
             One undo takes it back",
        );
        if button.clicked() {
            desk.change(vec![Command::StackLayers(Box::new(StackLayers {
                phase: phase.to_owned(),
                origin: origin.trim().to_owned(),
            }))]);
        }
    });
}

fn turned(ui: &mut Ui, desk: &Desk<'_>, phase: &str, index: usize, own: &Conventional) {
    ui.horizontal(|ui| {
        let there = own.axes == [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let ready = desk.view.running().is_none() && !there;
        let button = ui.add_enabled(ready, Button::new("Move the phase"));
        let button = button.on_hover_text(
            "Atoms, displacements, moments, symmetry, ties and restraints go to the new axes in \
             every pattern, and the calculated pattern stays as it is. No symmetry is added. One \
             undo takes it back",
        );
        if button.clicked() {
            let change = ChangeAxes {
                phase: phase.to_owned(),
                axes: own.axes,
                origin: [0.0; 3],
            };
            let commands = vec![Command::ChangeAxes(Box::new(change))];
            let base = desk.view.now();
            (desk.session).send(Action::Change(commands), base, Subject::Window);
        }
        let to = match there {
            true => format!("{phase} has the axes of cell {}", index + 1),
            false => format!("{phase} with its atoms, to the axes of cell {}", index + 1),
        };
        ui.label(colored(to, desk.colors.muted));
    });
}

fn table(ui: &mut Ui, desk: &Desk<'_>, all: &[&Conventional], chosen: usize) -> Option<usize> {
    let heads = [
        (
            "",
            "The highest symmetry first, then for each two-fold axis one that is P or C, and I after C",
        ),
        (
            "lattice",
            "The lattice may have more symmetry than the crystal",
        ),
        (
            "a b c Å, α β γ °",
            "With the edges and angles that the system asks for",
        ),
        (
            "off °",
            "The largest angle by which an axis misses its direction: 0 is exact, more may be \
             chance or a small distortion",
        ),
    ];
    let mut clicked = None;
    TableBuilder::new(ui)
        .id_salt("conventional cells")
        .striped(true)
        .sense(Sense::click())
        .max_scroll_height(200.0)
        .auto_shrink([false, true])
        .column(Column::exact(20.0))
        .column(Column::exact(84.0))
        .column(Column::remainder().clip(true))
        .column(Column::exact(44.0))
        .header(20.0, |mut header| {
            for (text, about) in heads {
                header.col(|ui| {
                    let label = ui.label(colored(text, desk.colors.muted));
                    label.on_hover_text(about);
                });
            }
        })
        .body(|body| {
            body.rows(20.0, all.len(), |mut row| {
                let index = row.index();
                let own = all[index];
                row.set_selected(index == chosen);
                for text in [
                    (index + 1).to_string(),
                    kind(own),
                    constants(&own.cell).join(" "),
                    format!("{:.3}", own.off),
                ] {
                    row.col(|ui| {
                        ui.add(egui::Label::new(text).truncate().selectable(false));
                    });
                }
                if row.response().clicked() {
                    clicked = Some(index);
                }
            });
        });
    clicked
}

fn lengths(ui: &mut Ui, cell: &[f64; 6]) {
    let [a, b, c, alpha, beta, gamma] = constants(cell);
    ui.label(format!("a {a}  b {b}  c {c} Å"));
    ui.label(format!("α {alpha}  β {beta}  γ {gamma} °"));
}

fn matrix(ui: &mut Ui, desk: &Desk<'_>, label: &str, text: &str) {
    ui.horizontal(|ui| {
        caption(ui, desk.colors, label);
        ui.add(egui::Label::new(text).selectable(true));
    });
}

fn details(ui: &mut Ui, desk: &Desk<'_>, index: usize, own: &Conventional) {
    ui.strong(format!("Cell {}, {}", index + 1, kind(own)));
    lengths(ui, &own.cell);
    ui.label(colored(
        "as it comes out of the given cell:",
        desk.colors.muted,
    ));
    lengths(ui, &own.measured);
    matrix(ui, desk, "new axes", &rows(&own.axes));
    matrix(ui, desk, "x y z", &rows(&coordinates(&own.axes)));
    let about = "New axes in the old ones, by rows; the same matrix turns h k l. The Calculator \
                 takes them for a change of axes. The second one turns coordinates.";
    ui.label(colored(about, desk.colors.muted));
}
