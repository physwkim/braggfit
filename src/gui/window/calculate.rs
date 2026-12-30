//! Small calculations with a cell, a group, a formula or a structure.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::crystal::{
    AskBody, AskDisplacements, AskFaces, AskFile, AskIons, AskMatrices, AskMolecule,
    AskOrientation, AskPositions, AskRadii, AskStar, AskSymmetry, Calculate, Calculated,
    Displacement, Frame, Matter, Named, Radiation, Unit, calculate, input,
};
use crate::mcp::view;
use egui::{ComboBox, TextEdit, Ui};

use super::crystal::{Answer, each, field, given};
use super::desk::{Desk, caption, name};
use super::{Purpose, Request};
use crate::gui::cells::{parse_optional, parse_value};
use crate::gui::session::Export;

const OF: &str = "the calculation";

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Planes,
    Convert,
    Angles,
    Transform,
    Points,
    Positions,
    Displacements,
    Matrices,
    Orientation,
    Star,
    Ions,
    Radii,
    Faces,
    File,
    Matter,
    Factors,
    Symmetry,
    Molecule,
}

/// The label of a field and an example.
type Field = (&'static str, &'static str);

const CELL: Field = ("cell", "a b c α β γ");
const GROUP: Field = ("group", "P 21/c");
const WAVELENGTH: Field = ("wavelength", "Å, for 2θ");
const D_MIN: Field = ("down to d", "Å, instead of h k l");
const HKL: Field = ("h k l", "1 1 0, one in a line");
const POINTS: Field = ("x y z", "0 1/2 0.25, one in a line");
const VALUE: Field = ("value", "31.8");
const OTHER_WAVELENGTH: Field = ("2θ at", "Å, if another");
const OF_ANGLES: Field = ("between", "(1 1 0) or [0 0 1], one in a line");
const AXES: Field = ("new axes", "0 1 0; 1 0 0; 0 0 -1");
const ORIGIN: Field = ("new origin", "0 0 1/4");
const DIRECTIONS: Field = ("u v w", "0 0 1, one in a line");
const FORMULA: Field = ("formula", "Ca(OH)2, [11B]2O3");
const UNITS: Field = ("units in the cell", "4");
const VOLUME: Field = ("volume", "Å³, instead of the cell");
const DENSITY: Field = ("density", "g/cm³, instead of the cell");
const PACKING: Field = ("solid part", "1");
const THICKNESS: Field = ("thickness", "mm");
const RADIUS: Field = ("radius", "mm");
const ABSORPTION: Field = ("neutron absorption", "barn at 1.798 Å");

const ANY_GROUP: Field = ("group", "P 21/c, 14 or -x,-y,-z; …");
const SETTING: Field = ("axes and origin", "a,-c,b;1/2,0,0");
const POINT: Field = ("point", "x y z, for its site");
const INDEX: Field = ("subgroups to index", "4");
const SUBGROUP: Field = ("cosets of no.", "of the list of subgroups");

const WHICH: Field = ("molecule", "its number, name or formula");
const FIRST: Field = ("first atom", "C1");
const ONLY: Field = ("only the atoms", "S1, O1, O2 of a CIF");
const REACH: Field = ("bonds reach", "0.45 Å beyond the radii");
const BODY: Field = ("rigid body", "a name, for the input of one");

const FACES: Field = ("faces", "h k l and mm, one in a line");
const FORMS: Field = ("group", "P 21/c, for whole forms");
const OR_CIF: Field = ("cell", "a b c α β γ, or that of a CIF");

const PLACES: Field = ("positions", "0 1/2 0.25 or O1, one in a line");
const OWN_CELL: Field = ("cell", "a b c α β γ, or a structure");
const ALONG: Field = ("on the way", "Å from the first of two");

const DISPLACED: Field = ("displacements", "0.01 or 11 22 33 12 13 23");
const IF_SIX: Field = ("cell", "a b c α β γ, for six values");

const MATRICES: Field = ("matrices", "0 1 0; 1 0 0; 0 0 -1 or b a -c or P F");

const UB: Field = ("UB", "11 12 13; 21 22 23; 31 32 33");
const TIMES: Field = ("multiplied by", "1; 6.28319 for 2π; or λ in Å");
const K: Field = ("k", "0 0 1/2");
const FOR_LENGTHS: Field = ("cell", "a b c α β γ, for lengths");
const IONS: Field = ("ions", "Fe3+, one in a line");
const SOME_IONS: Field = ("radii of", "Fe3+ or Fe3+ 6 HS, one in a line");
const LISTS: [Field; 10] = [
    FACES, HKL, POINTS, OF_ANGLES, DIRECTIONS, PLACES, DISPLACED, MATRICES, IONS, SOME_IONS,
];

impl Kind {
    const ALL: [(Self, &'static str, &'static [Field]); 18] = [
        (
            Self::Planes,
            "d, Q and 2θ of reflections",
            &[CELL, GROUP, WAVELENGTH, D_MIN, HKL],
        ),
        (
            Self::Convert,
            "d, Q and 2θ of a value",
            &[VALUE, WAVELENGTH, OTHER_WAVELENGTH],
        ),
        (
            Self::Angles,
            "angles of planes and directions",
            &[CELL, OF_ANGLES],
        ),
        (
            Self::Transform,
            "other axes",
            &[CELL, AXES, ORIGIN, HKL, DIRECTIONS, POINTS],
        ),
        (
            Self::Points,
            "distance, angle or torsion",
            &[CELL, GROUP, POINTS],
        ),
        (
            Self::Positions,
            "positions in Å, centroid",
            &[OWN_CELL, PLACES, ALONG],
        ),
        (
            Self::Displacements,
            "U, B and β of displacements",
            &[IF_SIX, DISPLACED],
        ),
        (Self::Matrices, "products of matrices", &[MATRICES]),
        (Self::Orientation, "cell from a UB matrix", &[UB, TIMES]),
        (
            Self::Star,
            "star of a propagation vector",
            &[ANY_GROUP, K, FOR_LENGTHS, WAVELENGTH],
        ),
        (Self::Ions, "electrons and moments of ions", &[IONS]),
        (Self::Radii, "radii of ions", &[SOME_IONS]),
        (Self::Faces, "faces of a crystal", &[OR_CIF, FORMS, FACES]),
        (Self::File, "crystal of a P4P, M50 or .x", &[]),
        (
            Self::Matter,
            "density and absorption",
            &[
                FORMULA, UNITS, CELL, VOLUME, DENSITY, WAVELENGTH, PACKING, THICKNESS, RADIUS,
                ABSORPTION,
            ],
        ),
        (
            Self::Factors,
            "structure factors",
            &[WAVELENGTH, D_MIN, HKL],
        ),
        (
            Self::Symmetry,
            "symmetry of a group",
            &[ANY_GROUP, SETTING, POINT, INDEX, SUBGROUP],
        ),
        (
            Self::Molecule,
            "Z-matrix of a molecule",
            &[WHICH, FIRST, ONLY, REACH, BODY, CELL, GROUP],
        ),
    ];
}

pub struct Calculator {
    kind: Kind,
    texts: BTreeMap<&'static str, String>,
    unit: Unit,
    radiation: Radiation,
    frame: Frame,
    cartesian: bool,
    displacement: Displacement,
    shelx: bool,
    reciprocal_rows: bool,
    /// Instead of a phase.
    pub cif: Option<PathBuf>,
    /// Its pattern and its name.
    phase: Option<[String; 2]>,
    /// File of a molecule.
    pub molecule: Option<PathBuf>,
    without_hydrogens: bool,
    /// Of the chosen kind of calculation.
    pub file: Option<PathBuf>,
    answer: Answer<Calculated>,
}

impl Default for Calculator {
    fn default() -> Self {
        Self {
            kind: Kind::Planes,
            texts: BTreeMap::new(),
            unit: Unit::default(),
            radiation: Radiation::default(),
            frame: Frame::default(),
            cartesian: false,
            displacement: Displacement::default(),
            shelx: false,
            reciprocal_rows: false,
            cif: None,
            phase: None,
            molecule: None,
            without_hydrogens: false,
            file: None,
            answer: Answer::default(),
        }
    }
}

fn choice<T: Named>(ui: &mut Ui, desk: &Desk<'_>, label: &str, value: &mut T) {
    ui.horizontal(|ui| {
        caption(ui, desk.colors, label);
        let id = format!("{label} of {OF}");
        let combo = ComboBox::from_id_salt(&id).selected_text(value.word());
        let combo = combo.show_ui(ui, |ui| {
            for (word, own) in T::ALL {
                ui.selectable_value(value, *own, *word);
            }
        });
        name(ui.ctx(), combo.response.id, &id);
    });
}

impl Calculator {
    fn text(&self, (label, _): Field) -> &str {
        self.texts.get(label).map_or("", String::as_str)
    }

    fn number(&self, field: Field) -> Result<Option<f64>, String> {
        parse_optional(self.text(field)).map_err(|reason| format!("{}: {reason}", field.0))
    }

    fn count(&self, field: Field) -> Result<Option<usize>, String> {
        let own = given(self.text(field)).map(str::parse).transpose();
        own.map_err(|_| format!("{}: a whole number is needed", field.0))
    }

    fn list<T>(
        &self,
        field: Field,
        read: impl Fn(&str) -> Result<T, String>,
    ) -> Result<Vec<T>, String> {
        each(self.text(field), read)
    }

    fn read(&self) -> Result<Calculate, String> {
        let cell = || input::cell(self.text(CELL));
        let group = given(self.text(GROUP)).map(str::to_owned);
        let wavelength = self.number(WAVELENGTH);
        Ok(match self.kind {
            Kind::Planes => Calculate::Planes {
                cell: cell()?,
                group,
                wavelength: wavelength?,
                hkl: self.list(HKL, input::vector)?,
                d_min: self.number(D_MIN)?,
            },
            Kind::Convert => Calculate::Convert {
                value: parse_value(self.text(VALUE))?,
                unit: self.unit,
                wavelength: wavelength?,
                to_wavelength: self.number(OTHER_WAVELENGTH)?,
            },
            Kind::Angles => Calculate::Angles {
                cell: cell()?,
                of: self.list(OF_ANGLES, |own| Ok(own.to_owned()))?,
            },
            Kind::Transform => Calculate::Transform {
                cell: cell()?,
                axes: input::matrix(self.text(AXES))?,
                origin: given(self.text(ORIGIN))
                    .map(input::vector)
                    .transpose()?
                    .unwrap_or_default(),
                hkl: self.list(HKL, input::vector)?,
                directions: self.list(DIRECTIONS, input::vector)?,
                points: self.list(POINTS, input::vector)?,
            },
            Kind::Points => Calculate::Points {
                cell: cell()?,
                group,
                points: self.list(POINTS, input::vector)?,
            },
            Kind::Positions => Calculate::Positions(AskPositions {
                cell: given(self.text(OWN_CELL)).map(input::cell).transpose()?,
                cif: self.cif.clone(),
                phase: self.phase.as_ref().map(|[_, phase]| phase.clone()),
                of: self.list(PLACES, |own| Ok(own.to_owned()))?,
                frame: self.frame,
                cartesian: self.cartesian,
                along: self.number(ALONG)?,
            }),
            Kind::Displacements => Calculate::Displacements(AskDisplacements {
                kind: self.displacement,
                values: self.list(DISPLACED, input::list)?,
                shelx: self.shelx,
                cell: given(self.text(IF_SIX)).map(input::cell).transpose()?,
            }),
            Kind::Matrices => Calculate::Matrices(AskMatrices {
                matrices: self.list(MATRICES, |own| Ok::<_, String>(own.to_owned()))?,
            }),
            Kind::Orientation => Calculate::Orientation(AskOrientation {
                ub: input::matrix(self.text(UB))?,
                transposed: self.reciprocal_rows,
                multiplied_by: self.number(TIMES)?,
            }),
            Kind::Star => Calculate::Star(AskStar {
                group: self.text(ANY_GROUP).to_owned(),
                k: input::vector(self.text(K))?,
                cell: given(self.text(FOR_LENGTHS)).map(input::cell).transpose()?,
                wavelength: wavelength?,
            }),
            Kind::Ions => Calculate::Ions(AskIons {
                ions: self.list(IONS, |own| Ok::<_, String>(own.to_owned()))?,
            }),
            Kind::Radii => Calculate::Radii(AskRadii {
                file: self.file.clone().ok_or("choose the file of the radii")?,
                ions: self.list(SOME_IONS, |own| Ok::<_, String>(own.to_owned()))?,
            }),
            Kind::Faces => Calculate::Faces(AskFaces {
                cell: given(self.text(OR_CIF)).map(input::cell).transpose()?,
                group,
                faces: self.list(FACES, |own| Ok::<_, String>(own.to_owned()))?,
                file: self.file.clone(),
            }),
            Kind::File => Calculate::File(AskFile {
                file: self.file.clone().ok_or("choose the file")?,
            }),
            Kind::Matter => Calculate::Matter(Matter {
                formula: self.text(FORMULA).trim().to_owned(),
                units: self.number(UNITS)?,
                cell: given(self.text(CELL)).map(input::cell).transpose()?,
                volume: self.number(VOLUME)?,
                density: self.number(DENSITY)?,
                wavelength: wavelength?,
                packing: self.number(PACKING)?,
                thickness: self.number(THICKNESS)?,
                radius: self.number(RADIUS)?,
                neutron_absorption: self.number(ABSORPTION)?,
            }),
            Kind::Symmetry => Calculate::Symmetry(AskSymmetry {
                group: group.ok_or("a group is needed")?,
                axes: given(self.text(SETTING)).map(str::to_owned),
                point: given(self.text(POINT)).map(input::vector).transpose()?,
                subgroups: self.count(INDEX)?,
                subgroup: self.count(SUBGROUP)?,
            }),
            Kind::Molecule => Calculate::Molecule(AskMolecule {
                file: self
                    .molecule
                    .clone()
                    .ok_or("choose the file of the molecule")?,
                which: given(self.text(WHICH)).map(str::to_owned),
                atoms: (self.text(ONLY).split(','))
                    .filter_map(given)
                    .map(str::to_owned)
                    .collect(),
                first: given(self.text(FIRST)).map(str::to_owned),
                without_hydrogens: self.without_hydrogens,
                reach: self.number(REACH)?,
                body: match given(self.text(BODY)) {
                    Some(name) => Some(AskBody {
                        name: name.to_owned(),
                        phase: None,
                        cell: given(self.text(CELL)).map(input::cell).transpose()?,
                        group: given(self.text(GROUP)).map(str::to_owned),
                    }),
                    None => None,
                },
            }),
            Kind::Factors => Calculate::Factors {
                cif: self.cif.clone(),
                phase: self.phase.as_ref().map(|[_, phase]| phase.clone()),
                radiation: self.radiation,
                wavelength: wavelength?,
                hkl: self.list(HKL, input::vector)?,
                d_min: self.number(D_MIN)?,
            },
        })
    }

    fn structure(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let patterns = &desk.view.snapshot.experiment.patterns;
        let phases: Vec<[String; 2]> = (patterns.iter())
            .flat_map(|member| {
                let phases = member.setup.phases.iter();
                phases.map(|phase| [member.name.clone(), phase.name.clone()])
            })
            .collect();
        if (self.phase.as_ref()).is_none_or(|phase| !phases.contains(phase)) {
            self.phase = phases.first().cloned();
        }
        let words = |[pattern, phase]: &[String; 2]| match patterns.len() {
            1 => phase.clone(),
            _ => format!("{phase} of {pattern}"),
        };
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "structure");
            let id = format!("structure of {OF}");
            let file = self.cif.as_deref().and_then(Path::file_name);
            let shown = match (file, &self.phase) {
                (Some(file), _) => file.to_string_lossy().into_owned(),
                (None, Some(phase)) => words(phase),
                (None, None) => "none yet".into(),
            };
            let combo = ComboBox::from_id_salt(&id).selected_text(shown);
            let combo = combo.show_ui(ui, |ui| {
                for phase in &phases {
                    let chosen = self.cif.is_none() && self.phase.as_ref() == Some(phase);
                    if ui.selectable_label(chosen, words(phase)).clicked() {
                        self.cif = None;
                        self.phase = Some(phase.clone());
                    }
                }
                if ui.selectable_label(false, "a CIF…").clicked() {
                    requests.push(Request::Files(Purpose::CalculatorCif));
                }
            });
            name(ui.ctx(), combo.response.id, &id);
        });
    }

    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let before = self.kind;
        let own = Kind::ALL.iter().find(|own| own.0 == self.kind);
        let (_, title, fields) = own.expect("every kind is listed");
        let id = "kind of calculation";
        let combo = ComboBox::from_id_salt(id)
            .width(230.0)
            .selected_text(*title);
        let combo = combo.show_ui(ui, |ui| {
            for (kind, title, _) in Kind::ALL {
                ui.selectable_value(&mut self.kind, kind, title);
            }
        });
        name(ui.ctx(), combo.response.id, id);
        if self.kind != before {
            self.answer = Answer::default();
            self.file = None;
        }
        match before {
            Kind::Convert => choice(ui, desk, "the value is", &mut self.unit),
            Kind::Factors => {
                self.structure(ui, desk, requests);
                choice(ui, desk, "radiation", &mut self.radiation);
            }
            Kind::Positions => {
                self.structure(ui, desk, requests);
                choice(ui, desk, "X along", &mut self.frame);
                ui.checkbox(&mut self.cartesian, "the numbers are Å in these axes");
            }
            Kind::Displacements => {
                choice(ui, desk, "the values are", &mut self.displacement);
                ui.checkbox(&mut self.shelx, "six in the order 11 22 33 23 13 12");
            }
            Kind::Orientation => {
                ui.checkbox(&mut self.reciprocal_rows, "a*, b*, c* are the rows");
            }
            Kind::Radii | Kind::Faces | Kind::File => {
                let asks = match before {
                    Kind::Faces => "Choose a file of faces…",
                    Kind::File => "Choose the P4P, M50 or .x…",
                    _ => "Choose the table of radii…",
                };
                ui.horizontal(|ui| {
                    if ui.button(asks).clicked() {
                        requests.push(Request::Files(Purpose::CalculatorFile));
                    }
                    if let Some(file) = self.file.as_deref().and_then(Path::file_name) {
                        ui.label(file.to_string_lossy());
                    }
                });
            }
            Kind::Molecule => {
                ui.horizontal(|ui| {
                    if ui.button("Choose the molecule…").clicked() {
                        requests.push(Request::Files(Purpose::CalculatorMolecule));
                    }
                    if let Some(file) = self.molecule.as_deref().and_then(Path::file_name) {
                        ui.label(file.to_string_lossy());
                    }
                });
                ui.checkbox(&mut self.without_hydrogens, "without hydrogen");
            }
            _ => {}
        }
        for own @ (label, hint) in *fields {
            let text = self.texts.entry(label).or_default();
            if LISTS.contains(own) {
                ui.horizontal(|ui| {
                    caption(ui, desk.colors, label);
                    let field = TextEdit::multiline(text).hint_text(*hint).desired_rows(2);
                    let response = ui.add(field.desired_width(210.0));
                    name(ui.ctx(), response.id, &format!("{label} of {OF}"));
                });
            } else {
                field(ui, desk, (label, hint, OF), text);
            }
        }
        if ui.button("Calculate").clicked() {
            match self.read() {
                Ok(asked) => {
                    let snapshot = Arc::clone(&desk.view.snapshot);
                    let pattern = self.phase.as_ref().map(|[pattern, _]| pattern.clone());
                    self.answer.ask(ui.ctx(), move || {
                        let cif = |phase: Option<&str>| {
                            view::structure(&snapshot, pattern.as_deref(), phase)
                        };
                        calculate(&asked, cif).map_err(|error| error.to_string())
                    });
                }
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        if let Some(text) = self.answer.get().and_then(Calculated::cif)
            && ui.button("Save the CIF of the body…").clicked()
        {
            let cif = Export::Cif(text.to_owned());
            requests.push(Request::Files(Purpose::Export(cif)));
        }
        (self.answer).show(ui, desk.colors, "calculated", Calculated::text);
    }
}
