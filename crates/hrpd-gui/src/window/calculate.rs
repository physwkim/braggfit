//! Small calculations with a cell, a group, a formula or a structure.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use egui::{ComboBox, TextEdit, Ui};
use hrpd_crystal::{
    AskSymmetry, Calculate, Calculated, Matter, Named, Radiation, Unit, calculate, input,
};
use hrpd_mcp::view;

use super::crystal::{Answer, each, field, given};
use super::desk::{Desk, caption, name};
use super::{Purpose, Request};
use crate::cells::{parse_optional, parse_value};

const OF: &str = "the calculation";

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Planes,
    Convert,
    Angles,
    Transform,
    Points,
    Matter,
    Factors,
    Symmetry,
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

const LISTS: [Field; 4] = [HKL, POINTS, OF_ANGLES, DIRECTIONS];

impl Kind {
    const ALL: [(Self, &'static str, &'static [Field]); 8] = [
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
    ];
}

pub struct Calculator {
    kind: Kind,
    texts: BTreeMap<&'static str, String>,
    unit: Unit,
    radiation: Radiation,
    /// Instead of a phase.
    pub cif: Option<PathBuf>,
    /// Its pattern and its name.
    phase: Option<[String; 2]>,
    answer: Answer<Calculated>,
}

impl Default for Calculator {
    fn default() -> Self {
        Self {
            kind: Kind::Planes,
            texts: BTreeMap::new(),
            unit: Unit::default(),
            radiation: Radiation::default(),
            cif: None,
            phase: None,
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

    /// Those that are listed, or how far down in d all of them are wanted.
    fn reflections(&self) -> Result<(Vec<hrpd_crystal::Vector>, Option<f64>), String> {
        let (hkl, d_min) = (self.list(HKL, input::vector)?, self.number(D_MIN)?);
        match hkl.is_empty() && d_min.is_none() {
            true => Err("type h k l, or the d down to which all reflections are wanted".into()),
            false => Ok((hkl, d_min)),
        }
    }

    fn read(&self) -> Result<Calculate, String> {
        let cell = || input::cell(self.text(CELL));
        let group = given(self.text(GROUP)).map(str::to_owned);
        let wavelength = self.number(WAVELENGTH);
        Ok(match self.kind {
            Kind::Planes => {
                let cell = cell()?;
                let (hkl, d_min) = self.reflections()?;
                Calculate::Planes {
                    cell,
                    group,
                    wavelength: wavelength?,
                    hkl,
                    d_min,
                }
            }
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
            Kind::Factors => {
                let (hkl, d_min) = self.reflections()?;
                Calculate::Factors {
                    cif: self.cif.clone(),
                    phase: self.phase.as_ref().map(|[_, phase]| phase.clone()),
                    radiation: self.radiation,
                    wavelength: wavelength?,
                    hkl,
                    d_min,
                }
            }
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
        }
        match before {
            Kind::Convert => choice(ui, desk, "the value is", &mut self.unit),
            Kind::Factors => {
                self.structure(ui, desk, requests);
                choice(ui, desk, "radiation", &mut self.radiation);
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
                        calculate(&asked, cif).map_err(|error| {
                            let reason = error.to_string();
                            match &asked {
                                Calculate::Factors { cif: Some(own), .. } => {
                                    let place = format!("{}: ", own.display());
                                    let reason = reason.strip_prefix(&place).unwrap_or(&reason);
                                    format!("{place}{reason}")
                                }
                                _ => reason,
                            }
                        })
                    });
                }
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        (self.answer).show(ui, desk.colors, "calculated", Calculated::text);
    }
}
