//! Data as a counter would give them for the model, of a powder or a crystal.

use crate::project::{CrystalSimulation, FieldAt, Polarized, Simulation, Steps};
use egui::{TextEdit, Ui};

use super::desk::{Desk, caption, colored, name};
use super::{Purpose, Request};
use crate::gui::cells::{parse_optional, parse_value, parse_whole};
use crate::gui::session::Export;

pub struct Simulate {
    seed: String,
    counts: String,
    /// From, to and step.
    steps: [String; 3],
    crystal: Crystal,
}

impl Default for Simulate {
    fn default() -> Self {
        Self {
            seed: "1".into(),
            counts: String::new(),
            steps: Default::default(),
            crystal: Crystal::default(),
        }
    }
}

impl Simulate {
    fn read(&self) -> Result<Simulation, String> {
        let steps = match self.steps.each_ref().map(|text| text.trim()) {
            ["", "", ""] => None,
            [from, to, step] => Some(Steps {
                from: parse_value(from)?,
                to: parse_value(to)?,
                step: parse_value(step)?,
            }),
        };
        Ok(Simulation {
            seed: parse_whole(&self.seed)? as u64,
            counts: parse_optional(&self.counts)?,
            steps,
        })
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        pattern: usize,
        requests: &mut Vec<Request>,
    ) {
        let Some(member) = desk.view.snapshot.experiment.patterns.get(pattern) else {
            return;
        };
        let about = "The calculated pattern with the noise of counting, written as a data file: a \
                     refinement of it shows what such a measurement could tell.";
        ui.label(colored(about, desk.colors.muted));
        let of_steps = match desk.view.snapshot.has_data() {
            true => "as the data",
            false => "needed",
        };
        let [from, to, step] = &mut self.steps;
        for (label, hint, text) in [
            ("seed", "", &mut self.seed),
            ("highest counts", "as calculated", &mut self.counts),
            ("from", of_steps, from),
            ("to", of_steps, to),
            ("step", of_steps, step),
        ] {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let field = TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(field.desired_width(90.0));
                name(ui.ctx(), response.id, &format!("{label} of the simulation"));
            });
        }
        if ui
            .button(format!("Write data for {}…", member.name))
            .clicked()
        {
            let read = self.read().and_then(|own| {
                let whole = own.steps.is_some() || desk.view.snapshot.has_data();
                let reason = "Simulated data: give from, to and step, as there are no data";
                whole.then_some(own).ok_or_else(|| reason.to_owned())
            });
            requests.push(match read {
                Ok(simulation) => Request::Files(Purpose::Export(Export::Simulated {
                    pattern: member.name.clone(),
                    simulation,
                })),
                Err(reason) => Request::Refuse(reason),
            });
        }
        ui.separator();
        self.crystal.show(ui, desk, &member.name, requests);
    }
}

struct Crystal {
    phase: String,
    from: String,
    to: String,
    wavelength: String,
    seed: String,
    counts: String,
    /// Three components along a, b, c, or the nine numbers of UB.
    field: String,
    polarization: String,
    flipper: String,
}

impl Default for Crystal {
    fn default() -> Self {
        Self {
            phase: String::new(),
            from: String::new(),
            to: String::new(),
            wavelength: String::new(),
            seed: "1".into(),
            counts: String::new(),
            field: String::new(),
            polarization: String::new(),
            flipper: String::new(),
        }
    }
}

fn field(text: &str) -> Result<Option<FieldAt>, String> {
    let parts = text.split([' ', ',', ';']).filter(|part| !part.is_empty());
    let read = parts.map(parse_value).collect::<Result<Vec<f64>, _>>()?;
    match read[..] {
        [] => Ok(None),
        [a, b, c] => Ok(Some(FieldAt::Along([a, b, c]))),
        [a, b, c, d, e, f, g, h, i] => {
            let rows = [[a, b, c], [d, e, f], [g, h, i]];
            Ok(Some(FieldAt::Orientation(rows)))
        }
        _ => Err(
            "Simulated reflections: a field has three components, and a matrix UB nine numbers"
                .into(),
        ),
    }
}

impl Crystal {
    fn read(&self) -> Result<CrystalSimulation, String> {
        if self.from.trim().is_empty() || self.to.trim().is_empty() {
            return Err("Simulated reflections: give lowest and highest 2θ".into());
        }
        let own = [&self.polarization, &self.flipper].map(|text| parse_optional(text));
        let [polarization, flipper] = own;
        let (polarization, flipper) = (polarization?, flipper?);
        let field = field(&self.field)?;
        if field.is_none() && (polarization.is_some() || flipper.is_some()) {
            return Err("Simulated reflections: polarization and flipper need a field".into());
        }
        let phase = self.phase.trim();
        Ok(CrystalSimulation {
            phase: (!phase.is_empty()).then(|| phase.to_owned()),
            from: parse_value(&self.from)?,
            to: parse_value(&self.to)?,
            wavelength: parse_optional(&self.wavelength)?,
            counts: parse_optional(&self.counts)?,
            seed: parse_whole(&self.seed)? as u64,
            polarized: field.map(|field| Polarized {
                field,
                polarization: polarization.unwrap_or(1.0),
                flipper: flipper.unwrap_or(1.0),
            }),
        })
    }

    fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, pattern: &str, requests: &mut Vec<Request>) {
        let about = "Every reflection of a single crystal between two angles, satellites included, \
                     as a list of F² that can be loaded; with a field, flipping ratios.";
        ui.label(colored(about, desk.colors.muted));
        for (label, hint, text) in [
            ("phase", "the only one", &mut self.phase),
            ("lowest 2θ", "needed", &mut self.from),
            ("highest 2θ", "needed", &mut self.to),
            ("wavelength", "of the pattern", &mut self.wavelength),
            ("crystal seed", "", &mut self.seed),
            ("strongest counts", "no noise", &mut self.counts),
            ("field or UB", "none", &mut self.field),
            ("polarization", "1", &mut self.polarization),
            ("flipper", "1", &mut self.flipper),
        ] {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let edit = TextEdit::singleline(text).hint_text(hint);
                let mut response = ui.add(edit.desired_width(130.0));
                if label == "field or UB" {
                    response = response.on_hover_text(
                        "Three components along a, b, c; or UB by rows, nine numbers that turn h, \
                         k, l into Å⁻¹ without 2π, for a field along its third axis",
                    );
                }
                name(ui.ctx(), response.id, &format!("{label} of the simulation"));
            });
        }
        if ui
            .button(format!("Write reflections for {pattern}…"))
            .clicked()
        {
            requests.push(match self.read() {
                Ok(simulation) => Request::Files(Purpose::Export(Export::SimulatedCrystal {
                    pattern: pattern.to_owned(),
                    simulation,
                })),
                Err(reason) => Request::Refuse(reason),
            });
        }
    }
}
