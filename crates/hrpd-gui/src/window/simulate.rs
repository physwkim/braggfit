//! Data as a counter would give them for the model.

use egui::{TextEdit, Ui};
use hrpd_project::{Simulation, Steps};

use super::desk::{Desk, caption, colored, name};
use super::{Purpose, Request};
use crate::cells::{parse_optional, parse_value, parse_whole};
use crate::session::Export;

pub struct Simulate {
    seed: String,
    counts: String,
    /// From, to and step.
    steps: [String; 3],
}

impl Default for Simulate {
    fn default() -> Self {
        Self {
            seed: "1".into(),
            counts: String::new(),
            steps: Default::default(),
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
    }
}
