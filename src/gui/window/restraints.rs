//! Restraints: those there are, with their values, and a form for another one.

use crate::engine::{Image, Quantity, Restraint};
use crate::mcp::restraints::{ANGLES, DISTANCES, EXAMPLE, parse, text};
use crate::project::Command;
use egui::{TextEdit, Ui};

use super::Request;
use super::desk::{Desk, caption, colored, heading, name};
use super::magnetic::pick;
use crate::gui::cells;

const KINDS: [&str; 7] = [
    "distance",
    "angle",
    "torsion angle",
    "difference of two distances",
    "size of a moment",
    "real part of a wave of a moment",
    "sum of parameters",
];

/// What each atom of a kind is.
const ATOMS: [&[&str]; 7] = [
    &["from atom", "to atom"],
    &[
        "atom at one end",
        "atom at the corner",
        "atom at the other end",
    ],
    &["first atom", "second atom", "third atom", "fourth atom"],
    &["from atom", "to atom", "minus from atom", "minus to atom"],
    &["atom"],
    &["atom"],
    &[],
];

/// The next restraint, before it is added.
#[derive(Default)]
pub struct Form {
    /// Position in [`KINDS`].
    kind: usize,
    phase: usize,
    atoms: [usize; 4],
    /// An operation for each atom, or nothing for the atom of the list.
    images: [String; 4],
    /// Which wave of the moment, from 1, the first one if nothing is typed.
    wave: String,
    terms: String,
    target: String,
    sigma: String,
}

fn set(all: Vec<Restraint>) -> Vec<Command> {
    vec![Command::SetRestraints(all)]
}

impl Form {
    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        all: &[Restraint],
        requests: &mut Vec<Request>,
    ) {
        for (index, restraint) in all.iter().enumerate() {
            listed(ui, desk, all, index, restraint);
        }
        heading(ui, "Another restraint");
        let own = desk.view.snapshot.experiment.patterns.iter();
        let mut phases: Vec<(String, Vec<String>)> = Vec::new();
        for phase in own.flat_map(|member| &member.setup.phases) {
            if phases.iter().all(|(known, _)| *known != phase.name) {
                let sites = phase.sites().into_iter().map(|site| site.label);
                phases.push((phase.name.clone(), sites.collect()));
            }
        }
        phases.retain(|(_, sites)| !sites.is_empty());
        let of = "of the restraint";
        pick(
            ui,
            desk,
            "kind",
            of,
            &KINDS.map(str::to_owned),
            &mut self.kind,
        );
        let unit = match self.kind {
            0 | 3 => " (Å)",
            1 | 2 => " (°)",
            4 | 5 => " (μB)",
            _ => "",
        };
        let field = |ui: &mut Ui, label: &str, hint: &str, text: &mut String| {
            ui.horizontal(|ui| {
                let shown = label.rsplit_once(", ").map_or(label, |(_, own)| own);
                caption(ui, desk.colors, shown);
                let edit = TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(edit.desired_width(220.0));
                name(ui.ctx(), response.id, &format!("{label} {of}"));
            });
        };
        if ATOMS[self.kind].is_empty() {
            let hint = "1 A/Si/occ + 1 A/Al/occ";
            field(ui, "factors and parameters", hint, &mut self.terms);
        } else if phases.is_empty() {
            ui.label("no phase has atoms");
            return;
        } else {
            let names: Vec<String> = phases.iter().map(|(name, _)| name.clone()).collect();
            if names.len() > 1 {
                pick(ui, desk, "phase", of, &names, &mut self.phase);
            }
            self.phase = self.phase.min(names.len() - 1);
            for (place, label) in ATOMS[self.kind].iter().enumerate() {
                let atom = &mut self.atoms[place];
                pick(ui, desk, label, of, &phases[self.phase].1, atom);
                if !matches!(self.kind, 4 | 5) {
                    let label = format!("{label}, symmetry");
                    let hint = "x,y,z as in the list, or 1-x,y,z+1";
                    field(ui, &label, hint, &mut self.images[place]);
                }
            }
            if self.kind == 5 {
                field(ui, "wave", "1", &mut self.wave);
            }
        }
        field(ui, &format!("value{unit}"), "", &mut self.target);
        let usual = usual(self.kind).map_or_else(String::new, cells::number);
        field(ui, &format!("σ{unit}"), &usual, &mut self.sigma);
        if ui.button("Add restraint").clicked() {
            match self.read(&phases) {
                Ok(new) => {
                    self.target.clear();
                    desk.change(set(all.iter().cloned().chain([new]).collect()));
                }
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        desk.line(ui, "restraint", "add", "", |text| {
            let more = all.iter().cloned().chain([parse(text)?]);
            Ok(set(more.collect()))
        });
        ui.label(colored(
            format!("the same in one line: {EXAMPLE}"),
            desk.colors.muted,
        ));
    }

    fn read(&self, phases: &[(String, Vec<String>)]) -> Result<Restraint, String> {
        let number = |text: &str, what: &str| {
            cells::parse_optional(text).map_err(|error| format!("{what}: {error}"))
        };
        let target = number(&self.target, "value")?.ok_or("type the value of the restraint")?;
        let sigma = number(&self.sigma, "σ")?.or(usual(self.kind));
        let sigma = sigma.ok_or("type the σ of the restraint")?;
        if ATOMS[self.kind].is_empty() {
            let numbers = [target, sigma].map(cells::number);
            return parse(&format!(
                "sum: {} = {} ± {}",
                self.terms.trim(),
                numbers[0],
                numbers[1]
            ));
        }
        let (phase, sites) = &phases[self.phase];
        let phase = phase.clone();
        let label = |place: usize| &sites[self.atoms[place]];
        let atom = |place: usize| {
            let text = format!("{} {}", label(place), self.images[place].trim());
            Image::parse(&text).map_err(|error| error.to_string())
        };
        let quantity = match self.kind {
            0 => Quantity::Distance {
                phase,
                atoms: [atom(0)?, atom(1)?],
            },
            1 => Quantity::Angle {
                phase,
                atoms: [atom(0)?, atom(1)?, atom(2)?],
            },
            2 => Quantity::Torsion {
                phase,
                atoms: [atom(0)?, atom(1)?, atom(2)?, atom(3)?],
            },
            3 => Quantity::Difference {
                phase,
                atoms: [[atom(0)?, atom(1)?], [atom(2)?, atom(3)?]],
            },
            4 => Quantity::Moment {
                phase,
                atom: label(0).clone(),
            },
            _ => Quantity::RealPart {
                phase,
                atom: label(0).clone(),
                wave: match self.wave.trim() {
                    "" => 1,
                    text => cells::parse_whole(text).map_err(|error| format!("wave: {error}"))?,
                },
            },
        };
        Ok(Restraint {
            quantity,
            target,
            sigma,
        })
    }
}

/// The σ of a kind when nobody says another.
fn usual(kind: usize) -> Option<f64> {
    match kind {
        0 | 3 => Some(DISTANCES),
        1 | 2 => Some(ANGLES),
        _ => None,
    }
}

fn listed(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    all: &[Restraint],
    index: usize,
    restraint: &Restraint,
) {
    let n = index + 1;
    let whole = text(restraint);
    ui.horizontal(|ui| {
        let remove = ui.button("Remove");
        name(ui.ctx(), remove.id, &format!("Remove restraint {n}"));
        if remove.clicked() {
            desk.change(set(crate::gui::model::without(all, index)));
        }
        ui.label(whole.rsplit_once(" = ").map_or(&*whole, |(what, _)| what));
    });
    let keys = [format!("restraint {n} value"), format!("restraint {n} σ")];
    ui.horizontal(|ui| {
        for (key, label, shown) in [
            (&keys[0], "value", restraint.target),
            (&keys[1], "σ", restraint.sigma),
        ] {
            ui.label(label);
            let title = format!("{label} of restraint {n}");
            desk.edit(ui, key, &title, &cells::number(shown), 80.0, |text| {
                let wanted = cells::parse_value(text)?;
                let mut changed = all.to_vec();
                match label {
                    "value" => changed[index].target = wanted,
                    _ => changed[index].sigma = wanted,
                }
                Ok(set(changed))
            });
        }
    });
    for key in &keys {
        desk.reason(ui, key);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_form_makes_what_the_line_makes() {
        let phases = [("A".into(), vec!["Si".into(), "O".into(), "Al".into()])];
        for (kind, atoms, line) in [
            (0, [0, 1, 0, 0], "A: Si - O 1-x,y,z = 1.61 ± 0.02"),
            (1, [1, 0, 1, 0], "A: O - Si 1-x,y,z - O = 1.61 ± 2"),
            (2, [1, 0, 1, 2], "A: O - Si 1-x,y,z - O - Al = 1.61 ± 2"),
            (
                3,
                [0, 1, 2, 1],
                "A: Si - O 1-x,y,z minus Al - O = 1.61 ± 0.02",
            ),
        ] {
            let mut form = Form {
                kind,
                atoms,
                target: "1.61".into(),
                ..Form::default()
            };
            form.images[1] = "1-x,y,z".into();
            assert_eq!(form.read(&phases), parse(line), "{line}");
        }
        let mut moment = Form {
            kind: 4,
            atoms: [2, 0, 0, 0],
            target: "4".into(),
            ..Form::default()
        };
        assert!(moment.read(&phases).is_err());
        moment.sigma = "0.1".into();
        assert_eq!(moment.read(&phases), parse("A: moment Al = 4 ± 0.1"));
        moment.kind = 5;
        for (wave, line) in [
            ("", "A: real part of wave 1 of Al = 4 ± 0.1"),
            ("2", "A: real part of wave 2 of Al = 4 ± 0.1"),
        ] {
            moment.wave = wave.into();
            assert_eq!(moment.read(&phases), parse(line));
        }
        let sum = Form {
            kind: 6,
            terms: "1 A/Si/occ + 1 A/Al/occ".into(),
            target: "1".into(),
            sigma: "0.01".into(),
            ..Form::default()
        };
        let line = "sum: 1 A/Si/occ + 1 A/Al/occ = 1 ± 0.01";
        assert_eq!(sum.read(&phases), parse(line));
    }
}
