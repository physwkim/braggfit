//! The space groups that go with the intensities of a Le Bail or Pawley fit.

use std::path::{Path, PathBuf};

use crate::mcp::absences::{GroupsFromReflections, against, doubts, head};
use crate::mcp::groups::{SpaceGroupOf, System, by_hall};
use crate::project::absences::Absences;
use egui::{Button, Checkbox, ComboBox, ScrollArea, Ui};

use super::crystal::field;
use super::desk::{Desk, caption, colored, name};
use super::{Purpose, Request};
use crate::gui::cells::parse_optional;
use crate::gui::session::{Action, Subject};

const OF: &str = "the reflections";

#[derive(Default)]
pub struct Form {
    /// Instead of a phase.
    pub file: Option<PathBuf>,
    phase: Option<String>,
    system: Option<System>,
    primitive: bool,
    from: String,
    to: String,
    apart: String,
    seen: String,
    sigmas: String,
}

impl Form {
    fn read(&self, pattern: &str, phase: Option<&String>) -> Result<GroupsFromReflections, String> {
        let list = self.file.is_some();
        if !list && phase.is_none() {
            return Err(format!(
                "{pattern} has no phase of a Le Bail or Pawley fit: fit one, or choose a list"
            ));
        }
        Ok(GroupsFromReflections {
            path: self.file.clone(),
            pattern: (!list).then(|| pattern.to_owned()),
            phase: phase.filter(|_| !list).cloned(),
            system: self.system.map(Into::into),
            primitive: self.primitive,
            from: parse_optional(&self.from)?,
            to: parse_optional(&self.to)?,
            apart: parse_optional(&self.apart)?,
            seen: parse_optional(&self.seen)?,
            sigmas: parse_optional(&self.sigmas)?,
            most: None,
        })
    }

    /// Gives the group that is clicked.
    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        pattern: usize,
        requests: &mut Vec<Request>,
    ) -> Option<&'static SpaceGroupOf> {
        let about = "The groups that forbid no reflection seen by a Le Bail or Pawley fit. Fit \
                     with a group without glide planes and screw axes first.";
        ui.label(colored(about, desk.colors.muted));
        let member = desk.view.snapshot.experiment.patterns.get(pattern);
        let phases = member.map_or(&[][..], |member| &member.setup.phases);
        let phases: Vec<_> = phases.iter().filter(|own| own.lebail).collect();
        let named = phases
            .iter()
            .find(|own| Some(&own.name) == self.phase.as_ref());
        let phase = named.or(phases.first()).map(|own| own.name.clone());
        let list = self.file.as_deref().and_then(Path::file_name);
        let list = list.map(|own| own.to_string_lossy().into_owned());
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "of");
            let shown = list.as_deref().or(phase.as_deref()).unwrap_or("none");
            let id = format!("of {OF}");
            let combo = ComboBox::from_id_salt(&id)
                .selected_text(shown)
                .width(110.0);
            let combo = combo.show_ui(ui, |ui| {
                for own in &phases {
                    let now = list.is_none() && phase.as_ref() == Some(&own.name);
                    if ui.selectable_label(now, &own.name).clicked() {
                        self.phase = Some(own.name.clone());
                        self.file = None;
                    }
                }
            });
            name(ui.ctx(), combo.response.id, &id);
            let about = "An .hkl file of FullProf from profile matching: h k l, multiplicity, \
                         intensity, σ, place and FWHM in each line";
            if ui.button("Choose a list…").on_hover_text(about).clicked() {
                requests.push(Request::Files(Purpose::ExtractedList));
            }
        });
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "system");
            let id = format!("system of {OF}");
            let shown = self.system.map_or("that of the phase", System::word);
            let combo = ComboBox::from_id_salt(&id)
                .selected_text(shown)
                .width(130.0);
            let combo = combo.show_ui(ui, |ui| {
                ui.selectable_value(&mut self.system, None, "that of the phase");
                for own in System::ALL {
                    ui.selectable_value(&mut self.system, Some(own), own.word());
                }
            });
            name(ui.ctx(), combo.response.id, &id);
        });
        for (label, hint, text) in [
            ("from", "the first place", &mut self.from),
            ("to", "the last place", &mut self.to),
            ("apart", "1 FWHM, nearer ones count as one", &mut self.apart),
            ("seen from", "1 % of the strongest", &mut self.seen),
            ("and above", "3 σ", &mut self.sigmas),
        ] {
            field(ui, desk, (label, hint, OF), text);
        }
        ui.add(Checkbox::new(
            &mut self.primitive,
            "Primitive lattices only",
        ));
        if ui.add(Button::new("Look for groups")).clicked() {
            let pattern = member.map_or("", |own| &own.name);
            match self.read(pattern, phase.as_ref()) {
                Ok(asked) => {
                    let base = desk.view.now();
                    let action = Action::Absences(Box::new(asked));
                    desk.session.send(action, base, Subject::Window);
                }
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        let place = desk.session.place();
        let (of, found) = place.absences.as_ref()?;
        ui.separator();
        if *of != desk.view.snapshot.revision {
            let about = "The project has changed since this was looked for.";
            ui.label(colored(about, desk.colors.muted));
        }
        self::found(ui, desk, found)
    }
}

fn found(ui: &mut Ui, desk: &Desk<'_>, found: &Absences) -> Option<&'static SpaceGroupOf> {
    ui.label(head(found));
    for own in doubts(found) {
        ui.label(colored(&own, desk.colors.muted));
    }
    let mut clicked = None;
    let scroll = ScrollArea::vertical().id_salt("groups of the reflections");
    scroll.auto_shrink([false, true]).show(ui, |ui| {
        let mut possible = None;
        for own in &found.candidates {
            let now = own.against.is_empty();
            if possible.replace(now) != Some(now) {
                ui.strong(match now {
                    true => "Possible, those with the fewest reflections first",
                    false => "One place against them",
                });
            }
            ui.horizontal_wrapped(|ui| {
                ui.label(format!("{} reflections:", own.allowed));
                for group in &own.groups {
                    let button = ui.small_button(&group.symbol);
                    if button
                        .on_hover_text(format!("No. {}", group.number))
                        .clicked()
                    {
                        clicked = by_hall(&group.hall);
                    }
                }
                if !now {
                    ui.label(colored(against(own), desk.colors.muted));
                }
            });
        }
        let left = format!("{} more sets have more against them", found.refused);
        ui.label(colored(&left, desk.colors.muted));
    });
    clicked
}
