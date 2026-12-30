//! The superspace groups of a group with waves.

use crate::engine::Phase;
use crate::mcp::groups::superspace::{AskSuperspace, SuperspaceGroups, superspaces};
use egui::{Checkbox, Ui};

use super::super::Request;
use super::super::crystal::{Answer, field, given};
use super::super::desk::Desk;
use super::OF;
use crate::gui::modulated::set;

struct Listed {
    asked: AskSuperspace,
    phase: Option<Phase>,
    all: Answer<SuperspaceGroups>,
}

#[derive(Default)]
pub struct Waves {
    count: String,
    waves: String,
    is_grey: bool,
    number: String,
    listed: Option<Listed>,
}

impl Waves {
    pub fn is_listed(&self) -> bool {
        self.listed.is_some()
    }

    /// `group` is the chosen one, and `is_space` tells that it is a space group.
    pub fn ask(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        group: Option<String>,
        is_space: bool,
        phases: &[Phase],
        requests: &mut Vec<Request>,
    ) {
        for (label, hint, text) in [
            ("number of waves", "1", &mut self.count),
            ("wave vectors", "all, or 0 0 0.31; 0.2 0 0", &mut self.waves),
        ] {
            field(ui, desk, (label, hint, OF), text);
        }
        if is_space {
            let about = "For a crystal whose moments are all in the waves";
            let own = Checkbox::new(&mut self.is_grey, "Average with time reversal");
            ui.add(own).on_hover_text(about);
        }
        let mut wanted = None;
        ui.horizontal_wrapped(|ui| {
            let about = "The superspace groups that the chosen group makes with waves.";
            let button = group.is_some().then(|| ui.button("Superspace groups"));
            if button.is_some_and(|own| own.on_hover_text(about).clicked()) {
                wanted = Some((group, None));
            }
            let about = "Those of the space group of the phase, with its own waves if it is \
                         modulated and none are given.";
            for phase in phases {
                let button = ui.button(format!("Superspace groups of {}", phase.name));
                if button.on_hover_text(about).clicked() {
                    wanted = Some((None, Some(phase.clone())));
                }
            }
        });
        let Some((group, phase)) = wanted else { return };
        let count = given(&self.count).map(str::parse).transpose();
        let Ok(count) = count else {
            let reason = "the number of waves is 1, 2 or 3";
            requests.push(Request::Refuse(reason.into()));
            return;
        };
        self.number.clear();
        self.list(
            ui,
            AskSuperspace {
                group,
                phase: None,
                grey: is_space && self.is_grey,
                waves: given(&self.waves).map(str::to_owned),
                count,
                pick: None,
            },
            phase,
        );
    }

    fn list(&mut self, ui: &Ui, asked: AskSuperspace, phase: Option<Phase>) {
        let mut all = Answer::default();
        let (own, of) = (asked.clone(), phase.clone());
        all.ask(ui.ctx(), move || superspaces(&own, of.as_ref()));
        self.listed = Some(Listed { asked, phase, all });
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        phases: &[Phase],
        requests: &mut Vec<Request>,
    ) {
        if ui.button("Close superspace groups").clicked() {
            self.listed = None;
        }
        let Some(listed) = &mut self.listed else {
            return;
        };
        let label = ("number in the list", "1", OF);
        field(ui, desk, label, &mut self.number);
        let number = given(&self.number).map(str::parse::<usize>);
        let mut picked = None;
        ui.horizontal_wrapped(|ui| {
            if ui.button("All operations").clicked() {
                picked = Some(None);
            }
            let phase = listed.phase.as_ref();
            let phase = phase.and_then(|of| phases.iter().find(|own| own.name == of.name));
            if let Some(phase) = phase.filter(|own| own.modulated.is_some()) {
                let about = "The operations become the superspace group of the phase, whose wave \
                             has to be one of the group.";
                let button = ui.button(format!("Use for {}", phase.name));
                if button.on_hover_text(about).clicked() {
                    picked = Some(Some(phase));
                }
            }
        });
        if let Some(phase) = picked {
            let found = listed.all.ready(ui, desk.colors);
            let count = found.map_or(0, |own| own.groups.len());
            let number = match number {
                Some(Ok(number)) if (1..=count).contains(&number) => number,
                _ => {
                    let reason = format!("give a number of the list, 1 to {count}");
                    requests.push(Request::Refuse(reason));
                    return;
                }
            };
            match (phase, found) {
                (Some(phase), Some(found)) => {
                    let mut made = phase.modulated.clone();
                    if let Some(made) = &mut made {
                        made.operations
                            .clone_from(&found.groups[number - 1].operations);
                    }
                    desk.change(vec![set(&phase.name, made)]);
                }
                _ => {
                    let asked = AskSuperspace {
                        pick: Some(number),
                        ..listed.asked.clone()
                    };
                    let phase = listed.phase.clone();
                    self.list(ui, asked, phase);
                    return;
                }
            }
        }
        let title = "superspace groups";
        (listed.all).show(ui, desk.colors, title, SuperspaceGroups::text);
    }
}
