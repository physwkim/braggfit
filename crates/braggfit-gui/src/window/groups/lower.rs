//! The subgroups of a magnetic group.

use braggfit_crystal::input::numbers;
use braggfit_engine::{Moments, Phase};
use braggfit_mcp::groups::KINDS;
use braggfit_mcp::groups::subgroups::{AskSubgroups, Subgroups, subgroups};
use braggfit_project::{Command, LowerSymmetry};
use egui::{Checkbox, Sense, Ui};
use egui_extras::{Column, TableBuilder};

use super::super::Request;
use super::super::crystal::{Answer, field, given};
use super::super::desk::{Desk, colored};
use super::{OF, choose};
use crate::magnetic::set;

struct Listed {
    asked: AskSubgroups,
    phase: Option<Phase>,
    of: String,
    all: Answer<Subgroups>,
    /// The number of one with its domains.
    picked: Option<(usize, Answer<Subgroups>)>,
}

pub struct Lower {
    index: String,
    kind: Option<u8>,
    no_grey: bool,
    listed: Option<Listed>,
}

impl Default for Lower {
    fn default() -> Self {
        Self {
            index: "2".into(),
            kind: None,
            no_grey: true,
            listed: None,
        }
    }
}

/// What the fields beside these ask for.
pub struct Beside<'a> {
    pub group: Option<String>,
    pub axes: &'a str,
    pub origin: &'a str,
}

impl Lower {
    pub fn is_listed(&self) -> bool {
        self.listed.is_some()
    }

    pub fn ask(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        phases: &[Phase],
        beside: &Beside<'_>,
        requests: &mut Vec<Request>,
    ) {
        ui.horizontal(|ui| {
            let all = [1, 2, 3, 4].map(|own| (own, KINDS[usize::from(own)].to_owned()));
            choose(ui, desk, "type of subgroups", &mut self.kind, &all);
        });
        field(ui, desk, ("index", "every index", OF), &mut self.index);
        ui.add(Checkbox::new(&mut self.no_grey, "Without grey groups"));
        ui.horizontal_wrapped(|ui| {
            let about = "The subgroups of the group that is chosen, or of the operations, that \
                         keep its cell.";
            let own = beside.group.clone().map(|own| (Some(own), None));
            let own = own.map(|own| ("Subgroups".to_owned(), own, about));
            let about =
                "The magnetic groups that moments with wave vector 0 can have in the phase.";
            let phases = phases.iter().map(|own| {
                (
                    format!("Subgroups of {}", own.name),
                    (None, Some(own)),
                    about,
                )
            });
            for (label, (group, phase), about) in own.into_iter().chain(phases) {
                if !ui.button(label).on_hover_text(about).clicked() {
                    continue;
                }
                match self.asked(group, beside) {
                    Ok(asked) => self.list(ui.ctx(), asked, phase.cloned()),
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            if self.is_listed() && ui.button("Close subgroups").clicked() {
                self.listed = None;
            }
        });
    }

    fn asked(&self, group: Option<String>, beside: &Beside<'_>) -> Result<AskSubgroups, String> {
        let index = given(&self.index).map(|text| match text.parse() {
            Ok(own) if own > 1 => Ok(own),
            _ => Err(format!("an index is a whole number from 2 on, not {text}")),
        });
        let index = index.transpose()?;
        // The axes beside are those of a group of the tables.
        let of_phase = group.is_none();
        let own = |text| given(text).filter(|_| !of_phase).map(str::to_owned);
        Ok(AskSubgroups {
            axes: own(beside.axes),
            origin: own(beside.origin),
            group,
            index,
            all: index.is_none(),
            kind: self.kind,
            no_grey: self.no_grey,
            ..AskSubgroups::default()
        })
    }

    fn list(&mut self, ctx: &egui::Context, asked: AskSubgroups, phase: Option<Phase>) {
        let of = phase.as_ref().map(|own| own.name.clone());
        let of = of.or(asked.group.clone()).unwrap_or_default();
        let mut all = Answer::default();
        let (own, crystal) = (asked.clone(), phase.clone());
        all.ask(ctx, move || subgroups(&own, crystal.as_ref()));
        self.listed = Some(Listed {
            asked,
            phase,
            of,
            all,
            picked: None,
        });
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        phases: &[Phase],
        point: &str,
        requests: &mut Vec<Request>,
    ) {
        // What was listed for a phase holds for the symmetry that it had then.
        let is_other = |then: &Phase| {
            let now = phases.iter().find(|own| own.name == then.name);
            now.is_none_or(|now| now.space_group().operations() != then.space_group().operations())
        };
        let of = self.listed.as_ref().and_then(|own| own.phase.as_ref());
        if of.is_some_and(is_other) {
            self.listed = None;
        }
        let Some(own) = &mut self.listed else {
            return;
        };
        let Some(found) = own.all.ready(ui, desk.colors) else {
            own.all.show(ui, desk.colors, "subgroups", Subgroups::text);
            return;
        };
        ui.strong(format!("{} subgroups of {}", found.list.len(), own.of));
        let chosen = own.picked.as_ref().map(|own| own.0);
        if let Some(number) = table(ui, desk, found, chosen) {
            match given(point).map(numbers::<3>).transpose() {
                Ok(point) => {
                    let asked = AskSubgroups {
                        pick: Some(number),
                        point,
                        ..own.asked.clone()
                    };
                    let phase = own.phase.clone();
                    let mut answer = Answer::default();
                    answer.ask(ui.ctx(), move || subgroups(&asked, phase.as_ref()));
                    own.picked = Some((number, answer));
                }
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        let Some((number, answer)) = &mut own.picked else {
            let about = "Click one for its domains, and for the sites into which the point above \
                         falls.";
            ui.label(colored(about, desk.colors.muted));
            return;
        };
        let Some(lower) = found.list.get(*number - 1) else {
            return;
        };
        ui.strong(lower.title(found.waves));
        ui.label(lower.generators.join("; "));
        if let Some(tables) = &lower.tables {
            ui.label(format!("axes and origin of the tables {tables}"));
        }
        if let Some(phase) = own.phase.as_ref().filter(|_| found.waves == 0) {
            let about = "The crystal stays the same: atoms that are no longer equivalent become \
                         atoms of their own, and what the subgroup leaves free can be refined. In \
                         a phase with moments these have to be operations of its magnetic \
                         symmetry.";
            let button = ui.button(format!("Write {} in it", phase.name));
            if button.on_hover_text(about).clicked() {
                let change = LowerSymmetry {
                    phase: phase.name.clone(),
                    operations: lower.generators.clone(),
                };
                desk.change(vec![Command::LowerSymmetry(Box::new(change))]);
            }
        }
        for phase in phases {
            let Some(before) = &phase.magnetic else {
                continue;
            };
            if found.waves > 0 || !matches!(before.moments, Moments::Atoms(_)) {
                continue;
            }
            let about = "These operations become the magnetic symmetry of the phase; each has to \
                         be an operation of its space group, in its axes.";
            let button = ui.button(format!("Use for {}", phase.name));
            if button.on_hover_text(about).clicked() {
                let mut made = before.clone();
                made.operations.clone_from(&lower.generators);
                desk.change(vec![set(&phase.name, Some(made))]);
            }
        }
        answer.show(ui, desk.colors, "domains", |own| {
            own.picked
                .as_ref()
                .map(|own| own.text())
                .unwrap_or_default()
        });
    }
}

fn table(ui: &mut Ui, desk: &Desk<'_>, all: &Subgroups, chosen: Option<usize>) -> Option<usize> {
    let mut clicked = None;
    TableBuilder::new(ui)
        .id_salt("subgroups")
        .striped(true)
        .sense(Sense::click())
        .max_scroll_height(170.0)
        .auto_shrink([false, true])
        .column(Column::exact(62.0))
        .column(Column::remainder().clip(true))
        .column(Column::exact(50.0))
        .column(Column::exact(50.0))
        .column(Column::exact(70.0))
        .header(20.0, |mut header| {
            for text in ["BNS", "symbol", "index", "type", "conjugates"] {
                header.col(|ui| {
                    ui.label(colored(text, desk.colors.muted));
                });
            }
        })
        .body(|body| {
            body.rows(20.0, all.list.len(), |mut row| {
                let number = row.index() + 1;
                let own = &all.list[row.index()];
                row.set_selected(chosen == Some(number));
                let (bns, symbol) = match own.group {
                    Some(own) => (own.bns, own.symbol.as_str()),
                    None => ("", "not in the tables"),
                };
                let (index, conjugates) = (own.index.to_string(), own.conjugates.to_string());
                let kind = KINDS[usize::from(own.kind)];
                for text in [bns, symbol, &index, kind, &conjugates] {
                    row.col(|ui| {
                        ui.add(egui::Label::new(text).truncate().selectable(false));
                    });
                }
                if row.response().clicked() {
                    clicked = Some(number);
                }
            });
        });
    clicked
}
