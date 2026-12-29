//! The tables of the space groups and the magnetic space groups.

use braggfit_crystal::input::numbers;
use braggfit_crystal::{AskSymmetry, Calculate, Calculated, calculate};
use braggfit_engine::{Moments, Phase};
use egui::{Button, Checkbox, ComboBox, Sense, Ui};
use egui_extras::{Column, TableBuilder};

use braggfit_mcp::groups::placed::{Places, places};
use braggfit_mcp::groups::{
    AskMagneticGroup, FindGroups, Groups, KINDS, MagneticGroup, MagneticGroupOf, SpaceGroupOf,
    System, find_groups, magnetic_group, standard,
};

use braggfit_mcp::site_waves::{AskModulatedSite, ModulatedSites, modulated_sites};

use super::Request;
use super::crystal::{Answer, field, given};
use super::desk::{Desk, caption, colored, name};
use crate::magnetic::set;
use crate::session::SnapshotId;

mod lower;
mod superspace;

use lower::{Beside, Lower};
use superspace::Waves;

const OF: &str = "the groups";
/// Subgroups with the rotations or the translations of up to so many times fewer.
const SUBGROUPS: usize = 4;

#[derive(Clone, Copy, PartialEq)]
enum Chosen {
    Space(&'static SpaceGroupOf),
    Magnetic(&'static MagneticGroupOf),
}

#[derive(Default)]
pub struct Browser {
    pub reflections: super::absences::Form,
    /// Groups by the reflections, not from the tables.
    by_reflections: bool,
    asked: FindGroups,
    text: String,
    listed: Option<(FindGroups, Groups)>,
    chosen: Option<Chosen>,
    operations: String,
    /// The operations by which the chosen magnetic group was asked for.
    named: Option<String>,
    axes: String,
    origin: String,
    point: String,
    space: Answer<Calculated>,
    magnetic: Answer<MagneticGroup>,
    /// Of the snapshot with this number.
    places: Option<(SnapshotId, Answer<Places>)>,
    lower: Lower,
    superspace: Waves,
    waves: Option<Answer<ModulatedSites>>,
    average: String,
    harmonics: String,
    amplitudes: String,
}

fn choose<T: Copy + PartialEq>(
    ui: &mut Ui,
    desk: &Desk<'_>,
    label: &str,
    now: &mut Option<T>,
    all: &[(T, String)],
) {
    let id = format!("{label} of {OF}");
    caption(ui, desk.colors, label);
    let shown = all.iter().find(|own| Some(own.0) == *now);
    let shown = shown.map_or("any", |own| own.1.as_str());
    let combo = ComboBox::from_id_salt(&id)
        .selected_text(shown)
        .width(110.0);
    let combo = combo.height(300.0).show_ui(ui, |ui| {
        ui.selectable_value(now, None, "any");
        for (own, text) in all {
            ui.selectable_value(now, Some(*own), text);
        }
    });
    name(ui.ctx(), combo.response.id, &id);
}

impl Browser {
    fn views(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            for (magnetic, text) in [(false, "Space groups"), (true, "Magnetic groups")] {
                let now = !self.by_reflections && self.asked.magnetic == magnetic;
                if ui.selectable_label(now, text).clicked() {
                    self.asked.magnetic = magnetic;
                    self.by_reflections = false;
                }
            }
            ui.selectable_value(&mut self.by_reflections, true, "From reflections");
        });
    }

    fn filter(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        let hint = if self.asked.magnetic {
            "62.448, n'ma' or 62"
        } else {
            "21/c or 62"
        };
        field(ui, desk, ("find", hint, OF), &mut self.text);
        self.asked.text = given(&self.text).map(str::to_owned);
        ui.horizontal(|ui| {
            let all = System::ALL.map(|own| (own, own.word().to_owned()));
            choose(ui, desk, "system", &mut self.asked.system, &all);
        });
        ui.horizontal(|ui| {
            let all = ['P', 'A', 'B', 'C', 'I', 'F', 'R'].map(|own| (own, own.to_string()));
            choose(ui, desk, "lattice", &mut self.asked.lattice, &all);
        });
        if self.asked.magnetic {
            ui.horizontal(|ui| {
                let all = [1, 2, 3, 4].map(|own| (own, KINDS[usize::from(own)].to_owned()));
                choose(ui, desk, "type", &mut self.asked.kind, &all);
            });
        } else {
            let own = Checkbox::new(&mut self.asked.settings, "Settings with other axes too");
            ui.add(own);
        }
    }

    fn choose(&mut self, ctx: &egui::Context, chosen: Chosen) {
        self.chosen = Some(chosen);
        match chosen {
            Chosen::Space(own) => self.space.ask(ctx, move || {
                let asked = Calculate::Symmetry(AskSymmetry {
                    group: own.ask(),
                    subgroups: Some(SUBGROUPS),
                    ..AskSymmetry::default()
                });
                calculate(&asked, |_| Err("no phase is needed".into()))
                    .map_err(|error| error.to_string())
            }),
            Chosen::Magnetic(own) => {
                self.magnetic = Answer::default();
                self.places = None;
                if let Ok(asked) = self.of(own) {
                    self.magnetic.ask(ctx, move || magnetic_group(&asked));
                }
            }
        }
    }

    fn of(&self, group: &MagneticGroupOf) -> Result<AskMagneticGroup, String> {
        Ok(AskMagneticGroup {
            group: self.named.clone().unwrap_or_else(|| group.bns.to_owned()),
            axes: given(&self.axes).map(str::to_owned),
            origin: given(&self.origin).map(str::to_owned),
            point: given(&self.point).map(numbers::<3>).transpose()?,
        })
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        pattern: usize,
        requests: &mut Vec<Request>,
    ) {
        if self.superspace.is_listed() {
            let member = desk.view.snapshot.experiment.patterns.get(pattern);
            let phases = member.map_or(&[][..], |member| &member.setup.phases);
            self.superspace.show(ui, desk, phases, requests);
            return;
        }
        if self.asked.magnetic && self.lower.is_listed() {
            self.lower(ui, desk, pattern, requests);
            return;
        }
        if self.asked.magnetic
            && let Some(answer) = &mut self.waves
        {
            if ui.button("Close waves").clicked() {
                self.waves = None;
            } else {
                answer.show(ui, desk.colors, "waves", ModulatedSites::text);
            }
            return;
        }
        self.views(ui);
        if self.by_reflections {
            if let Some(own) = self.reflections.show(ui, desk, pattern, requests) {
                self.by_reflections = false;
                self.text.clone_from(&own.symbol);
                self.asked = FindGroups {
                    settings: !own.standard,
                    ..FindGroups::default()
                };
                self.choose(ui.ctx(), Chosen::Space(own));
            }
            return;
        }
        self.filter(ui, desk);
        if self.listed.as_ref().is_none_or(|own| own.0 != self.asked) {
            self.listed = Some((self.asked.clone(), find_groups(&self.asked)));
        }
        let Some((_, groups)) = &self.listed else {
            return;
        };
        if let Some(chosen) = table(ui, desk, groups, self.chosen) {
            self.named = None;
            self.choose(ui.ctx(), chosen);
        }
        if self.asked.magnetic {
            self.name_it(ui, desk, requests);
            self.waves(ui, desk, pattern, requests);
            self.lower(ui, desk, pattern, requests);
            if self.lower.is_listed() {
                return;
            }
        }
        self.with_waves(ui, desk, pattern, requests);
        ui.separator();
        match self.chosen {
            Some(Chosen::Space(own)) if !self.asked.magnetic => self.space(ui, desk, own),
            Some(Chosen::Magnetic(own)) if self.asked.magnetic => {
                self.magnetic(ui, desk, own, pattern, requests);
            }
            _ => {
                let about = "Click a group for its operations, sites and subgroups, or for the \
                             moments that it allows.";
                ui.label(colored(about, desk.colors.muted));
            }
        }
    }

    fn with_waves(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        pattern: usize,
        requests: &mut Vec<Request>,
    ) {
        let member = desk.view.snapshot.experiment.patterns.get(pattern);
        let phases = member.map_or(&[][..], |member| &member.setup.phases);
        let group = match self.chosen {
            Some(Chosen::Space(own)) if !self.asked.magnetic => Some(own.ask()),
            Some(Chosen::Magnetic(own)) if self.asked.magnetic => {
                Some(self.named.clone().unwrap_or_else(|| own.bns.to_owned()))
            }
            _ => None,
        };
        let is_space = !self.asked.magnetic;
        // The phase has a space group.
        let phases = if is_space { phases } else { &[] };
        (self.superspace).ask(ui, desk, group, is_space, phases, requests);
    }

    fn lower(&mut self, ui: &mut Ui, desk: &Desk<'_>, pattern: usize, requests: &mut Vec<Request>) {
        let member = desk.view.snapshot.experiment.patterns.get(pattern);
        let phases = member.map_or(&[][..], |member| &member.setup.phases);
        let chosen = match self.chosen {
            Some(Chosen::Magnetic(own)) => {
                Some(self.named.clone().unwrap_or_else(|| own.bns.to_owned()))
            }
            _ => None,
        };
        let beside = Beside {
            group: given(&self.operations).map(str::to_owned).or(chosen),
            axes: &self.axes,
            origin: &self.origin,
        };
        self.lower.ask(ui, desk, phases, &beside, requests);
        if self.lower.is_listed() {
            ui.separator();
            field(ui, desk, ("point", "x y z", OF), &mut self.point);
            (self.lower).show(ui, desk, phases, &self.point, requests);
        }
    }

    fn name_it(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let hint = "-x,y+1/2,-z,-1; -x,-y,-z,1 or -P 4n' 1'u";
        field(ui, desk, ("operations", hint, OF), &mut self.operations);
        let Some(text) = given(&self.operations) else {
            return;
        };
        let about = "The group that these operations, or those of a magnetic Hall symbol, make, \
                     in their own axes.";
        if !ui.button("Name the group").on_hover_text(about).clicked() {
            return;
        }
        let asked = AskMagneticGroup {
            group: text.to_owned(),
            ..AskMagneticGroup::default()
        };
        match magnetic_group(&asked) {
            Ok(found) => {
                self.named = Some(asked.group);
                self.axes.clear();
                self.origin.clear();
                self.choose(ui.ctx(), Chosen::Magnetic(found.group));
            }
            Err(reason) => requests.push(Request::Refuse(reason)),
        }
    }

    fn waves(&mut self, ui: &mut Ui, desk: &Desk<'_>, pattern: usize, requests: &mut Vec<Request>) {
        let member = desk.view.snapshot.experiment.patterns.get(pattern);
        let phases = member.map_or(&[][..], |member| &member.setup.phases);
        let phases = phases.iter().filter(|own| own.modulated.is_some());
        let operations = given(&self.operations);
        let superspace = operations.filter(|text| text.contains("x4") || text.contains('t'));
        if superspace.is_some() {
            for (label, hint, text) in [
                ("average position", "x y z", &mut self.average),
                ("harmonics", "1; 2", &mut self.harmonics),
                (
                    "amplitudes",
                    "D 1 0.01 0 0 0 0 0; O 1 0.1 0",
                    &mut self.amplitudes,
                ),
            ] {
                field(ui, desk, (label, hint, OF), text);
            }
        }
        ui.horizontal_wrapped(|ui| {
            let about = "The waves that the operations of superspace above allow there.";
            if superspace.is_some() && ui.button("Waves of a site").on_hover_text(about).clicked() {
                match given(&self.average).map(numbers::<3>).transpose() {
                    Ok(point) => {
                        let asked = AskModulatedSite {
                            group: superspace.map(str::to_owned),
                            point,
                            harmonics: given(&self.harmonics).map(str::to_owned),
                            amplitudes: given(&self.amplitudes).map(str::to_owned),
                            ..AskModulatedSite::default()
                        };
                        let mut answer = Answer::default();
                        answer.ask(ui.ctx(), move || modulated_sites(&asked, None));
                        self.waves = Some(answer);
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            let about = "The waves that the superspace group allows for each atom of the phase, \
                         and those of the equivalent atoms.";
            for phase in phases {
                let button = ui.button(format!("Waves in {}", phase.name));
                if button.on_hover_text(about).clicked() {
                    let (snapshot, name) = (desk.view.snapshot.clone(), phase.name.clone());
                    let mut answer = Answer::default();
                    answer.ask(ui.ctx(), move || {
                        let phase = braggfit_mcp::magnetic::phase(&snapshot, Some(&name))?;
                        modulated_sites(&AskModulatedSite::default(), Some(&phase))
                    });
                    self.waves = Some(answer);
                }
            }
        });
    }

    fn space(&mut self, ui: &mut Ui, desk: &Desk<'_>, own: &'static SpaceGroupOf) {
        ui.strong(format!("{}, No. {}", own.symbol, own.number));
        let mut next = None;
        if let Some(Calculated::Symmetry(found)) = self.space.ready(ui, desk.colors) {
            if !found.subgroups.is_empty() {
                let about = format!("maximal subgroups up to index {SUBGROUPS}:");
                ui.label(colored(&about, desk.colors.muted));
            }
            ui.horizontal_wrapped(|ui| {
                let mut had = Vec::new();
                for own in &found.subgroups {
                    let id = (own.number, own.index);
                    if had.contains(&id) {
                        continue;
                    }
                    had.push(id);
                    let button = ui.small_button(format!("{} ({})", own.symbol, own.index));
                    let button = button.on_hover_text(format!(
                        "No. {}, index {}, first with the axes and origin {}",
                        own.number, own.index, own.setting
                    ));
                    if button.clicked() {
                        next = standard(own.number);
                    }
                }
            });
        }
        if let Some(next) = next {
            self.choose(ui.ctx(), Chosen::Space(next));
        }
        (self.space).show(ui, desk.colors, "space group", Calculated::text);
    }

    fn magnetic(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        own: &'static MagneticGroupOf,
        pattern: usize,
        requests: &mut Vec<Request>,
    ) {
        ui.strong(format!("{}, BNS {}", own.symbol, own.bns));
        for (label, hint, text) in [
            ("point", "x y z", &mut self.point),
            ("axes", "0 1 0; 0 0 1; 1 0 0", &mut self.axes),
            ("origin", "0 0 1/4", &mut self.origin),
        ] {
            field(ui, desk, (label, hint, OF), text);
        }
        let about = "Site and moment of the point, and the group in other axes: new ones in those \
                     of the tables, by rows";
        if ui
            .add(Button::new("Calculate"))
            .on_hover_text(about)
            .clicked()
        {
            match self.of(own) {
                Ok(asked) => self.magnetic.ask(ui.ctx(), move || magnetic_group(&asked)),
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        let Some(found) = self.magnetic.ready(ui, desk.colors) else {
            return;
        };
        let member = desk.view.snapshot.experiment.patterns.get(pattern);
        let phases = member.map_or(&[][..], |member| &member.setup.phases);
        let snapshot = &desk.view.snapshot;
        for phase in phases {
            let about = "Where the group can lie in the axes of the phase with its wave vector, \
                         the operations there and the moments that the atoms may have.";
            let button = ui.button(format!("Places in {}", phase.name));
            if button.on_hover_text(about).clicked() {
                let (snapshot, name) = (snapshot.clone(), phase.name.clone());
                let mut answer = Answer::default();
                let of = desk.view.now();
                answer.ask(ui.ctx(), move || {
                    let phase = braggfit_mcp::magnetic::phase(&snapshot, Some(&name))?;
                    places(own.bns, &phase, None)
                });
                self.places = Some((of, answer));
            }
            let Some(before) = &phase.magnetic else {
                continue;
            };
            if !matches!(before.moments, Moments::Atoms(_)) {
                continue;
            }
            let about = "The operations as they are shown here become the magnetic symmetry of \
                         the phase; each has to be an operation of its space group, in its axes.";
            let button = ui.button(format!("Use for {}", phase.name));
            if button.on_hover_text(about).clicked() {
                let mut made = before.clone();
                made.operations.clone_from(&found.generators);
                desk.change(vec![set(&phase.name, Some(made))]);
            }
        }
        if self
            .places
            .as_ref()
            .is_some_and(|own| own.0 != desk.view.now())
        {
            self.places = None;
        }
        if let Some((_, answer)) = &mut self.places
            && let Some(found) = answer.ready(ui, desk.colors)
        {
            offer(ui, desk, phases, found);
        }
        (self.magnetic).show(ui, desk.colors, "magnetic group", MagneticGroup::text);
    }
}

fn offer(ui: &mut Ui, desk: &Desk<'_>, phases: &[Phase], found: &Places) {
    let phase = phases.iter().find(|own| own.name == found.phase);
    let magnetic = phase.and_then(|own| own.magnetic.as_ref());
    ui.strong(match &found.places[..] {
        [_] => format!("1 place in {}", found.phase),
        all => format!("{} places in {}", all.len(), found.phase),
    });
    let by_atoms = magnetic.is_some_and(|own| matches!(own.moments, Moments::Atoms(_)));
    if !by_atoms {
        let why = "The phase takes a group once it has moments given by atom: add them in \
                   Structure, Moments.";
        ui.label(colored(why, desk.colors.muted));
    }
    for (index, own) in found.places.iter().enumerate() {
        ui.label(format!("{}: axes and origin {}", index + 1, own.setting()));
        for line in own.moments() {
            ui.label(line);
        }
        let Some(made) = &own.structure else { continue };
        let button = ui.button(format!("Use place {}", index + 1));
        let about = "Gives the phase these operations and turns its moments, with their sizes, to \
                     where the group lets them be.";
        if button.on_hover_text(about).clicked() {
            desk.change(vec![set(&found.phase, Some(made.clone()))]);
        }
    }
}

fn table(ui: &mut Ui, desk: &Desk<'_>, groups: &Groups, chosen: Option<Chosen>) -> Option<Chosen> {
    ui.label(match groups.len() {
        0 => "no group fits".into(),
        1 => "1 group".into(),
        count => format!("{count} groups"),
    });
    let (heads, at) = match groups {
        Groups::Space(own) => (
            ["No.", "symbol", "system", "setting"],
            own.iter().map(|own| Chosen::Space(own)).collect::<Vec<_>>(),
        ),
        Groups::Magnetic(own) => (
            ["BNS", "symbol", "system", "type"],
            own.iter().map(|own| Chosen::Magnetic(own)).collect(),
        ),
    };
    let mut clicked = None;
    TableBuilder::new(ui)
        .id_salt("groups")
        .striped(true)
        .sense(Sense::click())
        .max_scroll_height(170.0)
        .auto_shrink([false, true])
        .column(Column::exact(62.0))
        .column(Column::remainder().clip(true))
        .column(Column::exact(92.0))
        .column(Column::exact(50.0))
        .header(20.0, |mut header| {
            for text in heads {
                header.col(|ui| {
                    ui.label(colored(text, desk.colors.muted));
                });
            }
        })
        .body(|body| {
            body.rows(20.0, at.len(), |mut row| {
                let own = at[row.index()];
                row.set_selected(chosen == Some(own));
                let (number, symbol, of, last) = match own {
                    Chosen::Space(own) => {
                        (own.number.to_string(), &own.symbol, own.number, own.setting)
                    }
                    Chosen::Magnetic(own) => {
                        let kind = KINDS[usize::from(own.kind)];
                        (own.bns.to_owned(), &own.symbol, own.number, kind)
                    }
                };
                for text in [&number, symbol, System::of(of).word(), last] {
                    row.col(|ui| {
                        ui.add(egui::Label::new(text).truncate().selectable(false));
                    });
                }
                if row.response().clicked() {
                    clicked = Some(own);
                }
            });
        });
    clicked
}
