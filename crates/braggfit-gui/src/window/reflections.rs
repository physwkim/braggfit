//! The reflections of the pattern in view, or the pairs of atoms of a G(r), one by one.

use std::sync::Arc;

use braggfit_engine::{IntensityList, Merged, PairPeak};
use braggfit_mcp::reflections::{place, reflections_of};
use braggfit_project::Snapshot;
use braggfit_project::axis::Axis;
use braggfit_project::beside::Target;
use braggfit_project::numbers::{number, with_esd};
use braggfit_project::pairs::{self, Pairs};
use braggfit_project::reflections::{Listed, Reflections};
use egui::{Align, ComboBox, Label, Layout, TextEdit, Ui};
use egui_extras::{Column, TableBuilder};

use super::crystal::Answer;
use super::desk::{Desk, colored, name};
use super::{Purpose, Request};
use crate::session::Export;

enum Found {
    Reflections(Reflections),
    Pairs(Pairs),
}

#[derive(Default)]
pub struct Table {
    answer: Answer<Found>,
    of: Option<(Arc<Snapshot>, String, Option<f64>)>,
    /// All of them if there is none of this name.
    phase: Option<String>,
    in_view: bool,
    /// Of the pairs, as it is typed.
    reach: String,
}

const ABOUT: [&str; 6] = [
    "",
    "Of the first wavelength, with the shifts of the model; click a line to look at it",
    "",
    "|F|² of one cell in e² or fm²: how the calculated ones share out what was measured, or, after \
     a Le Bail fit, the extracted ones on the scale of the phase",
    "|F|² of the model; none in a Le Bail fit",
    "Full width at half maximum",
];

impl Table {
    /// What to look at.
    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        (pattern, range): (usize, (f64, f64)),
        requests: &mut Vec<Request>,
    ) -> Option<Target> {
        let (colors, snapshot) = (desk.colors, &desk.view.snapshot);
        let member = snapshot.experiment.patterns.get(pattern)?;
        let of_pairs = Axis::of(&member.setup) == Axis::Distance;
        let mut typing = false;
        if of_pairs {
            ui.horizontal(|ui| {
                ui.label("Pairs of atoms up to");
                let field = TextEdit::singleline(&mut self.reach).desired_width(60.0);
                let field = ui.add(field.hint_text("the end"));
                name(ui.ctx(), field.id, "reach of the pairs");
                typing = field.has_focus();
                ui.label("Å");
                field
                    .on_hover_text("If empty the end of the data, but not beyond 20 Å; at most 50");
            });
        }
        let reach = match self.reach.trim() {
            "" => None,
            _ if !of_pairs => None,
            text => match text.parse() {
                Ok(reach) => Some(reach),
                Err(_) => {
                    let text = format!("“{text}” is no distance in Å");
                    ui.label(colored(text, colors.critical));
                    return None;
                }
            },
        };
        let now = (self.of.as_ref()).is_some_and(|(of, name, far)| {
            Arc::ptr_eq(of, snapshot) && *name == member.name && (*far == reach || typing)
        });
        if !now && !self.answer.waits() {
            self.of = Some((snapshot.clone(), member.name.clone(), reach));
            let (snapshot, name) = (snapshot.clone(), member.name.clone());
            (self.answer).ask(ui.ctx(), move || match of_pairs {
                true => pairs::listed(&snapshot, &name, None, reach).map(Found::Pairs),
                false => reflections_of(&snapshot, Some(&name), None).map(Found::Reflections),
            });
        }
        let phases: Vec<&str> = (member.setup.phases.iter())
            .map(|own| own.name.as_str())
            .collect();
        self.phase.take_if(|own| !phases.contains(&own.as_str()));
        ui.horizontal(|ui| {
            if phases.len() > 1 {
                let shown = self.phase.as_deref().unwrap_or("all phases").to_owned();
                let combo = ComboBox::from_id_salt("phase of the reflections");
                let combo = combo.selected_text(shown).show_ui(ui, |ui| {
                    ui.selectable_value(&mut self.phase, None, "all phases");
                    for phase in &phases {
                        ui.selectable_value(&mut self.phase, Some((*phase).to_owned()), *phase);
                    }
                });
                name(ui.ctx(), combo.response.id, "Phase of the reflections");
            }
            if !of_pairs && IntensityList::of(&member.setup).is_none() {
                ui.checkbox(&mut self.in_view, "Only those in view")
                    .on_hover_text("In the part of the pattern that the curves show");
            }
            let (pattern, phase) = (member.name.clone(), self.phase.clone());
            let (text, export) = match of_pairs {
                true => (
                    "Write the pairs…",
                    Export::Pairs {
                        pattern,
                        phase,
                        reach,
                    },
                ),
                false => (
                    "Write the reflections…",
                    Export::Reflections { pattern, phase },
                ),
            };
            if ui.button(text).clicked() {
                requests.push(Request::Files(Purpose::Export(export)));
            }
        });
        let phase = self.phase.as_deref();
        let of_all = phase.is_none() && phases.len() > 1;
        let found = match self.answer.ready(ui, colors)? {
            Found::Reflections(found) => found,
            Found::Pairs(found) => return neighbours(ui, desk, found, phase, of_all),
        };
        if let Some(Ok(merged)) = &found.merged {
            means(ui, desk, merged, phase);
            return None;
        }
        let list: Vec<&Listed> = (found.list.iter())
            .filter(|own| phase.is_none_or(|phase| own.phase == phase))
            .filter(|own| !self.in_view || (range.0..=range.1).contains(&own.position))
            .collect();
        ui.label(colored(format!("{} reflections", list.len()), colors.muted));
        let place = format!("place {}", found.axis.unit());
        let heads = ["h k l", &place, "d Å", "F² obs", "F² calc", "width"];
        let clicked = table(
            ui,
            desk,
            &heads.map(String::from),
            &ABOUT,
            list.len(),
            |index| line(found.axis, list[index], of_all),
        );
        let own = list[clicked?];
        let beside = 6.0 * own.width.unwrap_or(0.01 * own.position);
        Some(Target::Range {
            pattern: found.pattern.clone(),
            range: [own.position - beside, own.position + beside],
        })
    }
}

fn indices(hkl: [f64; 3]) -> String {
    hkl.map(number).join(" ")
}

fn line(axis: Axis, own: &Listed, of_all: bool) -> Vec<String> {
    let square = |value: Option<f64>, esd| value.map_or("–".into(), |value| with_esd(value, esd));
    let brief = |value: f64| format!("{value:.4e}").parse().unwrap_or(value);
    let at = |at: f64| match axis {
        Axis::Time => format!("{at:.1}"),
        _ => format!("{at:.4}"),
    };
    let mut hkl = indices(own.hkl);
    if own.magnetic {
        hkl.push_str(" mag");
    }
    if of_all {
        hkl = format!("{hkl}  {}", own.phase);
    }
    vec![
        hkl,
        at(own.position),
        format!("{:.4}", own.d),
        square(own.squared_observed.map(brief), own.squared_esd),
        square(own.squared_calculated.map(brief), None),
        own.width.map_or("–".into(), at),
    ]
}

fn neighbours(
    ui: &mut Ui,
    desk: &Desk<'_>,
    found: &Pairs,
    phase: Option<&str>,
    of_all: bool,
) -> Option<Target> {
    let of_phase = |own: &&PairPeak| phase.is_none_or(|phase| own.phase == phase);
    let list: Vec<&PairPeak> = found.list.iter().filter(of_phase).collect();
    let text = format!("{} pairs up to {} Å", list.len(), number(found.reach));
    ui.label(colored(text, desk.colors.muted));
    let heads = ["atoms", "r Å", "number", "area", "factor", "width"];
    let about = [
        "",
        "Click a line to look at it",
        "Such pairs in the cell",
        "Of the peak in the radial distribution function, whose peaks have the mean number of \
         neighbours when all atoms scatter alike",
        "What the width of a near pair is times",
        "Full width at half maximum, without the cut-off at Qmax",
    ];
    let clicked = table(
        ui,
        desk,
        &heads.map(String::from),
        &about,
        list.len(),
        |index| {
            let own = list[index];
            let mut atoms = own.atoms.join(" – ");
            if of_all {
                atoms = format!("{atoms}  {}", own.phase);
            }
            let short = |value: f64| format!("{value:.4}");
            vec![
                atoms,
                short(own.distance),
                number(own.count),
                short(own.area),
                short(own.factor),
                short(own.fwhm),
            ]
        },
    );
    let own = list[clicked?];
    let beside = 6.0 * own.fwhm;
    Some(Target::Range {
        pattern: found.pattern.clone(),
        range: [own.distance - beside, own.distance + beside],
    })
}

/// Of a list of intensities, which has no places.
fn means(ui: &mut Ui, desk: &Desk<'_>, merged: &[Merged], phase: Option<&str>) {
    let shown = merged
        .iter()
        .filter(|own| phase.is_none_or(|phase| own.phase == phase));
    let list: Vec<_> = shown.flat_map(|own| own.list.iter()).collect();
    let text = format!("{} reflections, means over the equivalents", list.len());
    ui.label(colored(text, desk.colors.muted));
    let heads = ["h k l", "domain", "measured", "obs", "calc", ""];
    let about = ["", "", "How often it was measured", "", "", ""];
    table(
        ui,
        desk,
        &heads.map(String::from),
        &about,
        list.len(),
        |index| {
            let own = list[index];
            vec![
                indices(place(own)),
                (own.component.domain + 1).to_string(),
                own.count.to_string(),
                with_esd(own.observed, Some(own.esd)),
                with_esd(own.calculated, None),
                String::new(),
            ]
        },
    );
}

fn table(
    ui: &mut Ui,
    desk: &Desk<'_>,
    heads: &[String],
    about: &[&str],
    count: usize,
    line: impl Fn(usize) -> Vec<String>,
) -> Option<usize> {
    let mut clicked = None;
    TableBuilder::new(ui)
        .id_salt("reflections")
        .striped(true)
        .sense(egui::Sense::click())
        .auto_shrink(false)
        .cell_layout(Layout::left_to_right(Align::Center))
        .column(Column::remainder().clip(true))
        .columns(Column::exact(62.0), 2)
        .columns(Column::exact(84.0), 2)
        .column(Column::exact(58.0))
        .header(20.0, |mut header| {
            for (text, about) in heads.iter().zip(about) {
                header.col(|ui| {
                    let label = ui.label(colored(text, desk.colors.muted));
                    if !about.is_empty() {
                        label.on_hover_text(*about);
                    }
                });
            }
        })
        .body(|body| {
            body.rows(20.0, count, |mut row| {
                for text in line(row.index()) {
                    row.col(|ui| {
                        ui.add(Label::new(text).truncate().selectable(false));
                    });
                }
                if row.response().clicked() {
                    clicked = Some(row.index());
                }
            });
        });
    clicked
}
