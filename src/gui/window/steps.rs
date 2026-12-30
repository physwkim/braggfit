//! The steps on the left, and the chosen one on the right.

use crate::engine::State;
use crate::mcp::view::Axis;
use crate::project::groups::Group;
use egui::{Align, Button, Checkbox, Layout, Ui};

use super::desk::{Desk, colored, name};
use super::model::{Model, Part};
use super::parameters::{self, Parameters};
use super::{Purpose, Request, Side};
use crate::gui::session::Place;
use crate::gui::steps::{Check, NUMBERED, Step, Turn, words};

const NO_MODEL: &str =
    "There is no model yet: start a new refinement, open a project or import a PCR file.";

/// True if something was chosen.
pub fn list(
    ui: &mut Ui,
    desk: &Desk<'_>,
    place: &Place,
    side: &mut Side,
    requests: &mut Vec<Request>,
) -> bool {
    let mut chosen = false;
    let mut choose = |ui: &mut Ui, wanted: Side, text: &str, about: &str| {
        let wide = egui::vec2(ui.available_width(), 24.0);
        // Room that grows on the right keeps the text on the left.
        let line = Button::selectable(*side == wanted, (text, egui::Atom::grow()));
        if ui.add(line.min_size(wide)).on_hover_text(about).clicked() {
            *side = wanted;
            chosen = true;
        }
    };
    ui.label(colored("Steps", desk.colors.muted));
    let rows = &desk.view.rows;
    let patterns = &desk.view.snapshot.experiment.patterns;
    for (index, group) in NUMBERED.into_iter().chain([Group::More]).enumerate() {
        let step = Step::of(rows, group);
        if group == Group::More && step.rows.is_empty() {
            continue;
        }
        let present = match group {
            Group::Data => !patterns.is_empty() && desk.view.snapshot.has_data(),
            Group::Phases => patterns.iter().any(|m| !m.setup.phases.is_empty()),
            _ => false,
        };
        let layout = Layout::right_to_left(Align::Center);
        ui.allocate_ui_with_layout(egui::vec2(ui.available_width(), 26.0), layout, |ui| {
            match &step.check {
                Some((check, turn)) => {
                    let mut on = *check == Check::All;
                    let boxed = Checkbox::without_text(&mut on);
                    let boxed = ui.add(boxed.indeterminate(*check == Check::Some));
                    name(
                        ui.ctx(),
                        boxed.id,
                        &format!("refine step {}", words(group).0),
                    );
                    let (word, those) = match turn {
                        Turn::Refine(those) => ("Refines", those),
                        Turn::Fix(those) => ("Fixes", those),
                    };
                    let about = |ui: &mut Ui| {
                        let names = named(desk, those, 12).join("\n");
                        ui.label(format!("{word} {}:\n{names}", those.len()));
                        if !step.left.is_empty() {
                            ui.label(left_out(desk, &step));
                        }
                    };
                    if boxed.on_hover_ui(about).clicked() {
                        parameters::turn(desk, place, turn);
                    }
                    if *check == Check::Some {
                        let text = format!("{}/{}", step.refined, step.rows.len());
                        // A wider one pushes the name of the step out at the left.
                        if width(ui, &text) + width(ui, words(group).0) <= room(ui) {
                            ui.label(colored(text, desk.colors.muted));
                        }
                    }
                }
                None => {
                    let mark = if present { "✔" } else { "" };
                    let size = egui::vec2(ui.spacing().icon_width, 18.0);
                    let mark = egui::Label::new(colored(mark, desk.colors.good));
                    ui.add_sized(size, mark);
                }
            }
            let mut about = match step.rows.is_empty() {
                true => "no parameters".to_owned(),
                false => step.count(),
            };
            if group != Group::More {
                about += &format!("\nCtrl+{}", index + 1);
            }
            choose(ui, Side::Step(group), words(group).0, &about);
        });
    }
    ui.add_space(6.0);
    let add = ui.add_enabled(!patterns.is_empty(), Button::new("+ Phase"));
    if add.on_hover_text(super::STRUCTURES_ARE).clicked() {
        let name = String::new();
        requests.push(Request::Files(Purpose::Phase { name }));
    }
    ui.add_space(6.0);
    let refined = rows
        .iter()
        .filter(|r| matches!(r.state, State::Free { .. }));
    let about = format!("{} of {} refined", refined.count(), rows.len());
    choose(ui, Side::All, "All parameters", &about);
    chosen
}

fn width(ui: &Ui, text: &str) -> f32 {
    let font = egui::TextStyle::Button.resolve(ui.style());
    let galley = (ui.painter()).layout_no_wrap(text.into(), font, egui::Color32::PLACEHOLDER);
    galley.size().x
}

/// For the texts of a line, a label and a button.
fn room(ui: &Ui) -> f32 {
    let spacing = ui.spacing();
    ui.available_width() - spacing.item_spacing.x - 2.0 * spacing.button_padding.x
}

/// The names of the first rows of these.
fn named(desk: &Desk<'_>, those: &[usize], most: usize) -> Vec<String> {
    let name = |index: &usize| desk.shown(&desk.view.rows[*index].name).name;
    let mut names: Vec<String> = those.iter().take(most).map(name).collect();
    if those.len() > most {
        names.push("…".into());
    }
    names
}

fn left_out(desk: &Desk<'_>, step: &Step) -> String {
    let names = named(desk, &step.left, 8).join(", ");
    format!(
        "The box of the step leaves out {}: {names}",
        step.left.len()
    )
}

/// The parameters of a step and what else belongs to it.
pub fn show(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    place: &Place,
    group: Group,
    model: &mut Model,
    pattern: usize,
    requests: &mut Vec<Request>,
) {
    let snapshot = std::sync::Arc::clone(&desk.view.snapshot);
    let Some(member) = snapshot.experiment.patterns.get(pattern) else {
        ui.label(NO_MODEL);
        return;
    };
    let step = Step::of(&desk.view.rows, group);
    let parts = Part::of(group, member, &snapshot.experiment);
    if step.rows.is_empty() {
        if parts.is_empty() {
            ui.label(colored(
                "The model has no parameter of this step.",
                desk.colors.muted,
            ));
        }
    } else {
        ui.horizontal(|ui| {
            ui.label(colored(step.count(), desk.colors.muted));
            parameters::turn_all(ui, desk, place, &step.rows, ["Refine all", "Fix all"]);
        });
        if step.check.is_some() && !step.left.is_empty() {
            ui.label(colored(left_out(desk, &step), desk.colors.muted));
        }
        let angles = Axis::of(&member.setup) == Axis::Angle;
        if group == Group::Widths && angles {
            parameters::head(ui, desk, desk.notation.widths());
        }
        ui.add_space(4.0);
        let height = match parts.is_empty() {
            true => ui.available_height(),
            // The rest stays in sight below a long list.
            false => (ui.available_height() * 0.5).max(100.0),
        };
        let salt = words(group).0;
        Parameters::table(ui, desk, place, &step.rows, salt, height, requests);
    }
    if !parts.is_empty() {
        ui.add_space(4.0);
        let scroll = egui::ScrollArea::vertical().id_salt(("model", words(group).0));
        scroll.auto_shrink(false).show(ui, |ui| {
            model.show(ui, desk, member, &parts, requests);
        });
    }
}

/// What opens from Tools, whether its step shows it or not.
pub fn part(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    part: Part,
    model: &mut Model,
    pattern: usize,
    requests: &mut Vec<Request>,
) {
    let snapshot = std::sync::Arc::clone(&desk.view.snapshot);
    let Some(member) = snapshot.experiment.patterns.get(pattern) else {
        ui.label(NO_MODEL);
        return;
    };
    let scroll = egui::ScrollArea::vertical().id_salt(("part", part.title()));
    scroll.auto_shrink(false).show(ui, |ui| {
        model.part(ui, desk, member, part, true, requests);
    });
}
