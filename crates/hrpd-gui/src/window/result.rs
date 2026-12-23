use egui::{Grid, ScrollArea, Ui};
use hrpd_mcp::view::Judged;

use super::desk::{Desk, colored, fact, heading, parameter_text};
use crate::cells;
use crate::notation::Notation;
use crate::session::Shown;
use crate::{summary, table, words};

/// What speaks against the last refinement, then what it gave. True if a region is to be shown.
pub fn show(ui: &mut Ui, desk: &Desk<'_>, shown: Option<&Shown>) -> Option<(String, f64, f64)> {
    let judged = match shown.and_then(|shown| shown.judged.as_ref()) {
        None => {
            ui.label("Nothing was refined yet.");
            return None;
        }
        Some(Err(reason)) => {
            ui.label(colored(format!("⚠ {reason}"), desk.colors.critical));
            return None;
        }
        Some(Ok(judged)) => judged,
    };
    let mut wanted = None;
    ui.columns(3, |columns| {
        let parts: [&mut dyn FnMut(&mut Ui); 3] = [
            &mut |ui| agreement(ui, desk, judged),
            &mut |ui| values(ui, desk, judged),
            &mut |ui| misfit(ui, shown, judged, &mut wanted),
        ];
        for (index, (ui, part)) in columns.iter_mut().zip(parts).enumerate() {
            let scroll = ScrollArea::vertical().id_salt(("result", index));
            scroll.auto_shrink(false).show(ui, |ui| part(ui));
        }
    });
    wanted
}

fn agreement(ui: &mut Ui, desk: &Desk<'_>, judged: &Judged) {
    problems(ui, desk, judged);
    if let Some(note) = &judged.note {
        ui.label(colored(note, desk.colors.muted));
    }
    heading(ui, "Agreement");
    if let Some(method) = judged.method {
        fact(ui, desk.colors, "method", table::method(method));
    }
    fact(
        ui,
        desk.colors,
        "iterations",
        &judged.iterations.to_string(),
    );
    let snapshot = judged.revision.map_or("none".into(), |r| r.to_string());
    fact(ui, desk.colors, "snapshot", &snapshot);
    let lists = judged
        .patterns
        .iter()
        .filter(|p| p.r_of_f_percent.is_some());
    let lists = lists.count();
    let wide = ScrollArea::horizontal().id_salt("factors");
    wide.show(ui, |ui| {
        Grid::new("factors")
            .striped(true)
            .spacing([14.0, 4.0])
            .show(ui, |ui| {
                let common = [
                    ("", None),
                    ("Rwp %", Some(&words::RWP)),
                    ("Rp %", Some(&words::RP)),
                    ("Rexp %", Some(&words::REXP)),
                    ("Chi2", Some(&words::CHI2)),
                    ("points", None),
                    ("refined", None),
                ];
                let of_f = (lists > 0).then_some(("R(F) %", None));
                for (text, about) in common.into_iter().chain(of_f) {
                    let label = ui.label(colored(text, desk.colors.muted));
                    if let Some(about) = about {
                        label.on_hover_text(about.text(desk.language));
                    }
                }
                ui.end_row();
                let one = judged.patterns.len() == 1;
                let all = std::iter::once(("all", &judged.factors, None)).filter(|_| !one);
                let each = judged
                    .patterns
                    .iter()
                    .map(|p| (p.name.as_str(), &p.factors, p.r_of_f_percent));
                for (name, factors, of_f) in all.chain(each) {
                    ui.label(name);
                    for value in [
                        factors.rwp_percent,
                        factors.rp_percent,
                        factors.rexp_percent,
                        factors.chi2,
                    ] {
                        ui.label(format!("{value:.2}"));
                    }
                    ui.label(factors.points.to_string());
                    ui.label(factors.free.to_string());
                    if let Some(of_f) = of_f {
                        ui.label(format!("{of_f:.2}"));
                    }
                    ui.end_row();
                }
            });
        if lists > 0 {
            let text = "Rwp and Rp of a list are wR(F²) and R(F²).";
            ui.label(colored(text, desk.colors.muted));
        }
        let mixed = judged
            .patterns
            .iter()
            .filter(|p| !p.weight_fractions.is_empty());
        for pattern in mixed {
            heading(ui, &format!("Weight fractions, {}", pattern.name));
            for part in &pattern.weight_fractions {
                let text = match part.esd {
                    Some(_) => format!(
                        "{} ± {} %",
                        cells::value(part.percent, part.esd),
                        cells::uncertainty(part.esd)
                    ),
                    None => format!("{} %", cells::number(part.percent)),
                };
                fact(ui, desk.colors, &part.phase, &text);
            }
        }
    });
}

fn values(ui: &mut Ui, desk: &Desk<'_>, judged: &Judged) {
    // The model may have become another one since.
    let refined = judged.revision.and_then(|revision| desk.view.at(revision));
    let experiment = &refined.unwrap_or(&desk.view.snapshot).experiment;
    heading(ui, "Refined values");
    if desk.notation != Notation::Hrpd {
        let text = format!("{} notation", desk.notation.word());
        ui.label(colored(text, desk.colors.muted))
            .on_hover_text(desk.notation.widths());
    }
    Grid::new("values")
        .striped(true)
        .spacing([18.0, 4.0])
        .show(ui, |ui| {
            for value in &judged.values {
                let shown = desk.notation.of(experiment, &value.name);
                let esd = shown.esd(value.esd);
                let about = |ui: &mut Ui| {
                    let (notation, language) = (desk.notation, desk.language);
                    ui.label(parameter_text(experiment, &value.name, notation, language));
                };
                ui.label(shown.spaced()).on_hover_ui(about);
                ui.label(cells::value(shown.value(value.value), esd));
                ui.label(match esd {
                    Some(_) => format!("± {}", cells::uncertainty(esd)),
                    None => String::new(),
                });
                if !value.held_by.is_empty() {
                    let held = format!("held by {}", value.held_by.join("; "));
                    ui.label(colored(held, desk.colors.warning));
                }
                ui.end_row();
            }
        });
}

fn misfit(
    ui: &mut Ui,
    shown: Option<&Shown>,
    judged: &Judged,
    wanted: &mut Option<(String, f64, f64)>,
) {
    let restrained = shown.and_then(|shown| shown.snapshot.fit.as_ref());
    let restrained = restrained.map_or(&[][..], |fit| &fit.restraints);
    if !restrained.is_empty() {
        heading(ui, "Restraints");
    }
    for one in restrained {
        let off = (one.value - one.restraint.target) / one.restraint.sigma;
        let text = format!(
            "{}: now {}, {off:+.1} σ off",
            hrpd_mcp::restraints::text(&one.restraint),
            cells::number(one.value)
        );
        ui.label(text);
    }
    heading(ui, "Worst regions");
    for region in &judged.worst_regions {
        ui.horizontal(|ui| {
            let ends = [region.from, region.to].map(|end| (end * 100.0).round() / 100.0);
            let text = match &region.reflection {
                Some(name) => format!("{} {name}", region.axis.named(region.from)),
                None => region.axis.range(ends),
            };
            if ui.link(text).on_hover_text("Show it").clicked() {
                *wanted = Some((region.pattern.clone(), region.from, region.to));
            }
            let share = 100.0 * region.share_of_misfit;
            let worst = region.worst;
            ui.label(format!("{share:.0} % of it, at most {worst:.0} σ off"));
        });
    }
}

fn problems(ui: &mut Ui, desk: &Desk<'_>, judged: &Judged) {
    let verdict = &judged.verdict;
    ui.label(colored(
        &verdict.text,
        summary::color(verdict.kind, desk.colors),
    ));
    if !judged.problems.is_empty() {
        heading(ui, "Problems");
        if let Some(texts) = desk.notation.texts() {
            ui.label(colored(texts, desk.colors.muted));
        }
        for problem in &judged.problems {
            ui.label(colored(format!("⚠ {problem}"), desk.colors.critical));
        }
    }
    if !judged.notes.is_empty() {
        heading(ui, "Notes");
    }
    for note in &judged.notes {
        ui.label(note);
    }
}
