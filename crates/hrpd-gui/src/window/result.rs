use egui::{Grid, ScrollArea, Ui};
use hrpd_mcp::view::Judged;

use super::desk::{Desk, colored, fact, heading};
use crate::cells;
use crate::session::Shown;
use crate::table;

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
    ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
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
        Grid::new("factors")
            .striped(true)
            .spacing([14.0, 4.0])
            .show(ui, |ui| {
                for text in ["", "Rwp %", "Rp %", "Rexp %", "χ²", "points", "refined"] {
                    ui.label(colored(text, desk.colors.muted));
                }
                ui.end_row();
                let one = judged.patterns.len() == 1;
                let all = std::iter::once(("all", &judged.factors)).filter(|_| !one);
                let each = judged
                    .patterns
                    .iter()
                    .map(|p| (p.name.as_str(), &p.factors));
                for (name, factors) in all.chain(each) {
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
                    ui.end_row();
                }
            });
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
        heading(ui, "Refined values");
        Grid::new("values")
            .striped(true)
            .spacing([18.0, 4.0])
            .show(ui, |ui| {
                for value in &judged.values {
                    ui.label(&value.name);
                    ui.label(cells::value(value.value, value.esd));
                    ui.label(match value.esd {
                        Some(_) => format!("± {}", cells::uncertainty(value.esd)),
                        None => String::new(),
                    });
                    ui.end_row();
                }
            });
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
        heading(ui, "Where the misfit is");
        for region in &judged.worst_regions {
            ui.horizontal(|ui| {
                let ends = [region.from, region.to].map(|end| (end * 100.0).round() / 100.0);
                let text = region.axis.range(ends);
                if ui.link(text).on_hover_text("Show it").clicked() {
                    wanted = Some((region.pattern.clone(), region.from, region.to));
                }
                let share = 100.0 * region.share_of_misfit;
                let worst = region.worst;
                ui.label(format!("{share:.0} % of it, at most {worst:.0} σ off"));
            });
        }
    });
    wanted
}

fn problems(ui: &mut Ui, desk: &Desk<'_>, judged: &Judged) {
    if judged.problems.is_empty() {
        ui.label(colored("✔ converged, no problem found", desk.colors.good));
        return;
    }
    heading(ui, "Problems");
    for problem in &judged.problems {
        ui.label(colored(format!("⚠ {problem}"), desk.colors.critical));
    }
}
