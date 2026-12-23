use egui::{
    CollapsingHeader, Color32, ComboBox, Grid, Label, Rect, RichText, ScrollArea, Sense, Ui, Vec2,
};
use hrpd_engine::MapKind;
use hrpd_mcp::correlation::{Correlations, STRONG};
use hrpd_mcp::view::{BraggR, Judged, PatternResult, Problem};
use hrpd_project::axis::Axis;
use hrpd_project::beside::Target;

use super::desk::{Desk, colored, fact, heading, name, parameter_text};
use crate::cells;
use crate::notation::Notation;
use crate::session::{Action, Shown, Subject, View};
use crate::{summary, table, words};

/// What speaks against the last refinement, then what it gave. Returns what is to be shown of it.
pub fn show(ui: &mut Ui, desk: &Desk<'_>, shown: Option<&Shown>) -> Option<Target> {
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
    let (mut named, mut region) = (None, None);
    ui.columns(3, |columns| {
        let parts: [&mut dyn FnMut(&mut Ui); 3] = [
            &mut |ui| agreement(ui, desk, judged, &mut named),
            &mut |ui| {
                values(ui, desk, judged);
                correlations(ui, desk, shown);
            },
            &mut |ui| {
                for pattern in &judged.patterns {
                    phases(ui, desk, pattern, judged.patterns.len() > 1);
                }
                misfit(ui, shown, judged, &mut region);
                density(ui, desk);
            },
        ];
        for (index, (ui, part)) in columns.iter_mut().zip(parts).enumerate() {
            let scroll = ScrollArea::vertical().id_salt(("result", index));
            scroll.auto_shrink(false).show(ui, |ui| part(ui));
        }
    });
    named.or(region)
}

fn agreement(ui: &mut Ui, desk: &Desk<'_>, judged: &Judged, wanted: &mut Option<Target>) {
    problems(ui, desk, judged, wanted);
    if let Some(note) = &judged.note {
        ui.label(colored(note, desk.colors.muted));
    }
    heading(ui, "Agreement");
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
    });
    ui.add_space(6.0);
    statistics(ui, desk, judged);
    if let Some(file) = judged.file {
        fact(ui, desk.colors, "file of the series", &file.to_string());
    }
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
}

type Column = fn(&BraggR) -> Option<f64>;

fn statistics(ui: &mut Ui, desk: &Desk<'_>, judged: &Judged) {
    let several = judged.patterns.len() > 1;
    let closed = CollapsingHeader::new("More statistics").id_salt("statistics");
    closed.show(ui, |ui| {
        ui.label(judged.counts());
        for pattern in &judged.patterns {
            if several && pattern.statistics.is_some() {
                heading(ui, &pattern.name);
            }
            for (name, value) in pattern.statistics.iter().flat_map(|own| own.lines()) {
                fact(ui, desk.colors, &name, &value);
            }
        }
    });
}

/// The Bragg R and the weight fraction of each phase that has one.
fn phases(ui: &mut Ui, desk: &Desk<'_>, pattern: &PatternResult, several: bool) {
    let (r, fractions) = (&pattern.bragg_r, &pattern.weight_fractions);
    if r.is_empty() && fractions.is_empty() {
        return;
    }
    match several {
        true => heading(ui, &format!("Phases of {}", pattern.name)),
        false => heading(ui, "Phases"),
    }
    let mut names: Vec<&str> = r.iter().map(|own| &*own.phase).collect();
    for part in fractions {
        if !names.contains(&&*part.phase) {
            names.push(&part.phase);
        }
    }
    let further: [(&str, Column); 3] = [
        ("R(F) %", |own| own.r_of_f_percent),
        ("magnetic R %", |own| own.magnetic_percent),
        ("intensity %", |own| own.share_percent),
    ];
    let grid = Grid::new(("phases", &pattern.name)).striped(true);
    grid.spacing([18.0, 4.0]).show(ui, |ui| {
        ui.label(colored("Phase", desk.colors.muted));
        ui.label(colored("Bragg R %", desk.colors.muted))
            .on_hover_text(words::BRAGG_R.text(desk.language));
        for (name, of) in further {
            if r.iter().any(|own| of(own).is_some()) {
                ui.label(colored(name, desk.colors.muted));
            }
        }
        if !fractions.is_empty() {
            ui.label(colored("weight %", desk.colors.muted));
        }
        ui.end_row();
        for name in names {
            ui.label(name);
            let own = r.iter().find(|own| own.phase == name);
            let percent = own.and_then(|own| own.percent);
            let shown = |percent: Option<f64>| {
                percent.map_or("–".into(), |percent| format!("{percent:.2}"))
            };
            ui.label(shown(percent));
            for (_, of) in further {
                if r.iter().any(|own| of(own).is_some()) {
                    ui.label(shown(own.and_then(of)));
                }
            }
            if let Some(part) = fractions.iter().find(|part| part.phase == name) {
                ui.label(match part.esd {
                    Some(_) => format!(
                        "{} ± {}",
                        cells::value(part.percent, part.esd),
                        cells::uncertainty(part.esd)
                    ),
                    None => cells::number(part.percent),
                });
            }
            ui.end_row();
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
                    ui.label(colored("⚠ held", desk.colors.warning))
                        .on_hover_text(format!("by {}", value.held_by.join("; ")));
                }
                ui.end_row();
            }
        });
}

/// The matrix as a picture, blue below and red above 0, and its strong pairs.
fn correlations(ui: &mut Ui, desk: &Desk<'_>, shown: Option<&Shown>) {
    let Some(Ok(found)) = shown.map(|shown| Correlations::of(&shown.snapshot)) else {
        return;
    };
    let size = found.names.len();
    if size < 2 {
        return;
    }
    let closed = CollapsingHeader::new("Correlations").id_salt("correlations");
    closed.show(ui, |ui| {
        let side = (240.0 / size as f32).clamp(3.0, 18.0);
        let (response, painter) =
            ui.allocate_painter(Vec2::splat(side * size as f32), Sense::hover());
        let corner = response.rect.min;
        for (i, line) in found.matrix.iter().enumerate() {
            for (j, value) in line.iter().enumerate() {
                let end = match *value < 0.0 {
                    true => Color32::from_rgb(0x2a, 0x6f, 0xdb),
                    false => Color32::from_rgb(0xd6, 0x45, 0x45),
                };
                let ground = ui.visuals().extreme_bg_color;
                let at = corner + Vec2::new(j as f32, i as f32) * side;
                let color = ground.lerp_to_gamma(end, value.abs() as f32);
                painter.rect_filled(Rect::from_min_size(at, Vec2::splat(side)), 0.0, color);
            }
        }
        if let Some(at) = response.hover_pos() {
            let place = ((at - corner) / side).max(Vec2::ZERO);
            let [i, j] = [place.y, place.x].map(|x| (x as usize).min(size - 1));
            let (a, b) = (&found.names[i], &found.names[j]);
            response.on_hover_text(format!("{:+.3}  {a}  {b}", found.matrix[i][j]));
        }
        let strong = found.strong(STRONG);
        if strong.is_empty() {
            ui.label(format!("No pair reaches {STRONG}."));
        }
        const SHOWN: usize = 20;
        for pair in strong.iter().take(SHOWN) {
            let [a, b] = &pair.parameters;
            ui.label(format!("{:+.3}  {a}  {b}", pair.correlation));
        }
        if strong.len() > SHOWN {
            let text = format!(
                "and {} more: Export ▸ Correlation matrix",
                strong.len() - SHOWN
            );
            ui.label(colored(text, desk.colors.muted));
        }
    });
}

fn density(ui: &mut Ui, desk: &Desk<'_>) {
    CollapsingHeader::new("Density").show(ui, |ui| {
        let snapshot = &desk.view.snapshot;
        let members = snapshot.experiment.patterns.iter();
        let all: Vec<[&str; 2]> = members
            .flat_map(|member| {
                let phases = member.setup.phases.iter();
                phases.map(|phase| [&*member.name, &*phase.name])
            })
            .collect();
        let id = ui.scope_id().with("density of");
        let kept = ui.data(|data| data.get_temp::<(MapKind, usize)>(id));
        let (mut kind, mut of) = kept.unwrap_or_default();
        of = of.min(all.len().saturating_sub(1));
        let Some(&[pattern, phase]) = all.get(of) else {
            return;
        };
        let text = |kind: MapKind| match kind {
            MapKind::Difference => "Fo − Fc",
            MapKind::Observed => "Fo",
            MapKind::Calculated => "Fc",
            MapKind::Double => "2Fo − Fc",
            MapKind::Patterson => "Patterson, Fo²",
            MapKind::PattersonCalculated => "Patterson, Fc²",
        };
        ui.horizontal_wrapped(|ui| {
            let combo = ComboBox::from_id_salt("map").selected_text(text(kind));
            let response = combo.show_ui(ui, |ui| {
                for each in MapKind::ALL {
                    ui.selectable_value(&mut kind, each, text(each));
                }
            });
            name(ui.ctx(), response.response.id, "kind of map");
            if all.len() > 1 {
                let words = |[pattern, phase]: [&str; 2]| format!("{phase} in {pattern}");
                let chosen = words([pattern, phase]);
                let combo = ComboBox::from_id_salt("map of").selected_text(chosen);
                let response = combo.show_ui(ui, |ui| {
                    for (i, each) in all.iter().enumerate() {
                        ui.selectable_value(&mut of, i, words(*each));
                    }
                });
                name(ui.ctx(), response.response.id, "phase of the map");
            }
            if ui.button("Calculate map").clicked() {
                let action = Action::Density {
                    pattern: pattern.to_owned(),
                    phase: phase.to_owned(),
                    kind,
                };
                desk.session
                    .send(action, snapshot.revision, Subject::Window);
            }
        });
        ui.data_mut(|data| data.insert_temp(id, (kind, of)));
        let place = desk.session.place();
        let Some(drawn) = &place.density else {
            return;
        };
        let text = format!("{}, snapshot {}", drawn.title(), drawn.revision);
        ui.label(colored(text, desk.colors.muted));
        if drawn.revision != snapshot.revision {
            let now = snapshot.revision;
            let text = format!("⚠ the project has changed since: it is at {now}");
            ui.label(colored(text, desk.colors.warning));
        }
        ui.label(colored(drawn.summary(), desk.colors.muted));
        let grid = Grid::new("peaks").striped(true).spacing([14.0, 4.0]);
        grid.show(ui, |ui| {
            let is_patterson = drawn.density.kind.is_patterson();
            let nearest = if is_patterson { "pair" } else { "atom" };
            for title in ["x", "y", "z", "height", "/ rms", nearest, "Å"] {
                ui.label(colored(title, desk.colors.muted));
            }
            if is_patterson {
                ui.label(colored("length", desk.colors.muted));
            }
            ui.end_row();
            for peak in &drawn.density.peaks {
                for x in peak.xyz {
                    ui.label(format!("{x:.4}"));
                }
                ui.label(format!("{:.3}", peak.height));
                ui.label(format!("{:+.1}", peak.sigmas));
                if let Some((label, distance)) = &peak.nearest {
                    ui.label(label);
                    ui.label(format!("{distance:.2}"));
                }
                if let Some(length) = peak.length {
                    ui.label(format!("{length:.3}"));
                }
                ui.end_row();
            }
        });
    });
}

fn misfit(ui: &mut Ui, shown: Option<&Shown>, judged: &Judged, wanted: &mut Option<Target>) {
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
                *wanted = Some(Target::Range {
                    pattern: region.pattern.clone(),
                    range: [region.from, region.to],
                });
            }
            let share = 100.0 * region.share_of_misfit;
            let worst = region.worst;
            ui.label(format!("{share:.0} % of it, at most {worst:.0} σ off"));
        });
    }
}

fn problems(ui: &mut Ui, desk: &Desk<'_>, judged: &Judged, wanted: &mut Option<Target>) {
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
            let text = colored(format!("⚠ {}", problem.text), desk.colors.critical);
            let there = leading(ui, desk.view, desk.notation, problem, text);
            *wanted = there.or(wanted.take());
        }
    }
    if !judged.notes.is_empty() {
        heading(ui, "Notes");
    }
    for note in &judged.notes {
        ui.label(note);
    }
}

/// A problem with links to what it names, as far as the project still has it.
pub fn leading(
    ui: &mut Ui,
    view: &View,
    notation: Notation,
    problem: &Problem,
    text: RichText,
) -> Option<Target> {
    let mut wanted = None;
    ui.add(Label::new(text).wrap());
    let experiment = &view.snapshot.experiment;
    let place = |target: &Target| match target {
        Target::Parameter(name) => (view.rows.iter())
            .any(|row| row.name == *name)
            .then(|| notation.of(experiment, name).spaced()),
        Target::Range { pattern, range } => {
            let mut patterns = experiment.patterns.iter();
            let member = patterns.find(|member| member.name == *pattern)?;
            let ends = range.map(|end| (end * 100.0).round() / 100.0);
            Some(Axis::of(&member.setup).range(ends))
        }
    };
    let places = problem
        .show
        .iter()
        .filter_map(|target| Some((target, place(target)?)));
    let places: Vec<_> = places.collect();
    if !places.is_empty() {
        ui.horizontal_wrapped(|ui| {
            for (target, place) in places {
                if ui.link(format!("Show {place}")).clicked() {
                    wanted = Some(target.clone());
                }
            }
        });
    }
    wanted
}
