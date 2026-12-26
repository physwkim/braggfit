//! The waves of a modulated phase: those that symmetry allows, and where the satellites are.

use std::collections::BTreeMap;

use egui::{CollapsingHeader, Grid, TextEdit, Ui};
use hrpd_engine::{Crenel, Harmonic, Member, Modulated, Period, Phase, Radiation};
use hrpd_mcp::modulated as shared;
use hrpd_mcp::modulated::vectors::{self, combination, combinations};
use hrpd_mcp::view::Axis;
use hrpd_project::Snapshot;

use super::Request;
use super::desk::{Desk, caption, colored, fact, heading, name};
use super::form_factor::{self, Whose};
use super::magnetic::{RandomStart, allowed, ion, kept, kept_number, numbers, pick, table_choice};
use crate::cells;
use crate::magnetic as typed;
use crate::modulated::{self, Of, set};

const AXES: [&str; 3] = ["x", "y", "z"];
/// In the order of the engine, with the names of their parameters.
const COMPONENTS: [(&str, &str); 6] = [
    ("U11", "u11"),
    ("U22", "u22"),
    ("U33", "u33"),
    ("U23", "u23"),
    ("U13", "u13"),
    ("U12", "u12"),
];

#[derive(Default)]
pub struct Waves {
    phases: BTreeMap<String, State>,
}

#[derive(Default)]
struct State {
    /// For a phase without waves.
    k: String,
    /// For a phase that has waves.
    further: String,
    operations: String,
    period: usize,
    site: usize,
    of: usize,
    random: RandomStart,
    /// The structure at a revision.
    now: Option<(u64, Result<Option<Modulated>, String>)>,
}

impl Waves {
    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        (member, phase): (&Member, &Phase),
        unfold: bool,
        table: Option<&(String, String)>,
        requests: &mut Vec<Request>,
    ) {
        let title = format!("Modulation of {}", phase.name);
        let open = unfold || phase.modulated.is_some();
        let section = CollapsingHeader::new(title).default_open(open);
        let state = self.phases.entry(phase.name.clone()).or_default();
        section.show(ui, |ui| match state.now(&desk.view.snapshot, phase) {
            Err(reason) => {
                ui.label(colored(reason, desk.colors.critical));
                remove(ui, desk, phase);
            }
            Ok(None) => state.start(ui, desk, phase, requests),
            Ok(Some(now)) => {
                state.vectors(ui, desk, &phase.name, &now, requests);
                structure(ui, desk, phase, &now, requests);
                convention(ui, &now);
                if now.atoms.iter().any(|atom| atom.moment.is_some()) {
                    table_choice(ui, desk, &phase.name, table, requests);
                    state.random.show(ui, desk, &phase.name);
                }
                for index in 0..now.atoms.len() {
                    atom(ui, desk, phase, &now, index, table);
                }
                if modulated::flat(&now) {
                    let words = "⚠ every wave is zero, and a refinement cannot leave zero by \
                                 itself: type a size first";
                    ui.label(colored(words, desk.colors.warning));
                }
                heading(ui, "Another wave");
                state.add(ui, desk, phase, |_| Ok(now.clone()), requests);
                reflections(ui, desk, member, phase);
                remove(ui, desk, phase);
            }
        });
    }
}

impl State {
    /// Working the values out builds the model, so it is done once for a revision.
    fn now(&mut self, snapshot: &Snapshot, phase: &Phase) -> Result<Option<Modulated>, String> {
        if phase.modulated.is_none() {
            return Ok(None);
        }
        match &self.now {
            Some((revision, now)) if *revision == snapshot.revision => now.clone(),
            _ => {
                let now = shared::current(snapshot, &phase.name);
                self.now = Some((snapshot.revision, now.clone()));
                now
            }
        }
    }

    /// Each wave vector with a field of its own.
    fn vectors(
        &mut self,
        ui: &mut Ui,
        desk: &mut Desk<'_>,
        phase: &str,
        now: &Modulated,
        requests: &mut Vec<Request>,
    ) {
        let snapshot = std::sync::Arc::clone(&desk.view.snapshot);
        let all: Vec<[f64; 3]> = now.waves().collect();
        for (wave, was) in all.iter().enumerate() {
            let own = match all.len() {
                1 => String::new(),
                _ => (wave + 1).to_string(),
            };
            let key = format!("{phase}: modulation k{own}");
            let title = format!("wave vector k{own}");
            let read = |text: &str| {
                let [wanted] = waves(text)?[..] else {
                    return Err("one wave vector goes here; Add wave vector takes another".into());
                };
                let wanted = kept(*was, wanted);
                let name = |i: usize| format!("k{}{}", AXES[i], typed::suffix(wave));
                let mut changed = now.clone();
                match wave.checked_sub(1) {
                    None => changed.wave = wanted,
                    Some(further) => changed.further_waves[further] = wanted,
                }
                let whole = set(phase, Some(changed));
                let numbers = numbers(name, *was, wanted);
                Ok(typed::values(&snapshot.params, phase, &numbers, whole))
            };
            ui.horizontal(|ui| {
                caption(ui, desk.colors, &title);
                let shown = typed::shown(*was);
                desk.edit(ui, &key, &format!("{title} {key}"), &shown, 150.0, read);
                if all.len() > 1 {
                    let button = ui.small_button("Remove");
                    name(ui.ctx(), button.id, &format!("Remove {title} {phase}"));
                    if button.clicked() {
                        match vectors::without_vector(now.clone(), wave) {
                            Ok(left) => desk.change(vec![set(phase, Some(left))]),
                            Err(reason) => requests.push(Request::Refuse(reason)),
                        }
                    }
                }
            });
            desk.reason(ui, &key);
        }
        let has_crenel = now.atoms.iter().any(|atom| atom.crenel.is_some());
        let is_free = matches!(now.period, Period::Incommensurate { .. }) && !has_crenel;
        if all.len() >= 3 || !is_free {
            return;
        }
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "another one");
            let edit = TextEdit::singleline(&mut self.further).desired_width(150.0);
            let response = ui.add(edit.hint_text("0 0.23 0"));
            name(
                ui.ctx(),
                response.id,
                &format!("another wave vector of {phase}"),
            );
            let button = ui.button("Add wave vector");
            name(ui.ctx(), button.id, &format!("Add wave vector {phase}"));
            if button.clicked() {
                let made = waves(&self.further).and_then(|own| match own[..] {
                    [k] => vectors::with_vector(now.clone(), k),
                    _ => Err("add one wave vector at a time".into()),
                });
                match made {
                    Ok(made) => {
                        self.further.clear();
                        desk.change(vec![set(phase, Some(made))]);
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
        });
    }

    fn start(&mut self, ui: &mut Ui, desk: &Desk<'_>, phase: &Phase, requests: &mut Vec<Request>) {
        let own = &phase.name;
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "wave vector k");
            let edit = TextEdit::singleline(&mut self.k).desired_width(150.0);
            let response = ui.add(edit.hint_text("0 0 0.31, or two with ;"));
            let words = format!("wave vector k of the waves of {own}");
            name(ui.ctx(), response.id, &words);
        });
        ui.horizontal_wrapped(|ui| {
            caption(ui, desk.colors, "superspace group");
            let edit = TextEdit::singleline(&mut self.operations).desired_width(180.0);
            let response = ui.add(edit.hint_text("-x1,x2+1/2,-x3,-x4"));
            name(ui.ctx(), response.id, &format!("superspace group of {own}"));
            let button = ui.button("From the space group");
            name(ui.ctx(), button.id, &format!("From the space group {own}"));
            if button.clicked() {
                let made = waves(&self.k);
                match made.and_then(|k| modulated::suggested(phase, &k)) {
                    Ok(text) => self.operations = text,
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
        });
        ui.label(colored(OPERATIONS, desk.colors.muted));
        let words = PERIODS.map(str::to_owned);
        let of = format!("{own} modulated");
        pick(ui, desk, "period", &of, &words, &mut self.period);
        let start = |state: &Self| {
            let k = waves(&state.k)?;
            let operations = modulated::operations(&state.operations);
            Ok(modulated::started(&k, operations, state.period == 1))
        };
        self.add(ui, desk, phase, start, requests);
    }

    fn add(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        phase: &Phase,
        before: impl FnOnce(&Self) -> Result<Modulated, String>,
        requests: &mut Vec<Request>,
    ) {
        let sites = phase.sites();
        let labels: Vec<String> = sites.iter().map(|site| site.label.clone()).collect();
        if labels.is_empty() {
            ui.label("this phase has no atoms");
            return;
        }
        let of = format!("{} modulated", phase.name);
        pick(ui, desk, "atom", &of, &labels, &mut self.site);
        let all = match seen_by_neutrons(desk, &phase.name) {
            true => &Of::ALL[..],
            false => &Of::ALL[..Of::ALL.len() - 1],
        };
        let words: Vec<String> = all.iter().map(|of| of.name().to_owned()).collect();
        pick(ui, desk, "wave of", &of, &words, &mut self.of);
        let button = ui.button("Add wave");
        name(ui.ctx(), button.id, &format!("Add wave {}", phase.name));
        if button.clicked() {
            let with =
                |before| modulated::with_wave(before, phase, &labels[self.site], all[self.of]);
            match before(self).and_then(with) {
                Ok(made) => desk.change(vec![set(&phase.name, Some(made))]),
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
    }
}

/// One to three.
fn waves(text: &str) -> Result<Vec<[f64; 3]>, String> {
    let waves = hrpd_mcp::magnetic::parse_waves(text)?;
    match waves.len() {
        1..=3 => Ok(waves),
        count => Err(format!("{count} wave vectors; three are the most")),
    }
}

const PERIODS: [&str; 2] = ["incommensurate", "commensurate"];
const OPERATIONS: &str = "generators such as -x1,x2+1/2,-x3,-x4+1/2 with a semicolon between them, \
                          a last item −1 for time reversal; without x4 they are the space group \
                          of the average structure";

fn seen_by_neutrons(desk: &Desk<'_>, phase: &str) -> bool {
    let mut patterns = desk.view.snapshot.experiment.patterns.iter();
    patterns.any(|member| {
        let setup = &member.setup;
        setup.radiation == Radiation::Neutron && setup.phases.iter().any(|p| p.name == phase)
    })
}

fn remove(ui: &mut Ui, desk: &Desk<'_>, phase: &Phase) {
    let words = format!("Remove the modulation of {}", phase.name);
    if ui.button(words).clicked() {
        desk.change(vec![set(&phase.name, None)]);
    }
}

/// What holds for all atoms.
fn structure(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    average: &Phase,
    now: &Modulated,
    requests: &mut Vec<Request>,
) {
    let phase = average.name.as_str();
    let count = now.waves().count();
    if count > 1 || !now.harmonics.is_empty() {
        let key = format!("{phase}: harmonics");
        let shown = listed(&vectors::harmonics(now));
        desk.line(ui, &key, "harmonics", &shown, |text| {
            let made = vectors::with_harmonics(now.clone(), combinations(text, count)?)?;
            Ok(vec![set(phase, Some(made))])
        });
        ui.label(colored(HARMONICS, desk.colors.muted));
    }
    let with_operations = |operations: Vec<String>| {
        let changed = Modulated {
            operations,
            ..now.clone()
        };
        vec![set(phase, Some(changed))]
    };
    let key = format!("{phase}: superspace group");
    let shown = now.operations.join("; ");
    desk.line(ui, &key, "superspace group", &shown, |text| {
        Ok(with_operations(modulated::operations(text)))
    });
    let button = ui.button("From the space group");
    name(
        ui.ctx(),
        button.id,
        &format!("From the space group {phase}"),
    );
    if button.clicked() {
        let waves: Vec<[f64; 3]> = now.waves().collect();
        match modulated::suggested(average, &waves) {
            Ok(text) => desk.change(with_operations(modulated::operations(&text))),
            Err(reason) => requests.push(Request::Refuse(reason)),
        }
    }
    ui.label(colored(OPERATIONS, desk.colors.muted));
    let with = |period: Period| {
        let changed = Modulated {
            period,
            ..now.clone()
        };
        Ok(vec![set(phase, Some(changed))])
    };
    let commensurate = matches!(now.period, Period::Commensurate { .. });
    let words = PERIODS.map(str::to_owned);
    let key = format!("{phase}: period");
    let shown = &words[usize::from(commensurate)];
    desk.choice(ui, &key, "period", shown, &words, |index| match index {
        0 => with(Period::Incommensurate { order: 1 }),
        _ => with(Period::Commensurate { phase: 0.0 }),
    });
    match now.period {
        Period::Incommensurate { order } => {
            let key = format!("{phase}: satellite order");
            desk.line(
                ui,
                &key,
                "satellites to order",
                &order.to_string(),
                |text| {
                    let order = text.trim().parse();
                    let order = order.map_err(|_| format!("“{text}” is not a whole number"))?;
                    with(Period::Incommensurate { order })
                },
            );
            if let Some(own) = vectors::beyond(now) {
                let words = format!(
                    "⚠ the satellites of the wave {} are of order {} and are left out",
                    combination(&own),
                    own.iter().map(|n| n.abs()).sum::<i32>()
                );
                ui.label(colored(words, desk.colors.warning));
            }
            let key = format!("{phase}: satellites");
            desk.line(ui, &key, "satellites", &listed(&now.satellites), |text| {
                let changed = Modulated {
                    satellites: combinations(text, count)?,
                    ..now.clone()
                };
                Ok(vec![set(phase, Some(changed))])
            });
            ui.label(colored(SATELLITES, desk.colors.muted));
        }
        Period::Commensurate { phase: start } => {
            let key = format!("{phase}: phase of x4");
            desk.line(ui, &key, "phase of x4", &cells::number(start), |text| {
                let phase = cells::parse_value(text)?;
                with(Period::Commensurate { phase })
            });
        }
    }
}

const HARMONICS: &str = "of wave 1, 2, … of each atom, such as k1; k2; k1 + k2 for each wave vector \
                         by itself and their sum; empty: each wave vector by itself";

const SATELLITES: &str = "only these of them, such as k1; k2, and those that symmetry takes them \
                          to; empty: all";

fn listed(all: &[Vec<i32>]) -> String {
    let all: Vec<String> = all.iter().map(|own| combination(own)).collect();
    all.join("; ")
}

fn convention(ui: &mut Ui, now: &Modulated) {
    let phase = match now.period {
        Period::Incommensurate { .. } => "",
        Period::Commensurate { .. } => " + phase",
    };
    if !now.further_waves.is_empty() {
        let words = "Wave n adds cosine · cos 2πX + sine · sin 2πX to the average, where X is the \
                     sum of x4 = k₁·r, x5 = k₂·r and so on, each as often as harmonic n has its \
                     wave vector. It is counted from r, the average position of the atom itself, \
                     not from its cell R as the parts of a magnetic structure are";
        ui.label(words);
        return;
    }
    let words = format!(
        "Wave n adds cosine · cos 2πn·x4 + sine · sin 2πn·x4 to the average, with x4 = k·r{phase}. \
         It is counted from r, the average position of the atom itself, not from its cell R as the \
         parts of a magnetic structure are: the same wave has other parts there"
    );
    ui.label(words);
}

/// The fields of an atom: of each wave the numbers that symmetry leaves free, which are those that
/// have a parameter.
fn atom(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    average: &Phase,
    now: &Modulated,
    index: usize,
    table: Option<&(String, String)>,
) {
    let phase = average.name.as_str();
    let own = &now.atoms[index];
    let site = &own.site;
    ui.horizontal(|ui| {
        heading(ui, &format!("Waves of {site}"));
        let button = ui.button("Remove");
        name(ui.ctx(), button.id, &format!("Remove waves {phase}/{site}"));
        if button.clicked() {
            let left = modulated::without_atom(now.clone(), index);
            desk.change(vec![set(phase, left)]);
        }
    });
    // A single wave vector has harmonic n in wave n.
    let harmonic = |n: usize| match now.further_waves.is_empty() && now.harmonics.is_empty() {
        true => n.to_string(),
        false => format!("{n}, {}", combination(&vectors::harmonics(now)[n - 1])),
    };
    let title = |ui: &mut Ui, desk: &Desk<'_>, words: &str, of: Of, last: bool| {
        ui.horizontal(|ui| {
            ui.label(words);
            if last {
                let button = ui.small_button("Remove");
                let words = format!("Remove {} wave {phase}/{site}", of.name());
                name(ui.ctx(), button.id, &words);
                if button.clicked() {
                    let left = modulated::without_last(now.clone(), average, index, of);
                    desk.change(vec![set(phase, left)]);
                }
            }
        });
    };
    let prefix = site.replace('/', "_");
    for (at, pair) in own.occupancy.iter().enumerate() {
        let n = at + 1;
        let words = format!("occupancy, wave {}", harmonic(n));
        title(ui, desk, &words, Of::Occupancy, n == own.occupancy.len());
        let names = [("cosine", 'c'), ("sine", 's')];
        let names = names.map(|(title, letter)| (title, format!("{prefix}/occ_{letter}{n}")));
        let key = format!("{phase}/{site}: occupancy {n}");
        free(ui, desk, phase, &key, "", &names, pair);
    }
    let both = |ui: &mut Ui, desk: &mut Desk<'_>, of: Of, n: usize, wave: &Harmonic| {
        let start = if of == Of::Moment { "m" } else { "" };
        for (part, letter, values) in [("cosine", 'c', &wave.cosine), ("sine", 's', &wave.sine)] {
            let names = AXES.map(|axis| (axis, format!("{prefix}/{start}{axis}_{letter}{n}")));
            let key = format!("{phase}/{site}: {} {n} {part}", of.name());
            free(ui, desk, phase, &key, part, &names, values);
        }
    };
    for (at, wave) in own.position.iter().enumerate() {
        let n = at + 1;
        let words = format!("position, wave {} (fractions of a, b, c)", harmonic(n));
        title(ui, desk, &words, Of::Position, n == own.position.len());
        both(ui, desk, Of::Position, n, wave);
    }
    let vibration = |at: &str, count: usize| -> Vec<(&str, String)> {
        let six = COMPONENTS.map(|(title, own)| (title, format!("{prefix}/{own}_{at}")));
        match count {
            6 => six.to_vec(),
            _ => vec![("Uiso", format!("{prefix}/uiso_{at}"))],
        }
    };
    for (at, wave) in own.displacement.iter().enumerate() {
        let n = at + 1;
        let words = format!("displacement parameter, wave {} (Å²)", harmonic(n));
        let last = n == own.displacement.len();
        title(ui, desk, &words, Of::Displacement, last);
        for (part, letter, values) in [("cosine", 'c', &wave.cosine), ("sine", 's', &wave.sine)] {
            let names = vibration(&format!("{letter}{n}"), values.len());
            let key = format!("{phase}/{site}: displacement parameter {n} {part}");
            free(ui, desk, phase, &key, part, &names, values);
        }
    }
    if let Some(crenel) = &own.crenel {
        let words = "crenel: where along x4 the atom is, with the occupancy it has there";
        title(ui, desk, words, Of::Crenel, true);
        window(ui, desk, phase, now, index, crenel);
        for (at, values) in crenel.position.iter().enumerate() {
            let n = at + 1;
            let words = format!("position, Legendre polynomial {n} (fractions of a, b, c)");
            let last = n == crenel.position.len();
            title(ui, desk, &words, Of::PositionInCrenel, last);
            let names = AXES.map(|axis| (axis, format!("{prefix}/{axis}_l{n}")));
            let key = format!("{phase}/{site}: position in the crenel {n}");
            free(ui, desk, phase, &key, "polynomial", &names, values);
        }
        for (at, values) in crenel.displacement.iter().enumerate() {
            let n = at + 1;
            let words = format!("displacement parameter, Legendre polynomial {n} (Å²)");
            let last = n == crenel.displacement.len();
            title(ui, desk, &words, Of::DisplacementInCrenel, last);
            let names = vibration(&format!("l{n}"), values.len());
            let key = format!("{phase}/{site}: displacement parameter in the crenel {n}");
            free(ui, desk, phase, &key, "polynomial", &names, values);
        }
    }
    let Some(moment) = &own.moment else {
        return;
    };
    if !seen_by_neutrons(desk, phase) {
        fact(ui, desk.colors, "moment", "kept, but X-rays do not see it");
        return;
    }
    let words = "mean moment (μB along a, b, c)";
    title(ui, desk, words, Of::Moment, moment.waves.is_empty());
    let names = AXES.map(|axis| (axis, format!("{prefix}/m{axis}")));
    let key = format!("{phase}/{site}: mean moment");
    free(ui, desk, phase, &key, "mean", &names, &moment.mean);
    for (at, wave) in moment.waves.iter().enumerate() {
        let n = at + 1;
        let words = format!("moment, wave {} (μB along a, b, c)", harmonic(n));
        title(ui, desk, &words, Of::Moment, n == moment.waves.len());
        both(ui, desk, Of::Moment, n, wave);
    }
    let of = Whose {
        phase,
        atom: site,
        form_factor: &moment.form_factor,
        table: table.map(|(_, text)| &**text),
    };
    let with = |form_factor| {
        let mut changed = now.clone();
        if let Some(moment) = &mut changed.atoms[index].moment {
            moment.form_factor = form_factor;
        }
        set(phase, Some(changed))
    };
    ion(ui, desk, of, with);
    form_factor::density(ui, desk, of, with);
    form_factor::multipoles(ui, desk, of, &moment.multipoles, |terms| {
        let mut changed = now.clone();
        if let Some(moment) = &mut changed.atoms[index].moment {
            moment.multipoles = terms;
        }
        set(phase, Some(changed))
    });
}

/// Centre and width of a crenel, which are no parameters in a commensurate structure or where
/// symmetry holds the centre.
fn window(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    phase: &str,
    now: &Modulated,
    index: usize,
    crenel: &Crenel,
) {
    let snapshot = std::sync::Arc::clone(&desk.view.snapshot);
    let site = &now.atoms[index].site;
    if now.waves().count() > 1 || !crenel.along.is_empty() {
        let key = format!("{phase}/{site}: crenel along");
        let was = match crenel.along.is_empty() {
            true => String::new(),
            false => combination(&crenel.along),
        };
        let words = "which it goes by, such as k1 + k2; empty: k1";
        desk.line(ui, &key, words, &was, |text| {
            let along = match &mut *combinations(text, now.waves().count())? {
                [] => Vec::new(),
                [own] => std::mem::take(own),
                _ => return Err("a crenel goes by one sum of the wave vectors".into()),
            };
            let mut changed = now.clone();
            if let Some(own) = &mut changed.atoms[index].crenel {
                own.along = along;
            }
            Ok(vec![set(phase, Some(changed))])
        });
    }
    for (label, was) in [("centre", crenel.centre), ("width", crenel.width)] {
        let key = format!("{phase}/{site}: crenel {label}");
        desk.line(ui, &key, label, &cells::number(was), |text| {
            let wanted = kept_number(was, cells::parse_value(text)?);
            let mut changed = now.clone();
            if let Some(own) = &mut changed.atoms[index].crenel {
                match label {
                    "centre" => own.centre = wanted,
                    _ => own.width = wanted,
                }
            }
            let number = typed::Number {
                name: format!("{}/crenel_{label}", site.replace('/', "_")),
                was,
                wanted,
            };
            let whole = set(phase, Some(changed));
            Ok(typed::values(&snapshot.params, phase, &[number], whole))
        });
    }
}

/// A field for those of the numbers that have a parameter, and all of them where some have none.
fn free(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    phase: &str,
    key: &str,
    part: &str,
    names: &[(&str, String)],
    values: &[f64],
) {
    let snapshot = std::sync::Arc::clone(&desk.view.snapshot);
    let own = names.iter().filter_map(|(title, name)| {
        let was = snapshot.params.get(&format!("{phase}/{name}"))?.value;
        Some((*title, name.clone(), was))
    });
    let own: Vec<(&str, String, f64)> = own.collect();
    if own.is_empty() {
        let label = if part.is_empty() {
            "cosine, sine"
        } else {
            part
        };
        fact(ui, desk.colors, label, "none: symmetry forbids it");
        return;
    }
    let titles: Vec<&str> = own.iter().map(|(title, ..)| *title).collect();
    let label = format!("{part} {}", titles.join(", "));
    allowed(ui, desk, phase, key, label.trim(), &own);
    if own.len() < names.len() {
        let all: Vec<String> = values.iter().copied().map(cells::number).collect();
        let words = format!("with what symmetry makes of it: {}", all.join(" "));
        ui.label(colored(words, desk.colors.muted));
    }
}

/// Main reflections and satellites, which their names tell apart.
fn reflections(ui: &mut Ui, desk: &Desk<'_>, member: &Member, phase: &Phase) {
    let title = format!("Reflections of {} in {}", phase.name, member.name);
    CollapsingHeader::new(title).show(ui, |ui| {
        let Some(shown) = desk.session.shown() else {
            return;
        };
        let rows = shown.marks.iter().find(|(own, _)| *own == member.name);
        let rows = match rows {
            Some((_, Ok(rows))) => rows,
            Some((_, Err(reason))) => {
                ui.label(colored(reason, desk.colors.critical));
                return;
            }
            None => return,
        };
        let marks = rows.iter().filter(|row| row.phase == phase.name);
        let mut marks: Vec<_> = marks.flat_map(|row| &row.marks).collect();
        marks.sort_by(|a, b| b.d.total_cmp(&a.d));
        let axis = Axis::of(&member.setup);
        let several = (phase.modulated.as_ref()).is_some_and(|own| !own.further_waves.is_empty());
        let orders = match several {
            true => {
                "+ k1 and − k2 are satellites of the first order, + k1 + k2 and + 2k1 of the second"
            }
            false => "+ k and − k are satellites of the first order, + 2k of the second",
        };
        let words = format!("{} from the largest spacing on; {orders}", marks.len());
        ui.label(colored(words, desk.colors.muted));
        let high = ui.text_style_height(&egui::TextStyle::Body);
        egui::ScrollArea::vertical()
            .id_salt(("reflections", &phase.name))
            .max_height(16.0 * high)
            .min_scrolled_height(16.0 * high)
            .auto_shrink([false, true])
            .show_rows(ui, high, marks.len(), |ui, range| {
                let grid = Grid::new(("reflections of", &phase.name));
                let grid = grid.min_col_width(110.0).min_row_height(high);
                grid.show(ui, |ui| {
                    for mark in &marks[range] {
                        ui.label(mark.indices());
                        ui.label(axis.place(mark.two_theta));
                        ui.label(format!("d = {:.4} Å", mark.d));
                        ui.end_row();
                    }
                });
            });
    });
}
