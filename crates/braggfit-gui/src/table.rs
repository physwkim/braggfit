//! The rows of the parameter table and of the history.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use braggfit_engine::{Body, Experiment, Sampling, State};
use braggfit_mcp::view::{self, Entry, Together};
use braggfit_project::change::Layout;
use braggfit_project::groups::{self, Group};
use braggfit_project::peaks::PeakEdit;
use braggfit_project::steps::grouped;
use braggfit_project::{Author, Command, Method, Origin, Report, Snapshot, guarded, mirror};
use serde_json::Value;

use crate::cells;
use crate::notation::Notation;
use crate::words::{self, About};

#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub name: String,
    pub group: Group,
    /// Whether a refinement usually frees it.
    pub usual: bool,
    pub value: f64,
    pub state: State,
    /// Of the last refinement, if the value is still the one it gave.
    pub esd: Option<f64>,
    pub at_bound: bool,
    pub held_by: Vec<String>,
    /// The parameters that the last refinement could not tell from this one.
    pub correlated: Vec<String>,
    /// Changed by an AI since a person last did something.
    pub by_ai: bool,
}

impl Row {
    /// `named` gives the names of others as they are shown.
    pub fn remarks(&self, named: impl Fn(&str) -> String) -> Vec<String> {
        let mut remarks = Vec::new();
        if self.at_bound || !self.held_by.is_empty() {
            remarks.push(match self.held_by.is_empty() {
                true => "at its limit".to_owned(),
                false => format!("held by {}", self.held_by.join("; ")),
            });
        }
        let last = self.name.rsplit('/').next();
        if self.value < 0.0 && matches!(last, Some("occ" | "uiso" | "u11" | "u22" | "u33")) {
            remarks.push("below zero, which is not physical".to_owned());
        }
        if !self.correlated.is_empty() {
            let names: Vec<String> = self.correlated.iter().map(|name| named(name)).collect();
            remarks.push(format!("correlated with {}", names.join(", ")));
        }
        remarks
    }
}

fn last_report(history: &[Arc<Snapshot>]) -> Option<&Report> {
    history.iter().rev().find_map(|s| match &s.origin {
        Origin::Refined { report, .. } => Some(report),
        _ => None,
    })
}

/// The parameters of the last snapshot.
pub fn rows(history: &[Arc<Snapshot>]) -> Vec<Row> {
    let Some(current) = history.last() else {
        return Vec::new();
    };
    let report = last_report(history);
    let values = report.map_or(&[][..], |report| &report.values);
    let values: BTreeMap<&str, _> = values.iter().map(|v| (v.name.as_str(), v)).collect();
    let still = |name: &str| {
        let given = values.get(name)?;
        (current.params.get(name)?.value == given.value).then_some(*given)
    };
    let mut correlated: BTreeMap<&str, Vec<String>> = BTreeMap::new();
    for (a, b) in report.map_or(&[][..], |report| &report.unresolved) {
        if still(a).is_some() && still(b).is_some() {
            correlated.entry(a).or_default().push(b.clone());
            correlated.entry(b).or_default().push(a.clone());
        }
    }
    current
        .params
        .iter()
        .map(|(name, param)| {
            let free = matches!(param.state, State::Free { .. });
            let given = still(name).filter(|_| !matches!(param.state, State::Fixed));
            let on_limit = match param.state {
                State::Free { min, max } => Some(param.value) == min || Some(param.value) == max,
                _ => false,
            };
            Row {
                name: name.clone(),
                group: groups::group(&current.experiment, name),
                usual: groups::is_usual(&current.experiment, name),
                value: param.value,
                state: param.state.clone(),
                esd: given.and_then(|value| value.esd),
                at_bound: on_limit || (free && given.is_some_and(|value| value.at_bound)),
                held_by: given.map_or_else(Vec::new, |value| value.held_by.clone()),
                correlated: match free {
                    true => correlated.remove(name.as_str()).unwrap_or_default(),
                    false => Vec::new(),
                },
                by_ai: false,
            }
        })
        .collect()
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Only {
    #[default]
    All,
    Free,
    Remarked,
    Ai,
}

/// Positions of the rows whose name, in BraggFit or in `notation`, has `text` in it, or fits it where
/// it has a `*`. Text also finds what other programs call so.
pub fn filter(
    rows: &[Row],
    text: &str,
    only: Only,
    experiment: &Experiment,
    notation: Notation,
) -> Vec<usize> {
    let text = text.trim();
    let named = |name: &str| match text.contains('*') {
        true => view::matches(text, name),
        false => name.to_lowercase().contains(&text.to_lowercase()),
    };
    let wanted = |row: &Row| match only {
        Only::All => true,
        Only::Free => matches!(row.state, State::Free { .. }),
        Only::Remarked => row.at_bound || !row.held_by.is_empty() || !row.correlated.is_empty(),
        Only::Ai => row.by_ai,
    };
    let found = rows.iter().enumerate();
    let found = found.filter(|(_, row)| {
        let called = |about: &About| about.is_called(text);
        wanted(row)
            && (text.is_empty()
                || named(&row.name)
                || named(&notation.of(experiment, &row.name).name)
                || words::parameter(experiment, &row.name).is_some_and(called))
    });
    found.map(|(index, _)| index).collect()
}

/// The limits that a parameter had when it was last free, or that its stage gives it.
pub fn freed(history: &[Arc<Snapshot>], stages: &[Vec<(String, State)>], name: &str) -> State {
    let before = history.iter().rev().find_map(|s| {
        let state = &s.params.get(name)?.state;
        matches!(state, State::Free { .. }).then(|| state.clone())
    });
    let staged = || {
        let mut all = stages.iter().flatten();
        let found =
            all.find(|(staged, state)| staged == name && matches!(state, State::Free { .. }));
        found.map(|(_, state)| state.clone())
    };
    before.or_else(staged).unwrap_or(State::Free {
        min: None,
        max: None,
    })
}

/// Phases with more than one pattern: the names that give each pattern its own value.
pub fn own_names(snapshot: &Snapshot, name: &str) -> Vec<String> {
    let patterns = &snapshot.experiment.patterns;
    let Some((phase, _)) = name.split_once('/').filter(|_| patterns.len() > 1) else {
        return Vec::new();
    };
    let has = patterns.iter().filter(|member| {
        let phases = &member.setup.phases;
        member.name != phase && phases.iter().any(|p| p.name == phase)
    });
    let names = has.map(|member| format!("{}/{name}", member.name));
    names
        .filter(|own| !snapshot.params.contains_key(own))
        .collect()
}

/// Whether `name` is the own value of a pattern of something the others share.
pub fn is_own(snapshot: &Snapshot, name: &str) -> bool {
    snapshot.params.contains_key(name)
        && guarded(|| {
            let shared = braggfit_engine::shared(&*snapshot.experiment, name);
            shared.map_err(|error| error.to_string())
        })
        .is_ok_and(|shared| shared.is_some())
}

#[derive(Clone, Debug)]
pub struct Line {
    /// The last snapshot of the step.
    pub revision: u64,
    pub author: Author,
    /// The snapshots of the step.
    of: Vec<Arc<Snapshot>>,
    pub rwp_percent: Option<f64>,
    pub chi2: Option<f64>,
}

impl Line {
    pub fn what(&self, notation: Notation) -> String {
        let first = self.of.first().map(|s| describe(s, notation));
        let first = first.unwrap_or_default();
        match self.of.len() {
            0 | 1 => first,
            count => format!("{first} (and {} more)", count - 1),
        }
    }

    /// What each command of the call did.
    pub fn all(&self, notation: Notation) -> String {
        let each: Vec<String> = self.of.iter().map(|s| describe(s, notation)).collect();
        each.join("\n")
    }
}

/// One line for each step, the oldest first.
pub fn lines(history: &[Arc<Snapshot>]) -> Vec<Line> {
    grouped(history).map(line).collect()
}

fn line(step: &[Arc<Snapshot>]) -> Line {
    let entry = Entry::new(step.last().expect("never empty"));
    Line {
        revision: entry.revision,
        author: entry.author,
        of: step.to_vec(),
        rwp_percent: entry.rwp_percent,
        chi2: entry.chi2,
    }
}

pub fn author(author: Author) -> &'static str {
    match author {
        Author::Human => "human",
        Author::Ai => "AI",
    }
}

pub fn method(method: Method) -> &'static str {
    match method {
        Method::Rietveld => "Rietveld",
        Method::LeBail => "Le Bail",
    }
}

/// One line on what made a snapshot.
fn describe(snapshot: &Snapshot, notation: Notation) -> String {
    let shown = |name: &str| notation.of(&snapshot.experiment, name);
    let command = match &snapshot.origin {
        Origin::Start => return "start".into(),
        Origin::Refined { method: by, .. } => return format!("{} refinement", method(*by)),
        Origin::Imported { from } => return format!("imported {}", from.display()),
        Origin::Undone { revision } => return format!("undo: back to {revision}"),
        Origin::Redone { revision } => return format!("redo: back to {revision}"),
        Origin::Changed(command) => command,
    };
    match command {
        Command::Set { name, value } => {
            let shown = shown(name);
            match shown.factor {
                1.0 => format!("{} = {value}", shown.name),
                _ => format!("{} = {}", shown.name, cells::number(shown.value(*value))),
            }
        }
        Command::SetState { name, state } => {
            let shown = shown(name);
            match state {
                State::Tied(formula) => format!("{} tied = {formula}", shown.name),
                _ => format!("{} {}", shown.name, view::state(&shown.state(state))),
            }
        }
        Command::Share { name } => format!("{} shared again", shown(name).name),
        Command::SetWeight { pattern, weight } => format!("weight of {pattern} = {weight}"),
        Command::SetMaxIterations {
            pattern,
            max_iterations,
        } => format!("{pattern}: at most {max_iterations} iterations"),
        Command::LoadData {
            pattern,
            path,
            frame,
            layout,
            time_of_flight,
            ..
        } => {
            let what = match time_of_flight {
                Some(_) => "times of flight",
                None => "data",
            };
            let frame = frame.map_or_else(String::new, |frame| format!(" frame {frame}"));
            format!(
                "{what} of {pattern} from {}{frame}{}",
                path.display(),
                laid(layout)
            )
        }
        Command::LoadEnergies {
            pattern,
            path,
            layout,
            ..
        } => {
            format!(
                "energies of {pattern} from {}{}",
                path.display(),
                laid(layout)
            )
        }
        Command::LoadPairs {
            pattern,
            path,
            layout,
            ..
        } => {
            format!("G(r) of {pattern} from {}{}", path.display(), laid(layout))
        }
        Command::SetLines { pattern, lines } => {
            let lines = lines.iter().map(crate::model::line_text);
            let lines = lines.collect::<Vec<_>>().join("; ");
            format!("wavelengths of {pattern}: {lines}")
        }
        Command::SetAxial { pattern, axial } => match axial {
            None => format!("no axial divergence in {pattern}"),
            Some([s, h]) => format!("axial divergence of {pattern}: S/L {s}, H/L {h}"),
        },
        Command::SetRadius { pattern, radius_mm } => match radius_mm {
            None => format!("no goniometer radius for {pattern}"),
            Some(radius) => format!("goniometer radius of {pattern}: {radius} mm"),
        },
        Command::SetSampling { pattern, sampling } => match sampling {
            Sampling::Point => format!("{pattern} is a step scan"),
            Sampling::Bins { width } => format!("{pattern} is in bins of width {width}"),
        },
        Command::SetExcluded { pattern, regions } => match regions.is_empty() {
            true => format!("nothing excluded from {pattern}"),
            false => {
                let regions = regions.iter().map(|[low, high]| format!("{low} to {high}"));
                let regions = regions.collect::<Vec<_>>().join(", ");
                format!("excluded from {pattern}: {regions}")
            }
        },
        Command::LoadBackground { pattern, path } => {
            format!("background of {pattern} from {}", path.display())
        }
        Command::LoadResolution { pattern, path, .. } => {
            format!("resolution of {pattern} from {}", path.display())
        }
        Command::TakeCalibration { pattern, .. } => {
            format!("calibration of {pattern} from its resolution file")
        }
        Command::AddPhase { name, path } => format!("phase {name} from {}", path.display()),
        Command::ChangeAxes(change) => format!("{} on other axes", change.phase),
        Command::LowerSymmetry(change) => format!("{} in a subgroup", change.phase),
        Command::StackLayers(change) => format!("{} as a stack of layers", change.phase),
        Command::AddCell(add) => format!("phase {} from its cell", add.name),
        Command::SetRestraintsByChi2(true) => "restraints weighted by χ²".into(),
        Command::SetRestraintsByChi2(false) => "restraints weighted by their σ alone".into(),
        Command::SetRestraints(restraints) => match restraints.len() {
            0 => "no restraints".into(),
            1 => format!(
                "restraint {}",
                braggfit_mcp::restraints::text(&restraints[0])
            ),
            count => format!("{count} restraints"),
        },
        Command::SetBodies(bodies) => match names(bodies) {
            names if names.is_empty() => "no bodies".into(),
            names => format!("bodies {names}"),
        },
        Command::SetFormFactors {
            pattern,
            phase,
            form_factors,
        } => given("scattering curves", form_factors, phase, pattern),
        Command::SetScatteringLengths {
            pattern,
            phase,
            lengths,
        } => given("scattering lengths", lengths, phase, pattern),
        Command::SetFaults { phase, faults } => match faults {
            None => format!("no faults in the order of the layers of {phase}"),
            Some(faults) => format!("{} layers of {phase} with faults", faults.layers.len()),
        },
        Command::SetShells { phase, shells } => match shells.len() {
            0 => format!("no atoms on spheres or in bodies in {phase}"),
            _ => {
                let labels: Vec<&str> = shells.keys().map(String::as_str).collect();
                format!("{} of {phase} on spheres or in bodies", labels.join(", "))
            }
        },
        Command::SetAnomalous {
            pattern,
            phase,
            anomalous,
        } => {
            let given = given("f′ and f″", &anomalous.sites, phase, pattern);
            match (anomalous.table, anomalous.sites.is_empty()) {
                (true, true) => format!("f′ and f″ of {phase} in {pattern} from the table"),
                (true, false) => format!("{given}, the others from the table"),
                (false, _) => given,
            }
        }
        Command::SetOwnWidths {
            pattern,
            phase,
            own_widths,
        } => match own_widths {
            true => format!("own widths for {phase} in {pattern}"),
            false => format!("no own widths for {phase} in {pattern}"),
        },
        Command::SetLeBail {
            pattern,
            phase,
            lebail,
        } => match lebail {
            true => format!("intensities of {phase} in {pattern} from the data"),
            false => format!("intensities of {phase} in {pattern} from its structure"),
        },
        Command::SetExtraction {
            pattern,
            phase,
            extraction,
        } => match extraction.is_whole() {
            true => format!("every intensity of {phase} in {pattern} open"),
            false => format!("which intensities of {phase} in {pattern} the data give"),
        },
        Command::SetParticles {
            pattern,
            particle_um,
        } => match particle_um.is_empty() {
            true => format!("no particle sizes in {pattern}"),
            false => {
                let sizes = particle_um.iter();
                let sizes: Vec<String> = sizes
                    .map(|(phase, size)| format!("{phase} {} µm", cells::number(*size)))
                    .collect();
                format!("particles in {pattern}: {}", sizes.join(", "))
            }
        },
        Command::SetMagnetic { phase, magnetic } => {
            let Some(magnetic) = magnetic else {
                return format!("no magnetic structure in {phase}");
            };
            let waves = magnetic
                .waves
                .iter()
                .copied()
                .map(braggfit_mcp::magnetic::wave);
            let waves = waves.collect::<Vec<_>>().join(" ");
            format!("magnetic structure of {phase} with k = {waves}")
        }
        Command::SetModulated { phase, modulated } => match modulated {
            None => format!("no waves in {phase}"),
            Some(modulated) => {
                let k = modulated.waves().map(braggfit_mcp::magnetic::wave);
                let k = k.collect::<Vec<_>>().join(" ");
                format!("waves of {phase} with k = {k}")
            }
        },
        Command::TakeSolution(solved) => {
            format!("solution of a search: {} values", solved.values.len())
        }
        Command::Restore { revision } => format!("back to {revision}"),
        Command::FindPeaks { pattern, .. } => format!("peaks of {pattern} searched"),
        Command::EditPeaks { pattern, edit } => {
            let numbers = |peaks: &[usize]| {
                let peaks: Vec<String> = peaks.iter().map(usize::to_string).collect();
                format!("{} of {pattern}", peaks.join(", "))
            };
            match edit {
                PeakEdit::Add { places } => {
                    let places: Vec<String> = places.iter().map(|at| format!("{at:.3}")).collect();
                    format!("peaks of {pattern} added at {}", places.join(", "))
                }
                PeakEdit::Remove { peaks } => format!("without peak {}", numbers(peaks)),
                PeakEdit::Use { peaks, used: true } => format!("peak {} used", numbers(peaks)),
                PeakEdit::Use { peaks, used: false } => {
                    format!("peak {} not used", numbers(peaks))
                }
                PeakEdit::Rest { .. } => {
                    format!("peaks of {pattern} that a cell explains not used")
                }
                PeakEdit::Place { peak, at } => format!("peak {peak} of {pattern} at {at}"),
                PeakEdit::Within { peaks, within } => match within {
                    Some(own) => format!("peak {} within {own}", numbers(peaks)),
                    None => format!("peak {} within the error of its fit", numbers(peaks)),
                },
                PeakEdit::Fit => format!("peaks of {pattern} fitted again"),
                PeakEdit::Clear => format!("no peaks of {pattern}"),
            }
        }
        other => match view::brief_command(other) {
            Value::Object(named) => named
                .iter()
                .map(|(name, content)| format!("{} {}", name.replace('_', " "), short(content)))
                .collect(),
            value => short(&value),
        },
    }
}

fn given<T>(what: &str, by_atom: &BTreeMap<String, T>, phase: &str, pattern: &str) -> String {
    let atoms: Vec<&str> = by_atom.keys().map(String::as_str).collect();
    match atoms.is_empty() {
        true => format!("no {what} for {phase} in {pattern}"),
        false => format!("{what} for {} of {phase} in {pattern}", atoms.join(", ")),
    }
}

fn names(bodies: &[Body]) -> String {
    let names = bodies
        .iter()
        .map(|body| format!("{}/{}", body.phase, body.name));
    names.collect::<Vec<_>>().join(", ")
}

/// JSON without its quotes and braces.
pub fn short(value: &Value) -> String {
    match value {
        Value::Null => "none".into(),
        Value::String(text) => text.replace('_', " "),
        Value::Array(items) if items.is_empty() => "none".into(),
        Value::Array(items) => {
            let items: Vec<String> = items.iter().map(short).collect();
            items.join(", ")
        }
        Value::Object(fields) => {
            let field = |(name, value): (&String, &Value)| {
                format!("{} {}", name.replace('_', " "), short(value))
            };
            let fields: Vec<String> = fields.iter().map(field).collect();
            fields.join("; ")
        }
        other => other.to_string(),
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Difference {
    pub name: String,
    pub before: String,
    pub after: String,
}

/// What differs between two snapshots: parameters first, then the model.
pub fn differences(from: &Snapshot, to: &Snapshot, notation: Notation) -> Vec<Difference> {
    let compared = view::compare(from, to);
    let side = |of: &Snapshot, name: &str| {
        let shown = notation.of(&of.experiment, name);
        of.params.get(name).map_or("–".into(), |param| {
            let value = cells::number(shown.value(param.value));
            format!("{value}, {}", view::state(&shown.state(&param.state)))
        })
    };
    let parameters = compared["parameters"].as_array().into_iter().flatten();
    let mut all: Vec<Difference> = parameters
        .filter_map(|change| change["name"].as_str())
        .map(|name| Difference {
            name: match to.params.contains_key(name) {
                true => notation.of(&to.experiment, name).name,
                false => notation.of(&from.experiment, name).name,
            },
            before: side(from, name),
            after: side(to, name),
        })
        .collect();
    if compared["data_changed"] == true {
        all.push(Difference {
            name: "data".into(),
            before: "–".into(),
            after: "other data".into(),
        });
    }
    let present = mirror::with_values_of(to, from);
    if let Some(model) = compared.get("model") {
        // Numbers that are parameters are listed as those.
        let (mut own, mut every) = (Vec::new(), Vec::new());
        fields("", &model["from"], &view::model(&present), &mut own);
        fields("", &model["from"], &model["to"], &mut every);
        every.retain(|field| own.iter().any(|own| own.name == field.name));
        all.extend(every);
    }
    let some = |text: String| if text.is_empty() { "none".into() } else { text };
    let (before, after) = (Together::of(from), Together::of(to));
    if before.restraints != after.restraints {
        all.push(Difference {
            name: "restraints".into(),
            before: some(before.restraints.join("; ")),
            after: some(after.restraints.join("; ")),
        });
    }
    if before.restraints_by_chi2 != after.restraints_by_chi2 {
        all.push(Difference {
            name: "restraints by χ²".into(),
            before: before.restraints_by_chi2.to_string(),
            after: after.restraints_by_chi2.to_string(),
        });
    }
    if before.bodies != Together::of(&present).bodies {
        let (old, new) = (names(&before.bodies), names(&after.bodies));
        let changed = if old == new { " (changed)" } else { "" };
        all.push(Difference {
            name: "bodies".into(),
            before: some(old),
            after: format!("{}{changed}", some(new)),
        });
    }
    all
}

fn fields(path: &str, from: &Value, to: &Value, all: &mut Vec<Difference>) {
    if from == to {
        return;
    }
    let at = |name: &str| match path.is_empty() {
        true => name.to_owned(),
        false => format!("{path}/{name}"),
    };
    match (from, to) {
        (Value::Object(a), Value::Object(b)) => {
            let names: BTreeSet<&String> = a.keys().chain(b.keys()).collect();
            for name in names {
                fields(&at(name), &from[name], &to[name], all);
            }
        }
        // The patterns and their phases.
        (Value::Array(a), Value::Array(b))
            if a.len() == b.len() && a.iter().all(|item| item["name"].is_string()) =>
        {
            for (a, b) in a.iter().zip(b) {
                fields(&at(a["name"].as_str().unwrap_or_default()), a, b, all);
            }
        }
        _ => all.push(Difference {
            name: path.replace('_', " "),
            before: short(from),
            after: short(to),
        }),
    }
}

/// The longest that `fits` of a name without a part of its middle. Two thirds are of its end, which
/// has the atom and what is refined of it.
pub fn shortened(name: &str, fits: impl Fn(&str) -> bool) -> Cow<'_, str> {
    if fits(name) {
        return name.into();
    }
    let chars: Vec<char> = name.chars().collect();
    let with = |kept: usize| -> String {
        let (start, end) = (
            &chars[..kept / 3],
            &chars[chars.len() - (kept - kept / 3)..],
        );
        start.iter().chain(&['…']).chain(end).collect()
    };
    let (mut kept, mut too_many) = (0, chars.len());
    while too_many - kept > 1 {
        let half = usize::midpoint(kept, too_many);
        match fits(&with(half)) {
            true => kept = half,
            false => too_many = half,
        }
    }
    with(kept).into()
}

fn laid(layout: &Option<Layout>) -> String {
    layout.map_or_else(String::new, |layout| format!(" ({layout})"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(name: &str, state: State, at_bound: bool) -> Row {
        Row {
            name: name.into(),
            group: Group::Cell,
            usual: true,
            value: 1.0,
            state,
            esd: None,
            at_bound,
            held_by: Vec::new(),
            correlated: Vec::new(),
            by_ai: false,
        }
    }

    #[test]
    fn a_filter_takes_a_part_of_the_name_or_a_pattern() {
        let free = State::Free {
            min: None,
            max: None,
        };
        let rows = [
            row("LaB6/a", State::Fixed, false),
            row("LaB6/B/x", free.clone(), true),
            row("pattern/U", free, false),
        ];
        let none = crate::session::empty()
            .unwrap()
            .snapshot()
            .experiment
            .clone();
        assert_eq!(
            filter(&rows, "", Only::All, &none, Notation::BraggFit),
            [0, 1, 2]
        );
        assert_eq!(
            filter(&rows, " lab6 ", Only::All, &none, Notation::BraggFit),
            [0, 1]
        );
        assert_eq!(
            filter(&rows, "*/U", Only::All, &none, Notation::BraggFit),
            [2]
        );
        assert_eq!(
            filter(&rows, "LaB6", Only::Free, &none, Notation::BraggFit),
            [1]
        );
        assert_eq!(
            filter(&rows, "", Only::Remarked, &none, Notation::BraggFit),
            [1]
        );
        assert_eq!(rows[1].remarks(str::to_owned), ["at its limit"]);
        let mut held = row("LaB6/B/Biso", State::Fixed, true);
        held.held_by = vec!["its limit 0".into(), "u > 0".into()];
        assert_eq!(held.remarks(str::to_owned), ["held by its limit 0; u > 0"]);
        let told = |name| {
            let mut row = row(name, State::Fixed, false);
            row.value = -0.01;
            row.remarks(str::to_owned).len()
        };
        assert_eq!(
            ["g/A/uiso", "g/A/u33", "g/A/u12", "g/A/x"].map(told),
            [1, 1, 0, 0]
        );
    }

    #[test]
    fn json_is_told_in_words() {
        let value = serde_json::json!({ "peak_shape": ["a_b", null, 2], "none": [] });
        assert_eq!(short(&value), "none none; peak shape a b, none, 2");
    }

    #[test]
    fn a_long_name_loses_its_middle() {
        let fits = |most| move |text: &str| text.chars().count() <= most;
        let name = "magnetite at 300 K/Fe_tetrahedral/uiso";
        assert_eq!(shortened(name, fits(38)), name);
        assert_eq!(shortened(name, fits(22)), "magneti…trahedral/uiso");
        assert_eq!(shortened("äöü/é", fits(4)), "ä…/é");
        assert_eq!(shortened(name, |_| false), "…");
    }
}
