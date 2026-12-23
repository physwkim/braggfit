use std::fmt::Write as _;

use hrpd_engine::{
    Experiment, IntensityList, Observed, Params, RFactors, State, Status, Weighting,
};
use hrpd_project::{Method, PatternReport, Report, UNEXPLAINED};
use serde::Serialize;

use crate::curves::{Curves, Region, offenders, worst_regions};
use hrpd_project::axis::Axis;
use hrpd_project::beside::Target;
use hrpd_project::notes::sorted;
pub use hrpd_project::numbers::number;
use hrpd_project::numbers::with_esd;

/// The result of a refinement. The order of the fields is that of the text a client reads: what
/// speaks against the result comes before every R value.
#[derive(Debug, Serialize)]
pub struct Judged {
    /// The snapshot the refinement made, unless it did not converge.
    pub revision: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub job: Option<u64>,
    /// Of a sequence, from 1.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub file: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
    pub verdict: Verdict,
    pub converged: bool,
    /// Empty when none was found.
    pub problems: Vec<Problem>,
    /// What the result rests on, where nothing is wrong and nothing is to be done.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub notes: Vec<String>,
    /// Of a refinement that did not converge: what was freed last before it.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub last_freed: Vec<String>,
    /// The weights do not come from counting statistics, so that chi2 says nothing about noise.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub relative_weights: bool,
    pub method: Option<Method>,
    pub iterations: usize,
    pub factors: Factors,
    pub patterns: Vec<PatternResult>,
    pub values: Vec<Refined>,
    pub worst_regions: Vec<Region>,
}

/// Something that speaks against a result, and where to look for it.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Problem {
    pub text: String,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub show: Vec<Target>,
}

impl Problem {
    fn of<'a>(text: String, parameters: impl IntoIterator<Item = &'a String>) -> Self {
        let show = parameters.into_iter().cloned().map(Target::Parameter);
        Self {
            text,
            show: show.collect(),
        }
    }

    /// Leads to the first refined parameter of everything that `text` names: a parameter, an atom.
    fn told(text: String, report: &Report) -> Self {
        let mut show: Vec<&String> = Vec::new();
        let words = text.split_whitespace();
        let words = words.map(|word| word.trim_matches(|c: char| ":;,.()".contains(c)));
        for word in words.filter(|word| word.contains('/')) {
            let own = |name: &str| format!("/{name}/").contains(&format!("/{word}/"));
            let first = report.values.iter().find(|value| own(&value.name));
            if let Some(value) = first.filter(|value| !show.contains(&&value.name)) {
                show.push(&value.name);
            }
        }
        Self::of(text.clone(), show)
    }
}

const NO_SOLUTION: &str = "not a solution: ";

/// The one sentence on a result. "Converged" alone only says that the calculation came to an end.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct Verdict {
    pub kind: Grade,
    pub text: String,
}

/// The first that fits, from the top.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Grade {
    NotConverged,
    NotASolution,
    Problems,
    AboveNoise,
    BelowNoise,
    Converged,
}

/// Beyond these chi2 has a word of its own. They choose the words and reject nothing: with many
/// counts a small defect of the model is far above the noise.
const NOISE: [f64; 2] = [0.5, 2.0];

fn with_problems(problems: usize) -> String {
    format!("Converged · ⚠ {}", counted(problems, "problem"))
}

impl Verdict {
    fn new(report: &Report, problems: usize, relative_weights: bool) -> Self {
        let chi2 = report.factors.chi2;
        let (kind, text) = if let Some(reason) = not_converged(report) {
            let text = format!("Not converged: {reason} — result not applied");
            (Grade::NotConverged, text)
        } else if report.factors.unexplained > UNEXPLAINED {
            let text = "Converged, but not a solution: peaks do not match";
            (Grade::NotASolution, text.into())
        } else if problems > 0 {
            (Grade::Problems, with_problems(problems))
        } else if !relative_weights && chi2 > NOISE[1] {
            let text = format!("Converged · misfit above counting noise (Chi2 {chi2:.2})");
            (Grade::AboveNoise, text)
        } else if !relative_weights && chi2 < NOISE[0] {
            let text =
                format!("Converged · misfit below noise; check the σ column (Chi2 {chi2:.2})");
            (Grade::BelowNoise, text)
        } else {
            (Grade::Converged, "Converged".into())
        };
        Self { kind, text }
    }

    /// Takes in problems that were found after it was made.
    fn count(&mut self, problems: usize) {
        if !matches!(self.kind, Grade::NotConverged | Grade::NotASolution) {
            self.kind = Grade::Problems;
            self.text = with_problems(problems);
        }
    }
}

pub fn counted(count: usize, what: &str) -> String {
    match count {
        1 => format!("1 {what}"),
        _ => format!("{count} {what}s"),
    }
}

/// Whether chi2 cannot be compared with the noise of counting.
fn relative_weights(experiment: &Experiment) -> bool {
    experiment.patterns.iter().any(|member| {
        let setup = &member.setup;
        member.weight != 1.0
            || match setup.weighting {
                Some(Weighting::Unit) => setup.data.sigma.is_none(),
                Some(Weighting::Shelx { .. }) => true,
                _ => false,
            }
    })
}

#[derive(Debug, Serialize)]
pub struct Factors {
    pub rp_percent: f64,
    pub rwp_percent: f64,
    pub rexp_percent: f64,
    pub chi2: f64,
    pub points: usize,
    pub free: usize,
    /// Share of the peak misfit that the model leaves.
    pub unexplained: f64,
}

impl From<RFactors> for Factors {
    fn from(factors: RFactors) -> Self {
        Self {
            rp_percent: 100.0 * factors.rp,
            rwp_percent: 100.0 * factors.rwp,
            rexp_percent: 100.0 * factors.rexp,
            chi2: factors.chi2,
            points: factors.points,
            free: factors.free,
            unexplained: factors.unexplained,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct PatternResult {
    pub name: String,
    pub factors: Factors,
    /// Of a list of intensities, whose `rp_percent` and `rwp_percent` are R(F²) and wR(F²).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub r_of_f_percent: Option<f64>,
    pub weight_fractions: Vec<Fraction>,
    /// Of the phases that have their intensities from a structure.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub bragg_r: Vec<BraggR>,
}

#[derive(Debug, Serialize)]
pub struct BraggR {
    pub phase: String,
    /// `None` where nothing was observed.
    pub percent: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct Fraction {
    pub phase: String,
    pub percent: f64,
    pub esd: Option<f64>,
}

impl From<&PatternReport> for PatternResult {
    fn from(report: &PatternReport) -> Self {
        let fractions = report.fractions.iter().map(|fraction| Fraction {
            phase: fraction.phase.clone(),
            percent: 100.0 * fraction.value,
            esd: fraction.esd.map(|esd| 100.0 * esd),
        });
        Self {
            name: report.name.clone(),
            factors: report.factors.into(),
            r_of_f_percent: None,
            weight_fractions: fractions.collect(),
            bragg_r: Vec::new(),
        }
    }
}

#[derive(Debug, Serialize)]
pub struct Refined {
    pub name: String,
    pub value: f64,
    pub esd: Option<f64>,
    /// The limits and conditions that keep it where it is.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub held_by: Vec<String>,
}

/// A number, which may carry its uncertainty in brackets as in 4.1569(3).
pub fn parse_value(text: &str) -> Result<f64, String> {
    let text = text.trim();
    let digits = match text.split_once('(') {
        Some((digits, esd)) if esd.ends_with(')') => digits,
        _ => text,
    };
    let value: Result<f64, _> = digits.parse();
    value
        .ok()
        .filter(|value| value.is_finite())
        .ok_or_else(|| format!("“{text}” is not a number"))
}

/// A column or a line of numbers, separated by white space, commas or semicolons. A comma that may
/// be a decimal one is refused, as it would make two numbers of one.
pub fn parse_list(text: &str) -> Result<Vec<f64>, String> {
    let words = text.split(|c: char| c.is_whitespace() || c == ';');
    let words = words.map(|word| word.trim_matches(','));
    let words: Vec<&str> = words.filter(|word| !word.is_empty()).collect();
    let decimal = |word: &&&str| {
        word.matches(',').count() == 1
            && !word.contains('.')
            && parse_value(&word.replace(',', ".")).is_ok()
    };
    if words.len() > 1
        && let Some(word) = words.iter().find(decimal)
    {
        return Err(format!(
            "“{word}” has a decimal comma: write {}, or {} if these are two numbers",
            word.replace(',', "."),
            word.replace(',', ", ")
        ));
    }
    let words = words.iter().flat_map(|word| word.split(','));
    let words = words.filter(|word| !word.is_empty());
    words.map(parse_value).collect()
}

fn not_converged(report: &Report) -> Option<String> {
    match &report.status {
        Status::Converged => None,
        Status::Cancelled => Some("cancelled".into()),
        Status::NotConverged(reason) if reason == "max_iterations" => Some(format!(
            "stopped at the iteration limit after {}",
            counted(report.iterations, "iteration")
        )),
        Status::NotConverged(reason) => Some(reason.clone()),
    }
}

/// What speaks against a result of `experiment`, the gravest first.
pub fn problems(report: &Report, experiment: &Experiment) -> Vec<Problem> {
    let mut found = Vec::new();
    if let Some(reason) = not_converged(report) {
        let text = format!("not converged: {reason}; no snapshot was made");
        found.push(Problem::of(text, []));
    }
    if report.factors.unexplained > UNEXPLAINED {
        let text = format!(
            "{NO_SOLUTION}{:.0}% of the peak misfit is left; check the starting cell, the zero \
             and the structure",
            100.0 * report.factors.unexplained
        );
        found.push(Problem::of(text, []));
    }
    for value in report.values.iter().filter(|value| value.at_bound) {
        let mut text = format!("at its bound: {} = {}", value.name, number(value.value));
        if !value.held_by.is_empty() {
            text += &format!(", held by {}", value.held_by.join("; "));
        }
        found.push(Problem::of(text, [&value.name]));
    }
    for (a, b) in &report.unresolved {
        let text = format!("large correlation, not told apart by the data: {a} and {b}");
        found.push(Problem::of(text, [a, b]));
    }
    let (warnings, _) = sorted(&report.warnings, experiment);
    let warnings = warnings.iter().map(|w| format!("warning: {w}"));
    found.extend(warnings.map(|text| Problem::told(text, report)));
    found
}

impl Judged {
    /// Of a refinement of `experiment`, with the problems that the report does not know of.
    pub fn new(report: &Report, experiment: &Experiment, more: Vec<String>) -> Self {
        let mut problems = problems(report, experiment);
        problems.extend(more.into_iter().map(|text| Problem::told(text, report)));
        let relative_weights = relative_weights(experiment);
        let values = report.values.iter().map(|value| Refined {
            name: value.name.clone(),
            value: value.value,
            esd: value.esd,
            held_by: value.held_by.clone(),
        });
        Self {
            revision: None,
            job: None,
            file: None,
            note: None,
            verdict: Verdict::new(report, problems.len(), relative_weights),
            converged: report.status == Status::Converged,
            problems,
            notes: sorted(&report.warnings, experiment).1,
            last_freed: Vec::new(),
            relative_weights,
            method: None,
            iterations: report.iterations,
            factors: report.factors.into(),
            patterns: report.patterns.iter().map(PatternResult::from).collect(),
            values: values.collect(),
            worst_regions: Vec::new(),
        }
    }

    /// Adds what only the curves tell, and the Bragg R values or why there are none.
    pub fn look_at(&mut self, curves: &[Curves], observed: Result<Vec<Observed>, String>) {
        self.worst_regions = curves.iter().flat_map(worst_regions).collect();
        for pattern in &mut self.patterns {
            let mut lists = curves
                .iter()
                .filter(|curves| curves.axis == Axis::Number && !curves.ratios);
            pattern.r_of_f_percent = (lists.find(|curves| curves.pattern == pattern.name))
                .map(|list| 100.0 * IntensityList::r_of_f(&list.observed, &list.calculated));
        }
        let mut problems = self.problems.iter_mut();
        let unsolved = problems.find(|problem| problem.text.starts_with(NO_SOLUTION));
        let regions = self.worst_regions.iter();
        let worst = regions.max_by(|a, b| a.share_of_misfit.total_cmp(&b.share_of_misfit));
        if let (Some(problem), Some(worst)) = (unsolved, worst) {
            problem.show = vec![Target::Range {
                pattern: worst.pattern.clone(),
                range: [worst.from, worst.to],
            }];
        }
        for one in offenders(curves, observed.as_deref().unwrap_or_default()) {
            self.problems.push(Problem {
                text: one.text,
                show: vec![Target::Range {
                    pattern: one.pattern,
                    range: one.range,
                }],
            });
            self.verdict.count(self.problems.len());
        }
        match observed {
            Ok(observed) => {
                for (pattern, own) in self.patterns.iter_mut().zip(observed) {
                    let own = own.bragg.into_iter().map(|(phase, r)| BraggR {
                        phase,
                        percent: r.map(|r| 100.0 * r),
                    });
                    pattern.bragg_r = own.collect();
                }
            }
            Err(reason) => self.remark(&format!("no Bragg R: {reason}")),
        }
    }

    pub fn remark(&mut self, text: &str) {
        self.note = Some(match self.note.take() {
            Some(note) => format!("{note}; {text}"),
            None => text.into(),
        });
    }
}

fn factors(factors: &Factors) -> String {
    format!(
        "Rp {:.3}%  Rwp {:.3}%  Rexp {:.3}%  chi2 {:.4}  ({} points, {} free)",
        factors.rp_percent,
        factors.rwp_percent,
        factors.rexp_percent,
        factors.chi2,
        factors.points,
        factors.free
    )
}

pub fn state(state: &State) -> String {
    match state {
        State::Fixed => "fixed".into(),
        State::Free { min, max } => {
            let bound = |bound: Option<f64>| bound.map_or_else(|| "-".into(), |b| b.to_string());
            match (min, max) {
                (None, None) => "refined".into(),
                _ => format!("refined, from {} to {}", bound(*min), bound(*max)),
            }
        }
        State::Tied(formula) => format!("= {formula}"),
    }
}

/// The text report: the result, then every parameter, then `history`.
pub fn text(judged: &Judged, params: &Params, history: &[String]) -> String {
    let mut text = String::from("Refinement report\n\n");
    if let Some(revision) = judged.revision {
        let _ = writeln!(text, "Snapshot {revision}");
    }
    if let Some(note) = &judged.note {
        let _ = writeln!(text, "{note}");
    }
    let _ = writeln!(text, "{}", judged.verdict.text);
    let _ = writeln!(text, "{}", counted(judged.iterations, "iteration"));
    if judged.problems.is_empty() {
        text += "No problem found\n";
    }
    for problem in &judged.problems {
        let _ = writeln!(text, "PROBLEM: {}", problem.text);
    }
    for note in &judged.notes {
        let _ = writeln!(text, "Note: {note}");
    }
    let _ = writeln!(text, "\n{}", factors(&judged.factors));
    if judged.relative_weights {
        text += "The weights are relative: chi2 cannot be compared with the counting noise\n";
    }
    for pattern in &judged.patterns {
        if judged.patterns.len() > 1 {
            let _ = writeln!(text, "{}: {}", pattern.name, factors(&pattern.factors));
        }
        if let Some(r_of_f) = pattern.r_of_f_percent {
            let _ = writeln!(
                text,
                "{}: R(F²) {:.3}%  wR(F²) {:.3}%  R(F) {r_of_f:.3}%",
                pattern.name, pattern.factors.rp_percent, pattern.factors.rwp_percent
            );
        }
        for fraction in &pattern.weight_fractions {
            let _ = writeln!(
                text,
                "{}: weight fraction of {} {} %",
                pattern.name,
                fraction.phase,
                with_esd(fraction.percent, fraction.esd)
            );
        }
        for own in &pattern.bragg_r {
            if let Some(percent) = own.percent {
                let (name, phase) = (&pattern.name, &own.phase);
                let _ = writeln!(text, "{name}: Bragg R of {phase} {percent:.3}%");
            }
        }
    }
    if !judged.worst_regions.is_empty() {
        text += "\nWorst regions\n";
    }
    for region in &judged.worst_regions {
        let _ = writeln!(
            text,
            "{}: {}{}: {:.1}% of the misfit, worst {:+.1} sigma",
            region.pattern,
            region.axis.named_range([region.from, region.to]),
            (region.reflection.iter()).fold(String::new(), |all, name| all + " " + name),
            100.0 * region.share_of_misfit,
            region.worst
        );
    }
    text += "\nParameters\n";
    let width = params.keys().map(String::len).max().unwrap_or(0);
    for (name, param) in params {
        let esd = judged.values.iter().find(|value| value.name == *name);
        let value = with_esd(param.value, esd.and_then(|value| value.esd));
        let _ = writeln!(text, "{name:<width$}  {value:<22} {}", state(&param.state));
    }
    text += "\nHistory\n";
    for line in history {
        let _ = writeln!(text, "{line}");
    }
    text
}

#[cfg(test)]
mod tests {
    use hrpd_engine::{Param, Value};

    use super::*;

    fn empty() -> Experiment {
        Experiment {
            patterns: Vec::new(),
            restraints: Vec::new(),
            bodies: Vec::new(),
        }
    }

    #[test]
    fn every_problem_is_named_before_the_r_values() {
        let factors = RFactors {
            rp: 0.01,
            rwp: 0.02,
            rexp: 0.01,
            chi2: 4.0,
            points: 100,
            free: 2,
            unexplained: 0.6,
        };
        let at_bound = Value {
            name: "g/scale".into(),
            value: 1.0,
            esd: None,
            at_bound: true,
            held_by: Vec::new(),
        };
        let report = Report {
            status: Status::NotConverged("max_iterations".into()),
            iterations: 7,
            factors,
            values: vec![at_bound],
            unresolved: vec![("p".into(), "q".into())],
            warnings: vec!["w".into()],
            patterns: Vec::new(),
        };
        let param = |value| Param {
            value,
            state: State::Fixed,
        };
        let params: Params = [("g/A/uiso", 0.1)]
            .map(|(name, value)| (name.to_owned(), param(value)))
            .into();
        let expected = [
            "not converged: stopped at the iteration limit after 7",
            "not a solution: 60%",
            "at its bound: g/scale",
            "large correlation",
            "warning: w",
        ];
        let found = problems(&report, &empty());
        assert_eq!(found.len(), expected.len(), "{found:?}");
        for (found, expected) in found.iter().zip(expected) {
            assert!(found.text.starts_with(expected), "{found:?}");
        }
        let judged = Judged::new(&report, &empty(), Vec::new());
        let json = serde_json::to_string(&judged).unwrap();
        for text in [json, text(&judged, &params, &[])] {
            let last = text.find("warning: w").unwrap();
            for r_value in ["rp_percent", "chi2", "Rwp"] {
                assert!(text.find(r_value).is_none_or(|at| at > last), "{text}");
            }
        }
    }

    fn report(status: Status, chi2: f64, unexplained: f64, warnings: usize) -> Report {
        Report {
            status,
            iterations: 7,
            factors: RFactors {
                rp: 0.01,
                rwp: 0.02,
                rexp: 0.01,
                chi2,
                points: 100,
                free: 2,
                unexplained,
            },
            values: Vec::new(),
            unresolved: Vec::new(),
            warnings: vec!["w".into(); warnings],
            patterns: Vec::new(),
        }
    }

    #[test]
    fn the_verdict_is_the_first_that_fits() {
        let stopped = Status::NotConverged("max_iterations".into());
        let diverged = Status::NotConverged("the matrix is singular".into());
        let done = || Status::Converged;
        for (report, kind, text) in [
            (
                report(stopped, 9.0, 0.9, 1),
                Grade::NotConverged,
                "Not converged: stopped at the iteration limit after 7 iterations — result not \
                 applied",
            ),
            (
                report(diverged, 1.0, 0.0, 0),
                Grade::NotConverged,
                "Not converged: the matrix is singular — result not applied",
            ),
            (
                report(Status::Cancelled, 1.0, 0.0, 0),
                Grade::NotConverged,
                "Not converged: cancelled — result not applied",
            ),
            (
                report(done(), 9.0, 0.51, 1),
                Grade::NotASolution,
                "Converged, but not a solution: peaks do not match",
            ),
            (
                report(done(), 9.0, 0.5, 2),
                Grade::Problems,
                "Converged · ⚠ 2 problems",
            ),
            (
                report(done(), 1.0, 0.0, 1),
                Grade::Problems,
                "Converged · ⚠ 1 problem",
            ),
            (
                report(done(), 2.01, 0.0, 0),
                Grade::AboveNoise,
                "Converged · misfit above counting noise (Chi2 2.01)",
            ),
            (
                report(done(), 0.49, 0.0, 0),
                Grade::BelowNoise,
                "Converged · misfit below noise; check the σ column (Chi2 0.49)",
            ),
            (report(done(), 2.0, 0.0, 0), Grade::Converged, "Converged"),
            (report(done(), 0.5, 0.0, 0), Grade::Converged, "Converged"),
        ] {
            let judged = Judged::new(&report, &empty(), Vec::new());
            let expected = Verdict {
                kind,
                text: text.into(),
            };
            assert_eq!(judged.verdict, expected);
        }
        let problems = report(done(), 1.0, 0.0, 0);
        let judged = Judged::new(&problems, &empty(), vec!["a moment".into()]);
        assert_eq!(judged.verdict.text, "Converged · ⚠ 1 problem");
    }
}
