use std::fmt::Write as _;

use hrpd_engine::{IntensityList, Params, RFactors, State, Status};
use hrpd_project::{Method, PatternReport, Report, UNEXPLAINED};
use serde::Serialize;

use crate::curves::{Curves, Region, worst_regions};
use hrpd_project::axis::Axis;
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
    #[serde(skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
    pub converged: bool,
    /// Empty when none was found.
    pub problems: Vec<String>,
    pub method: Option<Method>,
    pub iterations: usize,
    pub factors: Factors,
    pub patterns: Vec<PatternResult>,
    pub values: Vec<Refined>,
    pub worst_regions: Vec<Region>,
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

/// What speaks against a result, the gravest first.
pub fn problems(report: &Report) -> Vec<String> {
    let mut found = Vec::new();
    match &report.status {
        Status::Converged => {}
        Status::Cancelled => found.push("not converged: cancelled; no snapshot was made".into()),
        Status::NotConverged(reason) if reason == "max_iterations" => found.push(format!(
            "not converged: stopped at the iteration limit after {} iterations; no snapshot was \
             made",
            report.iterations
        )),
        Status::NotConverged(reason) => {
            found.push(format!("not converged: {reason}; no snapshot was made"));
        }
    }
    if report.factors.unexplained > UNEXPLAINED {
        found.push(format!(
            "not a solution: {:.0}% of the peak misfit is left; check the starting cell, the zero \
             and the structure",
            100.0 * report.factors.unexplained
        ));
    }
    for value in report.values.iter().filter(|value| value.at_bound) {
        let mut text = format!("at its bound: {} = {}", value.name, number(value.value));
        if !value.held_by.is_empty() {
            text += &format!(", held by {}", value.held_by.join("; "));
        }
        found.push(text);
    }
    for (a, b) in &report.unresolved {
        found.push(format!(
            "large correlation, not told apart by the data: {a} and {b}"
        ));
    }
    found.extend(report.warnings.iter().map(|w| format!("warning: {w}")));
    found
}

impl Judged {
    pub fn new(report: &Report) -> Self {
        let values = report.values.iter().map(|value| Refined {
            name: value.name.clone(),
            value: value.value,
            esd: value.esd,
            held_by: value.held_by.clone(),
        });
        Self {
            revision: None,
            job: None,
            note: None,
            converged: report.status == Status::Converged,
            problems: problems(report),
            method: None,
            iterations: report.iterations,
            factors: report.factors.into(),
            patterns: report.patterns.iter().map(PatternResult::from).collect(),
            values: values.collect(),
            worst_regions: Vec::new(),
        }
    }

    /// Adds what only the curves tell.
    pub fn look_at(&mut self, curves: &[Curves]) {
        self.worst_regions = curves.iter().flat_map(worst_regions).collect();
        for pattern in &mut self.patterns {
            let mut lists = curves.iter().filter(|curves| curves.axis == Axis::Number);
            pattern.r_of_f_percent = (lists.find(|curves| curves.pattern == pattern.name))
                .map(|list| 100.0 * IntensityList::r_of_f(&list.observed, &list.calculated));
        }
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
    let end = match judged.converged {
        true => "Converged",
        false => "NOT CONVERGED",
    };
    let _ = writeln!(text, "{end} after {} iterations", judged.iterations);
    if judged.problems.is_empty() {
        text += "No problem found\n";
    }
    for problem in &judged.problems {
        let _ = writeln!(text, "PROBLEM: {problem}");
    }
    let _ = writeln!(text, "\n{}", factors(&judged.factors));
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
        let found = problems(&report);
        assert_eq!(found.len(), expected.len(), "{found:?}");
        for (found, expected) in found.iter().zip(expected) {
            assert!(found.starts_with(expected), "{found}");
        }
        let judged = Judged::new(&report);
        let json = serde_json::to_string(&judged).unwrap();
        for text in [json, text(&judged, &params, &[])] {
            let last = text.find("warning: w").unwrap();
            for r_value in ["rp_percent", "chi2", "Rwp"] {
                assert!(text.find(r_value).is_none_or(|at| at > last), "{text}");
            }
        }
    }
}
