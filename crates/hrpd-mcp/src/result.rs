use std::fmt::Write as _;

use hrpd_engine::{Covariance, Params, Phase, RFactors, State, Status};
use hrpd_project::{Method, PatternReport, Report, UNEXPLAINED};
use serde::Serialize;

use crate::cif::with_esd;
use crate::curves::Region;
use crate::moments;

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
            weight_fractions: fractions.collect(),
        }
    }
}

#[derive(Debug, Serialize)]
pub struct Refined {
    pub name: String,
    pub value: f64,
    pub esd: Option<f64>,
}

/// Displacement parameters below zero, which no atom can have.
fn negative(params: &Params) -> impl Iterator<Item = String> {
    params.iter().filter_map(|(name, param)| {
        let (_, last) = name.rsplit_once('/')?;
        let diagonal = matches!(last, "uiso" | "u11" | "u22" | "u33");
        (diagonal && param.value < 0.0)
            .then(|| format!("negative displacement: {name} = {}", number(param.value)))
    })
}

/// For people: seven significant digits at most.
pub fn number(value: f64) -> String {
    if value == 0.0 || !value.is_finite() {
        return value.to_string();
    }
    let rounded: f64 = format!("{value:.6e}").parse().unwrap_or(value);
    match rounded.abs() {
        1e-4..1e9 => rounded.to_string(),
        _ => format!("{rounded:e}"),
    }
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
pub fn problems(report: &Report, params: &Params) -> Vec<String> {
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
        found.push(format!(
            "at its bound: {} = {}",
            value.name,
            number(value.value)
        ));
    }
    found.extend(negative(params));
    for (a, b) in &report.unresolved {
        found.push(format!(
            "large correlation, not told apart by the data: {a} and {b}"
        ));
    }
    found.extend(report.warnings.iter().map(|w| format!("warning: {w}")));
    found
}

impl Judged {
    /// Beside [`problems`], those of the moments, for which the phases have to stand where the
    /// refinement put them.
    pub fn check_moments(
        &mut self,
        phases: &[Phase],
        params: &Params,
        report: &Report,
        covariance: Option<&Covariance>,
    ) {
        match moments::problems(phases, params, &report.values, covariance) {
            Ok(found) => self.problems.extend(found),
            Err(reason) => (self.problems).push(format!("moments not checked: {reason}")),
        }
    }

    pub fn new(report: &Report, params: &Params) -> Self {
        let values = report.values.iter().map(|value| Refined {
            name: value.name.clone(),
            value: value.value,
            esd: value.esd,
        });
        Self {
            revision: None,
            job: None,
            note: None,
            converged: report.status == Status::Converged,
            problems: problems(report, params),
            method: None,
            iterations: report.iterations,
            factors: report.factors.into(),
            patterns: report.patterns.iter().map(PatternResult::from).collect(),
            values: values.collect(),
            worst_regions: Vec::new(),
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
        text += "\nWorst regions (2theta)\n";
    }
    for region in &judged.worst_regions {
        let _ = writeln!(
            text,
            "{}: {} to {}: {:.1}% of the misfit, worst {:+.1} sigma",
            region.pattern,
            region.from,
            region.to,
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
        let params: Params = [
            ("g/A/uiso", -0.1 - 1e-15),
            ("g/A/u22", -0.2),
            ("g/A/u12", -0.3),
            ("g/B/uiso", 0.0),
        ]
        .map(|(name, value)| (name.to_owned(), param(value)))
        .into();
        let expected = [
            "not converged: stopped at the iteration limit after 7",
            "not a solution: 60%",
            "at its bound: g/scale",
            "negative displacement: g/A/u22 = -0.2",
            "negative displacement: g/A/uiso = -0.1",
            "large correlation",
            "warning: w",
        ];
        let found = problems(&report, &params);
        assert_eq!(found.len(), expected.len(), "{found:?}");
        for (found, expected) in found.iter().zip(expected) {
            assert!(found.starts_with(expected), "{found}");
        }
        let judged = Judged::new(&report, &params);
        let json = serde_json::to_string(&judged).unwrap();
        for text in [json, text(&judged, &params, &[])] {
            let last = text.find("warning: w").unwrap();
            for r_value in ["rp_percent", "chi2", "Rwp"] {
                assert!(text.find(r_value).is_none_or(|at| at > last), "{text}");
            }
        }
    }
}
