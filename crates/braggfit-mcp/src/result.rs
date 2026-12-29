use std::fmt::Write as _;

use braggfit_engine::{
    Experiment, IntensityList, Kind, Observed, Params, ProfileR, RFactors, SerialCorrelation,
    State, Statistics, Status, Weighting, effective_reflections,
};
use braggfit_project::groups::{ParameterCounts, parameter_counts};
use braggfit_project::{Method, PatternReport, Report, UNEXPLAINED};
use serde::Serialize;

use crate::curves::{Curves, Region, offenders, worst_regions};
use braggfit_project::axis::Axis;
use braggfit_project::beside::Target;
use braggfit_project::net::NetMoment;
use braggfit_project::notes::sorted;
pub use braggfit_project::numbers::number;
use braggfit_project::numbers::with_esd;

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
    /// Those of `problems` that say what makes most of the chi2 of a pattern.
    #[serde(skip)]
    pub carriers: Vec<String>,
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
    pub parameters: ParameterCounts,
    pub patterns: Vec<PatternResult>,
    /// Of the magnetic phases with moments of the period of the lattice.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub net_moments: Vec<NetMoment>,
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
    Cancelled,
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
        let (kind, text) = if report.status == Status::Cancelled {
            (Grade::Cancelled, "Cancelled — result not applied".into())
        } else if let Some(reason) = not_converged(report) {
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
        if !matches!(
            self.kind,
            Grade::Cancelled | Grade::NotConverged | Grade::NotASolution
        ) {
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
            || IntensityList::of(setup).is_some_and(|list| !list.weights.is_empty())
            || match setup.weighting {
                Some(Weighting::Unit) => setup.data.sigma.is_none(),
                Some(Weighting::Shelx { .. } | Weighting::Chi2) => true,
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
    /// Of a list of intensities that has nuclear and magnetic ones.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub kinds: Vec<KindR>,
    /// Not of a list of intensities.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub statistics: Option<PatternStatistics>,
}

/// The observations of a list that are nuclear, magnetic or both; `None` where nothing was observed.
#[derive(Debug, Serialize)]
pub struct KindR {
    pub kind: &'static str,
    pub observations: usize,
    pub r_of_f2_percent: Option<f64>,
    pub wr_of_f2_percent: Option<f64>,
    pub r_of_f_percent: Option<f64>,
}

/// `None` where nothing was observed.
#[derive(Debug, Serialize)]
pub struct BraggR {
    pub phase: String,
    pub percent: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub r_of_f_percent: Option<f64>,
    /// Of the nuclear reflections alone, where there are magnetic ones too.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nuclear_percent: Option<f64>,
    /// Of the magnetic reflections alone.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub magnetic_percent: Option<f64>,
    /// Of the magnetic reflections at whose place the phase has no nuclear one, if others have one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub purely_magnetic_percent: Option<f64>,
    /// Of the observed intensity of the pattern.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub share_percent: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct Profile {
    pub rp_percent: f64,
    pub rwp_percent: f64,
    pub rexp_percent: f64,
    pub points: usize,
}

impl From<ProfileR> for Profile {
    fn from(own: ProfileR) -> Self {
        Self {
            rp_percent: 100.0 * own.rp,
            rwp_percent: 100.0 * own.rwp,
            rexp_percent: 100.0 * own.rexp,
            points: own.points,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct DurbinWatson {
    pub d: f64,
    /// What noise alone gives: below it neighbouring residuals follow each other, above it they
    /// alternate.
    pub range: [f64; 2],
    /// `None` where d tells nothing.
    pub serial_correlation: Option<SerialCorrelation>,
    pub meaning: &'static str,
}

impl DurbinWatson {
    fn of(own: &Statistics) -> Option<Self> {
        let ((d, _), range) = own.durbin_watson.zip(own.durbin_watson_range)?;
        let serial_correlation = own.serial_correlation();
        Some(Self {
            d,
            range,
            serial_correlation,
            meaning: match serial_correlation {
                Some(SerialCorrelation::Positive) => "neighbouring residuals follow each other",
                Some(SerialCorrelation::None) => "neighbouring residuals are independent",
                Some(SerialCorrelation::Negative) => "neighbouring residuals alternate",
                None => "d tells nothing here, with so few points for the free parameters",
            },
        })
    }
}

/// What the pattern is worth where reflections within `reach_fwhm` widths count as one.
#[derive(Debug, Serialize)]
pub struct Effective {
    pub reach_fwhm: f64,
    pub reflections: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub per_intensity_parameter: Option<f64>,
    /// Each phase as if it were alone.
    pub phases: Vec<(String, f64)>,
}

/// Beyond the R values; without those that the data do not allow.
#[derive(Debug, Serialize)]
pub struct PatternStatistics {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub without_background: Option<Profile>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub at_reflections: Option<Profile>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub at_reflections_without_background: Option<Profile>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rp_of_noise_percent: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub durbin_watson: Option<DurbinWatson>,
    /// Of the counts, with the two criteria that add a price for every refined parameter.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub deviance: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub akaike: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub schwarz: Option<f64>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub effective_reflections: Vec<Effective>,
}

impl PatternStatistics {
    fn new(curves: &Curves, counts: bool, free: usize) -> Option<Self> {
        let sigma = curves.weighted_by.as_ref()?;
        let counted = curves.sigma.as_deref().filter(|_| counts);
        let y = [&*curves.observed, &*curves.calculated, &*curves.background];
        let own = Statistics::new(y, sigma, counted, free);
        Some(Self {
            without_background: own.without_background.map(Profile::from),
            at_reflections: own.at_reflections.map(Profile::from),
            at_reflections_without_background: (own.at_reflections_without_background)
                .map(Profile::from),
            rp_of_noise_percent: own.expected_rp.map(|rp| 100.0 * rp),
            durbin_watson: DurbinWatson::of(&own),
            deviance: own.deviance,
            akaike: own.akaike,
            schwarz: own.schwarz,
            effective_reflections: Vec::new(),
        })
    }

    /// Name and value of each, in the words of every front end.
    #[must_use]
    pub fn lines(&self) -> Vec<(String, String)> {
        let mut lines = Vec::new();
        let mut line = |name: &str, value: String| lines.push((name.to_owned(), value));
        for (name, own) in [
            ("without background", &self.without_background),
            ("at reflections", &self.at_reflections),
            (
                "at reflections, without background",
                &self.at_reflections_without_background,
            ),
        ] {
            if let Some(own) = own {
                let text = format!(
                    "Rp {:.2}%  Rwp {:.2}%  Rexp {:.2}%  ({} points)",
                    own.rp_percent, own.rwp_percent, own.rexp_percent, own.points
                );
                line(name, text);
            }
        }
        if let Some(rp) = self.rp_of_noise_percent {
            line("Rp of noise alone", format!("{rp:.2}%"));
        }
        if let Some(own) = &self.durbin_watson {
            let [low, high] = own.range;
            let text = format!("{:.3}, noise {low:.3} to {high:.3}: {}", own.d, own.meaning);
            line("Durbin-Watson d", text);
        }
        for (name, value) in [
            ("deviance", self.deviance),
            ("Akaike criterion", self.akaike),
            ("Schwarz criterion", self.schwarz),
        ] {
            if let Some(value) = value {
                line(name, format!("{value:.1}"));
            }
        }
        for own in &self.effective_reflections {
            let mut text = format!("{:.1}", own.reflections);
            if let Some(ratio) = own.per_intensity_parameter {
                let _ = write!(text, ", {ratio:.1} per intensity parameter");
            }
            if own.phases.len() > 1 {
                let each = own.phases.iter();
                let each: Vec<_> = each.map(|(name, n)| format!("{name} {n:.1}")).collect();
                let _ = write!(text, " (alone: {})", each.join(", "));
            }
            line(
                &format!("effective reflections, {} FWHM", own.reach_fwhm),
                text,
            );
        }
        lines
    }
}

#[derive(Debug, Serialize)]
pub struct Fraction {
    pub phase: String,
    pub percent: f64,
    pub esd: Option<f64>,
}

impl PatternResult {
    /// The lines of a text on it, below its R values.
    #[must_use]
    pub fn more(&self) -> Vec<String> {
        let phases = self.bragg_r.iter().filter_map(|own| {
            let mut line = format!("Bragg R of {} {:.3}%", own.phase, own.percent?);
            for (name, value) in [
                ("R(F)", own.r_of_f_percent),
                ("nuclear R", own.nuclear_percent),
                ("magnetic R", own.magnetic_percent),
                ("purely magnetic R", own.purely_magnetic_percent),
                ("share of the intensity", own.share_percent),
            ] {
                if let Some(value) = value {
                    let _ = write!(line, "  {name} {value:.3}%");
                }
            }
            Some(line)
        });
        let kinds = self.kinds.iter().map(|own| {
            let mut line = format!("{} {} reflections:", own.observations, own.kind);
            for (name, value) in [
                ("R(F²)", own.r_of_f2_percent),
                ("wR(F²)", own.wr_of_f2_percent),
                ("R(F)", own.r_of_f_percent),
            ] {
                if let Some(value) = value {
                    let _ = write!(line, "  {name} {value:.3}%");
                }
            }
            line
        });
        let statistics = self.statistics.iter().flat_map(PatternStatistics::lines);
        let statistics = statistics.map(|(name, value)| format!("{name}: {value}"));
        phases.chain(kinds).chain(statistics).collect()
    }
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
            kinds: Vec::new(),
            statistics: None,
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
        Status::Converged | Status::Cancelled => None,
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
            "{NO_SOLUTION}{:.0}% of the peak misfit is left; check the starting cell, the zero, \
             the widths and the structure",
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
        let names = report.values.iter().map(|value| &*value.name);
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
            carriers: Vec::new(),
            notes: sorted(&report.warnings, experiment).1,
            last_freed: Vec::new(),
            relative_weights,
            method: None,
            iterations: report.iterations,
            factors: report.factors.into(),
            parameters: parameter_counts(experiment, names),
            patterns: report.patterns.iter().map(PatternResult::from).collect(),
            net_moments: Vec::new(),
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
            let mut own = curves.iter().filter(|own| own.axis != Axis::Number);
            let own = own.find(|own| own.pattern == pattern.name);
            pattern.statistics = own.and_then(|own| {
                PatternStatistics::new(own, !self.relative_weights, pattern.factors.free)
            });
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
            self.carriers.push(one.text.clone());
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
                    if let Some(statistics) = &mut pattern.statistics {
                        let intensity = self.parameters.intensity as f64;
                        let reaches = [1.0, 0.5, 0.25].into_iter();
                        let reaches = reaches.filter(|_| !own.reflections.is_empty());
                        let effective = reaches.map(|reach| {
                            let (all, phases) = effective_reflections(&own.reflections, reach);
                            Effective {
                                reach_fwhm: reach,
                                reflections: all,
                                per_intensity_parameter: (intensity > 0.0)
                                    .then_some(all / intensity),
                                phases,
                            }
                        });
                        statistics.effective_reflections = effective.collect();
                    }
                    let percent = |part: Option<f64>| part.map(|part| 100.0 * part);
                    let kinds = own.kinds;
                    let own = own.phases.into_iter().map(|own| BraggR {
                        phase: own.phase,
                        percent: percent(own.bragg),
                        r_of_f_percent: percent(own.structure_factor),
                        nuclear_percent: percent(own.nuclear),
                        magnetic_percent: percent(own.magnetic),
                        purely_magnetic_percent: percent(own.purely_magnetic),
                        share_percent: percent(own.share),
                    });
                    pattern.bragg_r = own.collect();
                    let kinds = kinds.into_iter().map(|own| KindR {
                        kind: match own.kind {
                            Kind::Nuclear => "nuclear",
                            Kind::Magnetic => "magnetic",
                            Kind::Mixed => "mixed",
                        },
                        observations: own.observations,
                        r_of_f2_percent: percent(own.squares),
                        wr_of_f2_percent: percent(own.weighted),
                        r_of_f_percent: percent(own.amplitudes),
                    });
                    pattern.kinds = kinds.collect();
                }
            }
            Err(reason) => self.remark(&format!("no Bragg R: {reason}")),
        }
    }

    #[must_use]
    pub fn counts(&self) -> String {
        let ParameterCounts {
            global,
            profile,
            intensity,
        } = self.parameters;
        format!(
            "refined: {global} of the pattern, {profile} of peak places and widths, {intensity} of \
             intensities"
        )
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

/// The text report: the result, then `model`, then every parameter, then `history`.
pub fn text(judged: &Judged, model: &[String], params: &Params, history: &[String]) -> String {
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
    let _ = writeln!(text, "{}", judged.counts());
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
        for line in pattern.more() {
            let _ = writeln!(text, "{}: {line}", pattern.name);
        }
    }
    for net in &judged.net_moments {
        let _ = writeln!(text, "Net moment of {}: {}", net.phase, net.text());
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
    text += "\nModel\n";
    for line in model {
        let _ = writeln!(text, "{line}");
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
    use braggfit_engine::{Param, Value};

    use super::*;

    fn empty() -> Experiment {
        Experiment {
            patterns: Vec::new(),
            restraints: Vec::new(),
            restraints_by_chi2: false,
            bodies: Vec::new(),
        }
    }

    /// By hand of 402 points off by +1 and -1 in turn, two by two: 201 steps of 0 and 200 of 2, so
    /// that d is 800 / 402. With 2 free parameters noise gives 2 -+ 0.308 about 2 to 2.005; with
    /// 202, 2 - 0.435 to 4.01 + 0.435.
    #[test]
    fn the_range_of_noise_is_wider_above_where_many_parameters_are_free() {
        let y: Vec<f64> = (0..402)
            .map(|i| if i / 2 % 2 == 0 { 101.0 } else { 99.0 })
            .collect();
        let curves = Curves {
            pattern: "pattern".into(),
            axis: Axis::default(),
            two_theta: (0..402).map(f64::from).collect(),
            reflections: Vec::new(),
            ratios: false,
            observed: y.clone(),
            sigma: None,
            weighted_by: Some(vec![1.0; 402]),
            calculated: vec![100.0; 402],
            background: vec![10.0; 402],
        };
        let line = |free: usize| {
            let lines = PatternStatistics::new(&curves, true, free).unwrap().lines();
            let (_, text) = lines
                .into_iter()
                .find(|(name, _)| name == "Durbin-Watson d")
                .unwrap();
            text
        };
        let few = "1.990, noise 1.692 to 2.313: neighbouring residuals are independent";
        assert_eq!(line(2), few);
        let many = "1.990, noise 1.565 to 4.445: \
                    d tells nothing here, with so few points for the free parameters";
        assert_eq!(line(202), many);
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
        for text in [json, text(&judged, &[], &params, &[])] {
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
                Grade::Cancelled,
                "Cancelled — result not applied",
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
        let cancelled = report(Status::Cancelled, 1.0, 0.0, 0);
        let judged = Judged::new(&cancelled, &empty(), Vec::new());
        assert!(judged.problems.is_empty());
        let judged = Judged::new(&cancelled, &empty(), vec!["a moment".into()]);
        assert_eq!(judged.verdict.kind, Grade::Cancelled);
    }
}
