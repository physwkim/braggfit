//! The line that stays in sight: what is wrong first, then how well it fits.

use egui::Color32;
use hrpd_engine::Status;
use hrpd_mcp::view::{Grade, Judged, counted};
use hrpd_project::{End, JobStatus, Kind};

use crate::plot::Colors;

/// What stands behind the verdict, for whoever points at Chi2.
pub const ABOUT_CHI2: &str = "Chi2 is (Rwp / Rexp)². With many counts Rexp is very small, so that a \
    small defect of the model makes Chi2 large: a large Chi2 alone does not say that the model is \
    wrong. Look at the difference curve and at Worst regions in Result.";

/// Red is for a result that is not one; that a calculation came to an end is no praise.
pub fn color(kind: Grade, colors: &Colors) -> Color32 {
    match kind {
        Grade::NotConverged | Grade::NotASolution => colors.critical,
        Grade::Problems => colors.warning,
        Grade::AboveNoise | Grade::BelowNoise => colors.notice,
        Grade::Converged | Grade::Cancelled => colors.ink,
    }
}

/// Whether the refinement that is judged was stopped by someone, which is no fault of the model.
pub fn cancelled(judged: &Judged, refinement: Option<&JobStatus>) -> bool {
    let own = refinement.filter(|job| rejected(judged) && judged.job == Some(job.id));
    let end = own.and_then(|job| job.end.as_ref());
    matches!(end, Some(End::Refined { outcome, .. }) if outcome.status == Status::Cancelled)
}

pub const CANCELLED: &str = "Cancelled — result not applied";

/// How many problems there are, where the verdict does not say it.
pub fn count(judged: &Judged) -> Option<String> {
    let count = judged.problems.len();
    let said = judged.verdict.kind == Grade::Problems;
    (count > 0 && !said).then(|| format!("⚠ {}", counted(count, "problem")))
}

/// Whether the numbers are of a refinement whose values were not kept, so that they say nothing of
/// the present model.
pub fn rejected(judged: &Judged) -> bool {
    judged.revision.is_none() && judged.file.is_none()
}

/// Rwp, and Chi2 where the verdict does not say it.
pub fn values(judged: &Judged) -> (String, Option<String>) {
    let factors = &judged.factors;
    let chi2 = match judged.verdict.kind {
        Grade::AboveNoise | Grade::BelowNoise => None,
        _ if judged.relative_weights => Some("Chi2 n/a (relative weights)".into()),
        _ => Some(format!("Chi2 {:.2}", factors.chi2)),
    };
    (format!("Rwp {:.2} %", factors.rwp_percent), chi2)
}

pub fn progress(job: &JobStatus) -> String {
    let what = match job.kind {
        Kind::Refinement | Kind::Sequence => "Refining…",
        Kind::Search => "Searching…",
        Kind::Index => "Looking for the cell…",
        Kind::Waves => "Looking for the propagation vector…",
        Kind::Compare => "Comparing the cells…",
        Kind::Survey => "Looking at the structures…",
    };
    if !job.runs.is_empty() {
        return format!("{what} ({} of {} runs done)", job.runs.len(), job.run_count);
    }
    let mut parts = Vec::new();
    if job.file_count > 0 {
        let at = (job.files.len() + 1).min(job.file_count);
        parts.push(format!("file {at} of {}", job.file_count));
    }
    if job.survey_count > 0 {
        let at = (job.surveyed.len() + 1).min(job.survey_count);
        parts.push(format!("file {at} of {}", job.survey_count));
    }
    if let Some(step) = job.step {
        parts.push(format!("iteration {}", step.iteration));
    }
    match parts.is_empty() {
        true => what.into(),
        false => format!("{what} ({})", parts.join(", ")),
    }
}

/// Names of a step of the input file, as short as they can be told apart.
pub fn stage<T>(states: &[(String, T)]) -> String {
    let names: Vec<&str> = states.iter().map(|(name, _)| name.as_str()).collect();
    match names.len() {
        0 => "nothing new".into(),
        1..=3 => names.join(", "),
        count => format!("{}, … ({count} parameters)", names[..2].join(", ")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_step_is_named_by_what_it_frees() {
        let step = |names: &[&str]| {
            let states: Vec<_> = names.iter().map(|name| ((*name).to_owned(), ())).collect();
            stage(&states)
        };
        assert_eq!(step(&[]), "nothing new");
        assert_eq!(step(&["a", "b", "c"]), "a, b, c");
        assert_eq!(step(&["a", "b", "c", "d"]), "a, b, … (4 parameters)");
    }
}
