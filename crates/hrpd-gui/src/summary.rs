//! The line that stays in sight: what is wrong first, then how well it fits.

use hrpd_mcp::view::Judged;
use hrpd_project::JobStatus;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Summary {
    pub problem: Option<String>,
    /// Of a refinement without problems.
    pub good: Option<&'static str>,
    pub values: Option<String>,
}

pub fn summary(judged: Option<&Result<Judged, String>>) -> Summary {
    let judged = match judged {
        None => return Summary::default(),
        Some(Err(reason)) => {
            return Summary {
                problem: Some(reason.clone()),
                ..Summary::default()
            };
        }
        Some(Ok(judged)) => judged,
    };
    let problem = judged
        .problems
        .first()
        .map(|first| match judged.problems.len() {
            1 => first.clone(),
            count => format!("{first} (and {} more)", count - 1),
        });
    let factors = &judged.factors;
    Summary {
        good: problem.is_none().then_some("converged"),
        problem,
        values: Some(format!(
            "Rwp {:.2} %, χ² {:.2}",
            factors.rwp_percent, factors.chi2
        )),
    }
}

pub fn progress(job: &JobStatus) -> String {
    if job.run_count > 0 && !job.runs.is_empty() {
        return format!("{} of {} runs done", job.runs.len(), job.run_count);
    }
    let mut text = match job.file_count {
        0 => String::new(),
        count => format!("file {} of {count}, ", (job.files.len() + 1).min(count)),
    };
    text += &match job.step {
        None => "starting".to_owned(),
        Some(step) => format!("iteration {}, χ² {:.3}", step.iteration, step.chi2),
    };
    text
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

    #[test]
    fn a_failure_is_the_problem_and_has_no_values() {
        assert_eq!(summary(None), Summary::default());
        let failed = summary(Some(&Err("it failed".into())));
        assert_eq!(failed.problem.as_deref(), Some("it failed"));
        assert_eq!((failed.good, failed.values), (None, None));
    }
}
