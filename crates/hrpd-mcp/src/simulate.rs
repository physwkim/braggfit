//! Simulated data as a file.

use std::fmt::Write as _;

use hrpd_engine::Member;
use hrpd_io::Pattern;
use hrpd_project::axis::Axis;
use hrpd_project::{Command, Project, Reply, Simulation, Steps};

use crate::view::{one, shown, words};

pub struct Simulated {
    pub revision: u64,
    pub pattern: String,
    pub data: Pattern,
    axis: Axis,
    asked: Simulation,
}

/// Of `pattern`, which may be left out when there is only one.
pub fn simulated(
    project: &Project,
    revision: Option<u64>,
    pattern: Option<&str>,
    asked: Simulation,
) -> Result<Simulated, String> {
    let snapshot = shown(project, revision)?;
    let member = one(
        snapshot.experiment.patterns.clone(),
        pattern,
        "pattern",
        |own: &Member| &own.name,
    )?;
    let request = Command::Simulate {
        revision: Some(snapshot.revision),
        pattern: member.name.clone(),
        simulation: asked,
    };
    let Reply::Simulated { snapshot, data } = project.execute(request).map_err(words)? else {
        unreachable!("the reply to this request");
    };
    Ok(Simulated {
        revision: snapshot.revision,
        pattern: member.name,
        data,
        axis: Axis::of(&member.setup),
        asked,
    })
}

impl Simulated {
    /// What makes the same data again.
    pub fn title(&self) -> String {
        let Simulation {
            seed,
            counts,
            steps,
        } = &self.asked;
        let mut text = format!("simulated data of {}, seed {seed}", self.pattern);
        if let Some(counts) = counts {
            let _ = write!(text, ", {counts} counts at the highest point");
        }
        if let Some(Steps { from, to, step }) = steps {
            let _ = write!(text, ", from {from} to {to} in steps of {step}");
        }
        text
    }

    pub fn text(&self) -> String {
        let Pattern {
            two_theta,
            intensity,
            sigma,
        } = &self.data;
        let sigma = sigma.as_deref().expect("counts have a σ");
        let table = hrpd_io::table(
            &[self.axis.column(), "observed", "sigma"],
            &[two_theta, intensity, sigma],
        );
        format!("# {}\n{table}", self.title())
    }
}
