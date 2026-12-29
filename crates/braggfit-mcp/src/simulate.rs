//! Simulated data as files.

use std::fmt::Write as _;

use braggfit_engine::Member;
use braggfit_io::{Intensities, Pattern};
use braggfit_project::axis::Axis;
use braggfit_project::{Command, CrystalSimulation, FieldAt, Project, Reply, Simulation, Steps};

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
        let table = braggfit_io::table(
            &[self.axis.column(), "observed", "sigma"],
            &[two_theta, intensity, sigma],
        );
        format!("# {}\n{table}", self.title())
    }
}

/// The reflections of a crystal, as a list that [`braggfit_io::IntensityFormat::Columns`] reads.
pub struct SimulatedCrystal {
    pub revision: u64,
    pub pattern: String,
    pub list: Intensities,
    asked: CrystalSimulation,
}

/// Of `pattern`, which may be left out when there is only one.
pub fn simulated_crystal(
    project: &Project,
    revision: Option<u64>,
    pattern: Option<&str>,
    asked: CrystalSimulation,
) -> Result<SimulatedCrystal, String> {
    let snapshot = shown(project, revision)?;
    let member = one(
        snapshot.experiment.patterns.clone(),
        pattern,
        "pattern",
        |own: &Member| &own.name,
    )?;
    let request = Command::SimulateCrystal {
        revision: Some(snapshot.revision),
        pattern: member.name.clone(),
        simulation: asked.clone(),
    };
    let Reply::SimulatedCrystal { snapshot, list } = project.execute(request).map_err(words)?
    else {
        unreachable!("the reply to this request");
    };
    Ok(SimulatedCrystal {
        revision: snapshot.revision,
        pattern: member.name,
        list,
        asked,
    })
}

impl SimulatedCrystal {
    /// What makes the same list again.
    pub fn title(&self) -> String {
        let CrystalSimulation {
            phase,
            from,
            to,
            wavelength: _,
            counts,
            seed,
            polarized,
        } = &self.asked;
        let of = phase.as_deref().unwrap_or(&self.pattern);
        let what = match polarized {
            Some(_) => "flipping ratios",
            None => "F²",
        };
        let mut text = format!("simulated {what} of a crystal of {of}, 2θ from {from}° to {to}°");
        match counts {
            Some(counts) => {
                let _ = write!(text, ", seed {seed}, {counts} counts of the strongest");
            }
            None => text.push_str(", without noise"),
        }
        if let Some(own) = polarized {
            let ([a, b, c], what) = match own.field {
                FieldAt::Along(field) => (field, "field along"),
                FieldAt::Orientation(matrix) => (matrix[2], "field along the vertical,"),
            };
            let (polarization, flipper) = (own.polarization, own.flipper);
            let _ = write!(
                text,
                "\n{what} {a} {b} {c}, polarization {polarization}, flipper {flipper}"
            );
        }
        text
    }

    pub fn text(&self) -> Result<String, String> {
        self.list
            .to_columns(&self.title())
            .map_err(|error| error.to_string())
    }
}
