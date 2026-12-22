mod input;

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand};
use hrpd_engine::{Anomalous, Cancel, Outcome, Phase, Radiation, State, Status};
use hrpd_project::{Method, Project};

use crate::input::{Error, Input};

#[derive(Parser)]
#[command(
    name = "hrpd",
    version,
    about = "Powder diffraction Rietveld and Le Bail refinement"
)]
struct Cli {
    #[command(subcommand)]
    command: Action,
}

#[derive(Subcommand)]
enum Action {
    /// List parameter names, values and states.
    Params { input: PathBuf },
    /// Export the calculated pattern at the input values without refining.
    Calc {
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        /// Also export the observed data and weights.
        #[arg(long)]
        data: Option<PathBuf>,
    },
    /// Rietveld refinement.
    Rietveld(Refine),
    /// Le Bail extraction.
    Lebail(Refine),
}

#[derive(Args)]
struct Refine {
    input: PathBuf,
    /// Export the calculated pattern of the last stage.
    #[arg(long)]
    calc: Option<PathBuf>,
    /// Export the observed data and weights used.
    #[arg(long)]
    data: Option<PathBuf>,
}

/// A converged fit that leaves more than this share of the peaks unexplained is a false minimum
/// or a wrong structure.
const UNEXPLAINED: f64 = 0.5;

fn open(path: &Path) -> Result<(Input, Project), Error> {
    let input = Input::read(path)?;
    let project = input.project(path.parent().unwrap_or_else(|| Path::new(".")))?;
    Ok((input, project))
}

fn write(path: &Path, header: &[&str], columns: &[&[f64]]) -> Result<(), Error> {
    std::fs::write(path, hrpd_io::table(header, columns))
        .map_err(|error| format!("{}: {error}", path.display()))?;
    Ok(())
}

fn write_data(path: &Path, project: &Project) -> Result<(), Error> {
    let snapshot = project.snapshot();
    let setup = &snapshot.setup;
    let sigma = setup.sigma().ok_or(hrpd_engine::EngineError::NoWeighting)?;
    let weight: Vec<f64> = sigma.iter().map(|s| 1.0 / (s * s)).collect();
    write(
        path,
        &["two_theta", "observed", "sigma", "weight"],
        &[
            &setup.data.two_theta,
            &setup.data.intensity,
            &sigma,
            &weight,
        ],
    )
}

fn write_calculated(
    path: &Path,
    project: &Project,
    calculated: &[f64],
    background: &[f64],
) -> Result<(), Error> {
    let snapshot = project.snapshot();
    let data = &snapshot.setup.data;
    let difference: Vec<f64> = data
        .intensity
        .iter()
        .zip(calculated)
        .map(|(o, c)| o - c)
        .collect();
    write(
        path,
        &[
            "two_theta",
            "observed",
            "calculated",
            "background",
            "difference",
        ],
        &[
            &data.two_theta,
            &data.intensity,
            calculated,
            background,
            &difference,
        ],
    )
}

fn parameters(project: &Project) {
    for (name, param) in &project.snapshot().params {
        let state = match &param.state {
            State::Fixed => "fixed".to_owned(),
            State::Free { min, max } => format!("free {min:?} {max:?}"),
            State::Tied(formula) => format!("= {formula}"),
        };
        println!("{name:<28} {:>16.8}  {state}", param.value);
    }
}

fn structure(phases: &[Phase]) {
    for phase in phases {
        let cell = phase.cell().map(|v| format!("{v:.6}")).join(" ");
        println!("phase {}: cell {cell}", phase.name);
        for site in phase.sites() {
            println!(
                "  {:<6} {:<3} x {:.6} y {:.6} z {:.6} occ {:.4} uiso {}",
                site.label,
                site.element,
                site.xyz[0],
                site.xyz[1],
                site.xyz[2],
                site.occupancy,
                site.u_iso
                    .map_or_else(|| "-".to_owned(), |u| format!("{u:.5}")),
            );
            if let Some(u) = site.u_aniso {
                let [u11, u22, u33, u23, u13, u12] = u.map(|u| format!("{u:.5}"));
                println!("         u11 {u11} u22 {u22} u33 {u33} u12 {u12} u13 {u13} u23 {u23}");
            }
        }
    }
}

fn report(outcome: &Outcome) {
    match &outcome.status {
        Status::Converged => println!("status: converged"),
        Status::NotConverged(reason) => println!("status: NOT CONVERGED ({reason})"),
        Status::Cancelled => println!("status: CANCELLED"),
    }
    println!("iterations: {}", outcome.iterations);
    for value in outcome.values.iter().filter(|v| v.at_bound) {
        println!("at bound: {}", value.name);
    }
    for (a, b) in &outcome.unresolved {
        println!("unresolved correlation: {a} / {b}");
    }
    for warning in &outcome.warnings {
        println!("warning: {warning}");
    }
    let f = &outcome.factors;
    println!(
        "Rp {:.3}%  Rwp {:.3}%  Rexp {:.3}%  chi2 {:.3}  unexplained {:.1}%  ({} points, {} free)",
        100.0 * f.rp,
        100.0 * f.rwp,
        100.0 * f.rexp,
        f.chi2,
        100.0 * f.unexplained,
        f.points,
        f.free
    );
    for value in &outcome.values {
        let esd = value
            .esd
            .map_or_else(|| "-".to_owned(), |e| format!("{e:.3e}"));
        println!("{:<28} {:>16.8}  esd {esd}", value.name, value.value);
    }
    for fraction in &outcome.fractions {
        let esd = (fraction.esd).map_or_else(|| "-".to_owned(), |e| format!("{:.3}", 100.0 * e));
        let factor = (fraction.microabsorption)
            .map_or_else(String::new, |f| format!("  Brindley factor {f:.3}"));
        println!(
            "weight fraction {:<16} {:>7.3}%  esd {esd}{factor}",
            fraction.phase,
            100.0 * fraction.value
        );
    }
}

fn note_missing_anomalous(project: &Project) {
    let snapshot = project.snapshot();
    if snapshot.setup.radiation == Radiation::Neutron {
        return;
    }
    for phase in &snapshot.setup.phases {
        if phase.anomalous == Anomalous::default() {
            println!(
                "note: {} is calculated without f′ and f″; anomalous = \"table\" in its [[phase]] adds them",
                phase.name
            );
        }
    }
}

fn refine(method: Method, args: &Refine) -> Result<ExitCode, Error> {
    let (input, mut project) = open(&args.input)?;
    if method == Method::Rietveld {
        note_missing_anomalous(&project);
    }
    let cancel = Cancel::default();
    let stages = input.stages.len().max(1);
    for stage in 0..stages {
        if let Some(free) = input.stages.get(stage) {
            input.free_stage(&mut project, free)?;
        }
        let outcome = project.refine(method, &cancel)?;
        println!("== stage {} of {stages}", stage + 1);
        report(&outcome);
        let converged = outcome.status == Status::Converged;
        if converged && stage + 1 < stages {
            continue;
        }
        structure(&outcome.phases);
        if let Some(path) = &args.data {
            write_data(path, &project)?;
        }
        if let Some(path) = &args.calc {
            write_calculated(path, &project, &outcome.calculated, &outcome.background)?;
        }
        if !converged {
            println!("the project keeps the values from before this stage");
            return Ok(ExitCode::from(2));
        }
        if outcome.factors.unexplained > UNEXPLAINED {
            println!(
                "NOT A SOLUTION: {:.0}% of the peak misfit is left; check the starting cell, zero and structure",
                100.0 * outcome.factors.unexplained
            );
            return Ok(ExitCode::from(2));
        }
    }
    Ok(ExitCode::SUCCESS)
}

fn run(action: &Action) -> Result<ExitCode, Error> {
    match action {
        Action::Params { input } => parameters(&open(input)?.1),
        Action::Calc { input, out, data } => {
            let project = open(input)?.1;
            note_missing_anomalous(&project);
            let calculation = project.calculate()?;
            for warning in &calculation.warnings {
                println!("warning: {warning}");
            }
            write_calculated(
                out,
                &project,
                &calculation.calculated,
                &calculation.background,
            )?;
            if let Some(path) = data {
                write_data(path, &project)?;
            }
        }
        Action::Rietveld(args) => return refine(Method::Rietveld, args),
        Action::Lebail(args) => return refine(Method::LeBail, args),
    }
    Ok(ExitCode::SUCCESS)
}

fn main() -> ExitCode {
    run(&Cli::parse().command).unwrap_or_else(|error| {
        eprintln!("error: {error}");
        ExitCode::FAILURE
    })
}
