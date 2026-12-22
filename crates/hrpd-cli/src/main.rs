mod input;

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand};
use hrpd_engine::{
    Anomalous, Cancel, Experiment, Fraction, Outcome, Phase, RFactors, Radiation, State, Status,
};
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

/// Where one pattern goes: of several, `out.csv` becomes `out-<pattern>.csv`.
fn place(path: &Path, experiment: &Experiment, name: &str) -> PathBuf {
    if experiment.patterns.len() == 1 {
        return path.to_owned();
    }
    let stem = path.file_stem().unwrap_or_default().to_string_lossy();
    let end = (path.extension()).map_or_else(String::new, |e| format!(".{}", e.to_string_lossy()));
    path.with_file_name(format!("{stem}-{name}{end}"))
}

fn write_data(path: &Path, experiment: &Experiment) -> Result<(), Error> {
    for member in &experiment.patterns {
        let setup = &member.setup;
        let sigma = setup.sigma().ok_or(hrpd_engine::EngineError::NoWeighting)?;
        let weight: Vec<f64> = sigma.iter().map(|s| 1.0 / (s * s)).collect();
        write(
            &place(path, experiment, &member.name),
            &["two_theta", "observed", "sigma", "weight"],
            &[
                &setup.data.two_theta,
                &setup.data.intensity,
                &sigma,
                &weight,
            ],
        )?;
    }
    Ok(())
}

/// Calculated pattern and background of every pattern.
fn write_calculated<'a>(
    path: &Path,
    experiment: &Experiment,
    curves: impl Iterator<Item = (&'a [f64], &'a [f64])>,
) -> Result<(), Error> {
    for (member, (calculated, background)) in experiment.patterns.iter().zip(curves) {
        let data = &member.setup.data;
        let difference: Vec<f64> = (data.intensity.iter().zip(calculated))
            .map(|(o, c)| o - c)
            .collect();
        write(
            &place(path, experiment, &member.name),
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
        )?;
    }
    Ok(())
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

/// Once for the patterns that agree on them.
fn structures(outcome: &Outcome) {
    let shown = |phase: &Phase| {
        (
            phase.name.clone(),
            format!("{:?}{:?}", phase.cell(), phase.sites()),
        )
    };
    let first: Vec<_> = outcome.patterns[0].phases.iter().map(shown).collect();
    structure(&outcome.patterns[0].phases);
    for pattern in &outcome.patterns[1..] {
        let own: Vec<Phase> = (pattern.phases.iter())
            .filter(|phase| !first.contains(&shown(phase)))
            .cloned()
            .collect();
        if !own.is_empty() {
            println!("pattern {}:", pattern.name);
            structure(&own);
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
    factors(&outcome.factors);
    if outcome.patterns.len() > 1 {
        for pattern in &outcome.patterns {
            print!("pattern {}: ", pattern.name);
            factors(&pattern.factors);
        }
    }
    for value in &outcome.values {
        let esd = value
            .esd
            .map_or_else(|| "-".to_owned(), |e| format!("{e:.3e}"));
        println!("{:<28} {:>16.8}  esd {esd}", value.name, value.value);
    }
    for pattern in &outcome.patterns {
        if outcome.patterns.len() > 1 && !pattern.fractions.is_empty() {
            println!("pattern {}:", pattern.name);
        }
        fractions(&pattern.fractions);
    }
}

fn factors(f: &RFactors) {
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
}

fn fractions(fractions: &[Fraction]) {
    for fraction in fractions {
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
    let mut noted = Vec::new();
    for setup in snapshot.experiment.patterns.iter().map(|m| &m.setup) {
        if setup.radiation == Radiation::Neutron {
            continue;
        }
        for phase in &setup.phases {
            if phase.anomalous == Anomalous::default() && !noted.contains(&&phase.name) {
                println!(
                    "note: {} is calculated without f′ and f″; anomalous = \"table\" in its [[phase]] adds them",
                    phase.name
                );
                noted.push(&phase.name);
            }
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
        structures(&outcome);
        if let Some(path) = &args.data {
            write_data(path, &project.snapshot().experiment)?;
        }
        if let Some(path) = &args.calc {
            let curves = outcome
                .patterns
                .iter()
                .map(|p| (&*p.calculated, &*p.background));
            write_calculated(path, &project.snapshot().experiment, curves)?;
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
            let calculated = project.calculate()?;
            for warning in calculated.iter().flat_map(|c| &c.warnings) {
                println!("warning: {warning}");
            }
            let curves = calculated.iter().map(|c| (&*c.calculated, &*c.background));
            write_calculated(out, &project.snapshot().experiment, curves)?;
            if let Some(path) = data {
                write_data(path, &project.snapshot().experiment)?;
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
