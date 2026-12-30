//! `braggfit survey`: bond valences of the structures of many files.

use std::path::PathBuf;
use std::process::ExitCode;

use braggfit::engine::Experiment;
use braggfit::mcp::{landscape, survey, valence};
use braggfit::project::{Command, End, Project, Reply};
use clap::Args;

use crate::Error;

#[derive(Args)]
pub struct Survey {
    /// CIFs; one that cannot be read does not stop the others
    #[arg(required = true)]
    files: Vec<PathBuf>,
    /// As for valences, for all files; the rest are looked for as by charges
    #[arg(
        long,
        default_value = "",
        hide_default_value = true,
        allow_hyphen_values = true
    )]
    charges: String,
    /// As for valences
    #[arg(long)]
    pair: Vec<String>,
    /// As for valences
    #[arg(long)]
    table: Option<PathBuf>,
    /// Make a map as valence-map does, too
    #[arg(long)]
    map: bool,
    /// The ion of the maps [default: the one in each structure that may move]
    #[arg(long, default_value = "", hide_default_value = true, requires = "map")]
    ion: String,
    /// As for valence-map
    #[arg(long, requires = "map")]
    well: Vec<String>,
    /// As for valence-map
    #[arg(long, requires = "map")]
    energy: bool,
    /// As for valence-map
    #[arg(long, default_value = "", hide_default_value = true, requires = "map")]
    radii: String,
    /// As for valence-map
    #[arg(long, requires = "map")]
    screening: Option<f64>,
    /// As for valence-map
    #[arg(long, requires = "map")]
    reach: Option<f64>,
    /// As for valence-map
    #[arg(long, requires = "map")]
    step: Option<f64>,
    /// As for valence-map
    #[arg(long, requires = "map")]
    above: Option<f64>,
    /// Write a table with commas instead
    #[arg(long)]
    out: Option<PathBuf>,
}

pub fn run(args: &Survey) -> Result<ExitCode, Error> {
    let asked = landscape::Asked {
        ion: args.ion.clone(),
        charges: valence::charges(&args.charges)?,
        pairs: args.pair.clone(),
        table: args.table.clone(),
        wells: args.well.clone(),
        energy: args.energy,
        radii: landscape::radii(&args.radii)?,
        screening: args.screening,
        reach: args.reach,
        step: args.step,
        above: args.above,
        ..landscape::Asked::default()
    };
    let wanted = survey::survey(args.files.clone(), &asked, args.map)?;
    let project = Project::new(Experiment {
        patterns: Vec::new(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })?;
    let Reply::Started(job) = project.execute(Command::Survey(Box::new(wanted)))? else {
        unreachable!("this request starts a job");
    };
    let mut seen = 0;
    let status = loop {
        let status = job.wait_beyond(seen);
        for row in &status.surveyed[seen..] {
            seen += 1;
            eprintln!("{seen} of {}: {}", status.survey_count, row.file.display());
        }
        if status.end.is_some() {
            break status;
        }
    };
    if let Some(End::Failed(reason)) = &status.end {
        return Err(reason.clone().into());
    }
    match &args.out {
        Some(path) => std::fs::write(path, survey::table(&status))?,
        None => print!("{}", survey::text(&status).unwrap_or_default()),
    }
    let read = status.surveyed.iter().any(|row| row.answer.is_ok());
    Ok(match read {
        true => ExitCode::SUCCESS,
        false => ExitCode::FAILURE,
    })
}
