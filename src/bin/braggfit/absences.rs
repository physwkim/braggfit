//! The space groups that go with the intensities of a fit without a structure.

use std::path::PathBuf;

use braggfit::cli::input::Error;
use braggfit::cli::{open, print};
use braggfit::mcp::absences::{GroupsFromReflections, from_reflections, text};
use braggfit::mcp::groups::System;
use braggfit::project::is_project;

#[derive(clap::Args)]
pub struct Absences {
    /// A project with a Le Bail or Pawley fit, or an .hkl file of FullProf from profile matching
    input: PathBuf,
    /// Not needed when there is only one
    #[arg(long)]
    pattern: Option<String>,
    /// Not needed when there is only one
    #[arg(long)]
    phase: Option<String>,
    /// triclinic, monoclinic, orthorhombic, tetragonal, trigonal, hexagonal or cubic [default: that
    /// of the phase]
    #[arg(long, value_parser = crate::groups::system)]
    system: Option<System>,
    /// Only primitive lattices
    #[arg(long)]
    primitive: bool,
    /// The first place that is used
    #[arg(long)]
    from: Option<f64>,
    /// The last place that is used
    #[arg(long)]
    to: Option<f64>,
    /// Reflections nearer than so many widths count as one [default: 1]
    #[arg(long)]
    apart: Option<f64>,
    /// What is seen, in percent of the strongest [default: 1]
    #[arg(long)]
    seen: Option<f64>,
    /// And above so many σ [default: 3]
    #[arg(long)]
    sigmas: Option<f64>,
}

pub fn run(args: &Absences) -> Result<(), Error> {
    let project = is_project(&args.input);
    let asked = GroupsFromReflections {
        path: (!project).then(|| args.input.clone()),
        pattern: args.pattern.clone(),
        phase: args.phase.clone(),
        system: args.system.map(Into::into),
        primitive: args.primitive,
        from: args.from,
        to: args.to,
        apart: args.apart,
        seen: args.seen,
        sigmas: args.sigmas,
        most: None,
    };
    let found = from_reflections(&asked, || {
        open(&args.input)
            .map(|own| own.1)
            .map_err(|error| error.to_string())
    })?;
    print!("{}", text(&found));
    Ok(())
}
