//! `hrpd axes`.

use std::path::PathBuf;

use hrpd_cli::input::Error;
use hrpd_cli::{open, println};
use hrpd_crystal::input;
use hrpd_project::{ChangeAxes, Command, structures};

#[derive(clap::Args)]
pub struct Args {
    /// Input or project
    input: PathBuf,
    phase: String,
    /// The new axes in the old ones, by rows: "1 0 1; 0 1 0; -1 0 0", as `hrpd cell` prints them
    #[arg(value_parser = input::matrix, allow_hyphen_values = true)]
    axes: [[f64; 3]; 3],
    /// The new origin in the old axes: "0 0 0.25"
    #[arg(long, value_parser = input::vector, allow_hyphen_values = true)]
    origin: Option<[f64; 3]>,
    /// The project file to write
    #[arg(long)]
    save: PathBuf,
}

pub fn run(args: &Args) -> Result<(), Error> {
    let (_, project) = open(&args.input)?;
    project.execute(Command::ChangeAxes(Box::new(ChangeAxes {
        phase: args.phase.clone(),
        axes: args.axes,
        origin: args.origin.unwrap_or_default(),
    })))?;
    let snapshot = project.snapshot();
    for (pattern, phases) in structures(&snapshot)? {
        for phase in phases.iter().filter(|phase| phase.name == args.phase) {
            let [a, b, c, alpha, beta, gamma] = hrpd_mcp::conventional::constants(&phase.cell());
            println!("{pattern}: a {a}  b {b}  c {c} Å  α {alpha}  β {beta}  γ {gamma} °");
        }
    }
    for note in snapshot.notes() {
        println!("note: {note}");
    }
    let path = args.save.clone();
    project.execute(Command::Save { path })?;
    Ok(())
}
