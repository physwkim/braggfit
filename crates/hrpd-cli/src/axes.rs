//! `hrpd axes` and `hrpd lower`.

use std::path::{Path, PathBuf};

use hrpd_cli::input::Error;
use hrpd_cli::{open, println};
use hrpd_crystal::input;
use hrpd_engine::Phase;
use hrpd_mcp::conventional::{axes_for, constants};
use hrpd_project::{Command, LowerSymmetry, Project, structures};

#[derive(clap::Args)]
pub struct Args {
    /// Input or project
    input: PathBuf,
    phase: String,
    /// The new axes in the old ones, by rows: "1 0 1; 0 1 0; -1 0 0", as `hrpd cell` prints them.
    /// Or standard, for the standard setting of the space group in the tables
    #[arg(allow_hyphen_values = true)]
    axes: String,
    /// The new origin in the old axes: "0 0 0.25"
    #[arg(long, value_parser = input::vector, allow_hyphen_values = true)]
    origin: Option<[f64; 3]>,
    /// The project file to write
    #[arg(long)]
    save: PathBuf,
}

#[derive(clap::Args)]
pub struct Lower {
    /// Input or project
    input: PathBuf,
    phase: String,
    /// Operations that make the subgroup, "-x,y+1/2,-z; -x,-y,-z", as `hrpd magnetic-subgroups`
    /// prints them [default: the magnetic group of the phase]
    #[arg(allow_hyphen_values = true)]
    operations: Option<String>,
    /// The project file to write
    #[arg(long)]
    save: PathBuf,
}

pub fn run(args: &Args) -> Result<(), Error> {
    let (_, project) = open(&args.input)?;
    let snapshot = project.snapshot();
    let change = axes_for(&snapshot, &args.phase, &args.axes, args.origin)?;
    project.execute(Command::ChangeAxes(Box::new(change)))?;
    for (pattern, phase) in of_name(&project, &args.phase)? {
        let [a, b, c, alpha, beta, gamma] = constants(&phase.cell());
        println!("{pattern}: a {a}  b {b}  c {c} Å  α {alpha}  β {beta}  γ {gamma} °");
    }
    finish(&project, &args.save)
}

pub fn lower(args: &Lower) -> Result<(), Error> {
    let (_, project) = open(&args.input)?;
    let texts = args.operations.iter().flat_map(|own| own.split(';'));
    let texts = texts.map(str::trim).filter(|own| !own.is_empty());
    project.execute(Command::LowerSymmetry(Box::new(LowerSymmetry {
        phase: args.phase.clone(),
        operations: texts.map(str::to_owned).collect(),
    })))?;
    if let Some((_, phase)) = of_name(&project, &args.phase)?.into_iter().next() {
        for site in phase.sites() {
            let [x, y, z] = site.xyz;
            println!("{:<8} {x:9.5} {y:9.5} {z:9.5}", site.label);
        }
    }
    finish(&project, &args.save)
}

fn of_name(project: &Project, name: &str) -> Result<Vec<(String, Phase)>, Error> {
    let all = structures(&project.snapshot())?.into_iter();
    let all = all.flat_map(|(pattern, phases)| {
        let own = phases.into_iter().filter(|own| own.name == name);
        own.map(move |own| (pattern.clone(), own))
    });
    Ok(all.collect())
}

fn finish(project: &Project, path: &Path) -> Result<(), Error> {
    for note in project.snapshot().notes() {
        println!("note: {note}");
    }
    let path = path.to_owned();
    project.execute(Command::Save { path })?;
    Ok(())
}
