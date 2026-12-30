//! `braggfit axes`, `braggfit lower`, `braggfit stack-layers`, `braggfit random-moments` and
//! `braggfit random-displacements`.

use std::path::{Path, PathBuf};

use braggfit::cli::input::Error;
use braggfit::cli::{open, println};
use braggfit::crystal::input;
use braggfit::engine::Phase;
use braggfit::mcp::conventional::{axes_for, constants};
use braggfit::project::{Caller, Command, LowerSymmetry, Project, StackLayers, structures};

#[derive(clap::Args)]
pub struct Args {
    /// Input or project
    input: PathBuf,
    phase: String,
    /// The new axes in the old ones, by rows: "1 0 1; 0 1 0; -1 0 0", as `braggfit cell` prints them.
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
    /// Operations that make the subgroup, "-x,y+1/2,-z; -x,-y,-z", as `braggfit magnetic-subgroups`
    /// prints them [default: the magnetic group of the phase]
    #[arg(allow_hyphen_values = true)]
    operations: Option<String>,
    /// The project file to write
    #[arg(long)]
    save: PathBuf,
}

#[derive(clap::Args)]
pub struct Stack {
    /// Input or project
    input: PathBuf,
    phase: String,
    /// Element or label of the atoms that mark the layers: each plane of them is one, and one of
    /// them is its origin
    origin: String,
    /// The project file to write
    #[arg(long)]
    save: PathBuf,
}

#[derive(clap::Args)]
pub struct RandomMoments {
    /// Input or project
    input: PathBuf,
    phase: String,
    /// The largest moment of an atom (μB); each gets between a half of it and all of it
    #[arg(long)]
    size: f64,
    /// Another number gives other moments
    #[arg(long, default_value_t = 1)]
    seed: u64,
    /// The project file to write
    #[arg(long)]
    save: PathBuf,
}

#[derive(clap::Args)]
pub struct RandomDisplacements {
    /// Input or project
    input: PathBuf,
    phase: String,
    /// The edge (Å) of the cube round its place in which each atom goes anywhere
    #[arg(long = "box", value_name = "EDGE")]
    edge: f64,
    /// How many cells the new one has along a, b and c
    #[arg(long, value_name = "A,B,C", value_delimiter = ',', default_values_t = [1, 1, 1])]
    supercell: Vec<u32>,
    /// Another number moves the atoms otherwise
    #[arg(long, default_value_t = 1)]
    seed: u64,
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

pub fn stack(args: &Stack) -> Result<(), Error> {
    let (_, project) = open(&args.input)?;
    project.execute(Command::StackLayers(Box::new(StackLayers {
        phase: args.phase.clone(),
        origin: args.origin.clone(),
    })))?;
    if let Some((_, phase)) = of_name(&project, &args.phase)?.into_iter().next() {
        let [a, b, c, alpha, beta, gamma] = constants(&phase.cell());
        println!("cell of a layer: a {a}  b {b}  c {c} Å  α {alpha}  β {beta}  γ {gamma} °");
        for site in phase.sites() {
            let [x, y, z] = site.xyz;
            println!("{:<8} {x:9.5} {y:9.5} {z:9.5}", site.label);
        }
        if let Some(own) = &phase.faults {
            for layer in &own.layers {
                println!("layer {}: {}", layer.name, layer.atoms.join(", "));
            }
            for next in &own.transitions {
                let [x, y, z] = next.shift;
                let [from, to] = [&next.from, &next.to];
                println!("{from} to {to}: shift {x:.5} {y:.5} {z:.5}");
            }
        }
    }
    finish(&project, &args.save)
}

pub fn random_moments(args: &RandomMoments) -> Result<(), Error> {
    let (_, project) = open(&args.input)?;
    let snapshot = project.snapshot();
    let changes = braggfit::project::random_moments(&snapshot, &args.phase, args.size, args.seed)?;
    for change in &changes {
        if let Command::Set { name, value } = change {
            println!("{name:<28} {value:10.4}");
        }
    }
    project.change(Caller::default(), changes)?;
    finish(&project, &args.save)
}

pub fn random_displacements(args: &RandomDisplacements) -> Result<(), Error> {
    let supercell = <[u32; 3]>::try_from(args.supercell.as_slice());
    let supercell = supercell.map_err(|_| "--supercell takes three numbers, as 4,4,4")?;
    let (_, project) = open(&args.input)?;
    let asked = braggfit::project::RandomDisplacements {
        phase: args.phase.clone(),
        supercell,
        edge: args.edge,
        seed: args.seed,
    };
    let changes = braggfit::project::random_displacements(&project.snapshot(), &asked)?;
    project.change(Caller::default(), changes)?;
    if let Some((_, phase)) = of_name(&project, &args.phase)?.into_iter().next() {
        let [a, b, c, alpha, beta, gamma] = constants(&phase.cell());
        println!("{} atoms in the cell", phase.sites().len());
        println!("a {a}  b {b}  c {c} Å  α {alpha}  β {beta}  γ {gamma} °");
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
