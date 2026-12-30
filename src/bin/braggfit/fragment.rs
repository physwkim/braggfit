//! `braggfit fragment`.

use std::path::PathBuf;

use braggfit::cli::input::Error;
use braggfit::cli::{open, print};
use braggfit::crystal::{Calculated, Molecules};
use braggfit::mcp::structure::fragment::{FragmentOf, fragment};
use braggfit::project::Command as Request;

#[derive(clap::Args)]
pub struct Args {
    input: PathBuf,
    /// Labels of the atoms; an image by symmetry with what brings the atom there, "O2 -x+1,y,z"
    #[arg(required = true)]
    atoms: Vec<String>,
    /// Name of the phase, if there are several
    #[arg(long)]
    phase: Option<String>,
    /// Takes every atom too that bonds lead to from these
    #[arg(long)]
    whole: bool,
    /// Å, at most 10; without it the covalent radii decide
    #[arg(long)]
    longest_bond: Option<f64>,
    /// Elements whose bonds are left out, "Pb-O"; may be repeated
    #[arg(long, value_name = "PAIR", value_parser = pair)]
    without_bonds: Vec<[String; 2]>,
    /// Leaves the hydrogen atoms out
    #[arg(long)]
    without_hydrogens: bool,
    /// The first atom of the Z-matrix [default: the one with most bonds, nearest to the centre]
    #[arg(long)]
    first: Option<String>,
    /// Prints it as a rigid body of this name too, as an input has it
    #[arg(long, value_name = "NAME")]
    body: Option<String>,
    /// Save the project with this body beside those it has (.h5 or .json)
    #[arg(long, requires = "body")]
    save: Option<PathBuf>,
}

fn pair(text: &str) -> Result<[String; 2], String> {
    let both = text.split_once('-');
    let both = both.map(|(a, b)| [a.trim().to_owned(), b.trim().to_owned()]);
    both.ok_or_else(|| format!("{text}: two elements with - between them, as Pb-O"))
}

pub fn run(args: &Args) -> Result<(), Error> {
    let project = open(&args.input)?.1;
    let found = fragment(
        &project,
        &FragmentOf {
            revision: None,
            phase: args.phase.clone(),
            atoms: args.atoms.clone(),
            whole: args.whole,
            longest_bond: args.longest_bond,
            without_bonds: args.without_bonds.clone(),
            without_hydrogens: args.without_hydrogens,
            first: args.first.clone(),
            body: args.body.clone(),
        },
    )?;
    if let (Some(path), Some(made)) = (&args.save, &found.body) {
        let mut bodies = project.snapshot().experiment.bodies.clone();
        bodies.push(made.body.clone());
        project.execute(Request::SetBodies(bodies))?;
        project.execute(Request::Save { path: path.clone() })?;
    }
    let shown = Calculated::Molecule(Molecules {
        molecules: Vec::new(),
        molecule: Some(found.molecule),
        body: found.body,
        warnings: found.warnings,
    });
    print!("{}", shown.text());
    Ok(())
}
