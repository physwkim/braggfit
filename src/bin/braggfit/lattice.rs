//! The conventional cells of a lattice.

use braggfit::cli::input::Error;
use braggfit::cli::print;
use braggfit::crystal::input;
use braggfit::mcp::cells::LatticeName;
use braggfit::mcp::conventional::{ConventionalCell, WITHIN, conventional_cell};
use braggfit::project::Snapshot;

#[derive(clap::Args)]
pub struct Args {
    /// "a b c α β γ" in Å and degrees, any cell of the lattice
    #[arg(value_parser = input::cell, allow_hyphen_values = true)]
    cell: [f64; 6],
    /// The centring of the cell; R is on hexagonal axes
    #[arg(long, value_enum, ignore_case = true, default_value = "P")]
    lattice: Letter,
    /// By how many degrees an axis may be off the direction that a symmetry asks for, at most 10
    #[arg(long, default_value_t = WITHIN)]
    within: f64,
}

#[derive(Clone, Copy, clap::ValueEnum)]
#[value(rename_all = "UPPER")]
enum Letter {
    P,
    A,
    B,
    C,
    I,
    F,
    R,
}

pub fn run(args: &Args) -> Result<(), Error> {
    let asked = ConventionalCell {
        cell: Some(args.cell),
        lattice: Some(match args.lattice {
            Letter::P => LatticeName::P,
            Letter::A => LatticeName::A,
            Letter::B => LatticeName::B,
            Letter::C => LatticeName::C,
            Letter::I => LatticeName::I,
            Letter::F => LatticeName::F,
            Letter::R => LatticeName::R,
        }),
        within: Some(args.within),
        ..ConventionalCell::default()
    };
    let none = || Err::<Box<Snapshot>, _>("there is no project".into());
    print!("{}", conventional_cell(&asked, none)?.text());
    Ok(())
}
