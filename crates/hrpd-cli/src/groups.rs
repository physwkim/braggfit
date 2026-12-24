//! The tables of the space groups and the magnetic space groups.

use hrpd_cli::input::Error;
use hrpd_cli::print;
use hrpd_crystal::input::numbers;
use hrpd_mcp::groups::{AskMagneticGroup, FindGroups, System, find_groups, magnetic_group};

#[derive(clap::Args)]
pub struct Find {
    /// A part of the symbol, such as 21/c or "n'ma'", or a number: 62, or 62.448 for a magnetic
    /// group [default: all]
    text: Option<String>,
    /// Magnetic space groups instead of space groups
    #[arg(long)]
    magnetic: bool,
    /// triclinic, monoclinic, orthorhombic, tetragonal, trigonal, hexagonal or cubic
    #[arg(long, value_parser = system)]
    system: Option<System>,
    /// The letter of the lattice: P, A, B, C, I, F or R
    #[arg(long)]
    lattice: Option<char>,
    /// Of magnetic groups: 1 without time reversal, 2 grey, 3 with it on half of the rotations, 4
    /// with it on a translation
    #[arg(long, requires = "magnetic", value_parser = clap::value_parser!(u8).range(1..=4))]
    kind: Option<u8>,
    /// Of space groups, also the settings with other axes or origins
    #[arg(long, conflicts_with = "magnetic")]
    settings: bool,
}

#[derive(clap::Args)]
pub struct Magnetic {
    /// The BNS number, such as 62.448, the OG number or the BNS symbol, such as "Pn'ma'"
    group: String,
    /// Other axes in those of the tables, by rows: "0 1 0; 0 0 1; 1 0 0"
    #[arg(long, allow_hyphen_values = true)]
    axes: Option<String>,
    /// Another origin in the axes of the tables: "0 0 1/4"
    #[arg(long, allow_hyphen_values = true)]
    origin: Option<String>,
    /// "x y z" for its site and the moment there
    #[arg(long, value_parser = numbers::<3>, allow_hyphen_values = true)]
    point: Option<[f64; 3]>,
}

fn system(text: &str) -> Result<System, String> {
    let mut all = System::ALL.into_iter();
    let own = all.find(|own| own.word().eq_ignore_ascii_case(text));
    own.ok_or_else(|| System::ALL.map(System::word).join(", "))
}

pub fn find(args: &Find) -> Result<(), Error> {
    let found = find_groups(&FindGroups {
        magnetic: args.magnetic,
        text: args.text.clone(),
        system: args.system,
        lattice: args.lattice,
        kind: args.kind,
        settings: args.settings,
        most: None,
    });
    if found.is_empty() {
        return Err("no group fits".into());
    }
    print!("{}", found.text());
    Ok(())
}

pub fn magnetic(args: &Magnetic) -> Result<(), Error> {
    let found = magnetic_group(&AskMagneticGroup {
        group: args.group.clone(),
        axes: args.axes.clone(),
        origin: args.origin.clone(),
        point: args.point,
    })?;
    print!("{}", found.text());
    Ok(())
}
