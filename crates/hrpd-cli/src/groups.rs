//! The tables of the space groups and the magnetic space groups.

use std::path::{Path, PathBuf};

use hrpd_cli::input::{Error, Input};
use hrpd_cli::{folder, open, print};
use hrpd_crystal::input::numbers;
use hrpd_engine::Phase;
use hrpd_mcp::groups::placed::places;
use hrpd_mcp::groups::subgroups::{AskSubgroups, subgroups};
use hrpd_mcp::groups::superspace::{AskSuperspace, superspaces};
use hrpd_mcp::groups::{AskMagneticGroup, FindGroups, System, find_groups, magnetic_group};
use hrpd_mcp::magnetic::phase;
use hrpd_mcp::site_waves::{AskModulatedSite, modulated_sites};
use hrpd_project::is_project;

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
    /// The BNS number, such as 62.448, the OG number or the BNS symbol, such as "Pn'ma'"; or
    /// operations that make it, "-x,y+1/2,-z,-1; -x,-y,-z,1", or its Hall symbol, "-P 4n' 1'u"
    #[arg(allow_hyphen_values = true)]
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
    /// Input or project: where the group can lie in the axes of a phase of it, with the operations
    /// for its moments
    #[arg(long = "in", conflicts_with_all = ["axes", "origin", "point"])]
    input: Option<PathBuf>,
    /// Not needed when there is only one
    #[arg(long, requires = "input")]
    phase: Option<String>,
    /// Propagation vector [default: that of the phase, or 0,0,0]
    #[arg(long, value_parser = crate::direction, allow_hyphen_values = true, requires = "input")]
    wave: Option<[f64; 3]>,
}

#[derive(clap::Args)]
pub struct ModulatedSite {
    /// Generators of the superspace group: "-x1,-x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1", the last item
    /// −1 with time reversal; without it no moments are told
    #[arg(
        allow_hyphen_values = true,
        required_unless_present = "input",
        requires = "point"
    )]
    group: Option<String>,
    /// Instead: input or project, for the atoms of a modulated phase of it
    #[arg(long = "in", conflicts_with = "group")]
    input: Option<PathBuf>,
    /// Not needed when there is only one
    #[arg(long, requires = "input")]
    phase: Option<String>,
    /// Only this atom of the phase
    #[arg(long, requires = "input", conflicts_with = "point")]
    atom: Option<String>,
    /// Average position "x y z"
    #[arg(long, value_parser = numbers::<3>, allow_hyphen_values = true)]
    point: Option<[f64; 3]>,
    /// Orders of the waves, "1; 2", or with two wave vectors "1 0; 1 1" [default: 1, or up to the
    /// highest of the phase]
    #[arg(long, allow_hyphen_values = true)]
    harmonics: Option<String>,
    /// To be brought to what the site allows and to its other atoms: "D 1 0.01 0 0 0 0 0; M 1 1 0
    /// 0" has kind (D position, M moment, O occupancy, B Uiso, U tensor), number of the harmonic,
    /// cosines and sines [default: those of the atom]
    #[arg(long, allow_hyphen_values = true)]
    amplitudes: Option<String>,
}

#[derive(clap::Args)]
pub struct WithWaves {
    /// The group of the average crystal: a space group by number, symbol or operations, 62 or
    /// "P n m a", or a magnetic one by BNS number, symbol or operations, 62.442
    #[arg(allow_hyphen_values = true, required_unless_present = "input")]
    group: Option<String>,
    /// Instead: input or project, for the space group of a phase of it
    #[arg(long = "in", conflicts_with = "group")]
    input: Option<PathBuf>,
    /// Not needed when there is only one
    #[arg(long, requires = "input")]
    phase: Option<String>,
    /// Add time reversal by itself to a space group: for a crystal whose moments are all in the
    /// waves
    #[arg(long)]
    grey: bool,
    /// Only the groups with these wave vectors, one to three: "0 0 0.31; 0.2 0 0" [default: every
    /// kind, or those of a modulated phase]
    #[arg(long, allow_hyphen_values = true, conflicts_with = "count")]
    waves: Option<String>,
    /// So many waves of every kind, 1 to 3 [default: 1]
    #[arg(long)]
    count: Option<usize>,
    /// Print the operations of the one with this number, and its centring translations
    #[arg(long)]
    pick: Option<usize>,
}

#[derive(clap::Args)]
pub struct Subgroups {
    /// As for magnetic-group; "Pnma1'" is the group of a crystal without moments. Or operations of
    /// superspace: "-x1,-x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1"
    #[arg(allow_hyphen_values = true, required_unless_present = "input")]
    group: Option<String>,
    /// Instead: input or project, for the space group of a phase of it with time reversal by itself
    #[arg(long = "in", conflicts_with = "group")]
    input: Option<PathBuf>,
    /// Not needed when there is only one
    #[arg(long, requires = "input")]
    phase: Option<String>,
    /// Other axes in those of the group, by rows. A larger cell, "2 0 0; 0 1 0; 0 0 1", lets the
    /// subgroups lose translations
    #[arg(long, allow_hyphen_values = true)]
    axes: Option<String>,
    /// Another origin in the axes of the group
    #[arg(long, allow_hyphen_values = true)]
    origin: Option<String>,
    /// So many times fewer operations [default: 2]
    #[arg(long, value_parser = clap::value_parser!(u16).range(2..))]
    index: Option<u16>,
    /// Those of every index
    #[arg(long, conflicts_with = "index")]
    all: bool,
    /// Only those of type 1 without time reversal, 2 grey, 3 with it on half of the rotations, 4
    /// with it on a translation
    #[arg(long, value_parser = clap::value_parser!(u8).range(1..=4))]
    kind: Option<u8>,
    /// Without the grey ones, in which there are no moments
    #[arg(long)]
    no_grey: bool,
    /// The number of one in the list, for its domains
    #[arg(long)]
    pick: Option<usize>,
    /// "x y z" of a site, for those it falls into in the one that is picked
    #[arg(long, value_parser = numbers::<3>, allow_hyphen_values = true, requires = "pick")]
    point: Option<[f64; 3]>,
}

pub fn system(text: &str) -> Result<System, String> {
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

fn phase_in(input: &Path, name: Option<&str>) -> Result<Phase, Error> {
    let project = match is_project(input) {
        true => open(input)?.1,
        false => Input::read(input)?.without_data().project(folder(input))?,
    };
    Ok(phase(&project.snapshot(), name)?)
}

pub fn lower(args: &Subgroups) -> Result<(), Error> {
    let phase = (args.input.as_ref())
        .map(|input| phase_in(input, args.phase.as_deref()))
        .transpose()?;
    let asked = AskSubgroups {
        group: args.group.clone(),
        phase: None,
        axes: args.axes.clone(),
        origin: args.origin.clone(),
        index: args.index.map(usize::from),
        all: args.all,
        kind: args.kind,
        no_grey: args.no_grey,
        pick: args.pick,
        point: args.point,
    };
    print!("{}", subgroups(&asked, phase.as_ref())?.text());
    Ok(())
}

pub fn magnetic(args: &Magnetic) -> Result<(), Error> {
    if let Some(input) = &args.input {
        let phase = phase_in(input, args.phase.as_deref())?;
        print!("{}", places(&args.group, &phase, args.wave)?.text());
        return Ok(());
    }
    let found = magnetic_group(&AskMagneticGroup {
        group: args.group.clone(),
        axes: args.axes.clone(),
        origin: args.origin.clone(),
        point: args.point,
    })?;
    print!("{}", found.text());
    Ok(())
}

pub fn modulated_site(args: &ModulatedSite) -> Result<(), Error> {
    let phase = (args.input.as_ref())
        .map(|input| phase_in(input, args.phase.as_deref()))
        .transpose()?;
    let asked = AskModulatedSite {
        group: args.group.clone(),
        phase: None,
        atom: args.atom.clone(),
        point: args.point,
        harmonics: args.harmonics.clone(),
        amplitudes: args.amplitudes.clone(),
    };
    print!("{}", modulated_sites(&asked, phase.as_ref())?.text());
    Ok(())
}

pub fn with_waves(args: &WithWaves) -> Result<(), Error> {
    let phase = (args.input.as_ref())
        .map(|input| phase_in(input, args.phase.as_deref()))
        .transpose()?;
    let asked = AskSuperspace {
        group: args.group.clone(),
        phase: None,
        grey: args.grey,
        waves: args.waves.clone(),
        count: args.count,
        pick: args.pick,
    };
    print!("{}", superspaces(&asked, phase.as_ref())?.text());
    Ok(())
}
