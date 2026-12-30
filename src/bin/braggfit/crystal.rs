//! What needs a crystal and no project.

use std::path::PathBuf;

use braggfit::cli::input::Error;
use braggfit::cli::{print, println};
use braggfit::crystal::{
    FindTwins, Given, Matrix, Orientations, Reduce, Vector, domain_laws, find_twins, input,
};
use braggfit::io::CrystalFile;

/// Under a name, for clap takes a list of lists for one value.
type Orders = Vec<i32>;

#[derive(clap::Args)]
pub struct Reduction {
    /// Measured intensities of a single crystal
    file: PathBuf,
    /// "columns" (h k l I σ and perhaps a domain), "fullprof", "hklf3", "hklf4", "hklf5", "sxd",
    /// "denzo" (a .x file), "sca" (merged, of Scalepack), "cif", "coll5" (.fsq and .col), "d3" (flipping ratios), or a Fortran format such as "(6x,3f7.3,2f10.2)" that passes over the rest with x
    #[arg(long)]
    format: String,
    /// Lines of each reflection in a Fortran format
    #[arg(long, default_value_t = 1)]
    lines: usize,
    /// Lines before the first reflection in a Fortran format
    #[arg(long, default_value_t = 0)]
    skip: usize,
    /// The file has F and not F²
    #[arg(long)]
    amplitudes: bool,
    /// Indices of each reflection in columns or in a Fortran format: h k l m of satellites has 4
    #[arg(long, default_value_t = 3)]
    indices: usize,
    /// "a b c α β γ" in Å and degrees, of the axes after --transform [default: that of a CIF]
    #[arg(long, value_parser = input::cell, allow_hyphen_values = true)]
    cell: Option<[f64; 6]>,
    /// A space group or a point group to merge by, or operations of a magnetic group or of one of
    /// superspace: "x,-y,z,-1; x,y,z+1/2,-1", "x1,-x2,x3,x4+1/2", or their symbols, "Pn'ma'", "Pnma(0,0,γ)ss0" [default: the highest Laue class
    /// of the cell in which equivalents agree]
    #[arg(long, allow_hyphen_values = true)]
    group: Option<String>,
    /// Keep h k l and -h -k -l apart where the group has no inversion
    #[arg(long, requires = "group")]
    friedel_apart: bool,
    /// Turns h k l of the file, as a column, into those to go on with: "0 1 0; 1 0 0; 0 0 -1"
    #[arg(long, value_parser = input::matrix, allow_hyphen_values = true)]
    transform: Option<Matrix>,
    /// How far an index may be from a whole number
    #[arg(long, default_value_t = Reduce::default().tolerance)]
    tolerance: f64,
    /// Propagation vector of satellites, "0 0 0.31"; once for each [default: those of the file]
    #[arg(long = "wave", value_parser = input::vector, allow_hyphen_values = true)]
    waves: Vec<Vector>,
    /// Order of satellites, one number for each wave; once for each order [default: those of the
    /// file, or else the first of each wave]
    #[arg(long = "order", value_parser = input::orders, allow_hyphen_values = true)]
    orders: Vec<Orders>,
    /// Merge the satellites of equivalent arms, as of domains in equal amounts
    #[arg(long, requires = "group")]
    average_arms: bool,
    /// Turns h k l into the indices of the next twin domain; once for each but the first
    #[arg(long = "twin", value_parser = input::matrix, allow_hyphen_values = true)]
    twins: Vec<Matrix>,
    /// Count a reflection of a twin domain within so many degrees of the measured one with it
    /// [default: one whose indices are within --tolerance of whole ones]
    #[arg(long, requires = "twins")]
    overlap: Option<f64>,
    /// The space group of the domains, whose absences are left out in each of them, where --group
    /// merges by less
    #[arg(long, requires = "group", allow_hyphen_values = true)]
    domain_group: Option<String>,
    /// Leave out what is so many σ or more from the mean of its equivalents
    #[arg(long)]
    reject: Option<f64>,
    /// Write the merged list, which a refinement takes as intensities in the format "columns"
    #[arg(long)]
    out: Option<PathBuf>,
    /// Write multiplicity × F² of every line of a powder, which a phase takes as `intensities`
    /// with the amount "strength"
    #[arg(long)]
    powder: Option<PathBuf>,
}

pub fn reduction(args: &Reduction) -> Result<(), Error> {
    let file = CrystalFile {
        format: args.format.clone(),
        lines: args.lines,
        skip: args.skip,
        amplitudes: args.amplitudes,
        indices: args.indices,
    };
    let asked = Reduce {
        cell: args.cell,
        group: args.group.clone(),
        friedel_apart: args.friedel_apart,
        transform: args.transform,
        tolerance: args.tolerance,
        waves: args.waves.clone(),
        orders: args.orders.clone(),
        average_arms: args.average_arms,
        twins: args.twins.clone(),
        overlap: args.overlap,
        domain_group: args.domain_group.clone(),
        reject: args.reject,
    };
    let found = braggfit::mcp::crystal::reduction(&args.file, &file, &asked)?;
    print!("{}", found.text());
    let list = (args.out.as_ref()).map(|path| Ok::<_, Error>((path, found.list_text()?)));
    let powder = (args.powder.as_ref()).map(|path| Ok::<_, Error>((path, found.powder_text()?)));
    let written = [list, powder].into_iter().flatten();
    for (path, text) in written.collect::<Result<Vec<_>, _>>()? {
        std::fs::write(path, text).map_err(|error| format!("{}: {error}", path.display()))?;
        println!("\nwrote {}", path.display());
    }
    Ok(())
}

#[derive(clap::Args)]
pub struct Twins {
    /// "a b c α β γ" in Å and degrees
    #[arg(long, value_parser = input::cell, allow_hyphen_values = true)]
    cell: [f64; 6],
    /// The space group, or a point group of a primitive cell
    #[arg(long, allow_hyphen_values = true)]
    group: String,
    /// How far a·a, a·b and so on of the turned lattice may be from those of the crystal, over the
    /// lengths of both axes
    #[arg(long, default_value_t = 0.03)]
    tolerance: f64,
    /// Laws where one in so many lattice points coincides, at most 15
    #[arg(long = "index", default_value_t = 5)]
    largest_index: u32,
}

pub fn twins(args: &Twins) -> Result<(), Error> {
    let found = find_twins(&FindTwins {
        cell: args.cell,
        group: args.group.clone(),
        tolerance: args.tolerance,
        largest_index: args.largest_index,
    })?;
    print!("{}", found.text());
    Ok(())
}

#[derive(clap::Args)]
#[command(group(clap::ArgGroup::new("given").required(true)))]
pub struct Domains {
    /// UB matrix of a domain, row by row, "0.2 0 0; 0 0.2 0; 0 0 0.2"; once for each, the domain
    /// that the indices are of first
    #[arg(long, group = "given", value_parser = input::matrix, allow_hyphen_values = true)]
    ub: Vec<Matrix>,
    /// a, b, c of a domain, each a row, in the axes of a smaller cell that all share
    #[arg(long, group = "given", value_parser = input::matrix, allow_hyphen_values = true)]
    supercell: Vec<Matrix>,
    /// Directions of a, b, c of a domain, each a row, in one frame of right angles
    #[arg(long, group = "given", requires = "cell", value_parser = input::matrix, allow_hyphen_values = true)]
    axes: Vec<Matrix>,
    /// "a b c α β γ" of the crystal with --axes, of the smaller cell with --supercell
    #[arg(long, value_parser = input::cell, conflicts_with = "ub", allow_hyphen_values = true)]
    cell: Option<[f64; 6]>,
    /// Turns h k l of the matrices, as a column, into those that the laws are to act on
    #[arg(long, value_parser = input::matrix, allow_hyphen_values = true)]
    transform: Option<Matrix>,
}

pub fn domains(args: &Domains) -> Result<(), Error> {
    let all = [
        (Given::Ub, &args.ub),
        (Given::Supercell, &args.supercell),
        (Given::Axes, &args.axes),
    ];
    let given = all.into_iter().find(|own| !own.1.is_empty());
    let (given, domains) = given.ok_or("give the matrix of each domain")?;
    let found = domain_laws(&Orientations {
        given,
        domains: domains.clone(),
        cell: args.cell,
        transform: args.transform,
    })?;
    print!("{}", found.text());
    Ok(())
}
