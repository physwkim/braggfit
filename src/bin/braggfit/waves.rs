//! `braggfit propagation`.

use std::path::PathBuf;
use std::process::ExitCode;

use braggfit::cli::input::Error;
use braggfit::cli::{open, println};
use braggfit::mcp::waves::{place, satellite, special, vectors};
use braggfit::project::peaks::{Search, found};
use braggfit::project::waves::{Found, Kind, Options, Supercell, multiples};
use braggfit::project::{Caller, Command as Request, End, Reply, Waves};

use crate::index::named;

#[derive(clap::Args)]
pub struct Args {
    /// With the phase whose cell the satellites are of. A saved project with a list of peaks gives
    /// this list; in any other input the peaks are found first, as by `braggfit peaks`.
    input: PathBuf,
    /// Name of the pattern, if there are several.
    #[arg(long)]
    pattern: Option<String>,
    /// Name of the phase, if there are several.
    #[arg(long)]
    phase: Option<String>,
    /// Every peak is a satellite, also where a phase has a reflection: for the difference of a
    /// cold and a warm pattern.
    #[arg(long)]
    all_peaks: bool,
    /// How many of the first extra peaks are used.
    #[arg(long, default_value_t = Waves::LINES)]
    lines: usize,
    /// The least special vectors that are tried: "point" of the zone, "line", "plane" or
    /// "general".
    #[arg(long, default_value = "general", value_parser = named(Kind::ALL, special))]
    up_to: Kind,
    /// Only fractions with a denominator up to 8.
    #[arg(long)]
    commensurate: bool,
    /// The highest order of the satellites.
    #[arg(long, default_value_t = 1)]
    orders: u8,
    /// How many of the peaks may belong to something else. A fifth of them without it.
    #[arg(long)]
    impurities: Option<usize>,
    /// Whether two vectors together are tried. Without it, where one alone leaves peaks over.
    #[arg(long)]
    two: Option<bool>,
    /// Take the smallest sets of one to three special points of the zone, if there are any that
    /// explain at least so many percent of the peaks.
    #[arg(long)]
    points: Option<f64>,
    /// Look for a multiple of the cell instead of a vector, with each edge up to so many times as
    /// long: "4" or "2,2,6".
    #[arg(long, value_delimiter = ',')]
    supercell: Vec<i32>,
    /// With a supercell: the cell may be off by so much, and is refined on the peaks for each
    /// multiple. One number for the edges (Å), two for edges and angles (degrees), or one for each
    /// of a, b, c, α, β, γ.
    #[arg(long, value_delimiter = ',', requires = "supercell")]
    cell_within: Vec<f64>,
    /// Number of the solution whose satellites are shown.
    #[arg(long, default_value_t = 1)]
    solution: usize,
    /// Processors to use; 0 for all.
    #[arg(long, default_value_t = 0)]
    threads: usize,
    /// The search ends after so many minutes with what it has; 0 for no limit.
    #[arg(long, default_value_t = Waves::MINUTES)]
    minutes: f64,
}

pub fn run(args: &Args) -> Result<ExitCode, Error> {
    let project = open(&args.input)?.1;
    let pattern = braggfit::mcp::view::pattern_name(&project.snapshot(), args.pattern.as_deref())?;
    if project.snapshot().peaks(&pattern).is_empty() {
        let find = Request::FindPeaks {
            pattern: pattern.clone(),
            search: Search::default(),
        };
        let caller = Caller {
            threads: args.threads,
            ..Caller::default()
        };
        project.execute_as(caller, find)?;
        let snapshot = project.snapshot();
        println!("{pattern}: {}", found(snapshot.peaks(&pattern)));
    }
    let waves = Waves {
        pattern: Some(pattern),
        phase: args.phase.clone(),
        all: args.all_peaks,
        lines: args.lines,
        options: Options {
            upto: args.up_to,
            commensurate: args.commensurate,
            orders: args.orders,
            impurities: args.impurities,
            two: args.two,
            points: args.points,
        },
        supercell: match args.supercell[..] {
            [] => None,
            [all] => Some([all; 3]),
            [a, b, c] => Some([a, b, c]),
            _ => return Err("--supercell takes one number or one for each edge".into()),
        },
        cell_within: match args.cell_within[..] {
            [] => None,
            ref given => Some(Waves::within(given)?),
        },
        threads: args.threads,
        minutes: Some(args.minutes),
    };
    let Reply::Started(job) = project.execute(Request::Waves(Box::new(waves)))? else {
        unreachable!("this request starts a job");
    };
    let found = match job.wait().end {
        Some(End::Waves { found, .. }) => found,
        Some(End::Failed(reason)) => return Err(reason.into()),
        _ => unreachable!("the end of a search for a vector"),
    };
    println!(
        "{} peaks at reflections of the phases, {} extra ones for a {} of {}",
        found.known,
        found.extra.len(),
        match found.supercells {
            None => "vector",
            Some(_) => "supercell",
        },
        found.phase
    );
    if let Some(cells) = &found.supercells {
        return supercells(&found, cells, args.solution);
    }
    if !found.solutions.is_empty() {
        println!("  n   rank  peaks  k in a*, b*, c*");
    }
    for (index, own) in found.solutions.iter().enumerate() {
        let forms: Vec<String> = own.waves.iter().map(place).collect();
        println!(
            "{:>3} {:>6.1} {:>6}  {}  {}",
            index + 1,
            own.rank,
            format!("{}/{}", own.explained, found.extra.len()),
            vectors(own),
            forms.join(" and ")
        );
    }
    for doubt in found.doubts() {
        println!("NOTE: {doubt}");
    }
    if found.solutions.is_empty() {
        return Ok(ExitCode::from(2));
    }
    let own = (args.solution.checked_sub(1)).and_then(|index| found.solutions.get(index));
    let own = own.ok_or_else(|| format!("there is no solution {}", args.solution))?;
    println!("== satellites of solution {}", args.solution);
    println!("       place  satellite         difference");
    for line in &own.lines {
        let name = satellite(line, own.waves.len());
        let difference = line.of.map(|own| format!("{:>10.5}", own.difference));
        println!(
            "{:>12.5}  {:<16}  {}",
            line.place,
            name.unwrap_or_else(|| "not explained".into()),
            difference.unwrap_or_default()
        );
    }
    Ok(ExitCode::SUCCESS)
}

fn supercells(found: &Found, cells: &[Supercell], shown: usize) -> Result<ExitCode, Error> {
    println!("  n   F.O.M.      R  peaks  possible  cell");
    for (index, own) in cells.iter().enumerate() {
        println!(
            "{:>3} {:>8.3} {:>6.4} {:>6}  {:>8}  {}",
            index + 1,
            own.merit,
            own.misfit,
            format!("{}/{}", own.explained, found.extra.len()),
            own.possible,
            multiples(&own.times),
        );
    }
    for doubt in found.doubts() {
        println!("NOTE: {doubt}");
    }
    let own = (shown.checked_sub(1)).and_then(|index| cells.get(index));
    let own = own.ok_or_else(|| format!("there is no solution {shown}"))?;
    println!("== nearest reflections of solution {shown}");
    let [a, b, c, alpha, beta, gamma] = own.cell;
    println!("cell {a:.5} {b:.5} {c:.5} {alpha:.4} {beta:.4} {gamma:.4}");
    println!("       place  h k l             difference");
    for (place, near) in found.extra.iter().zip(&own.lines) {
        let [h, k, l] = near.hkl;
        let note = if near.explained {
            ""
        } else {
            "  not explained"
        };
        println!(
            "{place:>12.5}  {:<16}  {:>10.5}{note}",
            format!("{h} {k} {l}"),
            near.difference
        );
    }
    Ok(ExitCode::SUCCESS)
}
