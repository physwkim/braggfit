//! `hrpd index`.

use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::Arc;

use hrpd_cli::input::Error;
use hrpd_cli::{open, println};
use hrpd_mcp::cells::{constants, method, stage, system};
use hrpd_project::index::{Cell, Found, Index, Method, Options, System};
use hrpd_project::peaks::Search;
use hrpd_project::{Command as Request, End, Project, Reply};

#[derive(clap::Args)]
pub struct Args {
    /// A saved project with a list of peaks gives this list. In any other input the peaks are
    /// found first, as by `hrpd peaks`.
    input: PathBuf,
    /// Name of the pattern, if there are several.
    #[arg(long)]
    pattern: Option<String>,
    /// Crystal systems to look in: "cubic,tetragonal". All without it.
    #[arg(long, value_delimiter = ',', value_parser = named(System::ALL, system))]
    systems: Vec<System>,
    /// "trial", "dichotomy" or both. Both without it.
    #[arg(long, value_delimiter = ',', value_parser = named(Method::ALL, method))]
    methods: Vec<Method>,
    /// How many of the first peaks the cell has to explain.
    #[arg(long, default_value_t = Options::default().lines)]
    lines: usize,
    /// How many of them may belong to something else.
    #[arg(long, default_value_t = Options::default().impurities)]
    impurities: usize,
    /// The largest zero shift, in the unit of the axis; 0 for none. Without it, it is found from
    /// the widths.
    #[arg(long)]
    zero: Option<f64>,
    /// The largest volume of a cell in Å³. Without it, it is found from the number of peaks.
    #[arg(long)]
    volume: Option<f64>,
    /// The least M(N) of a cell in the list.
    #[arg(long, default_value_t = Options::default().merit)]
    merit: f64,
    /// Processors to use; 0 for all.
    #[arg(long, default_value_t = 0)]
    threads: usize,
    /// The search ends after so many minutes with what it has; 0 for no limit.
    #[arg(long, default_value_t = Index::MINUTES)]
    minutes: f64,
    /// Number of the cell whose lines are shown.
    #[arg(long, default_value_t = 1)]
    cell: usize,
}

fn named<T: Copy + Send + Sync + 'static, const N: usize>(
    all: [T; N],
    word: fn(T) -> &'static str,
) -> impl Fn(&str) -> Result<T, String> + Clone + Send + Sync + 'static {
    move |text: &str| {
        let found = all.into_iter().find(|own| word(*own) == text);
        found.ok_or_else(|| {
            let words = all.map(word).join(", ");
            format!("one of {words}")
        })
    }
}

fn searched(project: &Project, index: Index) -> Result<Arc<Found>, Error> {
    let Reply::Started(job) = project.execute(Request::Index(Box::new(index)))? else {
        unreachable!("this request starts a job");
    };
    let mut seen = 0;
    loop {
        let status = job.wait_beyond(seen);
        for own in &status.stages[seen..] {
            seen += 1;
            let best = own.best.map(|m| format!(", best M {m:.1}"));
            println!("{}{}", stage(own), best.unwrap_or_default());
        }
        match status.end {
            None => {}
            Some(End::Index { found, .. }) => return Ok(found),
            Some(End::Failed(reason)) => return Err(reason.into()),
            Some(_) => unreachable!("the end of a search for a cell"),
        }
    }
}

fn lines_of(cell: &Cell) {
    println!("       place         d    h   k   l   difference");
    for line in &cell.lines {
        let d = line.q.sqrt().recip();
        let hkl = line.hkl.map_or("  not explained".into(), |[h, k, l]| {
            format!("{h:>4}{k:>4}{l:>4}")
        });
        let difference = line.difference.map(|own| format!("   {own:>10.5}"));
        println!(
            "{:>12.5} {d:>9.5} {hkl}{}",
            line.place,
            difference.unwrap_or_default()
        );
    }
}

pub fn run(args: &Args) -> Result<ExitCode, Error> {
    let project = open(&args.input)?.1;
    let pattern = hrpd_mcp::view::pattern_name(&project.snapshot(), args.pattern.as_deref())?;
    if project.snapshot().peaks(&pattern).is_empty() {
        project.execute(Request::FindPeaks {
            pattern: pattern.clone(),
            search: Search::default(),
        })?;
        let count = project.snapshot().peaks(&pattern).len();
        println!("{pattern}: {count} peaks found");
    }
    let all = Options::default();
    let options = Options {
        systems: match args.systems.is_empty() {
            true => all.systems.clone(),
            false => args.systems.clone(),
        },
        methods: match args.methods.is_empty() {
            true => all.methods.clone(),
            false => args.methods.clone(),
        },
        lines: args.lines,
        impurities: args.impurities,
        zero: args.zero,
        volume: args.volume,
        merit: args.merit,
    };
    let index = Index {
        pattern: Some(pattern),
        options,
        threads: args.threads,
        minutes: Some(args.minutes),
    };
    let found = searched(&project, index)?;
    println!(
        "{} cells for the first {} peaks",
        found.cells.len(),
        found.lines
    );
    if !found.cells.is_empty() {
        println!("  n      M      F  lines  volume Å³  system        a, b, c Å, α, β, γ °");
    }
    for (index, cell) in found.cells.iter().enumerate() {
        println!(
            "{:>3} {:>6.1} {:>6.1}  {:>5} {:>10.2}  {:<12} {} {}  zero {:.4}  ({})",
            index + 1,
            cell.m,
            cell.f,
            format!("{}/{}", cell.explained, found.lines),
            cell.volume,
            system(cell.system),
            cell.lattice.letter(),
            constants(cell).join(" "),
            cell.zero,
            cell.methods
                .iter()
                .map(|own| method(*own))
                .collect::<Vec<_>>()
                .join(", "),
        );
    }
    for doubt in found.doubts() {
        println!("NOTE: {doubt}");
    }
    if found.cells.is_empty() {
        return Ok(ExitCode::from(2));
    }
    let chosen = args.cell.checked_sub(1).and_then(|n| found.cells.get(n));
    let chosen = chosen.ok_or_else(|| format!("there is no cell {}", args.cell))?;
    println!("== lines of cell {}", args.cell);
    lines_of(chosen);
    Ok(ExitCode::SUCCESS)
}
