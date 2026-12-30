//! `braggfit index`.

use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::Arc;

use braggfit::cli::input::Error;
use braggfit::cli::{open, println};
use braggfit::engine::{Experiment, State};
use braggfit::mcp::cells::{FIRST, constants, method, rows, stage, system};
use braggfit::project::compare::{Compared, Trial, Tried};
use braggfit::project::index::{
    Cell, Content, Found, Index, Known, Limits, Method, Options, PlaceKind, Places, System,
    cells_of,
};
use braggfit::project::peaks::{PeakEdit, Search, found};
use braggfit::project::{
    AddCell, Caller, Command as Request, Compare, End, JobStatus, Method as Fit, Project, Reply,
};

#[derive(clap::Args)]
pub struct Args {
    /// A saved project with a list of peaks gives this list. In any other input the peaks are
    /// found first, as by `braggfit peaks`.
    /// With --as it is a plain list of places instead.
    input: PathBuf,
    /// The input is a text file with a place on each line, of a table or another program: "d" in Å,
    /// "q" = 2π/d in Å⁻¹ or "2theta" in degrees. A second number on a line is the error of the
    /// place, not an intensity.
    #[arg(long = "as", value_name = "KIND", value_parser = named(PlaceKind::ALL, PlaceKind::word),
        conflicts_with_all = ["pattern", "phases", "lebail"])]
    kind: Option<PlaceKind>,
    /// Of the angles of a list, in Å.
    #[arg(long, requires = "kind")]
    wavelength: Option<f64>,
    /// How far a cell may put its reflection from a place of the list that has no error of its own,
    /// in the unit of the list. Without it 0.02° of 2θ, and 0.0015 Å⁻¹ of q for the others.
    #[arg(long, requires = "kind")]
    error: Option<f64>,
    /// Name of the pattern, if there are several.
    #[arg(long)]
    pattern: Option<String>,
    /// Crystal systems to look in: "cubic,tetragonal". All without it.
    #[arg(long, value_delimiter = ',', value_parser = named(System::ALL, system))]
    systems: Vec<System>,
    /// "trial", "dichotomy" and "zones". The first two without it.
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
    /// Zone to start from with the method of zones, instead of looking for them: the d of two
    /// reflections in Å and the angle between their reciprocal vectors, "14.1 6.9 88". May be
    /// given several times.
    #[arg(long, value_parser = row::<3>)]
    zone: Vec<[f64; 3]>,
    /// The same by the places of two peaks that span the zone: "6.2 12.8".
    #[arg(long, value_parser = row::<2>)]
    span: Vec<[f64; 2]>,
    /// Only refine this cell on the peaks and judge it, without a search: "a b c α β γ". May be
    /// given several times.
    #[arg(long = "try", value_parser = row::<6>)]
    given: Vec<[f64; 6]>,
    /// The same with every cell of a summary of CRYSFIRE (.sum).
    #[arg(long, value_name = "FILE")]
    try_file: Option<PathBuf>,
    /// The largest volume of a cell in Å³. Without it, it is found from where the peaks are densest.
    #[arg(long)]
    volume: Option<f64>,
    /// The smallest volume of a cell in Å³.
    #[arg(long)]
    least_volume: Option<f64>,
    /// The longest a, b and c in Å, of the setting in the list, or one number for all: "10,12,25".
    #[arg(long, value_delimiter = ',')]
    longest: Vec<f64>,
    /// The least and the greatest β of a monoclinic cell in degrees: "90,125".
    #[arg(long, value_delimiter = ',', num_args = 1..=2)]
    beta: Vec<f64>,
    /// Of a formula unit in g/mol: with the density, the cell holds a whole number of them.
    #[arg(long, requires = "density")]
    weight: Option<f64>,
    /// In g/cm³.
    #[arg(long, requires = "weight")]
    density: Option<f64>,
    /// By how much the density may be off, in g/cm³. A tenth of it without this.
    #[arg(long, requires = "density")]
    density_error: Option<f64>,
    /// The least M(N) of a cell in the list.
    #[arg(long, default_value_t = Options::default().merit)]
    merit: f64,
    /// Processors to use; 0 for all.
    #[arg(long, default_value_t = 0)]
    threads: usize,
    /// The search ends after so many minutes with what it has; 0 for no limit.
    #[arg(long, default_value_t = Index::MINUTES)]
    minutes: f64,
    /// How many of the first cells are compared by the whole pattern, with their space groups; 0
    /// for none.
    #[arg(long, default_value_t = FIRST)]
    compare: usize,
    /// Number of the cell whose lines are shown and which --lebail takes. Without it, the best of
    /// the comparison, or else the first.
    #[arg(long)]
    cell: Option<usize>,
    /// How many phases the peaks are of: after the first cell, one after another is looked for in
    /// the peaks that those before it do not explain.
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u8).range(1..=5))]
    phases: u8,
    /// Fit the pattern by Le Bail with this cell, or with those of all phases, and write the project with it. Fails when the
    /// file exists.
    #[arg(long, value_name = "PROJECT")]
    lebail: Option<PathBuf>,
    /// Hermann-Mauguin or Hall symbol for --lebail. Without it, the first group of the best row
    /// for this cell.
    #[arg(long, requires = "lebail")]
    group: Option<String>,
    /// Name of the phase that --lebail adds; that of the second one ends in 2.
    #[arg(long, default_value = "phase", requires = "lebail")]
    name: String,
}

pub fn named<T: Copy + Send + Sync + 'static, const N: usize>(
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

fn compared(project: &Project, compare: Compare) -> Result<JobStatus, Error> {
    let Reply::Started(job) = project.execute(Request::Compare(Box::new(compare)))? else {
        unreachable!("this request starts a job");
    };
    let status = job.wait();
    match &status.end {
        Some(End::Failed(reason)) => Err(reason.clone().into()),
        _ => Ok(status),
    }
}

fn table_of(compared: &Compared) {
    let [from, to] = compared.range;
    println!("== the first cells by the whole pattern, {from:.3} to {to:.3}");
    println!("cell   Rwp %  reflections  peaks left  a, b, c Å, α, β, γ °");
    for (index, tried) in compared.cells.iter().enumerate() {
        match tried {
            Ok(Tried {
                trial,
                rwp,
                reflections,
                foreign,
            }) => {
                let cell = trial.cell.map(|own| format!("{own:.4}"));
                println!(
                    "{:>4} {:>7.2} {reflections:>12} {:>11}  {}",
                    index + 1,
                    100.0 * rwp,
                    foreign.len(),
                    cell.join(" ")
                );
            }
            Err(reason) => println!("{:>4}  not compared: {reason}", index + 1),
        }
    }
    println!("cell  behind   Rwp %  reflections  space groups  (forbidden, but seen)");
    let (shown, left) = rows(compared);
    for own in shown {
        let groups = own.groups.iter().map(|own| &*own.symbol);
        let seen = (own.seen.first()).map(|own| {
            let [h, k, l] = own.hkl;
            format!("  ({h} {k} {l} by {:.0} esd)", own.signal)
        });
        println!(
            "{:>4} {:>7.1} {:>7.2} {:>12}  {}{}",
            own.cell + 1,
            own.behind,
            100.0 * own.rwp,
            own.reflections,
            groups.collect::<Vec<_>>().join(", "),
            seen.unwrap_or_default()
        );
    }
    if left > 0 {
        println!("and {left} rows that are farther behind");
    }
    for doubt in compared.doubts() {
        println!("NOTE: {doubt}");
    }
}

/// Whether the fit converged.
fn fitted(project: &Project, cells: Vec<AddCell>) -> Result<bool, Error> {
    let names: Vec<String> = cells.iter().map(|own| own.name.clone()).collect();
    for add in cells {
        project.execute(Request::AddCell(Box::new(add)))?;
    }
    let refine = Request::Refine {
        method: Fit::LeBail,
    };
    let Reply::Started(job) = project.execute(refine)? else {
        unreachable!("this request starts a job");
    };
    let (outcome, committed) = match job.wait().end {
        Some(End::Refined { outcome, committed }) => (outcome, committed),
        Some(End::Failed(reason)) => return Err(reason.into()),
        _ => unreachable!("the end of a refinement"),
    };
    println!("== Le Bail fit of {}", names.join(" and "));
    println!("Rwp {:.2} %", 100.0 * outcome.factors.rwp);
    let snapshot = project.snapshot();
    let own = snapshot
        .params
        .iter()
        .filter(|(_, own)| matches!(own.state, State::Free { .. }));
    for (parameter, own) in own.filter(|(parameter, _)| !parameter.contains("/background/")) {
        println!("  {parameter:<18} {:.6}", own.value);
    }
    if committed.is_none() {
        println!("NOT CONVERGED: the project keeps the values from before the fit");
    }
    Ok(committed.is_some())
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

fn row<const N: usize>(text: &str) -> Result<[f64; N], String> {
    let all: Result<Vec<f64>, _> = text.split_whitespace().map(str::parse).collect();
    let all = all.ok().and_then(|all| all.try_into().ok());
    all.ok_or_else(|| format!("{N} numbers with blanks between"))
}

fn found_by(cell: &Cell) -> String {
    if cell.methods.is_empty() {
        return "given".into();
    }
    let methods: Vec<&str> = cell.methods.iter().map(|own| method(*own)).collect();
    methods.join(", ")
}

fn limits(args: &Args) -> Result<Limits, Error> {
    Ok(Limits {
        volume: args.least_volume,
        longest: match args.longest[..] {
            [] => None,
            [all] => Some([all; 3]),
            [a, b, c] => Some([a, b, c]),
            _ => return Err("--longest takes one number or a, b and c".into()),
        },
        beta: match args.beta[..] {
            [] => None,
            [from, to] => Some([from, to]),
            _ => return Err("--beta takes the least and the greatest: 90,125".into()),
        },
        content: args
            .weight
            .zip(args.density)
            .map(|(weight, density)| Content {
                weight,
                density,
                within: args.density_error,
            }),
    })
}

/// The cell to go on with and its group, if any cell was found.
fn round(
    project: &Project,
    (pattern, places): (Option<&str>, Option<Places>),
    args: &Args,
    wanted: Option<usize>,
) -> Result<Option<(Trial, Option<String>)>, Error> {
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
        limits: limits(args)?,
        zones: Known {
            zones: args.zone.clone(),
            pairs: args.span.clone(),
        },
        merit: args.merit,
    };
    let mut given = args.given.clone();
    if let Some(path) = &args.try_file {
        given.extend(cells_of(path)?);
    }
    let index = Index {
        pattern: pattern.map(str::to_owned),
        places,
        options,
        cells: given,
        threads: args.threads,
        minutes: Some(args.minutes),
    };
    let found = searched(project, index)?;
    println!(
        "{} cells for the first {} peaks",
        found.cells.len(),
        found.lines
    );
    if !found.cells.is_empty() {
        println!("  n   rank      M      F  lines  volume Å³  system        a, b, c Å, α, β, γ °");
    }
    for (index, cell) in found.cells.iter().enumerate() {
        println!(
            "{:>3} {:>6.1} {:>6.1} {:>6.1}  {:>5} {:>10.2}  {:<12} {} {}  zero {:.4}  ({})",
            index + 1,
            cell.rank,
            cell.m,
            cell.f,
            format!("{}/{}", cell.explained, found.lines),
            cell.volume,
            system(cell.system),
            cell.lattice.letter(),
            constants(cell).join(" "),
            cell.zero,
            found_by(cell),
        );
    }
    if !found.zones.is_empty() {
        println!("zones: the d of two reflections in Å, the angle of their vectors, lines, odds");
    }
    for zone in &found.zones {
        let [one, two, angle] = zone.mesh();
        let (held, odds) = (zone.explained(), zone.rank);
        let of = found.lines;
        println!("    {one:>8.4} {two:>8.4} {angle:>7.3}  {held:>2}/{of}  {odds:>5.1}");
    }
    for doubt in found.doubts() {
        println!("NOTE: {doubt}");
    }
    if found.cells.is_empty() {
        return Ok(None);
    }
    let comparison = match (pattern, args.compare) {
        (None, _) | (_, 0) => None,
        (Some(pattern), count) => {
            let cells = found.cells.iter().take(count);
            let compare = Compare {
                pattern: Some(pattern.to_owned()),
                cells: cells.map(Into::into).collect(),
                threads: args.threads,
            };
            Some(compared(project, compare)?)
        }
    };
    let mut best = 1;
    if let Some(End::Compare { compared, .. }) =
        comparison.as_ref().and_then(|own| own.end.as_ref())
    {
        table_of(compared);
        best = compared.best().map_or(1, |own| own.cell + 1);
    }
    let number = wanted.unwrap_or(best);
    let index = number.checked_sub(1).filter(|n| *n < found.cells.len());
    let index = index.ok_or_else(|| format!("there is no cell {number}"))?;
    println!("== lines of cell {number}");
    lines_of(&found.cells[index]);
    let known = comparison.and_then(|own| own.cells().into_iter().nth(index).flatten());
    Ok(Some(
        known.unwrap_or_else(|| ((&found.cells[index]).into(), None)),
    ))
}

fn listed(args: &Args, kind: PlaceKind) -> Result<ExitCode, Error> {
    let text = std::fs::read_to_string(&args.input)
        .map_err(|error| format!("{}: {error}", args.input.display()))?;
    let mut places = Places::parse(kind, args.wavelength, &text)?;
    if places.errors.is_empty() {
        places.errors.extend(args.error);
    }
    let project = Project::new(Experiment {
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
        patterns: Vec::new(),
    })?;
    let found = round(&project, (None, Some(places)), args, args.cell)?;
    Ok(match found {
        Some(_) => ExitCode::SUCCESS,
        None => ExitCode::from(2),
    })
}

pub fn run(args: &Args) -> Result<ExitCode, Error> {
    if let Some(kind) = args.kind {
        return listed(args, kind);
    }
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
    let mut cells = Vec::new();
    for phase in 1..=args.phases {
        let first = phase == 1;
        if !first {
            println!("== phase {phase}, from the peaks that are left");
        }
        let wanted = args.cell.filter(|_| first);
        let Some((cell, group)) = round(&project, (Some(&pattern), None), args, wanted)? else {
            return Ok(ExitCode::from(2));
        };
        if phase < args.phases {
            project.execute(Request::EditPeaks {
                pattern: pattern.clone(),
                edit: PeakEdit::Rest { cell },
            })?;
        }
        let name = match first {
            true => args.name.clone(),
            false => format!("{}{phase}", args.name),
        };
        cells.push(AddCell {
            name,
            cell,
            group: args.group.clone().filter(|_| first).or(group),
            pattern: Some(pattern.clone()),
        });
    }
    let Some(path) = args.lebail.clone() else {
        return Ok(ExitCode::SUCCESS);
    };
    let converged = fitted(&project, cells)?;
    project.execute(Request::Save { path })?;
    Ok(match converged {
        true => ExitCode::SUCCESS,
        false => ExitCode::from(2),
    })
}
