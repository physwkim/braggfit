//! `hrpd search`.

use std::path::PathBuf;
use std::process::ExitCode;

use hrpd_cli::input::{Error, Input};
use hrpd_cli::{open, open_to_search, print, println, search_of};
use hrpd_engine::IntensityList;
use hrpd_project::search::Found;
use hrpd_project::{Command as Request, End, Method, Project, Reply, Search};

use crate::{factors, note_missing_factors, of_engine, stages};

#[derive(clap::Args)]
pub struct Args {
    /// Its stages come first, as Le Bail fits. Without [data] it needs a list of intensities.
    input: PathBuf,
    /// TOML file with the fields of [search], in place of that of the input. A saved project has none.
    #[arg(long)]
    settings: Option<PathBuf>,
    #[arg(long)]
    runs: Option<usize>,
    #[arg(long)]
    seed: Option<u64>,
    /// Save the project (.h5 or .json) with a solution taken over. Its positions stay fixed.
    #[arg(long)]
    save: Option<PathBuf>,
    /// Number of that solution in the list.
    #[arg(long, default_value_t = 1, requires = "save")]
    take: usize,
}

fn begin(args: &Args) -> Result<(Option<Input>, Project, Search), Error> {
    let settings = |own: Option<Search>| -> Result<Search, Error> {
        let mut search = match &args.settings {
            None => search_of(&args.input, own.unwrap_or_default()),
            Some(path) => {
                let of_file =
                    |error: &dyn std::fmt::Display| format!("{}: {error}", path.display());
                let text = hrpd_io::text(path).map_err(|error| of_file(&error))?;
                let search = toml::from_str(&text).map_err(|error| of_file(&error))?;
                search_of(path, search)
            }
        };
        search.options.runs = args.runs.unwrap_or(search.options.runs);
        search.options.seed = args.seed.unwrap_or(search.options.seed);
        Ok(search)
    };
    if !hrpd_project::is_project(&args.input) {
        let search = settings(Input::read(&args.input)?.search)?;
        let (input, project) = open_to_search(&args.input, Some(&search))?;
        return Ok((Some(input), project, search));
    }
    let (_, project) = open(&args.input)?;
    Ok((None, project, settings(None)?))
}

fn searched(project: &Project, search: Search) -> Result<std::sync::Arc<Found>, Error> {
    let Reply::Started(job) = project.execute(Request::Search(Box::new(search)))? else {
        unreachable!("this request starts a job");
    };
    let mut seen = 0;
    loop {
        let status = job.wait_beyond(seen);
        for run in &status.runs[seen..] {
            seen += 1;
            println!(
                "{seen} of {}  run {}: cost {:.4}  ({} temperatures)",
                status.run_count,
                run.number + 1,
                run.cost,
                run.temperatures
            );
        }
        match status.end {
            None => {}
            Some(End::Search { found, .. }) => return Ok(found),
            Some(End::Failed(reason)) => return Err(reason.into()),
            Some(_) => unreachable!("the end of a search"),
        }
    }
}

pub fn run(args: &Args) -> Result<ExitCode, Error> {
    let (input, project, search) = begin(args)?;
    if !project.snapshot().has_data() && args.save.is_some() {
        return Err("without [data] there is no project to save".into());
    }
    note_missing_factors(&project);
    let staged = input.as_ref().filter(|input| !input.stages.is_empty());
    let fitted = staged.is_none() || !search.needs_fit(&project.snapshot())?;
    let snapshot = project.snapshot();
    let mut patterns = snapshot.experiment.patterns.iter();
    if !fitted && let Some(list) = patterns.find(|own| IntensityList::of(&own.setup).is_some()) {
        return Err(format!(
            "the stages are Le Bail fits, and {} is a list of intensities, which has none: fit \
             the other patterns in an input without it, enter the values under [parameters] here \
             and leave out the stages",
            list.name
        )
        .into());
    }
    if !fitted && !stages(staged, &project, Method::LeBail, None, |_| Ok(()))? {
        return Ok(ExitCode::from(2));
    }
    let atoms_stay = (search.moments.as_ref()).is_some_and(|own| !own.atoms);
    let found = searched(&project, search)?;
    of_engine(&found.warnings, &project.snapshot().experiment);
    let several = found.patterns.len() > 1;
    for own in &found.patterns {
        if several {
            print!("{}, weight {}: ", own.pattern, own.weight);
        }
        if let Some(of_fit) = &own.factors {
            print!("Le Bail fit: ");
            factors(of_fit);
        }
        println!("{} intensities", own.observed);
    }
    let unit = if atoms_stay { "μB" } else { "Å" };
    for (index, candidate) in found.candidates.iter().enumerate() {
        println!(
            "== solution {}: {} of {} runs  cost {:.4}  spread {:.3} {unit}",
            index + 1,
            candidate.runs.len(),
            found.runs.len(),
            candidate.cost,
            candidate.spread
        );
        for (pattern, misfit) in found.misfits(candidate) {
            println!("  {pattern}: cost {misfit:.4}");
        }
        for (label, [x, y, z]) in &candidate.atoms {
            println!("  {label:<6} x {x:.5} y {y:.5} z {z:.5}");
        }
        for one in &candidate.moments {
            let largest = one.largest.map(|own| format!("  largest {own:.3} μB"));
            println!("  {}{}", one.name, largest.unwrap_or_default());
            for (name, value) in &one.values {
                println!("    {name:<8} {value:.4}");
            }
        }
    }
    if let Some(path) = args.save.clone() {
        let chosen = args.take.checked_sub(1);
        let chosen = chosen.and_then(|index| found.candidates.get(index));
        let chosen = chosen.ok_or_else(|| format!("there is no solution {}", args.take))?;
        project.execute(Request::TakeSolution(chosen.solved.clone()))?;
        project.execute(Request::Save { path })?;
    }
    let repeated = (found.candidates.first()).is_some_and(|best| best.runs.len() > 1);
    if !repeated {
        println!("NOT REPEATED: a single run ended at the best solution; try more runs or cycles");
    }
    Ok(if repeated {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(2)
    })
}
