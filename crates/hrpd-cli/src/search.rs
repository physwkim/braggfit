//! `hrpd search`.

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use hrpd_cli::input::{Error, Input};
use hrpd_cli::open;
use hrpd_project::search::Found;
use hrpd_project::{Command as Request, End, Method, Project, Reply, Search};

use crate::{factors, note_missing_anomalous, stages};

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
    /// Save the project with a solution taken over. Its positions stay fixed.
    #[arg(long)]
    save: Option<PathBuf>,
    /// Number of that solution in the list.
    #[arg(long, default_value_t = 1, requires = "save")]
    take: usize,
}

fn folder(path: &Path) -> &Path {
    path.parent().unwrap_or_else(|| Path::new("."))
}

/// The project, whether it has a pattern of its own, and what to search.
fn begin(args: &Args) -> Result<(Option<Input>, Project, bool, Search), Error> {
    let settings = |own: Option<Search>| -> Result<Search, Error> {
        let (mut search, folder) = match &args.settings {
            None => (own.unwrap_or_default(), folder(&args.input)),
            Some(path) => {
                let of_file =
                    |error: &dyn std::fmt::Display| format!("{}: {error}", path.display());
                let text = std::fs::read_to_string(path).map_err(|error| of_file(&error))?;
                let search = toml::from_str(&text).map_err(|error| of_file(&error))?;
                (search, folder(path))
            }
        };
        if let Some(list) = &mut search.intensities {
            *list = folder.join(&*list);
        }
        search.options.runs = args.runs.unwrap_or(search.options.runs);
        search.options.seed = args.seed.unwrap_or(search.options.seed);
        Ok(search)
    };
    if (args.input.extension()).is_none_or(|extension| extension != "json") {
        let search = settings(Input::read(&args.input)?.search)?;
        if search.intensities.is_some()
            && let Some(bare) = Input::read(&args.input)?.without_data()
        {
            let project = bare.project(folder(&args.input))?;
            return Ok((None, project, false, search));
        }
        let (input, project) = open(&args.input)?;
        return Ok((input, project, true, search));
    }
    let (_, project) = open(&args.input)?;
    Ok((None, project, true, settings(None)?))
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
    let (input, project, measured, search) = begin(args)?;
    if !measured && args.save.is_some() {
        return Err("without [data] there is no project to save".into());
    }
    note_missing_anomalous(&project);
    let staged = input.as_ref().filter(|input| !input.stages.is_empty());
    let fitted = staged.is_none() || !search.needs_fit(&project.snapshot())?;
    if !fitted && !stages(staged, &project, Method::LeBail, |_| Ok(()))? {
        return Ok(ExitCode::from(2));
    }
    let found = searched(&project, search)?;
    for warning in &found.warnings {
        println!("warning: {warning}");
    }
    if let Some(of_fit) = &found.factors {
        print!("Le Bail fit: ");
        factors(of_fit);
    }
    println!("{} intensities", found.observed);
    for (index, candidate) in found.candidates.iter().enumerate() {
        println!(
            "== solution {}: {} of {} runs  cost {:.4}  spread {:.3} Å",
            index + 1,
            candidate.runs.len(),
            found.runs.len(),
            candidate.cost,
            candidate.spread
        );
        for (label, [x, y, z]) in &candidate.atoms {
            println!("  {label:<6} x {x:.5} y {y:.5} z {z:.5}");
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
