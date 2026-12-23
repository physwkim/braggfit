use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Parser, Subcommand};
use hrpd_pcr::{Background, Data, Input, Issue, IssueKind, Options, Pattern, Pcr, convert_with};

/// Reads FullProf control files (PCR) and converts them.
#[derive(Parser)]
#[command(version)]
struct Args {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Read files, or all below a directory, and say which can be read and why not.
    Check {
        #[arg(required = true)]
        paths: Vec<PathBuf>,
    },
    /// Write a project of hrpd: project.toml, data.xye and a CIF per phase. The files a control
    /// file needs (.irf, .bac, .shp, .hkl) are looked for beside it.
    Convert {
        pcr: PathBuf,
        /// The data file, in the format the control file names; without it the observed
        /// intensities are zero. Of several patterns, one for each in their order.
        #[arg(long)]
        data: Vec<PathBuf>,
        /// Directory for the project, made if it is not there.
        #[arg(long)]
        out: PathBuf,
        /// Only this pattern, from 1; without it all that are switched on, together.
        #[arg(long)]
        pattern: Option<usize>,
        /// Goniometer radius in mm.
        #[arg(long)]
        radius: Option<f64>,
        /// The table that scripts/fetch-magnetic-form-factors.sh makes, for phases with moments; it
        /// is copied into the project.
        #[arg(long)]
        magnetic_form_factors: Option<PathBuf>,
        /// Leave out, with a note, what a project cannot hold.
        #[arg(long)]
        drop_unsupported: bool,
    },
}

fn main() -> ExitCode {
    match Args::parse().command {
        Command::Check { paths } => check(&paths),
        Command::Convert {
            pcr,
            data,
            out,
            pattern,
            radius,
            magnetic_form_factors,
            drop_unsupported,
        } => {
            let options = Options {
                pattern,
                radius_mm: radius,
                drop_unsupported,
            };
            match write_project(
                &pcr,
                &data,
                magnetic_form_factors.as_deref(),
                &out,
                &options,
            ) {
                Ok(()) => ExitCode::SUCCESS,
                Err(error) => {
                    eprintln!("{error}");
                    ExitCode::FAILURE
                }
            }
        }
    }
}

fn read(path: &Path) -> Result<String, String> {
    match std::fs::read(path) {
        Ok(bytes) => Ok(String::from_utf8_lossy(&bytes).into_owned()),
        Err(error) => Err(format!("{}: {error}", path.display())),
    }
}

fn input(
    pattern: &Pattern,
    phases: usize,
    pcr: &Path,
    data: Option<&Path>,
) -> Result<Input, String> {
    let named = |path: &Path, parsed: Result<Data, Issue>| {
        parsed.map_err(|issue| format!("{}: {issue}", path.display()))
    };
    let mut input = Input::default();
    if pattern.list.is_some() {
        input.list = data.map(read).transpose()?;
    } else if let Some(data) = data {
        let format = pattern.output.item.ins;
        input.data = Some(named(data, Data::parse(&read(data)?, format))?);
    }
    if let Some(name) = &pattern.resolution {
        let path = pcr.with_file_name(&name.item);
        if path.is_file() {
            input.resolution = Some(read(&path)?);
        }
    }
    if let Background::File(_) | Background::Filter(_) = pattern.background {
        let places = [Some(pcr), data].into_iter().flatten();
        let path = places
            .map(|p| p.with_extension("bac"))
            .find(|p| p.is_file());
        if let Some(path) = path {
            input.background = Some(named(&path, Data::parse_background(&read(&path)?))?);
        }
    }
    let shapes = [pcr.with_extension("shp"), pcr.with_file_name("global.shp")];
    if let Some(path) = shapes.iter().find(|path| path.is_file()) {
        input.profile = Some(read(path)?);
    }
    let stem = pcr.file_stem().unwrap_or_default().to_string_lossy();
    for number in 1..=phases {
        let names = [stem.as_ref(), "hkl", "HKL"].map(|name| format!("{name}{number}.hkl"));
        let mut paths = names.iter().map(|name| pcr.with_file_name(name));
        if let Some(path) = paths.find(|path| path.is_file()) {
            input.intensities.insert(number, read(&path)?);
        }
    }
    Ok(input)
}

fn write_project(
    path: &Path,
    data: &[PathBuf],
    form_factors: Option<&Path>,
    out: &Path,
    options: &Options,
) -> Result<(), String> {
    let name = path.display();
    let listed = |issues: &[Issue]| {
        let lines = issues.iter().map(|issue| {
            let remedy = match issue.kind {
                IssueKind::FormFactorTableMissing => "; give it with --magnetic-form-factors",
                IssueKind::FormFactorTableUnfit => ", given with --magnetic-form-factors",
                IssueKind::Other => "",
            };
            format!("{name}: {issue}{remedy}")
        });
        lines.collect::<Vec<_>>().join("\n")
    };
    let reading = Pcr::parse(&read(path)?).map_err(|issue| listed(&[issue]))?;
    let chosen = (options.patterns(&reading.pcr)).map_err(|issue| listed(&[issue]))?;
    if data.len() > chosen.len() {
        let (files, patterns) = (data.len(), chosen.len());
        return Err(format!(
            "{name}: {files} data files for {patterns} patterns"
        ));
    }
    let inputs = chosen.iter().enumerate().map(|(place, &index)| {
        let data = data.get(place).map(PathBuf::as_path);
        input(
            &reading.pcr.patterns[index],
            reading.pcr.phases.len(),
            path,
            data,
        )
    });
    let mut inputs = inputs.collect::<Result<Vec<_>, _>>()?;
    if let Some(path) = form_factors {
        let table = read(path)?;
        for input in &mut inputs {
            input.magnetic_form_factors = Some(table.clone());
        }
    }
    let done = convert_with(&reading.pcr, &inputs, options).map_err(|issues| listed(&issues))?;
    let write = |file: &Path, text: &str| {
        std::fs::write(file, text).map_err(|error| format!("{}: {error}", file.display()))
    };
    std::fs::create_dir_all(out).map_err(|error| format!("{}: {error}", out.display()))?;
    for (file, text) in &done.files {
        write(&out.join(file), text)?;
    }
    let notes = [reading.remarks, done.notes].concat();
    if !notes.is_empty() {
        println!("{}", listed(&notes));
    }
    Ok(())
}

/// The control files below `path`, or `path` itself when it is a file.
fn collect(path: &Path, files: &mut Vec<PathBuf>) -> std::io::Result<()> {
    if !path.is_dir() {
        files.push(path.to_owned());
        return Ok(());
    }
    for entry in std::fs::read_dir(path)? {
        let entry = entry?;
        let path = entry.path();
        let is_pcr = path
            .extension()
            .is_some_and(|e| e.eq_ignore_ascii_case("pcr"));
        // Links are not followed, so that a loop of them ends.
        if entry.file_type()?.is_dir() {
            collect(&path, files)?;
        } else if is_pcr {
            files.push(path);
        }
    }
    Ok(())
}

fn check(paths: &[PathBuf]) -> ExitCode {
    let mut files = Vec::new();
    for path in paths {
        if let Err(error) = collect(path, &mut files) {
            eprintln!("{}: {error}", path.display());
            return ExitCode::from(2);
        }
    }
    files.sort();
    let mut outcomes: BTreeMap<String, usize> = BTreeMap::new();
    let mut failed = false;
    for file in &files {
        let name = file.display();
        let text = match std::fs::read(file) {
            Ok(bytes) => String::from_utf8_lossy(&bytes).into_owned(),
            Err(error) => {
                println!("{name}: {error}");
                failed = true;
                continue;
            }
        };
        let outcome = match Pcr::parse(&text) {
            Ok(reading) => {
                for remark in &reading.remarks {
                    println!("{name}: {remark}");
                }
                match Pcr::parse(&reading.pcr.to_string()) {
                    Ok(again) if again.pcr == reading.pcr => "read".to_owned(),
                    Ok(_) => {
                        println!("{name}: reads differently after printing");
                        failed = true;
                        "lost in printing".to_owned()
                    }
                    Err(issue) => {
                        println!("{name}: cannot be read after printing: {issue}");
                        failed = true;
                        "lost in printing".to_owned()
                    }
                }
            }
            Err(issue) => {
                println!("{name}: {issue}");
                format!("rejected: {}: {}", issue.item, issue.reason)
            }
        };
        *outcomes.entry(outcome).or_default() += 1;
    }
    println!("{} files", files.len());
    for (outcome, count) in &outcomes {
        println!("{count:6}  {outcome}");
    }
    if failed {
        ExitCode::FAILURE
    } else {
        ExitCode::SUCCESS
    }
}
