use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Parser, Subcommand};
use hrpd_pcr::{Data, Issue, Options, Pcr, convert};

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
    /// Write a project of hrpd: project.toml, data.xye and a CIF per phase.
    Convert {
        pcr: PathBuf,
        /// The data file, in the format the control file names; without it the observed
        /// intensities are zero.
        #[arg(long)]
        data: Option<PathBuf>,
        /// Directory for the project, made if it is not there.
        #[arg(long)]
        out: PathBuf,
        /// Which pattern, from 1.
        #[arg(long)]
        pattern: Option<usize>,
        /// Goniometer radius in mm.
        #[arg(long)]
        radius: Option<f64>,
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
            drop_unsupported,
        } => {
            let options = Options {
                pattern,
                radius_mm: radius,
                drop_unsupported,
            };
            match write_project(&pcr, data.as_deref(), &out, &options) {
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

fn write_project(
    path: &Path,
    data: Option<&Path>,
    out: &Path,
    options: &Options,
) -> Result<(), String> {
    let name = path.display();
    let listed = |issues: &[Issue]| {
        let lines = issues.iter().map(|issue| format!("{name}: {issue}"));
        lines.collect::<Vec<_>>().join("\n")
    };
    let reading = Pcr::parse(&read(path)?).map_err(|issue| listed(&[issue]))?;
    let observed = match data {
        Some(data) => {
            let patterns = &reading.pcr.patterns;
            let pattern = patterns.get(options.pattern.map_or(0, |n| n.saturating_sub(1)));
            let format = pattern.map_or(0, |p| p.output.item.ins);
            let parsed = Data::parse(&read(data)?, format);
            Some(parsed.map_err(|issue| format!("{}: {issue}", data.display()))?)
        }
        None => None,
    };
    let done =
        convert(&reading.pcr, observed.as_ref(), options).map_err(|issues| listed(&issues))?;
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
