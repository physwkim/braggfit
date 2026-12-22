use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Parser, Subcommand};
use hrpd_pcr::Pcr;

/// Reads FullProf control files (PCR).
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
}

fn main() -> ExitCode {
    match Args::parse().command {
        Command::Check { paths } => check(&paths),
    }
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
