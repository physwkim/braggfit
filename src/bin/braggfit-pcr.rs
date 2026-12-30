use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use braggfit::cli::{eprintln, println};
use braggfit::pcr::Pcr;
use braggfit::project::control::{self, Beside, Geometry, Options, Place};
use clap::{Parser, Subcommand, ValueEnum};

/// That of the system gives the many large columns of an evaluation back to the kernel each time.
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// Reads FullProf control files (PCR) and converts them.
#[derive(Parser)]
#[command(name = "braggfit-pcr", version)]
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
    /// Write a project of BraggFit: project.toml, data.xye and a CIF per phase. The files a control
    /// file needs (.irf, .cor, .bac, .shp, .hkl) are looked for beside it. A crystal file (.cfl) that
    /// asks GLOpSAnn for a search becomes a project for `braggfit search`, one with the patterns of a
    /// Pawley refinement a project for `braggfit lebail`, one of MolPDF with a measured G(r) a project
    /// for `braggfit rietveld`.
    Convert {
        pcr: PathBuf,
        /// The data file, in the format the control file names; without it, the one beside the
        /// control file with the name that is given there, or with the name of the control file.
        /// Of several patterns, one for each in their order.
        #[arg(long)]
        data: Vec<PathBuf>,
        /// Look for no data: without a file the observed intensities are zero.
        #[arg(long)]
        no_data: bool,
        /// Directory for the project, made if it is not there.
        #[arg(long)]
        out: PathBuf,
        /// Only this pattern, from 1; without it all that are switched on, together.
        #[arg(long)]
        pattern: Option<usize>,
        /// Goniometer radius in mm.
        #[arg(long)]
        radius: Option<f64>,
        /// How the specimen was held; without it, what the control file shows of it.
        #[arg(long)]
        geometry: Option<GeometryName>,
        /// Temperature of the sample in K, for restraints that depend on it; without it, that of
        /// the data file.
        #[arg(long)]
        temperature: Option<f64>,
        /// The table that scripts/fetch-magnetic-form-factors.sh makes, for phases with moments; it
        /// is copied into the project.
        #[arg(long)]
        magnetic_form_factors: Option<PathBuf>,
        /// Leave out, with a note, what a project cannot hold.
        #[arg(long)]
        drop_unsupported: bool,
    },
}

#[derive(Clone, Copy, ValueEnum)]
enum GeometryName {
    Plate,
    Capillary,
}

fn main() -> ExitCode {
    match Args::parse().command {
        Command::Check { paths } => check(&paths),
        Command::Convert {
            pcr,
            data,
            no_data,
            out,
            pattern,
            radius,
            geometry,
            temperature,
            magnetic_form_factors,
            drop_unsupported,
        } => {
            let options = Options {
                pattern,
                radius_mm: radius,
                drop_unsupported,
            };
            let beside = Beside {
                data: &data,
                seek: !no_data,
                magnetic_form_factors: magnetic_form_factors.as_deref(),
                table_with: "--magnetic-form-factors",
                place: Place::Before,
                geometry: geometry.map(|given| match given {
                    GeometryName::Plate => Geometry::Plate,
                    GeometryName::Capillary => Geometry::Capillary,
                }),
                temperature,
            };
            match write_project(&pcr, beside, &out, &options) {
                Ok(()) => ExitCode::SUCCESS,
                Err(error) => {
                    eprintln!("{error}");
                    ExitCode::FAILURE
                }
            }
        }
    }
}

fn write_project(
    path: &Path,
    beside: Beside<'_>,
    out: &Path,
    options: &Options,
) -> Result<(), String> {
    let done = control::convert(path, &path.display().to_string(), beside, options)?;
    let write = |file: &Path, text: &str| {
        std::fs::write(file, text).map_err(|error| format!("{}: {error}", file.display()))
    };
    std::fs::create_dir_all(out).map_err(|error| format!("{}: {error}", out.display()))?;
    for (file, text) in &done.files {
        write(&out.join(file), text)?;
    }
    if !done.notes.is_empty() {
        println!("{}", done.notes.join("\n"));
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
        let text = match braggfit::io::text(file) {
            Ok(text) => text,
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
