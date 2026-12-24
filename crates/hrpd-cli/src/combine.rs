//! `hrpd combine`.

use std::path::PathBuf;

use hrpd_cli::input::Error;
use hrpd_cli::println;
use hrpd_project::Frames;
use hrpd_project::combine::{Combination, How};

#[derive(clap::Args)]
pub struct Args {
    how: Word,
    /// Two or more, or one NXazint1d file with several frames
    #[arg(required = true)]
    files: Vec<PathBuf>,
    /// Of each NXazint1d file with more than one frame: all (the default), 3, "2 to 9" or
    /// "1 to 500 by 10"
    #[arg(long)]
    frames: Option<Frames>,
    /// What each pattern is multiplied by first, in their order: "1,0.5"
    #[arg(long, value_delimiter = ',', allow_hyphen_values = true)]
    factors: Vec<f64>,
    /// The new data file
    #[arg(long)]
    out: PathBuf,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum Word {
    Sum,
    Mean,
    /// The first less the second
    Difference,
}

pub fn run(args: &Args) -> Result<(), Error> {
    let asked = Combination {
        files: args.files.clone(),
        frames: args.frames,
        how: match args.how {
            Word::Sum => How::Sum,
            Word::Mean => How::Mean,
            Word::Difference => How::Difference,
        },
        factors: args.factors.clone(),
    };
    let made = asked.run()?;
    let failed = |error| format!("{}: {error}", args.out.display());
    std::fs::write(&args.out, made.text()).map_err(failed)?;
    println!("wrote {}: {}", args.out.display(), made.title);
    for note in &made.notes {
        println!("note: {note}");
    }
    Ok(())
}
