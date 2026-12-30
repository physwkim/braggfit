//! `braggfit combine`.

use std::path::PathBuf;

use braggfit::cli::input::Error;
use braggfit::cli::println;
use braggfit::project::Frames;
use braggfit::project::combine::{Combination, How, Scaling};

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
    /// The counts of the beam monitor of each pattern, in their order, to scale all to the same
    /// one: "1000,1200"
    #[arg(
        long,
        value_delimiter = ',',
        allow_hyphen_values = true,
        conflicts_with = "factors"
    )]
    monitors: Vec<f64>,
    /// The monitor count they are scaled to; the mean of all without it
    #[arg(long, requires = "monitors", allow_hyphen_values = true)]
    monitor_to: Option<f64>,
    /// The new data file: .h5 keeps the wavelength and what else NXazint1d files say, another
    /// name gives text (.xye)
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
        scaling: if args.monitors.is_empty() {
            Scaling::Factors(args.factors.clone())
        } else {
            Scaling::Monitors {
                counts: args.monitors.clone(),
                to: args.monitor_to,
            }
        },
    };
    let made = asked.run()?;
    made.write(&args.out)?;
    println!("wrote {}: {}", args.out.display(), made.title);
    for note in &made.notes {
        println!("note: {note}");
    }
    Ok(())
}
