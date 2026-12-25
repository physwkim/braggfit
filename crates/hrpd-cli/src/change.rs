//! `hrpd pattern`.

use std::path::{Path, PathBuf};

use hrpd_cli::input::Error;
use hrpd_cli::{open, println};
use hrpd_project::change::{Change, Source};
use hrpd_project::is_project;

#[derive(clap::Subcommand)]
pub enum Asked {
    /// The slope at every point, from a parabola through the points around it
    Derivative {
        #[command(flatten)]
        of: Of,
        /// How many points the parabola is fitted to: an odd number, 3 or more. More points give
        /// less noise and flatter peaks
        #[arg(long, default_value_t = 3)]
        points: usize,
        #[command(flatten)]
        to: To,
    },
}

#[derive(clap::Args)]
pub struct Of {
    /// A data file, or an input file (.toml) or a project whose measured pattern is meant
    file: PathBuf,
    /// Of an NXazint1d file with several frames, from 1
    #[arg(long)]
    frame: Option<usize>,
    /// Of an input file or a project with several patterns
    #[arg(long, conflicts_with = "frame")]
    pattern: Option<String>,
}

#[derive(clap::Args)]
pub struct To {
    /// The new data file, as text (.xye)
    #[arg(long)]
    out: PathBuf,
}

impl Of {
    fn source(&self) -> Result<Source, Error> {
        let input = |path: &Path| path.extension().is_some_and(|own| own == "toml");
        if !(is_project(&self.file) || input(&self.file)) {
            if self.pattern.is_some() {
                return Err("a data file has one pattern, without a name".into());
            }
            return Ok(Source::read(&self.file, self.frame)?);
        }
        let snapshot = open(&self.file)?.1.snapshot();
        let name = hrpd_mcp::view::pattern_name(&snapshot, self.pattern.as_deref())?;
        Ok(Source::of(&snapshot, &name)?)
    }
}

pub fn run(asked: &Asked) -> Result<(), Error> {
    let (change, of, to) = match asked {
        Asked::Derivative { of, points, to } => (Change::Derivative { points: *points }, of, to),
    };
    let made = change.run(&of.source()?)?;
    made.write(&to.out)?;
    println!("wrote {}: {}", to.out.display(), made.title);
    for note in &made.notes {
        println!("note: {note}");
    }
    Ok(())
}
