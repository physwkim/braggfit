//! `hrpd pattern`.

use std::path::{Path, PathBuf};

use hrpd_cli::input::Error;
use hrpd_cli::{open, println};
use hrpd_project::area::{Area, Limits};
use hrpd_project::change::{Change, Scale, Source};
use hrpd_project::is_project;
use hrpd_project::peaks::Smoothing;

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
    /// The same points over another axis: 2θ, time of flight, energy, d, Q, 1/d or sin θ/λ
    ///
    /// An axis is angle:WAVELENGTH[,ZERO], time:DIFC[,ZERO[,DIFA[,DIFB]]], energy:2THETA, d, Q, s
    /// (1/d) or stl (sin θ/λ), with Å, degrees, µs and keV
    Convert {
        #[command(flatten)]
        of: Of,
        /// The axis of the data, if they do not say it: a project and an NXazint1d file do
        #[arg(long)]
        from: Option<Scale>,
        #[arg(long = "to", value_name = "AXIS")]
        scale: Scale,
        #[command(flatten)]
        to: To,
    },
    /// The efficiency of the detector at every point, from a measurement that ought to be smooth:
    /// each value by the smoothed one
    Efficiency {
        #[command(flatten)]
        of: Of,
        /// polynomial or fourier, with a number of points that is wider than what is to stay
        #[arg(long, value_parser = crate::peaks::smoothing, default_value = "polynomial:101")]
        smooth: Smoothing,
        #[command(flatten)]
        to: To,
    },
    /// The points divided by the efficiency of the detector
    Correct {
        #[command(flatten)]
        of: Of,
        /// A data file with the same x axis, whose values are efficiencies; between its points
        /// they lie on lines
        #[arg(long)]
        efficiency: PathBuf,
        #[command(flatten)]
        to: To,
    },
    /// The area between two places, above a straight background, with its place and width
    Integrate {
        #[command(flatten)]
        of: Of,
        /// On the x axis of the data; without it from the first point
        #[arg(long)]
        from: Option<f64>,
        #[arg(long)]
        to: Option<f64>,
        /// The background is the line through the means of so many points at each limit; 0 for
        /// none
        #[arg(long, default_value_t = 3)]
        ends: usize,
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
        Asked::Convert {
            of,
            from,
            scale,
            to,
        } => {
            let (from, scale) = (*from, *scale);
            (Change::Convert { from, to: scale }, of, to)
        }
        Asked::Efficiency { of, smooth, to } => {
            let smoothing = *smooth;
            (Change::Efficiency { smoothing }, of, to)
        }
        Asked::Correct { of, efficiency, to } => {
            let by = efficiency.clone();
            (Change::Correct { by }, of, to)
        }
        Asked::Integrate { of, from, to, ends } => {
            let (from, to, ends) = (*from, *to, *ends);
            return integrate(of, Limits { from, to, ends });
        }
    };
    let made = change.run(&of.source()?)?;
    made.write(&to.out)?;
    println!("wrote {}: {}", to.out.display(), made.title);
    for note in &made.notes {
        println!("note: {note}");
    }
    Ok(())
}

fn integrate(of: &Of, limits: Limits) -> Result<(), Error> {
    let area = limits.area(&of.source()?)?;
    let Area {
        from, to, points, ..
    } = area;
    println!("{}: {points} points from {from} to {to}", area.of);
    for (what, value) in area.lines() {
        println!("  {what:<17}  {value}");
    }
    for note in &area.notes {
        println!("note: {note}");
    }
    Ok(())
}
