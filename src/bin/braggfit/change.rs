//! `braggfit pattern`.

use std::path::{Path, PathBuf};

use braggfit::cli::input::Error;
use braggfit::cli::{open, println};
use braggfit::project::area::{Area, Limits};
use braggfit::project::change::{Adjust, Change, Ground, Layout, Scale, Source};
use braggfit::project::is_project;
use braggfit::project::peaks::Smoothing;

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
    /// The points moved, cut to a range, smoothed, freed of a background, scaled and brought to
    /// equal steps: what is asked for, in this order
    Adjust {
        #[command(flatten)]
        of: Of,
        /// Places times this
        #[arg(long, default_value_t = 1.0)]
        stretch: f64,
        /// Added to the places: Z1[,Z2[,Z3]] for z1 + z2 cos θ + z3 sin θ
        #[arg(long, allow_hyphen_values = true, value_parser = shift, default_value = "0")]
        shift: Shift,
        /// The range that is kept, on the moved axis
        #[arg(long, allow_hyphen_values = true)]
        from: Option<f64>,
        #[arg(long)]
        to: Option<f64>,
        /// polynomial or fourier, with a number of points
        #[arg(long, value_parser = crate::peaks::smoothing)]
        smooth: Option<Smoothing>,
        /// Take off the background found in so many parts of the range
        #[arg(long, value_name = "PARTS")]
        background: Option<usize>,
        /// Take off the lines between the points of this data file
        #[arg(long, value_name = "FILE", conflicts_with = "background")]
        background_file: Option<PathBuf>,
        /// Values times this
        #[arg(long, default_value_t = 1.0)]
        factor: f64,
        /// Added to the values
        #[arg(long, allow_hyphen_values = true, default_value_t = 0.0)]
        offset: f64,
        /// Bring the points to equal steps, each the mean over its step
        #[arg(long)]
        step: Option<f64>,
        #[command(flatten)]
        to_file: To,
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
    /// How a data file is laid out, if it does not say it: fullprof:INS[,BANK] with FullProf's
    /// number of the format, gsas-times:BANK, or columns:X,Y[,SIGMA] counted from 1
    #[arg(long = "as", value_name = "LAYOUT", conflicts_with_all = ["frame", "pattern"])]
    layout: Option<Layout>,
}

#[derive(Clone, Copy)]
pub struct Shift([f64; 3]);

fn shift(text: &str) -> Result<Shift, String> {
    let numbers = text.split(',').map(|own| own.trim().parse::<f64>());
    let numbers = numbers.collect::<Result<Vec<_>, _>>();
    let numbers = numbers.ok().filter(|own| own.len() < 4);
    let numbers = numbers.ok_or("a shift is Z1[,Z2[,Z3]]")?;
    let mut shift = [0.0; 3];
    shift[..numbers.len()].copy_from_slice(&numbers);
    Ok(Shift(shift))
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
            return Ok(match self.layout {
                Some(layout) => Source::laid_out(&self.file, layout)?,
                None => Source::read(&self.file, self.frame)?,
            });
        }
        if self.layout.is_some() {
            return Err("only a data file is laid out in a way of its own".into());
        }
        let snapshot = open(&self.file)?.1.snapshot();
        let name = braggfit::mcp::view::pattern_name(&snapshot, self.pattern.as_deref())?;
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
        Asked::Adjust {
            of,
            stretch,
            shift,
            from,
            to,
            smooth,
            background,
            background_file,
            factor,
            offset,
            step,
            to_file,
        } => {
            let found = background.map(Ground::Found);
            let asked = Adjust {
                stretch: *stretch,
                shift: shift.0,
                from: *from,
                to: *to,
                smoothing: *smooth,
                background: found.or_else(|| background_file.clone().map(Ground::File)),
                factor: *factor,
                offset: *offset,
                step: *step,
            };
            (Change::Adjust(asked), of, to_file)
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
