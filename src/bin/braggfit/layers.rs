//! `braggfit layers`

use std::path::PathBuf;
use std::sync::Arc;

use braggfit::cli::input::Error;
use braggfit::cli::{open, print, println};
use braggfit::mcp::layers::{self, DRAWN, Draw, Image, Net, Of, Rod, Structure};
use braggfit::project::Snapshot;

#[derive(Clone, clap::Args)]
pub struct Whose {
    input: PathBuf,
    /// Not needed when there is only one
    #[arg(long)]
    phase: Option<String>,
    /// Whose radiation and values count [default: the first that has the phase]
    #[arg(long)]
    pattern: Option<String>,
}

#[derive(Clone, clap::Subcommand)]
pub enum Layers {
    /// Draw an order with the probabilities of the transitions, and print it as an input takes it
    Draw {
        #[command(flatten)]
        of: Whose,
        #[arg(long, default_value_t = DRAWN)]
        layers: usize,
        /// Another gives another order
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// Hold a piece: "11-20: A C" has layers 11 to 20 A, C, A, C, …; may be given again
        #[arg(long)]
        hold: Vec<String>,
    },
    /// The intensity along a rod h k l
    Rod {
        #[command(flatten)]
        of: Whose,
        #[arg(allow_hyphen_values = true)]
        h: i32,
        #[arg(allow_hyphen_values = true)]
        k: i32,
        /// l of its ends
        #[arg(long, default_value_t = 0.0, allow_hyphen_values = true)]
        from: f64,
        #[arg(long, default_value_t = 5.0, allow_hyphen_values = true)]
        to: f64,
        #[arg(long, default_value_t = 0.01)]
        step: f64,
        /// Mean number of layers of a stack [default: that of the phase, 100 for one without an end]
        #[arg(long)]
        layers: Option<f64>,
        /// Write a file instead, .txt or .csv
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// A plane of reciprocal space as a picture, as electron diffraction shows it
    Image {
        #[command(flatten)]
        of: Whose,
        /// h0l, 0kl, hhl or h-hl
        #[arg(long, default_value = "h0l", value_parser = Net::from_word)]
        plane: Net,
        /// Largest l; the picture is as wide as it is high
        #[arg(long)]
        to: Option<f64>,
        /// Pixels along an edge [default: 512]
        #[arg(long)]
        size: Option<usize>,
        /// Of a spot (FWHM, 1/Å) [default: 0.01]
        #[arg(long)]
        width: Option<f64>,
        /// What is above 1/brightness of the strongest point is white [default: 1]
        #[arg(long)]
        brightness: Option<f64>,
        /// Of intensity from black to white, 0 for a linear scale [default: 4]
        #[arg(long)]
        decades: Option<f64>,
        /// As for rod
        #[arg(long)]
        layers: Option<f64>,
        /// .png or .bmp, or the intensities as numbers in .txt
        #[arg(long)]
        out: PathBuf,
    },
    /// The atoms of one stack as a structure without symmetry: in the order of the phase, in one
    /// drawn with the probabilities, or of transitions that repeat
    Structure {
        #[command(flatten)]
        of: Whose,
        /// Transitions by number that repeat, the last back to the first layer, such as 1,2
        #[arg(long, value_delimiter = ',', conflicts_with_all = ["layers", "seed", "hold"])]
        cycle: Option<Vec<usize>>,
        /// Draw an order of so many layers
        #[arg(long)]
        layers: Option<usize>,
        #[arg(long, requires = "layers")]
        seed: Option<u64>,
        /// As for draw
        #[arg(long, requires = "layers")]
        hold: Vec<String>,
        /// Cells along a, b and c in a drawing
        #[arg(long, num_args = 3)]
        cells: Option<Vec<usize>>,
        /// .cif, .vesta, or .fst for FullProf Studio
        #[arg(long)]
        out: PathBuf,
    },
}

impl Whose {
    fn open(&self) -> Result<(Arc<Snapshot>, Of), Error> {
        let of = Of {
            phase: self.phase.clone(),
            pattern: self.pattern.clone(),
        };
        Ok((open(&self.input)?.1.snapshot(), of))
    }
}

pub fn run(asked: &Layers) -> Result<(), Error> {
    match asked {
        Layers::Draw {
            of,
            layers,
            seed,
            hold,
        } => {
            let (snapshot, of) = of.open()?;
            let asked = Draw {
                layers: Some(*layers),
                seed: Some(*seed),
                hold: hold.clone(),
            };
            print!("{}", layers::draw(&snapshot, &of, &asked)?.text());
        }
        Layers::Rod {
            of,
            h,
            k,
            from,
            to,
            step,
            layers,
            out,
        } => {
            let (snapshot, of) = of.open()?;
            let asked = Rod {
                hk: [*h, *k],
                from: *from,
                to: *to,
                step: Some(*step),
                layers: *layers,
            };
            let found = layers::rod(&snapshot, &of, &asked)?;
            match out {
                Some(path) => std::fs::write(path, found.file(path))?,
                None => print!("{}", found.text()),
            }
        }
        Layers::Image {
            of,
            plane,
            to,
            size,
            width,
            brightness,
            decades,
            layers,
            out,
        } => {
            let (snapshot, of) = of.open()?;
            let asked = Image {
                net: *plane,
                to: *to,
                size: *size,
                width: *width,
                brightness: *brightness,
                decades: *decades,
                layers: *layers,
            };
            let found = layers::image(&snapshot, &of, &asked)?;
            std::fs::write(out, found.file(out)?)?;
            println!("{}", found.title());
        }
        Layers::Structure {
            of,
            cycle,
            layers,
            seed,
            hold,
            cells,
            out,
        } => {
            let (snapshot, of) = of.open()?;
            let asked = Structure {
                cycle: cycle.clone(),
                draw: layers.map(|layers| Draw {
                    layers: Some(layers),
                    seed: *seed,
                    hold: hold.clone(),
                }),
                cells: cells.as_ref().map(|own| [own[0], own[1], own[2]]),
            };
            let order = asked.order(&snapshot, &of)?;
            let made = layers::structure(&snapshot, &of, &order, asked.cells, out)?;
            std::fs::write(out, made.text)?;
            println!("{}", made.about);
        }
    }
    Ok(())
}
