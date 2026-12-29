//! A structure drawn into a file without a window.

use std::collections::BTreeMap;
use std::path::PathBuf;

use braggfit_cli::{ModeAlone, map_kind};
use braggfit_engine::{MapKind, Synthesis};
use braggfit_mcp::plot::{Format, converted};
use braggfit_mcp::structure::{self, Along, Choice, Eye, Part, Shown, Sight, Volume};
use braggfit_mcp::{density, polyhedra};
use braggfit_project::given::Given;
use eframe::egui_wgpu::{RenderState, RendererOptions, WgpuConfiguration, WgpuSetup};

use crate::scene::painter;

/// What the view "Structure" of the window can show.
#[derive(Clone, Debug, clap::Args)]
pub struct Picture {
    /// Project, input file, CIF or control file of FullProf (.pcr)
    pub input: PathBuf,
    /// The picture, .png or .bmp
    pub out: PathBuf,
    /// Not needed when there is only one
    #[arg(long)]
    pub phase: Option<String>,
    /// The axis that points at the eye: a, b, c, a*, b* or c* [default: a little beside a]
    #[arg(long, value_parser = along, group = "eye")]
    pub along: Option<Along>,
    /// The direction [uvw] that points at the eye, such as 1,1,0
    #[arg(long, value_name = "U,V,W", value_parser = three, group = "eye", allow_hyphen_values = true)]
    pub direction: Option<[f64; 3]>,
    /// The planes (hkl) that are seen from above, such as 1,1,0
    #[arg(long, value_name = "H,K,L", value_parser = three, group = "eye", allow_hyphen_values = true)]
    pub plane: Option<[f64; 3]>,
    /// Along a, b and c [default: those after which moments and waves repeat]
    #[arg(long, num_args = 3, value_names = ["A", "B", "C"], conflicts_with = "range")]
    pub cells: Option<Vec<usize>>,
    /// What is drawn along a, b and c in the place of whole cells, such as -0.5:0.5,0:1,0:2
    #[arg(long, value_name = "FROM:TO,…", value_parser = range, allow_hyphen_values = true)]
    pub range: Option<[[f64; 2]; 3]>,
    /// Longest bond (Å), up to 10, 0 for none [default: the covalent radii decide]
    #[arg(long, value_name = "Å")]
    pub longest_bond: Option<f64>,
    /// Pairs of elements without bonds, such as Ba-O,Pb-S
    #[arg(long, value_name = "PAIRS", value_delimiter = ',', value_parser = pair)]
    pub without_bonds: Vec<[String; 2]>,
    /// Labels or elements in the middle of polyhedra, with commas between
    #[arg(
        long,
        value_name = "NAMES",
        default_value = "",
        hide_default_value = true
    )]
    pub polyhedra: String,
    /// Factor on the radii of the balls, 0.1 to 2 [default: 1, with a surface 0.35]
    #[arg(long, value_name = "FACTOR")]
    pub ball_size: Option<f64>,
    /// Draw what holds an atom half of the time in the place of its ball
    #[arg(long)]
    pub ellipsoids: bool,
    /// Leave out the arrows of the moments
    #[arg(long)]
    pub without_moments: bool,
    /// Å for 1 μB [default: the longest arrow is 2 Å]
    #[arg(long, value_name = "Å")]
    pub moment_length: Option<f64>,
    /// Draw what turning moments go along from cell to cell
    #[arg(long)]
    pub envelopes: bool,
    /// Draw arrows from the average places to where the waves put the atoms
    #[arg(long)]
    pub displacements: bool,
    /// Å for a displacement of 1 Å [default: the longest arrow is 2 Å]
    #[arg(long, value_name = "Å")]
    pub displacement_length: Option<f64>,
    #[command(flatten)]
    pub mode: ModeAlone,
    /// Draw the surface of a Fourier map: difference, observed, calculated, double, patterson or
    /// patterson_calculated
    #[arg(long, value_name = "MAP", value_parser = map_kind)]
    pub surface: Option<MapKind>,
    /// The pattern of this map; not needed when there is only one
    #[arg(long, requires = "surface")]
    pub pattern: Option<String>,
    /// Draw the surface of the map in this file, as `braggfit density --from` reads it, also one that
    /// `braggfit valence-map` wrote
    #[arg(long, value_name = "FILE", conflicts_with = "surface")]
    pub surface_from: Option<PathBuf>,
    /// Value of the map at the surface [default: one that suits the map]
    #[arg(long, allow_hyphen_values = true)]
    pub level: Option<f64>,
    /// Pixels, 200 to 2000
    #[arg(long, default_value_t = 900)]
    pub width: u32,
    /// Pixels, 200 to 2000
    #[arg(long, default_value_t = 700)]
    pub height: u32,
}

fn along(text: &str) -> Result<Along, String> {
    let found = Along::ALL.into_iter().find(|(_, name)| *name == text);
    let found = found.map(|(along, _)| along);
    found.ok_or_else(|| "an axis is a, b, c, a*, b* or c*".into())
}

fn numbers<const N: usize>(text: &str, between: char) -> Option<[f64; N]> {
    let read = text.split(between).map(|part| part.trim().parse().ok());
    let read = read.collect::<Option<Vec<f64>>>()?;
    read.try_into().ok()
}

fn three(text: &str) -> Result<[f64; 3], String> {
    numbers(text, ',').ok_or_else(|| "this takes three numbers such as 1,1,0".into())
}

fn range(text: &str) -> Result<[[f64; 2]; 3], String> {
    let read = text.split(',').map(|part| numbers(part, ':'));
    let read = read.collect::<Option<Vec<[f64; 2]>>>();
    let read = read.and_then(|read| read.try_into().ok());
    read.ok_or_else(|| "a range is written as -0.5:0.5,0:1,0:2".into())
}

fn pair(text: &str) -> Result<[String; 2], String> {
    let read = text.split_once('-');
    let read = read.map(|(one, two)| [one, two].map(|own| own.trim().to_owned()));
    let read = read.filter(|both| both.iter().all(|own| !own.is_empty()));
    read.ok_or_else(|| "a pair of elements is written as Ba-O".into())
}

/// A graphics card without a window.
fn render(setup: WgpuSetup) -> Result<RenderState, String> {
    let instance = pollster::block_on(setup.new_instance());
    let configuration = WgpuConfiguration {
        wgpu_setup: setup,
        ..WgpuConfiguration::default()
    };
    let made = RenderState::create(&configuration, &instance, None, RendererOptions::default());
    let made = pollster::block_on(made);
    made.map_err(|error| format!("no graphics card draws the picture: {error}"))
}

impl Picture {
    fn choice(&self) -> Choice {
        let surface = self.surface.is_some() || self.surface_from.is_some();
        let cells = self.cells.as_deref();
        let cells = cells.and_then(|cells| cells.try_into().ok());
        let mode = self.mode.is_given();
        Choice {
            longest: self.longest_bond,
            without: self.without_bonds.clone(),
            part: cells.map(Part::Cells).or(self.range.map(Part::Range)),
            size: structure::ball_size(self.ball_size, surface),
            ellipsoids: self.ellipsoids,
            moments: !self.without_moments,
            moment_length: self.moment_length,
            envelopes: self.envelopes,
            displacements: self.displacements || mode,
            displacement_length: self.displacement_length,
            polyhedra: polyhedra::names(&self.polyhedra),
        }
    }

    /// Writes the picture and says what is in it.
    pub fn draw(&self) -> Result<String, String> {
        self.drawn_by(WgpuSetup::without_display_handle())
    }

    pub fn drawn_by(&self, setup: WgpuSetup) -> Result<String, String> {
        if !matches!(Format::of(&self.out)?, Format::Png | Format::Bmp) {
            return Err("a picture in 3D is written as .png or .bmp".into());
        }
        let eye = [
            self.along.map(Eye::Axis),
            self.direction.map(Eye::Direction),
            self.plane.map(Eye::Plane),
        ];
        let eye = eye.into_iter().flatten().next().map(Eye::check);
        let sight = Sight::new(eye.transpose()?, [self.width, self.height])?;
        // The density comes from the data; anything else a CIF has too.
        let project = match self.surface {
            Some(_) => braggfit_cli::open(&self.input).map(|(_, project)| project),
            None => braggfit_cli::open_structure(&self.input),
        };
        let project = &project.map_err(|error| error.to_string())?;
        let snapshot = project.snapshot();
        let (choice, mode) = (self.choice(), self.mode.read()?);
        let phase = self.phase.as_deref();
        let values = BTreeMap::new();
        let mut found = structure::drawn(&snapshot, &values, phase, mode.as_ref(), &choice)?;
        found.knows(&choice)?;
        let phase = found.phase.clone();
        let map = match (&self.surface_from, self.surface) {
            (Some(path), _) => {
                let given = Given {
                    path: path.clone(),
                    columns: None,
                    whole: 0.0,
                    scale: 1.0,
                };
                let wanted = Synthesis::default();
                Some(density::given(
                    project,
                    None,
                    None,
                    Some(&phase),
                    &given,
                    wanted,
                )?)
            }
            (None, Some(kind)) => {
                let wanted = Synthesis {
                    kind,
                    ..Synthesis::default()
                };
                let pattern = self.pattern.as_deref();
                Some(density::density(
                    project,
                    None,
                    pattern,
                    Some(&phase),
                    wanted,
                )?)
            }
            (None, None) if self.level.is_some() => {
                return Err("a level is of `--surface` or `--surface-from`".into());
            }
            (None, None) => None,
        };
        if let Some(map) = &map {
            found.draw(Volume::of_density(map).into(), self.level)?;
        }
        let picture = painter(&render(setup)?)(Shown::Structure(&found), sight)?;
        std::fs::write(&self.out, converted(&picture, &self.out)?)
            .map_err(|error| format!("{}: {error}", self.out.display()))?;
        let [a, b, c] = found.range.map(|[from, to]| format!("{from} to {to}"));
        let mut said = format!("{phase}: a from {a}, b from {b}, c from {c}");
        if let Some(surface) = &found.surface {
            said += &format!("; surface at {}", surface.level);
        }
        Ok(said)
    }
}
