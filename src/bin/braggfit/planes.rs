//! Planes of the reciprocal lattice.

use std::path::PathBuf;

use braggfit::cli::input::Error;
use braggfit::cli::{open, print};
use braggfit::crystal::input::{cell, matrix, vector};
use braggfit::crystal::{AskPlane, Matrix, Vector};
use braggfit::io::CrystalFile;
use braggfit::mcp::planes::{AskedPlane, Shown, View};

#[derive(clap::Args)]
pub struct Plane {
    /// Perpendicular to this direction of the crystal
    #[arg(allow_hyphen_values = true, default_value = "0")]
    u: i32,
    #[arg(allow_hyphen_values = true, default_value = "0")]
    v: i32,
    #[arg(allow_hyphen_values = true, default_value = "1")]
    w: i32,
    /// h·u + k·v + l·w of the plane; of satellites it may be a fraction
    #[arg(long, allow_hyphen_values = true, default_value_t = 0.0)]
    level: f64,
    /// All planes as a body, to be seen from --turn and --tilt
    #[arg(long, conflicts_with = "level")]
    all_levels: bool,
    /// Å and degrees [default: that of the phase, of the file or of --ub]
    #[arg(long, value_parser = cell, allow_hyphen_values = true)]
    cell: Option<[f64; 6]>,
    /// Space group, or operations with semicolons between them [default: that of the phase]
    #[arg(long, allow_hyphen_values = true)]
    group: Option<String>,
    /// To this d in Å [default: the smallest of the reflections]
    #[arg(long)]
    d_min: Option<f64>,
    /// Propagation vector for satellites, "0 0 0.31"; once for each [default: those of the phase]
    #[arg(long = "wave", value_parser = vector, allow_hyphen_values = true)]
    waves: Vec<Vector>,
    /// Input or project with the phase
    #[arg(long = "in")]
    input: Option<PathBuf>,
    /// Not needed when there is only one
    #[arg(long, requires = "input")]
    phase: Option<String>,
    /// F² of the phase as intensities: observed or calculated
    #[arg(long, requires = "input", value_parser = shown)]
    shown: Option<Shown>,
    /// Of this pattern, if there are several
    #[arg(long, requires = "shown")]
    pattern: Option<String>,
    /// Or measured intensities of a crystal
    #[arg(long, requires = "format", conflicts_with = "shown")]
    file: Option<PathBuf>,
    /// Of --file, as for `braggfit reduce`
    #[arg(long, requires = "file")]
    format: Option<String>,
    #[arg(long, requires = "file", default_value_t = 1)]
    lines: usize,
    #[arg(long, requires = "file", default_value_t = 0)]
    skip: usize,
    /// The file has F and not F²
    #[arg(long, requires = "file")]
    amplitudes: bool,
    #[arg(long, requires = "file", default_value_t = 3)]
    indices: usize,
    /// Leave intensities where they were measured, not at the equivalents too
    #[arg(long)]
    as_measured: bool,
    /// A file with settings of the diffractometer: ω χ φ or 2θ ω χ φ in each line
    #[arg(long, requires = "wavelength")]
    angles: Option<PathBuf>,
    /// Millimetres to a flat detector that faces the sample at 2θ: each line of --angles then
    /// begins with the place on it, mm from its centre towards larger 2θ and mm up
    #[arg(long, requires = "angles")]
    distance: Option<f64>,
    /// Å, for --angles
    #[arg(long)]
    wavelength: Option<f64>,
    /// Orientation matrix in 1/Å by rows, "0.2 0 0; 0 0.2 0; 0 0 0.1"
    #[arg(long, value_parser = matrix, allow_hyphen_values = true)]
    ub: Option<Matrix>,
    /// How far a setting may be from the plane, in steps from one plane to the next
    #[arg(long, default_value_t = AskPlane::default().within)]
    within: f64,
    /// Degrees about the upright axis of the picture
    #[arg(long, allow_hyphen_values = true, default_value_t = 0.0)]
    turn: f64,
    /// Degrees about its level axis, after --turn
    #[arg(long, allow_hyphen_values = true, default_value_t = 0.0)]
    tilt: f64,
    /// Write the picture as .png, .bmp, .svg, .eps or .ps, or the list as .txt
    #[arg(long)]
    out: Option<PathBuf>,
}

fn shown(text: &str) -> Result<Shown, String> {
    match text {
        "observed" => Ok(Shown::Observed),
        "calculated" => Ok(Shown::Calculated),
        _ => Err("observed or calculated".into()),
    }
}

pub fn plane(args: &Plane) -> Result<(), Error> {
    let format = args.format.as_ref().map(|format| CrystalFile {
        format: format.clone(),
        lines: args.lines,
        skip: args.skip,
        amplitudes: args.amplitudes,
        indices: args.indices,
    });
    let asked = AskedPlane {
        plane: AskPlane {
            cell: args.cell,
            ub: args.ub,
            group: args.group.clone(),
            axis: [args.u, args.v, args.w],
            level: args.level,
            all_levels: args.all_levels,
            d_min: args.d_min,
            waves: args.waves.clone(),
            wavelength: args.wavelength,
            angles: Vec::new(),
            distance: args.distance,
            within: args.within,
            as_measured: args.as_measured,
        },
        phase: args.phase.clone(),
        shown: args.shown,
        pattern: args.pattern.clone(),
        file: args.file.clone(),
        format,
        angles: args.angles.clone(),
        view: View {
            turn: args.turn,
            tilt: args.tilt,
        },
        ..AskedPlane::default()
    };
    let project = args.input.as_deref().map(open).transpose()?;
    let found = asked.answer(project.as_ref().map(|own| &own.1))?;
    if let Some(path) = &args.out {
        std::fs::write(
            path,
            braggfit::mcp::planes::file(&found, &asked.view, path)?,
        )?;
    }
    print!("{}", found.text());
    Ok(())
}
