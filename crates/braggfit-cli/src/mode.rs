use std::path::{Path, PathBuf};

use braggfit_mcp::structure::{Basis, Mode};
use braggfit_mcp::{magnetic, polyhedra};

/// One symmetry mode or one representation, as the command line names it.
#[derive(Clone, Debug, Default, clap::Args)]
pub struct ModeAlone {
    /// Draw what these amplitudes of the phase alone do to the atoms, with commas between, such as
    /// Q1 for the parameter <phase>/amplitude_Q1; one that is 0 is drawn as 1
    #[arg(long, value_name = "NAMES", conflicts_with = "representation")]
    amplitudes: Option<String>,
    /// Draw the displacements that this representation of --wave allows, by its number under
    /// `braggfit representations --displacements`
    #[arg(long, value_name = "NUMBER", requires = "wave")]
    representation: Option<usize>,
    /// In reciprocal lattice units, such as 0,0,0.5
    #[arg(long, value_name = "K", value_parser = wave, requires = "representation", allow_hyphen_values = true)]
    wave: Option<[f64; 3]>,
    /// Labels of the atoms that move, with commas between [default: every atom]
    #[arg(long, value_name = "LABELS", requires = "representation")]
    atoms: Option<String>,
    /// Numbers of the basis vectors of one atom, with commas between, each with the coefficient 1
    /// [default: the first one of each orbit]
    #[arg(
        long,
        value_name = "NUMBERS",
        requires = "atoms",
        value_delimiter = ','
    )]
    vectors: Vec<usize>,
    /// Irreducible representations of your own, as for `braggfit representations`
    #[arg(long, value_name = "FILE", requires = "representation")]
    irreps: Option<PathBuf>,
    /// The atom and its equivalents in the order and the cells wanted, as for `braggfit
    /// representations`
    #[arg(
        long,
        value_name = "POSITIONS",
        requires = "atoms",
        allow_hyphen_values = true
    )]
    sublattices: Option<String>,
}

fn wave(text: &str) -> Result<[f64; 3], String> {
    let read = text.split(',').map(|part| part.trim().parse());
    let read = read.collect::<Result<Vec<f64>, _>>().ok();
    let read = read.and_then(|read| read.try_into().ok());
    read.ok_or_else(|| "a wave vector is three numbers such as 0,0,0.5".into())
}

/// Of an atom, in the order wanted.
pub fn own(irreps: Option<&Path>, sublattices: Option<&str>) -> Result<magnetic::Own, String> {
    let irreps = irreps.map(|path| {
        let text = braggfit_io::text(path).map_err(|error| error.to_string());
        let read = text.and_then(|text| magnetic::Irreps::parse(&text));
        read.map_err(|error| format!("{}: {error}", path.display()))
    });
    Ok(magnetic::Own {
        irreps: irreps.transpose()?,
        sublattices: magnetic::parse_positions(sublattices.unwrap_or_default())?,
    })
}

impl ModeAlone {
    pub fn is_given(&self) -> bool {
        self.amplitudes.is_some() || self.representation.is_some()
    }

    pub fn read(&self) -> Result<Option<Mode>, String> {
        if let Some(names) = &self.amplitudes {
            return Ok(Some(Mode::Amplitudes(polyhedra::names(names))));
        }
        let (Some(number), Some(wave)) = (self.representation, self.wave) else {
            return Ok(None);
        };
        Ok(Some(Mode::Representation(Basis {
            wave,
            number,
            atoms: polyhedra::names(self.atoms.as_deref().unwrap_or_default()),
            vectors: self.vectors.clone(),
            own: own(self.irreps.as_deref(), self.sublattices.as_deref())?,
        })))
    }
}
