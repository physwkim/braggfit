//! What a user gives in place of what this program would choose for the basis vectors of a wave
//! vector: a table of representations, and the order of the atoms.

mod table;

pub use table::{Constant, Symbolic};

use braggfit_magnetic::{Complex64, Operation, Orbit, Representation, Star};
use braggfit_pcr::LittleGroup;
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};

/// Irreducible representations of the operations that keep k. They are numbered as they stand.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Irreps {
    /// Those of the space group that keep k, one for each rotation, such as "-y,x-y,z+1/2".
    pub operations: Vec<String>,
    /// For each representation a unitary matrix for each operation, by rows. They multiply as the
    /// operations do, and a lattice translation t is exp(2πi k·t).
    pub representations: Vec<Vec<Vec<Vec<Entry>>>>,
}

/// A number, or its real and imaginary parts.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(untagged)]
pub enum Entry {
    Real(f64),
    Complex([f64; 2]),
}

/// A file with [`Irreps`] as JSON or an input file of BasIreps, or the same as JSON in place.
#[derive(Clone, Debug, PartialEq, Deserialize, JsonSchema)]
#[serde(untagged)]
pub enum Source {
    Path(String),
    Given(Irreps),
}

impl Source {
    /// `text` reads the file at a path.
    pub fn read(self, text: impl Fn(&str) -> Result<String, String>) -> Result<Irreps, String> {
        match self {
            Self::Given(irreps) => Ok(irreps),
            Self::Path(path) => {
                Irreps::parse(&text(&path)?).map_err(|error| format!("{path}: {error}"))
            }
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Own {
    /// Without them those that this program works out.
    pub irreps: Option<Irreps>,
    /// Positions of equivalents of the atom, which come first, in this order and these cells.
    pub sublattices: Vec<[f64; 3]>,
}

impl Irreps {
    /// JSON, or an input file of BasIreps with a table.
    pub fn parse(text: &str) -> Result<Self, String> {
        if !text.trim_start().starts_with(['{', '[']) {
            let table = braggfit_pcr::little_group(text).map_err(|issue| issue.to_string())?;
            return Ok(table.into());
        }
        serde_json::from_str(text).map_err(|error| {
            format!(
                "{error}. Representations are written as {{\"operations\": [\"x,y,z\", …], \
                 \"representations\": [[[[1]], …], …]}}, with a matrix by rows for each operation \
                 and [real, imaginary] for a complex number"
            )
        })
    }

    fn of(&self, star: &Star) -> Result<Vec<Representation>, String> {
        let operations = self.operations.iter().map(|text| Operation::parse(text));
        let operations: Vec<Operation> = operations.collect::<Result<_, _>>().map_err(words)?;
        let number = |entry: &Entry| match *entry {
            Entry::Real(re) => Complex64::from(re),
            Entry::Complex([re, im]) => Complex64::new(re, im),
        };
        let all = self.representations.iter().map(|matrices| Representation {
            dimension: matrices.first().map_or(0, Vec::len),
            matrices: (matrices.iter())
                .map(|rows| rows.iter().flatten().map(number).collect())
                .collect(),
        });
        let all: Vec<Representation> = all.collect();
        if all.is_empty() {
            return Err("there is no representation in the table".into());
        }
        star.given(&operations, &all).map_err(words)
    }
}

impl From<LittleGroup> for Irreps {
    fn from(table: LittleGroup) -> Self {
        let representations = table.representations.into_iter().map(|irrep| {
            let matrices = irrep.matrices.into_iter().map(|matrix| {
                let entries = matrix.iter().map(|z| Entry::Complex([z.re, z.im]));
                let entries: Vec<Entry> = entries.collect();
                entries.chunks(irrep.dimension).map(<[_]>::to_vec).collect()
            });
            matrices.collect()
        });
        Self {
            operations: table.operations,
            representations: representations.collect(),
        }
    }
}

impl Own {
    pub(crate) fn representations(&self, star: &Star) -> Result<Vec<Representation>, String> {
        match &self.irreps {
            Some(irreps) => irreps.of(star),
            None => Ok(star.representations()),
        }
    }

    pub(crate) fn orbits(&self, star: &Star, position: [f64; 3]) -> Result<Vec<Orbit>, String> {
        star.orbits_from(position, &self.sublattices).map_err(words)
    }
}

fn words(error: braggfit_magnetic::Error) -> String {
    error.to_string()
}
