//! What needs a crystal and no project: from a request to the answer and, where one is made, a file.

use std::path::{Path, PathBuf};

use hrpd_crystal::{Calculate, Reduce, Reduced, reduce};
use hrpd_io::{CrystalData, CrystalFile};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskedReduction {
    /// The file of measured intensities; a relative path starts from the project folder.
    pub path: PathBuf,
    pub file: CrystalFile,
    /// Needs a `cell` or a `group`.
    pub how: Reduce,
    /// Writes the merged list here, which load_data takes as intensities in the format columns.
    pub out: Option<PathBuf>,
    /// Writes multiplicity × F² of every line of a powder here, which a phase takes in the place of
    /// its atoms, `intensities` with the amount `strength`. Not of satellites or twins.
    pub powder: Option<PathBuf>,
}

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Calculation {
    pub calculation: Calculate,
    /// Of the project, where the phase of `factors` differs between the patterns.
    pub pattern: Option<String>,
}

pub fn reduction(path: &Path, file: &CrystalFile, how: &Reduce) -> Result<Reduced, String> {
    let data = CrystalData::read(path, file).map_err(|error| error.to_string())?;
    reduce(&data, how).map_err(|error| error.to_string())
}
