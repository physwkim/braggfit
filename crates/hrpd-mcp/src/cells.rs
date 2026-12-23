//! The tool that looks for the cell of an unknown phase, and what its job says.

use hrpd_project::index::{self, Cell, Found, Method, Options, Stage, System};
use hrpd_project::numbers::{number, with_esd};
use hrpd_project::{End, JobStatus};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum MethodName {
    Trial,
    Dichotomy,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum SystemName {
    Cubic,
    Hexagonal,
    Trigonal,
    Tetragonal,
    Orthorhombic,
    Monoclinic,
    Triclinic,
}

impl From<MethodName> for Method {
    fn from(name: MethodName) -> Self {
        match name {
            MethodName::Trial => Self::Trial,
            MethodName::Dichotomy => Self::Dichotomy,
        }
    }
}

impl From<SystemName> for System {
    fn from(name: SystemName) -> Self {
        match name {
            SystemName::Cubic => Self::Cubic,
            SystemName::Hexagonal => Self::Hexagonal,
            SystemName::Trigonal => Self::Trigonal,
            SystemName::Tetragonal => Self::Tetragonal,
            SystemName::Orthorhombic => Self::Orthorhombic,
            SystemName::Monoclinic => Self::Monoclinic,
            SystemName::Triclinic => Self::Triclinic,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Index {
    pub base_revision: u64,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// All crystal systems if left out.
    pub systems: Option<Vec<SystemName>>,
    /// Both if left out: the one confirms the cells of the other.
    pub methods: Option<Vec<MethodName>>,
    /// How many of the first peaks the cell has to explain, 20 if left out.
    pub lines: Option<usize>,
    /// How many of them may belong to something else, 2 if left out and 5 at most.
    pub impurities: Option<usize>,
    /// The largest zero shift, in the unit of the axis; 0 for none, and found from the widths if
    /// left out.
    pub zero: Option<f64>,
    /// The largest volume of a cell in Å³; found from the number of peaks if left out.
    pub volume: Option<f64>,
    /// The least M(N) of a cell that is told, 5 if left out.
    pub merit: Option<f64>,
    /// Processors to use, all if left out.
    pub threads: Option<usize>,
    /// After how many minutes the search ends with what it has, 5 if left out; 0 for no limit.
    pub minutes: Option<f64>,
}

impl From<Index> for index::Index {
    fn from(asked: Index) -> Self {
        let usual = Options::default();
        Self {
            pattern: asked.pattern,
            options: Options {
                methods: (asked.methods).map_or(usual.methods, |names| {
                    names.into_iter().map(Method::from).collect()
                }),
                systems: (asked.systems).map_or(usual.systems, |names| {
                    names.into_iter().map(System::from).collect()
                }),
                lines: asked.lines.unwrap_or(usual.lines),
                impurities: asked.impurities.unwrap_or(usual.impurities),
                zero: asked.zero,
                volume: asked.volume,
                merit: asked.merit.unwrap_or(usual.merit),
            },
            threads: asked.threads.unwrap_or(0),
            minutes: asked.minutes,
        }
    }
}

/// a, b, c, α, β, γ of a cell, with the uncertainties of those that are free.
pub fn constants(cell: &Cell) -> [String; 6] {
    std::array::from_fn(|index| {
        let (value, esd) = (cell.cell[index], cell.cell_esd[index]);
        let free = esd.is_finite() && esd > 1e-9 * value.abs();
        match (free, index < 3) {
            (true, _) => with_esd(value, Some(esd)),
            (false, true) => format!("{value:.4}"),
            // One that the system sets, but for the last bit of its arithmetic.
            (false, false) => number(value),
        }
    })
}

pub fn system(system: System) -> &'static str {
    match system {
        System::Cubic => "cubic",
        System::Hexagonal => "hexagonal",
        System::Trigonal => "trigonal",
        System::Tetragonal => "tetragonal",
        System::Orthorhombic => "orthorhombic",
        System::Monoclinic => "monoclinic",
        System::Triclinic => "triclinic",
    }
}

pub fn method(method: Method) -> &'static str {
    match method {
        Method::Trial => "trial",
        Method::Dichotomy => "dichotomy",
    }
}

/// Where a search is, in words.
pub fn stage(stage: &Stage) -> String {
    let left = match stage.impurities {
        0 => String::new(),
        1 => ", 1 line left over".into(),
        count => format!(", {count} lines left over"),
    };
    format!(
        "{} cells by {}{left}",
        system(stage.system),
        method(stage.method)
    )
}

fn known(value: f64) -> Option<f64> {
    value.is_finite().then_some(value)
}

fn of_cell((index, cell): (usize, &Cell)) -> Value {
    let methods = cell.methods.iter().map(|own| method(*own));
    json!({
        "cell": index + 1,
        "system": system(cell.system),
        "lattice": cell.lattice.letter().to_string(),
        "constants": cell.cell,
        "constants_esd": cell.cell_esd.map(known),
        "volume": cell.volume,
        "zero_shift": cell.zero,
        "zero_shift_esd": known(cell.zero_esd),
        "m": cell.m,
        "f": cell.f,
        "mean_difference": cell.mean_difference,
        "explained": cell.explained,
        "possible": cell.possible,
        "found_by": methods.collect::<Vec<_>>(),
    })
}

/// Adds what a search for the cell did so far, and what it found, to the `value` of its job.
pub fn progress(status: &JobStatus, value: &mut Value) {
    if let Some(last) = status.stages.last().filter(|_| status.end.is_none()) {
        value["looking_for"] = json!(stage(last));
        value["cells_so_far"] = json!(last.cells);
        value["best_m"] = json!(last.best);
    }
    let Some(End::Index { found, .. }) = &status.end else {
        return;
    };
    let doubts = found.doubts();
    let problems = doubts.iter().map(|text| json!({ "text": text }));
    value["problems"] = problems.collect();
    value["pattern"] = json!(found.pattern);
    value["lines"] = json!(found.lines);
    let cells = found.cells.iter().enumerate().map(of_cell);
    value["cells"] = cells.collect();
    if let Ok(best) = assigned(status, 1) {
        value["indexed"] = best;
    }
}

/// The cells that a job found, and one of them by its number from 1.
pub fn cell(status: &JobStatus, number: usize) -> Result<(&Found, &Cell), String> {
    let id = status.id;
    let found = match &status.end {
        None => return Err(format!("job {id} is still running: see job_status")),
        Some(End::Index { found, .. }) => found,
        Some(End::Failed(reason)) => return Err(format!("job {id} failed: {reason}")),
        Some(_) => return Err(format!("job {id} did not look for a cell")),
    };
    let one = (number.checked_sub(1)).and_then(|index| found.cells.get(index));
    let one = one.ok_or_else(|| {
        let count = found.cells.len();
        format!("job {id} has no cell {number}: it found {count}")
    })?;
    Ok((found, one))
}

/// The peaks with the indices that a cell gives them.
pub fn assigned(status: &JobStatus, number: usize) -> Result<Value, String> {
    let (_, cell) = cell(status, number)?;
    let lines = cell.lines.iter().map(|line| {
        json!({
            "place": line.place,
            "d": line.q.sqrt().recip(),
            "hkl": line.hkl,
            "difference": line.difference,
        })
    });
    Ok(json!({ "cell": number, "lines": lines.collect::<Vec<_>>() }))
}
