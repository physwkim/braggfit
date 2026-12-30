//! The tools that take an unknown phase from its peaks to a cell, and what their jobs say.

use crate::project::compare::{Candidate, Compared, Group, Trial, Tried};
use crate::project::index::{
    self, Cell, Content, Found, Known, Lattice, Limits, Method, Options, PlaceKind, Places, Stage,
    System,
};
use crate::project::numbers::{number, with_esd};
use crate::project::{AddCell as Adding, Compare as Comparing, End, JobStatus, Kind, Project};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum MethodName {
    Trial,
    Dichotomy,
    Zones,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, JsonSchema)]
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
            MethodName::Zones => Self::Zones,
        }
    }
}

impl From<crate::mcp::groups::System> for SystemName {
    fn from(system: crate::mcp::groups::System) -> Self {
        use crate::mcp::groups::System as Of;
        match system {
            Of::Triclinic => Self::Triclinic,
            Of::Monoclinic => Self::Monoclinic,
            Of::Orthorhombic => Self::Orthorhombic,
            Of::Tetragonal => Self::Tetragonal,
            Of::Trigonal => Self::Trigonal,
            Of::Hexagonal => Self::Hexagonal,
            Of::Cubic => Self::Cubic,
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

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ContentAsked {
    /// Of a formula unit or a molecule with its solvent, in g/mol.
    pub weight: f64,
    /// In g/cm³.
    pub density: f64,
    /// By how much the density may be off, in g/cm³; a tenth of it if left out.
    pub within: Option<f64>,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
pub enum PlaceName {
    #[serde(rename = "d")]
    D,
    #[serde(rename = "q")]
    Q,
    #[serde(rename = "2theta")]
    TwoTheta,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlacesAsked {
    /// What the numbers are: d in Å, q = 2π/d in Å⁻¹, or 2θ in degrees.
    pub kind: PlaceName,
    /// In Å, for 2θ only.
    pub wavelength: Option<f64>,
    pub places: Vec<f64>,
    /// How far a cell may put its reflection from a place, in the same unit: one for each place or
    /// one for all. If left out 0.02° of 2θ, and 0.0015 Å⁻¹ of q for the others.
    pub errors: Option<Vec<f64>>,
}

impl From<PlacesAsked> for Places {
    fn from(asked: PlacesAsked) -> Self {
        Self {
            kind: match asked.kind {
                PlaceName::D => PlaceKind::D,
                PlaceName::Q => PlaceKind::Q,
                PlaceName::TwoTheta => PlaceKind::TwoTheta,
            },
            wavelength: asked.wavelength,
            places: asked.places,
            errors: asked.errors.unwrap_or_default(),
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Index {
    pub base_revision: u64,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// A plain list from a table or another program instead of the peaks of a pattern. Without a
    /// pattern of the same sample compare_cells has nothing to compare with.
    pub places: Option<PlacesAsked>,
    /// All crystal systems if left out.
    pub systems: Option<Vec<SystemName>>,
    /// Trial and dichotomy if left out: the one confirms the cells of the other.
    pub methods: Option<Vec<MethodName>>,
    /// Only refines these cells on the peaks and judges them, without a search: each a, b, c in Å,
    /// then α, β, γ in degrees. The systems and limits do not count then.
    pub cells: Option<Vec<[f64; 6]>>,
    /// A summary of CRYSFIRE (.sum) with further ones.
    pub cells_file: Option<String>,
    /// For the method of zones: planes of the reciprocal lattice to start from instead of looking
    /// for them, each the d of two reflections in Å and the angle between their reciprocal
    /// vectors in degrees.
    pub zones: Option<Vec<[f64; 3]>>,
    /// The same by the places of two peaks each, whose reciprocal vectors span a zone.
    pub spans: Option<Vec<[f64; 2]>>,
    /// How many of the first peaks the cell has to explain, 20 if left out.
    pub lines: Option<usize>,
    /// How many of them may belong to something else, 5 if left out. All but five may.
    pub impurities: Option<usize>,
    /// The largest zero shift, in the unit of the axis; 0 for none, and found from the widths if
    /// left out.
    pub zero: Option<f64>,
    /// The largest volume of a cell in Å³; found from where the peaks are densest if left out.
    pub volume: Option<f64>,
    /// The smallest volume of a cell in Å³.
    pub least_volume: Option<f64>,
    /// The longest a, b and c in Å, of the setting that is told: a ≤ b ≤ c in an orthorhombic cell.
    pub longest: Option<[f64; 3]>,
    /// The least and the greatest β of a monoclinic cell in degrees, from 90 on.
    pub beta: Option<[f64; 2]>,
    /// Weight and density, if they are known: the cell holds a whole number of formula units.
    pub content: Option<ContentAsked>,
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
            places: asked.places.map(Into::into),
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
                limits: Limits {
                    volume: asked.least_volume,
                    longest: asked.longest,
                    beta: asked.beta,
                    content: asked.content.map(|own| Content {
                        weight: own.weight,
                        density: own.density,
                        within: own.within,
                    }),
                },
                zones: Known {
                    zones: asked.zones.unwrap_or_default(),
                    pairs: asked.spans.unwrap_or_default(),
                },
                merit: asked.merit.unwrap_or(usual.merit),
            },
            cells: asked.cells.unwrap_or_default(),
            threads: asked.threads.unwrap_or(0),
            minutes: asked.minutes,
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
pub enum LatticeName {
    P,
    A,
    B,
    C,
    I,
    F,
    R,
}

impl LatticeName {
    pub const ALL: [Self; 7] = [
        Self::P,
        Self::A,
        Self::B,
        Self::C,
        Self::I,
        Self::F,
        Self::R,
    ];
}

impl From<LatticeName> for Lattice {
    fn from(name: LatticeName) -> Self {
        match name {
            LatticeName::P => Self::P,
            LatticeName::A => Self::A,
            LatticeName::B => Self::B,
            LatticeName::C => Self::C,
            LatticeName::I => Self::I,
            LatticeName::F => Self::F,
            LatticeName::R => Self::R,
        }
    }
}

/// A cell that no job found.
#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Given {
    pub system: SystemName,
    /// R is the lattice of a trigonal cell on hexagonal axes.
    pub lattice: LatticeName,
    /// a, b, c in Å, then alpha, beta, gamma in degrees.
    pub constants: [f64; 6],
    /// What to take off the places of the pattern, in the unit of its axis; 0 if left out.
    #[serde(default)]
    pub zero_shift: f64,
}

impl From<Given> for Trial {
    fn from(given: Given) -> Self {
        Self {
            system: given.system.into(),
            lattice: given.lattice.into(),
            cell: given.constants,
            zero: given.zero_shift,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompareCells {
    pub base_revision: u64,
    /// Of index, whose first cells are compared; the last such job if left out.
    pub job: Option<u64>,
    /// How many of its cells, 3 if left out.
    pub count: Option<usize>,
    /// Cells to compare in place of those of a job.
    pub cells: Option<Vec<Given>>,
    /// Not needed when there is only one, or for the cells of a job.
    pub pattern: Option<String>,
    /// Processors to use, all if left out.
    pub threads: Option<usize>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AddCell {
    pub base_revision: u64,
    /// Name of the new phase. A phase of this name without atoms gives way to it.
    pub name: String,
    /// Of index or compare_cells; the last such job if left out.
    pub job: Option<u64>,
    /// Number of a cell of that job, from 1. If left out, the best one of compare_cells or the
    /// first of index.
    pub cell: Option<usize>,
    /// A cell in place of one of a job.
    pub given: Option<Given>,
    /// Hermann-Mauguin or Hall symbol. If left out, the first group of the best row of
    /// compare_cells for this cell; without a comparison, the group of the highest symmetry that
    /// forbids nothing but what the lattice does.
    pub group: Option<String>,
    /// Not needed when there is only one, or for the cells of a job.
    pub pattern: Option<String>,
}

/// How many cells are compared if nothing says it.
pub const FIRST: usize = 3;

fn source(project: &Project, id: Option<u64>) -> Result<JobStatus, String> {
    let status = match id {
        Some(id) => crate::mcp::view::job_status(project, id)?,
        None => {
            let kinds = [Kind::Index, Kind::Compare].into_iter();
            let last = kinds.filter_map(|kind| project.last(kind));
            let last = last.max_by_key(|job| job.id());
            last.ok_or("no job has looked for a cell: call index first, or give the cell")?
                .status()
        }
    };
    match &status.end {
        Some(End::Index { .. } | End::Compare { .. }) => Ok(status),
        None => Err(format!(
            "job {} is still running: see job_status",
            status.id
        )),
        Some(End::Failed(reason)) => Err(format!("job {} failed: {reason}", status.id)),
        Some(_) => Err(format!("job {} has no cells", status.id)),
    }
}

fn pattern_of(status: &JobStatus) -> Option<String> {
    match &status.end {
        Some(End::Index { found, .. }) => found.pattern.clone(),
        Some(End::Compare { compared, .. }) => Some(compared.pattern.clone()),
        _ => None,
    }
}

impl CompareCells {
    pub fn of(self, project: &Project) -> Result<Comparing, String> {
        let threads = self.threads.unwrap_or(0);
        if let Some(cells) = self.cells {
            return Ok(Comparing {
                pattern: self.pattern,
                cells: cells.into_iter().map(Trial::from).collect(),
                threads,
            });
        }
        let status = source(project, self.job)?;
        let cells = status.cells().into_iter().flatten();
        Ok(Comparing {
            pattern: self.pattern.or_else(|| pattern_of(&status)),
            cells: (cells.map(|(cell, _)| cell))
                .take(self.count.unwrap_or(FIRST))
                .collect(),
            threads,
        })
    }
}

/// A cell of a job, or one that is given.
#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Whose {
    /// Of index or compare_cells; the last such job if left out.
    pub job: Option<u64>,
    /// Number of a cell of that job, from 1. If left out, the best one of compare_cells or the
    /// first of index.
    pub cell: Option<usize>,
    /// A cell in place of one of a job.
    pub given: Option<Given>,
}

impl Whose {
    pub fn cell(self, project: &Project) -> Result<Trial, String> {
        match self.given {
            Some(given) => Ok(given.into()),
            None => Ok(chosen(&source(project, self.job)?, self.cell)?.0),
        }
    }
}

/// A cell of a job, with the group that it is best compared with.
fn chosen(status: &JobStatus, number: Option<usize>) -> Result<(Trial, Option<String>), String> {
    let best = match &status.end {
        Some(End::Compare { compared, .. }) => compared.best().map_or(1, |own| own.cell + 1),
        _ => 1,
    };
    let number = number.unwrap_or(best);
    let cells = status.cells();
    let cell = number.checked_sub(1).and_then(|index| cells.get(index));
    let cell = cell.ok_or_else(|| {
        let (id, count) = (status.id, cells.len());
        format!("job {id} has no cell {number}: it has {count}")
    })?;
    (cell.clone()).ok_or_else(|| format!("job {} could not compare cell {number}", status.id))
}

impl AddCell {
    pub fn of(self, project: &Project) -> Result<Adding, String> {
        if let Some(given) = self.given {
            return Ok(Adding {
                name: self.name,
                cell: given.into(),
                group: self.group,
                pattern: self.pattern,
            });
        }
        let status = source(project, self.job)?;
        let (cell, group) = chosen(&status, self.cell)?;
        Ok(Adding {
            name: self.name,
            cell,
            group: self.group.or(group),
            pattern: self.pattern.or_else(|| pattern_of(&status)),
        })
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
        Method::Zones => "zones",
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
        "rank": cell.rank,
        "m": cell.m,
        "f": cell.f,
        "mean_difference": cell.mean_difference,
        "explained": cell.explained,
        "possible": cell.possible,
        "found_by": methods.collect::<Vec<_>>(),
        "given": cell.methods.is_empty(),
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
    let zones = found.zones.iter().map(|zone| {
        let [one, two, angle] = zone.mesh();
        json!({
            "d": [one, two],
            "angle": angle,
            "zero_shift": zone.zero,
            "rank": zone.rank,
            "explained": zone.explained(),
        })
    });
    value["zones"] = zones.collect();
    let cells = found.cells.iter().enumerate().map(of_cell);
    value["cells"] = cells.collect();
    if let Ok(best) = assigned(status, 1) {
        value["indexed"] = best;
    }
}

fn of_tried((index, tried): (usize, &Result<Tried, String>)) -> Value {
    match tried {
        Err(reason) => json!({ "cell": index + 1, "not_compared": reason }),
        Ok(own) => json!({
            "cell": index + 1,
            "system": system(own.trial.system),
            "lattice": own.trial.lattice.letter().to_string(),
            "constants": own.trial.cell,
            "zero_shift": own.trial.zero,
            "rwp_all_reflections": own.rwp,
            "reflections": own.reflections,
            "peaks_not_explained": own.foreign,
        }),
    }
}

fn of_candidate(own: &Candidate) -> Value {
    let group =
        |own: &Group| json!({ "number": own.number, "symbol": own.symbol, "hall": own.hall });
    let seen = own.seen.iter();
    let seen = seen.map(|own| json!({ "hkl": own.hkl, "place": own.place, "signal": own.signal }));
    json!({
        "cell": own.cell + 1,
        "groups": own.groups.iter().map(group).collect::<Vec<_>>(),
        "rwp": own.rwp,
        "reflections": own.reflections,
        "behind": own.behind,
        "forbidden_but_seen": seen.collect::<Vec<_>>(),
    })
}

/// How many rows of a comparison are told.
pub const ROWS: usize = 12;

/// Those rows of a comparison that are worth a look, and how many there are beside them.
pub fn rows(compared: &Compared) -> (&[Candidate], usize) {
    let all = &compared.candidates;
    let shown = all.len().min(ROWS);
    (&all[..shown], all.len() - shown)
}

/// Adds what a comparison of cells did so far, and its answer, to the `value` of its job.
pub fn comparison(status: &JobStatus, value: &mut Value) {
    value["cells_done"] = json!(status.compared);
    value["cell_count"] = json!(status.cell_count);
    let Some(End::Compare { compared, .. }) = &status.end else {
        return;
    };
    let doubts = compared.doubts();
    let problems = doubts.iter().map(|text| json!({ "text": text }));
    value["problems"] = problems.collect();
    value["pattern"] = json!(compared.pattern);
    value["range"] = json!(compared.range);
    let cells = compared.cells.iter().enumerate().map(of_tried);
    value["cells"] = cells.collect();
    let (rows, left) = rows(compared);
    value["candidates"] = rows.iter().map(of_candidate).collect();
    value["candidates_not_shown"] = json!(left);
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
