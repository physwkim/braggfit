//! The tool that looks for a propagation vector, and what its job says.

use braggfit_project::numbers::with_esd;
use braggfit_project::waves::{self, Found, Kind as Special, Options, Satellite, Solution, Wave};
use braggfit_project::{End, JobStatus};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum SpecialName {
    Point,
    Line,
    Plane,
    General,
}

impl From<SpecialName> for Special {
    fn from(name: SpecialName) -> Self {
        match name {
            SpecialName::Point => Self::Point,
            SpecialName::Line => Self::Line,
            SpecialName::Plane => Self::Plane,
            SpecialName::General => Self::General,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PropagationVector {
    pub base_revision: u64,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// Whose cell the satellites are of; not needed when there is only one.
    pub phase: Option<String>,
    /// True if every peak in use is a satellite, also where a phase has a reflection: for the
    /// difference of a cold and a warm pattern.
    pub all_peaks: Option<bool>,
    /// How many of the first extra peaks are used, 24 if left out, at most 64.
    pub lines: Option<usize>,
    /// The least special vectors that are tried: points of the zone alone, lines and planes as
    /// well, or any vector, as if left out.
    pub up_to: Option<SpecialName>,
    /// True for fractions with a denominator up to 8 alone.
    pub commensurate: Option<bool>,
    /// The highest order of the satellites, 1 if left out.
    pub orders: Option<u8>,
    /// How many of the peaks may belong to something else, a fifth of them if left out.
    pub impurities: Option<usize>,
    /// Whether two vectors together are tried; if left out, where one alone leaves peaks over.
    pub two: Option<bool>,
    /// If one, two or three special points of the zone together explain at least so many percent of
    /// the peaks, above 0 and up to 100, the smallest such sets are the answer and nothing else is
    /// tried. Not looked for if left out.
    pub points: Option<f64>,
    /// Looks for a multiple of the cell instead of a vector, for lines at fractions of it: the most
    /// times that a, b and c may be multiplied by, up to 12. `up_to`, `commensurate`, `orders`,
    /// `two` and `points` do not count then.
    pub supercell: Option<[i32; 3]>,
    /// With `supercell`: by how much the cell may be off, which is then refined on the peaks for
    /// each multiple. One number for the edges (Å), two for edges and angles (degrees), or six for
    /// a, b, c, α, β, γ. `cell` of an answer is that of the multiple.
    pub cell_within: Option<Vec<f64>>,
    /// Processors to use, all if left out.
    pub threads: Option<usize>,
    /// After how many minutes the search ends with what it has, 5 if left out; 0 for no limit.
    pub minutes: Option<f64>,
}

impl TryFrom<PropagationVector> for waves::Waves {
    type Error = String;

    fn try_from(asked: PropagationVector) -> Result<Self, String> {
        let usual = Options::default();
        let within = asked.cell_within.as_deref().map(Self::within);
        Ok(Self {
            pattern: asked.pattern,
            phase: asked.phase,
            all: asked.all_peaks.unwrap_or(false),
            lines: asked.lines.unwrap_or(Self::LINES),
            options: Options {
                upto: asked.up_to.map_or(usual.upto, Special::from),
                commensurate: asked.commensurate.unwrap_or(usual.commensurate),
                orders: asked.orders.unwrap_or(usual.orders),
                impurities: asked.impurities,
                two: asked.two,
                points: asked.points,
            },
            supercell: asked.supercell,
            cell_within: within.transpose()?,
            threads: asked.threads.unwrap_or(0),
            minutes: asked.minutes,
        })
    }
}

#[must_use]
pub fn special(kind: Special) -> &'static str {
    match kind {
        Special::Point => "point",
        Special::Line => "line",
        Special::Plane => "plane",
        Special::General => "general",
    }
}

/// `(0, 0, 0.2873(2))`
#[must_use]
pub fn vector(wave: &Wave) -> String {
    let Some(esd) = wave.esd else {
        return waves::written(&wave.k);
    };
    let part = |i: usize| match esd[i] > 0.0 {
        true => with_esd(wave.k[i], Some(esd[i])),
        false => waves::component(wave.k[i]),
    };
    format!("({}, {}, {})", part(0), part(1), part(2))
}

/// Where in the zone a vector is: `line Λ (0, 0, u)`.
#[must_use]
pub fn place(wave: &Wave) -> String {
    match (wave.kind, &wave.letter) {
        (Special::General, _) => "any place in the zone".into(),
        (kind, Some(letter)) => format!("{} {letter} {}", special(kind), wave.form),
        (kind, None) => format!("{} {}", special(kind), wave.form),
    }
}

/// The vectors of a solution: `(0, 0, 0.2873(2)) and (1/2, 0, 0)`.
#[must_use]
pub fn vectors(solution: &Solution) -> String {
    let all: Vec<String> = solution.waves.iter().map(vector).collect();
    all.join(" and ")
}

/// `(1 0 2) + k` or, of the second of two vectors, `(1 0 2) + 2 k2`.
#[must_use]
pub fn satellite(line: &Satellite, count: usize) -> Option<String> {
    let own = line.of?;
    let [h, k, l] = own.hkl;
    let times = match own.order {
        1 => String::new(),
        order => format!("{order} "),
    };
    let which = match count {
        1 => String::new(),
        _ => (own.wave + 1).to_string(),
    };
    Some(format!("({h} {k} {l}) + {times}k{which}"))
}

fn of_solution((index, own): (usize, &Solution)) -> Value {
    let waves = own.waves.iter().map(|wave| {
        json!({
            "k": wave.k,
            "esd": wave.esd,
            "kind": special(wave.kind),
            "of": wave.form,
            "letter": wave.letter,
        })
    });
    json!({
        "solution": index + 1,
        "waves": waves.collect::<Vec<_>>(),
        "rank": own.rank,
        "explained": own.explained,
        "same_places": own.alike,
    })
}

/// Which satellite each peak is with solution `number`, from 1.
pub fn assigned(found: &Found, number: usize) -> Result<Value, String> {
    let index = number.checked_sub(1);
    if let Some(cells) = &found.supercells {
        let own = index.and_then(|index| cells.get(index));
        let own = own.ok_or_else(|| format!("there is no solution {number}"))?;
        let lines = found.extra.iter().zip(&own.lines);
        let lines = lines.map(|(place, near)| {
            json!({
                "place": place,
                "hkl": near.hkl,
                "difference": near.difference,
                "explained": near.explained,
            })
        });
        return Ok(json!({ "solution": number, "lines": lines.collect::<Vec<_>>() }));
    }
    let own = index.and_then(|index| found.solutions.get(index));
    let own = own.ok_or_else(|| format!("there is no solution {number}"))?;
    let lines = own.lines.iter().map(|line| {
        json!({
            "place": line.place,
            "satellite": satellite(line, own.waves.len()),
            "difference": line.of.map(|own| own.difference),
        })
    });
    Ok(json!({ "solution": number, "lines": lines.collect::<Vec<_>>() }))
}

/// Adds what a search for the propagation vector did so far, and what it found, to the `value` of
/// its job.
pub fn progress(status: &JobStatus, value: &mut Value) {
    if status.end.is_none() {
        value["vectors_tried"] = json!(status.tried);
    }
    let Some(End::Waves { found, .. }) = &status.end else {
        return;
    };
    let doubts = found.doubts();
    let problems = doubts.iter().map(|text| json!({ "text": text }));
    value["problems"] = problems.collect();
    value["pattern"] = json!(found.pattern);
    value["phase"] = json!(found.phase);
    value["extra_peaks"] = json!(found.extra);
    value["peaks_at_reflections"] = json!(found.known);
    let solutions = found.solutions.iter().enumerate().map(of_solution);
    value["solutions"] = solutions.collect();
    if let Some(cells) = &found.supercells {
        let cells = cells.iter().enumerate().map(|(index, own)| {
            json!({
                "solution": index + 1,
                "times": own.times,
                "cell": own.cell,
                "merit": own.merit,
                "misfit": own.misfit,
                "explained": own.explained,
                "possible": own.possible,
                "same_places": own.alike,
            })
        });
        value["supercells"] = cells.collect();
    }
    if let Ok(best) = assigned(found, 1) {
        value["indexed"] = best;
    }
}
