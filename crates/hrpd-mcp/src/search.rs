//! A search for the structure of a phase: how it is asked for, and what it found.

use std::collections::BTreeMap;
use std::path::PathBuf;

use hrpd_engine::{Body, Experiment, Params, Phase, State};
use hrpd_project::notes::sorted;
use hrpd_project::search::{Candidate, Found};
use hrpd_project::{End, JobStatus, Snapshot, Solved, guarded};
use hrpd_search::Contact;
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::folders::Folders;
use crate::view::{Factors, bodies};

#[derive(Debug, Deserialize, JsonSchema, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Search {
    #[serde(skip_serializing)]
    pub base_revision: u64,
    /// Not needed when there is only one.
    phase: Option<String>,
    /// The pattern whose Le Bail fit gives the intensities, or one that is itself a list of a
    /// crystal and gives its own; not needed when there is only one.
    pattern: Option<String>,
    /// A list of intensities in place of those of the pattern: a title, a Fortran format of h, k, l,
    /// value and σ, a line with the wavelength, 0 for F² or 1 for F, and 0 for a crystal or 2 for
    /// a powder, then one reflection on each line. A relative path starts from the project folder.
    intensities: Option<PathBuf>,
    /// The points of a profile as sums over the reflections of `intensities`, compared in place of
    /// its values: the .spr file that FullProf writes with that list.
    points: Option<PathBuf>,
    /// All rigid bodies of the search, as `bodies` of set_model takes them; left out, those of the
    /// project. A group of known shape is worth making one: it is six unknowns.
    bodies: Option<Vec<Value>>,
    /// Lowest and highest value by name of a position parameter, as "phase/atom/x". A distance or
    /// an angle within a body is only searched if it has limits here.
    #[serde(default)]
    limits: BTreeMap<String, [f64; 2]>,
    /// Names of position parameters that stay as they are.
    #[serde(default)]
    fixed: Vec<String>,
    /// What is known of distances. Without any the intensities decide alone.
    #[serde(default)]
    contacts: Vec<Near>,
    /// Independent runs, 10 if left out. A structure that several of them end at is trustworthy.
    runs: Option<usize>,
    /// How often each variable is moved at one temperature, 400 if left out. More for more
    /// variables.
    cycles: Option<usize>,
    /// Of the random numbers, 1 if left out. The same one gives the same result.
    seed: Option<u64>,
    /// 0, or left out, for one on each processor.
    threads: Option<usize>,
    /// The ratio of one temperature to the one before, 0.95 if left out.
    cooling: Option<f64>,
    /// At most this many, 400 if left out.
    temperatures: Option<usize>,
    /// Of the contacts against the misfit of the data, 0.05 if left out.
    contact_weight: Option<f64>,
    /// Two runs with no atom farther apart than this, 0.3 Å if left out, found one structure.
    same_within: Option<f64>,
    /// Reflections nearer to the next one than this times their mean width count as one, 0.7 if
    /// left out.
    overlap_within: Option<f64>,
    /// Added to the standard uncertainty of an intensity, relative to it, 0.03 if left out.
    overlap_error: Option<f64>,
    /// true compares the structures with every point of the pattern, in place of the intensities
    /// of the Le Bail fit: slower, but nothing is lost where reflections overlap. Not with a list
    /// or an overlap.
    profile: Option<bool>,
}

#[derive(Clone, Debug, Deserialize, JsonSchema, Serialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
enum Near {
    /// The `number` nearest of the atoms `to` are at `distance` (Å) from `atom`.
    Nearest {
        atom: String,
        to: Vec<String>,
        number: usize,
        distance: f64,
        /// How far off it may be during the search, in Å.
        sigma: f64,
    },
    /// The two atoms, which may be the same, are never nearer than `least` (Å).
    Apart {
        atoms: [String; 2],
        least: f64,
        /// How far off it may be during the search, in Å.
        sigma: f64,
    },
}

impl From<Near> for Contact {
    fn from(near: Near) -> Self {
        match near {
            Near::Nearest {
                atom,
                to,
                number,
                distance,
                sigma,
            } => Self::Nearest {
                atom,
                to,
                number,
                distance,
                sigma,
            },
            Near::Apart {
                atoms,
                least,
                sigma,
            } => Self::Apart {
                atoms,
                least,
                sigma,
            },
        }
    }
}

impl From<Contact> for Near {
    fn from(contact: Contact) -> Self {
        match contact {
            Contact::Nearest {
                atom,
                to,
                number,
                distance,
                sigma,
            } => Self::Nearest {
                atom,
                to,
                number,
                distance,
                sigma,
            },
            Contact::Apart {
                atoms,
                least,
                sigma,
            } => Self::Apart {
                atoms,
                least,
                sigma,
            },
        }
    }
}

/// The arguments of the tool that ask for `search`, without `base_revision` and what is usual.
pub fn arguments(search: hrpd_project::Search) -> Value {
    fn unusual<T: PartialEq>(value: T, usual: T) -> Option<T> {
        (value != usual).then_some(value)
    }
    let usual = hrpd_project::Search::default();
    let (options, overlap) = (search.options, search.overlap);
    let asked = Search {
        base_revision: 0,
        phase: search.phase,
        pattern: search.pattern,
        intensities: search.intensities,
        points: search.points,
        bodies: (search.bodies).map(|bodies| bodies.iter().map(|body| json!(body)).collect()),
        limits: search.limits,
        fixed: search.fixed,
        contacts: search.contacts.into_iter().map(Near::from).collect(),
        runs: unusual(options.runs, usual.options.runs),
        cycles: unusual(options.cycles, usual.options.cycles),
        seed: unusual(options.seed, usual.options.seed),
        threads: unusual(options.threads, usual.options.threads),
        cooling: unusual(options.cooling, usual.options.cooling),
        temperatures: unusual(options.temperatures, usual.options.temperatures),
        contact_weight: unusual(options.contact_weight, usual.options.contact_weight),
        same_within: unusual(options.same_within, usual.options.same_within),
        overlap_within: unusual(overlap.within, usual.overlap.within),
        overlap_error: unusual(overlap.error, usual.overlap.error),
        profile: search.profile.then_some(true),
    };
    let mut asked = json!(asked);
    if let Value::Object(fields) = &mut asked {
        let empty = [Value::Null, json!([]), json!({})];
        fields.retain(|name, value| name == "bodies" && !value.is_null() || !empty.contains(value));
    }
    asked
}

fn put<T>(place: &mut T, asked: Option<T>) {
    if let Some(value) = asked {
        *place = value;
    }
}

impl Search {
    pub fn of(
        self,
        snapshot: &Snapshot,
        folders: &Folders,
    ) -> Result<hrpd_project::Search, String> {
        let mut search = hrpd_project::Search {
            phase: self.phase,
            pattern: self.pattern,
            intensities: self.intensities.map(|path| folders.input(&path)),
            points: self.points.map(|path| folders.input(&path)),
            bodies: (self.bodies.map(|asked| bodies(snapshot, asked))).transpose()?,
            limits: self.limits,
            fixed: self.fixed,
            contacts: self.contacts.into_iter().map(Contact::from).collect(),
            ..hrpd_project::Search::default()
        };
        let options = &mut search.options;
        put(&mut options.runs, self.runs);
        put(&mut options.cycles, self.cycles);
        put(&mut options.seed, self.seed);
        put(&mut options.threads, self.threads);
        put(&mut options.cooling, self.cooling);
        put(&mut options.temperatures, self.temperatures);
        put(&mut options.contact_weight, self.contact_weight);
        put(&mut options.same_within, self.same_within);
        put(&mut search.overlap.within, self.overlap_within);
        put(&mut search.overlap.error, self.overlap_error);
        put(&mut search.profile, self.profile);
        Ok(search)
    }
}

/// What speaks against the best solution that the search of `status` found, and then what it rests
/// on where nothing is wrong.
pub fn doubts(status: &JobStatus, found: &Found) -> (Vec<String>, Vec<String>) {
    let (mut doubts, notes) = sorted(&found.warnings, &status.snapshot.experiment);
    if (found.candidates.first()).is_some_and(|best| best.runs.len() < 2) {
        doubts.push(
            "a single run ended at the best solution, which may be a wrong one: search again with \
             more runs or cycles"
                .into(),
        );
    }
    (doubts, notes)
}

/// Adds what a search did so far, and what it found, to the `value` of its job.
pub fn progress(status: &JobStatus, value: &mut Value) {
    value["runs_done"] = json!(status.runs.len());
    value["run_count"] = json!(status.run_count);
    let Some(End::Search { found, .. }) = &status.end else {
        let costs = status.runs.iter().map(|run| run.cost);
        value["lowest_cost"] = json!(costs.reduce(f64::min));
        return;
    };
    let (problems, notes) = doubts(status, found);
    let problems = problems.iter().map(|text| json!({ "text": text }));
    value["problems"] = problems.collect();
    if !notes.is_empty() {
        value["notes"] = json!(notes);
    }
    value["le_bail"] = json!(found.factors.map(Factors::from));
    value["intensities"] = json!(found.observed);
    let solution = |(index, one): (usize, &Candidate)| {
        json!({
            "solution": index + 1,
            "runs": one.runs.len(),
            "cost": one.cost,
            "spread_angstrom": one.spread,
            "atoms": one.atoms,
        })
    };
    let solutions = found.candidates.iter().enumerate().map(solution);
    value["solutions"] = solutions.collect();
}

/// The solution of this number, from 1, that the search of a job found.
pub fn solution(status: &JobStatus, number: usize) -> Result<Solved, String> {
    let id = status.id;
    let found = match &status.end {
        None => return Err(format!("job {id} is still running: see job_status")),
        Some(End::Search { found, .. }) => found,
        Some(End::Failed(reason)) => return Err(format!("job {id} failed: {reason}")),
        Some(_) => return Err(format!("job {id} is no search")),
    };
    let one = number
        .checked_sub(1)
        .and_then(|index| found.candidates.get(index));
    one.map(|one| one.solved.clone()).ok_or_else(|| {
        let count = found.candidates.len();
        format!("job {id} has no solution {number}: it found {count}")
    })
}

/// The positions of a phase that a search can move, with what it does to each.
pub fn positions_of(phase: &Phase, bodies: &[Body]) -> Result<Params, String> {
    guarded(|| hrpd_search::positions(phase, bodies).map_err(|error| error.to_string()))
}

/// The phase a solution is of, and its positions: besides them it has the cell and the zero of the
/// Le Bail fit.
pub fn positions(experiment: &Experiment, solved: &Solved) -> Option<(String, Vec<String>)> {
    let bodies = solved.bodies.as_ref().unwrap_or(&experiment.bodies);
    let phases = (experiment.patterns.iter()).flat_map(|member| &member.setup.phases);
    phases.into_iter().find_map(|phase| {
        let own = positions_of(phase, bodies).ok()?;
        let own = own
            .into_keys()
            .filter(|name| solved.values.contains_key(name));
        let own: Vec<_> = own.collect();
        (!own.is_empty()).then(|| (phase.name.clone(), own))
    })
}

/// The positions of a solution that no refinement moves until they are freed.
pub fn still_fixed(snapshot: &Snapshot, solved: &Solved) -> Vec<String> {
    let Some((_, mut positions)) = positions(&snapshot.experiment, solved) else {
        return Vec::new();
    };
    positions.retain(|name| {
        (snapshot.params.get(name)).is_some_and(|param| param.state == State::Fixed)
    });
    positions
}
