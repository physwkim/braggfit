//! What a project shows, in the form that every front end gives it.

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use crate::engine::{Body, Found as Measured, Magnetic, Params, Phase, Radiation, Site, Status};
use crate::project::bragg::{extracted, left_out, partition};
use crate::project::net::net_moments;
use crate::project::{
    Author, Command, End, FileEnd, FileResult, Job, JobStatus, Kind, Method, Origin, Project,
    ProjectError, Reached, Reply, Report, Snapshot, calibration, mirror, moments,
    steps::{last_freed, lineage},
};
use serde::Serialize;
use serde_json::{Value, json};

pub use crate::mcp::bodies::{Centre, Form, Gathered, bodies, body, examples as example_bodies};
use crate::mcp::cells;
use crate::mcp::cif;
pub use crate::mcp::cif::{operation_text, with_esd};
use crate::mcp::curves::of_outcome;
pub use crate::mcp::curves::{
    Added, Curves, Mark, MarkRow, Region, Scattering, marks, reflections,
};
use crate::mcp::magnetic;
use crate::mcp::magnetic_cif;
pub use crate::mcp::models::{background_parts, brief, brief_command, corrections, parts, terms};
use crate::mcp::modulated;
use crate::mcp::programs::Program;
use crate::mcp::restraints;
use crate::mcp::result::text;
pub use crate::mcp::result::{
    BraggR, Factors, Grade, Judged, PatternResult, PatternStatistics, Problem, Refined, counted,
    number, parse_list, parse_value, problems, state,
};
use crate::mcp::search;
use crate::mcp::survey;
use crate::mcp::waves;
pub use crate::project::axis::{Across, Axis, Places, Ruler};
pub use crate::project::structures;

pub fn words(error: ProjectError) -> String {
    match error {
        ProjectError::Stale { .. } => format!(
            "{error}. Someone changed the project since; look at list_snapshots and compare \
             before trying again"
        ),
        ProjectError::Replaced(_) => format!("{error}. {LOOK_FIRST}"),
        _ => error.to_string(),
    }
}

pub const LOOK_FIRST: &str =
    "Call view_state for its revision, and look at what it holds before you change it";

pub fn went_on(current: &Snapshot) -> String {
    format!(
        "the project was changed since: its current revision is {}. {LOOK_FIRST}",
        current.revision
    )
}

/// `*` in a pattern stands for any text.
pub fn matches(pattern: &str, name: &str) -> bool {
    let mut parts = pattern.split('*');
    let first = parts.next().unwrap_or_default();
    let Some(mut rest) = name.strip_prefix(first) else {
        return false;
    };
    let mut parts = parts.peekable();
    if parts.peek().is_none() {
        return rest.is_empty();
    }
    while let Some(part) = parts.next() {
        if parts.peek().is_none() {
            return rest.ends_with(part);
        }
        let Some(at) = rest.find(part) else {
            return false;
        };
        rest = &rest[at + part.len()..];
    }
    true
}

pub fn origin(origin: &Origin) -> Value {
    match origin {
        Origin::Start => json!("start"),
        Origin::Changed(command) => brief_command(command),
        Origin::Refined { method, .. } => json!({ "refine": { "method": method } }),
        Origin::Imported { from } => json!({ "imported": from }),
        Origin::Undone { revision } => json!({ "undo": { "back_to": revision } }),
        Origin::Redone { revision } => json!({ "redo": { "back_to": revision } }),
    }
}

/// A line of the history.
#[derive(Debug, Serialize)]
pub struct Entry {
    pub revision: u64,
    pub author: Author,
    pub made_by: Value,
    /// Made by the same call as the one before it: undo takes both back.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub same_step: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rwp_percent: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chi2: Option<f64>,
}

impl Entry {
    pub fn new(snapshot: &Snapshot) -> Self {
        let factors = match &snapshot.origin {
            Origin::Refined { report, .. } => Some(Factors::from(report.factors)),
            _ => None,
        };
        Self {
            revision: snapshot.revision,
            author: snapshot.author,
            made_by: origin(&snapshot.origin),
            same_step: snapshot.same_step,
            rwp_percent: factors.as_ref().map(|f| f.rwp_percent),
            chi2: factors.map(|f| f.chi2),
        }
    }
}

pub fn history(project: &Project) -> Result<Vec<Arc<Snapshot>>, String> {
    match project.execute(Command::History).map_err(words)? {
        Reply::History(history) => Ok(history),
        _ => unreachable!("the reply to this request"),
    }
}

pub fn shown(project: &Project, revision: Option<u64>) -> Result<Arc<Snapshot>, String> {
    let request = Command::Show { revision };
    match project.execute(request).map_err(words)? {
        Reply::Snapshot(snapshot) => Ok(snapshot),
        _ => unreachable!("the reply to this request"),
    }
}

pub fn job_status(project: &Project, id: u64) -> Result<JobStatus, String> {
    match project.execute(Command::Job { id }).map_err(words)? {
        Reply::Job(status) => Ok(status),
        _ => unreachable!("the reply to this request"),
    }
}

/// The one asked for, or the only one.
pub fn one<T>(
    items: Vec<T>,
    asked: Option<&str>,
    what: &str,
    name: impl Fn(&T) -> &str,
) -> Result<T, String> {
    let names = items.iter().map(&name).collect::<Vec<_>>().join(", ");
    let mut found = items
        .into_iter()
        .filter(|item| asked.is_none_or(|asked| name(item) == asked));
    match (found.next(), found.next()) {
        (Some(item), None) => Ok(item),
        (None, _) => Err(match asked {
            Some(asked) if !names.is_empty() => {
                format!("there is no {what} {asked}; there are: {names}")
            }
            _ => format!("there is no {what}"),
        }),
        (Some(_), Some(_)) => Err(format!("say which {what}: {names}")),
    }
}

pub fn pattern_name(snapshot: &Snapshot, asked: Option<&str>) -> Result<String, String> {
    let patterns = snapshot.experiment.patterns.iter();
    let names = patterns.map(|member| member.name.clone()).collect();
    one(names, asked, "pattern", |name| name)
}

/// Whether a command starts parameters anew that may have been tied.
pub fn makes_parameters_anew(command: &Command) -> bool {
    matches!(
        command,
        Command::SetMagnetic {
            magnetic: Some(_),
            ..
        } | Command::SetModulated {
            modulated: Some(_),
            ..
        } | Command::SetFaults {
            faults: Some(_),
            ..
        }
    )
}

/// What a snapshot holds, without its parameters. Only a magnetic or modulated structure and the
/// faults of a stack have their numbers in it, as set_model takes them.
pub fn model(snapshot: &Snapshot) -> Value {
    /// What a pattern of times of flight or energies does not have or use.
    const OF_ANGLES: [&str; 3] = ["lines", "axial", "radius_mm"];
    const OF_PEAKS: [&str; 9] = [
        "lines",
        "shape",
        "axial",
        "radius_mm",
        "sampling",
        "background_terms",
        "background_parts",
        "background_filter",
        "background_least",
    ];

    const OF_DATA: [&str; 7] = [
        "points",
        "excluded",
        "points_excluded",
        "sampling",
        "sigma_in_data",
        "weighting",
        "weight",
    ];

    let all = snapshot.experiment.patterns.iter();
    let own = all.flat_map(|member| &member.setup.phases);
    let own = own.filter(|phase| phase.magnetic.is_some());
    let now: BTreeMap<&String, Option<Magnetic>> = own
        .map(|phase| {
            let now = magnetic::current(snapshot, &phase.name);
            (&phase.name, now.ok().flatten())
        })
        .collect();
    let patterns = snapshot.experiment.patterns.iter().map(|member| {
        let setup = &member.setup;
        let two_theta = &setup.data.two_theta;
        let phases = setup.phases.iter().map(|phase| {
            let atoms = phase.sites().len();
            let mut shown = json!({
                "name": phase.name,
                "space_group": cif::space_group(phase),
                "atoms": atoms,
                "own_shape": phase.shape,
            });
            if !phase.symmetry().is_empty() {
                shown["symmetry"] = json!(phase.symmetry());
            }
            if let Some(listing) = &phase.intensities {
                let count = listing.reflections.len();
                shown["intensities"] = json!({ "amount": listing.amount, "reflections": count });
            }
            if !phase.form_factors.is_empty() {
                shown["form_factors"] = json!(phase.form_factors);
            }
            if !phase.lengths.is_empty() {
                shown["scattering_lengths"] = json!(phase.lengths);
            }
            if !phase.shells.is_empty() {
                shown["shells"] = json!(phase.shells);
            }
            if let Some(faults) = &phase.faults {
                shown["faults"] = json!(faults.with_values(&phase.name, &snapshot.params));
            }
            if setup.radiation.is_x_ray() {
                shown["anomalous"] = json!(phase.anomalous);
            }
            if phase.own_widths {
                shown["own_widths"] = json!(true);
            }
            if phase.lebail {
                shown["lebail"] = json!(true);
            }
            if !phase.extraction.is_whole() {
                shown["extraction"] = json!(phase.extraction);
            }
            if let Some(size) = phase.particle_um {
                shown["particle_um"] = json!(size);
            }
            if let Some(own) = &phase.magnetic {
                let now = now.get(&phase.name).and_then(Option::as_ref);
                shown["magnetic"] = json!(now.unwrap_or(own));
            }
            if let Some(own) = &phase.modulated {
                let now = modulated::current(snapshot, &phase.name).ok().flatten();
                shown["modulated"] = json!(now.as_ref().unwrap_or(own));
            }
            shown
        });
        let measured = snapshot
            .measured(&member.name)
            .map_or(two_theta.len(), |d| d.two_theta.len());
        let axis = Axis::of(setup);
        let mut shown = json!({
            "name": member.name,
            "points": two_theta.len(),
            axis.column(): [two_theta.first(), two_theta.last()],
            "excluded": snapshot.excluded(&member.name),
            "points_excluded": measured - two_theta.len(),
            "lines": mirror::lines(snapshot, &member.name),
            "radiation": setup.radiation,
            "shape": setup.shape.as_ref().map_or_else(|| json!("default"), |shape| json!(shape)),
            "axial": setup.axial,
            "radius_mm": setup.radius_mm,
            "sampling": setup.sampling,
            "sigma_in_data": setup.data.sigma.is_some(),
            "weighting": setup.weighting,
            "weight": member.weight,
            "background_terms": setup.background_terms,
            "background_parts":
                setup.background_parts.iter().map(|part| brief(&part.spec())).collect::<Vec<_>>(),
            "background_filter": setup.background_filter,
            "background_least": setup.background_least,
            "corrections": setup.terms.iter().map(|term| brief(&term.spec())).collect::<Vec<_>>(),
            "max_iterations": setup.max_iterations,
            "phases": phases.collect::<Vec<_>>(),
        });
        let peaks = snapshot.peaks(&member.name).len();
        if peaks > 0 {
            shown["peaks"] = json!(peaks);
        }
        if let Some(offer) = calibration::offered(snapshot, &member.name) {
            shown["calibration_in_file"] = json!(offer);
        }
        if axis == Axis::Energy {
            shown["radiation"] = json!("x_ray");
        }
        let idle: &[&str] = match axis {
            Axis::Angle => &[],
            Axis::Time | Axis::Energy => &OF_ANGLES,
            Axis::Number => &OF_PEAKS[1..],
            Axis::Distance => &OF_PEAKS,
        };
        if let Some(shown) = shown.as_object_mut() {
            shown.retain(|name, _| !idle.contains(&name.as_str()));
            if let Err(none) = snapshot.need_data("a fit") {
                let of_data =
                    |name: &String| *name == axis.column() || OF_DATA.contains(&name.as_str());
                shown.retain(|name, _| !of_data(name));
                shown.insert("data".into(), json!(none.to_string()));
            }
        }
        shown
    });
    json!(patterns.collect::<Vec<_>>())
}

/// What the patterns of a snapshot are fitted under together, as set_model takes it.
#[derive(Debug, PartialEq, Serialize)]
pub struct Together {
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub restraints: Vec<String>,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub restraints_by_chi2: bool,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub bodies: Vec<Body>,
}

impl Together {
    pub fn of(snapshot: &Snapshot) -> Self {
        let experiment = &snapshot.experiment;
        Self {
            restraints: experiment.restraints.iter().map(restraints::text).collect(),
            restraints_by_chi2: experiment.restraints_by_chi2,
            bodies: experiment.bodies.clone(),
        }
    }
}

/// The peak shapes that only a phase takes: with the axial divergence of the pattern, or with S/L
/// and H/L of its own.
pub fn diverging_shapes() -> Vec<Value> {
    vec![
        json!({ "name": "thompson_cox_hastings", "axial": true }),
        json!({ "name": "pseudo_voigt", "eta": [0.5, 0.0], "axial": true }),
        json!({ "name": "thompson_cox_hastings", "axial": [0.01, 0.01] }),
        json!({ "name": "pseudo_voigt", "eta": [0.5, 0.0], "axial": [0.01, 0.01] }),
    ]
}

/// Those over times of flight, for a pulse without a rise and decay of its own, and over
/// energies. The rules go by d (Å) or by the energy (keV) there.
pub fn shapes_by(axis: Axis) -> Vec<Value> {
    let sigma = match axis {
        Axis::Angle => return shapes(),
        Axis::Time => json!({ "sigma1": 25.0, "sigma2": 1.0, "gamma1": 2.0 }),
        Axis::Energy => json!({ "sigma0": 4e-3, "sigma1": 4e-4 }),
        Axis::Number | Axis::Distance => return Vec::new(),
    };
    let half =
        |variance: f64| json!({ "U": 0.0, "V": 0.0, "W": variance, "eta": 0.5, "eta_slope": 0.0 });
    let variance = if axis == Axis::Time { 25.0 } else { 4e-3 };
    let goes =
        |shape: &Value| shape.get("asymmetry").is_none() && shape["name"] != "triple_pseudo_voigt";
    let mut all: Vec<Value> = shapes().into_iter().filter(goes).collect();
    for shape in &mut all {
        let is_split = shape["name"] == "split_pseudo_voigt";
        if let Some(instrument) = shape.get_mut("instrument") {
            *instrument = match is_split {
                true => sigma.clone(),
                false => json!({ "left": half(variance), "right": half(variance) }),
            };
        }
        if let Some(places) = shape.get_mut("angles") {
            *places = match axis {
                Axis::Time => json!([1.0, 3.0]),
                _ => json!([20.0, 60.0]),
            };
        }
    }
    all
}

/// Every peak shape that set_model takes, as an example.
pub fn shapes() -> Vec<Value> {
    vec![
        json!({ "name": "thompson_cox_hastings" }),
        json!({
            "name": "thompson_cox_hastings",
            "asymmetry": [0.0, 0.0, 0.0, 0.0],
            "asymmetry_below": 60.0,
        }),
        json!({ "name": "gaussian" }),
        json!({ "name": "lorentzian" }),
        json!({ "name": "modified_lorentzian" }),
        json!({ "name": "intermediate_lorentzian" }),
        json!({ "name": "pseudo_voigt", "eta": [0.5, 0.0] }),
        json!({ "name": "pearson_vii", "m": [2.0, 0.0, 0.0] }),
        json!({
            "name": "split_pseudo_voigt",
            "eta": [0.5, 0.0],
            "eta_right": [0.5, 0.0],
            "wider": [0.0, 0.0, 0.0],
        }),
        json!({
            "name": "split_pseudo_voigt",
            "instrument": { "U": 1e-4, "V": -1e-4, "W": 1e-4, "X": 0.01, "Y": 0.0 },
        }),
        json!({
            "name": "thompson_cox_hastings",
            "instrument": {
                "left": { "U": 1e-4, "V": -1e-4, "W": 1e-4, "eta": 0.5, "eta_slope": 0.0 },
                "right": { "U": 1e-4, "V": -1e-4, "W": 1e-4, "eta": 0.5, "eta_slope": 0.0 },
            },
        }),
        json!({
            "name": "triple_pseudo_voigt",
            "eta": [0.5, 0.0],
            "satellites": [0.01, 0.01],
            "offset": 0.002,
        }),
        json!({
            "name": "triple_pseudo_voigt",
            "eta": [0.5, 0.0],
            "satellites": [0.01, 0.01],
            "offset": 0.002,
            "asymmetry": [0.0, 0.0, 0.0, 0.0],
            "asymmetry_below": 60.0,
        }),
        json!({
            "name": "numerical",
            "angles": [30.0, 90.0],
            "table": [[-2.0, 0.0, 0.0], [0.0, 1.0, 1.0], [2.0, 0.0, 0.0]],
        }),
        json!({
            "name": "numerical",
            "angles": [30.0, 90.0],
            "table": [[-2.0, 0.0, 0.0], [0.0, 1.0, 1.0], [2.0, 0.0, 0.0]],
            "asymmetry": [0.0, 0.0, 0.0, 0.0],
            "asymmetry_below": 60.0,
        }),
    ]
}

/// Both ways to give the scattering curve of an atom.
pub fn example_form_factors() -> Value {
    json!({
        "O1": { "gaussians": { "terms": [[3.0, 13.3], [2.3, 5.7]], "constant": 0.25 } },
        "O2": { "table": [[0.0, 8.0], [0.5, 2.3], [1.0, 1.4], [2.0, 0.5]] },
    })
}

/// Layers in the cubic order with faults, and layers of two kinds in a crystal of so many.
pub fn example_faults() -> Value {
    json!([
        {
            "layers": [{ "name": "A", "atoms": ["C1"] }],
            "transitions": [
                { "from": "A", "to": "A", "shift": [1.0 / 3.0, 2.0 / 3.0, 1.0] },
                { "from": "A", "to": "A", "probability": 0.05, "shift": [0.0, 0.0, 1.0] },
            ],
            "count": "infinite",
        },
        {
            "layers": [{ "name": "A", "atoms": ["Si1", "O1"] }, { "name": "B", "atoms": ["Si2", "O1"] }],
            "transitions": [
                { "from": "A", "to": "A", "probability": 0.2, "shift": [0.0, 0.0, 1.0], "spread": [0.0, 0.01] },
                { "from": "A", "to": "B", "shift": [0.0, 0.5, 1.0] },
                { "from": "B", "to": "A", "shift": [0.0, 0.5, 1.0],
                    "spread": [0.02, 0.01, 0.01, 0.0, 0.0, 0.005] },
            ],
            "count": { "mean": 40.0 },
            "texture": { "axis": "scattering_vector", "march": 0.8 },
        },
    ])
}

/// Atoms spread evenly over a sphere, with harmonics of the density, and through bodies.
pub fn example_shells() -> Value {
    json!({ "C1": { "radius": 3.55, "order": 0 }, "C2": { "radius": 3.55, "order": 10 },
        "C3": { "ball": { "radius": 3.5 } }, "C6": { "thinning_ball": { "radius": 3.5 } },
        "C4": { "ellipsoid": { "radii": [3.0, 4.0, 5.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0] } },
        "C5": { "cylinder": { "radii": [3.0, 4.0], "length": 10.0, "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0] } } })
}

/// Both ways to give the scattering length (fm) of an atom.
pub fn example_scattering_lengths() -> Value {
    json!({ "O1": 5.803, "Gd1": [6.5, -13.82] })
}

pub fn example_restraints() -> Vec<&'static str> {
    vec![
        "A: Si - O 1-x,y,z = 1.61 ± 0.01",
        "A: O - Si - O x,-y,z = 109.5 ± 1",
        "A: O - Si - O x,-y,z - Al = 180 ± 5",
        "A: moment Fe1 = 4 ± 0.1",
        "A: real part of wave 1 of Fe1 = 3 ± 0.1",
        "sum: 1 A/Si/occ + 1 A/Al/occ = 1 ± 0.01",
    ]
}

/// The phase of that name in any of the patterns; without a name the only one.
pub fn phase_of(snapshot: &Snapshot, name: Option<&str>) -> Result<Phase, String> {
    let mut phases: Vec<Phase> = Vec::new();
    for own in (snapshot.experiment.patterns.iter()).flat_map(|member| &member.setup.phases) {
        if !phases.iter().any(|known| known.name == own.name) {
            phases.push(own.clone());
        }
    }
    one(phases, name, "phase", |own: &Phase| &own.name)
}

/// The reach (Å) of [`geometry`] when nobody says another.
pub const REACH: f64 = 2.5;

pub fn geometry(
    project: &Project,
    revision: Option<u64>,
    reach: f64,
) -> Result<(Arc<Snapshot>, Vec<Measured>), String> {
    let request = Command::Geometry { revision, reach };
    match project.execute(request).map_err(words)? {
        Reply::Geometry { snapshot, found } => Ok((snapshot, found)),
        _ => unreachable!("the reply to this request"),
    }
}

/// A refinement and what it calculated.
#[derive(Debug)]
pub struct Found {
    pub judged: Judged,
    pub snapshot: Arc<Snapshot>,
    pub params: Params,
    pub curves: Vec<Curves>,
}

/// What a fit of `experiment` found.
pub fn of_fit(
    experiment: &crate::engine::Experiment,
    method: Method,
    outcome: &crate::engine::Outcome,
) -> (Judged, Vec<Curves>) {
    let curves = of_outcome(experiment, outcome);
    let phases = outcome.patterns.iter().flat_map(|fitted| &fitted.phases);
    let (mut of_moments, mut net) = (Vec::new(), Vec::new());
    if method == Method::Rietveld {
        of_moments = moments::problems_of(outcome);
        let covariance = outcome.covariance.as_ref();
        match net_moments(experiment, phases, &outcome.params, covariance) {
            Ok(found) => net = found,
            Err(reason) => of_moments.push(format!("no net moment: {reason}")),
        }
    }
    let mut judged = Judged::new(&Report::from(outcome), experiment, of_moments);
    judged.net_moments = net;
    judged.method = Some(method);
    judged.look_at(
        &curves,
        partition(
            experiment,
            &outcome.params,
            method,
            &extracted(experiment, outcome),
        ),
    );
    (judged, all_of(experiment, method, outcome))
}

/// Those of the patterns that a fit left out too, if the structure gives them.
fn all_of(
    experiment: &crate::engine::Experiment,
    method: Method,
    outcome: &crate::engine::Outcome,
) -> Vec<Curves> {
    let mut curves = of_outcome(experiment, outcome);
    for (member, own) in left_out(experiment, method, outcome).unwrap_or_default() {
        let (calculated, background) = (&own.calculated, &own.background);
        let own = Curves::new(&member.name, &member.setup, calculated, background, 0);
        curves.push(own);
    }
    let place = |own: &Curves| {
        let mut members = experiment.patterns.iter();
        members.position(|member| member.name == own.pattern)
    };
    curves.sort_by_key(place);
    curves
}

/// Of the pattern `file`, from 1, of a sequence.
pub fn of_file(project: &Project, id: u64, file: usize) -> Result<Found, String> {
    let Reply::Opened { opened, method } =
        (project.execute(Command::OpenFile { id, file })).map_err(words)?
    else {
        unreachable!("the reply to this request");
    };
    let (mut judged, curves) = of_fit(&opened.snapshot.experiment, method, &opened.outcome);
    judged.job = Some(id);
    judged.file = Some(file);
    Ok(Found {
        judged,
        snapshot: opened.snapshot,
        params: opened.outcome.params,
        curves,
    })
}

/// The excluded regions of a pattern, in order and apart from each other.
pub fn excluded(snapshot: &Snapshot, pattern: &str) -> Vec<[f64; 2]> {
    joined(snapshot.excluded(pattern))
}

fn joined(regions: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut sorted = regions.to_vec();
    sorted.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut out: Vec<[f64; 2]> = Vec::new();
    for [low, high] in sorted {
        match out.last_mut() {
            Some(last) if low <= last[1] => last[1] = last[1].max(high),
            _ => out.push([low, high]),
        }
    }
    out
}

pub fn of_job(status: &JobStatus) -> Result<Found, String> {
    let id = status.id;
    match &status.end {
        None => Err(format!("job {id} is still running: see job_status")),
        Some(End::Failed(reason)) => Err(format!("job {id} failed: {reason}")),
        Some(End::Sequence { .. }) => Err(format!(
            "job {id} is a sequence: say which `file`, or see job_status"
        )),
        Some(End::Search { .. } | End::Index { .. } | End::Waves { .. }) => {
            Err(format!("job {id} is a search: see job_status"))
        }
        Some(End::Compare { .. }) => {
            Err(format!("job {id} is a comparison of cells: see job_status"))
        }
        Some(End::Survey { .. }) => Err(format!(
            "job {id} looked at the structures of files: see job_status"
        )),
        Some(End::Refined { outcome, committed }) => {
            let (mut judged, curves) = of_fit(&status.snapshot.experiment, status.method, outcome);
            judged.job = Some(id);
            judged.revision = committed.as_ref().map(|snapshot| snapshot.revision);
            Ok(Found {
                judged,
                snapshot: Arc::clone(committed.as_ref().unwrap_or(&status.snapshot)),
                params: outcome.params.clone(),
                curves,
            })
        }
    }
}

fn refinement(project: &Project) -> Option<JobStatus> {
    project.last(Kind::Refinement).map(|job| job.status())
}

/// The curves of a snapshot: those of the refinement that made it, or calculated from its
/// structure.
pub fn curves(project: &Project, snapshot: &Snapshot) -> Result<Vec<Curves>, String> {
    if let Some(job) = project.refinement_of(snapshot.revision) {
        let status = job.status();
        if let Some(End::Refined { outcome, .. }) = &status.end {
            return Ok(all_of(&status.snapshot.experiment, status.method, outcome));
        }
    }
    if let Some((Method::LeBail, _)) = snapshot.refined()
        && snapshot.extracted().is_empty()
    {
        return Err(format!(
            "snapshot {} is a Le Bail fit that an older BraggFit saved, without the intensities: \
             refine again to see it",
            snapshot.revision
        ));
    }
    let request = Command::Calculate {
        revision: Some(snapshot.revision),
    };
    let Reply::Calculated { patterns, .. } = project.execute(request).map_err(words)? else {
        unreachable!("the reply to this request");
    };
    Ok(of_calculated(&snapshot.experiment, &patterns))
}

fn of_calculated(
    experiment: &crate::engine::Experiment,
    patterns: &[crate::engine::Calculation],
) -> Vec<Curves> {
    let members = experiment.patterns.iter().zip(patterns);
    let of = |(member, done): (&crate::engine::Member, &crate::engine::Calculation)| {
        Curves::new(
            &member.name,
            &member.setup,
            &done.calculated,
            &done.background,
            0,
        )
    };
    members.map(of).collect()
}

/// The curves at a step of a running fit.
pub fn curves_at(reached: &Reached) -> Result<Vec<Curves>, String> {
    let patterns = reached.calculated().map_err(|error| error.to_string())?;
    Ok(of_calculated(&reached.values.experiment, &patterns))
}

/// The refinement or sequence that is running.
fn fitting(project: &Project) -> Option<Arc<Job>> {
    let fits = |job: &Arc<Job>| matches!(job.kind(), Kind::Refinement | Kind::Sequence);
    project.job().filter(|job| fits(job) && job.running())
}

/// Whether job `id` is a refinement or a sequence that is running.
pub fn refines(project: &Project, id: u64) -> bool {
    fitting(project).is_some_and(|job| job.id() == id)
}

/// Where the refinement or sequence that is running now is.
pub fn reached(project: &Project) -> Result<Reached, String> {
    let job = fitting(project).ok_or("no refinement is running")?;
    job.watch();
    job.reached().ok_or_else(|| {
        let id = job.id();
        format!("job {id} has not made a step since it is looked at, or has just ended: ask again")
    })
}

/// Of the curves of snapshot `revision`, those that can be laid over `pattern` on `axis`.
pub fn overlay<'a>(
    curves: &'a [Curves],
    revision: u64,
    pattern: &str,
    axis: Axis,
) -> Result<&'a Curves, String> {
    let found = curves.iter().find(|own| own.pattern == pattern);
    let found = found.ok_or_else(|| format!("snapshot {revision} has no pattern {pattern}"))?;
    match found.axis == axis {
        true => Ok(found),
        false => Err(format!(
            "in snapshot {revision} {pattern} is by {}, not by {}",
            found.axis.title(),
            axis.title()
        )),
    }
}

pub const ONE_OF: &str = "give `job` or `revision`, not both";
pub const FILE_ALONE: &str = "`file` is one of a sequence: give its `job` too";

/// As [`of_job`], with what was freed last before a refinement that did not converge.
fn ended(project: &Project, status: &JobStatus) -> Result<Found, String> {
    let mut found = of_job(status)?;
    if !found.judged.converged {
        let mut history = history(project)?;
        let end = (history.iter()).position(|snapshot| Arc::ptr_eq(snapshot, &status.snapshot));
        history.truncate(end.map_or(0, |end| end + 1));
        found.judged.last_freed = last_freed(&history);
    }
    Ok(found)
}

/// A refinement by its job, with `file` that of one pattern of a sequence; or by the snapshot it
/// made; without either the last one.
pub fn found(
    project: &Project,
    job: Option<u64>,
    file: Option<usize>,
    revision: Option<u64>,
) -> Result<Found, String> {
    match (job, file, revision) {
        (Some(_), _, Some(_)) => return Err(ONE_OF.into()),
        (None, Some(_), _) => return Err(FILE_ALONE.into()),
        (Some(id), Some(file), None) => return of_file(project, id, file),
        (Some(id), None, None) => return ended(project, &job_status(project, id)?),
        (None, None, _) => {}
    }
    let history = history(project)?;
    let current = match revision {
        Some(_) => shown(project, revision)?,
        None => Arc::clone(history.last().expect("never empty")),
    };
    if revision.is_none() {
        // One that made no snapshot is the last word on the snapshot it started from.
        if let Some(status) = refinement(project)
            && Arc::ptr_eq(&status.snapshot, &current)
        {
            return ended(project, &status);
        }
    }
    let line = match revision {
        Some(_) => vec![&*current],
        None => lineage(&history),
    };
    for (index, snapshot) in line.into_iter().enumerate() {
        let Origin::Refined { method, report } = &snapshot.origin else {
            if revision.is_some() {
                return Err(format!(
                    "snapshot {} was not made by a refinement: see list_snapshots",
                    snapshot.revision
                ));
            }
            continue;
        };
        let (mut of_moments, mut net) = (Vec::new(), Vec::new());
        let mut phases = (snapshot.experiment.patterns.iter()).flat_map(|m| &m.setup.phases);
        if *method == Method::Rietveld
            && phases.any(|phase| phase.magnetic.is_some() || phase.modulated.is_some())
        {
            let covariance = (snapshot.fit.as_ref()).and_then(|fit| fit.covariance.as_ref());
            match structures(snapshot) {
                Ok(all) => {
                    let phases: Vec<Phase> = all.into_iter().flat_map(|(_, own)| own).collect();
                    of_moments =
                        moments::problems(&phases, &snapshot.params, &report.values, covariance);
                    let experiment = &snapshot.experiment;
                    match net_moments(experiment, &phases, &snapshot.params, covariance) {
                        Ok(found) => net = found,
                        Err(reason) => of_moments.push(format!("no net moment: {reason}")),
                    }
                }
                Err(reason) => of_moments.push(format!("moments not checked: {reason}")),
            }
        }
        let mut judged = Judged::new(report, &snapshot.experiment, of_moments);
        judged.net_moments = net;
        judged.revision = Some(snapshot.revision);
        judged.method = Some(*method);
        if index > 0 {
            judged.note = Some(format!(
                "the project was changed since: its current snapshot is {}",
                current.revision
            ));
        }
        let curves = curves(project, snapshot);
        if let Err(reason) = &curves {
            judged.remark(&format!("no regions: {reason}"));
        }
        let curves = curves.unwrap_or_default();
        judged.look_at(
            &curves,
            partition(
                &snapshot.experiment,
                &snapshot.params,
                *method,
                snapshot.extracted(),
            ),
        );
        return Ok(Found {
            judged,
            snapshot: Arc::new(snapshot.clone()),
            params: snapshot.params.clone(),
            curves,
        });
    }
    Err("nothing was refined yet".into())
}

/// A phase of a pattern where the parameters have it.
pub struct PhaseNow {
    pub pattern: String,
    pub name: String,
    pub space_group: String,
    pub cell: [f64; 6],
    pub sites: Vec<Site>,
}

pub fn phases(snapshot: &Snapshot) -> Result<Vec<PhaseNow>, String> {
    let all = structures(snapshot)?.into_iter();
    let all = all.flat_map(|(pattern, phases)| {
        phases.into_iter().map(move |phase| PhaseNow {
            pattern: pattern.clone(),
            space_group: cif::space_group(&phase),
            cell: phase.cell(),
            sites: phase.sites(),
            name: phase.name,
        })
    });
    Ok(all.collect())
}

/// Of a parameter of a phase, such as `a` or `La/uiso`, whether the patterns share it or not.
pub(crate) fn esd_of(
    snapshot: &Snapshot,
    pattern: &str,
    phase: &str,
    parameter: &str,
) -> Option<f64> {
    let shared = format!("{phase}/{parameter}");
    let own = format!("{pattern}/{shared}");
    let used = match snapshot.params.contains_key(&own) {
        true => own,
        false => shared,
    };
    let (_, report) = snapshot.refined()?;
    let value = report.values.iter().find(|value| value.name == used);
    value.and_then(|value| value.esd)
}

/// The CIF of a phase, of `pattern` where the patterns do not agree on it.
pub fn structure(
    snapshot: &Snapshot,
    pattern: Option<&str>,
    phase: Option<&str>,
) -> Result<String, String> {
    written(snapshot, pattern, phase, Layout::Cif)
}

/// As [`structure`], for a `path` that ends in `.mcif` as magnetic CIF with the moments, in .ace,
/// .cel or .stin for the program that reads such files.
pub fn structure_file(
    snapshot: &Snapshot,
    pattern: Option<&str>,
    phase: Option<&str>,
    path: &Path,
) -> Result<Vec<u8>, String> {
    let ending = path.extension().unwrap_or_default();
    if let Some(program) = Program::of(path) {
        let text = written(snapshot, pattern, phase, Layout::Program(program))?;
        return Ok(program.bytes(&text));
    }
    let form = match ending.eq_ignore_ascii_case("mcif") {
        true => Layout::Magnetic,
        false => Layout::Cif,
    };
    written(snapshot, pattern, phase, form).map(String::into_bytes)
}

#[derive(Clone, Copy, PartialEq)]
enum Layout {
    Cif,
    Magnetic,
    Program(Program),
}

fn written(
    snapshot: &Snapshot,
    pattern: Option<&str>,
    phase: Option<&str>,
    form: Layout,
) -> Result<String, String> {
    let with_moments = form == Layout::Magnetic;
    let covariance = snapshot
        .fit
        .as_ref()
        .and_then(|fit| fit.covariance.as_ref());
    let volumes = crate::engine::volumes(&*snapshot.experiment, &snapshot.params, covariance)
        .map_err(|error| error.to_string())?;
    let mut found: Vec<(String, String)> = Vec::new();
    let mut seen: Vec<(String, String)> = Vec::new();
    let asked_other = |name: &str| phase.is_some_and(|asked| asked != name);
    for (name, phases) in structures(snapshot)? {
        if pattern.is_some_and(|asked| asked != name) {
            continue;
        }
        for phase in &phases {
            // X-ray patterns have the phase without its moments.
            if with_moments && phase.magnetic.is_none() && phase.modulated.is_none() {
                continue;
            }
            let volume = (volumes.iter())
                .find(|own| own.phase == format!("{name}/{}", phase.name))
                .or_else(|| volumes.iter().find(|own| own.phase == phase.name));
            let volume_esd = volume.and_then(|own| own.esd);
            let esd = |parameter: &str| esd_of(snapshot, &name, &phase.name, parameter);
            let text = match form {
                Layout::Magnetic | Layout::Program(_) if asked_other(&phase.name) => continue,
                Layout::Magnetic => magnetic_cif::write(phase, volume_esd, esd)?,
                Layout::Cif => cif::write(phase, volume_esd, esd)?,
                Layout::Program(program) => program.write(phase)?,
            };
            let text = match &phase.modulated {
                Some(_) => {
                    format!("# The average structure: the waves of the phase are left out\n{text}")
                }
                None => text,
            };
            seen.push((name.clone(), phase.name.clone()));
            let made = (phase.name.clone(), text);
            if !found.contains(&made) {
                found.push(made);
            }
        }
    }
    if with_moments && found.is_empty() {
        return Err("no such phase has magnetic moments".to_owned());
    }
    let same = |name: &str| found.iter().filter(|(other, _)| other == name).count();
    if let Some((name, _)) = (found.iter())
        .filter(|(name, _)| phase.is_none_or(|asked| asked == name))
        .find(|(name, _)| same(name) > 1)
    {
        return Err(format!(
            "{name} is not the same in every pattern: say which pattern"
        ));
    }
    let (phase, mut text) = one(found, phase, "phase", |(name, _)| name)?;
    if matches!(form, Layout::Program(_)) {
        return Ok(text);
    }
    seen.retain(|(_, own)| *own == phase);
    for (name, _) in &seen {
        if seen.len() > 1 {
            let block = cif::data_name(&format!("{phase}_{name}"));
            text += &format!("data_{block}\n_pd_block_id {}\n", cif::quoted(name));
        }
        text += &cif::measurement(snapshot, name, Some(&phase))?;
    }
    Ok(text)
}

/// The most files of a sequence in one answer, a line of each.
const LINES: usize = 20;
/// The most in full.
const FILES: usize = 10;

fn line_of_file(number: usize, file: &FileResult) -> Value {
    let (end, fit) = match &file.end {
        FileEnd::Accepted(fit) => ("accepted", Some(fit)),
        FileEnd::Rejected(fit) => ("rejected", Some(fit)),
        FileEnd::Failed(_) => ("failed", None),
    };
    let mut own = json!({ "number": number, "file": file.item.path, "end": end });
    if let Some(frame) = file.item.frame {
        own["frame"] = json!(frame);
    }
    if let Some(fit) = fit {
        own["rwp_percent"] = json!(100.0 * fit.report.factors.rwp);
    }
    if let Some(reason) = file.end.refusal() {
        own["reason"] = json!(reason);
    }
    own
}

/// Of a sequence the last [`LINES`] files in short, or at most [`FILES`] in full from the one
/// numbered `asked`.
pub fn progress(status: &JobStatus, asked: Option<usize>) -> Value {
    let done = status.files.len();
    let first = asked.unwrap_or((done + 1).saturating_sub(LINES)).max(1);
    let in_full = |(number, file): (usize, &Arc<FileResult>)| {
        let mut own = line_of_file(number, file);
        match &file.end {
            FileEnd::Accepted(fit) | FileEnd::Rejected(fit) => {
                let judged = Judged::new(&fit.report, &status.snapshot.experiment, Vec::new());
                own["verdict"] = json!(judged.verdict);
                own["problems"] = json!(judged.problems);
                own["result"] = json!(judged.factors);
                own["values"] = json!(judged.values);
            }
            FileEnd::Failed(reason) => own["problems"] = json!([{ "text": reason }]),
        }
        if !file.others.is_empty() {
            let others = file.others.iter().map(ToString::to_string);
            own["with"] = others.collect();
        }
        if let Some((quantity, value)) = &file.x {
            own["x_axis"] = json!({ quantity.to_string(): value });
        }
        if !file.values.is_empty() {
            let values = file.values.iter();
            let values = values.map(|(quantity, value)| (quantity.to_string(), json!(value)));
            own["from_file"] = Value::Object(values.collect());
        }
        let warnings = file.warnings();
        if !warnings.is_empty() {
            own["warnings"] = json!(warnings);
        }
        if !file.notes.is_empty() {
            own["notes"] = json!(file.notes);
        }
        own
    };
    let numbered = (1..).zip(&status.files).skip(first - 1);
    let files: Vec<Value> = match asked {
        Some(_) => numbered.take(FILES).map(in_full).collect(),
        None => numbered
            .map(|(number, file)| line_of_file(number, file))
            .collect(),
    };
    let (state, detail) = match &status.end {
        None => ("running", Value::Null),
        Some(End::Failed(reason)) => ("failed", json!(reason)),
        Some(End::Refined { outcome, committed }) => match committed {
            Some(snapshot) => (
                "converged",
                json!(format!("made snapshot {}", snapshot.revision)),
            ),
            None => (
                match outcome.status {
                    Status::Cancelled => "cancelled",
                    _ => "not_converged",
                },
                json!("no snapshot was made: see get_result"),
            ),
        },
        Some(
            End::Search { cancelled, .. }
            | End::Index { cancelled, .. }
            | End::Waves { cancelled, .. }
            | End::Compare { cancelled, .. }
            | End::Survey { cancelled, .. },
        ) => (if *cancelled { "cancelled" } else { "done" }, Value::Null),
        Some(End::Sequence { cancelled, table }) => (
            if *cancelled { "cancelled" } else { "done" },
            json!(
                table
                    .as_ref()
                    .map(|reason| format!("the table is incomplete: {reason}"))
            ),
        ),
    };
    let made = match &status.end {
        Some(End::Refined { committed, .. }) => committed.as_ref(),
        _ => None,
    };
    let mut value = json!({
        "job": status.id,
        "state": state,
        "detail": detail,
        "base_revision": status.snapshot.revision,
        "revision": made.unwrap_or(&status.snapshot).revision,
        "iteration": status.step.as_ref().map(|step| step.iteration),
        "chi2": status.step.as_ref().map(|step| step.chi2),
    });
    if status.file_count > 0 {
        let tally = status.tally();
        value["verdict"] = json!(tally.verdict(status.file_count));
        value["files_done"] = json!(done);
        value["first_file"] = json!(first);
        value["not_accepted"] = json!(tally.not_accepted);
        value["warned"] = json!(tally.warned);
        value["rwp_risen"] = json!(tally.risen);
        value["file_count"] = json!(status.file_count);
        value["files"] = json!(files);
    }
    match status.kind {
        Kind::Search => search::progress(status, &mut value),
        Kind::Index => cells::progress(status, &mut value),
        Kind::Waves => waves::progress(status, &mut value),
        Kind::Compare => cells::comparison(status, &mut value),
        Kind::Survey => survey::progress(status, asked, &mut value),
        Kind::Refinement | Kind::Sequence => {}
    }
    value
}

/// What differs between two snapshots.
pub fn compare(from: &Snapshot, to: &Snapshot) -> Value {
    let side = |params: &Params, name: &str| {
        let param = params.get(name);
        param.map(|p| json!({ "value": p.value, "state": state(&p.state) }))
    };
    let changes: Vec<Value> = (to.parameters_since(from).iter())
        .map(|name| {
            let (a, b) = (side(&from.params, name), side(&to.params, name));
            json!({ "name": name, "from": a, "to": b })
        })
        .collect();
    let (before, after) = (model(from), model(to));
    let data = |snapshot: &Snapshot| -> Vec<Arc<crate::io::Pattern>> {
        let patterns = snapshot.experiment.patterns.iter();
        let measured = patterns.filter_map(|m| snapshot.measured(&m.name));
        measured.map(Arc::clone).collect()
    };
    let mut value = json!({
        "from": Entry::new(from),
        "to": Entry::new(to),
        "parameters": changes,
        "data_changed": data(from) != data(to),
    });
    let present = mirror::with_values_of(to, from);
    if before != model(&present) {
        value["model"] = json!({ "from": before, "to": after });
    }
    let (before, after) = (Together::of(from), Together::of(to));
    if before.restraints != after.restraints {
        value["restraints"] = json!({ "from": before.restraints, "to": after.restraints });
    }
    if before.bodies != Together::of(&present).bodies {
        value["bodies"] = json!({ "from": before.bodies, "to": after.bodies });
    }
    value
}

/// The reflections of every phase of a pattern where `params` put them; a list of intensities has
/// no rows.
pub fn mark_rows(
    snapshot: &Snapshot,
    params: &Params,
    pattern: &str,
    range: [f64; 2],
) -> Result<Vec<MarkRow>, String> {
    let mut at = Snapshot::clone(snapshot);
    at.params.clone_from(params);
    let mut rows = Vec::new();
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|member| member.name == pattern);
    if member.is_some_and(|member| !Axis::of(&member.setup).has_places()) {
        return Ok(rows);
    }
    for (name, phases) in structures(&at)? {
        let Some(member) = member.filter(|_| name == pattern) else {
            continue;
        };
        let places = Places::of(&snapshot.experiment, params, pattern)?;
        for phase in &phases {
            let own = phase.magnetic.as_ref();
            for scattering in [
                Scattering::Nuclear,
                Scattering::Magnetic,
                Scattering::Satellites,
            ] {
                let there = match scattering {
                    Scattering::Nuclear => own.is_none_or(|magnetic| magnetic.nuclear),
                    Scattering::Magnetic => own.is_some(),
                    Scattering::Satellites => phase.modulated.is_some(),
                };
                if there {
                    rows.push(MarkRow {
                        phase: phase.name.clone(),
                        scattering,
                        marks: marks(&member.setup, params, &places, phase, scattering, range)?,
                    });
                }
            }
        }
    }
    Ok(rows)
}

/// The observed data of a pattern as a file.
pub fn data_text(snapshot: &Snapshot, pattern: Option<&str>) -> Result<String, String> {
    snapshot.need_data("a data file").map_err(words)?;
    let name = pattern_name(snapshot, pattern)?;
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|member| member.name == name);
    let setup = &member.ok_or("no such pattern")?.setup;
    let sigma = setup.errors();
    let sigma = sigma.ok_or("the data have no standard uncertainty: choose a weighting first")?;
    Ok(crate::io::table(
        &[Axis::of(setup).column(), "observed", "sigma"],
        &[&setup.data.two_theta, &setup.data.intensity, &sigma],
    ))
}

/// The curves of a pattern as a file.
pub fn curves_text(
    project: &Project,
    snapshot: &Snapshot,
    pattern: Option<&str>,
    path: &Path,
) -> Result<String, String> {
    let curves = one(curves(project, snapshot)?, pattern, "pattern", |c| {
        &c.pattern
    })?;
    Ok(crate::io::table_for(
        path,
        &[
            curves.axis.column(),
            "observed",
            "calculated",
            "background",
            "difference",
        ],
        &[
            &curves.two_theta,
            &curves.observed,
            &curves.calculated,
            &curves.background,
            &curves.difference(),
        ],
    ))
}

/// The calculated pattern at the start and after every iteration of the last refinement, or of
/// that which made `revision`.
pub fn cycles_text(
    project: &Project,
    revision: Option<u64>,
    pattern: Option<&str>,
) -> Result<String, String> {
    let job = match revision {
        Some(revision) => project.refinement_of(revision).ok_or_else(|| {
            format!("the iterations that made snapshot {revision} are not kept: refine again")
        })?,
        None => (project.last(Kind::Refinement)).ok_or("nothing was refined since the start")?,
    };
    cycle_table(&job.cycles(0), pattern)
}

/// As [`cycles_text`], of the pattern `file`, from 1, of a sequence that keeps them.
pub fn cycles_of_file(
    project: &Project,
    id: u64,
    file: usize,
    pattern: Option<&str>,
) -> Result<String, String> {
    let job = project.job_by_id(id).map_err(words)?;
    cycle_table(&job.cycles_of(file).map_err(words)?, pattern)
}

fn cycle_table(steps: &[Reached], pattern: Option<&str>) -> Result<String, String> {
    let mut table: Option<(Vec<String>, Vec<Vec<f64>>)> = None;
    for (number, reached) in steps.iter().enumerate() {
        let own = one(curves_at(reached)?, pattern, "pattern", |c| &c.pattern)?;
        let (header, columns) = table.get_or_insert_with(|| {
            let header = [own.axis.column(), "observed"].map(str::to_owned);
            (header.to_vec(), vec![own.two_theta, own.observed])
        });
        header.push(format!("calculated_{number}"));
        columns.push(own.calculated);
    }
    let (header, columns) = table.ok_or("the refinement has made no step yet")?;
    let header: Vec<&str> = header.iter().map(String::as_str).collect();
    let columns: Vec<&[f64]> = columns.iter().map(Vec::as_slice).collect();
    Ok(crate::io::table(&header, &columns))
}

/// What was fitted to which data, a line for each pattern and phase.
fn described(snapshot: &Snapshot) -> Vec<String> {
    let mut lines = Vec::new();
    for member in &snapshot.experiment.patterns {
        let (setup, axis) = (&member.setup, Axis::of(&member.setup));
        let places = &setup.data.two_theta;
        let mut parts = Vec::new();
        if let [first, .., last] = places[..] {
            let count = counted(places.len(), "point");
            parts.push(format!("{}, {count}", axis.named_range([first, last])));
        }
        let excluded = snapshot.excluded(&member.name).iter();
        let excluded: Vec<String> = excluded.map(|own| axis.range(*own)).collect();
        if !excluded.is_empty() {
            parts.push(format!("without {}", excluded.join(", ")));
        }
        parts.push(match setup.radiation {
            _ if axis == Axis::Energy => "X-rays".into(),
            Radiation::XRay { polarization } if axis == Axis::Angle => {
                format!("X-rays, polarization {}", number(polarization))
            }
            Radiation::XRay { .. } => "X-rays".into(),
            Radiation::Neutron => "neutrons".into(),
            Radiation::Electron => "electrons".into(),
        });
        if matches!(axis, Axis::Angle | Axis::Number) {
            let own = mirror::lines(snapshot, &member.name);
            let own: Vec<String> = own.iter().map(|own| number(own.wavelength)).collect();
            parts.push(format!("wavelength {} Å", own.join(", ")));
        }
        let shape = setup.shape.as_ref().map(|shape| json!(shape));
        let shape = shape.as_ref().and_then(|shape| shape["name"].as_str());
        if let Some(shape) = shape.or((axis == Axis::Angle).then_some("thompson_cox_hastings")) {
            parts.push(format!("peak shape {}", shape.replace('_', " ")));
        }
        if !matches!(axis, Axis::Number | Axis::Distance) {
            let terms = counted(setup.background_terms, "term");
            parts.push(format!("background of {terms}"));
        }
        lines.push(format!("{}: {}", member.name, parts.join("; ")));
        for phase in &setup.phases {
            let atoms = counted(phase.sites().len(), "atom");
            let own = if phase.lebail { ", Le Bail" } else { "" };
            let group = cif::space_group(phase);
            lines.push(format!(
                "{} in {}: {group}; {atoms}{own}",
                phase.name, member.name
            ));
        }
    }
    lines
}

/// The report on the last refinement, or on that which made `revision`.
pub fn report_text(project: &Project, revision: Option<u64>) -> Result<String, String> {
    let found = found(project, None, None, revision)?;
    let lines: Vec<String> = history(project)?
        .iter()
        .map(|snapshot| {
            let author = match snapshot.author {
                Author::Human => "human",
                Author::Ai => "AI",
            };
            let made = origin(&snapshot.origin);
            format!("{} {author} {made}", snapshot.revision)
        })
        .collect();
    let model = described(&found.snapshot);
    Ok(text(&found.judged, &model, &found.params, &lines))
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use crate::engine::{Cloud, FormFactor, PeakShape, ScatteringLength, Stacked};

    use super::*;

    #[test]
    fn a_list_is_read_as_it_was_copied() {
        for text in [
            "300 290.5 1e2",
            "300\n290.5\r\n1e2\n",
            "300, 290.5,1e2",
            "300,290.5,1e2",
            "300;290.5; 1e2",
        ] {
            assert_eq!(parse_list(text), Ok(vec![300.0, 290.5, 100.0]), "{text:?}");
        }
        assert_eq!(parse_list(" "), Ok(vec![]));
        assert_eq!(parse_list("300,290"), Ok(vec![300.0, 290.0]));
        assert!(parse_list("300 K").is_err());
    }

    #[test]
    fn a_decimal_comma_is_named_and_not_read_as_two_numbers() {
        for text in ["300\n290,5\n280", "300 290,5", "300;290,5", "300,1, 290,5"] {
            let reason = parse_list(text).unwrap_err();
            assert!(reason.contains("decimal comma"), "{text:?}: {reason}");
        }
        assert_eq!(
            parse_list("300 290,5").unwrap_err(),
            "“290,5” has a decimal comma: write 290.5, or 290, 5 if these are two numbers"
        );
    }

    #[test]
    fn regions_that_touch_are_drawn_as_one() {
        let regions = [[5.0, 6.0], [1.0, 4.0], [2.0, 3.0], [4.0, 4.5]];
        assert_eq!(joined(&regions), [[1.0, 4.5], [5.0, 6.0]]);
        assert!(joined(&[]).is_empty());
    }

    #[test]
    fn a_star_stands_for_any_text() {
        for (pattern, name, expected) in [
            ("a/b", "a/b", true),
            ("a/b", "a/bc", false),
            ("a/*", "a/b/c", true),
            ("*/uiso", "g/Pb1/uiso", true),
            ("g/*/u*", "g/Pb1/uiso", true),
            ("ab*b", "ab", false),
            ("*", "", true),
        ] {
            assert_eq!(matches(pattern, name), expected, "{pattern} {name}");
        }
    }

    #[test]
    fn every_restraint_curve_and_length_that_is_offered_is_taken() {
        for text in example_restraints() {
            restraints::parse(text).unwrap();
        }
        let curves: BTreeMap<String, FormFactor> =
            serde_json::from_value(example_form_factors()).unwrap();
        assert_eq!(curves.len(), 2);
        let lengths: BTreeMap<String, ScatteringLength> =
            serde_json::from_value(example_scattering_lengths()).unwrap();
        assert_eq!(json!(lengths), example_scattering_lengths());
        let shells: BTreeMap<String, Cloud> = serde_json::from_value(example_shells()).unwrap();
        assert_eq!(json!(shells), example_shells());
        let faults: Vec<Stacked> = serde_json::from_value(example_faults()).unwrap();
        assert_eq!(json!(faults), example_faults());
    }

    #[test]
    fn every_shape_that_is_offered_is_taken() {
        let banks = [Axis::Time, Axis::Energy]
            .map(shapes_by)
            .into_iter()
            .flatten();
        for shape in shapes().into_iter().chain(diverging_shapes()).chain(banks) {
            serde_json::from_value::<PeakShape>(shape.clone()).unwrap_or_else(|error| {
                panic!("{shape}: {error}");
            });
        }
    }
}
