//! The project file: the whole history, in which data, CIF texts and experiments that several
//! snapshots share are kept once. It is either JSON or an HDF5 file, which has the results of the
//! current snapshot for other programs beside it.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, OpenOptions};
use std::io;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use hrpd_engine::{
    Anomalous, BackgroundSpec, Body, Cloud, EngineError, Experiment, Extraction, FormFactor, Line,
    Listing, Magnetic, Member, Modulated, Param, Params, PeakShape, Phase, Quantity, Radiation,
    Resolved, Restraint, Sampling, ScatteringLength, Setup, Site, Stacked, State, TermSpec,
    Weighting,
};
use hrpd_io::Pattern;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::cut::Cuts;
use crate::guard::guarded;
use crate::nexus::{self, Data, Group};
use crate::peaks::Listed;
use crate::{Author, Command, Fit, Origin, ProjectError, Snapshot, container, results};

/// Of the files this version writes. It has to grow with every change of what they hold.
pub const VERSION: u32 = 59;
const FORMAT: &str = "hrpd-project";

/// What a file of any version starts with.
#[derive(Deserialize)]
struct Header {
    format: String,
    format_version: u32,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Saved {
    format: String,
    format_version: u32,
    data: Vec<SavedData>,
    cifs: Vec<String>,
    experiments: Vec<Vec<SavedMember>>,
    /// By position in [`Self::experiments`]. Since version 7.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    restraints: BTreeMap<usize, Vec<Restraint>>,
    /// The experiments whose restraints count by χ².
    #[serde(default, skip_serializing_if = "BTreeSet::is_empty")]
    restraints_by_chi2: BTreeSet<usize>,
    /// As the restraints. Since version 7.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    bodies: BTreeMap<usize, Vec<Body>>,
    /// Lists of peaks by pattern. Since version 33.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    peaks: Vec<BTreeMap<String, Vec<Listed>>>,
    /// In the order of their revisions, from 0.
    history: Vec<SavedSnapshot>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SavedData {
    two_theta: Vec<f64>,
    intensity: Vec<f64>,
    sigma: Option<Vec<f64>>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SavedSnapshot {
    /// Since version 3; before it only people could change a project.
    #[serde(default, skip_serializing_if = "by_human")]
    author: Author,
    origin: Origin,
    /// Since version 23; before it every change was a step of its own.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    same_step: bool,
    /// Position in [`Saved::experiments`].
    experiment: usize,
    params: Params,
    /// Since version 7.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    fit: Option<Fit>,
    /// Position in [`Saved::peaks`]. Since version 33.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    peaks: Option<usize>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SavedMember {
    name: String,
    weight: f64,
    /// Position in [`Saved::data`].
    data: usize,
    /// Regions whose points are in the data and not in the fit. Since version 8.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    excluded: Vec<[f64; 2]>,
    sampling: Sampling,
    weighting: Option<Weighting>,
    lines: Vec<Line>,
    radiation: Radiation,
    axial: Option<[f64; 2]>,
    radius_mm: Option<f64>,
    /// Since version 2.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    shape: Option<PeakShape>,
    phases: Vec<SavedPhase>,
    background_terms: usize,
    /// Since version 4.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    background_parts: Vec<BackgroundSpec>,
    /// Since version 4.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    background_filter: Option<usize>,
    /// Since version 7.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    background_least: Option<f64>,
    max_iterations: usize,
    terms: Vec<TermSpec>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SavedPhase {
    name: String,
    /// Position in [`Saved::cifs`].
    cif: usize,
    cell: [f64; 6],
    sites: Vec<Site>,
    anomalous: Anomalous,
    lengths: BTreeMap<String, ScatteringLength>,
    own_widths: bool,
    particle_um: Option<f64>,
    /// Since version 2.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    shape: Option<PeakShape>,
    /// Since version 7.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    intensities: Option<Listing>,
    /// Since version 7.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    lebail: bool,
    /// Since version 7.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    form_factors: BTreeMap<String, FormFactor>,
    /// Since version 7.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    symmetry: Vec<String>,
    /// Since version 12.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    magnetic: Option<Magnetic>,
    /// Since version 17.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    modulated: Option<Modulated>,
    /// Since version 32.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    shells: BTreeMap<String, Cloud>,
    /// Since version 40.
    #[serde(default, skip_serializing_if = "Extraction::is_whole")]
    extraction: Extraction,
    /// Since version 49.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    faults: Option<Stacked>,
}

fn by_human(author: &Author) -> bool {
    *author == Author::Human
}

/// The same history with `first` as the first revision.
pub(crate) fn numbered(history: Vec<Arc<Snapshot>>, first: u64) -> Vec<Arc<Snapshot>> {
    let Some(old) = history.first().map(|snapshot| snapshot.revision) else {
        return history;
    };
    if old == first {
        return history;
    }
    let moved = |revision: u64| revision.saturating_sub(old).saturating_add(first);
    let snapshots = history.into_iter().map(|snapshot| {
        let mut snapshot = Arc::unwrap_or_clone(snapshot);
        snapshot.revision = moved(snapshot.revision);
        if let Some(revision) = snapshot.origin.back_to_mut() {
            *revision = moved(*revision);
        }
        Arc::new(snapshot)
    });
    snapshots.collect()
}

/// Position of a shared value among those kept so far.
fn position<T: ?Sized>(kept: &mut Vec<Arc<T>>, value: &Arc<T>) -> usize {
    let found = kept.iter().position(|other| Arc::ptr_eq(other, value));
    found.unwrap_or_else(|| {
        kept.push(Arc::clone(value));
        kept.len() - 1
    })
}

fn save_member(
    member: &Member,
    excluded: &[[f64; 2]],
    all: &Arc<Pattern>,
    data: &mut Vec<Arc<Pattern>>,
    cifs: &mut Vec<Arc<str>>,
) -> Result<SavedMember, String> {
    let Member {
        name,
        weight,
        setup,
    } = member;
    // Without `..`, so that a new field cannot be left out of the file unnoticed.
    let Setup {
        // `all` without the excluded points, which are left out again when the file is opened.
        data: _,
        sampling,
        weighting,
        lines,
        radiation,
        axial,
        radius_mm,
        shape,
        phases,
        background_terms,
        background_parts,
        background_filter,
        background_least,
        max_iterations,
        terms,
    } = setup;
    let parts = background_parts.iter().map(|part| {
        let spec = part.spec();
        spec.ok_or_else(|| format!("{name}: a project file cannot hold {part:?}"))
    });
    let terms = terms.iter().map(|term| {
        let spec = term.spec();
        spec.ok_or_else(|| format!("{name}: a project file cannot hold {term:?}"))
    });
    let phases = phases.iter().map(|phase| SavedPhase {
        name: phase.name.clone(),
        cif: position(cifs, phase.cif()),
        cell: phase.cell(),
        sites: phase.sites(),
        anomalous: phase.anomalous.clone(),
        lengths: phase.lengths.clone(),
        own_widths: phase.own_widths,
        particle_um: phase.particle_um,
        shape: phase.shape.clone(),
        intensities: phase.intensities.clone(),
        lebail: phase.lebail,
        form_factors: phase.form_factors.clone(),
        symmetry: phase.symmetry().to_vec(),
        magnetic: phase.magnetic.clone(),
        modulated: phase.modulated.clone(),
        shells: phase.shells.clone(),
        extraction: phase.extraction.clone(),
        faults: phase.faults.clone(),
    });
    Ok(SavedMember {
        name: name.clone(),
        weight: *weight,
        data: position(data, all),
        excluded: excluded.to_vec(),
        sampling: *sampling,
        weighting: *weighting,
        lines: lines.clone(),
        radiation: *radiation,
        axial: *axial,
        radius_mm: *radius_mm,
        shape: shape.clone(),
        phases: phases.collect(),
        background_terms: *background_terms,
        background_parts: parts.collect::<Result<_, _>>()?,
        background_filter: *background_filter,
        background_least: *background_least,
        max_iterations: *max_iterations,
        terms: terms.collect::<Result<_, _>>()?,
    })
}

fn save(history: &[Arc<Snapshot>]) -> Result<Saved, String> {
    let (mut data, mut cifs) = (Vec::new(), Vec::new());
    let mut kept: Vec<&Snapshot> = Vec::new();
    let mut peaks: Vec<&Arc<BTreeMap<String, Vec<Listed>>>> = Vec::new();
    let snapshots = history.iter().map(|snapshot| {
        let same = |other: &&Snapshot| {
            Arc::ptr_eq(&other.experiment, &snapshot.experiment)
                && Arc::ptr_eq(&other.cuts, &snapshot.cuts)
        };
        let experiment = kept.iter().position(same).unwrap_or_else(|| {
            kept.push(snapshot);
            kept.len() - 1
        });
        SavedSnapshot {
            author: snapshot.author,
            origin: snapshot.origin.clone(),
            same_step: snapshot.same_step,
            experiment,
            params: snapshot.params.clone(),
            fit: snapshot.fit.as_deref().cloned(),
            peaks: (!snapshot.peaks.is_empty()).then(|| {
                let same = |other: &&Arc<_>| Arc::ptr_eq(other, &snapshot.peaks);
                peaks.iter().position(same).unwrap_or_else(|| {
                    peaks.push(&snapshot.peaks);
                    peaks.len() - 1
                })
            }),
        }
    });
    let history = snapshots.collect();
    let peaks = peaks.into_iter().map(|lists| (**lists).clone()).collect();
    let experiments: Vec<&Experiment> = kept.iter().map(|s| &*s.experiment).collect();
    let restraints = (experiments.iter().enumerate())
        .filter(|(_, experiment)| !experiment.restraints.is_empty())
        .map(|(index, experiment)| (index, experiment.restraints.clone()));
    let restraints = restraints.collect();
    let by_chi2 = experiments.iter().enumerate();
    let by_chi2 = by_chi2.filter(|(_, experiment)| experiment.restraints_by_chi2);
    let restraints_by_chi2 = by_chi2.map(|(index, _)| index).collect();
    let bodies = (experiments.iter().enumerate())
        .filter(|(_, experiment)| !experiment.bodies.is_empty())
        .map(|(index, experiment)| (index, experiment.bodies.clone()));
    let bodies = bodies.collect();
    let experiments = kept.iter().map(|snapshot| {
        let members = snapshot.experiment.patterns.iter();
        members
            .map(|member| {
                let excluded = snapshot.excluded(&member.name);
                let all = snapshot.measured(&member.name).expect("a pattern of it");
                save_member(member, excluded, all, &mut data, &mut cifs)
            })
            .collect::<Result<Vec<_>, _>>()
    });
    let experiments = experiments.collect::<Result<_, _>>()?;
    let data = data.iter().map(|pattern| SavedData {
        two_theta: pattern.two_theta.clone(),
        intensity: pattern.intensity.clone(),
        sigma: pattern.sigma.clone(),
    });
    Ok(Saved {
        format: FORMAT.into(),
        format_version: VERSION,
        data: data.collect(),
        cifs: cifs.iter().map(|text| text.to_string()).collect(),
        experiments,
        restraints,
        restraints_by_chi2,
        bodies,
        peaks,
        history,
    })
}

fn at<'a, T>(kept: &'a [T], index: usize, what: &str) -> Result<&'a T, String> {
    kept.get(index)
        .ok_or_else(|| format!("{what} {index} is missing"))
}

fn load_member(
    saved: SavedMember,
    data: &[Arc<Pattern>],
    cifs: &[Arc<str>],
) -> Result<Member, String> {
    let mut phases = Vec::new();
    for own in saved.phases {
        let text = Arc::clone(at(cifs, own.cif, "CIF")?);
        let phase = Phase::reopen(&own.name, text, own.cell, &own.sites);
        let mut phase = phase.map_err(|error| error.to_string())?;
        let symmetry = phase.set_symmetry(&own.symmetry);
        symmetry.map_err(|error| error.to_string())?;
        phase.anomalous = own.anomalous;
        phase.lengths = own.lengths;
        phase.own_widths = own.own_widths;
        phase.particle_um = own.particle_um;
        phase.shape = own.shape;
        phase.intensities = own.intensities;
        phase.lebail = own.lebail;
        phase.form_factors = own.form_factors;
        phase.magnetic = own.magnetic;
        phase.modulated = own.modulated;
        phase.shells = own.shells;
        phase.extraction = own.extraction;
        phase.faults = own.faults;
        phases.push(phase);
    }
    let terms = saved.terms.iter().map(|spec| spec.build(&phases));
    let terms = terms.collect::<Result<_, _>>();
    let parts = saved.background_parts.iter().map(BackgroundSpec::build);
    let parts = parts.collect::<Result<_, _>>();
    Ok(Member {
        name: saved.name,
        weight: saved.weight,
        setup: Setup {
            data: Arc::clone(at(data, saved.data, "data")?),
            sampling: saved.sampling,
            weighting: saved.weighting,
            lines: saved.lines,
            radiation: saved.radiation,
            axial: saved.axial,
            radius_mm: saved.radius_mm,
            shape: saved.shape,
            terms: terms.map_err(|error| error.to_string())?,
            phases,
            background_terms: saved.background_terms,
            background_parts: parts.map_err(|error| error.to_string())?,
            background_filter: saved.background_filter,
            background_least: saved.background_least,
            max_iterations: saved.max_iterations,
        },
    })
}

fn check(header: Result<Header, serde_json::Error>) -> Result<u32, String> {
    let header = header.map_err(|error| format!("this is not a project file ({error})"))?;
    if header.format != FORMAT {
        return Err(format!("this is a {} file, not a project", header.format));
    }
    if header.format_version > VERSION {
        return Err(format!(
            "a newer hrpd wrote this file: it has format version {}, and this one knows them up \
             to {VERSION}",
            header.format_version
        ));
    }
    Ok(header.format_version)
}

fn load(text: &str) -> Result<Vec<Arc<Snapshot>>, String> {
    let version = check(serde_json::from_str(text))?;
    let renamed = (28..31).contains(&version).then(|| renamed(text));
    let text = renamed.as_deref().unwrap_or(text);
    build(serde_json::from_str(text).map_err(|error| error.to_string())?)
}

/// Versions 28 to 30 had another name for this width. A name ends with its string or, in the
/// formula of a tie, with a brace.
fn renamed(text: &str) -> String {
    text.replace("/sigmaQ\"", "/sigma_over_d2\"")
        .replace("/sigmaQ}", "/sigma_over_d2}")
}

fn load_hdf5(path: &Path) -> Result<Vec<Arc<Snapshot>>, String> {
    let saved = container::read(path)?;
    if (28..31).contains(&check(Header::deserialize(&saved))?) {
        return load(&saved.to_string());
    }
    build(serde_json::from_value(saved).map_err(|error| error.to_string())?)
}

fn build(mut saved: Saved) -> Result<Vec<Arc<Snapshot>>, String> {
    let data = saved.data.into_iter().map(|data| {
        let SavedData {
            two_theta,
            intensity,
            sigma,
        } = data;
        let points = two_theta.len();
        let whole = points >= 2
            && intensity.len() == points
            && sigma.as_ref().is_none_or(|sigma| sigma.len() == points)
            && two_theta.windows(2).all(|pair| pair[0] < pair[1]);
        whole
            .then(|| {
                Arc::new(Pattern {
                    two_theta,
                    intensity,
                    sigma,
                })
            })
            .ok_or("the data are damaged")
    });
    let data = data.collect::<Result<Vec<_>, _>>()?;
    let cifs: Vec<Arc<str>> = saved.cifs.into_iter().map(Into::into).collect();
    let mut experiments = Vec::new();
    let mut made = Vec::new();
    for (index, members) in saved.experiments.into_iter().enumerate() {
        let excluded = members.iter().filter(|member| !member.excluded.is_empty());
        let excluded = excluded.map(|member| (member.name.clone(), member.excluded.clone()));
        let excluded: Vec<_> = excluded.collect();
        let members = members.into_iter().map(|m| load_member(m, &data, &cifs));
        let mut experiment = Experiment {
            patterns: members.collect::<Result<_, _>>()?,
            restraints: saved.restraints.remove(&index).unwrap_or_default(),
            restraints_by_chi2: saved.restraints_by_chi2.remove(&index),
            bodies: saved.bodies.remove(&index).unwrap_or_default(),
        };
        let mut cuts = Cuts::default();
        for (pattern, regions) in excluded {
            let all = crate::cut::data(&mut experiment, &pattern).cloned();
            all.and_then(|all| cuts.set_again(&mut experiment, &pattern, all, regions, &mut made))
                .map_err(|error| error.to_string())?;
        }
        let needed = crate::parameters(&experiment);
        experiments.push((
            Arc::new(experiment),
            Arc::new(cuts),
            needed.map_err(|error| error.to_string())?,
        ));
    }
    let left = saved.restraints.keys().chain(saved.bodies.keys());
    let mut left = left.chain(&saved.restraints_by_chi2);
    if let Some(index) = left.next() {
        return Err(format!("experiment {index} is missing"));
    }
    let mut gone: Vec<(BTreeSet<String>, bool)> = Vec::new();
    for (index, (experiment, _, needed)) in experiments.iter_mut().enumerate() {
        let own = displacements(experiment, needed);
        let own = own.filter(|name| {
            let mut history = saved.history.iter().filter(|s| s.experiment == index);
            history.any(|snapshot| snapshot.params.contains_key(name))
        });
        let own: BTreeSet<String> = own.collect();
        let names_one = |restraint: &Restraint| {
            matches!(&restraint.quantity, Quantity::Sum(terms)
                if terms.iter().any(|(_, name)| own.contains(name)))
        };
        let restrained = experiment.restraints.iter().any(names_one);
        if restrained {
            let restraints = &mut Arc::make_mut(experiment).restraints;
            restraints.retain(|restraint| !names_one(restraint));
        }
        gone.push((own, restrained));
    }
    let peaks: Vec<_> = saved.peaks.into_iter().map(Arc::new).collect();
    let mut history = Vec::new();
    let mut told = Vec::new();
    for (revision, mut snapshot) in saved.history.into_iter().enumerate() {
        let (experiment, cuts, needed) = at(&experiments, snapshot.experiment, "experiment")?;
        if saved.format_version < 31 {
            let added = |name: &str| {
                let old = saved.format_version < 28;
                let end = name.rsplit('/').next().unwrap_or(name);
                matches!(end, "alphaQ" | "sigma_times_d")
                    || old && matches!(end, "betaQ" | "sigma_over_d2")
            };
            for (name, param) in needed.iter().filter(|(name, _)| added(name)) {
                let params = &mut snapshot.params;
                params.entry(name.clone()).or_insert_with(|| param.clone());
            }
        }
        let (own, restrained) = &gone[snapshot.experiment];
        let lost = without(&mut snapshot.params, own).map_err(|error| error.to_string())?;
        if *restrained
            || (lost.iter()).any(|(_, param)| param.value != 0.0 || param.state != State::Fixed)
        {
            snapshot.fit = None;
        }
        let notes = lost
            .iter()
            .map(|(name, param)| no_displacement(name, param.value));
        let mut notes: Vec<String> = notes.collect();
        if *restrained {
            notes.push("the restraints that named it are left out too".into());
        }
        let saved = snapshot;
        if let Some(name) = needed.keys().find(|name| !saved.params.contains_key(*name)) {
            return Err(format!("revision {revision} has no {name}"));
        }
        hrpd_engine::check_ties(&saved.params)
            .and_then(|()| hrpd_engine::restrained(&**experiment, &saved.params))
            .map_err(|error| error.to_string())?;
        let report = match &saved.origin {
            Origin::Refined { method, report } => Some(Arc::new((*method, report.clone()))),
            Origin::Changed(Command::FindPeaks { .. } | Command::EditPeaks { .. }) => history
                .last()
                .and_then(|s: &Arc<Snapshot>| s.report.clone()),
            other => (other.back_to())
                .and_then(|to| history.get(usize::try_from(to).ok()?))
                .and_then(|s| s.report.clone()),
        };
        let mut snapshot = Snapshot {
            revision: revision as u64,
            author: saved.author,
            origin: saved.origin,
            same_step: saved.same_step,
            experiment: Arc::clone(experiment),
            cuts: Arc::clone(cuts),
            params: saved.params,
            fit: saved.fit.map(Arc::new),
            report,
            peaks: match saved.peaks {
                Some(index) => Arc::clone(at(&peaks, index, "list of peaks")?),
                None => Arc::default(),
            },
            no_data: false,
            notes: Arc::default(),
        };
        told = notes;
        crate::mirror::settle(&mut snapshot);
        history.push(Arc::new(snapshot));
    }
    let last = history.last_mut().ok_or("the history is empty")?;
    Arc::make_mut(last).notes = told.into();
    Ok(history)
}

/// Before `is_plate_in_transmission_or_fixed` of the engine every pattern with a radius had one.
fn displacements(experiment: &Experiment, needed: &Params) -> impl Iterator<Item = String> {
    let alone = experiment.patterns.len() == 1;
    let of_radius = (experiment.patterns.iter()).filter(|own| own.setup.radius_mm.is_some());
    let names = of_radius.map(move |own| match alone {
        true => "pattern/displacement".to_owned(),
        false => format!("{}/displacement", own.name),
    });
    names.filter(|name| !needed.contains_key(name))
}

/// Takes the parameters `gone` out. One that is tied to them stays at its value.
fn without(
    params: &mut Params,
    gone: &BTreeSet<String>,
) -> Result<Vec<(String, Param)>, EngineError> {
    if !gone.iter().any(|name| params.contains_key(name)) {
        return Ok(Vec::new());
    }
    let values = Resolved::new(params)?.params;
    for (name, param) in params.iter_mut() {
        let tied = match &param.state {
            State::Tied(formula) => formula.names().into_iter().any(|own| gone.contains(own)),
            _ => false,
        };
        if tied {
            (param.value, param.state) = (values[name].value, State::Fixed);
        }
    }
    Ok((gone.iter())
        .filter_map(|name| {
            let own = params.remove(name)?;
            let value = values[name].value;
            Some((name.clone(), Param { value, ..own }))
        })
        .collect())
}

fn no_displacement(name: &str, value: f64) -> String {
    let moved = match value == 0.0 {
        true => String::new(),
        false => format!(
            "; it was {value} mm, so the lines are no more where they were until the zero, the \
             offset or the cell is refined again"
        ),
    };
    format!(
        "{name} is left out: it is the law of a plate in symmetric reflection, and this one the \
         beam passes or meets at a fixed angle. The offset of the specimen has the law for it{moved}"
    )
}

pub(crate) fn read(path: &Path) -> Result<Vec<Arc<Snapshot>>, ProjectError> {
    let history = match container::is_hdf5(path).map_err(ProjectError::io(path))? {
        true => guarded(|| load_hdf5(path)),
        false => load(&fs::read_to_string(path).map_err(ProjectError::io(path))?),
    };
    history.map_err(|reason| ProjectError::File {
        path: path.display().to_string(),
        reason,
    })
}

/// Whether [`crate::Project::open`] is to read `path`: the name of a JSON file is enough, an
/// HDF5 file has to have a project in it.
#[must_use]
pub fn is_project(path: &Path) -> bool {
    is_json(path) || container::has_project(path)
}

/// Any other name is given to an HDF5 file.
fn is_json(path: &Path) -> bool {
    (path.extension()).is_some_and(|extension| extension.eq_ignore_ascii_case("json"))
}

pub(crate) fn write(path: &Path, history: &[Arc<Snapshot>]) -> Result<(), ProjectError> {
    let refuse = |reason: String| ProjectError::File {
        path: path.display().to_string(),
        reason: format!("not saved: {reason}"),
    };
    let numbered = numbered(history.to_vec(), 0);
    let saved = save(&numbered).map_err(refuse)?;
    if is_json(path) {
        let text = serde_json::to_string(&saved).map_err(|error| refuse(error.to_string()))?;
        // JSON has no NaN or infinity, which would only come to light when the file is opened.
        load(&text).map_err(refuse)?;
        return replace(path, |new| {
            fs::write(new, &text).map_err(ProjectError::io(path))
        });
    }
    let saved = serde_json::to_value(&saved).map_err(|error| refuse(error.to_string()))?;
    let results = numbered.last().map(|last| results(last));
    replace(path, |new| {
        guarded(|| {
            write_hdf5(new, results.as_deref().unwrap_or_default(), saved)?;
            load_hdf5(new).map(drop)
        })
        .map_err(refuse)
    })
}

/// What cannot be calculated must not keep anyone from saving.
fn results(last: &Snapshot) -> Vec<Group> {
    let made = guarded::<_, String>(|| Ok(results::groups(last)));
    made.unwrap_or_else(|reason| {
        let mut entry = Group::new("refinement", "NXentry");
        let mut process = results::program();
        process.field("notes", Data::Text(format!("No results: {reason}")));
        entry.add(process);
        vec![entry]
    })
}

fn write_hdf5(path: &Path, results: &[Group], saved: Value) -> Result<(), String> {
    let file = container::create(path)?;
    nexus::write_root(&file, results).map_err(|error| error.to_string())?;
    container::write(&file, saved)?;
    file.close().map_err(|error| error.to_string())
}

/// Keeps apart the temporary files of projects that are saved to one path at the same time.
static SAVES: AtomicU64 = AtomicU64::new(0);

/// Gives `write` a new file in the place of `path`, which has either its old contents or all of
/// the new ones, whenever this is interrupted.
pub(crate) fn replace(
    path: &Path,
    write: impl FnOnce(&Path) -> Result<(), ProjectError>,
) -> Result<(), ProjectError> {
    let io = |result: io::Result<()>| result.map_err(ProjectError::io(path));
    // A link keeps pointing to the file.
    let real = path.canonicalize().unwrap_or_else(|_| path.to_owned());
    let name = real.file_name().ok_or(io::ErrorKind::InvalidInput.into());
    let name = name.map_err(ProjectError::io(path))?;
    let directory = match real.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    let temporary = directory.join(format!(
        ".{}.{}.{}.tmp",
        name.to_string_lossy(),
        std::process::id(),
        SAVES.fetch_add(1, Ordering::Relaxed)
    ));
    let old = fs::metadata(&real).ok().map(|old| old.permissions());
    let written = (|| {
        let mut options = OpenOptions::new();
        let options = options.write(true).create(true).truncate(true);
        let file = options.open(&temporary).map_err(ProjectError::io(path))?;
        // Before the contents, which not everyone may be allowed to read.
        if let Some(old) = old.clone().filter(|old| !old.readonly()) {
            io(file.set_permissions(old))?;
        }
        write(&temporary)?;
        if let Some(old) = old {
            io(file.set_permissions(old))?;
        }
        io(file.sync_all())?;
        io(fs::rename(&temporary, &real))
    })();
    if written.is_err() {
        let _ = fs::remove_file(&temporary);
        return written;
    }
    // Makes the new name last through a power failure; where a directory cannot be opened as a
    // file there is nothing to do.
    io(File::open(directory).map_or(Ok(()), |directory| directory.sync_all()))
}
