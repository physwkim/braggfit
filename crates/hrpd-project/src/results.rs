//! The results of the current snapshot as NeXus groups, for programs that do not know a project.
//! They are made from the project whenever it is saved, and never read back.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use hrpd_engine::{
    Covariance, EnergyDispersive, Experiment, Extracted, Fitted, Fraction, Member, Observed,
    Outcome, Params, RFactors, Radiation, Sampling, Setup, State, Status, TimeOfFlight, Value,
};
use hrpd_io::Pattern;

use crate::axis::Axis;
use crate::guard::guarded;
use crate::nexus::{Data, Group};
use crate::{Method, Origin, PatternReport, Report, Snapshot, mirror, units};

const DERIVED: &str = "Made from the project when it was saved. hrpd does not read this group \
                       back: a change here changes nothing in the project.";

/// On the points that are in the fit.
struct Curves {
    calculated: Vec<f64>,
    background: Vec<f64>,
    /// Without the background.
    phases: Vec<(String, Vec<f64>)>,
}

/// The entry of each pattern, in their order, and then the one of the refinement.
pub(crate) fn groups(snapshot: &Snapshot, outcome: Option<&Outcome>) -> Vec<Group> {
    let mut notes = Vec::new();
    let le_bail = matches!(
        snapshot.origin,
        Origin::Refined {
            method: Method::LeBail,
            ..
        }
    );
    let mut experiment = Arc::clone(&snapshot.experiment);
    if le_bail {
        let patterns = &mut Arc::make_mut(&mut experiment).patterns;
        let phases = patterns.iter_mut().flat_map(|own| &mut own.setup.phases);
        phases.for_each(|phase| phase.lebail = true);
    }
    let experiment = &*experiment;
    let every = || (experiment.patterns.iter()).flat_map(|own| &own.setup.phases);
    let extracts = every().any(|phase| phase.lebail);
    let outcome = outcome.filter(|_| extracts);
    let curves = match (outcome, extracts) {
        (Some(outcome), true) => Some(extracted_curves(experiment, outcome, &mut notes)),
        (None, true) => {
            notes.push(
                "No calculated curves and no reflections: the project keeps the intensities of a \
                 Le Bail fit only until it is closed. Refine again and save."
                    .to_owned(),
            );
            None
        }
        (_, false) => match calculated(experiment, &snapshot.params, None) {
            Ok(curves) => Some(curves),
            Err(reason) => {
                notes.push(format!("No calculated curves: {reason}"));
                None
            }
        },
    };
    let observed = match every().all(|phase| phase.lebail) || (extracts && outcome.is_none()) {
        true => None,
        false => {
            let areas = areas(outcome, |_| true);
            let observed = guarded::<_, String>(|| {
                hrpd_engine::observed_intensities(experiment, &snapshot.params, &areas)
                    .map_err(|error| error.to_string())
            });
            observed
                .map_err(|reason| notes.push(format!("No reflections: {reason}")))
                .ok()
        }
    };
    let report = match &snapshot.origin {
        Origin::Refined { report, .. } => Some(report),
        _ => {
            notes.push(
                "No R values and no esds: the model was changed after its last refinement, or \
                 never refined."
                    .to_owned(),
            );
            None
        }
    };
    // Holds the names, so that none is given twice.
    let mut root = Group::new("", "NXroot");
    for name in [REFINEMENT, "project"] {
        root.add(Group::new(name, "NXentry"));
    }
    let mut entries = Vec::new();
    for (index, member) in experiment.patterns.iter().enumerate() {
        let name = root.free_name(&member.name);
        root.add(Group::new(&name, "NXentry"));
        let mut entry = Group::new(&name, "NXentry");
        entry.attribute("default", "data");
        entry.attribute("description", DERIVED);
        entry.field("title", Data::Text(member.name.clone()));
        entry.add(instrument(snapshot, member));
        let curves = curves.as_ref().map(|curves| &curves[index]);
        entry.add(data(snapshot, member, curves));
        let own = report.and_then(|report| report.patterns.get(index));
        if let Some(own) = own {
            entry.add(agreement(&own.factors));
        }
        let observed = observed.as_ref().and_then(|all| all.get(index));
        entry.add(phases(&member.setup, own, observed));
        if let Some(outcome) = outcome {
            extracted(&mut entry, member, &outcome.patterns[index]);
        }
        if let Some(observed) = observed {
            partitioned(&mut entry, member, observed);
        }
        entries.push(entry);
    }
    entries.push(refinement(snapshot, report, notes));
    entries
}

const REFINEMENT: &str = "refinement";

/// The intensities that a fit took from the data, by pattern.
fn areas(fit: Option<&Outcome>, of: impl Fn(&str) -> bool) -> Vec<Vec<Extracted>> {
    let patterns = fit.into_iter().flat_map(|fit| &fit.patterns);
    let own = patterns.map(|fitted| {
        let own = fitted.extracted.iter().filter(|r| of(&r.phase));
        own.cloned().collect()
    });
    own.collect()
}

fn calculated(
    experiment: &Experiment,
    params: &Params,
    fit: Option<&Outcome>,
) -> Result<Vec<Curves>, String> {
    let all = |params: &Params, only: Option<&str>| {
        let areas = areas(fit, |phase| only.is_none_or(|only| phase == only));
        guarded(|| {
            hrpd_engine::calculate_extracted(experiment, params, &areas)
                .map_err(|error| error.to_string())
        })
    };
    let mut curves: Vec<Curves> = all(params, None)?
        .into_iter()
        .map(|own| Curves {
            calculated: own.calculated,
            background: own.background,
            phases: Vec::new(),
        })
        .collect();
    let several = experiment.patterns.len() > 1;
    let names: BTreeSet<&str> = (experiment.patterns.iter())
        .filter(|member| member.setup.phases.len() > 1)
        .flat_map(|member| member.setup.phases.iter().map(|phase| &*phase.name))
        .collect();
    let mut plain = hrpd_engine::resolve(experiment, params).map_err(|error| error.to_string())?;
    for param in plain.values_mut() {
        param.state = State::Fixed;
    }
    for name in names {
        let mut alone = plain.clone();
        for member in &experiment.patterns {
            for phase in member
                .setup
                .phases
                .iter()
                .filter(|phase| phase.name != name)
            {
                let scale = match several {
                    true => format!("{}/{}/scale", member.name, phase.name),
                    false => format!("{}/scale", phase.name),
                };
                if let Some(scale) = alone.get_mut(&scale) {
                    scale.value = 0.0;
                }
            }
        }
        let of_phase = all(&alone, Some(name))?;
        let members = experiment.patterns.iter().zip(&mut curves).zip(of_phase);
        for ((member, curves), own) in members {
            if member.setup.phases.len() > 1
                && member.setup.phases.iter().any(|phase| phase.name == name)
            {
                let peaks = above(&own.calculated, &own.background);
                curves.phases.push((name.to_owned(), peaks));
            }
        }
    }
    for (member, curves) in experiment.patterns.iter().zip(&mut curves) {
        if let [phase] = &member.setup.phases[..] {
            let peaks = above(&curves.calculated, &curves.background);
            curves.phases.push((phase.name.clone(), peaks));
        }
    }
    Ok(curves)
}

fn above(calculated: &[f64], background: &[f64]) -> Vec<f64> {
    let both = calculated.iter().zip(background);
    both.map(|(calculated, background)| calculated - background)
        .collect()
}

/// Of a fit that took intensities from the data.
fn extracted_curves(
    experiment: &Experiment,
    outcome: &Outcome,
    notes: &mut Vec<String>,
) -> Vec<Curves> {
    let whole = outcome.patterns.iter().map(|fitted| Curves {
        calculated: fitted.calculated.clone(),
        background: fitted.background.clone(),
        phases: Vec::new(),
    });
    let mut curves: Vec<Curves> = whole.collect();
    match calculated(experiment, &outcome.params, Some(outcome)) {
        Ok(apart) => {
            for (curves, apart) in curves.iter_mut().zip(apart) {
                curves.phases = apart.phases;
            }
        }
        Err(reason) => notes.push(format!("No curves of the single phases: {reason}")),
    }
    curves
}

fn instrument(snapshot: &Snapshot, member: &Member) -> Group {
    let setup = &member.setup;
    let mut instrument = Group::new("instrument", "NXinstrument");
    let mut source = Group::new("source", "NXsource");
    let probe = match setup.radiation {
        Radiation::XRay { .. } => "x-ray",
        Radiation::Neutron => "neutron",
    };
    source.field("probe", Data::Text(probe.into()));
    instrument.add(source);
    let bank = TimeOfFlight::of(setup).map(|bank| bank.two_theta);
    let angle = bank.or_else(|| EnergyDispersive::of(setup).map(|detector| detector.two_theta));
    if let Some(angle) = angle {
        let mut detector = Group::new("detector", "NXdetector");
        detector.with_units("polar_angle", Data::Number(angle), "degree");
        instrument.add(detector);
        return instrument;
    }
    let present = mirror::lines(snapshot, &member.name);
    let lines = |of: fn(&hrpd_engine::Line) -> f64| match &present[..] {
        [line] => Data::Number(of(line)),
        lines => Data::Numbers(lines.iter().map(of).collect()),
    };
    let mut beam = Group::new("beam", "NXbeam");
    beam.with_units(
        "incident_wavelength",
        lines(|line| line.wavelength),
        "angstrom",
    );
    beam.field("incident_wavelength_weights", lines(|line| line.weight));
    instrument.add(beam);
    if let Some(line) = present.first() {
        let mut monochromator = Group::new("monochromator", "NXmonochromator");
        monochromator.with_units("wavelength", Data::Number(line.wavelength), "angstrom");
        instrument.add(monochromator);
    }
    instrument
}

/// The name of a position in NeXus, its unit and what it is called on a plot.
fn position(axis: Axis) -> (&'static str, &'static str, &'static str) {
    match axis {
        Axis::Angle => ("polar_angle", "degree", "2theta"),
        Axis::Time => ("time_of_flight", "us", "time of flight"),
        Axis::Energy => ("energy", "keV", "energy"),
        Axis::Number => ("number", "", "reflection number"),
    }
}

/// `values` of the points that are in the fit, on all of them.
fn on_all(all: &Pattern, fitted: &Pattern, values: &[f64]) -> Vec<f64> {
    let mut own = fitted.two_theta.iter().zip(values).peekable();
    let place = |at: &f64| own.next_if(|(x, _)| *x == at).map_or(f64::NAN, |(_, v)| *v);
    all.two_theta.iter().map(place).collect()
}

fn data(snapshot: &Snapshot, member: &Member, curves: Option<&Curves>) -> Group {
    let setup = &member.setup;
    let fitted = &*setup.data;
    let all = snapshot.measured(&member.name).map_or(fitted, |all| &**all);
    let mut group = Group::new("data", "NXdata");
    let (_, unit, name) = position(Axis::of(setup));
    group.attribute("signal", "I");
    group.attribute("axes", vec!["radial_axis".to_owned()]);
    let axis = vec![("units", unit.into()), ("long_name", name.into())];
    let places = Data::Numbers(all.two_theta.clone());
    group.described("radial_axis", places, axis.clone());
    if let Some(edges) = edges(setup.sampling, &all.two_theta) {
        group.described("radial_axis_edges", Data::Numbers(edges), axis);
    }
    let called = |name: &str| vec![("long_name", name.into())];
    let observed = Data::Numbers(all.intensity.clone());
    group.described("I", observed, called("observed intensity"));
    if let Some(sigma) = setup.sigma() {
        let about = match setup.weighting.is_some_and(|weighting| weighting.follows()) {
            true => "standard uncertainty that the refinement starts from; it goes on with others",
            false => "standard uncertainty used by the refinement",
        };
        let sigma = Data::Numbers(on_all(all, fitted, &sigma));
        group.described("I_errors", sigma, called(about));
    }
    let own: BTreeSet<u64> = fitted.two_theta.iter().map(|at| at.to_bits()).collect();
    let left_out = all.two_theta.iter().map(|at| !own.contains(&at.to_bits()));
    let about = "point left out of the refinement";
    group.described("excluded", Data::Flags(left_out.collect()), called(about));
    let Some(curves) = curves else {
        return group;
    };
    let difference = above(&fitted.intensity, &curves.calculated);
    let mut shown: Vec<String> = Vec::new();
    let mut add = |name: &str, values: &[f64], about: &str| {
        let name = group.free_name(name);
        let values = Data::Numbers(on_all(all, fitted, values));
        group.described(&name, values, called(about));
        shown.push(name);
    };
    add("calculated", &curves.calculated, "calculated intensity");
    add("background", &curves.background, "background");
    add("difference", &difference, "observed - calculated");
    for (phase, peaks) in &curves.phases {
        let about = format!("{phase}, without the background");
        add(&format!("calculated_{phase}"), peaks, &about);
    }
    group.attribute("auxiliary_signals", shown);
    group
}

/// Of bins that lie side by side.
fn edges(sampling: Sampling, centres: &[f64]) -> Option<Vec<f64>> {
    let Sampling::Bins { width } = sampling else {
        return None;
    };
    let close = |pair: &[f64]| (pair[1] - pair[0] - width).abs() < 1.0e-3 * width;
    if !centres.windows(2).all(close) {
        return None;
    }
    let last = centres.last()? + width / 2.0;
    let edges = centres.iter().map(|centre| centre - width / 2.0);
    Some(edges.chain([last]).collect())
}

fn agreement(factors: &RFactors) -> Group {
    let RFactors {
        rp,
        rwp,
        rexp,
        chi2,
        points,
        free,
        unexplained,
    } = *factors;
    let mut group = Group::new("agreement", "NXcollection");
    group.attribute("description", "R values as fractions, not in percent");
    for (name, value) in [("Rp", rp), ("Rwp", rwp), ("Rexp", rexp), ("chi2", chi2)] {
        group.field(name, Data::Number(value));
    }
    group.field("points", Data::Count(points as u64));
    group.field("free_parameters", Data::Count(free as u64));
    group.field("unexplained", Data::Number(unexplained));
    group
}

fn phases(setup: &Setup, report: Option<&PatternReport>, observed: Option<&Observed>) -> Group {
    let mut group = Group::new("phases", "NXcollection");
    let names = setup.phases.iter().map(|phase| phase.name.clone());
    group.field("name", Data::Texts(names.collect()));
    let fraction = |of: fn(&Fraction) -> Option<f64>| {
        let own = |name: &str| report?.fractions.iter().find(|own| own.phase == name);
        let phases = setup.phases.iter();
        let values = phases.map(|phase| own(&phase.name).and_then(of).unwrap_or(f64::NAN));
        Data::Numbers(values.collect())
    };
    if report.is_some_and(|report| !report.fractions.is_empty()) {
        group.field("weight_fraction", fraction(|own| Some(own.value)));
        group.field("weight_fraction_errors", fraction(|own| own.esd));
    }
    if let Some(observed) = observed.filter(|observed| !observed.bragg.is_empty()) {
        let own = |name: &str| observed.bragg.iter().find(|(phase, _)| phase == name)?.1;
        let phases = setup.phases.iter();
        let values = phases.map(|phase| own(&phase.name).unwrap_or(f64::NAN));
        let about = "sum |Io - Ic| / sum Io on integrated intensities, as a fraction";
        let about = vec![("description", about.into())];
        group.described("R_Bragg", Data::Numbers(values.collect()), about);
    }
    group
}

struct Line {
    hkl: [f64; 3],
    d: f64,
    position: f64,
    multiplicity: usize,
}

fn reflections(entry: &Group, member: &Member, phase: &str, lines: &[Line]) -> Group {
    let mut group = Group::new(&entry.free_name(&format!("reflections_{phase}")), "NXdata");
    let (name, unit, called) = position(Axis::of(&member.setup));
    group.attribute("phase", phase);
    group.attribute("axes", vec![name.to_owned()]);
    let column = |of: &dyn Fn(&Line) -> f64| Data::Numbers(lines.iter().map(of).collect());
    let about = vec![("units", unit.into()), ("long_name", called.into())];
    group.described(name, column(&|line| line.position), about);
    for (i, name) in ["h", "k", "l"].into_iter().enumerate() {
        group.field(name, column(&|line| line.hkl[i]));
    }
    group.with_units("d", column(&|line| line.d), "angstrom");
    let multiplicity = lines.iter().map(|line| line.multiplicity as u64);
    group.field("multiplicity", Data::Counts(multiplicity.collect()));
    group
}

/// The reflections of the phases that have their intensities from their structure.
fn partitioned(entry: &mut Group, member: &Member, observed: &Observed) {
    for phase in &member.setup.phases {
        let own = observed.reflections.iter();
        let own: Vec<_> = own.filter(|r| r.phase == phase.name).collect();
        if own.is_empty() {
            continue;
        }
        let lines: Vec<Line> = (own.iter())
            .map(|r| Line {
                hkl: r.hkl,
                d: r.d,
                position: r.position,
                multiplicity: r.multiplicity,
            })
            .collect();
        let mut group = reflections(entry, member, &phase.name, &lines);
        group.attribute("signal", "intensity_calculated");
        group.attribute("auxiliary_signals", vec!["intensity_observed".to_owned()]);
        let calculated = own.iter().map(|r| r.calculated).collect();
        group.field("intensity_calculated", Data::Numbers(calculated));
        let observed = own.iter().map(|r| r.observed.unwrap_or(f64::NAN)).collect();
        let about = "observed net intensity shared among the reflections in proportion to their \
                     calculated ones, after Rietveld";
        let about = vec![("description", about.into())];
        group.described("intensity_observed", Data::Numbers(observed), about);
        let measured = own.iter().map(|r| r.measured).collect();
        let about = "share of the profile that lies on measured points";
        let about = vec![("description", about.into())];
        group.described("measured_fraction", Data::Numbers(measured), about);
        entry.add(group);
    }
}

/// The reflections of the phases that have their intensities from the data.
fn extracted(entry: &mut Group, member: &Member, fitted: &Fitted) {
    for phase in &fitted.phases {
        let own = fitted.extracted.iter().filter(|r| r.phase == phase.name);
        let own: Vec<_> = own.collect();
        if own.is_empty() {
            continue;
        }
        let spacing = |hkl: [f64; 3]| spacing(phase.cell(), hkl);
        let lines: Vec<Line> = (own.iter())
            .map(|r| Line {
                hkl: r.hkl,
                d: spacing(r.hkl),
                position: r.position,
                multiplicity: r.multiplicity,
            })
            .collect();
        let mut group = reflections(entry, member, &phase.name, &lines);
        group.attribute("signal", "intensity_observed");
        let about = "area extracted by the Le Bail fit; there is no calculated one";
        let about = vec![("description", about.into())];
        let areas = own.iter().map(|r| r.area).collect();
        group.described("intensity_observed", Data::Numbers(areas), about);
        let esds = own.iter().map(|r| r.esd.unwrap_or(f64::NAN)).collect();
        group.field("intensity_observed_errors", Data::Numbers(esds));
        entry.add(group);
    }
}

/// Å, from the lengths and angles of the direct cell.
fn spacing([a, b, c, alpha, beta, gamma]: [f64; 6], [h, k, l]: [f64; 3]) -> f64 {
    let [ca, cb, cg] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
    let volume2 = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg;
    let [x, y, z] = [h / a, k / b, l / c];
    let squares = x * x * (1.0 - ca * ca) + y * y * (1.0 - cb * cb) + z * z * (1.0 - cg * cg);
    let mixed = x * y * (ca * cb - cg) + y * z * (cb * cg - ca) + z * x * (cg * ca - cb);
    (volume2 / (squares + 2.0 * mixed)).sqrt()
}

/// Of this program and its version.
pub(crate) fn program() -> Group {
    let mut process = Group::new("process", "NXprocess");
    process.field("program", Data::Text("hrpd".into()));
    process.field("version", Data::Text(env!("CARGO_PKG_VERSION").into()));
    process
}

pub(crate) fn process(method: Method) -> Group {
    let mut process = program();
    process.field("method", Data::Text(called(method).into()));
    process
}

fn called(method: Method) -> &'static str {
    match method {
        Method::Rietveld => "Rietveld",
        Method::LeBail => "Le Bail",
    }
}

/// What the whole project has once, whatever the number of its patterns.
fn refinement(snapshot: &Snapshot, report: Option<&Report>, notes: Vec<String>) -> Group {
    let mut entry = Group::new(REFINEMENT, "NXentry");
    entry.attribute("description", DERIVED);
    entry.field("title", Data::Text("refinement".into()));
    let mut process = program();
    process.field("revision", Data::Count(snapshot.revision));
    if let Origin::Refined { method, report } = &snapshot.origin {
        process.field("method", Data::Text(called(*method).into()));
        let converged = report.status == Status::Converged;
        process.field("converged", Data::Flag(converged));
        if let Status::NotConverged(reason) = &report.status {
            process.field("not_converged_because", Data::Text(reason.clone()));
        }
        process.field("iterations", Data::Count(report.iterations as u64));
        if !report.warnings.is_empty() {
            process.field("warnings", Data::Texts(report.warnings.clone()));
        }
    }
    if !notes.is_empty() {
        process.field("notes", Data::Texts(notes));
    }
    entry.add(process);
    if let Some(report) = report {
        entry.add(agreement(&report.factors));
    }
    entry.add(parameters(snapshot, report));
    let covariance = snapshot
        .fit
        .as_ref()
        .and_then(|fit| fit.covariance.as_ref());
    if let Some((names, matrix)) = covariance.and_then(parts) {
        let mut group = Group::new("covariance", "NXcollection");
        let about = "covariances of the refined parameters, scaled as their esds are; rows and \
                     columns in the order of 'names'";
        group.attribute("description", about);
        let count = names.len();
        group.field("names", Data::Texts(names));
        group.field("matrix", Data::Table(matrix, count));
        entry.add(group);
    }
    entry
}

/// The names and the matrix, which the engine keeps to itself but for its serialized form.
fn parts(covariance: &Covariance) -> Option<(Vec<String>, Vec<f64>)> {
    let value = serde_json::to_value(covariance).ok()?;
    let names = value.get("names")?.as_array()?.iter();
    let names = names.map(|name| name.as_str().map(str::to_owned));
    let matrix = value.get("matrix")?.as_array()?.iter();
    let matrix = matrix.map(|value| value.as_f64().unwrap_or(f64::NAN));
    Some((names.collect::<Option<_>>()?, matrix.collect()))
}

fn parameters(snapshot: &Snapshot, report: Option<&Report>) -> Group {
    let mut group = Group::new("parameters", "NXcollection");
    let about = "one line for each parameter in every column; no esd means not refined";
    group.attribute("description", about);
    let params = &snapshot.params;
    let values: BTreeMap<&str, &Value> = (report.iter())
        .flat_map(|report| report.values.iter().map(|value| (&*value.name, value)))
        .collect();
    group.field("name", Data::Texts(params.keys().cloned().collect()));
    let column = params.values().map(|param| param.value);
    group.field("value", Data::Numbers(column.collect()));
    let esd = |name: &String| values.get(&**name)?.esd;
    let column = params.keys().map(|name| esd(name).unwrap_or(f64::NAN));
    group.field("value_errors", Data::Numbers(column.collect()));
    let unit = |name: &String| units::unit(&snapshot.experiment, name).unwrap_or("unknown");
    let column = params.keys().map(|name| unit(name).to_owned());
    group.field("unit", Data::Texts(column.collect()));
    let state = |state: &State| match state {
        State::Fixed => "fixed",
        State::Free { .. } => "refined",
        State::Tied(_) => "tied",
    };
    let column = params.values().map(|param| state(&param.state).to_owned());
    let about = "whether it is refined; only a snapshot of a refinement has esds";
    let about = vec![("description", about.into())];
    group.described("state", Data::Texts(column.collect()), about);
    let bound = |name: &String| values.get(&**name).is_some_and(|value| value.at_bound);
    group.field("at_bound", Data::Flags(params.keys().map(bound).collect()));
    group
}
