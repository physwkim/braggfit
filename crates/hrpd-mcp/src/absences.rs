//! The space groups that go with extracted intensities, for the tool, the command and the window.

use std::fmt::Write as _;
use std::path::PathBuf;

use hrpd_project::Project;
use hrpd_project::absences::{Absences, Against, Candidate, Judge, absences, of_phase, parse};
use hrpd_project::compare::Group;
use hrpd_project::index::Lattice;
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::cells::{SystemName, system};
use crate::reflections::reflections;

/// Sets of groups told by the tool if it does not say how many.
const MOST: usize = 20;

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GroupsFromReflections {
    /// A list to read instead of a phase: an .hkl file of FullProf from profile matching, with h k
    /// l, multiplicity, intensity, σ, place and FWHM in each line. A relative path starts from the
    /// project folder.
    pub path: Option<PathBuf>,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// A phase of a Le Bail or Pawley fit. Not needed when there is only one.
    pub phase: Option<String>,
    /// Needed for a file; if left out, that of the space group of the phase.
    pub system: Option<SystemName>,
    /// Only primitive lattices.
    #[serde(default)]
    pub primitive: bool,
    /// The first place that is used, on the axis of the pattern.
    pub from: Option<f64>,
    /// The last place that is used: far out everything overlaps.
    pub to: Option<f64>,
    /// Reflections nearer to each other than so many widths count as one, 1 if left out.
    pub apart: Option<f64>,
    /// What is seen, in percent of the strongest, 1 if left out.
    pub seen: Option<f64>,
    /// And above so many σ, 3 if left out.
    pub sigmas: Option<f64>,
    /// How many sets of groups are told, 20 if left out.
    pub most: Option<usize>,
}

/// The project is asked for only if no file is given. The path is used as it is.
pub fn from_reflections(
    asked: &GroupsFromReflections,
    project: impl FnOnce() -> Result<Project, String>,
) -> Result<Absences, String> {
    let named = asked.phase.is_some() || asked.pattern.is_some();
    let system = asked.system.map(Into::into);
    let (own, list) = match &asked.path {
        Some(_) if named => {
            return Err("either a file or a phase of the project, not both".into());
        }
        Some(path) => {
            let text = std::fs::read_to_string(path);
            let text = text.map_err(|error| format!("{}: {error}", path.display()))?;
            let list = parse(&text).map_err(|error| format!("{}: {error}", path.display()))?;
            (system.ok_or("a file needs the crystal system")?, list)
        }
        None => {
            let project = project()?;
            let (pattern, phase) = (asked.pattern.as_deref(), asked.phase.as_deref());
            let found = reflections(&project, None, pattern, phase)?;
            let (own, list) = of_phase(&project.snapshot(), &found)?;
            (system.unwrap_or(own), list)
        }
    };
    let usual = Judge::default();
    let [from, to] = usual.range;
    let judge = Judge {
        apart: asked.apart.unwrap_or(usual.apart),
        seen: asked.seen.unwrap_or(usual.seen),
        sigmas: asked.sigmas.unwrap_or(usual.sigmas),
        range: [asked.from.unwrap_or(from), asked.to.unwrap_or(to)],
        centred: !asked.primitive,
    };
    absences(own, &list, &judge)
}

/// What the answer does not say of itself.
#[must_use]
pub fn doubts(found: &Absences) -> Vec<String> {
    let mut doubts = Vec::new();
    if found.lattice != Lattice::P {
        doubts.push(format!(
            "every reflection of the list belongs to the lattice {}, so that only this one is \
             judged: fit with a primitive group to judge the lattice too",
            found.lattice.letter()
        ));
    }
    let possible = found.candidates.iter().filter(|own| own.against.is_empty());
    match possible.count() {
        0 => doubts.push(
            "no group goes with all that is seen: a peak of another phase may be taken for a \
             reflection, or the system is lower"
                .into(),
        ),
        1 => {}
        _ => doubts.push(
            "a group with fewer reflections explains more, but its absences may be chance where \
             few reflections stand alone"
                .into(),
        ),
    }
    doubts
}

fn indices(own: &Against) -> String {
    let one = |[h, k, l]: &[i32; 3]| format!("{h} {k} {l}");
    own.hkls.iter().map(one).collect::<Vec<_>>().join(", ")
}

/// "0 1 0 at 12 %, 8σ"
#[must_use]
pub fn against(own: &Candidate) -> String {
    let one = |own: &Against| {
        let sigma = own
            .over_sigma
            .map_or(String::new(), |x| format!(", {x:.0}σ"));
        format!("{} at {:.1} %{sigma}", indices(own), own.percent)
    };
    own.against.iter().map(one).collect::<Vec<_>>().join("; ")
}

#[must_use]
pub fn head(found: &Absences) -> String {
    format!(
        "{}: {} reflections at {} places, {} seen",
        system(found.system),
        found.reflections,
        found.places,
        found.seen
    )
}

#[must_use]
pub fn shown(found: &Absences, most: Option<usize>) -> Value {
    let most = most.unwrap_or(MOST);
    let group =
        |own: &Group| json!({ "number": own.number, "symbol": own.symbol, "hall": own.hall });
    let against = |own: &Against| {
        json!({
            "hkls": own.hkls,
            "percent": own.percent,
            "over_sigma": own.over_sigma,
        })
    };
    let candidate = |own: &Candidate| {
        json!({
            "groups": own.groups.iter().map(group).collect::<Vec<_>>(),
            "possible": own.against.is_empty(),
            "allowed": own.allowed,
            "forbidden_but_seen": own.against.iter().map(against).collect::<Vec<_>>(),
        })
    };
    let candidates = found.candidates.iter().take(most).map(candidate);
    json!({
        "system": system(found.system),
        "lattice": found.lattice.letter().to_string(),
        "reflections": found.reflections,
        "places": found.places,
        "seen": found.seen,
        "problems": doubts(found),
        "candidates": candidates.collect::<Vec<_>>(),
        "candidates_not_shown": found.candidates.len().saturating_sub(most),
        "refused": found.refused,
    })
}

#[must_use]
pub fn text(found: &Absences) -> String {
    let mut text = head(found) + "\n";
    for own in doubts(found) {
        let _ = writeln!(text, "{own}");
    }
    text += "reflections  space groups  (the one place against them)\n";
    for own in &found.candidates {
        let groups: Vec<_> = own.groups.iter().map(|own| &*own.symbol).collect();
        let _ = write!(text, "{:>11}  {}", own.allowed, groups.join(", "));
        text += &match own.against.is_empty() {
            true => "\n".to_owned(),
            false => format!("  ({})\n", against(own)),
        };
    }
    let _ = writeln!(text, "{} more sets have more against them", found.refused);
    text
}
