//! Which fields of [`Setup`] and [`Phase`] the changes of a project have reached. The tests of the
//! server and of the window share it.

use std::collections::BTreeSet;
use std::sync::Arc;

use braggfit::engine::{Phase, Setup};
use braggfit::project::{Origin, Snapshot};

/// Fields that neither the tools nor the window change on purpose, each with the reason.
const NOT_REACHED: [(&str, &str); 3] = [
    ("phase name", "parameters, restraints and bodies go by it"),
    ("phase cif", "comes with a new phase"),
    (
        "phase structure",
        "comes with the CIF; the parameters move it",
    ),
];

/// Without `..`, so that a new field does not compile until it is written down here. The tests then
/// fail until a tool and a widget change it, or [`NOT_REACHED`] says why none does.
fn fields(setup: &Setup) -> Vec<(String, String)> {
    let Setup {
        data,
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
    let fields = [
        ("data", format!("{data:?}")),
        ("sampling", format!("{sampling:?}")),
        ("weighting", format!("{weighting:?}")),
        ("lines", format!("{lines:?}")),
        ("radiation", format!("{radiation:?}")),
        ("axial", format!("{axial:?}")),
        ("radius_mm", format!("{radius_mm:?}")),
        ("shape", format!("{shape:?}")),
        ("phases", format!("{phases:?}")),
        ("background_terms", format!("{background_terms:?}")),
        ("background_parts", format!("{background_parts:?}")),
        ("background_filter", format!("{background_filter:?}")),
        ("background_least", format!("{background_least:?}")),
        ("max_iterations", format!("{max_iterations:?}")),
        ("terms", format!("{terms:?}")),
    ];
    fields.map(|(name, value)| (name.to_owned(), value)).into()
}

fn phase_fields(phase: &Phase) -> Vec<(String, String)> {
    let fields = phase.fields().into_iter();
    fields
        .map(|(name, value)| (format!("phase {name}"), value.to_string()))
        .collect()
}

/// Checks that the commands in `history` have changed every field of a setup and its phases that
/// they should.
pub fn assert_every_field_was_changed(history: &[Arc<Snapshot>]) {
    let mut changed = BTreeSet::new();
    let mut all = BTreeSet::new();
    for pair in history.windows(2) {
        let [before, after] = [&pair[0], &pair[1]].map(|s| &s.experiment.patterns);
        for (before, after) in before.iter().zip(after) {
            let [mut old, mut new] = [before, after].map(|member| fields(&member.setup));
            let phases = before.setup.phases.iter().zip(&after.setup.phases);
            for (before, after) in phases.filter(|(before, after)| before.name == after.name) {
                old.extend(phase_fields(before));
                new.extend(phase_fields(after));
            }
            for (old, new) in old.into_iter().zip(new) {
                all.insert(old.0.clone());
                if matches!(pair[1].origin, Origin::Changed(_)) && old.1 != new.1 {
                    changed.insert(old.0);
                }
            }
        }
    }
    changed.extend(NOT_REACHED.map(|(field, _)| field.to_owned()));
    assert_eq!(changed, all);
}
