//! Which fields of [`Setup`] the changes of a project have reached. The tests of the server and of
//! the window share it.

use std::collections::BTreeSet;
use std::sync::Arc;

use hrpd_engine::Setup;
use hrpd_project::{Origin, Snapshot};

/// Fields that neither the tools nor the window change on purpose, each with the reason.
const NOT_REACHED: [(&str, &str); 0] = [];

/// Kinds of [`hrpd_engine::TermSpec`] that are not offered, each with the reason.
pub const NOT_OFFERED: [(&str, &str); 1] = [(
    "magnetic_lines",
    "needs a phase with a magnetic structure, which no tool or widget makes yet",
)];

/// Without `..`, so that a new field does not compile until it is written down here. The tests then
/// fail until a tool and a widget change it, or [`NOT_REACHED`] says why none does.
fn fields(setup: &Setup) -> Vec<(&'static str, String)> {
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
        max_iterations,
        terms,
    } = setup;
    vec![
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
        ("max_iterations", format!("{max_iterations:?}")),
        ("terms", format!("{terms:?}")),
    ]
}

/// Checks that the commands in `history` have changed every field of a setup that they should.
pub fn assert_every_field_was_changed(history: &[Arc<Snapshot>]) {
    let mut changed = BTreeSet::new();
    let mut all = BTreeSet::new();
    for pair in history.windows(2) {
        let [before, after] = [&pair[0], &pair[1]].map(|s| &s.experiment.patterns);
        for (before, after) in before.iter().zip(after) {
            for (old, new) in fields(&before.setup).into_iter().zip(fields(&after.setup)) {
                all.insert(old.0);
                if matches!(pair[1].origin, Origin::Changed(_)) && old.1 != new.1 {
                    changed.insert(old.0);
                }
            }
        }
    }
    changed.extend(NOT_REACHED.map(|(field, _)| field));
    assert_eq!(changed, all);
}
