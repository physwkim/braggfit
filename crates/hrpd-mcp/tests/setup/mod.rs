//! Which fields of [`Setup`] and [`Phase`] the changes of a project have reached. The tests of the
//! server and of the window share it.

use std::collections::BTreeSet;
use std::sync::Arc;

use hrpd_engine::{Phase, Setup};
use hrpd_project::{Origin, Snapshot};

/// Fields that neither the tools nor the window change on purpose, each with the reason.
const NOT_REACHED: [(&str, &str); 4] = [
    ("phase magnetic", "set_magnetic is not offered yet"),
    ("phase name", "parameters, restraints and bodies go by it"),
    ("phase cif", "comes with a new phase"),
    (
        "phase structure",
        "comes with the CIF; the parameters move it",
    ),
];

/// Kinds of [`hrpd_engine::TermSpec`] that are not offered, each with the reason.
pub const NOT_OFFERED: [(&str, &str); 1] = [(
    "magnetic_lines",
    "needs a phase with a magnetic structure, which no tool or widget makes yet",
)];

/// Commands without a tool or a widget, each with the reason.
pub const NOT_OFFERED_COMMANDS: [(&str, &str); 1] = [(
    "set_magnetic",
    "the window for magnetic phases is only designed",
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

/// Written by hand, because `Phase` has private fields: this does not catch a new one.
fn phase_fields(phase: &Phase) -> Vec<(&'static str, String)> {
    vec![
        ("phase name", phase.name.clone()),
        ("phase cif", phase.cif().to_string()),
        ("phase structure", format!("{:?}", phase.sites())),
        ("phase symmetry", format!("{:?}", phase.symmetry())),
        ("phase anomalous", format!("{:?}", phase.anomalous)),
        ("phase form_factors", format!("{:?}", phase.form_factors)),
        ("phase lengths", format!("{:?}", phase.lengths)),
        ("phase own_widths", format!("{:?}", phase.own_widths)),
        ("phase particle_um", format!("{:?}", phase.particle_um)),
        ("phase shape", format!("{:?}", phase.shape)),
        ("phase intensities", format!("{:?}", phase.intensities)),
        ("phase magnetic", format!("{:?}", phase.magnetic)),
    ]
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
