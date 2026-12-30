//! The part of the form of a search that is for the waves of a modulated phase.

use egui::Ui;

use super::desk::colored;
use super::search::{line, moment_scale};
use crate::gui::plot::Colors;
use crate::gui::search::{Form, Sought};

pub const WITHIN: &str = "of the range of a wave: runs that count as the same";
pub const SPREAD: (&str, &str) = (
    "spread",
    "How far these runs are apart, as a part of the range of a wave",
);

pub fn choice(ui: &mut Ui, sought: &mut Sought) {
    ui.radio_value(sought, Sought::Waves, "waves of the modulation")
        .on_hover_text("While the average structure and the wave vector stay");
}

/// How large the waves may be, and what sets the scale.
pub fn sizes(ui: &mut Ui, colors: &Colors, form: &mut Form) {
    let own = &mut form.waves;
    for (label, about, value) in [
        (
            "largest shift",
            "of the cell edge, on either side of 0, where there are no limits",
            &mut own.shift,
        ),
        (
            "largest occupancy wave",
            "on either side of 0, where there are no limits",
            &mut own.occupancy,
        ),
        (
            "largest moment wave",
            "μB, on either side of 0, where there are no limits",
            &mut own.moment,
        ),
    ] {
        line(ui, colors, label, about, value);
    }
    let note = "Waves of displacement parameters stay, unless they have a range. No distance \
                between atoms is looked at.";
    ui.label(colored(note, colors.muted));
    moment_scale(ui, colors, "the search", &mut form.target.scale);
}
