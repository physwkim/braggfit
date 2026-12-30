//! The polarized beam of a list of flipping ratios, before the list is loaded.

use crate::engine::Flipping;
use egui::{TextEdit, Ui};

use super::desk::{Desk, caption, name};
use crate::gui::cells;

#[derive(Default)]
pub struct Beam {
    is_polarized: bool,
    field: String,
    polarization: String,
    flipper: String,
    twin_fields: String,
    angle: String,
}

impl Beam {
    pub fn read(&self) -> Result<Option<Flipping>, String> {
        if !self.is_polarized {
            return Ok(None);
        }
        let number = |text: &str, what: &str| {
            cells::parse_optional(text).map_err(|error| format!("{what}: {error}"))
        };
        let axes = |text: &str| {
            let words = text.split([' ', ',']).filter(|word| !word.is_empty());
            let axes: Result<Vec<f64>, _> = words.map(cells::parse_value).collect();
            match axes.as_deref() {
                Ok(&[a, b, c]) => Ok([a, b, c]),
                _ => Err(format!("field: “{text}” is not three numbers")),
            }
        };
        let twins = self.twin_fields.split(';');
        let twins = twins.filter(|text| !text.trim().is_empty());
        Ok(Some(Flipping {
            field: axes(&self.field)?,
            polarization: number(&self.polarization, "polarization")?.unwrap_or(1.0),
            flipper: number(&self.flipper, "flipper")?.unwrap_or(1.0),
            listed_nuclei: false,
            twin_fields: twins.map(axes).collect::<Result<_, _>>()?,
            angle: number(&self.angle, "angle to the field")?,
        }))
    }

    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>) {
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "");
            ui.checkbox(
                &mut self.is_polarized,
                "flipping ratios of a polarized beam",
            );
        });
        if !self.is_polarized {
            return;
        }
        for (label, text, hint) in [
            ("field along a, b, c", &mut self.field, "0 0 1"),
            ("polarization", &mut self.polarization, "1"),
            (
                "flipper",
                &mut self.flipper,
                "1, its part of the polarization",
            ),
            (
                "field in twins",
                &mut self.twin_fields,
                "as above, or for twin 2, 3, …: 0 1 0; 1 0 0",
            ),
            (
                "angle to the field (°)",
                &mut self.angle,
                "90, of a powder only",
            ),
        ] {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let edit = TextEdit::singleline(text).hint_text(hint);
                let response = ui.add(edit.desired_width(200.0));
                name(ui.ctx(), response.id, &format!("{label} of the list"));
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_beam_of_flipping_ratios_is_read() {
        let beam = |[field, polarization, flipper, twin_fields, angle]: [&str; 5]| {
            let beam = Beam {
                is_polarized: true,
                field: field.into(),
                polarization: polarization.into(),
                flipper: flipper.into(),
                twin_fields: twin_fields.into(),
                angle: angle.into(),
            };
            beam.read().map(Option::unwrap)
        };
        assert_eq!(Beam::default().read(), Ok(None));
        let plain = beam(["0 0 1", "", "", "", ""]).unwrap();
        assert_eq!((plain.polarization, plain.flipper), (1.0, 1.0));
        assert_eq!((plain.angle, plain.twin_fields.len()), (None, 0));
        let twins = beam(["0, 0, 1", "0.95", "0.98", "0 1 0; 1 0 0", ""]).unwrap();
        assert_eq!((twins.polarization, twins.flipper), (0.95, 0.98));
        assert_eq!(twins.twin_fields, [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]]);
        assert_eq!(beam(["0 0 1", "", "", "", "60"]).unwrap().angle, Some(60.0));
        for wrong in [
            ["", "", "", "", ""],
            ["0 1", "", "", "", ""],
            ["0 0 1", "x", "", "", ""],
            ["0 0 1", "", "", "1", ""],
            ["0 0 1", "", "", "", "x"],
        ] {
            assert!(beam(wrong).is_err(), "{wrong:?}");
        }
    }
}
