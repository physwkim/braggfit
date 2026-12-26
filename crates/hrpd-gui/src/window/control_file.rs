//! The project as a control file of FullProf: first what is lost by it, then the file.

use std::sync::Arc;

use egui::{Button, ScrollArea};
use hrpd_project::Snapshot;
use hrpd_project::control_file::{ControlFile, Left, Loss};

use super::crystal::Answer;
use super::desk::colored;
use crate::plot::Colors;

pub(super) struct Form {
    /// What was shown is what is written, whatever changes meanwhile.
    pub(super) of: Arc<Snapshot>,
    left: Answer<Vec<Left>>,
}

pub(super) enum Step {
    Stay,
    Write,
    Close,
}

impl Form {
    pub(super) fn new(ctx: &egui::Context, of: Arc<Snapshot>) -> Self {
        let mut left = Answer::default();
        let snapshot = Arc::clone(&of);
        left.ask(ctx, move || ControlFile::left(&snapshot));
        Self { of, left }
    }

    pub(super) fn show(&mut self, ctx: &egui::Context, colors: &Colors) -> Step {
        let mut step = Step::Stay;
        let modal = egui::Modal::new(egui::Id::unique("control file")).show(ctx, |ui| {
            ui.set_width(560.0);
            ui.heading("Write a PCR file for FullProf");
            ui.label(
                "With the present values and what is refined; the measured points and lists of \
                 reflections come in files beside it.",
            );
            ui.add_space(6.0);
            self.left.ready(ui, colors);
            if self.left.waits() {
                return;
            }
            let left = self.left.get().map(Vec::as_slice);
            let has = |loss| left.is_some_and(|left| left.iter().any(|item| item.loss == loss));
            let groups = [
                (
                    Loss::File,
                    "⚠ There is no such file for this project:",
                    colors.critical,
                ),
                (
                    Loss::Curve,
                    "⚠ FullProf would calculate another curve, for this is not in the file:",
                    colors.critical,
                ),
                (
                    Loss::Refinement,
                    "The curve is the same, but a refinement goes another way:",
                    colors.warning,
                ),
            ];
            ScrollArea::vertical().max_height(320.0).show(ui, |ui| {
                for (loss, title, color) in groups {
                    if !has(loss) {
                        continue;
                    }
                    ui.label(colored(title, color));
                    for item in left.into_iter().flatten().filter(|item| item.loss == loss) {
                        ui.add(egui::Label::new(format!("• {item}")).wrap());
                    }
                    ui.add_space(6.0);
                }
                if left.is_some_and(<[Left]>::is_empty) {
                    ui.label("Nothing of the project is lost.");
                }
            });
            ui.horizontal(|ui| {
                let text = match has(Loss::Curve) {
                    true => "Write it anyway…",
                    false => "Write files…",
                };
                let can = left.is_some() && !has(Loss::File);
                if ui.add_enabled(can, Button::new(text)).clicked() {
                    step = Step::Write;
                }
                if ui.button("Do not write").clicked() {
                    step = Step::Close;
                }
            });
        });
        if super::left(&modal) {
            step = Step::Close;
        }
        step
    }
}
