//! The project as a control file of FullProf: first what is lost by it, then the file.

use std::path::Path;
use std::sync::Arc;

use braggfit_mcp::{Reader, Source};
use braggfit_project::Snapshot;
use braggfit_project::control_file::{Compared, Loss, Lost};
use egui::{Button, ScrollArea};

use super::crystal::Answer;
use super::desk::colored;
use crate::plot::Colors;

pub(super) struct Form {
    /// For the answer to its question for the file.
    pub(super) alive: Arc<()>,
    /// What was shown is what is written, whatever changes meanwhile.
    pub(super) of: Arc<Snapshot>,
    lost: Answer<Lost>,
}

pub(super) enum Step {
    Stay,
    Write,
    Close,
}

impl Form {
    pub(super) fn new(ctx: &egui::Context, of: Arc<Snapshot>, reader: Reader) -> Self {
        let mut lost = Answer::default();
        let snapshot = Arc::clone(&of);
        lost.ask(ctx, move || {
            let read = |path: &Path| Ok(reader(Source::File(path))?.project);
            Lost::of(&snapshot, &read)
        });
        Self {
            alive: Arc::default(),
            of,
            lost,
        }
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
            self.lost.ready(ui, colors);
            if self.lost.waits() {
                return;
            }
            let lost = self.lost.get();
            let left = lost.map(|lost| lost.left.as_slice());
            let has = |loss| left.is_some_and(|left| left.iter().any(|item| item.loss == loss));
            let differs = lost.is_some_and(Lost::differs);
            let groups = [
                (
                    Loss::File,
                    "⚠ There is no such file for this project:",
                    colors.critical,
                ),
                (
                    Loss::Program,
                    "⚠ FullProf would calculate another curve, for it does this otherwise:",
                    colors.critical,
                ),
                (
                    Loss::Curve,
                    "This is not in the file, or in another way:",
                    if differs {
                        colors.critical
                    } else {
                        colors.warning
                    },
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
                    if loss == Loss::Curve
                        && let Some(lost) = lost
                    {
                        let title = match &lost.compared {
                            Compared::Curves(_) if !differs => "The curves agree:",
                            _ => "⚠ FullProf would calculate another curve:",
                        };
                        ui.label(colored(title, color));
                        ui.add(egui::Label::new(lost.compared.to_string()).wrap());
                    }
                    ui.add_space(6.0);
                }
                if left.is_some_and(<[_]>::is_empty) {
                    ui.label("Nothing of the project is lost.");
                }
            });
            ui.horizontal(|ui| {
                let text = match differs {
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
