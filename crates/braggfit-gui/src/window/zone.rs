//! The Brillouin zone in 3D, in the place of the curves.

use std::sync::Arc;

use braggfit_mcp::view::parse_list;
use braggfit_mcp::zone::{stands, summary};
use braggfit_project::Snapshot;
use braggfit_project::waves::written;
use braggfit_project::zone::{Special, Zone};
use eframe::egui::{self, Ui};
use eframe::egui_wgpu::RenderState;

use super::desk::{colored, name};
use super::structure::{phase_of, views};
use crate::plot::Colors;
use crate::scene::{Scene, VECTOR, ZONE_IN_WINDOW, cell_of};

/// What a zone is made from.
struct Wanted {
    snapshot: Arc<Snapshot>,
    phase: String,
    vectors: Vec<[f64; 3]>,
}

impl PartialEq for Wanted {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.snapshot, &other.snapshot)
            && self.phase == other.phase
            && self.vectors == other.vectors
    }
}

pub struct Body {
    scene: Scene,
    phase: String,
    /// Found by a search and brought here.
    found: Vec<[f64; 3]>,
    /// A vector as it is typed.
    typed: String,
    direction: String,
    made: Option<(Wanted, Result<Zone, String>)>,
    /// Whether the scene was filled in dark colors; `None` when it has to be filled.
    filled: Option<bool>,
}

fn table(
    ui: &mut Ui,
    of: &str,
    all: &[Special],
    colors: &Colors,
    more: impl Fn(&Special) -> String,
) {
    ui.separator();
    ui.label(colored(of, colors.muted));
    egui::Grid::new(of).num_columns(2).show(ui, |ui| {
        for own in all {
            ui.strong(own.letter.as_deref().unwrap_or("–"));
            ui.label(&own.form).on_hover_text(more(own));
            ui.end_row();
        }
    });
}

impl Body {
    pub fn new(render: &RenderState) -> Self {
        Self {
            scene: Scene::new(render, ZONE_IN_WINDOW),
            phase: String::new(),
            found: Vec::new(),
            typed: String::new(),
            direction: String::new(),
            made: None,
            filled: None,
        }
    }

    pub fn offer(&mut self, phase: &str, vectors: Vec<[f64; 3]>) {
        phase.clone_into(&mut self.phase);
        self.found = vectors;
    }

    pub fn zone(&self) -> Option<&Zone> {
        self.made.as_ref()?.1.as_ref().ok()
    }

    /// What is shown now as a PNG.
    pub fn picture(&mut self) -> Result<Vec<u8>, String> {
        self.filled = None;
        let Some((_, Ok(zone))) = &self.made else {
            return Err("there is no zone yet".into());
        };
        self.scene.picture(|scene| scene.fill_zone(zone, false))
    }

    /// The part of the bar that belongs to the zone.
    pub fn bar(&mut self, ui: &mut Ui, snapshot: &Arc<Snapshot>) {
        if phase_of(ui, snapshot, &mut self.phase, "phase of the zone") {
            self.found.clear();
        }
        ui.label("Vector k");
        let field = egui::TextEdit::singleline(&mut self.typed).hint_text("0.5 0 0.5");
        let field = ui.add(field.desired_width(90.0));
        let field = field.on_hover_text("In a*, b* and c*, marked beside those of the phase");
        name(ui.ctx(), field.id, "vector in the zone");
        let typed = parse_list(&self.typed).ok();
        let typed = typed.and_then(|own: Vec<f64>| <[f64; 3]>::try_from(own).ok());
        if typed.is_none() && !self.typed.trim().is_empty() {
            let reason = "⚠ three numbers";
            ui.label(colored(reason, ui.visuals().warn_fg_color));
        }
        let wanted = Wanted {
            snapshot: Arc::clone(snapshot),
            phase: self.phase.clone(),
            vectors: self.found.iter().copied().chain(typed).collect(),
        };
        if self.made.as_ref().is_some_and(|(of, _)| *of == wanted) {
            return;
        }
        let made = Zone::of(snapshot, Some(&wanted.phase), &wanted.vectors);
        let before = self.made.take().and_then(|(_, before)| before.ok());
        if let (Some(before), Ok(now)) = (&before, &made)
            && before.phase != now.phase
        {
            self.scene.anew();
        }
        self.made = Some((wanted, made));
        self.filled = None;
    }

    pub fn show(&mut self, ui: &mut Ui, colors: &Colors) {
        let zone = match &self.made {
            Some((_, Ok(zone))) => zone,
            Some((_, Err(reason))) => {
                ui.centered_and_justified(|ui| ui.label(reason));
                return;
            }
            None => return,
        };
        let dark = ui.visuals().dark_mode;
        if self.filled != Some(dark) {
            self.scene.fill_zone(zone, dark);
            self.filled = Some(dark);
        }
        let mut look = None;
        let panel = egui::Panel::right("beside the zone").exact_size(190.0);
        panel.resizable(false).show(ui, |ui| {
            let scroll = egui::ScrollArea::vertical().auto_shrink(false);
            scroll.show(ui, |ui| {
                look = views(ui, &mut self.direction);
                ui.separator();
                ui.label(summary(zone));
                if !zone.marks.is_empty() {
                    ui.separator();
                    ui.label(colored("Vectors", VECTOR));
                }
                for own in &zone.marks {
                    let at = format!("At {} in the part that is drawn", written(&own.at));
                    ui.label(format!("{}: {}", written(&own.k), stands(own)))
                        .on_hover_text(at);
                }
                table(ui, "Points", &zone.shape.points, colors, |own| {
                    own.at.iter().map(written).collect::<Vec<_>>().join("\n")
                });
                if !zone.shape.lines.is_empty() {
                    table(ui, "Lines", &zone.shape.lines, colors, |own| {
                        let [from, to] = [0, 1].map(|end| own.at.get(end).map(written));
                        let ends = zone.ends(own).join(" – ");
                        let [from, to] = [from, to].map(Option::unwrap_or_default);
                        format!("{ends}\n{from} – {to}")
                    });
                }
            });
        });
        if let Some(eye) = look {
            self.scene.look(&cell_of(zone), eye);
        }
        let frame = egui::CentralPanel::default().frame(egui::Frame::NONE);
        frame.show(ui, |ui| {
            let response = self.scene.show(ui);
            name(ui.ctx(), response.id, "Brillouin zone in 3D");
        });
    }
}
