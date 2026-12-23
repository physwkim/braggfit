use egui::{Ui, WidgetText};

use super::beside::{calls, read_only};
use super::desk::{Desk, colored, name};
use crate::session::{Action, Place, Serving, Subject};

pub struct Server {
    /// 0 for one that is free.
    pub port: String,
}

impl Default for Server {
    fn default() -> Self {
        Self { port: "0".into() }
    }
}

pub fn address(serving: &Serving) -> String {
    format!("http://127.0.0.1:{}/", serving.port)
}

pub fn invitation(serving: &Serving) -> String {
    format!(
        "claude mcp add --transport http hrpd {} --header \"Authorization: Bearer {}\"",
        address(serving),
        serving.token
    )
}

impl Server {
    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, place: &Place) {
        ui.label(
            "An AI client on this computer can work on the project in this window. Its changes \
             appear here at once, and the history says who made them.",
        );
        ui.add_space(6.0);
        let base = desk.view.snapshot.revision;
        let Some(serving) = &place.server else {
            ui.horizontal(|ui| {
                if ui.button("Let an AI client in").clicked() {
                    match self.port.trim().parse() {
                        Ok(port) => {
                            let action = Action::Serve(port);
                            desk.session.send(action, base, Subject::Window);
                        }
                        Err(_) => self.port = "0".into(),
                    }
                }
                ui.label("port");
                let edit = egui::TextEdit::singleline(&mut self.port).desired_width(50.0);
                let response = ui.add(edit).on_hover_text("0 takes one that is free");
                name(ui.ctx(), response.id, "port");
            });
            ui.label(colored(
                "Off: nobody else can reach the project.",
                desk.colors.muted,
            ));
            ui.add_space(6.0);
            if desk.view.theirs.is_none() {
                read_only(ui, desk.view, desk.session);
            }
            return;
        };
        ui.label(colored(
            "✔ On, for programs on this computer that know the token",
            desk.colors.good,
        ));
        ui.add_space(6.0);
        copied(ui, "address", &address(serving));
        copied(ui, "token", &serving.token);
        ui.add_space(6.0);
        ui.label("For Claude Code, once:");
        copied(ui, "command", &invitation(serving));
        ui.add_space(6.0);
        ui.label(format!(
            "It can read and write files in {}.",
            place.folder.display()
        ));
        if ui.button("Switch off").clicked() {
            let action = Action::StopServing;
            desk.session.send(action, base, Subject::Window);
        }
        ui.separator();
        let scroll = egui::ScrollArea::vertical().auto_shrink(false);
        scroll.show(ui, |ui| calls(ui, desk.view, desk.colors));
    }
}

fn copied(ui: &mut Ui, label: &str, text: &str) {
    ui.horizontal_top(|ui| {
        let copy = ui.button("Copy");
        name(ui.ctx(), copy.id, &format!("Copy the {label}"));
        if copy.clicked() {
            ui.ctx().copy_text(text.to_owned());
        }
        let shown = WidgetText::from(egui::RichText::new(text).monospace());
        ui.add(egui::Label::new(shown).wrap());
    });
}
