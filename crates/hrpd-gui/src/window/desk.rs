//! What every panel works with: fields that send what was typed.

use egui::{Color32, Id, Key, Response, RichText, Stroke, TextEdit, Ui};
use hrpd_project::Command;
use serde_json::Value;

use crate::edits::{Edit, Edits};
use crate::forms;
use crate::model::{self, Commands};
use crate::plot::Colors;
use crate::session::{Action, Session, Subject, View};
use crate::table;

pub struct Desk<'a> {
    pub session: &'a Session,
    pub edits: &'a mut Edits,
    pub view: &'a View,
    pub colors: &'a Colors,
}

/// The name that a test and a screen reader find a widget by.
pub fn name(ctx: &egui::Context, id: Id, name: &str) {
    ctx.accesskit_node_builder(id, |node| node.set_label(name.to_owned()));
}

pub fn field_id(key: &str) -> Id {
    Id::unique(("field", key))
}

impl Desk<'_> {
    fn action(&self, commands: Vec<Command>) -> Action {
        match commands.iter().any(model::composed) {
            true => Action::Replace {
                commands,
                of: self.view.snapshot.revision,
            },
            false => Action::Change(commands),
        }
    }

    /// For a button. A refusal is shown at the foot of the window.
    pub fn change(&self, commands: Vec<Command>) {
        let base = self.view.snapshot.revision;
        let action = self.action(commands);
        self.session.send(action, base, Subject::Window);
    }

    /// For something that was chosen in the place of the field `key`.
    fn put(&mut self, key: &str, text: String, commands: Commands) {
        let edit = Edit {
            key: key.to_owned(),
            text,
            base: self.view.snapshot.revision,
            changed: true,
        };
        self.enter(edit, commands);
    }

    fn enter(&mut self, edit: Edit, commands: Commands) {
        match commands {
            Err(reason) => self.edits.refuse(edit, reason),
            Ok(commands) => {
                self.edits.sent(&edit);
                let base = edit.base;
                let action = self.action(commands);
                self.session.send(action, base, Subject::Field(edit));
            }
        }
    }

    /// A field that shows `shown` until it is typed into. Enter or leaving it sends what `read`
    /// makes of the text, Escape forgets it.
    pub fn edit(
        &mut self,
        ui: &mut Ui,
        key: &str,
        label: &str,
        shown: &str,
        wide: f32,
        read: impl FnOnce(&str) -> Commands,
    ) -> Response {
        let id = field_id(key);
        let mut text = self.edits.text(key).unwrap_or(shown).to_owned();
        let refused = self
            .edits
            .refused(key)
            .map(|refused| refused.reason.clone());
        let mut edit = TextEdit::singleline(&mut text).id(id).desired_width(wide);
        if refused.is_some() {
            edit = edit.text_color(self.colors.critical);
        }
        let mut response = ui.add(edit);
        name(ui.ctx(), response.id, label);
        if let Some(reason) = &refused {
            let outline = Stroke::new(1.5, self.colors.critical);
            let rect = response.rect.expand(1.0);
            let inside = egui::StrokeKind::Inside;
            ui.painter().rect_stroke(rect, 2.0, outline, inside);
            response = response.on_hover_text(reason);
        }
        if response.has_focus() && self.edits.current(key).is_none() {
            let before = self.edits.text(key).unwrap_or(shown).to_owned();
            let base = self.view.snapshot.revision;
            self.edits.begin(key, before, base);
        }
        if response.changed() {
            self.edits.typed(text);
        }
        if response.lost_focus() {
            if ui.input(|input| input.key_pressed(Key::Escape)) {
                self.edits.cancel(key);
            } else if let Some(edit) = self.edits.finish(key) {
                match edit.text == shown {
                    true => self.edits.cancel(key),
                    false => {
                        let commands = read(&edit.text);
                        self.enter(edit, commands);
                    }
                }
            }
        }
        response
    }

    /// Why the text in a field was not taken.
    pub fn reason(&self, ui: &mut Ui, key: &str) {
        if let Some(refused) = self.edits.refused(key) {
            let text = format!("⚠ {}", refused.reason);
            ui.label(RichText::new(text).color(self.colors.critical));
        }
    }

    /// A line with a name, a field and, below, the reason why it was not taken.
    pub fn line(
        &mut self,
        ui: &mut Ui,
        key: &str,
        label: &str,
        shown: &str,
        read: impl FnOnce(&str) -> Commands,
    ) {
        ui.horizontal(|ui| {
            caption(ui, self.colors, label);
            let wide = ui.available_width().min(220.0);
            self.edit(ui, key, &format!("{label} {key}"), shown, wide, read);
        });
        self.reason(ui, key);
    }

    /// A choice among a few words.
    pub fn choice(
        &mut self,
        ui: &mut Ui,
        key: &str,
        label: &str,
        now: &str,
        options: &[String],
        read: impl FnOnce(usize) -> Commands,
    ) {
        let mut chosen = None;
        ui.horizontal(|ui| {
            caption(ui, self.colors, label);
            let shown = self.edits.text(key).unwrap_or(now).to_owned();
            let combo = egui::ComboBox::from_id_salt(("choice", key));
            let combo = combo.selected_text(shown).width(200.0).height(400.0);
            let response = combo.show_ui(ui, |ui| {
                for (index, option) in options.iter().enumerate() {
                    if ui.selectable_label(option == now, option).clicked() {
                        chosen = Some(index);
                    }
                }
            });
            name(ui.ctx(), response.response.id, &format!("{label} {key}"));
        });
        if let Some(index) = chosen {
            let commands = read(index);
            self.put(key, options[index].clone(), commands);
        }
        self.reason(ui, key);
    }

    /// The fields of a correction, a shape or a part of a background.
    pub fn form(
        &mut self,
        ui: &mut Ui,
        key: &str,
        spec: &Value,
        phases: &[String],
        read: impl Fn(Value) -> Commands,
    ) {
        for leaf in forms::leaves(spec) {
            let last = leaf.pointer.rsplit('/').next().unwrap_or_default();
            let field = format!("{key}{}", leaf.pointer);
            // The kind stands above, and a file is not typed.
            let own = |name: &str| leaf.pointer.contains(name);
            if leaf.value.is_null() && forms::PARTS.contains(&&*leaf.pointer) {
                continue;
            }
            let shape = leaf.pointer == "/energy_dispersive/absorption/shape";
            if last == "name" || shape || own("/resolution_file/text") || own("/measured/") {
                continue;
            }
            let kind = forms::kind(spec).replace('_', " ");
            let label = leaf.label.strip_prefix(&kind).unwrap_or(&leaf.label).trim();
            // The choice above says of which kind the part is.
            let part = forms::PARTS
                .iter()
                .any(|part| leaf.pointer.starts_with(part));
            let short = last.replace('_', " ");
            let label = match label {
                _ if part => &short,
                "" => &kind,
                "line" => "line, from 0",
                label => label,
            };
            let with = |value: Value| read(forms::with(spec, &leaf.pointer, value));
            let words = forms::choices(last);
            if last == "phase" {
                let index = leaf.value.as_u64().unwrap_or_default() as usize;
                let now = phases.get(index).cloned().unwrap_or_default();
                self.choice(ui, &field, label, &now, phases, |index| with(index.into()));
            } else if !words.is_empty() {
                let words: Vec<String> = words.iter().map(|w| w.replace('_', " ")).collect();
                let now = forms::show(&leaf.value).replace('_', " ");
                self.choice(ui, &field, label, &now, &words, |index| {
                    with(words[index].replace(' ', "_").into())
                });
            } else {
                let shown = forms::show(&leaf.value);
                self.line(ui, &field, label, &shown, |text| {
                    with(forms::read(text, &leaf.value)?)
                });
            }
        }
    }

    /// The whole of it as JSON, for what fields cannot add or remove.
    pub fn json(&mut self, ui: &mut Ui, key: &str, spec: &Value, read: impl Fn(Value) -> Commands) {
        let open = Id::unique(("json", key));
        let mut shown = ui.data(|data| data.get_temp::<bool>(open).unwrap_or_default());
        if ui.toggle_value(&mut shown, "as text").changed() {
            ui.data_mut(|data| data.insert_temp(open, shown));
        }
        if shown {
            let key = format!("{key} as text");
            let wide = ui.available_width();
            let text = spec.to_string();
            self.edit(ui, &key, &key, &text, wide, |text| {
                read(serde_json::from_str(text).map_err(|error| error.to_string())?)
            });
            self.reason(ui, &key);
        }
    }
}

const CAPTION: f32 = 130.0;

pub fn caption(ui: &mut Ui, colors: &Colors, text: &str) {
    let size = egui::vec2(CAPTION, ui.spacing().interact_size.y);
    let layout = egui::Layout::left_to_right(egui::Align::Center);
    ui.allocate_ui_with_layout(size, layout, |ui| {
        ui.set_min_width(CAPTION);
        ui.add(egui::Label::new(RichText::new(text).color(colors.muted)).truncate());
    });
}

/// A line with a name and something that cannot be changed.
pub fn fact(ui: &mut Ui, colors: &Colors, label: &str, value: &str) {
    ui.horizontal(|ui| {
        caption(ui, colors, label);
        ui.label(value);
    });
}

pub fn heading(ui: &mut Ui, text: &str) {
    ui.add_space(6.0);
    ui.label(RichText::new(text).strong());
}

/// A name in the room that there is, without its middle if that is too little; the whole then
/// shows under the pointer.
pub fn long_name(ui: &mut Ui, whole: &str, sense: egui::Sense) -> Response {
    let font = egui::TextStyle::Body.resolve(ui.style());
    let room = ui.available_width();
    let fits = |text: &str| {
        let line = (ui.painter()).layout_no_wrap(text.into(), font.clone(), Color32::PLACEHOLDER);
        line.size().x <= room
    };
    let shown = table::shortened(whole, fits);
    let response = ui.add(egui::Label::new(shown.as_ref()).truncate().sense(sense));
    response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Label, true, whole));
    match shown == whole {
        true => response,
        false => response.on_hover_text(whole),
    }
}

pub fn colored(text: impl Into<String>, color: Color32) -> RichText {
    RichText::new(text).color(color)
}
