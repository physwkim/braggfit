//! What every panel works with: fields that send what was typed.

use crate::engine::Experiment;
use crate::project::Command;
use crate::project::beside::Target;
use crate::project::units::unit;
use egui::{Color32, Id, Key, Response, RichText, Stroke, TextEdit, Ui};
use serde_json::Value;

use crate::gui::corrections;
use crate::gui::edits::{Edit, Edits};
use crate::gui::forms;
use crate::gui::model::{self, Commands};
use crate::gui::notation::{Notation, Shown};
use crate::gui::plot::Colors;
use crate::gui::session::{Action, Session, Subject, View};
use crate::gui::table;
use crate::gui::words::{self, Language};

pub struct Desk<'a> {
    pub session: &'a Session,
    pub edits: &'a mut Edits,
    pub view: &'a View,
    pub colors: &'a Colors,
    pub notation: Notation,
    pub language: Language,
    /// The parameter that was found, and whether it still has to come into sight.
    pub found: Option<(&'a str, bool)>,
}

/// The name that a test and a screen reader find a widget by.
pub fn name(ctx: &egui::Context, id: Id, name: &str) {
    ctx.accesskit_node_builder(id, |node| node.set_label(name.to_owned()));
}

pub fn field_id(key: &str) -> Id {
    Id::unique(("field", key))
}

impl Desk<'_> {
    /// A parameter of the present model as it is shown.
    pub fn shown(&self, name: &str) -> Shown {
        self.notation.of(&self.view.snapshot.experiment, name)
    }

    /// The parameter that an AI points at, and its words.
    pub fn pointed(&self) -> Option<(&str, &str)> {
        let pointed = self.view.beside.pointed.as_ref()?;
        match &pointed.target {
            Target::Parameter(name) => Some((name, &pointed.words)),
            Target::Range { .. } => None,
        }
    }

    fn action(&self, commands: Vec<Command>) -> Action {
        match commands.iter().any(model::composed) {
            true => Action::Replace {
                commands,
                of: self.view.now(),
            },
            false => Action::Change(commands),
        }
    }

    /// For a button. A refusal is shown at the foot of the window.
    pub fn change(&self, commands: Vec<Command>) {
        let base = self.view.now();
        let action = self.action(commands);
        self.session.send(action, base, Subject::Window);
    }

    /// For something that was chosen in the place of the field `key`.
    fn put(&mut self, key: &str, text: String, commands: Commands) {
        let edit = Edit {
            key: key.to_owned(),
            text,
            base: self.view.now(),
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
            let base = self.view.now();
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
        self.explained_line(ui, key, [label, ""], shown, read);
    }

    /// [`Self::line`] with more about the name under the pointer.
    fn explained_line(
        &mut self,
        ui: &mut Ui,
        key: &str,
        [label, hint]: [&str; 2],
        shown: &str,
        read: impl FnOnce(&str) -> Commands,
    ) {
        ui.horizontal(|ui| {
            explained(ui, self.colors, label, hint);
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
        self.explained_choice(ui, key, [label, ""], now, options, read);
    }

    fn explained_choice(
        &mut self,
        ui: &mut Ui,
        key: &str,
        [label, hint]: [&str; 2],
        now: &str,
        options: &[String],
        read: impl FnOnce(usize) -> Commands,
    ) {
        let mut chosen = None;
        ui.horizontal(|ui| {
            explained(ui, self.colors, label, hint);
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
        let kind = forms::kind(spec);
        let list = corrections::list(kind);
        let entries = list.and_then(|(place, _)| spec.pointer(place)?.as_array());
        let mut titled = None;
        // The entries come last, or what follows them would seem to belong to the last one.
        let mut leaves = forms::leaves(spec);
        leaves.sort_by_key(|leaf| corrections::entry(&leaf.pointer).is_some());
        for leaf in leaves {
            // An empty one has only the button that adds to it.
            if list.is_some_and(|(place, _)| leaf.pointer == place) {
                continue;
            }
            let entry = corrections::entry(&leaf.pointer);
            if let (Some((index, _)), Some((place, noun)), Some(entries)) = (entry, list, entries)
                && titled != Some(index)
            {
                titled = Some(index);
                let title = match corrections::entry_kind(&entries[index]) {
                    Some(kind) => format!("{noun} {}: {kind}", index + 1),
                    None => format!("{noun} {}", index + 1),
                };
                ui.horizontal(|ui| {
                    ui.label(&title);
                    let remove = ui.button("Remove");
                    name(
                        ui.ctx(),
                        remove.id,
                        &format!("Remove {noun} {} {key}", index + 1),
                    );
                    let left = || model::without(entries, index);
                    if remove.clicked()
                        && let Ok(commands) = read(forms::with(spec, place, left().into()))
                    {
                        self.change(commands);
                    }
                });
            }
            if entry.is_some_and(|(_, place)| place.is_empty()) {
                continue;
            }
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
            // The fields of a shape stand side by side, without a kind before them.
            let shown_kind = match spec.as_object().map_or(0, |fields| fields.len()) {
                1 => kind.replace('_', " "),
                _ => String::new(),
            };
            let label = leaf
                .label
                .strip_prefix(&shown_kind)
                .unwrap_or(&leaf.label)
                .trim();
            // The choice above says of which kind the part is.
            let part = forms::PARTS
                .iter()
                .any(|part| leaf.pointer.starts_with(part));
            let short = last.replace('_', " ");
            let of_peak = forms::of_peak(&leaf.pointer);
            let numbered = of_peak.map(|(peak, what)| format!("{what} {peak}"));
            let label = match label {
                _ if part => &short,
                _ if entry.is_some() => &short,
                label if numbered.is_some() => numbered.as_deref().unwrap_or(label),
                "" => &shown_kind,
                "line" => "line, from 0",
                label => label,
            };
            let named = corrections::field(kind, &leaf.pointer);
            let named = named.map_or([label, ""], |named| [named.title, named.hint]);
            let with = |value: Value| read(forms::with(spec, &leaf.pointer, value));
            let words = forms::choices(last);
            if last == "phase" {
                let index = leaf.value.as_u64().unwrap_or_default() as usize;
                let now = phases.get(index).cloned().unwrap_or_default();
                self.choice(ui, &field, label, &now, phases, |index| with(index.into()));
            } else if leaf.value.is_boolean() {
                let words = ["false", "true"].map(String::from);
                let now = leaf.value.to_string();
                self.explained_choice(ui, &field, named, &now, &words, |index| {
                    with((index == 1).into())
                });
            } else if !words.is_empty() {
                let words: Vec<String> = words.iter().map(|w| w.replace('_', " ")).collect();
                let now = forms::show(&leaf.value).replace('_', " ");
                self.explained_choice(ui, &field, named, &now, &words, |index| {
                    with(words[index].replace(' ', "_").into())
                });
            } else {
                let shown = forms::show_at(&leaf.pointer, &leaf.value);
                self.explained_line(ui, &field, named, &shown, |text| {
                    with(forms::read_at(&leaf.pointer, text, &leaf.value)?)
                });
            }
        }
    }

    /// A button that adds an entry to the list of a correction, of each kind that `examples` have.
    pub fn more(
        &mut self,
        ui: &mut Ui,
        key: &str,
        spec: &Value,
        examples: &[Value],
        read: impl Fn(Value) -> Commands,
    ) {
        let Some((place, noun)) = corrections::list(forms::kind(spec)) else {
            return;
        };
        let Some(now) = spec.pointer(place).and_then(Value::as_array) else {
            return;
        };
        let mut offered: Vec<&Value> = Vec::new();
        for example in examples {
            let entries = example.pointer(place).and_then(Value::as_array);
            for entry in entries.into_iter().flatten() {
                let kind = corrections::entry_kind(entry);
                if offered
                    .iter()
                    .all(|own| corrections::entry_kind(own) != kind)
                {
                    offered.push(entry);
                }
            }
        }
        let title = format!("Add {noun}");
        let mut chosen = None;
        let button = match offered[..] {
            [] => return,
            [only] => {
                let button = ui.button(title);
                chosen = button.clicked().then_some(only);
                button
            }
            _ => {
                let menu = ui.menu_button(title, |ui| {
                    for entry in &offered {
                        let words = corrections::entry_kind(entry).unwrap_or(noun);
                        if ui.button(words).clicked() {
                            chosen = Some(entry);
                        }
                    }
                });
                menu.response
            }
        };
        name(ui.ctx(), button.id, &format!("Add {noun} {key}"));
        if let Some(entry) = chosen
            && let Ok(commands) = read(forms::with(spec, place, model::added(now, entry).into()))
        {
            self.change(commands);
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
    explained(ui, colors, text, "");
}

fn explained(ui: &mut Ui, colors: &Colors, text: &str, hint: &str) {
    let size = egui::vec2(CAPTION, ui.spacing().interact_size.y);
    let layout = egui::Layout::left_to_right(egui::Align::Center);
    ui.allocate_ui_with_layout(size, layout, |ui| {
        ui.set_min_width(CAPTION);
        let label = egui::Label::new(RichText::new(text).color(colors.muted)).truncate();
        let label = ui.add(label);
        if !hint.is_empty() {
            label.on_hover_text(hint);
        }
    });
}

/// A line with a name and something that cannot be changed.
pub fn fact(ui: &mut Ui, colors: &Colors, label: &str, value: &str) {
    ui.horizontal(|ui| {
        caption(ui, colors, label);
        ui.label(value);
    });
}

pub fn heading(ui: &mut Ui, text: &str) -> Response {
    ui.add_space(6.0);
    ui.label(RichText::new(text).strong())
}

/// What stands under the pointer at the name of a parameter: its name in BraggFit, what it is, and the
/// unit it is shown in.
pub fn parameter_text(
    experiment: &Experiment,
    name: &str,
    notation: Notation,
    language: Language,
) -> String {
    let mut text = name.to_owned();
    match (unit(experiment, name), notation.of(experiment, name).unit()) {
        (_, Some(unit)) => text += &format!("  ({unit})"),
        (Some(unit), None) if !unit.is_empty() => text += &format!("  ({unit})"),
        _ => {}
    }
    if let Some(about) = words::parameter(experiment, name) {
        text += &format!("\n{}", about.text(language));
    }
    text
}

/// The name of a parameter in the room that there is, with [`parameter_text`] under the pointer.
pub fn parameter_name(ui: &mut Ui, desk: &Desk<'_>, name: &str, sense: egui::Sense) -> Response {
    let shown = desk.shown(name).name;
    let response = shortened(ui, &shown, sense, |text| text.replace('/', " ▸ ")).0;
    response.on_hover_ui(|ui| {
        let experiment = &desk.view.snapshot.experiment;
        ui.label(parameter_text(
            experiment,
            name,
            desk.notation,
            desk.language,
        ));
    })
}

/// A name in the room that there is, without its middle if that is too little; the whole then
/// shows under the pointer.
pub fn long_name(ui: &mut Ui, whole: &str, sense: egui::Sense) -> Response {
    match shortened(ui, whole, sense, str::to_owned) {
        (response, true) => response,
        (response, false) => response.on_hover_text(whole),
    }
}

/// With whether the whole name is there.
fn shortened(
    ui: &mut Ui,
    whole: &str,
    sense: egui::Sense,
    drawn: impl Fn(&str) -> String,
) -> (Response, bool) {
    let font = egui::TextStyle::Body.resolve(ui.style());
    let room = ui.available_width();
    let fits = |text: &str| {
        let line = (ui.painter()).layout_no_wrap(drawn(text), font.clone(), Color32::PLACEHOLDER);
        line.size().x <= room
    };
    let shown = table::shortened(whole, fits);
    let response = ui.add(egui::Label::new(drawn(&shown)).truncate().sense(sense));
    response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Label, true, whole));
    (response, shown == whole)
}

pub fn colored(text: impl Into<String>, color: Color32) -> RichText {
    RichText::new(text).color(color)
}

/// A part that is brought into view when it is opened, for one that may lie at the lower end.
pub fn fold(ui: &mut Ui, header: egui::CollapsingHeader, add: impl FnOnce(&mut Ui)) {
    let shown = header.show(ui, add);
    let id = shown.header_response.id;
    let state = egui::collapsing_header::CollapsingState::load(ui.ctx(), id);
    let moves = shown.header_response.clicked() || !shown.fully_open();
    if moves && state.is_some_and(|state| state.is_open()) {
        shown.header_response.scroll_to_me(Some(egui::Align::Min));
    }
}
