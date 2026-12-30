//! What needs a crystal and no project.

use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, TryRecvError, channel};

use crate::crystal::{
    DomainLaws, FindTwins, Given, Orientations, Reduce, Reduced, TwinLaws, domain_laws, find_twins,
    input,
};
use crate::io::CrystalFile;
use crate::mcp::crystal;
use egui::{ComboBox, RichText, ScrollArea, TextEdit, Ui};

use super::desk::{Desk, caption, colored, name};
use super::{Purpose, Request};
use crate::gui::cells::{parse_optional, parse_value, parse_whole};
use crate::gui::plot::Colors;
use crate::gui::session::Export;

/// An answer that is worked out beside the window.
pub(super) struct Answer<T> {
    asking: Option<Receiver<Result<T, String>>>,
    found: Option<Result<T, String>>,
}

impl<T> Default for Answer<T> {
    fn default() -> Self {
        Self {
            asking: None,
            found: None,
        }
    }
}

impl<T: Send + 'static> Answer<T> {
    pub(super) fn ask(
        &mut self,
        ctx: &egui::Context,
        work: impl FnOnce() -> Result<T, String> + Send + 'static,
    ) {
        let (sender, receiver) = channel();
        self.asking = Some(receiver);
        self.found = None;
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let _ = sender.send(work());
            ctx.request_repaint();
        });
    }

    pub(super) fn waits(&self) -> bool {
        self.asking.is_some()
    }

    pub(super) fn get(&self) -> Option<&T> {
        self.found.as_ref()?.as_ref().ok()
    }

    fn take(&mut self) {
        let Some(asking) = &self.asking else { return };
        self.found = match asking.try_recv() {
            Err(TryRecvError::Empty) => return,
            Ok(found) => Some(found),
            Err(TryRecvError::Disconnected) => Some(Err("the calculation broke off".into())),
        };
        self.asking = None;
    }

    /// The answer; if there is none, the window says why.
    pub(super) fn ready(&mut self, ui: &mut Ui, colors: &Colors) -> Option<&T> {
        self.take();
        if self.asking.is_some() {
            ui.spinner();
        }
        match self.found.as_ref()? {
            Ok(found) => Some(found),
            Err(reason) => {
                ui.label(colored(reason, colors.critical));
                None
            }
        }
    }

    pub(super) fn show(
        &mut self,
        ui: &mut Ui,
        colors: &Colors,
        id: &str,
        text: impl Fn(&T) -> String,
    ) {
        if let Some(found) = self.ready(ui, colors) {
            let scroll = ScrollArea::both().id_salt(id).auto_shrink(false);
            scroll.show(ui, |ui| {
                let text = RichText::new(text(found)).monospace();
                ui.add(egui::Label::new(text).selectable(true).extend());
            });
        }
    }
}

pub(super) fn field(
    ui: &mut Ui,
    desk: &Desk<'_>,
    (label, hint, of): (&str, &str, &str),
    text: &mut String,
) {
    ui.horizontal(|ui| {
        caption(ui, desk.colors, label);
        let field = TextEdit::singleline(text).hint_text(hint);
        let response = ui.add(field.desired_width(210.0));
        name(ui.ctx(), response.id, &format!("{label} of {of}"));
    });
}

const FORMATS: [&str; 11] = [
    "columns", "fullprof", "hklf3", "hklf4", "hklf5", "sxd", "denzo", "sca", "cif", "coll5", "d3",
];

pub struct Reduction {
    pub file: Option<PathBuf>,
    /// One of [`FORMATS`]; none for `layout`.
    format: Option<&'static str>,
    layout: String,
    lines: String,
    skip: String,
    indices: String,
    amplitudes: bool,
    cell: String,
    group: String,
    transform: String,
    waves: String,
    orders: String,
    twins: String,
    overlap: String,
    domain_group: String,
    reject: String,
    friedel_apart: bool,
    average_arms: bool,
    answer: Answer<Reduced>,
}

impl Default for Reduction {
    fn default() -> Self {
        Self {
            file: None,
            format: Some("hklf4"),
            layout: "(3i4,2f8.2)".into(),
            lines: "1".into(),
            skip: "0".into(),
            indices: "3".into(),
            amplitudes: false,
            cell: String::new(),
            group: String::new(),
            transform: String::new(),
            waves: String::new(),
            orders: String::new(),
            twins: String::new(),
            overlap: String::new(),
            domain_group: String::new(),
            reject: String::new(),
            friedel_apart: false,
            average_arms: false,
            answer: Answer::default(),
        }
    }
}

pub(super) fn given(text: &str) -> Option<&str> {
    let text = text.trim();
    (!text.is_empty()).then_some(text)
}

/// One in each line.
pub(super) fn each<T>(
    text: &str,
    read: impl Fn(&str) -> Result<T, String>,
) -> Result<Vec<T>, String> {
    text.lines().filter_map(given).map(read).collect()
}

impl Reduction {
    fn has_free_form(&self) -> bool {
        matches!(self.format, None | Some("columns"))
    }

    /// The file that was chosen, and how it is read.
    pub(super) fn file(&self) -> Result<(PathBuf, CrystalFile), String> {
        let path = (self.file.clone()).ok_or("Single-crystal data: choose the file first")?;
        let mut file = CrystalFile::new(self.format.unwrap_or(self.layout.trim()));
        if self.format.is_none() {
            file.lines = parse_whole(&self.lines)?;
            file.skip = parse_whole(&self.skip)?;
        }
        if self.has_free_form() {
            file.indices = parse_whole(&self.indices)?;
        }
        file.amplitudes = self.amplitudes;
        Ok((path, file))
    }

    fn read(&self) -> Result<(PathBuf, CrystalFile, Reduce), String> {
        let (path, file) = self.file()?;
        let group = given(&self.group).map(str::to_owned);
        let how = Reduce {
            cell: given(&self.cell).map(input::cell).transpose()?,
            friedel_apart: self.friedel_apart && group.is_some(),
            average_arms: self.average_arms && group.is_some(),
            group,
            transform: given(&self.transform).map(input::matrix).transpose()?,
            waves: each(&self.waves, input::vector)?,
            orders: each(&self.orders, input::orders)?,
            twins: each(&self.twins, input::matrix)?,
            overlap: parse_optional(&self.overlap)?,
            domain_group: given(&self.domain_group).map(str::to_owned),
            reject: parse_optional(&self.reject)?,
            ..Reduce::default()
        };
        Ok((path, file, how))
    }

    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let about = "Merges equivalent reflections of a single crystal and tells the Laue class \
                     and the space groups that the absences allow.";
        ui.label(colored(about, desk.colors.muted));
        ui.horizontal(|ui| {
            if ui.button("Choose the intensities…").clicked() {
                requests.push(Request::Files(Purpose::CrystalData));
            }
            let file = self.file.as_deref().and_then(Path::file_name);
            ui.label(file.map_or("none yet".into(), |own| own.to_string_lossy()));
        });
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "format");
            let combo = ComboBox::from_id_salt("format of the crystal data").width(90.0);
            let combo = combo.selected_text(self.format.unwrap_or("Fortran"));
            let combo = combo.show_ui(ui, |ui| {
                for own in FORMATS {
                    ui.selectable_value(&mut self.format, Some(own), own);
                }
                ui.selectable_value(&mut self.format, None, "Fortran");
            });
            name(ui.ctx(), combo.response.id, "format of the crystal data");
            ui.checkbox(&mut self.amplitudes, "F, not F²");
        });
        let of = "the crystal data";
        if self.format.is_none() {
            for (label, hint, text) in [
                ("layout", "(6x,3f7.3,2f10.2)", &mut self.layout),
                ("lines of each", "1", &mut self.lines),
                ("lines before", "0", &mut self.skip),
            ] {
                field(ui, desk, (label, hint, of), text);
            }
        }
        if self.has_free_form() {
            let hint = "4 for h k l m of satellites";
            field(ui, desk, ("indices", hint, of), &mut self.indices);
        }
        for (label, hint, text) in [
            ("cell", "a b c α β γ", &mut self.cell),
            (
                "group",
                "found if left out; or Pn'ma', Pnma(0,0,γ)ss0",
                &mut self.group,
            ),
            ("new axes", "0 1 0; 1 0 0; 0 0 -1", &mut self.transform),
            (
                "twins within",
                "degrees; by indices if left out",
                &mut self.overlap,
            ),
            (
                "absences by",
                "group of the domains",
                &mut self.domain_group,
            ),
            ("leave out beyond", "σ from the mean", &mut self.reject),
        ] {
            field(ui, desk, (label, hint, of), text);
        }
        for (label, hint, text) in [
            ("waves", "0 0 0.31, one in a line", &mut self.waves),
            (
                "orders",
                "of satellites, 1 or 1 0 in a line",
                &mut self.orders,
            ),
            ("twins", "matrices of domain 2, 3, …", &mut self.twins),
        ] {
            ui.horizontal(|ui| {
                caption(ui, desk.colors, label);
                let field = TextEdit::multiline(text).hint_text(hint).desired_rows(1);
                let response = ui.add(field.desired_width(210.0));
                name(ui.ctx(), response.id, &format!("{label} of {of}"));
            });
        }
        ui.add_enabled_ui(given(&self.group).is_some(), |ui| {
            ui.checkbox(&mut self.friedel_apart, "keep Friedel mates apart")
                .on_disabled_hover_text("Name the group first");
            ui.checkbox(&mut self.average_arms, "merge equivalent arms of a wave")
                .on_disabled_hover_text("Name the group first");
        });
        ui.horizontal(|ui| {
            if ui.button("Merge").clicked() {
                match self.read() {
                    Ok((path, file, how)) => {
                        (self.answer).ask(ui.ctx(), move || crystal::reduction(&path, &file, &how))
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            if let Some(Ok(found)) = &self.answer.found
                && ui.button("Write the merged list…").clicked()
            {
                requests.push(match found.list_text() {
                    Ok(text) => Request::Files(Purpose::Export(Export::CrystalList(text))),
                    Err(reason) => Request::Refuse(reason.to_string()),
                });
            }
            if let Some(Ok(found)) = &self.answer.found
                && ui.button("Write as a powder…").clicked()
            {
                requests.push(match found.powder_text() {
                    Ok(text) => Request::Files(Purpose::Export(Export::PowderList(text))),
                    Err(reason) => Request::Refuse(reason.to_string()),
                });
            }
        });
        (self.answer).show(ui, desk.colors, "merged crystal data", Reduced::text);
    }
}

pub struct Twins {
    cell: String,
    group: String,
    tolerance: String,
    index: String,
    answer: Answer<TwinLaws>,
    by_domains: bool,
    given: Given,
    domains: String,
    domain_axes: String,
    domain_cell: String,
    of_domains: Answer<DomainLaws>,
}

impl Default for Twins {
    fn default() -> Self {
        Self {
            cell: String::new(),
            group: String::new(),
            tolerance: "0.03".into(),
            index: "5".into(),
            answer: Answer::default(),
            by_domains: false,
            given: Given::Ub,
            domains: String::new(),
            domain_axes: String::new(),
            domain_cell: String::new(),
            of_domains: Answer::default(),
        }
    }
}

impl Twins {
    fn read(&self) -> Result<FindTwins, String> {
        Ok(FindTwins {
            cell: input::cell(&self.cell)?,
            group: self.group.trim().to_owned(),
            tolerance: parse_value(&self.tolerance)?,
            largest_index: (parse_whole(&self.index)?.try_into()).unwrap_or(u32::MAX),
        })
    }

    pub fn show(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        let about = "Rotations that bring the lattice of a crystal, or a part of it, nearly onto \
                     itself. The matrix goes to the twins of a list of intensities.";
        ui.label(colored(about, desk.colors.muted));
        ui.horizontal(|ui| {
            ui.selectable_value(&mut self.by_domains, false, "By the cell");
            ui.selectable_value(&mut self.by_domains, true, "By the domains found");
        });
        if self.by_domains {
            return self.show_domains(ui, desk, requests);
        }
        for (label, hint, text) in [
            ("cell", "a b c α β γ", &mut self.cell),
            ("group", "P 21/c", &mut self.group),
            ("largest misfit", "0.03", &mut self.tolerance),
            ("largest index", "5", &mut self.index),
        ] {
            field(ui, desk, (label, hint, "the twin"), text);
        }
        if ui.button("Look for laws").clicked() {
            match self.read() {
                Ok(asked) => (self.answer).ask(ui.ctx(), move || {
                    find_twins(&asked).map_err(|error| error.to_string())
                }),
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        (self.answer).show(ui, desk.colors, "twin laws", TwinLaws::text);
    }

    fn show_domains(&mut self, ui: &mut Ui, desk: &Desk<'_>, requests: &mut Vec<Request>) {
        const KINDS: [(Given, &str, &str); 3] = [
            (
                Given::Ub,
                "UB matrices",
                "UB, row by row; the next in a new line",
            ),
            (
                Given::Supercell,
                "cells in a smaller one",
                "a; b; c in the smaller cell; the next in a new line",
            ),
            (
                Given::Axes,
                "directions of a, b, c",
                "a; b; c in one frame; the next in a new line",
            ),
        ];
        let own = KINDS.iter().find(|own| own.0 == self.given);
        let (_, kind, hint) = own.unwrap_or(&KINDS[0]);
        let combo = ComboBox::from_id_salt("what the domains are given by").selected_text(*kind);
        let combo = combo.show_ui(ui, |ui| {
            for (own, label, _) in KINDS {
                ui.selectable_value(&mut self.given, own, label);
            }
        });
        name(ui.ctx(), combo.response.id, "what the domains are given by");
        let field_of = TextEdit::multiline(&mut self.domains).hint_text(*hint);
        let response = ui.add(field_of.desired_rows(2).desired_width(f32::INFINITY));
        name(ui.ctx(), response.id, "matrices of the domains");
        if self.given != Given::Ub {
            let label = ("cell", "a b c α β γ", "the domains");
            field(ui, desk, label, &mut self.domain_cell);
        }
        let label = ("onto the axes", "1 0 0; 0 1 0; 0 0 1", "the domains");
        field(ui, desk, label, &mut self.domain_axes);
        if ui.button("Laws of the domains").clicked() {
            let read = || -> Result<Orientations, String> {
                let cell = given(&self.domain_cell).filter(|_| self.given != Given::Ub);
                Ok(Orientations {
                    given: self.given,
                    domains: each(&self.domains, input::matrix)?,
                    cell: cell.map(input::cell).transpose()?,
                    transform: given(&self.domain_axes).map(input::matrix).transpose()?,
                })
            };
            match read() {
                Ok(asked) => (self.of_domains).ask(ui.ctx(), move || {
                    domain_laws(&asked).map_err(|error| error.to_string())
                }),
                Err(reason) => requests.push(Request::Refuse(reason)),
            }
        }
        (self.of_domains).show(ui, desk.colors, "laws of the domains", DomainLaws::text);
    }
}
