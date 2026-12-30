//! What the layers of a phase with faults give apart from its pattern: an order drawn at random, the
//! intensity along a rod, a plane of reciprocal space as a picture, and the structure of one stack.

use std::sync::Arc;

use crate::engine::{Phase, StackOrder};
use crate::mcp::layers::{self, Along, Draw, Image, Net, Of, Order, Picture, Rod};
use crate::project::Opening;
use egui::{ColorImage, TextureHandle, TextureOptions, Ui, vec2};
use rsplot::{CurveSpec, Plot1D, YAxis};

use super::crystal::Answer;
use super::desk::{Desk, caption, colored, heading, name};
use super::{Purpose, Request};
use crate::gui::cells::parse_value;
use crate::gui::plot;
use crate::gui::session::Export;

/// Tallest a picture is shown (px).
const TALLEST: f32 = 420.0;

pub struct Stacking {
    of: Option<(Opening, String)>,
    order: [String; 3],
    cycle: [String; 1],
    rod: [String; 2],
    plane: Net,
    image: [String; 4],
    drawn: Option<Result<Order, String>>,
    along: Answer<Arc<Along>>,
    picture: Answer<Arc<Picture>>,
    plot: Plot1D,
    curve: Option<(Arc<Along>, bool)>,
    texture: Option<(Arc<Picture>, TextureHandle)>,
}

fn row(
    ui: &mut Ui,
    desk: &Desk<'_>,
    title: &str,
    fields: &mut [String],
    words: &[(&str, &str, &str)],
) {
    ui.horizontal(|ui| {
        caption(ui, desk.colors, title);
        for (text, (hint, wide, about)) in fields.iter_mut().zip(words) {
            let wide = wide.parse().unwrap_or(60.0);
            let field = egui::TextEdit::singleline(text).hint_text(*hint);
            let field = ui.add(field.desired_width(wide));
            name(ui.ctx(), field.id, about);
            field.on_hover_text(*about);
        }
    });
}

fn given(text: &str) -> Result<Option<f64>, String> {
    match text.trim() {
        "" => Ok(None),
        text => parse_value(text).map(Some),
    }
}

fn whole<T: std::str::FromStr>(text: &str, what: &str) -> Result<Option<T>, String> {
    match text.trim() {
        "" => Ok(None),
        text => match text.parse() {
            Ok(own) => Ok(Some(own)),
            Err(_) => Err(format!("{what} is a whole number")),
        },
    }
}

impl Stacking {
    pub fn new(render: &egui_wgpu::RenderState) -> Self {
        Self {
            of: None,
            order: Default::default(),
            cycle: Default::default(),
            rod: Default::default(),
            plane: Net::default(),
            image: Default::default(),
            drawn: None,
            along: Answer::default(),
            picture: Answer::default(),
            plot: plot::new_plot(render, 10),
            curve: None,
            texture: None,
        }
    }

    fn draw(&self) -> Result<Draw, String> {
        let [layers, seed, hold] = &self.order;
        let hold = hold.split(';').map(str::trim);
        Ok(Draw {
            layers: whole(layers, "the number of layers")?,
            seed: whole(seed, "the seed")?,
            hold: hold.filter(|own| !own.is_empty()).map(Into::into).collect(),
        })
    }

    fn rod(&self) -> Result<Rod, String> {
        let [hk, ends] = &self.rod;
        let form = "h and k are two whole numbers such as 1 0";
        let hk = hk.split_whitespace().map(str::parse);
        let hk = hk.collect::<Result<Vec<i32>, _>>().map_err(|_| form)?;
        let [from, to] = match ends.trim() {
            "" => [0.0, 5.0],
            text => crate::gui::model::pair_of(text, "0 to 5")?.ok_or("l goes from 0 to 5")?,
        };
        Ok(Rod {
            hk: hk.try_into().map_err(|_| form)?,
            from,
            to,
            step: None,
            layers: None,
        })
    }

    fn image(&self) -> Result<Image, String> {
        let [to, width, brightness, decades] = &self.image;
        Ok(Image {
            net: self.plane,
            to: given(to)?,
            width: given(width)?,
            brightness: given(brightness)?,
            decades: given(decades)?,
            ..Image::default()
        })
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        desk: &Desk<'_>,
        pattern: &str,
        phase: &Phase,
        requests: &mut Vec<Request>,
    ) {
        let of = (desk.view.project(), phase.name.clone());
        if self.of.as_ref() != Some(&of) {
            self.of = Some(of);
            (self.drawn, self.curve, self.texture) = (None, None, None);
            (self.along, self.picture) = (Answer::default(), Answer::default());
        }
        let of = Of {
            phase: Some(phase.name.clone()),
            pattern: Some(pattern.to_owned()),
        };
        self.order(ui, desk, &of);
        self.structure(ui, desk, &of, requests);
        self.along(ui, desk, &of, requests);
        self.plane(ui, desk, &of, requests);
    }

    fn order(&mut self, ui: &mut Ui, desk: &Desk<'_>, of: &Of) {
        heading(ui, "An order of the layers");
        let words = [
            ("60", "50", "number of layers to draw"),
            ("1", "40", "seed: another gives another order"),
            (
                "11-20: A C",
                "170",
                "pieces held: layers 11 to 20 are A, C, A, C, …; more go after a ;",
            ),
        ];
        row(ui, desk, "layers, seed, held", &mut self.order, &words);
        ui.horizontal(|ui| {
            if ui.button("Draw an order").clicked() {
                let asked = self.draw();
                self.drawn =
                    Some(asked.and_then(|asked| layers::draw(&desk.view.snapshot, of, &asked)));
            }
            if let Some(Ok(own)) = &self.drawn {
                let give = ui.button("Give the phase this order");
                let give = give.on_hover_text("In place of the number of layers of a stack");
                if give.clicked() {
                    desk.change(vec![own.command()]);
                }
            }
        });
        match &self.drawn {
            Some(Ok(own)) => {
                ui.label(own.layers.join(" "));
                old(ui, desk, own.revision);
            }
            Some(Err(reason)) => {
                ui.label(colored(reason, desk.colors.critical));
            }
            None => {}
        }
    }

    fn asked(&self) -> Result<StackOrder, String> {
        let [cycle] = &self.cycle;
        let form = |_| "transitions that repeat are numbers such as 1 2";
        let numbers = cycle.split([' ', ',']).filter(|own| !own.is_empty());
        let numbers: Vec<usize> =
            (numbers.map(str::parse).collect::<Result<_, _>>()).map_err(form)?;
        Ok(match &self.drawn {
            _ if !numbers.is_empty() => StackOrder::Repeated(numbers),
            Some(Ok(own)) => StackOrder::Once(own.transitions.clone()),
            _ => StackOrder::OfThePhase,
        })
    }

    fn structure(&mut self, ui: &mut Ui, desk: &Desk<'_>, of: &Of, requests: &mut Vec<Request>) {
        let words = [("1 2", "100", "transitions that repeat, by number from 1")];
        row(ui, desk, "repeating", &mut self.cycle, &words);
        let write = ui.button("Write the structure…").on_hover_text(
            "The atoms of one stack without symmetry: of the transitions that repeat, else in the \
             order drawn above, else in that of the phase",
        );
        if write.clicked() {
            requests.push(match self.asked() {
                Ok(order) => {
                    let of = of.clone();
                    Request::Files(Purpose::Export(Export::Stack { of, order }))
                }
                Err(reason) => Request::Refuse(reason),
            });
        }
    }

    fn along(&mut self, ui: &mut Ui, desk: &Desk<'_>, of: &Of, requests: &mut Vec<Request>) {
        heading(ui, "Intensity along a rod");
        let words = [
            ("1 0", "50", "h and k of the rod"),
            ("0 to 5", "80", "ends of l"),
        ];
        row(ui, desk, "h k, l", &mut self.rod, &words);
        ui.horizontal(|ui| {
            if ui.button("Calculate the rod").clicked() {
                match self.rod() {
                    Ok(asked) => {
                        let (of, snapshot) = (of.clone(), desk.view.snapshot.clone());
                        (self.along).ask(ui.ctx(), move || {
                            layers::rod(&snapshot, &of, &asked).map(Arc::new)
                        });
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            if let Some(found) = self.along.get()
                && ui.button("Write the rod…").clicked()
            {
                let export = Export::Rod(Arc::clone(found));
                requests.push(Request::Files(Purpose::Export(export)));
            }
        });
        let Some(found) = self.along.ready(ui, desk.colors).cloned() else {
            return;
        };
        ui.label(colored(found.title(), desk.colors.muted));
        old(ui, desk, found.revision);
        let dark = ui.visuals().dark_mode;
        let same = |(own, was): &(Arc<Along>, bool)| Arc::ptr_eq(own, &found) && *was == dark;
        if !self.curve.as_ref().is_some_and(same) {
            plot::paint(&mut self.plot, desk.colors);
            self.plot.clear();
            let line = CurveSpec::new(&found.l, &found.intensity, desk.colors.calculated);
            self.plot.add_curve_spec(line);
            if let [first, .., last] = found.l[..] {
                self.plot.set_graph_x_limits(first, last);
            }
            let top = found.intensity.iter().fold(0.0, |a: f64, b| a.max(*b));
            let top = if top > 0.0 { 1.05 * top } else { 1.0 };
            self.plot.set_graph_y_limits(0.0, top, YAxis::Left);
            self.plot.set_graph_x_label("l");
            self.plot.set_graph_y_label("|F|² per layer", YAxis::Left);
            self.curve = Some((found, dark));
        }
        let size = vec2(ui.available_width(), 200.0);
        let (rect, _) = ui.allocate_exact_size(size, egui::Sense::hover());
        let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rect));
        plot::fit_margins(&mut self.plot, size, plot::LEFT, 40.0);
        self.plot.show(&mut inner);
    }

    fn plane(&mut self, ui: &mut Ui, desk: &Desk<'_>, of: &Of, requests: &mut Vec<Request>) {
        heading(ui, "Electron diffraction");
        ui.horizontal(|ui| {
            caption(ui, desk.colors, "plane");
            for net in Net::ALL {
                ui.selectable_value(&mut self.plane, net, net.word());
            }
        });
        let words = [
            ("5", "40", "largest l of the picture"),
            ("0.01", "50", "FWHM of a spot, 1/Å"),
            ("1", "50", "brightness"),
            (
                "4",
                "40",
                "decades from black to white, 0 for a linear scale",
            ),
        ];
        let title = "of the picture";
        row(ui, desk, title, &mut self.image, &words);
        ui.horizontal(|ui| {
            if ui.button("Calculate the picture").clicked() {
                match self.image() {
                    Ok(asked) => {
                        let (of, snapshot) = (of.clone(), desk.view.snapshot.clone());
                        (self.picture).ask(ui.ctx(), move || {
                            layers::image(&snapshot, &of, &asked).map(Arc::new)
                        });
                    }
                    Err(reason) => requests.push(Request::Refuse(reason)),
                }
            }
            if let Some(found) = self.picture.get()
                && ui.button("Write the picture…").clicked()
            {
                let export = Export::Layers(Arc::clone(found));
                requests.push(Request::Files(Purpose::Export(export)));
            }
        });
        let Some(found) = self.picture.ready(ui, desk.colors).cloned() else {
            return;
        };
        let about = "One scattering and a flat Ewald sphere: the places and shapes of spots and \
                     streaks count, not their strengths";
        ui.label(colored(found.title(), desk.colors.muted))
            .on_hover_text(about);
        old(ui, desk, found.revision);
        let same = |(own, _): &(Arc<Picture>, _)| Arc::ptr_eq(own, &found);
        if !self.texture.as_ref().is_some_and(same) {
            let grey: Vec<u8> = found
                .grey()
                .map(|own| (255.0 * own).round() as u8)
                .collect();
            let image = ColorImage::from_gray([found.size; 2], &grey);
            let options = TextureOptions::LINEAR;
            let texture = ui.ctx().load_texture("plane of layers", image, options);
            self.texture = Some((found, texture));
        }
        if let Some((_, texture)) = &self.texture {
            let edge = ui.available_width().min(TALLEST);
            let shown = ui.image((texture.id(), vec2(edge, edge)));
            name(ui.ctx(), shown.id, "plane of reciprocal space");
        }
    }
}

fn old(ui: &mut Ui, desk: &Desk<'_>, of: u64) {
    if of != desk.view.snapshot.revision {
        let text = "⚠ the project has changed since";
        ui.label(colored(text, desk.colors.warning));
    }
}
