//! The pattern: curves, reflection marks and the difference, one above the other.

use std::sync::Arc;

use egui::{
    Align2, Color32, FontId, Key, PointerButton, Pos2, Rect, RichText, Sense, Stroke, Ui, pos2,
    vec2,
};
use hrpd_mcp::plot::Plot;
use hrpd_mcp::view::{self, Across, Axis, MarkRow, Places, Ruler, Scattering};
use hrpd_project::Origin;
use hrpd_project::background::Pick;
use hrpd_project::emission::Emission;
use hrpd_project::peaks::Smoothing;
use rsplot::widget::chrome::axis_text;
use rsplot::{
    CurveSpec, ItemHandle, LineStyle, Margins, Plot1D, PlotInteractionMode, PlotResponse, Symbol,
    YAxis,
};

use crate::picture::{self, Observed, Scale};
use crate::session::{Shown, Source};
use crate::table::shortened;

pub struct Colors {
    pub ink: Color32,
    pub muted: Color32,
    pub grid: Color32,
    pub surface: Color32,
    pub observed: Color32,
    /// Points that count nowhere, and the regions they are in.
    pub excluded: Color32,
    pub shade: Color32,
    pub calculated: Color32,
    pub background: Color32,
    pub difference: Color32,
    pub magnetic: Color32,
    /// The calculated curve of another snapshot.
    pub other: Color32,
    pub good: Color32,
    pub notice: Color32,
    pub warning: Color32,
    pub critical: Color32,
}

pub fn colors(dark: bool) -> Colors {
    let hex = |rgb: u32| {
        let [_, r, g, b] = rgb.to_be_bytes();
        Color32::from_rgb(r, g, b)
    };
    let pick = |light: u32, night: u32| hex(if dark { night } else { light });
    Colors {
        ink: pick(0x191919, 0xefefef),
        muted: pick(0x666666, 0x9c9c9c),
        grid: pick(0xe4e4e4, 0x333333),
        surface: pick(0xffffff, 0x191919),
        observed: pick(0x257de0, 0x338ced),
        excluded: pick(0xa3c6f1, 0x33608f),
        shade: pick(0x666666, 0x9c9c9c).gamma_multiply(0.15),
        calculated: pick(0xf47230, 0xe76624),
        background: pick(0x00b894, 0x00a888),
        difference: pick(0x666666, 0x9c9c9c),
        magnetic: pick(0x6a4ce2, 0x9887ef),
        // Far from the other lines for every kind of colour vision; near the blue, which is dots.
        other: pick(0x6a4ce2, 0x9887ef),
        // As words on the surface, so darker than the marks of the palette.
        good: pick(0x0a7a1b, 0x0aac23),
        notice: pick(0x1d5fbf, 0x7db0ff),
        warning: pick(0x8a5a00, 0xfbb315),
        critical: pick(0xc4262a, 0xf0686a),
    }
}

/// Room for the numbers of the axes, in points.
pub const LEFT: f32 = 76.0;
const RIGHT: f32 = 14.0;
// With the power of ten above the axis.
const TOP: f32 = 28.0;
const BOTTOM: f32 = 40.0;
/// Below the curves, whose axis has no title.
const SHORT: f32 = 22.0;
const MARKS: f32 = 16.0;
/// The least height of the difference between its margins, where the numbers of zero and of one
/// more tick do not touch.
const DIFFERENCE: f32 = 56.0;

/// The height of a row of marks; many phases leave room for the curves.
fn mark_height(rows: usize, height: f32) -> f32 {
    MARKS.min(0.3 * height / rows.max(1) as f32)
}

/// The end of a symmetric axis that holds `far`. A round one, as the ticks next to zero then lie at
/// two thirds of it or further out, or are themselves followed by such a tick.
fn round_end(far: f64) -> f64 {
    let power = 10f64.powf(far.log10().floor());
    let ends = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 7.5];
    let mut ends = ends.into_iter().map(|end| end * power);
    ends.find(|end| *end >= far).unwrap_or(10.0 * power)
}

/// `left` and `bottom` in points.
pub fn fit_margins(plot: &mut Plot1D, size: egui::Vec2, left: f32, bottom: f32) {
    plot.set_axes_margins(Margins {
        left: left / size.x.max(1.0),
        right: RIGHT / size.x.max(1.0),
        top: TOP / size.y.max(1.0),
        bottom: bottom / size.y.max(1.0),
    });
}

/// The left margin that holds the numbers and the title of the vertical axis and the factor above
/// it. A plot widens a smaller one on its own, and plots one above the other then no longer line
/// up.
pub fn left_margin(ui: &Ui, plot: &Plot1D, size: egui::Vec2, bottom: f32) -> f32 {
    let area = Rect::from_min_max(pos2(LEFT, TOP), (size - vec2(RIGHT, bottom)).to_pos2());
    let text = axis_text(ui.painter(), plot.plot(), area);
    text.left.room().max(text.left.offset).ceil().max(LEFT)
}

pub fn new_plot(render: &egui_wgpu::RenderState, id: u64) -> Plot1D {
    let mut plot = Plot1D::new(render, id);
    plot.set_position_visible(false);
    plot.set_auto_reset_zoom(false);
    plot.set_active_curve_handling(false);
    plot.set_interaction_mode(PlotInteractionMode::Zoom);
    plot
}

pub fn paint(plot: &mut Plot1D, colors: &Colors) {
    plot.set_foreground_colors(colors.muted, colors.grid);
    plot.set_background_colors(colors.surface, colors.surface);
}

/// Every choice that changes what the graphics card holds.
#[derive(Clone, Copy, PartialEq)]
struct Uploaded {
    shown: usize,
    pattern: usize,
    scale: Scale,
    across: Across,
    dark: bool,
    smoothing: Option<Smoothing>,
}

/// What dragging in the curves does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Drag {
    #[default]
    Zoom,
    Move,
    /// Marks a region to leave out.
    Exclude,
    /// Places points of the background.
    Points,
    /// Marks where a broad peak of the background is.
    Broad,
    /// Adds peaks to the list, and takes them out.
    Peaks,
}

/// A peak of the list, by its place and its height with the background.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PeakMark {
    pub at: f64,
    pub top: f64,
    pub used: bool,
    pub chosen: bool,
}

/// By the index in the marks.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PeakPick {
    Add(f64),
    Choose(usize),
    Remove(usize),
}

/// A handle is taken from this near, and has moved from this far (points on the screen).
const NEAR: f32 = 8.0;
const FAR: f32 = 3.0;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Series {
    Observed,
    Calculated,
    Background,
    Other,
}

/// How much of the calculated curve between the ends of the horizontal axis is in view.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
enum InView {
    Nothing,
    Part,
    All,
}

/// Of the curves and of the difference.
type Heights = [Option<(f64, f64)>; 2];

pub struct PatternPlot {
    main: Plot1D,
    lower: Plot1D,
    shown: Option<Arc<Shown>>,
    pub data: Observed,
    /// The same pattern in another snapshot, by its revision.
    pub other: Option<(u64, Observed)>,
    /// Why there is none, although one was asked for.
    pub no_other: Option<String>,
    ruler: Ruler,
    /// Points before which the lines are interrupted.
    breaks: Vec<usize>,
    uploaded: Option<Uploaded>,
    curves: Vec<(Series, ItemHandle)>,
    /// Of `other`, in the curves and in the difference.
    others: Vec<ItemHandle>,
    pub scale: Scale,
    /// What the curves are drawn over, where the pattern has spacings.
    pub across: Across,
    /// Of the observed curve, drawn over its points.
    pub smoothing: Option<Smoothing>,
    /// Lines whose places are drawn for the pointer, or else for the peak that is chosen.
    pub emissions: Vec<Emission>,
    /// Of a cell that is tried, under those of the phases.
    pub trial: Option<MarkRow>,
    pub pattern: usize,
    /// Name and length of the pattern whose ranges are kept.
    framed: Option<(String, Axis, usize)>,
    /// The range and the heights of the two axes as the program last made them fit.
    fitted: Option<((f64, f64), Heights)>,
    /// On the axis of the data.
    x: (f64, f64),
    /// The same range where it is drawn.
    drawn: (f64, f64),
    /// The ranges of both axes, and the most that was in view since they were chosen.
    best: Option<([(f64, f64); 2], InView)>,
    /// Whether the calculated curve left these ranges, which only a new curve can make it do.
    pub left_view: bool,
    next: Option<(f64, f64)>,
    pub visible: [bool; 4],
    pub drag: Drag,
    /// Where the drag that marks a region began.
    from: Option<f64>,
    /// A region of [`Self::pattern`] that was marked, until it is taken.
    pub marked: Option<[f64; 2]>,
    /// The points of the background of a pattern, by its index, that can be taken hold of.
    points: (usize, Vec<[f64; 2]>),
    /// The first point of a background that has none yet, at its intensity: a curve needs two.
    pub first: Option<[f64; 2]>,
    /// The point that is being dragged, and where the button went down.
    held: Option<(Option<usize>, Pos2)>,
    /// What a click or a drag asks for, until it is taken.
    pub picked: Option<Pick>,
    /// The peaks that are marked above the curves.
    pub peaks: Vec<PeakMark>,
    /// What a click asks for, until it is taken.
    pub peak: Option<PeakPick>,
    /// A range that an AI points at, and its words.
    pub pointed: Option<([f64; 2], String)>,
    cursor: Option<f64>,
    pub readout: String,
    /// Where the curves and the difference are, within their axes.
    pub areas: [Rect; 2],
}

impl PatternPlot {
    pub fn new(render: &egui_wgpu::RenderState) -> Self {
        let mut main = new_plot(render, 1);
        let mut lower = new_plot(render, 2);
        lower.set_graph_x_label(Axis::default().title());
        lower.set_graph_y_label("obs − calc", YAxis::Left);
        main.set_graph_x_label("");
        Self {
            main,
            lower,
            shown: None,
            data: Observed::default(),
            other: None,
            no_other: None,
            ruler: Ruler::default(),
            breaks: Vec::new(),
            uploaded: None,
            curves: Vec::new(),
            others: Vec::new(),
            scale: Scale::default(),
            across: Across::default(),
            smoothing: None,
            emissions: Vec::new(),
            trial: None,
            pattern: 0,
            framed: None,
            fitted: None,
            x: (0.0, 1.0),
            drawn: (0.0, 1.0),
            best: None,
            left_view: false,
            next: None,
            visible: [true; 4],
            drag: Drag::default(),
            from: None,
            marked: None,
            points: (0, Vec::new()),
            first: None,
            held: None,
            picked: None,
            peaks: Vec::new(),
            peak: None,
            pointed: None,
            cursor: None,
            readout: String::new(),
            areas: [Rect::NOTHING; 2],
        }
    }

    pub fn range(&self) -> (f64, f64) {
        self.x
    }

    /// From where to where the intensities are drawn, on their scale.
    pub fn heights(&self) -> Option<(f64, f64)> {
        self.main.y_limits(YAxis::Left)
    }

    /// What asks for the picture of what is seen.
    pub fn seen(&self, shown: &Shown) -> Option<Plot> {
        shown.curves.as_ref().ok()?;
        let member = shown.snapshot.experiment.patterns.get(self.pattern)?;
        let judged = shown
            .judged
            .as_ref()
            .and_then(|judged| judged.as_ref().ok());
        let job = judged.and_then(|judged| judged.job);
        let (job, file) = match shown.wanted.source {
            Source::Fit => (job, None),
            Source::File { job, file } => (Some(job), Some(file)),
            Source::Current | Source::Revision(_) => (None, None),
        };
        let mut plot = Plot {
            pattern: Some(member.name.clone()),
            square_root: self.scale == Scale::SquareRoot,
            job,
            file,
            revision: job.is_none().then_some(shown.snapshot.revision),
            against: self.other.as_ref().map(|(revision, _)| *revision),
            smoothing: (self.smoothing)
                .filter(|_| !self.data.is_against())
                .map(Into::into),
            ..Plot::default()
        };
        // The axes of a list are other quantities than its picture is asked by.
        if self.data.list.is_none() {
            (plot.min, plot.max) = (Some(self.x.0), Some(self.x.1));
            plot.over = self.ruler.across().into();
            plot.intensities =
                (self.heights()).map(|(low, high)| [self.scale.undo(low), self.scale.undo(high)]);
        }
        Some(plot)
    }

    pub fn difference_heights(&self) -> Option<(f64, f64)> {
        self.lower.y_limits(YAxis::Left)
    }

    /// Whether the pattern can be drawn over spacings.
    pub fn has_spacings(&self) -> bool {
        self.ruler.places().is_some() && self.data.list.is_none()
    }

    pub fn whole(&mut self) {
        let mut places = vec![&self.data.two_theta, &self.data.excluded.two_theta];
        places.extend(self.other.iter().map(|(_, other)| &other.two_theta));
        let ends = places.into_iter();
        let ends = ends.filter_map(|angles| angles.first().copied().zip(angles.last().copied()));
        if let Some((first, last)) = ends.reduce(|a, b| (a.0.min(b.0), a.1.max(b.1))) {
            self.zoom(first, last);
        }
    }

    pub fn zoom(&mut self, from: f64, to: f64) {
        let [from, to] = self.ends([from, to]);
        let margin = ((to - from) * 0.01).max(1e-3);
        self.look_at((from - margin, to + margin));
        self.fit_height();
    }

    /// Where a range of the data is drawn, as far as it can be.
    fn ends(&self, range: [f64; 2]) -> [f64; 2] {
        let ends = self.ruler.range(range);
        if ends.iter().all(|end| end.is_finite()) {
            return ends;
        }
        let points = self.data.two_theta.iter().map(|at| self.ruler.drawn(*at));
        let high = points.filter(|at| at.is_finite()).reduce(f64::max);
        [ends[0], high.unwrap_or(ends[0] + 1.0)]
    }

    fn look_at(&mut self, drawn: (f64, f64)) {
        self.main.set_graph_x_limits(drawn.0, drawn.1);
        self.lower.set_graph_x_limits(drawn.0, drawn.1);
        self.see(drawn);
    }

    fn see(&mut self, drawn: (f64, f64)) {
        self.drawn = drawn;
        let [mut from, mut to] = self.ruler.measured_range([drawn.0, drawn.1]);
        let ends = self.data.two_theta.first().zip(self.data.two_theta.last());
        if let Some((first, last)) = ends.filter(|_| self.ruler.across() != Across::Measured) {
            // Spacings go on where the axis of the data has long ended.
            let far = last - first;
            (from, to) = (from.max(first - far), to.min(last + far));
        }
        self.x = (from, to);
    }

    /// Of the pattern that is drawn next.
    pub fn go_to(&mut self, pattern: usize, from: f64, to: f64) {
        self.pattern = pattern;
        self.next = Some((from, to));
    }

    /// Makes the curves in the visible range fill the height.
    pub fn fit_height(&mut self) {
        let window = picture::window(&self.data.two_theta, self.x.0, self.x.1);
        let mut values: Vec<f64> = self.data.observed[window.clone()].to_vec();
        if let Some(curves) = &self.data.calculated {
            values.extend(&curves.calculated[window.clone()]);
            values.extend(&curves.background[window.clone()]);
        }
        if let Some((_, other)) = &self.other
            && let Some(curves) = &other.calculated
        {
            let window = picture::window(&other.two_theta, self.x.0, self.x.1);
            values.extend(&curves.calculated[window]);
        }
        let scaled: Vec<f64> = values.iter().map(|v| self.scale.apply(*v)).collect();
        if let Some((low, high)) = picture::span(&scaled) {
            self.main.set_graph_y_limits(low, high, YAxis::Left);
        }
        self.fitted = Some((self.drawn, [self.heights(), None]));
        self.fit_difference();
    }

    fn fit_difference(&mut self) {
        let window = picture::window(&self.data.two_theta, self.x.0, self.x.1);
        let mut differences = self.data.differences(self.scale)[window].to_vec();
        if let Some((_, other)) = &self.other {
            let window = picture::window(&other.two_theta, self.x.0, self.x.1);
            differences.extend(&other.differences(self.scale)[window]);
        }
        if let Some((low, high)) = picture::span(&differences) {
            let far = round_end(high.abs().max(low.abs()));
            self.lower.set_graph_y_limits(-far, far, YAxis::Left);
        }
        let above = self.fitted.and_then(|(_, [above, _])| above);
        self.fitted = Some((self.drawn, [above, self.difference_heights()]));
    }

    /// Which of the two axes nobody has changed since they were made to fit.
    fn untouched(&self) -> [bool; 2] {
        let now = [self.heights(), self.difference_heights()];
        match self.fitted {
            Some((x, fitted)) if x == self.drawn => [0, 1].map(|axis| fitted[axis] == now[axis]),
            _ => [false; 2],
        }
    }

    fn in_view(&self, (low, high): (f64, f64)) -> Option<InView> {
        let curves = self.data.calculated.as_ref()?;
        let window = picture::window(&self.data.two_theta, self.x.0, self.x.1);
        let values = &curves.calculated[window];
        let inside = |value: &&f64| (low..=high).contains(&self.scale.apply(**value));
        match values.iter().filter(inside).count() {
            _ if values.is_empty() => None,
            0 => Some(InView::Nothing),
            count if count < values.len() => Some(InView::Part),
            _ => Some(InView::All),
        }
    }

    fn watch(&mut self, ui: &Ui) {
        let now = self
            .heights()
            .and_then(|heights| Some(([self.drawn, heights], self.in_view(heights)?)));
        let left = match (now, self.best) {
            (Some((ranges, now)), Some((chosen, best))) if ranges == chosen && now <= best => {
                now < best
            }
            (Some(_), _) => {
                self.best = now;
                false
            }
            (None, _) => false,
        };
        let left = left && self.visible[Series::Calculated as usize];
        if std::mem::replace(&mut self.left_view, left) != left {
            // What is above the curves was drawn before.
            ui.ctx().request_repaint();
        }
    }

    fn upload(&mut self, shown: &Arc<Shown>, colors: &Colors, dark: bool) {
        let wanted = Uploaded {
            shown: Arc::as_ptr(shown) as usize,
            pattern: self.pattern,
            scale: self.scale,
            across: self.across,
            dark,
            smoothing: self.smoothing,
        };
        let before = self.uploaded.replace(wanted);
        if before == Some(wanted) {
            return;
        }
        let Some(member) = shown.snapshot.experiment.patterns.get(self.pattern) else {
            return;
        };
        let bare = self.data.calculated.is_none();
        self.data = match shown.curves.as_ref().ok().and_then(|c| c.get(self.pattern)) {
            Some(curves) => Observed::with(curves, &shown.snapshot, &member.name),
            None => Observed::of(&shown.snapshot, &member.name).unwrap_or_default(),
        }
        .against(self.scale);
        let other = shown.overlay.as_ref().zip(shown.wanted.against);
        let other = other.map(|(overlay, revision)| {
            let overlay = overlay.as_ref().map_err(String::clone)?;
            let (name, axis) = (&member.name, self.data.axis);
            let curves = view::overlay(&overlay.curves, revision, name, axis)?;
            let data = Observed::with(curves, &overlay.snapshot, name).against(self.scale);
            Ok::<_, String>((revision, data))
        });
        let before_it = self.other.as_ref().map(|(revision, _)| *revision);
        (self.other, self.no_other) = match other {
            None => (None, None),
            Some(Ok(other)) => (Some(other), None),
            Some(Err(reason)) => (None, Some(reason)),
        };
        let laid = self.other.as_ref().map(|(revision, _)| *revision);
        let laid = laid.is_some() && laid != before_it;
        let params = &shown.values.params;
        let places = Places::of(&shown.values.experiment, params, &member.name).ok();
        let ruler = Ruler::new(self.across, places.map(Arc::new));
        let turned = ruler.across() != self.ruler.across();
        self.ruler = ruler;
        match turned {
            true => {
                let [from, to] = self.ends([self.x.0, self.x.1]);
                self.look_at((from, to));
            }
            false => self.see(self.drawn),
        }
        let against = self.data.is_against();
        self.lower.set_graph_x_label(match (against, self.scale) {
            (false, _) => self.ruler.across().title(self.data.axis),
            (true, Scale::Linear) => "calculated intensity",
            (true, Scale::SquareRoot) => "√ calculated intensity",
        });
        self.breaks = match against {
            true => Vec::new(),
            false => picture::breaks(&self.data.two_theta, &self.data.excluded.regions),
        };
        // Kept until here so that no later calculation gets its address.
        self.shown = Some(Arc::clone(shown));
        paint(&mut self.main, colors);
        paint(&mut self.lower, colors);
        self.main.clear();
        self.lower.clear();
        self.curves.clear();
        self.others.clear();
        let ruler = self.ruler.clone();
        let places = |all: &[f64]| all.iter().map(|at| ruler.drawn(*at)).collect::<Vec<_>>();
        let x = picture::broken(&places(&self.data.two_theta), &self.breaks);
        let scale = self.scale;
        let drawn = |values: &[f64]| {
            let values: Vec<f64> = values.iter().map(|v| scale.apply(*v)).collect();
            picture::broken(&values, &self.breaks)
        };
        let excluded = &self.data.excluded;
        let left_out: Vec<f64> = excluded.observed.iter().map(|v| scale.apply(*v)).collect();
        let observed = drawn(&self.data.observed);
        for (x, y, color) in [
            (&places(&excluded.two_theta), &left_out, colors.excluded),
            (&x, &observed, colors.observed),
        ] {
            if x.is_empty() {
                continue;
            }
            let mut spec = CurveSpec::new(x, y, color);
            spec.line_style = LineStyle::None;
            spec.symbol = Some(Symbol::Circle);
            spec.symbol_size = if against { 5.0 } else { 3.0 };
            self.curves
                .push((Series::Observed, self.main.add_curve_spec(spec)));
        }
        if let Some((_, other)) = &self.other {
            let breaks = match against {
                true => Vec::new(),
                false => picture::breaks(&other.two_theta, &other.excluded.regions),
            };
            let x = picture::broken(&places(&other.two_theta), &breaks);
            let values = match (&other.calculated, against) {
                (Some(curves), false) => &curves.calculated,
                _ => &other.observed,
            };
            let values: Vec<f64> = values.iter().map(|v| scale.apply(*v)).collect();
            let differences = other.differences(scale);
            for (plot, values, width) in [
                (&mut self.main, values, 1.5),
                (&mut self.lower, differences, 1.0),
            ] {
                let values = picture::broken(&values, &breaks);
                let mut spec = CurveSpec::new(&x, &values, colors.other);
                spec.line_width = width;
                if against {
                    spec.line_style = LineStyle::None;
                    spec.symbol = Some(Symbol::Circle);
                    spec.symbol_size = 4.0;
                }
                self.others.push(plot.add_curve_spec(spec));
            }
        }
        if let Some(curves) = &self.data.calculated {
            for (series, values, color, width) in [
                (
                    Series::Background,
                    &curves.background,
                    colors.background,
                    1.5,
                ),
                (
                    Series::Calculated,
                    &curves.calculated,
                    colors.calculated,
                    1.5,
                ),
            ] {
                if against && series == Series::Background {
                    continue;
                }
                let values = drawn(values);
                let mut spec = CurveSpec::new(&x, &values, color);
                spec.line_width = width;
                self.curves.push((series, self.main.add_curve_spec(spec)));
            }
            let difference = picture::broken(&self.data.differences(scale), &self.breaks);
            let mut spec = CurveSpec::new(&x, &difference, colors.difference);
            spec.line_width = 1.0;
            if against {
                spec.line_style = LineStyle::None;
                spec.symbol = Some(Symbol::Circle);
                spec.symbol_size = 4.0;
            }
            self.lower.add_curve_spec(spec);
        }
        if let Some(smoothing) = self.smoothing.filter(|_| !against)
            && let Ok(smoothed) = smoothing.curve(&self.data.two_theta, &self.data.observed)
        {
            let smoothed = drawn(&smoothed);
            let mut spec = CurveSpec::new(&x, &smoothed, colors.ink);
            spec.line_width = 1.2;
            self.main.add_curve_spec(spec);
        }
        let label = match self.scale {
            Scale::Linear if self.data.axis == Axis::Distance => "G (1/Å²)",
            Scale::Linear => "intensity",
            Scale::SquareRoot => "√ intensity",
        };
        self.main.set_graph_y_label(label, YAxis::Left);
        let label = match self.scale {
            Scale::Linear => "obs − calc",
            Scale::SquareRoot => "√obs − √calc",
        };
        self.lower.set_graph_y_label(label, YAxis::Left);
        let points = self.data.two_theta.len() + self.data.excluded.two_theta.len();
        let framed = Some((member.name.clone(), self.data.axis, points));
        let rescaled = before.is_none_or(|before| before.scale != self.scale);
        if self.framed != framed || against && rescaled {
            self.framed = framed;
            self.whole();
        } else if rescaled || laid || bare && self.data.calculated.is_some() {
            self.fit_height();
        } else if shown.wanted.step.is_none() {
            // A refinement leaves the heights of the model it began with far off. After a change
            // by hand the calculated curve keeps its scale, to be compared.
            let refined = matches!(shown.snapshot.origin, Origin::Refined { .. });
            match self.untouched() {
                [true, true] if refined => self.fit_height(),
                [_, true] => self.fit_difference(),
                _ => {}
            }
        }
    }

    pub fn show(&mut self, ui: &mut Ui, shown: &Arc<Shown>) {
        let dark = ui.visuals().dark_mode;
        let colors = colors(dark);
        self.upload(shown, &colors, dark);
        if let Some((from, to)) = self.next.take() {
            let (from, to) = self.data.place_of(from, to);
            self.zoom(from, to);
        }
        if self.pattern >= shown.snapshot.experiment.patterns.len() {
            return;
        }
        let mode = match self.drag {
            Drag::Zoom => PlotInteractionMode::Zoom,
            Drag::Move => PlotInteractionMode::Pan,
            Drag::Exclude | Drag::Points | Drag::Broad | Drag::Peaks => PlotInteractionMode::Draw,
        };
        self.main.set_interaction_mode(mode);
        self.lower.set_interaction_mode(mode);
        for (series, handle) in &self.curves {
            let visible = self.visible[*series as usize];
            self.main.set_item_visible(*handle, visible);
        }
        for (plot, handle) in [&mut self.main, &mut self.lower]
            .into_iter()
            .zip(&self.others)
        {
            plot.set_item_visible(*handle, self.visible[Series::Other as usize]);
        }
        let none = Vec::new();
        let marks = shown.marks.get(self.pattern);
        let marks = marks
            .and_then(|(_, rows)| rows.as_ref().ok())
            .unwrap_or(&none);
        let with_trial: Vec<MarkRow>;
        let marks = match &self.trial {
            Some(row) => {
                with_trial = marks.iter().chain([row]).cloned().collect();
                &with_trial
            }
            None => marks,
        };
        let size = ui.available_size();
        let pitch = mark_height(marks.len(), size.y);
        let strip = pitch * marks.len() as f32 + 6.0;
        let lower = ((size.y - strip) * 0.26).max(TOP + DIFFERENCE + BOTTOM);
        let upper = (size.y - strip - lower).max(80.0);
        ui.spacing_mut().item_spacing.y = 0.0;

        let (upper, lower) = (vec2(size.x, upper), vec2(size.x, lower));
        let left = left_margin(ui, &self.main, upper, SHORT).max(left_margin(
            ui,
            &self.lower,
            lower,
            BOTTOM,
        ));
        let main = part(ui, upper, |ui| {
            fit_margins(&mut self.main, upper, left, SHORT);
            self.main.show(ui)
        });
        let (rect, _) = ui.allocate_exact_size(vec2(size.x, strip), Sense::hover());
        ui.painter().rect_filled(rect, 0.0, colors.surface);
        let below = part(ui, lower, |ui| {
            fit_margins(&mut self.lower, lower, left, BOTTOM);
            self.lower.show(ui)
        });
        self.join();
        // The curve of a step is on its way.
        if shown.wanted.step.is_none() {
            self.watch(ui);
        }

        let area = main.transform.area;
        self.areas = [area, below.transform.area];
        let strip = Rect::from_x_y_ranges(area.x_range(), rect.y_range());
        let ruler = self.ruler.clone();
        let to_x = |angle: f64| main.transform.data_to_pixel(ruler.drawn(angle), 0.0).x;
        let parts = [area, strip, below.transform.area];
        let shade = |low: f64, high: f64, color: Color32| {
            let [from, to] = in_order([to_x(low), to_x(high)]);
            // One excluded point has no width.
            let wider = ((2.0 - (to - from)) / 2.0).max(0.0);
            for part in parts {
                let shade = Rect::from_x_y_ranges(from - wider..=to + wider, part.y_range());
                let shade = shade.intersect(part);
                if shade.is_positive() {
                    ui.painter().rect_filled(shade, 0.0, color);
                }
            }
        };
        for [low, high] in &self.data.excluded.regions {
            shade(*low, *high, colors.shade);
        }
        if let Some([low, high]) = self.mark(ui, &[&main, &below]) {
            shade(low, high, colors.shade);
        }
        self.place(ui, &main, &colors);
        self.mark_peaks(ui, &main, &colors);
        if let Some(([low, high], words)) = &self.pointed {
            shade(*low, *high, colors.notice.gamma_multiply(0.18));
            let [from, to] = in_order([to_x(*low), to_x(*high)]);
            if to >= area.left() && from <= area.right() {
                let text = format!("AI: {words}");
                let font = egui::FontId::proportional(13.0);
                let wide = area.width() / 2.0;
                let text = ui.painter().layout(text, font, colors.notice, wide);
                let left = from.clamp(area.left(), area.right() - text.size().x - 8.0);
                let at = egui::pos2(left + 4.0, area.top() + 4.0);
                let back = Rect::from_min_size(at, text.size()).expand(3.0);
                ui.painter().rect_filled(back, 2.0, colors.surface);
                ui.painter().galley(at, text, colors.notice);
            }
        }
        draw_marks(ui, strip, marks, self.x, to_x, &colors);

        let zero = below.transform.data_to_pixel(0.0, 0.0).y;
        if below.transform.area.y_range().contains(zero) {
            let line = Stroke::new(1.0, colors.muted.gamma_multiply(0.5));
            ui.painter()
                .hline(below.transform.area.x_range(), zero, line);
        }

        if self.data.list.is_some() {
            self.point_at(ui, [&main, &below], &colors);
        } else {
            self.cursor = [&main, &below].iter().find_map(|plot| {
                let at = plot.response.hover_pos()?;
                let inside = plot.transform.area.contains(at);
                inside.then(|| ruler.measured(plot.transform.pixel_to_data(at).0))
            });
            if let Some(angle) = self.cursor {
                let line = Stroke::new(1.0, colors.muted.gamma_multiply(0.7));
                for part in parts {
                    ui.painter().vline(to_x(angle), part.y_range(), line);
                }
                let d = ruler.places().and_then(|places| places.spacing(angle));
                self.readout = picture::read(&self.data, marks, d, angle);
                if let across @ (Across::Q | Across::S) = ruler.across() {
                    let word = across.word(self.data.axis);
                    self.readout += &format!("   {word} {:.5} 1/Å", ruler.drawn(angle));
                }
                if let Some((revision, other)) = &self.other
                    && let Some(value) = other.calculated_at(angle)
                {
                    self.readout += &format!("   in snapshot {revision} {value:.1}");
                }
            } else {
                self.readout.clear();
            }
        }
        self.mark_emissions(ui, &main, &colors);
        if let Err(reason) = &shown.curves {
            let text = RichText::new(reason).color(colors.critical);
            let at =
                Rect::from_min_size(area.min + vec2(12.0, 8.0), vec2(area.width() - 24.0, 40.0));
            ui.put(at, egui::Label::new(text).wrap());
        }
    }

    /// Names the reflection of a list that is nearest to the pointer.
    fn point_at(&mut self, ui: &Ui, plots: [&PlotResponse; 2], colors: &Colors) {
        self.readout.clear();
        let hovered = plots.iter().enumerate().find_map(|(index, plot)| {
            let at = plot.response.hover_pos()?;
            plot.transform.area.contains(at).then_some((index, at))
        });
        let Some((part, pointer)) = hovered else {
            return;
        };
        let differences = self.data.differences(self.scale);
        let place = |part: usize, index: usize| {
            let value = match part {
                0 => self.scale.apply(self.data.observed[index]),
                _ => differences[index],
            };
            let at = self.data.two_theta[index];
            (plots[part].transform).data_to_pixel(at, value)
        };
        let far = |index: &usize| place(part, *index).distance_sq(pointer);
        let points = 0..self.data.two_theta.len();
        let Some(index) = points.min_by(|a, b| far(a).total_cmp(&far(b))) else {
            return;
        };
        self.readout = picture::read_reflection(&self.data, index);
        for (part, plot) in plots.iter().enumerate() {
            let painter = ui.painter().with_clip_rect(plot.transform.area);
            painter.circle_stroke(place(part, index), 6.0, Stroke::new(1.5, colors.ink));
        }
    }

    /// The region between the start of a drag and the pointer; when the drag ends it is
    /// [`Self::marked`], and Escape forgets it.
    fn mark(&mut self, ui: &Ui, plots: &[&PlotResponse]) -> Option<[f64; 2]> {
        if !matches!(self.drag, Drag::Exclude | Drag::Broad)
            || ui.input(|input| input.key_pressed(Key::Escape))
        {
            self.from = None;
            return None;
        }
        let pointer = ui.input(|input| input.pointer.clone());
        let [main, ..] = plots else { return None };
        let ruler = self.ruler.clone();
        let angle = |at: egui::Pos2| ruler.measured(main.transform.pixel_to_data(at).0);
        if plots
            .iter()
            .any(|plot| plot.response.drag_started_by(PointerButton::Primary))
        {
            self.from = pointer.press_origin().map(angle);
        }
        let to = pointer.interact_pos().map(angle)?;
        let region = picture::marked(self.data.axis, self.from?, to);
        if !pointer.primary_down() {
            self.from = None;
            self.marked = region;
        }
        region
    }

    /// The points of the background as they are now. A drag that began with others is over.
    pub fn set_points(&mut self, points: Vec<[f64; 2]>) {
        let points = (self.pattern, points);
        if self.points != points {
            (self.points, self.first, self.held) = (points, None, None);
        }
    }

    /// Draws the points of the background and takes what the pointer does with them.
    fn place(&mut self, ui: &Ui, main: &PlotResponse, colors: &Colors) {
        if self.drag != Drag::Points || ui.input(|input| input.key_pressed(Key::Escape)) {
            (self.first, self.held) = (None, None);
        }
        if self.drag != Drag::Points {
            return;
        }
        let points = &self.points.1;
        let (scale, area) = (self.scale, main.transform.area);
        let ruler = &self.ruler;
        let pixel = |[at, height]: [f64; 2]| {
            let height = scale.apply(height);
            main.transform.data_to_pixel(ruler.drawn(at), height)
        };
        let value = |at: Pos2| {
            let (at, height) = main.transform.pixel_to_data(at);
            [ruler.measured(at), scale.undo(height)]
        };
        let handles: Vec<Pos2> = points
            .iter()
            .chain(&self.first)
            .map(|p| pixel(*p))
            .collect();
        let near = |at: Pos2| {
            let far = |i: &usize| handles[*i].distance(at);
            let nearest = (0..points.len()).min_by(|a, b| far(a).total_cmp(&far(b)));
            nearest.filter(|i| far(i) <= NEAR)
        };
        let (pointer, remove) = ui.input(|input| (input.pointer.clone(), input.modifiers.shift));
        let over = main.response.hover_pos().filter(|at| area.contains(*at));
        if let Some(at) = over.filter(|_| pointer.primary_pressed()) {
            self.held = Some((near(at), at));
        }
        let now = pointer.interact_pos();
        let moved = |from: Pos2| now.filter(|to| from.distance(*to) > FAR);
        let mut dragged = None;
        if let Some((handle, from)) = self.held {
            dragged = handle.zip(moved(from));
            if !pointer.primary_down() {
                self.held = None;
                self.picked = match (handle, moved(from)) {
                    (Some(index), Some(to)) if area.contains(to) => {
                        Some(Pick::Move(index, value(to)))
                    }
                    (Some(index), None) if remove => Some(Pick::Remove(index)),
                    (None, None) if !points.is_empty() => Some(Pick::Add(vec![value(from)])),
                    (None, None) => match self.first.take() {
                        Some(first) => Some(Pick::Add(vec![first, value(from)])),
                        None => {
                            self.first = Some(value(from));
                            None
                        }
                    },
                    _ => None,
                };
            }
        }
        let painter = ui.painter().with_clip_rect(area);
        let hovered = over.and_then(near);
        for (index, handle) in handles.iter().enumerate() {
            let held = dragged.filter(|(held, _)| *held == index);
            let at = held.map_or(*handle, |(_, to)| to);
            let radius = match held.is_some() || hovered == Some(index) {
                true => 6.0,
                false => 4.5,
            };
            painter.circle(
                at,
                radius,
                colors.surface,
                Stroke::new(2.0, colors.background),
            );
        }
    }

    /// Draws a triangle above every peak of the list and takes the clicks on them.
    fn mark_peaks(&mut self, ui: &Ui, main: &PlotResponse, colors: &Colors) {
        let area = main.transform.area;
        let ruler = &self.ruler;
        let x = |at: f64| main.transform.data_to_pixel(ruler.drawn(at), 0.0).x;
        let place = main.response.interact_pointer_pos();
        if self.drag == Drag::Peaks
            && main.response.clicked()
            && let Some(at) = place.filter(|at| area.contains(*at))
        {
            let far = |i: &usize| (x(self.peaks[*i].at) - at.x).abs();
            let nearest = (0..self.peaks.len()).min_by(|a, b| far(a).total_cmp(&far(b)));
            let remove = ui.input(|input| input.modifiers.shift);
            self.peak = match nearest.filter(|i| far(i) <= NEAR) {
                Some(index) if remove => Some(PeakPick::Remove(index)),
                Some(index) => Some(PeakPick::Choose(index)),
                None if remove => None,
                None => {
                    let at = main.transform.pixel_to_data(at).0;
                    Some(PeakPick::Add(ruler.measured(at)))
                }
            };
        }
        let painter = ui.painter().with_clip_rect(area);
        for peak in &self.peaks {
            let top = self.scale.apply(peak.top);
            let tip = main.transform.data_to_pixel(ruler.drawn(peak.at), top) - vec2(0.0, 5.0);
            let tip = pos2(tip.x, tip.y.clamp(area.top() + 9.0, area.bottom()));
            let size = if peak.chosen { 6.0 } else { 4.0 };
            let corners = [
                vec2(0.0, 0.0),
                vec2(-size, -1.5 * size),
                vec2(size, -1.5 * size),
            ];
            let color = if peak.used { colors.ink } else { colors.muted };
            let fill = if peak.used { color } else { colors.surface };
            painter.add(egui::Shape::convex_polygon(
                corners.map(|corner| tip + corner).to_vec(),
                fill,
                Stroke::new(1.0, color),
            ));
            if peak.chosen {
                painter.vline(tip.x, tip.y..=area.bottom(), Stroke::new(1.0, color));
            }
        }
    }

    /// Where the planes of one place reflect the other lines of the tube.
    fn mark_emissions(&self, ui: &Ui, main: &PlotResponse, colors: &Colors) {
        let chosen = || Some(self.peaks.iter().find(|peak| peak.chosen)?.at);
        let Some((at, places)) = self.cursor.or_else(chosen).zip(self.ruler.places()) else {
            return;
        };
        let area = main.transform.area;
        let painter = ui.painter().with_clip_rect(area);
        let font = egui::FontId::proportional(12.0);
        for (index, line) in self.emissions.iter().enumerate() {
            let Some(place) = places.beside(at, line.wavelength) else {
                continue;
            };
            let x = main.transform.data_to_pixel(self.ruler.drawn(place), 0.0).x;
            if !area.x_range().contains(x) {
                continue;
            }
            let ends = [pos2(x, area.top()), pos2(x, area.bottom())];
            let stroke = Stroke::new(1.0, colors.notice);
            painter.extend(egui::Shape::dashed_line(&ends, stroke, 5.0, 3.0));
            let text = format!("{} {place:.3}°", line.name);
            let text = painter.layout_no_wrap(text, font.clone(), colors.ink);
            let right = area.right() - text.size().x - 4.0;
            // One below the other, as Kα2 is close to where Kα1 is.
            let corner = pos2((x + 4.0).min(right), area.top() + 4.0 + 17.0 * index as f32);
            let back = Rect::from_min_size(corner, text.size()).expand(1.0);
            painter.rect_filled(back, 2.0, colors.surface);
            painter.galley(corner, text, colors.ink);
        }
    }

    /// Both plots show the same angles: those of the one that was moved.
    fn join(&mut self) {
        let (main, lower) = (self.main.x_limits(), self.lower.x_limits());
        if main != self.drawn {
            self.see(main);
            self.lower.set_graph_x_limits(main.0, main.1);
        } else if lower != self.drawn {
            self.see(lower);
            self.main.set_graph_x_limits(lower.0, lower.1);
        }
    }
}

fn in_order([a, b]: [f32; 2]) -> [f32; 2] {
    [a.min(b), a.max(b)]
}

fn part(ui: &mut Ui, size: egui::Vec2, draw: impl FnOnce(&mut Ui) -> PlotResponse) -> PlotResponse {
    let (rect, _) = ui.allocate_exact_size(size, Sense::hover());
    let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(rect));
    draw(&mut inner)
}

/// A line for every reflection between `from` and `to` in `strip`, with the names on its left.
pub fn draw_marks(
    ui: &Ui,
    strip: Rect,
    rows: &[MarkRow],
    (from, to): (f64, f64),
    to_x: impl Fn(f64) -> f32,
    colors: &Colors,
) {
    let pitch = (strip.height() - 6.0) / rows.len().max(1) as f32;
    let painter = ui.painter().with_clip_rect(strip.expand2(vec2(1.0, 0.0)));
    for (row, shown) in rows.iter().enumerate() {
        let top = strip.top() + 3.0 + pitch * row as f32;
        let color = match shown.scattering {
            Scattering::Nuclear => colors.ink,
            Scattering::Magnetic | Scattering::Satellites => colors.magnetic,
        };
        let marks = &shown.marks;
        let first = marks.partition_point(|mark| mark.two_theta < from);
        let last = marks.partition_point(|mark| mark.two_theta <= to);
        let mut before = f32::INFINITY;
        for mark in &marks[first..last.max(first)] {
            let x = to_x(mark.two_theta);
            // Marks closer than this are one line.
            if (x - before).abs() >= 0.5 {
                let line = Stroke::new(1.0, color);
                painter.vline(x, top + 0.13 * pitch..=top + 0.81 * pitch, line);
                before = x;
            }
        }
        // Names only where they do not cover each other.
        if row % (12.0 / pitch).ceil() as usize != 0 {
            continue;
        }
        let at = pos2(strip.left() - 6.0, top + pitch / 2.0);
        let ending = shown.scattering.ending();
        let most = 11 - ending.len();
        let phase = shortened(&shown.phase, |text| text.chars().count() <= most);
        let name = format!("{phase}{ending}");
        let font = FontId::proportional(11.0);
        ui.painter()
            .text(at, Align2::RIGHT_CENTER, name, font, colors.muted);
    }
}

pub fn shorten(text: &str, most: usize) -> String {
    match text.chars().count() > most {
        true => text.chars().take(most - 1).chain(['…']).collect(),
        false => text.to_owned(),
    }
}

#[cfg(test)]
mod tests {
    use rsplot::core::ticklayout::adaptive_n_ticks;
    use rsplot::widget::chrome::nice_ticks;

    use super::*;

    #[test]
    fn the_marks_of_many_phases_leave_room_for_the_curves() {
        assert_eq!(mark_height(0, 700.0), MARKS);
        assert_eq!(mark_height(2, 700.0), MARKS);
        assert!(40.0 * mark_height(40, 700.0) <= 211.0);
    }

    /// A plot leaves out the numbers that touch the last one drawn, from the lowest on.
    #[test]
    fn the_difference_axis_numbers_zero_and_one_more_tick() {
        const NUMBER: f64 = 18.0;
        for height in [56.0, 80.0, 130.0, 200.0, 400.0_f64] {
            let count = adaptive_n_ticks(height, 96.0);
            for i in 0..400 {
                let far = 10f64.powf(f64::from(i) / 100.0 - 1.0);
                let end = round_end(far);
                assert!(far <= end && end <= 1.7 * far, "{far} {end}");
                let mut drawn: Vec<f64> = Vec::new();
                for tick in nice_ticks(-end, end, count).0 {
                    let apart = |last: &f64| (tick - last) / (2.0 * end) * height;
                    if drawn.last().is_none_or(|last| apart(last) >= NUMBER) {
                        drawn.push(tick);
                    }
                }
                let zero = drawn.iter().any(|tick| tick.abs() < 1e-9 * end);
                assert!(zero && drawn.len() > 1, "{height} {far}: {drawn:?}");
            }
        }
    }
}
