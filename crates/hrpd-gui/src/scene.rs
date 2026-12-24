//! Draws a structure in 3D, in the window and into a picture for a client.

use std::f32::consts::TAU;
use std::sync::{Arc, Mutex, PoisonError};

use eframe::egui::{Color32, Response, Ui};
use eframe::egui_wgpu::RenderState;
use hrpd_mcp::drawing::Arrows;
use hrpd_mcp::structure::{Along, Ball, Painter, Sight, Structure};
use rsplot::{
    GeometryItem, ItemId, Mesh3D, MeshColor, MeshDrawMode, Projection, Scene3dGeometry, Scene3dId,
    SceneProjection, SceneWidget, Vec3, encode_png, window_to_ndc,
};

/// Numbers of the scenes.
pub const IN_WINDOW: Scene3dId = 0x4_8000;
const FOR_CLIENTS: Scene3dId = 0x4_9000;

/// Å
const STICK: f32 = 0.08;
const SIDES: u32 = 12;
/// Å
const SHAFT: f32 = 0.06;
/// Å: the point of an arrow at its foot.
const POINT: f32 = 0.16;
/// More balls than these are drawn with fewer triangles and without the lines on ellipsoids.
const MANY: usize = 600;
/// The empty part of a place.
const EMPTY: Color32 = Color32::from_gray(240);
/// Of 255
const CLEAR: u8 = 110;
/// Pixels between the structure and the edge of the picture.
const EDGE: f32 = 16.0;
/// Of the axes, in the order a, b, c.
const AXES: [Color32; 3] = [
    Color32::from_rgb(214, 64, 60),
    Color32::from_rgb(46, 150, 70),
    Color32::from_rgb(66, 104, 220),
];

/// The colour of an arrow.
#[must_use]
pub const fn arrow_color(shows: Arrows) -> Color32 {
    match shows {
        Arrows::Moments => Color32::from_rgb(213, 94, 0),
        Arrows::Displacements => Color32::from_rgb(0, 114, 178),
    }
}

pub struct Scene {
    widget: SceneWidget,
    render: RenderState,
    empty: bool,
    cells: [usize; 3],
    /// What has to be in the picture: middles and radii.
    reach: Vec<(Vec3, f32)>,
    /// Of the cells.
    middle: Vec3,
    /// The size of the area that the structure fills; `None` once a person has moved the view.
    fitted: Option<(f32, f32)>,
    shown: bool,
    panes: Vec<Pane>,
    /// The item that they make, and the direction of view that it is for.
    drawn: Option<(ItemId, Vec3)>,
}

/// A flat face that one sees through.
struct Pane {
    middle: Vec3,
    /// In turn around it.
    ring: Vec<Vec3>,
    out: Vec3,
    color: Color32,
}

#[derive(Default)]
struct Mesh {
    positions: Vec<[f32; 3]>,
    normals: Vec<[f32; 3]>,
    colors: Vec<Color32>,
    indices: Vec<u32>,
}

/// The corners of the triangles of a ball of radius 1.
struct Round {
    points: Vec<Vec3>,
    faces: Vec<[u32; 3]>,
}

fn round(times: u32) -> Round {
    let long = (1.0 + 5.0_f32.sqrt()) / 2.0;
    let mut points = Vec::new();
    for (one, two) in [(1.0, long), (-1.0, long), (1.0, -long), (-1.0, -long)] {
        points.push(Vec3::new(one, two, 0.0).normalized());
        points.push(Vec3::new(0.0, one, two).normalized());
        points.push(Vec3::new(two, 0.0, one).normalized());
    }
    // The faces of an icosahedron join corners that are nearest neighbours.
    let near = |a: usize, b: usize| (points[a] - points[b]).length() < 1.1;
    let mut faces = Vec::new();
    for a in 0..12 {
        for b in a + 1..12 {
            for c in b + 1..12 {
                if near(a, b) && near(b, c) && near(a, c) {
                    let out = (points[b] - points[a]).cross(points[c] - points[a]);
                    let turned = out.dot(points[a]) < 0.0;
                    let (b, c) = if turned { (c, b) } else { (b, c) };
                    faces.push([a as u32, b as u32, c as u32]);
                }
            }
        }
    }
    for _ in 0..times {
        let mut finer = Vec::new();
        for [a, b, c] in faces {
            let mut middle = |one: u32, two: u32| {
                points.push((points[one as usize] + points[two as usize]).normalized());
                points.len() as u32 - 1
            };
            let (ab, bc, ca) = (middle(a, b), middle(b, c), middle(c, a));
            finer.extend([[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]);
        }
        faces = finer;
    }
    Round { points, faces }
}

impl Mesh {
    fn ball(&mut self, round: &Round, ball: &Shape, color: Color32) {
        let first = self.positions.len() as u32;
        for point in &round.points {
            self.corner(ball, *point, color);
        }
        let faces = round.faces.iter().flatten();
        self.indices.extend(faces.map(|corner| first + corner));
    }

    fn corner(&mut self, ball: &Shape, toward: Vec3, color: Color32) {
        self.positions.push(ball.at(toward).to_array());
        self.normals.push(ball.normal(toward).to_array());
        self.colors.push(color);
    }

    /// Sectors about `pole`, twice around so that each side shows the parts as they are.
    fn sectors(&mut self, ball: &Shape, pole: Vec3, parts: &[(Color32, f32)]) {
        const RISE: u32 = 14;
        let [one, two] = beside(pole);
        let mut start = 0.0;
        for (color, part) in parts.iter().chain(parts) {
            let wide = 0.5 * TAU * part;
            let steps = (wide / TAU * 32.0).ceil().max(1.0) as u32;
            let first = self.positions.len() as u32;
            for step in 0..=steps {
                let (sin, cos) = (start + wide * step as f32 / steps as f32).sin_cos();
                let out = one * cos + two * sin;
                for rise in 0..=RISE {
                    let (up, side) = (0.5 * TAU * rise as f32 / RISE as f32).sin_cos();
                    self.corner(ball, out * up + pole * side, *color);
                }
            }
            for step in 0..steps {
                for rise in 0..RISE {
                    let own = first + step * (RISE + 1) + rise;
                    let next = own + RISE + 1;
                    (self.indices).extend([own, own + 1, next + 1, own, next + 1, next]);
                }
            }
            start += wide;
        }
    }

    fn arrow(&mut self, [from, to]: [Vec3; 2], color: Color32) {
        let whole = to - from;
        let along = whole.normalized();
        let point = (0.4 * whole.length()).min(0.45);
        // A short arrow is as thin as it is short.
        let wide = POINT * point / 0.45;
        let foot = to - along * point;
        self.stick([from, foot], SHAFT * point / 0.45, color);
        let [one, two] = beside(along);
        let first = self.positions.len() as u32;
        for side in 0..SIDES {
            let (sin, cos) = (TAU * side as f32 / SIDES as f32).sin_cos();
            let out = one * cos + two * sin;
            let slope = (out * point + along * wide).normalized();
            for (at, normal) in [
                (foot + out * wide, slope),
                (to, slope),
                (foot + out * wide, along * -1.0),
            ] {
                self.positions.push(at.to_array());
                self.normals.push(normal.to_array());
                self.colors.push(color);
            }
            let (this, next) = (first + 3 * side, first + 3 * ((side + 1) % SIDES));
            self.indices.extend([this, next, this + 1]);
            self.indices.extend([first + 2, next + 2, this + 2]);
        }
    }

    /// Without its ends, which are inside of balls or of the other half.
    fn stick(&mut self, [from, to]: [Vec3; 2], radius: f32, color: Color32) {
        let [one, two] = beside((to - from).normalized());
        let first = self.positions.len() as u32;
        for side in 0..SIDES {
            let (sin, cos) = (TAU * side as f32 / SIDES as f32).sin_cos();
            let out = one * cos + two * sin;
            for end in [from, to] {
                self.positions.push((end + out * radius).to_array());
                self.normals.push(out.to_array());
                self.colors.push(color);
            }
            let (this, next) = (first + 2 * side, first + 2 * ((side + 1) % SIDES));
            (self.indices).extend([this, next, next + 1, this, next + 1, this + 1]);
        }
    }
}

fn point(place: [f64; 3]) -> Vec3 {
    Vec3::from_array(place.map(|x| x as f32))
}

/// Two directions at right angles to one and to each other.
fn beside(along: Vec3) -> [Vec3; 2] {
    let other = match along.x.abs() < 0.8 {
        true => Vec3::new(1.0, 0.0, 0.0),
        false => Vec3::new(0.0, 1.0, 0.0),
    };
    let one = along.cross(other).normalized();
    [one, along.cross(one)]
}

/// A ball or an ellipsoid.
struct Shape {
    centre: Vec3,
    /// Direction and length.
    half: [(Vec3, f32); 3],
}

impl Shape {
    fn of(ball: &Ball) -> Self {
        Self {
            centre: point(ball.place),
            half: (ball.half).map(|own| (point(own).normalized(), point(own).length())),
        }
    }

    /// Of the surface; a ball has it in the direction `toward`.
    fn at(&self, toward: Vec3) -> Vec3 {
        let each = self.half.map(|(own, long)| own * (own.dot(toward) * long));
        self.centre + each[0] + each[1] + each[2]
    }

    fn normal(&self, toward: Vec3) -> Vec3 {
        let each = self.half.map(|(own, long)| own * (own.dot(toward) / long));
        (each[0] + each[1] + each[2]).normalized()
    }

    /// How far along the ray, in lengths of `along`, it goes in.
    fn met(&self, from: Vec3, along: Vec3) -> Option<f32> {
        let round = |v: Vec3| Vec3::from_array(self.half.map(|(own, long)| own.dot(v) / long));
        let (from, along) = (round(from - self.centre), round(along));
        let (square, half) = (along.dot(along), from.dot(along));
        let root = half * half - square * (from.dot(from) - 1.0);
        (root >= 0.0).then(|| (-half - root.sqrt()) / square)
    }
}

impl Mesh {
    fn item(self) -> Mesh3D {
        Mesh3D::new().with_data(
            &self.positions,
            MeshColor::PerVertex(self.colors),
            Some(&self.normals),
            MeshDrawMode::Triangles,
            Some(&self.indices),
        )
    }
}

/// The three cuts through the half axes of an ellipsoid.
fn outline(lines: &mut Scene3dGeometry, shape: &Shape) {
    const PARTS: u32 = 32;
    for (one, two) in [(0, 1), (1, 2), (2, 0)] {
        let at = |part: u32| {
            let (sin, cos) = (TAU * part as f32 / PARTS as f32).sin_cos();
            let on = shape.at(shape.half[one].0 * cos + shape.half[two].0 * sin);
            (shape.centre + (on - shape.centre) * 1.01).to_array()
        };
        for part in 0..PARTS {
            lines.add_wide_line(at(part), at(part + 1), Color32::from_gray(40), 1.0, true);
        }
    }
}

fn ring(lines: &mut Scene3dGeometry, centre: Vec3, radius: f32, color: Color32) {
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    const PARTS: u32 = 48;
    for (one, two) in [(0, 1), (1, 2), (2, 0)] {
        let at = |part: u32| {
            let (sin, cos) = (TAU * part as f32 / PARTS as f32).sin_cos();
            (centre + (axes[one] * cos + axes[two] * sin) * radius).to_array()
        };
        for part in 0..PARTS {
            lines.add_wide_line(at(part), at(part + 1), color, 2.0, true);
        }
    }
}

impl Scene {
    /// Two scenes of a program that are there at a time have two numbers.
    pub fn new(render: &RenderState, number: Scene3dId) -> Self {
        let mut widget = SceneWidget::new(render, number);
        widget.set_box_visible(render, false);
        widget.set_orientation_indicator_visible(false);
        widget.set_projection(SceneProjection::Orthographic);
        Self {
            widget,
            render: render.clone(),
            empty: true,
            cells: [0; 3],
            reach: Vec::new(),
            middle: Vec3::new(0.0, 0.0, 0.0),
            fitted: None,
            shown: false,
            panes: Vec::new(),
            drawn: None,
        }
    }

    pub fn show(&mut self, ui: &mut Ui) -> Response {
        let area = ui.available_size() * ui.ctx().pixels_per_point();
        let area = (area.x.max(1.0), area.y.max(1.0));
        if self.fitted.is_some_and(|size| size != area) {
            self.widget.camera_mut().set_size(area);
            self.fit();
        }
        self.sort();
        self.widget.camera_mut().set_size(area);
        let before = self.widget.camera().matrix();
        let response = self.widget.show(ui);
        if !std::mem::replace(&mut self.shown, true) {
            // The widget has just set the view that it starts with.
            self.fit();
            ui.ctx().request_repaint();
        } else if self.widget.camera().matrix() != before {
            self.fitted = None;
            ui.ctx().request_repaint();
        }
        response
    }

    /// Makes what is there fill the picture, seen as it is.
    fn fit(&mut self) {
        self.widget.reset_camera();
        let camera = self.widget.camera_mut();
        let (width, height) = camera.size();
        let view = camera.extrinsic.matrix();
        // It turns about the middle of the cells, which stays in the middle of the picture.
        let flat = |at: Vec3| {
            let at = view.transform_point(at, false);
            [at.x, at.y]
        };
        let middle = flat(self.middle);
        let mut half = [1.0e-3_f32; 2];
        for (at, by) in &self.reach {
            for (half, (at, middle)) in half.iter_mut().zip(flat(*at).into_iter().zip(middle)) {
                *half = half.max((at - middle).abs() + by);
            }
        }
        let Projection::Orthographic(own) = &mut camera.intrinsic else {
            return;
        };
        let edge = EDGE.min(0.2 * width.min(height));
        // Å in a pixel
        let scale = (half[0] / (0.5 * width - edge)).max(half[1] / (0.5 * height - edge));
        let [x, y] = middle;
        let (wide, high) = (0.5 * scale * width, 0.5 * scale * height);
        let [left, right, bottom, top] = [x - wide, x + wide, y - high, y + high];
        own.set_clipping(left, right, bottom, top);
        self.fitted = Some((width, height));
    }

    /// Faces that one sees through are drawn from the far ones to the near ones.
    fn sort(&mut self) {
        if self.panes.is_empty() {
            return;
        }
        let view = self.widget.camera().extrinsic.matrix();
        let turned = view.transform_dir(Vec3::new(1.0, 0.0, 0.0)).z;
        let turned = Vec3::new(
            turned,
            view.transform_dir(Vec3::new(0.0, 1.0, 0.0)).z,
            view.transform_dir(Vec3::new(0.0, 0.0, 1.0)).z,
        );
        // The eye looks along −z of the view.
        let eye = turned.normalized();
        if let Some((item, of)) = self.drawn {
            if (of - eye).length() < 1.0e-4 {
                return;
            }
            self.widget.tree_mut().remove(item);
        }
        self.panes
            .sort_by(|a, b| a.middle.dot(eye).total_cmp(&b.middle.dot(eye)));
        let mut mesh = Mesh::default();
        for pane in &self.panes {
            let normal = match pane.out.dot(eye) < 0.0 {
                true => pane.out * -1.0,
                false => pane.out,
            };
            let first = mesh.positions.len() as u32;
            for at in std::iter::once(&pane.middle).chain(&pane.ring) {
                mesh.positions.push(at.to_array());
                mesh.normals.push(normal.to_array());
                mesh.colors.push(pane.color);
            }
            let count = pane.ring.len() as u32;
            for own in 0..count {
                let corners = [0, 1 + own, 1 + (own + 1) % count];
                mesh.indices.extend(corners.map(|corner| first + corner));
            }
        }
        self.drawn = Some((self.widget.add_item(mesh.item()), eye));
    }

    /// The view stays where a person turned it, but for the first structure.
    pub fn fill(&mut self, structure: &Structure, picked: Option<usize>, dark: bool) {
        let ink = match dark {
            true => Color32::from_gray(225),
            false => Color32::from_gray(40),
        };
        let paper = match dark {
            true => Color32::from_gray(27),
            false => Color32::WHITE,
        };
        self.widget.set_background(paper);
        let root = self.widget.tree().root();
        self.widget.tree_mut().clear(root);

        let few = structure.balls.len() <= MANY;
        let round = round(if few { 2 } else { 1 });
        let mut mesh = Mesh::default();
        let mut lines = Scene3dGeometry::default();
        self.reach.clear();
        self.panes.clear();
        self.drawn = None;
        let color = |element: &str| {
            let mut all = structure.elements.iter();
            let own = all.find(|own| own.name == element);
            own.map_or(EMPTY, |own| {
                let [r, g, b] = own.color;
                Color32::from_rgb(r, g, b)
            })
        };
        let clear = |color: Color32| {
            Color32::from_rgba_unmultiplied(color.r(), color.g(), color.b(), CLEAR)
        };
        let pole = point(structure.axes[2]).normalized();
        let mut largest = 0.0_f32;
        for (number, ball) in structure.balls.iter().enumerate() {
            if ball.covered {
                continue;
            }
            let (shape, radius) = (Shape::of(ball), ball.reach() as f32);
            let whole: f64 = ball.shares.iter().map(|own| own.1).sum();
            if ball.shares.len() > 1 || whole < 0.995 {
                let part = |own: f64| (own / whole.max(1.0)) as f32;
                let shares = ball.shares.iter();
                let mut parts: Vec<(Color32, f32)> = shares
                    .map(|(element, own)| (color(element), part(*own)))
                    .collect();
                parts.push((EMPTY, part((1.0 - whole).max(0.0))));
                parts.retain(|own| own.1 > 0.0);
                mesh.sectors(&shape, pole, &parts);
            } else {
                mesh.ball(&round, &shape, color(&ball.element));
            }
            self.reach.push((shape.centre, radius));
            largest = largest.max(radius);
            let [long, short, _] = shape.half.map(|own| own.1);
            if few && (long - short).abs() > 1.0e-4 {
                outline(&mut lines, &shape);
            }
            if picked == Some(number) {
                ring(&mut lines, shape.centre, radius * 1.12, ink);
            }
        }
        for bond in &structure.bonds {
            let [one, two] = bond.ends.map(|end| &structure.balls[end]);
            let along = [0, 1, 2].map(|i| two.place[i] - one.place[i]);
            // The colors change in the middle of what is seen of it.
            let half = 0.5 + 0.5 * (one.toward(along) - two.toward(along)) / bond.length;
            let [from, to] = [one, two].map(|ball| point(ball.place));
            let middle = from + (to - from) * half as f32;
            mesh.stick([from, middle], STICK, color(&one.element));
            mesh.stick([middle, to], STICK, color(&two.element));
        }
        for own in &structure.pointers {
            let ends = [own.from, own.to].map(point);
            mesh.arrow(ends, arrow_color(own.shows));
            self.reach.extend(ends.map(|end| (end, POINT)));
        }
        for own in &structure.envelopes {
            let points: Vec<Vec3> = own.points.iter().map(|at| point(*at)).collect();
            let hue = arrow_color(Arrows::Moments);
            let middle = points
                .iter()
                .fold(Vec3::new(0.0, 0.0, 0.0), |all, at| all + *at)
                * (1.0 / points.len() as f32);
            for (at, next) in points.iter().zip(points.iter().cycle().skip(1)) {
                lines.add_wide_line(at.to_array(), next.to_array(), hue, 1.5, true);
            }
            self.reach.extend(points.iter().map(|at| (*at, 0.0)));
            // A cone about the atom, or a flat area when the moments have no common part.
            let flat = (middle - point(own.middle)).length() < 1.0e-3;
            let top = if flat { middle } else { point(own.middle) };
            for (at, next) in points.iter().zip(points.iter().cycle().skip(1)) {
                let out = (*at - top).cross(*next - top);
                self.panes.push(Pane {
                    middle: top,
                    ring: vec![*at, *next],
                    out: out.normalized(),
                    color: clear(hue),
                });
            }
        }
        for own in &structure.polyhedra {
            let centre = &structure.balls[own.centre];
            let hue = color(&centre.element);
            for face in &own.faces {
                let ring: Vec<Vec3> = (face.iter())
                    .map(|corner| point(structure.balls[*corner].place))
                    .collect();
                let middle = ring
                    .iter()
                    .fold(Vec3::new(0.0, 0.0, 0.0), |all, at| all + *at)
                    * (1.0 / ring.len() as f32);
                for (at, next) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                    lines.add_wide_line(at.to_array(), next.to_array(), hue, 1.5, true);
                }
                let out = (ring[0] - middle).cross(ring[1] - middle).normalized();
                let color = clear(hue);
                self.panes.push(Pane {
                    middle,
                    ring,
                    out,
                    color,
                });
            }
        }
        let corner = |x: [usize; 3]| point(structure.place(x.map(|x| x as f64)));
        let grey = Color32::from_gray(if dark { 150 } else { 110 });
        let [a, b, c] = structure.cells;
        for x in 0..=a {
            for y in 0..=b {
                for z in 0..=c {
                    let from = [x, y, z];
                    self.reach.push((corner(from), 0.0));
                    for (axis, own) in AXES.iter().enumerate() {
                        let mut to = from;
                        to[axis] += 1;
                        if to[axis] > structure.cells[axis] {
                            continue;
                        }
                        let color = if from == [0; 3] { *own } else { grey };
                        let ends = [from, to].map(|end| corner(end).to_array());
                        lines.add_wide_line(ends[0], ends[1], color, 2.0, true);
                    }
                }
            }
        }
        for (axis, (name, color)) in ["a", "b", "c"].iter().zip(AXES).enumerate() {
            let mut end = [0; 3];
            end[axis] = 1;
            let end = corner(end);
            // Beside the edge if it goes on into the next cell.
            let at = match structure.cells[axis] {
                1 => end + end.normalized() * (largest + 0.35),
                _ => {
                    let others = (0..3).filter(|other| *other != axis);
                    let out = others.fold(Vec3::new(0.0, 0.0, 0.0), |all, other| {
                        all - point(structure.axes[other]).normalized()
                    });
                    end * 0.5 + out.normalized() * 0.6
                }
            };
            lines.add_text(at.to_array(), name, 18.0, color);
            self.reach.push((at, 0.0));
        }

        self.widget.add_item(mesh.item());
        self.widget.add_item(GeometryItem::new(lines));
        // The cells turn about their middle.
        self.middle = corner(structure.cells) * 0.5;
        let mut half = [0.0_f32; 3];
        for (at, by) in &self.reach {
            for (half, from) in half.iter_mut().zip((*at - self.middle).to_array()) {
                *half = half.max(from.abs() + by);
            }
        }
        let half = Vec3::from_array(half);
        let bounds = (self.middle - half, self.middle + half);
        let cells = std::mem::replace(&mut self.cells, structure.cells);
        if std::mem::take(&mut self.empty) {
            self.widget.set_bounds(&self.render, bounds);
            self.look(structure, None);
        } else {
            self.widget.set_bounds_keep_view(&self.render, bounds);
            if cells != structure.cells {
                self.fit();
            }
        }
    }

    /// The next structure is brought into view as if it were the first.
    pub fn anew(&mut self) {
        self.empty = true;
    }

    /// `None` for a little beside a, with c up.
    pub fn look(&mut self, structure: &Structure, along: Option<Along>) {
        let (eye, up) = match along {
            Some(along) => {
                let (eye, up) = structure.eye(along);
                (point(eye), point(up))
            }
            None => {
                let star = |along| point(structure.eye(along).0).normalized();
                let eye = star(Along::AStar) + star(Along::BStar) * 0.38 + star(Along::CStar) * 0.3;
                (eye, point(structure.axes[2]))
            }
        };
        let camera = self.widget.camera_mut();
        camera.extrinsic.set_orientation(Some(eye * -1.0), Some(up));
        self.fit();
    }

    /// The ball under a point of the widget, both in the same units.
    pub fn pick(
        &mut self,
        structure: &Structure,
        at: (f32, f32),
        size: (f32, f32),
    ) -> Option<usize> {
        let (x, y) = window_to_ndc(at, size);
        let back = self.widget.camera().matrix().inverse()?;
        let [from, to] = [-1.0, 1.0].map(|z| back.transform_point(Vec3::new(x, y, z), true));
        let balls = structure.balls.iter().enumerate();
        balls
            .filter(|(_, ball)| !ball.covered)
            .filter_map(|(number, ball)| Some((number, Shape::of(ball).met(from, to - from)?)))
            .min_by(|(_, one), (_, two)| one.total_cmp(two))
            .map(|(number, _)| number)
    }

    pub fn png(&mut self, [width, height]: [u32; 2]) -> Result<Vec<u8>, String> {
        self.sort();
        let pixels = self.widget.snapshot(&self.render, (width, height));
        let pixels = pixels.ok_or("the graphics card did not give the picture")?;
        encode_png(&pixels, width, height).map_err(|error| error.to_string())
    }
}

/// Draws beside the window, whose own view stays as it is.
pub fn painter(render: &RenderState) -> Painter {
    let (render, one) = (render.clone(), Mutex::new(()));
    Arc::new(move |structure: &Structure, sight: Sight| {
        let _one = one.lock().unwrap_or_else(PoisonError::into_inner);
        let mut scene = Scene::new(&render, FOR_CLIENTS);
        let [width, height] = sight.size;
        let size = (width as f32, height as f32);
        scene.widget.camera_mut().set_size(size);
        scene.fill(structure, None, false);
        scene.look(structure, sight.along);
        scene.png(sight.size)
    })
}
