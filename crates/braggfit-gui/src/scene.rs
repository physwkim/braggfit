//! Draws a structure or a Brillouin zone in 3D, in the window and into a picture for a client.

use std::f32::consts::TAU;
use std::sync::{Arc, Mutex, PoisonError};

use braggfit_mcp::drawing::Arrows;
use braggfit_mcp::structure::{
    Along, Ball, Eye, Painter, Shown, Sight, Structure, cross, length, place, seen,
};
use braggfit_project::zone::Zone;
use eframe::egui::{Color32, Response, Ui};
use eframe::egui_wgpu::RenderState;
use rsplot::{
    GeometryItem, ItemId, Mesh3D, MeshColor, MeshDrawMode, Projection, Scene3dGeometry, Scene3dId,
    SceneProjection, SceneWidget, Vec3, encode_png, isosurface, window_to_ndc,
};

/// Numbers of the scenes.
pub const IN_WINDOW: Scene3dId = 0x4_8000;
const FOR_CLIENTS: Scene3dId = 0x4_9000;
pub const ZONE_IN_WINDOW: Scene3dId = 0x4_A000;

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
/// Of the surfaces of a map: more are not turned smoothly.
const MOST_FACES: usize = 400_000;
/// A picture that is saved against the window.
const LARGER: f32 = 2.0;
/// Pixels
const LARGEST_SIDE: f32 = 8000.0;
const VEIL: u8 = 150;
/// Above and below 0, and what an ion meets: Okabe & Ito (2008).
const ABOVE: [u8; 3] = [240, 228, 66];
const BELOW: [u8; 3] = [86, 180, 233];
const WAYS: [u8; 3] = [0, 158, 115];
/// Pixels between the structure and the edge of the picture.
const EDGE: f32 = 16.0;
/// From the middle of a zone to its farthest corner, in the lengths that a structure has in Å.
const ZONE: f64 = 5.0;
const PANE: Color32 = Color32::from_rgba_unmultiplied_const(120, 150, 190, 38);
/// Okabe & Ito (2008).
const SPECIAL_LINE: Color32 = Color32::from_rgb(0, 114, 178);
pub const VECTOR: Color32 = Color32::from_rgb(213, 94, 0);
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
    range: [[f64; 2]; 3],
    /// What has to be in the picture: middles and radii.
    reach: Vec<(Vec3, f32)>,
    /// Of what is drawn.
    middle: Vec3,
    /// The size of the area that the structure fills; `None` once a person has moved the view.
    fitted: Option<(f32, f32)>,
    shown: bool,
    clear: Clear,
    /// Pixels of the picture for one of the window.
    scale: f32,
    /// The item that they make, and the direction of view that it is for.
    drawn: Option<(ItemId, Vec3)>,
}

/// Faces that one sees through.
#[derive(Default)]
struct Clear {
    mesh: Mesh,
    /// By which each triangle is before or behind others; those of one flat face are as one.
    depths: Vec<Vec3>,
    /// Only those that look away from the eye: a face hides the letters behind it.
    behind: bool,
}

impl Clear {
    /// A flat face; `ring` goes around it.
    fn pane(&mut self, middle: Vec3, ring: &[Vec3], out: Vec3, color: Color32) {
        let mesh = &mut self.mesh;
        let (first, count) = (mesh.positions.len() as u32, ring.len() as u32);
        for at in std::iter::once(&middle).chain(ring) {
            mesh.positions.push(at.to_array());
            mesh.normals.push(out.to_array());
            mesh.colors.push(color);
        }
        // Two points make one triangle with the middle.
        for own in 0..if count == 2 { 1 } else { count } {
            let corners = [0, 1 + own, 1 + (own + 1) % count];
            mesh.indices.extend(corners.map(|corner| first + corner));
            self.depths.push(middle);
        }
    }

    fn shell(&mut self, shell: &Shell, light: u8) {
        let first = self.mesh.positions.len() as u32;
        let mesh = &mut self.mesh;
        mesh.positions.extend(&shell.positions);
        mesh.normals.extend(&shell.normals);
        let [r, g, b] = shell.color;
        let color = Color32::from_rgba_unmultiplied(r, g, b, light);
        mesh.colors
            .extend(std::iter::repeat_n(color, shell.positions.len()));
        mesh.indices
            .extend(shell.indices.iter().map(|own| first + own));
        let middles = shell.indices.as_chunks::<3>().0.iter().map(|corners| {
            let [a, b, c] = corners.map(|own| Vec3::from_array(shell.positions[own as usize]));
            (a + b + c) * (1.0 / 3.0)
        });
        self.depths.extend(middles);
    }

    /// The far ones first, each lit on the side that is seen.
    fn seen_from(&self, eye: Vec3) -> Mesh {
        let triangles = self.mesh.indices.as_chunks::<3>().0;
        let away = |own: u32| {
            let corner = triangles[own as usize][0];
            Vec3::from_array(self.mesh.normals[corner as usize]).dot(eye) < 0.0
        };
        let mut order: Vec<(f32, u32)> = (self.depths.iter().zip(0..))
            .filter(|(_, own)| !self.behind || away(*own))
            .map(|(at, own)| (at.dot(eye), own))
            .collect();
        // Triangles of one face are at one depth and stay together.
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let normals = self.mesh.normals.iter().map(|own| {
            let out = Vec3::from_array(*own);
            if out.dot(eye) < 0.0 {
                (out * -1.0).to_array()
            } else {
                *own
            }
        });
        Mesh {
            positions: self.mesh.positions.clone(),
            normals: normals.collect(),
            colors: self.mesh.colors.clone(),
            indices: (order.iter())
                .flat_map(|(_, own)| triangles[*own as usize])
                .collect(),
        }
    }
}

/// Where a map has one value.
#[derive(Clone, Debug, PartialEq)]
pub struct Shell {
    /// Å
    pub positions: Vec<[f32; 3]>,
    /// To where the values are lower.
    pub normals: Vec<[f32; 3]>,
    indices: Vec<u32>,
    pub color: [u8; 3],
}

/// `both` for a map that has values on both sides of 0.
pub fn shell_color(both: bool, level: f64) -> [u8; 3] {
    match (both, level < 0.0) {
        (true, false) => ABOVE,
        (true, true) => BELOW,
        (false, _) => WAYS,
    }
}

/// Those of the map of a structure; takes a while for a large map.
pub fn shells(structure: &Structure) -> Result<Vec<Shell>, String> {
    let Some(own) = &structure.surface else {
        return Ok(Vec::new());
    };
    if own.levels().next().is_none() {
        return Ok(Vec::new());
    }
    let cut = own.map.cut(structure.range)?;
    let [a, b, c] = &cut.along;
    let origin = point(structure.place([0.0; 3]));
    let axes = structure.axes.map(point);
    let stars = [
        axes[1].cross(axes[2]),
        axes[2].cross(axes[0]),
        axes[0].cross(axes[1]),
    ];
    let mut found = Vec::new();
    let mut count = 0;
    for level in own.levels() {
        let made = isosurface(&cut.values, c.len(), b.len(), a.len(), level as f32, true);
        let Some((positions, normals, indices)) = made else {
            continue;
        };
        count += indices.len() / 3;
        if count > MOST_FACES {
            return Err(format!(
                "the surface has more than {MOST_FACES} faces: draw fewer cells, another level, \
                 or make the map with a longer step"
            ));
        }
        // Where it is between two points of the grid, which are nearer at the edges of the cut.
        let at = |along: &[f64], own: f32| {
            let first = (own.max(0.0) as usize).min(along.len() - 2);
            let step = along[first + 1] - along[first];
            (along[first] + step * f64::from(own - first as f32), step)
        };
        let placed = positions.iter().zip(&normals).map(|(own, out)| {
            let [(x, dx), (y, dy), (z, dz)] = [at(a, own[2]), at(b, own[1]), at(c, own[0])];
            let place = axes[0] * x as f32 + axes[1] * y as f32 + axes[2] * z as f32;
            let out = stars[0] * (out[2] / dx as f32)
                + stars[1] * (out[1] / dy as f32)
                + stars[2] * (out[0] / dz as f32);
            ((origin + place).to_array(), out.normalized().to_array())
        });
        let (positions, normals) = placed.unzip();
        found.push(Shell {
            positions,
            normals,
            indices,
            color: shell_color(own.map.both(), level),
        });
    }
    Ok(found)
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

/// The axes of the cell in the frame of the picture of its zone.
#[must_use]
pub fn cell_of(zone: &Zone) -> [[f64; 3]; 3] {
    let [a, b, c] = zone.shape.axes;
    [cross(b, c), cross(c, a), cross(a, b)]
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
fn outline(lines: &mut Scene3dGeometry, shape: &Shape, width: f32) {
    const PARTS: u32 = 32;
    for (one, two) in [(0, 1), (1, 2), (2, 0)] {
        let at = |part: u32| {
            let (sin, cos) = (TAU * part as f32 / PARTS as f32).sin_cos();
            let on = shape.at(shape.half[one].0 * cos + shape.half[two].0 * sin);
            (shape.centre + (on - shape.centre) * 1.01).to_array()
        };
        for part in 0..PARTS {
            lines.add_wide_line(at(part), at(part + 1), Color32::from_gray(40), width, true);
        }
    }
}

/// Balls with a ring, by their numbers.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Marked {
    /// The one that was clicked.
    pub picked: Option<usize>,
    pub chosen: Vec<usize>,
}

const CHOSEN: Color32 = Color32::from_rgb(220, 50, 170);

fn ring(lines: &mut Scene3dGeometry, centre: Vec3, radius: f32, color: Color32, width: f32) {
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
            lines.add_wide_line(at(part), at(part + 1), color, width, true);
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
            range: [[0.0; 2]; 3],
            scale: 1.0,
            reach: Vec::new(),
            middle: Vec3::new(0.0, 0.0, 0.0),
            fitted: None,
            shown: false,
            clear: Clear::default(),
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
        if self.clear.depths.is_empty() {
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
        let mesh = self.clear.seen_from(eye);
        self.drawn = Some((self.widget.add_item(mesh.item()), eye));
    }

    /// Takes away what was drawn; gives the color of what is written.
    fn blank(&mut self, dark: bool) -> Color32 {
        let (ink, paper) = match dark {
            true => (Color32::from_gray(225), Color32::from_gray(27)),
            false => (Color32::from_gray(40), Color32::WHITE),
        };
        self.widget.set_background(paper);
        let root = self.widget.tree().root();
        self.widget.tree_mut().clear(root);
        self.reach.clear();
        self.clear = Clear::default();
        self.drawn = None;
        ink
    }

    /// The view stays where a person turned it, but for the first structure.
    pub fn fill(&mut self, structure: &Structure, shells: &[Shell], marked: &Marked, dark: bool) {
        let scale = self.scale;
        let ink = self.blank(dark);

        let few = structure.balls.len() <= MANY;
        let round = round(if few { 2 } else { 1 });
        let mut mesh = Mesh::default();
        let mut lines = Scene3dGeometry::default();
        for shell in shells {
            self.clear.shell(shell, VEIL);
        }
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
                outline(&mut lines, &shape, scale);
            }
            if marked.chosen.contains(&number) {
                ring(&mut lines, shape.centre, radius * 1.12, CHOSEN, 3.0 * scale);
            }
            if marked.picked == Some(number) {
                ring(&mut lines, shape.centre, radius * 1.2, ink, 2.0 * scale);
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
                lines.add_wide_line(at.to_array(), next.to_array(), hue, 1.5 * scale, true);
            }
            self.reach.extend(points.iter().map(|at| (*at, 0.0)));
            // A cone about the atom, or a flat area when the moments have no common part.
            let flat = (middle - point(own.middle)).length() < 1.0e-3;
            let top = if flat { middle } else { point(own.middle) };
            for (at, next) in points.iter().zip(points.iter().cycle().skip(1)) {
                let out = (*at - top).cross(*next - top);
                let out = out.normalized();
                self.clear.pane(top, &[*at, *next], out, clear(hue));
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
                    lines.add_wide_line(at.to_array(), next.to_array(), hue, 1.5 * scale, true);
                }
                let out = (ring[0] - middle).cross(ring[1] - middle).normalized();
                let color = clear(hue);
                self.clear.pane(middle, &ring, out, color);
            }
        }
        let corner = |x: [f64; 3]| point(structure.place(x));
        let grey = Color32::from_gray(if dark { 150 } else { 110 });
        let range = structure.range;
        for x in range[0] {
            for y in range[1] {
                for z in range[2] {
                    self.reach.push((corner([x, y, z]), 0.0));
                }
            }
        }
        let lattice = range.map(|[from, to]| from.ceil() as i32..=to.floor() as i32);
        for (axis, own) in AXES.iter().enumerate() {
            let [one, two] = [(axis + 1) % 3, (axis + 2) % 3];
            let [from, to] = range[axis];
            let inside = lattice[axis].clone().map(f64::from);
            let inside = inside.filter(|at| from < *at && *at < to);
            let stops: Vec<f64> = [from].into_iter().chain(inside).chain([to]).collect();
            for first in lattice[one].clone() {
                for second in lattice[two].clone() {
                    for ends in stops.windows(2) {
                        let ends = [ends[0], ends[1]].map(|at| {
                            let mut end = [0.0; 3];
                            (end[axis], end[one], end[two]) = (at, first.into(), second.into());
                            end
                        });
                        let is_axis = [first, second] == [0; 2]
                            && ends[0][axis] >= 0.0
                            && ends[0][axis] < 1.0;
                        let color = if is_axis { *own } else { grey };
                        let ends = ends.map(|end| corner(end).to_array());
                        lines.add_wide_line(ends[0], ends[1], color, 2.0 * scale, true);
                    }
                }
            }
        }
        for (axis, (name, color)) in ["a", "b", "c"].iter().zip(AXES).enumerate() {
            let there = |other: usize| lattice[other].contains(&0);
            let [from, to] = [range[axis][0].max(0.0), range[axis][1].min(1.0)];
            if !((0..3).all(|other| other == axis || there(other)) && from < to) {
                continue;
            }
            let along = point(structure.axes[axis]);
            // Beside the edge if it goes on into the next cell.
            let at = match range[axis][1] <= 1.0 {
                true => {
                    let ball = if to == 1.0 { largest } else { 0.0 };
                    along * to as f32 + along.normalized() * (ball + 0.35)
                }
                false => {
                    let others = (0..3).filter(|other| *other != axis);
                    let out = others.fold(Vec3::new(0.0, 0.0, 0.0), |all, other| {
                        all - point(structure.axes[other]).normalized()
                    });
                    along * (0.5 * (from + to)) as f32 + out.normalized() * 0.6
                }
            };
            lines.add_text(at.to_array(), name, 18.0 * scale, color);
            self.reach.push((at, 0.0));
        }

        let before = std::mem::replace(&mut self.range, range);
        let middle = corner(range.map(|[from, to]| f64::midpoint(from, to)));
        self.finish(&structure.axes, (mesh, lines), middle, before != range);
    }

    /// Special points are balls and special lines blue, in the part of the zone that the symmetry
    /// repeats; vectors k are orange balls.
    pub fn fill_zone(&mut self, zone: &Zone, dark: bool) {
        let ink = self.blank(dark);
        let own = &zone.shape;
        let long = |k: &[f64; 3]| length(place(&own.axes, *k));
        let factor = ZONE
            / own
                .corners
                .iter()
                .map(long)
                .fold(f64::MIN_POSITIVE, f64::max);
        let at = |k: &[f64; 3]| point(place(&own.axes, *k).map(|x| factor * x));
        let scale = self.scale;
        let round = round(2);
        let mut mesh = Mesh::default();
        let mut lines = Scene3dGeometry::default();
        let corners: Vec<Vec3> = own.corners.iter().map(at).collect();
        self.reach.extend(corners.iter().map(|own| (*own, 0.0)));
        let line = |lines: &mut Scene3dGeometry, ends: [Vec3; 2], color, width: f32| {
            let [from, to] = ends.map(|end| end.to_array());
            lines.add_wide_line(from, to, color, width * scale, true);
        };
        self.clear.behind = true;
        for face in &own.faces {
            let ring: Vec<Vec3> = face.ring.iter().map(|corner| corners[*corner]).collect();
            for (from, to) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                line(&mut lines, [*from, *to], ink, 1.5);
            }
            let out = at(&face.hkl.map(f64::from));
            (self.clear).pane(out * 0.5, &ring, out.normalized(), PANE);
        }
        for (axis, (name, color)) in ["a*", "b*", "c*"].iter().zip(AXES).enumerate() {
            let along = point(own.axes[axis]).normalized();
            let through = own.faces.iter().filter_map(|face| {
                let out = at(&face.hkl.map(f64::from));
                let toward = along.dot(out);
                (toward > 1.0e-6).then(|| 0.5 * out.dot(out) / toward)
            });
            let edge = along * through.fold(f32::MAX, f32::min);
            let tip = edge + along * 1.3;
            line(&mut lines, [Vec3::new(0.0, 0.0, 0.0), edge], color, 1.0);
            mesh.arrow([edge, tip], color);
            let text = tip + along * 0.45;
            lines.add_text(text.to_array(), name, 18.0 * scale, color);
            self.reach.push((text, 0.3));
        }
        let ball = |centre: Vec3, radius: f32| {
            let half = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            Shape {
                centre,
                half: half.map(|own| (Vec3::from_array(own), radius)),
            }
        };
        // Beside a place, away from the middle of the part that is marked.
        let marked: Vec<Vec3> = own.points.iter().flat_map(|own| &own.at).map(at).collect();
        let middle = marked
            .iter()
            .fold(Vec3::new(0.0, 0.0, 0.0), |sum, own| sum + *own)
            * (1.0 / marked.len().max(1) as f32);
        let beside = |at: Vec3, by: f32| {
            let out = at - middle;
            match out.length() > 0.1 {
                true => at + out.normalized() * by,
                false => at - point(own.axes[2]).normalized() * by,
            }
        };
        for own in &own.lines {
            for ends in own.at.windows(2) {
                let ends = [at(&ends[0]), at(&ends[1])];
                line(&mut lines, ends, SPECIAL_LINE, 3.0);
                if let Some(letter) = &own.letter {
                    let text = beside((ends[0] + ends[1]) * 0.5, 0.3);
                    lines.add_text(text.to_array(), letter, 14.0 * scale, SPECIAL_LINE);
                }
            }
        }
        for own in &own.points {
            for place in own.at.iter().map(at) {
                mesh.ball(&round, &ball(place, 0.12), ink);
                if let Some(letter) = &own.letter {
                    let text = beside(place, 0.5);
                    lines.add_text(text.to_array(), letter, 17.0 * scale, ink);
                    self.reach.push((text, 0.2));
                }
            }
        }
        for own in &zone.marks {
            mesh.ball(&round, &ball(at(&own.at), 0.21), VECTOR);
        }
        self.finish(
            &cell_of(zone),
            (mesh, lines),
            Vec3::new(0.0, 0.0, 0.0),
            false,
        );
    }

    fn finish(
        &mut self,
        axes: &[[f64; 3]; 3],
        (mesh, lines): (Mesh, Scene3dGeometry),
        middle: Vec3,
        again: bool,
    ) {
        self.widget.add_item(mesh.item());
        self.widget.add_item(GeometryItem::new(lines));
        // What is drawn turns about its middle.
        self.middle = middle;
        let mut half = [0.0_f32; 3];
        for (at, by) in &self.reach {
            for (half, from) in half.iter_mut().zip((*at - self.middle).to_array()) {
                // What lies on the box itself is cut off or not as the card rounds.
                *half = half.max(from.abs() + by + 0.3);
            }
        }
        let half = Vec3::from_array(half);
        let bounds = (self.middle - half, self.middle + half);
        if std::mem::take(&mut self.empty) {
            self.widget.set_bounds(&self.render, bounds);
            self.look(axes, None);
        } else {
            self.widget.set_bounds_keep_view(&self.render, bounds);
            if again {
                self.fit();
            }
        }
    }

    /// The next structure is brought into view as if it were the first.
    pub fn anew(&mut self) {
        self.empty = true;
    }

    /// At what is drawn with these axes of its cell; `None` for a little beside a, with c up.
    pub fn look(&mut self, axes: &[[f64; 3]; 3], eye: Option<Eye>) {
        let (eye, up) = match eye {
            Some(eye) => {
                let (eye, up) = seen(axes, eye);
                (point(eye), point(up))
            }
            None => {
                let star = |along| point(seen(axes, Eye::Axis(along)).0).normalized();
                let eye = star(Along::AStar) + star(Along::BStar) * 0.38 + star(Along::CStar) * 0.3;
                (eye, point(axes[2]))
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

    /// What the window shows, larger and on white; the scene has to be filled again then.
    pub fn picture(&mut self, fill: impl FnOnce(&mut Self)) -> Result<Vec<u8>, String> {
        let (width, height) = self.widget.camera().size();
        let scale = LARGER.min(LARGEST_SIDE / width.max(height));
        self.scale = scale;
        fill(self);
        let made = self.png([width, height].map(|side| (side * scale).round().max(1.0) as u32));
        self.scale = 1.0;
        made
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
    Arc::new(move |shown: Shown<'_>, sight: Sight| {
        let _one = one.lock().unwrap_or_else(PoisonError::into_inner);
        let mut scene = Scene::new(&render, FOR_CLIENTS);
        let [width, height] = sight.size;
        let size = (width as f32, height as f32);
        scene.widget.camera_mut().set_size(size);
        match shown {
            Shown::Structure(structure) => {
                scene.fill(structure, &shells(structure)?, &Marked::default(), false);
                scene.look(&structure.axes, sight.eye);
            }
            Shown::Zone(zone) => {
                scene.fill_zone(zone, false);
                scene.look(&cell_of(zone), sight.eye);
            }
        }
        scene.png(sight.size)
    })
}
