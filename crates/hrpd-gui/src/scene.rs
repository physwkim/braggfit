//! Draws a structure in 3D, in the window and into a picture for a client.

use std::f32::consts::TAU;
use std::sync::{Arc, Mutex, PoisonError};

use eframe::egui::Color32;
use eframe::egui_wgpu::RenderState;
use hrpd_mcp::structure::{Along, Painter, Sight, Structure};
use rsplot::{
    GeometryItem, Mesh3D, MeshColor, MeshDrawMode, Scene3dGeometry, Scene3dId, SceneProjection,
    SceneWidget, Vec3, encode_png, window_to_ndc,
};

/// Numbers of the scenes.
pub const IN_WINDOW: Scene3dId = 0x4_8000;
const FOR_CLIENTS: Scene3dId = 0x4_9000;

/// Å
const STICK: f32 = 0.08;
const SIDES: u32 = 12;
/// Of the axes, in the order a, b, c.
const AXES: [Color32; 3] = [
    Color32::from_rgb(214, 64, 60),
    Color32::from_rgb(46, 150, 70),
    Color32::from_rgb(66, 104, 220),
];

pub struct Scene {
    widget: SceneWidget,
    render: RenderState,
    empty: bool,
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

fn round() -> Round {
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
    for _ in 0..2 {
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
    fn ball(&mut self, round: &Round, centre: Vec3, radius: f32, color: Color32) {
        let first = self.positions.len() as u32;
        for point in &round.points {
            self.positions.push((centre + *point * radius).to_array());
            self.normals.push(point.to_array());
            self.colors.push(color);
        }
        let faces = round.faces.iter().flatten();
        self.indices.extend(faces.map(|corner| first + corner));
    }

    /// Without its ends, which are inside of balls or of the other half.
    fn stick(&mut self, [from, to]: [Vec3; 2], color: Color32) {
        let along = (to - from).normalized();
        let beside = match along.x.abs() < 0.8 {
            true => Vec3::new(1.0, 0.0, 0.0),
            false => Vec3::new(0.0, 1.0, 0.0),
        };
        let one = along.cross(beside).normalized();
        let two = along.cross(one);
        let first = self.positions.len() as u32;
        for side in 0..SIDES {
            let (sin, cos) = (TAU * side as f32 / SIDES as f32).sin_cos();
            let out = one * cos + two * sin;
            for end in [from, to] {
                self.positions.push((end + out * STICK).to_array());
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
        }
    }

    pub fn widget(&mut self) -> &mut SceneWidget {
        &mut self.widget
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

        let round = round();
        let mut mesh = Mesh::default();
        let mut lines = Scene3dGeometry::default();
        let mut low = Vec3::new(f32::MAX, f32::MAX, f32::MAX);
        let mut high = low * -1.0;
        let mut largest = 0.0_f32;
        let mut reach = |at: Vec3, by: f32| {
            low = Vec3::new(
                low.x.min(at.x - by),
                low.y.min(at.y - by),
                low.z.min(at.z - by),
            );
            high = Vec3::new(
                high.x.max(at.x + by),
                high.y.max(at.y + by),
                high.z.max(at.z + by),
            );
        };
        let look = |ball: usize| {
            let ball = &structure.balls[ball];
            let element = structure.element(ball);
            let [r, g, b] = element.color;
            let color = Color32::from_rgb(r, g, b);
            (point(ball.place), element.radius as f32, color)
        };
        for number in 0..structure.balls.len() {
            if structure.balls[number].covered {
                continue;
            }
            let (centre, radius, color) = look(number);
            mesh.ball(&round, centre, radius, color);
            reach(centre, radius);
            largest = largest.max(radius);
            if picked == Some(number) {
                ring(&mut lines, centre, radius * 1.12, ink);
            }
        }
        for bond in &structure.bonds {
            let [one, two] = bond.ends.map(look);
            // The colors change in the middle of what is seen of it.
            let half = 0.5 + 0.5 * (one.1 - two.1) / bond.length as f32;
            let middle = one.0 + (two.0 - one.0) * half;
            mesh.stick([one.0, middle], one.2);
            mesh.stick([middle, two.0], two.2);
        }
        let corner =
            |x: usize| point(structure.place([x & 1, x >> 1 & 1, x >> 2].map(|x| x as f64)));
        let grey = Color32::from_gray(if dark { 150 } else { 110 });
        for from in 0..8_usize {
            reach(corner(from), 0.0);
            for (axis, own) in AXES.iter().enumerate() {
                if from >> axis & 1 == 0 {
                    let color = if from == 0 { *own } else { grey };
                    let ends = [from, from | 1 << axis].map(|end| corner(end).to_array());
                    lines.add_wide_line(ends[0], ends[1], color, 2.0, true);
                }
            }
        }
        for (axis, (name, color)) in ["a", "b", "c"].iter().zip(AXES).enumerate() {
            let end = corner(1 << axis);
            let at = end + end.normalized() * (largest + 0.5);
            lines.add_text(at.to_array(), name, 18.0, color);
        }

        let balls = Mesh3D::new().with_data(
            &mesh.positions,
            MeshColor::PerVertex(mesh.colors),
            Some(&mesh.normals),
            MeshDrawMode::Triangles,
            Some(&mesh.indices),
        );
        self.widget.add_item(balls);
        self.widget.add_item(GeometryItem::new(lines));
        // The cell turns about its middle, which is also the middle of the picture.
        let middle = corner(7) * 0.5;
        let half = |i: usize| {
            let [low, high, middle] = [low, high, middle].map(|at| at.to_array()[i]);
            (high - middle).max(middle - low)
        };
        let half = Vec3::new(half(0), half(1), half(2));
        let bounds = (middle - half, middle + half);
        if std::mem::take(&mut self.empty) {
            self.widget.set_bounds(&self.render, bounds);
            self.look(structure, None);
        } else {
            self.widget.set_bounds_keep_view(&self.render, bounds);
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
        self.widget.reset_camera();
    }

    /// The ball under a point of the widget, both in the same units.
    pub fn pick(
        &mut self,
        structure: &Structure,
        at: (f32, f32),
        size: (f32, f32),
    ) -> Option<usize> {
        let hit = self.widget.pick(window_to_ndc(at, size))?.position;
        let from = |ball: usize| (point(structure.balls[ball].place) - hit).length();
        let balls = 0..structure.balls.len();
        balls
            .filter(|ball| {
                let ball = &structure.balls[*ball];
                !ball.covered
                    && (point(ball.place) - hit).length()
                        < 1.05 * structure.element(ball).radius as f32
            })
            .min_by(|a, b| from(*a).total_cmp(&from(*b)))
    }

    pub fn png(&mut self, [width, height]: [u32; 2]) -> Result<Vec<u8>, String> {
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
