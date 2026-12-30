//! Powder patterns by plain sums over atoms, x₄, the cross-section of a capillary and the cones of
//! diffraction. Nothing here comes from the modules that are tested.

use std::f64::consts::{LN_2, PI, TAU};

pub type Vector = [f64; 3];
pub type Matrix = [[f64; 3]; 3];

/// γr₀/2 (fm), from the constants of CODATA 2018.
const PER_MAGNETON: f64 = 1.913_042_73 * 2.817_940_326_2 / 2.0;

/// ⟨j₀⟩ of an ion that does not exist: `[A, a]` and the constant.
pub const GAUSSIANS: [[f64; 2]; 3] = [[0.45, 14.0], [0.37, 6.0], [0.2, 1.5]];
pub const CONSTANT: f64 = -0.02;

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn times(m: Matrix, v: Vector) -> Vector {
    m.map(|row| dot(row, v))
}

pub struct Cell {
    pub edges: Vector,
    /// a along x, b in the plane of x and y.
    axes: [Vector; 3],
    reciprocal: [Vector; 3],
}

impl Cell {
    pub fn new([a, b, c, alpha, beta, gamma]: [f64; 6]) -> Self {
        let [ca, cb, cg] = [alpha, beta, gamma].map(|v: f64| v.to_radians().cos());
        let sg = gamma.to_radians().sin();
        let y = (ca - cb * cg) / sg;
        let axes = [
            [a, 0.0, 0.0],
            [b * cg, b * sg, 0.0],
            [c * cb, c * y, c * (1.0 - cb * cb - y * y).sqrt()],
        ];
        let volume = dot(axes[0], cross(axes[1], axes[2]));
        let over = |i: usize, j: usize| cross(axes[i], axes[j]).map(|v| v / volume);
        Self {
            edges: [a, b, c],
            axes,
            reciprocal: [over(1, 2), over(2, 0), over(0, 1)],
        }
    }

    /// In Å⁻¹, with |q| = 1/d.
    fn scattering(&self, hkl: Vector) -> Vector {
        std::array::from_fn(|x| (0..3).map(|i| hkl[i] * self.reciprocal[i][x]).sum())
    }

    /// Of components along unit vectors parallel to the edges.
    pub fn cartesian(&self, moment: Vector) -> Vector {
        std::array::from_fn(|x| {
            (0..3)
                .map(|i| moment[i] * self.axes[i][x] / self.edges[i])
                .sum()
        })
    }

    pub fn inverse_spacing(&self, hkl: Vector) -> f64 {
        let q = self.scattering(hkl);
        dot(q, q).sqrt()
    }

    fn volume(&self) -> f64 {
        dot(self.axes[0], cross(self.axes[1], self.axes[2]))
    }

    /// Largest index of a reflection with d of `shortest`.
    fn reach(&self, shortest: f64) -> [i32; 3] {
        self.edges.map(|edge| (edge / shortest).ceil() as i32)
    }
}

#[derive(Clone, Copy)]
pub struct Atom {
    pub position: Vector,
    /// b′ and b″ (fm).
    pub length: [f64; 2],
    pub u: f64,
    /// Cartesian, in Bohr magnetons.
    pub moment: Vector,
}

/// A wave of x₄: mean, cosine and sine.
pub type Wave = [Vector; 3];

pub fn at(wave: Wave, x4: f64) -> Vector {
    let (sin, cos) = (TAU * x4).sin_cos();
    std::array::from_fn(|i| wave[0][i] + wave[1][i] * cos + wave[2][i] * sin)
}

/// Takes (r, x₄) to (`rotation` r + `translation`, `internal` x₄); `time` is −1 where it reverses
/// time.
#[derive(Clone, Copy)]
pub struct Operation {
    pub rotation: Matrix,
    pub translation: Vector,
    pub internal: f64,
    pub time: f64,
}

impl Operation {
    pub fn position(&self, r: Vector) -> Vector {
        let turned = times(self.rotation, r);
        std::array::from_fn(|i| turned[i] + self.translation[i])
    }

    /// Of components along unit vectors parallel to the edges.
    pub fn moment(&self, m: Vector, edges: Vector) -> Vector {
        let r = self.rotation;
        let determinant = dot(r[0], cross(r[1], r[2]));
        let along = times(r, std::array::from_fn(|i| m[i] / edges[i]));
        std::array::from_fn(|i| self.time * determinant * along[i] * edges[i])
    }
}

/// An atom at `position` + `shift`(x₄) with the moment `moment`(x₄), x₄ = k·r.
#[derive(Clone, Copy)]
pub struct Waving {
    pub position: Vector,
    pub length: [f64; 2],
    pub u: f64,
    /// Mean 0, in parts of the edges.
    pub shift: Wave,
    /// Along unit vectors parallel to the edges.
    pub moment: Wave,
    pub operation: Operation,
}

/// F of the nuclei and the three components of the magnetic amplitude, each complex.
type Amplitude = [[f64; 2]; 4];

/// Add `length`·e^(2πi `turns`) and the part of `moment` across q likewise.
fn add(
    sum: &mut Amplitude,
    q: Vector,
    [length, moment]: [[f64; 2]; 2],
    m: Vector,
    [weight, turns]: [f64; 2],
) {
    let (sin, cos) = (TAU * turns).sin_cos();
    let [re, im] = length;
    sum[0][0] += weight * (re * cos - im * sin);
    sum[0][1] += weight * (re * sin + im * cos);
    let along = dot(m, q) / dot(q, q);
    for i in 0..3 {
        let across = moment[0] * (m[i] - along * q[i]);
        sum[i + 1][0] += weight * across * cos;
        sum[i + 1][1] += weight * across * sin;
    }
}

/// Of an unpolarized beam.
fn square(sum: &Amplitude) -> f64 {
    sum.iter().flatten().map(|v| v * v).sum()
}

fn form(s2: f64) -> f64 {
    let gaussians = GAUSSIANS.iter().map(|[a, b]| a * (-b * s2).exp());
    PER_MAGNETON * (gaussians.sum::<f64>() + CONSTANT)
}

/// 1/d (Å⁻¹) and |F|².
pub type Reflection = [f64; 2];

/// Every reflection down to `shortest` Å of atoms that fill `cell`.
pub fn crystal(cell: &Cell, atoms: &[Atom], shortest: f64) -> Vec<Reflection> {
    let mut found = Vec::new();
    each(cell.reach(shortest), |hkl| {
        let q = cell.scattering(hkl);
        let inverse = dot(q, q).sqrt();
        if inverse == 0.0 || inverse * shortest > 1.0 {
            return;
        }
        let s2 = 0.25 * inverse * inverse;
        let form = [form(s2), 0.0];
        let mut sum = Amplitude::default();
        for atom in atoms {
            let damping = (-8.0 * PI * PI * atom.u * s2).exp();
            let turns = dot(hkl, atom.position);
            add(
                &mut sum,
                q,
                [atom.length, form],
                atom.moment,
                [damping, turns],
            );
        }
        found.push([inverse, square(&sum)]);
    });
    found
}

/// For a mean path of ℓ µm: Sabine, Acta Cryst. A44 (1988) 368, with
/// e^(−x) (I₀ + I₁)(x) as the integral over 0..π of e^(x (cos t − 1)) (1 + cos t) / π.
pub fn sabine(
    cell: &Cell,
    path_squared: f64,
    wavelength: f64,
) -> impl Fn(Reflection) -> f64 + use<> {
    const STEPS: usize = 400;
    let volume = cell.volume();
    move |[inverse, square]| {
        let s2 = (0.5 * wavelength * inverse).powi(2);
        let x = (wavelength * 1e-5 * 1e4 / volume).powi(2) * square * path_squared;
        let laue: f64 = (0..STEPS)
            .map(|i| {
                let c = (PI * (i as f64 + 0.5) / STEPS as f64).cos();
                (x * (c - 1.0)).exp() * (1.0 + c) / STEPS as f64
            })
            .sum();
        (1.0 - s2) * laue + s2 / (1.0 + x).sqrt()
    }
}

/// The correction of SHELXL.
pub fn empirical(x: f64, wavelength: f64) -> impl Fn(Reflection) -> f64 {
    move |[inverse, square]| {
        let sin = 0.5 * wavelength * inverse;
        let sin_twice = 2.0 * sin * (1.0 - sin * sin).sqrt();
        (1.0 + 0.001 * x * square * wavelength.powi(3) / sin_twice)
            .sqrt()
            .recip()
    }
}

fn each(most: [i32; 3], mut visit: impl FnMut(Vector)) {
    for h in -most[0]..=most[0] {
        for k in -most[1]..=most[1] {
            for l in -most[2]..=most[2] {
                visit([h, k, l].map(f64::from));
            }
        }
    }
}

/// Every reflection hkl + m k with |m| up to `order`. An atom in the cell at n is at
/// n + r + u(x₄) with x₄ = k·(n + r), so the sum over all cells of e^(2πi Q·r) with Q = hkl + m k
/// is e^(2πi hkl·r) times the mean over x₄ of e^(2πi (Q·u(x₄) + m x₄)): de Wolff, Acta Cryst. A30
/// (1974) 777.
pub fn modulated(
    cell: &Cell,
    wave: Vector,
    atoms: &[Waving],
    order: i32,
    shortest: f64,
) -> Vec<Reflection> {
    const STEPS: usize = 48;
    // Of every atom at every step: the place of the average, its shift and its moment.
    let steps: Vec<Vec<(f64, Vector, Vector)>> = atoms
        .iter()
        .map(|atom| {
            (0..STEPS)
                .map(|i| {
                    let x4 = i as f64 / STEPS as f64;
                    let own = atom.operation.internal * x4;
                    let shift = times(atom.operation.rotation, at(atom.shift, own));
                    let moment = atom.operation.moment(at(atom.moment, own), cell.edges);
                    (x4, shift, cell.cartesian(moment))
                })
                .collect()
        })
        .collect();
    let mut found = Vec::new();
    let most = cell.reach(shortest).map(|v| v + order);
    each(most, |hkl| {
        for m in -order..=order {
            let m = f64::from(m);
            let whole: Vector = std::array::from_fn(|i| hkl[i] + m * wave[i]);
            let q = cell.scattering(whole);
            let inverse = dot(q, q).sqrt();
            if inverse == 0.0 || inverse * shortest > 1.0 {
                continue;
            }
            let s2 = 0.25 * inverse * inverse;
            let form = [form(s2), 0.0];
            let mut sum = Amplitude::default();
            for (atom, steps) in atoms.iter().zip(&steps) {
                let damping = (-8.0 * PI * PI * atom.u * s2).exp() / STEPS as f64;
                let place = dot(hkl, atom.operation.position(atom.position));
                for &(x4, shift, moment) in steps {
                    let turns = place + dot(whole, shift) + m * x4;
                    add(&mut sum, q, [atom.length, form], moment, [damping, turns]);
                }
            }
            found.push([inverse, square(&sum)]);
        }
    });
    found
}

/// Mean over the cross-section of a cylinder of radius 1 of e^(−μR (way in + way out)).
pub fn transmission(mu_r: f64, two_theta: f64) -> f64 {
    const RINGS: usize = 300;
    const SPOKES: usize = 600;
    let (sin, cos) = two_theta.sin_cos();
    // From (x, y) to the circle along a unit vector.
    let way = |x: f64, y: f64, [u, v]: [f64; 2]| {
        let along = x * u + y * v;
        (along * along + 1.0 - x * x - y * y).sqrt() - along
    };
    let mut total = 0.0;
    for ring in 0..RINGS {
        // r = sin t, in which the ways are smooth up to the edge.
        let t = 0.5 * PI * (ring as f64 + 0.5) / RINGS as f64;
        let (r, width) = t.sin_cos();
        let step = 0.5 * PI / RINGS as f64;
        for spoke in 0..SPOKES {
            let (y, x) = (TAU * (spoke as f64 + 0.5) / SPOKES as f64).sin_cos();
            let (x, y) = (r * x, r * y);
            let path = way(x, y, [-1.0, 0.0]) + way(x, y, [cos, sin]);
            total += (-mu_r * path).exp() * r * width * step;
        }
    }
    2.0 * total / SPOKES as f64
}

pub struct Instrument {
    pub wavelength: f64,
    pub scale: f64,
    /// Gaussian variance U tan² θ + V tan θ + W (deg²).
    pub gaussian: Vector,
    /// Lorentzian FWHM X / cos θ + Y tan θ (deg).
    pub lorentzian: [f64; 2],
    pub zero: f64,
    /// Half the heights of the sample and of the detector over the radius of the diffractometer.
    pub heights: [f64; 2],
    pub mu_r: Option<f64>,
    /// b₀ + b₁ t, with t from −1 to 1 over the data.
    pub background: [f64; 2],
}

impl Instrument {
    /// At the angles `x` in degrees.
    pub fn pattern(&self, reflections: &[Reflection], x: &[f64]) -> Vec<f64> {
        let mut lines: Vec<Reflection> = reflections.to_vec();
        lines.sort_by(|a, b| a[0].total_cmp(&b[0]));
        lines.dedup_by(|next, kept| {
            let same = next[0] - kept[0] < 1e-10;
            if same {
                kept[1] += next[1];
            }
            same
        });
        let (first, last) = (x[0], x[x.len() - 1]);
        let part = lines.len().div_ceil(8).max(1);
        let parts: Vec<Vec<f64>> = std::thread::scope(|scope| {
            let work = |lines: &[Reflection]| {
                let mut y = vec![0.0; x.len()];
                for &line in lines {
                    self.line(line, x, &mut y);
                }
                y
            };
            let workers: Vec<_> = lines
                .chunks(part)
                .map(|lines| scope.spawn(move || work(lines)))
                .collect();
            workers.into_iter().map(|w| w.join().unwrap()).collect()
        });
        x.iter()
            .enumerate()
            .map(|(i, x)| {
                let t = (2.0 * x - first - last) / (last - first);
                let peaks: f64 = parts.iter().map(|y| y[i]).sum();
                self.background[0] + self.background[1] * t + peaks
            })
            .collect()
    }

    fn line(&self, [inverse, square]: Reflection, x: &[f64], y: &mut [f64]) {
        let theta = (0.5 * self.wavelength * inverse).asin();
        let (sin, cos) = theta.sin_cos();
        let tan = sin / cos;
        let mut area = self.scale * square / (sin * sin * cos);
        if let Some(mu_r) = self.mu_r {
            area *= transmission(mu_r, 2.0 * theta);
        }
        let [u, v, w] = self.gaussian;
        let gaussian = (8.0 * LN_2 * (u * tan * tan + v * tan + w)).sqrt();
        let lorentzian = self.lorentzian[0] / cos + self.lorentzian[1] * tan;
        let (fwhm, eta) = mixed(gaussian, lorentzian);
        for [place, share] in cone(2.0 * theta, self.heights) {
            let place = place.to_degrees() + self.zero;
            for (x, y) in x.iter().zip(&mut *y) {
                let z2 = ((x - place) / fwhm).powi(2);
                let round = match z2 < 60.0 {
                    true => 2.0 * (LN_2 / PI).sqrt() * (-4.0 * LN_2 * z2).exp(),
                    false => 0.0,
                };
                let wide = 2.0 / (PI * (1.0 + 4.0 * z2));
                *y += area * share * (eta * wide + (1.0 - eta) * round) / fwhm;
            }
        }
    }
}

/// Thompson, Cox & Hastings, J. Appl. Cryst. 20 (1987) 79.
fn mixed(g: f64, l: f64) -> (f64, f64) {
    let sum = g.powi(5)
        + 2.69269 * g.powi(4) * l
        + 2.42843 * g.powi(3) * l * l
        + 4.47163 * g * g * l.powi(3)
        + 0.07842 * g * l.powi(4)
        + l.powi(5);
    let fwhm = sum.powf(0.2);
    let q = l / fwhm;
    (fwhm, q * (1.36603 - 0.47719 * q + 0.11116 * q * q))
}

/// Where a detector tube of the half height H at distance 1 sees the cone of a sample of the half
/// height S, and the share there. The cone is even around the beam; the part of the sample's
/// height that sends a ray of rise z into the tube is min(2 min(S, H), S + H − z).
fn cone(two_theta: f64, [s, h]: [f64; 2]) -> Vec<[f64; 2]> {
    const STEPS: usize = 120;
    let (sin, cos) = two_theta.sin_cos();
    // Turn about the beam at which the rise is z.
    let turn = |z: f64| (z / ((1.0 + z * z).sqrt() * sin)).min(1.0).asin();
    let bends = [0.0, turn((s - h).abs()), turn(s + h)];
    let mut rays = Vec::with_capacity(2 * STEPS);
    for ends in bends.windows(2) {
        let step = (ends[1] - ends[0]) / STEPS as f64;
        for i in 0..STEPS {
            let (up, out) = (ends[0] + (i as f64 + 0.5) * step).sin_cos();
            let level = (cos * cos + (sin * out).powi(2)).sqrt();
            let rise = sin * up / level;
            let seen = (2.0 * s.min(h)).min(s + h - rise).max(0.0);
            rays.push([(sin * out).atan2(cos), seen * step]);
        }
    }
    let total: f64 = rays.iter().map(|ray| ray[1]).sum();
    rays.iter_mut().for_each(|ray| ray[1] /= total);
    rays
}

/// Poisson deviates, by the product of uniform deviates (Knuth) in parts of at most 500.
pub fn counts(means: &[f64], seed: u64) -> Vec<f64> {
    let mut state = seed;
    // splitmix64
    let mut uniform = move || {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (((z ^ (z >> 31)) >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    let mut draw = |mean: &f64| {
        let parts = (mean / 500.0).ceil();
        let least = (-mean / parts).exp();
        let mut total = 0.0;
        for _ in 0..parts as usize {
            let mut product = uniform();
            while product > least {
                product *= uniform();
                total += 1.0;
            }
        }
        total
    };
    means.iter().map(&mut draw).collect()
}
