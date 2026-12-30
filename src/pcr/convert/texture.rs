//! Preferred orientation as a series of spherical harmonics, `Nor` = 4.

use std::fmt::Write;

use crate::engine::{Harmonics, Line, Phase, Ray, RayKind, Term, TextureAxis};

use super::anisotropy::Crystal;
use super::density::{harmonic, orders, sphere};
use super::links::{Links, Unit};
use super::{Geometry, Log, Setting};
use crate::pcr::model::{HarmonicTerm, SERIES};

/// The highest degree of the program.
const HIGHEST: i32 = 12;
/// What the program takes for a lower density.
const LEAST: f64 = 0.01;

/// Whether a phase of the pattern may have a series, in it or in another one.
pub fn is_there(setting: &Setting) -> bool {
    let mut patterns = setting.pcr.patterns.iter();
    patterns.any(|pattern| pattern.control.item.nor == SERIES)
}

/// The key of `[[phase]]`. The functions of the program and of the project span the same space
/// for each degree, but each takes its own axes: z along c and x along a* in the program.
pub fn series(
    setting: &Setting,
    (line, terms): (usize, &[HarmonicTerm]),
    (name, cif, symmetry): (&str, &str, &[String]),
    (crystal, cell): (&Crystal, [f64; 6]),
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let mut given: Vec<&HarmonicTerm> = Vec::new();
    for term in terms {
        let [l, n] = term.degree.item;
        let value = term.coefficient.item.value.get();
        if value == 0.0 && !term.coefficient.item.is_refined() {
            continue;
        }
        if l % 2 != 0 || !(2..=HIGHEST).contains(&l) || n < 1 {
            log.fatal(term.degree.line, "l n", format!("no harmonic {l} {n}"));
            return None;
        }
        if given.iter().any(|other| other.degree.item == [l, n]) {
            log.fatal(term.degree.line, "l n", format!("{l} {n} is there twice"));
            return None;
        }
        given.push(term);
    }
    let highest = given.iter().map(|term| term.degree.item[0]).max()?;
    let steady = |pattern: &crate::pcr::model::Pattern| {
        pattern.flight.is_none() && pattern.control.item.uni == 0
    };
    if !setting.pcr.patterns.iter().all(steady) {
        let reason = "a texture in harmonics with patterns by time of flight or energy, on which the \
                      program stops; the project takes it as `texture_order = { order = 6, \
                      axis = \"scattering_vector\" }` under [[phase]]";
        log.drop(line, "Nor", reason);
        return None;
    }

    let mut text = cif.to_owned();
    text.push_str(
        "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_U_iso_or_equiv\nC C 0.1 0.2 0.3 0\n",
    );
    let axis = match setting.geometry() {
        Geometry::Capillary => TextureAxis::Spindle,
        Geometry::Plate => TextureAxis::ScatteringVector,
    };
    let engine = Phase::from_cif_text(name, text.into()).and_then(|mut phase| {
        if !symmetry.is_empty() {
            phase.set_symmetry(symmetry)?;
        }
        Harmonics::new(0, &phase, highest as usize, axis)
    });
    let engine = match engine {
        Ok(engine) => engine,
        Err(error) => {
            log.fatal(line, "Nor", error.to_string());
            return None;
        }
    };
    let names: Vec<String> = engine.parameters().into_iter().map(|p| p.name).collect();
    let none = vec![0.0; names.len()];
    let frame = Frame::new(cell);
    let ours = |direction| {
        let ray = Ray {
            phase: 0,
            hkl: frame.indices(direction),
            kind: RayKind::default(),
            cell,
            line: Line::sharp(1.0),
            source: 0,
            two_theta: 90.0,
        };
        let effect = engine.intensity(&ray, &none);
        effect.map_or_else(|| none.clone(), |effect| effect.by_parameters)
    };

    let mut values = none.clone();
    // By term, the change of each value with the coefficient.
    let mut moves: Vec<Vec<f64>> = vec![none.clone(); given.len()];
    let points = sphere(highest as usize);
    let theirs: Vec<Vec<f64>> = points.iter().map(|&(n, _)| ours(n)).collect();
    let mut density = vec![1.0; points.len()];
    for l in (2..=highest).step_by(2) {
        let functions = basis(l as usize, crystal, &frame);
        for (term, moves) in given.iter().zip(&mut moves) {
            let [own, n] = term.degree.item;
            if own != l {
                continue;
            }
            let Some(function) = functions.get(n as usize - 1) else {
                let reason = format!(
                    "the crystal class of the phase has {} harmonics of degree {l}, not {n}",
                    functions.len()
                );
                log.fatal(term.degree.line, "l n", reason);
                return None;
            };
            let at: Vec<f64> = (points.iter()).map(|&(n, _)| function.at(n)).collect();
            let value = term.coefficient.item.value.get();
            for (total, at) in density.iter_mut().zip(&at) {
                *total += value * at;
            }
            let label = format!("{name}/texture_{l}_");
            for (i, parameter) in names.iter().enumerate() {
                if !parameter.starts_with(&label) {
                    continue;
                }
                let (mut both, mut square) = (0.0, 0.0);
                for (((_, weight), ours), at) in points.iter().zip(&theirs).zip(&at) {
                    both += weight * ours[i] * at;
                    square += weight * ours[i] * ours[i];
                }
                let slope = both / square;
                if slope.abs() > 1.0e-9 {
                    moves[i] = slope;
                    values[i] += slope * value;
                }
            }
        }
    }
    for (parameter, value) in names.iter().zip(&values) {
        links.set(parameter, *value);
    }
    for (term, moves) in given.iter().zip(&moves) {
        let theirs = term.coefficient.item.value.get();
        let moved = names.iter().zip(&values).zip(moves);
        let moved = moved
            .filter(|(_, slope)| **slope != 0.0)
            .map(|((name, value), slope)| (name.clone(), Unit::meeting(*slope, theirs, *value)));
        links.refine_together(moved.collect(), term.coefficient, log);
    }
    if density.iter().any(|&p| p < LEAST) {
        let reason = "the series falls to zero or below in some directions; the program takes \
                      0.01 there for a reflection, here the reflection has what the series gives";
        log.note(line, "Nor", reason);
    }
    let mut key = String::new();
    writeln!(key, "texture_order = {highest}").ok()?;
    Some(key)
}

/// The Cartesian axes of the program: z along c, x along a*.
struct Frame {
    a: [f64; 3],
    b: [f64; 2],
    c: f64,
}

impl Frame {
    fn new([a, b, c, alpha, beta, gamma]: [f64; 6]) -> Self {
        let [ca, cb, cg] = [alpha, beta, gamma].map(|v| v.to_radians().cos());
        let sa = alpha.to_radians().sin();
        let y = (cg - ca * cb) / sa;
        Self {
            a: [a * (1.0 - cb * cb - y * y).sqrt(), a * y, a * cb],
            b: [b * sa, b * ca],
            c,
        }
    }

    /// h, k, l along a direction.
    fn indices(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let [ax, ay, az] = self.a;
        let [by, bz] = self.b;
        [ax * x + ay * y + az * z, by * y + bz * z, self.c * z]
    }

    fn direction(&self, [h, k, l]: [f64; 3]) -> [f64; 3] {
        let [ax, ay, az] = self.a;
        let [by, bz] = self.b;
        let z = l / self.c;
        let y = (k - bz * z) / by;
        [(h - ay * y - az * z) / ax, y, z]
    }
}

/// A sum of the harmonics of one degree.
struct Function {
    l: usize,
    coefficients: Vec<f64>,
}

impl Function {
    fn at(&self, direction: [f64; 3]) -> f64 {
        let of = orders(self.l).map(|m| harmonic(self.l, m, direction));
        of.zip(&self.coefficients).map(|(y, c)| c * y).sum()
    }
}

/// The harmonics in the order m = 0, cos φ, sin φ, cos 2φ …, each averaged over the Laue class
/// and made orthogonal to those before it, with a mean square of 1.
fn basis(l: usize, crystal: &Crystal, frame: &Frame) -> Vec<Function> {
    let rotations = crystal.rotations();
    let points = sphere(l);
    let at = |n| -> Vec<f64> { orders(l).map(|m| harmonic(l, m, n)).collect() };
    let mut averages = vec![vec![0.0; 2 * l + 1]; 2 * l + 1];
    for &(n, weight) in &points {
        let own = at(n);
        let hkl = frame.indices(n);
        let mut mean = vec![0.0; 2 * l + 1];
        for r in rotations {
            let image: [f64; 3] =
                std::array::from_fn(|j| (0..3).map(|i| hkl[i] * f64::from(r[i][j])).sum());
            for (total, y) in mean.iter_mut().zip(at(frame.direction(image))) {
                *total += y / rotations.len() as f64;
            }
        }
        for (row, mean) in averages.iter_mut().zip(&mean) {
            for (total, own) in row.iter_mut().zip(&own) {
                *total += weight * mean * own;
            }
        }
    }
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let mut functions: Vec<Function> = Vec::new();
    for mut row in averages {
        for before in &functions {
            let along = dot(&row, &before.coefficients);
            for (x, b) in row.iter_mut().zip(&before.coefficients) {
                *x -= along * b;
            }
        }
        let size = dot(&row, &row).sqrt();
        if size > 1.0e-6 {
            row.iter_mut().for_each(|x| *x /= size);
            functions.push(Function {
                l,
                coefficients: row,
            });
        }
    }
    functions
}
