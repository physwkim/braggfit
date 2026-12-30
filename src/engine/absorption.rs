//! Absorption in the specimen and what it does to the peaks.

use std::array;
use std::collections::VecDeque;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

use crate::engine::sampling::gauss_legendre;
use crate::engine::terms::{Effect, Parameter, Ray, Term, TermSpec};

/// Transmission of a cylinder bathed in a parallel beam at right angles to its axis:
/// A = 1/(πR²) ∫ exp(-μ (l_in + l_out)) dS, International Tables C, sec. 6.3.3. A(μR = 0) = 1.
/// `pattern/muR` holds for every emission line without a [`LineAbsorption`].
#[derive(Debug)]
pub struct Capillary {
    mu_r: f64,
    /// The lines that have one of their own.
    except: Vec<usize>,
    /// For the last [`TABLES`] μR asked for: fits that run beside each other ask for their own.
    tables: Mutex<VecDeque<Table>>,
}

const TABLES: usize = 64;

/// A μR as its bits, and its table once one thread has made it.
type Table = (u64, Arc<OnceLock<Cylinder>>);

impl Capillary {
    #[must_use]
    pub fn new(mu_r: f64) -> Self {
        Self {
            mu_r,
            except: Vec::new(),
            tables: Mutex::default(),
        }
    }

    pub(crate) fn except(self, lines: Vec<usize>) -> Self {
        Self {
            except: lines,
            ..self
        }
    }

    fn at(&self, mu_r: f64, two_theta: f64) -> Effect {
        let table = {
            // Whole after every statement, so a panic of another thread leaves it valid.
            let mut tables = self.tables.lock().unwrap_or_else(PoisonError::into_inner);
            let known = tables.iter().find(|(own, _)| *own == mu_r.to_bits());
            known.map(|(_, table)| table.clone()).unwrap_or_else(|| {
                tables.truncate(TABLES - 1);
                let table = Arc::<OnceLock<Cylinder>>::default();
                tables.push_front((mu_r.to_bits(), table.clone()));
                table
            })
        };
        table.get_or_init(|| Cylinder::new(mu_r)).at(two_theta)
    }
}

impl Term for Capillary {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Capillary { mu_r: self.mu_r })
    }

    fn parameters(&self) -> Vec<Parameter> {
        vec![mu_r("pattern/muR", self.mu_r)]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let own = !self.except.contains(&ray.source);
        own.then(|| self.at(values[0], ray.two_theta))
    }
}

fn mu_r(name: &str, default: f64) -> Parameter {
    Parameter {
        limits: [0.0, 20.0],
        intensity_only: true,
        caution: Some(format!(
            "{name} is refined: over a limited range of angles it is hardly separable from the \
             scale and the displacement parameters; better fix it at a measured value"
        )),
        ..Parameter::new(name, default)
    }
}

/// `pattern/muR2`, the μR of a [`Capillary`] for the second of [`crate::engine::Setup::lines`], `line` = 1,
/// and so on.
#[derive(Debug)]
pub struct LineAbsorption {
    line: usize,
    own: Capillary,
}

impl LineAbsorption {
    #[must_use]
    pub fn new(line: usize, mu_r: f64) -> Self {
        Self {
            line,
            own: Capillary::new(mu_r),
        }
    }

    /// The lines that have one.
    pub(crate) fn of(terms: &[Arc<dyn Term>]) -> Vec<usize> {
        let specs = terms.iter().filter_map(|term| term.spec());
        specs
            .filter_map(|spec| match spec {
                TermSpec::LineAbsorption { line, .. } => Some(line),
                _ => None,
            })
            .collect()
    }
}

impl Term for LineAbsorption {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::LineAbsorption {
            line: self.line,
            mu_r: self.own.mu_r,
        })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let name = format!("pattern/muR{}", self.line + 1);
        vec![mu_r(&name, self.own.mu_r)]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        (ray.source == self.line).then(|| self.own.at(values[0], ray.two_theta))
    }
}

/// ln A and ∂ln A/∂μR as cosine series in 2θ, about which A is even at 0 and 180°.
#[derive(Debug)]
struct Cylinder {
    series: Vec<[f64; 2]>,
}

impl Cylinder {
    const ORDER: usize = 96;

    fn new(mu_r: f64) -> Self {
        let n = Self::ORDER;
        let angle = |k: usize| PI * k as f64 / n as f64;
        let nodes: Vec<[f64; 2]> = (0..=n)
            .map(|k| {
                let [a, slope] = transmission(mu_r, angle(k), 24, 32);
                [a.ln(), slope / a]
            })
            .collect();
        let half = |k: usize| if k == 0 || k == n { 0.5 } else { 1.0 };
        let coefficient = |j: usize| {
            let mut total = [0.0; 2];
            for (k, node) in nodes.iter().enumerate() {
                let weight = half(j) * half(k) * 2.0 / n as f64 * angle(j * k % (2 * n)).cos();
                total = [total[0] + weight * node[0], total[1] + weight * node[1]];
            }
            total
        };
        Self {
            series: (0..=n).map(coefficient).collect(),
        }
    }

    fn at(&self, two_theta: f64) -> Effect {
        let angle = two_theta.to_radians();
        let (mut log, mut by_angle, mut by_mu_r) = (0.0, 0.0, 0.0);
        for (j, [a, b]) in self.series.iter().enumerate() {
            let (sin, cos) = (j as f64 * angle).sin_cos();
            log += a * cos;
            by_mu_r += b * cos;
            by_angle -= a * j as f64 * sin;
        }
        let value = log.exp();
        Effect {
            value,
            by_two_theta: value * by_angle.to_radians(),
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![value * by_mu_r],
        }
    }
}

/// A and ∂A/∂μR in polar coordinates, split at the angles where a beam grazes the surface; the
/// nodes crowd there and at the surface. The beam enters along +x and leaves along `two_theta`.
pub(crate) fn transmission(mu_r: f64, two_theta: f64, angles: usize, radii: usize) -> [f64; 2] {
    let (u, w) = gauss_legendre(angles);
    let (v, q) = gauss_legendre(radii);
    let rings: Vec<(f64, f64)> = (v.iter().zip(q))
        .map(|(v, q)| {
            let s = 0.5 * (1.0 + v);
            let r = 1.0 - s * s;
            (r, 2.0 * s * r * q)
        })
        .collect();
    let near = two_theta - FRAC_PI_2;
    // Swapping the two beams maps the fourth sector onto the second.
    let sectors = [
        (-FRAC_PI_2, near, 1.0),
        (near, FRAC_PI_2, 2.0),
        (FRAC_PI_2, two_theta + FRAC_PI_2, 1.0),
    ];
    let (mut total, mut slope) = (0.0, 0.0);
    for (low, high, times) in sectors {
        for (u, w) in u.iter().zip(w) {
            let t = 0.5 * (1.0 + u);
            let phi = low + (high - low) * t * t * (3.0 - 2.0 * t);
            let weight = times * (high - low) * 6.0 * t * (1.0 - t) * w / PI;
            let (sin_in, cos_in) = phi.sin_cos();
            let (sin_out, cos_out) = (phi - two_theta).sin_cos();
            for (r, q) in &rings {
                let chord = |sin: f64| (1.0 - (r * sin).powi(2)).sqrt();
                let path = r * (cos_in - cos_out) + chord(sin_in) + chord(sin_out);
                let part = weight * q * (-mu_r * path).exp();
                total += part;
                slope -= path * part;
            }
        }
    }
    [total, slope]
}

/// As [`transmission`] for a hollow cylinder of outer radius 1, averaged over its material; what
/// is within `inner` absorbs nothing. A holder stands outside of 1 and within `inner`, each of its
/// walls of this thickness and absorption for the length 1. A, ∂A/∂μR, ∂A/∂inner, ∂²A/∂inner∂μR
/// and ∂A/∂ the absorption of the walls.
pub(crate) fn hollow_transmission(
    mu_r: f64,
    two_theta: f64,
    inner: f64,
    [thickness, mu_wall]: [f64; 2],
    angles: usize,
    radii: usize,
) -> [f64; 5] {
    let bore = (inner - thickness).max(0.0);
    let (u, w) = gauss_legendre(angles);
    let (v, q) = gauss_legendre(radii);
    let nodes = |u: &[f64], w: &[f64]| -> Vec<[f64; 2]> {
        let ts = u.iter().map(|u| 0.5 * (1.0 + u));
        let each = ts.zip(w);
        each.map(|(t, w)| [t * t * (3.0 - 2.0 * t), 6.0 * t * (1.0 - t) * w])
            .collect()
    };
    // The slope by the inner radius grows as a logarithm there: denser at the ends.
    let rings: Vec<[f64; 2]> = (v.iter().zip(q))
        .map(|(v, q)| {
            let t = 0.5 * (1.0 + v);
            let place = t.powi(3) * (10.0 + t * (6.0 * t - 15.0));
            [place, 30.0 * (t * (1.0 - t)).powi(2) * q]
        })
        .collect();
    let turns = nodes(u, w);
    // Weight, path and -∂path/∂inner about the circle of radius r, and path and ∂path/∂inner in
    // the walls.
    let about = |r: f64, add: &mut dyn FnMut(f64, [f64; 4])| {
        // A way through the hollow has |sin| < inner/r; at its edges and where the way out of a
        // point near the surface grazes it the path has a kink.
        let mut ends = vec![
            FRAC_PI_2,
            -FRAC_PI_2,
            two_theta + FRAC_PI_2,
            two_theta - FRAC_PI_2,
        ];
        for radius in [Some(inner), (thickness > 0.0).then_some(bore)] {
            let shade = match radius {
                None => continue,
                Some(radius) if radius > 0.0 => (radius / r).asin(),
                Some(_) => 0.0,
            };
            let back = two_theta + PI;
            ends.extend([-shade, shade, back - shade, back + shade]);
        }
        for angle in &mut ends {
            *angle = angle.rem_euclid(TAU);
        }
        ends.sort_by(f64::total_cmp);
        for i in 0..ends.len() {
            let low = ends[i];
            let high = ends.get(i + 1).map_or(ends[0] + TAU, |end| *end);
            for [s, w] in &turns {
                let phi = low + (high - low) * s;
                let way = |cos: f64, sin: f64| {
                    let across = (r * sin).powi(2);
                    let whole = r * cos + (1.0 - across).sqrt();
                    let half = (inner * inner - across).max(0.0).sqrt();
                    let free = (bore * bore - across).max(0.0).sqrt();
                    let shell = match thickness > 0.0 {
                        true => ((1.0 + thickness).powi(2) - across).sqrt() - (1.0 - across).sqrt(),
                        false => 0.0,
                    };
                    if !(cos > 0.0 && half > 0.0) {
                        return [whole, 0.0, shell, 0.0];
                    }
                    let opened = 2.0 * inner / half;
                    let freed = match free > 0.0 {
                        true => 2.0 * bore / free,
                        false => 0.0,
                    };
                    let through = shell + 2.0 * (half - free);
                    [whole - 2.0 * half, opened, through, opened - freed]
                };
                let (sin_in, cos_in) = phi.sin_cos();
                let (sin_out, cos_out) = (phi - two_theta).sin_cos();
                let (into, out) = (way(cos_in, sin_in), way(-cos_out, sin_out));
                add((high - low) * w, array::from_fn(|i| into[i] + out[i]));
            }
        }
    };
    let area = PI * (1.0 - inner * inner);
    let (mut total, mut slope, mut by_inner, mut mixed) = (0.0, 0.0, 0.0, 0.0);
    let mut by_wall = 0.0;
    // Where the shadows of the hollow for the two ways, or one and a grazing way, begin to overlap.
    let overlaps = [0.5 * (PI - two_theta), (two_theta - FRAC_PI_2).abs()];
    let mut edges = vec![inner, 1.0];
    for radius in [inner, bore] {
        edges.extend(overlaps.map(|shade| (radius / shade.sin()).clamp(inner, 1.0)));
    }
    if bore < inner {
        // Of the hollow for one way and the bore for the other.
        let across = inner * inner + bore * bore - 2.0 * inner * bore * two_theta.cos();
        edges.push((across.sqrt() / two_theta.sin()).clamp(inner, 1.0));
    }
    edges.sort_by(f64::total_cmp);
    for (&low, &high) in edges.iter().zip(&edges[1..]) {
        if high <= low {
            continue;
        }
        for [s, q] in &rings {
            let r = low + (high - low) * s;
            let ring = q * (high - low) * r / area;
            about(r, &mut |weight, [path, opened, through, grown]| {
                let part = ring * weight * (-mu_r * path - mu_wall * through).exp();
                let less = mu_r * opened - mu_wall * grown;
                total += part;
                slope -= path * part;
                by_inner += less * part;
                mixed += (opened - path * less) * part;
                by_wall -= through * part;
            });
        }
    }
    // A wider hollow takes the material at its edge away, and the mean is over less.
    about(inner, &mut |weight, [path, _, through, _]| {
        let part = inner / area * weight * (-mu_r * path - mu_wall * through).exp();
        by_inner -= part;
        mixed += path * part;
    });
    let less = 2.0 * inner / (1.0 - inner * inner);
    [
        total,
        slope,
        by_inner + less * total,
        mixed + less * slope,
        by_wall,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::terms::tests::{RAY, check};

    /// By lines along the incident beam, instead of polar coordinates.
    fn converged(mu_r: f64, two_theta: f64) -> f64 {
        let (u, w) = gauss_legendre(120);
        let nodes: Vec<[f64; 3]> = (u.iter().zip(w))
            .map(|(u, w)| {
                let (sin, cos) = (FRAC_PI_2 * u).sin_cos();
                [sin, cos, w * FRAC_PI_2 * cos]
            })
            .collect();
        let (sin, cos) = two_theta.sin_cos();
        let mut total = 0.0;
        for [y, half, w] in &nodes {
            for [v, _, q] in &nodes {
                let (x, enter) = (half * v, half * (1.0 + v));
                let (along, across) = (x * cos + y * sin, y * cos - x * sin);
                let leave = (1.0 - across * across).max(0.0).sqrt() - along;
                total += 4.0 / PI * w * q * half * (-mu_r * (enter + leave)).exp();
            }
        }
        total
    }

    #[test]
    fn a_capillary_transmits_what_the_integral_says() {
        for mu_r in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0] {
            let table = Cylinder::new(mu_r);
            let mut worst = 0.0f64;
            for i in 0..=72 {
                let two_theta = 2.5 * f64::from(i);
                let expected = converged(mu_r, two_theta.to_radians());
                worst = worst.max((table.at(two_theta).value / expected - 1.0).abs());
            }
            println!("{mu_r} {worst:.1e}");
            assert!(worst < 1.0e-3);
        }
    }

    /// No holder.
    const BARE: [f64; 2] = [0.0; 2];

    /// Of points on a fine square grid, with both ways followed in steps.
    fn counted(mu_r: f64, two_theta: f64, inner: f64, [thickness, mu_wall]: [f64; 2]) -> f64 {
        let side = 160;
        let step = 2.0e-3;
        let is_solid = |x: f64, y: f64| (inner..1.0).contains(&x.hypot(y));
        let place = |i: i32| (f64::from(i) + 0.5) * 2.0 / f64::from(side) - 1.0;
        let way = |x: f64, y: f64, [dx, dy]: [f64; 2]| {
            let mut length = 0.0;
            let mut s = 0.5 * step;
            while (x + s * dx).hypot(y + s * dy) < 1.0 + thickness {
                let r = (x + s * dx).hypot(y + s * dy);
                length += match r {
                    _ if is_solid(x + s * dx, y + s * dy) => mu_r * step,
                    _ if r >= inner - thickness => mu_wall * step,
                    _ => 0.0,
                };
                s += step;
            }
            length
        };
        let (mut total, mut count) = (0.0, 0.0);
        for (i, j) in (0..side).flat_map(|i| (0..side).map(move |j| (i, j))) {
            let (x, y) = (place(i), place(j));
            if x.hypot(y) < 1.0 && is_solid(x, y) {
                let out = [two_theta.cos(), two_theta.sin()];
                total += (-way(x, y, [-1.0, 0.0]) - way(x, y, out)).exp();
                count += 1.0;
            }
        }
        total / count
    }

    #[test]
    fn a_hollow_cylinder_transmits_what_the_integral_says() {
        for two_theta in [0.4, 1.6, 2.8_f64] {
            for mu_r in [0.0, 0.7, 5.0, 19.0] {
                let [full, _] = transmission(mu_r, two_theta, 24, 32);
                let [none, ..] = hollow_transmission(mu_r, two_theta, 0.0, BARE, 24, 32);
                assert!((none / full - 1.0).abs() < 1.0e-5, "{none} {full}");
                for inner in [0.02, 0.6, 0.95] {
                    let [own, ..] = hollow_transmission(mu_r, two_theta, inner, BARE, 24, 32);
                    let [finer, ..] = hollow_transmission(mu_r, two_theta, inner, BARE, 90, 90);
                    assert!((own / finer - 1.0).abs() < 1.0e-4, "{own} {finer} {inner}");
                }
            }
            for (mu_r, inner, wall) in [
                (0.7, 0.6, BARE),
                (3.0, 0.4, BARE),
                (0.7, 0.6, [0.1, 2.0]),
                (0.7, 0.05, [0.2, 3.0]),
                (0.7, 0.0, [0.2, 3.0]),
            ] {
                let [own, ..] = hollow_transmission(mu_r, two_theta, inner, wall, 24, 32);
                let other = counted(mu_r, two_theta, inner, wall);
                assert!((own / other - 1.0).abs() < 1.0e-2, "{own} {other}");
            }
        }
    }

    #[test]
    fn a_hollow_cylinder_matches_finite_differences() {
        const STEP: f64 = 1.0e-3;
        for two_theta in [0.4, 1.6, 2.8_f64] {
            for (mu_r, inner, wall) in [
                (0.1, 0.02, BARE),
                (0.7, 0.6, BARE),
                (3.0, 0.3, BARE),
                (8.0, 0.95, BARE),
                (0.7, 0.6, [0.1, 1.0]),
                (0.7, 0.3, [0.6, 2.0]),
            ] {
                let at = |inner, wall| hollow_transmission(mu_r, two_theta, inner, wall, 90, 90);
                let own = hollow_transmission(mu_r, two_theta, inner, wall, 24, 32);
                let wider = at(inner + STEP, wall);
                let closer = at(inner - STEP, wall);
                let [thickness, mu_wall] = wall;
                let more = at(inner, [thickness, mu_wall + STEP])[0];
                let by_wall = (more - at(inner, [thickness, mu_wall - STEP])[0]) / (2.0 * STEP);
                assert!((own[4] - by_wall).abs() < 1.0e-4, "{} {by_wall}", own[4]);
                for (place, of) in [(2, 0), (3, 1)] {
                    let slope = (wider[of] - closer[of]) / (2.0 * STEP);
                    let least = 1.0e-3 * slope.abs().max(0.1 * own[of].abs());
                    assert!(
                        (own[place] - slope).abs() < least,
                        "{two_theta} {mu_r} {inner}: {} {slope}",
                        own[place]
                    );
                }
            }
        }
    }

    #[test]
    fn a_capillary_matches_finite_differences() {
        let capillary = Capillary::new(0.0);
        for mu_r in [0.2, 2.0, 12.0] {
            check("capillary", &[mu_r], &|two_theta, values| {
                let ray = Ray { two_theta, ..RAY };
                capillary.intensity(&ray, values).unwrap()
            });
        }
    }
}
