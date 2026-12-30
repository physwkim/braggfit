//! Moments whose real and imaginary parts stay at right angles, `Hel` 1 and 2.

use crate::magnetic::{Helix, Spherical, SphericalAxes};
use num_complex::Complex64;

use super::Log;
use super::links::{LAST, Links, Unit};
use super::magnetic::{Vector, cis};
use crate::pcr::model::{Coded, Moment, Param, Phase};
use crate::pcr::text::{At, Number};

/// `Mr Mi Theta Phi Chi` and the phase in turns.
const COUNT: usize = 6;
const OUR_NAMES: [&str; 5] = ["size", "isize", "theta", "phi", "chi"];

/// A helix with angles or a phase that are refined.
#[derive(Clone, Copy)]
pub struct Given {
    pub line: usize,
    values: [f64; COUNT],
    codes: [Option<Param>; COUNT],
    /// Whether both sizes move as one.
    is_circular: bool,
}

/// One value of a helix that follows a number of the program.
struct Follower {
    value: f64,
    of: Option<(Param, Unit)>,
}

/// What an operator makes of a helix.
pub struct Follows([Follower; 5]);

fn param(line: usize, value: f64, code: f64) -> Param {
    let number = |v| Number::new(v).unwrap_or_default();
    At {
        line,
        item: Coded {
            value: number(value),
            code: number(code),
        },
    }
}

fn value(p: Param) -> f64 {
    p.item.value.get()
}

/// The phase with every moment in a form that the rest of the conversion knows, and for each atom
/// the helix that it has beside that.
pub fn applied(
    phase: &Phase,
    labels: &[String],
    axes: &SphericalAxes,
    links: &Links,
    log: &mut Log,
) -> Option<(Phase, Vec<Option<Given>>)> {
    let kind = phase.extra.map_or(0, |extra| extra.item.hel);
    let line = phase.extra.map_or(0, |extra| extra.line);
    let mut changed = phase.clone();
    let mut all = Vec::new();
    for ((index, atom), label) in changed.atoms.iter_mut().enumerate().zip(labels) {
        let moment = atom.moment.as_mut().filter(|m| m.values.len() == 7);
        let own = match (moment, kind) {
            (Some(moment), 1) => orthogonal(moment, index, label, axes, links),
            (Some(moment), 2) => Ok(by_angles(moment, axes, links)),
            (_, 1 | 2) => Ok(None),
            _ => Err(format!("{kind}: not supported")),
        };
        match own {
            Ok(own) => all.push(own),
            Err(reason) => {
                log.fatal(line, "Hel", reason);
                return None;
            }
        }
    }
    // Beside a helix the others go by sizes and angles, too.
    if all.iter().any(Option::is_some) {
        for (atom, label) in changed.atoms.iter_mut().zip(labels) {
            let Some(moment) = (atom.moment.as_mut()).filter(|m| m.values.len() == 7) else {
                continue;
            };
            if moment.spherical {
                continue;
            }
            if moment.values.iter().any(|p| links.can_move(*p)) {
                let reason = format!(
                    "1: {label} has refined components beside a helix that is refined as a whole"
                );
                log.fatal(line, "Hel", reason);
                return None;
            }
            turn_to_angles(moment, axes);
        }
    }
    Some((changed, all))
}

fn turn_to_angles(moment: &mut Moment, axes: &SphericalAxes) {
    for part in moment.values[..6].as_chunks_mut::<3>().0 {
        let Spherical { size, theta, phi } = axes.spherical(part.map(value));
        *part = [size, phi, theta].map(|v| param(part[0].line, v, 0.0));
    }
    moment.spherical = true;
}

/// `Hel` 2: the numbers are those of the helix itself.
fn by_angles(moment: &mut Moment, axes: &SphericalAxes, links: &Links) -> Option<Given> {
    let [real, imaginary, chi, phi, theta, _, turns] = moment.values[..] else {
        return None;
    };
    let params = [real, imaginary, theta, phi, chi, turns];
    let given = Given::new(moment.numbers.line, params, links);
    let phase = match given {
        Some(_) => param(turns.line, value(turns), 0.0),
        None => turns,
    };
    write_parts(
        moment,
        axes,
        [real, imaginary],
        given_helix(&params.map(value)),
    );
    moment.values[6] = phase;
    given
}

fn given_helix([real, imaginary, theta, phi, chi, _]: &[f64; COUNT]) -> Helix {
    Helix {
        sizes: [*real, *imaginary],
        theta: *theta,
        phi: *phi,
        chi: *chi,
    }
}

/// Both parts by size and angles that stay.
fn write_parts(moment: &mut Moment, axes: &SphericalAxes, sizes: [Param; 2], helix: Helix) {
    let ones = Helix {
        sizes: [1.0; 2],
        ..helix
    };
    let parts = axes.helix_components(ones).map(|v| axes.spherical(v));
    for ((part, own), size) in (moment.values[..6].as_chunks_mut::<3>().0.iter_mut())
        .zip(parts)
        .zip(sizes)
    {
        let fixed = |v| param(size.line, v, 0.0);
        *part = [size, fixed(own.phi), fixed(own.theta)];
    }
    moment.spherical = true;
}

/// R·I for the values of the control file.
fn along(values: &[f64; 6], spherical: bool, axes: &SphericalAxes) -> f64 {
    let parts = [0, 1].map(|part| {
        let own: [f64; 3] = std::array::from_fn(|i| values[3 * part + i]);
        if spherical {
            let [size, phi, theta] = own;
            axes.components(Spherical { size, theta, phi })
        } else {
            own
        }
    });
    axes.product(parts[0], parts[1])
}

/// `Hel` 1: the program computes `Iz`, or the φ of the imaginary part, in each cycle.
fn orthogonal(
    moment: &mut Moment,
    index: usize,
    label: &str,
    axes: &SphericalAxes,
    links: &Links,
) -> Result<Option<Given>, String> {
    let computed = if moment.spherical { 4 } else { 5 };
    let own: [Param; 6] = std::array::from_fn(|i| moment.values[i]);
    let moving: Vec<Param> = (own.iter().enumerate())
        .filter(|(i, p)| *i != computed && links.can_move(**p))
        .map(|(_, p)| *p)
        .collect();
    let is_moved = links.can_move(moment.values[6]);
    if moving.is_empty() && !is_moved {
        // The program takes the values as they are.
        moment.values[computed].item.code = Number::default();
        return Ok(None);
    }
    let start = own.map(value);
    let scale = |values: &[f64; 6]| 1.0e-6 * (1.0 + values.iter().map(|v| v * v).sum::<f64>());
    let stays = (0..8).all(|trial| {
        // Each number of the program goes a way of its own.
        let values: [f64; 6] = std::array::from_fn(|i| match own[i] {
            p if i != computed && links.can_move(p) && trial > 0 => {
                let way = f64::from(p.item.parameter() * 37 + trial * 11).sin();
                start[i] + way * p.item.multiplier()
            }
            _ => start[i],
        });
        along(&values, moment.spherical, axes).abs() < scale(&values)
    });
    if stays {
        moment.values[computed].item.code = Number::default();
        return Ok(None);
    }
    let mut numbers: Vec<u32> = moving.iter().map(|p| p.item.parameter()).collect();
    numbers.sort_unstable();
    numbers.dedup();
    if numbers.len() != 5 || numbers[0] == 0 || is_moved {
        return Err(format!(
            "1: {label}: the part that the program computes follows the refined values only in \
             steps from cycle to cycle; here a helix has all five of its values refined, with \
             codewords of their own, or none. With `Hel` 2 each can be fixed or tied"
        ));
    }
    let values = closed(start, moment.spherical, axes).ok_or_else(|| {
        format!("1: {label}: no imaginary part is at right angles to the real one")
    })?;
    let part = |i: usize| -> [f64; 3] {
        let own: [f64; 3] = std::array::from_fn(|j| values[i + j]);
        if moment.spherical {
            let [size, phi, theta] = own;
            axes.components(Spherical { size, theta, phi })
        } else {
            own
        }
    };
    let helix = axes
        .helix([part(0), part(3)], None)
        .ok_or_else(|| format!("1: {label}: no helix"))?;
    let line = moment.numbers.line;
    let turns = moment.values[6];
    let of = [
        helix.sizes[0],
        helix.sizes[1],
        helix.theta,
        helix.phi,
        helix.chi,
    ];
    let first = 3 * LAST + 8 * u32::try_from(index).unwrap_or(0);
    let mut number = first;
    let params = of.map(|v| {
        number += 1;
        param(line, v, 10.0 * f64::from(number) + 1.0)
    });
    let [real, imaginary, theta, phi, chi] = params;
    let given = Given::new(line, [real, imaginary, theta, phi, chi, turns], links);
    write_parts(moment, axes, [real, imaginary], helix);
    Ok(given)
}

/// The values with the last one such that R·I is 0, the nearest one to that given.
fn closed(mut values: [f64; 6], spherical: bool, axes: &SphericalAxes) -> Option<[f64; 6]> {
    if !spherical {
        let mut at = |z| {
            values[5] = z;
            along(&values, false, axes)
        };
        let (none, one) = (at(0.0), at(1.0));
        let z = -none / (one - none);
        values[5] = z;
        return z.is_finite().then_some(values);
    }
    // cos θ cos θ' + sin θ sin θ' cos(φ' − φ) = 0
    let [_, phi, theta, _, given, other] = values;
    let cosine = -1.0 / (theta.to_radians().tan() * other.to_radians().tan());
    if cosine.is_nan() || cosine.abs() > 1.0 {
        return None;
    }
    let between = cosine.acos().to_degrees();
    let distance = |v: f64| (v - given - 360.0 * ((v - given) / 360.0).round()).abs();
    let [one, two] = [phi + between, phi - between];
    values[4] = if distance(one) <= distance(two) {
        one
    } else {
        two
    };
    Some(values)
}

impl Given {
    /// None if no angle and no phase is refined: two sizes along fixed directions are left.
    fn new(line: usize, params: [Param; COUNT], links: &Links) -> Option<Self> {
        let codes = params.map(|p| links.can_move(p).then_some(p));
        let [real, imaginary, ..] = params.map(|p| p.item);
        let code = |i: usize| codes[i].map(|p| (p.item.parameter(), p.item.multiplier()));
        let is_circular = match (code(0), code(1)) {
            (None, None) => value(params[0]).abs() == value(params[1]).abs(),
            (Some((a, by)), Some((b, other))) => {
                let [a_value, b_value] = [real, imaginary].map(|p| p.value.get());
                a != 0
                    && a == b
                    && a_value.abs() == b_value.abs()
                    && a_value * other == b_value * by
            }
            _ => false,
        };
        codes[2..].iter().any(Option::is_some).then_some(Self {
            line,
            values: params.map(value),
            codes,
            is_circular,
        })
    }

    /// The helix that `image` makes of this one, or why it is none.
    pub fn follow(
        &self,
        axes: &SphericalAxes,
        image: impl Fn([Complex64; 3]) -> Vector,
    ) -> Result<Follows, &'static str> {
        if self.codes[4].is_some() && self.codes[5].is_some() {
            return Err("Chi and MagPh are one and the same turn; refine one of them");
        }
        let of = |values: &[f64; COUNT]| -> Option<[f64; 5]> {
            let [u, v] = axes.helix_components(given_helix(values));
            let turn = cis(-values[5]);
            let whole = image(std::array::from_fn(|i| Complex64::new(u[i], v[i]) * turn));
            let own = axes.helix([whole.map(|v| v.re), whole.map(|v| v.im)], None)?;
            Some([own.sizes[0], own.sizes[1], own.theta, own.phi, own.chi])
        };
        [true, false]
            .into_iter()
            .find_map(|is_generic| self.linear(is_generic, &of))
            .ok_or(
                "an operator makes a moment of it that is no helix with angles in proportion to \
                 those refined, or that has a phase of its own between two different sizes",
            )
    }

    /// Each value of the image as a straight line in one value of this helix. With `is_generic` it
    /// holds for all angles, else for the fixed ones as they are.
    fn linear(
        &self,
        is_generic: bool,
        of: &impl Fn(&[f64; COUNT]) -> Option<[f64; 5]>,
    ) -> Option<Follows> {
        const STEPS: [f64; COUNT] = [0.7, 0.4, 7.0, 7.0, 7.0, 0.02];
        const NEAR: f64 = 1.0e-7;
        let sense = if self.values[0] * self.values[1] < 0.0 {
            -1.0
        } else {
            1.0
        };
        let other = if self.is_circular { 2.0 } else { 1.3 };
        let mut base = [2.0, sense * other, 50.0, 20.0, 10.0, 0.1];
        let mut varies = [true; COUNT];
        varies[1] = !self.is_circular;
        varies[5] = self.codes[5].is_some();
        for i in 2..COUNT {
            varies[i] &= is_generic || self.codes[i].is_some();
            if !varies[i] {
                base[i] = self.values[i];
            }
        }
        let moved = |by: &[f64; COUNT]| {
            let mut to: [f64; COUNT] = std::array::from_fn(|i| base[i] + by[i]);
            if self.is_circular {
                to[1] = sense * to[0];
            }
            to
        };
        let start = of(&base)?;
        let whole = |v: f64| v - 360.0 * (v / 360.0).round();
        let mut rates = [[0.0; COUNT]; 5];
        for i in (0..COUNT).filter(|i| varies[*i]) {
            let mut by = [0.0; COUNT];
            by[i] = STEPS[i];
            let end = of(&moved(&by))?;
            for (k, rate) in rates.iter_mut().enumerate() {
                let change = end[k] - start[k];
                rate[i] = if k < 2 { change } else { whole(change) } / STEPS[i];
                if rate[i].abs() < NEAR {
                    rate[i] = 0.0;
                }
            }
        }
        // A size is a multiple of one size alone, and no angle depends on a size.
        let is_apart = |k: usize| {
            let sizes = rates[k][..2].iter().filter(|r| **r != 0.0).count();
            let angles = rates[k][2..].iter().any(|r| *r != 0.0);
            if k < 2 {
                sizes == 1 && !angles
            } else {
                sizes == 0
            }
        };
        let at = |by: &[f64; COUNT], k: usize| -> f64 {
            start[k] + (0..COUNT).map(|i| rates[k][i] * by[i]).sum::<f64>()
        };
        let holds = (1..4).all(|trial| {
            let by: [f64; COUNT] = std::array::from_fn(|i| {
                let way = f64::from(trial) * [0.31, -0.27, 0.41, -0.6, 0.85, 0.5][i];
                if varies[i] { way * STEPS[i] } else { 0.0 }
            });
            of(&moved(&by)).is_some_and(|own| {
                (0..5).all(|k| {
                    let off = own[k] - at(&by, k);
                    if k < 2 { off } else { whole(off) }.abs() < 1.0e-6
                })
            })
        });
        if !(0..5).all(is_apart) || !holds {
            return None;
        }
        let mut by: [f64; COUNT] = std::array::from_fn(|i| self.values[i] - base[i]);
        if self.is_circular {
            by[1] = 0.0;
        }
        let followers = std::array::from_fn(|k| {
            let clean = |v: f64| (v * 1.0e9).round() / 1.0e9;
            let value = clean(at(&by, k));
            let value = if k > 2 { whole(value) } else { value };
            let own = (0..COUNT).filter(|i| rates[k][*i] != 0.0);
            let mut moving = own.filter_map(|i| Some((self.codes[i]?, clean(rates[k][i]), i)));
            let first = moving.next();
            (moving.next().is_none()).then(|| Follower {
                value,
                of: first.map(|(p, gain, i)| (p, Unit::meeting(gain, self.values[i], value))),
            })
        });
        let [Some(a), Some(b), Some(c), Some(d), Some(e)] = followers else {
            return None;
        };
        Some(Follows([a, b, c, d, e]))
    }
}

impl Follows {
    /// The values with their codewords, and the two parts along the axes.
    pub fn write(
        &self,
        (own, suffix): (&str, &str),
        axes: &SphericalAxes,
        links: &mut Links,
        log: &mut Log,
    ) -> [[f64; 3]; 2] {
        for (name, of) in OUR_NAMES.iter().zip(&self.0) {
            let name = format!("{own}/{name}{suffix}");
            links.set(&name, of.value);
            if let Some((param, unit)) = of.of {
                links.refine(name, param, unit, log);
            }
        }
        let [real, imaginary, theta, phi, chi] = self.0.each_ref().map(|of| of.value);
        axes.helix_components(given_helix(&[real, imaginary, theta, phi, chi, 0.0]))
    }
}
