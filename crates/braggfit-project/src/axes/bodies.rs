//! A rigid body on other axes. Its own axes turn with the crystal; the axes that its angles and its
//! TLS are measured in, x along a and z along c*, do not.

use braggfit_engine::{Body, EngineError, Param, Params, Phase, State, Tls};

use super::matrix::{Matrix, inverse, product, transposed};
use super::{Block, Linear, PAIRS, PLACE, TINY, Turn, inverse_of, refuse, tidy};

const ANGLES: [&str; 3] = ["theta", "phi", "chi"];
const T: [&str; 6] = ["t11", "t22", "t33", "t23", "t13", "t12"];
const L: [&str; 6] = ["l11", "l22", "l33", "l23", "l13", "l12"];
const S: [&str; 9] = [
    "s11", "s12", "s13", "s21", "s22", "s23", "s31", "s32", "s33",
];

/// The axes of a cell by columns, x along a and z along c*.
fn columns([a, b, c, alpha, beta, gamma]: [f64; 6]) -> Matrix {
    let [alpha, beta, gamma] = [alpha, beta, gamma].map(f64::to_radians);
    let across = (alpha.cos() - beta.cos() * gamma.cos()) / gamma.sin();
    let up = (beta.sin().powi(2) - across * across).sqrt();
    [
        [a, b * gamma.cos(), c * beta.cos()],
        [0.0, b * gamma.sin(), c * across],
        [0.0, 0.0, c * up],
    ]
}

/// Between -180° and 180°.
fn wrapped(angle: f64) -> f64 {
    angle - 360.0 * (angle / 360.0).round()
}

/// Rz(φ) Ry(θ) Rz(χ)
fn rotation([theta, phi, chi]: [f64; 3]) -> Matrix {
    let about_z = |angle: f64| {
        let (sin, cos) = angle.to_radians().sin_cos();
        [[cos, -sin, 0.0], [sin, cos, 0.0], [0.0, 0.0, 1.0]]
    };
    let (sin, cos) = theta.to_radians().sin_cos();
    let about_y = [[cos, 0.0, sin], [0.0, 1.0, 0.0], [-sin, 0.0, cos]];
    product(&about_z(phi), &product(&about_y, &about_z(chi)))
}

/// θ, φ and χ of a rotation. Where only φ ± χ has a meaning, φ is 0.
fn angles(r: &Matrix) -> [f64; 3] {
    let across = r[0][2].hypot(r[1][2]);
    let theta = across.atan2(r[2][2]);
    let [phi, chi] = match across < TINY {
        true => [0.0, r[1][0].atan2(r[1][1])],
        false => [r[1][2].atan2(r[0][2]), r[2][1].atan2(-r[2][0])],
    };
    [theta, phi, chi].map(f64::to_degrees)
}

/// How the angles go over.
enum Angles {
    /// Each by itself, with these factors.
    Each([f64; 3]),
    /// χ turns no atom.
    Direction,
    Together,
}

struct Move<'a> {
    turn: &'a Turn,
    /// From the old orthogonal axes to the new ones.
    frame: Matrix,
}

impl Move<'_> {
    fn tls(&self, own: &Tls) -> Tls {
        let turned = |m: Matrix| product(&self.frame, &product(&m, &transposed(&self.frame)));
        let symmetric = |[a, b, c, f, e, d]: [f64; 6]| {
            let m = turned([[a, d, e], [d, b, f], [e, f, c]]);
            PAIRS.map(|(i, j)| m[i][j])
        };
        let s = turned([0, 1, 2].map(|i| [0, 1, 2].map(|j| own.s[3 * i + j])));
        Tls {
            t: symmetric(own.t),
            l: symmetric(own.l),
            s: std::array::from_fn(|k| s[k / 3][k % 3]),
            uiso: own.uiso.clone(),
        }
    }

    fn angles(&self, own: [f64; 3], turns_atoms: bool) -> ([f64; 3], Angles) {
        let [theta, phi, chi] = own;
        let q = &self.frame;
        if 1.0 - q[2][2].abs() < TINY {
            let up = q[2][2].signum();
            let by = (up * q[1][0]).atan2(up * q[0][0]).to_degrees();
            if up > 0.0 {
                let phi = if by.abs() < TINY {
                    phi
                } else {
                    wrapped(phi + by)
                };
                return ([theta, phi, chi], Angles::Each([1.0; 3]));
            }
            // A half turn about y in front: Ry(180°) Rz(φ) Ry(θ) = Rz(180° - φ) Ry(180° - θ) Rz(180°).
            let angles = [
                180.0 - theta,
                wrapped(180.0 + by - phi),
                wrapped(chi + 180.0),
            ];
            return (angles, Angles::Each([-1.0, -1.0, 1.0]));
        }
        let turned = angles(&product(q, &rotation(own)));
        match turns_atoms {
            true => (turned, Angles::Together),
            false => ([turned[0], turned[1], chi], Angles::Direction),
        }
    }

    fn body(&self, own: &Body, angles: [f64; 3]) -> Body {
        Body {
            centre: self.turn.point(own.centre),
            angles,
            tls: own.tls.as_ref().map(|tls| self.tls(tls)),
            ..own.clone()
        }
    }
}

fn numbers<'a>(body: &Body, names: &'a [&'a str]) -> Vec<(&'a str, f64)> {
    let tls = body.tls.clone().unwrap_or_default();
    let all = [&body.centre[..], &tls.t, &tls.l, &tls.s];
    let own = [&PLACE[..], &T, &L, &S].into_iter().zip(all);
    let own = own.flat_map(|(names, values)| names.iter().zip(values));
    names
        .iter()
        .filter_map(|name| own.clone().find(|(own, _)| *own == name))
        .map(|(name, value)| (*name, *value))
        .collect()
}

/// The body at `params` on the new axes, with its parameters but for those of its own axes, which
/// stay.
pub(super) fn turned(
    turn: &Turn,
    own: &Body,
    [old, new]: [&[Phase]; 2],
    params: &Params,
    cells: &[Params; 2],
) -> Result<(Body, Vec<Block>), EngineError> {
    let across = product(&turn.direct, &inverse(&columns(turn.old)));
    let step = Move {
        turn,
        frame: product(&columns(turn.new), &across),
    };
    let prefix = format!("{}/{}", own.phase, own.name);
    let present = own.with_values(old, params)?;
    let chi = format!("{prefix}/chi");
    // With the cell as each pattern names it.
    let placed = |body: &Body, phases: &[Phase], cell: &Params| {
        let mut all = cell.clone();
        for own in body.parameters(phases)? {
            let state = State::Fixed;
            let value = own.default;
            all.insert(own.name, Param { value, state });
        }
        body.place(phases, &all)
    };
    let placed_before = placed(&present, old, &cells[0])?;
    let mut slopes = placed_before
        .atoms
        .values()
        .filter_map(|own| own.by.get(&chi));
    let turns_atoms = slopes.any(|slope| slope.abs() > TINY);
    let (angles, how) = step.angles(present.angles, turns_atoms);
    let made = step.body(&present, angles);
    let placed_after = placed(&made, new, &cells[1])?;

    let mut blocks = Vec::new();
    let known = |body: &Body, phases: &[Phase]| -> Result<Vec<String>, EngineError> {
        let all = body.parameters(phases)?.into_iter();
        Ok(all.map(|own| own.name).collect())
    };
    let (before, after) = (known(own, old)?, known(&made, new)?);
    for group in [&PLACE[..], &T, &L, &S] {
        let among = |all: &[String]| -> Vec<&str> {
            let is_there = |name: &&&str| all.contains(&format!("{prefix}/{name}"));
            group.iter().filter(is_there).copied().collect()
        };
        let (from, to) = (among(&before), among(&after));
        if from.len() != to.len() {
            return refuse(format!(
                "the centre of the rigid body {} has {} free numbers on the old axes and {} on the \
                 new ones",
                own.name,
                from.len(),
                to.len()
            ));
        }
        if from.is_empty() {
            continue;
        }
        let start = numbers(&made, &to);
        let mut by_old = Vec::new();
        for name in &from {
            let mut moved = params.clone();
            let param = moved.get_mut(&format!("{prefix}/{name}"));
            param.expect("a parameter of the body").value += 1.0;
            let moved = step.body(&own.with_values(old, &moved)?, angles);
            let moved = numbers(&moved, &to);
            let change = moved
                .iter()
                .zip(&start)
                .map(|(own, start)| tidy(own.1 - start.1));
            by_old.push(change.collect::<Vec<_>>());
        }
        let forward: Vec<Vec<f64>> = (0..to.len())
            .map(|j| by_old.iter().map(|own| own[j]).collect())
            .collect();
        let full = |names: &[&str]| {
            names
                .iter()
                .map(|name| format!("{prefix}/{name}"))
                .collect()
        };
        let back = inverse_of(&forward);
        blocks.push(Block {
            old: full(&from),
            new: full(&to),
            values: start.iter().map(|own| own.1).collect(),
            linear: back.map(|back| Linear { forward, back }),
            held: Default::default(),
        });
    }
    let of_angles = |which: std::ops::Range<usize>, factor: Option<f64>| {
        let names: Vec<_> = (ANGLES[which.clone()].iter())
            .map(|name| format!("{prefix}/{name}"))
            .collect();
        let linear = factor.map(|factor| Linear {
            forward: vec![vec![factor]],
            back: vec![vec![factor]],
        });
        let held = [&placed_before, &placed_after].map(|placed| {
            let is_held = |name: &&String| placed.held.contains_key(*name);
            names.iter().filter(is_held).cloned().collect()
        });
        Block {
            old: names.clone(),
            new: names,
            values: angles[which].to_vec(),
            linear,
            held,
        }
    };
    match how {
        Angles::Each(factors) => {
            let each = factors.into_iter().enumerate();
            blocks.extend(each.map(|(i, factor)| of_angles(i..i + 1, Some(factor))));
        }
        Angles::Direction => {
            // An angle that turns nothing is no unknown of the other two.
            blocks.extend([of_angles(0..2, None), of_angles(2..3, Some(1.0))]);
        }
        Angles::Together => blocks.push(of_angles(0..3, None)),
    }
    Ok((made, blocks))
}

/// Whether a fit on the new axes would turn the body about one axis by two of its angles.
pub(super) fn is_at_pole(body: &Body, params: &Params) -> bool {
    let is_free = |name: &str| {
        let own = params.get(&format!("{}/{}/{name}", body.phase, body.name));
        own.is_some_and(|own| matches!(own.state, State::Free { .. }))
    };
    let sin = body.angles[0].to_radians().sin();
    sin.abs() < 1.0e-6 && is_free("phi") && is_free("chi")
}
