//! Conical structures of Hastings and Corliss (Phys. Rev. 126, 556 (1962)): each atom of the cell
//! has a moment on a cone, `Mom`·cos β along its axis and `Mom`·sin β turning about it with k.

use std::fmt::Write;

use crate::engine::space_group;
use crate::magnetic::{Helix, Spherical, SphericalAxes};

use super::links::{Links, Unit};
use super::magnetic::{Magnetic, effective, form_factor, moves, refine_wave, waves};
use super::{Log, Member, Setting};
use crate::pcr::model::{Moment, Param};

/// Of an atom: `Mom`, `Phic` and `Phase`.
struct Cone<'a> {
    label: &'a str,
    line: usize,
    given: [Param; 3],
    /// What `EFF_MOMENT` multiplies the moment with.
    effect: f64,
}

impl<'a> Cone<'a> {
    fn new(label: &'a str, moment: &Moment, effect: f64) -> Self {
        Self {
            label,
            line: moment.numbers.line,
            given: std::array::from_fn(|i| moment.values[i]),
            effect,
        }
    }

    fn values(&self) -> [f64; 3] {
        self.given.map(|p| p.item.value.get())
    }

    /// Along the axis and across it.
    fn sizes(&self) -> [f64; 2] {
        let [size, angle, _] = self.values();
        let (sin, cos) = angle.to_radians().sin_cos();
        [size * cos, size * sin].map(|v| {
            if v.abs() < 1.0e-9 {
                0.0
            } else {
                v * self.effect
            }
        })
    }

    /// What moves size and angle: number and multiplier.
    fn codes(&self, links: &Links) -> [Option<(u32, f64)>; 2] {
        [self.given[0], self.given[1]].map(|p| {
            let code = (p.item.parameter(), p.item.multiplier());
            links.can_move(p).then_some(code)
        })
    }

    fn is_same(&self, other: &Self, links: &Links) -> bool {
        let codes = self.codes(links);
        codes == other.codes(links)
            && codes.iter().flatten().all(|(number, _)| *number != 0)
            && self.values()[..2] == other.values()[..2]
    }

    fn is_apart(&self, other: &Self, links: &Links) -> bool {
        let [own, others] = [self, other].map(|cone| cone.codes(links));
        let mut pairs = own
            .iter()
            .flatten()
            .flat_map(|a| others.iter().flatten().map(move |b| (a, b)));
        pairs.all(|(a, b)| a.0 != b.0 || a.0 == 0)
    }
}

/// Two directions across the axis, right-handed with it, in the axes of [`Spherical`].
struct Frame {
    across: [[f64; 3]; 2],
    /// Cosine of the angle to z, where the axis is along it.
    upright: Option<f64>,
}

impl Frame {
    fn new(phi: f64, theta: f64) -> Self {
        let (sin_phi, cos_phi) = phi.to_radians().sin_cos();
        let (sin, cos) = theta.to_radians().sin_cos();
        Self {
            across: [
                [cos * cos_phi, cos * sin_phi, -sin],
                [-sin_phi, cos_phi, 0.0],
            ],
            upright: (sin.abs() < 1.0e-6).then(|| cos.signum()),
        }
    }

    /// `theta` and `phi` of the direction `turn` degrees from the first.
    fn at(&self, turn: f64) -> [f64; 2] {
        let (sin, cos) = turn.to_radians().sin_cos();
        let [x, y, z]: [f64; 3] =
            std::array::from_fn(|i| cos * self.across[0][i] + sin * self.across[1][i]);
        let tidy = |v: f64| (v * 1.0e9).round() / 1.0e9;
        [x.hypot(y).atan2(z), y.atan2(x)].map(|angle| tidy(angle.to_degrees()))
    }
}

/// The moments of a conical phase.
pub fn cones(
    setting: &Setting,
    member: &Member,
    labels: &[String],
    axes: &SphericalAxes,
    links: &mut Links,
    log: &mut Log,
) -> Option<Magnetic> {
    let Member { phase, name, .. } = member;
    let control = phase.control.line;
    let of_operators = space_group(&[]).ok().map(|group| moves(phase, &group))?;
    let count = match of_operators {
        Ok(moves) => moves.len(),
        Err(issue) => {
            log.fatal(issue.line, &issue.item, issue.reason);
            return None;
        }
    };
    if count > 1 {
        let reason = "the program uses no operators in a conical phase, and none are used here: \
                      the moments are those of the atoms written, so write all of the cell";
        log.note(control, "Nsym", reason);
    }
    let effect = effective(phase).unwrap_or(1.0);
    let (own, _) = waves(phase, &[[0.0; 3]]);
    let wave = match own.as_slice() {
        [wave] if wave.is_pair => wave,
        _ => {
            log.fatal(
                control,
                "Nvk",
                "a cone turns with one vector and its opposite, Nvk -1",
            );
            return None;
        }
    };

    let mut all: Vec<Cone> = Vec::new();
    let mut axis = None;
    for (atom, label) in phase.atoms.iter().zip(labels) {
        let moment = atom.moment.as_ref()?;
        axis.get_or_insert([moment.values[3], moment.values[4]]);
        all.push(Cone::new(label, moment, effect));
    }
    let axis = axis?;
    let axis_moves = axis.iter().any(|param| links.can_move(*param));
    let [phi, theta] = axis.map(|p| p.item.value.get());
    let frame = Frame::new(phi, theta);
    // Directions by angles of their own do not turn about an axis elsewhere.
    let is_helix = axis_moves
        || frame.upright.is_none() && all.iter().any(|cone| links.can_move(cone.given[2]));
    let mut follow_axis = [Vec::new(), Vec::new()];
    let vector = wave.k.map(|v| v.item.value.get());
    // With Irf -1 the program has the satellites alone.
    let has_mean = member.contribution.control.item.irf != -1;
    let vectors = match has_mean {
        true => vec![[0.0; 3], vector],
        false => vec![vector],
    };
    let suffix = if has_mean { "_2" } else { "" };

    let mut toml = String::new();
    let mut done: Vec<&Cone> = Vec::new();
    for (index, cone) in all.iter().enumerate() {
        let Cone {
            label, line, given, ..
        } = cone;
        let [size, half_angle, turn] = *given;
        let [along, across] = cone.sizes();
        if size.item.value.get() == 0.0 && !links.can_move(size) {
            continue;
        }
        let form = form_factor(setting, &phase.atoms[index], label, log)?;
        let parameter = |of: &str| format!("{name}/{label}/{of}");
        let turning = ["size", "isize"].map(|of| parameter(&format!("{of}{suffix}")));
        for name in &turning {
            links.set(name, across.abs());
        }
        if has_mean {
            links.set(parameter("size"), along.abs());
        }

        if links.can_move(half_angle) {
            let is_clear = |cone: &Cone| {
                let mut others = all.iter();
                others.all(|other| cone.is_same(other, links) || cone.is_apart(other, links))
            };
            let is_first = !(is_clear(cone) && done.iter().any(|other| cone.is_same(other, links)));
            if !is_clear(cone) || !links.can_move(size) {
                let reason = format!(
                    "{label}: the moments along and across the axis of the cone are refined \
                     instead; a fixed size and codewords shared with other atoms are lost"
                );
                log.note(*line, "Phic", reason);
            }
            if is_first {
                let tied: Vec<&Cone> = match is_clear(cone) {
                    true => (all[index..].iter())
                        .filter(|other| std::ptr::eq(*other, cone) || cone.is_same(other, links))
                        .collect(),
                    false => vec![cone],
                };
                let names = |parts: &[&str], suffix: &str| -> Vec<String> {
                    let of = |cone: &&Cone| {
                        let of = |part: &&str| format!("{name}/{}/{part}{suffix}", cone.label);
                        parts.iter().map(of).collect::<Vec<_>>()
                    };
                    tied.iter().flat_map(of).collect()
                };
                if has_mean {
                    links.free_together(names(&["size"], ""), along.abs());
                }
                links.free_together(names(&["size", "isize"], suffix), across.abs());
            }
        } else if links.can_move(size) {
            let unit = |part: f64| Unit::scale(part.abs() / size.item.value.get());
            if has_mean && along != 0.0 {
                links.refine(parameter("size"), size, unit(along), log);
            }
            if across != 0.0 {
                let names = turning.clone().map(|name| (name, unit(across)));
                links.refine_together(names.into(), size, log);
            }
        }
        done.push(cone);

        let start = if across < 0.0 { 180.0 } else { 0.0 };
        // The program's `Phase` is met at the atom itself, k·r after the origin of the cell.
        let place = phase.atoms[index].site.values();
        let after: f64 = (0..3).map(|i| vector[i] * place[i].item.value.get()).sum();
        let moves_after = (0..3).any(|i| {
            (links.can_move(wave.k[i]) && place[i].item.value.get() != 0.0)
                || (links.can_move(place[i]) && vector[i] != 0.0)
        });
        if moves_after {
            let reason = format!(
                "{label}: the program turns the moment with k·r of the atom while these are \
                 refined; here it keeps the turn of the start"
            );
            log.note(*line, "Phase", reason);
        }
        let turned = start + TURN * (turn.item.value.get() + after);
        if is_helix {
            let mut moments = Vec::new();
            let mut follow = |suffix: &str, turn: f64, own: [f64; 2]| {
                let gains = [(1.0, phi), (turn, theta)];
                for (n, (last, (gain, given))) in ["phi", "theta"].iter().zip(gains).enumerate() {
                    let name = parameter(&format!("{last}{suffix}"));
                    links.set(&name, own[n]);
                    follow_axis[n].push((name, Unit::meeting(gain, given, own[n])));
                }
            };
            if has_mean {
                let (turn, own) = match along < 0.0 {
                    true => (-1.0, [phi + 180.0, 180.0 - theta]),
                    false => (1.0, [phi, theta]),
                };
                follow("", turn, own);
                let real = axes.components(Spherical {
                    size: along.abs(),
                    theta: own[1],
                    phi: own[0],
                });
                moments.push(format!("{{ real = {real:?} }}"));
            }
            follow(suffix, 1.0, [phi, theta]);
            let chi = turned - 360.0 * (turned / 360.0).round();
            let name = parameter(&format!("chi{suffix}"));
            links.set(&name, chi);
            if links.can_move(turn) {
                let unit = Unit::meeting(TURN, turn.item.value.get(), chi);
                links.refine(name, turn, unit, log);
            }
            let [real, imaginary] = axes.helix_components(Helix {
                sizes: [across.abs(); 2],
                theta,
                phi,
                chi,
            });
            moments.push(format!("{{ real = {real:?}, imaginary = {imaginary:?} }}"));
            let moments = moments.join(", ");
            write!(
                toml,
                "\n[[phase.magnetic.moments.atoms]]\nname = {label:?}\nsite = {label:?}\n\
                 image = \"x,y,z\"\nform_factor = {form}\nform = \"helix\"\nmoments = [{moments}]\n"
            )
            .ok()?;
            continue;
        }
        let [real, imaginary] = [0.0, QUARTER].map(|quarter| frame.at(turned + quarter));
        let mean = if along < 0.0 {
            [180.0 - theta, phi + 180.0]
        } else {
            [theta, phi]
        };
        let mut directions = vec![("", suffix, real), ("i", suffix, imaginary)];
        if has_mean {
            directions.push(("", "", mean));
        }
        for (letter, suffix, [theta, phi]) in directions {
            links.set(parameter(&format!("{letter}theta{suffix}")), theta);
            links.set(parameter(&format!("{letter}phi{suffix}")), phi);
        }
        if links.can_move(turn) {
            let up = frame.upright?;
            let of = |[_, phi]: [f64; 2]| Unit::meeting(up * TURN, turn.item.value.get(), phi);
            let names = [("phi", real), ("iphi", imaginary)];
            let names = names.map(|(n, at)| (parameter(&format!("{n}{suffix}")), of(at)));
            links.refine_together(names.into(), turn, log);
        }

        let of = |size: f64, [theta, phi]: [f64; 2]| {
            axes.components(Spherical {
                size: size.abs(),
                theta,
                phi,
            })
        };
        let mut moments = Vec::new();
        if has_mean {
            let mean = of(along, mean);
            moments.push(format!(
                "{{ real = {mean:?}, imaginary = [0.0, 0.0, 0.0] }}"
            ));
        }
        let [real, imaginary] = [real, imaginary].map(|at| of(across, at));
        moments.push(format!("{{ real = {real:?}, imaginary = {imaginary:?} }}"));
        let moments = moments.join(", ");
        write!(
            toml,
            "\n[[phase.magnetic.moments.atoms]]\nname = {label:?}\nsite = {label:?}\n\
             image = \"x,y,z\"\nform_factor = {form}\nspherical = true\nmoments = [{moments}]\n"
        )
        .ok()?;
    }
    if toml.is_empty() {
        log.fatal(control, "atoms", "no atom of the phase has a moment");
        return None;
    }
    for (names, param) in follow_axis.into_iter().zip(axis) {
        if links.can_move(param) {
            links.refine_together(names, param, log);
        }
    }
    refine_wave(name, vectors.len() - 1, wave, false, links, log);
    let head =
        format!("\n[phase.magnetic]\nnuclear = false\nwaves = {vectors:?}\noperations = []\n");
    Some(Magnetic {
        toml: head + &toml,
        domains: String::new(),
        per_occ: vec![Some(1.0); phase.atoms.len()],
        mates: vec![false; phase.atoms.len()],
        sizes: Vec::new(),
    })
}

/// Degrees by which the moment turns with `Phase`, and from the real to the imaginary part.
const TURN: f64 = 360.0;
const QUARTER: f64 = 90.0;
