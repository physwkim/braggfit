//! The densities of moments along a field, which the program has in flipping ratios alone.

use std::collections::BTreeMap;
use std::fmt::Write;

use crate::engine::{
    MagneticCurve, MagneticFormFactor, Multipole, OrbitalRadial, Orbitals, Phase as Known,
    RadialTerm, cell_axes,
};

use super::codes::Codes;
use super::magnetic::{Along, along};
use super::pattern::Plan;
use super::scattering::Kinds;
use super::{Loss, at};
use crate::pcr::convert::{
    BOHR, cartesian, expanded, frame, harmonic, mean_size, orders, rotations_at, symmetrized,
};
use crate::pcr::model::{Axes, Density, Moment, Param, Phase};
use num_complex::Complex64;

type Matrix = [[f64; 3]; 3];
type Made = Result<(&'static str, Density), &'static str>;

const USUAL: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
const LINE: usize = 7;
const LONGEST: usize = 6;
/// Of `MPOL` and of an orbital, of one of l = 3 and of `MULT`.
const SHORT: usize = 14;
const OCTUPLE: usize = 21;
const LONG: usize = 32;
/// Where the coefficients of l = 1 … 4 begin in `MULT`, and their exponents.
const PARTS: [(usize, usize); 4] = [(4, 7), (8, 13), (14, 21), (22, 31)];

/// The ⟨j⟩ of ions, of which the file has the names alone.
pub type Table = BTreeMap<(String, u8), RadialTerm>;

/// `ion n A a B b C c D`.
pub fn lines(table: &Table) -> String {
    let mut text = String::new();
    for ((ion, order), term) in table {
        let _ = write!(text, "{ion} {order}");
        for value in term.gaussians.iter().flatten() {
            let _ = write!(text, " {value:?}");
        }
        let _ = writeln!(text, " {:?}", term.constant);
    }
    text
}

/// One atom, whose shape is told by parameters that begin with `prefix`.
struct Shape<'a> {
    plan: &'a Plan<'a>,
    phase: &'a Known,
    bearer: &'a Along,
    prefix: String,
}

impl Shape<'_> {
    fn name(&self, codes: &Codes, own: &str) -> String {
        (self.plan.scope).name(codes, &format!("{}/{own}", self.prefix))
    }

    /// The moment times a part of the density, which stands alone in the file.
    fn part(&self, parts: &[(String, f64)], codes: &mut Codes) -> Param {
        let first = self.bearer.moment;
        let share = parts.iter().map(|(name, gain)| gain * codes.value(name));
        let share: f64 = share.sum();
        let is_free = parts.iter().any(|(name, _)| !codes.is_fixed(name));
        for (name, _) in parts {
            codes.claim(name);
        }
        let terms: Vec<(String, f64)> = if is_free {
            let own = parts
                .iter()
                .map(|(name, gain)| (name.clone(), gain * first));
            own.collect()
        } else {
            let own = self.bearer.terms.iter();
            own.map(|(name, gain)| (name.clone(), gain * share))
                .collect()
        };
        codes.linear(first * share, &terms)
    }

    fn moment(&self, gain: f64, codes: &mut Codes) -> Param {
        let terms: Vec<(String, f64)> = (self.bearer.terms.iter())
            .map(|(name, own)| (name.clone(), own * gain))
            .collect();
        codes.linear(self.bearer.moment * gain, &terms)
    }

    fn site(&self) -> [f64; 3] {
        self.phase.sites()[self.bearer.site].xyz
    }

    fn made(&self, factor: &MagneticFormFactor, more: &[Multipole], codes: &mut Codes) -> Made {
        match &factor.curve {
            MagneticCurve::Integrals(terms) => self.integrals(terms, more, codes),
            MagneticCurve::Slater(_) => self.multipoles(more, codes, factor),
            MagneticCurve::Orbitals(own) if more.is_empty() => self.orbital(own, codes),
            MagneticCurve::Orbitals(_) => Err("an orbital with multipoles beside it"),
            MagneticCurve::Table(_) => {
                Err("a density along the field has no form factor from a table in the program")
            }
        }
    }

    fn integrals(&self, terms: &[RadialTerm], more: &[Multipole], codes: &mut Codes) -> Made {
        let mut fixed = [0.0; 4];
        for term in terms {
            fixed[usize::from(term.order / 2).min(3)] += term.weight;
        }
        if fixed[0] == 0.0 {
            return Err("a form factor without a \u{27e8}j0\u{27e9}");
        }
        let mut values = vec![Param::default(); SHORT];
        values[0] = self.moment(fixed[0], codes);
        for (n, own) in fixed.iter().enumerate().skip(1) {
            values[n] = self.moment(*own, codes);
        }
        for own in more {
            let Multipole::Isotropic { isotropic } = own else {
                return Err(
                    "a multipole of a table that is not the same in all directions, for which \
                     the program has functions with an exponent alone",
                );
            };
            let place = usize::from(isotropic.order / 2);
            if !(1..=3).contains(&place) || fixed[place] != 0.0 {
                return Err("two parts of one order from a table");
            }
            let name = self.name(codes, &format!("isotropic_{}", isotropic.order));
            values[place] = self.part(&[(name, 1.0)], codes);
        }
        let density = Density {
            values,
            exponents: None,
            frame: None,
        };
        Ok(("MPOL", density))
    }

    fn multipoles(
        &self,
        more: &[Multipole],
        codes: &mut Codes,
        factor: &MagneticFormFactor,
    ) -> Made {
        let MagneticCurve::Slater(main) = &factor.curve else {
            return Err("no spherical part");
        };
        let mut values = vec![Param::default(); LONG];
        let mut powers = vec![i32::from(main.power); 6];
        values[0] = self.moment(1.0, codes);
        values[1] = codes.scaled(&self.name(codes, "zeta"), BOHR);
        let (to, back) = cell_axes(self.phase.cell());
        let site = rotations_at(self.phase.space_group(), self.site());
        let ours = frame(&site, &to);
        for own in more {
            let Multipole::Slater { slater } = own else {
                return Err("parts of a table beside those with an exponent");
            };
            let degree = usize::from(slater.order);
            let zeta = self.name(codes, &format!("multipole_zeta_{degree}"));
            let zeta = codes.scaled(&zeta, BOHR);
            if degree == 0 {
                powers[1] = i32::from(slater.power);
                values[3] = zeta;
                let name = self.name(codes, "multipole_0_0");
                values[2] = self.part(&[(name, 1.0)], codes);
                continue;
            }
            let Some((from, place)) = PARTS.get(degree - 1) else {
                return Err("a multipole of an order above 4");
            };
            powers[degree + 1] = i32::from(slater.power);
            values[*place] = zeta;
            // FullProf applies the operators of the group in the axes of the density, which are
            // therefore those of the crystal.
            let functions = symmetrized(degree, &site, (&to, &back), &ours);
            let functions: Vec<(String, Vec<f64>)> = (functions.into_iter())
                .map(|(label, function)| {
                    let turned = expanded(degree, &USUAL, |u| {
                        let u = ours.map(|row| (0..3).map(|i| row[i] * u[i]).sum());
                        let parts = orders(degree).zip(&function);
                        parts.map(|(m, own)| own * harmonic(degree, m, u)).sum()
                    });
                    (label, turned)
                })
                .collect();
            for (at, m) in orders(degree).enumerate() {
                let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
                let gain = sign * mean_size(degree, m) / 2.0;
                let parts: Vec<(String, f64)> = (functions.iter())
                    .filter(|(_, function)| function[at].abs() > 1.0e-9)
                    .map(|(label, function)| {
                        let name = self.name(codes, &format!("multipole_{label}"));
                        (name, gain * function[at])
                    })
                    .collect();
                if !parts.is_empty() {
                    let place = from + (m + slater.order as i32) as usize;
                    values[place] = self.part(&parts, codes);
                }
            }
            let is_centred = (self.phase.space_group().rotations()).contains(&[
                [-1, 0, 0],
                [0, -1, 0],
                [0, 0, -1],
            ]);
            if degree % 2 == 1 && is_centred && !functions.is_empty() {
                codes.leave(
                    format!("{}: multipoles of l = {degree}", self.prefix),
                    "FullProf does not turn them over at an inversion centre",
                    Loss::Program,
                );
            }
        }
        let density = Density {
            values,
            exponents: Some(at(powers)),
            frame: Some(at(turned(&USUAL, &back, codes))),
        };
        Ok(("MULT", density))
    }

    fn orbital(&self, own: &Orbitals, codes: &mut Codes) -> Made {
        let degree = i32::from(own.degree);
        let kind = match (degree, &own.s) {
            (1, None) => "DIPO",
            (1, Some(_)) => "DISP",
            (2, None) => "QUAD",
            (3, None) => "HXAP",
            _ => return Err("an s orbital mixed into one with l above 1"),
        };
        let mut values = vec![self.moment(1.0, codes)];
        let (to, back) = cell_axes(self.phase.cell());
        let local = match own.axes {
            Some([z, x]) => upright(&to, z, x).ok_or("axes of an orbital along one line")?,
            None => {
                let site = rotations_at(self.phase.space_group(), self.site());
                frame(&site, &to)
            }
        };
        let follows = |rotation| {
            let own = cartesian(rotation, (&to, &back));
            let [one, other] = [times(&local, &own), times(&own, &local)];
            (one.as_flattened().iter())
                .zip(other.as_flattened())
                .all(|(a, b)| (a - b).abs() < 1.0e-6)
        };
        // FullProf applies the operators of the group in the axes of the density.
        let local = if self.phase.space_group().rotations().iter().all(follows) {
            values.extend(self.coefficients(own, codes)?);
            local
        } else {
            values.extend(self.along_the_crystal(own, &local, codes));
            USUAL
        };
        let (model, power, zeta) = self.radial(&own.radial, "zeta", codes)?;
        values.push(zeta);
        let mut powers = vec![power, model];
        if let Some(s) = &own.s {
            let (other, power, zeta) = self.radial(&s.radial, "zeta_s", codes)?;
            if (other < 0) != (model < 0) || model >= 0 && other != model {
                return Err("an s and a p orbital with radial functions of two kinds");
            }
            values.push(zeta);
            powers.insert(1, power);
            let reason = "the program makes the interference of s and p smaller by a factor \
                          2^(np + ns + 2)";
            codes.leave(&self.prefix, reason, Loss::Program);
        }
        if model >= 0 && power > degree + 1 {
            let reason = "the program does not normalize the functions of hydrogen with n above \
                          l + 1";
            codes.leave(&self.prefix, reason, Loss::Program);
        }
        let size = if degree == 3 { OCTUPLE } else { SHORT };
        values.resize(
            values.len().max(size).next_multiple_of(LINE),
            Param::default(),
        );
        let density = Density {
            values,
            exponents: Some(at(powers)),
            frame: Some(at(turned(&local, &back, codes))),
        };
        Ok((kind, density))
    }

    /// The coefficients in the axes of the orbital.
    fn coefficients(&self, own: &Orbitals, codes: &mut Codes) -> Result<Vec<Param>, &'static str> {
        let degree = i32::from(own.degree);
        let mut values = Vec::new();
        let first = own.coefficients.first().map(|own| own.m);
        for m in listed(degree) {
            let given = own.coefficients.iter().find(|own| i32::from(own.m) == m);
            let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
            let pair = match given {
                None => [Param::default(); 2],
                Some(given) if Some(given.m) == first => polar(
                    [given.real, given.imaginary.unwrap_or(0.0)].map(|v| sign * v),
                    codes,
                ),
                Some(given) => self.coefficient(&order(m), given.imaginary.is_some(), sign, codes),
            };
            // The first has no phase in the file.
            if m == degree {
                if pair[1].item.value.get() != 0.0 {
                    return Err("a first coefficient that is not real");
                }
                values.push(pair[0]);
            } else {
                values.extend(pair);
            }
        }
        if let Some(s) = &own.s {
            values.extend(self.coefficient("s", s.imaginary.is_some(), 1.0, codes));
        }
        Ok(values)
    }

    /// The coefficients in the axes of the crystal, of the orbital that has them in `local`.
    fn along_the_crystal(&self, own: &Orbitals, local: &Matrix, codes: &mut Codes) -> Vec<Param> {
        let what = "a coefficient of an orbital along axes the operators of the group do not keep, \
                    turned to those of the crystal";
        let degree = usize::from(own.degree);
        let mut value = |label: &str, has_imaginary: bool| {
            let mut part = |kind: &str| {
                let name = self.name(codes, &format!("orbital_{kind}{label}"));
                codes.constant(&name, what)
            };
            let real = part("");
            Complex64::new(real, if has_imaginary { part("i_") } else { 0.0 })
        };
        let given: Vec<(i32, Complex64)> = (own.coefficients.iter().enumerate())
            .map(|(n, own)| {
                let m = i32::from(own.m);
                let first = Complex64::new(own.real, own.imaginary.unwrap_or(0.0));
                match n {
                    0 => (m, first),
                    _ => (m, value(&order(m), own.imaginary.is_some())),
                }
            })
            .collect();
        let s = (own.s.as_ref()).map(|own| value("s", own.imaginary.is_some()));
        let turned = |part: fn(&Complex64) -> f64| {
            expanded(degree, &USUAL, |u| {
                let u = local.map(|row| (0..3).map(|i| row[i] * u[i]).sum());
                let parts = given.iter();
                parts
                    .map(|(m, own)| part(own) * harmonic(degree, *m, u))
                    .sum()
            })
        };
        let [real, imaginary] = [turned(|own| own.re), turned(|own| own.im)];
        let turned: BTreeMap<i32, Complex64> = orders(degree)
            .zip(real.into_iter().zip(imaginary))
            .map(|(m, (re, im))| (m, Complex64::new(re, im)))
            .collect();
        // The first has no phase in the file, and that of all of them together is free.
        let highest = degree as i32;
        let first = turned[&highest];
        let phase = match first.norm() {
            size if size > 1.0e-9 => first.conj() / size,
            _ => Complex64::ONE,
        };
        let mut part = |value: Complex64| {
            let own = value * phase;
            polar(
                [own.re, own.im].map(|v| if v.abs() < 1.0e-9 { 0.0 } else { v }),
                codes,
            )
        };
        let mut values: Vec<Param> = listed(highest)
            .flat_map(|m| part(turned[&m] * if m % 2 == 0 { 1.0 } else { -1.0 }))
            .collect();
        values.remove(1);
        values.extend(s.into_iter().flat_map(part));
        values
    }

    /// Size and phase.
    fn coefficient(
        &self,
        label: &str,
        is_complex: bool,
        sign: f64,
        codes: &mut Codes,
    ) -> [Param; 2] {
        let real = self.name(codes, &format!("orbital_{label}"));
        if !is_complex {
            return [codes.scaled(&real, sign), Param::default()];
        }
        let imaginary = self.name(codes, &format!("orbital_i_{label}"));
        if !codes.is_active(&imaginary) {
            codes.claim(&imaginary);
            return [codes.scaled(&real, sign), Param::default()];
        }
        let what = "a coefficient of size and phase in the program";
        let parts = [real, imaginary].map(|name| sign * codes.constant(&name, what));
        polar(parts, codes)
    }

    /// The model, the power or shell, and the exponent.
    fn radial(
        &self,
        own: &OrbitalRadial,
        name: &str,
        codes: &mut Codes,
    ) -> Result<(i32, i32, Param), &'static str> {
        let name = self.name(codes, name);
        match own {
            OrbitalRadial::Integrals(_) => {
                Err("an orbital with the radial integrals of a table, which the program has not")
            }
            OrbitalRadial::Slater { power, .. } => {
                let power = i32::from(*power);
                Ok((-power, power, codes.scaled(&name, 1.0)))
            }
            OrbitalRadial::Hydrogen { shell, .. } => {
                let zeta = codes.scaled(&name, f64::from(*shell) * BOHR);
                Ok((i32::from(*shell), i32::from(*shell), zeta))
            }
        }
    }
}

/// The orders of the coefficients in the order of the file.
fn listed(degree: i32) -> impl Iterator<Item = i32> {
    let pairs = (1..=degree).rev().flat_map(|m| [m, -m]);
    pairs.chain([0])
}

/// `2-` of the order −2.
fn order(m: i32) -> String {
    match m {
        0 => "0".to_owned(),
        _ => format!("{}{}", m.abs(), if m > 0 { "+" } else { "-" }),
    }
}

fn times(a: &Matrix, b: &Matrix) -> Matrix {
    a.map(|row| [0, 1, 2].map(|j| (0..3).map(|i| row[i] * b[i][j]).sum()))
}

fn polar([real, imaginary]: [f64; 2], codes: &mut Codes) -> [Param; 2] {
    let mut fixed = |value| super::constant(codes.number("a coefficient of a density", value));
    if imaginary == 0.0 {
        return [real, 0.0].map(&mut fixed);
    }
    [real.hypot(imaginary), imaginary.atan2(real).to_degrees()].map(&mut fixed)
}

/// Axes with z along one lattice vector and x towards another.
fn upright(to: &Matrix, z: [f64; 3], x: [f64; 3]) -> Option<Matrix> {
    let place = |v: [f64; 3]| to.map(|row| (0..3).map(|i| row[i] * v[i]).sum::<f64>());
    let dot = |a: [f64; 3], b: [f64; 3]| (0..3).map(|i| a[i] * b[i]).sum::<f64>();
    let unit = |v: [f64; 3]| {
        let size = dot(v, v).sqrt();
        (size > 1.0e-6).then(|| v.map(|own| own / size))
    };
    let z = unit(place(z))?;
    let x = place(x);
    let along = dot(x, z);
    let x = unit([0, 1, 2].map(|i| x[i] - along * z[i]))?;
    let y = [0, 1, 2].map(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        z[j] * x[k] - z[k] * x[j]
    });
    Some([x, y, z])
}

/// The angle and the direction in the cell that the usual axes are turned about.
fn turned(axes: &Matrix, back: &Matrix, codes: &mut Codes) -> Axes {
    let cos = ((axes[0][0] + axes[1][1] + axes[2][2] - 1.0) / 2.0).clamp(-1.0, 1.0);
    // The rows are the axes, so that the matrix is that of the turn back.
    let twice = [0, 1, 2].map(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        axes[j][k] - axes[k][j]
    });
    let sin = twice.iter().map(|v| v * v).sum::<f64>().sqrt() / 2.0;
    let angle = sin.atan2(cos);
    let about = if angle < 1.0e-9 {
        [0.0, 0.0, 1.0]
    } else if cos > -1.0 + 1.0e-9 {
        twice
    } else {
        // Half a turn: R = 2 n nᵀ − 1.
        let squares = [0, 1, 2].map(|i| (axes[i][i] + 1.0) / 2.0);
        let most = (0..3).fold(0, |a, b| if squares[b] > squares[a] { b } else { a });
        [0, 1, 2].map(|i| {
            if i == most {
                squares[i]
            } else {
                axes[most][i] / 2.0
            }
        })
    };
    let size = about.iter().map(|v| v * v).sum::<f64>().sqrt();
    let about = back.map(|row| (0..3).map(|i| row[i] * about[i] / size).sum::<f64>());
    let [x, y, z] = about;
    Axes::Turned([angle.to_degrees(), x, y, z].map(|v| codes.number("the axes of a density", v)))
}

/// `Fe3` of the ion of a form factor, if it is one of the element.
fn ion(factor: &MagneticFormFactor, element: &str) -> Option<String> {
    let ion = factor.ion.as_deref()?.trim_end_matches('+');
    let charge = ion.get(element.len()..)?;
    let is_own = ion[..element.len()].eq_ignore_ascii_case(element);
    let is_charge = charge.len() == 1 && charge.chars().all(|c| c.is_ascii_digit());
    (is_own && is_charge).then(|| format!("{element}{charge}"))
}

/// `start` with a sign or a number after it, or the label as it is if it begins so.
fn label(start: &str, now: &str, taken: &[String]) -> String {
    let rest = now.strip_prefix(start);
    let is_fit = rest.is_some_and(|rest| !rest.starts_with(|c: char| c.is_ascii_alphabetic()));
    let numbered = (1..).map(|n| format!("{start}_{n}"));
    let mut names = is_fit.then(|| now.to_owned()).into_iter().chain(numbered);
    names
        .find(|name| !taken.contains(name))
        .map(|name| name.chars().take(LONGEST).collect())
        .unwrap_or_default()
}

/// Makes of a phase of nuclei that of flipping ratios.
pub fn add(
    made: &mut Phase,
    (plan, phase): (&Plan, &Known),
    kinds: &Kinds,
    codes: &mut Codes,
    table: &mut Table,
) {
    let Some(field) = plan.list.as_ref().and_then(|list| list.field) else {
        return;
    };
    let what = format!("the moments of {}", phase.name);
    made.control.item.jbt = 10;
    if made.symmetry.is_some() {
        let reason = "a space group without a symbol beside a density along the field";
        codes.leave(&what, reason, Loss::File);
    }
    for atom in &mut made.atoms {
        atom.moment = Some(Moment {
            numbers: at([0, 0]),
            values: Vec::new(),
            spherical: false,
        });
    }
    let bearers = match along(plan, phase, field, codes) {
        Ok(bearers) => bearers,
        Err(reason) => return codes.leave(what, reason, Loss::File),
    };
    let sites = phase.sites();
    for bearer in &bearers {
        let element = &sites[bearer.site].element;
        let whose = format!("the density of {}/{}", phase.name, bearer.name);
        let shape = Shape {
            plan,
            phase,
            bearer,
            prefix: format!("{}/{}", phase.name, bearer.name.replace('/', "_")),
        };
        let (kind, density) = match shape.made(&bearer.factor, &bearer.multipoles, codes) {
            Ok(made) => made,
            Err(reason) => {
                codes.leave(whose, reason, Loss::File);
                continue;
            }
        };
        if !kinds
            .name(&phase.name, &sites[bearer.site].label)
            .eq_ignore_ascii_case(element)
        {
            let reason = "the program gives it the length of the nucleus of its element, and \
                          another atom of the element has another";
            codes.leave(&whose, reason, Loss::Curve);
        }
        let mut start = element.clone();
        if kind == "MPOL" {
            let Some(ion) = ion(&bearer.factor, element) else {
                let reason = "its form factor names no ion, whose \u{27e8}j\u{27e9} the program \
                              would take";
                codes.leave(whose, reason, Loss::File);
                continue;
            };
            let MagneticCurve::Integrals(terms) = &bearer.factor.curve else {
                continue;
            };
            let more = bearer.multipoles.iter().filter_map(|own| match own {
                Multipole::Isotropic { isotropic } => Some(isotropic),
                _ => None,
            });
            for term in terms.iter().chain(more) {
                let key = (format!("{ion}+"), term.order);
                let own = RadialTerm {
                    weight: 1.0,
                    ..*term
                };
                if table.insert(key, own).is_some_and(|known| known != own) {
                    let reason = "two form factors of one ion";
                    codes.leave(&whose, reason, Loss::File);
                }
            }
            start = ion;
        }
        let others = made
            .atoms
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != bearer.site);
        let taken: Vec<String> = others.map(|(_, atom)| atom.label.clone()).collect();
        let Some(atom) = made.atoms.get_mut(bearer.site) else {
            continue;
        };
        atom.label = label(&start, &atom.label, &taken);
        atom.kind = kind.into();
        atom.density = Some(density);
    }
}
