//! Moments along the field with a shape of their own, as flipping ratios have them.
//!
//! What the manual leaves open was settled by runs of the program: a function of order l and m
//! stands for A·(8π/∫|Y|dΩ)·⟨j_l⟩·Y, the exponents of `MULT` are in atomic units, those of
//! orbitals in Å⁻¹, and functions of odd m have the opposite sign in the axes of the atom.

use std::f64::consts::PI;

use crate::engine::{cell_axes, field_of};
use crate::io::Ratios;
use phasesmith_crystallography::SpaceGroup;

use super::links::{Links, Unit};
use super::magnetic::{Rotation, TABLE, check_ion};
use super::objects::rotations_at;
use super::{Log, Member, Setting, species};
use crate::pcr::model::{Atom, Axes, Density, Param, SimulatedList};
use crate::pcr::text::{Issue, Number};

type Matrix = [[f64; 3]; 3];

pub(crate) const BOHR: f64 = 0.529_177_21;

/// The field of a list to calculate, vertical in the laboratory.
fn vertical(own: &SimulatedList) -> Option<Ratios> {
    Some(Ratios {
        wavelength: own.wavelength.get(),
        polarizations: own.polarizations.map(Number::get),
        vertical: Some(own.orientation?[2].map(Number::get)),
        reflections: Vec::new(),
    })
}
/// Functions with less than this of a coefficient are those the symmetry forbids.
const NOTHING: f64 = 1.0e-6;

/// An atom with a density at a place of the project.
pub struct Place<'a> {
    pub atom: &'a Atom,
    pub label: &'a str,
    pub xyz: [f64; 3],
    pub images: &'a [String],
}

/// The element of `Fe3+` or `Fe1`, which such an atom has in its label.
pub fn element(atom: &Atom) -> Option<String> {
    atom.density.as_ref()?;
    let letters = atom
        .label
        .find(|c: char| !c.is_ascii_alphabetic())
        .unwrap_or(atom.label.len());
    [2, 1]
        .into_iter()
        .filter(|n| *n <= letters)
        .find_map(|n| species(&atom.label[..n]))
}

/// `FE3+` of `Fe3+` or `Fe3_1`.
fn ion(atom: &Atom) -> Option<String> {
    let element = element(atom)?;
    let charge = atom.label[element.len()..].chars().next()?;
    charge
        .is_ascii_digit()
        .then(|| format!("{element}{charge}+"))
}

/// An entry of `phase.magnetic.moments.modes` with the direction of the field as its only mode.
pub fn entry(
    setting: &Setting,
    member: &Member,
    group: &SpaceGroup,
    place: &Place,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let Place {
        atom,
        label,
        images,
        ..
    } = *place;
    let density = atom.density.as_ref()?;
    let line = atom.numbers.line;
    let simulated = setting.simulated().map(|own| own.item);
    let field = match &simulated {
        Some(own) => vertical(own),
        None => (setting.input.list.as_deref()).and_then(|own| Ratios::parse(own).ok()?),
    };
    let Some(field) = field else {
        let reason = match simulated {
            Some(_) => {
                "a density along the field without UB, where the program takes the field at right \
                 angles to every scattering vector, which no one field is"
            }
            None => "a density along the field in anything but flipping ratios",
        };
        log.fatal(line, label, reason);
        return None;
    };
    let cell = member.contribution.cell.values();
    let cell: [f64; 6] = std::array::from_fn(|i| cell[i].item.value.get());
    let (to, _) = cell_axes(cell);
    let field = match field_of(&field, cell) {
        Ok((field, _)) => field,
        Err(reason) => {
            log.fatal(line, label, reason);
            return None;
        }
    };
    let length = norm(turned(&to, field));
    let direction: [f64; 3] = std::array::from_fn(|i| field[i] * cell[i] / length);

    let prefix = format!("{}/{label}", member.name);
    let made = Shape {
        setting,
        member,
        group,
        place,
        density,
        cell,
        prefix: &prefix,
    }
    .toml(links, log);
    let (moment, shape) = match made {
        Ok(made) => made,
        Err(issue) => {
            log.refuse(issue);
            return None;
        }
    };
    let name = format!("{prefix}/c1");
    // In flipping ratios the program's scale is of the magnetic part alone.
    let scale = member.contribution.list.as_ref()?.domains.first();
    let unit = Unit::scale(value(scale));
    let moment_here = unit.of(value(moment));
    links.set(&name, moment_here);
    if links.refines(scale) {
        let bearers = (member.phase.atoms.iter()).filter(|atom| atom.density.is_some());
        if bearers.count() == 1 && !links.can_move(moment) {
            links.refine(name, scale, Unit::scale(value(moment)), log);
        } else {
            let reason = "a refined scale of flipping ratios is one of all moments; here each \
                          moment is refined";
            log.drop(scale.line, "Sc1", reason);
            links.refine(name, moment, unit, log);
        }
    } else {
        links.refine(name, moment, unit, log);
    }
    let amplitude = direction.map(|v| format!("[{v:?}, 0.0]")).join(", ");
    let amplitudes = vec![format!("[{amplitude}]"); images.len()].join(", ");
    Some(format!(
        "\n[[phase.magnetic.moments.modes]]\nname = {label:?}\nsite = {label:?}\n\
         images = {images:?}\n{shape}modes = [\n  {{ amplitudes = [{amplitudes}], real = {:?}, \
         imaginary = 0.0 }},\n]\n",
        moment_here
    ))
}

struct Shape<'a> {
    setting: &'a Setting<'a>,
    member: &'a Member<'a>,
    group: &'a SpaceGroup,
    place: &'a Place<'a>,
    density: &'a Density,
    cell: [f64; 6],
    prefix: &'a str,
}

impl Shape<'_> {
    /// The value that is the moment, and the lines `form_factor` and `multipoles`.
    fn toml(&self, links: &mut Links, log: &mut Log) -> Result<(Param, String), Issue> {
        match self.place.atom.kind.to_ascii_uppercase().as_str() {
            "MPOL" => self.isotropic(links, log),
            "MULT" => self.multipoles(links, log),
            kind @ ("DIPO" | "QUAD" | "HXAP" | "DISP") => self.orbitals(kind, links, log),
            other => Err(self.wrong(format!("{other}: no such type of a magnetic density"))),
        }
    }

    fn wrong(&self, reason: impl Into<String>) -> Issue {
        Issue::new(self.line(), self.place.label, reason)
    }

    fn line(&self) -> usize {
        self.place.atom.numbers.line
    }

    /// `table = …, ion = …` of the ion the label names.
    fn table(&self) -> Result<String, Issue> {
        let Some(ion) = ion(self.place.atom) else {
            return Err(self.wrong("the label does not begin with an element and its charge"));
        };
        check_ion(self.setting, (self.line(), self.place.label), &ion, 0.0)?;
        Ok(format!("table = {TABLE:?}, ion = {ion:?}"))
    }

    fn isotropic(&self, links: &mut Links, log: &mut Log) -> Result<(Param, String), Issue> {
        let values = &self.density.values;
        let table = self.table()?;
        let moment = values[0];
        let first = value(moment);
        let mut orders = Vec::new();
        for (order, param) in [2, 4, 6].into_iter().zip(&values[1..4]) {
            if value(*param) == 0.0 && !links.can_move(*param) {
                continue;
            }
            if first == 0.0 {
                let reason = "no part of ⟨j0⟩, which the moment is counted by";
                return Err(self.wrong(reason));
            }
            orders.push(order);
            let name = format!("{}/isotropic_{order}", self.prefix);
            self.share(vec![(name, 1.0 / first)], *param, links, log);
        }
        self.held(moment, !orders.is_empty(), links, log);
        idle(&values[4..], links, log);
        let mut toml = format!("form_factor = {{ {table} }}\n");
        if !orders.is_empty() {
            toml += &format!("multipoles = {{ isotropic = {{ {table}, orders = {orders:?} }} }}\n");
        }
        Ok((moment, toml))
    }

    fn share(&self, names: Vec<(String, f64)>, param: Param, links: &mut Links, log: &mut Log) {
        for (name, gain) in &names {
            links.set(name, gain * value(param));
        }
        let names = names
            .into_iter()
            .map(|(name, gain)| (name, Unit::scale(gain)));
        links.refine_together(names.collect(), param, log);
    }

    /// The project has the other parts by their share of the moment.
    fn held(&self, moment: Param, has_others: bool, links: &Links, log: &mut Log) {
        if has_others && links.can_move(moment) {
            let reason = "the other parts of the density are shares of this moment in the project \
                          and grow with it";
            log.note(moment.line, self.place.label, reason);
        }
    }

    fn multipoles(&self, links: &mut Links, log: &mut Log) -> Result<(Param, String), Issue> {
        let values = &self.density.values;
        let powers = self.powers()?;
        let is_there = |param: Param, links: &Links| value(param) != 0.0 || links.can_move(param);
        // The part that the moment is counted by and the other spherical one.
        let (main, other) = if value(values[0]) != 0.0 {
            (0, 1)
        } else {
            (1, 0)
        };
        let spherical = [(values[0], values[1]), (values[2], values[3])];
        let (moment, zeta) = spherical[main];
        let first = value(moment);
        if first == 0.0 {
            let reason = "no spherical part, which the moment is counted by";
            return Err(self.wrong(reason));
        }
        let slater = |power: i32, zeta: Param, l: i32| {
            let zeta = value(zeta) / BOHR;
            if zeta <= 0.0 {
                return Err(self.wrong(format!("an exponent of {zeta} for l = {l}")));
            }
            if !(l - 1..=9).contains(&power) || power < 0 {
                return Err(self.wrong(format!("a power of {power} for l = {l}")));
            }
            Ok(format!("power = {power}, zeta = {zeta:?}"))
        };
        let toml = format!(
            "form_factor = {{ slater = {{ {} }} }}\n",
            slater(powers[main], zeta, 0)?
        );
        let mut exponents = vec![(format!("{}/zeta", self.prefix), zeta)];
        let mut parts = Vec::new();
        if is_there(spherical[other].0, links) {
            let (param, zeta) = spherical[other];
            let slater = slater(powers[other], zeta, 0)?;
            parts.push(format!("{{ slater = {{ order = 0, {slater} }} }}"));
            exponents.push((format!("{}/multipole_zeta_0", self.prefix), zeta));
            let name = format!("{}/multipole_0_0", self.prefix);
            self.share(vec![(name, 1.0 / first)], param, links, log);
        } else {
            idle(&[spherical[other].1], links, log);
        }

        // A(l -l) … A(l l) and the exponent of each order; those of l = 1 are together.
        let places = [(4, 7), (8, 13), (14, 21), (22, 31)];
        let is_round = (places.iter())
            .all(|(from, to)| !values[*from..*to].iter().any(|own| is_there(*own, links)));
        if is_round {
            idle(&places.map(|(_, zeta)| values[zeta]), links, log);
            return self.finished(moment, (toml, parts, exponents), links, log);
        }
        let site = rotations_at(self.group, self.place.xyz);
        let (to, back) = cell_axes(self.cell);
        let ours = frame(&site, &to);
        let local = self.frame(&to, &back, log)?;
        self.compare_turns(&local, (&to, &back), log);
        for (l, (from, zeta)) in (1_i32..).zip(places) {
            let degree = l as usize;
            let own = &values[from..from + 2 * degree + 1];
            if !own.iter().any(|param| is_there(*param, links)) {
                idle(&[values[zeta]], links, log);
                continue;
            }
            if l % 2 == 1
                && self
                    .group
                    .rotations()
                    .contains(&[[-1, 0, 0], [0, -1, 0], [0, 0, -1]])
            {
                let reason = format!(
                    "l = {l}: the program does not turn these functions over at an inversion \
                     centre; here they are, as the density of the other half must be"
                );
                log.note(own[0].line, self.place.label, reason);
            }
            let functions = symmetrized(degree, &site, (&to, &back), &ours);
            let turn = |m: i32| {
                let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
                let size = sign * 2.0 / mean_size(degree, m) / first;
                let column = expanded(degree, &ours, |u| harmonic(degree, m, turned(&local, u)));
                (functions.iter())
                    .map(|(_, function)| size * product(function, &column))
                    .collect::<Vec<f64>>()
            };
            let gains: Vec<Vec<f64>> = (-l..=l).map(turn).collect();
            if functions.is_empty() {
                for (param, m) in own.iter().zip(-l..=l) {
                    self.forbidden(*param, l, m, links, log);
                }
                idle(&[values[zeta]], links, log);
                continue;
            }
            let slater = slater(powers[degree + 1], values[zeta], l)?;
            parts.push(format!("{{ slater = {{ order = {l}, {slater} }} }}"));
            exponents.push((format!("{}/multipole_zeta_{l}", self.prefix), values[zeta]));
            let names: Vec<String> = (functions.iter())
                .map(|(label, _)| format!("{}/multipole_{label}", self.prefix))
                .collect();
            self.projected(l, own, &gains, &names, links, log);
        }
        self.finished(moment, (toml, parts, exponents), links, log)
    }

    /// The end of a density of `MULT`, with the radial functions of its parts.
    fn finished(
        &self,
        moment: Param,
        (mut toml, parts, exponents): (String, Vec<String>, Vec<(String, Param)>),
        links: &mut Links,
        log: &mut Log,
    ) -> Result<(Param, String), Issue> {
        let exponent = Unit::scale(1.0 / BOHR);
        for (name, zeta) in exponents {
            links.set(&name, exponent.of(value(zeta)));
            links.refine(name, zeta, exponent, log);
        }
        if !parts.is_empty() {
            toml += &format!("multipoles = [{}]\n", parts.join(", "));
        }
        self.held(moment, !parts.is_empty(), links, log);
        Ok((moment, toml))
    }

    fn forbidden(&self, param: Param, l: i32, m: i32, links: &Links, log: &mut Log) {
        if value(param) != 0.0 || links.can_move(param) {
            let reason = format!(
                "the function l = {l}, m = {m} has no part with the symmetry of the site and \
                 cancels in the program too"
            );
            log.note(param.line, self.place.label, reason);
        }
    }

    /// The coefficients of one order; `gains` has what each makes of the functions `names`.
    fn projected(
        &self,
        l: i32,
        own: &[Param],
        gains: &[Vec<f64>],
        names: &[String],
        links: &mut Links,
        log: &mut Log,
    ) {
        let acts = |gain: &f64| gain.abs() > NOTHING;
        let ours: Vec<f64> = (0..names.len())
            .map(|f| (own.iter().zip(gains)).map(|(p, g)| value(*p) * g[f]).sum())
            .collect();
        for (name, value) in names.iter().zip(&ours) {
            links.set(name, *value);
        }
        let mut moving = Vec::new();
        for ((param, gains), m) in own.iter().zip(gains).zip(-l..) {
            if !gains.iter().any(acts) {
                self.forbidden(*param, l, m, links, log);
            } else if links.can_move(*param) {
                moving.push((param, gains));
            }
        }
        let touched: Vec<usize> = (0..names.len())
            .filter(|f| moving.iter().any(|(_, gains)| acts(&gains[*f])))
            .collect();
        let is_alone = |f: usize| moving.iter().filter(|(_, g)| acts(&g[f])).count() == 1;
        if touched.iter().all(|f| is_alone(*f)) {
            for (param, gains) in moving {
                let names = (names.iter().zip(gains).zip(&ours))
                    .filter(|((_, gain), _)| acts(gain))
                    .map(|((name, gain), ours)| {
                        (name.clone(), Unit::meeting(*gain, value(*param), *ours))
                    });
                links.refine_together(names.collect(), *param, log);
            }
            return;
        }
        let line = moving[0].0.line;
        let what = format!("{} l = {l}", self.place.label);
        let rows = moving.iter().map(|(_, gains)| gains.to_vec()).collect();
        if rank(rows) < touched.len() {
            let reason = "refined coefficients that move several functions of the site at once";
            log.drop(line, &what, reason);
            return;
        }
        let reason = "refined as the functions with the symmetry of the site";
        log.note(line, &what, reason);
        for (param, _) in &moving {
            links.refines(**param);
        }
        for f in touched {
            links.free(names[f].clone(), ours[f]);
        }
    }

    fn powers(&self) -> Result<&[i32], Issue> {
        let given = self.density.exponents.as_ref();
        given
            .map(|e| e.item.as_slice())
            .ok_or_else(|| self.wrong("a density without its exponents"))
    }

    fn orbitals(
        &self,
        kind: &str,
        links: &mut Links,
        log: &mut Log,
    ) -> Result<(Param, String), Issue> {
        let l: i32 = match kind {
            "DIPO" | "DISP" => 1,
            "QUAD" => 2,
            _ => 3,
        };
        let mut values = self.density.values.iter().copied();
        let mut next = || values.next().unwrap_or_default();
        let moment = next();
        // m = l, −l, l − 1, …, 0, each but the first with a phase after it.
        let mut terms = vec![Term::new(l, next(), None)];
        terms.push(Term::new(-l, next(), Some(next())));
        for m in (1..l).rev() {
            terms.push(Term::new(m, next(), Some(next())));
            terms.push(Term::new(-m, next(), Some(next())));
        }
        terms.push(Term::new(0, next(), Some(next())));
        let s = (kind == "DISP").then(|| Term::new(0, next(), Some(next())));
        let zeta = next();
        let s_zeta = s.map(|_| next());
        idle(&values.collect::<Vec<_>>(), links, log);

        let powers = self.powers()?;
        let model = powers[powers.len() - 1];
        let power = |n: usize| if s.is_some() { powers[n] } else { model.abs() };
        let radial = self.radial(l, (model, power(0)), zeta, "zeta", links, log)?;

        let (to, back) = cell_axes(self.cell);
        let local = self.frame(&to, &back, log)?;
        self.compare_turns(&local, (&to, &back), log);
        let hand = dot(local[2], cross(local[0], local[1])).signum();
        let is_there = |t: &Term| value(t.size) != 0.0 || links.can_move(t.size);
        let all: Vec<Term> = terms.into_iter().filter(is_there).collect();
        let s = s.filter(is_there);
        let is_fixed = |t: &&Term| !links.can_move(t.size) && !t.phase_moves(links);
        let mut known = all.iter().filter(|t| value(t.size) != 0.0);
        let Some(first) = (known.clone().find(is_fixed))
            .or_else(|| known.next())
            .copied()
        else {
            return Err(self.wrong("an orbital without coefficients"));
        };
        if links.can_move(first.size) || first.phase_moves(links) {
            let line = first.size.line;
            let others = all.iter().chain(&s).filter(|t| t.m != first.m);
            if others.clone().all(|t| links.can_move(t.size)) {
                let reason = "held in the project, as only the ratios of the coefficients count";
                log.note(line, self.place.label, reason);
            } else {
                let reason = "a refined coefficient next to others that are not";
                log.drop(line, self.place.label, reason);
            }
        }
        let start = first.angle();
        let part = |term: &Term, name: &str, links: &mut Links, log: &mut Log| {
            let sign = if term.m % 2 == 0 { 1.0 } else { -1.0 };
            let sign = if term.m < 0 { sign * hand } else { sign };
            let gains = [(term.angle() - start).cos(), (term.angle() - start).sin()];
            let gains = gains.map(|g| if g.abs() < 1.0e-12 { 0.0 } else { sign * g });
            let has_imaginary = gains[1] != 0.0 || term.phase_moves(links);
            let names = ["orbital_", "orbital_i_"].map(|of| format!("{}/{of}{name}", self.prefix));
            let numbers = gains.map(|g| g * value(term.size));
            if name.is_empty() {
                return (numbers, false);
            }
            match (links.can_move(term.size), term.phase_moves(links)) {
                (true, true) => {
                    links.refines(term.size);
                    for (name, value) in names.into_iter().zip(numbers) {
                        links.free(name, value);
                    }
                }
                (false, true) => {
                    let reason = "a refined phase of a coefficient that is not";
                    log.drop(term.size.line, self.place.label, reason);
                }
                _ => {
                    let named = names.into_iter().zip(gains);
                    let named = named.take(1 + usize::from(has_imaginary));
                    self.share(named.collect(), term.size, links, log);
                }
            }
            (numbers, has_imaginary)
        };
        let written = |([real, imaginary], has_imaginary): ([f64; 2], bool)| {
            if has_imaginary {
                format!("real = {real:?}, imaginary = {imaginary:?}")
            } else {
                format!("real = {real:?}")
            }
        };
        let numbers = written(part(&first, "", links, log));
        let mut coefficients = vec![format!("{{ m = {}, {numbers} }}", first.m)];
        for term in all.iter().filter(|t| t.m != first.m) {
            let name = match term.m {
                0 => "0".to_owned(),
                m => format!("{}{}", m.abs(), if m > 0 { "+" } else { "-" }),
            };
            let numbers = written(part(term, &name, links, log));
            coefficients.push(format!("{{ m = {}, {numbers} }}", term.m));
        }
        let mut more = String::new();
        if let (Some(s), Some(zeta)) = (s, s_zeta) {
            let radial = self.radial(0, (model, power(1)), zeta, "zeta_s", links, log)?;
            let numbers = written(part(&s, "s", links, log));
            more = format!(", s = {{ radial = {radial}, {numbers} }}");
            let reason = "the program makes the interference of s and p too small by a factor \
                          2^(np + ns + 2); the project has the density of the orbital";
            log.note(self.line(), self.place.label, reason);
        }
        let own = [local[2], local[0]].map(|axis| turned(&back, axis));
        let toml = format!(
            "form_factor = {{ orbitals = {{ degree = {l}, radial = {radial}, coefficients = [{}], \
             axes = {own:?}{more} }} }}\n",
            coefficients.join(", ")
        );
        Ok((moment, toml))
    }

    fn compare_turns(&self, local: &Matrix, axes: (&Matrix, &Matrix), log: &mut Log) {
        let is_other = |rotation: &Rotation| {
            let own = cartesian(rotation, axes);
            // One after the other, the first of them first.
            let both = |one: &Matrix, two: &Matrix| transposed(one).map(|v| turned(two, v));
            let (here, there) = (both(&own, local), both(local, &own));
            (here.iter().flatten().zip(there.iter().flatten())).any(|(a, b)| (a - b).abs() > 1.0e-4)
        };
        if self.group.rotations().iter().any(is_other) {
            let reason = "the program applies the operations of the group in the axes of the \
                          density, the project in those of the crystal; the ratios differ";
            log.note(self.line(), self.place.label, reason);
        }
    }

    /// The radial function of an orbital: by a model below zero r^n·exp(−ζr), by 0 to `l` the
    /// integrals of a table, else that of hydrogen.
    fn radial(
        &self,
        l: i32,
        (model, n): (i32, i32),
        zeta: Param,
        name: &str,
        links: &mut Links,
        log: &mut Log,
    ) -> Result<String, Issue> {
        let label = self.place.label;
        let is_mixed = self.place.atom.kind.eq_ignore_ascii_case("DISP");
        if !is_mixed && (0..=l).contains(&model) {
            let table = self.table()?;
            idle(&[zeta], links, log);
            let reason = "the program has no radial integrals for a radial model of a table; the \
                          project takes those of the ion";
            log.note(self.line(), label, reason);
            return Ok(format!("{{ {table} }}"));
        }
        let least = if model < 0 { l } else { l + 1 };
        if !(least..=9).contains(&n) {
            return Err(self.wrong(format!("a radial function with n = {n} for l = {l}")));
        }
        if model >= 0 && n > l + 1 {
            let reason = "the program does not normalize the functions of hydrogen with n above \
                          l + 1; the project does";
            log.note(self.line(), label, reason);
        }
        let (kind, word, gain) = if model < 0 {
            ("slater", "power", 1.0)
        } else {
            ("hydrogen", "shell", 1.0 / (f64::from(n) * BOHR))
        };
        let ours = gain * value(zeta);
        if ours <= 0.0 {
            return Err(self.wrong(format!("an exponent of {}", value(zeta))));
        }
        self.share(
            vec![(format!("{}/{name}", self.prefix), gain)],
            zeta,
            links,
            log,
        );
        Ok(format!(
            "{{ {kind} = {{ {word} = {n}, zeta = {ours:?} }} }}"
        ))
    }

    /// The axes x, y, z of the density in those of [`axes`].
    fn frame(&self, to: &Matrix, back: &Matrix, log: &mut Log) -> Result<Matrix, Issue> {
        const USUAL: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let Some(frame) = &self.density.frame else {
            return Err(self.wrong("a density without its axes"));
        };
        let wrong = |reason: String| Issue::new(frame.line, self.place.label, reason);
        match &frame.item {
            Axes::Turned(turn) => {
                let [angle, along @ ..] = turn.map(Number::get);
                if angle == 0.0 {
                    return Ok(USUAL);
                }
                let n = turned(to, along);
                let length = norm(n);
                if length == 0.0 {
                    return Err(wrong("a rotation about no direction".into()));
                }
                let n = n.map(|v| v / length);
                let (sin, cos) = angle.to_radians().sin_cos();
                Ok(USUAL.map(|axis| {
                    let (across, along) = (cross(n, axis), dot(n, axis) * (1.0 - cos));
                    std::array::from_fn(|i| cos * axis[i] + sin * across[i] + along * n[i])
                }))
            }
            Axes::Atoms { axes, names } => {
                let mut at = [[0.0; 3]; 4];
                for (at, name) in at.iter_mut().zip(names) {
                    let mut atoms = self.member.phase.atoms.iter();
                    let atom = atoms
                        .find(|atom| atom.label.eq_ignore_ascii_case(name))
                        .ok_or_else(|| wrong(format!("there is no atom {name}")))?;
                    *at = [atom.site.x, atom.site.y, atom.site.z].map(value);
                }
                if names[0].eq_ignore_ascii_case(&names[2])
                    && names[1].eq_ignore_ascii_case(&names[3])
                {
                    return Ok(USUAL);
                }
                let [first, second] = axes.map(|axis| axis - 1);
                if first == second || !(0..3).contains(&first) || !(0..3).contains(&second) {
                    let reason = format!("axes {} and {} are not two of 1 to 3", axes[0], axes[1]);
                    return Err(wrong(reason));
                }
                // The program turns the vectors into the cell the wrong way round, and uses the
                // matrix of its axes by columns.
                let line =
                    |a: usize, b: usize| turned(back, std::array::from_fn(|i| at[b][i] - at[a][i]));
                let unit = |v: [f64; 3]| {
                    let length = norm(v);
                    (length > 1.0e-6).then(|| v.map(|x| x / length))
                };
                let across = |along: [f64; 3]| {
                    let v = line(2, 3);
                    let part = dot(v, along);
                    unit(std::array::from_fn(|i| v[i] - part * along[i]))
                };
                let found = unit(line(0, 1)).and_then(|e| Some((e, across(e)?)));
                let Some((one, two)) = found else {
                    return Err(wrong("the four atoms give no two directions".into()));
                };
                let mut rows = [cross(one, two); 3];
                rows[first as usize] = one;
                rows[second as usize] = two;
                let reason = "axes from atoms are taken as the program has them, which are not \
                              those along the bonds";
                log.note(frame.line, self.place.label, reason);
                Ok(transposed(&rows))
            }
        }
    }
}

/// A coefficient of an orbital, with its phase in degrees.
#[derive(Clone, Copy)]
struct Term {
    m: i32,
    size: Param,
    phase: Option<Param>,
}

impl Term {
    fn new(m: i32, size: Param, phase: Option<Param>) -> Self {
        Self { m, size, phase }
    }

    fn angle(&self) -> f64 {
        self.phase.map_or(0.0, value).to_radians()
    }

    fn phase_moves(&self, links: &Links) -> bool {
        self.phase.is_some_and(|phase| links.can_move(phase))
    }
}

fn value(param: Param) -> f64 {
    param.item.value.get()
}

fn idle(values: &[Param], links: &Links, log: &mut Log) {
    for param in values.iter().filter(|param| links.can_move(**param)) {
        let reason = "nothing in the density depends on it";
        log.note(param.line, "codeword", reason);
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [(1, 2), (2, 0), (0, 1)].map(|(i, j)| a[i] * b[j] - a[j] * b[i])
}

fn turned(m: &Matrix, v: [f64; 3]) -> [f64; 3] {
    m.map(|row| dot(row, v))
}

fn transposed(m: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| m[j][i]))
}

fn product(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn rank(mut rows: Vec<Vec<f64>>) -> usize {
    let mut rank = 0;
    for column in 0..rows.first().map_or(0, Vec::len) {
        let size = |row: &Vec<f64>| row[column].abs();
        let largest = (rank..rows.len()).max_by(|a, b| size(&rows[*a]).total_cmp(&size(&rows[*b])));
        let Some(largest) = largest.filter(|i| size(&rows[*i]) > NOTHING) else {
            continue;
        };
        rows.swap(rank, largest);
        let (done, rest) = rows.split_at_mut(rank + 1);
        let pivot = &done[rank];
        for row in rest {
            let factor = row[column] / pivot[column];
            for (v, p) in row.iter_mut().zip(pivot) {
                *v -= factor * p;
            }
        }
        rank += 1;
    }
    rank
}

/// The Cartesian axes x, y, z in which the project has the functions of a site: z along its axis
/// of the highest order, or c where that is not a single one, and x next to a, or to b when a is
/// along z.
pub(crate) fn frame(site: &[Rotation], to: &Matrix) -> Matrix {
    let mut highest = 1;
    let mut found: Vec<[i32; 3]> = Vec::new();
    for rotation in site {
        let order = match rotation[0][0] + rotation[1][1] + rotation[2][2] {
            _ if determinant(rotation) < 0 => continue,
            -1 => 2,
            0 => 3,
            1 => 4,
            2 => 6,
            _ => continue,
        };
        if order > highest {
            highest = order;
            found.clear();
        }
        let along = axis(rotation, order);
        if order == highest && !found.contains(&along) {
            found.push(along);
        }
    }
    let along = match found[..] {
        [only] => only,
        _ => [0, 0, 1],
    };
    let unit = |v: [f64; 3]| v.map(|x| x / norm(v));
    let z = unit(turned(to, along.map(f64::from)));
    let next = if along[1] == 0 && along[2] == 0 {
        [0.0, 1.0, 0.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let x = turned(to, next);
    let part = dot(x, z);
    let x = unit(std::array::from_fn(|i| x[i] - part * z[i]));
    [x, cross(z, x), z]
}

fn determinant(m: &Rotation) -> i32 {
    [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
        .iter()
        .map(|&(i, j, k)| m[0][i] * (m[1][j] * m[2][k] - m[1][k] * m[2][j]))
        .sum()
}

/// The shortest lattice vector a rotation of this order keeps, its last index positive.
fn axis(rotation: &Rotation, order: i32) -> [i32; 3] {
    let turn = |v: [i32; 3]| rotation.map(|row| row.iter().zip(v).map(|(r, v)| r * v).sum::<i32>());
    let kept = [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map(|mut v| {
        let mut sum = [0; 3];
        for _ in 0..order {
            sum = std::array::from_fn(|i| sum[i] + v[i]);
            v = turn(v);
        }
        sum
    });
    let vector = kept.into_iter().find(|v| *v != [0; 3]).unwrap_or([0, 0, 1]);
    let largest = vector.iter().map(|v| v.abs()).max().unwrap_or(1);
    let common = (1..=largest)
        .rev()
        .find(|n| vector.iter().all(|v| v % n == 0));
    let last = vector
        .iter()
        .rev()
        .find(|v| **v != 0)
        .map_or(1, |v| v.signum());
    vector.map(|v| v / common.unwrap_or(1) * last)
}

/// The spherical harmonic of `l` and `m`, with cos mφ for m ≥ 0 and sin |m|φ below, and a mean
/// square of 1 over the sphere.
pub(crate) fn harmonic(l: usize, m: i32, [x, y, z]: [f64; 3]) -> f64 {
    let order = m.unsigned_abs() as usize;
    let mut p = (1..=order).map(|k| (2 * k - 1) as f64).product::<f64>();
    let mut previous = 0.0;
    for n in order + 1..=l {
        let next =
            ((2 * n - 1) as f64 * z * p - (n + order - 1) as f64 * previous) / (n - order) as f64;
        (previous, p) = (p, next);
    }
    let mut power = [1.0, 0.0];
    for _ in 0..order {
        power = [x * power[0] - y * power[1], x * power[1] + y * power[0]];
    }
    let falls = (l - order + 1..=l + order)
        .map(|n| n as f64)
        .product::<f64>();
    let twice = if m == 0 { 1.0 } else { 2.0 };
    let size = (twice * (2 * l + 1) as f64 / falls).sqrt();
    size * p * if m < 0 { power[1] } else { power[0] }
}

/// The mean of |y| over the sphere.
pub(crate) fn mean_size(l: usize, m: i32) -> f64 {
    const STEPS: usize = 20_000;
    let step = 2.0 / STEPS as f64;
    let heights = (0..STEPS).map(|i| -1.0 + (i as f64 + 0.5) * step);
    let of = heights.map(|z| harmonic(l, m.abs(), [(1.0 - z * z).sqrt(), 0.0, z]).abs());
    let around = if m == 0 { 1.0 } else { 2.0 / PI };
    of.sum::<f64>() / STEPS as f64 * around
}

/// Directions and weights that give the mean of a polynomial of degree 2l over the sphere.
pub(super) fn sphere(l: usize) -> Vec<([f64; 3], f64)> {
    let count = l + 1;
    let turns = 2 * l + 2;
    let legendre = |z: f64| {
        let (mut p, mut previous) = (1.0, 0.0);
        for n in 1..=count {
            let n = n as f64;
            (previous, p) = (p, ((2.0 * n - 1.0) * z * p - (n - 1.0) * previous) / n);
        }
        (p, count as f64 * (z * p - previous) / (z * z - 1.0))
    };
    let mut points = Vec::new();
    for i in 0..count {
        let mut z = (PI * (i as f64 + 0.75) / (count as f64 + 0.5)).cos();
        for _ in 0..20 {
            let (p, slope) = legendre(z);
            z -= p / slope;
        }
        let across = (1.0 - z * z).sqrt();
        let weight = 1.0 / (across * legendre(z).1).powi(2) / turns as f64;
        for turn in 0..turns {
            let (sin, cos) = (2.0 * PI * turn as f64 / turns as f64).sin_cos();
            points.push(([across * cos, across * sin, z], weight));
        }
    }
    points
}

/// The orders m of the project: 0, 1, −1, 2, −2 …
pub(crate) fn orders(l: usize) -> impl Iterator<Item = i32> {
    let l = l as i32;
    std::iter::once(0).chain((1..=l).flat_map(|m| [m, -m]))
}

/// The coefficients in `ours` of a function of a Cartesian direction.
pub(crate) fn expanded(l: usize, ours: &Matrix, of: impl Fn([f64; 3]) -> f64) -> Vec<f64> {
    let back = transposed(ours);
    let points = sphere(l);
    let mean = |m: i32| {
        let points = points.iter();
        points
            .map(|(n, weight)| weight * harmonic(l, m, *n) * of(turned(&back, *n)))
            .sum()
    };
    orders(l).map(mean).collect()
}

/// The functions the project has at the site, with the ends of their names, in the harmonics of
/// `ours`: the mean of each harmonic over the rotations, made orthonormal in the order of m.
pub(crate) fn symmetrized(
    l: usize,
    site: &[Rotation],
    (to, back): (&Matrix, &Matrix),
    ours: &Matrix,
) -> Vec<(String, Vec<f64>)> {
    let mut functions: Vec<(String, Vec<f64>)> = Vec::new();
    let cartesian: Vec<Matrix> = site.iter().map(|r| cartesian(r, (to, back))).collect();
    for m in orders(l) {
        let mean = |u: [f64; 3]| {
            let images = cartesian
                .iter()
                .map(|r| harmonic(l, m, turned(ours, turned(r, u))));
            images.sum::<f64>() / cartesian.len() as f64
        };
        let mut vector = expanded(l, ours, mean);
        for (_, function) in &functions {
            let along = product(&vector, function);
            for (v, c) in vector.iter_mut().zip(function) {
                *v -= along * c;
            }
        }
        let length = product(&vector, &vector).sqrt();
        if length < NOTHING {
            continue;
        }
        let sign = match m {
            0 => "",
            1.. => "+",
            _ => "-",
        };
        let label = format!("{l}_{}{sign}", m.abs());
        functions.push((label, vector.iter().map(|v| v / length).collect()));
    }
    functions
}

/// A rotation of fractional coordinates in Cartesian axes.
pub(crate) fn cartesian(rotation: &Rotation, (to, back): (&Matrix, &Matrix)) -> Matrix {
    let columns = transposed(back);
    let made = columns.map(|v| turned(to, rotation.map(|row| dot(row.map(f64::from), v))));
    transposed(&made)
}
