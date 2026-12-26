//! Structures with one to three modulation waves, Jbt ±7: the moment of an atom is its mean and
//! harmonics of k·r, with r the place of the atom itself, in the program as in the engine.

use std::f64::consts::TAU;

use hrpd_magnetic::{Fourth, Operation, SatelliteNumbers, Spherical, SphericalAxes};
use num_complex::Complex64;
use phasesmith_crystallography::SpaceGroup;
use phasesmith_io::{SpaceGroupInfo, space_group_by_number};

use super::links::{Links, Unit};
use super::magnetic::form_factor;
use super::symmetry::{Own, closure};
use super::{
    COMPONENTS, DISPLACEMENT, INDICES, Log, Member, Setting, TOLERANCE, directions, directions_of,
    refine_site, space_group,
};
use crate::mcif::superspace::{Orders, before, is_opposite, total};
use crate::model::{Atom, Coded, Modulation, Param, Superspace, Symmetry};
use crate::text::{At, Issue, Number};

/// More operations than any group has, those of a centred lattice included.
const MOST: usize = 1024;

/// The operators act on t, u and v in the program's file, on x4, x5 and x6 in ours.
fn written(generator: &str) -> String {
    let own = generator.to_lowercase().replace(' ', "");
    own.replace('t', "x4").replace('u', "x5").replace('v', "x6")
}

/// The space group of the average structure. The program takes no lattice from the symbol: a centring
/// is one of the generators.
pub fn average(superspace: &Superspace, symbol: &str) -> Result<(SpaceGroupInfo, Own), Issue> {
    in_space(&superspace.generators, symbol)
}

/// The space group of what the operators do to x, y and z.
pub fn in_space(generators: &[At<String>], symbol: &str) -> Result<(SpaceGroupInfo, Own), Issue> {
    let line = generators.first().map_or(1, |own| own.line);
    let refuse = |reason: &str| Issue::new(line, "superspace group", format!("{symbol}: {reason}"));
    let mut operators = Vec::new();
    for generator in generators {
        let item: Vec<&str> = generator.item.split(',').take(3).collect();
        operators.push(At {
            line: generator.line,
            item: item.join(","),
        });
    }
    let count = i32::try_from(operators.len()).unwrap_or(i32::MAX);
    let user = Symmetry {
        header: At {
            line,
            item: [count, 1, 0],
        },
        operators,
        moments: None,
    };
    let known = |symbol| space_group(symbol).ok_or_else(|| refuse("no triclinic group"));
    let plain = known("P 1")?;
    let own = closure(&user, "P 1", &plain.space_group)?;
    let inverts = (own.group.operations().iter())
        .any(|o| o.rotation() == [[-1, 0, 0], [0, -1, 0], [0, 0, -1]]);
    let info = if inverts { known("P -1")? } else { plain };
    Ok((info, own))
}

/// The group by its number, if its operations are those of the standard setting.
pub fn standard(group: &SpaceGroup) -> Option<SpaceGroupInfo> {
    let own = group.operations();
    (1..=230)
        .filter_map(|number| space_group_by_number(number).ok())
        .find(|info| {
            let operations = info.space_group.operations();
            operations.len() == own.len() && operations.iter().all(|o| own.contains(o))
        })
}

fn along(index: [i32; 3], v: [f64; 3]) -> f64 {
    (0..3).map(|i| f64::from(index[i]) * v[i]).sum()
}

fn is_whole(value: f64) -> bool {
    (value - value.round()).abs() < TOLERANCE
}

fn after(second: &Operation, first: &Operation) -> Operation {
    let made = crate::mcif::after(second, first);
    Operation {
        translation: made.translation.map(|value| value - value.round()),
        ..made
    }
}

fn is_same(a: &Operation, b: &Operation) -> bool {
    a.rotation == b.rotation
        && a.reverses_time == b.reverses_time
        && (a.extra.iter().zip(&b.extra))
            .all(|(a, b)| a.waves == b.waves && is_whole(a.translation - b.translation))
        && (0..3).all(|i| is_whole(a.translation[i] - b.translation[i]))
}

/// All products of the generators, if they come to an end.
pub fn group(generators: &[Operation], waves: usize) -> Option<Vec<Operation>> {
    let mut members = vec![Operation {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
        reverses_time: false,
        extra: (0..waves)
            .map(|own| Fourth {
                index: [0; 3],
                waves: (0..waves).map(|other| i32::from(own == other)).collect(),
                translation: 0.0,
            })
            .collect(),
    }];
    let mut next = 0;
    while next < members.len() {
        for generator in generators {
            let made = after(generator, &members[next]);
            if !members.iter().any(|known| is_same(known, &made)) {
                members.push(made);
            }
        }
        if members.len() > MOST {
            return None;
        }
        next += 1;
    }
    Some(members)
}

fn texts(superspace: &Superspace) -> Vec<String> {
    (superspace.generators.iter())
        .map(|g| written(&g.item))
        .collect()
}

fn generators(superspace: &Superspace) -> Result<Vec<Operation>, Issue> {
    let mut generators = Vec::new();
    for (text, given) in texts(superspace).iter().zip(&superspace.generators) {
        let refuse = |reason: String| Issue::new(given.line, "generators", reason);
        let operation = Operation::parse(text).map_err(|error| refuse(error.to_string()))?;
        let (coordinates, waves) = (operation.extra.len(), superspace.orders.len());
        if coordinates == 0 {
            return Err(refuse("an operator without t".to_owned()));
        }
        if coordinates != waves {
            return Err(refuse(format!(
                "an operator with {coordinates} coordinates beyond z, and the wave vectors are \
                 {waves}"
            )));
        }
        generators.push(operation);
    }
    Ok(generators)
}

/// All operations of the group.
pub fn members(superspace: &Superspace) -> Result<Vec<Operation>, Issue> {
    let line = superspace.generators[0].line;
    group(&generators(superspace)?, superspace.orders.len())
        .ok_or_else(|| Issue::new(line, "generators", "their products come to no end"))
}

fn orders(counts: &[i32]) -> Orders {
    std::array::from_fn(|i| counts.get(i).copied().unwrap_or(0))
}

/// The highest order of a satellite that Q_coeff has.
fn highest(superspace: &Superspace) -> u32 {
    let own = superspace.harmonics.iter().map(|n| total(orders(&n.item)));
    own.max().unwrap_or(0)
}

/// The number that the engine gives the satellites of a harmonic.
pub fn number(superspace: &Superspace, counts: &[i32]) -> Option<u32> {
    let generators = generators(superspace).ok()?;
    let waves = superspace.orders.len();
    SatelliteNumbers::new(&generators, waves, highest(superspace))
        .number(orders(counts))
        .map(i32::unsigned_abs)
}

/// One of the harmonics that the amplitudes of the atoms belong to.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Harmonic {
    orders: Orders,
    /// Its place in the lists of an atom, from 1.
    number: usize,
}

/// The operations that keep one site.
pub struct Keepers<'a> {
    members: Vec<&'a Operation>,
    position: [f64; 3],
}

impl<'a> Keepers<'a> {
    pub fn new(members: &'a [Operation], position: [f64; 3]) -> Self {
        let keeps = |member: &&Operation| {
            (0..3).all(|i| {
                let to = along(member.rotation[i], position) + member.translation[i];
                is_whole(to - position[i])
            })
        };
        Self {
            members: members.iter().filter(keeps).collect(),
            position,
        }
    }

    /// What they leave free of a mean, or with `order` of a coefficient of that Legendre polynomial,
    /// where `matrix` is what an operation makes of N components. Where one turns x₄ round, odd
    /// polynomials change their sign.
    pub fn still<const N: usize>(&self, order: usize, matrix: Matrix) -> Vec<(usize, [f64; N])> {
        let mut sum = vec![0.0; N * N];
        for member in &self.members {
            let is_odd = member.extra[0].waves[0] < 0 && order % 2 == 1;
            let sign = if is_odd { -1.0 } else { 1.0 };
            for (at, value) in sum.iter_mut().enumerate() {
                *value += sign * matrix(member, at / N, at % N);
            }
        }
        directions(&sum)
    }

    /// That of one harmonic of a structure with a single wave vector.
    pub fn of_harmonic<const M: usize>(&self, n: usize, matrix: Matrix) -> Vec<(usize, [f64; M])> {
        let orders = [n as i32, 0, 0];
        fixed(self.wave::<M>(&[Harmonic { orders, number: n }], matrix))
    }

    /// The same of harmonics that they take to each other. Each has M components, its cosines
    /// before its sines.
    fn wave<const M: usize>(&self, set: &[Harmonic], matrix: Matrix) -> Vec<(usize, Vec<f64>)> {
        let half = M / 2;
        let all = M * set.len();
        let mut sum = vec![0.0; all * all];
        for member in &self.members {
            for (to, own) in set.iter().enumerate() {
                let phase = Complex64::cis(TAU * self.delay(member, own.orders));
                let source = before(own.orders, member);
                let turned = upright(source);
                let from = set.iter().position(|other| other.orders == turned);
                let from = from.expect("a set is closed");
                for column in 0..M {
                    let given = [Complex64::ONE, Complex64::I][column / half];
                    let given = if turned == source {
                        given
                    } else {
                        given.conj()
                    };
                    for row in 0..half {
                        let made = phase * given * matrix(member, row, column % half);
                        let at = |row: usize| all * (M * to + row) + M * from + column;
                        sum[at(row)] += made.re;
                        sum[at(row + half)] += made.im;
                    }
                }
            }
        }
        directions_of(all, &sum)
    }

    /// The first `count` harmonics, those together that the operations take to each other.
    fn sets(&self, all: &[Harmonic], count: usize) -> Result<Vec<Vec<Harmonic>>, String> {
        let mut sets: Vec<Vec<Harmonic>> = Vec::new();
        for first in &all[..count] {
            if sets.iter().flatten().any(|own| own == first) {
                continue;
            }
            let mut set = vec![*first];
            for member in &self.members {
                let image = upright(before(first.orders, member));
                if set.iter().any(|own| own.orders == image) {
                    continue;
                }
                let own = all[..count].iter().find(|own| own.orders == image);
                set.push(*own.ok_or_else(|| {
                    let [first, image] = [first.orders, image].map(|own| of(own, member));
                    format!("the site takes harmonic {first} to {image}, which has no amplitudes")
                })?);
            }
            set.sort_by_key(|own| own.number);
            sets.push(set);
        }
        Ok(sets)
    }

    fn delay(&self, member: &Operation, orders: Orders) -> f64 {
        let own = orders.iter().zip(&member.extra);
        own.map(|(n, extra)| {
            f64::from(*n) * (along(extra.index, self.position) + extra.translation)
        })
        .sum()
    }

    /// Whether all of them leave a crenel with this centre where it is.
    fn keep(&self, centre: f64) -> bool {
        self.members.iter().all(|member| {
            let to = f64::from(member.extra[0].waves[0]) * centre + self.delay(member, [1, 0, 0]);
            let apart = to - centre;
            (apart - apart.round()).abs() < 1.0e-3
        })
    }

    fn turn_round(&self) -> bool {
        self.members.iter().any(|m| m.extra[0].waves[0] < 0)
    }
}

/// That of a pair of opposite harmonics which carries the amplitudes.
fn upright(orders: Orders) -> Orders {
    match is_opposite(orders) {
        true => orders.map(|n| -n),
        false => orders,
    }
}

/// As Q_coeff has them.
fn of(orders: Orders, member: &Operation) -> String {
    let own: Vec<String> = (orders.iter().zip(&member.extra))
        .map(|(n, _)| n.to_string())
        .collect();
    own.join(" ")
}

/// Directions of N components each.
pub fn fixed<const N: usize>(free: Vec<(usize, Vec<f64>)>) -> Vec<(usize, [f64; N])> {
    let own =
        |(pivot, direction): (usize, Vec<f64>)| (pivot, std::array::from_fn(|i| direction[i]));
    free.into_iter().map(own).collect()
}

/// What an operation makes of a component, by row and column.
pub type Matrix<'a> = &'a dyn Fn(&Operation, usize, usize) -> f64;

pub fn scalar(_: &Operation, _: usize, _: usize) -> f64 {
    1.0
}

pub fn polar(member: &Operation, i: usize, j: usize) -> f64 {
    f64::from(member.rotation[i][j])
}

/// Of the components by `INDICES`, along axes of the reciprocal cell with these lengths.
pub fn tensor(edges: [f64; 3]) -> impl Fn(&Operation, usize, usize) -> f64 {
    move |member, row, column| {
        let r = |i: usize, j: usize| polar(member, i, j) * edges[j] / edges[i];
        let [(i, j), (k, l)] = [INDICES[row], INDICES[column]];
        let crossed = if k == l { 0.0 } else { r(i, l) * r(j, k) };
        r(i, k) * r(j, l) + crossed
    }
}

/// How often the program adds up every atom: once for each operation that moves the wave alone.
pub fn repeats(members: &[Operation]) -> f64 {
    let stays = |o: &&Operation| {
        o.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
            && o.translation.iter().all(|t| is_whole(*t))
    };
    members.iter().filter(stays).count() as f64
}

pub fn axial(member: &Operation, i: usize, j: usize) -> f64 {
    let r = member.rotation;
    let determinant: i32 = (0..3)
        .map(|j| {
            let [k, l] = [(j + 1) % 3, (j + 2) % 3];
            r[0][j] * (r[1][k] * r[2][l] - r[1][l] * r[2][k])
        })
        .sum();
    let reversed = if member.reverses_time { -1 } else { 1 };
    f64::from(determinant * reversed * r[i][j])
}

/// Part of the largest component by which a moment may miss the site symmetry, as in the engine.
const ROUNDING: f64 = 2.0e-3;

/// Components along the axes, and codewords that move one of them alone.
struct Part {
    components: [Param; 3],
    alone: [Option<Param>; 3],
}

/// The components of `R Phi Theta`: R moves them along with it. R and Phi refined at a right
/// angle Theta are as free as the two components of the plane, and all three as three.
fn components(given: &[Param], axes: &SphericalAxes, links: &Links, log: &mut Log) -> Part {
    let [size, phi, theta] = [0, 1, 2].map(|i| given[i].item.value.get());
    let made = axes.components(Spherical { size, theta, phi });
    let unit = axes.components(Spherical {
        size: 1.0,
        theta,
        phi,
    });
    let moves = [0, 1, 2].map(|i| links.can_move(given[i]));
    let mut alone = [None; 3];
    match moves {
        [_, false, false] => {}
        [true, true, false] if unit[2].abs() < TOLERANCE => {
            alone = [Some(given[0]), Some(given[1]), None];
        }
        [true, true, true] => alone = [0, 1, 2].map(|i| Some(given[i])),
        _ => {
            let reason = "an angle of a moment in superspace that is refined without the others";
            log.drop(given[1].line, "Phi Theta", reason);
        }
    }
    let size = given[0];
    let is_tied = alone[0].is_none() && size.item.is_refined();
    let components = std::array::from_fn(|i| {
        let multiplier = size.item.multiplier() * unit[i];
        // A codeword holds multipliers below 10 only.
        if is_tied && multiplier.abs() >= 10.0 {
            log.drop(
                size.line,
                "R",
                "the multiplier of its codeword is too large",
            );
        }
        let code = if is_tied && (1.0e-6..10.0).contains(&multiplier.abs()) {
            let parameter = 10.0 * f64::from(size.item.parameter());
            multiplier.signum() * (parameter + multiplier.abs())
        } else {
            0.0
        };
        At {
            line: size.line,
            item: Coded {
                value: Number::new(made[i]).unwrap_or_default(),
                code: Number::new(code).unwrap_or_default(),
            },
        }
    });
    Part { components, alone }
}

/// Components of an atom as the file gives them.
struct Given<'a> {
    /// Their line.
    what: &'a str,
    params: &'a [Param],
    /// Those that are refined through a value that is not one of them, or nothing.
    alone: &'a [Option<Param>],
    units: &'a [Unit],
}

/// Free what the codewords move of what the site leaves free, unless a value misses that.
fn refine(
    names: &[String],
    parts: &Given,
    free: &[(usize, impl AsRef<[f64]>)],
    links: &mut Links,
    log: &mut Log,
) {
    let Given {
        what,
        params: given,
        alone,
        units,
    } = *parts;
    let free: Vec<(usize, &[f64])> = free.iter().map(|(i, d)| (*i, d.as_ref())).collect();
    let values: Vec<f64> = given.iter().map(|p| p.item.value.get()).collect();
    let largest = values.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
    for (i, name) in names.iter().enumerate() {
        let made: f64 = (free.iter())
            .map(|(pivot, direction)| values[*pivot] * direction[i])
            .sum();
        if (made - values[i]).abs() > ROUNDING * largest {
            let reason = format!("{name} = {} where the site leaves {made:.5}", values[i]);
            log.fatal(given[i].line, what, reason);
            return;
        }
    }
    for (i, param) in alone.iter().enumerate() {
        let Some(param) = param else { continue };
        let is_free = |(pivot, direction): &(usize, &[f64])| {
            let others = (0..given.len()).filter(|j| *j != i);
            *pivot == i && others.into_iter().all(|j| direction[j].abs() < TOLERANCE)
        };
        if free.iter().any(is_free) {
            links.refine_alone(names[i].clone(), *param, given[i].item.value.get(), log);
        } else {
            let reason = format!(
                "angles refined where the site leaves {} no freedom",
                names[i]
            );
            log.drop(param.line, "Phi Theta", reason);
        }
    }
    refine_site(names, given, units, &free, links, log);
}

/// Where the main reflections and the satellites of a phase stand.
struct Places {
    head: String,
    members: Vec<Operation>,
    harmonics: Vec<Harmonic>,
}

/// The harmonics of Q_coeff, each with its place in the lists of an atom.
fn harmonics(superspace: &Superspace, members: &[Operation]) -> Result<Vec<Harmonic>, Issue> {
    let mut made: Vec<Harmonic> = Vec::new();
    let is_one = superspace.orders.len() == 1;
    for given in &superspace.harmonics {
        let own = orders(&given.item);
        let words: Vec<String> = given.item.iter().map(ToString::to_string).collect();
        let refuse = |reason: &str| {
            let reason = format!("{}: {reason}", words.join(" "));
            Err(Issue::new(given.line, "Q_coeff", reason))
        };
        if !(1..=12).contains(&total(own)) || is_one && own[0] < 0 {
            return refuse("not a harmonic from 1 to 12");
        }
        if is_opposite(own) {
            return refuse("the first number other than 0 has to be positive");
        }
        if made.iter().any(|known| known.orders == own) {
            return refuse("given twice");
        }
        made.push(Harmonic {
            orders: own,
            number: match is_one {
                true => total(own) as usize,
                false => made.len() + 1,
            },
        });
    }
    for (own, given) in made.iter().zip(&superspace.harmonics) {
        for member in members {
            let image = upright(before(own.orders, member));
            if !made.iter().any(|known| known.orders == image) {
                let [own, image] = [own.orders, image].map(|own| of(own, member));
                let reason = format!("{own}: the operators take it to {image}, which is not there");
                return Err(Issue::new(given.line, "Q_coeff", reason));
            }
        }
    }
    Ok(made)
}

/// The directions in which wave vectors can move without a change of symmetry, of their components
/// one vector after the other.
pub(crate) fn wave_directions(members: &[Operation], waves: usize) -> Vec<(usize, Vec<f64>)> {
    let all = 3 * waves;
    let mut sum = vec![0.0; all * all];
    for member in members {
        let r = member.rotation;
        let sign = super::magnetic::determinant(&r);
        // Of the inverse rotation.
        let turned = |i: usize, j: usize| {
            let [k, l, m, n] = [j + 1, j + 2, i + 1, i + 2].map(|own| own % 3);
            sign * (r[k][m] * r[l][n] - r[k][n] * r[l][m])
        };
        for (at, value) in sum.iter_mut().enumerate() {
            let (to, from) = (at / all, at % all);
            *value += f64::from(member.extra[to / 3].waves[from / 3] * turned(from % 3, to % 3));
        }
    }
    directions_of(all, &sum)
}

fn places(
    member: &Member,
    superspace: &Superspace,
    links: &mut Links,
    log: &mut Log,
) -> Option<Places> {
    let Member { phase, name, .. } = member;
    let texts = texts(superspace);
    let members = match members(superspace) {
        Ok(members) => members,
        Err(issue) => {
            log.fatal(issue.line, &issue.item, issue.reason);
            return None;
        }
    };
    let harmonics = match harmonics(superspace, &members) {
        Ok(harmonics) => harmonics,
        Err(issue) => {
            log.fatal(issue.line, &issue.item, issue.reason);
            return None;
        }
    };
    let order = highest(superspace);
    let waves = phase.waves.iter().map(|k| k.map(|v| v.item.value.get()));
    let waves: Vec<[f64; 3]> = waves.collect();
    let (first, further) = waves.split_first()?;
    let counts: Vec<&Vec<i32>> = superspace.harmonics.iter().map(|n| &n.item).collect();
    let mut further = match further.is_empty() {
        true => String::new(),
        false => format!("further_waves = {further:?}\nharmonics = {counts:?}\n"),
    };
    // The program calculates the satellites of Q_coeff alone.
    if SatelliteNumbers::new(&members, waves.len(), order).count() > harmonics.len() {
        further += &format!("satellites = {counts:?}\n");
    }
    let head = format!(
        "\n[phase.modulated]\nwave = {first:?}\n{further}\
         period = {{ incommensurate = {{ order = {order} }} }}\noperations = {texts:?}\n"
    );
    let params = phase.waves.as_flattened();
    let names: Vec<String> = (0..params.len())
        .map(|i| {
            let axis = ["kx", "ky", "kz"][i % 3];
            match i / 3 {
                0 => format!("{name}/{axis}"),
                wave => format!("{name}/{axis}_{}", wave + 1),
            }
        })
        .collect();
    let same = vec![Unit::scale(1.0); params.len()];
    let free = wave_directions(&members, waves.len());
    refine_site(names, params, same, &free, links, log);
    Some(Places {
        head,
        members,
        harmonics,
    })
}

/// `[phase.modulated]` of a phase whose intensities are extracted.
pub fn extracted(
    setting: &Setting,
    member: &Member,
    superspace: &Superspace,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let mut superspace = superspace.clone();
    if !setting.is_neutron() {
        // X-rays do not see what moments alone give.
        for generator in &mut superspace.generators {
            if let Some(turned) = generator.item.strip_suffix("-1") {
                generator.item = format!("{turned}1");
            }
        }
    }
    places(member, &superspace, links, log).map(|places| places.head)
}

/// The spacing that a limit of sinθ/λ leaves the satellites of a pattern, if some are beyond it.
pub fn least_satellite(setting: &Setting, member: &Member) -> Option<f64> {
    let limits = &member.phase.superspace.as_ref()?.limits;
    let limit = limits.iter().map(|own| own.item.get()).reduce(f64::max)?;
    let is_within = limit > 0.0 && limit < 1.0 / setting.wavelength()?;
    (is_within && setting.pattern.flight.is_none()).then(|| 0.5 / limit)
}

pub fn superspace(
    setting: &Setting,
    member: &Member,
    superspace: &Superspace,
    labels: &[String],
    positions: &[[f64; 3]],
    links: &mut Links,
    log: &mut Log,
) -> Option<Modulated> {
    let Member { phase, name, .. } = member;
    let Places {
        head,
        members,
        harmonics,
    } = places(member, superspace, links, log)?;

    let largest = |a: &&At<Number>, b: &&At<Number>| a.item.get().total_cmp(&b.item.get());
    let limit = *superspace.limits.iter().max_by(largest)?;
    if setting.pattern.flight.is_some() {
        let reason = "not used: satellites are taken as far as the pattern goes";
        log.note(limit.line, "sintl_lim", reason);
    } else if setting.pattern.is_list && least_satellite(setting, member).is_some() {
        let reason = "a limit of the satellites beside a list of intensities";
        log.drop(limit.line, "sintl_lim", reason);
    }

    let cell = member.contribution.cell.values();
    let axes = match SphericalAxes::new(std::array::from_fn(|i| cell[i].item.value.get())) {
        Ok(axes) => axes,
        Err(error) => {
            log.fatal(cell[0].line, "cell", error.to_string());
            return None;
        }
    };

    let same = [Unit::scale(1.0); 3];
    let mut moments = Vec::new();
    for ((atom, label), position) in phase.atoms.iter().zip(labels).zip(positions) {
        let given = atom.moment.as_ref().map_or(0, |m| m.numbers.item[0]);
        if given.unsigned_abs() as usize > harmonics.len() {
            let reason = format!("{label}: more amplitudes than harmonics");
            log.fatal(atom.numbers.line, "Max_Qcoeff", reason);
            return None;
        }
        let Some(moment) = atom.moment.as_ref().filter(|m| !m.values.is_empty()) else {
            moments.push(String::new());
            continue;
        };
        let form = form_factor(setting, atom, label, log)?;
        let keepers = Keepers::new(&members, *position);
        let mut read = |given: &[Param], links: &Links| -> Part {
            match moment.spherical {
                true => components(given, &axes, links, log),
                false => Part {
                    components: std::array::from_fn(|i| given[i]),
                    alone: [None; 3],
                },
            }
        };
        let (mean, rest) = moment.values.split_at(3);
        let mean = read(mean, links);
        let (chunks, _) = rest.as_chunks::<6>();
        let mut waves: Vec<[Param; 6]> = Vec::new();
        let mut each_alone: Vec<[Option<Param>; 6]> = Vec::new();
        for chunk in chunks {
            let [cosine, sine] = [&chunk[..3], &chunk[3..]].map(|part| read(part, links));
            waves.push(std::array::from_fn(|i| {
                [&cosine, &sine][i / 3].components[i % 3]
            }));
            each_alone.push(std::array::from_fn(|i| {
                [&cosine, &sine][i / 3].alone[i % 3]
            }));
        }
        let names = ["mx", "my", "mz"].map(|part| format!("{name}/{label}/{part}"));
        let Part {
            components: mean,
            alone,
        } = mean;
        let own = Given {
            what: "moments",
            params: &mean,
            alone: &alone,
            units: &same,
        };
        refine(&names, &own, &keepers.still::<3>(0, &axial), links, log);
        let sets = match keepers.sets(&harmonics, waves.len()) {
            Ok(sets) => sets,
            Err(reason) => {
                log.fatal(atom.numbers.line, label, reason);
                return None;
            }
        };
        for set in sets {
            let names = names_of(&set, &format!("{name}/{label}"), &["mx", "my", "mz"]);
            let own = Given {
                what: "moments",
                params: &gathered(&waves, &harmonics, &set),
                alone: &gathered(&each_alone, &harmonics, &set),
                units: &vec![Unit::scale(1.0); names.len()],
            };
            refine(&names, &own, &keepers.wave::<6>(&set, &axial), links, log);
        }
        let waves = waves.iter().map(|w| w.map(|p| p.item.value.get()));
        let waves: Vec<String> = listed(&harmonics, waves.collect(), [0.0; 6])
            .iter()
            .map(|w| format!("{{ cosine = {:?}, sine = {:?} }}", &w[..3], &w[3..]))
            .collect();
        moments.push(format!(
            "\n[phase.modulated.atoms.moment]\n\
             form_factor = {form}\nmean = {:?}\nwaves = [{}]\n",
            mean.map(|p| p.item.value.get()),
            waves.join(", ")
        ));
    }
    Some(Modulated {
        head,
        members,
        harmonics,
        moments,
        atoms: String::new(),
    })
}

/// `[phase.modulated]` on the way.
pub struct Modulated {
    head: String,
    members: Vec<Operation>,
    /// Those that the amplitudes of the atoms belong to.
    harmonics: Vec<Harmonic>,
    /// By atom, the table of its moment or nothing.
    moments: Vec<String>,
    atoms: String,
}

/// An atom as the converted structure has it.
pub struct Site<'a> {
    pub index: usize,
    pub label: &'a str,
    /// Of the names of its parameters.
    pub prefix: &'a str,
    pub position: [f64; 3],
    /// The occupancy for each unit of Occ.
    pub occupancy: Unit,
    /// What an isotropic displacement of 1 is as a tensor, by `INDICES`, if the atom has one.
    pub sphere: Option<[f64; 6]>,
    /// The lengths of the edges of the reciprocal cell.
    pub edges: [f64; 3],
}

/// From the order of the program, 11 22 33 12 13 23, to ours.
fn reordered<T: Copy>(given: &[T; 6]) -> [T; 6] {
    [0, 1, 2, 5, 4, 3].map(|i| given[i])
}

fn values<const N: usize>(given: &[Param; N], units: &[Unit; N]) -> [f64; N] {
    std::array::from_fn(|i| units[i].of(given[i].item.value.get()))
}

/// The entries of some harmonics, one after the other, of a list by Q_coeff.
fn gathered<T: Copy, const N: usize>(
    list: &[[T; N]],
    harmonics: &[Harmonic],
    set: &[Harmonic],
) -> Vec<T> {
    let own = set.iter().map(|one| {
        let place = harmonics.iter().position(|other| other == one);
        list[place.expect("a set is of the harmonics")]
    });
    own.flatten().collect()
}

/// Puts them back.
fn put<T: Copy, const N: usize>(
    list: &mut [[T; N]],
    harmonics: &[Harmonic],
    set: &[Harmonic],
    given: &[T],
) {
    for (one, own) in set.iter().zip(given.as_chunks::<N>().0) {
        if let Some(place) = harmonics.iter().position(|other| other == one) {
            list[place] = *own;
        }
    }
}

/// Of the components of some harmonics, for each its cosines before its sines.
fn names_of(set: &[Harmonic], prefix: &str, parts: &[&str]) -> Vec<String> {
    let mut names = Vec::new();
    for Harmonic { number, .. } in set {
        for term in ["c", "s"] {
            let own = parts.iter();
            names.extend(own.map(|part| format!("{prefix}/{part}_{term}{number}")));
        }
    }
    names
}

/// A list by the number of the harmonic, up to the last one given, from one by Q_coeff.
fn listed<T: Clone>(harmonics: &[Harmonic], given: Vec<T>, none: T) -> Vec<T> {
    let own = || given.iter().zip(harmonics);
    let last = own().map(|(_, own)| own.number).max().unwrap_or(0);
    let mut list = vec![none; last];
    for (value, harmonic) in own() {
        list[harmonic.number - 1] = value.clone();
    }
    list
}

/// By runs of the program `VARY DcosDsin` sets components that the site forbids to zero.
fn projected(names: &[String], given: &mut [Param], free: &[(usize, Vec<f64>)], log: &mut Log) {
    if !(given.iter()).any(|p| p.item.is_refined() && p.item.parameter() == 0) {
        return;
    }
    for (i, param) in given.iter_mut().enumerate() {
        let is_held = free.iter().all(|(_, direction)| direction[i] == 0.0);
        if is_held && param.item.value.get() != 0.0 {
            let reason = format!("{} is set to zero by the symmetry of the site", names[i]);
            log.note(param.line, "Dcos-Dsin", reason);
            param.item.value = Number::default();
        }
    }
}

impl Modulated {
    pub fn toml(&self) -> String {
        let none = if self.atoms.is_empty() {
            "atoms = []\n"
        } else {
            ""
        };
        format!("{}{none}{}", self.head, self.atoms)
    }

    pub fn repeats(&self) -> f64 {
        repeats(&self.members)
    }

    /// Adds an atom, if it has waves or a moment.
    pub fn add(&mut self, atom: &Atom, site: &Site, links: &mut Links, log: &mut Log) {
        let keys = match &atom.modulation {
            Some(waves) => self.waves(waves, site, links, log),
            None => String::new(),
        };
        let moment = &self.moments[site.index];
        if !keys.is_empty() || !moment.is_empty() {
            let label = site.label;
            self.atoms += &format!("\n[[phase.modulated.atoms]]\nsite = {label:?}\n{keys}{moment}");
        }
    }

    fn waves(&self, waves: &Modulation, site: &Site, links: &mut Links, log: &mut Log) -> String {
        let keepers = Keepers::new(&self.members, site.position);
        let tensor = tensor(site.edges);
        let prefix = site.prefix;
        let mut keys = String::new();
        let mut key = |name: &str, entries: Vec<String>| {
            if !entries.is_empty() {
                keys += &format!("{name} = [{}]\n", entries.join(", "));
            }
        };
        let written = |wave: &[f64]| {
            let (cosine, sine) = wave.split_at(wave.len() / 2);
            format!("{{ cosine = {cosine:?}, sine = {sine:?} }}")
        };

        let (positions, occupancies) = (
            waves.positions.as_chunks().0,
            waves.occupancies.as_chunks().0,
        );
        let (scalars, tensors) = (
            waves.displacements.as_chunks().0,
            waves.tensors.as_chunks().0,
        );
        let all = &self.harmonics;
        let mut sets = |count: usize, params: &[Param]| {
            keepers.sets(all, count).unwrap_or_else(|reason| {
                log.fatal(params[0].line, prefix, reason);
                Vec::new()
            })
        };
        let of_positions = sets(positions.len(), &waves.positions);
        let of_occupancies = sets(occupancies.len(), &waves.occupancies);
        let of_scalars = sets(scalars.len(), &waves.displacements);
        let of_tensors = sets(tensors.len(), &waves.tensors);

        let mut list: Vec<[Param; 6]> = positions.to_vec();
        for set in of_positions {
            let names = names_of(&set, prefix, &["x", "y", "z"]);
            let mut given = gathered(&list, all, &set);
            let free = keepers.wave::<6>(&set, &polar);
            projected(&names, &mut given, &free, log);
            let own = Given {
                what: "Dcos-Dsin",
                params: &given,
                alone: &[],
                units: &vec![Unit::scale(1.0); given.len()],
            };
            refine(&names, &own, &free, links, log);
            put(&mut list, all, &set, &given);
        }
        let list = list.iter().map(|own| values(own, &[Unit::scale(1.0); 6]));
        let list = listed(all, list.collect(), [0.0; 6]);
        key("position", list.iter().map(|w| written(w)).collect());

        for set in of_occupancies {
            let names = names_of(&set, prefix, &["occ"]);
            let own = Given {
                what: "Ocos-Osin",
                params: &gathered(occupancies, all, &set),
                alone: &[],
                units: &vec![site.occupancy; names.len()],
            };
            refine(&names, &own, &keepers.wave::<2>(&set, &scalar), links, log);
        }
        let list = occupancies
            .iter()
            .map(|own| values(own, &[site.occupancy; 2]));
        let list = listed(all, list.collect(), [0.0; 2]);
        key("occupancy", list.iter().map(|w| format!("{w:?}")).collect());

        let scale = [Unit::scale(DISPLACEMENT); 2];
        let list: Vec<String> = if let Some(sphere) = site.sphere {
            let of_all = |place: usize| scalars.get(place);
            let units: Vec<[Unit; 12]> = (0..tensors.len().max(scalars.len()))
                .map(|place| {
                    let shift = of_all(place).map_or([0.0; 2], |given| values(given, &scale));
                    std::array::from_fn(|i| Unit {
                        gain: 1.0,
                        shift: shift[i / 6] * sphere[i % 6],
                    })
                })
                .collect();
            let given: Vec<[Param; 12]> = (0..units.len())
                .map(|place| {
                    let own: Option<&[Param; 12]> = tensors.get(place);
                    own.map_or_else(Default::default, |own| {
                        let (both, _) = own.as_chunks::<6>();
                        let both = [0, 1].map(|term| reordered(&both[term]));
                        std::array::from_fn(|i| both[i / 6][i % 6])
                    })
                })
                .collect();
            let sets = if tensors.len() < scalars.len() {
                of_scalars
            } else {
                of_tensors
            };
            for set in sets {
                let free = keepers.wave::<12>(&set, &tensor);
                let names = names_of(&set, prefix, &COMPONENTS);
                let own = gathered(&given, all, &set);
                let units = gathered(&units, all, &set);
                let is_moved = own.iter().any(|p| links.can_move(*p));
                let each = keepers.wave::<2>(&set, &scalar);
                let none = [Param::default(); 2];
                let scalars: Vec<[Param; 2]> = (0..given.len())
                    .map(|place| of_all(place).copied().unwrap_or(none))
                    .collect();
                for (term, param) in gathered(&scalars, all, &set).into_iter().enumerate() {
                    let value = param.item.value.get();
                    let is_free = each.iter().any(|(pivot, direction)| {
                        let others = direction.iter().enumerate();
                        *pivot == term && others.into_iter().all(|(i, d)| i == term || *d == 0.0)
                    });
                    let is_none = each.iter().all(|(_, direction)| direction[term] == 0.0);
                    if is_none && value != 0.0 {
                        let reason =
                            format!("{prefix}: {value} where the site leaves no such term");
                        log.fatal(param.line, "Bcos-Bsin", reason);
                    }
                    if !links.refines(param) || is_none {
                        continue;
                    }
                    if is_moved || !is_free {
                        let reason = "refined beside Ucos-Usin or tied by the site";
                        log.drop(param.line, "Bcos-Bsin", reason);
                        continue;
                    }
                    let moved = free.iter().map(|(pivot, _)| *pivot);
                    let moved = moved.filter(|i| i / 6 == term && sphere[i % 6].abs() > 1.0e-9);
                    let moved = moved.map(|i| {
                        let gain = DISPLACEMENT * sphere[i % 6];
                        let made = units[i].of(own[i].item.value.get());
                        (names[i].clone(), Unit::meeting(gain, value, made))
                    });
                    links.refine_together(moved.collect(), param, log);
                }
                let own = Given {
                    what: "Ucos-Usin",
                    params: &own,
                    alone: &[],
                    units: &units,
                };
                refine(&names, &own, &free, links, log);
            }
            let made = given
                .iter()
                .zip(&units)
                .map(|(own, unit)| values(own, unit));
            (listed(all, made.collect(), [0.0; 12]).iter())
                .map(|w| written(w))
                .collect()
        } else {
            for set in of_scalars {
                let names = names_of(&set, prefix, &["uiso"]);
                let own = Given {
                    what: "Bcos-Bsin",
                    params: &gathered(scalars, all, &set),
                    alone: &[],
                    units: &vec![scale[0]; names.len()],
                };
                refine(&names, &own, &keepers.wave::<2>(&set, &scalar), links, log);
            }
            let made = scalars.iter().map(|own| values(own, &scale));
            (listed(all, made.collect(), [0.0; 2]).iter())
                .map(|w| written(w))
                .collect()
        };
        key("displacement", list);

        let Some(crenel) = &waves.crenel else {
            return keys;
        };
        let [centre, width] = [crenel.centre, crenel.width].map(|p| p.item.value.get());
        let line = crenel.centre.line;
        if keepers.members[0].extra.len() > 1 {
            let reason = "a crenel in a phase with several wave vectors";
            log.drop(line, "Crenel", reason);
            return keys;
        }
        if width <= 0.0 {
            log.note(line, "Crenel", "none, as its delta is not above zero");
            return keys;
        }
        if !keepers.keep(centre) {
            let reason = format!("x40 = {centre} where the symmetry of the site moves it");
            log.fatal(line, "Crenel", reason);
            return keys;
        }
        let same = Unit::scale(1.0);
        if !keepers.turn_round() {
            links.refine(format!("{prefix}/crenel_centre"), crenel.centre, same, log);
        } else if links.can_move(crenel.centre) && crenel.centre.item.parameter() != 0 {
            let reason = "the centre of a crenel that the symmetry of the site holds";
            log.note(line, "codeword", reason);
        }
        links.refine(format!("{prefix}/crenel_width"), crenel.width, same, log);
        let mut positions = Vec::new();
        for (at, given) in crenel.positions.as_chunks::<3>().0.iter().enumerate() {
            let order = at + 1;
            let names = ["x", "y", "z"].map(|part| format!("{prefix}/{part}_l{order}"));
            let free = keepers.still::<3>(order, &polar);
            let own = Given {
                what: "Leg",
                params: given,
                alone: &[],
                units: &[same; 3],
            };
            refine(&names, &own, &free, links, log);
            positions.push(values(given, &[same; 3]));
        }
        let mut tensors = Vec::new();
        for (at, given) in crenel.tensors.as_chunks::<6>().0.iter().enumerate() {
            let order = at + 1;
            let given = reordered(given);
            let names = COMPONENTS.map(|part| format!("{prefix}/{part}_l{order}"));
            let free = keepers.still::<6>(order, &tensor);
            let own = Given {
                what: "LegU",
                params: &given,
                alone: &[],
                units: &[same; 6],
            };
            refine(&names, &own, &free, links, log);
            tensors.push(values(&given, &[same; 6]));
        }
        keys += &format!(
            "crenel = {{ centre = {centre:?}, width = {width:?}, position = {positions:?}, \
             displacement = {tensors:?} }}\n"
        );
        keys
    }
}
