//! Structures with one modulation wave, Jbt ±7: the moment of an atom is its mean and harmonics of
//! k·r, with r the place of the atom itself, in the program as in the engine.

use std::f64::consts::TAU;

use hrpd_magnetic::{Fourth, Operation, Spherical, SphericalAxes};
use num_complex::Complex64;
use phasesmith_crystallography::SpaceGroup;
use phasesmith_io::{SpaceGroupInfo, space_group_by_number};

use super::links::{Links, Unit};
use super::magnetic::form_factor;
use super::symmetry::{Own, closure};
use super::{
    COMPONENTS, DISPLACEMENT, INDICES, Log, Member, Setting, TOLERANCE, directions, refine_site,
    space_group,
};
use crate::model::{Atom, Coded, Modulation, Param, Superspace, Symmetry};
use crate::text::{At, Issue, Number};

/// More operations than any group with one wave has, those of a centred lattice included.
const MOST: usize = 1024;

/// The operators act on t in the program's file, on x4 in ours.
fn written(generator: &str) -> String {
    generator.to_lowercase().replace('t', "x4").replace(' ', "")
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
    let turned = |row: [i32; 3]| -> [i32; 3] {
        std::array::from_fn(|j| (0..3).map(|l| row[l] * first.rotation[l][j]).sum())
    };
    let [a, b] = [&second.extra[0], &first.extra[0]];
    let index = turned(a.index);
    let reduced = |value: f64| value - value.round();
    Operation {
        rotation: second.rotation.map(turned),
        translation: std::array::from_fn(|i| {
            reduced(along(second.rotation[i], first.translation) + second.translation[i])
        }),
        reverses_time: second.reverses_time != first.reverses_time,
        extra: vec![Fourth {
            index: std::array::from_fn(|j| index[j] + a.sign * b.index[j]),
            sign: a.sign * b.sign,
            translation: along(a.index, first.translation)
                + f64::from(a.sign) * b.translation
                + a.translation,
        }],
    }
}

fn is_same(a: &Operation, b: &Operation) -> bool {
    a.rotation == b.rotation
        && a.reverses_time == b.reverses_time
        && a.extra[0].sign == b.extra[0].sign
        && is_whole(a.extra[0].translation - b.extra[0].translation)
        && (0..3).all(|i| is_whole(a.translation[i] - b.translation[i]))
}

/// All products of the generators, if they come to an end.
fn group(generators: &[Operation]) -> Option<Vec<Operation>> {
    let mut members = vec![Operation {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
        reverses_time: false,
        extra: vec![Fourth {
            index: [0; 3],
            sign: 1,
            translation: 0.0,
        }],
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

/// All operations of the group.
pub fn members(superspace: &Superspace) -> Result<Vec<Operation>, Issue> {
    let line = superspace.generators[0].line;
    let mut generators = Vec::new();
    for (text, given) in texts(superspace).iter().zip(&superspace.generators) {
        let refuse = |reason: String| Issue::new(given.line, "generators", reason);
        let operation = Operation::parse(text).map_err(|error| refuse(error.to_string()))?;
        if operation.extra.len() != 1 {
            return Err(refuse("an operator without t".to_owned()));
        }
        generators.push(operation);
    }
    group(&generators)
        .ok_or_else(|| Issue::new(line, "generators", "their products come to no end"))
}

/// The operations that keep one site.
struct Keepers<'a> {
    members: Vec<&'a Operation>,
    position: [f64; 3],
}

impl<'a> Keepers<'a> {
    fn new(members: &'a [Operation], position: [f64; 3]) -> Self {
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
    fn still<const N: usize>(&self, order: usize, matrix: Matrix) -> Vec<(usize, [f64; N])> {
        let mut sum = vec![0.0; N * N];
        for member in &self.members {
            let is_odd = member.extra[0].sign < 0 && order % 2 == 1;
            let sign = if is_odd { -1.0 } else { 1.0 };
            for (at, value) in sum.iter_mut().enumerate() {
                *value += sign * matrix(member, at / N, at % N);
            }
        }
        directions(&sum)
    }

    /// The same of a harmonic, whose M components are its cosines before its sines.
    fn wave<const M: usize>(&self, harmonic: u32, matrix: Matrix) -> Vec<(usize, [f64; M])> {
        let half = M / 2;
        let mut sum = vec![0.0; M * M];
        for member in &self.members {
            let fourth = &member.extra[0];
            let phase = Complex64::cis(TAU * f64::from(harmonic) * self.delay(member));
            for column in 0..M {
                let given = [Complex64::ONE, Complex64::I][column / half];
                let given = if fourth.sign < 0 { given.conj() } else { given };
                for row in 0..half {
                    let made = phase * given * matrix(member, row, column % half);
                    sum[M * row + column] += made.re;
                    sum[M * (row + half) + column] += made.im;
                }
            }
        }
        directions(&sum)
    }

    fn delay(&self, member: &Operation) -> f64 {
        let fourth = &member.extra[0];
        along(fourth.index, self.position) + fourth.translation
    }

    /// Whether all of them leave a crenel with this centre where it is.
    fn keep(&self, centre: f64) -> bool {
        self.members.iter().all(|member| {
            let to = f64::from(member.extra[0].sign) * centre + self.delay(member);
            let apart = to - centre;
            (apart - apart.round()).abs() < 1.0e-3
        })
    }

    fn turn_round(&self) -> bool {
        self.members.iter().any(|m| m.extra[0].sign < 0)
    }
}

/// What an operation makes of a component, by row and column.
type Matrix<'a> = &'a dyn Fn(&Operation, usize, usize) -> f64;

fn axial(member: &Operation, i: usize, j: usize) -> f64 {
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
struct Given<'a, const N: usize> {
    /// Their line.
    what: &'a str,
    params: [Param; N],
    /// Those that are refined through a value that is not one of them.
    alone: [Option<Param>; N],
    units: [Unit; N],
}

/// Free what the codewords move of what the site leaves free, unless a value misses that.
fn refine<const N: usize>(
    names: [String; N],
    parts: &Given<N>,
    free: &[(usize, [f64; N])],
    links: &mut Links,
    log: &mut Log,
) {
    let Given {
        what,
        params: given,
        alone,
        units,
    } = *parts;
    let values = given.map(|p| p.item.value.get());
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
        let is_free = |(pivot, direction): &(usize, [f64; N])| {
            let others = (0..N).filter(|j| *j != i);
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
    refine_site(names, given, units, free, links, log);
}

/// Where the main reflections and the satellites of a phase stand.
struct Places {
    head: String,
    members: Vec<Operation>,
    harmonics: Vec<u32>,
    order: u32,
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
    if let Some(wrong) = (superspace.harmonics.iter()).find(|n| !(1..=12).contains(&n.item)) {
        let reason = format!("{}: not a harmonic from 1 to 12", wrong.item);
        log.fatal(wrong.line, "Q_coeff", reason);
        return None;
    }
    let harmonics: Vec<u32> = (superspace.harmonics.iter())
        .map(|n| n.item.unsigned_abs())
        .collect();
    let order = harmonics.iter().copied().max()?;
    let wave = phase.waves[0];
    let k = wave.map(|v| v.item.value.get());
    let head = format!(
        "\n[phase.modulated]\nwave = {k:?}\nperiod = {{ incommensurate = {{ order = {order} }} }}\n\
         operations = {texts:?}\n"
    );
    let mut sum = [0.0; 9];
    for member in &members {
        let sign = f64::from(member.extra[0].sign);
        for (at, value) in sum.iter_mut().enumerate() {
            *value += sign * f64::from(member.rotation[at % 3][at / 3]);
        }
    }
    let same = [Unit::scale(1.0); 3];
    let names = ["kx", "ky", "kz"].map(|axis| format!("{name}/{axis}"));
    refine_site(names, wave, same, &directions(&sum), links, log);
    Some(Places {
        head,
        members,
        harmonics,
        order,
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
        order,
    } = places(member, superspace, links, log)?;

    let limit = superspace.limit;
    if setting.pattern.flight.is_some() {
        let reason = "not used: satellites are taken as far as the pattern goes";
        log.note(limit.line, "sintl_lim", reason);
    } else if (setting.wavelength()).is_some_and(|lambda| limit.item.get() < 1.0 / lambda) {
        let reason = "satellites up to a limit that a pattern of this wavelength can pass";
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
        let mut waves = vec![[0.0; 6]; order as usize];
        waves.truncate(
            harmonics[..chunks.len()]
                .iter()
                .max()
                .map_or(0, |n| *n as usize),
        );
        let mut read_waves = Vec::new();
        for (chunk, &harmonic) in chunks.iter().zip(&harmonics) {
            let [cosine, sine] = [&chunk[..3], &chunk[3..]].map(|part| read(part, links));
            let both: [Param; 6] =
                std::array::from_fn(|i| [&cosine, &sine][i / 3].components[i % 3]);
            let alone = std::array::from_fn(|i| [&cosine, &sine][i / 3].alone[i % 3]);
            waves[harmonic as usize - 1] = both.map(|p| p.item.value.get());
            read_waves.push((harmonic, both, alone));
        }
        let names = ["mx", "my", "mz"].map(|part| format!("{name}/{label}/{part}"));
        let Part {
            components: mean,
            alone,
        } = mean;
        let own = Given {
            what: "moments",
            params: mean,
            alone,
            units: same,
        };
        refine(names, &own, &keepers.still(0, &axial), links, log);
        for (harmonic, both, alone) in read_waves {
            let names = std::array::from_fn(|i| {
                let [term, axis] = [["c", "s"][i / 3], ["mx", "my", "mz"][i % 3]];
                format!("{name}/{label}/{axis}_{term}{harmonic}")
            });
            let free = keepers.wave(harmonic, &axial);
            let same = [Unit::scale(1.0); 6];
            let own = Given {
                what: "moments",
                params: both,
                alone,
                units: same,
            };
            refine(names, &own, &free, links, log);
        }
        let waves: Vec<String> = waves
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
    harmonics: Vec<u32>,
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

/// By runs of the program `VARY DcosDsin` sets components that the site forbids to zero.
fn projected<const N: usize>(
    names: &[String; N],
    given: &mut [Param; N],
    free: &[(usize, [f64; N])],
    log: &mut Log,
) {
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

    /// How often the program adds up every atom: once for each operation that moves the wave alone.
    pub fn repeats(&self) -> f64 {
        let stays = |o: &&Operation| {
            o.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
                && o.translation.iter().all(|t| is_whole(*t))
        };
        self.members.iter().filter(stays).count() as f64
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

    /// A list with an entry for every harmonic up to the last one given.
    fn listed<T: Clone>(&self, given: Vec<T>, none: T) -> Vec<T> {
        let own = || given.iter().zip(&self.harmonics);
        let last = own().map(|(_, n)| *n as usize).max().unwrap_or(0);
        let mut list = vec![none; last];
        for (value, harmonic) in own() {
            list[*harmonic as usize - 1] = value.clone();
        }
        list
    }

    fn waves(&self, waves: &Modulation, site: &Site, links: &mut Links, log: &mut Log) -> String {
        let keepers = Keepers::new(&self.members, site.position);
        let polar = |m: &Operation, i: usize, j: usize| f64::from(m.rotation[i][j]);
        let scalar = |_: &Operation, _: usize, _: usize| 1.0;
        let edges = site.edges;
        let tensor = |m: &Operation, row: usize, column: usize| {
            let r = |i: usize, j: usize| f64::from(m.rotation[i][j]) * edges[j] / edges[i];
            let [(i, j), (k, l)] = [INDICES[row], INDICES[column]];
            let crossed = if k == l { 0.0 } else { r(i, l) * r(j, k) };
            r(i, k) * r(j, l) + crossed
        };
        let prefix = site.prefix;
        let name = |part: &str, term: usize, harmonic: u32| {
            format!("{prefix}/{part}_{}{harmonic}", ["c", "s"][term])
        };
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

        let mut list = Vec::new();
        for (given, &harmonic) in waves
            .positions
            .as_chunks::<6>()
            .0
            .iter()
            .zip(&self.harmonics)
        {
            let mut given = *given;
            let names = std::array::from_fn(|i| name(["x", "y", "z"][i % 3], i / 3, harmonic));
            let free = keepers.wave(harmonic, &polar);
            projected(&names, &mut given, &free, log);
            let same = [Unit::scale(1.0); 6];
            let own = Given {
                what: "Dcos-Dsin",
                params: given,
                alone: [None; 6],
                units: same,
            };
            refine(names, &own, &free, links, log);
            list.push(values(&given, &same));
        }
        let list = self.listed(list, [0.0; 6]);
        key("position", list.iter().map(|w| written(w)).collect());

        let mut list = Vec::new();
        for (given, &harmonic) in waves
            .occupancies
            .as_chunks::<2>()
            .0
            .iter()
            .zip(&self.harmonics)
        {
            let names = [0, 1].map(|term| name("occ", term, harmonic));
            let free = keepers.wave(harmonic, &scalar);
            let units = [site.occupancy; 2];
            let own = Given {
                what: "Ocos-Osin",
                params: *given,
                alone: [None; 2],
                units,
            };
            refine(names, &own, &free, links, log);
            list.push(values(given, &units));
        }
        let list = self.listed(list, [0.0; 2]);
        key("occupancy", list.iter().map(|w| format!("{w:?}")).collect());

        let (scalars, _) = waves.displacements.as_chunks::<2>();
        let (tensors, _) = waves.tensors.as_chunks::<12>();
        let scale = [Unit::scale(DISPLACEMENT); 2];
        let list: Vec<String> = if let Some(sphere) = site.sphere {
            let mut list = Vec::new();
            for (at, &harmonic) in self.harmonics.iter().enumerate() {
                let (own, of_all) = (tensors.get(at), scalars.get(at));
                if own.is_none() && of_all.is_none() {
                    break;
                }
                let free = keepers.wave(harmonic, &tensor);
                let names: [String; 12] =
                    std::array::from_fn(|i| name(COMPONENTS[i % 6], i / 6, harmonic));
                let shift = of_all.map_or([0.0; 2], |given| values(given, &scale));
                let units: [Unit; 12] = std::array::from_fn(|i| Unit {
                    gain: 1.0,
                    shift: shift[i / 6] * sphere[i % 6],
                });
                let given: [Param; 12] = own.map_or_else(Default::default, |own| {
                    let (both, _) = own.as_chunks::<6>();
                    let both = [0, 1].map(|term| reordered(&both[term]));
                    std::array::from_fn(|i| both[i / 6][i % 6])
                });
                let is_moved = given.iter().any(|p| links.can_move(*p));
                let made = values(&given, &units);
                if let Some(of_all) = of_all {
                    let each = keepers.wave::<2>(harmonic, &scalar);
                    for term in [0, 1] {
                        let param = of_all[term];
                        let value = param.item.value.get();
                        let is_free = each
                            .iter()
                            .any(|(pivot, d)| *pivot == term && d[1 - term] == 0.0);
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
                            (names[i].clone(), Unit::meeting(gain, value, made[i]))
                        });
                        links.refine_together(moved.collect(), param, log);
                    }
                }
                let own = Given {
                    what: "Ucos-Usin",
                    params: given,
                    alone: [None; 12],
                    units,
                };
                refine(names, &own, &free, links, log);
                list.push(made);
            }
            (self.listed(list, [0.0; 12]).iter())
                .map(|w| written(w))
                .collect()
        } else {
            let mut list = Vec::new();
            for (given, &harmonic) in scalars.iter().zip(&self.harmonics) {
                let names = [0, 1].map(|term| name("uiso", term, harmonic));
                let free = keepers.wave(harmonic, &scalar);
                let own = Given {
                    what: "Bcos-Bsin",
                    params: *given,
                    alone: [None; 2],
                    units: scale,
                };
                refine(names, &own, &free, links, log);
                list.push(values(given, &scale));
            }
            (self.listed(list, [0.0; 2]).iter())
                .map(|w| written(w))
                .collect()
        };
        key("displacement", list);

        let Some(crenel) = &waves.crenel else {
            return keys;
        };
        let [centre, width] = [crenel.centre, crenel.width].map(|p| p.item.value.get());
        let line = crenel.centre.line;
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
            let free = keepers.still(order, &polar);
            let own = Given {
                what: "Leg",
                params: *given,
                alone: [None; 3],
                units: [same; 3],
            };
            refine(names, &own, &free, links, log);
            positions.push(values(given, &[same; 3]));
        }
        let mut tensors = Vec::new();
        for (at, given) in crenel.tensors.as_chunks::<6>().0.iter().enumerate() {
            let order = at + 1;
            let given = reordered(given);
            let names = COMPONENTS.map(|part| format!("{prefix}/{part}_l{order}"));
            let free = keepers.still(order, &tensor);
            let own = Given {
                what: "LegU",
                params: given,
                alone: [None; 6],
                units: [same; 6],
            };
            refine(names, &own, &free, links, log);
            tensors.push(values(&given, &[same; 6]));
        }
        keys += &format!(
            "crenel = {{ centre = {centre:?}, width = {width:?}, position = {positions:?}, \
             displacement = {tensors:?} }}\n"
        );
        keys
    }
}
