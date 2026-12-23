//! Structures with one modulation wave, Jbt ±7: the moment of an atom is its mean and harmonics of
//! k·r, with r the place of the atom itself, in the program as in the engine.

use std::f64::consts::TAU;
use std::fmt::Write;

use hrpd_magnetic::{Fourth, Operation, Spherical, SphericalAxes};
use num_complex::Complex64;
use phasesmith_crystallography::SpaceGroup;
use phasesmith_io::{SpaceGroupInfo, space_group_by_number};

use super::links::{Links, Unit};
use super::magnetic::{Magnetic, form_factor};
use super::symmetry::{Own, closure};
use super::{Log, Member, Setting, TOLERANCE, directions, refine_site, space_group};
use crate::model::{Coded, Param, Superspace, Symmetry};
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
    let line = superspace.generators[0].line;
    let refuse = |reason: &str| Issue::new(line, "superspace group", format!("{symbol}: {reason}"));
    let mut operators = Vec::new();
    for generator in &superspace.generators {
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

    /// What they leave free of a mean moment.
    fn mean(&self) -> Vec<(usize, [f64; 3])> {
        let mut sum = [0.0; 9];
        for member in &self.members {
            for (at, value) in sum.iter_mut().enumerate() {
                *value += axial(member, at / 3, at % 3);
            }
        }
        directions(&sum)
    }

    /// The same of the harmonic, its cosines before its sines.
    fn wave(&self, harmonic: u32) -> Vec<(usize, [f64; 6])> {
        let mut sum = [0.0; 36];
        for member in &self.members {
            let fourth = &member.extra[0];
            let delay = along(fourth.index, self.position) + fourth.translation;
            let phase = Complex64::cis(TAU * f64::from(harmonic) * delay);
            for column in 0..6 {
                let given = [Complex64::ONE, Complex64::I][column / 3];
                let given = if fourth.sign < 0 { given.conj() } else { given };
                for row in 0..3 {
                    let made = phase * given * axial(member, row, column % 3);
                    sum[6 * row + column] += made.re;
                    sum[6 * (row + 3) + column] += made.im;
                }
            }
        }
        directions(&sum)
    }
}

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

/// Free what the codewords move of what the site leaves free.
fn refine<const N: usize>(
    names: [String; N],
    given: [Param; N],
    alone: [Option<Param>; N],
    free: &[(usize, [f64; N])],
    links: &mut Links,
    log: &mut Log,
) {
    let values = given.map(|p| p.item.value.get());
    let largest = values.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
    for (i, name) in names.iter().enumerate() {
        let made: f64 = (free.iter())
            .map(|(pivot, direction)| values[*pivot] * direction[i])
            .sum();
        if (made - values[i]).abs() > ROUNDING * largest {
            let reason = format!("{name} = {} where the site leaves {made:.5}", values[i]);
            log.fatal(given[i].line, "moments", reason);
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
    refine_site(names, given, [Unit::scale(1.0); N], free, links, log);
}

pub fn superspace(
    setting: &Setting,
    member: &Member,
    superspace: &Superspace,
    labels: &[String],
    positions: &[[f64; 3]],
    links: &mut Links,
    log: &mut Log,
) -> Option<Magnetic> {
    let Member { phase, name, .. } = member;
    let texts: Vec<String> = (superspace.generators.iter())
        .map(|g| written(&g.item))
        .collect();
    let mut generators = Vec::new();
    for (text, given) in texts.iter().zip(&superspace.generators) {
        match Operation::parse(text) {
            Ok(operation) if operation.extra.len() == 1 => generators.push(operation),
            Ok(_) => log.fatal(given.line, "generators", "an operator without t"),
            Err(error) => log.fatal(given.line, "generators", error.to_string()),
        }
    }
    if generators.len() < texts.len() {
        return None;
    }
    let line = superspace.generators[0].line;
    let Some(members) = group(&generators) else {
        log.fatal(line, "generators", "their products come to no end");
        return None;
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
    let wave = phase.waves[0];
    let k = wave.map(|v| v.item.value.get());
    let mut toml = format!(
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

    for ((atom, label), position) in phase.atoms.iter().zip(labels).zip(positions) {
        let Some(moment) = atom.moment.as_ref().filter(|m| !m.values.is_empty()) else {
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
        if chunks.len() > harmonics.len() {
            let reason = format!("{label}: more amplitudes than harmonics");
            log.fatal(atom.numbers.line, "Max_Qcoeff", reason);
            return None;
        }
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
        refine(names, mean, alone, &keepers.mean(), links, log);
        for (harmonic, both, alone) in read_waves {
            let names = std::array::from_fn(|i| {
                let [term, axis] = [["c", "s"][i / 3], ["mx", "my", "mz"][i % 3]];
                format!("{name}/{label}/{axis}_{term}{harmonic}")
            });
            let free = keepers.wave(harmonic);
            refine(names, both, alone, &free, links, log);
        }
        let waves: Vec<String> = waves
            .iter()
            .map(|w| format!("{{ cosine = {:?}, sine = {:?} }}", &w[..3], &w[3..]))
            .collect();
        write!(
            toml,
            "\n[[phase.modulated.atoms]]\nsite = {label:?}\n\n[phase.modulated.atoms.moment]\n\
             form_factor = {form}\nmean = {:?}\nwaves = [{}]\n",
            mean.map(|p| p.item.value.get()),
            waves.join(", ")
        )
        .ok()?;
    }
    Some(Magnetic {
        toml,
        per_occ: vec![None; phase.atoms.len()],
        mates: vec![false; phase.atoms.len()],
        sizes: Vec::new(),
    })
}
