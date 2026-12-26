//! Magnetic domains, `MAGDOM` and `MAGDOMT`: by runs of the program a rotation acts on the Fourier
//! components of the atoms as written, before the operators, and with `twin` on the whole
//! arrangement after them. `MAGDOMT` moves the atoms as written too, before the operators, but
//! with basis functions it only turns these. The second share of a line is of the conjugate
//! components, with the same `MagPh`.

use num_complex::Complex64;

use super::links::{Links, Unit};
use super::magnetic::{Move, Rotation, Vector, is_nuclear, matrix, position};
use super::{Log, Member, Setting, list};
use crate::model::{Coded, MomentSymmetry, Param, Phase};
use crate::text::{At, Number};

const SAME: Rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

pub struct Domain {
    rotation: Rotation,
    /// As a whole, after the operators of the phase.
    pub turns_atoms: bool,
    pub conjugate: bool,
    /// Of an operator that takes the atoms as written to other places, before those of the phase.
    pub moves_by: Option<[f64; 3]>,
    share: Param,
}

fn cofactor(r: &Rotation, i: usize, j: usize) -> i32 {
    let ([a, b], [c, d]) = ([(i + 1) % 3, (i + 2) % 3], [(j + 1) % 3, (j + 2) % 3]);
    r[a][c] * r[b][d] - r[a][d] * r[b][c]
}

fn determinant(r: &Rotation) -> i32 {
    (0..3).map(|j| r[0][j] * cofactor(r, 0, j)).sum()
}

impl Domain {
    fn is_first(&self) -> bool {
        self.rotation == SAME && !self.conjugate && self.moves_by.is_none()
    }

    /// Where it takes a place.
    pub fn moved(&self, x: [f64; 3]) -> [f64; 3] {
        let by = self.moves_by.unwrap_or_default();
        std::array::from_fn(|i| {
            let row = self.rotation[i].iter().zip(x);
            row.map(|(r, x)| f64::from(*r) * x).sum::<f64>() + by[i]
        })
    }

    /// The vector that the rotation, of determinant 1 or -1, takes to this one.
    pub fn turned_back(&self, vector: Vector) -> Vector {
        let r = &self.rotation;
        std::array::from_fn(|i| {
            let row = [0, 1, 2].map(|j| f64::from(cofactor(r, j, i) * determinant(r)));
            row.iter().zip(vector).map(|(r, v)| v * r).sum()
        })
    }

    /// Whether the moments of each atom have to be written for it.
    pub fn has_amplitudes(&self) -> bool {
        !self.turns_atoms || self.conjugate || self.moves_by.is_some()
    }

    fn of(&self, vector: Vector) -> Vector {
        let vector = match self.conjugate {
            true => vector.map(|v| v.conj()),
            false => vector,
        };
        if self.turns_atoms && self.moves_by.is_none() {
            return vector;
        }
        let row = |i: usize| -> Complex64 {
            let own = self.rotation[i].iter().zip(&vector);
            own.map(|(r, v)| v * f64::from(*r)).sum()
        };
        [row(0), row(1), row(2)]
    }

    /// The parts and the weights in this domain, of weights turned by `turn` as a whole.
    pub fn apply(
        &self,
        moves: &[Move],
        weights: &[Complex64],
        turn: Complex64,
        functions: Option<&[i32]>,
    ) -> (Vec<Move>, Vec<Complex64>) {
        let mut moves = moves.to_vec();
        if let Some(imaginary) = functions {
            for own in moves.iter_mut().flat_map(|m| &mut m.parts) {
                for (function, of_i) in own.iter_mut().zip(imaginary) {
                    // The i of an imaginary coefficient stands in the function; it stays.
                    let sign = if self.conjugate && *of_i == 1 {
                        -1.0
                    } else {
                        1.0
                    };
                    *function = self.of(*function).map(|v| v * sign);
                }
            }
            return (moves, weights.to_vec());
        }
        let given: Vector = std::array::from_fn(|i| weights[i] / turn);
        let weights = self.of(given).map(|v| v * turn);
        (moves, weights.to_vec())
    }
}

pub fn is_domain(command: &str) -> bool {
    let word = command.split_whitespace().next().unwrap_or_default();
    ["MAGDOM", "MAGDOMT"].contains(&word.to_uppercase().as_str())
}

/// The domains of one line, and whether it says `twin`.
fn read(command: &At<String>) -> Option<(Vec<Domain>, bool)> {
    let (operator, shares) = command.item.split_once(':')?;
    let (word, operator) = operator.trim().split_once(char::is_whitespace)?;
    let mut moves_by = None;
    let (rotation, phase) = if word.eq_ignore_ascii_case("MAGDOMT") {
        let (rotation, by) = position(operator)?;
        if determinant(&rotation).abs() != 1 {
            return None;
        }
        let is_same = rotation == SAME && by.iter().all(|x| x.fract() == 0.0);
        moves_by = (!is_same).then_some(by);
        (rotation, 0.0)
    } else {
        let phase = operator.rsplit(',').next()?.trim().parse::<f64>().ok()?;
        let (operator, _) = operator.rsplit_once(',')?;
        let columns = matrix(operator)?;
        let whole = |i: usize, j: usize| columns[j][i].re.round() as i32;
        let rotation = std::array::from_fn(|i| std::array::from_fn(|j| whole(i, j)));
        (rotation, phase)
    };
    let mut words: Vec<&str> = shares.split_whitespace().collect();
    let is_twin = words.last().is_some_and(|w| w.eq_ignore_ascii_case("twin"));
    if is_twin {
        words.pop();
    }
    let given: Vec<Number> = (words.iter())
        .map(|word| Number::parse(word))
        .collect::<Option<_>>()?;
    let count = if phase > 0.001 { 2 } else { 1 };
    if given.len() < 2 * count {
        return None;
    }
    let domain = |i: usize| Domain {
        rotation,
        turns_atoms: false,
        conjugate: i == 1,
        moves_by,
        share: At {
            line: command.line,
            item: Coded {
                value: given[i],
                code: given[count + i],
            },
        },
    };
    Some(((0..count).map(domain).collect(), is_twin))
}

/// The domains of a phase, the first of the project in front; none without any.
pub fn domains(
    setting: &Setting,
    member: &Member,
    phase: &Phase,
    links: &mut Links,
    log: &mut Log,
) -> Option<Vec<Domain>> {
    const ITEM: &str = "MAGDOM";
    let mut own = Vec::new();
    let mut is_twin = false;
    let commands = phase.commands.iter().filter(|c| is_domain(&c.item));
    for command in commands {
        let Some((read, twin)) = read(command) else {
            let reason = format!("{:?} cannot be read", command.item);
            log.fatal(command.line, ITEM, reason);
            return None;
        };
        own.extend(read);
        is_twin |= twin;
    }
    let Some(last) = own.last() else {
        return Some(own);
    };
    let last = last.share;
    if !setting.pattern.is_list {
        let text = "the shares of the domains change nothing in the pattern of a powder; the \
                    moments are those of the phase as written";
        log.note(last.line, ITEM, text);
        return Some(Vec::new());
    }
    if list::has_ratios(setting) {
        let text = "FullProf's flipping ratios do not depend on the shares of the domains, which are \
                    left out; `magnetic_domains` of the phase makes them count";
        log.note(last.line, ITEM, text);
        return Some(Vec::new());
    }
    if phase
        .symmetry
        .as_ref()
        .is_some_and(|s| s.header.item[1] == 2)
    {
        let reason = "domains beside a centre of symmetry; write its operators";
        log.fatal(last.line, ITEM, reason);
        return None;
    }
    for domain in &mut own {
        domain.turns_atoms |= is_twin;
        if functions(phase).is_some() {
            domain.moves_by = None;
        }
    }
    if is_twin && own.iter().any(|domain| domain.moves_by.is_some()) {
        let reason =
            "MAGDOMT beside `twin`; write MAGDOM with `twin` for crystals turned as a whole";
        log.fatal(last.line, ITEM, reason);
        return None;
    }
    if is_nuclear(phase) && own.iter().any(|domain| domain.moves_by.is_some()) {
        let reason = "MAGDOMT in a phase with nuclei, whose places in the domain are not known";
        log.fatal(last.line, ITEM, reason);
        return None;
    }
    if is_twin && own.iter().any(|domain| domain.conjugate) {
        let text = "two shares on a line with `twin` stop the program; they are converted as turned \
                    crystals with the opposite component";
        log.note(last.line, ITEM, text);
    }
    let first = own.iter().position(Domain::is_first);
    if first.is_none() && own.iter().any(|domain| domain.turns_atoms) {
        let reason = "turned crystals without one as written, of u,v,w";
        log.fatal(last.line, ITEM, reason);
        return None;
    }
    let value = |param: Param| param.item.value.get();
    let sum: f64 = own.iter().map(|domain| value(domain.share)).sum();
    if (sum - 1.0).abs() > 1.0e-3 || own.iter().any(|domain| value(domain.share) < 0.0) {
        let reason = format!("shares above zero with the sum 1 are needed, not {sum}");
        log.fatal(last.line, ITEM, reason);
        return None;
    }
    if links.can_move(last) {
        let text = "the program passes over the codeword of the last share, which follows from \
                    the others";
        log.note(last.line, ITEM, text);
    }
    if let Some(last) = own.last_mut() {
        last.share.item.code = Number::default();
    }
    let first = first.unwrap_or(0);
    let is_first_last = first + 1 == own.len();
    let first = own.remove(first);
    let shares: Vec<Param> = (own.iter().map(|domain| domain.share))
        .chain([first.share])
        .collect();
    let name = |i: usize| format!("{}/domain{}", member.name, i + 2);
    for (i, domain) in own.iter().enumerate() {
        links.set(name(i), value(domain.share));
        links.refine(name(i), domain.share, Unit::scale(1.0), log);
    }
    if !is_first_last && let Some(place) = own.len().checked_sub(1) {
        for share in shares {
            let unit = Unit::meeting(-1.0, value(share), value(last));
            links.refine(name(place), share, unit, log);
        }
    }
    own.insert(0, first);
    Some(own)
}

/// `magnetic_domains` of the phase.
pub fn entry(domains: &[Domain]) -> Option<String> {
    let rest = domains.get(1..).filter(|rest| !rest.is_empty())?;
    let mut count = 0;
    let entries = rest.iter().map(|domain| {
        let mut keys = Vec::new();
        if domain.turns_atoms {
            keys.push(format!(
                "rotation = {:?}, turns_atoms = true",
                domain.rotation
            ));
        }
        if domain.has_amplitudes() {
            count += 1;
            keys.push(format!("amplitudes = {count}"));
        }
        format!("{{ {} }}", keys.join(", "))
    });
    let entries: Vec<String> = entries.collect();
    Some(format!("magnetic_domains = [{}]\n", entries.join(", ")))
}

/// With basis functions: for each, 1 where its coefficient is imaginary.
pub fn functions(phase: &Phase) -> Option<&[i32]> {
    let symmetry = phase.symmetry.as_ref()?;
    match symmetry.moments.as_ref()? {
        MomentSymmetry::Basis { imaginary, .. } => Some(&imaginary.item),
        MomentSymmetry::Matrices { .. } => None,
    }
}
