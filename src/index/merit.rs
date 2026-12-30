//! What a cell explains of the lines: indices, refined constants and figures of merit.

use serde::{Deserialize, Serialize};

use crate::index::form::{self, Hkl, Lattice, System, at, volume};
use crate::index::indexing::Method;
use crate::index::solve::{invert, times};

/// An observed line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line {
    /// In the unit of the pattern: an angle 2θ, a time of flight or an energy.
    pub place: f64,
    /// 1/d² in Å⁻².
    pub q: f64,
    /// dQ/d(place).
    pub slope: f64,
    /// How far the line may be from where a cell puts it, in the unit of the pattern.
    pub tolerance: f64,
    /// What its difference counts for in the rank of a cell: 1, and less for a merged line, whose
    /// place says little.
    pub weight: f64,
}

/// A line with the reflection that a cell gives it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Assigned {
    pub place: f64,
    pub q: f64,
    /// None if the cell does not explain the line.
    pub hkl: Option<Hkl>,
    /// Observed less calculated place, with the zero shift taken off.
    pub difference: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Cell {
    pub system: System,
    pub lattice: Lattice,
    /// a, b, c in Å, then α, β, γ in degrees.
    pub cell: [f64; 6],
    pub cell_esd: [f64; 6],
    pub volume: f64,
    /// What to take off the places of the pattern.
    pub zero: f64,
    pub zero_esd: f64,
    /// By which cells are ranked: how much less likely it is that a cell agrees so well by chance
    /// than that it does not, as a natural logarithm. A chance cell has a few units at most, with
    /// any number of lines left over.
    pub rank: f64,
    /// M(N) of de Wolff, over the lines that are explained.
    pub m: f64,
    /// F(N) of Smith and Snyder, over the lines that are explained.
    pub f: f64,
    /// The mean |ΔQ| and |Δplace| that these two figures are made of.
    pub mean_dq: f64,
    pub mean_difference: f64,
    /// Different places that the cell allows up to the last line.
    pub possible: usize,
    pub explained: usize,
    /// The methods that found it; none for a cell that was given.
    pub methods: Vec<Method>,
    pub lines: Vec<Assigned>,
}

impl Cell {
    /// The same cell in the same setting, but for the last digits.
    pub(crate) fn is_near(&self, other: &Self) -> bool {
        let mut pairs = self.cell.iter().zip(&other.cell);
        self.system == other.system && pairs.all(|(a, b)| (a / b - 1.0).abs() < 1.0e-3)
    }

    pub fn form(&self) -> Option<[f64; 6]> {
        form::inverse(self.cell)
    }

    pub fn primitive_volume(&self) -> f64 {
        self.volume / self.lattice.points()
    }

    /// Whether it holds the other one twice or more, by the first places of the smaller cell.
    pub(crate) fn is_multiple_of(&self, small: &Self) -> bool {
        const SHARE: f64 = 5.0e-3;
        let times = self.primitive_volume() / small.primitive_volume();
        if times < 1.5 || (times / times.round() - 1.0).abs() > 2.0 * SHARE {
            return false;
        }
        let places = |cell: &Self, most: f64| {
            possible(
                cell.system,
                cell.lattice,
                &cell.form()?,
                most * (1.0 + SHARE),
            )
        };
        let last = small.lines.iter().map(|line| line.q).fold(0.0, f64::max);
        let Some(mut first) = places(small, last) else {
            return false;
        };
        first.truncate(10);
        let most = first.last().map_or(0.0, |place| place.0);
        places(self, most).is_some_and(|all| {
            let has = |q: f64| nearest(&all, q).is_some_and(|p| (p.0 / q - 1.0).abs() < SHARE);
            first.iter().all(|place| has(place.0))
        })
    }
}

/// Which of the lines a cell has a place for within their tolerance; None for no cell.
#[must_use]
pub fn explained(
    (system, lattice): (System, Lattice),
    cell: [f64; 6],
    zero: f64,
    lines: &[Line],
) -> Option<Vec<bool>> {
    let reached = |line: &Line| line.q + line.slope.abs() * (line.tolerance + zero.abs());
    let most = lines.iter().map(reached).fold(0.0, f64::max);
    let places = possible(system, lattice, &form::inverse(cell)?, most)?;
    let has = |line: &Line| {
        let q = line.q - line.slope * zero;
        nearest(&places, q).is_some_and(|p| (p.0 - q).abs() <= line.slope.abs() * line.tolerance)
    };
    Some(lines.iter().map(has).collect())
}

/// Smallest difference counted in M(N) and F(N), over the tolerance.
const FLOOR: f64 = 0.01;
/// Smallest difference counted in the rank: a chance agreement much better than the places are
/// known says nothing for a cell.
const KNOWN: f64 = 0.1;
/// A centring is taken from here on: −ln of the chance that all lines seen fall on its places,
/// times the share of its places that are seen. Heavy atoms near the points of a smaller lattice
/// make its lines the strongest: where most of the other places are not seen either, those that a
/// centring forbids say nothing.
const CENTRED: f64 = 3.0;
/// No crystal has a shorter edge, in Å.
pub(crate) const SHORTEST: f64 = 2.0;

/// Every kind of reflection by rising Q, as far as `most`.
pub(crate) fn kinds(
    system: System,
    lattice: Lattice,
    full: &[f64; 6],
    most: f64,
) -> Option<Vec<(f64, Hkl)>> {
    let mut all = system.within(full, most)?;
    all.retain(|(_, hkl)| lattice.allows(*hkl));
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    Some(all)
}

pub(crate) fn coincide(a: f64, b: f64) -> bool {
    (b - a).abs() < 1.0e-9 * a
}

/// Places by rising Q, each with the reflection that names it.
fn possible(
    system: System,
    lattice: Lattice,
    full: &[f64; 6],
    most: f64,
) -> Option<Vec<(f64, Hkl)>> {
    let mut all = kinds(system, lattice, full, most)?;
    all.dedup_by(|b, a| coincide(a.0, b.0));
    Some(all)
}

struct Fit {
    own: [f64; 6],
    zero: f64,
    /// Of the constants, then of the zero shift, without the scale of the scatter.
    covariance: Vec<f64>,
    chi2: f64,
    free: usize,
}

/// The nearest reflection of every line.
fn nearest(all: &[(f64, Hkl)], q: f64) -> Option<(f64, Hkl)> {
    let after = all.partition_point(|r| r.0 < q);
    let near = all[after.saturating_sub(1)..(after + 1).min(all.len())].iter();
    near.min_by(|a, b| (a.0 - q).abs().total_cmp(&(b.0 - q).abs()))
        .copied()
}

/// The reflection nearest to every line, whose places come by rising Q, of those no further than
/// `wide` tolerances.
fn assigned(
    all: impl Iterator<Item = (f64, Hkl)>,
    lines: &[Line],
    zero: f64,
    wide: f64,
) -> Vec<Option<Hkl>> {
    let mut near: Vec<(f64, f64, Option<Hkl>)> = (lines.iter())
        .map(|line| {
            let wide = wide * (line.slope * line.tolerance).abs();
            (line.q - line.slope * zero, wide, None)
        })
        .collect();
    let widest = near.iter().map(|line| line.1).fold(0.0, f64::max);
    for (q, hkl) in all {
        let from = near.partition_point(|line| line.0 < q - widest);
        for (place, left, own) in &mut near[from..] {
            if *place > q + widest {
                break;
            }
            let distance = (q - *place).abs();
            // The first of those that fall together.
            if distance < *left - 1.0e-9 * q || own.is_none() && distance <= *left {
                (*left, *own) = (distance, Some(hkl));
            }
        }
    }
    near.into_iter().map(|(.., hkl)| hkl).collect()
}

fn refine(system: System, lines: &[Line], hkls: &[Option<Hkl>], with_zero: bool) -> Option<Fit> {
    let size = system.size();
    let n = size + usize::from(with_zero);
    let used = lines
        .iter()
        .zip(hkls)
        .filter_map(|(l, h)| h.map(|h| (l, h)));
    let (mut matrix, mut right) = (vec![0.0; n * n], vec![0.0; n]);
    let rows: Vec<([f64; 7], f64)> = used
        .map(|(line, hkl)| {
            let weight = (line.slope * line.tolerance).abs().recip();
            let mut row = [0.0; 7];
            row[..6].copy_from_slice(&system.row(hkl));
            if with_zero {
                row[size] = line.slope;
            }
            (row.map(|v| v * weight), line.q * weight)
        })
        .collect();
    for (row, value) in &rows {
        for i in 0..n {
            right[i] += row[i] * value;
            for j in 0..n {
                matrix[i * n + j] += row[i] * row[j];
            }
        }
    }
    let covariance = invert(&matrix, n)?;
    let solved = times(&covariance, &right);
    let chi2 = rows.iter().map(|(row, value)| {
        let sum: f64 = row.iter().zip(&solved).map(|(r, s)| r * s).sum();
        (value - sum).powi(2)
    });
    let chi2 = chi2.sum();
    let mut own = [0.0; 6];
    own[..size].copy_from_slice(&solved[..size]);
    Some(Fit {
        own,
        zero: if with_zero { solved[size] } else { 0.0 },
        covariance,
        chi2,
        free: rows.len().saturating_sub(n),
    })
}

/// The reflections that a cell gives to lines beyond those it was found from, with its constants
/// refined to them step by step: over many lines the error of a constant from the first few grows
/// beyond the distance of two reflections. The cell, the zero shift and what each line is; None
/// where a cell cannot be refined.
#[must_use]
pub(crate) fn follow(
    (system, lattice): (System, Lattice),
    cell: [f64; 6],
    zero: f64,
    lines: &[Line],
) -> Option<([f64; 6], f64, Vec<Option<Hkl>>)> {
    let mut rising: Vec<(usize, Line)> = lines.iter().copied().enumerate().collect();
    rising.sort_by(|a, b| a.1.q.total_cmp(&b.1.q));
    let lines: Vec<Line> = rising.iter().map(|(_, line)| *line).collect();
    let (mut own, mut zero) = (system.own(&form::inverse(cell)?), zero);
    let assign = |own: &[f64; 6], zero: f64, count: usize| {
        let last = lines[..count].last()?;
        let most = last.q - last.slope * zero + 3.0 * (last.slope * last.tolerance).abs();
        let all = possible(system, lattice, &system.full(own), most)?;
        let hkls = lines[..count].iter().map(|line| {
            let q = line.q - line.slope * zero;
            let (found, hkl) = nearest(&all, q)?;
            ((q - found).abs() <= (line.slope * line.tolerance).abs()).then_some(hkl)
        });
        Some(hkls.collect::<Vec<Option<Hkl>>>())
    };
    let mut count = lines.len().min(20);
    loop {
        for _ in 0..3 {
            let hkls = assign(&own, zero, count)?;
            if hkls.iter().flatten().count() > system.size() + 2 {
                let new = refine(system, &lines[..count], &hkls, true)?;
                (own, zero) = (new.own, new.zero);
            }
        }
        if count == lines.len() {
            break;
        }
        count = (count + count.div_ceil(4)).min(lines.len());
    }
    let mut named = vec![None; lines.len()];
    for ((place, _), hkl) in rising.iter().zip(assign(&own, zero, count)?) {
        named[*place] = hkl.map(|hkl| system.named(hkl));
    }
    Some((form::cell(system.full(&own))?, zero, named))
}

/// A cell that is known roughly, refined on more and more of the lines: what is wrong with its
/// constants matters least for the first ones.
pub(crate) fn gathered(
    system: System,
    own: &[f64; 6],
    lines: &[Line],
    with_zero: bool,
) -> Option<([f64; 6], f64)> {
    let (mut own, mut zero) = (*own, 0.0);
    for count in system.size() + 2..=lines.len() {
        let lines = &lines[..count];
        let last = lines.last()?;
        let most = last.q - last.slope * zero + 3.0 * (last.slope * last.tolerance).abs();
        let all = possible(system, Lattice::P, &system.full(&own), most)?;
        let hkls = assigned(all.into_iter(), lines, zero, 3.0);
        let explained = hkls.iter().flatten().count();
        if explained < system.size() + 2 {
            continue;
        }
        let zeroed = with_zero && explained > system.size() + 3;
        if let Some(fit) = refine(system, lines, &hkls, zeroed) {
            (own, zero) = (fit.own, fit.zero);
        }
    }
    Some((own, zero))
}

/// How a cell is made of a guess.
#[derive(Clone, Copy, Debug)]
pub struct Rules {
    /// Lines that may be left over.
    pub spare: usize,
    /// Largest zero shift; 0 for none.
    pub zero: f64,
    pub least: f64,
}

/// What the indices become in the cells of a half or a third of the volume and less, where they
/// stay whole. The first three numbers of a line belong to h, k and l, the last divides their sum.
fn smaller(system: System) -> Vec<[[i32; 4]; 3]> {
    const H: [i32; 4] = [1, 0, 0, 1];
    const K: [i32; 4] = [0, 1, 0, 1];
    const L: [i32; 4] = [0, 0, 1, 1];
    let over = |line: [i32; 4], p: i32| [line[0], line[1], line[2], p];
    let mut all = Vec::new();
    for p in [2, 3] {
        let least = 1 - p / 2;
        match system {
            System::Cubic => all.push([over(H, p), over(K, p), over(L, p)]),
            System::Hexagonal | System::Trigonal | System::Tetragonal => {
                all.push([over(H, p), over(K, p), L]);
                all.push([H, K, over(L, p)]);
            }
            System::Orthorhombic => {
                all.extend([[over(H, p), K, L], [H, over(K, p), L], [H, K, over(L, p)]]);
            }
            System::Monoclinic => {
                all.extend([[H, over(K, p), L], [H, K, over(L, p)]]);
                all.extend((least..=1).map(|l| [[1, 0, l, p], K, L]));
            }
            System::Triclinic => {
                all.push([H, K, over(L, p)]);
                all.extend((least..=1).map(|l| [H, [0, 1, l, p], L]));
                for k in least..=1 {
                    all.extend((least..=1).map(|l| [[1, k, l, p], K, L]));
                }
            }
        }
    }
    match system {
        System::Tetragonal => all.push([[1, 1, 0, 2], [1, -1, 0, 2], L]),
        System::Hexagonal => all.push([[2, 1, 0, 3], [-1, 1, 0, 3], L]),
        _ => {}
    }
    all
}

/// Assigns, refines and judges the cell that `own` and `zero` are near to, or the better one of
/// those that share its reflections and are smaller. `near` are the reflections that may explain a
/// line, if the search knows them: most cells of chance fail with these already.
pub fn polish(
    system: System,
    own: &[f64; 6],
    zero: f64,
    lines: &[Line],
    rules: &Rules,
    (wide, near): (f64, Option<&[Hkl]>),
) -> Option<Cell> {
    let mut best = judge(system, own, zero, lines, rules, (wide, near))?;
    let need = (lines.len() - rules.spare).max(system.size() + 1);
    let changes = smaller(system);
    let change = |hkls: &[Option<Hkl>]| -> Vec<Vec<Option<Hkl>>> {
        let new = |change| {
            hkls.iter()
                .map(move |hkl| hkl.and_then(|own| renamed(own, change)))
        };
        let all = changes.iter().map(|change| new(change).collect::<Vec<_>>());
        all.filter(|hkls| hkls.iter().flatten().count() >= need)
            .collect()
    };
    loop {
        let hkls: Vec<Option<Hkl>> = best.lines.iter().map(|line| line.hkl).collect();
        let mut all = change(&hkls);
        // With half an edge a centred cell may become a primitive one of the same size.
        if best.lattice != Lattice::P {
            let more: Vec<_> = all.iter().flat_map(|hkls| change(hkls)).collect();
            all.extend(more);
        }
        let cells = all.iter().filter_map(|hkls| {
            let fit = refine(system, lines, hkls, rules.zero > 0.0)?;
            let zero = fit.zero.clamp(-rules.zero, rules.zero);
            judge(system, &fit.own, zero, lines, rules, (1.0, None))
        });
        let next = cells.max_by(|a, b| a.rank.total_cmp(&b.rank));
        match next.filter(|cell| cell.rank > best.rank) {
            Some(better) => best = better,
            None => return Some(best),
        }
    }
}

/// None if an index would not be whole.
fn renamed(hkl: Hkl, change: &[[i32; 4]; 3]) -> Option<Hkl> {
    let mut new = [0; 3];
    for (new, line) in new.iter_mut().zip(change) {
        let sum: i32 = (0..3).map(|i| line[i] * hkl[i]).sum();
        *new = (sum % line[3] == 0).then_some(sum / line[3])?;
    }
    Some(new)
}

/// How improbable it is that so many of the lines agree so well by chance, as −ln of a bound of the
/// probability. `agreed` has 1/d², the difference in it and the weight of the lines that are
/// explained, by rising Q; `left` the weights of the others; `base` the 1/d² of the last line that
/// a cell is solved from; `places` how many the cell has as far as `end`.
///
/// Among places as dense as those of the cell a chance difference has the probability p, and
/// −Σ ln p over n lines follows a gamma distribution, whose tail is bounded after Chernoff. Paid
/// for are the choice of the lines left over, and for every constant the number of reflections that
/// a line it is solved from may be taken for.
fn evidence(
    system: System,
    agreed: &[(f64, f64, f64)],
    left: &[f64],
    base: f64,
    (places, end): (f64, f64),
) -> f64 {
    let density = 1.5 * places / end.powf(1.5);
    let explained = agreed.len();
    let (mut sum, mut weights) = (0.0, 0.0);
    for (q, difference, weight) in agreed {
        let near = 2.0 * difference * density * q.max(0.0).sqrt();
        sum -= weight * (-(-near).exp_m1()).ln();
        weights += weight;
    }
    let free = explained.saturating_sub(system.size() + 1) as f64;
    let mean = sum / weights;
    let agreement = if mean > 1.0 {
        free * weights / explained as f64 * (mean - 1.0 - mean.ln())
    } else {
        0.0
    };
    let choice: f64 = (1..)
        .zip(left)
        .map(|(i, weight)| weight * ((explained + i) as f64 / i as f64).ln())
        .sum();
    let taken = (places * (base / end).min(1.0).powf(1.5)).max(1.0);
    agreement - choice - system.size() as f64 * taken.ln()
}

fn judge(
    system: System,
    own: &[f64; 6],
    zero: f64,
    lines: &[Line],
    rules: &Rules,
    (wide, near): (f64, Option<&[Hkl]>),
) -> Option<Cell> {
    let last = lines.last()?;
    let first = if system == System::Trigonal {
        Lattice::R
    } else {
        Lattice::P
    };
    let (mut own, mut zero) = (*own, zero);
    let most = |zero: f64| last.q - last.slope * zero + 3.0 * (last.slope * last.tolerance).abs();
    let assign = |lattice: Lattice, own: &[f64; 6], zero: f64, wide: f64, near: Option<&[Hkl]>| {
        let allowed = |hkl: &Hkl| lattice.allows(*hkl);
        Some(match near {
            Some(near) => {
                let place = |hkl: &Hkl| (at(&system.row(*hkl), own), *hkl);
                let near = near.iter().filter(|hkl| allowed(hkl)).map(place);
                assigned(near, lines, zero, wide)
            }
            None => {
                let all = system.within(&system.full(own), most(zero))?.into_iter();
                assigned(all.filter(|(_, hkl)| allowed(hkl)), lines, zero, wide)
            }
        })
    };
    let count = |hkls: &[Option<Hkl>]| hkls.iter().flatten().count();
    let need = lines.len() - rules.spare;
    let settle = |lattice: Lattice, own: &mut [f64; 6], zero: &mut f64, near: Option<&[Hkl]>| {
        let mut before = Vec::new();
        let mut fit = None;
        for round in 0..8 {
            let wide = [wide, 0.5 * (wide + 1.0)]
                .get(round)
                .copied()
                .unwrap_or(1.0);
            let hkls = assign(lattice, own, *zero, wide.max(1.0), near)?;
            if count(&hkls) < need.max(system.size() + 1) {
                return None;
            }
            if hkls == before {
                break;
            }
            let free = rules.zero > 0.0;
            let mut new = refine(system, lines, &hkls, free)?;
            if new.zero.abs() > 1.1 * rules.zero {
                // Taken as it is allowed at most, and the cell refined to it.
                let limit = rules.zero.copysign(new.zero);
                let moved: Vec<Line> = lines
                    .iter()
                    .map(|l| Line {
                        q: l.q - l.slope * limit,
                        ..*l
                    })
                    .collect();
                new = refine(system, &moved, &hkls, false)?;
                new.zero = limit;
            }
            (*own, *zero) = (new.own, new.zero);
            fit = Some(new);
            before = hkls;
        }
        fit.map(|fit| (fit, before))
    };
    let (mut fit, before) = settle(first, &mut own, &mut zero, near)?;
    let all = kinds(system, first, &system.full(&own), most(zero))?;
    let places = |lattice: Lattice, zero: f64, mut all: Vec<(f64, Hkl)>| {
        all.retain(|(_, hkl)| lattice.allows(*hkl));
        all.dedup_by(|b, a| coincide(a.0, b.0));
        let hkls = assigned(all.iter().copied(), lines, zero, 1.0);
        (all, hkls)
    };
    let (own_places, mut hkls) = places(first, zero, all.clone());
    let explained = count(&hkls);
    if explained < need {
        return None;
    }
    // The centring whose absences chance explains least.
    let mut chosen = (first, own_places);
    let (total, mut least) = (chosen.1.len() as f64, CENTRED);
    for &lattice in system.lattices().iter().filter(|other| **other != first) {
        let (all, found) = places(lattice, zero, all.clone());
        let kept = count(&found);
        let lost: f64 = (lines.iter().zip(hkls.iter().zip(&found)))
            .filter(|(_, (hkl, found))| hkl.is_some() && found.is_none())
            .map(|(line, _)| line.weight)
            .sum();
        let absent = kept as f64 * (total / all.len() as f64).ln();
        let absent = absent - lost * (lines.len() as f64).ln();
        let absent = absent * (kept as f64 / all.len() as f64).min(1.0);
        if kept >= need && absent > least {
            (chosen, hkls) = ((lattice, all), found);
            least = absent;
        }
    }
    let (lattice, _) = chosen;
    if hkls != before
        && let Some((new, _)) = settle(lattice, &mut own, &mut zero, None)
    {
        fit = new;
        let all = kinds(system, lattice, &system.full(&own), most(zero))?;
        (chosen.1, hkls) = places(lattice, zero, all);
    }
    let explained = count(&hkls);
    let full = system.full(&own);
    let cell = form::cell(full)?;
    if explained < need || cell[..3].iter().any(|edge| *edge < SHORTEST) {
        return None;
    }
    let mut sums = [0.0; 2];
    let (mut agreed, mut left) = (Vec::new(), Vec::new());
    let assigned: Vec<Assigned> = lines
        .iter()
        .zip(&hkls)
        .map(|(line, hkl)| {
            let q = line.q - line.slope * zero;
            let difference = hkl.map(|hkl| q - at(&system.row(hkl), &own));
            if let Some(d) = difference {
                sums[0] += d.abs().max(FLOOR * (line.slope * line.tolerance).abs());
                sums[1] += (d / line.slope).abs().max(FLOOR * line.tolerance);
                let known = d.abs().max(KNOWN * (line.slope * line.tolerance).abs());
                agreed.push((q, known, line.weight));
            } else {
                left.push(line.weight);
            }
            Assigned {
                place: line.place,
                q,
                hkl: hkl.map(|hkl| system.named(hkl)),
                difference: difference.map(|d| d / line.slope),
            }
        })
        .collect();
    let [mean_dq, mean_difference] = [sums[0], sums[1]].map(|s| s / explained as f64);
    let end = assigned.iter().rev().find(|a| a.hkl.is_some())?.q;
    let places = chosen
        .1
        .iter()
        .filter(|r| r.0 <= end * (1.0 + 1.0e-9))
        .count();
    let places = places.max(explained);
    let m = end / (2.0 * mean_dq * places as f64);
    if m.is_nan() || m < rules.least {
        return None;
    }
    let base = assigned[(system.size() + 1).min(lines.len() - 1)].q;
    let rank = evidence(system, &agreed, &left, base, (places as f64, end));
    let scale = (fit.chi2 / fit.free.max(1) as f64).max(FLOOR * FLOOR);
    let size = system.size();
    let n = size + usize::from(rules.zero > 0.0 && fit.covariance.len() > size * size);
    let variance = |by: &[f64]| {
        let mut sum = 0.0;
        for i in 0..size {
            for j in 0..size {
                sum += by[i] * by[j] * fit.covariance[i * n + j];
            }
        }
        (sum * scale).sqrt()
    };
    let mut by = vec![vec![0.0; size]; 6];
    for i in 0..size {
        let step = 1.0e-6 * own[0].abs().max(own[i].abs());
        let ends = [step, -step].map(|step| {
            let mut own = own;
            own[i] += step;
            form::cell(system.full(&own))
        });
        if let [Some(up), Some(down)] = ends {
            for (k, by) in by.iter_mut().enumerate() {
                by[i] = (up[k] - down[k]) / (2.0 * step);
            }
        }
    }
    let mut cell_esd = [0.0; 6];
    for (esd, by) in cell_esd.iter_mut().zip(&by) {
        let found = variance(by);
        *esd = if found > 1.0e-12 { found } else { 0.0 };
    }
    let zero_esd = if n > size {
        (fit.covariance[n * n - 1] * scale).sqrt()
    } else {
        0.0
    };
    Some(Cell {
        system,
        lattice,
        cell,
        cell_esd,
        volume: volume(full),
        zero,
        zero_esd,
        rank,
        m,
        f: explained as f64 / (mean_difference * places as f64),
        mean_dq,
        mean_difference,
        possible: places,
        explained,
        methods: Vec::new(),
        lines: assigned,
    })
}
