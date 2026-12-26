//! Multiples of cells near the given one, each with the cell that meets the peaks best.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use hrpd_engine::{Lattice, Phase};
use hrpd_index::form::{System, at};
use hrpd_index::{Line, Supercell, inverse, supercells};
use phasesmith_crystallography::UnitCell;

use crate::forms::solved;

/// What the free constants of the cell did.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Around {
    /// How many the symmetry leaves free within the limits.
    pub free: usize,
    /// Whether one of the best cell is at its limit.
    pub at_limit: bool,
}

/// Cells to begin from, for each free constant.
const STARTS: usize = 25;
/// So many of them are refined for each multiple.
const REFINED: usize = 3;
const PRIMES: [usize; 6] = [2, 3, 5, 7, 11, 13];

/// The free constants of a cell, each as a part of the way to its limit, from −1 to 1.
struct Room {
    lattice: Lattice,
    middle: Vec<f64>,
    widths: Vec<f64>,
    /// Those whose width is not 0.
    free: Vec<usize>,
}

impl Room {
    fn new(phase: &Phase, within: [f64; 6]) -> Result<Self, String> {
        let words = |error: hrpd_engine::EngineError| error.to_string();
        let [a, b, c, alpha, beta, gamma] = phase.cell();
        let cell = UnitCell {
            a_angstrom: a,
            b_angstrom: b,
            c_angstrom: c,
            alpha_deg: alpha,
            beta_deg: beta,
            gamma_deg: gamma,
        };
        let lattice = Lattice::new(phase.space_group().clone(), cell).map_err(words)?;
        let middle = lattice.values_from_cell(cell).map_err(words)?;
        let names = ["a_", "b_", "c_", "alpha_", "beta_", "gamma_"];
        let width = |own: &String| {
            let place = names.iter().position(|name| own.starts_with(name));
            place.map_or(0.0, |i| within[i])
        };
        let widths: Vec<f64> = lattice.parameter_names().iter().map(width).collect();
        let free: Vec<usize> = (0..widths.len()).filter(|&i| widths[i] > 0.0).collect();
        if free.is_empty() {
            return Err(format!(
                "{}: its symmetry leaves none of these constants of the cell free",
                phase.name
            ));
        }
        Ok(Self {
            lattice,
            middle,
            widths,
            free,
        })
    }

    fn cell(&self, at: &[f64]) -> Option<[f64; 6]> {
        let mut values = self.middle.clone();
        for (&i, part) in self.free.iter().zip(at) {
            values[i] += part * self.widths[i];
        }
        let own = self.lattice.to_cell(&values).ok()?;
        Some([
            own.a_angstrom,
            own.b_angstrom,
            own.c_angstrom,
            own.alpha_deg,
            own.beta_deg,
            own.gamma_deg,
        ])
    }

    /// The given cell, then places spread evenly over the room.
    fn start(&self, index: usize) -> Vec<f64> {
        let place = |prime: usize| {
            let (mut left, mut part, mut sum) = (index, 1.0, 0.0);
            while left > 0 {
                part /= prime as f64;
                sum += part * (left % prime) as f64;
                left /= prime;
            }
            2.0 * sum - 1.0
        };
        let all = PRIMES.iter().take(self.free.len());
        all.map(|prime| if index == 0 { 0.0 } else { place(*prime) })
            .collect()
    }
}

fn longer([a, b, c, alpha, beta, gamma]: [f64; 6], times: [i32; 3]) -> [f64; 6] {
    let [x, y, z] = times.map(f64::from);
    [a * x, b * y, c * z, alpha, beta, gamma]
}

/// How far off a line is, as a part of its Q, and the slopes of that by the free constants.
type Off = (f64, Vec<f64>);

/// A cell in its room, with what one multiple of it explains.
type Placed = (Vec<f64>, Supercell);

struct Refinement<'a> {
    room: &'a Room,
    lines: &'a [Line],
    spare: usize,
}

impl Refinement<'_> {
    fn judged(&self, place: &[f64], times: [i32; 3]) -> Option<Supercell> {
        let cell = longer(self.room.cell(place)?, times);
        let own = supercells(cell, self.lines, self.spare, [1; 3], &|_| (), &|| false);
        let own = own.ok()?.into_iter().next()?;
        Some(Supercell { times, ..own })
    }

    /// The step of least squares with the reflections that the lines have now.
    fn step(&self, place: &[f64], now: &Supercell) -> Option<Vec<f64>> {
        const SMALL: f64 = 1.0e-5;
        let form = |place: &[f64]| inverse(longer(self.room.cell(place)?, now.times));
        let middle = form(place)?;
        let count = place.len();
        let slopes = (0..count).map(|i| {
            let mut moved = place.to_vec();
            moved[i] += SMALL;
            let moved = form(&moved)?;
            Some(std::array::from_fn(|k| (moved[k] - middle[k]) / SMALL))
        });
        let slopes: Vec<[f64; 6]> = slopes.collect::<Option<_>>()?;
        let part = |(line, hkl): (&Line, _)| {
            let row = System::Triclinic.row(hkl);
            let slopes: Vec<f64> = slopes.iter().map(|own| at(&row, own) / line.q).collect();
            (at(&row, &middle) / line.q - 1.0, slopes)
        };
        let pairs = self.lines.iter().zip(now.lines.iter().map(|own| own.hkl));
        let mut parts: Vec<Off> = pairs.map(part).collect();
        parts.sort_by(|a, b| a.0.abs().total_cmp(&b.0.abs()));
        parts.truncate(self.lines.len().saturating_sub(self.spare).max(1));
        let sum = |of: &dyn Fn(&Off) -> f64| parts.iter().map(of).sum::<f64>();
        let sizes = (0..count).map(|i| sum(&|(_, own)| own[i] * own[i]).sqrt());
        let sizes: Vec<f64> = sizes.collect();
        if sizes.contains(&0.0) {
            return None;
        }
        let rows = (0..count).map(|i| {
            let product = |k: usize| sum(&|(_, own)| own[i] * own[k]) / (sizes[i] * sizes[k]);
            let mut row: Vec<f64> = (0..count).map(product).collect();
            row.push(-sum(&|(off, own)| own[i] * off) / sizes[i]);
            row
        });
        let steps = solved(rows.collect())?;
        Some(
            steps
                .iter()
                .zip(sizes)
                .map(|(own, size)| own / size)
                .collect(),
        )
    }

    fn refined(&self, mut place: Vec<f64>, times: [i32; 3]) -> Option<Placed> {
        let mut now = self.judged(&place, times)?;
        for _ in 0..20 {
            let Some(step) = self.step(&place, &now) else {
                break;
            };
            let moved = place.iter().zip(step).map(|(own, by)| own + by);
            let moved: Vec<f64> = moved.map(|own| own.clamp(-1.0, 1.0)).collect();
            let next = self.judged(&moved, times);
            let Some(next) = next.filter(|own| own.misfit < now.misfit * (1.0 - 1.0e-6)) else {
                break;
            };
            (place, now) = (moved, next);
        }
        Some((place, now))
    }
}

/// `one` for each number below `count`, in this order; what `stop` came before is left out.
fn shared<T: Send>(
    threads: usize,
    count: usize,
    stop: &(dyn Fn() -> bool + Sync),
    one: &(dyn Fn(usize) -> T + Sync),
) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let work = || {
        let mut made = Vec::new();
        while !stop() {
            let index = next.fetch_add(1, Ordering::Relaxed);
            if index >= count {
                break;
            }
            made.push((index, one(index)));
        }
        made
    };
    let mut all: Vec<(usize, T)> = thread::scope(|scope| {
        let threads: Vec<_> = (0..threads.max(1)).map(|_| scope.spawn(work)).collect();
        let made = threads.into_iter();
        made.flat_map(|own| own.join().expect("no thread panics"))
            .collect()
    });
    all.sort_by_key(|own| own.0);
    all.into_iter().map(|own| own.1).collect()
}

/// Every multiple up to `most` of a cell whose constants may be off by up to `within` (Å and
/// degrees), as far as the symmetry leaves them free; the best first.
pub(super) fn supercells_around(
    phase: &Phase,
    (lines, spare): (&[Line], usize),
    (most, within): ([i32; 3], [f64; 6]),
    threads: usize,
    told: &(dyn Fn(u64) + Sync),
    stop: &(dyn Fn() -> bool + Sync),
) -> Result<(Vec<Supercell>, Around), String> {
    let room = Room::new(phase, within)?;
    // What is wrong with the lines or the cell is wrong with every one near it.
    supercells(phase.cell(), lines, spare, [1; 3], &|_| (), &|| false)
        .map_err(|error| error.to_string())?;
    let own = Refinement {
        room: &room,
        lines,
        spare,
    };
    let begin = |index: usize| {
        let place = room.start(index);
        let found = room.cell(&place).and_then(|cell| {
            let found = supercells(cell, lines, spare, most, told, stop).ok()?;
            let each = found.into_iter().flat_map(|own| {
                let mut all = own.alike.clone();
                all.push(own.times);
                all.into_iter().map(move |times| Supercell {
                    times,
                    alike: Vec::new(),
                    cell: longer(cell, times),
                    ..own.clone()
                })
            });
            Some(each.collect::<Vec<_>>())
        });
        let found = found.unwrap_or_default().into_iter();
        found
            .map(|own| (place.clone(), own))
            .collect::<Vec<Placed>>()
    };
    let starts = shared(threads, 1 + STARTS * room.free.len(), stop, &begin);
    let mut trials: Vec<Placed> = starts.into_iter().flatten().collect();
    trials.sort_by(|(_, a), (_, b)| {
        let by_times = a.times.cmp(&b.times);
        by_times.then(a.misfit.total_cmp(&b.misfit))
    });
    let trials = trials.chunk_by(|(_, a), (_, b)| a.times == b.times);
    let trials: Vec<&[Placed]> = trials.map(|own| &own[..own.len().min(REFINED)]).collect();
    let best = |index: usize| {
        let made = trials[index].iter().map(|trial| match stop() {
            true => trial.clone(),
            false => (own.refined(trial.0.clone(), trial.1.times)).unwrap_or_else(|| trial.clone()),
        });
        made.min_by(|(_, a), (_, b)| a.misfit.total_cmp(&b.misfit))
    };
    let mut found: Vec<Placed> = Vec::new();
    for (place, one) in (shared(threads, trials.len(), &|| false, &best).into_iter()).flatten() {
        let same = found.iter_mut().find(|(_, other)| {
            other.possible == one.possible
                && (other.misfit - one.misfit).abs() < 1.0e-4 * one.misfit + 1.0e-9
        });
        match same {
            Some((_, other)) => other.alike.push(one.times),
            None => found.push((place, one)),
        }
    }
    found.sort_by(|(_, a), (_, b)| b.merit.total_cmp(&a.merit));
    let best = found.first();
    let around = Around {
        free: room.free.len(),
        at_limit: best.is_some_and(|(place, _)| place.iter().any(|x| x.abs() > 0.999)),
    };
    Ok((found.into_iter().map(|own| own.1).collect(), around))
}

#[cfg(test)]
mod tests {
    use super::*;

    const CIF: &str = "data_a\n_cell_length_a 5.6\n_cell_length_b 6.3\n_cell_length_c 7.4\n\
        _cell_angle_alpha 90\n_cell_angle_beta 97\n_cell_angle_gamma 90\n\
        _symmetry_space_group_name_H-M 'P 1 2/m 1'\nloop_\n_atom_site_label\n\
        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
        Mn1 Mn 0 0 0\n";

    /// The satellites of a cell at half and a third of its a* and c*.
    fn lines(cell: [f64; 6]) -> Vec<Line> {
        let form = inverse(longer(cell, [2, 1, 3])).unwrap();
        let mut lines = Vec::new();
        for h in -9..=9 {
            for k in 0..4 {
                for l in 0..=12 {
                    let q = at(&System::Triclinic.row([h, k, l]), &form);
                    if h % 2 != 0 && l % 3 == 1 && q < 0.13 {
                        let s = q.sqrt();
                        lines.push(Line {
                            place: s,
                            q,
                            slope: 2.0 * s,
                            tolerance: 2.0e-4,
                            weight: 1.0,
                        });
                    }
                }
            }
        }
        lines.sort_by(|a, b| a.q.total_cmp(&b.q));
        lines
    }

    #[test]
    fn a_cell_that_is_off_comes_right_with_its_multiple() {
        let phase = Phase::from_cif_text("a", CIF.into()).unwrap();
        let truth = [5.63, 6.27, 7.45, 90.0, 97.4, 90.0];
        let lines = lines(truth);
        assert!(lines.len() > 15, "{}", lines.len());
        let search = |within: [f64; 6]| {
            let asked = ([3, 2, 4], within);
            supercells_around(&phase, (&lines, 2), asked, 2, &|_| (), &|| false).unwrap()
        };
        let (found, around) = search([0.08, 0.08, 0.08, 0.0, 0.8, 0.0]);
        let best = &found[0];
        assert_eq!((around.free, around.at_limit), (4, false));
        assert_eq!((best.times, best.explained), ([2, 1, 3], lines.len()));
        let wanted = longer(truth, best.times);
        for (own, wanted) in best.cell.iter().zip(wanted) {
            assert!((own - wanted).abs() < 1.0e-6, "{:?} {wanted}", best.cell);
        }
        assert!(best.merit > 100.0 * found[1].merit);
        // As it was given, the cell does not explain them, and less room stops at its end.
        let own = supercells(phase.cell(), &lines, 2, [3, 2, 4], &|_| (), &|| false).unwrap();
        assert!(own[0].explained < lines.len() / 2);
        let (_, around) = search([0.0, 0.0, 0.01, 0.0, 0.0, 0.0]);
        assert_eq!((around.free, around.at_limit), (1, true));
        let none = Room::new(&phase, [0.0, 0.0, 0.0, 1.0, 0.0, 1.0])
            .err()
            .unwrap();
        assert!(none.contains("leaves none"), "{none}");
    }
}
