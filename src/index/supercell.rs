//! The multiple of a known cell that explains the lines this cell leaves over.

use crate::index::form::{at, reach};
use crate::index::merit::Line;
use crate::index::{IndexError, System, inverse, refuse};

/// Whole multiples of the edges of the known cell, with how well its reflections meet the lines.
#[derive(Clone, Debug, PartialEq)]
pub struct Supercell {
    pub times: [i32; 3],
    /// Other multiples with the same reflections at the same places.
    pub alike: Vec<[i32; 3]>,
    pub cell: [f64; 6],
    /// Lines that have a reflection within their tolerance.
    pub explained: usize,
    /// Reflections up to the last line.
    pub possible: usize,
    /// The sum over the lines of |1/d − 1/d of the nearest reflection| · d, without the worst ones
    /// that may belong to something else.
    pub misfit: f64,
    /// 100 over misfit and reflections: only its ratio to that of another cell says something.
    pub merit: f64,
    pub lines: Vec<Beside>,
}

/// The reflection nearest to a line.
#[derive(Debug, Clone, PartialEq)]
pub struct Beside {
    pub hkl: [i32; 3],
    /// Its place minus that of the line.
    pub difference: f64,
    /// Whether that is within the tolerance of the line.
    pub explained: bool,
}

/// The largest multiple of an edge that can be asked for.
pub const MOST: i32 = 12;

/// Every multiple up to `most`, the best first. `lines` are by rising 1/d². The cell itself is
/// among them: with its space group broken, it may have the lines. `spare` lines may belong to
/// something else.
pub fn supercells(
    cell: [f64; 6],
    lines: &[Line],
    spare: usize,
    most: [i32; 3],
    told: &dyn Fn(u64),
    stop: &dyn Fn() -> bool,
) -> Result<Vec<Supercell>, IndexError> {
    if most.iter().any(|own| !(1..=MOST).contains(own)) {
        return refuse(format!("an edge can be multiplied by 1 to {MOST}"));
    }
    let Some(last) = lines.last() else {
        return refuse("there are no lines to explain");
    };
    let most_q = last.q + (last.slope * last.tolerance).abs();
    let own = inverse(cell).filter(|own| reach(*own, most_q).is_some());
    let Some(own) = own else {
        return refuse("the cell is too large for the places of the lines");
    };
    let mut found: Vec<Supercell> = Vec::new();
    let multiples = (1..=most[0])
        .flat_map(|a| (1..=most[1]).flat_map(move |b| (1..=most[2]).map(move |c| [a, b, c])));
    for times in multiples {
        if stop() {
            break;
        }
        let one = judged(cell, &own, (lines, spare), most_q, times);
        let same = |other: &&mut Supercell| {
            other.possible == one.possible && (other.misfit / one.misfit - 1.0).abs() < 1.0e-6
        };
        match found.iter_mut().find(same) {
            Some(other) => other.alike.push(times),
            None => found.push(one),
        }
        told(1);
    }
    found.sort_by(|a, b| b.merit.total_cmp(&a.merit));
    Ok(found)
}

fn judged(
    cell: [f64; 6],
    own: &[f64; 6],
    (lines, spare): (&[Line], usize),
    most: f64,
    times: [i32; 3],
) -> Supercell {
    let [a, b, c] = times.map(f64::from);
    let parts = [a * a, b * b, c * c, b * c, a * c, a * b];
    let form = std::array::from_fn(|i| own[i] / parts[i]);
    let edge = |i: usize| cell[i] * f64::from(times[i]);
    let cell = [edge(0), edge(1), edge(2), cell[3], cell[4], cell[5]];
    let right = [3, 4, 5].map(|i| cell[i] == 90.0);
    // One of the reflections that the angles of the cell make the same.
    let signs = match right {
        [true, true, true] => [false; 3],
        [true, false, true] => [true, false, false],
        _ => [true, true, false],
    };
    // The reach of the known cell, in whole steps of it, holds that of every multiple.
    let known = reach(*own, most).unwrap_or([0; 3]);
    let to: [i32; 3] = std::array::from_fn(|i| (known[i] + 1) * times[i]);
    let from = |i: usize| if signs[i] { -to[i] } else { 0 };
    let mut nearest = vec![([0; 3], f64::INFINITY); lines.len()];
    let mut possible = 0;
    for h in from(0)..=to[0] {
        for k in from(1)..=to[1] {
            for l in from(2)..=to[2] {
                let hkl = [h, k, l];
                let q = at(&System::Triclinic.row(hkl), &form);
                // Of ±(h k l) the one whose last index other than 0 is above it.
                let first = [l, k, h].into_iter().find(|x| *x != 0);
                let twice = signs == [true, false, false] && l == 0 && h < 0;
                if q > most || twice || first.is_none_or(|x| x < 0) {
                    continue;
                }
                possible += 1;
                let next = lines.partition_point(|line| line.q < q);
                // Farther lines are between two reflections too, of which one is nearer.
                for (line, best) in lines[..next].iter().zip(&mut nearest).rev() {
                    if q - line.q >= best.1.abs() {
                        break;
                    }
                    *best = (hkl, q - line.q);
                }
                for (line, best) in lines[next..].iter().zip(&mut nearest[next..]) {
                    if line.q - q >= best.1.abs() {
                        break;
                    }
                    *best = (hkl, q - line.q);
                }
            }
        }
    }
    let off = |line: &Line, by: f64| {
        let s = line.q.sqrt();
        ((line.q + by).max(0.0).sqrt() - s).abs() / s
    };
    let pairs = || lines.iter().zip(&nearest);
    let mut off: Vec<f64> = pairs().map(|(line, own)| off(line, own.1)).collect();
    off.sort_by(f64::total_cmp);
    off.truncate(lines.len().saturating_sub(spare).max(1));
    // Lines typed to a few digits may agree with a cell to the last one.
    let misfit = off.iter().sum::<f64>().max(1.0e-9);
    let beside = |(line, (hkl, by)): (&Line, &([i32; 3], f64))| Beside {
        hkl: *hkl,
        difference: by / line.slope,
        explained: by.abs() <= (line.slope * line.tolerance).abs(),
    };
    let lines: Vec<Beside> = pairs().map(beside).collect();
    Supercell {
        times,
        alike: Vec::new(),
        cell,
        explained: lines.iter().filter(|own| own.explained).count(),
        possible,
        misfit,
        merit: 100.0 / (misfit * possible.max(1) as f64),
        lines,
    }
}
