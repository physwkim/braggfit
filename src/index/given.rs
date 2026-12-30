//! Cells that were given, refined on the lines and judged, without a search.

use crate::index::form::{self, System};
use crate::index::indexing::{Options, prepared, usual};
use crate::index::merit::{Cell, Rules, gathered, polish};
use crate::index::trial::zeros;
use crate::index::{IndexError, Line, refuse};

/// Two edges, as a part, and two angles, in degrees, nearer than this are the same.
const SAME: [f64; 2] = [1.0e-4, 1.0e-2];

/// The highest systems that the numbers of a cell allow, each with the cell in its axes.
fn systems([a, b, c, alpha, beta, gamma]: [f64; 6]) -> Vec<(System, [f64; 6])> {
    let alike = |a: f64, b: f64| (a / b - 1.0).abs() < SAME[0];
    let is = |angle: f64, wanted: f64| (angle - wanted).abs() < SAME[1];
    let right = [alpha, beta, gamma].map(|angle| is(angle, 90.0));
    let cell = [a, b, c, alpha, beta, gamma];
    match right {
        [true, true, true] if alike(a, b) && alike(b, c) => vec![(System::Cubic, cell)],
        [true, true, true] if alike(a, b) => vec![(System::Tetragonal, cell)],
        [true, true, true] => vec![(System::Orthorhombic, cell)],
        [true, true, false] if alike(a, b) && is(gamma, 120.0) => {
            vec![(System::Hexagonal, cell), (System::Trigonal, cell)]
        }
        [true, false, true] => vec![(System::Monoclinic, cell)],
        [true, true, false] => vec![(System::Monoclinic, [b, c, a, 90.0, gamma, 90.0])],
        [false, true, true] => vec![(System::Monoclinic, [c, a, b, 90.0, alpha, 90.0])],
        _ if alike(a, b) && alike(b, c) && is(alpha, beta) && is(beta, gamma) => {
            let half = (0.5 * alpha).to_radians().sin();
            let edge = 2.0 * a * half;
            let height = a * (9.0 - 12.0 * half * half).sqrt();
            vec![(System::Trigonal, [edge, edge, height, 90.0, 90.0, 120.0])]
        }
        _ => vec![(System::Triclinic, cell)],
    }
}

/// Refuses six numbers that are not a cell.
pub fn sound(cell: &[f64; 6]) -> Result<(), IndexError> {
    if cell.iter().all(|v| *v > 0.0 && v.is_finite()) && form::inverse(*cell).is_some() {
        return Ok(());
    }
    let [a, b, c, alpha, beta, gamma] = cell;
    refuse(format!(
        "{a} {b} {c} {alpha} {beta} {gamma} is no cell: a, b, c in Å, then α, β, γ in degrees"
    ))
}

/// Each of the cells with its constants and the zero shift refined on the lines, however few of
/// them it explains; None where it explains too few to be refined. Only the numbers of lines and
/// the zero shift of the options count.
pub fn refined(
    lines: &[Line],
    cells: &[[f64; 6]],
    options: &Options,
) -> Result<Vec<Option<Cell>>, IndexError> {
    cells.iter().try_for_each(sound)?;
    let (lines, zero) = prepared(lines, options)?;
    let one = |cell: &[f64; 6]| {
        let tried = systems(*cell).into_iter().filter_map(|(system, cell)| {
            let own = system.own(&form::inverse(cell)?);
            let rules = Rules {
                spare: lines.len().checked_sub(system.size() + 1)?,
                zero,
                least: f64::MIN_POSITIVE,
            };
            // Beside a cell that is a little off, a zero shift that is not known yet keeps the
            // first lines from it.
            let gathered = zeros(&lines, zero).into_iter().filter_map(|shift| {
                let at = |line: &Line| Line {
                    q: line.q - line.slope * shift,
                    place: line.place - shift,
                    ..*line
                };
                let lines: Vec<Line> = lines.iter().map(at).collect();
                let (own, zero) = gathered(system, &own, &lines, zero > 0.0)?;
                Some((own, zero + shift))
            });
            let cells = std::iter::once((own, 0.0))
                .chain(gathered)
                .filter_map(|(own, zero)| polish(system, &own, zero, &lines, &rules, (3.0, None)));
            let best = cells.max_by(|a, b| a.rank.total_cmp(&b.rank))?;
            Some(usual(best, &lines, &rules))
        });
        tried.max_by(|a, b| a.rank.total_cmp(&b.rank))
    };
    Ok(cells.iter().map(one).collect())
}
