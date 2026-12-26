//! Derivatives of a pattern as sums over the profiles of its lines.

use super::execution;
use crate::shapes::LOCAL;

/// A line and the slopes of its intensity, its position and its Bragg angle by one parameter.
pub(super) type Slopes = (usize, [f64; LOCAL]);

/// Points that one thread takes at a time, and lines whose profiles at those points stay in its
/// cache while every parameter reads them.
const POINTS: usize = 256;
const LINES: usize = 32;

/// For each parameter the sum over its lines, given in rising order. `samples` are the first point
/// of a line and its derivatives there by the [`LOCAL`] numbers; those by the position or the angle
/// may be empty where no parameter moves it. Lines are added in their order at
/// every point, so that a sum does not depend on how the work is shared out.
pub(super) fn sums<'a>(
    points: usize,
    parameters: &[Vec<Slopes>],
    samples: impl Fn(usize) -> (usize, [&'a [f64]; LOCAL]) + Sync,
) -> Vec<Vec<f64>> {
    let lines = parameters.iter().filter_map(|own| own.last());
    let lines = lines.map(|(line, _)| line + 1).max().unwrap_or(0);
    if lines == 0 {
        return vec![vec![0.0; points]; parameters.len()];
    }
    let blocks = execution().map_ordered(points.div_ceil(POINTS), 2, |block| {
        let first = block * POINTS;
        let count = POINTS.min(points - first);
        let inside: Vec<_> = (0..lines)
            .map(|line| {
                let (start, slopes) = samples(line);
                let from = start.max(first);
                let to = (start + slopes[0].len()).min(first + count).max(from);
                let part = |all: &'a [f64]| match from < to && !all.is_empty() {
                    true => &all[from - start..to - start],
                    false => &[],
                };
                (from - first, slopes.map(part))
            })
            .collect();
        let mut sums = vec![0.0; parameters.len() * count];
        let mut rest: Vec<&[Slopes]> = parameters.iter().map(Vec::as_slice).collect();
        // Most lines end outside a block.
        let filled =
            |lines: &[(usize, [&[f64]; LOCAL])]| lines.iter().any(|(_, s)| !s[0].is_empty());
        let tiles = inside.chunks(LINES).enumerate();
        for (tile, _) in tiles.filter(|(_, lines)| filled(lines)) {
            let ends = [tile * LINES, (tile + 1) * LINES];
            for (own, sum) in rest.iter_mut().zip(sums.chunks_exact_mut(count)) {
                let [from, to] = ends.map(|end| own.partition_point(|(line, _)| *line < end));
                add(sum, &own[from..to], &inside);
                *own = &own[to..];
            }
        }
        sums
    });
    execution().map_ordered(parameters.len(), 2, |w| {
        let mut whole = Vec::with_capacity(points);
        for (block, sums) in blocks.iter().enumerate() {
            let count = POINTS.min(points - block * POINTS);
            whole.extend_from_slice(&sums[w * count..(w + 1) * count]);
        }
        whole
    })
}

fn add(sum: &mut [f64], mut lines: &[Slopes], inside: &[(usize, [&[f64]; LOCAL])]) {
    let count = sum.len();
    let heights = |&(line, [by_intensity, by_position, by_angle]): &Slopes| {
        let heights = inside[line].1[0];
        let alone = [by_position, by_angle] == [0.0; 2] && heights.len() == count;
        alone.then_some((by_intensity, heights))
    };
    while let Some((one, others)) = lines.split_first() {
        if let [a, b, c, d, others @ ..] = lines
            && let [Some(a), Some(b), Some(c), Some(d)] = [a, b, c, d].map(heights)
        {
            let all = a.1.iter().zip(b.1).zip(c.1).zip(d.1);
            for (sum, (((p, q), r), s)) in sum.iter_mut().zip(all) {
                *sum = *sum + a.0 * p + b.0 * q + c.0 * r + d.0 * s;
            }
            lines = others;
            continue;
        }
        lines = others;
        let &(line, [by_intensity, by_position, by_angle]) = one;
        let (start, [heights, positions, angles]) = inside[line];
        if heights.is_empty() {
            continue;
        }
        let sum = &mut sum[start..start + heights.len()];
        if [by_position, by_angle] == [0.0; 2] {
            for (sum, height) in sum.iter_mut().zip(heights) {
                *sum += by_intensity * height;
            }
            continue;
        }
        if by_position == 0.0 || by_angle == 0.0 {
            let (by, slopes) = match by_angle == 0.0 {
                true => (by_position, positions),
                false => (by_angle, angles),
            };
            for (sum, (height, slope)) in sum.iter_mut().zip(heights.iter().zip(slopes)) {
                *sum += by_intensity * height + by * slope;
            }
            continue;
        }
        let slopes = heights.iter().zip(positions).zip(angles);
        for (sum, ((height, position), angle)) in sum.iter_mut().zip(slopes) {
            *sum += by_intensity * height + by_position * position + by_angle * angle;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Lines that end inside a block, at its edge and outside it, with and without a shift.
    #[test]
    fn sums_are_those_of_one_line_after_another() {
        let points = 2 * POINTS + 37;
        let number = |n: usize| ((n * 7919 + 13) % 1009) as f64 / 1009.0 - 0.5;
        let lines: Vec<(usize, [Vec<f64>; LOCAL])> = (0..3 * LINES + 5)
            .map(|line| {
                let (start, count) = match line % 9 {
                    0 => (POINTS - 3, 6),
                    1 => (POINTS, POINTS),
                    2 => (points - 1, 1),
                    _ => (0, points),
                };
                let of = |k: usize| (0..count).map(|i| number(line * 31 + k * 5 + i)).collect();
                (start, std::array::from_fn(of))
            })
            .collect();
        let parameters: Vec<Vec<Slopes>> = (0..7)
            .map(|w| {
                let own = (0..lines.len()).filter(|line| w != 0 && (line / w) % 4 != 3);
                own.map(|line| {
                    // By both, by the position alone (3, 5), by the angle alone (4), by neither.
                    let [position, angle] =
                        [w % 2 == 1, w % 3 == 1].map(|moves| f64::from(moves && line % 5 == 0));
                    let slopes = [number(line + w), position * number(w), angle * number(line)];
                    (line, slopes)
                })
                .collect()
            })
            .collect();
        let samples = |line: usize| {
            let (start, slopes) = &lines[line];
            (*start, slopes.each_ref().map(Vec::as_slice))
        };
        let found = sums(points, &parameters, samples);
        for (own, found) in parameters.iter().zip(found) {
            let mut wanted = vec![0.0; points];
            for (line, by) in own {
                let (start, [heights, positions, angles]) = &lines[*line];
                for (i, height) in heights.iter().enumerate() {
                    wanted[start + i] += by[0] * height + by[1] * positions[i] + by[2] * angles[i];
                }
            }
            assert_eq!(found, wanted);
        }
        for (w, unread) in [(3, 2), (4, 1)] {
            let without = |line: usize| {
                let (start, mut slopes) = samples(line);
                slopes[unread] = &[];
                (start, slopes)
            };
            let own = &parameters[w..=w];
            assert_eq!(sums(points, own, without), sums(points, own, samples));
        }
    }
}
