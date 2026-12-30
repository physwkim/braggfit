//! Cells, their symmetry and the space groups that go with them.

use std::collections::BTreeSet;

use crate::engine::setting_symbol;
use phasesmith_crystallography::{SpaceGroup, UnitCell};
use phasesmith_io::{
    SpaceGroupInfo, space_group_by_hall_symbol, space_group_by_symbol,
    space_group_from_hall_symbol, space_group_settings_for_cell,
};

use crate::crystal::{CrystalError, refuse};

pub type Vector = [f64; 3];
pub type Matrix = [[f64; 3]; 3];
pub type Rotation = [[i32; 3]; 3];
pub type Hkl = [i32; 3];

pub fn times(m: &Matrix, v: Vector) -> Vector {
    m.map(|row| (0..3).map(|i| row[i] * v[i]).sum())
}

pub fn product(a: &Matrix, b: &Matrix) -> Matrix {
    a.map(|row| std::array::from_fn(|k| (0..3).map(|j| row[j] * b[j][k]).sum()))
}

pub fn transposed(m: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| m[j][i]))
}

pub fn determinant(m: &Matrix) -> f64 {
    let minor = |j: usize, k: usize| m[1][j] * m[2][k] - m[1][k] * m[2][j];
    m[0][0] * minor(1, 2) - m[0][1] * minor(0, 2) + m[0][2] * minor(0, 1)
}

/// Of a matrix that has one.
pub fn inverse(m: &Matrix) -> Matrix {
    let det = determinant(m);
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let [a, b] = [(j + 1) % 3, (j + 2) % 3];
            let [c, d] = [(i + 1) % 3, (i + 2) % 3];
            (m[a][c] * m[b][d] - m[a][d] * m[b][c]) / det
        })
    })
}

pub fn real(m: &Rotation) -> Matrix {
    m.map(|row| row.map(f64::from))
}

/// a·a, a·b and so on of the axes, Å².
pub fn metric([a, b, c, alpha, beta, gamma]: [f64; 6]) -> Result<Matrix, CrystalError> {
    // Exact for right angles, where the cosine of a rounded π/2 is not.
    let cosine = |angle: f64| match angle {
        90.0 => 0.0,
        _ => angle.to_radians().cos(),
    };
    let [d, e, f] = [
        b * c * cosine(alpha),
        a * c * cosine(beta),
        a * b * cosine(gamma),
    ];
    let metric = [[a * a, f, e], [f, b * b, d], [e, d, c * c]];
    let edges = [a, b, c].iter().all(|v| v.is_finite() && *v > 0.0);
    let angles = [alpha, beta, gamma];
    let angles = angles.iter().all(|v| *v > 0.0 && *v < 180.0);
    if edges && angles && determinant(&metric) > 1.0e-9 * (a * b * c).powi(2) {
        Ok(metric)
    } else {
        refuse(format!(
            "there is no such cell as {a} {b} {c} {alpha} {beta} {gamma}"
        ))
    }
}

pub fn cell(metric: &Matrix) -> [f64; 6] {
    let [a, b, c] = [0, 1, 2].map(|i| metric[i][i].sqrt());
    let angle = |cosine: f64| match cosine.abs() < 1.0e-14 {
        true => 90.0,
        false => cosine.acos().to_degrees(),
    };
    [
        a,
        b,
        c,
        angle(metric[1][2] / (b * c)),
        angle(metric[0][2] / (a * c)),
        angle(metric[0][1] / (a * b)),
    ]
}

pub fn unit_cell([a, b, c, alpha, beta, gamma]: [f64; 6]) -> UnitCell {
    UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    }
}

/// The largest change of a·a, a·b and so on by the map, over the lengths of both axes.
pub fn misfit(metric: &Matrix, map: &Matrix) -> f64 {
    let image = product(&transposed(map), &product(metric, map));
    let off = (0..3).flat_map(|i| (0..3).map(move |j| (i, j)));
    off.map(|(i, j)| (image[i][j] - metric[i][j]).abs() / (metric[i][i] * metric[j][j]).sqrt())
        .fold(0.0, f64::max)
}

/// The metric that the rotations leave as it is, nearest to one that they nearly do.
pub fn averaged<'a>(metric: &Matrix, rotations: impl Iterator<Item = &'a Rotation>) -> Matrix {
    let mut sum = [[0.0; 3]; 3];
    let mut count = 0.0;
    for rotation in rotations {
        let rotation = real(rotation);
        let image = product(&transposed(&rotation), &product(metric, &rotation));
        for (sum, own) in sum.iter_mut().flatten().zip(image.iter().flatten()) {
            *sum += own;
        }
        count += 1.0;
    }
    sum.map(|row| row.map(|v| v / count))
}

fn composed(a: &Rotation, b: &Rotation) -> Rotation {
    a.map(|row| std::array::from_fn(|k| (0..3).map(|j| row[j] * b[j][k]).sum()))
}

/// The rotations that map the axes of a conventional cell nearly onto each other. They are a group,
/// if need be with a smaller tolerance than the one that is given.
pub fn symmetry(metric: &Matrix, tolerance: f64) -> Vec<Rotation> {
    let all = (0..3usize.pow(9)).map(|number| -> Rotation {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| (number / 3usize.pow((3 * i + j) as u32) % 3) as i32 - 1)
        })
    });
    let mut near: Vec<(f64, Rotation)> = all
        .filter(|own| determinant(&real(own)).abs() == 1.0)
        .map(|own| (misfit(metric, &real(&own)), own))
        .filter(|(off, _)| *off <= tolerance)
        .collect();
    near.sort_by(|a, b| a.0.total_cmp(&b.0));
    loop {
        let own: BTreeSet<Rotation> = near.iter().map(|(_, own)| *own).collect();
        let is_group = own
            .iter()
            .all(|a| own.iter().all(|b| own.contains(&composed(a, b))));
        if is_group {
            return own.into_iter().collect();
        }
        let worst = near.last().map_or(0.0, |own| own.0);
        near.retain(|own| own.0 < worst);
    }
}

/// Whether the group leaves the lengths of the cell and its angles as they are.
pub fn fits(metric: &Matrix, group: &SpaceGroup) -> bool {
    let mean = averaged(metric, group.rotations().iter());
    (0..9).all(|own| {
        let (i, j) = (own / 3, own % 3);
        let size = (metric[i][i] * metric[j][j]).sqrt();
        (mean[i][j] - metric[i][j]).abs() < 1.0e-3 * size
    })
}

/// Every setting of the tables whose rotations the metric has.
pub fn settings(metric: &Matrix) -> Result<Vec<SpaceGroupInfo>, CrystalError> {
    let cell = cell(metric);
    space_group_settings_for_cell(unit_cell(cell))
        .map_err(|_| CrystalError::Refused(format!("there is no such cell as {cell:?}")))
}

pub fn length(metric: &Matrix, v: Vector) -> f64 {
    let on = times(metric, v);
    (0..3).map(|i| v[i] * on[i]).sum::<f64>().max(0.0).sqrt()
}

/// Columns: short vectors from which all lattice points of the group come.
pub fn primitive(group: &SpaceGroup, metric: &Matrix) -> Matrix {
    const ONE: Rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let mut points: Vec<Vector> = Vec::new();
    let mut centrings = group.operations().to_vec();
    centrings.retain(|own| own.rotation() == ONE);
    for own in &centrings {
        let shift = own.translation().map(|t| t.as_f64());
        for number in 0..5_i32.pow(3) {
            let whole = [number % 5, number / 5 % 5, number / 25].map(|n| f64::from(n - 2));
            points.push(std::array::from_fn(|i| shift[i] + whole[i]));
        }
    }
    points.retain(|v| length(metric, *v) > 1.0e-6);
    points.sort_by(|a, b| length(metric, *a).total_cmp(&length(metric, *b)));
    let volume = 1.0 / centrings.len() as f64;
    let mut all = (points.iter()).flat_map(|a| {
        points
            .iter()
            .flat_map(|b| points.iter().map(|c| transposed(&[*a, *b, *c])))
    });
    let own = all.find(|own| (determinant(own) - volume).abs() < 1.0e-6);
    own.expect("two steps along each axis reach the points of a primitive cell")
}

/// With the inversion.
pub fn laue(group: &SpaceGroup) -> BTreeSet<Rotation> {
    with_inversion(group.rotations().iter().copied())
}

pub fn with_inversion(rotations: impl IntoIterator<Item = Rotation>) -> BTreeSet<Rotation> {
    let rotations = rotations.into_iter();
    rotations
        .flat_map(|own| [own, own.map(|row| row.map(|v| -v))])
        .collect()
}

/// A cell for the rotations of a group whose own is not known.
pub fn any_metric(rotations: &BTreeSet<Rotation>) -> Matrix {
    let skew = [[49.0, 3.0, 4.0], [3.0, 73.0, 5.0], [4.0, 5.0, 103.0]];
    averaged(&skew, rotations.iter())
}

/// The library passes over what it does not know and makes a group of any word that begins with a
/// lattice.
fn is_hall_like(text: &str) -> bool {
    if space_group_by_hall_symbol(text).is_ok() {
        return true;
    }
    let symbol = text.split(['(', ':']).next().unwrap_or_default();
    let mut parts = symbol
        .split(|own: char| own.is_whitespace() || own == '_')
        .filter(|own| !own.is_empty())
        .map(|own| own.trim_start_matches('-'));
    let is_lattice = parts.next().is_some_and(|own| own.len() == 1);
    let mut rest = parts.peekable();
    is_lattice
        && rest.peek().is_some()
        && rest.all(|own| own.starts_with(|c: char| c.is_ascii_digit()))
}

/// [`named`], for a cell that has its symmetry.
pub fn of_cell(text: &str, metric: &Matrix) -> Result<(String, SpaceGroup), CrystalError> {
    let own = named(text)?;
    if !fits(metric, &own.1) {
        return Err(CrystalError::Refused(format!(
            "the cell does not have the symmetry of the group {}",
            own.0
        )));
    }
    Ok(own)
}

/// From a Hermann-Mauguin symbol of a space group or, primitive then, of a point group, or from a
/// Hall symbol.
pub fn named(text: &str) -> Result<(String, SpaceGroup), CrystalError> {
    let plain = |text: &str| text.split_whitespace().collect::<String>();
    let wanted = plain(text);
    let known =
        space_group_by_symbol(text).or_else(|_| space_group_by_symbol(&format!("P{wanted}")));
    if let Ok(own) = known {
        return Ok((setting_symbol(&own), own.space_group));
    }
    if is_hall_like(text)
        && let Ok(own) = space_group_from_hall_symbol(text)
    {
        return Ok((text.trim().to_owned(), own));
    }
    for cell in [
        [7.0, 7.0, 7.0, 90.0, 90.0, 90.0],
        [7.0, 7.0, 9.0, 90.0, 90.0, 120.0],
    ] {
        let mut all = settings(&metric(cell)?)?.into_iter();
        if let Some(own) = all.find(|own| plain(&setting_symbol(own)) == wanted) {
            return Ok((setting_symbol(&own), own.space_group));
        }
    }
    refuse(format!("{text} is no space group"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_word_is_no_hall_symbol() {
        for text in ["Foo", "Bar", "P x", "Fd"] {
            let error = named(text).unwrap_err().to_string();
            assert!(error.contains("is no space group"), "{text}: {error}");
        }
        for (text, order) in [
            ("-P 2ybc", 4),
            ("F 4d 2 3 -1d", 192),
            ("-P 2 2 (0 0 3)", 8),
            ("-P_2_2", 8),
        ] {
            let (_, own) = named(text).unwrap();
            assert_eq!(own.operations().len(), order, "{text}");
        }
    }

    #[test]
    fn a_cell_nearly_of_a_symmetry_gets_it() {
        let orders = [
            ([5.001, 5.0, 4.998, 90.02, 90.0, 89.99], 48),
            ([5.0, 5.0, 7.0, 90.0, 90.0, 90.0], 16),
            ([5.0, 5.0, 7.0, 90.0, 90.0, 120.0], 24),
            ([5.0, 5.0, 5.0, 80.0, 80.0, 80.0], 12),
            ([5.0, 6.0, 7.0, 90.0, 90.0, 90.0], 8),
            ([5.0, 6.0, 7.0, 90.0, 95.0, 90.0], 4),
            ([5.0, 6.0, 7.0, 80.0, 95.0, 100.0], 2),
        ];
        for (own, order) in orders {
            let metric = metric(own).unwrap();
            let rotations = symmetry(&metric, 0.01);
            assert_eq!(rotations.len(), order, "{own:?}");
            let exact = averaged(&metric, rotations.iter());
            for own in &rotations {
                assert!(misfit(&exact, &real(own)) < 1.0e-14);
            }
            let again = super::cell(&exact);
            assert!(again.iter().zip(own).all(|(a, b)| (a - b).abs() < 0.03));
            assert!(!settings(&exact).unwrap().is_empty());
        }
        assert!(metric([5.0, 5.0, 5.0, 90.0, 90.0, 180.0]).is_err());
        assert!(metric([5.0, 5.0, 5.0, 60.0, 60.0, 125.0]).is_err());
    }

    #[test]
    fn primitive_cells_have_the_known_edges() {
        for (group, edge) in [
            ("F m -3 m", 0.5_f64.sqrt()),
            ("I m -3 m", 0.75_f64.sqrt()),
            ("P m -3 m", 1.0),
        ] {
            let metric = metric([5.0, 5.0, 5.0, 90.0, 90.0, 90.0]).unwrap();
            let basis = primitive(&named(group).unwrap().1, &metric);
            for axis in transposed(&basis) {
                assert!(
                    (length(&metric, axis) - 5.0 * edge).abs() < 1.0e-9,
                    "{group}"
                );
            }
        }
    }

    #[test]
    fn groups_go_by_every_name() {
        let order = |text: &str| named(text).unwrap().1.operations().len();
        assert_eq!(order("mmm"), 8);
        assert_eq!(order("m-3m"), 48);
        assert_eq!(order("4/mmm"), 16);
        assert_eq!(order("2/m"), 4);
        assert_eq!(order("-3m1"), 12);
        assert_eq!(order("F m -3 m"), 192);
        assert_eq!(order("P 21/n"), 4);
        assert_eq!(order("-P 2yn"), 4);
        assert!(named("Q 3").is_err());
    }
}
