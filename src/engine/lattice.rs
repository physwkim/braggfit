//! The cell constants a space group leaves free, in any setting.

use phasesmith_crystallography::{SpaceGroup, UnitCell};
use phasesmith_workflows::LatticeParameterization;

use crate::engine::harmonics::metric;
use crate::engine::model::{cell_array, unit_cell};
use crate::engine::{EngineError, unsupported, upstream};

const NAMES: [&str; 6] = [
    "a_angstrom",
    "b_angstrom",
    "c_angstrom",
    "alpha_deg",
    "beta_deg",
    "gamma_deg",
];

/// How far a constant may be from what the others make of it, relative or in radians.
const ROUNDING: f64 = 1.0e-4;

/// The independent cell constants of a group.
#[derive(Debug, Clone)]
pub struct Lattice {
    group: SpaceGroup,
    reference: UnitCell,
    names: Vec<String>,
    kind: Kind,
}

#[derive(Debug, Clone)]
enum Kind {
    Conventional(Box<LatticeParameterization>),
    /// An axis or mirror lies along a diagonal of the cell, which ties its constants through the
    /// metric: `free` are independent, `tied` follow from them.
    Oblique {
        free: Vec<usize>,
        tied: Vec<usize>,
    },
}

impl Lattice {
    pub fn new(group: SpaceGroup, cell: UnitCell) -> Result<Self, EngineError> {
        cell.geometry().map_err(upstream)?;
        let made = LatticeParameterization::new(group.clone(), cell);
        if let Ok(own) = &made
            && keeps(&group, own)
        {
            return Ok(Self::conventional(group, own.clone()));
        }
        let tied = tied(&group, cell);
        let free: Vec<usize> = (0..6).filter(|i| !tied.contains(i)).collect();
        let ideal = solve(&group, &tied, cell_array(&cell));
        let known = (ideal.as_ref())
            .and_then(|ideal| LatticeParameterization::new(group.clone(), unit_cell(*ideal)).ok());
        if ideal.is_none() || known.is_some_and(|own| keeps(&group, &own)) {
            return match made {
                Err(error) => Err(upstream(error)),
                Ok(_) => Err(unsupported("the cell does not go with the group".into())),
            };
        }
        let ideal = ideal.expect("checked above");
        let given = cell_array(&cell);
        let off = |&i: &usize| match i {
            0..3 => (given[i] / ideal[i] - 1.0).abs(),
            _ => (given[i] - ideal[i]).to_radians().abs(),
        };
        if tied.iter().map(off).fold(0.0, f64::max) > ROUNDING {
            let list = |of: [f64; 6]| of.map(|x| format!("{x:.5}")).join(", ");
            return Err(unsupported(format!(
                "the group asks for a cell of {}, not {}",
                list(ideal),
                list(given)
            )));
        }
        Ok(Self {
            group,
            reference: unit_cell(ideal),
            names: free.iter().map(|&i| NAMES[i].to_owned()).collect(),
            kind: Kind::Oblique { free, tied },
        })
    }

    fn conventional(group: SpaceGroup, own: LatticeParameterization) -> Self {
        Self {
            group,
            reference: own.reference_cell(),
            names: own.parameter_names().to_vec(),
            kind: Kind::Conventional(Box::new(own)),
        }
    }

    pub fn space_group(&self) -> &SpaceGroup {
        &self.group
    }

    /// Of `a_angstrom` … `gamma_deg`.
    pub fn parameter_names(&self) -> &[String] {
        &self.names
    }

    pub fn values_from_cell(&self, cell: UnitCell) -> Result<Vec<f64>, EngineError> {
        match &self.kind {
            Kind::Conventional(own) => own.values_from_cell(cell).map_err(upstream),
            Kind::Oblique { free, .. } => {
                let cell = cell_array(&cell);
                Ok(free.iter().map(|&i| cell[i]).collect())
            }
        }
    }

    pub fn to_cell(&self, values: &[f64]) -> Result<UnitCell, EngineError> {
        match &self.kind {
            Kind::Conventional(own) => own.to_cell(values).map_err(upstream),
            Kind::Oblique { free, tied } => {
                let mut cell = cell_array(&self.reference);
                for (&i, value) in free.iter().zip(values) {
                    cell[i] = *value;
                }
                let cell = solve(&self.group, tied, cell);
                let cell = cell.filter(|_| values.len() == free.len());
                let cell = cell.map(unit_cell).ok_or_else(|| {
                    unsupported(format!("no cell of the group has the constants {values:?}"))
                })?;
                cell.geometry().map_err(upstream)?;
                Ok(cell)
            }
        }
    }

    /// Row-major derivatives of a … γ by the independent constants.
    pub fn cell_jacobian(&self, values: &[f64]) -> Result<Vec<f64>, EngineError> {
        let (free, tied) = match &self.kind {
            Kind::Conventional(own) => return own.cell_jacobian(values).map_err(upstream),
            Kind::Oblique { free, tied } => (free, tied),
        };
        let (_, slopes) = residuals(&self.group, cell_array(&self.to_cell(values)?));
        let mut made = vec![0.0; 6 * free.len()];
        for (k, &own) in free.iter().enumerate() {
            made[own * free.len() + k] = 1.0;
            let right: Vec<f64> = slopes.iter().map(|row| -row[own]).collect();
            let step = least_squares(&slopes, tied, &right)
                .ok_or_else(|| unsupported("the group does not fix the cell".into()))?;
            for (&i, step) in tied.iter().zip(step) {
                made[i * free.len() + k] = step;
            }
        }
        Ok(made)
    }

    /// Limits about `values`: lengths by a part of themselves, angles by degrees.
    pub(crate) fn around(&self, values: &[f64], length: f64, angle: f64) -> Bounds {
        let ends = self.names.iter().zip(values).map(|(name, value)| {
            if name.ends_with("_angstrom") {
                (value * (1.0 - length), value * (1.0 + length))
            } else {
                let last = f64::from_bits(180_f64.to_bits() - 1);
                (
                    (value - angle).max(f64::from_bits(1)),
                    (value + angle).min(last),
                )
            }
        });
        let (lower, upper) = ends.unzip();
        Bounds { lower, upper }
    }
}

/// A box of independent cell constants.
pub(crate) struct Bounds {
    pub lower: Vec<f64>,
    pub upper: Vec<f64>,
}

impl Bounds {
    pub fn corners(&self) -> impl Iterator<Item = Vec<f64>> {
        (0..1_usize << self.lower.len()).map(|corner| {
            let ends = self.lower.iter().zip(&self.upper).enumerate();
            ends.map(|(j, (low, high))| [*low, *high][corner >> j & 1])
                .collect()
        })
    }

    /// Whether the box holds `values` and a cell belongs to each of its corners.
    pub fn check(&self, lattice: &Lattice, values: &[f64]) -> Result<(), EngineError> {
        let mut ends = self.lower.iter().zip(&self.upper).zip(values);
        let holds = ends.all(|((low, high), value)| low < high && low <= value && value <= high);
        if !holds {
            return Err(unsupported(
                "the limits of a cell must be in order and hold its constants".into(),
            ));
        }
        self.corners()
            .try_for_each(|corner| lattice.to_cell(&corner).map(drop))
    }
}

/// Whether every cell that `own` makes has the symmetry of the group.
fn keeps(group: &SpaceGroup, own: &LatticeParameterization) -> bool {
    let count = own.parameter_names().len();
    let cell = own.reference_cell();
    let Ok(jacobian) = (own.values_from_cell(cell)).and_then(|values| own.cell_jacobian(&values))
    else {
        return false;
    };
    let (_, slopes) = residuals(group, cell_array(&cell));
    let scale = slopes
        .as_flattened()
        .iter()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    count == group.metric_constraints().independent_parameter_count
        && slopes.iter().all(|row| {
            (0..count).all(|j| {
                let along: f64 = (0..6).map(|i| row[i] * jacobian[i * count + j]).sum();
                along.abs() <= 1.0e-9 * scale
            })
        })
}

/// The equations of the group for the metric, zero in a cell that has its symmetry, and their
/// derivatives by the cell constants.
fn residuals(group: &SpaceGroup, cell: [f64; 6]) -> (Vec<f64>, Vec<[f64; 6]>) {
    const PLACES: [[usize; 2]; 6] = [[0, 0], [1, 1], [2, 2], [1, 2], [0, 2], [0, 1]];
    let (metric, by_cell) = metric(cell);
    let sum = |equation: &[i64; 6], of: &[[f64; 3]; 3]| -> f64 {
        let places = equation.iter().zip(PLACES);
        places.map(|(c, [i, j])| *c as f64 * of[i][j]).sum()
    };
    let equations = &group.metric_constraints().equations;
    equations
        .iter()
        .map(|equation| {
            let slopes = by_cell.each_ref().map(|by| sum(equation, by));
            (sum(equation, &metric), slopes)
        })
        .unzip()
}

/// The constants that follow from those before them: each, from the last, whose slope the slopes of
/// the others found so far do not make up.
fn tied(group: &SpaceGroup, cell: UnitCell) -> Vec<usize> {
    let (_, slopes) = residuals(group, cell_array(&cell));
    let scale = slopes
        .as_flattened()
        .iter()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let mut found = Vec::new();
    let norm = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    for i in (0..6).rev() {
        let mut column: Vec<f64> = slopes.iter().map(|row| row[i]).collect();
        let whole = norm(&column);
        for own in &basis {
            let along: f64 = own.iter().zip(&column).map(|(a, b)| a * b).sum();
            for (value, own) in column.iter_mut().zip(own) {
                *value -= along * own;
            }
        }
        let rest = norm(&column);
        if rest > 1.0e-9 * scale && rest > 1.0e-3 * whole {
            basis.push(column.iter().map(|x| x / rest).collect());
            found.push(i);
        }
    }
    found
}

/// The cell of the group with the constants of `cell` other than the tied ones, by Newton's method.
fn solve(group: &SpaceGroup, tied: &[usize], mut cell: [f64; 6]) -> Option<[f64; 6]> {
    let mut last = f64::INFINITY;
    for _ in 0..50 {
        let (residuals, slopes) = residuals(group, cell);
        let right: Vec<f64> = residuals.iter().map(|x| -x).collect();
        let step = least_squares(&slopes, tied, &right)?;
        for (&i, step) in tied.iter().zip(&step) {
            cell[i] += step;
        }
        if (0..6).any(|i| !(cell[i] > 0.0 && (i < 3 || cell[i] < 180.0))) {
            return None;
        }
        let size = step.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        // Below this, rounding alone moves the cell.
        if size < 1.0e-9 && size >= 0.5 * last || size == 0.0 {
            let scale = cell[..3].iter().fold(0.0_f64, |m, x| m.max(x * x));
            let met = residuals.iter().all(|x| x.abs() < 1.0e-9 * scale);
            return met.then_some(cell);
        }
        last = size;
    }
    None
}

/// The steps of the columns `of` that bring the rows closest to `right`.
fn least_squares(rows: &[[f64; 6]], of: &[usize], right: &[f64]) -> Option<Vec<f64>> {
    let n = of.len();
    let mut normal = vec![vec![0.0; n + 1]; n];
    for (i, line) in normal.iter_mut().enumerate() {
        for (row, right) in rows.iter().zip(right) {
            for (j, value) in line[..n].iter_mut().enumerate() {
                *value += row[of[i]] * row[of[j]];
            }
            line[n] += row[of[i]] * right;
        }
    }
    for k in 0..n {
        let largest = |a: &usize, b: &usize| normal[*a][k].abs().total_cmp(&normal[*b][k].abs());
        let pivot = (k..n).max_by(largest)?;
        normal.swap(k, pivot);
        let own = normal[k].clone();
        if own[k] == 0.0 {
            return None;
        }
        for (i, line) in normal.iter_mut().enumerate() {
            if i != k {
                let factor = line[k] / own[k];
                for (value, own) in line.iter_mut().zip(&own) {
                    *value -= factor * own;
                }
            }
        }
    }
    Some((0..n).map(|k| normal[k][n] / normal[k][k]).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::symmetry::tests::settings;
    use crate::engine::{operation, space_group};

    type Matrix = [[f64; 3]; 3];

    fn product(a: &Matrix, b: &Matrix) -> Matrix {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum::<f64>())
        })
    }

    fn turned(metric: &Matrix, by: &Matrix) -> Matrix {
        let transposed = std::array::from_fn(|i| std::array::from_fn(|j| by[j][i]));
        product(&transposed, &product(metric, by))
    }

    fn rotations(group: &SpaceGroup) -> Vec<Matrix> {
        let all = group.rotations().iter();
        all.map(|r| r.map(|row| row.map(f64::from))).collect()
    }

    /// A cell of the group, by the mean of one metric over its rotations.
    fn cell_of(group: &SpaceGroup) -> [f64; 6] {
        let (metric, _) = metric([5.0, 6.1, 7.3, 82.0, 97.0, 101.0]);
        let mut mean = [[0.0; 3]; 3];
        let rotations = rotations(group);
        for own in &rotations {
            let image = turned(&metric, own);
            for (sum, x) in mean.as_flattened_mut().iter_mut().zip(image.as_flattened()) {
                *sum += x / rotations.len() as f64;
            }
        }
        let edge = [0, 1, 2].map(|i| mean[i][i].sqrt());
        let angle = |i: usize, j: usize| {
            let cos: f64 = mean[i][j] / (edge[i] * edge[j]);
            cos.acos().to_degrees()
        };
        let [a, b, c] = edge;
        [a, b, c, angle(1, 2), angle(0, 2), angle(0, 1)]
    }

    /// The group on the axes a, b + a, c and so on; `to` has the determinant 1.
    fn on_axes(group: &SpaceGroup, to: [[i32; 3]; 3], back: [[i32; 3]; 3]) -> SpaceGroup {
        let [to, back] = [to, back].map(|m| m.map(|row| row.map(f64::from)));
        let made = group.operations().iter().map(|own| {
            let rotation = own.rotation().map(|row| row.map(f64::from));
            let rotation = product(&back, &product(&rotation, &to));
            let translation = own.translation().map(|x| x.as_f64());
            let translation =
                back.map(|row| row.iter().zip(translation).map(|(a, b)| a * b).sum::<f64>());
            operation(rotation.map(|row| row.map(|x| x as i32)), translation).unwrap()
        });
        space_group(&made.collect::<Vec<_>>()).unwrap()
    }

    fn check(group: &SpaceGroup) -> Lattice {
        let cell = unit_cell(cell_of(group));
        let lattice = Lattice::new(group.clone(), cell).unwrap();
        let values = lattice.values_from_cell(cell).unwrap();
        let count = group.metric_constraints().independent_parameter_count;
        assert_eq!(values.len(), count);
        let rebuilt = cell_array(&lattice.to_cell(&values).unwrap());
        for (a, b) in rebuilt.iter().zip(cell_array(&cell)) {
            assert!((a - b).abs() < 1.0e-9, "{rebuilt:?} {cell:?}");
        }
        let jacobian = lattice.cell_jacobian(&values).unwrap();
        for j in 0..count {
            let at = |step: f64| {
                let mut moved = values.clone();
                moved[j] += step;
                let cell = cell_array(&lattice.to_cell(&moved).unwrap());
                let (metric, _) = metric(cell);
                for own in rotations(group) {
                    let image = turned(&metric, &own);
                    let pairs = image.as_flattened().iter().zip(metric.as_flattened());
                    let off = pairs.fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
                    assert!(off < 1.0e-9, "{off}");
                }
                cell
            };
            let [a, b, c, d] = [-0.02, -0.01, 0.01, 0.02].map(at);
            for i in 0..6 {
                let slope = (a[i] - d[i] + 8.0 * (c[i] - b[i])) / 0.12;
                assert!((slope - jacobian[i * count + j]).abs() < 1.0e-6, "{i} {j}");
            }
        }
        lattice
    }

    #[test]
    fn every_group_has_its_cell_on_any_axes() {
        let axes = [
            (
                [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            ),
            (
                [[1, 1, 0], [0, 1, 0], [0, 0, 1]],
                [[1, -1, 0], [0, 1, 0], [0, 0, 1]],
            ),
            (
                [[0, 0, 1], [1, 0, 0], [0, 1, 1]],
                [[0, 1, 0], [-1, 0, 1], [1, 0, 0]],
            ),
        ];
        let mut oblique = 0;
        for info in settings() {
            for (k, (to, back)) in axes.into_iter().enumerate() {
                let lattice = check(&on_axes(&info.space_group, to, back));
                let own = matches!(lattice.kind, Kind::Oblique { .. });
                assert!(k > 0 || !own, "{}", info.hall_symbol);
                oblique += usize::from(own);
            }
        }
        assert!(oblique > 500, "{oblique}");
    }

    #[test]
    fn a_mirror_between_two_axes_ties_them() {
        let mirror = operation([[0, 0, 1], [0, 1, 0], [1, 0, 0]], [0.0; 3]).unwrap();
        let group = space_group(&[mirror]).unwrap();
        let of = |cell| Lattice::new(group.clone(), unit_cell(cell));
        let lattice = of([5.0, 7.0, 5.00001, 98.0, 104.0, 98.0001]).unwrap();
        let names = ["a_angstrom", "b_angstrom", "alpha_deg", "beta_deg"];
        assert_eq!(lattice.parameter_names(), names);
        let cell = lattice.to_cell(&[5.1, 7.0, 98.0, 104.0]).unwrap();
        assert!((cell.c_angstrom - 5.1).abs() < 1.0e-12 && (cell.gamma_deg - 98.0).abs() < 1.0e-10);
        let error = of([5.0, 7.0, 5.2, 98.0, 104.0, 98.0]).unwrap_err();
        assert!(
            error.to_string().contains("asks for a cell of 5.0"),
            "{error}"
        );
        let error = lattice.to_cell(&[5.1, 7.0, 10.0, 104.0]).unwrap_err();
        assert!(!error.to_string().is_empty());
    }

    /// PhaseSmith takes this group on these axes for one of three independent edges.
    #[test]
    fn two_equal_edges_with_any_angle_between_stay_equal() {
        let swap = operation([[0, 1, 0], [1, 0, 0], [0, 0, -1]], [0.0; 3]).unwrap();
        let turn = operation([[-1, 0, 0], [0, -1, 0], [0, 0, 1]], [0.0; 3]).unwrap();
        let group = space_group(&[swap, turn]).unwrap();
        let cell = unit_cell([5.0, 5.0, 8.0, 90.0, 90.0, 104.0]);
        let lattice = Lattice::new(group, cell).unwrap();
        assert_eq!(
            lattice.parameter_names(),
            ["a_angstrom", "c_angstrom", "gamma_deg"]
        );
        let moved = lattice.to_cell(&[5.1, 8.0, 105.0]).unwrap();
        assert!((moved.b_angstrom - 5.1).abs() < 1.0e-12);
        assert!((moved.gamma_deg - 105.0).abs() < 1.0e-12);
    }
}
