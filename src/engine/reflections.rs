//! Which reflections of a phase can come into the range of the data.

use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use phasesmith_crystallography::{PreparedReflectionGenerator, ReflectionRange, SpaceGroup};

use crate::engine::model::unit_cell;
use crate::engine::{EngineError, upstream};

/// Generation starts here (2θ, degrees); every reflection below it lies beyond any real cell.
const LOWEST: f64 = 0.01;
/// Beyond this a cell or a wavelength is taken for a mistake.
const MOST: f64 = 2.0e6;
/// So much further than asked [`Families`] go, about twice the reflections.
const AHEAD: f64 = 0.8;
/// Longer lists are neither made ahead nor kept.
const LONGEST: f64 = 2.0e5;
/// Rounding of a spacing at the end of a range.
const EDGE: f64 = 1.0e-13;
/// No spacing (Å) is longer.
const FARTHEST: f64 = 1.0e12;
const KEPT: usize = 16;

/// Miller indices and multiplicities of the allowed reflections, Friedel mates merged, that a line
/// of this wavelength can bring below 2θ = `high` for some cell in the box between `corners`.
pub(crate) fn reflections(
    group: &SpaceGroup,
    cell: [f64; 6],
    corners: &[[f64; 6]],
    wavelength: f64,
    high: f64,
) -> Result<(Vec<[i32; 3]>, Vec<usize>), EngineError> {
    let shortest = smallest_spacing(cell, corners, wavelength, high)?;
    let spacing = |two_theta: f64| wavelength / (2.0 * (0.5 * two_theta).to_radians().sin());
    let growth = growth(cell, corners);
    let geometry = unit_cell(cell).geometry().map_err(upstream)?;
    // Half the lattice points of the limiting sphere, for the mates are one.
    let count =
        |shortest: f64| std::f64::consts::TAU / 3.0 * geometry.volume_angstrom3 / shortest.powi(3);
    if count(shortest) > MOST {
        return Err(EngineError::Unsupported(format!(
            "a cell of {:.0} Å³ has some {:.1e} reflections down to d = {shortest:.3} Å, \
             more than {MOST:.0e}; check the cell, the wavelength and the 2θ range",
            geometry.volume_angstrom3,
            count(shortest)
        )));
    }
    let longest = spacing(LOWEST) * growth;
    let down_to = |shortest: f64| {
        let ahead = AHEAD * shortest;
        let is_short = count(ahead) < LONGEST;
        let families = Families::of(
            group,
            cell,
            [shortest, if is_short { ahead } else { shortest }],
        )?;
        let mut found: Vec<_> = (families.all.iter())
            .filter_map(|&(hkl, multiplicity)| {
                let inverse = geometry.q_squared(hkl).sqrt();
                let d = inverse.recip();
                let is_inside = shortest * (1.0 - EDGE) <= d && d <= longest * (1.0 + EDGE);
                (is_inside && wavelength < 2.0 * d).then_some((inverse, hkl, multiplicity))
            })
            .collect();
        found.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
        Ok::<_, EngineError>(found)
    };
    let found = down_to(shortest)?;
    // None is right for data that end before the first, but not for a wavelength that has none.
    let least = 0.5 * wavelength;
    if found.is_empty() && count(least) < MOST && down_to(least)?.is_empty() {
        return Err(EngineError::Unsupported(format!(
            "the wavelength {wavelength} Å is too long for any reflection of the cell"
        )));
    }
    Ok(found
        .into_iter()
        .map(|(_, hkl, multiplicity)| (hkl, multiplicity))
        .unzip())
}

/// The allowed reflections of a space group, one of each family, and their multiplicities. The cell
/// tells only how far the list has to go.
struct Families {
    generator: PreparedReflectionGenerator,
    cell: [f64; 6],
    shortest: f64,
    all: Vec<([i32; 3], usize)>,
}

impl Families {
    /// At least those of `cell` down to `shortest`; new ones go down to `ahead`.
    fn of(
        group: &SpaceGroup,
        cell: [f64; 6],
        [shortest, ahead]: [f64; 2],
    ) -> Result<Arc<Self>, EngineError> {
        // The last used is the last.
        static KNOWN: Mutex<Vec<Arc<Families>>> = Mutex::new(Vec::new());
        let known = || -> MutexGuard<_> { KNOWN.lock().unwrap_or_else(PoisonError::into_inner) };
        let range = |least: f64| ReflectionRange::DSpacing {
            min_angstrom: least,
            max_angstrom: FARTHEST,
        };
        let serves = |own: &Arc<Self>| {
            own.generator.space_group() == group
                && own.shortest * growth(own.cell, &[cell]) <= shortest * (1.0 - EDGE)
        };
        let found = {
            let mut known = known();
            let place = known.iter().rposition(serves);
            place.map(|place| {
                let own = known.remove(place);
                known.push(own.clone());
                own
            })
        };
        if let Some(own) = found {
            // Refuses a cell that is not of the group.
            let none = own.generator.generate(unit_cell(cell), range(FARTHEST));
            return none.map(|_| own).map_err(upstream);
        }
        let generator =
            PreparedReflectionGenerator::new(group.clone(), true, usize::MAX).map_err(upstream)?;
        let all = (generator.generate(unit_cell(cell), range(ahead))).map_err(upstream)?;
        let all = all.into_iter().map(|own| (own.hkl, own.multiplicity));
        let own = Arc::new(Self {
            generator,
            cell,
            shortest: ahead,
            all: all.collect(),
        });
        if own.all.len() as f64 <= LONGEST {
            let mut known = known();
            known.push(own.clone());
            let more = known.len().saturating_sub(KEPT);
            known.drain(..more);
        }
        Ok(own)
    }
}

/// The shortest d-spacing (Å) in `cell` of a reflection below `high` (degrees 2θ) in some cell
/// between `corners`.
pub(crate) fn smallest_spacing(
    cell: [f64; 6],
    corners: &[[f64; 6]],
    wavelength: f64,
    high: f64,
) -> Result<f64, EngineError> {
    let growth = growth(cell, corners);
    if !growth.is_finite() {
        return Err(EngineError::Unsupported(
            "the limits of the cell angles include a cell without a volume".into(),
        ));
    }
    Ok(wavelength / (2.0 * (0.5 * high).to_radians().sin()) / growth)
}

/// How many times longer a d spacing can be in the box of cells between `corners` than in `cell`.
///
/// With G the metric tensor, d'² / d² is at most the largest vᵀG'v / vᵀGv. In units of the lengths
/// of `cell`, that is 1 + ‖G' − G‖ / the smallest eigenvalue of G, whatever the ratio of the axes.
fn growth(cell: [f64; 6], corners: &[[f64; 6]]) -> f64 {
    let range = |values: &dyn Fn(&[f64; 6]) -> f64| {
        let values = corners.iter().map(values);
        values.fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], v| {
            [low.min(v), high.max(v)]
        })
    };
    let cosine = |angle: f64| angle.to_radians().cos();
    let lengths: [_; 3] = std::array::from_fn(|i| range(&|corner| corner[i] / cell[i]));
    let mut change = [[0.0; 3]; 3];
    for (i, row) in change.iter_mut().enumerate() {
        for (j, change) in row.iter_mut().enumerate() {
            let angle = 6 - i - j;
            let (now, cosines) = match i == j {
                true => (1.0, [1.0; 2]),
                false => (cosine(cell[angle]), range(&|corner| cosine(corner[angle]))),
            };
            for a in lengths[i] {
                for b in lengths[j] {
                    for c in cosines {
                        *change = f64::max(*change, (a * b * c - now).abs());
                    }
                }
            }
        }
    }
    // The largest sum of a row bounds the norm.
    let norm = change.map(|row| row.iter().sum()).into_iter();
    let norm = norm.fold(0.0, f64::max);
    let least = least_eigenvalue([cell[3], cell[4], cell[5]].map(cosine));
    match least > 0.0 {
        true => (1.0 + norm / least).sqrt(),
        false => f64::INFINITY,
    }
}

/// Of the matrix with ones on the diagonal and these beside it (O. K. Smith, Commun. ACM 4
/// (1961) 168).
fn least_eigenvalue(beside: [f64; 3]) -> f64 {
    let p = (beside.iter().map(|c| c * c).sum::<f64>() / 3.0).sqrt();
    if p == 0.0 {
        return 1.0;
    }
    let r = beside.iter().product::<f64>() / p.powi(3);
    let turn = r.clamp(-1.0, 1.0).acos() / 3.0;
    1.0 + 2.0 * p * (turn + std::f64::consts::TAU / 3.0).cos()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn triclinic() -> SpaceGroup {
        let cif = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/engine/data/oblique.cif");
        let phase = crate::engine::Phase::from_cif("g", cif.as_ref()).unwrap();
        phase.structure.space_group
    }

    fn squared(cell: [f64; 6], hkl: [i32; 3]) -> f64 {
        unit_cell(cell).geometry().unwrap().q_squared(hkl)
    }

    /// The corners of the box within 1 % and 1° of a cell.
    fn around(cell: [f64; 6]) -> Vec<[f64; 6]> {
        let corner = |mask: usize| {
            std::array::from_fn(|i| {
                let sign = if mask & (1 << i) == 0 { -1.0 } else { 1.0 };
                match i < 3 {
                    true => cell[i] * (1.0 + 0.01 * sign),
                    false => cell[i] + sign,
                }
            })
        };
        (0..64).map(corner).collect()
    }

    const CELLS: [[f64; 6]; 4] = [
        [5.0, 6.0, 7.0, 90.0, 90.0, 90.0],
        [4.0, 5.0, 150.0, 90.0, 97.0, 90.0],
        [5.0, 6.0, 7.0, 82.0, 97.0, 108.0],
        [5.0, 5.2, 90.0, 65.0, 70.0, 55.0],
    ];

    #[test]
    fn no_spacing_in_the_box_grows_by_more_than_the_bound() {
        for cell in CELLS {
            let corners = around(cell);
            let bound = growth(cell, &corners);
            let mut most: f64 = 0.0;
            for corner in &corners {
                for n in 0..11 * 11 * 11 {
                    let hkl = [n % 11 - 5, n / 11 % 11 - 5, n / 121 - 5];
                    if hkl != [0; 3] {
                        most = most.max(squared(cell, hkl) / squared(*corner, hkl));
                    }
                }
            }
            assert!(most.sqrt() <= bound, "{cell:?}: {} {bound}", most.sqrt());
            // Not so far above that candidates abound.
            assert!(bound < 1.2, "{cell:?}: {bound}");
        }
    }

    #[test]
    fn the_least_eigenvalue_is_that_of_the_matrix() {
        for cell in CELLS {
            let beside @ [x, y, z] = [cell[3], cell[4], cell[5]].map(|a| a.to_radians().cos());
            let m = 1.0 - least_eigenvalue(beside);
            let determinant = m * m * m + 2.0 * x * y * z - m * (x * x + y * y + z * z);
            assert!(determinant.abs() < 1.0e-14, "{determinant}");
            // Positive semidefinite after it is taken away, so none is smaller.
            for c in beside {
                assert!(m * m - c * c >= -1.0e-14);
            }
        }
    }

    /// Against every index there can be.
    #[test]
    fn a_long_cell_has_all_its_reflections() {
        let group = triclinic();
        let cell = [4.0, 5.0, 150.0, 90.0, 97.0, 90.0];
        let (hkl, multiplicity) = reflections(&group, cell, &[cell], 0.7, 50.0).unwrap();
        assert!(multiplicity.iter().all(|&m| m == 2));
        let shortest = 0.7 / (2.0 * 25.0_f64.to_radians().sin());
        let limit = shortest.powi(-2);
        let (h, k, l) = (6, 7, 182);
        let mut all = 0;
        for h in -h..=h {
            for k in -k..=k {
                for l in -l..=l {
                    all += usize::from([h, k, l] != [0; 3] && squared(cell, [h, k, l]) <= limit);
                }
            }
        }
        assert_eq!(2 * hkl.len(), all);
        let wider = reflections(&group, cell, &around(cell), 0.7, 50.0).unwrap();
        assert!(wider.0.len() < 2 * hkl.len(), "{}", wider.0.len());
    }

    /// Whether the list was made for this cell or for another before it.
    #[test]
    fn a_list_known_from_another_cell_gives_the_same_reflections() {
        let group = triclinic();
        for (n, cell) in CELLS.into_iter().take(3).enumerate() {
            for (step, high) in [(0.0, 60.0), (0.3, 60.0), (-0.3, 57.0), (3.0, 63.0)] {
                let cell = cell.map(|v| v * (1.0 + 1.0e-2 * step));
                let (hkl, multiplicity) = reflections(&group, cell, &[cell], 0.9, high).unwrap();
                let range = ReflectionRange::DSpacing {
                    min_angstrom: smallest_spacing(cell, &[cell], 0.9, high).unwrap(),
                    max_angstrom: FARTHEST,
                };
                let fresh = PreparedReflectionGenerator::new(group.clone(), true, usize::MAX)
                    .unwrap()
                    .generate(unit_cell(cell), range)
                    .unwrap();
                let fresh: Vec<_> = fresh.iter().map(|r| (r.hkl, r.multiplicity)).collect();
                let own: Vec<_> = hkl.into_iter().zip(multiplicity).collect();
                assert_eq!(own, fresh, "{n} {step}");
                assert!(own.len() > 100);
            }
        }
    }

    #[test]
    fn data_may_end_before_the_first_reflection_but_there_must_be_one() {
        let cell = CELLS[0];
        let below = |wavelength, high| {
            reflections(&triclinic(), cell, &around(cell), wavelength, high)
                .map(|(hkl, _)| hkl.len())
                .map_err(|error| error.to_string())
        };
        assert_eq!(below(1.5, 5.0), Ok(0));
        assert!(below(1.5, 15.0).unwrap() > 0);
        let error = below(15.0, 5.0).unwrap_err();
        assert!(error.contains("15 Å is too long"), "{error}");
    }

    #[test]
    fn a_cell_of_absurd_size_is_refused() {
        let group = triclinic();
        let cell = [500.0, 500.0, 500.0, 90.0, 90.0, 90.0];
        let error = reflections(&group, cell, &[cell], 0.7, 50.0).unwrap_err();
        assert!(error.to_string().contains("check the cell"), "{error}");
    }
}
