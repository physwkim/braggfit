//! The density of the magnetic moment along one direction. A reflection shows the part of the
//! moments across its scattering vector alone: the part along it is that of the model.

use std::f64::consts::TAU;

use crate::magnetic::{Complex64, Domain};

use super::{
    Density, MapOf, Motion, Place, Synthesis, Target, Term, Terms, determinant, extrema, in_esds,
    is_one_place, phase_labels, unsupported,
};
use crate::engine::EngineError;
use crate::engine::bragg::Reflection;
use crate::engine::harmonics::Metric;
use crate::engine::model::Params;
use crate::engine::modulated::Waves;
use crate::engine::pattern::{COORDINATE_TOLERANCE, Extracted, Model};

/// Of a cell of the phase, along each axis.
const MOST_CELLS: usize = 12;
/// A third written as 0.333 is a third.
const WHOLE: f64 = 2.0e-3;

/// The amplitude across the scattering vector in parts of that of the model.
struct Measured {
    q: [f64; 3],
    d: f64,
    amplitude: Option<f64>,
    /// The amplitude in its esds.
    sigmas: Option<f64>,
}

/// The direction of the map in parts of a, b and c, and what the moment along it is.
struct Along {
    axis: [f64; 3],
    row: [f64; 3],
}

impl Along {
    fn new(axis: [f64; 3], metric: &Metric) -> Option<Self> {
        let row: [f64; 3] =
            std::array::from_fn(|i| (0..3).map(|j| metric.direct[i][j] * axis[j]).sum());
        let square: f64 = (0..3).map(|i| axis[i] * row[i]).sum();
        let is_direction = square.is_finite() && square > 0.0;
        is_direction.then(|| Self {
            axis,
            row: row.map(|v| v / square.sqrt()),
        })
    }

    /// Of a moment in parts of a, b and c.
    fn of(&self, moment: [Complex64; 3]) -> Complex64 {
        moment.iter().zip(self.row).map(|(m, row)| m * row).sum()
    }
}

/// How many cells along each axis until all waves come back.
fn cells(waves: &[[f64; 3]]) -> Option<[usize; 3]> {
    let mut cells = [1; 3];
    for (i, cells) in cells.iter_mut().enumerate() {
        *cells = (1..=MOST_CELLS).find(|&n| {
            let is_whole = |k: &[f64; 3]| {
                let turns = n as f64 * k[i];
                (turns - turns.round()).abs() < WHOLE
            };
            waves.iter().all(is_whole)
        })?;
    }
    Some(cells)
}

fn is_whole(q: [f64; 3]) -> bool {
    q.iter().all(|c| (c - c.round()).abs() < 1.0e-4)
}

impl Model<'_> {
    pub(super) fn moment_density(
        &self,
        name: &str,
        list: &[Reflection],
        extracted: &[Extracted],
        params: &Params,
        wanted: &Synthesis,
        along: Option<[f64; 3]>,
    ) -> Result<Density, EngineError> {
        let refuse = |why: &str| unsupported(format!("no moment density of {name}: {why}"));
        let p = self.phase_named(name)?;
        let phase = &self.phases[p];
        if wanted.kind.is_patterson() {
            return Err(refuse("a Patterson map is one of what scatters"));
        }
        let rotations = match &phase.waves {
            Some(Waves::Magnetic(own)) => &own.rotations,
            Some(Waves::Modulated(_)) => {
                return Err(refuse("a modulated structure has no cell that repeats"));
            }
            None => return Err(refuse("it has no magnetic structure")),
        };
        if phase.extracted || phase.fixed.is_some() || extracted.iter().any(|r| r.phase == name) {
            return Err(refuse(
                "its intensities are extracted or a list; a fit of the structure is needed",
            ));
        }
        let now = (self.waves(p, params)?).ok_or_else(|| refuse("it has no magnetic structure"))?;
        let cell = self.cell(p, params)?;
        let metric = Metric::new(cell);
        let edges = [0, 1, 2].map(|i| cell[i]);
        let waves = now.waves();
        for (n, a) in waves.iter().enumerate() {
            let same = |b: &[f64; 3]| {
                [1.0, -1.0]
                    .iter()
                    .any(|sign| is_whole([0, 1, 2].map(|i| a[i] + sign * b[i])))
            };
            if waves[..n].iter().any(same) {
                return Err(refuse("two of its propagation vectors are one"));
            }
        }
        let cells = cells(waves).ok_or_else(|| {
            refuse(&format!(
                "its moments do not repeat within {MOST_CELLS} cells"
            ))
        })?;

        let moments = now.filled();
        let along = match along {
            Some(axis) => axis,
            None => largest(&moments, edges, &metric).ok_or_else(|| refuse("it has no moments"))?,
        };
        let along = Along::new(along, &metric)
            .ok_or_else(|| refuse("the direction is three numbers that are not all 0"))?;

        let flips = self
            .terms
            .list()
            .is_some_and(|list| list.flipping.is_some());
        let measured: Vec<Measured> = match flips {
            true => (self.flipped(p, params)?.into_iter())
                .map(|own| Measured {
                    q: own.hkl,
                    d: own.d,
                    amplitude: own.amplitude,
                    sigmas: (own.amplitude.zip(own.esd)).map(|(own, esd)| own.abs() / esd),
                })
                .collect(),
            false => (list.iter())
                .filter(|r| r.phase == name && r.magnetic)
                .map(|r| Measured {
                    q: r.hkl,
                    d: r.d,
                    amplitude: amplitude(r),
                    sigmas: r.observed.zip(r.esd).map(|(own, esd)| in_esds(own, esd)),
                })
                .collect(),
        };
        let [fo, fc] = wanted.kind.weights();
        let (mut terms, mut unmeasured): (Vec<Term>, _) = (Vec::new(), Vec::new());
        let mut range = [f64::INFINITY, 0.0f64];
        let (mut reflections, mut weak) = (0, 0);
        for own in (measured.iter()).filter(|own| wanted.has(own.d)) {
            let Some(ratio) = own.amplitude else {
                unmeasured.push(own.d);
                continue;
            };
            if wanted.is_weak(own.sigmas)? {
                weak += 1;
                continue;
            }
            for rotation in rotations {
                let q: [f64; 3] = std::array::from_fn(|j| {
                    (0..3).map(|i| own.q[i] * f64::from(rotation[i][j])).sum()
                });
                let of = |sign: f64| {
                    let on = |k: &[f64; 3]| is_whole([0, 1, 2].map(|i| sign * q[i] - k[i]));
                    waves.iter().position(on).map(|wave| (wave, sign))
                };
                // The other arms of a star are domains of their own.
                let Some((wave, sign)) = of(1.0).or_else(|| of(-1.0)) else {
                    continue;
                };
                let q = q.map(|c| sign * c);
                let Some(whole) = now.coefficient(wave, q, &Domain::FIRST) else {
                    continue;
                };
                let whole: [Complex64; 3] = std::array::from_fn(|i| whole[i] / edges[i]);
                let along_q: Complex64 = q.iter().zip(whole).map(|(h, m)| *h * m).sum();
                let square = metric.q_squared(q).0;
                let raised = metric.q_squared_by_index(q).map(|c| 0.5 * c);
                let across: [Complex64; 3] =
                    std::array::from_fn(|i| whole[i] - along_q * raised[i] / square);
                let value = (fo + fc) * along.of(whole) + fo * (ratio - 1.0) * along.of(across);
                let hkl = std::array::from_fn(|i| (q[i] * cells[i] as f64).round() as i32);
                terms.push((hkl, value, None));
            }
            reflections += 1;
            range = [range[0].min(own.d), range[1].max(own.d)];
        }
        if terms.is_empty() {
            return Err(refuse(match weak {
                0 => "no magnetic reflection in this range of d is on measured points",
                _ => "no magnetic reflection is strong enough",
            }));
        }

        let steps = (0..cells.iter().product()).map(|n: usize| {
            let [a, b, _] = cells;
            [n % a, n / a % b, n / (a * b)].map(|n| n as f64)
        });
        let steps: Vec<[f64; 3]> = steps.collect();
        let mut sums = [0.0; 2];
        for (own, occupancy) in &moments {
            for step in &steps {
                let own: f64 = (own.moments.iter().zip(waves))
                    .map(|(moment, k)| {
                        let turns: f64 = (0..3).map(|i| k[i] * step[i]).sum();
                        let parts = std::array::from_fn(|i| {
                            Complex64::new(moment.real[i], moment.imaginary[i]) / edges[i]
                        });
                        (along.of(parts) * Complex64::cis(-TAU * turns)).re
                    })
                    .sum();
                sums[usize::from(own < 0.0)] += occupancy * own;
            }
        }
        let volume = determinant(&metric.direct).sqrt();
        let is_uniform = now.uniform().is_some();
        let mean = match is_uniform {
            true => (fo + fc) * (sums[0] + sums[1]) / (volume * steps.len() as f64),
            false => 0.0,
        };
        let identity = Motion {
            rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            shift: [0.0; 3],
        };
        let terms = Terms::new(&terms, &[identity], mean, volume);

        let images = (phase.lattice.space_group())
            .expand_sites(&self.coordinates(p, params)?, COORDINATE_TOLERANCE)
            .map_err(crate::engine::upstream)?;
        let labels = phase_labels(self, p);
        let mut atoms: Vec<Target> = Vec::new();
        for (&i, xyz) in images.source_site.iter().zip(&images.fractional_xyz) {
            for step in &steps {
                let place = std::array::from_fn(|a| (xyz[a] + step[a]) / cells[a] as f64);
                atoms.push((labels[i].clone(), place));
            }
        }
        // What the peaks are measured from: the atoms with a moment.
        let carries = |place: [f64; 3]| {
            let place = std::array::from_fn(|a| place[a] * cells[a] as f64);
            moments
                .iter()
                .any(|(own, _)| is_one_place(own.position, place))
        };
        let targets: Vec<Target> = (atoms.iter())
            .filter(|own| carries(own.1))
            .cloned()
            .collect();

        let mut whole = cell;
        for (edge, n) in whole.iter_mut().zip(cells) {
            *edge *= n as f64;
        }
        let metric = Metric::new(whole);
        let (size, values) = terms.drawn(&metric, range[0], wanted.step)?;
        let place = Place {
            metric,
            motions: vec![identity],
        };
        let candidates = extrema(&values, size, mean);
        let mut peaks = place.peaks(&terms, &candidates, size, &targets, wanted.peaks);
        place.neighbours(&mut peaks);
        Ok(Density {
            of: MapOf::Moment {
                along: Some(along.axis),
            },
            kind: wanted.kind,
            cell: whole,
            cells,
            unit: "μB",
            size,
            mean,
            rms: terms.rms(),
            reflections,
            unmeasured: unmeasured.iter().filter(|d| **d > range[0]).count(),
            weak,
            d: range,
            peaks,
            values,
            scattering: sums,
            terms,
            atoms,
        })
    }
}

/// √(Io / Ic); that of the model where that has nothing.
fn amplitude(own: &Reflection) -> Option<f64> {
    if own.measured < 0.5 {
        return None;
    }
    match own.calculated > 0.0 {
        true => own
            .observed
            .map(|observed| (observed.max(0.0) / own.calculated).sqrt()),
        false => Some(1.0),
    }
}

/// The direction of the largest moment in parts of a, b and c, its largest part 1.
fn largest(
    moments: &[(crate::magnetic::Filled, f64)],
    edges: [f64; 3],
    metric: &Metric,
) -> Option<[f64; 3]> {
    let all = moments.iter().flat_map(|(own, _)| &own.moments);
    let all = all.flat_map(|own| [own.real, own.imaginary]);
    let sized = all.map(|own| {
        let own: [f64; 3] = std::array::from_fn(|i| own[i] / edges[i]);
        let square: f64 = (0..3)
            .map(|i| {
                (0..3)
                    .map(|j| own[i] * metric.direct[i][j] * own[j])
                    .sum::<f64>()
            })
            .sum();
        (own, square)
    });
    // The first of equal ones, whatever rounding makes of them.
    let (own, square) = sized.fold(([0.0; 3], 0.0), |best: ([f64; 3], f64), own| {
        if own.1 > best.1 * (1.0 + 1.0e-9) {
            own
        } else {
            best
        }
    });
    let most = own.iter().fold(0.0f64, |most, v| {
        if v.abs() > most.abs() * (1.0 + 1.0e-9) {
            *v
        } else {
            most
        }
    });
    // Rounding to what is written leaves the direction as it is and the numbers short.
    (square > 1.0e-12).then(|| own.map(|v| (v / most * 1.0e9).round() / 1.0e9 + 0.0))
}
