use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::ops::Range;

use hrpd_engine::{DEFAULT_U_ISO, Phase, Setup};

use crate::data::cell;
use crate::geometry::{Cell, Vector, waves};
use crate::{Observed, SearchError, Sum};

pub type Complex = [f64; 2];

/// The images with the same hR: together they give `cosine` cos 2πhRx + `sine` sin 2πhRx.
struct Term {
    index: [i32; 3],
    cosine: Complex,
    sine: Complex,
}

/// What the reflection of a row adds to an observation.
struct Part {
    observation: usize,
    row: usize,
    sum: Sum,
    factor: f64,
}

/// Everything of the structure factors that does not change with the positions.
pub struct Scattering {
    /// By reflection, its part of `terms`.
    rows: Vec<Range<usize>>,
    parts: Vec<Part>,
    terms: Vec<Term>,
    /// By atom and row, with occupancy and displacement: f₀ + f′ or b′, and f″ or b″.
    amplitudes: Vec<Vec<Complex>>,
    reach: usize,
    pub warnings: Vec<String>,
}

fn terms(hkl: [i32; 3], cell: &Cell) -> Vec<Term> {
    let mut list: Vec<Term> = Vec::new();
    for operation in &cell.operations {
        let turned: [i32; 3] = std::array::from_fn(|j| {
            (0..3)
                .map(|i| hkl[i] * operation.exact.rotation()[i][j])
                .sum()
        });
        let shift: f64 = (0..3)
            .map(|i| f64::from(hkl[i]) * operation.translation[i])
            .sum();
        let (sine, cosine) = (TAU * shift).sin_cos();
        // e^(iθ) = cos θ + i sin θ, and for the opposite index the sine changes its sign.
        let sign = if turned < [0; 3] { -1.0 } else { 1.0 };
        let index = turned.map(|i| i * sign as i32);
        let at = list.iter().position(|term| term.index == index);
        let at = at.unwrap_or_else(|| {
            list.push(Term {
                index,
                cosine: [0.0; 2],
                sine: [0.0; 2],
            });
            list.len() - 1
        });
        let term = &mut list[at];
        term.cosine = [term.cosine[0] + cosine, term.cosine[1] + sine];
        term.sine = [term.sine[0] - sign * sine, term.sine[1] + sign * cosine];
    }
    let some = |v: Complex| v[0].hypot(v[1]) > 1.0e-9;
    list.retain(|term| some(term.cosine) || some(term.sine));
    list
}

impl Scattering {
    /// `phase` is one of `setup`, and `shares` is the part of an atom that each operation gives.
    pub fn new(
        setup: &Setup,
        phase: &Phase,
        observed: &[Observed],
        symmetry: &Cell,
        shares: &[f64],
    ) -> Result<Self, SearchError> {
        let geometry = cell(phase)?;
        let (mut rows, mut list, mut s) = (Vec::new(), Vec::new(), Vec::new());
        let (mut parts, mut row_of) = (Vec::new(), BTreeMap::new());
        for (observation, own) in observed.iter().enumerate() {
            for reflection in &own.reflections {
                let row = *row_of.entry(reflection.hkl).or_insert_with(|| {
                    let from = list.len();
                    list.extend(terms(reflection.hkl, symmetry));
                    rows.push(from..list.len());
                    s.push(0.5 * geometry.q_squared(reflection.hkl).sqrt());
                    rows.len() - 1
                });
                parts.push(Part {
                    observation,
                    row,
                    sum: own.sum,
                    factor: reflection.factor,
                });
            }
        }
        // The engine has nothing to say where nothing is asked.
        let (bare, warnings) = match s[..] {
            [] => (Vec::new(), Vec::new()),
            _ => {
                let found = hrpd_engine::amplitudes(setup, &phase.name, &s)?;
                (found.values, found.warnings)
            }
        };
        let amplitudes = (phase.sites().iter().zip(shares).enumerate())
            .map(|(atom, (site, share))| {
                let u = site.u_iso.unwrap_or(DEFAULT_U_ISO);
                let part = site.occupancy * share;
                (bare.iter().zip(&s))
                    .map(|(row, s)| {
                        row[atom].map(|f| f * part * (-2.0 * TAU * TAU * u * s * s).exp())
                    })
                    .collect()
            })
            .collect();
        let most = list
            .iter()
            .flat_map(|term| term.index)
            .map(i32::unsigned_abs);
        Ok(Self {
            reach: most.max().unwrap_or(0) as usize + 1,
            rows,
            parts,
            terms: list,
            amplitudes,
            warnings,
        })
    }

    pub fn rows(&self) -> usize {
        self.rows.len()
    }

    /// The sums over the images of an atom at `xyz`, by row, without its amplitude.
    pub fn atom(&self, xyz: Vector, tables: &mut Vec<Complex>, out: &mut Vec<Complex>) {
        tables.resize(3 * self.reach, [0.0; 2]);
        for (x, table) in xyz.into_iter().zip(tables.chunks_exact_mut(self.reach)) {
            waves(x, table);
        }
        let (x, rest) = tables.split_at(self.reach);
        let (y, z) = rest.split_at(self.reach);
        let wave = |table: &[Complex], n: i32| {
            let [cosine, sine] = table[n.unsigned_abs() as usize];
            [cosine, if n < 0 { -sine } else { sine }]
        };
        let times = |a: Complex, b: Complex| [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
        out.clear();
        out.extend(self.rows.iter().map(|row| {
            let mut sum = [0.0; 2];
            for term in &self.terms[row.clone()] {
                let [h, k, l] = term.index;
                let [cosine, sine] = times(times(wave(x, h), wave(y, k)), wave(z, l));
                sum[0] += term.cosine[0] * cosine + term.sine[0] * sine;
                sum[1] += term.cosine[1] * cosine + term.sine[1] * sine;
            }
            sum
        }));
    }

    /// Adds `factor` times an atom to the structure factors of the real and of the imaginary
    /// amplitudes.
    pub fn add(&self, atom: usize, factor: f64, sums: &[Complex], total: &mut [[Complex; 2]]) {
        for ((total, sum), amplitude) in total.iter_mut().zip(sums).zip(&self.amplitudes[atom]) {
            for (total, amplitude) in total.iter_mut().zip(amplitude) {
                total[0] += factor * amplitude * sum[0];
                total[1] += factor * amplitude * sum[1];
            }
        }
    }

    /// The calculated value of every observation, with |F|² the mean of a Friedel pair: the cross
    /// terms of the real and imaginary amplitudes cancel in it.
    pub fn intensities(&self, total: &[[Complex; 2]], out: &mut [f64]) {
        out.fill(0.0);
        for part in &self.parts {
            let [real, imaginary] = total[part.row];
            let square =
                real[0].powi(2) + real[1].powi(2) + imaginary[0].powi(2) + imaginary[1].powi(2);
            out[part.observation] += part.factor
                * match part.sum {
                    Sum::Intensities => square,
                    Sum::Amplitudes => square.sqrt(),
                };
        }
    }
}
