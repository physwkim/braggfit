use std::f64::consts::TAU;

use hrpd_engine::{FormFactor, Phase, Radiation, ScatteringLength, form_factor};
use phasesmith_crystallography::{PreparedNeutronScattering, PreparedXrayScattering};

use crate::data::cell;
use crate::geometry::{Cell, Vector, waves};
use crate::{Observed, SearchError, input, upstream};

pub type Complex = [f64; 2];

/// Å² of an atom without a displacement of its own.
const USUAL_U: f64 = 0.0127;

/// The images with the same hR: together they give `cosine` cos 2πhRx + `sine` sin 2πhRx.
struct Term {
    index: [i32; 3],
    cosine: Complex,
    sine: Complex,
}

struct Row {
    observation: usize,
    factor: f64,
    terms: std::ops::Range<usize>,
}

/// Everything of the structure factors that does not change with the positions.
pub struct Scattering {
    rows: Vec<Row>,
    terms: Vec<Term>,
    /// By atom and row, with occupancy and displacement: f₀ + f′ or b′, and f″ or b″.
    amplitudes: Vec<Vec<Complex>>,
    reach: usize,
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

/// f₀ of a table given for one atom. Between two entries a straight line will do for a search.
fn given(factor: &FormFactor, s: f64) -> Option<f64> {
    match factor {
        FormFactor::Gaussians { terms, constant } => {
            Some((terms.iter()).fold(*constant, |sum, [a, b]| sum + a * (-b * s * s).exp()))
        }
        FormFactor::Table(pairs) => pairs.windows(2).find_map(|pair| {
            let ([a, f], [b, g]) = (pair[0], pair[1]);
            (a <= s && s <= b && a < b).then(|| f + (g - f) * (s - a) / (b - a))
        }),
    }
}

impl Scattering {
    /// `shares` is the part of an atom that each operation gives.
    pub fn new(
        phase: &Phase,
        radiation: Radiation,
        observed: &[Observed],
        symmetry: &Cell,
        shares: &[f64],
    ) -> Result<Self, SearchError> {
        let geometry = cell(phase)?;
        let (mut rows, mut list, mut s) = (Vec::new(), Vec::new(), Vec::new());
        for (observation, own) in observed.iter().enumerate() {
            for reflection in &own.reflections {
                let from = list.len();
                list.extend(terms(reflection.hkl, symmetry));
                rows.push(Row {
                    observation,
                    factor: reflection.factor,
                    terms: from..list.len(),
                });
                s.push(0.5 * geometry.q_squared(reflection.hkl).sqrt());
            }
        }
        let mut amplitudes = Vec::new();
        for (site, share) in phase.sites().iter().zip(shares) {
            let name = format!("{}/{}", phase.name, site.label);
            let bare: Vec<Complex> = match radiation {
                Radiation::Neutron => {
                    let length = match phase.lengths.get(&site.label) {
                        Some(own) => *own,
                        None => {
                            let table = PreparedNeutronScattering::new([&site.element]);
                            let found = table.and_then(|table| table.evaluate(&[0.0]));
                            let found = found.map_err(|error| {
                                input(format!(
                                    "no scattering length of {name} in the table ({error}); give \
                                     it with the phase"
                                ))
                            })?;
                            ScatteringLength::from(found.real[0])
                        }
                    };
                    vec![[length.real, length.imaginary.abs()]; s.len()]
                }
                Radiation::XRay { .. } => {
                    let electrons = match phase.form_factors.get(&site.label) {
                        Some(own) => (s.iter().map(|&s| given(own, s)).collect::<Option<Vec<_>>>())
                            .ok_or_else(|| {
                                input(format!(
                                    "the form factor of {name} does not reach every reflection"
                                ))
                            })?,
                        None => {
                            let key = form_factor(&site.element, None).ok_or_else(|| {
                                input(format!("no X-ray form factor of {name} in the table"))
                            })?;
                            let table = PreparedXrayScattering::new([key]).map_err(upstream)?;
                            table.evaluate(&s).map_err(upstream)?.real
                        }
                    };
                    let resonant = phase.anomalous.sites.get(&site.label);
                    let [f1, f2] = resonant
                        .and_then(|own| own.first().copied())
                        .unwrap_or_default();
                    electrons.into_iter().map(|f| [f + f1, f2]).collect()
                }
            };
            let u = site.u_iso.unwrap_or(USUAL_U);
            let part = site.occupancy * share;
            amplitudes.push(
                (bare.into_iter().zip(&s))
                    .map(|(f, s)| f.map(|f| f * part * (-2.0 * TAU * TAU * u * s * s).exp()))
                    .collect(),
            );
        }
        let most = list
            .iter()
            .flat_map(|term| term.index)
            .map(i32::unsigned_abs);
        Ok(Self {
            reach: most.max().unwrap_or(0) as usize + 1,
            rows,
            terms: list,
            amplitudes,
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
            for term in &self.terms[row.terms.clone()] {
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
        for (row, [real, imaginary]) in self.rows.iter().zip(total) {
            let square =
                real[0].powi(2) + real[1].powi(2) + imaginary[0].powi(2) + imaginary[1].powi(2);
            out[row.observation] += row.factor * square;
        }
    }
}
