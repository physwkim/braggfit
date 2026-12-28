use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::ops::Range;

use fearless_simd::{Level, dispatch, f64x8, prelude::*};
use hrpd_engine::{DEFAULT_U_ISO, Phase, Setup};

use crate::data::cell;
use crate::geometry::{Cell, Vector, waves};
use crate::{Observed, SearchError, Sum};

pub type Complex = [f64; 2];

const LANES: usize = 8;
type Lanes = [f64; LANES];

/// The sums over the images of an atom for [`LANES`] rows: real and imaginary part.
pub type Sums = [Lanes; 2];
/// The structure factors of [`LANES`] rows: both parts of that of the real amplitudes, and of that
/// of the imaginary ones.
pub type Total = [Lanes; 4];

/// |F|² of a row, the mean of a Friedel pair: the cross terms of the real and imaginary
/// amplitudes cancel in it.
pub fn square(total: &[Total], row: usize) -> f64 {
    let (own, lane) = (&total[row / LANES], row % LANES);
    own[0][lane].powi(2) + own[1][lane].powi(2) + own[2][lane].powi(2) + own[3][lane].powi(2)
}

/// The images with the same hR: together they give `cosine` cos 2πhRx + `sine` sin 2πhRx.
struct Term {
    index: [i32; 3],
    cosine: Complex,
    sine: Complex,
}

/// One term of each of [`LANES`] rows, or nothing where a row has no more.
struct Column {
    /// The places in [`Tables`].
    across: [u32; LANES],
    along: [u32; LANES],
    cosine: [Lanes; 2],
    sine: [Lanes; 2],
}

/// The waves of an atom, from the most negative index on.
#[derive(Default)]
pub struct Tables {
    single: [Vec<Complex>; 3],
    /// Of h from 0 on and k together, k the faster.
    across: Vec<Complex>,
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
    /// By reflection as it came, its row: those with as many terms stand together.
    places: Vec<usize>,
    parts: Vec<Part>,
    /// By [`LANES`] rows, their part of `columns`.
    blocks: Vec<Range<usize>>,
    columns: Vec<Column>,
    /// By atom and row, with occupancy and displacement: f₀ + f′ or b′, and f″ or b″.
    amplitudes: Vec<Vec<[Lanes; 2]>>,
    /// By axis, one more than the highest index.
    reach: [usize; 3],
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

/// By [`LANES`] rows, with their parts of the columns.
fn columns(rows: &[&[Term]], reach: [usize; 3]) -> (Vec<Range<usize>>, Vec<Column>) {
    let signed = |n: i32, axis: usize| (n + reach[axis] as i32 - 1) as usize;
    let (mut blocks, mut columns) = (Vec::new(), Vec::new());
    for own in rows.chunks(LANES) {
        let from = columns.len();
        for at in 0..own.iter().map(|row| row.len()).max().unwrap_or(0) {
            let mut column = Column {
                across: [0; LANES],
                along: [0; LANES],
                cosine: [[0.0; LANES]; 2],
                sine: [[0.0; LANES]; 2],
            };
            for (lane, term) in (own.iter().enumerate())
                .filter_map(|(lane, row)| row.get(at).map(|term| (lane, term)))
            {
                // No index has a negative h.
                let [h, k, l] = term.index;
                column.across[lane] = (h as usize * (2 * reach[1] - 1) + signed(k, 1)) as u32;
                column.along[lane] = signed(l, 2) as u32;
                for part in 0..2 {
                    column.cosine[part][lane] = term.cosine[part];
                    column.sine[part][lane] = term.sine[part];
                }
            }
            columns.push(column);
        }
        blocks.push(from..columns.len());
    }
    (blocks, columns)
}

#[inline(always)]
fn times(a: Complex, b: Complex) -> Complex {
    [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]
}

// `map` of an array is not inlined into the instruction set of its caller.
#[inline(always)]
fn gather<S: Simd>(simd: S, table: &[Complex], places: &[u32; LANES]) -> [f64x8<S>; 2] {
    let mut own = [[0.0; LANES]; 2];
    for lane in 0..LANES {
        let [cosine, sine] = table[places[lane] as usize];
        own[0][lane] = cosine;
        own[1][lane] = sine;
    }
    [
        f64x8::from_slice(simd, &own[0]),
        f64x8::from_slice(simd, &own[1]),
    ]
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
        let (mut rows, mut s) = (Vec::new(), Vec::new());
        let (mut parts, mut row_of) = (Vec::new(), BTreeMap::new());
        for (observation, own) in observed.iter().enumerate() {
            for reflection in &own.reflections {
                let row = *row_of.entry(reflection.hkl).or_insert_with(|| {
                    rows.push(terms(reflection.hkl, symmetry));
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
        let mut order: Vec<usize> = (0..rows.len()).collect();
        order.sort_by_key(|&row: &usize| rows[row].len());
        let mut places = vec![0; rows.len()];
        for (place, &row) in order.iter().enumerate() {
            places[row] = place;
        }
        for part in &mut parts {
            part.row = places[part.row];
        }
        let amplitudes = (phase.sites().iter().zip(shares).enumerate())
            .map(|(atom, (site, share))| {
                let u = site.u_iso.unwrap_or(DEFAULT_U_ISO);
                let part = site.occupancy * share;
                let mut blocks = vec![[[0.0; LANES]; 2]; order.len().div_ceil(LANES)];
                for (place, &row) in order.iter().enumerate() {
                    let s = s[row];
                    let own = bare[row][atom];
                    for (lanes, f) in blocks[place / LANES].iter_mut().zip(own) {
                        lanes[place % LANES] = f * part * (-2.0 * TAU * TAU * u * s * s).exp();
                    }
                }
                blocks
            })
            .collect();
        let reach = std::array::from_fn(|axis| {
            let terms = rows.iter().flatten();
            let most = terms.map(|term| term.index[axis].unsigned_abs()).max();
            most.unwrap_or(0) as usize + 1
        });
        let ordered: Vec<&[Term]> = order.iter().map(|&row| &rows[row][..]).collect();
        let (blocks, columns) = columns(&ordered, reach);
        Ok(Self {
            reach,
            places,
            parts,
            blocks,
            columns,
            amplitudes,
            warnings,
        })
    }

    pub fn nothing(&self) -> Vec<Total> {
        vec![[[0.0; LANES]; 4]; self.blocks.len()]
    }

    /// The row of the reflection that came as number `reflection`, each being counted once.
    pub fn row(&self, reflection: usize) -> usize {
        self.places[reflection]
    }

    /// The sums over the images of an atom at `xyz`, by row, without its amplitude.
    pub fn atom(&self, xyz: Vector, tables: &mut Tables, out: &mut Vec<Sums>) {
        for ((x, table), reach) in xyz.into_iter().zip(&mut tables.single).zip(self.reach) {
            table.resize(2 * reach - 1, [0.0; 2]);
            waves(x, &mut table[reach - 1..]);
            for n in 1..reach {
                let [cosine, sine] = table[reach - 1 + n];
                table[reach - 1 - n] = [cosine, -sine];
            }
        }
        out.resize(self.blocks.len(), [[0.0; LANES]; 2]);
        dispatch!(Level::new(), simd => self.atom_with(simd, tables, out));
    }

    /// Without fused operations, so that every instruction set gives the same bits.
    #[inline(always)]
    fn atom_with<S: Simd>(&self, simd: S, tables: &mut Tables, out: &mut [Sums]) {
        let [x, y, along] = &tables.single;
        tables.across.clear();
        for &x in &x[self.reach[0] - 1..] {
            tables.across.extend(y.iter().map(|&y| times(x, y)));
        }
        let across = &tables.across[..];
        for (block, out) in self.blocks.iter().zip(out) {
            let mut sums = [f64x8::splat(simd, 0.0); 2];
            for column in &self.columns[block.clone()] {
                let a = gather(simd, across, &column.across);
                let b = gather(simd, along, &column.along);
                let cosine = a[0] * b[0] - a[1] * b[1];
                let sine = a[0] * b[1] + a[1] * b[0];
                let [real, imaginary] = &column.cosine;
                let by_cosine = [
                    f64x8::from_slice(simd, real) * cosine,
                    f64x8::from_slice(simd, imaginary) * cosine,
                ];
                let [real, imaginary] = &column.sine;
                sums[0] += by_cosine[0] + f64x8::from_slice(simd, real) * sine;
                sums[1] += by_cosine[1] + f64x8::from_slice(simd, imaginary) * sine;
            }
            *out = [sums[0].into(), sums[1].into()];
        }
    }

    pub fn add(&self, atom: usize, sums: &[Sums], total: &mut [Total]) {
        for ((total, sum), by) in total.iter_mut().zip(sums).zip(&self.amplitudes[atom]) {
            for (at, total) in total.iter_mut().enumerate() {
                for (lane, total) in total.iter_mut().enumerate() {
                    *total += by[at / 2][lane] * sum[at % 2][lane];
                }
            }
        }
    }

    /// Takes the sums of an atom out of the structure factors and puts others in.
    pub fn replace(&self, atom: usize, [old, new]: [&[Sums]; 2], total: &mut [Total]) {
        dispatch!(Level::new(), simd => self.replace_with(simd, atom, [old, new], total));
    }

    #[inline(always)]
    fn replace_with<S: Simd>(
        &self,
        simd: S,
        atom: usize,
        [old, new]: [&[Sums]; 2],
        total: &mut [Total],
    ) {
        let sums = old.iter().zip(new);
        for ((total, (old, new)), by) in total.iter_mut().zip(sums).zip(&self.amplitudes[atom]) {
            for (at, total) in total.iter_mut().enumerate() {
                let by = f64x8::from_slice(simd, &by[at / 2]);
                let without =
                    f64x8::from_slice(simd, total) - by * f64x8::from_slice(simd, &old[at % 2]);
                *total = (without + by * f64x8::from_slice(simd, &new[at % 2])).into();
            }
        }
    }

    /// The calculated value of every observation.
    pub fn intensities(&self, total: &[Total], out: &mut [f64]) {
        out.fill(0.0);
        for part in &self.parts {
            let square = square(total, part.row);
            out[part.observation] += part.factor
                * match part.sum {
                    Sum::Intensities => square,
                    Sum::Amplitudes => square.sqrt(),
                };
        }
    }
}
