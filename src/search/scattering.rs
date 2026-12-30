use std::collections::BTreeMap;
use std::f64::consts::TAU;

use crate::engine::{DEFAULT_U_ISO, Phase, Setup};
use fearless_simd::{Level, dispatch, f64x2, f64x8, prelude::*};

use crate::search::data::cell;
use crate::search::geometry::{Cell, Vector, waves};
use crate::search::{Observed, SearchError, Sum};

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

/// How the terms of a row are made of the waves along each axis. Many rows have the same one, as
/// symmetry changes little more than the signs of an index.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Default)]
struct Pattern {
    /// The waves of h and of k, and whether k is negative, by what terms share.
    across: Vec<([usize; 2], bool)>,
    /// The place in `across`, the wave of l, and whether l is negative.
    terms: Vec<(usize, usize, bool)>,
    waves: usize,
}

/// Up to [`LANES`] rows of one pattern.
struct Block {
    pattern: usize,
    /// The parts of [`Scattering::waves`] and [`Scattering::factors`] begin here.
    waves: usize,
    factors: usize,
}

/// The factors of a term in [`LANES`] rows, 0 where there is no row.
#[derive(Clone, Default)]
struct Factors {
    cosine: [Lanes; 2],
    sine: [Lanes; 2],
}

/// The place of an atom as waves.
#[derive(Default)]
pub struct Tables {
    /// By axis and index.
    single: Vec<Complex>,
    /// Of a block.
    waves: Vec<[Lanes; 2]>,
    across: Vec<[Lanes; 2]>,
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
    /// By reflection as it came, its row: a block and a lane of it.
    places: Vec<usize>,
    parts: Vec<Part>,
    patterns: Vec<Pattern>,
    blocks: Vec<Block>,
    /// The places in the table of an atom.
    waves: Vec<[u32; LANES]>,
    factors: Vec<Factors>,
    /// By atom and row, with occupancy and displacement: f₀ + f′ or b′, and f″ or b″.
    amplitudes: Vec<Vec<[Lanes; 2]>>,
    /// One more than the highest index.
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

/// With the places of its waves in the table of an atom.
fn pattern(terms: &[Term], reach: usize) -> (Pattern, Vec<u32>) {
    let (mut own, mut waves) = (Pattern::default(), Vec::new());
    for term in terms {
        let [h, k, l] = std::array::from_fn(|axis| {
            let wave = (axis * reach) as u32 + term.index[axis].unsigned_abs();
            place(&mut waves, wave)
        });
        // No h is negative.
        let across = place(&mut own.across, ([h, k], term.index[1] < 0));
        own.terms.push((across, l, term.index[2] < 0));
    }
    own.waves = waves.len();
    (own, waves)
}

/// In a list to which it is added if need be.
fn place<T: PartialEq>(list: &mut Vec<T>, own: T) -> usize {
    let found = list.iter().position(|other| *other == own);
    found.unwrap_or_else(|| {
        list.push(own);
        list.len() - 1
    })
}

// Pairs are joined in registers: reading back lanes that were stored one by one stalls.
#[inline(always)]
fn gather<S: Simd>(simd: S, table: &[Complex], places: &[u32; LANES]) -> [f64x8<S>; 2] {
    let pair = |lane: usize| {
        let one = f64x2::from_slice(simd, &table[places[lane] as usize]);
        let other = f64x2::from_slice(simd, &table[places[lane + 1] as usize]);
        [one.unzip_low(other), one.unzip_high(other)]
    };
    let [a, b, c, d] = [pair(0), pair(2), pair(4), pair(6)];
    [
        a[0].combine(b[0]).combine(c[0].combine(d[0])),
        a[1].combine(b[1]).combine(c[1].combine(d[1])),
    ]
}

#[inline(always)]
fn load<S: Simd>(simd: S, [one, other]: &[Lanes; 2]) -> [f64x8<S>; 2] {
    [f64x8::from_slice(simd, one), f64x8::from_slice(simd, other)]
}

/// The product of two waves, of the second for the opposite index if `negative`.
#[inline(always)]
fn times<S: Simd>(a: [f64x8<S>; 2], b: [f64x8<S>; 2], negative: bool) -> [f64x8<S>; 2] {
    let sine = b[1] * if negative { -1.0 } else { 1.0 };
    [a[0] * b[0] - a[1] * sine, a[0] * sine + a[1] * b[0]]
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
                let found = crate::engine::amplitudes(setup, &phase.name, &s)?;
                (found.values, found.warnings)
            }
        };
        let indices = rows.iter().flatten().flat_map(|term: &Term| term.index);
        let reach = indices.map(i32::unsigned_abs).max().unwrap_or(0) as usize + 1;
        let mut alike: BTreeMap<Pattern, Vec<(usize, Vec<u32>)>> = BTreeMap::new();
        for (row, terms) in rows.iter().enumerate() {
            let (pattern, waves) = pattern(terms, reach);
            alike.entry(pattern).or_default().push((row, waves));
        }
        let (mut patterns, mut blocks) = (Vec::new(), Vec::new());
        let (mut waves, mut factors) = (Vec::new(), Vec::new());
        let mut places = vec![0; rows.len()];
        for (pattern, list) in alike {
            for own in list.chunks(LANES) {
                let first = [waves.len(), factors.len()];
                waves.resize(first[0] + own[0].1.len(), [0; LANES]);
                factors.resize(first[1] + pattern.terms.len(), Factors::default());
                for (lane, (row, places_of)) in own.iter().enumerate() {
                    places[*row] = blocks.len() * LANES + lane;
                    for (wave, place) in waves[first[0]..].iter_mut().zip(places_of) {
                        wave[lane] = *place;
                    }
                    for (factors, term) in factors[first[1]..].iter_mut().zip(&rows[*row]) {
                        for part in 0..2 {
                            factors.cosine[part][lane] = term.cosine[part];
                            factors.sine[part][lane] = term.sine[part];
                        }
                    }
                }
                blocks.push(Block {
                    pattern: patterns.len(),
                    waves: first[0],
                    factors: first[1],
                });
            }
            patterns.push(pattern);
        }
        for part in &mut parts {
            part.row = places[part.row];
        }
        let amplitudes = (phase.sites().iter().zip(shares).enumerate())
            .map(|(atom, (site, share))| {
                let u = site.u_iso.unwrap_or(DEFAULT_U_ISO);
                let part = site.occupancy * share;
                let mut blocks = vec![[[0.0; LANES]; 2]; blocks.len()];
                for ((place, s), row) in places.iter().zip(&s).zip(&bare) {
                    for (lanes, f) in blocks[place / LANES].iter_mut().zip(row[atom]) {
                        lanes[place % LANES] = f * part * (-2.0 * TAU * TAU * u * s * s).exp();
                    }
                }
                blocks
            })
            .collect();
        Ok(Self {
            reach,
            places,
            parts,
            patterns,
            blocks,
            waves,
            factors,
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
        tables.single.resize(3 * self.reach, [0.0; 2]);
        for (x, table) in xyz.iter().zip(tables.single.chunks_exact_mut(self.reach)) {
            waves(*x, table);
        }
        out.resize(self.blocks.len(), [[0.0; LANES]; 2]);
        dispatch!(Level::new(), simd => self.atom_with(simd, tables, out));
    }

    /// Without fused operations, so that every instruction set gives the same bits.
    #[inline(always)]
    fn atom_with<S: Simd>(&self, simd: S, tables: &mut Tables, out: &mut [Sums]) {
        for (block, out) in self.blocks.iter().zip(out) {
            let pattern = &self.patterns[block.pattern];
            tables.waves.clear();
            for places in &self.waves[block.waves..][..pattern.waves] {
                let [cosine, sine] = gather(simd, &tables.single, places);
                tables.waves.push([cosine.into(), sine.into()]);
            }
            tables.across.clear();
            for &([h, k], negative) in &pattern.across {
                let [h, k] = [&tables.waves[h], &tables.waves[k]];
                let [cosine, sine] = times(load(simd, h), load(simd, k), negative);
                tables.across.push([cosine.into(), sine.into()]);
            }
            let mut sums = [f64x8::splat(simd, 0.0); 2];
            for (&(across, l, negative), by) in
                pattern.terms.iter().zip(&self.factors[block.factors..])
            {
                let [across, l] = [&tables.across[across], &tables.waves[l]];
                let [cosine, sine] = times(load(simd, across), load(simd, l), negative);
                let (by_cosine, by_sine) = (load(simd, &by.cosine), load(simd, &by.sine));
                sums[0] += by_cosine[0] * cosine + by_sine[0] * sine;
                sums[1] += by_cosine[1] * cosine + by_sine[1] * sine;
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
