//! A map of amplitudes that are given with their phases, whatever they come from.

use super::{
    Amplitude, Density, LARGEST, MapKind, MapOf, Motion, Place, Synthesis, TAU, Term, Terms,
    determinant, execution, extrema,
};
use crate::engine::harmonics::Metric;
use crate::engine::model::{Params, Phase};
use crate::engine::restraints::contents;
use crate::engine::{EngineError, unsupported};
use crate::magnetic::Complex64;

/// How far the amplitudes may be from those that the group makes of them, by the root of the sums
/// of the squares: more than the scatter of equivalents, less than another origin gives.
const UNLIKE: f64 = 0.1;
const HIGHEST: i32 = 10_000;
/// Of an edge or an angle of the cell.
const SAME_CELL: f64 = 1.0e-3;
/// Share of the variance of a map.
const LEFT: f64 = 1.0e-6;
const MOST_TERMS: usize = 1 << 17;
/// Reflections of a map whose equivalents are looked at.
const COMPARED: usize = 1000;

/// The unique ones or any others of the sphere; those the group makes equal count by their mean.
#[derive(Clone, Debug, PartialEq)]
pub struct Coefficients {
    pub list: Vec<Amplitude>,
    /// F(000)
    pub whole: f64,
}

/// Of `phase`, whose cell and group the amplitudes have.
pub(crate) fn density(
    phase: &Phase,
    params: &Params,
    given: &Coefficients,
    wanted: &Synthesis,
) -> Result<Density, EngineError> {
    wanted.check()?;
    let refuse = |why: &str| Err(unsupported(format!("no density of {}: {why}", phase.name)));
    if wanted.of != MapOf::Scattering {
        return refuse("given coefficients make one map, which is not of a moment by itself");
    }
    if wanted.kind.is_patterson() {
        return refuse("a Patterson map has no phases, and given coefficients have");
    }
    let (cell, places) = contents(phase, params)?;
    let metric = Metric::new(cell);
    let volume = determinant(&metric.direct).sqrt();
    let is_number = |own: &Amplitude| own.factor.iter().chain(&own.esd).all(|v| v.is_finite());
    if !given.list.iter().all(is_number) || !given.whole.is_finite() {
        return refuse("a coefficient is not a number");
    }
    if (given.list.iter()).any(|own| own.esd.is_some_and(|esd| esd < 0.0)) {
        return refuse("a coefficient has a negative standard uncertainty");
    }
    if (given.list.iter()).any(|own| own.hkl.iter().any(|h| !(-HIGHEST..=HIGHEST).contains(h))) {
        return refuse("an index is too high");
    }
    if given.list.iter().any(|own| own.hkl == [0; 3]) {
        return refuse("the coefficient of 0 0 0 is F(000), which is given by itself");
    }
    let mut own: Vec<Term> = Vec::new();
    let (mut weak, mut range) = (0, [f64::INFINITY, 0.0f64]);
    for &Amplitude { hkl, factor, esd } in &given.list {
        let d = metric.spacing(hkl.map(f64::from));
        if !wanted.has(d) {
            continue;
        }
        let factor = Complex64::new(factor[0], factor[1]);
        if wanted.is_weak(esd.map(|esd| factor.norm() / esd))? {
            weak += 1;
            continue;
        }
        own.push((hkl, factor, esd));
        range = [range[0].min(d), range[1].max(d)];
    }
    if own.is_empty() {
        return refuse("no coefficient is left");
    }
    let group = &phase.structure.space_group;
    let motions = Motion::of_group(group);
    let mean = given.whole / volume;
    let terms = Terms::new(&own, &motions, mean, volume);
    let far = own.iter().fold([0.0; 2], |[off, all], (hkl, factor, _)| {
        let made = terms.factor(*hkl);
        [off + (factor - made).norm_sqr(), all + factor.norm_sqr()]
    });
    if far[0] > UNLIKE * UNLIKE * far[1] {
        return refuse(
            "the coefficients do not have the symmetry of its group; they may be of another \
             setting or origin",
        );
    }
    let (size, values) = terms.drawn(&metric, range[0], wanted.step)?;
    let made = Made {
        cell,
        places,
        place: Place { metric, motions },
        terms,
        size,
        values,
        weak,
        d: range,
    };
    Ok(made.density(phase, own.len(), wanted.peaks))
}

/// Of `phase`, which has the cell of the map and its symmetry. The values stay those of the map;
/// its peaks and planes are of the Fourier series through them.
pub(crate) fn read(
    phase: &Phase,
    params: &Params,
    map: &crate::io::Volume,
    wanted: &Synthesis,
) -> Result<Density, EngineError> {
    wanted.check()?;
    let refuse = |why: &str| Err(unsupported(format!("no density of {}: {why}", phase.name)));
    if wanted.of != MapOf::Scattering || wanted.kind.is_patterson() {
        return refuse("a map that is read is neither of a moment by itself nor a Patterson map");
    }
    let cuts = [wanted.d_min, wanted.d_max, wanted.sigmas, wanted.step];
    if cuts.iter().any(Option::is_some) {
        return refuse("a map that is read takes no limits of d, no least F and no step");
    }
    let points = map
        .size
        .iter()
        .try_fold(1usize, |all, n| all.checked_mul(*n));
    if points != Some(map.values.len()) || !(1..=LARGEST).contains(&map.values.len()) {
        return refuse("the size of the map is not that of its values, or too large");
    }
    if map.values.iter().any(|value| !value.is_finite()) {
        return refuse("a value of the map is not a number");
    }
    let (cell, places) = contents(phase, params)?;
    if (cell.iter().zip(map.cell)).any(|(own, read)| (own - read).abs() > SAME_CELL * own) {
        return refuse("the map is of another cell");
    }
    let metric = Metric::new(cell);
    let terms = Terms::of_values(map, determinant(&metric.direct).sqrt());
    if terms.list.is_empty() {
        return refuse("the map is the same everywhere");
    }
    let motions = Motion::of_group(&phase.structure.space_group);
    if !terms.has_symmetry(&motions, map.size) {
        return refuse(
            "the map does not have the symmetry of its group; it may be of another setting or \
             origin",
        );
    }
    let spacings = terms
        .list
        .iter()
        .map(|(hkl, _)| metric.spacing(hkl.map(f64::from)));
    let d = spacings.fold([f64::INFINITY, 0.0f64], |[low, high], d| {
        [low.min(d), high.max(d)]
    });
    let reflections = terms.list.len();
    let made = Made {
        cell,
        places,
        place: Place { metric, motions },
        terms,
        size: map.size,
        values: map.values.clone(),
        weak: 0,
        d,
    };
    Ok(made.density(phase, reflections, wanted.peaks))
}

struct Made {
    cell: [f64; 6],
    places: Vec<Vec<[f64; 3]>>,
    place: Place,
    terms: Terms,
    size: [usize; 3],
    values: Vec<f32>,
    weak: usize,
    d: [f64; 2],
}

impl Made {
    fn density(self, phase: &Phase, reflections: usize, most: usize) -> Density {
        let labels = phase.structure.sites.iter().map(|site| &site.site_id);
        let named = labels.zip(&self.places);
        let first = |(label, all): (&String, &Vec<[f64; 3]>)| Some((label.clone(), *all.first()?));
        let sites: Vec<_> = named.clone().filter_map(first).collect();
        let atoms = named.flat_map(|(label, all)| all.iter().map(|xyz| (label.clone(), *xyz)));
        let terms = self.terms;
        let mean = terms.mean;
        let found = extrema(&self.values, self.size, mean);
        let mut peaks = self.place.peaks(&terms, &found, self.size, &sites, most);
        self.place.neighbours(&mut peaks);
        Density {
            of: MapOf::Scattering,
            kind: MapKind::Given,
            cell: self.cell,
            cells: [1; 3],
            unit: "arb.",
            size: self.size,
            mean,
            rms: terms.rms(),
            reflections,
            unmeasured: 0,
            weak: self.weak,
            d: self.d,
            peaks,
            values: self.values,
            scattering: [0.0; 2],
            atoms: atoms.collect(),
            terms,
        }
    }
}

impl Terms {
    /// The strongest of those that the values of a grid have, up to what is `LEFT` of their
    /// variance. The highest index of an even number of points is left out: its phase is not known.
    fn of_values(map: &crate::io::Volume, volume: f64) -> Self {
        let [nx, ny, nz] = map.size;
        let half = map.size.map(|n| (n - 1) / 2);
        let waves = map.size.map(|n| -> Vec<Complex64> {
            let angle = TAU / n as f64;
            (0..n).map(|i| Complex64::cis(angle * i as f64)).collect()
        });
        let wide = half[0] + 1;
        // Real values need only h ≥ 0.
        let slabs = execution().map_ordered(nz, 1, |z| {
            let mut lines = vec![Complex64::default(); ny * wide];
            for y in 0..ny {
                let row = &map.values[(z * ny + y) * nx..][..nx];
                for h in 0..wide {
                    let parts = (row.iter().enumerate())
                        .map(|(x, value)| waves[0][h * x % nx] * f64::from(*value));
                    lines[y * wide + h] = parts.sum();
                }
            }
            let mut slab = vec![Complex64::default(); ny * wide];
            for k in 0..ny {
                for y in 0..ny {
                    let wave = waves[1][k * y % ny];
                    for h in 0..wide {
                        slab[k * wide + h] += lines[y * wide + h] * wave;
                    }
                }
            }
            slab
        });
        let unit = volume / map.values.len() as f64;
        let signed = |i: usize, n: usize| match i <= (n - 1) / 2 {
            true => i as i32,
            false => i as i32 - n as i32,
        };
        let layers = execution().map_ordered(nz, 1, |l| {
            let mut found = Vec::new();
            if 2 * l == nz {
                return found;
            }
            let mut layer = vec![Complex64::default(); ny * wide];
            for (z, slab) in slabs.iter().enumerate() {
                let wave = waves[2][l * z % nz];
                for (sum, value) in layer.iter_mut().zip(slab) {
                    *sum += value * wave;
                }
            }
            for k in (0..ny).filter(|k| 2 * k != ny) {
                for h in 0..wide {
                    let hkl = [h as i32, signed(k, ny), signed(l, nz)];
                    if hkl > [0; 3] {
                        found.push((hkl, layer[k * wide + h] * unit));
                    }
                }
            }
            found
        });
        let mut list = layers.concat();
        list.sort_by(|(a, f), (b, g)| g.norm_sqr().total_cmp(&f.norm_sqr()).then(a.cmp(b)));
        let whole: f64 = list.iter().map(|(_, f)| f.norm_sqr()).sum();
        let mean = map.values.iter().map(|v| f64::from(*v)).sum::<f64>() / map.values.len() as f64;
        // Rounding of the values of a map that is flat.
        let rounding = (f64::from(f32::EPSILON) * mean * volume).powi(2);
        let mut sum = 0.0;
        let kept = list.iter().take_while(|(_, factor)| {
            let is_needed = sum < (1.0 - LEFT) * whole;
            sum += factor.norm_sqr();
            is_needed
        });
        let count = if whole <= rounding {
            0
        } else {
            kept.count().min(MOST_TERMS)
        };
        list.truncate(count);
        list.sort_by_key(|(hkl, _)| *hkl);
        Self {
            esds: vec![None; list.len()],
            list,
            mean,
            volume,
        }
    }

    /// Whether the strongest ones are F(hR) = F(h) exp(−2πi h·t), as far as the grid has hR.
    fn has_symmetry(&self, motions: &[Motion], size: [usize; 3]) -> bool {
        let mut strongest = self.list.clone();
        strongest.sort_by(|(_, a), (_, b)| b.norm_sqr().total_cmp(&a.norm_sqr()));
        let (mut off, mut all) = (0.0, 0.0);
        for (hkl, factor) in strongest.iter().take(COMPARED) {
            for motion in motions {
                let (turned, made) = motion.turn(*hkl, *factor);
                let is_within = (0..3).all(|i| 2 * (turned[i].unsigned_abs() as usize) < size[i]);
                if is_within {
                    off += (self.factor(turned) - made).norm_sqr();
                    all += made.norm_sqr();
                }
            }
        }
        off <= UNLIKE * UNLIKE * all
    }
}
