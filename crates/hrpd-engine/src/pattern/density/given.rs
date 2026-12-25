//! A map of amplitudes that are given with their phases, whatever they come from.

use super::{
    Amplitude, Density, MapKind, MapOf, Motion, Place, Synthesis, Term, Terms, determinant, extrema,
};
use crate::harmonics::Metric;
use crate::model::{Params, Phase};
use crate::restraints::contents;
use crate::{EngineError, unsupported};
use hrpd_magnetic::Complex64;

/// How far the amplitudes may be from those that the group makes of them, by the root of the sums
/// of the squares: more than the scatter of equivalents, less than another origin gives.
const UNLIKE: f64 = 0.1;
const HIGHEST: i32 = 10_000;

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
    let place = Place { metric, motions };
    let labels = phase.structure.sites.iter().map(|site| &site.site_id);
    let named = labels.zip(&places);
    let first = |(label, all): (&String, &Vec<[f64; 3]>)| Some((label.clone(), *all.first()?));
    let sites: Vec<_> = named.clone().filter_map(first).collect();
    let atoms = named.flat_map(|(label, all)| all.iter().map(|xyz| (label.clone(), *xyz)));
    let mut peaks = place.peaks(
        &terms,
        &extrema(&values, size, mean),
        size,
        &sites,
        wanted.peaks,
    );
    place.neighbours(&mut peaks);
    Ok(Density {
        of: MapOf::Scattering,
        kind: MapKind::Given,
        cell,
        cells: [1; 3],
        unit: "arb.",
        size,
        mean,
        rms: terms.rms(),
        reflections: own.len(),
        unmeasured: 0,
        weak,
        d: range,
        peaks,
        values,
        scattering: [0.0; 2],
        atoms: atoms.collect(),
        terms,
    })
}
