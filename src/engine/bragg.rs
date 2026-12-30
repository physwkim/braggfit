//! What a pattern says about the intensity of every reflection of a structure model.

use crate::engine::experiment::{Part, Patterns, Reflections, Stack};
use crate::engine::known::resolve;
use crate::engine::model::{Params, Setup};
use crate::engine::pattern::{Density, Extracted, MagneticFactor, MapKind, Synthesis};
use crate::engine::shapes::Voigt;
use crate::engine::{EngineError, LeastMeasured, unsupported};

/// The intensities of one pattern, by its reference line.
#[derive(Clone, Debug, PartialEq)]
pub struct Observed {
    /// Phase by phase in the order of the pattern, without those that [`LeastMeasured`] leaves out; empty for a list of integrated intensities,
    /// whose data are observed intensities themselves.
    pub reflections: Vec<Reflection>,
    /// Of the phases that `reflections` has.
    pub phases: Vec<PhaseFit>,
    /// Of a list of integrated intensities that has more than one kind; empty else.
    pub kinds: Vec<KindFit>,
}

/// What an observation of a list has a calculated intensity from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    Nuclear,
    Magnetic,
    /// Both together.
    Mixed,
}

/// How the observations of one kind agree.
#[derive(Clone, Debug, PartialEq)]
pub struct KindFit {
    pub kind: Kind,
    pub observations: usize,
    /// Σ|Io − Ic| / ΣIo
    pub squares: Option<f64>,
    /// √(Σw(Io − Ic)² / ΣwIo²); `None` too without σ.
    pub weighted: Option<f64>,
    /// Σ|Fo − Fc| / ΣFo
    pub amplitudes: Option<f64>,
}

/// How a structure agrees with the integrated intensities, each as far as it was measured and those
/// that [`LeastMeasured`] leaves out not at all. `None` where nothing was observed. Young, The Rietveld Method (1993), ch. 1, for the R values.
#[derive(Clone, Debug, PartialEq)]
pub struct PhaseFit {
    pub phase: String,
    /// Σ|Io − Ic| / ΣIo
    pub bragg: Option<f64>,
    /// Σ|Fo − Fc| / ΣFo; also `None` for a phase given as a list of areas.
    pub structure_factor: Option<f64>,
    /// `bragg` of the nuclear reflections alone, of a phase that has magnetic ones too.
    pub nuclear: Option<f64>,
    /// `bragg` of the magnetic reflections alone.
    pub magnetic: Option<f64>,
    /// `bragg` of the magnetic reflections without a nuclear one of the phase at their place, where
    /// others have one.
    pub purely_magnetic: Option<f64>,
    /// Of ΣIo of the pattern, which has all reflections and where the phases with extracted intensities count too.
    pub share: Option<f64>,
}

/// |o − c| and o, summed.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Misfit {
    difference: f64,
    pub total: f64,
}

impl Misfit {
    pub fn add(&mut self, weight: f64, observed: f64, calculated: f64) {
        self.difference += weight * (observed - calculated).abs();
        self.total += weight * observed;
    }

    pub fn ratio(self) -> Option<f64> {
        (self.total > 0.0).then_some(self.difference / self.total)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Reflection {
    pub phase: String,
    /// Whole numbers but for a satellite.
    pub hkl: [f64; 3],
    pub multiplicity: usize,
    pub magnetic: bool,
    /// Whether the phase has one of the other kind, nuclear or magnetic, at the same place.
    pub mixed: bool,
    pub d: f64,
    /// On the axis of the pattern, as the FWHM is.
    pub position: f64,
    /// `None` for one beside the data whose shape has no width there.
    pub width: Option<f64>,
    /// `None` too for a shape that is no mixture of a Gaussian and a Lorentzian.
    pub voigt: Option<Voigt>,
    /// The area of the reference line. With several wavelengths the others follow it by their
    /// weights and corrections, not by an anomalous scattering of their own.
    pub calculated: f64,
    /// The calculated |F|² of one unit cell in e² or fm², the mean over the equivalents. `None`
    /// for a phase given as a list of areas.
    pub squared: Option<f64>,
    /// The mean of F(hkl) and the conjugate of F(-h-k-l), real and imaginary part in e or fm, with
    /// the origin of the space group: the Fourier coefficient of the density that scatters. An
    /// absorbing part of the scattering factors adds to `squared` alone. `None` for a satellite and
    /// where `squared` is.
    pub factor: Option<[f64; 2]>,
    /// Of a reflection from moments alone that is not of a modulated structure, in each magnetic
    /// domain; empty else.
    pub moments: Vec<MagneticFactor>,
    /// The volume-weighted size λ / (β cos θ) in Å along the scattering vector that the integral
    /// breadth β of the size broadening stands for: Scherrer's equation without a shape constant.
    pub size: Option<f64>,
    /// The strain β / (4 tan θ) that the integral breadth of the strain broadening stands for:
    /// Stokes & Wilson, Proc. Phys. Soc. 56 (1944) 174.
    pub strain: Option<f64>,
    /// The calculated one times the share it has, by Rietveld's partition, of what was observed
    /// above the background; below 0 where the data are. `None` without a measured point.
    pub observed: Option<f64>,
    /// Of `observed`, from the σ of the data with the model, its background and the shares taken as
    /// exact. `None` also for data without σ.
    pub esd: Option<f64>,
    /// How much of its profile lies on measured points, 0 to 1.
    pub measured: f64,
}

impl Reflection {
    /// |F|² as [`Self::observed`] has it, freed of every correction, the extinction among them.
    #[must_use]
    pub fn squared_observed(&self) -> Option<f64> {
        self.as_squared(self.observed?)
    }

    /// Of [`Self::squared_observed`], as [`Self::esd`] is of the area.
    #[must_use]
    pub fn squared_esd(&self) -> Option<f64> {
        self.as_squared(self.esd?)
    }

    fn as_squared(&self, area: f64) -> Option<f64> {
        match self.calculated {
            0.0 => None,
            calculated => Some(self.squared? * area / calculated),
        }
    }
}

/// How many separate reflections of a phase, and of all phases together, the pattern is worth:
/// Σx_i / Σx_j over the reflections j within `reach` FWHM of i, x being the share of the area of
/// its own phase. The definition of the FullProf manual, “Analysis of the refinement”.
#[must_use]
pub fn effective_reflections(reflections: &[Reflection], reach: f64) -> (f64, Vec<(String, f64)>) {
    let measured = reflections.iter().filter(|r| r.measured > 0.0);
    let measured = measured.filter_map(|r| Some((r, r.width?)));
    let mut areas: Vec<(String, f64)> = Vec::new();
    for (r, _) in measured.clone() {
        match areas.iter_mut().find(|(phase, _)| *phase == r.phase) {
            Some((_, area)) => *area += r.calculated,
            None => areas.push((r.phase.clone(), r.calculated)),
        }
    }
    let share = |r: &Reflection| {
        let own = areas.iter().find(|(phase, _)| *phase == r.phase);
        own.map_or(0.0, |(_, area)| r.calculated / area)
    };
    let mut lines: Vec<_> = (measured.map(|(r, width)| (r, width, share(r))))
        .filter(|(.., share)| *share > 0.0)
        .collect();
    lines.sort_by(|(a, ..), (b, ..)| a.position.total_cmp(&b.position));
    let count = |phase: Option<&str>| -> f64 {
        let own = |r: &Reflection| phase.is_none_or(|phase| r.phase == phase);
        let lines: Vec<_> = lines.iter().filter(|(r, ..)| own(r)).collect();
        let each = lines.iter().map(|(r, width, x)| {
            let [low, high] = [-1.0, 1.0].map(|side| r.position + side * reach * width);
            let first = lines.partition_point(|(other, ..)| other.position < low);
            let near = lines[first..].iter();
            let near = near.take_while(|(other, ..)| other.position <= high);
            x / near.map(|(.., x)| x).sum::<f64>()
        });
        each.sum()
    };
    let phases = areas.iter().map(|(phase, _)| phase);
    let phases = phases.map(|phase| (phase.clone(), count(Some(phase))));
    (count(None), phases.collect())
}

/// The observed intensities at the given parameter values, by pattern. `extracted` are those of
/// the [fit](crate::engine::Fitted::extracted) by pattern, for the phases that have their intensities from
/// it: they take their share of the data and are not in the answer.
pub fn observed_intensities<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    extracted: &[Vec<Extracted>],
) -> Result<Vec<Observed>, EngineError> {
    let patterns = patterns.into();
    let params = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&params))?;
    let parts = stack.parts.iter().zip(patterns.setups()).enumerate();
    parts
        .map(|(i, (part, setup))| {
            let own = extracted.get(i).map_or(&[][..], Vec::as_slice);
            let mut found = observed(part, &part.local(&params)?, own)?;
            let least = LeastMeasured::of(setup);
            found.reflections.retain(|own| own.measured >= least);
            Ok(found)
        })
        .collect()
}

/// How much of the profile of each of the `extracted` intensities lies on measured points, 0 to 1, as
/// [`Reflection::measured`] of a modelled one. `None` for one that the pattern does not have.
pub fn measured_shares<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    extracted: &[Vec<Extracted>],
) -> Result<Vec<Vec<Option<f64>>>, EngineError> {
    let patterns = patterns.into();
    let params = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&params))?;
    let parts = stack.parts.iter().zip(extracted);
    parts
        .map(|(part, own)| {
            let found = part.model.measured(&part.local(&params)?, own);
            found.map_err(|error| part.explain(error))
        })
        .collect()
}

/// The pairs of two sites of a phase at one distance, whose peaks add to a G(r).
#[derive(Clone, Debug, PartialEq)]
pub struct PairPeak {
    pub phase: String,
    /// Labels.
    pub atoms: [String; 2],
    /// Å.
    pub distance: f64,
    /// Of the cell, each pair once.
    pub count: f64,
    /// Of the peak in the radial distribution function, whose peaks have the mean number of
    /// neighbours of an atom when all atoms scatter alike; the scale of the phase is not in it.
    pub area: f64,
    /// Of the peak without the cut-off at Qmax (Å).
    pub fwhm: f64,
    /// What the width of a near pair is times, which is in `fwhm`.
    pub factor: f64,
}

/// The pairs of the phases less than `reach` (Å) apart, by pattern; `None` for one that is no
/// G(r).
pub fn pair_peaks<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    reach: f64,
) -> Result<Vec<Option<Vec<PairPeak>>>, EngineError> {
    if !(reach.is_finite() && reach > 0.0) {
        return Err(unsupported(
            "pairs are listed up to a distance above 0".into(),
        ));
    }
    let patterns = patterns.into();
    let params = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::None)?;
    let of_part = |part: &Part| -> Result<_, EngineError> {
        let found = part.model.listed_pairs(&part.local(&params)?, reach);
        let Some(found) = found.map_err(|error| part.explain(error))? else {
            return Ok(None);
        };
        let phases = part.setup.phases.iter().zip(found);
        let named = phases.flat_map(|(phase, found)| {
            let label = |site: usize| phase.structure.sites[site].site_id.clone();
            let named = found.into_iter().map(|own| PairPeak {
                phase: phase.name.clone(),
                atoms: own.sites.map(label),
                distance: own.distance,
                count: own.count,
                area: own.area,
                fwhm: (8.0 * std::f64::consts::LN_2 * own.square).sqrt(),
                factor: own.factor,
            });
            named.collect::<Vec<_>>()
        });
        Ok(Some(named.collect()))
    };
    stack.parts.iter().map(of_part).collect()
}

fn observed(part: &Part, local: &Params, own: &[Extracted]) -> Result<Observed, EngineError> {
    if own.is_empty() && part.model.extracted_count() > 0 {
        let names: Vec<_> = part.model.extracted_phases().collect();
        return Err(unsupported(part.say(format!(
            "the intensities of {} are those a fit extracts, and none are given",
            names.join(", ")
        ))));
    }
    let areas = part.model.areas(own, local);
    let observed = areas.and_then(|areas| part.model.observed(local, &areas));
    observed.map_err(|error| part.explain(error))
}

/// The Fourier synthesis of `phase` with the observed intensities of `pattern`. `extracted` is what
/// [`observed_intensities`] takes; those of a phase with atoms get the phases of its structure and
/// the scale at which their sum is that of the structure.
pub fn density<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    extracted: &[Vec<Extracted>],
    [pattern, phase]: [&str; 2],
    wanted: &Synthesis,
) -> Result<Density, EngineError> {
    let patterns = patterns.into();
    let mut setups: Vec<Setup> = patterns.setups().cloned().collect();
    let mut taken = extracted.iter().flatten();
    if wanted.kind != MapKind::Patterson && taken.any(|own| own.phase == phase) {
        let phases = setups.iter_mut().flat_map(|setup| &mut setup.phases);
        for own in phases.filter(|own| own.name == phase && !own.atoms().is_empty()) {
            own.lebail = false;
        }
    }
    let patterns = patterns.with_setups(&setups);
    let params = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&params))?;
    let mut parts = stack.parts.iter().enumerate();
    let (i, part) = parts
        .find(|(_, part)| part.name == pattern)
        .ok_or_else(|| unsupported(format!("no pattern is named {pattern}")))?;
    let local = part.local(&params)?;
    let own = extracted.get(i).map_or(&[][..], Vec::as_slice);
    let list = match part.model.listed(&local) {
        Ok(None) => observed(part, &local, own)?.reflections,
        Ok(Some(own)) => own,
        Err(error) => return Err(part.explain(error)),
    };
    let density = part.model.density(phase, &list, own, &local, wanted);
    density.map_err(|error| part.explain(error))
}
