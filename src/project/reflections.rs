use std::sync::Arc;

use crate::engine::{
    Cause, Contrast, Density, Experiment, Extracted, IntensityList, LeastMeasured, MagneticFactor,
    Merged, Synthesis, Voigt,
};

use crate::project::axis::Axis;
use crate::project::bragg::partition;
use crate::project::results::spacing;
use crate::project::{Method, ProjectError, Snapshot, guarded};

/// The reflections between the ends of a pattern, in the order of their positions.
#[derive(Clone, Debug, PartialEq)]
pub struct Reflections {
    pub pattern: String,
    pub axis: Axis,
    pub list: Vec<Listed>,
    /// Of a list of integrated intensities, which has no `list`: its phases, or why they are not
    /// merged.
    pub merged: Option<Result<Vec<Merged>, String>>,
}

/// A reflection of a phase with its structure, or of one whose intensities a fit took from the
/// data, which has nothing calculated, no size and no strain.
#[derive(Clone, Debug, PartialEq)]
pub struct Listed {
    pub phase: String,
    /// Whole numbers but for a satellite.
    pub hkl: [f64; 3],
    pub multiplicity: usize,
    /// From moments alone.
    pub magnetic: bool,
    /// Extracted with a magnetic reflection of the group at the same place, as their sum.
    pub joined: bool,
    /// [`crate::engine::Reflection::mixed`]
    pub mixed: bool,
    pub d: f64,
    pub position: f64,
    /// FWHM
    pub width: Option<f64>,
    /// [`crate::engine::Reflection::voigt`]
    pub voigt: Option<Voigt>,
    /// The areas of the reference line.
    pub observed: Option<f64>,
    /// [`crate::engine::Reflection::esd`], or that of the fit for an extracted one, which is scaled
    /// as those of the parameters are.
    pub esd: Option<f64>,
    pub calculated: Option<f64>,
    /// |F|² of one unit cell in e² or fm², the mean over the equivalents; of an extracted
    /// intensity up to the scale of the phase.
    pub squared_observed: Option<f64>,
    pub squared_esd: Option<f64>,
    pub squared_calculated: Option<f64>,
    /// [`crate::engine::Reflection::factor`]
    pub factor: Option<[f64; 2]>,
    /// [`crate::engine::Reflection::moments`]
    pub moments: Vec<MagneticFactor>,
    /// Å, [`crate::engine::Reflection::size`]
    pub size: Option<f64>,
    /// [`crate::engine::Reflection::strain`]
    pub strain: Option<f64>,
    /// How much of its profile lies on measured points, 0 to 1.
    pub measured: Option<f64>,
}

impl Listed {
    fn modelled(own: crate::engine::Reflection) -> Self {
        Self {
            squared_observed: own.squared_observed(),
            squared_esd: own.squared_esd(),
            phase: own.phase,
            hkl: own.hkl,
            multiplicity: own.multiplicity,
            magnetic: own.magnetic,
            joined: false,
            mixed: own.mixed,
            d: own.d,
            position: own.position,
            width: own.width,
            voigt: own.voigt,
            observed: own.observed,
            esd: own.esd,
            calculated: Some(own.calculated),
            squared_calculated: own.squared,
            factor: own.factor,
            moments: own.moments,
            size: own.size,
            strain: own.strain,
            measured: Some(own.measured),
        }
    }

    fn extracted(own: &Extracted, cell: [f64; 6], measured: Option<f64>) -> Self {
        Self {
            phase: own.phase.clone(),
            hkl: own.hkl,
            multiplicity: own.multiplicity,
            magnetic: own.cause == Cause::Magnetic,
            joined: own.cause == Cause::Both,
            mixed: false,
            d: spacing(cell, own.hkl),
            position: own.position,
            width: Some(own.width),
            voigt: own.voigt,
            observed: Some(own.area),
            esd: own.esd,
            calculated: None,
            squared_observed: (own.factor > 0.0).then_some(own.area / own.factor),
            squared_esd: (own.esd.filter(|_| own.factor > 0.0)).map(|esd| esd / own.factor),
            squared_calculated: None,
            factor: None,
            moments: Vec::new(),
            size: None,
            strain: None,
            measured,
        }
    }
}

fn fitted(snapshot: &Snapshot) -> Result<Arc<Experiment>, ProjectError> {
    let experiment = snapshot.as_fitted();
    let mut phases = (experiment.patterns.iter()).flat_map(|member| &member.setup.phases);
    if snapshot.extracted().is_empty() && phases.any(|phase| phase.lebail) {
        return Err(ProjectError::Refused(
            "the intensities of a Le Bail fit are not there: refine first".into(),
        ));
    }
    Ok(experiment)
}

pub(crate) fn density(
    snapshot: &Snapshot,
    of: [&str; 2],
    synthesis: &Synthesis,
) -> Result<Box<Density>, ProjectError> {
    snapshot.need_data("a density")?;
    let experiment = fitted(snapshot)?;
    let found = guarded(|| {
        let extracted = snapshot.extracted();
        crate::engine::density(&*experiment, &snapshot.params, extracted, of, synthesis)
            .map_err(|error| error.to_string())
    });
    found.map(Box::new).map_err(ProjectError::Refused)
}

pub(crate) fn contrast(
    snapshot: &Snapshot,
    [pattern, reference]: [&str; 2],
) -> Result<Box<Contrast>, ProjectError> {
    snapshot.need_data("a difference of two patterns")?;
    let experiment = snapshot.as_fitted();
    let found = guarded(|| {
        crate::engine::contrast(&*experiment, &snapshot.params, pattern, reference)
            .map_err(|error| error.to_string())
    });
    found.map(Box::new).map_err(ProjectError::Refused)
}

/// Of each pattern of a project, as [`crate::project::Command::Reflections`] answers.
pub fn listed(snapshot: &Snapshot) -> Result<Vec<Reflections>, ProjectError> {
    snapshot.need_data("a list of observed reflections")?;
    let experiment = fitted(snapshot)?;
    let extracted = snapshot.extracted();
    let mut modelled = partition(&experiment, &snapshot.params, Method::Rietveld, extracted)
        .map_err(ProjectError::Refused)?
        .into_iter();
    let shares = if extracted.iter().all(Vec::is_empty) {
        Vec::new()
    } else {
        guarded(|| {
            crate::engine::measured_shares(&*experiment, &snapshot.params, extracted)
                .map_err(|error| error.to_string())
        })
        .map_err(ProjectError::Refused)?
    };
    let lists: Vec<_> = (experiment.patterns.iter())
        .map(|member| IntensityList::of(&member.setup))
        .collect();
    let calculated = if lists.iter().any(Option::is_some) {
        guarded(|| {
            crate::engine::calculate_extracted(&*experiment, &snapshot.params, extracted)
                .map_err(|error| error.to_string())
        })
        .map_err(ProjectError::Refused)?
    } else {
        Vec::new()
    };
    let patterns = experiment.patterns.iter().enumerate();
    let patterns = patterns.map(|(index, member)| {
        let own = modelled.next().map_or(Vec::new(), |own| own.reflections);
        let mut list: Vec<Listed> = own.into_iter().map(Listed::modelled).collect();
        let taken = extracted.iter().zip(&shares).nth(index);
        let taken = taken
            .into_iter()
            .flat_map(|(own, shares)| own.iter().zip(shares));
        let least = LeastMeasured::of(&member.setup);
        for (own, share) in taken.filter(|(_, share)| share.is_none_or(|share| share >= least)) {
            let mut phases = member.setup.phases.iter();
            if let Some(phase) = phases.find(|phase| phase.name == own.phase) {
                list.push(Listed::extracted(own, phase.cell(), *share));
            }
        }
        let x = &member.setup.data.two_theta;
        if let (Some(first), Some(last)) = (x.first(), x.last()) {
            // One on the first or last point is inside, whatever the rounding of its angle.
            let within = 1.0e-9 * last.abs();
            list.retain(|own| (first - within..=last + within).contains(&own.position));
        }
        list.sort_by(|a, b| a.position.total_cmp(&b.position));
        Reflections {
            pattern: member.name.clone(),
            axis: Axis::of(&member.setup),
            list,
            merged: lists[index].as_ref().map(|list| {
                list.merged(&member.setup, &calculated[index].calculated)
                    .map_err(|error| error.to_string())
            }),
        }
    });
    Ok(patterns.collect())
}
