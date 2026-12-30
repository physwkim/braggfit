use super::Model;
use crate::engine::anomalous::{self, Anomalous};
use crate::engine::experiment::{Part, Patterns, Reflections, Stack};
use crate::engine::known::resolve;
use crate::engine::model::{Line, Params, Phase, Radiation, Setup};
use crate::engine::refine::{calculate_all, sigma_of};
use crate::engine::terms::{Ray, RayKind, lorentz_polarization};
use crate::engine::{EngineError, unsupported};

/// No value is read between points of the other pattern that are this many steps apart.
const GAP: f64 = 3.0;

/// What resonant scattering changes in a pattern, point by point, from a second pattern of the
/// same phases at another wavelength.
#[derive(Clone, Debug, PartialEq)]
pub struct Contrast {
    pub two_theta: Vec<f64>,
    /// 1/d (Å⁻¹), without what the instrument shifts.
    pub inverse_spacing: Vec<f64>,
    pub observed: Vec<f64>,
    pub sigma: Option<Vec<f64>>,
    pub calculated: Vec<f64>,
    /// With the f′ and f″ at the wavelength of the other pattern, all else the same.
    pub without: Vec<f64>,
    /// `None` where the other pattern has no points.
    pub reduced: Vec<Option<Difference>>,
    /// What the reduced intensities of this pattern were multiplied by, observed and calculated,
    /// for the same integrals over 1/d as those of the other.
    pub scales: [f64; 2],
    pub warnings: Vec<String>,
}

/// This pattern less the other at the same 1/d. Before, each is freed of its background and its
/// Lorentz-polarization factor, and taken per unit of 1/d instead of per degree, so that a
/// specimen without resonance gives the same at both wavelengths.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Difference {
    pub observed: f64,
    /// From the counts of both patterns, with the scale taken as exact.
    pub sigma: Option<f64>,
    pub calculated: f64,
}

/// One pattern as [`Difference`] has it.
struct Reduced {
    inverse_spacing: Vec<f64>,
    observed: Vec<f64>,
    sigma: Option<Vec<f64>>,
    calculated: Vec<f64>,
}

impl Reduced {
    /// The points around `s` with their weights.
    fn around(&self, s: f64, widest: f64) -> Option<[(usize, f64); 2]> {
        let axis = &self.inverse_spacing;
        let next = axis.partition_point(|own| *own < s);
        if axis.get(next) == Some(&s) {
            return Some([(next, 1.0), (next, 0.0)]);
        }
        let last = next.checked_sub(1)?;
        let step = axis.get(next)? - axis[last];
        let share = (s - axis[last]) / step;
        (step <= widest).then_some([(last, 1.0 - share), (next, share)])
    }

    /// Of 1/d that each point stands for in an integral.
    fn lengths(&self) -> Vec<f64> {
        let widest = self.widest();
        let mut lengths = vec![0.0; self.inverse_spacing.len()];
        for (i, pair) in self.inverse_spacing.windows(2).enumerate() {
            let step = pair[1] - pair[0];
            if step <= widest {
                lengths[i] += 0.5 * step;
                lengths[i + 1] += 0.5 * step;
            }
        }
        lengths
    }

    fn widest(&self) -> f64 {
        let mut steps: Vec<f64> = (self.inverse_spacing.windows(2))
            .map(|pair| pair[1] - pair[0])
            .collect();
        steps.sort_by(f64::total_cmp);
        steps.get(steps.len() / 2).map_or(0.0, |step| GAP * step)
    }
}

impl Model<'_> {
    /// 1/d of every point, and what a peak of the same F² has there per degree over what it has
    /// per unit of 1/d.
    fn reduction(&self, params: &Params) -> Result<(Vec<f64>, Vec<f64>), EngineError> {
        let line = self.lines(params)?[0];
        let values = self.values(params)?;
        let factor = lorentz_polarization(self.setup);
        let at = |x: f64| {
            let mut ray = Ray {
                phase: usize::MAX,
                hkl: [0.0; 3],
                kind: RayKind::default(),
                cell: [1.0, 1.0, 1.0, 90.0, 90.0, 90.0],
                line,
                source: 0,
                two_theta: x,
            };
            for _ in 0..4 {
                ray.two_theta = x - self.terms.shift(&ray, &values.terms).value;
            }
            let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
            let per_degree = cos / line.wavelength;
            (
                2.0 * sin / line.wavelength,
                factor(ray.two_theta) * per_degree,
            )
        };
        Ok(self.setup.data.two_theta.iter().map(|x| at(*x)).unzip())
    }
}

/// `phase` with the f′ and f″ that `other` has at `lines`, their mean if there are several.
fn moved(phase: &Phase, other: &Phase, lines: &[Line]) -> Result<Phase, EngineError> {
    let by_line = anomalous::resolve(other, lines)?.values;
    let total: f64 = lines.iter().map(|line| line.weight).sum();
    let mean = |site: usize| {
        [0, 1].map(|part| {
            let parts = lines.iter().zip(&by_line);
            parts
                .map(|(line, values)| line.weight / total * values[site][part])
                .sum()
        })
    };
    // The patterns are checked to have the same atoms in a phase of one name.
    let sites = phase.structure.sites.iter().enumerate();
    let sites = sites.map(|(place, own)| (own.site_id.clone(), vec![mean(place)]));
    let mut own = phase.clone();
    own.anomalous = Anomalous {
        table: false,
        sites: sites.collect(),
    };
    Ok(own)
}

fn check(name: &str, part: &Part) -> Result<(), EngineError> {
    let is_xray = matches!(part.setup.radiation, Radiation::XRay { .. });
    let terms = &part.model.terms;
    if !is_xray || terms.bank().is_some() || !terms.has_peaks() {
        return Err(unsupported(format!(
            "{name} is no X-ray pattern by angle: f′ and f″ have no other"
        )));
    }
    if let Some(phase) = part.model.extracted_phases().next() {
        return Err(unsupported(format!(
            "the intensities of {phase} in {name} come from the data, not from f′ and f″"
        )));
    }
    Ok(())
}

/// The pattern `near`, close to an absorption edge, against the pattern `far`.
pub fn contrast<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    near: &str,
    far: &str,
) -> Result<Contrast, EngineError> {
    let patterns = patterns.into();
    if near == far {
        return Err(unsupported(format!(
            "{near} differs in nothing from itself: name a second pattern"
        )));
    }
    let params = resolve(patterns.clone(), params)?;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&params))?;
    let place = |name: &str| {
        let found = stack.parts.iter().position(|part| part.name == name);
        let index = found.ok_or_else(|| unsupported(format!("there is no pattern {name}")))?;
        check(name, &stack.parts[index])?;
        Ok::<_, EngineError>(index)
    };
    let (near, far) = (place(near)?, place(far)?);

    let mut setups: Vec<Setup> = stack.parts.iter().map(|part| part.setup.clone()).collect();
    let other = &stack.parts[far];
    let lines = other.model.lines(&other.local(&params)?)?;
    for phase in &mut setups[near].phases {
        let mut others = other.setup.phases.iter();
        let same = others.find(|own| own.name == phase.name).ok_or_else(|| {
            unsupported(format!(
                "{} is not in {}, which does not say what it scatters there",
                phase.name, other.name
            ))
        })?;
        *phase = moved(phase, same, &lines)?;
    }
    let whole = calculate_all(patterns.clone(), &params)?;
    let without = calculate_all(patterns.with_setups(&setups), &params)?.swap_remove(near);

    let reduced = |index: usize| -> Result<Reduced, EngineError> {
        let part = &stack.parts[index];
        let done = &whole[index];
        let (inverse_spacing, factor) = part.model.reduction(&part.local(&params)?)?;
        let over = |values: &[f64]| -> Vec<f64> {
            let points = values.iter().zip(&done.background).zip(&factor);
            points
                .map(|((y, back), factor)| (y - back) / factor)
                .collect()
        };
        let sigma = sigma_of(part.setup, &done.calculated, 0)?;
        Ok(Reduced {
            inverse_spacing,
            observed: over(&part.setup.data.intensity),
            sigma: sigma.map(|own| own.iter().zip(&factor).map(|(s, f)| s / f).collect()),
            calculated: over(&done.calculated),
        })
    };
    let (own, other) = (reduced(near)?, reduced(far)?);
    let widest = other.widest();
    let around: Vec<_> = (own.inverse_spacing.iter())
        .map(|s| other.around(*s, widest))
        .collect();
    let read = |values: &[f64], at: &[(usize, f64); 2]| -> f64 {
        at.iter().map(|(i, weight)| weight * values[*i]).sum()
    };
    let lengths = own.lengths();
    let scale = |own: &[f64], other: &[f64]| {
        let common = own.iter().zip(&around).zip(&lengths);
        let common = common
            .filter_map(|((y, at), length)| Some([length * y, length * read(other, at.as_ref()?)]));
        let [here, there] = common.fold([0.0; 2], |sum, own| [sum[0] + own[0], sum[1] + own[1]]);
        there / here
    };
    let scales = [
        scale(&own.observed, &other.observed),
        scale(&own.calculated, &other.calculated),
    ];
    if scales
        .iter()
        .any(|scale| !(scale.is_finite() && *scale > 0.0))
    {
        return Err(unsupported(format!(
            "{} and {} have no intensity over the background at the same 1/d",
            stack.parts[near].name, stack.parts[far].name
        )));
    }
    let differences = around.iter().enumerate().map(|(i, at)| {
        let at = at.as_ref()?;
        let sigma = own.sigma.as_ref().zip(other.sigma.as_ref());
        Some(Difference {
            observed: scales[0] * own.observed[i] - read(&other.observed, at),
            sigma: sigma.map(|(here, there)| {
                let parts = at.iter().map(|(j, weight)| (weight * there[*j]).powi(2));
                ((scales[0] * here[i]).powi(2) + parts.sum::<f64>()).sqrt()
            }),
            calculated: scales[1] * own.calculated[i] - read(&other.calculated, at),
        })
    });
    let reduced = differences.collect();

    let part = &stack.parts[near];
    let done = &whole[near];
    let bare = without.calculated.iter().zip(&without.background);
    let mut warnings = done.warnings.clone();
    if without.calculated == done.calculated {
        warnings.push(format!(
            "f′ and f″ in {} are those in {}: nothing of the model tells the two apart",
            part.name, stack.parts[far].name
        ));
    }
    Ok(Contrast {
        two_theta: part.setup.data.two_theta.clone(),
        observed: part.setup.data.intensity.clone(),
        sigma: sigma_of(part.setup, &done.calculated, 0)?,
        // A filtered background follows the model, and is the one of the pattern in both.
        without: (bare.zip(&done.background))
            .map(|((y, back), own)| y - back + own)
            .collect(),
        calculated: done.calculated.clone(),
        inverse_spacing: own.inverse_spacing,
        reduced,
        scales,
        warnings,
    })
}
