//! The difference that resonant scattering makes between two patterns, as a file.

use std::fmt::Write as _;

use braggfit_engine::{Contrast, Difference};
use braggfit_project::axis::Axis;
use braggfit_project::{Command, Project, Reply};

use crate::view::words;

pub struct Contrasted {
    pub revision: u64,
    pub pattern: String,
    pub reference: String,
    pub contrast: Box<Contrast>,
}

pub fn contrast(
    project: &Project,
    revision: Option<u64>,
    pattern: &str,
    reference: &str,
) -> Result<Contrasted, String> {
    let request = Command::Contrast {
        revision,
        pattern: pattern.to_owned(),
        reference: reference.to_owned(),
    };
    let Reply::Contrast { snapshot, contrast } = project.execute(request).map_err(words)? else {
        unreachable!("the reply to this request");
    };
    Ok(Contrasted {
        revision: snapshot.revision,
        pattern: pattern.to_owned(),
        reference: reference.to_owned(),
        contrast,
    })
}

impl Contrasted {
    pub fn title(&self) -> String {
        format!(
            "what resonant scattering changes in {}, against {}",
            self.pattern, self.reference
        )
    }

    pub fn text(&self) -> String {
        let own = &self.contrast;
        let less = |values: &[f64]| -> Vec<f64> {
            let pairs = values.iter().zip(&own.without);
            pairs.map(|(value, without)| value - without).collect()
        };
        let reduced = |of: fn(&Difference) -> f64| -> Vec<f64> {
            let points = own.reduced.iter();
            points
                .map(|point| point.as_ref().map_or(f64::NAN, of))
                .collect()
        };
        let [observed, calculated] = own.scales;
        let mut text = format!(
            "# {}\n\
             # without_resonance: with the f' and f\" that the model has in {reference}; \
             difference is the pattern less this\n\
             # reduced: background and Lorentz-polarization taken off, per unit of 1/d, times \
             {observed:.6e} (observed) and {calculated:.6e} (calculated), less the same of \
             {reference} at this 1/d\n",
            self.title(),
            reference = self.reference,
        );
        for warning in &own.warnings {
            let _ = writeln!(text, "# {warning}");
        }
        let columns = [
            Some((Axis::Angle.column(), own.two_theta.clone())),
            Some(("one_over_d", own.inverse_spacing.clone())),
            Some(("observed", own.observed.clone())),
            own.sigma.clone().map(|sigma| ("sigma", sigma)),
            Some(("calculated", own.calculated.clone())),
            Some(("without_resonance", own.without.clone())),
            Some(("difference_observed", less(&own.observed))),
            Some(("difference_calculated", less(&own.calculated))),
            Some(("reduced_observed", reduced(|own| own.observed))),
            Some((
                "reduced_sigma",
                reduced(|own| own.sigma.unwrap_or(f64::NAN)),
            )),
            Some(("reduced_calculated", reduced(|own| own.calculated))),
        ];
        let (headers, values): (Vec<_>, Vec<_>) = columns.into_iter().flatten().unzip();
        let values: Vec<&[f64]> = values.iter().map(Vec::as_slice).collect();
        text + &braggfit_io::table(&headers, &values)
    }
}
