//! Points left out of the data that the engine is given.

use std::collections::BTreeMap;
use std::sync::Arc;

use braggfit_engine::{EngineError, Experiment};
use braggfit_io::Pattern;

#[derive(Clone, Debug)]
pub(crate) struct Cut {
    all: Arc<Pattern>,
    /// Never empty.
    regions: Vec<[f64; 2]>,
    kept: Arc<Pattern>,
}

impl Cut {
    fn new(all: Arc<Pattern>, regions: Vec<[f64; 2]>) -> Result<Self, String> {
        for [low, high] in &regions {
            if !low.is_finite() || !high.is_finite() {
                return Err(format!("the excluded region {low} to {high} has no end"));
            }
            if low > high {
                return Err(format!("the excluded region {low} to {high} is reversed"));
            }
        }
        let out = |x: f64| {
            regions
                .iter()
                .any(|[low, high]| (*low..=*high).contains(&x))
        };
        let keep: Vec<bool> = all.two_theta.iter().map(|&x| !out(x)).collect();
        let pick = |values: &[f64]| -> Vec<f64> {
            let pairs = values.iter().zip(&keep);
            pairs.filter(|(_, keep)| **keep).map(|(v, _)| *v).collect()
        };
        let kept = Pattern {
            two_theta: pick(&all.two_theta),
            intensity: pick(&all.intensity),
            sigma: all.sigma.as_deref().map(pick),
        };
        if kept.two_theta.len() < 2 {
            return Err("the excluded regions leave no data".into());
        }
        Ok(Self {
            all,
            regions,
            kept: Arc::new(kept),
        })
    }

    /// Whether points are left out between those that are kept.
    fn inside(&self) -> bool {
        let [all, kept] = [&self.all, &self.kept].map(|data| &data.two_theta);
        let first = all.iter().position(|x| *x == kept[0]);
        first.is_none_or(|first| !all[first..].starts_with(kept))
    }
}

/// By pattern, of those with excluded regions.
#[derive(Clone, Debug, Default)]
pub(crate) struct Cuts(BTreeMap<String, Cut>);

impl Cuts {
    pub fn regions(&self, pattern: &str) -> &[[f64; 2]] {
        self.0.get(pattern).map_or(&[], |cut| &cut.regions)
    }

    pub fn all<'a>(&'a self, experiment: &'a Experiment, name: &str) -> Option<&'a Arc<Pattern>> {
        if let Some(cut) = self.0.get(name) {
            return Some(&cut.all);
        }
        let mut members = experiment.patterns.iter();
        let member = members.find(|member| member.name == name)?;
        Some(&member.setup.data)
    }

    pub fn set(
        &mut self,
        experiment: &mut Experiment,
        pattern: &str,
        all: Arc<Pattern>,
        regions: Vec<[f64; 2]>,
    ) -> Result<(), EngineError> {
        self.set_again(experiment, pattern, all, regions, &mut Vec::new())
    }

    /// As [`Self::set`], with one copy of the data for all that are cut alike.
    pub fn set_again(
        &mut self,
        experiment: &mut Experiment,
        pattern: &str,
        all: Arc<Pattern>,
        regions: Vec<[f64; 2]>,
        made: &mut Vec<Cut>,
    ) -> Result<(), EngineError> {
        let data = data(experiment, pattern)?;
        if regions.is_empty() {
            *data = all;
            self.0.remove(pattern);
            return Ok(());
        }
        let mut before = made.iter();
        let cut = match before.find(|cut| Arc::ptr_eq(&cut.all, &all) && cut.regions == regions) {
            Some(cut) => cut.clone(),
            None => {
                let cut = Cut::new(all, regions);
                let refuse = |reason| EngineError::Unsupported(format!("{pattern}: {reason}"));
                made.push(cut.map_err(refuse)?);
                made[made.len() - 1].clone()
            }
        };
        *data = Arc::clone(&cut.kept);
        self.0.insert(pattern.to_owned(), cut);
        self.allow_filter(experiment, pattern)
    }

    /// The engine would only say that the data are not evenly spaced, not that a region is why.
    pub fn allow_filter(&self, experiment: &Experiment, pattern: &str) -> Result<(), EngineError> {
        let mut members = experiment.patterns.iter();
        let member = members.find(|member| member.name == pattern);
        let filtered = member.is_some_and(|member| member.setup.background_filter.is_some());
        match self.0.get(pattern) {
            Some(cut) if filtered && cut.inside() => Err(EngineError::Unsupported(format!(
                "{pattern}: the Fourier background filter needs data without a gap, and an \
                 excluded region lies inside them; turn the filter off, or exclude only at the \
                 ends of the pattern"
            ))),
            _ => Ok(()),
        }
    }
}

pub(crate) fn data<'a>(
    experiment: &'a mut Experiment,
    pattern: &str,
) -> Result<&'a mut Arc<Pattern>, EngineError> {
    let mut members = experiment.patterns.iter_mut();
    let found = members.find(|member| member.name == pattern);
    known(found.map(|member| &mut member.setup.data), pattern)
}

pub(crate) fn known<T>(found: Option<T>, pattern: &str) -> Result<T, EngineError> {
    found.ok_or_else(|| EngineError::Unsupported(format!("no pattern is named {pattern}")))
}
