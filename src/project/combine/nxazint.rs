//! What combined patterns keep of the NXazint1d files they are from, and such a file of them.

use std::path::Path;

use crate::io::{Azint, Quantity};

use super::{Combined, How};
use crate::project::ProjectError;
use crate::project::container;
use crate::project::file::replace;
use crate::project::nexus::{self, Data, Group};
use crate::project::results::program;
use crate::project::stack::Stack;

/// Wavelengths, bin widths and values that differ by less, relative to their size, are the same.
const SAME: f64 = 1e-4;
/// A place this far from the grid of the bins, in bins, is not on it.
const OFF_GRID: f64 = 0.02;
/// More differing values are only counted in the notes.
const NAMED: usize = 6;

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Kept {
    wavelength: Option<f64>,
    bin_width: Option<f64>,
    normalized: bool,
    solid_angle_applied: Option<bool>,
    polarization_applied: Option<bool>,
    probe: Option<String>,
    values: Vec<(Quantity, f64)>,
}

/// The one thing that all say, or `None`.
fn common<T: PartialEq>(all: impl IntoIterator<Item = T>) -> Option<T> {
    let mut all = all.into_iter();
    let first = all.next()?;
    all.all(|own| own == first).then_some(first)
}

fn range(all: &[f64]) -> Option<(f64, f64)> {
    let low = all.iter().copied().reduce(f64::min)?;
    Some((low, all.iter().copied().fold(low, f64::max)))
}

fn same((low, high): (f64, f64)) -> bool {
    high - low <= SAME * low.abs().max(high.abs())
}

impl Kept {
    /// `None`: all are text files. What the patterns do not agree on goes to `notes`.
    pub(super) fn of(
        stack: &Stack,
        how: How,
        by_monitor: bool,
        notes: &mut Vec<String>,
    ) -> Option<Self> {
        let sources: Vec<&Azint> = stack
            .layers
            .iter()
            .filter_map(|l| l.azint.as_ref())
            .collect();
        if sources.is_empty() {
            return None;
        }
        let waves: Vec<f64> = sources.iter().filter_map(|own| own.wavelength).collect();
        let mut wavelength = waves.first().copied();
        if let Some((low, high)) = range(&waves).filter(|both| !same(*both)) {
            notes.push(format!(
                "the patterns have wavelengths from {low} to {high} Å, so the same reflection is \
                 at other angles"
            ));
            wavelength = None;
        }
        let normalized = common(sources.iter().map(|own| own.normalized));
        if normalized.is_none() {
            notes.push(
                "some of the intensities are divided by the pixels in each bin and others are not"
                    .into(),
            );
        }
        let mut applied = |name, flag: fn(&Azint) -> Option<bool>| {
            let all = common(sources.iter().map(|own| flag(own)));
            if all.is_none() {
                notes.push(format!("not all patterns have the same {name} correction"));
            }
            all.flatten()
        };
        let solid_angle_applied = applied("solid angle", |own| own.solid_angle_applied);
        let polarization_applied = applied("polarization", |own| own.polarization_applied);
        if !by_monitor && sources.iter().any(|own| own.monitor_applied == Some(false)) {
            notes.push(
                "the files have a beam monitor, but the intensities are not divided by it".into(),
            );
        }
        let widths: Option<Vec<f64>> = sources.iter().map(|own| own.bin_width).collect();
        let first = stack.layers[0].azint.as_ref().and(widths);
        let bin_width = first.filter(|all| range(all).is_some_and(same));
        Some(Self {
            wavelength,
            bin_width: bin_width.map(|all| all[0]),
            normalized: normalized.unwrap_or(false),
            solid_angle_applied,
            polarization_applied,
            probe: common(sources.iter().filter_map(|own| own.probe.clone())),
            values: values(stack, how, notes),
        })
    }
}

/// Of a sum or a mean the mean of what the patterns have; of a difference that of the first, the
/// second being what lies under it.
fn values(stack: &Stack, how: How, notes: &mut Vec<String>) -> Vec<(Quantity, f64)> {
    let layers = &stack.layers;
    let mut found = Vec::new();
    let mut differ = Vec::new();
    let of = |layer: &crate::project::stack::Layer, quantity: &Quantity| {
        let mut own = layer.values.iter();
        own.find_map(|(name, value)| (name == quantity).then_some(*value))
    };
    for quantity in stack.quantities() {
        let all: Vec<f64> = layers.iter().filter_map(|own| of(own, quantity)).collect();
        let Some(both) = range(&all) else {
            continue;
        };
        if !same(both) {
            differ.push(format!("{quantity} from {} to {}", both.0, both.1));
        }
        found.push((quantity.clone(), all.iter().sum::<f64>() / all.len() as f64));
    }
    if !differ.is_empty() {
        let more = differ.len().saturating_sub(NAMED);
        differ.truncate(NAMED);
        if more > 0 {
            differ.push(format!("{more} more"));
        }
        notes.push(format!("the patterns differ in {}", differ.join(", ")));
    }
    match how {
        How::Sum | How::Mean => found,
        How::Difference => layers[0].values.clone(),
    }
}

/// Whether the name of `path` is that of an HDF5 file.
pub(crate) fn named_hdf5(path: &Path) -> bool {
    let end = path.extension().unwrap_or_default().to_string_lossy();
    ["h5", "hdf5", "nxs"].contains(&end.to_lowercase().as_str())
}

impl Combined {
    /// Writes an NXazint1d file, with what the files said besides the points, if `path` ends in
    /// `.h5`, `.hdf5` or `.nxs`; otherwise [`Self::text`].
    pub fn write(&self, path: &Path) -> Result<(), String> {
        let text = !named_hdf5(path);
        if !text && self.kept.is_none() {
            return Err(
                "text files say no wavelength and no corrections to put into an HDF5 file: give \
                 a name that ends in .xye"
                    .into(),
            );
        }
        let write = |place: &Path| {
            let failed = |reason: String| ProjectError::Refused(reason);
            match self.kept.as_ref().filter(|_| !text) {
                None => std::fs::write(place, self.text()).map_err(ProjectError::io(path)),
                Some(kept) => self.write_hdf5(place, kept).map_err(failed),
            }
        };
        replace(path, write).map_err(|error| error.to_string())
    }

    fn write_hdf5(&self, path: &Path, kept: &Kept) -> Result<(), String> {
        let file = container::create(path)?;
        let entry = self.entry(kept);
        nexus::write_root(&file, &[entry]).map_err(|error| error.to_string())?;
        file.close().map_err(|error| error.to_string())
    }

    fn entry(&self, kept: &Kept) -> Group {
        let mut entry = Group::new("entry", "NXentry");
        entry.attribute("default", "data");
        entry.field("definition", Data::Text("NXazint1d".into()));
        entry.field("title", Data::Text(self.title.clone()));
        let flags = [
            ("normalization_applied", Some(kept.normalized)),
            ("solid_angle_applied", kept.solid_angle_applied),
            ("polarization_applied", kept.polarization_applied),
        ];
        for (name, applied) in flags {
            if let Some(applied) = applied {
                entry.field(name, Data::Flag(applied));
            }
        }
        let mut process = program();
        for (number, note) in (1..).zip(&self.notes) {
            process.field(&format!("note_{number}"), Data::Text(note.clone()));
        }
        entry.add(process);

        let instrument = entry.child("instrument", "NXinstrument");
        if let Some(probe) = &kept.probe {
            let source = instrument.child("source", "NXsource");
            source.field("probe", Data::Text(probe.clone()));
        }
        let mono = instrument.child("monochromator", "NXmonochromator");
        if let Some(wavelength) = kept.wavelength {
            mono.with_units("wavelength", Data::Number(wavelength), "angstrom");
        }

        let (places, intensity, sigma) = self.bins(kept.bin_width);
        let bins = places.len();
        let data = entry.child("data", "NXdata");
        data.attribute("signal", "I");
        data.attribute("axes", vec![".".to_owned(), "radial_axis".to_owned()]);
        data.field("I", Data::Table(intensity, bins));
        if let Some(sigma) = sigma {
            data.field("I_errors", Data::Table(sigma, bins));
        }
        data.with_units("radial_axis", Data::Numbers(places), "degrees");
        for (quantity, value) in &kept.values {
            entry.put(&quantity.name, *value, quantity.unit.as_deref());
        }
        entry
    }

    /// With a bin that has no value where one of a grid of `width` was left out, so that the
    /// file still has bins of one width.
    fn bins(&self, width: Option<f64>) -> (Vec<f64>, Vec<f64>, Option<Vec<f64>>) {
        let own = &self.pattern;
        let mut places = vec![own.two_theta[0]];
        let mut from = vec![Some(0)];
        for (index, pair) in own.two_theta.windows(2).enumerate() {
            let step = pair[1] - pair[0];
            let bins = width.map_or(1.0, |width| step / width);
            let whole = bins.round();
            if whole > 1.0 && (bins - whole).abs() < OFF_GRID * whole {
                for bin in 1..whole as usize {
                    places.push(pair[0] + step * bin as f64 / whole);
                    from.push(None);
                }
            }
            places.push(pair[1]);
            from.push(Some(index + 1));
        }
        let spread = |values: &Vec<f64>| -> Vec<f64> {
            let value = |at: &Option<usize>| at.map_or(f64::NAN, |at| values[at]);
            from.iter().map(value).collect()
        };
        (
            places,
            spread(&own.intensity),
            own.sigma.as_ref().map(spread),
        )
    }
}
