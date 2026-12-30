//! Reading the NeXus application definition NXazint1d, a powder pattern integrated over the
//! azimuth of an area detector.

use std::f64::consts::PI;
use std::fmt::{Display, Formatter};
use std::io::Read as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::Path;

use rust_hdf5::{H5Dataset, H5File, H5Group};

use crate::io::{Distances, Pattern, PatternError};

const DEFINITION: &str = "NXazint1d";
const SIGNATURE: [u8; 8] = *b"\x89HDF\r\n\x1a\n";
/// Bins whose widths differ by less, relative to their mean, are of one width.
const UNIFORM: f64 = 1e-3;
/// What the definition itself has beside the intensities, along the bins.
const OWN: [&str; 7] = [
    "I",
    "I_errors",
    "norm",
    "radial_axis",
    "radial_axis_edges",
    "azimuthal_axis",
    "azimuthal_axis_edges",
];
/// Links can make a circle of groups.
const DEEPEST: usize = 6;

/// One pattern from a text file or from an NXazint1d file.
#[derive(Clone, Debug, PartialEq)]
pub struct Loaded {
    pub pattern: Pattern,
    /// `None`: of a text file, which holds nothing but the points.
    pub azint: Option<Azint>,
    /// Of a text file that is known to be of G(r).
    pub distances: Option<Distances>,
    /// How the scans of a text file were put together, if they were.
    pub remark: Option<String>,
}

/// What an NXazint1d file says besides the points.
#[derive(Clone, Debug, PartialEq)]
pub struct Azint {
    /// The frame that was read, from 1.
    pub frame: usize,
    pub frames: usize,
    /// Of the monochromator, Å.
    pub wavelength: Option<f64>,
    /// Degrees 2θ, if all bins have the same.
    pub bin_width: Option<f64>,
    /// The intensities are divided by the pixels in each bin, so they are not counts.
    pub normalized: bool,
    pub polarization_applied: Option<bool>,
    pub solid_angle_applied: Option<bool>,
    /// Whether the intensities are divided by the beam monitor, if there is one.
    pub monitor_applied: Option<bool>,
    /// The word of the file, such as "x-ray" or "neutron".
    pub probe: Option<String>,
    /// Of this frame, such as the temperature of the sample. One that is no number is left out.
    pub values: Vec<(Quantity, f64)>,
    /// What was left out, changed or could not be told, for the user to read.
    pub notes: Vec<String>,
}

/// What a file has a value of for every frame.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Quantity {
    /// The path in the entry, such as `sample/temperature`.
    pub name: String,
    pub unit: Option<String>,
}

impl Display for Quantity {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match &self.unit {
            Some(unit) => write!(f, "{} ({unit})", self.name),
            None => f.write_str(&self.name),
        }
    }
}

pub fn is_hdf5(path: &Path) -> std::io::Result<bool> {
    let mut start = Vec::new();
    let file = std::fs::File::open(path)?;
    file.take(SIGNATURE.len() as u64).read_to_end(&mut start)?;
    Ok(start == SIGNATURE)
}

/// The number of patterns in the file at `path`; a text file has one.
pub fn frames(path: &Path) -> Result<usize, PatternError> {
    if !hdf5(path)? {
        return Ok(1);
    }
    opened(path, |file| Ok(Source::find(file)?.frames))
}

/// What the file at `path` has a value of for every frame; a text file or an I
/// without frames: nothing.
pub fn quantities(path: &Path) -> Result<Vec<Quantity>, PatternError> {
    if !hdf5(path)? {
        return Ok(Vec::new());
    }
    opened(path, |file| {
        let found = Source::find(file)?.along_frames()?;
        Ok(found.into_iter().map(|(quantity, _)| quantity).collect())
    })
}

impl Loaded {
    /// `frame` counts from 1. It may be left out if the file has only one.
    pub fn read(path: &Path, frame: Option<usize>) -> Result<Self, PatternError> {
        if hdf5(path)? {
            return opened(path, |file| Source::find(file)?.read(frame));
        }
        if let Some(frame) = frame.filter(|frame| *frame != 1) {
            let reason = format!("there is no frame {frame}: a text file holds one pattern");
            return Err(PatternError::Content(reason));
        }
        Self::of_text(path)
    }

    pub fn of_text(path: &Path) -> Result<Self, PatternError> {
        let (pattern, remark) = Pattern::read_with_remark(path)?;
        Ok(Self {
            pattern,
            azint: None,
            distances: Distances::of(path),
            remark,
        })
    }
}

pub(crate) fn hdf5(path: &Path) -> Result<bool, PatternError> {
    is_hdf5(path).map_err(|source| PatternError::Read {
        path: path.display().to_string(),
        source,
    })
}

/// A damaged file can make the HDF5 library panic.
fn opened<T>(
    path: &Path,
    work: impl FnOnce(&H5File) -> Result<T, String>,
) -> Result<T, PatternError> {
    let work = || {
        // Some network file systems have no locks.
        let options = H5File::options().best_effort_locking();
        work(&options.open(path).map_err(text)?)
    };
    catch_unwind(AssertUnwindSafe(work))
        .unwrap_or_else(|_| Err("the HDF5 file is damaged".into()))
        .map_err(PatternError::Content)
}

fn text(error: impl Display) -> String {
    error.to_string()
}

/// A group with the file it is in, which the library reads datasets from by their whole path.
struct Node<'a> {
    file: &'a H5File,
    path: String,
    group: H5Group,
}

impl<'a> Node<'a> {
    fn groups(&self) -> Result<Vec<Node<'a>>, String> {
        let names = self.group.group_names().map_err(text)?;
        Ok(names.iter().filter_map(|name| self.group(name)).collect())
    }

    fn group(&self, name: &str) -> Option<Node<'a>> {
        Some(Node {
            file: self.file,
            path: format!("{}{name}/", self.path),
            group: self.group.group(name).ok()?,
        })
    }

    fn dataset(&self, name: &str) -> Option<H5Dataset> {
        self.file.dataset(&format!("{}{name}", self.path)).ok()
    }

    fn child(&self, class: &str) -> Option<Node<'a>> {
        let is = |node: &Node| {
            node.group
                .attr_string("NX_class")
                .is_ok_and(|own| own == class)
        };
        self.groups().ok()?.into_iter().find(is)
    }

    fn is_azint(&self) -> bool {
        self.dataset("definition")
            .and_then(|definition| string(&definition))
            .is_some_and(|definition| definition == DEFINITION)
    }
}

/// The group that holds the definition, and the entry around it if that is another one.
struct Source<'a> {
    own: Node<'a>,
    entry: Option<Node<'a>>,
    data: Node<'a>,
    axis: H5Dataset,
    intensity: H5Dataset,
    frames: usize,
    bins: usize,
}

impl<'a> Source<'a> {
    fn find(file: &'a H5File) -> Result<Self, String> {
        let root = Node {
            file,
            path: String::new(),
            group: file.root_group(),
        };
        let mut found = Vec::new();
        for entry in root.groups()? {
            if entry.is_azint() {
                found.push((entry, None));
                continue;
            }
            let own = entry.groups()?.into_iter().filter(Node::is_azint);
            for own in own.collect::<Vec<_>>() {
                found.push((own, root.group(entry.path.trim_end_matches('/'))));
            }
        }
        let Some((own, entry)) = found.pop() else {
            return Err(format!("the HDF5 file has no {DEFINITION} in it"));
        };
        if !found.is_empty() {
            let count = found.len() + 1;
            return Err(format!(
                "the HDF5 file has {count} entries of {DEFINITION}, and it is not clear which to \
                 read"
            ));
        }
        let holds = |node: &Node| node.dataset("I").is_some();
        let data = (own.group("data").filter(holds))
            .or_else(|| own.groups().ok()?.into_iter().find(holds));
        let datasets = data.and_then(|data| {
            let (intensity, axis) = (data.dataset("I")?, data.dataset("radial_axis")?);
            Some((data, intensity, axis))
        });
        let (data, intensity, axis) = datasets
            .ok_or_else(|| format!("the {DEFINITION} has no data with I and radial_axis"))?;
        let shape = intensity.shape().map_err(text)?;
        let (frames, bins) = match shape[..] {
            [bins] => (1, bins),
            [frames, bins] => (frames, bins),
            _ => return Err("I is not an array of frames and bins".into()),
        };
        if frames == 0 {
            return Err("the file has no frames".into());
        }
        Ok(Self {
            own,
            entry,
            data,
            axis,
            intensity,
            frames: frames as usize,
            bins: bins as usize,
        })
    }

    fn read(&self, frame: Option<usize>) -> Result<Loaded, String> {
        let frames = self.frames;
        let frame = match frame {
            None if frames == 1 => 1,
            None => {
                return Err(format!(
                    "the file has {frames} frames: choose one of them, or refine them as a \
                     sequence"
                ));
            }
            Some(frame) if (1..=frames).contains(&frame) => frame,
            Some(frame) => return Err(format!("there is no frame {frame}: the file has {frames}")),
        };
        let mut notes = Vec::new();
        let wavelength = self.wavelength(&mut notes)?;
        let axis = self.axis(wavelength)?;
        let edges = match self.optional("radial_axis_edges")? {
            Some(edges) if edges.len() == self.bins + 1 => Some(self.degrees(&edges, wavelength)?),
            Some(_) => return Err("radial_axis_edges must have one value more than I".into()),
            None => None,
        };
        let bin_width = bin_width(edges.as_deref().unwrap_or(&axis));
        if bin_width.is_none() {
            notes.push("the bins are not equally wide in 2θ, so no bin width is taken".into());
        }

        let mut intensity = self.row(&self.intensity, frame)?;
        let mut sigma = match self.data.dataset("I_errors") {
            Some(errors) => Some(self.row(&errors, frame)?),
            None => None,
        };
        let norm = self.norm(frame)?;
        let applied = self.flag("normalization_applied");
        let divide = norm.as_deref().filter(|_| applied == Some(false));
        if let Some(norm) = divide {
            for values in [Some(&mut intensity), sigma.as_mut()].into_iter().flatten() {
                for (value, norm) in values.iter_mut().zip(norm) {
                    *value /= norm;
                }
            }
            notes.push("the intensities were divided by the norm in the file".into());
        } else if applied != Some(true) {
            notes.push(
                "the file does not have the intensities divided by the pixels in each bin".into(),
            );
        }
        self.corrections(&mut notes);

        let measured = |bin: usize| {
            norm.as_ref().is_none_or(|norm| norm[bin] > 0.0)
                && intensity[bin].is_finite()
                && sigma.as_ref().is_none_or(|sigma| sigma[bin].is_finite())
        };
        let mut keep: Vec<usize> = (0..self.bins).filter(|&bin| measured(bin)).collect();
        let empty = self.bins - keep.len();
        if empty > 0 {
            let bins = if empty == 1 { "bin" } else { "bins" };
            notes.push(format!("{empty} {bins} without a measured value left out"));
        }
        if let Some(sigma) = &sigma {
            let nothing = |bin: &usize| intensity[*bin] == 0.0 && sigma[*bin] == 0.0;
            while keep.last().is_some_and(nothing) {
                keep.pop();
            }
            let start = keep.iter().take_while(|bin| nothing(bin)).count();
            keep.drain(..start);
            if let Some(&bin) = keep.iter().find(|&&bin| sigma[bin] <= 0.0) {
                return Err(format!(
                    "the uncertainty at 2θ = {:.4}° is not positive",
                    axis[bin]
                ));
            }
        }
        if keep.len() < 2 {
            return Err("the frame has fewer than two measured points".into());
        }
        let values = self.along_frames()?.into_iter();
        let values = values.filter_map(|(quantity, dataset)| {
            let value = element(&dataset, frame)?;
            value.is_finite().then_some((quantity, value))
        });
        let pick = |values: &[f64]| keep.iter().map(|&bin| values[bin]).collect();
        Ok(Loaded {
            pattern: Pattern {
                two_theta: pick(&axis),
                intensity: pick(&intensity),
                sigma: sigma.as_deref().map(pick),
            },
            distances: None,
            remark: None,
            azint: Some(Azint {
                frame,
                frames,
                wavelength,
                bin_width,
                normalized: applied == Some(true) || divide.is_some(),
                polarization_applied: self.flag("polarization_applied"),
                solid_angle_applied: self.flag("solid_angle_applied"),
                monitor_applied: self.monitor_applied(),
                probe: self.probe(),
                values: values.collect(),
                notes,
            }),
        })
    }

    /// The numbers in the entry that are as many as the frames.
    fn along_frames(&self) -> Result<Vec<(Quantity, H5Dataset)>, String> {
        let mut found = Vec::new();
        let axes = self.intensity.shape().map_err(text)?;
        if axes.len() > 1 {
            let entry = self.entry.as_ref().unwrap_or(&self.own);
            self.collect(entry, &entry.path, DEEPEST, &mut found)?;
        }
        Ok(found)
    }

    fn collect(
        &self,
        node: &Node,
        start: &str,
        deeper: usize,
        found: &mut Vec<(Quantity, H5Dataset)>,
    ) -> Result<(), String> {
        for name in node.group.dataset_names().map_err(text)? {
            if node.path == self.data.path && OWN.contains(&name.as_str()) {
                continue;
            }
            let Some(dataset) = node.dataset(&name) else {
                continue;
            };
            let fits = (dataset.shape()).is_ok_and(|shape| shape == [self.frames as u64]);
            if fits && element(&dataset, 1).is_some() {
                let name = format!("{}{name}", &node.path[start.len()..]);
                let unit = units(&dataset).filter(|unit| !unit.is_empty());
                found.push((Quantity { name, unit }, dataset));
            }
        }
        if deeper > 0 {
            for group in node.groups()? {
                self.collect(&group, start, deeper - 1, found)?;
            }
        }
        Ok(())
    }

    fn corrections(&self, notes: &mut Vec<String>) {
        if self.flag("solid_angle_applied") != Some(true) {
            notes.push(
                "the file does not have the intensities corrected for the solid angle".into(),
            );
        }
        if self.monitor_applied() == Some(false) {
            notes.push(
                "the file has a beam monitor, but the intensities are not divided by it".into(),
            );
        }
    }

    fn monitor_applied(&self) -> Option<bool> {
        let applied = self.flag("monitor_applied") == Some(true);
        self.nearest("NXmonitor").map(|_| applied)
    }

    /// From the monochromator alone: writers round the energy.
    fn wavelength(&self, notes: &mut Vec<String>) -> Result<Option<f64>, String> {
        let dataset = self
            .nearest("NXinstrument")
            .and_then(|instrument| instrument.child("NXmonochromator"))
            .and_then(|monochromator| monochromator.dataset("wavelength"));
        let Some(dataset) = dataset else {
            notes.push("the file does not say the wavelength".into());
            return Ok(None);
        };
        let units = units(&dataset).unwrap_or_default();
        let scale = match units.to_lowercase().as_str() {
            "" | "angstrom" | "angstroms" | "å" | "a" => 1.0,
            "nm" | "nanometer" | "nanometre" => 10.0,
            _ => return Err(format!("the wavelength has the unknown unit \"{units}\"")),
        };
        match dataset.read_numeric_as::<f64>().map_err(text)?[..] {
            [value] if value.is_finite() && value > 0.0 => Ok(Some(value * scale)),
            _ => Err("the wavelength is not one positive number".into()),
        }
    }

    fn axis(&self, wavelength: Option<f64>) -> Result<Vec<f64>, String> {
        let values = self.axis.read_numeric_as::<f64>().map_err(text)?;
        if values.len() != self.bins {
            return Err("radial_axis and I do not have the same number of bins".into());
        }
        let degrees = self.degrees(&values, wavelength)?;
        // Not `<=`, which a NaN would pass.
        if !degrees.windows(2).all(|pair| pair[0] < pair[1]) {
            return Err("radial_axis is not strictly increasing".into());
        }
        Ok(degrees)
    }

    /// 2θ of `values` in the unit of the radial axis.
    fn degrees(&self, values: &[f64], wavelength: Option<f64>) -> Result<Vec<f64>, String> {
        let units = units(&self.axis).ok_or("radial_axis has no unit")?;
        let per_angstrom = match units.to_lowercase().as_str() {
            "degrees" | "degree" | "deg" | "°" => return Ok(values.to_vec()),
            "radians" | "radian" | "rad" => {
                return Ok(values.iter().map(|value| value.to_degrees()).collect());
            }
            "1/angstrom" | "angstrom^-1" | "1/å" | "å^-1" | "a^-1" | "1/a" => 1.0,
            "1/nm" | "nm^-1" => 0.1,
            _ => return Err(format!("radial_axis has the unknown unit \"{units}\"")),
        };
        let wavelength = wavelength
            .ok_or("radial_axis is q, which needs the wavelength of the monochromator")?;
        let sines = values
            .iter()
            .map(|q| q * per_angstrom * wavelength / (4.0 * PI));
        sines
            .map(|sine| match sine.abs() <= 1.0 {
                true => Ok(2.0 * sine.asin().to_degrees()),
                false => Err("radial_axis goes beyond the q that the wavelength can reach".into()),
            })
            .collect()
    }

    fn optional(&self, name: &str) -> Result<Option<Vec<f64>>, String> {
        let Some(dataset) = self.data.dataset(name) else {
            return Ok(None);
        };
        Ok(Some(dataset.read_numeric_as().map_err(text)?))
    }

    /// The pixels of each bin, for all frames or for each.
    fn norm(&self, frame: usize) -> Result<Option<Vec<f64>>, String> {
        let Some(norm) = self.data.dataset("norm") else {
            return Ok(None);
        };
        if norm.shape().map_err(text)? == [self.bins as u64] {
            return Ok(Some(norm.read_numeric_as().map_err(text)?));
        }
        self.row(&norm, frame).map(Some)
    }

    fn row(&self, dataset: &H5Dataset, frame: usize) -> Result<Vec<f64>, String> {
        let shape = dataset.shape().map_err(text)?;
        let bins = self.bins as u64;
        if shape == [bins] && self.frames == 1 {
            return dataset.read_numeric_as().map_err(text);
        }
        if shape != [self.frames as u64, bins] {
            return Err("I_errors or norm does not have the shape of I".into());
        }
        dataset
            .read_numeric_slice_as(&[frame as u64 - 1, 0], &[1, bins])
            .map_err(text)
    }

    fn flag(&self, name: &str) -> Option<bool> {
        let read = |node: &Node| {
            let bytes = node.dataset(name)?.read_raw_bytes().ok()?;
            Some(bytes.iter().any(|byte| *byte != 0))
        };
        read(&self.own).or_else(|| self.entry.as_ref().and_then(read))
    }

    fn probe(&self) -> Option<String> {
        let source = self.nearest("NXinstrument")?.child("NXsource")?;
        let probe = string(&source.dataset("probe")?)?;
        Some(probe.to_lowercase())
    }

    /// The group of `class` beside the data, or in the entry around it.
    fn nearest(&self, class: &str) -> Option<Node<'a>> {
        let outer = || self.entry.as_ref()?.child(class);
        self.own.child(class).or_else(outer)
    }
}

/// `None` if it is no number.
fn element(dataset: &H5Dataset, frame: usize) -> Option<f64> {
    let values = dataset.read_numeric_slice_as(&[frame as u64 - 1], &[1]);
    values.ok()?.first().copied()
}

fn string(dataset: &H5Dataset) -> Option<String> {
    let first = dataset.read_strings_lossy().ok()?.into_iter().next()?;
    Some(first.trim_end_matches('\0').trim().to_owned())
}

fn units(dataset: &H5Dataset) -> Option<String> {
    let units = dataset.attr("units").ok()?.read_string().ok()?;
    Some(units.trim_end_matches('\0').trim().to_owned())
}

fn bin_width(edges: &[f64]) -> Option<f64> {
    let mean = (edges.last()? - edges.first()?) / (edges.len() - 1) as f64;
    let uniform = |pair: &[f64]| (pair[1] - pair[0] - mean).abs() <= UNIFORM * mean;
    (edges.len() > 1 && mean > 0.0 && edges.windows(2).all(uniform)).then_some(mean)
}
