//! Writes small NXazint1d files for the tests of every crate that reads them.

use std::path::Path;

use rust_hdf5::types::{HBool, VarLenUnicode};
use rust_hdf5::{H5Dataset, H5File, H5Group};

#[derive(Clone)]
pub struct Azint {
    /// In a group `azint1d` in the entry, as when the file has a two-dimensional pattern too.
    pub nested: bool,
    pub units: &'static str,
    pub axis: Vec<f64>,
    pub edges: Option<Vec<f64>>,
    pub frames: Vec<Vec<f64>>,
    pub errors: Option<Vec<Vec<f64>>>,
    pub norm: Option<Vec<f64>>,
    pub wavelength: Option<f64>,
    pub normalized: bool,
    pub polarization: bool,
    pub monitor: bool,
    /// Of the sample, in K, for every frame.
    pub temperature: Option<Vec<f64>>,
}

impl Azint {
    /// Equal bins in 2θ, normalised, without uncertainties.
    pub fn new(axis: Vec<f64>, frames: Vec<Vec<f64>>) -> Self {
        Self {
            nested: false,
            units: "degrees",
            axis,
            edges: None,
            frames,
            errors: None,
            norm: None,
            wavelength: Some(1.0),
            normalized: true,
            polarization: true,
            monitor: false,
            temperature: None,
        }
    }

    pub fn write(&self, path: &Path) {
        let file = H5File::create(path).unwrap();
        let entry = group(&file.root_group(), "entry", "NXentry");
        if let Some(temperature) = &self.temperature {
            let sample = group(&entry, "sample", "NXsample");
            let dataset = array(&sample, "temperature", &[temperature.len()], temperature);
            attribute(&dataset, "units", "K");
            sample
                .write_vlen_strings("name", &vec!["none"; self.frames.len()])
                .unwrap();
        }
        let own = match self.nested {
            true => group(&entry, "azint1d", "NXsubentry"),
            false => entry,
        };
        own.write_vlen_strings("definition", &["NXazint1d"])
            .unwrap();
        flag(&own, "solid_angle_applied", true);
        flag(&own, "polarization_applied", self.polarization);
        flag(&own, "normalization_applied", self.normalized);
        flag(&own, "monitor_applied", false);
        if self.monitor {
            let monitor = group(&own, "monitor", "NXmonitor");
            array(
                &monitor,
                "data",
                &[self.frames.len()],
                &vec![5.0; self.frames.len()],
            );
        }
        let instrument = group(&own, "instrument", "NXinstrument");
        let source = group(&instrument, "source", "NXsource");
        source.write_vlen_strings("probe", &["X-ray"]).unwrap();
        let mono = group(&instrument, "monochromator", "NXmonochromator");
        // As rounded as some writers leave it, so that a reader of it would be seen.
        array(&mono, "energy", &[1], &[12.0]);
        if let Some(wavelength) = self.wavelength {
            let dataset = mono.new_dataset::<f64>().scalar().create("wavelength");
            let dataset = dataset.unwrap();
            dataset.write_raw(&[wavelength]).unwrap();
            attribute(&dataset, "units", "angstrom");
        }
        let data = group(&own, "data", "NXdata");
        let shape = [self.frames.len(), self.axis.len()];
        array(&data, "I", &shape, &self.frames.concat());
        if let Some(errors) = &self.errors {
            array(&data, "I_errors", &shape, &errors.concat());
        }
        let axis = array(&data, "radial_axis", &[self.axis.len()], &self.axis);
        attribute(&axis, "units", self.units);
        if let Some(edges) = &self.edges {
            array(&data, "radial_axis_edges", &[edges.len()], edges);
        }
        if let Some(norm) = &self.norm {
            array(&data, "norm", &[norm.len()], norm);
        }
        file.close().unwrap();
    }
}

fn group(parent: &H5Group, name: &str, class: &str) -> H5Group {
    let group = parent.create_group(name).unwrap();
    group.set_attr_string("NX_class", class).unwrap();
    group
}

fn flag(group: &H5Group, name: &str, value: bool) {
    let dataset = group.new_dataset::<HBool>().scalar().create(name).unwrap();
    dataset.write_raw(&[HBool::from(value)]).unwrap();
}

fn array(group: &H5Group, name: &str, shape: &[usize], values: &[f64]) -> H5Dataset {
    let shape: Vec<u64> = shape.iter().map(|&length| length as u64).collect();
    let dataset = group.new_dataset::<f64>().shape(shape);
    let dataset = dataset.create(name).unwrap();
    dataset.write_raw(values).unwrap();
    dataset
}

fn attribute(dataset: &H5Dataset, name: &str, value: &str) {
    let attribute = dataset.new_attr::<VarLenUnicode>().shape(()).create(name);
    attribute.unwrap().write_string(value).unwrap();
}
