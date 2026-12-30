//! The part of an HDF5 file that a project is opened from: the text of a project file, with its
//! long arrays of numbers as datasets beside it.

use std::io::Read as _;
use std::path::Path;

use rust_hdf5::{H5File, Hdf5Error};
use serde_json::{Map, Value};

use crate::project::guard::guarded;
use crate::project::nexus;

const GROUP: &str = "project";
const ARRAYS: &str = "arrays";
const HISTORY: &str = "history";
/// Of what is described here. What the text holds has a version of its own.
const LAYOUT: u64 = 1;
const SIGNATURE: [u8; 8] = *b"\x89HDF\r\n\x1a\n";
/// The key in the place of an array, with its number.
const PLACE: &str = "@array";
const LONG: usize = 64;
const ABOUT: &str = "The project with its whole history, the only part that BraggFit opens again. \
                     'history' is JSON text in UTF-8, in which {\"@array\": n} stands for the \
                     dataset n in 'arrays'.";

pub(crate) fn is_hdf5(path: &Path) -> std::io::Result<bool> {
    let mut start = Vec::new();
    let file = std::fs::File::open(path)?;
    file.take(SIGNATURE.len() as u64).read_to_end(&mut start)?;
    Ok(start == SIGNATURE)
}

/// `None`: `path` is not an HDF5 file that can be read.
fn groups(path: &Path) -> Option<Vec<String>> {
    if !is_hdf5(path).ok()? {
        return None;
    }
    let names = || {
        let file = H5File::options().best_effort_locking().open(path)?;
        file.root_group().group_names()
    };
    guarded(|| names().map_err(failed)).ok()
}

pub(crate) fn has_group(path: &Path, name: &str) -> bool {
    groups(path).is_some_and(|groups| groups.iter().any(|own| own == name))
}

/// Whether an HDF5 file at `path` has a project in it.
pub(crate) fn has_project(path: &Path) -> bool {
    has_group(path, GROUP)
}

fn failed(error: Hdf5Error) -> String {
    error.to_string()
}

pub(crate) fn create(path: &Path) -> Result<H5File, String> {
    // Some network file systems have no locks.
    let options = H5File::options().best_effort_locking();
    options.create(path).map_err(failed)
}

pub(crate) fn write(file: &H5File, mut saved: Value) -> Result<(), String> {
    let mut arrays = Vec::new();
    lift(&mut saved, &mut arrays)?;
    let text = serde_json::to_vec(&saved).map_err(|error| error.to_string())?;
    let put = || {
        let group = file.create_group(GROUP)?;
        group.set_attr_string("NX_class", "NXcollection")?;
        group.set_attr_string("description", ABOUT)?;
        group.set_attr_numeric("layout", &LAYOUT)?;
        nexus::array(&group, HISTORY, &text, &[text.len()])?;
        let kept = group.create_group(ARRAYS)?;
        kept.set_attr_string("NX_class", "NXcollection")?;
        for (number, values) in arrays.iter().enumerate() {
            nexus::array(&kept, &number.to_string(), values, &[values.len()])?;
        }
        Ok(())
    };
    put().map_err(failed)
}

/// Takes the long arrays out of `value`.
fn lift(value: &mut Value, arrays: &mut Vec<Vec<f64>>) -> Result<(), String> {
    match value {
        Value::Array(items) => {
            // A whole number would come back as one with a fraction.
            let number = |item: &Value| item.as_number().filter(|n| n.is_f64())?.as_f64();
            let numbers = (items.len() >= LONG).then(|| items.iter().map(number).collect());
            if let Some(Some(numbers)) = numbers {
                let place = (PLACE.to_owned(), Value::from(arrays.len()));
                arrays.push(numbers);
                *value = Value::Object(Map::from_iter([place]));
                return Ok(());
            }
            items.iter_mut().try_for_each(|item| lift(item, arrays))
        }
        Value::Object(fields) => {
            if fields.contains_key(PLACE) {
                return Err(format!("nothing in a project can be called {PLACE}"));
            }
            fields.values_mut().try_for_each(|item| lift(item, arrays))
        }
        _ => Ok(()),
    }
}

fn put_back(value: &mut Value, arrays: &mut [Option<Value>]) -> Result<(), String> {
    match value {
        Value::Array(items) => items.iter_mut().try_for_each(|item| put_back(item, arrays)),
        Value::Object(fields) => {
            if let Some(place) = fields.get(PLACE) {
                let number = place.as_u64().and_then(|n| usize::try_from(n).ok());
                let kept = number.and_then(|number| arrays.get_mut(number)?.take());
                *value = kept.ok_or_else(|| format!("array {place} is missing"))?;
                return Ok(());
            }
            fields
                .values_mut()
                .try_for_each(|item| put_back(item, arrays))
        }
        _ => Ok(()),
    }
}

pub(crate) fn read(path: &Path) -> Result<Value, String> {
    let options = H5File::options().best_effort_locking();
    let file = options.open(path).map_err(failed)?;
    let root = file.root_group();
    if !root
        .group_names()
        .map_err(failed)?
        .iter()
        .any(|name| name == GROUP)
    {
        return Err(format!(
            "this HDF5 file is not a project: it has no group /{GROUP}"
        ));
    }
    let group = root.group(GROUP).map_err(failed)?;
    let layout: u64 = (group.attr("layout"))
        .and_then(|layout| layout.read_numeric())
        .map_err(failed)?;
    if layout > LAYOUT {
        return Err(format!(
            "a newer BraggFit wrote this file: its /{GROUP} has layout {layout}, and this one knows \
             them up to {LAYOUT}"
        ));
    }
    let text = file
        .dataset(&format!("{GROUP}/{HISTORY}"))
        .and_then(|text| text.read_raw::<u8>());
    let mut saved = serde_json::from_slice(&text.map_err(failed)?)
        .map_err(|error| format!("this is not a project file ({error})"))?;
    let kept = group.group(ARRAYS).map_err(failed)?;
    let count = kept.dataset_names().map_err(failed)?.len();
    let mut arrays = (0..count)
        .map(|number| {
            let own = file.dataset(&format!("{GROUP}/{ARRAYS}/{number}"))?;
            let values = own.read_raw::<f64>()?;
            Ok(Some(Value::from(values)))
        })
        .collect::<Result<Vec<_>, _>>()
        .map_err(failed)?;
    put_back(&mut saved, &mut arrays)?;
    if arrays.iter().any(Option::is_some) {
        return Err("an array belongs to nothing".into());
    }
    Ok(saved)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_kept_project_comes_back_as_it_was() {
        let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/project/data");
        let path =
            std::env::temp_dir().join(format!("braggfit-container-{}.h5", std::process::id()));
        for version in 1..=crate::project::VERSION {
            let text = std::fs::read(folder.join(format!("version-{version}.json"))).unwrap();
            let saved: Value = serde_json::from_slice(&text).unwrap();
            let file = create(&path).unwrap();
            write(&file, saved.clone()).unwrap();
            file.close().unwrap();
            assert!(has_project(&path));
            assert!(read(&path).unwrap() == saved, "version {version}");
        }
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn only_long_arrays_of_fractions_are_lifted() {
        let short = Value::from(vec![0.5; LONG - 1]);
        let whole = Value::from(vec![1; LONG]);
        let mixed = Value::from_iter((0..LONG).map(|i| (i > 0).then_some(0.5)));
        let mut value = Value::from(vec![short, whole, mixed]);
        let before = value.clone();
        let mut arrays = Vec::new();
        lift(&mut value, &mut arrays).unwrap();
        assert!(arrays.is_empty() && value == before);
        let mut value = Value::from(vec![0.5; LONG]);
        lift(&mut value, &mut arrays).unwrap();
        assert_eq!((value, arrays.len()), (serde_json::json!({ PLACE: 0 }), 1));
        let mut taken = serde_json::json!({ "phases": { PLACE: 0 } });
        assert!(lift(&mut taken, &mut arrays).is_err());
    }
}
