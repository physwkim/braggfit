#[path = "support/scratch.rs"]
mod scratch;

use std::path::PathBuf;

use braggfit_io::{Loaded, Pattern, frames, quantities};

#[path = "support/nxazint.rs"]
mod nxazint;

use nxazint::Azint;

fn place(name: &str) -> PathBuf {
    let folder = scratch::folder().join("azint");
    std::fs::create_dir_all(&folder).unwrap();
    folder.join(name)
}

fn simple() -> Azint {
    let frame = vec![4.0, 5.0, 6.0, 7.0];
    let next = frame.iter().map(|value| value + 10.0).collect();
    Azint::new(vec![10.0, 10.1, 10.2, 10.3], vec![frame, next])
}

fn read(name: &str, file: &Azint, frame: Option<usize>) -> Result<Loaded, String> {
    let path = place(name);
    file.write(&path);
    Loaded::read(&path, frame).map_err(|error| error.to_string())
}

fn notes(loaded: &Loaded) -> String {
    loaded.azint.as_ref().unwrap().notes.join("; ")
}

#[test]
fn reads_a_frame_in_both_places() {
    for nested in [false, true] {
        let file = Azint { nested, ..simple() };
        let loaded = read(&format!("nested-{nested}.h5"), &file, Some(2)).unwrap();
        assert_eq!(loaded.pattern.two_theta, file.axis);
        assert_eq!(loaded.pattern.intensity, [14.0, 15.0, 16.0, 17.0]);
        assert_eq!(loaded.pattern.sigma, None);
        let azint = loaded.azint.unwrap();
        assert_eq!((azint.frame, azint.frames), (2, 2));
        assert_eq!(azint.wavelength, Some(1.0));
        assert!((azint.bin_width.unwrap() - 0.1).abs() < 1e-9);
        assert!(azint.normalized);
        assert_eq!(azint.polarization_applied, Some(true));
        assert_eq!(azint.probe.as_deref(), Some("x-ray"));
        assert_eq!(azint.notes, Vec::<String>::new());
    }
}

#[test]
fn what_the_file_says_of_every_frame_is_read() {
    for nested in [false, true] {
        let mut file = Azint {
            nested,
            monitor: true,
            temperature: Some(vec![293.5, 158.0]),
            // As many bins as frames, which makes them no values of the frames.
            norm: Some(vec![9.0, 9.0]),
            ..Azint::new(vec![10.0, 10.1], vec![vec![4.0, 5.0], vec![6.0, 7.0]])
        };
        let name = format!("values-{nested}.h5");
        let said = |loaded: Loaded| {
            let values = loaded.azint.unwrap().values.into_iter();
            let mut values: Vec<_> = values.map(|(q, v)| (q.to_string(), v)).collect();
            values.sort_by(|a, b| a.0.cmp(&b.0));
            values
        };
        let monitor = if nested {
            "azint1d/monitor/data"
        } else {
            "monitor/data"
        };
        let temperature = "sample/temperature (K)";
        let wanted = [(monitor.to_owned(), 5.0), (temperature.to_owned(), 158.0)];
        assert_eq!(said(read(&name, &file, Some(2)).unwrap()), wanted);
        assert_eq!(quantities(&place(&name)).unwrap().len(), 2);

        file.temperature = Some(vec![293.5, f64::NAN]);
        assert_eq!(said(read(&name, &file, Some(2)).unwrap()), wanted[..1]);
        file.frames.truncate(1);
        file.temperature = Some(vec![293.5]);
        // Of a file with one frame these are the numbers in lists of one.
        let energy = match nested {
            true => "azint1d/instrument/monochromator/energy",
            false => "instrument/monochromator/energy",
        };
        let wanted = [(energy, 12.0), (monitor, 5.0), (temperature, 293.5)];
        let wanted = wanted.map(|(name, value)| (name.to_owned(), value));
        assert_eq!(said(read(&name, &file, Some(1)).unwrap()), wanted);
        assert_eq!(quantities(&place(&name)).unwrap().len(), 3);
    }
}

#[test]
fn a_frame_has_to_be_chosen() {
    let error = read("choice.h5", &simple(), None).unwrap_err();
    assert!(error.contains("2 frames"), "{error}");
    for frame in [0, 3] {
        let error = read("choice.h5", &simple(), Some(frame)).unwrap_err();
        assert!(error.contains("no frame"), "{error}");
    }
    assert_eq!(frames(&place("choice.h5")).unwrap(), 2);
    let mut one = simple();
    one.frames.truncate(1);
    assert_eq!(
        read("one.h5", &one, None).unwrap().pattern.intensity[0],
        4.0
    );
}

#[test]
fn q_becomes_two_theta() {
    let wavelength = 0.5;
    let q = |two_theta: f64| {
        4.0 * std::f64::consts::PI * (two_theta.to_radians() / 2.0).sin() / wavelength
    };
    let mut file = simple();
    file.wavelength = Some(wavelength);
    for (units, scale) in [("1/angstrom", 1.0), ("1/nm", 10.0)] {
        file.units = units;
        file.axis = [10.0, 40.0, 80.0, 120.0]
            .map(|angle| q(angle) * scale)
            .to_vec();
        let loaded = read("q.h5", &file, Some(1)).unwrap();
        for (own, wanted) in loaded
            .pattern
            .two_theta
            .iter()
            .zip([10.0, 40.0, 80.0, 120.0])
        {
            assert!((own - wanted).abs() < 1e-9, "{own}");
        }
        assert_eq!(loaded.azint.unwrap().bin_width, None);
    }
    file.wavelength = None;
    let error = read("q.h5", &file, Some(1)).unwrap_err();
    assert!(error.contains("needs the wavelength"), "{error}");
    file.wavelength = Some(5.0);
    let error = read("q.h5", &file, Some(1)).unwrap_err();
    assert!(error.contains("can reach"), "{error}");
}

#[test]
fn empty_bins_are_left_out() {
    let mut file = simple();
    file.frames[0][1] = 0.0;
    file.norm = Some(vec![3.0, 0.0, 3.0, 3.0]);
    file.frames[0][3] = f64::NAN;
    let loaded = read("empty.h5", &file, Some(1)).unwrap();
    assert_eq!(loaded.pattern.two_theta, [10.0, 10.2]);
    assert_eq!(notes(&loaded), "2 bins without a measured value left out");
    file.frames[0] = vec![f64::NAN; 4];
    assert!(read("empty.h5", &file, Some(1)).is_err());
}

#[test]
fn uncertainties_are_read_and_checked() {
    let mut file = simple();
    file.frames[0] = vec![0.0, 5.0, 6.0, 7.0];
    file.errors = Some(vec![vec![0.0, 0.5, 0.6, 0.7]; 2]);
    let loaded = read("errors.h5", &file, Some(1)).unwrap();
    assert_eq!(loaded.pattern.intensity, [5.0, 6.0, 7.0]);
    assert_eq!(loaded.pattern.sigma, Some(vec![0.5, 0.6, 0.7]));
    file.errors = Some(vec![vec![0.4, 0.5, 0.0, 0.7]; 2]);
    let error = read("errors.h5", &file, Some(1)).unwrap_err();
    assert!(error.contains("10.2000"), "{error}");
}

#[test]
fn what_was_not_applied_is_said() {
    let mut file = simple();
    file.normalized = false;
    file.monitor = true;
    file.errors = Some(vec![vec![1.0; 4]; 2]);
    let loaded = read("raw.h5", &file, Some(1)).unwrap();
    assert!(!loaded.azint.as_ref().unwrap().normalized);
    assert!(notes(&loaded).contains("divided by the pixels"));
    assert!(notes(&loaded).contains("monitor"));
    file.norm = Some(vec![2.0; 4]);
    let loaded = read("raw.h5", &file, Some(1)).unwrap();
    assert_eq!(loaded.pattern.intensity, [2.0, 2.5, 3.0, 3.5]);
    assert_eq!(loaded.pattern.sigma, Some(vec![0.5; 4]));
    assert!(loaded.azint.unwrap().normalized);
}

#[test]
fn other_files_are_refused() {
    let mut file = simple();
    file.units = "mm";
    let error = read("unit.h5", &file, Some(1)).unwrap_err();
    assert!(error.contains("unknown unit"), "{error}");
    let mut file = simple();
    file.axis[2] = 10.0;
    let error = read("order.h5", &file, Some(1)).unwrap_err();
    assert!(error.contains("increasing"), "{error}");

    let path = place("whole.h5");
    simple().write(&path);
    let error = Pattern::read(&path).unwrap_err().to_string();
    assert!(error.contains("HDF5"), "{error}");
    let bytes = std::fs::read(&path).unwrap();
    let cut = place("cut.h5");
    for part in 1..8 {
        std::fs::write(&cut, &bytes[..bytes.len() * part / 8]).unwrap();
        assert!(Loaded::read(&cut, Some(1)).is_err());
    }
    let other = place("other.h5");
    rust_hdf5::H5File::create(&other).unwrap().close().unwrap();
    let error = Loaded::read(&other, None).unwrap_err().to_string();
    assert!(error.contains("no NXazint1d"), "{error}");
}

#[test]
fn a_text_file_is_one_frame() {
    let path = place("text.xye");
    std::fs::write(&path, "1 2 1\n2 3 1\n").unwrap();
    assert_eq!(frames(&path).unwrap(), 1);
    assert_eq!(Loaded::read(&path, Some(1)).unwrap().azint, None);
    assert!(Loaded::read(&path, Some(2)).is_err());
}
