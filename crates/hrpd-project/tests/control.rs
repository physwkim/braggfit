//! What a control file leaves open.

use std::path::{Path, PathBuf};

use hrpd_project::control::{Beside, Geometry, Options, convert, questions};

const OPEN: &str = include_str!("data/open.pcr");

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

fn written(name: &str, text: &str) -> PathBuf {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("control");
    std::fs::create_dir_all(&folder).unwrap();
    let path = folder.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

#[test]
fn a_file_leaves_open_what_the_user_can_tell() {
    let path = written("open.pcr", OPEN);
    let open = questions(&path, Beside::default(), &Options::default()).unwrap();
    let [held] = &open.geometry[..] else {
        panic!("{open:?}");
    };
    assert!(held.starts_with("The file does not say how"), "{held}");
    assert!(held.ends_with("(SyCos SySin, line 23)"), "{held}");
    let [kelvin] = &open.temperature[..] else {
        panic!("{open:?}");
    };
    let restraints = "Linear restraint Cold, linear restraint Warm: ";
    assert!(kelvin.starts_with(restraints), "{kelvin}");
    assert!(kelvin.contains("(lines "), "{kelvin}");

    // The question stays while it is answered, and the answers are enough.
    for geometry in [Geometry::Plate, Geometry::Capillary] {
        let beside = Beside {
            geometry: Some(geometry),
            temperature: Some(8.0),
            ..Beside::default()
        };
        assert_eq!(
            questions(&path, beside, &Options::default()),
            Ok(open.clone())
        );
        let done = convert(&path, "open.pcr", beside, &Options::default()).unwrap();
        let notes = done.notes.join("\n");
        assert!(!notes.contains("does not say how"), "{notes}");
        assert!(notes.contains("Warm: does not act at 8 K"), "{notes}");
    }
}

#[test]
fn a_file_or_its_data_that_tell_leave_nothing_open() {
    let still = with(OPEN, "-0.03000   31.0  0.00000", " 0.00000    0.0  0.00000");
    let still = still.replace("      16    !", "      15    !");
    let path = written("still.pcr", &still);
    let open = questions(&path, Beside::default(), &Options::default()).unwrap();
    assert!(open.geometry.is_empty(), "{open:?}");
    assert!(!open.temperature.is_empty());

    let always = OPEN.replace(" T<17.5", "").replace(" T>17.5", "");
    let path = written("always.pcr", &always);
    let open = questions(&path, Beside::default(), &Options::default()).unwrap();
    assert!(open.temperature.is_empty(), "{open:?}");
    assert!(!open.geometry.is_empty());
}
