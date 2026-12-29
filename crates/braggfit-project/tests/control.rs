//! What a control file leaves open.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::PathBuf;

use braggfit_project::control::{Beside, Geometry, Options, convert, questions};

const OPEN: &str = include_str!("data/open.pcr");

fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

fn written(name: &str, text: &str) -> PathBuf {
    let folder = scratch::folder().join("control");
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
fn the_points_that_a_search_compares_are_found_beside_the_file() {
    const LIST: &str = include_str!("../../braggfit-pcr/tests/data/list.pcr");
    let control = "   0   0   1   0   0   0   0\nWGHT";
    let text = with(LIST, control, "   0   1   3   0   0   0   0\nWGHT");
    let text = with(
        &text,
        "0.00000  0.00000  0.50000   0.12500",
        "0.10000  0.30000  0.50000   0.50000",
    );
    let codes = "0.00     0.00     0.00    21.00     0.00";
    let text = with(&text, codes, "0.00    71.00     0.00    21.00     0.00");
    let text = with(&text, "       6    !Number", "       7    !Number");
    let annealing = "! Limits\n   7   0.0   1.0   0.0   1   Y_O\n6.0 0.9 -0.0003 60 0 0 12345\n40 1 10 1 0\n0 0\n!  2Th1";
    let text = with(&text, "!  2Th1", annealing);
    let output = "   0   0   1   0   1   0   4   0";
    let own = with(&text, output, "  -1   0   1   0   1   0   4   0");
    let named = with(&text, output, "  -2   0   1   0   1   0   4   0");
    let line = named.find("!NCY").unwrap();
    let named = format!("{}Profile\n{}", &named[..line], &named[line..]);
    written(
        "twins.int",
        "Made up\n(3i4,2f8.1,i4)\n 1.5000 0 1\n   \
                          1   0   0    90.0     3.0   1\n   \
                          0   0   2   120.0     4.0   1\n",
    );
    for (name, text, points) in [
        ("own.pcr", own, "own.spr"),
        ("named.pcr", named, "PROFILE.SPR"),
    ] {
        let path = written(name, &text);
        written(points, points);
        let beside = Beside {
            data: &[path.with_file_name("twins.int")],
            ..Beside::default()
        };
        let done = convert(&path, name, beside, &Options::default()).unwrap();
        let found = (done.files.iter()).find(|(name, _)| name == "points.spr");
        assert_eq!(found.map(|(_, text)| &text[..]), Some(points));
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

#[test]
fn a_list_of_intensities_goes_by_the_name_the_file_gives() {
    const PHASES: &str = include_str!("../../braggfit-pcr/tests/data/two-phases.pcr");
    let header = "   2   0   0 0.0 0.0 1.0   0   0   0";
    let text = with(PHASES, header, "   2   0   0 0.0 0.0 1.0   3   2   0");
    let text = with(
        &text,
        "Hexagonal\n",
        "Hexagonal\nCOMMANDS\nfile_hkl 1 named.hkl\nEND_COMMANDS\n",
    );
    let list = |value: f64| format!("one\ntwo\n 1 0 0 6 {value:?}\n");
    let path = written("listed.pcr", &text);
    let _ = std::fs::remove_file(path.with_file_name("named.hkl"));
    written("listed2.hkl", &list(1.0));
    let of = || convert(&path, "listed.pcr", Beside::default(), &Options::default());
    assert!(of().is_err());
    written("named.hkl", &list(2.0));
    let files = of().unwrap().files;
    let own = files.iter().find(|(name, _)| name == "Hexagonal.int");
    assert_eq!(own.unwrap().1, list(2.0));
}
