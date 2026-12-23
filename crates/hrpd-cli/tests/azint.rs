//! The frames of an area detector on the command line.

use std::path::{Path, PathBuf};
use std::process::Command;

#[path = "../../hrpd-io/tests/support/nxazint.rs"]
mod nxazint;

use nxazint::Azint;

fn hrpd(arguments: &[&str], folder: &Path) -> (i32, String) {
    let done = Command::new(env!("CARGO_BIN_EXE_hrpd"))
        .current_dir(folder)
        .args(arguments)
        .output()
        .unwrap();
    let text = String::from_utf8(done.stdout).unwrap() + &String::from_utf8_lossy(&done.stderr);
    (done.status.code().unwrap(), text)
}

fn folder(name: &str) -> PathBuf {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::create_dir_all(&folder).unwrap();
    folder
}

/// Three frames of the example, whose file knows the wavelength of the example.
fn frames(folder: &Path) {
    let example = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.xye");
    let data = hrpd_io::Pattern::read(&example).unwrap();
    let times = |factor: f64| data.intensity.iter().map(|y| factor * y).collect();
    let errors = data.sigma.clone().unwrap();
    let file = Azint {
        wavelength: Some(1.2),
        errors: Some(vec![errors; 3]),
        temperature: Some(vec![300.0, 290.0, 280.5]),
        ..Azint::new(data.two_theta.clone(), [1.0, 1.1, 1.2].map(times).to_vec())
    };
    file.write(&folder.join("frames.h5"));
}

fn input(folder: &Path, data: &str, instrument: &str) {
    let example = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let text = std::fs::read_to_string(example).unwrap();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
    let text = text
        .replace("file = \"tiny.xye\"", data)
        .replace("wavelength = 1.2", instrument)
        .replace(
            "../../../hrpd-engine/tests/data/general.cif",
            &cif.display().to_string(),
        );
    std::fs::write(folder.join("frames.toml"), text).unwrap();
}

#[test]
fn an_input_names_a_frame_and_may_leave_the_wavelength_to_the_file() {
    let folder = folder("azint-input");
    frames(&folder);
    let chosen = "file = \"frames.h5\"\nframe = 2";
    input(&folder, "file = \"frames.h5\"", "");
    let (code, text) = hrpd(&["params", "frames.toml"], &folder);
    assert!(code != 0 && text.contains("3 frames"), "{text}");

    let calculated = |instrument: &str| {
        input(&folder, chosen, instrument);
        let (code, text) = hrpd(&["calc", "frames.toml", "--out", "out.csv"], &folder);
        assert_eq!(code, 0, "{text}");
        std::fs::read_to_string(folder.join("out.csv")).unwrap()
    };
    assert_eq!(calculated(""), calculated("wavelength = 1.2"));
    assert_ne!(calculated(""), calculated("wavelength = 1.3"));

    let bank = "time_of_flight = { two_theta = 90, dif_c = 5000, pulse = \"back_to_back\" }\n\
                radiation = \"neutron\"";
    input(&folder, chosen, bank);
    let text = std::fs::read_to_string(folder.join("frames.toml")).unwrap();
    std::fs::write(
        folder.join("frames.toml"),
        text.replace("polarization = 0.5", ""),
    )
    .unwrap();
    let (code, text) = hrpd(&["params", "frames.toml"], &folder);
    assert!(code != 0 && text.contains("pattern over angles"), "{text}");
}

#[test]
fn a_sequence_goes_over_the_frames() {
    let folder = folder("azint-sequence");
    frames(&folder);
    input(
        &folder,
        "file = \"frames.h5\"\nframe = 1",
        "wavelength = 1.3",
    );
    let run = |frames: &str| {
        let arguments = ["sequence", "frames.toml", "frames.h5", "--frames", frames];
        hrpd(&arguments, &folder)
    };
    let (_, text) = run("2 to 9");
    assert!(text.contains("1 of 2  frames.h5 frame 2: "), "{text}");
    assert!(text.contains("2 of 2  frames.h5 frame 3: "), "{text}");
    assert!(text.contains("2 of 2 frames done, "), "{text}");
    let note = "note: frames.h5 frame 2: the wavelength of the file is 1.2";
    assert_eq!(text.matches(note).count(), 1, "{text}");
    let temperature = "from the file: sample/temperature (K) 280.5";
    assert_eq!(text.matches(temperature).count(), 1, "{text}");
    let (code, text) = run("two");
    assert!(code != 0 && text.contains("--frames"), "{text}");
}
