//! The frames of an area detector on the command line.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::process::Command;

#[path = "../../braggfit-io/tests/support/nxazint.rs"]
mod nxazint;

use nxazint::Azint;

fn braggfit(arguments: &[&str], folder: &Path) -> (i32, String) {
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .current_dir(folder)
        .args(arguments)
        .output()
        .unwrap();
    let text = String::from_utf8(done.stdout).unwrap() + &String::from_utf8_lossy(&done.stderr);
    (done.status.code().unwrap(), text)
}

fn folder(name: &str) -> PathBuf {
    let folder = scratch::folder().join(name);
    std::fs::create_dir_all(&folder).unwrap();
    folder
}

/// Three frames of the example, whose file knows the wavelength of the example.
fn frames(folder: &Path) {
    let example = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.xye");
    let data = braggfit_io::Pattern::read(&example).unwrap();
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
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    let text = text
        .replace("file = \"tiny.xye\"", data)
        .replace("wavelength = 1.2", instrument)
        .replace(
            "../../../braggfit-engine/tests/data/general.cif",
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
    let (code, text) = braggfit(&["params", "frames.toml"], &folder);
    assert!(code != 0 && text.contains("3 frames"), "{text}");

    let calculated = |instrument: &str| {
        input(&folder, chosen, instrument);
        let (code, text) = braggfit(&["calc", "frames.toml", "--out", "out.csv"], &folder);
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
    let (code, text) = braggfit(&["params", "frames.toml"], &folder);
    assert!(code != 0 && text.contains("is of angles"), "{text}");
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
        braggfit(&arguments, &folder)
    };
    let (_, text) = run("2 to 9");
    assert!(text.contains("1 of 2  frames.h5 frame 2: "), "{text}");
    assert!(text.contains("2 of 2  frames.h5 frame 3: "), "{text}");
    assert!(text.contains("2 of 2 frames done, "), "{text}");
    let note = "note: frames.h5 frame 2: the wavelength of the file is 1.2";
    assert_eq!(text.matches(note).count(), 1, "{text}");
    let temperature = "from the file: sample/temperature (K) 280.5";
    assert_eq!(text.matches(temperature).count(), 1, "{text}");
    let kept = "sequence frames.toml frames.h5 --lebail --cycles fit.xy";
    let (_, text) = braggfit(&kept.split(' ').collect::<Vec<_>>(), &folder);
    for name in ["fit-1-0.xy", "fit-2-0.xy", "fit-3-0.xy"] {
        assert!(folder.join(name).exists(), "{name}: {text}");
    }
    let _ = std::fs::remove_file(folder.join("fit-0-0.xy"));
    let staged = std::fs::read_to_string(folder.join("frames.toml")).unwrap()
        + "[[stage]]\nfree = [\"pattern/background/0\"]\n";
    std::fs::write(folder.join("staged.toml"), staged).unwrap();
    let (_, text) = braggfit(
        &kept
            .replace("frames.toml", "staged.toml")
            .split(' ')
            .collect::<Vec<_>>(),
        &folder,
    );
    assert!(folder.join("fit-0-0.xy").exists(), "{text}");
    let (code, text) = run("two");
    assert!(code != 0 && text.contains("--frames"), "{text}");
}

#[test]
fn a_sequence_takes_the_values_that_the_files_do_not_say() {
    let folder = folder("azint-x-values");
    frames(&folder);
    input(&folder, "file = \"frames.h5\"\nframe = 1", "");
    let run = |values: &str| {
        let asked =
            "sequence frames.toml frames.h5 --lebail --table run.csv --x-name field --x-unit T";
        let mut arguments: Vec<&str> = asked.split(' ').collect();
        arguments.extend(["--x-values", values]);
        braggfit(&arguments, &folder)
    };
    for (values, reason) in [
        ("-1.5 0,5 2", "“0,5” has a decimal comma: write 0.5"),
        ("-1.5 0.5", "field has 2 values for 3 patterns"),
    ] {
        let (code, text) = run(values);
        assert!(code == 1 && text.contains(reason), "{code} {text}");
    }
    std::fs::write(folder.join("run.txt"), "frames.h5 T=5K\n").unwrap();
    let listed = "sequence frames.toml --lebail --list run.txt";
    let mut listed: Vec<&str> = listed.split(' ').collect();
    let (code, text) = braggfit(&listed, &folder);
    let reason = "temperature has 1 values for 3 patterns";
    assert!(code == 1 && text.contains(reason), "{code} {text}");
    listed.extend(["--frames", "2"]);
    let (_, text) = braggfit(&listed, &folder);
    assert!(text.contains("1 of 1  frames.h5 frame 2: "), "{text}");
    listed.push("frames.h5");
    let (code, text) = braggfit(&listed, &folder);
    assert!(code == 2 && text.contains("cannot be used with"), "{text}");
    let (_, text) = run("-1.5 0.5 2");
    let table = std::fs::read_to_string(folder.join("run.csv")).expect(&text);
    // Without the commas inside quotes.
    let cells = |line: &str| -> Vec<String> {
        let plain: String = (line.split('"').step_by(2)).collect();
        plain.split(',').map(str::to_owned).collect()
    };
    let mut lines = table.lines().map(cells);
    let at = lines.next().unwrap();
    let at = at.iter().position(|name| name == "field (T)").unwrap();
    let values: Vec<_> = lines.map(|line| line[at].clone()).collect();
    assert_eq!(values, ["-1.5", "0.5", "2"]);
    assert!(text.contains("\nRwp (%): mean "), "{text}");
    assert!(text.contains(" by field (T)\n"), "{text}");
    let against = |quantity: &str| {
        let asked = "sequence frames.toml frames.h5 --lebail --against";
        let mut arguments: Vec<&str> = asked.split(' ').collect();
        arguments.push(quantity);
        braggfit(&arguments, &folder)
    };
    let (_, text) = against("sample/temperature (K)");
    assert!(text.contains(" by sample/temperature (K)\n"), "{text}");
    let (code, text) = against("field (T)");
    assert!(code == 1 && text.contains("no field (T)"), "{text}");
}
