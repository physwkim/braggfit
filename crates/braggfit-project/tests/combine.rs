#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::PathBuf;

use braggfit_io::{Loaded, Pattern};
use braggfit_project::combine::{Combination, Combined, How, Scaling};

#[path = "../../braggfit-io/tests/support/nxazint.rs"]
mod nxazint;

fn file(name: &str, text: &str) -> PathBuf {
    let folder = scratch::folder().join("combine");
    std::fs::create_dir_all(&folder).unwrap();
    let path = folder.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

fn run(files: &[PathBuf], how: How, factors: &[f64]) -> Result<Combined, String> {
    scaled(files, how, Scaling::Factors(factors.to_vec()))
}

fn scaled(files: &[PathBuf], how: How, scaling: Scaling) -> Result<Combined, String> {
    let combination = Combination {
        files: files.to_vec(),
        frames: None,
        how,
        scaling,
    };
    combination.run()
}

#[test]
fn patterns_are_scaled_to_the_same_monitor_count() {
    let a = file("monitor-a.xye", "10 100 10\n11 200 20\n");
    let b = file("monitor-b.xye", "10 300 30\n11 600 60\n");
    let both = [a, b];
    let of = |counts: &[f64], to| {
        let counts = counts.to_vec();
        scaled(&both, How::Difference, Scaling::Monitors { counts, to })
    };
    let less = of(&[1000.0, 3000.0], None).unwrap();
    assert_eq!(less.pattern.intensity, [0.0, 0.0]);
    let sigma = less.pattern.sigma.unwrap();
    assert!((sigma[0] - 20.0 * 2f64.sqrt()).abs() < 1e-9, "{sigma:?}");
    let named = "monitor-a.xye less monitor-b.xye, scaled to a monitor count of ";
    assert_eq!(less.title, format!("{named}2000"));
    let less = of(&[1000.0, 1000.0], Some(500.0)).unwrap();
    assert_eq!(less.pattern.intensity, [-100.0, -200.0]);
    assert_eq!(less.title, format!("{named}500"));
    for (counts, to, reason) in [
        (&[1000.0][..], None, "1 monitor counts for 2 patterns"),
        (&[1000.0, 0.0], None, "above 0"),
        (&[1000.0, 900.0], Some(-1.0), "above 0"),
    ] {
        let told = of(counts, to).unwrap_err();
        assert!(told.contains(reason), "{told}");
    }
}

#[test]
fn intensities_add_and_their_errors_in_squares() {
    let a = file("add-a.xye", "10 100 3\n11 200 6\n12 300 9\n");
    let b = file("add-b.xye", "10 40 4\n11 50 8\n12 60 12\n");
    let both = [a, b];
    let sum = run(&both, How::Sum, &[]).unwrap();
    assert_eq!(sum.pattern.intensity, [140.0, 250.0, 360.0]);
    assert_eq!(sum.pattern.sigma, Some(vec![5.0, 10.0, 15.0]));
    assert!(sum.notes.is_empty(), "{:?}", sum.notes);
    let mean = run(&both, How::Mean, &[]).unwrap().pattern;
    assert_eq!(mean.intensity, [70.0, 125.0, 180.0]);
    assert_eq!(mean.sigma, Some(vec![2.5, 5.0, 7.5]));
    let less = run(&both, How::Difference, &[1.0, 0.5]).unwrap();
    assert_eq!(less.pattern.intensity, [80.0, 175.0, 270.0]);
    assert_eq!(less.pattern.sigma.unwrap()[1], 6f64.hypot(4.0));
    assert_eq!(less.title, "add-a.xye less add-b.xye × 0.5");
}

#[test]
fn a_file_of_it_reads_as_data_again() {
    let a = file("again-a.xy", "10 100\n11 0\n12 81\n13 4\n");
    let b = file("again-b.xy", "10 44\n11 0\n12 19\n13 5\n");
    let sum = run(&[a, b], How::Sum, &[]).unwrap();
    assert!(sum.notes[0].contains("taken as counts"), "{:?}", sum.notes);
    assert_eq!(sum.pattern.sigma.as_ref().unwrap()[0], 12.0);
    let text = sum.text();
    assert!(text.starts_with("# sum of again-a.xy, again-b.xy\n# 2 of the patterns"));
    assert_eq!(Pattern::parse(&text).unwrap(), sum.pattern);
}

#[test]
fn other_points_are_brought_to_the_first_and_gaps_are_left_out() {
    let a = file(
        "gap-a.xye",
        "1 10 1\n2 10 1\n3 10 1\n4 10 1\n5 10 1\n6 10 1\n7 10 1\n8 10 1\n",
    );
    let b = file(
        "gap-b.xye",
        "1.5 0 2\n2.5 10 2\n3.5 20 2\n7.5 60 2\n8.5 70 2\n",
    );
    let sum = run(&[a, b], How::Sum, &[]).unwrap();
    assert_eq!(sum.pattern.two_theta, [2.0, 3.0, 8.0]);
    assert_eq!(sum.pattern.intensity, [15.0, 25.0, 75.0]);
    // Half of each neighbour: σ² = 1 + 2·(2/2)².
    let sigma = sum.pattern.sigma.unwrap();
    assert!(
        sigma.iter().all(|own| (own - 3f64.sqrt()).abs() < 1e-12),
        "{sigma:?}"
    );
    assert!(
        sum.notes
            .iter()
            .any(|note| note.contains("no longer independent"))
    );
    assert!(
        sum.notes.iter().any(|note| note.starts_with("4 points")),
        "{:?}",
        sum.notes
    );
}

#[test]
fn what_cannot_be_combined_is_refused() {
    let a = file("no-a.xy", "1 1\n2 1\n3 1\n");
    let b = file("no-b.xy", "7 1\n8 1\n9 1\n");
    let three = [a.clone(), a.clone(), a.clone()];
    let reason = |files: &[PathBuf], how, factors: &[f64]| run(files, how, factors).unwrap_err();
    assert!(reason(&three, How::Difference, &[]).contains("of two patterns, not of 3"));
    assert!(reason(&three, How::Sum, &[1.0]).contains("1 factors for 3"));
    assert!(reason(&[a, b], How::Sum, &[]).contains("no range in common"));
}

/// Two patterns at 300 and 302 K, with a bin that the first has no value in.
fn azint(name: &str, wavelengths: [f64; 2]) -> [PathBuf; 2] {
    let axis: Vec<f64> = (0..8).map(|bin| 10.0 + 0.01 * f64::from(bin)).collect();
    [0, 1].map(|index| {
        let mut frame: Vec<f64> = (1..9).map(|own| f64::from(own) * 10.0).collect();
        if index == 0 {
            frame[3] = f64::NAN;
        }
        let own = nxazint::Azint {
            wavelength: Some(wavelengths[index]),
            errors: Some(vec![vec![3.0 + index as f64; 8]]),
            temperature: Some(vec![300.0 + 2.0 * index as f64]),
            ..nxazint::Azint::new(axis.clone(), vec![frame])
        };
        let path = file(&format!("{name}-{index}.h5"), "");
        own.write(&path);
        path
    })
}

#[test]
fn an_hdf5_file_keeps_what_the_files_say() {
    let both = azint("keeps", [0.7, 0.7]);
    let to = both[0].with_file_name("keeps.h5");
    let temperature = |loaded: &Loaded| {
        let values = &loaded.azint.as_ref().unwrap().values;
        let found = values.iter().find(|own| own.0.name == "sample/temperature");
        let (quantity, value) = found.unwrap();
        assert_eq!(quantity.unit.as_deref(), Some("K"));
        *value
    };
    let mean = run(&both, How::Mean, &[]).unwrap();
    assert!(
        (mean.notes.iter()).any(|note| note.contains("sample/temperature (K) from 300 to 302")),
        "{:?}",
        mean.notes
    );
    mean.write(&to).unwrap();
    let read = Loaded::read(&to, None).unwrap();
    assert_eq!(read.pattern, mean.pattern);
    assert_eq!(read.pattern.two_theta.len(), 7);
    let own = read.azint.as_ref().unwrap();
    assert_eq!(own.wavelength, Some(0.7));
    assert!((own.bin_width.unwrap() - 0.01).abs() < 1e-9);
    assert!(own.normalized);
    assert_eq!(own.probe.as_deref(), Some("x-ray"));
    assert_eq!(own.polarization_applied, Some(true));
    assert_eq!(own.solid_angle_applied, Some(true));
    assert_eq!(temperature(&read), 301.0);

    let less = run(&both, How::Difference, &[]).unwrap();
    less.write(&to).unwrap();
    assert_eq!(temperature(&Loaded::read(&to, None).unwrap()), 300.0);

    let again = run(&[to.clone(), both[1].clone()], How::Sum, &[]).unwrap();
    let text = to.with_extension("xye");
    again.write(&text).unwrap();
    assert_eq!(std::fs::read_to_string(&text).unwrap(), again.text());
}

#[test]
fn an_hdf5_file_says_nothing_that_the_files_do_not_agree_on() {
    let both = azint("differ", [0.7, 0.8]);
    let to = both[0].with_file_name("differ.nxs");
    let sum = run(&both, How::Sum, &[]).unwrap();
    assert!(
        sum.notes[0].contains("from 0.7 to 0.8 Å"),
        "{:?}",
        sum.notes
    );
    sum.write(&to).unwrap();
    let read = Loaded::read(&to, None).unwrap();
    assert_eq!(read.azint.unwrap().wavelength, None);

    let text = [
        file("none-a.xy", "1 1\n2 1\n"),
        file("none-b.xy", "1 1\n2 1\n"),
    ];
    let sum = run(&text, How::Sum, &[]).unwrap();
    let to = text[0].with_file_name("none.h5");
    let told = sum.write(&to).unwrap_err();
    assert!(told.contains(".xye"), "{told}");
    assert!(!to.exists());
}
