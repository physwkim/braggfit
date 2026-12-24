use std::path::PathBuf;

use hrpd_io::Pattern;
use hrpd_project::combine::{Combination, Combined, How};

fn file(name: &str, text: &str) -> PathBuf {
    let folder = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("combine");
    std::fs::create_dir_all(&folder).unwrap();
    let path = folder.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

fn run(files: &[PathBuf], how: How, factors: &[f64]) -> Result<Combined, String> {
    let combination = Combination {
        files: files.to_vec(),
        frames: None,
        how,
        factors: factors.to_vec(),
    };
    combination.run()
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
