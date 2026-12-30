//! No two tests write to the same path.

use std::path::Path;

use crate::scratch;

#[test]
fn every_test_has_a_folder_of_its_own() {
    let own = scratch::folder();
    assert!(own.ends_with("braggfit/io/folders.every_test_has_a_folder_of_its_own"));
    std::fs::write(own.join("a"), "").unwrap();
    assert_eq!(scratch::folder(), own);
    assert!(own.join("a").exists());
    let name = "another".to_owned();
    let other = std::thread::Builder::new().name(name);
    let other = other.spawn(scratch::folder).unwrap().join().unwrap();
    assert!(other.ends_with("braggfit/io/another"));
}

/// The folder that cargo gives is one for all test programs.
#[test]
fn only_scratch_takes_the_folder_of_cargo() {
    let package = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut open = vec![package.join("src"), package.join("tests")];
    let mut takes = Vec::new();
    while let Some(folder) = open.pop() {
        for entry in std::fs::read_dir(folder).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                open.push(path);
            } else if path.extension().is_some_and(|ending| ending == "rs")
                && std::fs::read_to_string(&path)
                    .unwrap()
                    .contains(concat!("CARGO_TARGET", "_TMPDIR"))
            {
                takes.push(path);
            }
        }
    }
    assert!(
        matches!(&takes[..], [one] if one.ends_with("tests/support/scratch.rs")),
        "take the folder from scratch::folder instead: {takes:#?}"
    );
}
