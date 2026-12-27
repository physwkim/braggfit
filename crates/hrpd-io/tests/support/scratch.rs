use std::path::{Path, PathBuf};

thread_local! {
    static FOLDER: PathBuf = {
        // The harness gives the thread of a test its name; in any other thread there is none.
        let thread = std::thread::current();
        let test = thread.name().expect("called in the thread of a test");
        let folder = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join(env!("CARGO_PKG_NAME"))
            .join(env!("CARGO_CRATE_NAME"))
            .join(test.replace("::", "."));
        if folder.exists() {
            std::fs::remove_dir_all(&folder).unwrap();
        }
        std::fs::create_dir_all(&folder).unwrap();
        folder
    };
}

/// The folder of the test that calls: no other test of the workspace has it, and it is empty at
/// the first call.
pub fn folder() -> PathBuf {
    FOLDER.with(PathBuf::clone)
}
