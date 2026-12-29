use braggfit_project::create::New;
use braggfit_project::guarded;

use crate::{Opened, Reader, Source};

/// A new refinement that is not in any file yet.
#[derive(Debug)]
pub struct Created {
    pub opened: Opened,
    /// What is done without, as nobody gave it.
    pub notes: Vec<String>,
}

pub fn create(new: &New, reader: &Reader) -> Result<Created, String> {
    let opened = guarded(|| reader(Source::Input(new.input()?)))?;
    opened.project.without_file();
    Ok(Created {
        opened,
        notes: new.notes(),
    })
}
