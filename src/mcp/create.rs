use crate::project::create::New;
use crate::project::guarded;

use crate::mcp::{Opened, Reader, Source};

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
