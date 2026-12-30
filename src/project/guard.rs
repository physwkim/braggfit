use std::panic::{AssertUnwindSafe, catch_unwind};

/// A panic in the work on a project, with what it said.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error("the calculation panicked: {0}")]
pub struct Panicked(String);

impl From<Panicked> for String {
    fn from(panicked: Panicked) -> Self {
        panicked.to_string()
    }
}

/// Every thread that has to outlive a defect in a calculation does its work in here: a panic
/// becomes the error of that work alone. `work` must leave nothing half done that is used
/// afterwards; a [`Project`](crate::project::Project) commits only what is finished.
pub fn guarded<T, E: From<Panicked>>(work: impl FnOnce() -> Result<T, E>) -> Result<T, E> {
    catch_unwind(AssertUnwindSafe(work)).unwrap_or_else(|panic| {
        let text = (panic.downcast_ref::<String>().map(String::as_str))
            .or_else(|| panic.downcast_ref::<&str>().copied());
        Err(Panicked(text.unwrap_or("no message").to_owned()).into())
    })
}
