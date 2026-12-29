//! The phases as the present values place them.

use braggfit_engine::{Phase, phases_at};

use crate::{Snapshot, guarded};

/// The phases of every pattern as the parameters of a snapshot place them. After a value was set
/// its phases still hold the structure from before.
pub fn structures(snapshot: &Snapshot) -> Result<Vec<(String, Vec<Phase>)>, String> {
    let phases = guarded(|| {
        phases_at(&*snapshot.experiment, &snapshot.params).map_err(|error| error.to_string())
    })?;
    let names = snapshot.experiment.patterns.iter();
    Ok(names.map(|own| own.name.clone()).zip(phases).collect())
}
