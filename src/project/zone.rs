//! The Brillouin zone of a phase and where its propagation vectors lie in it.

use crate::index::wave;
pub use crate::index::wave::{Face, Mark, Shape, Special};
use serde::Serialize;

use crate::project::waves::basic;
use crate::project::{Snapshot, structures};

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Zone {
    pub phase: String,
    pub shape: Shape,
    /// The propagation vectors of the phase first, then those asked about.
    pub marks: Vec<Mark>,
}

impl Zone {
    /// The phase does not have to be named if there is only one.
    pub fn of(
        snapshot: &Snapshot,
        phase: Option<&str>,
        vectors: &[[f64; 3]],
    ) -> Result<Self, String> {
        if vectors.iter().flatten().any(|x| !x.is_finite()) {
            return Err("a vector is three numbers in a*, b* and c*".into());
        }
        let mut phases = structures(snapshot)?.into_iter().flat_map(|own| own.1);
        let own = match phase {
            Some(name) => (phases.find(|own| own.name == name))
                .ok_or_else(|| format!("there is no phase {name}"))?,
            None => {
                let first = phases.next().ok_or("a zone needs a phase with its cell")?;
                if phases.any(|other| other.name != first.name) {
                    return Err("say of which phase the zone is".into());
                }
                first
            }
        };
        let magnetic = own.magnetic.iter().flat_map(|own| own.waves.clone());
        let mut all: Vec<[f64; 3]> = Vec::new();
        for k in (magnetic.chain(own.modulated.iter().flat_map(|own| own.waves())))
            .chain(vectors.iter().copied())
        {
            let same = |other: &[f64; 3]| (0..3).all(|i| (other[i] - k[i]).abs() < 1.0e-6);
            if !all.iter().any(same) {
                all.push(k);
            }
        }
        let (shape, marks) =
            wave::shape(&basic(&own), &all).map_err(|error| format!("{}: {error}", own.name))?;
        Ok(Self {
            phase: own.name.clone(),
            shape,
            marks,
        })
    }

    /// What is at the ends of a line: the letters of points, or the face where it leaves the zone.
    #[must_use]
    pub fn ends(&self, line: &Special) -> Vec<String> {
        let named = |at: &[f64; 3]| {
            let same = |own: &[f64; 3]| (0..3).all(|i| (own[i] - at[i]).abs() < 1.0e-4);
            let point = (self.shape.points.iter()).find(|own| own.at.iter().any(same));
            point.map_or("a face".into(), |own| {
                own.letter.clone().unwrap_or_else(|| own.form.clone())
            })
        };
        line.at.iter().map(named).collect()
    }
}
