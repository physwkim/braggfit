//! Coordination polyhedra as text and for a client.

mod shape;

use std::fmt::Write as _;

pub use braggfit_engine::Hull;
use braggfit_engine::{Contacts, Coordination, Polyhedra, Polyhedron, Regularity};
use braggfit_project::{Command, Project, Reply};
use serde_json::{Value, json};
pub use shape::shape;

use crate::view::{phase_of, shown, words};

/// Reads labels or elements with commas between them.
pub fn names(text: &str) -> Vec<String> {
    let parts = text.split([',', ';']).map(str::trim);
    parts
        .filter(|part| !part.is_empty())
        .map(Into::into)
        .collect()
}

#[derive(Clone, Debug, PartialEq)]
pub struct Shown {
    pub revision: u64,
    pub found: Polyhedra,
    /// How the lengths of each pair of elements are spread, if a step was asked for.
    pub spread: Vec<Vec<(f64, usize)>>,
}

/// Of `phase`, which may be left out when there is only one.
pub fn polyhedra(
    project: &Project,
    revision: Option<u64>,
    phase: Option<&str>,
    asked: Coordination,
    step: Option<f64>,
) -> Result<Shown, String> {
    let snapshot = shown(project, revision)?;
    let request = Command::Polyhedra {
        revision: Some(snapshot.revision),
        phase: phase_of(&snapshot, phase)?.name,
        asked: Box::new(asked),
    };
    let Reply::Polyhedra { snapshot, found } = project.execute(request).map_err(words)? else {
        unreachable!("the reply to this request");
    };
    let spread = match step {
        Some(step) => (found.contacts.iter())
            .map(|own| own.distribution(step).map_err(|error| error.to_string()))
            .collect::<Result<_, _>>()?,
        None => Vec::new(),
    };
    Ok(Shown {
        revision: snapshot.revision,
        found,
        spread,
    })
}

fn with_esd(value: f64, esd: Option<f64>, unit: &str) -> String {
    let esd = esd.map_or_else(|| "-".to_owned(), |esd| format!("{esd:.4}"));
    format!("{value:.4} {unit}  esd {esd}")
}

/// [N / Σ d⁻³]^⅓, the distance that weighs as d⁻³ does.
fn effective(own: &Polyhedron) -> f64 {
    let sum: f64 = own.corners.iter().map(|one| one.length.powi(-3)).sum();
    (own.corners.len() as f64 / sum).cbrt()
}

/// What a polyhedron is measured by, a line for each.
pub fn measures(own: &Polyhedron) -> Vec<String> {
    let mut all = vec![
        format!("mean distance {}", with_esd(own.mean, own.esd, "Å")),
        format!("effective distance {:.4} Å", effective(own)),
        format!("distortion {:.3} × 10⁻⁴", own.distortion * 1.0e4),
        format!("off centre {:.4} Å", own.off_centre),
    ];
    let Some(hull) = &own.hull else {
        all.push("no volume: the corners lie in a plane".into());
        return all;
    };
    all.push(format!(
        "volume {}, {} faces",
        with_esd(hull.volume, hull.esd, "Å³"),
        hull.faces
    ));
    if let Some(Regularity {
        elongation,
        angle_variance,
    }) = hull.regularity
    {
        all.push(format!(
            "quadratic elongation {elongation:.4}, angle variance {angle_variance:.3} degrees²"
        ));
    }
    all
}

pub fn contact(own: &Contacts) -> String {
    let Contacts {
        from,
        to,
        count,
        shortest,
        mean,
        longest,
        ..
    } = own;
    format!("{from} – {to}: {count} in the cell, {shortest:.4} to {longest:.4} Å, mean {mean:.4}")
}

/// An interval of a distribution, by where it begins, and the lengths in it.
pub fn interval((from, count): (f64, usize)) -> String {
    format!("from {from:.4} Å: {count}")
}

impl Shown {
    /// The pairs of elements, each with its distribution, empty if none was asked for.
    pub fn contacts(&self) -> impl Iterator<Item = (&Contacts, &[(f64, usize)])> {
        let spread = self.spread.iter().map(Vec::as_slice);
        let spread = spread.chain(std::iter::repeat(&[][..]));
        self.found.contacts.iter().zip(spread)
    }

    pub fn text(&self) -> String {
        let mut text = format!("# coordination polyhedra of {}\n", self.found.phase);
        for own in &self.found.atoms {
            let _ = writeln!(text, "{} with {} corners", own.atom, own.corners.len());
            for line in measures(own) {
                let _ = writeln!(text, "  {line}");
            }
            for corner in &own.corners {
                let _ = writeln!(text, "    {:.4} Å  {}", corner.length, corner.to);
            }
        }
        for (own, spread) in self.contacts() {
            let _ = writeln!(text, "{}", contact(own));
            for one in spread {
                let _ = writeln!(text, "  {}", interval(*one));
            }
        }
        text
    }

    pub fn shown(&self) -> Value {
        let atoms = self.found.atoms.iter().map(|own| {
            let corners = own
                .corners
                .iter()
                .map(|corner| json!({ "to": corner.to.to_string(), "length": corner.length }));
            json!({
                "atom": own.atom,
                "corners": corners.collect::<Vec<_>>(),
                "mean_distance": own.mean,
                "mean_distance_esd": own.esd,
                "effective_distance": effective(own),
                "distortion": own.distortion,
                "off_centre": own.off_centre,
                "hull": own.hull,
            })
        });
        let contacts = self.contacts().map(|(own, spread)| {
            let mut one = json!({
                "from": own.from,
                "to": own.to,
                "count": own.count,
                "shortest": own.shortest,
                "mean": own.mean,
                "longest": own.longest,
            });
            if !spread.is_empty() {
                let spread = spread.iter().map(|(from, count)| json!([from, count]));
                one["distribution"] = spread.collect();
            }
            one
        });
        json!({
            "revision": self.revision,
            "phase": self.found.phase,
            "atoms": atoms.collect::<Vec<_>>(),
            "contacts": contacts.collect::<Vec<_>>(),
        })
    }
}
