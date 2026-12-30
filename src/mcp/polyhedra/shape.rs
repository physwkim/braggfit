//! Input of SHAPE 2.1, by its manual (Llunell, Casanova, Cirera, Alemany & Alvarez, 2013).

use std::fmt::Write as _;

use crate::engine::{Coordination, Image};
use crate::project::Project;

use super::polyhedra;
use crate::mcp::cif::element;
use crate::mcp::drawing::Drawing;
use crate::mcp::structure::{axes, place};
use crate::mcp::view::{phase_of, shown};

/// How many reference polyhedra the program has for a number of corners.
const REFERENCES: [(usize, usize); 15] = [
    (2, 3),
    (3, 4),
    (4, 4),
    (5, 5),
    (6, 5),
    (7, 7),
    (8, 13),
    (9, 13),
    (10, 13),
    (11, 7),
    (12, 13),
    (20, 1),
    (24, 2),
    (48, 1),
    (60, 1),
];
/// Most of them in one run.
const MOST: usize = 12;
/// Above this the program compares the corners only in the order given.
const ORDERED: usize = 12;

fn cut(text: &str, most: usize) -> String {
    text.chars()
        .filter(|own| !own.is_whitespace())
        .take(most)
        .collect()
}

/// The polyhedra of `asked`, which must all have the same number of corners.
pub fn shape(
    project: &Project,
    revision: Option<u64>,
    phase: Option<&str>,
    asked: Coordination,
) -> Result<Drawing, String> {
    let snapshot = shown(project, revision)?;
    let phase = phase_of(&snapshot, phase)?;
    let made = polyhedra(
        project,
        Some(snapshot.revision),
        Some(&phase.name),
        asked,
        None,
    )?;
    let atoms = &made.found.atoms;
    let mut counts: Vec<usize> = atoms.iter().map(|own| own.corners.len()).collect();
    counts.sort_unstable();
    counts.dedup();
    if counts.is_empty() {
        return Err("no such neighbours up to this reach, so no polyhedra for SHAPE".into());
    }
    let [count] = counts[..] else {
        let all: Vec<String> = counts.iter().map(ToString::to_string).collect();
        return Err(format!(
            "a file for SHAPE holds polyhedra of one number of corners, and these have {}: name \
             the centre and the corners, or change the reach",
            all.join(", ")
        ));
    };
    let Some((_, references)) = REFERENCES.iter().find(|own| own.0 == count) else {
        return Err(format!("SHAPE has no polyhedron with {count} corners"));
    };

    let axes = axes(phase.cell());
    let sites = phase.sites();
    let site = |label: &str| {
        let own = sites.iter().find(|own| own.label == label);
        own.ok_or_else(|| format!("no atom {label} in {}", phase.name))
    };
    let title: String = made.found.phase.chars().filter(char::is_ascii).collect();
    let mut text = format!("$ {}\n", title.chars().take(78).collect::<String>().trim());
    if count > ORDERED {
        text += "%fixperm\n";
    }
    text += "! corners, position of the centre in the lists\n";
    let _ = writeln!(text, "{count} 1");
    text += "! reference polyhedra\n";
    let codes: Vec<String> = (1..=MOST.min(*references))
        .map(|own| own.to_string())
        .collect();
    let _ = writeln!(text, "{}", codes.join(" "));
    for own in atoms {
        let centre = site(&own.atom)?;
        let _ = writeln!(text, "{}", cut(&own.atom, 15));
        let mut line = |kind: &str, xyz: [f64; 3]| {
            let [x, y, z] = place(&axes, xyz).map(|own| (own * 1.0e5).round() / 1.0e5 + 0.0);
            let _ = writeln!(
                text,
                "{:<4} {x:10.5} {y:10.5} {z:10.5}",
                cut(&element(kind), 4)
            );
        };
        line(&centre.element, [0.0; 3]);
        for corner in &own.corners {
            let Image {
                label,
                rotation,
                translation,
            } = &corner.to;
            let from = site(label)?;
            let xyz = std::array::from_fn(|i| {
                let turned: f64 = (0..3)
                    .map(|j| f64::from(rotation[i][j]) * from.xyz[j])
                    .sum();
                turned + translation[i] - centre.xyz[i]
            });
            line(&from.element, xyz);
        }
    }
    Ok(Drawing {
        revision: made.revision,
        text,
        about: format!(
            "{} polyhedra of {} with {count} corners for SHAPE",
            atoms.len(),
            made.found.phase
        ),
    })
}
