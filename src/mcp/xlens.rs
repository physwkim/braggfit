//! Input of XLENS, direct methods for powders, by its manual (Rius & FullProf Suite Team, 2010):
//! the crystal as .cdr and the intensities of a pattern as .pow of the same name.

use std::fmt::Write as _;

use crate::engine::{Phase, Radiation, ScatteringLength};
use crate::pcr::atomic_number;
use crate::project::axis::Axis;
use crate::project::reflections::{Listed, Reflections};
use crate::project::{Snapshot, read_cif};
use crate::search::Overlap;

use crate::mcp::cif::{element, operation_text, orbits};
use crate::mcp::magnetic;
use crate::mcp::shelxs::{self, by_formula, phase_name, tabulated};

/// The numbers 1 to 7 of `LATTICE`.
const LATTICES: [char; 7] = ['P', 'A', 'B', 'C', 'F', 'I', 'R'];

const TYPES: usize = 7;

fn wavelength(snapshot: &Snapshot, found: &Reflections) -> Result<f64, String> {
    let refused = |what| Err(format!("{} is {what}", found.pattern));
    if found.merged.is_some() {
        return refused("a list of intensities: the files for XLENS are those of a powder pattern");
    }
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|member| member.name == found.pattern);
    let line = member.and_then(|member| member.setup.lines.first());
    match line {
        Some(line) if found.axis == Axis::Angle => Ok(line.wavelength),
        _ => refused("not measured by angle at one wavelength, which XLENS needs"),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Pow {
    /// Of the manual: `h k l FOBS MULT NVEI NGRUP THETA2 DC WT`, FOBS the root of the group's sum,
    /// NGRUP 1 where a group begins and 0 within it.
    #[default]
    Manual,
    /// Of the files that FullProf writes with Jvi = 12: FOBS the sum itself, NGRUP the number of
    /// the group, no WT.
    FullProf,
}

pub fn pow(snapshot: &Snapshot, found: &Reflections, layout: Pow) -> Result<String, String> {
    phase_name(found)?;
    let wavelength = wavelength(snapshot, found)?;
    let mut list: Vec<(&Listed, f64, f64)> = (found.list.iter())
        .filter(|own| shelxs::is_taken(own))
        .filter_map(|own| Some((own, own.squared_observed?, own.width?)))
        .collect();
    list.sort_by(|a, b| a.0.position.total_cmp(&b.0.position));
    let within = Overlap::default().within;
    let groups: Vec<_> = list
        .chunk_by(|a, b| b.0.position - a.0.position <= within * 0.5 * (a.2 + b.2))
        .map(|group| {
            let total: f64 = (group.iter())
                .map(|(own, squared, _)| own.multiplicity as f64 * squared)
                .sum();
            let total = total.max(0.0);
            match layout {
                Pow::Manual => (group, total.sqrt()),
                Pow::FullProf => (group, total),
            }
        })
        .collect();
    let largest = groups.iter().map(|own| own.1).fold(0.0, f64::max);
    if largest <= 0.0 {
        return Err(format!(
            "{} has no nuclear reflection with an observed |F|²",
            found.pattern
        ));
    }
    let mut text = String::new();
    for (number, (group, strength)) in groups.into_iter().enumerate() {
        for (i, (own, _, width)) in group.iter().enumerate() {
            let [h, k, l] = own.hkl.map(|h| h as i32);
            if own.hkl.iter().any(|h| !(-999.0..=9999.0).contains(h)) {
                return Err(format!("{:?} does not go into four columns", own.hkl));
            }
            let mark = match layout {
                Pow::Manual => usize::from(i == 0),
                Pow::FullProf => number + 1,
            };
            let _ = write!(
                text,
                "{h:4}{k:4}{l:4}{:16.4}{:3}{:3}{mark:5}{:8.3}{:11.5}",
                strength * 9999.0 / largest,
                own.multiplicity,
                group.len(),
                2.0 * (0.5 * wavelength / own.d).min(1.0).asin().to_degrees(),
                own.d,
            );
            if layout == Pow::Manual {
                let _ = write!(text, "{width:9.5}");
            }
            text.push('\n');
        }
    }
    Ok(text)
}

/// `Z N` for each kind of atom, the strongest scatterer first.
fn contents(phase: &Phase, radiation: Radiation) -> Result<String, String> {
    let neutrons = !matches!(radiation, Radiation::XRay { .. } | Radiation::Electron);
    let read = read_cif(phase)?;
    let mut all: Vec<(String, Option<u32>, Option<ScatteringLength>, f64)> = Vec::new();
    for (site, made) in phase.sites().iter().zip(orbits(phase)?) {
        let own = read.sites.iter().find(|own| own.site_id == site.label);
        all.push((
            element(&site.element),
            own.and_then(|own| own.isotope),
            phase.lengths.get(&site.label).copied(),
            site.occupancy * made as f64,
        ));
    }
    if all.is_empty() {
        let formula = by_formula(phase)?;
        all.extend(formula.into_iter().map(|own| (own.0, None, None, own.1)));
    }
    let mut kinds: Vec<(i64, f64, f64)> = Vec::new();
    for (name, isotope, length, count) in all {
        let heavy_hydrogen = name == "D" || (name == "H" && isotope == Some(2));
        let number = atomic_number(&name);
        let number = number.ok_or_else(|| format!("{name} has no atomic number"))? as i64;
        let (code, power) = if neutrons {
            let length = match length {
                Some(length) => length,
                None => tabulated(&phase.name, &name, isotope, &name)?,
            };
            let special = heavy_hydrogen || (name == "B" && isotope == Some(11));
            let code = if special { -number } else { number };
            (code, length.real.hypot(length.imaginary))
        } else {
            (number, number as f64)
        };
        match kinds.iter_mut().find(|own| own.0 == code) {
            Some(own) => own.2 += count,
            None => kinds.push((code, power, count)),
        }
    }
    if kinds.len() > TYPES {
        return Err(format!(
            "{} has {} kinds of atoms, and XLENS takes {TYPES}",
            phase.name,
            kinds.len()
        ));
    }
    kinds.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut text = String::from("CONTENT\n");
    for (code, _, count) in kinds {
        let _ = writeln!(text, "{code:3} {:5}", count.round().max(1.0));
    }
    Ok(text)
}

fn symmetry(phase: &Phase) -> Result<String, String> {
    let own = shelxs::generating(phase, "XLENS")?;
    let place = LATTICES.iter().position(|letter| *letter == own.lattice);
    let place = place.map_or(1, |place| place as i64 + 1);
    let mut text = format!(
        "LATTICE\n{}\nSYMMETRY\n",
        if own.centred { -place } else { place }
    );
    for operation in own.operations {
        let _ = writeln!(text, "{}", operation_text(operation).to_uppercase());
    }
    Ok(text)
}

/// For the .pow file of the same name.
pub fn cdr(snapshot: &Snapshot, found: &Reflections) -> Result<String, String> {
    wavelength(snapshot, found)?;
    let name = phase_name(found)?;
    let phase = magnetic::phase(snapshot, Some(name))?;
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|member| member.name == found.pattern);
    let member = member.ok_or_else(|| format!("no pattern {}", found.pattern))?;
    let radiation = member.setup.radiation;
    let mut text: String = format!("{name} in {}", found.pattern)
        .chars()
        .filter(|c| c.is_ascii() && !c.is_ascii_control())
        .take(80)
        .collect();
    let [a, b, c, alpha, beta, gamma] = phase.cell();
    let _ = writeln!(
        text,
        "\nCELL\n{a:.5} {b:.5} {c:.5} {alpha:.4} {beta:.4} {gamma:.4}"
    );
    text.push_str(&symmetry(&phase)?);
    text.push_str(&contents(&phase, radiation)?);
    let form = match radiation {
        Radiation::XRay { .. } => 0,
        Radiation::Electron => 2,
        _ => 1,
    };
    // "To be sure that all NSET trials are computed in the first run, RVMIN must be set very low"
    let _ = writeln!(text, "&CONTROL IPOW=1, IFFORM={form}, RVMIN=1./");
    Ok(text)
}

#[cfg(test)]
mod tests {
    use super::*;

    const X_RAYS: Radiation = Radiation::XRay { polarization: 0.5 };

    fn phase(group: &str, items: &str) -> Phase {
        let cif = format!(
            "data_g\n_cell_length_a 6\n_cell_length_b 7\n_cell_length_c 8\n_cell_angle_alpha 90\n\
             _cell_angle_beta 90\n_cell_angle_gamma 90\n_space_group_name_H-M_alt '{group}'\n{items}"
        );
        Phase::from_cif_text("g", cif.into()).unwrap()
    }

    #[test]
    fn the_lattice_and_one_operation_of_each_kind() {
        for (group, expected) in [
            (
                "P 21 21 21",
                "1|SYMMETRY|X,Y,Z|-X+1/2,-Y,Z+1/2|-X,Y+1/2,-Z+1/2|X+1/2,-Y+1/2,-Z",
            ),
            ("A 1 m 1", "2|SYMMETRY|X,Y,Z|X,-Y,Z"),
            ("B 1 1 2", "3|SYMMETRY|X,Y,Z|-X,-Y,Z"),
            ("C 1 2 1", "4|SYMMETRY|X,Y,Z|-X,Y,-Z"),
            ("P 1 21/c 1", "-1|SYMMETRY|X,Y,Z|-X,Y+1/2,-Z+1/2"),
            ("F m m m", "-5|SYMMETRY|X,Y,Z|-X,-Y,Z|-X,Y,-Z|-X,Y,Z"),
            ("I 1 2 1", "6|SYMMETRY|X,Y,Z|-X,Y,-Z"),
        ] {
            let text = symmetry(&phase(group, "")).unwrap();
            let mut told: Vec<&str> = text.trim_end().split('\n').collect();
            let mut own: Vec<&str> = "LATTICE".split('|').chain(expected.split('|')).collect();
            assert_eq!(told[..4], own[..4], "{group}");
            told.sort_unstable();
            own.sort_unstable();
            assert_eq!(told, own, "{group}");
        }
    }

    /// Deuterium scatters neutrons with 6.671 fm, oxygen with 5.803 and hydrogen with −3.739
    /// (Sears, Neutron News 3 (1992) 26).
    #[test]
    fn the_strongest_scatterer_comes_first() {
        let bare = phase(
            "P 1",
            "_chemical_formula_sum 'H2 D5 O4 Pb'\n_cell_formula_units_Z 2\n",
        );
        let text = contents(&bare, X_RAYS).unwrap();
        assert_eq!(text, "CONTENT\n 82     2\n  8     8\n  1    14\n");
        let text = contents(&bare, Radiation::Neutron).unwrap();
        assert_eq!(
            text,
            "CONTENT\n 82     2\n -1    10\n  8     8\n  1     4\n"
        );
        let many = "_chemical_formula_sum 'H C N O F Na Mg Al'\n_cell_formula_units_Z 1\n";
        let error = contents(&phase("P 1", many), X_RAYS).unwrap_err();
        assert!(error.contains("8 kinds"), "{error}");
    }
}
