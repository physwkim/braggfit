//! Structure files of `PowderCell` (.cel), by the page of its authors on structure data.

use std::fmt::Write;

use hrpd_engine::Phase;
use phasesmith_io::{SpaceGroupInfo, space_group_by_number, space_group_by_symbol};

use crate::convert::{plain_name, species};
use crate::elements::element;
use crate::shelx::{Refusal, Structure, at_lines, cif_head};
use crate::text::{Issue, Number};

struct Atom {
    label: String,
    kind: String,
    xyz: [f64; 3],
    occupancy: f64,
    biso: Option<f64>,
}

fn number(word: &str) -> Option<f64> {
    Number::parse(word).map(Number::get)
}

/// `RGNR number [setting]`
fn group(
    line: usize,
    words: &[&str],
    edges: &[f64; 6],
    notes: &mut Vec<String>,
) -> Result<SpaceGroupInfo, Issue> {
    let refuse = |reason: String| Issue::new(line, "RGNR", reason);
    let own = words.first().and_then(|word| word.parse().ok());
    let known = own.and_then(|own| space_group_by_number(own).ok());
    let known = known.ok_or_else(|| refuse("no number of a space group".into()))?;
    if let Some(setting) = words.get(1).filter(|word| **word != "1") {
        return Err(refuse(format!(
            "setting {setting} is counted in PowderCell's own way; bring the structure to the \
             first setting"
        )));
    }
    let symbol = known.hm_symbol.split(':').next().unwrap_or_default().trim();
    let [a, b, c, alpha, beta, gamma] = *edges;
    let is_rhombohedral = a == b && b == c && alpha == beta && beta == gamma;
    let other = |axes: &str| space_group_by_symbol(&format!("{symbol}:{axes}")).ok();
    if let Some(first) = other("1") {
        notes.push(format!(
            "{symbol} has two origins; the first of International Tables is taken (line {line})"
        ));
        return Ok(first);
    }
    Ok(is_rhombohedral
        .then(|| other("R"))
        .flatten()
        .unwrap_or(known))
}

/// Label, atomic number or species or both, x, y, z, occupancy and B.
fn atom(line: usize, words: &[&str], taken: &[String]) -> Result<Atom, Issue> {
    let label = words[0];
    let refuse = |reason: &str| Issue::new(line, label, reason);
    let kind = |word: &str| match word.parse() {
        Ok(number) => element(number).map(str::to_owned),
        Err(_) => species(word),
    };
    let first = words
        .get(1)
        .ok_or_else(|| refuse("the element is missing"))?;
    let second = words.get(2).filter(|word| number(word).is_none());
    let from = if second.is_some() { 3 } else { 2 };
    let kind = kind(second.unwrap_or(first)).ok_or_else(|| refuse("the element is not known"))?;
    let values = words[from..].iter().map(|word| number(word));
    let values: Option<Vec<f64>> = values.collect();
    let values = values.ok_or_else(|| refuse("has a word where a number belongs"))?;
    let (&[x, y, z], rest) = values
        .split_first_chunk()
        .ok_or_else(|| refuse("its three coordinates are not all there"))?;
    if rest.len() > 2 {
        return Err(refuse("has more numbers than x, y, z, occupancy and B"));
    }
    Ok(Atom {
        label: plain_name(label, "atom", taken),
        kind,
        xyz: [x, y, z],
        occupancy: rest.first().copied().unwrap_or(1.0),
        biso: rest.get(1).copied(),
    })
}

pub(crate) fn read(name: &str, text: &str) -> Result<Structure, Refusal> {
    let mut edges = None;
    let mut found = None;
    let mut atoms: Vec<Atom> = Vec::new();
    let mut taken = Vec::new();
    let mut notes = Vec::new();
    let mut without = Vec::new();
    for (line, raw) in (1..).zip(text.lines()) {
        let words: Vec<&str> = raw.split_whitespace().collect();
        let Some(first) = words.first() else {
            continue;
        };
        match (first.to_ascii_uppercase().as_str(), edges) {
            ("CELL", None) => {
                let own: Option<Vec<f64>> = words[1..].iter().map(|word| number(word)).collect();
                let own = own.and_then(|own| <[f64; 6]>::try_from(own).ok());
                let refuse = || Issue::new(line, "CELL", "is not of six numbers");
                edges = Some(own.ok_or_else(refuse)?);
            }
            ("RGNR", Some(edges)) => {
                found = Some((edges, group(line, &words[1..], &edges, &mut notes)?));
                break;
            }
            (_, None) => return Err(Issue::new(line, *first, "CELL belongs before it").into()),
            _ => {
                let own = atom(line, &words, &taken)?;
                if own.biso.is_none() {
                    without.push(line);
                }
                taken.push(own.label.clone());
                atoms.push(own);
            }
        }
    }
    let end = text.lines().count();
    let (edges, group) = found.ok_or_else(|| Issue::new(end, "RGNR", "is missing"))?;
    if atoms.is_empty() {
        return Err(Issue::new(end, "atoms", "are missing").into());
    }
    if !without.is_empty() {
        notes.push(at_lines("atoms without B", &without));
    }
    let mut cif = cif_head(&edges, &group.space_group);
    cif += "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
            _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
            _atom_site_B_iso_or_equiv\n";
    for atom in &atoms {
        let [x, y, z] = atom.xyz;
        let biso = atom.biso.map_or("?".into(), |own| own.to_string());
        let _ = writeln!(
            cif,
            "{} {} {x} {y} {z} {} {biso}",
            atom.label, atom.kind, atom.occupancy
        );
    }
    let phase = Phase::from_cif_text(name, cif.into())?;
    notes.extend_from_slice(phase.cif_notes());
    Ok(Structure {
        phase,
        ties: Vec::new(),
        restraints: Vec::new(),
        bodies: Vec::new(),
        notes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn told(text: &str) -> String {
        read("g", text).unwrap_err().to_string()
    }

    #[test]
    fn atoms_go_by_their_number_or_their_species() {
        let text = "CELL 4.60 4.60 2.96 90 90 90\n\
                    Ti 22 0 0 0 1.0 0.4\nO 8 O-2 0.305 0.305 0 0.95\nO O 0.1 0.2 0.3\n\nRGNR 136\n";
        let own = read("g", text).unwrap();
        assert_eq!(own.phase.space_group().operations().len(), 16);
        let sites = own.phase.sites();
        let kinds: Vec<_> = (sites.iter())
            .map(|site| (site.label.as_str(), site.element.as_str(), site.occupancy))
            .collect();
        assert_eq!(
            kinds,
            [("Ti", "Ti", 1.0), ("O", "O", 0.95), ("O_2", "O", 1.0)]
        );
        assert!(
            own.notes
                .iter()
                .any(|note| note.contains("without B (lines 3, 4)"))
        );
    }

    #[test]
    fn a_group_goes_by_its_first_setting_and_the_axes_of_the_cell() {
        let silicon = "CELL 5.43 5.43 5.43 90 90 90\nSi 14 0 0 0\nRGNR 227 1\n";
        let own = read("g", silicon).unwrap();
        assert!(own.notes.iter().any(|note| note.contains("two origins")));
        let images = |own: &Structure| {
            let orbit = own.phase.space_group().expand_sites(&[[0.0; 3]], 1.0e-4);
            orbit.unwrap().fractional_xyz.len()
        };
        assert_eq!(images(&own), 8);
        let hexagonal = "CELL 4.759 4.759 12.99 90 90 120\nAl 13 0 0 0.352\nRGNR 167\n";
        let own = read("g", hexagonal).unwrap();
        assert_eq!(own.phase.space_group().operations().len(), 36);
        let primitive =
            "CELL 5.13 5.13 5.13 55.28 55.28 55.28\nAl 13 0.352 0.352 0.352\nRGNR 167\n";
        let own = read("g", primitive).unwrap();
        assert_eq!(own.phase.space_group().operations().len(), 12);
    }

    #[test]
    fn what_cannot_be_read_is_told_with_its_line() {
        let head = "CELL 4 4 4 90 90 90\n";
        for (rest, wanted) in [
            ("Fe 26 0 0 0\nRGNR 62 3\n", "line 3: RGNR: setting 3"),
            ("Fe 26 0 0 0\n", "line 2: RGNR: is missing"),
            ("Fe 26 0 0\nRGNR 1\n", "line 2: Fe: its three"),
            ("Fe Q 0 0 0\nRGNR 1\n", "line 2: Fe: the element"),
            ("Fe 26 0 0 0\nRGNR 231\n", "line 3: RGNR: no number"),
        ] {
            let own = told(&format!("{head}{rest}"));
            assert!(own.contains(wanted), "{own}");
        }
        assert!(told("Fe 26 0 0 0\n").contains("CELL belongs before"));
    }
}
