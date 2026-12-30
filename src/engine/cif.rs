//! The one way a structure is read from a CIF: nothing the reader leaves out or takes otherwise
//! than it is written stays untold.

use std::f64::consts::PI;

use crate::io::cif::{Table, tables, with_esd, words};
use phasesmith_io::{CifDiagnostic, CifReadLimits, CifStructure, parse_cif_text};

use crate::engine::{DEFAULT_U_ISO, EngineError, upstream};

pub struct CifRead {
    pub structure: CifStructure,
    /// What a reader of the CIF has to know of the structure.
    pub notes: Vec<String>,
}

const LABEL: &str = "_atom_site_label";
/// With the square ångströms of U that one unit is.
const DISPLACEMENTS: [(&str, f64); 2] = [
    ("_atom_site_u_iso_or_equiv", 1.0),
    ("_atom_site_b_iso_or_equiv", 1.0 / (8.0 * PI * PI)),
];

const OCCUPANCY: &str = "_atom_site_occupancy";

/// Starts the line of a CIF that names an atom which [`without_lost`] took out.
const LOST: &str = "# BraggFit left out an atom: ";
/// The same in projects from before the program was named BraggFit.
const OLD_LOST: &str = "# hrpd left out an atom: ";

/// A displacement below zero, for which the reader would drop the atom.
struct Below<'a> {
    block: &'a str,
    row: usize,
    word: &'a str,
    unit: f64,
    /// False of a B beside a U.
    counts: bool,
}

fn below<'a>(tables: &[Table<'_, 'a>]) -> Vec<Below<'a>> {
    let mut found = Vec::new();
    for table in tables
        .iter()
        .filter(|own| own.names.contains(&LABEL.into()))
    {
        let column = |tag: &str| table.names.iter().position(|name| name == tag);
        let columns = DISPLACEMENTS.map(|(tag, unit)| (column(tag), unit));
        for (row, words) in table.body.chunks_exact(table.names.len()).enumerate() {
            let given = columns.iter().filter_map(|(column, unit)| {
                let (_, word) = words[(*column)?];
                Some((word, with_esd(word)?[0], *unit))
            });
            found.extend(
                given
                    .enumerate()
                    .filter(|(_, own)| own.1 < 0.0 && own.1.is_finite())
                    .map(|(place, (word, _, unit))| Below {
                        block: table.block,
                        row,
                        word,
                        unit,
                        counts: place == 0,
                    }),
            );
        }
    }
    found
}

/// Refused if an atom of it cannot be read. A displacement below zero is kept as it stands.
pub fn read_cif(text: &str) -> Result<CifRead, EngineError> {
    read(text, None)
}

/// [`read_cif`] with [`DEFAULT_U_ISO`] for the atoms that the CIF gives no displacement for.
pub fn read_filled(text: &str) -> Result<CifRead, EngineError> {
    read(text, Some(DEFAULT_U_ISO))
}

fn read(text: &str, u: Option<f64>) -> Result<CifRead, EngineError> {
    let words = words(text);
    let tables = tables(&words);
    let mut below = below(&tables);
    below.sort_by_key(|own| own.word.as_ptr());
    let (mut given, mut rest) = (String::with_capacity(text.len()), 0);
    for own in &below {
        let at = own.word.as_ptr() as usize - text.as_ptr() as usize;
        given += &text[rest..at];
        given.push('0');
        rest = at + own.word.len();
    }
    given += &text[rest..];
    let read = parse_cif_text(&given, None, false, CifReadLimits::default()).map_err(upstream)?;
    let of_atoms = |own: &&Table| {
        own.block.eq_ignore_ascii_case(&read.selected_block) && own.names.contains(&LABEL.into())
    };
    let table = tables.iter().find(of_atoms);
    let lost = |own: &&CifDiagnostic| own.code.starts_with("skipped_");
    if let Some(lost) = read.diagnostics.iter().find(lost) {
        let row = table.zip(lost.row).and_then(|(table, row)| {
            let mut rows = table.body.chunks(table.names.len());
            let words: Vec<_> = rows.nth(row)?.iter().map(|word| word.1).collect();
            Some(format!(" (row {}: {})", row + 1, words.join(" ")))
        });
        return Err(EngineError::Unsupported(format!(
            "the CIF has an atom that cannot be read, {}{}; correct or remove it in the file",
            lost.message.trim_start_matches("skipped "),
            row.unwrap_or_default()
        )));
    }
    let mut structure = read.structure;
    let mut notes = told(&read.diagnostics, table);
    let lost = |line| {
        [LOST, OLD_LOST]
            .into_iter()
            .find_map(|own| str::strip_prefix(line, own))
    };
    for lost in text.lines().filter_map(lost) {
        notes.push(format!(
            "the project was saved without an atom of its CIF, {lost}; add the phase again from a \
             corrected file to have it"
        ));
    }
    let is_own = |own: &&Below| own.block.eq_ignore_ascii_case(&read.selected_block);
    for own in below.iter().filter(is_own).filter(|own| own.counts) {
        let (Some(site), Some([value, esd])) =
            (structure.sites.get_mut(own.row), with_esd(own.word))
        else {
            continue;
        };
        site.u_iso_angstrom2 = Some(value * own.unit);
        site.u_iso_standard_uncertainty = (esd > 0.0).then_some(esd * own.unit);
        notes.push(format!(
            "{} has a displacement below zero in the file, {:.5} Å², which is not physical; it is \
             kept, and to refine it, start it at zero or give it a lower limit below its value",
            site.site_id,
            value * own.unit
        ));
    }
    notes.extend(filled_in(&mut structure, table, u));
    Ok(CifRead { structure, notes })
}

/// Puts a value where the CIF has none for an atom, and says so; without a `u` only says so of a
/// displacement.
fn filled_in(structure: &mut CifStructure, atoms: Option<&Table>, u: Option<f64>) -> Vec<String> {
    let given = |row: usize| {
        let table = atoms?;
        let column = table.names.iter().position(|name| name == OCCUPANCY)?;
        with_esd(table.body.chunks_exact(table.names.len()).nth(row)?[column].1)
    };
    let count = structure.sites.len();
    let [mut unplaced, mut still] = [Vec::new(), Vec::new()];
    for (row, site) in structure.sites.iter_mut().enumerate() {
        if given(row).is_none() {
            unplaced.push(site.site_id.clone());
        }
        if site.u_iso_angstrom2.is_none() && site.anisotropic_displacement.is_none() {
            site.u_iso_angstrom2 = u;
            still.push(site.site_id.clone());
        }
    }
    let note = |what: String, labels: Vec<String>| {
        let of = match labels.len() {
            0 => return None,
            all if all == count => " (all atoms)".to_owned(),
            _ => places(labels),
        };
        Some(format!("the CIF gives no {what}{of}"))
    };
    let occupancy = note("occupancy: 1 is put in its place".to_owned(), unplaced);
    let value = u.map(|u| format!(": U = {u} Å² is put in its place"));
    let displacement = note(format!("displacement{}", value.unwrap_or_default()), still);
    occupancy.into_iter().chain(displacement).collect()
}

/// The first few of them, in brackets.
fn places(mut all: Vec<String>) -> String {
    const SHOWN: usize = 5;
    let more = all.len().saturating_sub(SHOWN);
    all.truncate(SHOWN);
    match (all.is_empty(), more) {
        (true, _) => String::new(),
        (false, 0) => format!(" ({})", all.join(", ")),
        (false, more) => format!(" ({} and {more} more)", all.join(", ")),
    }
}

/// The CIF as versions up to 47 of the project file took it, which lost atoms without a word: their
/// rows are out and named in a comment. None if it lost none.
pub fn without_lost(text: &str) -> Option<String> {
    let read = parse_cif_text(text, None, false, CifReadLimits::default()).ok()?;
    let words = words(text);
    let tables = tables(&words);
    let table = tables.iter().find(|own| {
        own.block.eq_ignore_ascii_case(&read.selected_block) && own.names.contains(&LABEL.into())
    })?;
    let place = |word: &str| word.as_ptr() as usize - text.as_ptr() as usize;
    let (mut comments, mut kept, mut rest) = (String::new(), String::new(), 0);
    for lost in (read.diagnostics.iter()).filter(|own| own.code.starts_with("skipped_")) {
        let row = table.body.chunks_exact(table.names.len()).nth(lost.row?)?;
        let ((quoted, first), (closed, last)) = (row.first()?, row.last()?);
        kept += &text[rest..place(first) - usize::from(*quoted)];
        rest = place(last) + last.len() + usize::from(*closed);
        let row: Vec<_> = row
            .iter()
            .flat_map(|word| word.1.split_whitespace())
            .collect();
        comments += &format!(
            "{LOST}{} ({})\n",
            lost.message.trim_start_matches("skipped "),
            row.join(" ")
        );
    }
    (!comments.is_empty()).then(|| comments + &kept + &text[rest..])
}

/// Each message once, with the atoms it is of.
fn told(diagnostics: &[CifDiagnostic], atoms: Option<&Table>) -> Vec<String> {
    let label = |own: &CifDiagnostic| {
        let tag = own.tag.as_deref()?.to_ascii_lowercase().replace('.', "_");
        let table = atoms.filter(|table| table.names.contains(&tag))?;
        let column = table.names.iter().position(|name| name == LABEL)?;
        let row = table.body.chunks_exact(table.names.len()).nth(own.row?)?;
        Some(row[column].1.to_owned())
    };
    // What stands in place of these is told by `filled_in`.
    let is_filled_in = |own: &CifDiagnostic| {
        let tag = own.tag.as_deref().unwrap_or("").to_ascii_lowercase();
        let tag = tag.replace('.', "_");
        own.code.ends_with("_cif_value")
            && (tag == OCCUPANCY || DISPLACEMENTS.iter().any(|(name, _)| *name == tag))
    };
    let mut found: Vec<(&str, Vec<String>)> = Vec::new();
    for own in diagnostics.iter().filter(|own| !is_filled_in(own)) {
        let place = label(own).or_else(|| Some(format!("row {}", own.row? + 1)));
        match found
            .iter_mut()
            .find(|(message, _)| *message == own.message)
        {
            Some((_, places)) => places.extend(place),
            None => found.push((&own.message, place.into_iter().collect())),
        }
    }
    let line = |(message, of): (&str, _)| format!("the CIF: {message}{}", places(of));
    found.into_iter().map(line).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEAD: &str = "data_other\nloop_\n_atom_site_label\n_atom_site_U_iso_or_equiv\nX -1\n\
        data_a\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n_cell_angle_alpha 90\n\
        _cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'P 1'\nloop_\n\
        _atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n";

    /// The first block has no cell, so that the reader takes the second.
    fn read(rest: &str) -> Result<CifRead, EngineError> {
        let text = format!("{}{rest}", &HEAD[HEAD.find("data_a").unwrap()..]);
        read_filled(&text)
    }

    fn displacements(read: &CifRead) -> Vec<(&str, Option<f64>)> {
        let sites = read.structure.sites.iter();
        sites
            .map(|site| (&*site.site_id, site.u_iso_angstrom2))
            .collect()
    }

    #[test]
    fn a_displacement_below_zero_is_kept_and_told_of() {
        let found = read(
            "_atom_site_U_iso_or_equiv\nO1 0.1 0 0 0.01\nO2 0 0.2 0 -0.0021(4)\n'O 3' 0 0 0.3 -0.01\n",
        )
        .unwrap();
        let sites = displacements(&found);
        assert_eq!(
            sites,
            [
                ("O1", Some(0.01)),
                ("O2", Some(-0.0021)),
                ("O 3", Some(-0.01))
            ]
        );
        let esd = found.structure.sites[1].u_iso_standard_uncertainty.unwrap();
        assert!((esd - 0.0004).abs() < 1.0e-12);
        let below: Vec<_> = (found.notes.iter())
            .filter(|note| note.contains("below zero"))
            .collect();
        assert_eq!(below.len(), 2);
        assert!(below[0].contains("O2 has a displacement below zero in the file, -0.00210 Å²"));
    }

    #[test]
    fn a_b_below_zero_counts_only_without_a_u() {
        let found = read("_atom_site_B_iso_or_equiv\nO1 0 0 0 -0.7895683520871486\n").unwrap();
        let [(_, Some(u))] = displacements(&found)[..] else {
            panic!("one atom with a displacement")
        };
        assert!((u + 0.01).abs() < 1.0e-12);
        let both = "_atom_site_U_iso_or_equiv\n_atom_site_B_iso_or_equiv\nO1 0 0 0 0.01 -1\n";
        assert_eq!(displacements(&read(both).unwrap()), [("O1", Some(0.01))]);
    }

    #[test]
    fn an_atom_that_cannot_be_read_is_refused_with_its_value() {
        for (rest, atom, value) in [
            (
                "_atom_site_occupancy\nO1 0 0 0 1\nO2 0.5 0 0 -0.25\n",
                "O2",
                "-0.25",
            ),
            ("O1 0 0 0\nO2 0.5x 0 0\n", "O2", "0.5x"),
            ("O1 0 0 0\nH1 ? ? ?\n", "H1", "?"),
            ("O1 0 0 0\n? 0.5 0 0\n", "missing label", "0.5"),
        ] {
            let error = read(rest).err().unwrap().to_string();
            assert!(error.contains(atom) && error.contains(value), "{error}");
        }
    }

    #[test]
    fn what_the_reader_says_is_told_once_with_the_atoms() {
        let found = read("_atom_site_occupancy\nO1 0 0 0 .\nO2 0.5 0 0 .\nO3 0 0.5 0 1\n").unwrap();
        let told = found.notes.iter().filter(|note| note.contains("occupancy"));
        let told: Vec<_> = told.collect();
        assert_eq!(told.len(), 1, "{:?}", found.notes);
        assert!(told[0].ends_with("(O1, O2)"), "{}", told[0]);
    }

    #[test]
    fn what_is_put_in_place_of_a_value_that_is_not_given_is_told() {
        let occupancy = "the CIF gives no occupancy: 1 is put in its place";
        let displacement = "the CIF gives no displacement: U = 0.005 Å² is put in its place";
        let found = read(
            "_atom_site_occupancy\n_atom_site_U_iso_or_equiv\nO1 0 0 0 ? 0.01\nO2 0 0 0.5 0.5 ?\n",
        )
        .unwrap();
        let own = [format!("{occupancy} (O1)"), format!("{displacement} (O2)")];
        assert_eq!(found.notes, own);
        assert_eq!(
            displacements(&found),
            [("O1", Some(0.01)), ("O2", Some(0.005))]
        );
        let none = read("O1 0 0 0\nO2 0 0 0.5\n").unwrap();
        let own = [occupancy, displacement].map(|own| format!("{own} (all atoms)"));
        assert_eq!(none.notes, own);
        let bare = format!("{}O1 0 0 0\n", &HEAD[HEAD.find("data_a").unwrap()..]);
        let bare = read_cif(&bare).unwrap();
        assert_eq!(bare.notes[1], "the CIF gives no displacement (all atoms)");
        assert_eq!(displacements(&bare), [("O1", None)]);
        // A value of the other kind is one that is given.
        let other = "_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n_atom_site_B_iso_or_equiv\n";
        let other = read(&format!("{other}O1 0 0 0 1 ? 0.8\n")).unwrap();
        assert_eq!(other.notes, [""; 0]);
        let u = displacements(&other)[0].1.unwrap();
        assert!((u - 0.8 / (8.0 * PI * PI)).abs() < 1.0e-12, "{u}");
    }

    #[test]
    fn an_atom_that_was_lost_is_taken_out_and_named() {
        let rest = "_atom_site_U_iso_or_equiv\n'O 1' 0 0 0 0.01\nO2 0.5 0 0 -0.01\n\
                    'O 3' x 0 0 0.01\nO4 0 0 0.5 0.01\n";
        let text = format!("{}{rest}", &HEAD[HEAD.find("data_a").unwrap()..]);
        let found = read_cif(&without_lost(&text).unwrap()).unwrap();
        assert_eq!(
            displacements(&found),
            [("O 1", Some(0.01)), ("O4", Some(0.01))]
        );
        let lost = |atom| {
            let mut notes = found.notes.iter();
            notes.any(|note| note.contains("saved without an atom") && note.contains(atom))
        };
        assert!(lost("O2 0.5 0 0 -0.01") && lost("O 3 x 0 0 0.01"));
        assert!(without_lost(&without_lost(&text).unwrap()).is_none());
    }

    #[test]
    fn only_the_block_that_is_read_counts() {
        let text = format!("{HEAD}O1 0 0 0\n");
        if let Ok(found) = read_cif(&text) {
            assert!(!found.notes.iter().any(|note| note.contains("below zero")));
        }
    }
}
