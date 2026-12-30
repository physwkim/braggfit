//! Structure files of `CaRIne` (.ace), `PowderCell` (.cel) and STRUCTURE TIDY (.stin; Gelato &
//! Parthé, J. Appl. Cryst. 20 (1987) 139).

use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::fmt::Write as _;
use std::path::Path;

use crate::engine::{Phase, inversion, setting_symbol};
use crate::pcr::{atomic_number, covalent_radius};
use crate::project::read_cif;
use phasesmith_crystallography::UnitCell;
use phasesmith_io::{SpaceGroupInfo, space_group_by_number, space_group_settings_for_cell};

use crate::mcp::cif::element;
use crate::mcp::drawing::{Atom, atoms};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Program {
    Carine,
    PowderCell,
    Tidy,
}

impl Program {
    pub fn of(path: &Path) -> Option<Self> {
        let ending = path.extension()?.to_str()?.to_ascii_lowercase();
        match ending.as_str() {
            "ace" => Some(Self::Carine),
            "cel" => Some(Self::PowderCell),
            "stin" => Some(Self::Tidy),
            _ => None,
        }
    }

    pub fn write(self, phase: &Phase) -> Result<String, String> {
        if phase.modulated.is_some() {
            return Err(format!(
                "{} is modulated, which such a file cannot hold",
                phase.name
            ));
        }
        if phase.sites().is_empty() {
            return Err(format!("{} has no atoms", phase.name));
        }
        match self {
            Self::Carine => carine(phase),
            Self::PowderCell => powder_cell(phase),
            Self::Tidy => tidy(phase),
        }
    }

    /// The two Windows programs of the nineties read one byte for a character.
    pub fn bytes(self, text: &str) -> Vec<u8> {
        match self {
            Self::Tidy => text.as_bytes().to_vec(),
            Self::Carine | Self::PowderCell => (text.replace('\n', "\r\n").chars())
                .map(|own| u8::try_from(own).unwrap_or(b'?'))
                .collect(),
        }
    }
}

/// The entry of the tables with the very operations of the phase.
fn setting(phase: &Phase) -> Result<Option<SpaceGroupInfo>, String> {
    let [a, b, c, alpha, beta, gamma] = phase.cell();
    let cell = UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    };
    let settings = space_group_settings_for_cell(cell).map_err(|error| error.to_string())?;
    Ok((settings.into_iter()).find(|own| same(own, phase)))
}

fn same(info: &SpaceGroupInfo, phase: &Phase) -> bool {
    let [own, other] = [&info.space_group, phase.space_group()].map(|group| group.operations());
    own.len() == other.len() && own.iter().all(|operation| other.contains(operation))
}

/// Of at most `longest` letters and digits, each once.
fn labels<'a>(own: impl Iterator<Item = (&'a str, &'a str)>, longest: usize) -> Vec<String> {
    let mut taken = BTreeSet::new();
    own.map(|(label, element)| {
        let plain = label.chars().filter(char::is_ascii_alphanumeric);
        let plain: String = plain.collect();
        let fits = plain.len() <= longest && plain.starts_with(|c: char| c.is_ascii_alphabetic());
        let numbered = (1..).map(|n| format!("{element}{n}"));
        let mut choices = (fits.then_some(plain).into_iter()).chain(numbered);
        choices
            .find(|own| taken.insert(own.clone()))
            .expect("numbers do not end")
    })
    .collect()
}

/// With every atom of the cell: the numbers of the groups alone would leave the origin open.
fn carine(phase: &Phase) -> Result<String, String> {
    let read = read_cif(phase)?;
    let [a, b, c, alpha, beta, gamma] = phase.cell();
    let all = atoms_with_sites(phase);
    let mut text = format!(
        "CaRIne Crystallography 3.0\nCell Standard ASCII File={}.ACE\nFile Version Number=1\n\n\
         Colors Refered to: Mendeleïev Table\n\n----------------------\nCell Definition\n\
         ----------------------\n\nCell Parameters(Å and °)\na={a:.5}\tb={b:.5}\tc={c:.5}\n\
         alpha={alpha:.3}\tbeta={beta:.3}\tgamma={gamma:.3}\n\nSystem=CEL\n\
         Space Group Number=not used\nNumber of positions in Cell={}\n\n\
         Atom\tOxi.\tX\tY\tZ\tR(Å)\tOcc.\n",
        phase.name,
        all.len()
    );
    for (atom, site) in all {
        let charge = read.sites.iter().find(|own| own.site_id == site);
        let charge = charge.and_then(|own| own.charge).unwrap_or(0);
        let sign = if charge < 0 { '-' } else { '+' };
        let radius = covalent_radius(&atom.element).unwrap_or(1.0);
        let [x, y, z] = atom.position;
        let _ = writeln!(
            text,
            "{}\t{}{sign}\t{x:.6}\t{y:.6}\t{z:.6}\t{radius:.2}\t{:.4}",
            atom.element,
            charge.unsigned_abs(),
            atom.occupancy
        );
    }
    Ok(text)
}

/// Every atom of the cell with the label that its site has in the phase.
fn atoms_with_sites(phase: &Phase) -> Vec<(Atom, String)> {
    let sites = phase.sites();
    let own = |atom: Atom| {
        let site = sites
            .iter()
            .find(|site| site.label.split_whitespace().collect::<Vec<_>>().join("_") == atom.label);
        let site = site.map(|site| site.label.clone()).unwrap_or_default();
        (atom, site)
    };
    atoms(phase, &[], &[]).into_iter().map(own).collect()
}

/// By the number of the group where this says all; else every atom of the cell in P 1.
fn powder_cell(phase: &Phase) -> Result<String, String> {
    let found = setting(phase)?.map(|own| own.number);
    let number = found.filter(|number| {
        let first = space_group_by_number(*number).ok();
        // Those of two origins have the qualifier of the one that is meant.
        first.is_some_and(|own| same(&own, phase) && !["1", "2"].contains(&own.setting.as_str()))
    });
    let of = |element: &str, own: ([f64; 3], f64, Option<f64>)| -> Result<String, String> {
        let ([x, y, z], occupancy, u) = own;
        let z_number = atomic_number(element).ok_or(format!("{element} is no element"))?;
        let b = u.map_or_else(String::new, |u| format!(" {:.4}", 8.0 * PI * PI * u));
        Ok(format!(
            "{z_number} {x:.6} {y:.6} {z:.6} {occupancy:.4}{b}\n"
        ))
    };
    let sites = phase.sites();
    let rows: Vec<(String, String, String)> = match number {
        Some(_) => (sites.iter())
            .map(|site| {
                let own = element(&site.element);
                let row = of(&own, (site.xyz, site.occupancy, site.u_iso))?;
                Ok((site.label.clone(), own, row))
            })
            .collect::<Result<_, String>>()?,
        None => (atoms_with_sites(phase).into_iter())
            .map(|(atom, label)| {
                let site = sites.iter().find(|site| site.label == label);
                let u = site.and_then(|site| site.u_iso);
                let row = of(&atom.element, (atom.position, atom.occupancy, u))?;
                Ok((label, atom.element, row))
            })
            .collect::<Result<_, String>>()?,
    };
    let names = labels(rows.iter().map(|own| (&*own.0, &*own.1)), 8);
    let mut text = "CELL".to_owned();
    for value in phase.cell() {
        let _ = write!(text, " {value:.5}");
    }
    text.push('\n');
    for (name, (_, _, row)) in names.iter().zip(&rows) {
        let _ = write!(text, "{name} {row}");
    }
    let _ = writeln!(text, "RGNR {}", number.unwrap_or(1));
    Ok(text)
}

/// For a `program` that knows a group by its symbol only, as before 1992.
pub(crate) fn tabulated_symbol(phase: &Phase, program: &str) -> Result<String, String> {
    let info = setting(phase)?.ok_or_else(|| {
        format!(
            "{program} knows a group by its symbol, and that of {} is in no setting of the \
             tables: put it on other axes (braggfit axes)",
            phase.name
        )
    })?;
    // The symbol does not say which axis is the unique one, and a program then takes b.
    if (3..=15).contains(&info.number) && !info.setting.contains('b') {
        return Err(format!(
            "{program} takes the axis b of a monoclinic group, and that of {} is another: put \
             it on other axes (braggfit axes)",
            phase.name
        ));
    }
    let symbol = setting_symbol(&info);
    let symbol = symbol.split(':').next().unwrap_or_default().trim();
    Ok(named_before_1992(symbol))
}

fn tidy(phase: &Phase) -> Result<String, String> {
    let symbol = tabulated_symbol(phase, "STRUCTURE TIDY")?;
    let centre = inversion().map_err(|error| error.to_string())?;
    let centred = phase.space_group().operations().contains(&centre);
    let mut text = format!("{symbol}\n{}\n", u8::from(centred));
    let cell = phase.cell().map(|value| format!("{value:.4}"));
    let _ = writeln!(text, "{}", cell.join(" "));
    let sites = phase.sites();
    let elements: Vec<String> = sites.iter().map(|site| element(&site.element)).collect();
    let own = sites.iter().zip(&elements);
    let names = labels(own.map(|(site, own)| (&*site.label, &**own)), 8);
    for (name, site) in names.iter().zip(&sites) {
        // The program drops a coordinate of nine characters, such as -0.280000, without a word.
        let [x, y, z] = site.xyz.map(|x| x.rem_euclid(1.0));
        let _ = writeln!(text, "{name} {x:.5} {y:.5} {z:.5} {:.4}", site.occupancy);
    }
    text.push_str("end\nend\n");
    Ok(text)
}

/// A symbol with the glide `e` in the letters it had before (de Wolff et al., Acta Cryst. A48
/// (1992) 727; International Tables A, table 1.3.4): older programs know only those.
fn named_before_1992(symbol: &str) -> String {
    let parts: Vec<&str> = symbol.split(' ').collect();
    let letter = match parts[..] {
        ["A", "e", "2", _] | ["A", "e", "a", "m"] => "c",
        ["A", "e", ..] => "b",
        ["B", _, "e", "2"] | ["B", "m", "e", "b"] => "a",
        ["B", _, "e", _] => "c",
        ["C", "2", _, "e"] | ["C", "c", "m", "e"] => "b",
        _ => "a",
    };
    let own = parts
        .iter()
        .map(|part| if *part == "e" { letter } else { part });
    own.collect::<Vec<_>>().join(" ")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn phase(group: &str, cell: [f64; 6], atoms: &str) -> Phase {
        let names = [
            "length_a",
            "length_b",
            "length_c",
            "angle_alpha",
            "angle_beta",
            "angle_gamma",
        ];
        let mut cif = "data_g\n".to_owned();
        for (name, value) in names.iter().zip(cell) {
            let _ = writeln!(cif, "_cell_{name} {value}");
        }
        let _ = write!(
            cif,
            "_space_group_name_H-M_alt '{group}'\nloop_\n_atom_site_label\n\
             _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
             _atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n{atoms}"
        );
        Phase::from_cif_text("g", cif.into()).unwrap()
    }

    const RUTILE: [f64; 6] = [4.6, 4.6, 2.96, 90.0, 90.0, 90.0];
    const CUBE: [f64; 6] = [5.43, 5.43, 5.43, 90.0, 90.0, 90.0];

    fn rutile() -> Phase {
        phase(
            "P 42/m n m",
            RUTILE,
            "'Ti 1' Ti4+ 0 0 0 1 0.005\nO1 O2- 0.305 0.305 0 0.9 .\n",
        )
    }

    #[test]
    fn carine_has_every_atom_with_its_charge() {
        let text = Program::Carine.write(&rutile()).unwrap();
        assert!(text.contains("Number of positions in Cell=6\n"), "{text}");
        assert!(text.contains("\nTi\t4+\t0.500000\t0.500000\t0.500000\t"));
        assert!(text.contains("\nO\t2-\t0.305000\t0.305000\t0.000000\t"));
        let bytes = Program::Carine.bytes("Å\n");
        assert_eq!(bytes, [0xc5, b'\r', b'\n']);
    }

    #[test]
    fn powder_cell_reads_the_same_crystal_back() {
        let folder = std::env::temp_dir().join(format!("braggfit-cel-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let path = folder.join("g.cel");
        let silicon = |origin: &str, x: f64| {
            let atom = format!("Si1 Si {x} {x} {x} 1 0.006\n");
            phase(&format!("F d -3 m:{origin}"), CUBE, &atom)
        };
        let alumina = phase(
            "R -3 c:H",
            [4.759, 4.759, 12.99, 90.0, 90.0, 120.0],
            "Al1 Al 0 0 0.352 1 0.003\n",
        );
        for (own, end, count) in [
            (rutile(), "RGNR 136", 6),
            (alumina, "RGNR 167", 12),
            (silicon("1", 0.0), "RGNR 1", 8),
            (silicon("2", 0.125), "RGNR 1", 8),
        ] {
            let text = Program::PowderCell.write(&own).unwrap();
            assert!(text.ends_with(&format!("{end}\n")), "{text}");
            std::fs::write(&path, Program::PowderCell.bytes(&text)).unwrap();
            let read = crate::pcr::structure("g", &path).unwrap().phase;
            let [mut found, mut expected] = [&read, &own].map(|own| atoms(own, &[], &[]));
            assert_eq!(found.len(), count);
            for list in [&mut found, &mut expected] {
                let key = |own: &Atom| own.position.map(|x| (x * 1.0e4).round() as i64);
                list.sort_by_key(|own| (key(own), own.element.clone()));
            }
            for (found, expected) in found.iter().zip(&expected) {
                assert!(!crate::mcp::drawing::apart(
                    found.position,
                    expected.position
                ));
                assert_eq!(found.element, expected.element);
                assert!((found.occupancy - expected.occupancy).abs() < 1.0e-9);
                assert!((found.u_iso - expected.u_iso).abs() < 1.0e-6);
            }
        }
        std::fs::remove_dir_all(&folder).unwrap();
    }

    #[test]
    fn tidy_is_told_where_the_centre_is() {
        let text = Program::Tidy.write(&rutile()).unwrap();
        assert_eq!(
            text,
            "P 42/m n m\n1\n4.6000 4.6000 2.9600 90.0000 90.0000 90.0000\n\
             Ti1 0.00000 0.00000 0.00000 1.0000\nO1 0.30500 0.30500 0.00000 0.9000\n\
             end\nend\n"
        );
        let silicon = phase("F d -3 m:1", CUBE, "Si1 Si 0 0 0 1 0.006\n");
        let text = Program::Tidy.write(&silicon).unwrap();
        assert!(text.starts_with("F d -3 m\n0\n"), "{text}");
        let cell = [7.0, 8.0, 9.0, 90.0, 100.0, 90.0];
        let text = Program::Tidy
            .write(&phase("P 1 21/n 1", cell, "C1 C -0.28 0.2 0.3 1 0.006\n"))
            .unwrap();
        assert!(text.starts_with("P 21/n\n1\n"), "{text}");
        assert!(
            text.contains("\nC1 0.72000 0.20000 0.30000 1.0000\n"),
            "{text}"
        );
        let cell = [7.0, 8.0, 9.0, 90.0, 90.0, 100.0];
        let other = phase("P 1 1 21/b", cell, "C1 C 0.1 0.2 0.3 1 0.006\n");
        assert!(Program::Tidy.write(&other).unwrap_err().contains("axis b"));
        let mut moved = rutile();
        moved.set_symmetry(&["-x+1/3,-y,-z".to_owned()]).unwrap();
        assert!(
            Program::Tidy
                .write(&moved)
                .unwrap_err()
                .contains("braggfit axes")
        );
    }

    #[test]
    fn a_glide_of_two_ways_gets_its_former_letter() {
        for (own, former) in [
            ("A e m 2", "A b m 2"),
            ("A e 2 m", "A c 2 m"),
            ("B m e 2", "B m a 2"),
            ("B b e m", "B b c m"),
            ("C m c e", "C m c a"),
            ("C c m e", "C c m b"),
            ("P n m a", "P n m a"),
        ] {
            assert_eq!(named_before_1992(own), former);
        }
    }

    #[test]
    fn labels_are_short_and_differ() {
        let own = [
            ("O1", "O"),
            ("O 1", "O"),
            ("oxygen_bridging", "O"),
            ("1", "Fe"),
        ];
        assert_eq!(labels(own.into_iter(), 8), ["O1", "O2", "O3", "Fe1"]);
    }
}
