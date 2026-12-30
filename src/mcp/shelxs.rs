//! Input of SHELXS and the programs that read the same files (Sheldrick, Acta Cryst. A64 (2008)
//! 112): the crystal as .ins and the observed |F|² as .hkl; and of SIR97 (Altomare et al.,
//! J. Appl. Cryst. 32 (1999) 115), which takes the same .hkl, the crystal as .sir.

use std::fmt::Write as _;

use crate::engine::{
    IntensityList, ListKind, Phase, Radiation, ScatteringLength, TabulatedLength, atomic_mass,
    centring, centring_vectors, identity_first, inversion, inversion_centre, space_group,
    tabulated_length,
};
use crate::pcr::covalent_radius;
use crate::project::numbers::number;
use crate::project::reflections::{Listed, Reflections};
use crate::project::{Snapshot, read_cif};

use phasesmith_crystallography::SymmetryOperation;

use crate::mcp::cif::{element, operation_text, orbits};
use crate::mcp::magnetic;
use crate::mcp::programs::tabulated_symbol;
use crate::mcp::view::esd_of;

/// The numbers 1 to 7 of `LATT`.
const LATTICES: [char; 7] = ['P', 'I', 'R', 'F', 'A', 'B', 'C'];

struct Observed {
    hkl: [i32; 3],
    squared: f64,
    esd: f64,
}

pub fn phase_name(found: &Reflections) -> Result<&str, String> {
    let mut names: Vec<&str> = match &found.merged {
        Some(Ok(merged)) => merged.iter().map(|own| own.phase.as_str()).collect(),
        _ => found.list.iter().map(|own| own.phase.as_str()).collect(),
    };
    names.sort_unstable();
    names.dedup();
    match names[..] {
        [name] => Ok(name),
        _ => Err(format!("say which phase: {}", names.join(", "))),
    }
}

/// From the nuclei alone and with half of its profile in the data.
pub fn is_taken(own: &Listed) -> bool {
    let whole = own.hkl.iter().all(|h| h.fract() == 0.0);
    whole && !own.magnetic && !own.joined && own.measured.is_none_or(|share| share >= 0.5)
}

fn from_pattern(list: &[Listed]) -> Vec<Observed> {
    let of = |own: &Listed| {
        Some(Observed {
            hkl: own.hkl.map(|h| h as i32),
            squared: own.squared_observed.filter(|_| is_taken(own))?,
            esd: own.squared_esd.filter(|esd| *esd > 0.0)?,
        })
    };
    list.iter().filter_map(of).collect()
}

fn observed(snapshot: &Snapshot, found: &Reflections) -> Result<Vec<Observed>, String> {
    let name = phase_name(found)?;
    let list = match &found.merged {
        Some(Ok(merged)) => {
            let mut members = snapshot.experiment.patterns.iter();
            let member = members.find(|member| member.name == found.pattern);
            let list = member.and_then(|member| IntensityList::of(&member.setup));
            if list.is_some_and(|list| list.kind == ListKind::Powder) {
                return Err(format!(
                    "{} is a list of powder intensities, no |F|²",
                    found.pattern
                ));
            }
            let phase = magnetic::phase(snapshot, Some(name))?;
            if (phase.magnetic.iter()).any(|own| own.waves.contains(&[0.0; 3])) {
                return Err(format!(
                    "the intensities of {name} have those of its moments in them, which SHELXS \
                     knows nothing of"
                ));
            }
            let mut all = merged.iter().flat_map(|own| &own.list);
            if all.any(|own| own.component.domain > 0) {
                return Err("an .hkl file of this kind holds one domain".into());
            }
            let all = merged.iter().flat_map(|own| &own.list);
            all.filter(|own| own.component.satellite == 0 && own.esd > 0.0)
                .map(|own| Observed {
                    hkl: own.component.hkl,
                    squared: own.observed,
                    esd: own.esd,
                })
                .collect()
        }
        _ => from_pattern(&found.list),
    };
    if list.is_empty() {
        return Err(format!(
            "{} has no nuclear reflection of {name} with an observed |F|² and its esd",
            found.pattern
        ));
    }
    Ok(list)
}

/// In the format of `HKLF 4`, with the scale that makes the best of its two decimals.
pub fn hkl(snapshot: &Snapshot, found: &Reflections) -> Result<String, String> {
    let list = observed(snapshot, found)?;
    let sizes = list.iter().flat_map(|own| [own.squared.abs(), own.esd]);
    let scale = 9999.0 / sizes.fold(0.0, f64::max);
    let mut text = String::new();
    for own in list {
        if own.hkl.iter().any(|h| !(-999..=9999).contains(h)) {
            return Err(format!("{:?} does not go into four columns", own.hkl));
        }
        let [h, k, l] = own.hkl;
        let esd = (own.esd * scale).max(0.01);
        let _ = writeln!(text, "{h:4}{k:4}{l:4}{:8.2}{esd:8.2}", own.squared * scale);
    }
    text.push_str("   0   0   0    0.00    0.00\n");
    Ok(text)
}

/// A group as programs for direct methods take it.
pub struct Generating {
    pub lattice: char,
    pub centred: bool,
    /// The identity and one of those that the lattice and an inversion at the origin make of each
    /// other.
    pub operations: Vec<SymmetryOperation>,
}

pub fn generating(phase: &Phase, program: &str) -> Result<Generating, String> {
    let words = |error: crate::engine::EngineError| error.to_string();
    let group = phase.space_group();
    let own = centring_vectors(group);
    let mut lattice = None;
    for letter in LATTICES {
        let translations = space_group(&centring(letter).map_err(words)?).map_err(words)?;
        if centring_vectors(&translations) == own {
            lattice = Some(letter);
        }
    }
    let lattice = lattice.ok_or_else(|| {
        format!(
            "the lattice of {} is none of P, I, R (obverse), F, A, B and C, which alone {program} \
             has: put it on other axes (braggfit axes)",
            phase.name
        )
    })?;
    let centred = inversion_centre(group).is_some();
    if centred && !group.operations().contains(&inversion().map_err(words)?) {
        return Err(format!(
            "{} has inversion centres but none at the origin, where {program} needs one: move \
             the origin (braggfit axes)",
            phase.name
        ));
    }
    let mut operations = Vec::new();
    let mut known = Vec::new();
    for operation in identity_first(group) {
        let rotation = operation.rotation();
        if known.contains(&rotation) {
            continue;
        }
        known.push(rotation);
        if centred {
            known.push(rotation.map(|row| row.map(|value| -value)));
        }
        operations.push(operation);
    }
    Ok(Generating {
        lattice,
        centred,
        operations,
    })
}

/// `LATT` and `SYMM`.
fn symmetry(phase: &Phase) -> Result<String, String> {
    let own = generating(phase, "SHELXS")?;
    let place = LATTICES.iter().position(|letter| *letter == own.lattice);
    let place = place.map_or(1, |place| place as i64 + 1);
    let mut text = format!("LATT {}\n", if own.centred { place } else { -place });
    for operation in &own.operations[1..] {
        let _ = writeln!(text, "SYMM {}", operation_text(*operation));
    }
    Ok(text)
}

/// The elements in the cell by the CIF of a phase without atoms.
pub fn by_formula(phase: &Phase) -> Result<Vec<(String, f64)>, String> {
    let mut read = read_cif(phase)?;
    let mut given = |name: &str| read.metadata.remove(name);
    let units = given("formula_units_per_cell").and_then(|own| own.trim().parse::<f64>().ok());
    let formula = given("chemical_formula_sum");
    let (Some(units), Some(formula)) = (units.filter(|own| *own > 0.0), formula) else {
        return Err(format!(
            "the program has to know what is in the cell: {} has neither atoms nor, in its CIF, \
             _chemical_formula_sum and _cell_formula_units_Z",
            phase.name
        ));
    };
    let read = |word: &str| {
        let name = element(word);
        let count = match &word[name.len()..] {
            "" => 1.0,
            count => count.parse().ok()?,
        };
        Some((name, units * count))
    };
    (formula.split_whitespace())
        .map(|word| read(word).ok_or_else(|| format!("{word:?} in the formula of {}", phase.name)))
        .collect()
}

pub fn tabulated(
    phase: &str,
    name: &str,
    isotope: Option<u32>,
    of: &str,
) -> Result<ScatteringLength, String> {
    let (name, isotope) = match name {
        "D" => ("H", Some(2)),
        _ => (name, isotope),
    };
    match tabulated_length(name, isotope) {
        TabulatedLength::Agreed(length) | TabulatedLength::Disputed(length, _) => {
            Ok(ScatteringLength::from(length))
        }
        TabulatedLength::Refused(reason) => Err(format!("{phase}/{of}: {reason}")),
    }
}

/// `SFAC` and `UNIT` of the whole cell; for neutrons one element for each length.
fn contents(phase: &Phase, radiation: Radiation) -> Result<String, String> {
    if radiation == Radiation::Electron {
        return Err("SHELXS has no scattering factors for electrons".into());
    }
    let read = read_cif(phase)?;
    let mut all: Vec<(String, Option<ScatteringLength>, f64)> = Vec::new();
    for (site, made) in phase.sites().iter().zip(orbits(phase)?) {
        let name = element(&site.element);
        let length = match (phase.lengths.get(&site.label), radiation) {
            (_, Radiation::XRay { .. }) => None,
            (Some(length), _) => Some(*length),
            (None, _) => {
                let own = read.sites.iter().find(|own| own.site_id == site.label);
                let isotope = own.and_then(|own| own.isotope);
                Some(tabulated(&phase.name, &name, isotope, &site.label)?)
            }
        };
        let count = site.occupancy * made as f64;
        match (all.iter_mut()).find(|own| own.0 == name && own.1 == length) {
            Some(own) => own.2 += count,
            None => all.push((name, length, count)),
        }
    }
    if all.is_empty() {
        for (name, count) in by_formula(phase)? {
            let length = match radiation {
                Radiation::XRay { .. } => None,
                _ => Some(tabulated(&phase.name, &name, None, &name)?),
            };
            all.push((name, length, count));
        }
    }
    let mut text = String::new();
    for (name, length, _) in &all {
        match length {
            None => {
                let _ = writeln!(text, "SFAC {name}");
            }
            Some(length) => {
                let radius = covalent_radius(name).unwrap_or(1.0);
                let mass = match name.as_str() {
                    "D" => 2.014,
                    _ => atomic_mass(name).unwrap_or(1.0),
                };
                let _ = writeln!(
                    text,
                    "SFAC {name} 0 0 0 0 0 0 0 0 {:.4} 0 {:.4} 0 {radius:.2} {mass:.3}",
                    length.real,
                    length.imaginary.abs()
                );
            }
        }
    }
    let counts = all
        .iter()
        .map(|own| number((own.2 * 100.0).round() / 100.0));
    let _ = writeln!(text, "UNIT {}", counts.collect::<Vec<_>>().join(" "));
    Ok(text)
}

/// For direct methods with the .hkl file of the same name.
pub fn ins(snapshot: &Snapshot, found: &Reflections) -> Result<String, String> {
    let name = phase_name(found)?;
    let phase = magnetic::phase(snapshot, Some(name))?;
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|member| member.name == found.pattern);
    let member = member.ok_or_else(|| format!("no pattern {}", found.pattern))?;
    let mut text: String = format!("TITL {name} in {}", found.pattern)
        .chars()
        .filter(|c| c.is_ascii())
        .take(76)
        .collect();
    text.push('\n');
    let wavelength = member.setup.lines.first().map(|line| line.wavelength);
    if wavelength.is_none() {
        text.push_str("REM a wavelength that reaches every reflection; the data have none\n");
    }
    let spacings = found.list.iter().map(|own| own.d);
    let wavelength = wavelength.unwrap_or_else(|| spacings.fold(1.0, f64::min));
    let cell = phase.cell();
    let names = ["a", "b", "c", "alpha", "beta", "gamma"];
    let esds = names.map(|name| esd_of(snapshot, &found.pattern, &phase.name, name));
    let mut units = read_cif(&phase)?;
    let units = units.metadata.remove("formula_units_per_cell");
    let units = units.and_then(|own| own.trim().parse::<u32>().ok());
    let mut errors = format!("ZERR {}", units.filter(|own| *own > 0).unwrap_or(1));
    let _ = write!(text, "CELL {wavelength:.5}");
    for (i, value) in cell.into_iter().enumerate() {
        let alike = (0..6).filter(|j| (*j < 3) == (i < 3) && cell[*j] == value);
        let esd = esds[i].or_else(|| alike.clone().find_map(|j| esds[j]));
        let digits = if i < 3 { 5 } else { 4 };
        let _ = write!(text, " {value:.digits$}");
        let _ = write!(errors, " {:.digits$}", esd.unwrap_or(0.0));
    }
    let _ = writeln!(text, "\n{errors}");
    text.push_str(&symmetry(&phase)?);
    text.push_str(&contents(&phase, member.setup.radiation)?);
    text.push_str("TREF\nHKLF 4\nEND\n");
    Ok(text)
}

/// For direct methods with the reflections of `stem`.hkl.
pub fn sir(snapshot: &Snapshot, found: &Reflections, stem: &str) -> Result<String, String> {
    /// "commands and directives are in free format (between columns 1-80)"
    const WIDTH: usize = 80;
    let name = phase_name(found)?;
    let phase = magnetic::phase(snapshot, Some(name))?;
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|member| member.name == found.pattern);
    let member = member.ok_or_else(|| format!("no pattern {}", found.pattern))?;
    let mut counts: Vec<(String, f64)> = Vec::new();
    let sites = phase.sites();
    let own: Vec<(String, f64)> = if sites.is_empty() {
        by_formula(&phase)?
    } else {
        let made = orbits(&phase)?;
        let of = |(site, made): (&crate::engine::Site, usize)| {
            (element(&site.element), site.occupancy * made as f64)
        };
        sites.iter().zip(made).map(of).collect()
    };
    for (name, count) in own {
        match counts.iter_mut().find(|own| own.0 == name) {
            Some(own) => own.1 += count,
            None => counts.push((name, count)),
        }
    }
    let counts = counts
        .iter()
        .map(|(name, count)| format!(" {name} {}", count.round().max(1.0)));
    let title: String = format!("{name} in {}", found.pattern)
        .chars()
        .filter(char::is_ascii)
        .take(WIDTH - 5)
        .collect();
    let cell = phase.cell().map(|value| format!(" {value:.4}")).concat();
    let mut text = format!(
        "%window\n%structure {stem}\n%init\n%job {title}\n%data\ncell{cell}\nspacegroup {}\n\
         cont{}\nreflections {stem}.hkl\nformat (3I4,2F8.2)\nfosquared\n",
        tabulated_symbol(&phase, "SIR97")?,
        counts.collect::<String>()
    );
    text.push_str(match member.setup.radiation {
        Radiation::XRay { .. } => "",
        Radiation::Electron => "electrons\n",
        _ => "neutrons\n",
    });
    text.push_str("%continue\n");
    match text.lines().find(|line| line.len() > WIDTH) {
        Some(line) => Err(format!("a line over {WIDTH} characters: {line}")),
        None => Ok(text),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EDGES: &str = "data_g\n_cell_length_a 6\n_cell_length_b 6\n_cell_length_c";
    const X_RAYS: Radiation = Radiation::XRay { polarization: 0.5 };

    fn phase(rest: &str, generators: &[&str]) -> Phase {
        let cif = format!(
            "{EDGES} {rest}\nloop_\n_atom_site_label\n_atom_site_type_symbol\n\
             _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nC1 C 0.11 0.23 0.37\n"
        );
        let mut phase = Phase::from_cif_text("g", cif.into()).unwrap();
        let generators: Vec<String> = generators.iter().map(|own| (*own).to_owned()).collect();
        phase.set_symmetry(&generators).unwrap();
        phase
    }

    const CUBE: &str = "6\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90";
    const PRISM: &str = "9\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120";

    #[test]
    fn the_symmetry_is_read_back_as_the_same_group() {
        let folder = std::env::temp_dir().join(format!("braggfit-shelxs-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        for (cell, generators, latt, lines) in [
            (CUBE, &["x,y,z"][..], -1, 0),
            (CUBE, &["-x,-y,-z"], 1, 0),
            (CUBE, &["-x+1/2,y+1/2,-z+1/2", "-x,-y,-z"], 1, 1),
            (CUBE, &["-x,-y,z+1/2", "x+1/2,-y+1/2,z"], -1, 3),
            (CUBE, &["C", "-x,y,-z+1/2", "-x,-y,-z"], 7, 1),
            (CUBE, &["I", "-y,x,-z"], -2, 3),
            (
                CUBE,
                &["F", "z,x,y", "-y,x,z", "-x,-y,-z", "-x,-y,z"],
                4,
                23,
            ),
            (PRISM, &["R", "-y,x-y,z", "y,x,-z+1/2", "-x,-y,-z"], 3, 5),
        ] {
            let own = phase(cell, generators);
            let text = symmetry(&own).unwrap();
            assert!(text.starts_with(&format!("LATT {latt}\n")), "{text}");
            assert_eq!(text.lines().count(), 1 + lines, "{text}");
            let [a, b, c, alpha, beta, gamma] = own.cell();
            let file = folder.join("g.ins");
            let whole = format!(
                "TITL\nCELL 1 {a} {b} {c} {alpha} {beta} {gamma}\nZERR 1 0 0 0 0 0 0\n{text}\
                 SFAC C\nUNIT 1\nFVAR 1\nC1 1 0.11 0.23 0.37 11 0.05\nHKLF 4\nEND\n"
            );
            std::fs::write(&file, whole).unwrap();
            let read = crate::pcr::structure("g", &file).unwrap().phase;
            let [mut found, mut expected] =
                [&read, &own].map(|phase| phase.space_group().operations().to_vec());
            found.sort();
            expected.sort();
            assert_eq!(found, expected, "{text}");
        }
        std::fs::remove_dir_all(&folder).unwrap();
    }

    #[test]
    fn what_latt_cannot_say_is_refused() {
        let off = phase(CUBE, &["-x+1/2,-y,-z"]);
        assert!(symmetry(&off).unwrap_err().contains("none at the origin"));
        let halved = phase(CUBE, &["x+1/2,y,z"]);
        assert!(symmetry(&halved).unwrap_err().contains("braggfit axes"));
    }

    #[test]
    fn the_formula_stands_for_atoms_that_are_not_known() {
        let bare = |formula: &str| {
            let cif = format!("{EDGES} {CUBE}\n{formula}_space_group_name_H-M_alt 'P 1'\n");
            Phase::from_cif_text("g", cif.into())
        };
        let own = bare("_chemical_formula_sum 'Pb S O4'\n_cell_formula_units_Z 4\n").unwrap();
        let text = contents(&own, X_RAYS).unwrap();
        assert_eq!(text, "SFAC Pb\nSFAC S\nSFAC O\nUNIT 4 4 16\n");
        let error = contents(&bare("").unwrap(), X_RAYS).unwrap_err();
        assert!(error.contains("neither atoms"), "{error}");
        let text = contents(&own, Radiation::Neutron).unwrap();
        assert!(text.contains(" 9.4024 0 0.0000 0 "), "{text}");
        assert!(contents(&own, Radiation::Electron).is_err());
        let own = bare("_chemical_formula_sum 'H2 D6 O4'\n_cell_formula_units_Z 1\n").unwrap();
        let text = contents(&own, Radiation::Neutron).unwrap();
        for own in [
            "SFAC H 0 0 0 0 0 0 0 0 -3.74",
            " 6.6681 0 0.0000 0 0.31 2.014",
        ] {
            assert!(text.contains(own), "{text}");
        }
    }
}
