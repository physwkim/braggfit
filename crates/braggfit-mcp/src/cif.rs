use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::sync::Arc;

use braggfit_engine::{IntensityList, Phase, Radiation, identity_first};
use phasesmith_crystallography::{Rational, SymmetryOperation, UnitCell};
use phasesmith_io::space_group_settings_for_cell;

use braggfit_project::axis::Axis;
use braggfit_project::bragg::partition;
pub use braggfit_project::numbers::with_esd;
use braggfit_project::numbers::{number, rounded};
use braggfit_project::{Method, Snapshot, mirror, read_cif};

pub(crate) const CELL: [(&str, &str); 6] = [
    ("length_a", "a"),
    ("length_b", "b"),
    ("length_c", "c"),
    ("angle_alpha", "alpha"),
    ("angle_beta", "beta"),
    ("angle_gamma", "gamma"),
];
pub(crate) const TENSOR: [&str; 6] = ["11", "22", "33", "23", "13", "12"];

/// Values with the names that `esd` takes. Those equal by symmetry are written the same.
pub(crate) fn tied(
    named: &[(&str, f64)],
    esd: impl Fn(&str) -> Option<f64>,
    least: i32,
) -> Vec<String> {
    (named.iter())
        .map(|(name, value)| {
            let equal = named.iter().filter(|(_, other)| other == value);
            let shared = || equal.clone().find_map(|(name, _)| esd(name));
            rounded(*value, esd(name).or_else(shared), least)
        })
        .collect()
}

/// As `x+1/2,-y,z`.
pub fn operation_text(operation: SymmetryOperation) -> String {
    let translation = operation.translation();
    written(
        operation.rotation(),
        translation.map(|own: Rational| (own.numerator(), own.denominator())),
    )
}

/// With numerators and denominators of the translation.
pub(crate) fn written(rotation: [[i32; 3]; 3], translation: [(i64, i64); 3]) -> String {
    let fraction = |(numerator, denominator): (i64, i64)| match numerator {
        0 => String::new(),
        _ => format!("+{numerator}/{denominator}"),
    };
    let row = |row: [i32; 3], translation: (i64, i64)| {
        let mut text = String::new();
        for (factor, axis) in row.into_iter().zip(["x", "y", "z"]) {
            match factor {
                0 => {}
                1 if text.is_empty() => text.push_str(axis),
                1 => text.extend(["+", axis]),
                -1 => text.extend(["-", axis]),
                _ => {
                    let _ = write!(text, "{factor:+}*{axis}");
                }
            }
        }
        text + &fraction(translation)
    };
    [0, 1, 2]
        .map(|i| row(rotation[i], translation[i]))
        .join(",")
}

pub(crate) fn quoted(text: &str) -> String {
    let plain = |c: char| c.is_ascii_alphanumeric() || "+-./".contains(c);
    if !text.is_empty() && text.chars().all(plain) {
        text.to_owned()
    } else if text.contains('\'') {
        format!("\"{text}\"")
    } else {
        format!("'{text}'")
    }
}

pub(crate) fn data_name(name: &str) -> String {
    (name.chars())
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect()
}

/// `Mn` of `mn3+`.
pub(crate) fn element(text: &str) -> String {
    let letters = text.chars().take_while(char::is_ascii_alphabetic);
    let mut own = letters.collect::<String>().to_ascii_lowercase();
    if let Some(first) = own.get_mut(..1) {
        first.make_ascii_uppercase();
    }
    own
}

/// By Hill, J. Am. Chem. Soc. 22 (1900) 478: carbon and hydrogen first, else by the alphabet.
pub(crate) fn formula(phase: &Phase, units: f64) -> Result<Option<String>, String> {
    let mut all: BTreeMap<String, f64> = BTreeMap::new();
    for (site, made) in phase.sites().iter().zip(orbits(phase)?) {
        *all.entry(element(&site.element)).or_default() += site.occupancy * made as f64 / units;
    }
    let carbon = all.contains_key("C");
    let mut all: Vec<_> = all.into_iter().filter(|(_, count)| *count > 0.0).collect();
    all.sort_by_key(|(name, _)| match name.as_str() {
        "C" => 0,
        "H" if carbon => 1,
        _ => 2,
    });
    let texts = all.iter().map(|(name, count)| {
        let count = (count * 1.0e4).round() / 1.0e4;
        match count == 1.0 {
            true => name.clone(),
            false => format!("{name}{}", number(count)),
        }
    });
    let text = texts.collect::<Vec<_>>().join(" ");
    Ok(Some(text).filter(|text| !text.is_empty()))
}

/// Of the crystal, beside the cell and the atoms.
pub(crate) struct Facts {
    /// Å³
    pub volume: f64,
    /// Formula units in the cell and what one is.
    pub formula: Option<(u32, String)>,
    pub number: Option<i32>,
    pub symbol: Option<String>,
}

impl Facts {
    pub fn of(phase: &Phase) -> Result<Self, String> {
        let mut read = read_cif(phase)?;
        let mut given = |name: &str| read.metadata.remove(name);
        let [a, b, c, alpha, beta, gamma] = phase.cell();
        let cell = UnitCell {
            a_angstrom: a,
            b_angstrom: b,
            c_angstrom: c,
            alpha_deg: alpha,
            beta_deg: beta,
            gamma_deg: gamma,
        };
        let geometry = cell.geometry().map_err(|error| error.to_string())?;
        let units = given("formula_units_per_cell").and_then(|own| own.trim().parse::<u32>().ok());
        let formula = match units.filter(|own| *own > 0) {
            Some(units) => formula(phase, f64::from(units))?.map(|own| (units, own)),
            None => None,
        };
        let own_symmetry = phase.symmetry().is_empty();
        let settings = space_group_settings_for_cell(cell).map_err(|error| error.to_string())?;
        let operations = phase.space_group().operations();
        let same = |other: &[SymmetryOperation]| {
            other.len() == operations.len() && other.iter().all(|own| operations.contains(own))
        };
        let found = (settings.iter()).find(|own| same(own.space_group.operations()));
        let number = match found {
            Some(found) => Some(found.number),
            None => given("space_group_number")
                .filter(|_| own_symmetry)
                .and_then(|own| own.trim().parse().ok()),
        };
        Ok(Self {
            volume: geometry.volume_angstrom3,
            formula,
            number,
            symbol: given("space_group_hm").filter(|_| own_symmetry),
        })
    }

    fn text(&self, volume_esd: Option<f64>) -> String {
        let volume = rounded(self.volume, volume_esd, 0);
        let mut text = format!("_cell_volume {volume}\n");
        if let Some((units, formula)) = &self.formula {
            let _ = writeln!(text, "_cell_formula_units_Z {units}");
            let _ = writeln!(text, "_chemical_formula_sum '{formula}'");
        }
        if let Some(number) = self.number {
            let _ = writeln!(text, "_space_group_IT_number {number}");
        }
        if let Some(symbol) = &self.symbol {
            let _ = writeln!(text, "_space_group_name_H-M_alt {}", quoted(symbol));
        }
        text
    }
}

/// The radiation of `pattern` and how the model agrees with it, `phase` with its share. By the
/// core dictionary of the IUCr and, for the profile, the powder dictionary.
pub(crate) fn measurement(
    snapshot: &Snapshot,
    pattern: &str,
    phase: Option<&str>,
) -> Result<String, String> {
    let members = &snapshot.experiment.patterns;
    let index = (members.iter().position(|member| member.name == pattern))
        .ok_or_else(|| format!("there is no pattern {pattern}"))?;
    let setup = &members[index].setup;
    let axis = Axis::of(setup);
    let probe = match setup.radiation {
        Radiation::XRay { .. } => "x-ray",
        Radiation::Neutron => "neutron",
        Radiation::Electron => "electron",
    };
    let mut text = format!("_diffrn_radiation_probe {probe}\n");
    let lines = match axis {
        Axis::Angle | Axis::Number => mirror::lines(snapshot, pattern),
        Axis::Time | Axis::Energy | Axis::Distance => Vec::new(),
    };
    let esd = |line: usize| {
        let of = if members.len() == 1 {
            "pattern"
        } else {
            pattern
        };
        let name = match line {
            0 => format!("{of}/wavelength"),
            _ => format!("{of}/wavelength{}", line + 1),
        };
        let (_, report) = snapshot.refined()?;
        report.values.iter().find(|own| own.name == name)?.esd
    };
    let list = IntensityList::of(setup);
    let is_white =
        list.is_some_and(|list| (list.observations.iter().flatten()).any(|own| own.beam.is_some()));
    match &lines[..] {
        [] => {}
        _ if is_white => text += "_diffrn_radiation_wavelength .\n",
        [line] => {
            let value = rounded(line.wavelength, esd(0), 0);
            let _ = writeln!(text, "_diffrn_radiation_wavelength {value}");
        }
        [first, ..] => {
            text += "loop_\n_diffrn_radiation_wavelength_id\n_diffrn_radiation_wavelength\n\
                     _diffrn_radiation_wavelength_wt\n";
            for (i, line) in lines.iter().enumerate() {
                let value = rounded(line.wavelength, esd(i), 0);
                let _ = writeln!(
                    text,
                    "{} {value} {}",
                    i + 1,
                    number(line.weight / first.weight)
                );
            }
        }
    }
    let Some((_, report)) = snapshot.refined() else {
        return Ok(text);
    };
    let mut item = |name: &str, value: f64| {
        if value.is_finite() {
            let _ = writeln!(text, "{name} {value:.4}");
        }
    };
    if let Some(own) = report.patterns.iter().find(|own| own.name == pattern) {
        let factors = own.factors;
        match IntensityList::of(setup) {
            None => {
                item("_pd_proc_ls_prof_R_factor", factors.rp);
                item("_pd_proc_ls_prof_wR_factor", factors.rwp);
                item("_pd_proc_ls_prof_wR_expected", factors.rexp);
            }
            Some(list) if list.flipping.is_none() => item("_refine_ls_R_I_factor", factors.rp),
            Some(_) => {}
        }
        item("_refine_ls_goodness_of_fit_all", factors.chi2.sqrt());
    }
    if let Some(phase) = phase {
        let found = agreement(snapshot, pattern)?;
        let own = found.iter().find(|own| own.phase == phase);
        text += &own.map_or(String::new(), Agreement::items);
    }
    Ok(text)
}

/// Of a phase with a pattern.
pub(crate) struct Agreement {
    pub phase: String,
    bragg: Option<f64>,
    structure_factor: Option<f64>,
}

impl Agreement {
    pub fn items(&self) -> String {
        let all = [
            ("_refine_ls_R_I_factor", self.bragg),
            ("_refine_ls_R_factor_all", self.structure_factor),
        ];
        let known = all.into_iter().filter_map(|(name, value)| {
            let value = value.filter(|value| value.is_finite())?;
            Some(format!("{name} {value:.4}\n"))
        });
        known.collect()
    }
}

/// Of the phases whose intensities a Rietveld refinement calculated.
pub(crate) fn agreement(snapshot: &Snapshot, pattern: &str) -> Result<Vec<Agreement>, String> {
    let Some((Method::Rietveld, _)) = snapshot.refined() else {
        return Ok(Vec::new());
    };
    let found = partition(
        &snapshot.experiment,
        &snapshot.params,
        Method::Rietveld,
        snapshot.extracted(),
    )?;
    let members = &snapshot.experiment.patterns;
    let index = members.iter().position(|member| member.name == pattern);
    let phases = index.and_then(|index| found.into_iter().nth(index));
    let phases = phases.map_or_else(Vec::new, |own| own.phases);
    let own = phases.into_iter().map(|fit| Agreement {
        phase: fit.phase.to_string(),
        bragg: fit.bragg,
        structure_factor: fit.structure_factor,
    });
    Ok(own.collect())
}

fn block(phase: &Phase, crystal: &str, esd: &impl Fn(&str) -> Option<f64>, least: i32) -> String {
    let mut text = format!("data_{}\n", data_name(&phase.name));
    let cell = phase.cell();
    for part in [0..3, 3..6] {
        let named: Vec<_> = part.clone().map(|i| (CELL[i].1, cell[i])).collect();
        for (i, value) in part.zip(tied(&named, esd, least)) {
            let _ = writeln!(text, "_cell_{} {value}", CELL[i].0);
        }
    }
    text += crystal;
    text += "loop_\n_space_group_symop_operation_xyz\n";
    for operation in identity_first(phase.space_group()) {
        let _ = writeln!(text, "'{}'", operation_text(operation));
    }
    let sites = phase.sites();
    if !sites.is_empty() {
        text += "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
                 _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
                 _atom_site_U_iso_or_equiv\n_atom_site_adp_type\n";
    }
    for site in &sites {
        let own = |name: &str| esd(&format!("{}/{name}", site.label.replace('/', "_")));
        let [x, y, z] = site.xyz;
        let xyz = tied(&[("x", x), ("y", y), ("z", z)], own, least).join(" ");
        let u = (site.u_iso).map_or_else(|| ".".to_owned(), |u| with_esd(u, own("uiso")));
        let _ = writeln!(
            text,
            "{} {} {xyz} {} {u} {}",
            quoted(&site.label),
            quoted(&site.element),
            with_esd(site.occupancy, own("occ")),
            if site.u_aniso.is_some() {
                "Uani"
            } else {
                "Uiso"
            },
        );
    }
    if sites.iter().any(|site| site.u_aniso.is_some()) {
        text += "loop_\n_atom_site_aniso_label\n";
        for index in TENSOR {
            let _ = writeln!(text, "_atom_site_aniso_U_{index}");
        }
    }
    for site in &sites {
        let Some(tensor) = site.u_aniso else {
            continue;
        };
        let own = |index: &str| esd(&format!("{}/u{index}", site.label.replace('/', "_")));
        let named: Vec<_> = TENSOR.into_iter().zip(tensor).collect();
        let values = tied(&named, own, least).join(" ");
        let _ = writeln!(text, "{} {values}", quoted(&site.label));
    }
    text
}

/// How many positions the operations make of each site.
pub(crate) fn orbits(phase: &Phase) -> Result<Vec<usize>, String> {
    let group = phase.space_group();
    (phase.sites().iter())
        .map(|site| {
            let made = group.expand_sites(&[site.xyz], 1e-6);
            made.map(|made| made.fractional_xyz.len())
                .map_err(|error| error.to_string())
        })
        .collect()
}

/// The Hermann-Mauguin symbol in the CIF, which says nothing of a symmetry given instead.
fn symbol(phase: &Phase) -> Result<Option<String>, String> {
    if !phase.symmetry().is_empty() {
        return Ok(None);
    }
    let mut read = read_cif(phase)?;
    Ok(read.metadata.remove("space_group_hm"))
}

/// Such as `P m -3 m, 48 operations`.
pub fn space_group(phase: &Phase) -> String {
    let count = match phase.space_group().operations().len() {
        1 => "1 operation".to_owned(),
        count => format!("{count} operations"),
    };
    match symbol(phase) {
        Ok(Some(symbol)) => format!("{symbol}, {count}"),
        _ => count,
    }
}

/// `esd` takes the name of a parameter within the phase, such as `a` or `La/uiso`, `volume_esd`
/// is that of the volume of the cell. Rounding may
/// move an atom at x, 2x off its special position; all digits are written then.
pub fn write(
    phase: &Phase,
    volume_esd: Option<f64>,
    esd: impl Fn(&str) -> Option<f64>,
) -> Result<String, String> {
    let (crystal, before) = (Facts::of(phase)?.text(volume_esd), orbits(phase)?);
    let mut problem = "atoms leave their special positions".to_owned();
    for least in [0, 12] {
        let text = block(phase, &crystal, &esd, least);
        match Phase::from_cif_text(&phase.name, Arc::from(text.as_str())) {
            Ok(written) if orbits(&written)? == before => return Ok(text),
            Ok(_) => {}
            Err(error) => problem = error.to_string(),
        }
    }
    Err(format!("the CIF would not be readable: {problem}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn written(group: &str, cell: &str, site: &str) -> String {
        let text = format!(
            "data_t\n_cell_length_a 4.1569459705\n_cell_length_b 4.1569459705\n{cell}\n\
             _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
             _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
             _atom_site_fract_z\n_atom_site_U_iso_or_equiv\nB B {site} 0.005\n"
        );
        let phase = Phase::from_cif_text("t", Arc::from(text)).unwrap();
        let esd = |name: &str| match name {
            "a" => Some(2.6e-6),
            "B/x" => Some(4e-4),
            _ => None,
        };
        write(&phase, None, esd).unwrap()
    }

    #[test]
    fn the_identity_is_the_first_of_the_operations() {
        for group in ["F m -3 m", "P 21 21 21", "R -3 m", "I a -3"] {
            let angle = if group.starts_with('R') { 120 } else { 90 };
            let cell = format!(
                "_cell_length_c 4.1569459705\n_cell_angle_alpha 90\n_cell_angle_beta 90\n\
                 _cell_angle_gamma {angle}"
            );
            let text = written(group, &cell, "0 0 0");
            let (_, list) = text.split_once("_operation_xyz\n").unwrap();
            assert!(list.starts_with("'x,y,z'\n"), "{group}: {text}");
            assert_eq!(list.matches("'x,y,z'\n").count(), 1, "{group}");
        }
    }

    #[test]
    fn the_crystal_has_its_volume_formula_and_the_number_of_its_group() {
        let given = include_str!("../../braggfit-engine/tests/data/corundum.cif");
        let items = |text: &str, operations: Vec<String>| {
            let mut phase = Phase::from_cif_text("t", Arc::from(text)).unwrap();
            phase.set_symmetry(&operations).unwrap();
            write(&phase, Some(0.03), |_| None).unwrap()
        };
        let known = format!("_cell_formula_units_Z 6\n{given}").replacen("data_corundum\n", "", 1);
        let text = items(&format!("data_corundum\n{known}"), Vec::new());
        // 4.7592² · 12.992 · sin 120°
        for item in [
            "_cell_volume 254.84(3)\n",
            "_cell_formula_units_Z 6\n_chemical_formula_sum 'Al2 O3'\n",
            "_space_group_IT_number 167\n_space_group_name_H-M_alt 'R -3 c'\n",
        ] {
            assert!(text.contains(item), "{item}: {text}");
        }
        assert!(!items(given, Vec::new()).contains("_formula_"));

        let given = include_str!("../../braggfit-engine/tests/data/general.cif");
        let text = items(given, vec!["-x,-y,z+1/2".into()]);
        assert!(text.contains("_space_group_IT_number 4\n"), "{text}");
        assert!(!text.contains("H-M_alt"), "{text}");
    }

    #[test]
    fn what_symmetry_ties_stays_tied() {
        let cubic = "_cell_length_c 4.1569459705\n_cell_angle_alpha 90\n_cell_angle_beta 90\n\
                     _cell_angle_gamma 90";
        let text = written("P m -3 m", cubic, "0.19768127 0.19768127 0.19768127");
        for axis in ["a", "b", "c"] {
            assert!(
                text.contains(&format!("_cell_length_{axis} 4.156946(3)\n")),
                "{text}"
            );
        }
        assert!(
            text.contains("B B 0.1977(4) 0.1977(4) 0.1977(4) "),
            "{text}"
        );

        let hexagonal = "_cell_length_c 6.1\n_cell_angle_alpha 90\n_cell_angle_beta 90\n\
                         _cell_angle_gamma 120";
        let text = written("P 6/m m m", hexagonal, "0.19768127 0.39536254 0");
        assert!(
            text.contains("B B 0.197681270000(400000000) 0.39536254 0 "),
            "{text}"
        );
    }
}
