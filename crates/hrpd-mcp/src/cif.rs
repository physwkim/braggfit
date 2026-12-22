use std::fmt::Write as _;
use std::sync::Arc;

use hrpd_engine::Phase;
use phasesmith_crystallography::{Rational, SpaceGroup};

use crate::curves::read_cif;

const CELL: [(&str, &str); 6] = [
    ("length_a", "a"),
    ("length_b", "b"),
    ("length_c", "c"),
    ("angle_alpha", "alpha"),
    ("angle_beta", "beta"),
    ("angle_gamma", "gamma"),
];
const TENSOR: [&str; 6] = ["11", "22", "33", "23", "13", "12"];

/// `value` with its uncertainty in brackets, to two digits of the uncertainty below 20.
pub fn with_esd(value: f64, esd: Option<f64>) -> String {
    rounded(value, esd, 0)
}

/// With `least` or more decimal places if there is an uncertainty.
fn rounded(value: f64, esd: Option<f64>, least: i32) -> String {
    let Some(esd) = esd.filter(|esd| esd.is_finite() && *esd > 0.0) else {
        return value.to_string();
    };
    let mut places = -(esd.log10().floor() as i32);
    let digits = |places: i32| (esd * 10f64.powi(places)).round();
    if digits(places) < 2.0 || digits(places) >= 10.0 {
        places += 1;
    }
    let places = places.max(least);
    format!("{value:.*}({})", places as usize, digits(places))
}

/// Values with the names that `esd` takes. Those equal by symmetry are written the same.
fn tied(named: &[(&str, f64)], esd: impl Fn(&str) -> Option<f64>, least: i32) -> Vec<String> {
    (named.iter())
        .map(|(name, value)| {
            let equal = named.iter().filter(|(_, other)| other == value);
            let shared = || equal.clone().find_map(|(name, _)| esd(name));
            rounded(*value, esd(name).or_else(shared), least)
        })
        .collect()
}

fn operations(group: &SpaceGroup) -> Vec<String> {
    let fraction = |value: Rational| match value.numerator() {
        0 => String::new(),
        numerator => format!("+{numerator}/{}", value.denominator()),
    };
    let row = |row: [i32; 3], translation: Rational| {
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
    (group.operations().iter())
        .map(|operation| {
            let (rotation, translation) = (operation.rotation(), operation.translation());
            let rows = [0, 1, 2].map(|i| row(rotation[i], translation[i]));
            rows.join(",")
        })
        .collect()
}

fn quoted(text: &str) -> String {
    let plain = |c: char| c.is_ascii_alphanumeric() || "+-./".contains(c);
    if !text.is_empty() && text.chars().all(plain) {
        text.to_owned()
    } else if text.contains('\'') {
        format!("\"{text}\"")
    } else {
        format!("'{text}'")
    }
}

fn block(
    phase: &Phase,
    symbol: Option<&str>,
    esd: &impl Fn(&str) -> Option<f64>,
    least: i32,
) -> String {
    let block: String = (phase.name.chars())
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect();
    let mut text = format!("data_{block}\n");
    let cell = phase.cell();
    for part in [0..3, 3..6] {
        let named: Vec<_> = part.clone().map(|i| (CELL[i].1, cell[i])).collect();
        for (i, value) in part.zip(tied(&named, esd, least)) {
            let _ = writeln!(text, "_cell_{} {value}", CELL[i].0);
        }
    }
    if let Some(symbol) = symbol {
        let _ = writeln!(text, "_space_group_name_H-M_alt {}", quoted(symbol));
    }
    text += "loop_\n_space_group_symop_operation_xyz\n";
    for operation in operations(phase.space_group()) {
        let _ = writeln!(text, "'{operation}'");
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
fn orbits(phase: &Phase) -> Result<Vec<usize>, String> {
    let group = phase.space_group();
    (phase.sites().iter())
        .map(|site| {
            let made = group.expand_sites(&[site.xyz], 1e-6);
            made.map(|made| made.fractional_xyz.len())
                .map_err(|error| error.to_string())
        })
        .collect()
}

/// `esd` takes the name of a parameter within the phase, such as `a` or `La/uiso`. Rounding may
/// move an atom at x, 2x off its special position; all digits are written then.
pub fn write(phase: &Phase, esd: impl Fn(&str) -> Option<f64>) -> Result<String, String> {
    let (read, before) = (read_cif(phase)?, orbits(phase)?);
    let symbol = read.metadata.get("space_group_hm");
    // It names the group of the CIF that was read.
    let symbol = symbol.filter(|_| phase.symmetry().is_empty());
    let mut problem = "atoms leave their special positions".to_owned();
    for least in [0, 12] {
        let text = block(phase, symbol.map(|symbol| &**symbol), &esd, least);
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
        write(&phase, esd).unwrap()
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
