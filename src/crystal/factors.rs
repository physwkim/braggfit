//! Structure factors by direct summation over the atoms of the cell.

use std::f64::consts::{PI, TAU};
use std::fmt::{Result as Written, Write};

use crate::engine::{
    DEFAULT_U_ISO, TabulatedLength, anomalous_factors, form_factor, read_filled, setting_symbol,
    tabulated_length,
};
use phasesmith_crystallography::PreparedXrayScattering;
use phasesmith_io::CifAtomSite;
use serde::Serialize;

use crate::crystal::calculate::{Radiation, plain, two_theta};
use crate::crystal::geometry::{Position, families, position, refused};
use crate::crystal::lattice::{inverse, length, metric};
use crate::crystal::{CrystalError, Hkl, refuse};

/// F = Σ f exp(2πi h·x) over the cell, with the origin of the structure.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Factor {
    pub hkl: Hkl,
    #[serde(flatten)]
    pub position: Position,
    /// Friedel mates counted.
    pub multiplicity: usize,
    pub real: f64,
    pub imaginary: f64,
    pub amplitude: f64,
    /// Degrees; without meaning where the amplitude is zero.
    pub phase: f64,
    pub squared: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Factors {
    pub structure: String,
    pub cell: [f64; 6],
    pub radiation: Radiation,
    /// What F is in.
    pub unit: &'static str,
    pub reflections: Vec<Factor>,
    pub warnings: Vec<String>,
}

/// What an atom at rest scatters: the length, or a form factor by its place in the table with
/// f′ and f″.
struct Scatterers {
    lengths: Vec<[f64; 2]>,
    form: Option<PreparedXrayScattering>,
}

impl Scatterers {
    fn new(
        sites: &[CifAtomSite],
        radiation: Radiation,
        wavelength: Option<f64>,
        warnings: &mut Vec<String>,
    ) -> Result<Self, CrystalError> {
        let mut warn = |text: String| {
            if !warnings.contains(&text) {
                warnings.push(text);
            }
        };
        let mut lengths = Vec::new();
        let mut species = Vec::new();
        for site in sites {
            let element = &site.element_symbol;
            if radiation == Radiation::Neutron {
                lengths.push(match tabulated_length(element, site.isotope) {
                    TabulatedLength::Agreed(own) => [own, 0.0],
                    TabulatedLength::Disputed(own, reason) => {
                        warn(reason);
                        [own, 0.0]
                    }
                    TabulatedLength::Refused(reason) => return refuse(reason),
                });
                continue;
            }
            species.push(form_factor(element, site.charge).unwrap_or_else(|| {
                warn(format!(
                    "the table has no form factor for {}; that of neutral {element} is used",
                    site.type_symbol
                ));
                element.clone()
            }));
            lengths.push(match wavelength {
                Some(wavelength) => {
                    let (own, edge) = anomalous_factors(element, wavelength).map_err(refused)?;
                    if let Some(edge) = edge {
                        warn(format!(
                            "{wavelength} Å is near the absorption edge of {element} at {edge:.4} Å, \
                             where the bonds change f′ and f″"
                        ));
                    }
                    own
                }
                None => [0.0; 2],
            });
        }
        let form = (radiation == Radiation::Xray)
            .then(|| PreparedXrayScattering::new(species))
            .transpose()
            .map_err(refused)?;
        Ok(Self { lengths, form })
    }

    /// Real and imaginary part by site.
    fn at(&self, s: f64) -> Result<Vec<[f64; 2]>, CrystalError> {
        let mut own = self.lengths.clone();
        if let Some(form) = &self.form {
            let batch = form.evaluate(&[s]).map_err(refused)?;
            for (own, form) in own.iter_mut().zip(&batch.real) {
                own[0] += form;
            }
        }
        Ok(own)
    }
}

pub fn factors(
    cif: &str,
    radiation: Radiation,
    wavelength: Option<f64>,
    hkl: &[Hkl],
    d_min: Option<f64>,
) -> Result<Factors, CrystalError> {
    /// Fraction of an edge within which images are one atom, as elsewhere.
    const SAME: f64 = 1.0e-4;
    let read = read_filled(cif).map_err(refused)?;
    let structure = read.structure;
    let (sites, group) = (&structure.sites, &structure.space_group);
    if sites.is_empty() {
        return refuse("the structure has no atoms");
    }
    let own = structure.cell;
    let cell = [
        own.a_angstrom,
        own.b_angstrom,
        own.c_angstrom,
        own.alpha_deg,
        own.beta_deg,
        own.gamma_deg,
    ];
    let metric = metric(cell)?;
    let reciprocal = inverse(&metric);
    let hkl = match d_min {
        Some(d_min) => families(&metric, group, d_min)?,
        None => hkl.to_vec(),
    };
    let mut warnings = read.notes;
    let scatterers = Scatterers::new(sites, radiation, wavelength, &mut warnings)?;
    let positions: Vec<[f64; 3]> = sites.iter().map(|own| own.fractional_xyz).collect();
    let atoms = group.expand_sites(&positions, SAME).map_err(refused)?;
    let axes = [0, 1, 2].map(|i| reciprocal[i][i].sqrt());

    // exp(−2π² Σ hᵢhⱼ a*ᵢa*ⱼ Uᵢⱼ), with the indices turned instead of the tensor.
    let damping = |site: &CifAtomSite, rotation: [[i32; 3]; 3], hkl: Hkl, s: f64| {
        let Some(own) = &site.anisotropic_displacement else {
            return (-8.0 * PI * PI * site.u_iso_angstrom2.unwrap_or(DEFAULT_U_ISO) * s * s).exp();
        };
        let turned: [f64; 3] = std::array::from_fn(|j| {
            let own: i32 = (0..3).map(|i| hkl[i] * rotation[i][j]).sum();
            f64::from(own) * axes[j]
        });
        let [h, k, l] = turned;
        let [u11, u22, u33, u23, u13, u12] = own.u_cif_angstrom2;
        let sum = h * h * u11 + k * k * u22 + l * l * u33;
        (-2.0 * PI * PI * (sum + 2.0 * (k * l * u23 + h * l * u13 + h * k * u12))).exp()
    };
    let one = |hkl: Hkl| -> Result<Factor, CrystalError> {
        let inverse_d = length(&reciprocal, hkl.map(f64::from));
        if inverse_d == 0.0 {
            return refuse("0 0 0 is no reflection");
        }
        let position = position(1.0 / inverse_d, wavelength)?;
        let scattered = scatterers.at(position.s)?;
        let [mut real, mut imaginary] = [0.0; 2];
        let expanded = (atoms.fractional_xyz.iter())
            .zip(&atoms.source_site)
            .zip(&atoms.representative_rotation);
        for ((x, &site), &rotation) in expanded {
            let source = &sites[site];
            let weight = source.occupancy * damping(source, rotation, hkl, position.s);
            let turn = TAU * (0..3).map(|i| f64::from(hkl[i]) * x[i]).sum::<f64>();
            let (sine, cosine) = turn.sin_cos();
            let [f, g] = scattered[site];
            real += weight * (f * cosine - g * sine);
            imaginary += weight * (f * sine + g * cosine);
        }
        let family = group.reflection_family(hkl, true).map_err(refused)?;
        Ok(Factor {
            hkl,
            position,
            multiplicity: family.multiplicity,
            real,
            imaginary,
            amplitude: real.hypot(imaginary),
            phase: imaginary.atan2(real).to_degrees(),
            squared: real * real + imaginary * imaginary,
        })
    };
    let symbol = structure.metadata.get("space_group_name_h_m_alt").cloned();
    let known = phasesmith_io::space_group_settings_for_cell(own).unwrap_or_default();
    let known = known.iter().find(|own| own.space_group == *group);
    let symbol = known.map(setting_symbol).or(symbol).unwrap_or_default();
    Ok(Factors {
        structure: format!("{} {symbol}", structure.name).trim().to_owned(),
        cell,
        radiation,
        unit: match radiation {
            Radiation::Xray => "electrons",
            Radiation::Neutron => "fm",
        },
        reflections: hkl.into_iter().map(one).collect::<Result<_, _>>()?,
        warnings,
    })
}

impl Factors {
    pub fn write(&self, text: &mut String) -> Written {
        writeln!(text, "{}, F in {}", self.structure, self.unit)?;
        writeln!(
            text,
            "\n{:<12} {:>9} {:>9} {:>4} {:>11} {:>11} {:>11} {:>9} {:>13}",
            "h k l", "d (Å)", "2θ (°)", "mult", "A", "B", "|F|", "phase", "|F|²"
        )?;
        for own in &self.reflections {
            writeln!(
                text,
                "{:<12} {:>9.5} {:>9} {:>4} {:>11.4} {:>11.4} {:>11.4} {:>9.2} {:>13.4}",
                plain(own.hkl.map(f64::from)),
                own.position.d,
                two_theta(own.position.two_theta),
                own.multiplicity,
                own.real,
                own.imaginary,
                own.amplitude,
                own.phase,
                own.squared
            )?;
        }
        for own in &self.warnings {
            writeln!(text, "warning: {own}")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::engine::TabulatedLength::Agreed;
    use phasesmith_crystallography::{StructureFactorBatchView, calculate_structure_factor_values};

    use super::*;

    fn cif(cell: [f64; 6], hall: &str, atoms: &str) -> String {
        let [a, b, c, alpha, beta, gamma] = cell;
        format!(
            "data_own\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
             _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
             _space_group_name_Hall '{hall}'\n{atoms}\n"
        )
    }

    const SITES: &str = "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
                         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
                         _atom_site_U_iso_or_equiv\n";
    const SALT: [f64; 6] = [5.64, 5.64, 5.64, 90.0, 90.0, 90.0];

    fn length_of(element: &str) -> f64 {
        let Agreed(own) = tabulated_length(element, None) else {
            panic!("{element} has a length")
        };
        own
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1.0e-6 * (1.0 + b.abs()), "{a} is not {b}");
    }

    /// F = 4 (Na ± Cl) of all even and all odd indices.
    #[test]
    fn rock_salt_by_hand() {
        let atoms = format!("{SITES}Na Na 0 0 0 0.5 0.01\nCl Cl 0.5 0.5 0.5 1 0.02\n");
        let text = cif(SALT, "-F 4 2 3", &atoms);
        let asked = [[1, 1, 1], [2, 0, 0], [1, 0, 0]];
        let own = factors(&text, Radiation::Neutron, Some(1.5), &asked, None).unwrap();
        for (own, sign) in own.reflections.iter().zip([-1.0, 1.0]) {
            let damp = |u: f64| (-8.0 * PI * PI * u * own.position.s.powi(2)).exp();
            let sodium = 0.5 * length_of("Na") * damp(0.01);
            let chlorine = length_of("Cl") * damp(0.02);
            close(own.real, 4.0 * (sodium + sign * chlorine));
            close(own.imaginary, 0.0);
            close(own.squared, own.amplitude.powi(2));
        }
        assert_eq!(own.reflections[1].multiplicity, 6);
        close(own.reflections[2].amplitude, 0.0);
        let all = factors(&text, Radiation::Neutron, None, &[], Some(2.0)).unwrap();
        let all: Vec<Hkl> = all.reflections.iter().map(|own| own.hkl).collect();
        assert_eq!(all, [[1, 1, 1], [2, 0, 0]]);
    }

    #[test]
    fn an_atom_without_a_displacement_has_that_of_a_phase() {
        let sites = |u: &str| format!("{SITES}Na Na 0 0 0 1 {u}\nCl Cl 0.5 0.5 0.5 1 0.02\n");
        let of = |u| {
            let text = cif(SALT, "-F 4 2 3", &sites(u));
            factors(&text, Radiation::Xray, None, &[[4, 4, 2]], None).unwrap()
        };
        let (bare, given) = (of("?"), of(&crate::engine::DEFAULT_U_ISO.to_string()));
        close(bare.reflections[0].real, given.reflections[0].real);
        assert!(given.warnings.is_empty(), "{:?}", given.warnings);
        let told = "the CIF gives no displacement: U = 0.005 Å² is put in its place (Na)";
        assert_eq!(bare.warnings, [told]);
    }

    /// F(111) = 4 (f(Zn) − i f(S)), so that the squares of the mates differ by 64 (f f″ − f″ f).
    #[test]
    fn friedel_mates_of_zinc_blende() {
        let atoms = format!("{SITES}Zn Zn 0 0 0 1 0\nS S 0.25 0.25 0.25 1 0\n");
        let text = cif([5.41, 5.41, 5.41, 90.0, 90.0, 90.0], "F -4 2 3", &atoms);
        let mates = [[1, 1, 1], [-1, -1, -1]];
        let own = factors(&text, Radiation::Xray, Some(1.0), &mates, None).unwrap();
        let s = own.reflections[0].position.s;
        let at = |element: &str| {
            let rest = PreparedXrayScattering::new(vec![element.to_owned()]).unwrap();
            let [f1, f2] = anomalous_factors(element, 1.0).unwrap().0;
            [rest.evaluate(&[s]).unwrap().real[0] + f1, f2]
        };
        let ([zinc, zinc2], [sulfur, sulfur2]) = (at("Zn"), at("S"));
        let [plus, minus] = [0, 1].map(|i| own.reflections[i].squared);
        close(plus - minus, 64.0 * (zinc * sulfur2 - zinc2 * sulfur));
        let still = factors(&text, Radiation::Xray, None, &mates, None).unwrap();
        close(still.reflections[0].squared, still.reflections[1].squared);
        close(still.reflections[0].phase, -still.reflections[1].phase);
    }

    /// Against the general sum of the refinement, for tensors in a group without an inversion.
    #[test]
    fn tensors_turn_with_their_atoms() {
        let atoms = format!(
            "{SITES}Si Si 0.47 0 0.6666666666667 1 0.01\nO O 0.41 0.27 0.78 1 0.02\n\
             loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n\
             _atom_site_aniso_U_33\n_atom_site_aniso_U_23\n_atom_site_aniso_U_13\n\
             _atom_site_aniso_U_12\nO 0.02 0.03 0.015 -0.004 0.006 0.012\n"
        );
        let text = cif([4.91, 4.91, 5.40, 90.0, 90.0, 120.0], "P 32 2\"", &atoms);
        let hkl = [[1, 0, 1], [0, 1, 1], [2, -1, 3], [1, 2, -4], [3, 1, 2]];
        let own = factors(&text, Radiation::Neutron, None, &hkl, None).unwrap();

        let read = read_filled(&text).unwrap();
        let structure = read.structure;
        assert_eq!(structure.sites[1].fractional_xyz, [0.41, 0.27, 0.78]);
        let xyz: Vec<_> = structure
            .sites
            .iter()
            .map(|own| own.fractional_xyz)
            .collect();
        let general = calculate_structure_factor_values(
            structure.cell,
            &structure.space_group,
            StructureFactorBatchView {
                hkl: &hkl,
                multiplicity: &[1; 5],
                fractional_xyz: &xyz,
                occupancy: &[1.0; 2],
                u_iso_angstrom2: &[0.01, 0.0],
                anisotropic_mask: &[false, true],
                u_aniso_cif_angstrom2: &[[0.0; 6], [0.02, 0.03, 0.015, -0.004, 0.006, 0.012]],
                scattering_real: &[length_of("Si"), length_of("O")].repeat(5),
                scattering_imag: &[0.0; 10],
                d_scattering_real_d_s: &[0.0; 10],
                d_scattering_imag_d_s: &[0.0; 10],
                correction: &[1.0; 5],
                d_correction_d_q_squared: &[0.0; 5],
                scale: 1.0,
                coordinate_tolerance: 1.0e-4,
            },
        )
        .unwrap();
        for (i, own) in own.reflections.iter().enumerate() {
            close(own.real, general.f_real[i]);
            close(own.imaginary, general.f_imag[i]);
        }
    }

    #[test]
    fn what_cannot_be_summed_is_refused() {
        let text = cif(SALT, "-F 4 2 3", &format!("{SITES}Cd Cd 0 0 0 1 0\n"));
        assert!(factors(&text, Radiation::Neutron, None, &[[1, 1, 1]], None).is_err());
        assert!(factors(&text, Radiation::Xray, None, &[[0; 3]], None).is_err());
        assert!(factors(&text, Radiation::Xray, None, &[[1, 1, 1]], None).is_ok());
        assert!(factors("nothing", Radiation::Xray, None, &[[1, 1, 1]], None).is_err());
    }
}
