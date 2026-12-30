//! What a formula and a cell or a density tell of a sample.

use std::collections::BTreeMap;
use std::fmt::{Result as Written, Write};

use crate::engine::{TabulatedLength, anomalous_factors, atomic_mass, tabulated_length};
use phasesmith_crystallography::xray_species_metadata;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::geometry::positive;
use crate::crystal::lattice::{determinant, metric};
use crate::crystal::{CrystalError, refuse};

/// u / Å³ in g / cm³
const DENSITY: f64 = 1.660_539_07;
/// Å
const ELECTRON_RADIUS: f64 = 2.817_940_32e-5;
/// Å, of neutrons with 2200 m/s, for which absorption is tabulated.
const THERMAL: f64 = 1.798;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Matter {
    /// `La0.7Sr0.3MnO3`, `Ca(OH)2`; an isotope as `[11B]2O3`, or D.
    pub formula: String,
    /// Formula units in the cell; goes with `cell` or `volume`.
    pub units: Option<f64>,
    pub cell: Option<[f64; 6]>,
    /// Of the cell, Å³.
    pub volume: Option<f64>,
    /// g/cm³, instead of the cell.
    pub density: Option<f64>,
    /// Å; for the absorption.
    pub wavelength: Option<f64>,
    /// What part of the sample is solid: 1 for a crystal, about 0.6 for a powder.
    pub packing: Option<f64>,
    /// mm, that the beam goes through.
    pub thickness: Option<f64>,
    /// mm, of a cylinder.
    pub radius: Option<f64>,
    /// Barn for a formula unit and neutrons of 1.798 Å, from a table of yours: the built-in ones
    /// have no neutron absorption.
    pub neutron_absorption: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Absorption {
    /// cm⁻¹, of the solid.
    pub coefficient: f64,
    /// cm²/g
    pub mass_coefficient: f64,
    /// Through `thickness`, with the packing.
    pub transmission: Option<f64>,
    /// μR of the cylinder, with the packing.
    pub mu_r: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Properties {
    /// Atoms of a formula unit.
    pub atoms: BTreeMap<String, f64>,
    /// g/mol
    pub mass: f64,
    /// Å³ of a formula unit.
    pub volume: f64,
    /// g/cm³
    pub density: f64,
    /// Electrons of the cell, or of a formula unit where `units` is not given.
    pub f000: f64,
    pub xray: Option<Absorption>,
    /// Without scattering, which weakens the beam too.
    pub neutron: Option<Absorption>,
    /// fm, bound and coherent, of a formula unit.
    pub neutron_length: Option<f64>,
    /// 10⁻⁶ Å⁻²
    pub neutron_length_density: Option<f64>,
    pub warnings: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Atom {
    element: String,
    isotope: Option<u32>,
}

impl Atom {
    fn new(symbol: &str, isotope: Option<u32>) -> Result<Self, String> {
        let (element, isotope) = match (symbol, isotope) {
            ("D", None) => ("H", Some(2)),
            ("T", None) => ("H", Some(3)),
            _ => (symbol, isotope),
        };
        match atomic_mass(element) {
            Some(_) => Ok(Self {
                element: element.to_owned(),
                isotope,
            }),
            None => Err(format!("“{symbol}” is no element of the table")),
        }
    }

    /// Of an isotope the mass number, which is nearer than 0.3 % but for deuterium.
    fn mass(&self) -> f64 {
        match (self.element.as_str(), self.isotope) {
            ("H", Some(2)) => 2.014_101_78,
            ("H", Some(3)) => 3.016_049_28,
            (_, Some(isotope)) => f64::from(isotope),
            (element, None) => atomic_mass(element).expect("it was looked up"),
        }
    }

    fn name(&self) -> String {
        match self.isotope {
            Some(isotope) => format!("{isotope}{}", self.element),
            None => self.element.clone(),
        }
    }
}

struct Reader<'a> {
    left: &'a str,
}

impl Reader<'_> {
    fn eat(&mut self, wanted: char) -> bool {
        let rest = self.left.strip_prefix(wanted);
        self.left = rest.unwrap_or(self.left);
        rest.is_some()
    }

    fn take(&mut self, own: impl Fn(char) -> bool) -> &str {
        let end = self.left.find(|c| !own(c)).unwrap_or(self.left.len());
        let (taken, left) = self.left.split_at(end);
        self.left = left;
        taken
    }

    fn count(&mut self) -> Result<f64, String> {
        let text = self.take(|c| c.is_ascii_digit() || c == '.');
        if text.is_empty() {
            return Ok(1.0);
        }
        text.parse().map_err(|_| format!("“{text}” is no number"))
    }

    fn symbol(&mut self) -> Result<String, String> {
        let capital = self.left.chars().next().filter(char::is_ascii_uppercase);
        let Some(capital) = capital else {
            return Err(format!("no element begins at “{}”", self.left));
        };
        self.left = &self.left[1..];
        let rest = self.take(|c| c.is_ascii_lowercase());
        Ok(format!("{capital}{rest}"))
    }

    fn atoms(&mut self, nested: bool) -> Result<BTreeMap<Atom, f64>, String> {
        let mut found = BTreeMap::new();
        loop {
            self.take(char::is_whitespace);
            if self.left.is_empty() || self.left.starts_with(')') {
                break;
            }
            let inner = if self.eat('(') {
                let inner = self.atoms(true)?;
                if !self.eat(')') {
                    return Err("a bracket is not closed".into());
                }
                inner
            } else {
                let isotope = self.eat('[').then(|| self.count()).transpose()?;
                let symbol = self.symbol()?;
                if isotope.is_some() && !self.eat(']') {
                    return Err("an isotope is written [11B]".into());
                }
                let isotope = isotope.map(|own| own as u32);
                BTreeMap::from([(Atom::new(&symbol, isotope)?, 1.0)])
            };
            let count = self.count()?;
            for (atom, own) in inner {
                *found.entry(atom).or_insert(0.0) += own * count;
            }
        }
        match nested || self.left.is_empty() {
            true => Ok(found),
            false => Err("a bracket closes that was not opened".into()),
        }
    }
}

fn read(formula: &str) -> Result<BTreeMap<Atom, f64>, CrystalError> {
    let found = Reader { left: formula }.atoms(false);
    let mut found =
        found.map_err(|reason| CrystalError::Refused(format!("formula {formula}: {reason}")))?;
    found.retain(|_, count| *count > 0.0);
    match found.is_empty() {
        true => refuse("the formula has no atoms"),
        false => Ok(found),
    }
}

fn absorption(coefficient: f64, density: f64, asked: &Matter) -> Absorption {
    let packed = 0.1 * coefficient * asked.packing.unwrap_or(1.0);
    Absorption {
        coefficient,
        mass_coefficient: coefficient / density,
        transmission: asked.thickness.map(|own| (-packed * own).exp()),
        mu_r: asked.radius.map(|own| packed * own),
    }
}

pub fn properties(asked: &Matter) -> Result<Properties, CrystalError> {
    let atoms = read(&asked.formula)?;
    let sum = |of: &dyn Fn(&Atom) -> f64| atoms.iter().map(|(atom, n)| n * of(atom)).sum::<f64>();
    let mass = sum(&Atom::mass);
    for (value, what) in [
        (asked.units, "the number of formula units"),
        (asked.volume, "a volume"),
        (asked.density, "a density"),
        (asked.wavelength, "a wavelength"),
        (asked.thickness, "a thickness"),
        (asked.radius, "a radius"),
        (asked.packing, "a packing"),
        (asked.neutron_absorption, "an absorption"),
    ] {
        value.map(|own| positive(own, what)).transpose()?;
    }
    if asked.packing.is_some_and(|own| own > 1.0) {
        return refuse("a packing is a part of 1");
    }
    let of_cell = |cell: [f64; 6]| metric(cell).map(|own| determinant(&own).sqrt());
    let volume = match (asked.cell, asked.volume, asked.density) {
        (Some(cell), None, None) => of_cell(cell)?,
        (None, Some(volume), None) => volume,
        (None, None, Some(density)) => DENSITY * mass / density,
        _ => return refuse("give one of a cell, its volume and a density"),
    };
    let volume = match (asked.density, asked.units) {
        (Some(_), _) => volume,
        (None, Some(units)) => volume / units,
        (None, None) => return refuse("a cell needs the number of formula units in it"),
    };
    let density = DENSITY * mass / volume;
    let mut warnings = Vec::new();

    let mut xray = None;
    if let Some(wavelength) = asked.wavelength {
        let mut imaginary = Some(0.0);
        for (atom, n) in &atoms {
            match anomalous_factors(&atom.element, wavelength) {
                Ok(([_, own], edge)) => {
                    imaginary = imaginary.map(|sum| sum + n * own);
                    if let Some(edge) = edge {
                        warnings.push(format!(
                            "{wavelength} Å is near the absorption edge of {} at {edge:.4} Å, where \
                             the bonds change the absorption",
                            atom.element
                        ));
                    }
                }
                Err(error) => {
                    imaginary = None;
                    warnings.push(format!("no X-ray absorption: {error}"));
                }
            }
        }
        // Å⁻¹ to cm⁻¹
        let coefficient = |own: f64| 2.0e8 * ELECTRON_RADIUS * wavelength * own / volume;
        xray = imaginary.map(|own| absorption(coefficient(own), density, asked));
    }
    let neutron = match (asked.neutron_absorption, asked.wavelength) {
        // Barn / Å³ is cm⁻¹.
        (Some(own), Some(wavelength)) => {
            let coefficient = own * wavelength / THERMAL / volume;
            Some(absorption(coefficient, density, asked))
        }
        (Some(_), None) => return refuse("the absorption of neutrons needs a wavelength"),
        (None, _) => None,
    };

    let mut neutron_length = Some(0.0);
    for (atom, n) in &atoms {
        let own = match tabulated_length(&atom.element, atom.isotope) {
            TabulatedLength::Agreed(own) => Some(own),
            TabulatedLength::Disputed(own, reason) => {
                warnings.push(reason);
                Some(own)
            }
            TabulatedLength::Refused(reason) => {
                warnings.push(reason);
                None
            }
        };
        neutron_length = neutron_length.zip(own).map(|(sum, own)| sum + n * own);
    }
    let electrons = |atom: &Atom| {
        let own = xray_species_metadata(&atom.element);
        own.map_or(0.0, |own| f64::from(own.atomic_number))
    };
    Ok(Properties {
        atoms: atoms.iter().map(|(atom, n)| (atom.name(), *n)).collect(),
        mass,
        volume,
        density,
        f000: sum(&electrons) * asked.units.unwrap_or(1.0),
        xray,
        neutron,
        neutron_length,
        // fm / Å³ is 10⁻⁵ Å⁻².
        neutron_length_density: neutron_length.map(|own| 10.0 * own / volume),
        warnings,
    })
}

impl Properties {
    pub fn write(&self, text: &mut String) -> Written {
        writeln!(
            text,
            "mass     {:.4} g/mol\nvolume   {:.4} Å³ for a formula unit\ndensity  {:.4} g/cm³\n\
             F(000)   {:.2} electrons",
            self.mass, self.volume, self.density, self.f000
        )?;
        for (what, own) in [("X-rays", &self.xray), ("neutrons", &self.neutron)] {
            let Some(own) = own else { continue };
            write!(
                text,
                "{what}: absorption {:.4} cm⁻¹, {:.4} cm²/g",
                own.coefficient, own.mass_coefficient
            )?;
            if let Some(own) = own.transmission {
                write!(text, ", transmission {own:.4}")?;
            }
            if let Some(own) = own.mu_r {
                write!(text, ", μR {own:.4}")?;
            }
            writeln!(text, "; scattering left out")?;
        }
        if let (Some(length), Some(density)) = (self.neutron_length, self.neutron_length_density) {
            writeln!(
                text,
                "neutrons: b {length:.4} fm for a formula unit, scattering length density \
                 {density:.4} · 10⁻⁶ Å⁻²"
            )?;
        }
        if self.neutron.is_none() {
            writeln!(
                text,
                "neutrons: no absorption, which the built-in tables lack"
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
    use super::*;

    fn dense(formula: &str, density: f64) -> Matter {
        Matter {
            formula: formula.into(),
            density: Some(density),
            ..Matter::default()
        }
    }

    fn near(a: f64, b: f64, part: f64) {
        assert!((a / b - 1.0).abs() < part, "{a} is not {b}");
    }

    #[test]
    fn formulas() {
        let atoms = |text: &str| properties(&dense(text, 1.0)).unwrap().atoms;
        let own = atoms("Ca(OH)2");
        assert_eq!((own["Ca"], own["O"], own["H"]), (1.0, 2.0, 2.0));
        let own = atoms("La0.7 Sr0.3 Mn O3");
        assert_eq!((own["La"], own["O"]), (0.7, 3.0));
        let own = atoms("[11B]2(C(DO)2)3");
        assert_eq!((own["11B"], own["2H"], own["O"]), (2.0, 6.0, 6.0));
        for wrong in ["", "Xx", "ca", "Ca(OH", "CaO)", "[11B2", "Fe1.2.3", "O0"] {
            assert!(properties(&dense(wrong, 1.0)).is_err(), "{wrong}");
        }
    }

    /// The densities of the pure crystals, from their cells in any handbook.
    #[test]
    fn densities() {
        for (formula, a, units, density, f000) in [
            ("CeO2", 5.4113, 4.0, 7.215, 296.0),
            ("Si", 5.43102, 8.0, 2.329, 112.0),
            ("NaCl", 5.6402, 4.0, 2.163, 112.0),
        ] {
            let asked = Matter {
                formula: formula.into(),
                units: Some(units),
                cell: Some([a, a, a, 90.0, 90.0, 90.0]),
                ..Matter::default()
            };
            let own = properties(&asked).unwrap();
            near(own.density, density, 0.001);
            assert_eq!(own.f000, f000);
            let by_volume = Matter {
                cell: None,
                volume: Some(a.powi(3)),
                ..asked.clone()
            };
            near(properties(&by_volume).unwrap().density, own.density, 1e-12);
            for wrong in [
                Matter {
                    units: None,
                    ..asked.clone()
                },
                Matter {
                    density: Some(1.0),
                    ..asked.clone()
                },
                Matter {
                    cell: None,
                    ..asked
                },
            ] {
                assert!(properties(&wrong).is_err());
            }
        }
    }

    /// NIST XCOM, total attenuation at 8.0 keV, of which scattering is up to three parts in a
    /// hundred.
    #[test]
    fn xray_absorption_is_that_of_nist() {
        for (formula, density, known) in [
            ("Al", 2.699, 50.33),
            ("Si", 2.33, 64.68),
            ("Fe", 7.874, 305.6),
            ("Cu", 8.96, 52.55),
        ] {
            let asked = Matter {
                wavelength: Some(12.398_42 / 8.0),
                thickness: Some(0.1),
                radius: Some(0.2),
                packing: Some(0.5),
                ..dense(formula, density)
            };
            let own = properties(&asked).unwrap().xray.unwrap();
            let part = own.mass_coefficient / known;
            assert!((0.96..1.0).contains(&part), "{formula}: {part}");
            near(own.coefficient, own.mass_coefficient * density, 1.0e-12);
            // 0.1 mm half full is 0.005 cm.
            let deep: f64 = own.coefficient * 0.005;
            near(own.transmission.unwrap(), (-deep).exp(), 1.0e-12);
            near(own.mu_r.unwrap(), 2.0 * deep, 1.0e-12);
        }
        assert!(
            properties(&Matter {
                packing: Some(1.5),
                ..dense("Al", 2.7)
            })
            .is_err()
        );
    }

    /// Scattering length densities as every reflectometry table has them.
    #[test]
    fn neutrons() {
        for (formula, density, known) in [
            ("H2O", 0.9970, -0.560),
            ("D2O", 1.1044, 6.36),
            ("Si", 2.329, 2.073),
            ("SiO2", 2.20, 3.47),
        ] {
            let own = properties(&dense(formula, density)).unwrap();
            near(own.neutron_length_density.unwrap(), known, 0.01);
            assert!(own.neutron.is_none());
        }
        // Vanadium, 5.08 barn: 0.0722 atoms / Å³.
        let asked = Matter {
            wavelength: Some(2.0 * THERMAL),
            neutron_absorption: Some(5.08),
            ..dense("V", 6.11)
        };
        let own = properties(&asked).unwrap().neutron.unwrap();
        near(own.coefficient, 2.0 * 5.08 * 0.0722, 0.002);
        // Natural cadmium changes with the wavelength.
        let own = properties(&dense("Cd", 8.65)).unwrap();
        assert!(own.neutron_length.is_none() && !own.warnings.is_empty());
    }
}
