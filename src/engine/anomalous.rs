//! Anomalous scattering f′ and f″ per atom and emission line.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use phasesmith_crystallography::xray_species_metadata;

use serde::{Deserialize, Serialize};

use crate::engine::{EngineError, Line, Phase};

/// eV Å
pub(crate) const HC: f64 = 12_398.419_84;
/// The table describes free atoms. This near to an edge (eV, or this fraction of its energy) the
/// chemical state moves the edge and shapes the absorption.
const NEAR: [f64; 2] = [100.0, 0.01];

/// Where the f′ and f″ (electrons, f″ positive) of a phase come from.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Anomalous {
    /// From the built-in table for every atom that is not in `sites`; otherwise those are zero.
    pub table: bool,
    /// `[f′, f″]` by site label: one pair for every emission line, or one per line.
    pub sites: BTreeMap<String, Vec<[f64; 2]>>,
}

struct Element {
    mass: f64,
    edges: Vec<f64>,
    /// Energy, f′, f″; one list between two edges.
    branches: Vec<Vec<[f64; 3]>>,
}

fn elements() -> &'static BTreeMap<u8, Element> {
    static TABLE: OnceLock<BTreeMap<u8, Element>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let mut table: BTreeMap<u8, Element> = BTreeMap::new();
        let number = |text: &str| text.parse::<f64>().expect("a number in the table");
        let text = include_str!("data/anomalous.txt");
        for line in text.lines().filter(|line| !line.starts_with('#')) {
            if line.contains(',') {
                let node = |node: &str| {
                    let mut fields = node.split(',').map(number);
                    std::array::from_fn(|_| fields.next().expect("three fields"))
                };
                let mut last = table.last_entry().expect("an element comes first");
                let branch = line.split(' ').map(node).collect();
                last.get_mut().branches.push(branch);
            } else {
                let mut fields = line.split(' ');
                let z = fields.next().and_then(|z| z.parse().ok());
                let element = Element {
                    mass: fields.next().map(number).expect("an atomic mass"),
                    edges: fields.map(number).collect(),
                    branches: Vec::new(),
                };
                table.insert(z.expect("an atomic number"), element);
            }
        }
        table
    })
}

impl Element {
    fn of(species: &str) -> Option<&'static Self> {
        xray_species_metadata(species).and_then(|species| elements().get(&species.atomic_number))
    }

    fn range(&self) -> [f64; 2] {
        let last = &self.branches[self.branches.len() - 1];
        [self.branches[0][0][0], last[last.len() - 1][0]]
    }
}

/// f′ and f″ and their slopes by ln E, inside a branch.
fn between(branch: &[[f64; 3]], energy: f64) -> [[f64; 2]; 2] {
    let i = branch.partition_point(|node| node[0] < energy).max(1);
    let ([e0, real0, imag0], [e1, real1, imag1]) = (branch[i - 1], branch[i]);
    let step = (e1 / e0).ln();
    let t = (energy / e0).ln() / step;
    let imaginary = imag0 * (imag1 / imag0).powf(t);
    [
        [real0 + t * (real1 - real0), imaginary],
        [
            (real1 - real0) / step,
            imaginary * (imag1 / imag0).ln() / step,
        ],
    ]
}

/// u, of the natural element.
#[must_use]
pub fn atomic_mass(element: &str) -> Option<f64> {
    Element::of(element).map(|own| own.mass)
}

/// `[f′, f″]` (electrons, f″ positive) of the built-in table at a wavelength (Å) and, when it is too
/// near for them to be trusted, the absorption edge (Å).
pub fn anomalous_factors(
    element: &str,
    wavelength: f64,
) -> Result<([f64; 2], Option<f64>), EngineError> {
    look_up(element, wavelength).map(|(own, edge)| (own, edge.map(|edge| HC / edge)))
}

/// f′ and f″ and, when it is too near for them to be trusted, the edge (eV).
fn look_up(species: &str, wavelength: f64) -> Result<([f64; 2], Option<f64>), EngineError> {
    let energy = HC / wavelength;
    let error = |reason: String| {
        EngineError::Unsupported(format!(
            "no tabulated f′ and f″ of {species} at {wavelength} Å: {reason}; give them in the \
             project file"
        ))
    };
    let element =
        Element::of(species).ok_or_else(|| error("the element is not in the table".into()))?;
    let edge = (element.edges.iter().copied())
        .min_by(|a, b| (a - energy).abs().total_cmp(&(b - energy).abs()));
    let branch = (element.branches.iter())
        .find(|branch| (branch[0][0]..=branch[branch.len() - 1][0]).contains(&energy));
    let Some(branch) = branch else {
        let [low, high] = element.range();
        return Err(error(match edge {
            Some(edge) if (low..=high).contains(&energy) => {
                format!("it lies on the absorption edge at {:.4} Å", HC / edge)
            }
            _ => format!("the table covers {:.3} to {:.3} Å", HC / high, HC / low),
        }));
    };
    let near = |edge: &f64| (edge - energy).abs() < NEAR[0].max(NEAR[1] * edge);
    Ok((between(branch, energy)[0], edge.filter(near)))
}

enum Source {
    Constant([f64; 2]),
    Table(&'static Element),
}

/// f′ and f″ where every reflection has its own wavelength.
pub(crate) struct Dispersion {
    sites: Vec<Source>,
    /// sin θ of the detector.
    sine: f64,
}

impl Dispersion {
    /// For data from `low` to `high` keV at the scattering angle `two_theta`; with warnings.
    pub fn new(
        phase: &Phase,
        two_theta: f64,
        [low, high]: [f64; 2],
    ) -> Result<(Self, Vec<String>), EngineError> {
        check(phase, 1)?;
        let mut edges = Vec::new();
        let mut sites = Vec::new();
        for site in &phase.structure.sites {
            if let Some(pairs) = phase.anomalous.sites.get(&site.site_id) {
                sites.push(Source::Constant(pairs[0]));
                continue;
            }
            if !phase.anomalous.table {
                sites.push(Source::Constant([0.0; 2]));
                continue;
            }
            let symbol = &site.element_symbol;
            let refuse = |reason: String| {
                Err(EngineError::Unsupported(format!(
                    "no tabulated f′ and f″ of {symbol} for the whole pattern: {reason}; give \
                     them in the project file, or restrict the data"
                )))
            };
            let Some(element) = Element::of(symbol) else {
                return refuse("the element is not in the table".into());
            };
            let [first, last] = element.range().map(|energy| 1.0e-3 * energy);
            if low < first || last < high {
                return refuse(format!(
                    "the table covers {first:.3} to {last:.3} keV and the data {low} to {high} keV"
                ));
            }
            for edge in element.edges.iter().map(|edge| 1.0e-3 * edge) {
                let named = format!("{symbol} {edge:.3} keV");
                if (low..=high).contains(&edge) && !edges.contains(&named) {
                    edges.push(named);
                }
            }
            sites.push(Source::Table(element));
        }
        let warnings = (!edges.is_empty()).then(|| {
            format!(
                "{}: the data contain absorption edges ({}), and within {} % of them the \
                 tabulated f′ and f″ cannot be trusted",
                phase.name,
                edges.join(", "),
                100.0 * NEAR[1]
            )
        });
        let sine = (0.5 * two_theta).to_radians().sin();
        Ok((Self { sites, sine }, warnings.into_iter().collect()))
    }

    /// By site, f′ and f″ and their slopes by `s` = sin θ/λ. In the gap of the table at an edge and
    /// beyond its ends they are those of the nearest entry.
    pub fn at(&self, s: f64) -> impl Iterator<Item = [[f64; 2]; 2]> {
        let energy = HC * s / self.sine;
        self.sites.iter().map(move |source| {
            let element = match source {
                Source::Constant(values) => return [*values, [0.0; 2]],
                Source::Table(element) => element,
            };
            let outside = |branch: &&Vec<[f64; 3]>| {
                let [low, high] = [branch[0][0], branch[branch.len() - 1][0]];
                (low - energy).max(energy - high).max(0.0)
            };
            let nearest = (element.branches.iter())
                .min_by(|a, b| outside(a).total_cmp(&outside(b)))
                .expect("an element has a branch");
            let ends = [nearest[0][0], nearest[nearest.len() - 1][0]];
            let [values, slopes] = between(nearest, energy.clamp(ends[0], ends[1]));
            match outside(&nearest) > 0.0 {
                true => [values, [0.0; 2]],
                false => [values, slopes.map(|slope| slope / s)],
            }
        })
    }
}

/// Atomic mass (u) by site.
pub(crate) fn masses(phase: &Phase) -> Result<Vec<f64>, EngineError> {
    let sites = phase.structure.sites.iter();
    sites
        .map(|site| {
            Element::of(&site.element_symbol)
                .map(|element| site.isotope.map_or(element.mass, f64::from))
                .ok_or_else(|| {
                    EngineError::Unsupported(format!(
                        "{}: no atomic mass of {}",
                        phase.name, site.element_symbol
                    ))
                })
        })
        .collect()
}

/// λf″ (Å) by site, the mean over the emission lines; from the table where the phase has no f″.
pub(crate) fn absorbed(phase: &Phase, lines: &[Line]) -> Result<Vec<f64>, EngineError> {
    let mut phase = phase.clone();
    phase.anomalous.table = true;
    let by_line = resolve(&phase, lines)?.values;
    let total: f64 = lines.iter().map(|line| line.weight).sum();
    let mean = |site: usize| {
        let parts = lines.iter().zip(&by_line);
        let sum: f64 = parts
            .map(|(line, values)| line.weight * line.wavelength * values[site][1])
            .sum();
        sum / total
    };
    Ok((0..phase.structure.sites.len()).map(mean).collect())
}

pub(crate) struct Resolved {
    /// `[f′, f″]` by emission line and site.
    pub values: Vec<Vec<[f64; 2]>>,
    pub warnings: Vec<String>,
}

/// The f′ and f″ given by hand, for so many emission lines.
fn check(phase: &Phase, lines: usize) -> Result<(), EngineError> {
    let Phase {
        name,
        structure,
        anomalous,
        ..
    } = phase;
    for (label, pairs) in &anomalous.sites {
        if !structure.sites.iter().any(|site| site.site_id == *label) {
            return Err(EngineError::Unsupported(format!(
                "f′ and f″ are given for {name}/{label}, which is not an atom of the phase"
            )));
        }
        if ![1, lines].contains(&pairs.len()) {
            return Err(EngineError::Unsupported(format!(
                "{name}/{label} has {} pairs of f′ and f″ for {} emission lines",
                pairs.len(),
                lines
            )));
        }
        if pairs
            .iter()
            .any(|[f1, f2]| !f1.is_finite() || !(0.0..f64::INFINITY).contains(f2))
        {
            return Err(EngineError::Unsupported(format!(
                "{name}/{label} needs a finite f′ and an f″ that is not negative"
            )));
        }
    }
    Ok(())
}

pub(crate) fn resolve(phase: &Phase, lines: &[Line]) -> Result<Resolved, EngineError> {
    check(phase, lines.len())?;
    let (structure, anomalous) = (&phase.structure, &phase.anomalous);
    let mut warnings = Vec::new();
    let mut values = Vec::new();
    for (l, line) in lines.iter().enumerate() {
        let mut own = Vec::new();
        for site in &structure.sites {
            own.push(match anomalous.sites.get(&site.site_id) {
                Some(pairs) => pairs[if pairs.len() == 1 { 0 } else { l }],
                None if anomalous.table => {
                    let (pair, edge) = look_up(&site.element_symbol, line.wavelength)?;
                    if let Some(edge) = edge {
                        let warning = format!(
                            "{} Å is close to the absorption edge of {} at {:.4} Å, where the \
                             tabulated f′ {:.2} and f″ {:.2} cannot be trusted",
                            line.wavelength,
                            site.element_symbol,
                            HC / edge,
                            pair[0],
                            pair[1]
                        );
                        if !warnings.contains(&warning) {
                            warnings.push(warning);
                        }
                    }
                    pair
                }
                None => [0.0; 2],
            });
        }
        values.push(own);
    }
    Ok(Resolved { values, warnings })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The commonly tabulated values of the relativistic theory of Cromer & Liberman, J. Chem.
    /// Phys. 53 (1970) 1891, with the correction of Kissel & Pratt; not checked in print.
    #[test]
    fn values_agree_with_cromer_and_liberman() {
        for (element, wavelength, real, imaginary) in [
            ("O", 1.5406, 0.0492, 0.0322),
            ("Si", 1.5406, 0.2541, 0.3302),
            ("Fe", 1.5406, -1.1336, 3.1974),
            ("Fe", 0.7093, 0.3463, 0.8444),
            ("La", 0.7093, -0.2871, 2.4523),
            ("Pb", 1.5406, -4.0753, 8.5060),
            ("Pb", 0.7093, -3.3944, 10.1111),
        ] {
            let ([f1, f2], edge) = look_up(element, wavelength).unwrap();
            println!("{element} {wavelength}: {f1:.4} {real} {f2:.4} {imaginary}");
            assert!((f1 - real).abs() < 0.02 + 0.03 * real.abs());
            assert!((f2 - imaginary).abs() < 0.002 + 0.03 * imaginary);
            assert_eq!(edge, None);
        }
    }

    #[test]
    fn outside_the_table_and_near_an_edge() {
        let message = |element, wavelength| look_up(element, wavelength).unwrap_err().to_string();
        assert!(message("Fe", 0.05).contains("the table covers 0.103 to 4.133 Å"));
        assert!(message("Fe", 5.0).contains("the table covers"));
        assert!(message("Fe", HC / 7117.0).contains("absorption edge at 1.7421 Å"));
        assert!(look_up("Fe", HC / 7150.0).unwrap().1.is_some());
        assert!(look_up("Fe", HC / 7300.0).unwrap().1.is_none());
    }
}
