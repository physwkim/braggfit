//! What a pattern needs whose points are G(r).

use serde::{Deserialize, Serialize};

use crate::engine::model::is_zero;
use crate::engine::pairs::DEGREES;
use crate::engine::{
    EngineError, Image, Parameter, Phase, Radiation, Sampling, Setup, Term, TermSpec, Weighting,
    unsupported,
};

const QDAMP: &str = "pattern/qdamp";
const QBROAD: &str = "pattern/qbroad";

/// Spherical particles of one phase.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Sphere {
    pub phase: usize,
    /// Å, where a refinement starts; the mean one with a `degree`.
    pub diameter: f64,
    /// n of diameters that are distributed over the atoms as d^n exp(-d (n + 1)/mean), 3 to 100;
    /// `None` is one size. The variance is mean²/(n + 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub degree: Option<u32>,
}

/// Particles of one phase that are sheets, thin beside their other lengths.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Sheet {
    pub phase: usize,
    /// Å, where a refinement starts.
    pub thickness: f64,
}

/// Atoms of one phase that move together.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Molecule {
    pub phase: usize,
    /// As [`Image::parse`] reads them; none are all atoms where the phase lists them.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub atoms: Vec<String>,
}

/// The points are G(r) (Å⁻²) at distances r (Å) in place of an angle, and the calculated curve is
/// the sum over the phases of `<phase>/scale` times the G(r) of [`crate::engine::pairs`]. The only one of
/// [`Setup::lines`] is not used.
///
/// Its parameters are `pattern/qdamp` and `pattern/qbroad` (Å⁻¹), and by phase `delta1` (Å),
/// `delta2` (Å²), `ratio` or `sharpening` (Å⁻¹) of the near pairs and, for `spheres`, `diameter` (Å),
/// for `sheets`, `thickness` (Å).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PairDistribution {
    /// Where the data in Q ended (Å⁻¹); `None` is no cut-off.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub qmax: Option<f64>,
    /// The peaks of pairs nearer than this (Å) have `<phase>/ratio` times the width.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub within: f64,
    /// So have the pairs within each of these, and within what the space group makes of it.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub molecules: Vec<Molecule>,
    /// The near pairs have 1 - exp(-`<phase>/sharpening` r) times the width in place of the ratio.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub exponential: bool,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spheres: Vec<Sphere>,
    /// Of phases that are no spheres.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sheets: Vec<Sheet>,
}

impl PairDistribution {
    #[must_use]
    pub fn of(setup: &Setup) -> Option<Self> {
        setup.terms.iter().find_map(|term| match term.spec() {
            Some(TermSpec::PairDistribution(own)) => Some(own),
            _ => None,
        })
    }

    pub(crate) fn check(&self, setup: &Setup) -> Result<(), EngineError> {
        let phases = &setup.phases;
        let any = |of: fn(&Phase) -> bool| phases.iter().any(of);
        let others = (setup.terms.iter()).filter(|term| term.of_structure().is_none());
        let refused = [
            (others.count() != 1, "corrections"),
            (setup.radiation == Radiation::Electron, "electrons"),
            (setup.lines.len() != 1, "several emission lines"),
            (
                setup.background_terms > 0
                    || !setup.background_parts.is_empty()
                    || setup.background_filter.is_some()
                    || setup.background_least.is_some(),
                "a background",
            ),
            (setup.sampling != Sampling::Point, "bins"),
            (setup.axial.is_some(), "axial divergence"),
            (
                setup.shape.is_some() || any(|phase| phase.shape.is_some()),
                "a peak shape",
            ),
            (setup.radius_mm.is_some(), "a specimen displacement"),
            (any(|phase| phase.own_widths), "widths of a phase"),
            (
                any(|phase| phase.particle_um.is_some()),
                "a correction for microabsorption",
            ),
            (
                any(|phase| phase.lebail || phase.intensities.is_some()),
                "a phase without a structure",
            ),
            (
                any(|phase| phase.magnetic.is_some()),
                "a magnetic structure",
            ),
            (
                any(|phase| phase.modulated.is_some()),
                "a modulated structure",
            ),
            (
                any(|phase| !phase.shells.is_empty()),
                "atoms spread over a shell",
            ),
            (any(|phase| phase.faults.is_some()), "stacking faults"),
            (
                matches!(setup.weighting, Some(Weighting::Shelx { .. })),
                "SHELX weights",
            ),
            (
                setup.weighting == Some(Weighting::Likelihood)
                    || (setup.weighting == Some(Weighting::Sqrt) && setup.data.sigma.is_none()),
                "the weights of counts",
            ),
        ];
        if let Some((_, what)) = refused.iter().find(|(is, _)| *is) {
            return Err(unsupported(format!("G(r) cannot have {what}")));
        }
        let r = &setup.data.two_theta;
        if r[0].is_nan() || r[0] <= 0.0 || r.windows(2).any(|pair| pair[0] >= pair[1]) {
            return Err(unsupported(
                "the distances of G(r) must rise from above 0".into(),
            ));
        }
        Ok(())
    }
}

/// [`PairDistribution`] with the names of the phases.
#[derive(Debug)]
pub(crate) struct Paired {
    own: PairDistribution,
    names: Vec<String>,
    /// By [`PairDistribution::molecules`], the sites of the phase that have images.
    molecules: Vec<Vec<(usize, Image)>>,
}

/// Those of one phase.
pub(crate) struct Correlation {
    pub delta1: f64,
    pub delta2: f64,
    pub ratio: f64,
    pub sharpening: Option<f64>,
    pub diameter: Option<f64>,
    pub degree: Option<u32>,
    pub thickness: Option<f64>,
}

/// What a parameter of [`Paired`] is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Part {
    Qdamp,
    Qbroad,
    Delta1(usize),
    Delta2(usize),
    Ratio(usize),
    Sharpening(usize),
    Diameter(usize),
    Thickness(usize),
}

fn members(molecule: &Molecule, phases: &[Phase]) -> Result<Vec<(usize, Image)>, EngineError> {
    let Some(phase) = phases.get(molecule.phase) else {
        return Err(unsupported(format!(
            "a molecule is of phase {}, which is missing",
            molecule.phase
        )));
    };
    let sites = &phase.structure.sites;
    let images = match molecule.atoms.is_empty() {
        true => sites.iter().map(|site| Image::new(&site.site_id)).collect(),
        false => (molecule.atoms.iter())
            .map(|text| Image::parse(text))
            .collect::<Result<Vec<_>, _>>()?,
    };
    if images.len() < 2 {
        return Err(unsupported(format!(
            "{}: a molecule needs two atoms or more",
            phase.name
        )));
    }
    let place = |image: Image| {
        let own = sites.iter().position(|site| site.site_id == image.label);
        let own = own.map(|site| (site, image.clone()));
        own.ok_or_else(|| unsupported(format!("{} has no atom {}", phase.name, image.label)))
    };
    images.into_iter().map(place).collect()
}

impl Paired {
    pub fn new(own: &PairDistribution, phases: &[Phase]) -> Result<Self, EngineError> {
        let above = |value: f64| value.is_finite() && value > 0.0;
        if own.qmax.is_some_and(|qmax| !above(qmax)) {
            return Err(unsupported("Qmax must be above 0".into()));
        }
        if !own.within.is_finite() || own.within < 0.0 {
            return Err(unsupported(
                "the distance within which pairs move together must be 0 or more".into(),
            ));
        }
        for (i, sphere) in own.spheres.iter().enumerate() {
            let Some(phase) = phases.get(sphere.phase) else {
                return Err(unsupported(format!(
                    "a diameter is for phase {}, which is missing",
                    sphere.phase
                )));
            };
            if !above(sphere.diameter) {
                return Err(unsupported(format!(
                    "{}: the diameter must be above 0",
                    phase.name
                )));
            }
            if sphere.degree.is_some_and(|n| !DEGREES.contains(&n)) {
                return Err(unsupported(format!(
                    "{}: the degree of the diameters must be 3 to 100",
                    phase.name
                )));
            }
            if own.spheres[..i]
                .iter()
                .any(|other| other.phase == sphere.phase)
            {
                return Err(unsupported(format!("{}: two diameters", phase.name)));
            }
        }
        for (i, sheet) in own.sheets.iter().enumerate() {
            let Some(phase) = phases.get(sheet.phase) else {
                return Err(unsupported(format!(
                    "a thickness is for phase {}, which is missing",
                    sheet.phase
                )));
            };
            if !above(sheet.thickness) {
                return Err(unsupported(format!(
                    "{}: the thickness must be above 0",
                    phase.name
                )));
            }
            let is_same = |other: &Sheet| other.phase == sheet.phase;
            if own.sheets[..i].iter().any(is_same) {
                return Err(unsupported(format!("{}: two thicknesses", phase.name)));
            }
            if own.spheres.iter().any(|other| other.phase == sheet.phase) {
                return Err(unsupported(format!(
                    "{}: the particles are spheres or sheets, not both",
                    phase.name
                )));
            }
        }
        let molecules = (own.molecules.iter())
            .map(|molecule| members(molecule, phases))
            .collect::<Result<_, _>>()?;
        Ok(Self {
            molecules,
            own: own.clone(),
            names: phases.iter().map(|phase| phase.name.clone()).collect(),
        })
    }

    pub fn spec(&self) -> &PairDistribution {
        &self.own
    }

    /// The molecules of a phase.
    pub fn molecules(&self, phase: usize) -> impl Iterator<Item = &[(usize, Image)]> {
        let all = self.own.molecules.iter().zip(&self.molecules);
        let own = all.filter(move |(molecule, _)| molecule.phase == phase);
        own.map(|(_, members)| members.as_slice())
    }

    fn sphere(&self, phase: usize) -> Option<&Sphere> {
        self.own.spheres.iter().find(|sphere| sphere.phase == phase)
    }

    fn sheet(&self, phase: usize) -> Option<&Sheet> {
        self.own.sheets.iter().find(|sheet| sheet.phase == phase)
    }

    /// In the order of the parameters.
    pub fn parts(&self) -> Vec<Part> {
        let mut parts = vec![Part::Qdamp, Part::Qbroad];
        for p in 0..self.names.len() {
            parts.extend([Part::Delta1(p), Part::Delta2(p)]);
            if self.own.within > 0.0 || self.molecules(p).next().is_some() {
                parts.push(match self.own.exponential {
                    false => Part::Ratio(p),
                    true => Part::Sharpening(p),
                });
            }
            if self.sphere(p).is_some() {
                parts.push(Part::Diameter(p));
            }
            if self.sheet(p).is_some() {
                parts.push(Part::Thickness(p));
            }
        }
        parts
    }

    pub fn correlation(&self, phase: usize, values: &[f64]) -> Correlation {
        let parts = self.parts();
        let of = |part: Part| parts.iter().position(|own| *own == part).map(|i| values[i]);
        Correlation {
            delta1: of(Part::Delta1(phase)).unwrap_or(0.0),
            delta2: of(Part::Delta2(phase)).unwrap_or(0.0),
            ratio: of(Part::Ratio(phase)).unwrap_or(1.0),
            sharpening: of(Part::Sharpening(phase)),
            diameter: of(Part::Diameter(phase)),
            degree: self.sphere(phase).and_then(|sphere| sphere.degree),
            thickness: of(Part::Thickness(phase)),
        }
    }
}

impl Term for Paired {
    fn parameters(&self) -> Vec<Parameter> {
        let parts = self.parts().into_iter().map(|part| {
            let of = |p: usize, what: &str| format!("{}/{what}", self.names[p]);
            let (name, default) = match part {
                Part::Qdamp => (QDAMP.to_owned(), 0.0),
                Part::Qbroad => (QBROAD.to_owned(), 0.0),
                Part::Delta1(p) => (of(p, "delta1"), 0.0),
                Part::Delta2(p) => (of(p, "delta2"), 0.0),
                Part::Ratio(p) => (of(p, "ratio"), 1.0),
                Part::Sharpening(p) => (of(p, "sharpening"), 1.0),
                Part::Diameter(p) => {
                    let own = self.sphere(p).expect("has one");
                    (of(p, "diameter"), own.diameter)
                }
                Part::Thickness(p) => {
                    let own = self.sheet(p).expect("has one");
                    (of(p, "thickness"), own.thickness)
                }
            };
            Parameter {
                limits: [0.0, f64::INFINITY],
                ..Parameter::new(&name, default)
            }
        });
        parts.collect()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::PairDistribution(self.own.clone()))
    }
}
