use std::collections::BTreeMap;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, PoisonError};

use crate::io::Pattern;
use phasesmith_crystallography::UnitCell;
use phasesmith_io::{
    CifAnisotropicDisplacement, CifAtomSite, CifStructure, DisplacementConvention,
};
use phasesmith_workflows::CancellationToken;
use serde::{Deserialize, Serialize};
use serde_json::json;

use crate::engine::cif::{read_filled, without_lost};
use crate::engine::displacement;
use crate::engine::extraction::Extraction;
use crate::engine::fit::Curvature;
use crate::engine::form_factors::FormFactor;
use crate::engine::magnetic::Magnetic;
use crate::engine::modulated::Modulated;
use crate::engine::neutron::ScatteringLength;
use crate::engine::restraints::{Covariance, Restrained};
use crate::engine::shell::Cloud;
use crate::engine::stacked::Stacked;
use crate::engine::{
    Anomalous, Background, Distribution, EngineError, Formula, IntensityList, Listing, PeakShape,
    RFactors, Term,
};

/// Å² of an atom whose CIF gives none.
pub const DEFAULT_U_ISO: f64 = 0.005;

#[derive(Clone, Debug)]
pub struct Phase {
    pub name: String,
    /// What `structure` was read from, before a refinement moved it.
    cif: Arc<str>,
    pub(crate) structure: CifStructure,
    /// What had to be said of the CIF when it was read.
    pub(crate) read: Vec<String>,
    /// What the space group was generated from in place of that of the CIF, or nothing.
    pub(crate) symmetry: Vec<String>,
    pub anomalous: Anomalous,
    /// X-ray form factors by site label, in place of the tabulated ones.
    pub form_factors: BTreeMap<String, FormFactor>,
    /// Coherent neutron scattering lengths (fm) by site label, in place of the tabulated ones.
    pub lengths: BTreeMap<String, ScatteringLength>,
    /// By site label, those atoms that are spread over a sphere or through a body.
    pub shells: BTreeMap<String, Cloud>,
    /// Parameters U, V, W, X, Y of this phase alone, which add to those of the pattern.
    pub own_widths: bool,
    /// Diameter of the particles, taken as uniform spheres. Given for every phase of a mixture it
    /// corrects the weight fractions for microabsorption.
    pub particle_um: Option<f64>,
    /// `None` for that of the pattern. The parameters of its own one are named after the phase.
    pub shape: Option<PeakShape>,
    /// Intensities in place of those of the atoms, which then have no parameters. A Le Bail fit
    /// has no use for them.
    pub intensities: Option<Listing>,
    /// The intensities of its reflections are unknowns that a fit takes from the data, as in a
    /// Le Bail fit, beside phases that have those of their structure. The atoms take no part.
    pub lebail: bool,
    /// What an extraction of its intensities leaves as it is, and how it divides overlaps.
    pub extraction: Extraction,
    /// For neutrons. Positions, occupancies, displacements, cell and scale are those of the phase.
    pub magnetic: Option<Magnetic>,
    /// Waves along the structure, in place of `magnetic`. The atoms of the phase are the average.
    pub modulated: Option<Modulated>,
    /// The order of the layers, in place of the perfect repetition along c.
    pub faults: Option<Stacked>,
}

impl Phase {
    /// Name and value of every field, for tests that a user can reach each of them.
    #[must_use]
    pub fn fields(&self) -> Vec<(&'static str, serde_json::Value)> {
        // Without `..`, so that a new field has to be added here.
        let Self {
            name,
            cif,
            structure: _,
            read: _,
            symmetry,
            anomalous,
            form_factors,
            lengths,
            shells,
            own_widths,
            particle_um,
            shape,
            intensities,
            lebail,
            extraction,
            magnetic,
            modulated,
            faults,
        } = self;
        macro_rules! named {
            ($($field:ident),*) => { vec![$((stringify!($field), json!($field))),*] };
        }
        let cif = &**cif;
        let structure = json!({ "cell": self.cell(), "sites": self.sites() });
        named!(
            name,
            cif,
            structure,
            symmetry,
            anomalous,
            form_factors,
            lengths,
            shells,
            own_widths,
            particle_um,
            shape,
            intensities,
            lebail,
            extraction,
            magnetic,
            modulated,
            faults
        )
    }

    /// What the reader of the CIF took otherwise than it is written, or left out.
    #[must_use]
    pub fn cif_notes(&self) -> &[String] {
        &self.read
    }

    pub fn from_cif(name: &str, path: &Path) -> Result<Self, EngineError> {
        let text = crate::io::text(path)
            .map_err(|error| EngineError::Unsupported(format!("{}: {error}", path.display())))?;
        Self::from_cif_text(name, text.into())
    }

    pub fn from_cif_text(name: &str, cif: Arc<str>) -> Result<Self, EngineError> {
        if !Self::valid_name(name) {
            return Err(EngineError::Unsupported(format!(
                "invalid phase name {name:?}"
            )));
        }
        let mut read = read_filled(&cif)?;
        let cell = read.structure.cell;
        for site in &mut read.structure.sites {
            if let (None, Some(tensor)) = (site.u_iso_angstrom2, &site.anisotropic_displacement) {
                let equivalent = displacement::equivalent(tensor.u_cif_angstrom2, cell)?;
                site.u_iso_angstrom2 = Some(equivalent);
            }
        }
        Ok(Self {
            name: name.to_owned(),
            cif,
            structure: read.structure,
            read: read.notes,
            symmetry: Vec::new(),
            anomalous: Anomalous::default(),
            form_factors: BTreeMap::new(),
            lengths: BTreeMap::new(),
            shells: BTreeMap::new(),
            own_widths: false,
            particle_um: None,
            shape: None,
            intensities: None,
            lebail: false,
            extraction: Extraction::default(),
            magnetic: None,
            modulated: None,
            faults: None,
        })
    }
}

impl Phase {
    /// The atoms that have parameters.
    pub(crate) fn atoms(&self) -> &[CifAtomSite] {
        match self.intensities {
            Some(_) => &[],
            None => &self.structure.sites,
        }
    }

    /// Of a phase and of a pattern.
    pub(crate) fn valid_name(name: &str) -> bool {
        let valid = |c: char| c.is_ascii_alphanumeric() || "_-".contains(c);
        !name.is_empty() && name.chars().all(valid) && name != "pattern"
    }

    /// Same symmetry, atoms and modulation, whatever their values, and no two magnetic structures.
    pub(crate) fn same_structure(&self, other: &Self) -> bool {
        let magnetic = (&self.magnetic, &other.magnetic);
        let modulated = (&self.modulated, &other.modulated);
        let (own_shells, other_shells) = (&self.shells, &other.shells);
        let other_faults = &other.faults;
        let (own, other) = (&self.structure, &other.structure);
        let mut pairs = own.sites.iter().zip(&other.sites);
        own.space_group == other.space_group
            && own.sites.len() == other.sites.len()
            && pairs
                .all(|(a, b)| (&a.site_id, &a.element_symbol) == (&b.site_id, &b.element_symbol))
            && own_shells.len() == other_shells.len()
            && (own_shells.iter().zip(other_shells))
                .all(|(own, other)| own.0 == other.0 && own.1.same_kind(other.1))
            && match magnetic {
                (Some(own), Some(other)) => own.same_structure(other),
                _ => true,
            }
            && match modulated {
                (Some(own), Some(other)) => own.same_structure(other),
                (None, None) => true,
                _ => false,
            }
            && match (&self.faults, other_faults) {
                (Some(own), Some(other)) => own.same_kind(other),
                (None, None) => true,
                _ => false,
            }
    }

    /// Chooses the atoms, by label, with an anisotropic displacement; from a CIF these are the
    /// ones it gives a tensor for. An atom that had none starts isotropic, and one that loses it
    /// keeps its equivalent isotropic value.
    pub fn set_anisotropic(&mut self, chosen: impl Fn(&str) -> bool) -> Result<(), EngineError> {
        let cell = self.structure.cell;
        for site in &mut self.structure.sites {
            if !chosen(&site.site_id) {
                site.anisotropic_displacement = None;
            } else if site.anisotropic_displacement.is_none() {
                let u = site.u_iso_angstrom2.unwrap_or(DEFAULT_U_ISO);
                site.anisotropic_displacement = Some(tensor(displacement::isotropic(u, cell)?));
            }
        }
        Ok(())
    }

    /// The text the phase was read from; its cell and atoms can have moved since.
    #[must_use]
    pub fn cif(&self) -> &Arc<str> {
        &self.cif
    }

    /// From a saved project: its CIF and what [`Self::cell`] and [`Self::sites`] gave. A version that
    /// lost atoms may have written it; they stay out, and [`Self::cif_notes`] names them.
    pub fn reopen(
        name: &str,
        cif: Arc<str>,
        cell: [f64; 6],
        sites: &[Site],
    ) -> Result<Self, EngineError> {
        let read = |cif| {
            let mut phase = Self::from_cif_text(name, cif)?;
            phase.restore(cell, sites)?;
            Ok(phase)
        };
        read(Arc::clone(&cif)).or_else(|error| match without_lost(&cif) {
            Some(cif) => read(cif.into()),
            None => Err(error),
        })
    }

    /// Puts back what [`Self::cell`] and [`Self::sites`] gave.
    pub fn restore(&mut self, cell: [f64; 6], sites: &[Site]) -> Result<(), EngineError> {
        let own = &mut self.structure.sites;
        let same = |(a, b): (&CifAtomSite, &Site)| {
            (&a.site_id, &a.element_symbol) == (&b.label, &b.element)
        };
        if own.len() != sites.len() || !own.iter().zip(sites).all(same) {
            return Err(EngineError::Unsupported(format!(
                "{}: these are not the atoms of its CIF",
                self.name
            )));
        }
        self.structure.cell = unit_cell(cell);
        for (own, site) in own.iter_mut().zip(sites) {
            own.fractional_xyz = site.xyz;
            own.occupancy = site.occupancy;
            own.u_iso_angstrom2 = site.u_iso;
            own.anisotropic_displacement = site.u_aniso.map(tensor);
        }
        Ok(())
    }

    /// a, b, c (Å) and α, β, γ (degrees).
    #[must_use]
    pub fn cell(&self) -> [f64; 6] {
        cell_array(&self.structure.cell)
    }

    #[must_use]
    pub fn sites(&self) -> Vec<Site> {
        self.structure
            .sites
            .iter()
            .map(|site| Site {
                label: site.site_id.clone(),
                element: site.element_symbol.clone(),
                xyz: site.fractional_xyz,
                occupancy: site.occupancy,
                u_iso: site.u_iso_angstrom2,
                u_aniso: (site.anisotropic_displacement.as_ref()).map(|u| u.u_cif_angstrom2),
            })
            .collect()
    }

    /// What the atoms are, which no refinement changes.
    pub fn species(&self) -> impl Iterator<Item = SiteSpecies<'_>> {
        self.structure.sites.iter().map(|site| SiteSpecies {
            label: &site.site_id,
            element: &site.element_symbol,
            isotope: site.isotope,
            charge: site.charge,
        })
    }
}

fn tensor(u: [f64; 6]) -> CifAnisotropicDisplacement {
    CifAnisotropicDisplacement {
        u_cif_angstrom2: u,
        source_convention: DisplacementConvention::CifU,
        standard_uncertainty: [None; 6],
    }
}

pub(crate) fn cell_array(cell: &UnitCell) -> [f64; 6] {
    [
        cell.a_angstrom,
        cell.b_angstrom,
        cell.c_angstrom,
        cell.alpha_deg,
        cell.beta_deg,
        cell.gamma_deg,
    ]
}

/// The inverse of [`cell_array`].
pub(crate) fn unit_cell([a, b, c, alpha, beta, gamma]: [f64; 6]) -> UnitCell {
    UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Site {
    pub label: String,
    pub element: String,
    pub xyz: [f64; 3],
    pub occupancy: f64,
    /// The equivalent one if the atom is anisotropic (Å²).
    pub u_iso: Option<f64>,
    /// U_ij of a CIF in the order 11, 22, 33, 23, 13, 12 (Å²).
    pub u_aniso: Option<[f64; 6]>,
}

/// Of the atoms at a site, from the CIF.
#[derive(Clone, Copy, Debug)]
pub struct SiteSpecies<'a> {
    pub label: &'a str,
    pub element: &'a str,
    pub isotope: Option<u32>,
    pub charge: Option<i32>,
}

/// Weighting of a pattern that carries no standard uncertainty.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Weighting {
    /// σ = √max(I, 1), for raw counts.
    Sqrt,
    /// σ = 1; uncertainties are then scaled by the reduced χ².
    Unit,
    /// σ from the calculated pattern, so that the fit ends at the maximum of the likelihood of
    /// counts. Where the data carry σ, this says how large one count is.
    Likelihood,
    /// 1/w = (σ² + (aP)² + bP + d + es) / q with P = f max(I, 0) + (1 - f) I_calc:
    /// Sheldrick, Acta Cryst. C71 (2015) 3, the scheme WGHT. s is the sin θ/λ of the first
    /// reflection of each intensity of a list at the cell a refinement starts from; q is 1, or
    /// exp(cs²) for c > 0 and 1 - exp(cs²) for c < 0. A pattern has neither c nor e, and √I for σ
    /// where it carries none.
    Shelx {
        a: f64,
        #[serde(default)]
        b: f64,
        #[serde(default, skip_serializing_if = "is_zero")]
        c: f64,
        #[serde(default, skip_serializing_if = "is_zero")]
        d: f64,
        #[serde(default, skip_serializing_if = "is_zero")]
        e: f64,
        #[serde(default = "third")]
        f: f64,
    },
    /// The mean of the σ² of a list for each of its intensities.
    Common,
    /// σ²χ² for a list of intensities that carries σ, with the reduced χ² that its own intensities
    /// have in the result. Among several patterns, one that its model fits badly then counts less.
    Chi2,
}

pub(crate) fn is_zero(value: &f64) -> bool {
    *value == 0.0
}

fn third() -> f64 {
    1.0 / 3.0
}

impl Weighting {
    /// Whether the weights follow the calculated values.
    #[must_use]
    pub fn follows(self) -> bool {
        matches!(self, Self::Likelihood | Self::Shelx { .. } | Self::Chi2)
    }

    /// Whether it goes with the σ of the data, and does not stand in for them.
    #[must_use]
    pub fn takes_sigma(self) -> bool {
        self.follows() || self == Self::Common
    }

    /// Whether it is for a list of intensities and nothing else.
    #[must_use]
    pub fn is_of_list(self) -> bool {
        match self {
            Self::Shelx { c, e, .. } => c != 0.0 || e != 0.0,
            _ => matches!(self, Self::Common | Self::Chi2),
        }
    }

    /// Whether a list of intensities can have it, given σ.
    #[must_use]
    pub fn suits_list(self) -> bool {
        matches!(self, Self::Shelx { .. } | Self::Common | Self::Chi2)
    }

    pub(crate) fn check(self, setup: &Setup) -> Result<(), EngineError> {
        if !self.suits_list() {
            return Ok(());
        }
        let is_wrong = match self {
            Self::Shelx { a, b, c, d, e, f } => {
                !([a, b].iter().all(|x| *x >= 0.0 && x.is_finite())
                    && [c, d, e].iter().all(|x| x.is_finite())
                    && (0.0..=1.0).contains(&f))
            }
            _ => false,
        };
        let is_list = IntensityList::of(setup).is_some();
        let wrong = if !is_list && self.is_of_list() {
            match self {
                Self::Shelx { .. } => "with c or e are for a list of intensities",
                _ => "are for a list of intensities",
            }
        } else if is_list && setup.data.sigma.is_none() {
            "need σ in the data"
        } else if is_wrong {
            "need a and b of 0 or more, numbers for c, d and e, and f from 0 to 1"
        } else {
            return Ok(());
        };
        let name = match self {
            Self::Common => "equal weights from the mean σ²",
            Self::Chi2 => "weights that follow χ²",
            _ => "SHELX weights",
        };
        Err(EngineError::Unsupported(format!("{name} {wrong}")))
    }
}

/// What one data point is a measurement of.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Sampling {
    /// The pattern at its 2θ, as in a step scan.
    Point,
    /// The mean of the pattern over a bin of this width (degrees) centred at its 2θ.
    Bins { width: f64 },
}

/// One Lorentzian component of the source spectrum.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Line {
    pub wavelength: f64,
    /// Integrated intensity; only ratios between lines matter.
    pub weight: f64,
    /// FWHM in Å; zero for a sharp line.
    pub width: f64,
}

impl Line {
    #[must_use]
    pub fn sharp(wavelength: f64) -> Self {
        Self {
            wavelength,
            weight: 1.0,
            width: 0.0,
        }
    }

    /// With the wavelength and its width times `factor`.
    pub(crate) fn scaled(self, factor: f64) -> Self {
        Self {
            wavelength: self.wavelength * factor,
            width: self.width * factor,
            ..self
        }
    }
}

/// What is scattered, and by what in the atom.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Radiation {
    XRay {
        /// Weight of the angle-independent term of the polarization factor
        /// `p + (1-p) cos² 2θ`; 0.5 is unpolarized.
        polarization: f64,
    },
    /// Constant wavelength, nuclear scattering and, of phases with [`Phase::magnetic`], magnetic scattering.
    Neutron,
    /// Kinematical scattering by the electrostatic potential, with the mass that electrons have at
    /// the wavelength.
    Electron,
}

impl Radiation {
    #[must_use]
    pub fn is_x_ray(self) -> bool {
        matches!(self, Self::XRay { .. })
    }
}

#[derive(Clone, Debug)]
pub struct Setup {
    pub data: Arc<Pattern>,
    pub sampling: Sampling,
    /// Ignored when the data carry σ, unless it [follows](Weighting::follows).
    pub weighting: Option<Weighting>,
    /// Source spectrum, never refined. The first line is the reference: scales, positions
    /// and Lorentz-polarization factors are expressed at its wavelength.
    pub lines: Vec<Line>,
    pub radiation: Radiation,
    /// Finger-Cox-Jephcoat sample and receiving-slit half-height over radius, the starting
    /// values of `pattern/S_L` and `pattern/H_L`.
    pub axial: Option<[f64; 2]>,
    /// `None` for the Thompson-Cox-Hastings function; only this one and
    /// [`PseudoVoigt`](crate::engine::Symmetric::PseudoVoigt), with an [`Asymmetry`] or without, take `axial`.
    ///
    /// [`Asymmetry`]: crate::engine::Asymmetry
    pub shape: Option<PeakShape>,
    /// Bragg-Brentano radius; enables `pattern/displacement` (mm), but not beside
    /// [`TermSpec::FixedIncidence`](crate::engine::TermSpec) or `Transmission`.
    pub radius_mm: Option<f64>,
    pub phases: Vec<Phase>,
    pub background_terms: usize,
    /// Added to the polynomial.
    pub background_parts: Vec<Arc<dyn Background>>,
    /// Shortest wave of the background, in points, that [`crate::engine::fourier_filter`] takes from what
    /// the fit leaves. The data have to be evenly spaced.
    pub background_filter: Option<usize>,
    /// The background of a fit is nowhere below it.
    pub background_least: Option<f64>,
    /// Of one fit; see [`Outcome::iterations`].
    pub max_iterations: usize,
    /// Effects on the peaks besides those the fields above describe.
    pub terms: Vec<Arc<dyn Term>>,
}

impl Setup {
    /// Wavelength of the reference line.
    #[must_use]
    pub fn wavelength(&self) -> f64 {
        self.lines.first().map_or(f64::NAN, |line| line.wavelength)
    }

    /// The σ used in refinement, or before it where they [follow](Weighting::follows), each
    /// divided by the root of the [weight](IntensityList::weights) of its phase; `None` until a
    /// weighting is chosen.
    #[must_use]
    pub fn sigma(&self) -> Option<Vec<f64>> {
        self.errors().map(|sigma| self.weighed(sigma))
    }

    /// [`Self::sigma`] without the weights of the phases, which say nothing of the errors.
    #[must_use]
    pub fn errors(&self) -> Option<Vec<f64>> {
        if let Some(sigma) = &self.data.sigma {
            if self.weighting == Some(Weighting::Common) {
                let sum: f64 = sigma.iter().map(|sigma| sigma * sigma).sum();
                return Some(vec![(sum / sigma.len() as f64).sqrt(); sigma.len()]);
            }
            return Some(sigma.clone());
        }
        let y = &self.data.intensity;
        match self.weighting? {
            Weighting::Sqrt | Weighting::Likelihood | Weighting::Shelx { .. } => {
                Some(y.iter().map(|value| value.max(1.0).sqrt()).collect())
            }
            Weighting::Unit => Some(vec![1.0; y.len()]),
            Weighting::Common | Weighting::Chi2 => None,
        }
    }

    pub(crate) fn weighed(&self, sigma: Vec<f64>) -> Vec<f64> {
        match IntensityList::of(self) {
            Some(list) if !list.weights.is_empty() => {
                let numbers = &self.data.two_theta;
                let own = numbers.iter().map(|number| list.weight(*number));
                own.zip(sigma).map(|(w, sigma)| sigma / w.sqrt()).collect()
            }
            _ => sigma,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum State {
    Fixed,
    Free { min: Option<f64>, max: Option<f64> },
    Tied(Formula),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Param {
    pub value: f64,
    pub state: State,
}

pub type Params = BTreeMap<String, Param>;

/// Where a running refinement is.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Step {
    /// Goes on when a fit is repeated for other reflections or weights.
    pub iteration: usize,
    /// Reduced χ².
    pub chi2: f64,
}

/// The model at a step of a running refinement.
#[derive(Debug)]
pub struct Watched {
    /// All parameters of the model, tied ones too.
    pub params: Params,
    /// By pattern, as [`Fitted::extracted`] has them, but without esds.
    pub extracted: Vec<Vec<crate::engine::Extracted>>,
}

/// Under one lock, so that the model is that of the step.
#[derive(Clone, Debug)]
struct Latest {
    step: Step,
    model: Option<Arc<Watched>>,
}

/// Watches and stops a refinement from another thread; clones act on the same one.
#[derive(Clone, Debug, Default)]
pub struct Control {
    cancel: CancellationToken,
    latest: Arc<Mutex<Option<Latest>>>,
    watched: Arc<AtomicBool>,
    /// Every step from [`Self::keep`] on.
    kept: Arc<Mutex<Option<Vec<Latest>>>>,
    /// Iterations of the fits before the present one.
    before: usize,
    /// Of the fit before the present one.
    undetermined: BTreeMap<String, Vec<String>>,
    measured: Option<Arc<Measured>>,
}

/// What a fit has measured, with its unknowns.
#[derive(Clone, Debug)]
pub(crate) struct Measured {
    pub free: Vec<String>,
    pub curvature: Curvature,
}

impl Control {
    /// Takes effect at the next iteration.
    pub fn cancel(&self) {
        let _ = self.cancel.request("cancelled by caller");
    }

    #[must_use]
    pub fn is_cancelled(&self) -> bool {
        self.cancel.is_requested()
    }

    #[must_use]
    pub fn step(&self) -> Option<Step> {
        let latest = self.latest.lock().unwrap_or_else(PoisonError::into_inner);
        latest.as_ref().map(|latest| latest.step)
    }

    /// From the next step on, keeps the model for [`Self::watched`]. An unwatched fit does not
    /// collect it.
    pub fn watch(&self) {
        self.watched.store(true, Ordering::Relaxed);
    }

    /// The latest step and the model there. Steps are the start and what the fit accepted, never
    /// what it only tried.
    #[must_use]
    pub fn watched(&self) -> Option<(Step, Arc<Watched>)> {
        let latest = self.latest.lock().unwrap_or_else(PoisonError::into_inner);
        let latest = latest.as_ref()?;
        Some((latest.step, Arc::clone(latest.model.as_ref()?)))
    }

    /// From the next step on, keeps every one with its model for [`Self::kept`].
    pub fn keep(&self) {
        let mut kept = self.kept.lock().unwrap_or_else(PoisonError::into_inner);
        kept.get_or_insert_default();
    }

    /// The steps kept, without the first `seen`.
    #[must_use]
    pub fn kept(&self, seen: usize) -> Vec<(Step, Arc<Watched>)> {
        let kept = self.kept.lock().unwrap_or_else(PoisonError::into_inner);
        let steps = kept.iter().flatten().skip(seen);
        steps
            .filter_map(|own| Some((own.step, Arc::clone(own.model.as_ref()?))))
            .collect()
    }

    /// Hands out [`Self::kept`] and begins anew.
    #[must_use]
    pub fn take_kept(&self) -> Vec<(Step, Arc<Watched>)> {
        let steps = self.kept(0);
        let mut kept = self.kept.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(kept) = &mut *kept {
            kept.clear();
        }
        steps
    }

    /// For a fit that starts where another ended.
    pub(crate) fn following(&self, before: &Outcome) -> Self {
        Self {
            before: before.iterations,
            undetermined: before.undetermined.clone(),
            measured: before.measured.clone(),
            ..self.clone()
        }
    }

    /// With the `iterations` of the present fit.
    pub(crate) fn total(&self, iterations: usize) -> usize {
        self.before + iterations
    }

    /// Held where the fit before this one ended.
    pub(crate) fn undetermined(&self) -> &BTreeMap<String, Vec<String>> {
        &self.undetermined
    }

    /// What the fit before this one measured, if its unknowns were `free` and no others.
    pub(crate) fn measured(&self, free: &[String]) -> Option<&Curvature> {
        let measured = self.measured.as_ref()?;
        (measured.free == free).then_some(&measured.curvature)
    }

    pub(crate) fn report(&self, step: Step, model: impl FnOnce() -> Option<Watched>) {
        let mut kept = self.kept.lock().unwrap_or_else(PoisonError::into_inner);
        let watched = self.watched.load(Ordering::Relaxed) || kept.is_some();
        let model = watched.then(model).flatten().map(Arc::new);
        let latest = Latest { step, model };
        if let Some(kept) = &mut *kept
            && latest.model.is_some()
        {
            kept.push(latest.clone());
        }
        *self.latest.lock().unwrap_or_else(PoisonError::into_inner) = Some(latest);
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    Converged,
    NotConverged(String),
    Cancelled,
}

/// One non-fixed parameter after refinement.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Value {
    pub name: String,
    pub value: f64,
    pub esd: Option<f64>,
    pub at_bound: bool,
    /// The limits and conditions that keep it there; empty in projects saved without them.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub held_by: Vec<String>,
}

/// Weight fraction of a phase in a mixture whose phases are all crystalline and all in the model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Fraction {
    pub phase: String,
    pub value: f64,
    pub esd: Option<f64>,
    /// Brindley's factor, which divides the mass that the scale stands for.
    pub microabsorption: Option<f64>,
}

/// How the crystallites of a phase lie.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Texture {
    pub phase: String,
    pub distribution: Distribution,
}

/// The fit of one pattern.
#[derive(Clone, Debug)]
pub struct Fitted {
    pub name: String,
    /// `free` counts the parameters that this pattern has a say in.
    pub factors: RFactors,
    /// Empty for a single phase and for a Le Bail fit.
    pub fractions: Vec<Fraction>,
    /// Of the phases with a [`crate::engine::Harmonics`]; empty for a Le Bail fit.
    pub textures: Vec<Texture>,
    pub phases: Vec<Phase>,
    /// The reflections of a Le Bail fit; empty for any other.
    pub extracted: Vec<crate::engine::Extracted>,
    pub calculated: Vec<f64>,
    pub background: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct Outcome {
    pub status: Status,
    /// Of all fits when it was repeated for other reflections or weights.
    pub iterations: usize,
    /// Of the patterns with [`Weighting::Likelihood`]: 2 Σ (y ln(y/c) - (y - c)) in counts.
    pub deviance: Option<f64>,
    /// Over all patterns, with their weights.
    pub factors: RFactors,
    pub values: Vec<Value>,
    /// Pairs of parameters the engine could not separate.
    pub unresolved: Vec<(String, String)>,
    /// Parameters held where the data say nothing more of them, with those that can make up for
    /// each.
    pub undetermined: BTreeMap<String, Vec<String>>,
    /// Reasons the values can be further off than their esds say.
    pub warnings: Vec<String>,
    /// Beside the patterns, whose factors leave them out.
    pub restraints: Vec<Restrained>,
    /// Scaled as the esds are. Without a free parameter there is none.
    pub covariance: Option<Covariance>,
    pub params: Params,
    pub patterns: Vec<Fitted>,
    /// `None` with extracted intensities, whose number another cell changes.
    pub(crate) measured: Option<Arc<Measured>>,
}
