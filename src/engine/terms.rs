//! What scales, shifts, broadens and shapes a peak. A new effect is one more [`Term`]; the loop
//! over the reflections and the least squares know none of them.

use std::f64::consts::LN_2;
use std::fmt::Debug;
use std::ops::Range;
use std::sync::Arc;

use phasesmith_core::GridView;
use serde::{Deserialize, Serialize};

use crate::engine::axial::{self, Axial, Tail};
use crate::engine::background::Momenta;
use crate::engine::energy::EnergyDetector;
use crate::engine::list::ListKind;
use crate::engine::model::{Line, Phase, Setup};
use crate::engine::paired::Paired;
use crate::engine::plate::RoughnessAtIncidence;
use crate::engine::sampling::Nodes;
use crate::engine::shapes::{
    Accumulation, Along, Analytic, Drawn, Moves, Numbers, PeakShape, Samples, Symmetric, Voigt,
    accumulate, asymmetry_factor,
};
use crate::engine::tails::{Pulse, scaled_erfc};
use crate::engine::tof::{Bank, is_of_times};
use crate::engine::{
    AngleCurve, Beam, BeckerCoppens, BeckerCoppensForm, Capillary, CellAxis, Component,
    CorrelatedStrain, DirectedPart, DirectedStrain, Distribution, EnergyDispersive, EngineError,
    Extinction, ExtinctionModel, ExtinctionPart, Extinguished, ExtraSize, Film, FilmLayer,
    FixedIncidence, HarmonicStrain, Harmonics, HklFactor, HklFactors, HklShift, HklShifts,
    Integrated, IntensityCurve, IntensityList, LineAbsorption, LineThickness, Lorentz, LorentzLaw,
    MagneticDomain, MagneticDomains, MagneticLines, March, ModeAmplitudes, MosaicSpread, Offset,
    Oriented, OverallDisplacement, Overflow, PairDistribution, PhaseShift, PhaseZero, Pitschke,
    Plate, PlateLine, PoleDensity, PoleShare, Poles, Radiation, ResolutionFile, Roughness,
    SatelliteSize, Single, Size, SizeShape, Strain, StrainComponent, TextureAxis, TextureMixture,
    TimeOfFlight, Transmission, Turbostratic, VariableSlit, upstream,
};

/// Largest axial span, in FWHM, that [`Axial`] integrates to 0.1 % of the height.
const AXIAL_SPAN: f64 = 24.0;
pub(crate) const UNLIMITED: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];

#[derive(Clone, Debug)]
pub struct Parameter {
    /// `pattern/…` or `<phase>/…`
    pub name: String,
    pub default: f64,
    pub limits: [f64; 2],
    /// Changes nothing but intensities, so that a Le Bail extraction cannot determine it.
    pub intensity_only: bool,
    /// What to say when it is refined.
    pub caution: Option<String>,
}

impl Parameter {
    #[must_use]
    pub fn new(name: &str, default: f64) -> Self {
        Self {
            name: name.to_owned(),
            default,
            limits: UNLIMITED,
            intensity_only: false,
            caution: None,
        }
    }
}

/// `offset + Σ coefficient × parameter ≥ 0`, which the refinement keeps.
#[derive(Clone, Debug)]
pub struct Condition {
    pub offset: f64,
    pub terms: Vec<(String, f64)>,
    /// Those of `terms` that only move what the condition is about, as the cell does the place of a
    /// line whose width it keeps: a fit that ends here does not hold them.
    pub beside: Vec<String>,
    /// How far below 0 rounding may take it.
    pub slack: f64,
    /// What is wrong when it does not hold.
    pub broken: String,
}

impl Condition {
    /// That shares which leave the rest to another do not add up to more than 1.
    pub(crate) fn of_shares(names: &[String]) -> Self {
        Self {
            offset: 1.0,
            terms: names.iter().map(|name| (name.clone(), -1.0)).collect(),
            beside: Vec::new(),
            slack: 1.0e-9,
            broken: format!("{} add up to more than 1", names.join(", ")),
        }
    }
}

/// What can give reflections of one phase widths of their own.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RayKind {
    pub magnetic: bool,
    /// From 1: the harmonic of a modulated structure, or the place of k among the waves of a
    /// magnetic one. `None` for the reflections of the average structure.
    pub satellite: Option<usize>,
    /// The reflection of the lattice that a satellite is listed by; of any other, its own indices.
    pub main: Option<[i32; 3]>,
}

/// One emission line diffracted by one set of planes.
#[derive(Clone, Debug)]
pub struct Ray {
    /// Position in [`Setup::phases`].
    pub phase: usize,
    /// Not whole for a satellite.
    pub hkl: [f64; 3],
    pub kind: RayKind,
    /// a, b, c (Å) and α, β, γ (degrees).
    pub cell: [f64; 6],
    pub line: Line,
    /// Position of `line` in [`Setup::lines`].
    pub source: usize,
    /// Degrees. The Bragg angle for an intensity or a shift, the shifted angle for a width.
    pub two_theta: f64,
}

impl Ray {
    /// The indices if they are whole, for rules that have no meaning between them.
    #[must_use]
    pub fn whole(&self) -> Option<[i32; 3]> {
        whole(self.hkl)
    }
}

pub(crate) fn whole(hkl: [f64; 3]) -> Option<[i32; 3]> {
    (hkl.iter().all(|x| x.fract() == 0.0)).then(|| hkl.map(|x| x as i32))
}

/// How `value` breaks these limits, of which an infinite one is none.
pub(crate) fn beyond(value: f64, [low, high]: [f64; 2]) -> String {
    if value < low && low < high {
        format!("below the lower limit {low}")
    } else if value > high && low < high {
        format!("above the upper limit {high}")
    } else if low < high {
        "not a finite number".into()
    } else {
        format!("with the lower limit {low} not below the upper limit {high}")
    }
}

/// A value and its derivatives.
#[derive(Clone, Debug)]
pub struct Effect {
    pub value: f64,
    /// At a constant cell.
    pub by_two_theta: f64,
    /// At constant 2θ, by a relative change of all wavelengths and their widths together.
    pub by_wavelength: f64,
    /// At constant 2θ.
    pub by_cell: [f64; 6],
    /// In the order of [`Term::parameters`].
    pub by_parameters: Vec<f64>,
}

/// Where in the specimen a line comes from, with exponentially falling weight.
#[derive(Clone, Debug)]
pub struct Depth {
    /// Added to 2θ (degrees) per attenuation length of depth.
    pub shift: Effect,
    /// Depth of the specimen in attenuation lengths.
    pub lengths: Effect,
}

/// The share of a line that one depth contributes, and where it puts it.
pub(crate) struct Layer {
    pub share: Effect,
    pub shift: Effect,
}

#[derive(Clone, Debug)]
pub struct Widths {
    /// Of the Gaussian part (deg²).
    pub variance: Effect,
    /// FWHM of the Lorentzian part (degrees).
    pub lorentzian: Effect,
    /// What one reflection adds to its FWHM and to its η, for a split shape to those of the low
    /// half and then of the other.
    pub form: Option<Box<[Effect; 4]>>,
}

impl Widths {
    pub(crate) fn by_two_theta(&self) -> Broadening {
        let mut all = Broadening::default();
        all[0] = self.variance.by_two_theta;
        all[1] = self.lorentzian.by_two_theta;
        for (slope, part) in all[FORM..]
            .iter_mut()
            .zip(self.form.iter().flat_map(|own| &**own))
        {
            *slope = part.by_two_theta;
        }
        all
    }
}

/// Rates (1/µs) at which the pulse of a source rises and falls, and the share of its slow part.
#[derive(Clone, Debug)]
pub struct Tails {
    pub rise: Effect,
    pub fall: Effect,
    pub share: Effect,
}

fn is_none_of_them(count: &usize) -> bool {
    *count == 0
}

/// How to make a [`Term`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TermSpec {
    Capillary {
        mu_r: f64,
    },
    /// [`LineAbsorption::new`]
    LineAbsorption {
        line: usize,
        mu_r: f64,
    },
    /// [`LineThickness::new`]
    LineThickness {
        line: usize,
        mu_t: f64,
    },
    Plate {
        mu_per_cm: f64,
        thickness_mm: Option<f64>,
        radius_mm: Option<f64>,
        #[serde(default)]
        lines: Vec<PlateLine>,
    },
    /// [`FixedIncidence::new`]
    FixedIncidence {
        /// Degrees to the surface.
        incidence: f64,
    },
    /// [`Transmission::new`]
    Transmission {
        mu_t: f64,
        incidence: Option<f64>,
    },
    /// [`Film::new`]
    Film {
        layers: Vec<FilmLayer>,
    },
    /// [`crate::engine::VariableSlit`]
    VariableSlit,
    /// [`Overflow::new`]
    Overflow {
        two_theta: f64,
    },
    /// [`crate::engine::Lorentz`]
    Lorentz {
        factor: LorentzLaw,
    },
    /// [`IntensityCurve::new`]
    IntensityCurve {
        curve: AngleCurve,
    },
    /// [`PhaseShift::new`]
    PhaseShift {
        phase: usize,
        /// [`PhaseShift::with_cos_2theta`]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        cos_2theta: bool,
    },
    /// [`PhaseZero::new`]
    PhaseZero {
        phase: usize,
    },
    /// [`ModeAmplitudes::new`]
    ModeAmplitudes {
        phase: usize,
        names: Vec<String>,
    },
    /// [`MagneticDomains::new`]
    MagneticDomains {
        phase: usize,
        domains: Vec<MagneticDomain>,
    },
    Roughness {
        p: f64,
        q: f64,
    },
    Pitschke {
        c: f64,
        tau: f64,
    },
    /// Makes the wavelength a parameter, `pattern/wavelength`: that of the first line, with which
    /// the others and all widths change in proportion. f′ and f″ stay those of the given lines.
    Wavelength,
    /// `pattern/wavelength2`: the second of [`Setup::lines`], `line` = 1, has a wavelength of its
    /// own, which stays where `pattern/wavelength` moves the others. Its width goes with it.
    LineWavelength {
        line: usize,
    },
    /// `pattern/ratio2`: the intensity of the second of [`Setup::lines`], `line` = 1, over that of
    /// the first, in place of the ratio of their weights, from which it starts.
    LineRatio {
        line: usize,
    },
    /// [`SmallestSpacing::new`]
    SmallestSpacing {
        phase: usize,
        d: f64,
    },
    /// [`HeldBackground::new`]
    HeldBackground {
        iterations: usize,
    },
    /// [`LeastMeasured::new`]
    LeastMeasured {
        share: f64,
    },
    /// [`SmallestMagneticSpacing::new`]
    SmallestMagneticSpacing {
        phase: usize,
        d: f64,
    },
    /// [`SmallestSatelliteSpacing::new`]
    SmallestSatelliteSpacing {
        phase: usize,
        d: f64,
    },
    /// `pattern/U2`, `pattern/V2` and `pattern/W2`, which add to U, V and W for the second of
    /// [`Setup::lines`], `line` = 1, and so on.
    LineWidths {
        line: usize,
    },
    /// The same for the lines of one phase alone: `<phase>/U2`, `<phase>/V2` and `<phase>/W2`.
    PhaseLineWidths {
        phase: usize,
        line: usize,
    },
    /// [`Offset::new`]
    Offset {
        radius_mm: f64,
    },
    March {
        /// Position in [`Setup::phases`].
        phase: usize,
        direction: [i32; 3],
        axis: TextureAxis,
        r: f64,
    },
    /// [`TextureMixture::new`]
    TextureMixture {
        phase: usize,
        axis: TextureAxis,
        density: PoleDensity,
        parts: Vec<PoleShare>,
        rest: Option<Poles>,
    },
    /// [`Oriented`]
    Oriented {
        phase: usize,
        direction: [i32; 3],
    },
    /// [`HklFactors`]
    HklFactors {
        phase: usize,
        factors: Vec<HklFactor>,
        /// [`HklFactors::with_only_listed`]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        only_listed: bool,
    },
    /// [`Turbostratic`]
    Turbostratic {
        phase: usize,
        stacking: CellAxis,
        layers: u32,
        /// [`Turbostratic::with_broadening`]
        #[serde(default, skip_serializing_if = "crate::engine::model::is_zero")]
        broadening: f64,
    },
    Harmonics {
        phase: usize,
        order: usize,
        axis: TextureAxis,
    },
    /// [`Strain::new`]
    Strain {
        phase: usize,
        strain: f64,
        mixing: f64,
    },
    /// [`CorrelatedStrain::new`]
    CorrelatedStrain {
        phase: usize,
        components: Vec<StrainComponent>,
        mixing: f64,
    },
    /// [`DirectedStrain::new`]
    DirectedStrain {
        phase: usize,
        parts: Vec<DirectedPart>,
        mixing: f64,
    },
    /// [`HarmonicStrain::new`]
    HarmonicStrain {
        phase: usize,
        /// Δd/d
        strain: f64,
        order: usize,
        mixing: f64,
    },
    /// [`Size::new`]
    Size {
        phase: usize,
        /// Å
        diameter: f64,
        mixing: f64,
        shape: SizeShape,
        #[serde(default)]
        extra: Vec<ExtraSize>,
    },
    HklShifts {
        phase: usize,
        shifts: Vec<HklShift>,
    },
    /// [`Single::new`]
    Single {
        phase: usize,
        reflections: Vec<[i32; 3]>,
        /// [`Single::of_axis`]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        of_axis: bool,
        /// [`Single::with_pulse`]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        pulse: bool,
        /// [`Single::with_sides`]
        #[serde(default, skip_serializing_if = "is_none_of_them")]
        sides: usize,
    },
    /// [`MagneticLines::new`]
    MagneticLines {
        phase: usize,
    },
    /// [`SatelliteSize::new`]
    SatelliteSize {
        phase: usize,
    },
    /// [`OverallDisplacement::new`]
    OverallDisplacement {
        phase: usize,
        /// Å²
        b: f64,
    },
    /// [`Extinction::new`]
    Extinction {
        phase: usize,
        model: ExtinctionModel,
        start: f64,
    },
    /// [`BeckerCoppens::new`]
    BeckerCoppens {
        phase: usize,
        solution: BeckerCoppensForm,
        distribution: MosaicSpread,
        part: ExtinctionPart,
        /// µm
        radius: f64,
        /// Per radian.
        mosaic: f64,
        /// mm
        path: f64,
    },
    /// [`ResolutionFile::new`]
    ResolutionFile {
        text: String,
        res: i32,
        #[serde(default)]
        bank: usize,
        wavelengths: Option<[f64; 2]>,
    },
    /// [`Bank::new`]
    TimeOfFlight(TimeOfFlight),
    /// [`EnergyDetector::new`]
    EnergyDispersive(EnergyDispersive),
    Intensities(IntensityList),
    PairDistribution(PairDistribution),
}

impl TermSpec {
    /// Whether it says that the specimen is a plate whose displacement does not move the lines as
    /// cos θ, so that there is no `pattern/displacement`; [`TermSpec::Offset`] has the law for it.
    #[must_use]
    pub fn is_plate_in_transmission_or_fixed(&self) -> bool {
        matches!(
            self,
            Self::FixedIncidence { .. } | Self::Transmission { .. }
        )
    }

    pub fn build(&self, phases: &[Phase]) -> Result<Arc<dyn Term>, EngineError> {
        let phase = |index: usize| {
            let phase = phases.get(index);
            phase.ok_or_else(|| {
                EngineError::Unsupported(format!("a term is for phase {index}, which is missing"))
            })
        };
        Ok(match *self {
            Self::Capillary { mu_r } => Arc::new(Capillary::new(mu_r)),
            Self::LineThickness { line, mu_t } => Arc::new(LineThickness::new(line, mu_t)),
            Self::LineAbsorption { line, mu_r } => Arc::new(LineAbsorption::new(line, mu_r)),
            Self::FixedIncidence { incidence } => Arc::new(FixedIncidence::new(incidence)?),
            Self::Transmission { mu_t, incidence } => Arc::new(Transmission::new(mu_t, incidence)?),
            Self::Film { ref layers } => Arc::new(Film::new(layers, phases)?),
            Self::VariableSlit => Arc::new(VariableSlit),
            Self::Overflow { two_theta } => Arc::new(Overflow::new(two_theta)?),
            Self::Lorentz { factor } => Arc::new(Lorentz { factor }),
            Self::IntensityCurve { ref curve } => Arc::new(IntensityCurve::new(curve.clone())?),
            Self::PhaseShift {
                phase: index,
                cos_2theta,
            } => {
                let shift = PhaseShift::new(index, phase(index)?);
                Arc::new(match cos_2theta {
                    true => shift.with_cos_2theta(),
                    false => shift,
                })
            }
            Self::PhaseZero { phase: index } => Arc::new(PhaseZero::new(index, phase(index)?)),
            Self::ModeAmplitudes {
                phase: index,
                ref names,
            } => Arc::new(ModeAmplitudes::new(index, phase(index)?, names)?),
            Self::MagneticDomains {
                phase: index,
                ref domains,
            } => Arc::new(MagneticDomains::new(index, phase(index)?, domains)?),
            Self::Plate {
                mu_per_cm,
                thickness_mm,
                radius_mm,
                ref lines,
            } => Arc::new(Plate::by_line(
                mu_per_cm,
                thickness_mm,
                radius_mm,
                lines.clone(),
            )?),
            Self::Roughness { p, q } => Arc::new(Roughness { p, q }),
            Self::Pitschke { c, tau } => Arc::new(Pitschke { c, tau }),
            Self::Wavelength => Arc::new(Wavelength),
            Self::LineWavelength { line } => Arc::new(LineWavelength { line }),
            Self::SmallestSpacing { phase: index, d } => {
                Arc::new(SmallestSpacing::new(index, phase(index)?, d)?)
            }
            Self::HeldBackground { iterations } => Arc::new(HeldBackground::new(iterations)?),
            Self::LeastMeasured { share } => Arc::new(LeastMeasured::new(share)?),
            Self::SmallestMagneticSpacing { phase: index, d } => {
                Arc::new(SmallestMagneticSpacing::new(index, phase(index)?, d)?)
            }
            Self::SmallestSatelliteSpacing { phase: index, d } => {
                Arc::new(SmallestSatelliteSpacing::new(index, phase(index)?, d)?)
            }
            Self::LineWidths { line } => Arc::new(LineWidths { line }),
            Self::PhaseLineWidths { phase: index, line } => {
                phase(index)?;
                Arc::new(PhaseLineWidths { phase: index, line })
            }
            Self::LineRatio { line } => Arc::new(LineRatio { line }),
            Self::Offset { radius_mm } => Arc::new(Offset::new(radius_mm)?),
            Self::March {
                phase: index,
                direction,
                axis,
                r,
            } => {
                let march = March::new(index, phase(index)?, direction, axis, r)?;
                Arc::new(march)
            }
            Self::TextureMixture {
                phase: index,
                axis,
                density,
                ref parts,
                rest,
            } => {
                let phase = phase(index)?;
                Arc::new(TextureMixture::new(
                    index, phase, axis, density, parts, rest,
                )?)
            }
            Self::Oriented {
                phase: index,
                direction,
            } => Arc::new(Oriented::new(index, phase(index)?, direction)?),
            Self::HklFactors {
                phase: index,
                ref factors,
                only_listed,
            } => {
                let term = HklFactors::new(index, phase(index)?, factors)?;
                match only_listed {
                    true => Arc::new(term.with_only_listed()),
                    false => Arc::new(term),
                }
            }
            Self::Turbostratic {
                phase: index,
                stacking,
                layers,
                broadening,
            } => {
                let term = Turbostratic::new(index, phase(index)?, stacking, layers)?;
                Arc::new(term.with_broadening(broadening)?)
            }
            Self::Harmonics {
                phase: index,
                order,
                axis,
            } => Arc::new(Harmonics::new(index, phase(index)?, order, axis)?),
            Self::Strain {
                phase: index,
                strain,
                mixing,
            } => Arc::new(Strain::new(index, phase(index)?, strain, mixing)?),
            Self::CorrelatedStrain {
                phase: index,
                ref components,
                mixing,
            } => {
                let strain = CorrelatedStrain::new(index, phase(index)?, components, mixing)?;
                Arc::new(strain)
            }
            Self::DirectedStrain {
                phase: index,
                ref parts,
                mixing,
            } => Arc::new(DirectedStrain::new(index, phase(index)?, parts, mixing)?),
            Self::HarmonicStrain {
                phase: index,
                strain,
                order,
                mixing,
            } => {
                let strain = HarmonicStrain::new(index, phase(index)?, strain, order, mixing)?;
                Arc::new(strain)
            }
            Self::Size {
                phase: index,
                diameter,
                mixing,
                shape,
                ref extra,
            } => {
                let size = Size::new(index, phase(index)?, diameter, mixing, shape, extra)?;
                Arc::new(size)
            }
            Self::HklShifts {
                phase: index,
                ref shifts,
            } => Arc::new(HklShifts::new(index, phase(index)?, shifts)?),
            Self::Single {
                phase: index,
                ref reflections,
                of_axis,
                pulse,
                sides,
            } => {
                let mut own = Single::new(index, phase(index)?, reflections)?.with_sides(sides)?;
                if of_axis {
                    own = own.of_axis();
                }
                Arc::new(if pulse { own.with_pulse() } else { own })
            }
            Self::MagneticLines { phase: index } => {
                Arc::new(MagneticLines::new(index, phase(index)?)?)
            }
            Self::SatelliteSize { phase: index } => {
                Arc::new(SatelliteSize::new(index, phase(index)?)?)
            }
            Self::OverallDisplacement { phase: index, b } => {
                Arc::new(OverallDisplacement::new(index, phase(index)?, b))
            }
            Self::Extinction {
                phase: index,
                model,
                start,
            } => Arc::new(Extinction::new(index, phase(index)?, model, start)),
            Self::BeckerCoppens {
                phase: index,
                solution,
                distribution,
                part,
                radius,
                mosaic,
                path,
            } => {
                let of = (solution, distribution, part);
                let start = [radius, mosaic];
                Arc::new(BeckerCoppens::new(index, phase(index)?, of, start, path)?)
            }
            Self::ResolutionFile {
                ref text,
                res,
                bank,
                wavelengths,
            } => Arc::new(ResolutionFile::new(text, res, bank, wavelengths)?),
            Self::TimeOfFlight(ref bank) => Arc::new(Bank::new(bank)?),
            Self::EnergyDispersive(ref detector) => Arc::new(EnergyDetector::new(detector)?),
            Self::Intensities(ref list) => Arc::new(Integrated::new(list, phases)?),
            Self::PairDistribution(ref own) => Arc::new(Paired::new(own, phases)?),
        })
    }
}

/// One physical effect on the peaks, with its parameters. `values` are in the order of
/// `parameters`.
pub trait Term: Debug + Send + Sync {
    fn parameters(&self) -> Vec<Parameter>;

    /// What a project file keeps of it; a project with a term that has none cannot be saved.
    fn spec(&self) -> Option<TermSpec> {
        None
    }

    /// Where they are not linear, those of the tangent at `values`.
    fn conditions(&self, _values: &[f64]) -> Vec<Condition> {
        Vec::new()
    }

    /// The parameter without which [`Self::conditions`] do not matter: while it is held at 0.
    fn lifts_conditions(&self) -> Option<String> {
        None
    }

    /// The phase whose structure its parameters are part of, one for all patterns.
    fn of_structure(&self) -> Option<usize> {
        None
    }

    /// The magnetic domains of a phase after the first.
    fn domains(&self, _phase: usize) -> &[MagneticDomain] {
        &[]
    }

    /// The share of a magnetic domain of a phase, from 0.
    fn of_domain(&self, _phase: usize, _domain: usize, _values: &[f64]) -> Option<Effect> {
        None
    }

    /// Multiplies the integrated intensity.
    fn intensity(&self, _ray: &Ray, _values: &[f64]) -> Option<Effect> {
        None
    }

    /// Multiplies the integrated intensity by where on the axis of the pattern, in its unit, the
    /// line is: the factor and its slope.
    fn along(&self, _position: f64) -> Option<[f64; 2]> {
        None
    }

    /// Multiplies |F|² itself, before extinction weakens it.
    fn strength(&self, _ray: &Ray, _values: &[f64]) -> Option<Effect> {
        None
    }

    /// What [`Self::strength`] adds to the mean-square displacement (Å²) of all atoms of a phase.
    fn displacement(&self, _phase: usize, _values: &[f64]) -> f64 {
        0.0
    }

    /// Multiplies the integrated intensity too, by the strength of the reflection itself. `square`
    /// is |F|² of the conventional cell in the unit of the beam; `None` for the phases it is not
    /// about.
    fn extinction(
        &self,
        _ray: &Ray,
        _square: f64,
        _beam: Beam,
        _values: &[f64],
    ) -> Option<Extinguished> {
        None
    }

    /// By how much `extinction` is known to be off, as a part of it.
    fn extinction_error(&self, _: &Ray, _square: f64, _: Beam, _values: &[f64]) -> Option<f64> {
        None
    }

    /// The position of a phase in [`Setup::phases`] and how its crystallites lie.
    fn texture(&self, _values: &[f64]) -> Option<(usize, Distribution)> {
        None
    }

    /// What the user has to know about it for data over this range of 2θ.
    fn warnings(&self, _range: [f64; 2]) -> Vec<String> {
        Vec::new()
    }

    /// Whether this term has a list of the reflections of the phase without this one.
    fn unlisted(&self, _phase: usize, _hkl: [f64; 3]) -> bool {
        false
    }

    /// Whether [`Term::shift`] and [`Term::widths`] are in the unit of the axis also where that
    /// is none of angles, and not in degrees 2θ.
    fn is_of_axis(&self) -> bool {
        false
    }

    /// Added to 2θ (degrees).
    fn shift(&self, _ray: &Ray, _values: &[f64]) -> Option<Effect> {
        None
    }

    /// Added to the place of the line in the unit of the axis, whatever that is, besides
    /// [`Self::shift`].
    fn shift_on_axis(&self, _ray: &Ray, _values: &[f64]) -> Option<Effect> {
        None
    }

    /// Spreads the line over the depths of the specimen; at most one term may do so.
    fn depth(&self, _ray: &Ray, _values: &[f64]) -> Option<Depth> {
        None
    }

    /// Added to the widths of the other terms.
    fn widths(&self, _ray: &Ray, _values: &[f64]) -> Option<Widths> {
        None
    }

    /// Whether what [`Self::widths`] and [`Self::tails`] add to a line may be below 0, as no limit
    /// keeps it. The refinement then keeps the widths and rates of this line in total.
    fn may_narrow(&self, _ray: &Ray) -> bool {
        false
    }

    /// Whether the widths and rates are those of single reflections, and not of a phase or the
    /// instrument.
    fn is_of_reflections(&self) -> bool {
        false
    }

    /// What of [`Self::widths`] the crystallites make. `is_resolved` says that the pattern has the
    /// widths of the instrument from elsewhere.
    fn sample(&self, _ray: &Ray, _values: &[f64], _is_resolved: bool) -> Option<Sample> {
        None
    }

    /// The pulse of a time-of-flight source, or what a term adds to its rates.
    fn tails(&self, _ray: &Ray, _values: &[f64]) -> Option<Tails> {
        None
    }
}

/// Widths in degrees 2θ by their cause.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Sample {
    pub size: Breadths,
    pub strain: Breadths,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Breadths {
    pub variance: f64,
    /// FWHM
    pub lorentzian: f64,
}

impl Breadths {
    pub(crate) fn of(widths: &Widths) -> Self {
        Self {
            variance: widths.variance.value,
            lorentzian: widths.lorentzian.value,
        }
    }

    fn add(&mut self, other: Self) {
        self.variance += other.variance;
        self.lorentzian += other.lorentzian;
    }

    /// The integral breadth of the Voigt function: Langford, J. Appl. Cryst. 11 (1978) 10. `None`
    /// without a broadening, or with one below zero.
    #[must_use]
    pub fn breadth(self) -> Option<f64> {
        let gaussian = (2.0 * std::f64::consts::PI * self.variance).sqrt();
        let lorentzian = 0.5 * std::f64::consts::PI * self.lorentzian;
        match (self.variance, self.lorentzian) {
            (v, l) if v < 0.0 || l < 0.0 || v + l == 0.0 => None,
            (0.0, _) => Some(lorentzian),
            _ => {
                let k = lorentzian / (std::f64::consts::PI.sqrt() * gaussian);
                Some(gaussian / scaled_erfc(k))
            }
        }
    }
}

impl Effect {
    pub(crate) fn constant(value: f64, parameters: usize) -> Self {
        Self {
            value,
            by_two_theta: 0.0,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![0.0; parameters],
        }
    }

    pub(crate) fn add(&mut self, other: &Self, own: &Range<usize>) {
        self.value += other.value;
        self.by_two_theta += other.by_two_theta;
        self.by_wavelength += other.by_wavelength;
        for (total, own) in self.by_cell.iter_mut().zip(other.by_cell) {
            *total += own;
        }
        let target = &mut self.by_parameters[own.clone()];
        assert_eq!(target.len(), other.by_parameters.len());
        for (total, own) in target.iter_mut().zip(&other.by_parameters) {
            *total += own;
        }
    }

    pub(crate) fn scaled(mut self, by: f64) -> Self {
        self.value *= by;
        self.by_two_theta *= by;
        self.by_wavelength *= by;
        for v in self.by_cell.iter_mut().chain(&mut self.by_parameters) {
            *v *= by;
        }
        self
    }

    /// 0 without a slope for a value below 0, and with it down to `slack`: at the limit itself the
    /// slope must stay, or the fit could not leave it again.
    pub(crate) fn not_negative(mut self, slack: f64) -> Self {
        let kept = f64::from(u8::from(self.value >= -slack));
        let value = self.value.max(0.0);
        self = self.scaled(kept);
        self.value = value;
        self
    }

    /// `other` depends on the parameters in `own`.
    pub(crate) fn times(mut self, other: &Self, own: &Range<usize>) -> Self {
        let (a, b) = (self.value, other.value);
        let join = |x: f64, y: f64| x * b + a * y;
        self.value = a * b;
        self.by_two_theta = join(self.by_two_theta, other.by_two_theta);
        self.by_wavelength = join(self.by_wavelength, other.by_wavelength);
        for (x, y) in self.by_cell.iter_mut().zip(other.by_cell) {
            *x = join(*x, y);
        }
        assert_eq!(own.len(), other.by_parameters.len());
        for x in &mut self.by_parameters {
            *x *= b;
        }
        let own = &mut self.by_parameters[own.clone()];
        for (x, y) in own.iter_mut().zip(&other.by_parameters) {
            *x += a * y;
        }
        self
    }

    /// 1 / self
    pub(crate) fn inverse(mut self) -> Self {
        let value = 1.0 / self.value;
        let slope = -value * value;
        self.value = value;
        self.by_two_theta *= slope;
        self.by_wavelength *= slope;
        for v in self.by_cell.iter_mut().chain(&mut self.by_parameters) {
            *v *= slope;
        }
        self
    }

    /// Relative to another line of the same planes, whose 2θ changes by `slope` with this one's.
    pub(crate) fn relative_to(self, mut other: Self, slope: f64) -> Self {
        other.by_two_theta *= slope;
        let all = 0..self.by_parameters.len();
        self.times(&other.inverse(), &all)
    }
}

impl Depth {
    /// Attenuation lengths that hold all but e⁻⁹ of the line.
    const REACH: f64 = 9.0;

    /// Shift of the deepest layer that matters.
    pub(crate) fn reach(&self) -> f64 {
        self.shift.value * self.lengths.value.min(Self::REACH)
    }

    /// Quadrature points that keep the profile within 0.05 % of its height, found numerically for
    /// attenuation lengths of 0.05 to 8 FWHM and depths from 0.5 attenuation lengths up.
    pub(crate) fn layers(&self, fwhm: f64) -> f64 {
        4.0 + 5.0 * self.shift.value.abs() / fwhm * self.lengths.value.min(6.0)
    }

    /// The quadrature point `x` on (0, 1) with its `weight`. The depth u = -3 ln(1 - V x), with
    /// V = 1 - exp(-T/3) for T attenuation lengths, leaves the weight exp(-u) du a polynomial in x.
    pub(crate) fn layer(&self, x: f64, weight: f64) -> Layer {
        let total = self.lengths.value;
        let v = -(-total / 3.0).exp_m1();
        let d_v = (-total / 3.0).exp() / 3.0;
        let all = -(-total).exp_m1();
        let left = 1.0 - v * x;
        let depth = -3.0 * (-v * x).ln_1p();
        let d_depth = 3.0 * x * d_v / left;
        let share = 3.0 * v * left * left / all * weight;
        let d_share = share * (d_v / v - 2.0 * x * d_v / left - (-total).exp() / all);
        let effect = |value: f64, by_shift: f64, by_total: f64| {
            let join = |shift: f64, total: f64| by_shift * shift + by_total * total;
            let parameters = (self.shift.by_parameters.iter()).zip(&self.lengths.by_parameters);
            Effect {
                value,
                by_two_theta: join(self.shift.by_two_theta, self.lengths.by_two_theta),
                by_wavelength: join(self.shift.by_wavelength, self.lengths.by_wavelength),
                by_cell: std::array::from_fn(|i| {
                    join(self.shift.by_cell[i], self.lengths.by_cell[i])
                }),
                by_parameters: parameters.map(|(&s, &t)| join(s, t)).collect(),
            }
        };
        Layer {
            share: effect(share, 0.0, d_share),
            shift: effect(depth * self.shift.value, depth, d_depth * self.shift.value),
        }
    }
}

/// Of a detector whose scattering angle stays, so that every reflection has its own wavelength.
pub(crate) trait FixedAngle: Term {
    /// Degrees.
    fn two_theta(&self) -> f64;

    /// Of the line of a d-spacing.
    fn wavelength(&self, d: f64) -> f64 {
        2.0 * d * (0.5 * self.two_theta()).to_radians().sin()
    }

    /// Whether a larger spacing comes later on the axis.
    fn grows_with_spacing(&self) -> bool;

    /// The shortest d-spacing within `margin` of data between `ends`.
    fn shortest(&self, ends: [f64; 2], margin: f64, values: &[f64]) -> Result<f64, EngineError>;

    /// What the rules of a peak shape go by for a line, and the slope by d.
    fn place(&self, ray: &Ray) -> [f64; 2];

    /// Its values at the `ends` of the data, the lower one first.
    fn places(&self, ends: [f64; 2], values: &[f64]) -> Result<[f64; 2], EngineError>;

    /// Of these places of the axis.
    fn momenta(&self, x: &[f64], values: &[f64]) -> Result<Momenta, EngineError>;

    /// How far along the axis, away from 0 or towards it, a line goes per degree of Δ2θ that a term
    /// about the specimen gives.
    fn per_degree(&self, ray: &Ray, values: &[f64]) -> Effect;

    /// Of the source, which then gives the shape of all peaks.
    fn pulse(&self) -> Option<Pulse> {
        None
    }
}

/// The terms of one setup and the parameters of all of them, one after the other.
pub(crate) struct Terms {
    terms: Vec<(Arc<dyn Term>, Range<usize>)>,
    pub parameters: Vec<Parameter>,
    /// On an axis of times or energies; also among the terms, at this place.
    bank: Option<(Arc<dyn FixedAngle>, usize)>,
    /// It is the last of `terms`.
    list: Option<Arc<Integrated>>,
    /// The first of `terms`; the others are [`ModeAmplitudes`].
    paired: Option<Arc<Paired>>,
}

/// Refuses what only the intensities of a list, or those of a crystal, can tell.
pub(crate) fn nothing_of_a_list(setup: &Setup) -> Result<(), EngineError> {
    let list = IntensityList::of(setup).map(|list| list.kind);
    let said = setup.terms.iter().find_map(|term| match term.spec()? {
        TermSpec::Extinction {
            model: ExtinctionModel::Anisotropic,
            ..
        } if list != Some(ListKind::Crystal) => {
            Some("an extinction that depends on the direction needs the intensities of a crystal")
        }
        TermSpec::MagneticDomains { .. } if list.is_none() => {
            Some("magnetic domains need a list of intensities")
        }
        _ => None,
    });
    said.map_or(Ok(()), |said| Err(EngineError::Unsupported(said.into())))
}

impl Terms {
    pub fn new(setup: &Setup, floor: f64) -> Result<Self, EngineError> {
        let x = &setup.data.two_theta;
        let ends = [x[0], x[x.len() - 1]];
        if let Some(weighting) = setup.weighting {
            weighting.check(setup)?;
        }
        let mut extinct = Vec::new();
        for term in &setup.terms {
            match term.spec() {
                Some(own @ TermSpec::MagneticDomains { .. }) => {
                    own.build(&setup.phases)?;
                }
                Some(
                    TermSpec::Extinction { phase, .. } | TermSpec::BeckerCoppens { phase, .. },
                ) => {
                    if extinct.contains(&phase) {
                        return Err(EngineError::Unsupported(format!(
                            "{}: one model of extinction for a phase",
                            setup.phases[phase].name
                        )));
                    }
                    extinct.push(phase);
                }
                _ => {}
            }
        }
        crate::engine::background::Debye::check(setup)?;
        if let Some(own) = PairDistribution::of(setup) {
            own.check(setup)?;
            let paired = Arc::new(Paired::new(&own, &setup.phases)?);
            let mut terms: Vec<Arc<dyn Term>> = vec![paired.clone()];
            let structural = |term: &&Arc<dyn Term>| term.of_structure().is_some();
            terms.extend(setup.terms.iter().filter(structural).cloned());
            let mut own = Self::of(terms, None);
            own.paired = Some(paired);
            return Ok(own);
        }
        if let Some(spec) = TimeOfFlight::of(setup) {
            spec.check(setup)?;
            let bank = Bank::of(setup)?.expect("it has its specification");
            if bank.pulse().is_none() {
                nothing_of_a_pulse(setup)?;
            }
            let bank = Arc::new(bank.with_phases(&setup.phases).over(ends)?);
            return Ok(Self::at_one_angle(setup, bank));
        }
        if let Some(detector) = EnergyDispersive::of(setup) {
            EnergyDispersive::check(setup)?;
            nothing_of_times(setup)?;
            nothing_of_a_pulse(setup)?;
            let detector = EnergyDetector::new(&detector)?;
            let detector = Arc::new(detector.with_phases(&setup.phases).over(ends)?);
            return Ok(Self::at_one_angle(setup, detector));
        }
        if setup.terms.iter().any(|term| term.is_of_axis()) {
            return Err(EngineError::Unsupported(
                "shifts and widths in µs or keV need a time-of-flight or an \
                 energy-dispersive pattern"
                    .into(),
            ));
        }
        nothing_of_times(setup)?;
        nothing_of_a_pulse(setup)?;
        crate::engine::geometry::check(&setup.terms)?;
        let polarization = LorentzPolarization::of(setup);
        if let Some(list) = IntensityList::of(setup) {
            list.check(setup)?;
            let integrated = Arc::new(Integrated::new(&list, &setup.phases)?);
            let is_list =
                |term: &Arc<dyn Term>| matches!(term.spec(), Some(TermSpec::Intensities(_)));
            let mut terms: Vec<_> = setup
                .terms
                .iter()
                .filter(|t| !is_list(t))
                .cloned()
                .collect();
            if list.kind == ListKind::Powder {
                terms.push(Arc::new(polarization));
            }
            terms.push(integrated.clone());
            let mut own = Self::of(terms, None);
            own.list = Some(integrated);
            return Ok(own);
        }
        let mut terms: Vec<Arc<dyn Term>> = vec![
            Arc::new(polarization),
            Arc::new(Zero),
            Arc::new(Emission),
            Arc::new(Resolution::new(
                &setup.phases,
                &LineWidths::of(setup),
                floor,
                ends,
            )),
        ];
        let specs = || setup.terms.iter().filter_map(|term| term.spec());
        if let Some(radius_mm) = setup.radius_mm
            && !specs().any(|spec| spec.is_plate_in_transmission_or_fixed())
        {
            terms.push(Arc::new(Displacement { radius_mm }));
        }
        let except = LineAbsorption::of(&setup.terms);
        let thicknesses = LineThickness::of(&setup.terms);
        let plate = specs().find_map(|spec| match spec {
            TermSpec::Transmission { incidence, .. } => Some(incidence),
            _ => None,
        });
        let fixed = specs().find_map(|spec| match spec {
            TermSpec::FixedIncidence { incidence } => Some(incidence),
            _ => None,
        });
        for term in &setup.terms {
            terms.push(match (term.spec(), plate) {
                (Some(TermSpec::Roughness { p, q }), _) => {
                    let own = Roughness { p, q };
                    match fixed {
                        Some(incidence) => Arc::new(RoughnessAtIncidence { own, incidence }),
                        None => Arc::new(own),
                    }
                }
                (Some(TermSpec::Capillary { mu_r }), _) if !except.is_empty() => {
                    Arc::new(Capillary::new(mu_r).except(except.clone()))
                }
                (Some(TermSpec::Transmission { mu_t, incidence }), _)
                    if !thicknesses.is_empty() =>
                {
                    Arc::new(Transmission::new(mu_t, incidence)?.except(thicknesses.clone()))
                }
                (Some(TermSpec::LineThickness { line, mu_t }), Some(incidence)) => {
                    Arc::new(LineThickness::at_incidence(line, mu_t, incidence))
                }
                _ => term.clone(),
            });
        }
        for line in LineRatio::of(setup) {
            let given = setup.lines[line].weight / setup.lines[0].weight;
            terms.push(Arc::new(Ratio { line, given }));
        }
        Ok(Self::of(terms, None))
    }

    fn at_one_angle(setup: &Setup, bank: Arc<dyn FixedAngle>) -> Self {
        let is_bank = |term: &Arc<dyn Term>| term.spec() == bank.spec();
        let place = setup.terms.iter().position(is_bank).expect("made of it");
        let mut terms = setup.terms.clone();
        terms[place] = bank.clone();
        Self::of(terms, Some((bank, place)))
    }

    fn of(terms: Vec<Arc<dyn Term>>, bank: Option<(Arc<dyn FixedAngle>, usize)>) -> Self {
        let mut parameters = Vec::new();
        let terms = terms.into_iter().map(|term| {
            let first = parameters.len();
            parameters.extend(term.parameters());
            (term, first..parameters.len())
        });
        Self {
            terms: terms.collect(),
            parameters,
            bank,
            list: None,
            paired: None,
        }
    }

    /// The phase whose structure has the parameter `i`.
    pub fn structure_of(&self, i: usize) -> Option<usize> {
        let term = self.terms.iter().find(|(_, own)| own.contains(&i));
        term.and_then(|(term, _)| term.of_structure())
    }

    pub fn paired(&self) -> Option<&Paired> {
        self.paired.as_deref()
    }

    /// Whether the points are neither a list of intensities nor G(r).
    pub fn has_peaks(&self) -> bool {
        self.list.is_none() && self.paired.is_none()
    }

    pub fn list(&self) -> Option<&IntensityList> {
        self.list.as_ref().map(|own| own.list())
    }

    /// Whether [`Self::shared`] has the scale of the component in it.
    pub fn is_apart(&self, component: &Component) -> bool {
        (self.list.as_ref()).is_some_and(|own| own.is_apart(component))
    }

    /// Of a component of the list, `factor` times the fraction of its domain, and times the share of
    /// λ/2 for what that brings.
    pub fn shared(
        &self,
        factor: Effect,
        component: &Component,
        is_half: bool,
        values: &[f64],
    ) -> Effect {
        let (Some(list), Some((_, own))) = (&self.list, self.terms.last()) else {
            return factor;
        };
        let values = &values[own.clone()];
        let share = match is_half {
            true => list.half_share(component, values),
            false => list.share(component, values),
        };
        factor.times(&share, own)
    }

    /// The magnetic domains of a phase; the first alone where it has no others.
    pub fn domains(&self, phase: usize) -> Vec<crate::magnetic::Domain> {
        let others = self.terms.iter().flat_map(|(term, _)| term.domains(phase));
        std::iter::once(crate::magnetic::Domain::FIRST)
            .chain(others.map(Into::into))
            .collect()
    }

    /// `factor` times the share of a magnetic domain.
    pub fn of_domain(&self, factor: Effect, (p, domain): (usize, usize), values: &[f64]) -> Effect {
        self.terms.iter().fold(factor, |factor, (term, own)| {
            match term.of_domain(p, domain, &values[own.clone()]) {
                Some(share) => factor.times(&share, own),
                None => factor,
            }
        })
    }

    pub fn bank(&self) -> Option<&dyn FixedAngle> {
        self.bank.as_ref().map(|(bank, _)| &**bank)
    }

    /// Of the bank, among `values`.
    pub fn of_bank<'a>(&self, values: &'a [f64]) -> &'a [f64] {
        &values[self.place_of_bank()]
    }

    /// Of its parameters.
    pub fn place_of_bank(&self) -> Range<usize> {
        let own = self.bank.as_ref().map(|(_, place)| &self.terms[*place].1);
        own.map_or(0..0, Clone::clone)
    }

    /// On an axis of times or energies: `effect` of the term at `place` in its unit, when it is in
    /// degrees. The angle of a bank follows nothing.
    fn along_axis(
        &self,
        effect: Effect,
        place: usize,
        power: i32,
        ray: &Ray,
        values: &[f64],
    ) -> Effect {
        let Some((bank, own)) = self.bank.as_ref().filter(|(_, own)| *own != place) else {
            return effect;
        };
        let mut whole = self.none();
        whole.add(&effect, &self.terms[place].1);
        if self.terms[place].0.is_of_axis() {
            return whole;
        }
        let own = &self.terms[*own].1;
        let unit = bank.per_degree(ray, &values[own.clone()]);
        (0..power).fold(whole, |whole, _| whole.times(&unit, own))
    }

    fn gather(
        &self,
        total: &mut Effect,
        effect: Effect,
        place: usize,
        power: i32,
        (ray, values): (&Ray, &[f64]),
    ) {
        let effect = self.along_axis(effect, place, power, ray, values);
        let own = match &self.bank {
            Some((_, bank)) if *bank != place => 0..self.parameters.len(),
            _ => self.terms[place].1.clone(),
        };
        total.add(&effect, &own);
    }

    fn settled(&self, mut effect: Effect) -> Effect {
        if self.bank.is_some() {
            effect.by_two_theta = 0.0;
        }
        effect
    }

    /// Of each term, and whether they hold while the parameters that `is_held_at_zero` are.
    pub fn conditions(
        &self,
        values: &[f64],
        is_held_at_zero: impl Fn(&str) -> bool,
    ) -> impl Iterator<Item = (bool, Vec<Condition>)> {
        self.terms.iter().map(move |(term, own)| {
            let lifted = (term.lifts_conditions()).is_some_and(|name| is_held_at_zero(&name));
            (!lifted, term.conditions(&values[own.clone()]))
        })
    }

    fn none(&self) -> Effect {
        Effect::constant(0.0, self.parameters.len())
    }

    pub fn unit(&self) -> Effect {
        Effect::constant(1.0, self.parameters.len())
    }

    pub fn intensity(&self, ray: &Ray, values: &[f64]) -> Effect {
        let all = 0..self.parameters.len();
        let total = self.beside_strength(ray, values);
        total.times(&self.strength(ray, values), &all)
    }

    /// What multiplies an intensity but does not belong to |F|².
    pub fn beside_strength(&self, ray: &Ray, values: &[f64]) -> Effect {
        let total = self.product(values, |term, own| term.intensity(ray, own));
        let mut along = self.terms.iter().filter(|(t, _)| t.along(1.0).is_some());
        let Some(first) = along.next() else {
            return total;
        };
        let position = self.position(ray, values);
        let total = std::iter::once(first)
            .chain(along)
            .fold(total, |total, (term, _)| {
                let [value, slope] = term.along(position.value).expect("it has one");
                let mut factor = position.clone().scaled(slope);
                factor.value = value;
                total.times(&factor, &(0..self.parameters.len()))
            });
        self.settled(total)
    }

    /// Of the line itself, without the shifts of the terms about the specimen.
    fn position(&self, ray: &Ray, values: &[f64]) -> Effect {
        let mut position = self.none();
        match &self.bank {
            Some((bank, place)) => {
                let own = &self.terms[*place].1;
                let shift = bank.shift(ray, &values[own.clone()]);
                position.add(&shift.expect("it has the axis"), own);
            }
            None => {
                position.value = ray.two_theta;
                position.by_two_theta = 1.0;
            }
        }
        position
    }

    fn strength(&self, ray: &Ray, values: &[f64]) -> Effect {
        self.product(values, |term, own| term.strength(ray, own))
    }

    pub fn displacement(&self, phase: usize, values: &[f64]) -> f64 {
        let own = self.terms.iter();
        own.map(|(term, own)| term.displacement(phase, &values[own.clone()]))
            .sum()
    }

    fn product(
        &self,
        values: &[f64],
        factor: impl Fn(&dyn Term, &[f64]) -> Option<Effect>,
    ) -> Effect {
        let total = self.terms.iter().fold(self.unit(), |total, (term, own)| {
            match factor(term.as_ref(), &values[own.clone()]) {
                Some(factor) => total.times(&factor, own),
                None => total,
            }
        });
        self.settled(total)
    }

    /// `factor` of a line with |F|² = `square` of its structure after extinction, and its relative
    /// slope by it.
    pub fn extinguish(
        &self,
        factor: Effect,
        ray: &Ray,
        square: f64,
        beam: Beam,
        values: &[f64],
    ) -> (Effect, f64) {
        if !self.extinguishes(ray, values) {
            return (factor, 0.0);
        }
        let strength = self.strength(ray, values);
        let seen = square * strength.value;
        let (factor, slope) =
            (self.terms.iter()).fold((factor, 0.0), |(factor, slope), (term, own)| {
                match term.extinction(ray, seen, beam, &values[own.clone()]) {
                    Some(own_part) => (
                        factor.times(&own_part.factor, own),
                        slope + own_part.by_square / own_part.factor.value,
                    ),
                    None => (factor, slope),
                }
            });
        let slope_by_structure = slope * strength.value;
        let mut through = strength.scaled(slope * square);
        through.value = 1.0;
        let factor = factor.times(&through, &(0..self.parameters.len()));
        (self.settled(factor), slope_by_structure)
    }

    pub fn extinguishes(&self, ray: &Ray, values: &[f64]) -> bool {
        let mut terms = self.terms.iter();
        terms.any(|(term, own)| {
            term.extinction(
                ray,
                0.0,
                Beam::of(Radiation::Electron),
                &values[own.clone()],
            )
            .is_some()
        })
    }

    /// The largest of the parts by which the extinction of a line with |F|² = `square` is off.
    pub fn extinction_error(&self, ray: &Ray, square: f64, beam: Beam, values: &[f64]) -> f64 {
        let seen = square * self.strength(ray, values).value;
        let terms = self.terms.iter();
        terms
            .filter_map(|(term, own)| term.extinction_error(ray, seen, beam, &values[own.clone()]))
            .fold(
                0.0,
                |most, own| if own.abs() > most.abs() { own } else { most },
            )
    }

    pub fn warnings(&self, range: [f64; 2]) -> Vec<String> {
        let terms = self.terms.iter();
        terms.flat_map(|(term, _)| term.warnings(range)).collect()
    }

    pub fn unlisted(&self, phase: usize, hkl: [f64; 3]) -> bool {
        let mut terms = self.terms.iter();
        terms.any(|(term, _)| term.unlisted(phase, hkl))
    }

    pub fn textures(&self, values: &[f64]) -> Vec<(usize, Distribution)> {
        let terms = self.terms.iter();
        terms
            .filter_map(|(term, own)| term.texture(&values[own.clone()]))
            .collect()
    }

    pub fn shift(&self, ray: &Ray, values: &[f64]) -> Effect {
        let mut total = self.none();
        for (place, (term, own)) in self.terms.iter().enumerate() {
            if let Some(shift) = term.shift(ray, &values[own.clone()]) {
                // A larger spacing comes at a smaller angle and a lower energy, but later.
                let later = (self.bank.as_ref())
                    .is_some_and(|(bank, own)| *own != place && bank.grows_with_spacing())
                    && !term.is_of_axis();
                let shift = if later { shift.scaled(-1.0) } else { shift };
                self.gather(&mut total, shift, place, 1, (ray, values));
            }
            if let Some(shift) = term.shift_on_axis(ray, &values[own.clone()]) {
                total.add(&shift, own);
            }
        }
        self.settled(total)
    }

    pub fn tails(&self, ray: &Ray, values: &[f64]) -> Option<Tails> {
        self.bank()?.pulse()?;
        let [mut rise, mut fall, mut share] = [(); 3].map(|()| self.none());
        for (term, own) in &self.terms {
            if let Some(tails) = term.tails(ray, &values[own.clone()]) {
                rise.add(&tails.rise, own);
                fall.add(&tails.fall, own);
                share.add(&tails.share, own);
            }
        }
        Some(Tails { rise, fall, share })
    }

    pub fn depth(&self, ray: &Ray, values: &[f64]) -> Option<(Depth, Range<usize>)> {
        let mut found = (self.terms.iter())
            .filter_map(|(term, own)| Some((term.depth(ray, &values[own.clone()])?, own.clone())));
        let first = found.next();
        assert!(
            found.next().is_none(),
            "two terms spread the lines in depth"
        );
        first
    }

    /// `factor` and `shift` of one layer of a line.
    pub fn in_layer(
        factor: &Effect,
        shift: &Effect,
        layer: &Layer,
        own: &Range<usize>,
    ) -> (Effect, Effect) {
        let mut shift = shift.clone();
        shift.add(&layer.shift, own);
        (factor.clone().times(&layer.share, own), shift)
    }

    /// The variance is the part above the floor.
    pub fn widths(&self, ray: &Ray, values: &[f64]) -> Widths {
        let mut total = Widths {
            variance: self.none(),
            lorentzian: self.none(),
            form: None,
        };
        for (place, (term, own)) in self.terms.iter().enumerate() {
            if let Some(widths) = term.widths(ray, &values[own.clone()]) {
                let at = (ray, values);
                for (i, part) in widths.form.into_iter().flat_map(|own| *own).enumerate() {
                    let form =
                        (total.form).get_or_insert_with(|| Box::new([(); 4].map(|()| self.none())));
                    let power = i32::from(i % 2 == 0);
                    self.gather(&mut form[i], part, place, power, at);
                }
                self.gather(&mut total.variance, widths.variance, place, 2, at);
                self.gather(&mut total.lorentzian, widths.lorentzian, place, 1, at);
            }
        }
        Widths {
            variance: self.settled(total.variance),
            lorentzian: self.settled(total.lorentzian),
            form: (total.form).map(|own| Box::new(own.map(|part| self.settled(part)))),
        }
    }

    /// Variance, Lorentzian width and the rates of rise and fall without what the phase as a whole
    /// adds to them.
    pub fn without_phase(&self, ray: &Ray, values: &[f64]) -> [f64; 4] {
        let of_none = Ray {
            phase: usize::MAX,
            ..ray.clone()
        };
        let mut total = [(); 4].map(|()| self.none());
        for (place, (term, own)) in self.terms.iter().enumerate() {
            let ray = if term.is_of_reflections() {
                ray
            } else {
                &of_none
            };
            let [variance, lorentzian, rise, fall] = &mut total;
            if let Some(widths) = term.widths(ray, &values[own.clone()]) {
                let at = (ray, values);
                self.gather(variance, widths.variance, place, 2, at);
                self.gather(lorentzian, widths.lorentzian, place, 1, at);
            }
            if let Some(tails) = term.tails(ray, &values[own.clone()]) {
                rise.add(&tails.rise, own);
                fall.add(&tails.fall, own);
            }
        }
        total.map(|effect| effect.value)
    }

    /// See [`Term::may_narrow`].
    pub fn may_narrow(&self, ray: &Ray) -> bool {
        self.terms.iter().any(|(term, _)| term.may_narrow(ray))
    }

    /// What such terms add to the variance, the Lorentzian width and the rates of rise and fall.
    pub fn narrowing(&self, ray: &Ray, values: &[f64]) -> [Effect; 4] {
        let mut total = [(); 4].map(|()| self.none());
        for (place, (term, own)) in self.terms.iter().enumerate() {
            if !term.may_narrow(ray) {
                continue;
            }
            let [variance, lorentzian, rise, fall] = &mut total;
            if let Some(widths) = term.widths(ray, &values[own.clone()]) {
                let at = (ray, values);
                self.gather(variance, widths.variance, place, 2, at);
                self.gather(lorentzian, widths.lorentzian, place, 1, at);
            }
            if let Some(tails) = term.tails(ray, &values[own.clone()]) {
                rise.add(&tails.rise, own);
                fall.add(&tails.fall, own);
            }
        }
        total
    }

    pub fn sample(&self, ray: &Ray, values: &[f64]) -> Sample {
        let specs = self.terms.iter().filter_map(|(term, _)| term.spec());
        let is_file = |spec| matches!(spec, TermSpec::ResolutionFile { .. });
        let is_resolved = specs.into_iter().any(is_file);
        let mut total = Sample::default();
        for (term, own) in &self.terms {
            if let Some(part) = term.sample(ray, &values[own.clone()], is_resolved) {
                total.size.add(part.size);
                total.strain.add(part.strain);
            }
        }
        total
    }
}

fn nothing_of_times(setup: &Setup) -> Result<(), EngineError> {
    let is_file = |spec| matches!(spec, TermSpec::ResolutionFile { res, .. } if is_of_times(res));
    if (setup.terms.iter().filter_map(|term| term.spec())).any(is_file) {
        return Err(EngineError::Unsupported(
            "a resolution file over times of flight needs a time-of-flight pattern".into(),
        ));
    }
    Ok(())
}

fn nothing_of_a_pulse(setup: &Setup) -> Result<(), EngineError> {
    let mut specs = setup.terms.iter().filter_map(|term| term.spec());
    if specs.any(|spec| matches!(spec, TermSpec::Single { pulse: true, .. })) {
        return Err(EngineError::Unsupported(
            "the rise and the fall of the pulse of a single reflection need a time-of-flight \
             pattern whose pulse has them"
                .into(),
        ));
    }
    Ok(())
}

/// Per degree of 2θ, from per radian of θ.
pub(crate) const PER_DEGREE: f64 = 0.5 * std::f64::consts::PI / 180.0;

/// (p + (1 - p) cos² 2θ) / (sin² θ cos θ), with p = 1/(1 + cos² 2θm) for a diffracted-beam
/// monochromator: Cline et al., J. Res. NIST 120 (2015) 173, eqs. (5) and (6), normalized. A `law`
/// takes the place of the Lorentz factor.
#[derive(Debug)]
struct LorentzPolarization {
    polarization: f64,
    law: Option<LorentzLaw>,
}

impl LorentzPolarization {
    fn of(setup: &Setup) -> Self {
        Self {
            polarization: match setup.radiation {
                Radiation::XRay { polarization } => polarization,
                Radiation::Neutron | Radiation::Electron => 1.0,
            },
            law: LorentzLaw::of(&setup.terms),
        }
    }

    /// With its slope by θ (radians); `None` for data that are corrected for both.
    fn at(&self, two_theta: f64) -> Option<[f64; 2]> {
        let theta = (0.5 * two_theta).to_radians();
        let (sin, cos) = theta.sin_cos();
        let (lorentz, relative) = match self.law {
            None => (1.0 / (sin * sin * cos), sin / cos - 2.0 * cos / sin),
            Some(LorentzLaw::InPlane) => (0.5 / (sin * cos), sin / cos - cos / sin),
            Some(LorentzLaw::Corrected) => return None,
        };
        let p = self.polarization;
        let polarization = p + (1.0 - p) * (2.0 * theta).cos().powi(2);
        let d_polarization = -2.0 * (1.0 - p) * (4.0 * theta).sin();
        let d_lorentz = lorentz * relative;
        Some([
            polarization * lorentz,
            d_polarization * lorentz + polarization * d_lorentz,
        ])
    }
}

/// The Lorentz-polarization factor by 2θ (degrees).
pub(crate) fn lorentz_polarization(setup: &Setup) -> impl Fn(f64) -> f64 + use<> {
    let own = LorentzPolarization::of(setup);
    move |two_theta| own.at(two_theta).map_or(1.0, |[value, _]| value)
}

impl Term for LorentzPolarization {
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn intensity(&self, ray: &Ray, _: &[f64]) -> Option<Effect> {
        let [value, slope] = self.at(ray.two_theta)?;
        Some(Effect {
            value,
            by_two_theta: slope * PER_DEGREE,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: Vec::new(),
        })
    }
}

#[derive(Debug)]
struct Zero;

impl Term for Zero {
    fn parameters(&self) -> Vec<Parameter> {
        vec![Parameter::new("pattern/zero", 0.0)]
    }

    fn shift(&self, _: &Ray, values: &[f64]) -> Option<Effect> {
        Some(Effect {
            value: values[0],
            by_two_theta: 0.0,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![1.0],
        })
    }
}

/// Specimen displacement s of a Bragg-Brentano instrument, -2 s cos θ / R: Cline et al., J. Res.
/// NIST 120 (2015) 173, Table 1.
#[derive(Debug)]
struct Displacement {
    radius_mm: f64,
}

impl Term for Displacement {
    fn parameters(&self) -> Vec<Parameter> {
        vec![Parameter::new("pattern/displacement", 0.0)]
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        let (sin, cos) = (0.5 * ray.two_theta).to_radians().sin_cos();
        let unit = (-2.0 / self.radius_mm).to_degrees();
        Some(Effect {
            value: values[0] * unit * cos,
            by_two_theta: -values[0] * unit * sin * PER_DEGREE,
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: vec![unit * cos],
        })
    }
}

/// [`TermSpec::Wavelength`]
#[derive(Debug)]
pub struct Wavelength;

impl Term for Wavelength {
    /// None, for no reflection sees it but through its [`Ray::line`].
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::Wavelength)
    }
}

/// [`TermSpec::LineWavelength`]
#[derive(Debug)]
pub struct LineWavelength {
    pub line: usize,
}

impl LineWavelength {
    /// The lines that have one.
    pub(crate) fn of(setup: &Setup) -> Vec<usize> {
        let specs = setup.terms.iter().filter_map(|term| term.spec());
        specs
            .filter_map(|spec| match spec {
                TermSpec::LineWavelength { line } => Some(line),
                _ => None,
            })
            .collect()
    }
}

impl Term for LineWavelength {
    /// None, for no reflection sees it but through its [`Ray::line`].
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::LineWavelength { line: self.line })
    }
}

/// [`TermSpec::LineRatio`]
#[derive(Debug)]
pub struct LineRatio {
    pub line: usize,
}

impl LineRatio {
    /// The lines that have one.
    pub(crate) fn of(setup: &Setup) -> Vec<usize> {
        let specs = setup.terms.iter().filter_map(|term| term.spec());
        specs
            .filter_map(|spec| match spec {
                TermSpec::LineRatio { line } => Some(line),
                _ => None,
            })
            .collect()
    }

    pub(crate) fn name(line: usize) -> String {
        format!("pattern/ratio{}", line + 1)
    }
}

impl Term for LineRatio {
    /// None, for they are those of [`Ratio`], which knows the weights of the lines.
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::LineRatio { line: self.line })
    }
}

/// What [`LineRatio`] does to the peaks of its line, which have the `given` ratio already.
#[derive(Debug)]
struct Ratio {
    line: usize,
    given: f64,
}

impl Term for Ratio {
    fn parameters(&self) -> Vec<Parameter> {
        vec![Parameter {
            limits: [0.0, f64::INFINITY],
            ..Parameter::new(&LineRatio::name(self.line), self.given)
        }]
    }

    fn intensity(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        (ray.source == self.line).then(|| Effect {
            by_parameters: vec![1.0 / self.given],
            ..Effect::constant(values[0] / self.given, 1)
        })
    }
}

fn check_spacing(phase: &Phase, d: f64) -> Result<(), EngineError> {
    if d.is_finite() && d > 0.0 {
        return Ok(());
    }
    Err(EngineError::Unsupported(format!(
        "{}: a smallest d of {d} Å; it has to be above zero",
        phase.name
    )))
}

/// Leaves the reflections of a phase with a spacing below `d` (Å) out of the pattern.
#[derive(Debug)]
pub struct SmallestSpacing {
    phase: usize,
    d: f64,
}

impl SmallestSpacing {
    /// `index` is the position of `phase` in [`Setup::phases`].
    pub fn new(index: usize, phase: &Phase, d: f64) -> Result<Self, EngineError> {
        check_spacing(phase, d)?;
        Ok(Self { phase: index, d })
    }

    /// What `setup` has for the phase at `index`.
    #[must_use]
    pub fn of(setup: &Setup, index: usize) -> Option<f64> {
        let specs = setup.terms.iter().filter_map(|term| term.spec());
        let own = specs.filter_map(|spec| match spec {
            TermSpec::SmallestSpacing { phase, d } if phase == index => Some(d),
            _ => None,
        });
        own.reduce(f64::max)
    }
}

impl Term for SmallestSpacing {
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::SmallestSpacing {
            phase: self.phase,
            d: self.d,
        })
    }
}

/// Holds the refined parameters of the background where they start for the first iterations, or until
/// the others have converged. The fit then goes on with all of them, and
/// [`Setup::max_iterations`] counts from there.
#[derive(Debug)]
pub struct HeldBackground {
    iterations: usize,
}

impl HeldBackground {
    pub fn new(iterations: usize) -> Result<Self, EngineError> {
        if iterations == 0 {
            return Err(EngineError::Unsupported(
                "a background is held for one iteration or more".into(),
            ));
        }
        Ok(Self { iterations })
    }

    /// What `setup` has, or 0.
    #[must_use]
    pub fn of(setup: &Setup) -> usize {
        let specs = setup.terms.iter().filter_map(|term| term.spec());
        let own = specs.filter_map(|spec| match spec {
            TermSpec::HeldBackground { iterations } => Some(iterations),
            _ => None,
        });
        own.max().unwrap_or(0)
    }
}

impl Term for HeldBackground {
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::HeldBackground {
            iterations: self.iterations,
        })
    }
}

/// Leaves the reflections with less than a share of their profile on measured points, beside an
/// excluded region or an end of the data, out of the R values of the phases and out of
/// [`observed_intensities`](crate::engine::observed_intensities). The fit has them as before.
#[derive(Debug)]
pub struct LeastMeasured {
    share: f64,
}

impl LeastMeasured {
    pub fn new(share: f64) -> Result<Self, EngineError> {
        if !(share > 0.0 && share <= 1.0) {
            return Err(EngineError::Unsupported(format!(
                "the least share of a profile on measured points is above 0 and up to 1, not {share}"
            )));
        }
        Ok(Self { share })
    }

    /// What `setup` has, or 0.
    #[must_use]
    pub fn of(setup: &Setup) -> f64 {
        let specs = setup.terms.iter().filter_map(|term| term.spec());
        let own = specs.filter_map(|spec| match spec {
            TermSpec::LeastMeasured { share } => Some(share),
            _ => None,
        });
        own.fold(0.0, f64::max)
    }
}

impl Term for LeastMeasured {
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::LeastMeasured { share: self.share })
    }
}

/// Leaves what the moments of a phase scatter at a spacing below `d` (Å) out of the pattern, and
/// what its nuclei scatter in.
#[derive(Debug)]
pub struct SmallestMagneticSpacing {
    phase: usize,
    d: f64,
}

impl SmallestMagneticSpacing {
    /// `index` is the position of `phase` in [`Setup::phases`].
    pub fn new(index: usize, phase: &Phase, d: f64) -> Result<Self, EngineError> {
        check_spacing(phase, d)?;
        if phase.magnetic.is_none() {
            return Err(EngineError::Unsupported(format!(
                "{}: a smallest d of the magnetic reflections without a magnetic structure whose \
                 reflections are apart from those of the nuclei",
                phase.name
            )));
        }
        Ok(Self { phase: index, d })
    }

    /// What `setup` has for the phase at `index`.
    #[must_use]
    pub fn of(setup: &Setup, index: usize) -> Option<f64> {
        let specs = setup.terms.iter().filter_map(|term| term.spec());
        let own = specs.filter_map(|spec| match spec {
            TermSpec::SmallestMagneticSpacing { phase, d } if phase == index => Some(d),
            _ => None,
        });
        own.reduce(f64::max)
    }
}

impl Term for SmallestMagneticSpacing {
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::SmallestMagneticSpacing {
            phase: self.phase,
            d: self.d,
        })
    }
}

/// Leaves the satellites of a modulated phase with a spacing below `d` (Å) out of the pattern, and
/// its main reflections in.
#[derive(Debug)]
pub struct SmallestSatelliteSpacing {
    phase: usize,
    d: f64,
}

impl SmallestSatelliteSpacing {
    /// `index` is the position of `phase` in [`Setup::phases`].
    pub fn new(index: usize, phase: &Phase, d: f64) -> Result<Self, EngineError> {
        check_spacing(phase, d)?;
        if phase.modulated.is_none() {
            return Err(EngineError::Unsupported(format!(
                "{}: a smallest d of the satellites of a phase that is not modulated",
                phase.name
            )));
        }
        Ok(Self { phase: index, d })
    }

    /// What `setup` has for the phase at `index`.
    #[must_use]
    pub fn of(setup: &Setup, index: usize) -> Option<f64> {
        let specs = setup.terms.iter().filter_map(|term| term.spec());
        let own = specs.filter_map(|spec| match spec {
            TermSpec::SmallestSatelliteSpacing { phase, d } if phase == index => Some(d),
            _ => None,
        });
        own.reduce(f64::max)
    }
}

impl Term for SmallestSatelliteSpacing {
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::SmallestSatelliteSpacing {
            phase: self.phase,
            d: self.d,
        })
    }
}

/// [`TermSpec::LineWidths`]
#[derive(Debug)]
pub struct LineWidths {
    pub line: usize,
}

impl LineWidths {
    /// The lines that have them, and for which phase if not for all.
    pub(crate) fn of(setup: &Setup) -> Vec<(usize, Option<usize>)> {
        let specs = setup.terms.iter().filter_map(|term| term.spec());
        specs
            .filter_map(|spec| match spec {
                TermSpec::LineWidths { line } => Some((line, None)),
                TermSpec::PhaseLineWidths { phase, line } => Some((line, Some(phase))),
                _ => None,
            })
            .collect()
    }
}

impl Term for LineWidths {
    /// None, for they are those of [`Resolution`], which keeps the sums positive.
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::LineWidths { line: self.line })
    }
}

/// [`TermSpec::PhaseLineWidths`]
#[derive(Debug)]
pub struct PhaseLineWidths {
    pub phase: usize,
    pub line: usize,
}

impl Term for PhaseLineWidths {
    /// Those of [`Resolution`], as for [`LineWidths`].
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::PhaseLineWidths {
            phase: self.phase,
            line: self.line,
        })
    }
}

/// Width of the emission line by Bragg's law, Δ(2θ) = 2 tan θ Δλ/λ.
#[derive(Debug)]
struct Emission;

impl Term for Emission {
    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn widths(&self, ray: &Ray, _: &[f64]) -> Option<Widths> {
        let theta = (0.5 * ray.two_theta).to_radians();
        let relative = ray.line.width / ray.line.wavelength;
        Some(Widths {
            variance: Effect::constant(0.0, 0),
            lorentzian: Effect {
                value: (2.0 * theta.tan() * relative).to_degrees(),
                by_two_theta: relative / theta.cos().powi(2),
                by_wavelength: 0.0,
                by_cell: [0.0; 6],
                by_parameters: Vec::new(),
            },
            form: None,
        })
    }
}

/// Instrument and sample width: Gaussian variance (deg²) U tan² θ + V tan θ + W, Caglioti,
/// Paoletti & Ricci, Nucl. Instrum. 3 (1958) 223, and Lorentzian FWHM (deg) X / cos θ + Y tan θ,
/// Thompson, Cox & Hastings, J. Appl. Cryst. 20 (1987) 79.
#[derive(Debug)]
struct Resolution {
    floor: f64,
    /// 2θ of the data.
    range: [f64; 2],
    phases: usize,
    lines: usize,
    sets: Vec<WidthSet>,
}

/// Parameters that add to those of the same letter in the other sets.
#[derive(Debug)]
struct WidthSet {
    whose: Whose,
    /// Position of the first among the values.
    first: usize,
    /// U, V, W and, but for those of a line, X, Y.
    names: Vec<String>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Whose {
    Pattern,
    Phase(usize),
    Line(usize),
    LineOfPhase(usize, usize),
}

impl Resolution {
    fn new(
        phases: &[Phase],
        lines: &[(usize, Option<usize>)],
        floor: f64,
        range: [f64; 2],
    ) -> Self {
        let named = |prefix: &str| {
            let names = ["U", "V", "W", "X", "Y"].map(|name| format!("{prefix}/{name}"));
            names.to_vec()
        };
        let mut all = vec![(Whose::Pattern, named("pattern"))];
        let own = phases.iter().enumerate().filter(|(_, p)| p.own_widths);
        all.extend(own.map(|(p, phase)| (Whose::Phase(p), named(&phase.name))));
        all.extend(lines.iter().map(|&(line, phase)| {
            let owner = phase.map_or("pattern", |phase| &phases[phase].name);
            let names = ["U", "V", "W"].map(|name| format!("{owner}/{name}{}", line + 1));
            let whose = match phase {
                None => Whose::Line(line),
                Some(phase) => Whose::LineOfPhase(phase, line),
            };
            (whose, names.to_vec())
        }));
        let mut first = 0;
        let set = |(whose, names): (Whose, Vec<String>)| {
            let set = WidthSet {
                whose,
                first,
                names,
            };
            first += set.names.len();
            set
        };
        Self {
            floor,
            range,
            phases: phases.len(),
            // The first has none of its own, and stands for all without.
            lines: lines.iter().map(|own| own.0 + 1).max().unwrap_or(1),
            sets: all.into_iter().map(set).collect(),
        }
    }

    /// Those that a line of a phase has.
    fn of(&self, phase: usize, line: usize) -> Vec<&WidthSet> {
        let whose = [
            Whose::Pattern,
            Whose::Phase(phase),
            Whose::Line(line),
            Whose::LineOfPhase(phase, line),
        ];
        let sets = self.sets.iter();
        sets.filter(|set| whose.contains(&set.whose)).collect()
    }

    /// U, V, W, X and Y of a line, whoever they are of.
    fn sums(&self, ray: &Ray, values: &[f64]) -> [f64; 5] {
        let mut sums = [0.0; 5];
        for set in self.of(ray.phase, ray.source) {
            for (sum, value) in sums[..set.names.len()].iter_mut().zip(&values[set.first..]) {
                *sum += value;
            }
        }
        sums
    }
}

impl Term for Resolution {
    fn parameters(&self) -> Vec<Parameter> {
        let defaults = [0.0, 0.0, 1.0e-3, 0.01, 0.0];
        let pattern = defaults.into_iter().chain(std::iter::repeat(0.0));
        let names = self.sets.iter().flat_map(|set| &set.names);
        names
            .zip(pattern)
            .map(|(n, v)| Parameter::new(n, v))
            .collect()
    }

    /// Positive widths over the data. X / cos θ + Y tan θ has the sign of X + Y sin θ, so its two
    /// ends suffice. A parabola in t = tan θ is nowhere between a and b below the least of its
    /// values there and U a b + V (a + b) / 2 + W, its middle Bernstein coefficient; its value
    /// where two intervals meet lies between the coefficients of the two.
    fn conditions(&self, _values: &[f64]) -> Vec<Condition> {
        const INTERVALS: usize = 32;
        let [low, high] = self.range;
        let half = |two_theta: f64| (0.5 * two_theta).to_radians();
        let [first, last] = [low, high].map(|t| half(t).tan());
        let knot = |i: usize| first + (last - first) * i as f64 / INTERVALS as f64;
        let ends = [[first; 2], [last; 2]];
        let pairs = (0..INTERVALS).map(|i| [knot(i), knot(i + 1)]);
        let gaussian = ends.into_iter().chain(pairs).map(|[a, b]| {
            let middle = 0.5 * (a + b);
            let two_theta = 2.0 * middle.atan().to_degrees();
            (two_theta, -self.floor, [a * b, middle, 1.0, 0.0, 0.0])
        });
        let gaussian: Vec<(f64, f64, [f64; 5])> = gaussian.collect();
        let lorentzian = [low, high].map(|t| (t, 0.0, [0.0, 0.0, 0.0, 1.0, half(t).sin()]));
        // Each sum once, for the refinement needs independent conditions.
        let mut sums: Vec<Vec<&WidthSet>> = Vec::new();
        for phase in 0..self.phases {
            for line in 0..self.lines {
                let sum = self.of(phase, line);
                let same = |other: &Vec<&WidthSet>| {
                    let firsts = |sets: &[&WidthSet]| -> Vec<usize> {
                        sets.iter().map(|set| set.first).collect()
                    };
                    firsts(other) == firsts(&sum)
                };
                if !sums.iter().any(same) {
                    sums.push(sum);
                }
            }
        }
        let of = |sets: Vec<&WidthSet>| {
            let others: Vec<_> = (sets.iter())
                .filter_map(|set| match set.whose {
                    Whose::Pattern => None,
                    Whose::Phase(_) => Some(set.names[0].trim_end_matches("/U").to_owned()),
                    Whose::Line(line) => Some(format!("line {}", line + 1)),
                    Whose::LineOfPhase(_, line) => {
                        let phase = set.names[0].rsplit_once('/').map_or("", |name| name.0);
                        Some(format!("line {} of {phase}", line + 1))
                    }
                })
                .collect();
            let who = match others.as_slice() {
                [] => String::new(),
                others => format!(" of the pattern and {} together", others.join(" and ")),
            };
            let of_line = (sets.iter())
                .any(|set| matches!(set.whose, Whose::Line(_) | Whose::LineOfPhase(..)));
            // X and Y are the same for every line.
            let all = match of_line {
                true => gaussian.clone(),
                false => gaussian.iter().copied().chain(lorentzian).collect(),
            };
            let condition = |&(two_theta, offset, coefficients): &(f64, f64, [f64; 5])| {
                let terms = sets
                    .iter()
                    .flat_map(|set| set.names.iter().zip(coefficients));
                Condition {
                    offset,
                    beside: Vec::new(),
                    slack: self.floor,
                    terms: terms.map(|(name, c)| (name.clone(), c)).collect(),
                    broken: format!(
                        "U, V, W, X, Y{who} give no positive peak width at 2θ = {two_theta:.2}°"
                    ),
                }
            };
            all.iter().map(condition).collect::<Vec<_>>()
        };
        sums.into_iter().flat_map(of).collect()
    }

    /// U, X and Y, once a file has the widths of the instrument. V and W are of neither cause.
    fn sample(&self, ray: &Ray, values: &[f64], is_resolved: bool) -> Option<Sample> {
        let [u, v, w, x, y] = self.sums(ray, values);
        let theta = (0.5 * ray.two_theta).to_radians();
        (is_resolved && v == 0.0 && w == 0.0).then(|| Sample {
            size: Breadths {
                variance: 0.0,
                lorentzian: x / theta.cos(),
            },
            strain: Breadths {
                variance: u * theta.tan().powi(2),
                lorentzian: y * theta.tan(),
            },
        })
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        let sets = self.of(ray.phase, ray.source);
        let [u, v, w, x, y] = self.sums(ray, values);
        let theta = (0.5 * ray.two_theta).to_radians();
        let (tan, secant) = (theta.tan(), 1.0 / theta.cos());
        let variance = u * tan * tan + v * tan + w - self.floor;
        let lorentzian = x * secant + y * tan;
        // At the limit itself the slope must stay, or the fit could not leave it again.
        let slope = |inside: bool| f64::from(u8::from(inside));
        let gauss = slope(variance >= -self.floor);
        let lorentz = slope(lorentzian >= -1.0e-9);
        let by_parameters = |factor: f64, slopes: [f64; 5]| {
            let mut all = vec![0.0; values.len()];
            for set in &sets {
                for (slope, c) in all[set.first..][..set.names.len()].iter_mut().zip(slopes) {
                    *slope = factor * c;
                }
            }
            all
        };
        Some(Widths {
            variance: Effect {
                value: variance.max(0.0),
                by_two_theta: gauss * (2.0 * u * tan + v) * secant * secant * PER_DEGREE,
                by_wavelength: 0.0,
                by_cell: [0.0; 6],
                by_parameters: by_parameters(gauss, [tan * tan, tan, 1.0, 0.0, 0.0]),
            },
            lorentzian: Effect {
                value: lorentzian.max(0.0),
                by_two_theta: lorentz * (x * tan + y * secant) * secant * PER_DEGREE,
                by_wavelength: 0.0,
                by_cell: [0.0; 6],
                by_parameters: by_parameters(lorentz, [0.0, 0.0, 0.0, secant, tan]),
            },
            form: None,
        })
    }
}

pub(crate) type Broadening = [f64; FORM + 4];

/// Where [`Widths::form`] begins there.
pub(crate) const FORM: usize = 5;

/// Every peak as a [`Shape`] needs it.
pub(crate) struct Peaks<'a> {
    /// Where the peaks lie on the axis, with the zero and the displacements.
    pub position: &'a [f64],
    /// What fixes the shape: their Bragg angles, or what [`Along`] says of another axis.
    pub angle: &'a [f64],
    pub intensity: &'a [f64],
    pub widths: &'a [&'a Widths],
    /// On an axis of times.
    pub tails: &'a [&'a Tails],
    /// For each parameter that changes a width or a tail, the slopes of every peak's variance,
    /// Lorentzian width, rise, fall and share, times its intensity.
    pub broadening: &'a [Vec<Broadening>],
    /// For each peak the rows that move with it, of `rows`.
    pub moves: &'a [Vec<Moves>],
    pub rows: usize,
    /// Whether the peaks themselves are asked for.
    pub heights: bool,
}

/// Points of a peak that are calculated at a time, so that they stay in the fastest cache.
pub(crate) const BLOCK: usize = 256;

pub(crate) struct Profile {
    pub accumulation: Accumulation,
    /// First global row by the broadening parameters, and by the shape's own.
    pub broadening: usize,
    pub own: usize,
}

/// The function that turns the widths and the shape's own parameters into peaks. Phases share one
/// or have their own.
pub(crate) trait Shape: Send + Sync {
    fn parameters(&self) -> Vec<Parameter>;

    /// Rules in 2θ, d or E keep their value at the `ends` of the data for the lines outside them.
    fn hold_beyond(&mut self, _ends: [f64; 2]) {}

    /// What keeps the shares of a mixture between 0 and 1 inside the data. A fit can end beyond, so
    /// these do not bind it, but far beyond χ² has minima of its own.
    fn shares(&self) -> Vec<Condition> {
        Vec::new()
    }

    /// What the shape is not defined beyond.
    fn conditions(&self) -> Vec<Condition> {
        Vec::new()
    }

    /// How far (2θ, degrees) the shape spreads a peak that lies at its Bragg angle; `None` where it
    /// is not defined.
    fn end(&self, angle: f64, values: &[f64]) -> Option<f64>;

    /// FWHM that the low- and the high-angle half would have on both sides.
    fn fwhm(&self, angle: f64, widths: &Widths, values: &[f64]) -> Result<[f64; 2], EngineError>;

    /// `None` for a shape that is no mixture of a Gaussian and a Lorentzian.
    fn voigt(
        &self,
        angle: f64,
        widths: &Widths,
        values: &[f64],
    ) -> Result<Option<Voigt>, EngineError>;

    /// Height at `distance` from a peak over that of a Lorentzian of the same area and mean FWHM:
    /// at the centre 1 or the least it can be, elsewhere 1 or the most.
    fn excess(
        &self,
        _distance: f64,
        _angle: f64,
        _widths: &Widths,
        _values: &[f64],
    ) -> Result<f64, EngineError> {
        Ok(1.0)
    }

    /// What to say about a peak spread over `span` FWHM.
    fn warning(&self, span: f64, position: f64) -> Option<String>;

    fn profile(&self, nodes: &Nodes, peaks: &Peaks, values: &[f64])
    -> Result<Profile, EngineError>;
}

/// S/L and H/L.
pub(crate) const AXIAL: [&str; 2] = ["pattern/S_L", "pattern/H_L"];

/// A pseudo-Voigt function, that of Thompson, Cox & Hastings, J. Appl. Cryst. 20 (1987) 79, or one
/// with a rule for η, with the axial divergence of Finger, Cox & Jephcoat, J. Appl. Cryst. 27
/// (1994) 892.
pub(crate) struct PseudoVoigt {
    /// [`takes_axial`](crate::engine::shapes::takes_axial). Its asymmetry multiplies the profile that the
    /// divergence gives, at the distance from the peak's position.
    pub form: Analytic,
    pub axial: Option<Divergence>,
}

/// S/L and H/L, `<owner>/S_L` and `<owner>/H_L`.
pub(crate) struct Divergence {
    pub owner: String,
    pub start: [f64; 2],
}

/// The Thompson-Cox-Hastings width polynomial has a term linear in the Gaussian FWHM, so that its
/// slope by the variance v grows as 1/√v where the Lorentzian width L is left alone; that of a
/// Voigt function is finite there, Γ = L + 1.0743 G²/L (Olivero & Longbothum, J. Quant. Spectrosc.
/// Radiat. Transfer 17 (1977) 233). The variance v²/√(v² + s²) with G² = (κL)² at v = s has
/// that slope for κ = (0.07842/5)/1.0743, and is v to 1 part in 10⁴ from G = 0.12 L.
const VOIGT: f64 = 0.07842 / 5.0 / 1.0743;

/// The Gaussian variance to give the polynomial for the variance `v` and the Lorentzian FWHM `l`,
/// and its slopes by both.
pub(crate) fn voigt_variance(v: f64, l: f64) -> [f64; 3] {
    let unit = VOIGT * VOIGT / (8.0 * LN_2);
    let s = unit * l * l;
    let root = v.hypot(s);
    let cube = root.powi(3);
    [
        v * v / root,
        v * (v * v + 2.0 * s * s) / cube,
        -v * v * s / cube * 2.0 * unit * l,
    ]
}

impl PseudoVoigt {
    /// That of Thompson, Cox and Hastings alone.
    pub(crate) fn plain(floor: f64) -> Self {
        let shape = PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, None);
        Self {
            form: Analytic {
                along: Along::Angle,
                shape,
                floor,
                span: [0.0, 180.0],
                owner: "pattern".into(),
            },
            axial: None,
        }
    }
}

impl Shape for PseudoVoigt {
    fn parameters(&self) -> Vec<Parameter> {
        let pair = |axial: &Divergence| {
            ["S_L", "H_L"]
                .map(|name| format!("{}/{name}", axial.owner))
                .into_iter()
                .zip(axial.start)
                .map(|(name, default)| Parameter {
                    limits: [0.0, f64::INFINITY],
                    ..Parameter::new(&name, default)
                })
                .collect::<Vec<_>>()
        };
        let own = self.form.parameters();
        self.axial.iter().flat_map(pair).chain(own).collect()
    }

    fn hold_beyond(&mut self, ends: [f64; 2]) {
        self.form.hold_beyond(ends);
    }

    fn shares(&self) -> Vec<Condition> {
        self.form.shares()
    }

    fn end(&self, angle: f64, values: &[f64]) -> Option<f64> {
        (0.0 < angle && angle < 180.0).then(|| axial::end(angle, self.split(values).0))
    }

    fn fwhm(&self, angle: f64, widths: &Widths, values: &[f64]) -> Result<[f64; 2], EngineError> {
        self.form.fwhm(angle, widths, self.split(values).1)
    }

    fn voigt(
        &self,
        angle: f64,
        widths: &Widths,
        values: &[f64],
    ) -> Result<Option<Voigt>, EngineError> {
        self.form.voigt(angle, widths, self.split(values).1)
    }

    fn excess(
        &self,
        distance: f64,
        angle: f64,
        widths: &Widths,
        values: &[f64],
    ) -> Result<f64, EngineError> {
        let q = self.form.quantities(angle, widths, self.split(values).1)?;
        let [fwhm, .., a, b] = q.value;
        let z = distance / fwhm;
        let factor = |z: f64| asymmetry_factor(z, a, b)[0];
        Ok(factor(z).max(factor(-z)).max(1.0))
    }

    fn warning(&self, span: f64, position: f64) -> Option<String> {
        (span > AXIAL_SPAN).then(|| {
            format!(
                "the axial divergence spreads the line at {position:.3}° over {span:.1} FWHM; above \
                 {AXIAL_SPAN} its calculated profile may be off by more than 0.1 % of the peak height"
            )
        })
    }

    fn profile(
        &self,
        nodes: &Nodes,
        peaks: &Peaks,
        values: &[f64],
    ) -> Result<Profile, EngineError> {
        match self.form.shape {
            PeakShape::Symmetric(_, None) | PeakShape::Diverging(_, None, _) => {
                self.profile_by::<6>(nodes, peaks, values)
            }
            _ => self.profile_by::<8>(nodes, peaks, values),
        }
    }
}

impl PseudoVoigt {
    /// S/L and H/L, and the parameters of the function.
    fn split<'a>(&self, values: &'a [f64]) -> ([f64; 2], &'a [f64]) {
        match (&self.axial, values) {
            (Some(_), &[sample, detector, ref p @ ..]) => ([sample, detector], p),
            _ => ([0.0; 2], values),
        }
    }

    /// `N` is 6, or 8 with an asymmetry: slopes by position, by angle, S/L, H/L, FWHM, η and the
    /// factors of Fa and Fb.
    fn profile_by<const N: usize>(
        &self,
        nodes: &Nodes,
        peaks: &Peaks,
        values: &[f64],
    ) -> Result<Profile, EngineError> {
        let x = nodes.x.as_slice();
        GridView::new(x).map_err(upstream)?;
        let (heights, own_values) = self.split(values);
        let arcs = 2 * usize::from(self.axial.is_some());
        let own = peaks.broadening.len();
        let rows = own + values.len();
        let prepare = |peak: usize| {
            let (position, angle) = (peaks.position[peak], peaks.angle[peak]);
            let widths = peaks.widths[peak];
            let intensity = peaks.intensity[peak];
            let end = (self.end(angle, values))
                .filter(|_| heights.iter().all(|h| *h >= 0.0))
                .ok_or_else(|| {
                    EngineError::Unsupported(format!(
                        "a peak at {angle}° with S/L and H/L of {heights:?}"
                    ))
                })?;
            let q = self.form.quantities(angle, widths, own_values)?;
            let [fwhm, eta, .., a, b] = q.value;
            // Of the four numbers in their places after the position, the angle, S/L and H/L.
            let chain = |[fwhm, eta, .., a, b]: Numbers| -> [f64; N] {
                let all = [0.0, 0.0, 0.0, 0.0, fwhm, eta, a, b];
                std::array::from_fn(|i| all[i])
            };
            let unit =
                |at: usize| -> [f64; N] { std::array::from_fn(|i| f64::from(u8::from(i == at))) };
            let mut by_angle = q.by_widths(&widths.by_two_theta());
            by_angle
                .iter_mut()
                .zip(q.by_angle)
                .for_each(|(total, slope)| *total += slope);
            let mut by_angle = chain(by_angle);
            by_angle[1] = 1.0;
            let broadening = peaks
                .broadening
                .iter()
                .enumerate()
                .map(|(row, slopes)| (row, chain(q.by_widths(&slopes[peak]))));
            let heights_by = (0..arcs).map(|i| (own + i, unit(2 + i).map(|by| intensity * by)));
            let form = q.by_own.iter().enumerate();
            let form = form.map(|(i, by)| (own + arcs + i, chain(by.map(|by| intensity * by))));
            let chains = broadening.chain(heights_by).chain(form).collect();
            let axial = Axial::new(position, [angle, end], heights, fwhm, eta);
            Ok(Drawn {
                support: 0..x.len(),
                by_position: unit(0),
                by_angle,
                chains,
                with: (axial.near(x), axial.tail(), axial, [position, fwhm, a, b]),
            })
        };
        type With = (Range<usize>, Tail, Axial, [f64; 4]);
        let draw = |drawn: &Drawn<N, With>, on: Range<usize>, samples: &mut Samples<N>| {
            let (near, tail, axial, [position, fwhm, a, b]) = &drawn.with;
            let used = samples.wanted();
            let wanted = std::array::from_fn(|i| i == 0 || used[i - 1]);
            let mut columns = [[0.0; BLOCK]; 9];
            let near = near.start.clamp(on.start, on.end)..near.end.clamp(on.start, on.end);
            let parts = [
                (on.start..near.start, false),
                (near.clone(), true),
                (near.end..on.end, false),
            ];
            for (part, is_near) in parts {
                for x in x[part].chunks(BLOCK) {
                    match is_near {
                        true => {
                            for (i, point) in axial.at(x).iter().enumerate() {
                                (columns.iter_mut().zip(point)).for_each(|(all, v)| all[i] = *v);
                            }
                        }
                        false => tail.at(x, wanted, &mut columns),
                    }
                    if N == 8 {
                        for (i, x) in x.iter().enumerate() {
                            let z = (x - position) / fwhm;
                            let [factor, by_z, by_a, by_b] = asymmetry_factor(z, *a, *b);
                            let value = columns[0][i];
                            (columns[..7].iter_mut()).for_each(|all| all[i] *= factor);
                            columns[1][i] -= value * by_z / fwhm;
                            columns[5][i] -= value * by_z * z / fwhm;
                            columns[7][i] = value * by_a;
                            columns[8][i] = value * by_b;
                        }
                    }
                    samples.extend_columns(x.len(), &columns);
                }
            }
        };
        let accumulation = accumulate(nodes, peaks, rows, prepare, draw)?;
        Ok(Profile {
            accumulation,
            broadening: 0,
            own,
        })
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub(crate) const RAY: Ray = Ray {
        phase: 0,
        hkl: [1.0, 2.0, 3.0],
        kind: RayKind {
            magnetic: false,
            satellite: None,
            main: None,
        },
        cell: [4.0, 5.0, 6.0, 90.0, 100.0, 90.0],
        line: Line {
            wavelength: 1.5406,
            weight: 1.0,
            width: 5.0e-4,
        },
        source: 0,
        two_theta: 0.0,
    };

    fn phase() -> Phase {
        let cif = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/engine/data/general.cif");
        Phase::from_cif("g", cif.as_ref()).unwrap()
    }

    fn compare(what: &str, analytic: f64, up: f64, down: f64, step: f64) {
        let numeric = (up - down) / (2.0 * step);
        let scale = analytic.abs().max(1.0e-9 * up.abs() / step).max(1.0e-12);
        println!("{what}: {analytic:e} {numeric:e}");
        assert!((analytic - numeric).abs() < 1.0e-6 * scale, "{what}");
    }

    /// Of an effect that does not depend on the cell.
    pub(crate) fn check(name: &str, values: &[f64], effect: &dyn Fn(f64, &[f64]) -> Effect) {
        check_at(name, &RAY, values, &|ray, v| effect(ray.two_theta, v));
    }

    pub(crate) fn check_at(
        name: &str,
        ray: &Ray,
        values: &[f64],
        effect: &dyn Fn(&Ray, &[f64]) -> Effect,
    ) {
        for two_theta in [10.0, 80.0, 150.0] {
            let ray = Ray {
                two_theta,
                ..ray.clone()
            };
            for i in 0..6 {
                let moved = |sign: f64| {
                    let mut ray = ray.clone();
                    ray.cell[i] += sign * 1.0e-4;
                    effect(&ray, values).value
                };
                compare(
                    &format!("{name} by cell {i} at {two_theta}"),
                    effect(&ray, values).by_cell[i],
                    moved(1.0),
                    moved(-1.0),
                    1.0e-4,
                );
            }
            let moved = |sign: f64| {
                let mut ray = ray.clone();
                ray.line = ray.line.scaled(1.0 + sign * 1.0e-4);
                effect(&ray, values).value
            };
            compare(
                &format!("{name} by wavelength at {two_theta}"),
                effect(&ray, values).by_wavelength,
                moved(1.0),
                moved(-1.0),
                1.0e-4,
            );
            let effect = |two_theta: f64, values: &[f64]| {
                let ray = Ray {
                    two_theta,
                    ..ray.clone()
                };
                effect(&ray, values)
            };
            let at = effect(two_theta, values);
            assert_eq!(at.by_parameters.len(), values.len());
            let (up, down) = (two_theta + 1.0e-4, two_theta - 1.0e-4);
            compare(
                &format!("{name} by 2θ at {two_theta}"),
                at.by_two_theta,
                effect(up, values).value,
                effect(down, values).value,
                1.0e-4,
            );
            for i in 0..values.len() {
                let moved = |sign: f64| {
                    let mut values = values.to_vec();
                    values[i] += sign * 1.0e-4;
                    effect(two_theta, &values).value
                };
                compare(
                    &format!("{name} by {i} at {two_theta}"),
                    at.by_parameters[i],
                    moved(1.0),
                    moved(-1.0),
                    1.0e-4,
                );
            }
        }
    }

    #[test]
    fn every_term_matches_finite_differences() {
        let ray = |two_theta| Ray { two_theta, ..RAY };
        for p in [0.0, 0.5, 0.8, 1.0] {
            check("polarization", &[], &|t, v| {
                LorentzPolarization {
                    polarization: p,
                    law: None,
                }
                .intensity(&ray(t), v)
                .unwrap()
            });
        }
        check("zero", &[0.02], &|t, v| Zero.shift(&ray(t), v).unwrap());
        let displacement = Displacement { radius_mm: 217.5 };
        check("displacement", &[0.1], &|t, v| {
            displacement.shift(&ray(t), v).unwrap()
        });
        check("emission", &[], &|t, v| {
            Emission.widths(&ray(t), v).unwrap().lorentzian
        });
        let mut second = phase();
        second.own_widths = true;
        let resolution = Resolution::new(
            &[phase(), second],
            &[(1, None), (1, Some(1))],
            1.0e-6,
            [5.0, 160.0],
        );
        let values = [
            0.03, -0.02, 0.05, 0.04, 0.06, 0.01, 0.0, 0.02, -0.02, 0.01, 0.02, -0.01, -0.03, 0.01,
            0.02, 0.03,
        ];
        for (phase, source) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            let ray = |two_theta| Ray {
                phase,
                source,
                ..ray(two_theta)
            };
            check("variance", &values, &|t, v| {
                resolution.widths(&ray(t), v).unwrap().variance
            });
            check("lorentzian", &values, &|t, v| {
                resolution.widths(&ray(t), v).unwrap().lorentzian
            });
        }
    }

    #[test]
    fn widths_that_meet_the_conditions_are_positive_between_them() {
        let resolution = Resolution::new(&[phase()], &[], 0.0, [10.0, 148.0]);
        for two_theta in (20..=140).step_by(3).map(f64::from) {
            // The least W for a parabola with its minimum at two_theta.
            let (u, v) = (1.0, -2.0 * (0.5 * two_theta).to_radians().tan());
            let least = |condition: &Condition| {
                let [a, b] = [0, 1].map(|i| condition.terms[i].1);
                -(u * a + v * b) * condition.terms[2].1
            };
            let w = resolution
                .conditions(&[])
                .iter()
                .map(least)
                .fold(0.0, f64::max);
            let lowest = (100..=1480)
                .map(|i| (0.05 * f64::from(i)).to_radians().tan())
                .map(|tan| u * tan * tan + v * tan + w)
                .fold(f64::INFINITY, f64::min);
            assert!((0.0..3.0e-3).contains(&lowest), "{two_theta}: {lowest}");
        }
    }

    /// Tolerances set before the first run: the slope of a Voigt function within 2 % wherever the
    /// Gaussian part is below 1 % of the Lorentzian, and the derivatives within 1e-6.
    #[test]
    fn a_vanishing_gaussian_widens_a_line_as_in_a_voigt_function() {
        let shape = PseudoVoigt::plain(1.0e-14);
        let widths = |variance, lorentzian| Widths {
            variance: Effect::constant(variance, 0),
            lorentzian: Effect::constant(lorentzian, 0),
            form: None,
        };
        let l = 0.5;
        let fwhm = |g: f64| {
            shape
                .fwhm(90.0, &widths(g * g / (8.0 * LN_2), l), &[])
                .unwrap()[0]
        };
        for g in [0.0001, 0.0005, 0.001] {
            let slope = (fwhm(g) - fwhm(0.0)) * l / (g * g);
            println!("G {g}: {slope}");
            assert!((slope / 1.0743 - 1.0).abs() < 0.02);
        }
        for g in [0.001, 0.0073, 0.03, 0.5] {
            let v = g * g / (8.0 * LN_2);
            let [_, by_v, by_l] = voigt_variance(v + 1.0e-14, l);
            let at = |v, l| voigt_variance(v + 1.0e-14, l)[0];
            let (dv, dl) = (1.0e-4 * v, 1.0e-4 * l);
            let numeric = [
                (at(v + dv, l) - at(v - dv, l)) / (2.0 * dv),
                (at(v, l + dl) - at(v, l - dl)) / (2.0 * dl),
            ];
            assert!((by_v - numeric[0]).abs() < 1.0e-6 * by_v);
            assert!((by_l - numeric[1]).abs() < 1.0e-6 * (by_l.abs() + v / l));
        }
    }

    /// Bragg-Brentano geometry, Cline et al., eqs. (5) and (6), at 2θ = 60° by hand.
    #[test]
    fn lorentz_polarization_value() {
        let ray = Ray {
            two_theta: 60.0,
            ..RAY
        };
        let factor = LorentzPolarization {
            polarization: 0.5,
            law: None,
        }
        .intensity(&ray, &[])
        .unwrap();
        let expected = 0.625 / (0.25 * 0.75f64.sqrt());
        assert!((factor.value - expected).abs() < 1e-12);
    }
}
