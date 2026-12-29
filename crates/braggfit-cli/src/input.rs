//! The TOML project file.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use braggfit_engine::{
    Amount, AngleCurve, Anomalous, Background, Bank, BeamAbsorption, BeckerCoppens,
    BeckerCoppensForm, Body, Calibration, Capillary, CellAxis, Cloud, CorrelatedStrain, Debye,
    DirectedPart, DirectedStrain, EnergyAbsorption, EnergyDispersive, EngineError, Experiment,
    Extinction, ExtinctionModel, ExtinctionPart, ExtraSize, Extraction, Film, FilmLayer,
    FixedIncidence, FormFactor, Formula, HarmonicStrain, Harmonics, Held, HeldBackground,
    HklFactor, HklFactors, HklShift, HklShifts, HolderWall, Hump, Humps, Image, IncidentSpectrum,
    IntensityCurve, IntensityList, Internal, Interpolation, Inverse, LeastMeasured, Line,
    LineAbsorption, LineRatio, LineThickness, LineWavelength, LineWidths, Link, ListFile, ListKind,
    Listing, Lorentz, LorentzLaw, Magnetic, MagneticDomain, MagneticDomains, MagneticLines, March,
    Measured, Member, ModeAmplitudes, Modulated, Molecule, Moments, MosaicSpread, Offset, Oriented,
    OverallDisplacement, Overflow, Overlap, PairDistribution, Part, PeakShape, Phase,
    PhaseLineWidths, PhaseShift, PhaseZero, Pitschke, Plate, PlateLine, Points, PoleDensity,
    PoleShare, Poles, PulseShape, Quantity, Radiation, ResolutionFile, Restraint, Roughness,
    Sampling, SatelliteSize, ScatteringLength, Setup, Sheet, Single, Size, SizeShape,
    SmallestMagneticSpacing, SmallestSatelliteSpacing, SmallestSpacing, SpecimenShape,
    SpectrumCurve, Sphere, Spherical, SphericalAxes, Stacked, State, Strain, StrainComponent, Term,
    TermSpec, TextureAxis, TextureMixture, TimeOfFlight, Tls, Transmission, Turbostratic,
    VariableSlit, Wavelength, Weighting,
};
use braggfit_io::{Intensities, Loaded, Pattern};
use braggfit_pcr::Structure;
use braggfit_project::background::{self, Find};
use braggfit_project::change::{Layout, load};
use braggfit_project::create::{Polarization, read_structure};
use braggfit_project::groups::{Group, group};
use braggfit_project::magnetic::{form_factor, ion_table, multipoles, resolve_axes};
use braggfit_project::{Axis, Caller, Command, LeftOut, Project, Reply, Search, calibration};
use serde::de::value::MapAccessDeserializer;
use serde::de::{MapAccess, Visitor};
use serde::{Deserialize, Deserializer};

pub type Error = Box<dyn std::error::Error>;

#[derive(Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Input {
    /// Of a single pattern; several are given as `[[pattern]]`.
    data: Option<Data>,
    instrument: Option<Instrument>,
    specimen: Option<Specimen>,
    background: Option<BackgroundEntry>,
    #[serde(default, rename = "pattern")]
    patterns: Vec<PatternFile>,
    #[serde(default)]
    model: Model,
    #[serde(default, rename = "phase")]
    phases: Vec<PhaseFile>,
    /// By name or pattern; see [`Input::entry`].
    #[serde(default, deserialize_with = "entries")]
    parameters: BTreeMap<String, Entry>,
    #[serde(default, rename = "body")]
    bodies: Vec<BodyEntry>,
    #[serde(default, rename = "restraint")]
    restraints: Vec<RestraintEntry>,
    #[serde(default, rename = "stage")]
    pub stages: Vec<Stage>,
    /// The intensities are relative to the folder of the input.
    pub search: Option<Search>,
}

/// A rigid body: the atoms as the CIF has them, in the axes that `centre`, `along` and `beside`
/// give, or placed by one of `cartesian`, `spherical` and `z_matrix`.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BodyEntry {
    name: String,
    /// Needed with more than one.
    phase: Option<String>,
    /// Labels; an empty one is a point without an atom.
    atoms: Vec<String>,
    centre: Centre,
    along: Option<String>,
    beside: Option<String>,
    /// How to write down atoms from the CIF.
    form: Option<Form>,
    cartesian: Option<Vec<[f64; 3]>>,
    spherical: Option<Vec<[f64; 3]>>,
    z_matrix: Option<Vec<LinkEntry>>,
    /// θ, φ, χ, with coordinates (degrees).
    angles: Option<[f64; 3]>,
    tls: Option<TlsEntry>,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum Centre {
    Atom(String),
    Place([f64; 3]),
}

#[derive(Clone, Copy, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Form {
    Cartesian,
    Spherical,
    ZMatrix,
}

/// Atoms are numbered from 0. The second is placed by a distance, the third by an angle more and
/// the others by all.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LinkEntry {
    distance: Option<f64>,
    angle: Option<f64>,
    torsion: Option<f64>,
    #[serde(default)]
    to: Vec<usize>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct TlsEntry {
    t: [f64; 6],
    #[serde(default)]
    l: [f64; 6],
    #[serde(default)]
    s: [f64; 9],
    /// By label, beside the motion of the body.
    #[serde(default)]
    uiso: BTreeMap<String, f64>,
}

impl BodyEntry {
    fn read(&self, phases: &[Phase]) -> Result<Body, Error> {
        let phase = match (&self.phase, phases) {
            (Some(name), _) => (phases.iter().find(|own| own.name == *name))
                .ok_or_else(|| format!("no phase is named {name}"))?,
            (None, [only]) => only,
            (None, []) => return Err("there is no phase that its atoms could belong to".into()),
            _ => return Err("it needs the phase its atoms belong to".into()),
        };
        let centre = match &self.centre {
            Centre::Place(centre) => *centre,
            Centre::Atom(label) => (phase.sites().into_iter())
                .find(|site| site.label == *label)
                .map(|site| site.xyz)
                .ok_or_else(|| format!("{} has no atom {label}", phase.name))?,
        };
        let given = match (&self.cartesian, &self.spherical, &self.z_matrix) {
            (None, None, None) => None,
            (Some(list), None, None) => Some(Internal::Cartesian(list.clone())),
            (None, Some(list), None) => Some(Internal::Spherical(list.clone())),
            (None, None, Some(links)) => {
                let links = links.iter().map(LinkEntry::read);
                Some(Internal::ZMatrix(links.collect::<Result<_, _>>()?))
            }
            _ => return Err("one of cartesian, spherical and z_matrix is enough".into()),
        };
        let mut body = match (given, &self.along, &self.beside) {
            (Some(internal), None, None) if self.form.is_none() => Body {
                name: self.name.clone(),
                phase: phase.name.clone(),
                atoms: (self.atoms.iter())
                    .map(|label| (!label.is_empty()).then(|| label.clone()))
                    .collect(),
                internal,
                centre,
                angles: self.angles.unwrap_or_default(),
                tls: None,
            },
            (None, Some(along), Some(beside)) if self.angles.is_none() => {
                let labels: Vec<&str> = self.atoms.iter().map(String::as_str).collect();
                let mut body =
                    Body::from_atoms(&self.name, phase, &labels, centre, [along, beside])?;
                body.internal = self.form.unwrap_or(Form::Cartesian).of(&body.internal)?;
                body
            }
            _ => {
                return Err(
                    "it needs either along and beside, for the atoms of the CIF, or coordinates"
                        .into(),
                );
            }
        };
        body.tls = (self.tls.as_ref()).map(|TlsEntry { t, l, s, uiso }| Tls {
            t: *t,
            l: *l,
            s: *s,
            uiso: uiso.clone(),
        });
        Ok(body)
    }
}

impl Form {
    fn of(self, places: &Internal) -> Result<Internal, Error> {
        let made = match self {
            Self::Cartesian => return Ok(places.clone()),
            Self::Spherical => places.spherical()?,
            Self::ZMatrix => places.z_matrix()?,
        };
        // A Z-matrix has the axes of its first three atoms.
        let (own, other) = (places.cartesian()?, made.cartesian()?);
        let mut pairs = own.as_flattened().iter().zip(other.as_flattened());
        if pairs.any(|(a, b)| (a - b).abs() > 1e-6) {
            return Err(
                "for a Z-matrix the first atom has to be the centre, the second along and the \
                 third beside"
                    .into(),
            );
        }
        Ok(made)
    }
}

impl LinkEntry {
    fn read(&self) -> Result<Link, Error> {
        Ok(
            match (self.distance, self.angle, self.torsion, &self.to[..]) {
                (None, None, None, []) => Link::First,
                (Some(distance), None, None, [] | [0]) => Link::Second { distance },
                (Some(distance), Some(angle), None, [to]) => Link::Third {
                    distance,
                    to: *to,
                    angle,
                },
                (Some(distance), Some(angle), Some(torsion), &[a, b, c]) => Link::Further {
                    distance,
                    angle,
                    torsion,
                    to: [a, b, c],
                },
                _ => {
                    return Err(
                        "a line of a Z-matrix is {}, {distance}, {distance, angle, to = [a]} or \
                         {distance, angle, torsion, to = [a, b, c]}"
                            .into(),
                    );
                }
            },
        )
    }
}

/// One of `distance`, `angle`, `difference` and `sum`. An atom is a label with an operation after
/// it, or without one the image nearest to the first atom of a distance or the second of an angle.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RestraintEntry {
    /// Needed with more than one.
    phase: Option<String>,
    distance: Option<[String; 2]>,
    angle: Option<[String; 3]>,
    /// About the middle two, positive clockwise.
    torsion: Option<[String; 4]>,
    /// The first distance less the second.
    difference: Option<[[String; 2]; 2]>,
    /// Name of a magnetic atom.
    moment: Option<String>,
    /// Name of a magnetic atom.
    real_part: Option<String>,
    /// Of `real_part`, from 1, which it is without.
    wave: Option<usize>,
    sum: Option<Vec<(f64, String)>>,
    target: f64,
    sigma: f64,
}

/// As [`RestraintEntry`] reads it.
pub fn restraint(restraint: &Restraint) -> String {
    let Restraint {
        quantity,
        target,
        sigma,
    } = restraint;
    let named = |image: &Image| match image.to_string() {
        text if text == image.label => format!("{text} x,y,z"),
        text => text,
    };
    let of = match quantity {
        Quantity::Distance { phase, atoms } => {
            let atoms = [atoms[0].to_string(), named(&atoms[1])];
            format!("phase = {phase:?}\ndistance = {atoms:?}")
        }
        Quantity::Angle { phase, atoms } => {
            let atoms = [named(&atoms[0]), atoms[1].to_string(), named(&atoms[2])];
            format!("phase = {phase:?}\nangle = {atoms:?}")
        }
        Quantity::Torsion { phase, atoms } => {
            let [a, b, c, d] = atoms;
            let atoms = [named(a), b.to_string(), named(c), named(d)];
            format!("phase = {phase:?}\ntorsion = {atoms:?}")
        }
        Quantity::Difference { phase, atoms } => {
            let pairs = atoms.each_ref();
            let pairs = pairs.map(|[from, to]| [from.to_string(), named(to)]);
            format!("phase = {phase:?}\ndifference = {pairs:?}")
        }
        Quantity::Moment { phase, atom } => format!("phase = {phase:?}\nmoment = {atom:?}"),
        Quantity::RealPart { phase, atom, wave } => {
            format!("phase = {phase:?}\nreal_part = {atom:?}\nwave = {wave}")
        }
        Quantity::Sum(terms) => {
            let terms = terms
                .iter()
                .map(|(factor, name)| format!("[{factor:?}, {name:?}]"));
            format!("sum = [{}]", terms.collect::<Vec<_>>().join(", "))
        }
    };
    format!("[[restraint]]\n{of}\ntarget = {target:?}\nsigma = {sigma:?}\n\n")
}

/// Where the nearest image of an atom is looked for (Å).
const NEAREST: f64 = 5.0;

const KINDS: &str = "a restraint is of one of distance, angle, torsion, difference, moment, \
                     real_part and sum";

impl RestraintEntry {
    fn read(&self, phases: &[PhaseFile], project: &Project) -> Result<Restraint, Error> {
        let phase = || match (&self.phase, phases) {
            (Some(name), _) => Ok(name.clone()),
            (None, [only]) => Ok(only.name.clone()),
            (None, []) => Err("a restraint needs a phase, and there is none"),
            _ => Err("a restraint needs the phase its atoms belong to"),
        };
        let given = (
            &self.distance,
            &self.angle,
            &self.torsion,
            &self.difference,
            &self.moment,
            &self.sum,
        );
        if self.wave.is_some() && self.real_part.is_none() {
            return Err("wave says of which wave a real_part is".into());
        }
        let quantity = match given {
            (None, None, None, None, None, None) if self.real_part.is_some() => {
                Quantity::RealPart {
                    phase: phase()?,
                    atom: self.real_part.clone().unwrap_or_default(),
                    wave: self.wave.unwrap_or(1),
                }
            }
            _ if self.real_part.is_some() => return Err(KINDS.into()),
            (Some([from, to]), None, None, None, None, None) => {
                let phase = phase()?;
                let [to] = images(project, &phase, from, [to])?;
                let atoms = [Image::parse(from)?, to];
                Quantity::Distance { phase, atoms }
            }
            (None, Some([a, centre, b]), None, None, None, None) => {
                let phase = phase()?;
                let [a, b] = images(project, &phase, centre, [a, b])?;
                let atoms = [a, Image::parse(centre)?, b];
                Quantity::Angle { phase, atoms }
            }
            (None, None, Some([a, b, c, d]), None, None, None) => {
                let phase = phase()?;
                let [first, second] = images(project, &phase, b, [a, c])?;
                let is_moved = second != Image::new(&second.label);
                let mut last = Image::parse(d)?;
                if last.label == d.trim() {
                    if is_moved {
                        let error =
                            format!("{d}: beside {second} it needs an operation of its own");
                        return Err(error.into());
                    }
                    [last] = images(project, &phase, &second.label, [d])?;
                }
                let atoms = [first, Image::parse(b)?, second, last];
                if (1..4).any(|i| atoms[..i].contains(&atoms[i])) {
                    let error =
                        format!("{a}, {b}, {c}, {d}: say by an operation which {d} is meant");
                    return Err(error.into());
                }
                Quantity::Torsion { phase, atoms }
            }
            (None, None, None, Some([[a, b], [c, d]]), None, None) => {
                let phase = phase()?;
                // Two of a kind around one atom are two atoms.
                let [to, other] = if a.trim() == c.trim() {
                    images(project, &phase, a, [b, d])?
                } else {
                    let [to] = images(project, &phase, a, [b])?;
                    let [other] = images(project, &phase, c, [d])?;
                    [to, other]
                };
                let atoms = [[Image::parse(a)?, to], [Image::parse(c)?, other]];
                Quantity::Difference { phase, atoms }
            }
            (None, None, None, None, Some(atom), None) => Quantity::Moment {
                phase: phase()?,
                atom: atom.clone(),
            },
            (None, None, None, None, None, Some(terms)) => Quantity::Sum(terms.clone()),
            _ => {
                return Err(KINDS.into());
            }
        };
        Ok(Restraint {
            quantity,
            target: self.target,
            sigma: self.sigma,
        })
    }
}

/// The atoms `texts` around `centre`, each in a place of its own.
fn images<const N: usize>(
    project: &Project,
    phase: &str,
    centre: &str,
    texts: [&String; N],
) -> Result<[Image; N], Error> {
    let origin = Image::parse(centre)?;
    let mut found = texts.map(|_| origin.clone());
    let mut near = None;
    for i in 0..N {
        found[i] = Image::parse(texts[i])?;
        let label = texts[i].trim();
        if found[i].label != label {
            continue;
        }
        if origin.label != centre.trim() {
            return Err(format!("{label}: with an operation on {centre} it needs its own").into());
        }
        if near.is_none() {
            let request = Command::Geometry {
                revision: None,
                reach: NEAREST,
            };
            let Reply::Geometry { found, .. } = project.execute(request)? else {
                unreachable!("the reply to this request");
            };
            near = Some(found);
        }
        // Nearest first.
        let image = near.iter().flatten().find_map(|own| match &own.quantity {
            Quantity::Distance { phase: own, atoms }
                if own == phase
                    && atoms[0] == origin
                    && atoms[1].label == label
                    && !found[..i].contains(&atoms[1]) =>
            {
                Some(atoms[1].clone())
            }
            _ => None,
        });
        found[i] =
            image.ok_or_else(|| format!("{phase}: no {label} within {NEAREST} Å of {centre}"))?;
    }
    Ok(found)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PatternFile {
    name: String,
    /// Multiplies its part of χ².
    #[serde(default = "one")]
    weight: f64,
    data: Data,
    instrument: Instrument,
    specimen: Option<Specimen>,
    /// In place of that of the model.
    background_terms: Option<usize>,
    background: Option<BackgroundEntry>,
    /// By phase, in place of that of the phase.
    #[serde(default)]
    anomalous: BTreeMap<String, AnomalousEntry>,
    /// By phase and atom, in place of those of the phase.
    #[serde(default)]
    form_factors: BTreeMap<String, BTreeMap<String, FormFactor>>,
    /// By phase and atom, in place of those of the phase.
    #[serde(default)]
    lengths: BTreeMap<String, BTreeMap<String, ScatteringLength>>,
    /// By phase, in place of that of the phase.
    #[serde(default)]
    shapes: BTreeMap<String, PeakShape>,
    /// By phase, in place of those of the phase.
    #[serde(default)]
    broadening: BTreeMap<String, Broadening>,
    /// By phase, in place of those of the phase.
    #[serde(default)]
    intensities: BTreeMap<String, IntensitiesEntry>,
}

fn one() -> f64 {
    1.0
}

/// What a pattern does not share.
struct Own<'a> {
    /// `None` for a single pattern.
    name: Option<&'a str>,
    data: &'a Data,
    instrument: &'a Instrument,
    specimen: Option<&'a Specimen>,
    background_terms: usize,
    background: Option<&'a BackgroundEntry>,
    anomalous: Option<&'a BTreeMap<String, AnomalousEntry>>,
    form_factors: Option<&'a BTreeMap<String, BTreeMap<String, FormFactor>>>,
    lengths: Option<&'a BTreeMap<String, BTreeMap<String, ScatteringLength>>>,
    shapes: Option<&'a BTreeMap<String, PeakShape>>,
    broadening: Option<&'a BTreeMap<String, Broadening>>,
    intensities: Option<&'a BTreeMap<String, IntensitiesEntry>>,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum SmallestD {
    All(f64),
    ByPhase(BTreeMap<String, f64>),
}

impl SmallestD {
    fn of(&self, phase: &str) -> Option<f64> {
        match self {
            Self::All(d) => Some(*d),
            Self::ByPhase(given) => given.get(phase).copied(),
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Data {
    file: PathBuf,
    /// Of a file with more than one, from 1.
    frame: Option<usize>,
    /// How the file is laid out, where it does not show it.
    #[serde(rename = "as")]
    layout: Option<Layout>,
    /// Needed for a pattern.
    sampling: Option<SamplingEntry>,
    /// Makes the file a list of integrated intensities; `min`, `max` and `excluded` are then
    /// numbers of the list, from 1.
    intensities: Option<ListFile>,
    /// Makes the points G(r) (Å⁻²) at distances r (Å).
    pair_distribution: Option<PairsEntry>,
    min: Option<f64>,
    max: Option<f64>,
    /// 2θ regions left out of the fit, `low <= 2θ <= high`.
    #[serde(default)]
    excluded: Vec<[f64; 2]>,
    /// Å, of all phases or by phase: the reflections with a smaller one are left out of the pattern.
    smallest_d: Option<SmallestD>,
    /// The same for what the moments scatter, while the nuclei keep all of their reflections.
    smallest_magnetic_d: Option<SmallestD>,
    /// The same for the satellites of a modulated phase.
    smallest_satellite_d: Option<SmallestD>,
    /// Of its profile on measured points, 0 to 1, for a reflection to be in the R values of the
    /// phases and in the lists of reflections.
    least_measured: Option<f64>,
    /// By phase: what the intensities of single reflections are multiplied with.
    #[serde(default)]
    reflection_factors: BTreeMap<String, FactorsEntry>,
    /// `"sqrt"`, `"unit"`, `"likelihood"`, `"common"`, `"chi2"` or `{ shelx = { a = …, b = …, f = … } }`.
    weighting: Option<Weighting>,
    /// See [`Input::without_data`].
    #[serde(skip)]
    absent: bool,
}

/// A [`PairDistribution`], see there.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PairsEntry {
    qmax: Option<f64>,
    #[serde(default)]
    within: f64,
    /// By phase.
    #[serde(default)]
    molecules: BTreeMap<String, MoleculesEntry>,
    #[serde(default)]
    exponential: bool,
    /// Of spherical particles (Å), by phase.
    #[serde(default)]
    diameters: BTreeMap<String, DiameterEntry>,
    /// Of sheets (Å), by phase.
    #[serde(default)]
    thicknesses: BTreeMap<String, f64>,
}

#[derive(Deserialize)]
#[serde(
    untagged,
    expecting = "molecules are \"all\" or lists of atoms, as [[\"C1\", \"O1 -x,-y,z\"]]"
)]
enum MoleculesEntry {
    One(AllAtoms),
    Listed(Vec<Vec<String>>),
}

#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum AllAtoms {
    All,
}

#[derive(Deserialize)]
#[serde(
    untagged,
    expecting = "a diameter is a number or { mean = …, degree = 3 to 100 }"
)]
enum DiameterEntry {
    One(f64),
    Distributed(Distributed),
}

/// See [`Sphere`].
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Distributed {
    mean: f64,
    degree: u32,
}

impl PairsEntry {
    fn read(&self, phases: &[Phase]) -> Result<PairDistribution, Error> {
        let named = |what: &str, name: &str| {
            let phase = phases.iter().position(|phase| phase.name == name);
            phase.ok_or_else(|| format!("{what}: no phase is named {name}"))
        };
        let mut molecules = Vec::new();
        for (name, own) in &self.molecules {
            let phase = named("molecules", name)?;
            let of = |atoms| Molecule { phase, atoms };
            match own {
                MoleculesEntry::One(AllAtoms::All) => molecules.push(of(Vec::new())),
                MoleculesEntry::Listed(all) => {
                    if all.iter().any(Vec::is_empty) {
                        return Err(format!("molecules: one of {name} has no atoms").into());
                    }
                    molecules.extend(all.iter().cloned().map(of));
                }
            }
        }
        let sphere = |(name, own): (&String, &DiameterEntry)| {
            let phase = named("diameters", name)?;
            let (diameter, degree) = match *own {
                DiameterEntry::One(diameter) => (diameter, None),
                DiameterEntry::Distributed(Distributed { mean, degree }) => (mean, Some(degree)),
            };
            Ok::<_, Error>(Sphere {
                phase,
                diameter,
                degree,
            })
        };
        let sheet = |(name, thickness): (&String, &f64)| {
            Ok::<_, Error>(Sheet {
                phase: named("thicknesses", name)?,
                thickness: *thickness,
            })
        };
        Ok(PairDistribution {
            qmax: self.qmax,
            within: self.within,
            molecules,
            exponential: self.exponential,
            spheres: self
                .diameters
                .iter()
                .map(sphere)
                .collect::<Result<_, _>>()?,
            sheets: (self.thicknesses.iter())
                .map(sheet)
                .collect::<Result<_, _>>()?,
        })
    }
}

impl Data {
    fn read(&self, directory: &Path) -> Result<Loaded, Error> {
        if self.absent {
            let two_theta: Vec<f64> = (10..170).map(f64::from).collect();
            return Ok(Loaded {
                pattern: Pattern {
                    intensity: vec![1.0; two_theta.len()],
                    two_theta,
                    sigma: None,
                },
                azint: None,
                distances: None,
                remark: None,
            });
        }
        let read = load(&directory.join(&self.file), self.frame, self.layout)?;
        Ok(Loaded {
            pattern: self.cut(read.pattern),
            ..read
        })
    }

    fn read_over(&self, axis: Axis, directory: &Path) -> Result<Loaded, Error> {
        let read = self.read(directory)?;
        match braggfit_project::misplaced(&read, axis) {
            Some(reason) => Err(format!("{}: {reason}", self.file.display()).into()),
            None => Ok(read),
        }
    }

    fn cut(&self, data: Pattern) -> Pattern {
        if self.min.is_none() && self.max.is_none() {
            return data;
        }
        data.window(
            self.min.unwrap_or(f64::NEG_INFINITY),
            self.max.unwrap_or(f64::INFINITY),
        )
    }

    fn sampling(&self) -> Result<Sampling, Error> {
        match (&self.sampling, &self.intensities) {
            (None, Some(_)) => Ok(Sampling::Point),
            (None, None) if self.pair_distribution.is_some() => Ok(Sampling::Point),
            (Some(_), Some(_)) => Err("a list of intensities has no sampling".into()),
            (None, None) => Err("data needs its sampling, \"point\" or { bin_width = … }".into()),
            // Bins that grow with the time belong to the bank.
            (Some(SamplingEntry::Point | SamplingEntry::RelativeBins(_)), None) => {
                Ok(Sampling::Point)
            }
            (Some(SamplingEntry::Bins(Bins { bin_width: width })), None) => {
                Ok(Sampling::Bins { width: *width })
            }
        }
    }

    fn relative_bins(&self) -> Option<f64> {
        match self.sampling {
            Some(SamplingEntry::RelativeBins(RelativeBins { relative_bin_width })) => {
                Some(relative_bin_width)
            }
            _ => None,
        }
    }
}

/// `"point"` for a step scan, `{ bin_width = … }` (degrees, µs or keV) for a histogram,
/// `{ relative_bin_width = Δt/t }` for one of times of flight.
#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum SamplingEntry {
    Point,
    #[serde(untagged)]
    Bins(Bins),
    #[serde(untagged)]
    RelativeBins(RelativeBins),
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RelativeBins {
    relative_bin_width: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Bins {
    bin_width: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Instrument {
    /// A single sharp line; exclusive with `lines`.
    wavelength: Option<f64>,
    #[serde(default, rename = "line")]
    lines: Vec<LineEntry>,
    /// Adds `pattern/wavelength`, that of the first line, which takes the others with it.
    #[serde(default)]
    refine_wavelength: bool,
    #[serde(default)]
    radiation: RadiationEntry,
    /// For X-rays alone, which need it.
    polarization: Option<Polarization>,
    axial: Option<[f64; 2]>,
    radius_mm: Option<f64>,
    shape: Option<PeakShape>,
    resolution: Option<ResolutionEntry>,
    /// In place of the Lorentz factor of a powder.
    lorentz: Option<LorentzLaw>,
    /// A divergence slit that keeps the illuminated length.
    #[serde(default)]
    variable_slit: bool,
    /// 2θ (degrees) below which the plate is shorter than the beam.
    overflow_below: Option<f64>,
    /// A factor of the intensities over 2θ.
    intensity_curve: Option<AngleCurve>,
    /// In place of a wavelength; the data are then times (µs).
    time_of_flight: Option<BankEntry>,
    /// In place of a wavelength and a polarization; the data are then energies (keV).
    energy_dispersive: Option<DetectorEntry>,
}

/// A detector of X-ray energies, see [`EnergyDispersive`].
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct DetectorEntry {
    two_theta: f64,
    /// Energy (keV) and photons per keV, of data that are not divided by them.
    spectrum: Option<PathBuf>,
    curve: Option<SpectrumCurve>,
    absorption: Option<EnergyAbsorption>,
}

impl DetectorEntry {
    fn read(&self, directory: &Path) -> Result<EnergyDispersive, Error> {
        let table = |file: &PathBuf| table(&directory.join(file));
        Ok(EnergyDispersive {
            two_theta: self.two_theta,
            spectrum: self.spectrum.as_ref().map(table).transpose()?,
            curve: self.curve,
            absorption: self.absorption.clone(),
        })
    }

    fn texture_axis(&self) -> Option<TextureAxis> {
        let absorption = self.absorption.as_ref()?;
        (absorption.shape == SpecimenShape::Cylinder).then_some(TextureAxis::Spindle)
    }
}

/// The first two columns of a file.
fn table(file: &Path) -> Result<Vec<[f64; 2]>, Error> {
    let read = Pattern::read(file)?;
    let points = read.two_theta.iter().zip(&read.intensity);
    Ok(points.map(|(x, y)| [*x, *y]).collect())
}

/// A detector bank at a pulsed neutron source, see [`TimeOfFlight`].
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BankEntry {
    /// Both are needed, unless the resolution file is to give the calibration and has them.
    two_theta: Option<f64>,
    dif_c: Option<f64>,
    pulse: PulseShape,
    spectrum: Option<SpectrumEntry>,
    curve: Option<SpectrumCurve>,
    absorption: Option<AbsorptionEntry>,
}

/// Of data that are not divided by it.
#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum SpectrumEntry {
    /// Time (µs) and intensity.
    File(PathBuf),
    #[serde(untagged)]
    Coefficients(CoefficientsEntry),
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CoefficientsEntry {
    range: [f64; 2],
    coefficients: [f64; 12],
}

/// A constant and what is added per Å of wavelength.
#[derive(Clone, Copy, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
enum AbsorptionEntry {
    Cylinder {
        #[serde(default)]
        mu_r: f64,
        #[serde(default)]
        per_angstrom: f64,
        smallest: Option<f64>,
    },
    Plate {
        #[serde(default)]
        mu_t: f64,
        #[serde(default)]
        per_angstrom: f64,
    },
    PlateBackwards {
        #[serde(default)]
        mu_t: f64,
        #[serde(default)]
        per_angstrom: f64,
    },
    Exponential {
        coefficient: f64,
    },
    ExponentialLinear {
        coefficient: f64,
    },
    /// `inner` is the inner radius by the outer one.
    Annulus {
        #[serde(default)]
        mu_r: f64,
        #[serde(default)]
        per_angstrom: f64,
        inner: f64,
        wall: Option<HolderWall>,
    },
}

impl BankEntry {
    fn read(
        &self,
        relative_bins: Option<f64>,
        file: Option<&Calibration>,
        directory: &Path,
    ) -> Result<TimeOfFlight, Error> {
        let missing = |what: &str| match file {
            Some(_) => {
                format!("time_of_flight: neither the input nor the resolution file has {what}")
            }
            None => {
                format!("time_of_flight needs {what}, or a resolution file with calibration = true")
            }
        };
        let of_file = |name: &str| {
            let mut values = file?.values.iter();
            Some(values.find(|(own, _)| *own == name)?.1)
        };
        let two_theta = self.two_theta.or_else(|| file?.two_theta);
        let two_theta = two_theta.ok_or_else(|| missing("two_theta"))?;
        let dif_c = self.dif_c.or_else(|| of_file("difC"));
        let dif_c = dif_c.ok_or_else(|| missing("dif_c"))?;
        let spectrum = match &self.spectrum {
            None => None,
            Some(SpectrumEntry::File(file)) => {
                Some(IncidentSpectrum::Table(table(&directory.join(file))?))
            }
            Some(SpectrumEntry::Coefficients(entry)) => Some(IncidentSpectrum::Coefficients {
                range: entry.range,
                coefficients: entry.coefficients,
            }),
        };
        let absorption = self.absorption.map(|entry| match entry {
            AbsorptionEntry::Cylinder {
                mu_r,
                per_angstrom,
                smallest,
            } => BeamAbsorption::Cylinder {
                mu_r,
                per_angstrom,
                smallest,
            },
            AbsorptionEntry::Plate { mu_t, per_angstrom } => {
                BeamAbsorption::Plate { mu_t, per_angstrom }
            }
            AbsorptionEntry::PlateBackwards { mu_t, per_angstrom } => {
                BeamAbsorption::PlateBackwards { mu_t, per_angstrom }
            }
            AbsorptionEntry::Exponential { coefficient } => {
                BeamAbsorption::Exponential { coefficient }
            }
            AbsorptionEntry::ExponentialLinear { coefficient } => {
                BeamAbsorption::ExponentialLinear { coefficient }
            }
            AbsorptionEntry::Annulus {
                mu_r,
                per_angstrom,
                inner,
                wall,
            } => BeamAbsorption::Annulus {
                mu_r,
                per_angstrom,
                inner,
                wall,
            },
        });
        Ok(TimeOfFlight {
            relative_bins,
            spectrum,
            curve: self.curve,
            absorption,
            ..TimeOfFlight::new(two_theta, dif_c, self.pulse)
        })
    }

    fn texture_axis(&self) -> Option<TextureAxis> {
        let cylinder = matches!(
            self.absorption,
            Some(AbsorptionEntry::Cylinder { .. } | AbsorptionEntry::Annulus { .. })
        );
        cylinder.then_some(TextureAxis::Spindle)
    }
}

/// Widths of the instrument, on top of those of the sample.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ResolutionEntry {
    file: PathBuf,
    /// The number that says how to read the file.
    res: i32,
    /// From 0.
    #[serde(default)]
    bank: usize,
    /// Those that the two sets of constants belong to, if the file does not say.
    wavelengths: Option<[f64; 2]>,
    /// The zero, difC, difA, difB and angle in the file take the place of those of the bank.
    #[serde(default)]
    calibration: bool,
}

impl ResolutionEntry {
    fn read(&self, directory: &Path) -> Result<ResolutionFile, Error> {
        let path = directory.join(&self.file);
        let named = |error: &dyn std::fmt::Display| format!("{}: {error}", path.display());
        let text = braggfit_io::text(&path).map_err(|error| named(&error))?;
        let file = ResolutionFile::new(&text, self.res, self.bank, self.wavelengths);
        file.map_err(|error| named(&error).into())
    }
}

/// On top of the polynomial.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BackgroundEntry {
    /// 2θ and height; adds `pattern/background/point1`, …
    points: Option<Vec<[f64; 2]>>,
    /// Points as `points` has them, found in the data.
    find_points: Option<FindPoints>,
    /// Between the points; linear without it.
    interpolation: Option<Interpolation>,
    /// Between the atoms of an amorphous part (Å); adds `pattern/background/debye1` and
    /// `…/distance1`, …
    distances: Option<Vec<f64>>,
    /// A measured one; adds `pattern/background/file_scale`, …
    file: Option<PathBuf>,
    /// Broad ones; adds `pattern/background/position1`, `…/area1`, `…/fwhm1`, `…/eta1`, …
    peaks: Option<Vec<Hump>>,
    /// Powers of 1/2θ; adds `pattern/background/inverse1`, …
    inverse: Option<InverseEntry>,
    /// Shortest wave, in points, that a Fourier filter takes from what the fit leaves.
    filter: Option<usize>,
    /// The background of a fit is nowhere below it.
    least: Option<f64>,
    /// Iterations at the start of a fit that leave its parameters as they are.
    held: Option<usize>,
}

#[derive(Clone, Copy, Deserialize)]
#[serde(untagged, deny_unknown_fields)]
enum FindPoints {
    Most(usize),
    By {
        points: Option<usize>,
        threshold: Option<f64>,
    },
}

impl FindPoints {
    fn how(self) -> Find {
        let usual = Find::default();
        let (points, threshold) = match self {
            Self::Most(points) => (Some(points), None),
            Self::By { points, threshold } => (points, threshold),
        };
        Find {
            points: points.unwrap_or(usual.points),
            threshold: threshold.unwrap_or(usual.threshold),
            ..usual
        }
    }
}

#[derive(Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
struct InverseEntry {
    /// Where each parameter is the height of its term.
    at: f64,
    terms: usize,
}

impl BackgroundEntry {
    fn parts(
        &self,
        setup: &Setup,
        excluded: &[[f64; 2]],
        directory: &Path,
    ) -> Result<Vec<Arc<dyn Background>>, Error> {
        let mut parts: Vec<Arc<dyn Background>> = Vec::new();
        let found = match self.find_points {
            Some(_) if self.points.is_some() => {
                return Err("the background has points or find_points, not both".into());
            }
            Some(_) if setup.background_terms > 0 => {
                return Err("find_points is the whole background: set background_terms = 0".into());
            }
            Some(find) => Some(background::find(&setup.data, excluded, find.how())?),
            None => None,
        };
        match (self.points.as_ref().or(found.as_ref()), self.interpolation) {
            (Some(points), given) => {
                let interpolation = given.unwrap_or(Interpolation::Linear);
                parts.push(Arc::new(Points::new(points, interpolation)?));
            }
            (None, Some(_)) => {
                return Err("the interpolation of the background needs points".into());
            }
            (None, None) => {}
        }
        if let Some(distances) = &self.distances {
            parts.push(Arc::new(Debye::of(setup, distances)?));
        }
        if let Some(file) = &self.file {
            parts.push(Arc::new(Measured::new(Pattern::read(
                &directory.join(file),
            )?)?));
        }
        if let Some(peaks) = &self.peaks {
            parts.push(Arc::new(Humps::new(peaks)?));
        }
        if let Some(InverseEntry { at, terms }) = self.inverse {
            parts.push(Arc::new(Inverse::new(at, terms)?));
        }
        Ok(parts)
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
enum Specimen {
    /// At right angles to a parallel beam and wholly in it.
    Capillary {
        /// Adds `pattern/muR`.
        mu_r: Option<f64>,
        /// Adds `pattern/offset_across` and `pattern/offset_along`.
        #[serde(default)]
        offset: bool,
    },
    /// In symmetric reflection.
    Plate {
        /// Of the packed powder; adds `pattern/mu`.
        mu_per_cm: Option<f64>,
        /// Adds `pattern/thickness`; opaque without it.
        thickness_mm: Option<f64>,
        roughness: Option<RoughnessEntry>,
        /// The factor of a capillary as well, `pattern/muR`.
        mu_r: Option<f64>,
    },
    /// An opaque plate under a beam that is fixed at `incidence` (degrees) to its surface.
    FixedIncidence {
        incidence: f64,
        roughness: Option<RoughnessEntry>,
        /// As of a capillary.
        #[serde(default)]
        offset: bool,
    },
    /// A plate that the beam passes; adds `pattern/mu_t`.
    Transmission {
        mu_t: f64,
        /// Degrees to the surface, for a fixed beam. Without it the scattering vector stays in
        /// the plate.
        incidence: Option<f64>,
        /// As of a capillary.
        #[serde(default)]
        offset: bool,
    },
    /// Layers of single phases from the surface down, in symmetric reflection; adds
    /// `<phase>/mu_t`.
    Film {
        layers: Vec<LayerEntry>,
        roughness: Option<RoughnessEntry>,
    },
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LayerEntry {
    phase: String,
    mu_t: f64,
}

#[derive(Clone, Copy, Deserialize)]
#[serde(untagged)]
enum RoughnessEntry {
    /// p and q
    Suortti([f64; 2]),
    Pitschke(PitschkeEntry),
}

#[derive(Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
struct PitschkeEntry {
    c: f64,
    tau: f64,
}

impl Specimen {
    /// None where the normal of the plate turns against the scattering vector.
    fn texture_axis(&self) -> Option<TextureAxis> {
        match self {
            Self::Capillary { .. } => Some(TextureAxis::Spindle),
            Self::Plate { .. } | Self::Film { .. } => Some(TextureAxis::ScatteringVector),
            // The normal is at right angles to the scattering vector, like a spindle.
            Self::Transmission { incidence, .. } => {
                (incidence.is_none()).then_some(TextureAxis::Spindle)
            }
            Self::FixedIncidence { .. } => None,
        }
    }

    fn roughness(&self) -> Option<RoughnessEntry> {
        match *self {
            Self::Plate { roughness, .. }
            | Self::FixedIncidence { roughness, .. }
            | Self::Film { roughness, .. } => roughness,
            Self::Capillary { .. } | Self::Transmission { .. } => None,
        }
    }

    /// `lines` are those with a `mu_per_cm` of their own.
    fn terms(
        &self,
        radius_mm: Option<f64>,
        lines: Vec<PlateLine>,
        phases: &[Phase],
    ) -> Result<Vec<Arc<dyn Term>>, Error> {
        let mut terms: Vec<Arc<dyn Term>> = Vec::new();
        if let Self::Capillary { offset: true, .. }
        | Self::FixedIncidence { offset: true, .. }
        | Self::Transmission { offset: true, .. } = self
        {
            let radius =
                radius_mm.ok_or("the offset of the specimen needs radius_mm of the instrument")?;
            terms.push(Arc::new(Offset::new(radius)?));
        }
        match *self {
            Self::FixedIncidence { incidence, .. } => {
                terms.push(Arc::new(FixedIncidence::new(incidence)?));
            }
            Self::Transmission {
                mu_t, incidence, ..
            } => {
                terms.push(Arc::new(Transmission::new(mu_t, incidence)?));
            }
            Self::Film { ref layers, .. } => {
                let read = |own: &LayerEntry| {
                    let phase = phases.iter().position(|phase| phase.name == own.phase);
                    let name = &own.phase;
                    let phase =
                        phase.ok_or_else(|| format!("specimen.film: no phase is named {name}"))?;
                    let mu_t = own.mu_t;
                    Ok(FilmLayer { phase, mu_t })
                };
                let layers = layers.iter().map(read).collect::<Result<Vec<_>, Error>>()?;
                terms.push(Arc::new(Film::new(&layers, phases)?));
            }
            Self::Capillary { mu_r, .. } => {
                if let Some(mu_r) = mu_r {
                    terms.push(Arc::new(Capillary::new(mu_r)));
                }
            }
            Self::Plate {
                mu_per_cm,
                thickness_mm,
                mu_r,
                ..
            } => {
                if let Some(mu_r) = mu_r {
                    terms.push(Arc::new(Capillary::new(mu_r)));
                }
                match (mu_per_cm, thickness_mm) {
                    (Some(mu), _) => {
                        terms.push(Arc::new(Plate::by_line(
                            mu,
                            thickness_mm,
                            radius_mm,
                            lines,
                        )?));
                    }
                    (None, Some(_)) => {
                        return Err("the thickness of the plate needs its mu_per_cm".into());
                    }
                    (None, None) => {}
                }
            }
        }
        match self.roughness() {
            None => {}
            Some(RoughnessEntry::Suortti([p, q])) => terms.push(Arc::new(Roughness { p, q })),
            Some(RoughnessEntry::Pitschke(PitschkeEntry { c, tau })) => {
                terms.push(Arc::new(Pitschke { c, tau }));
            }
        }
        Ok(terms)
    }
}

#[derive(Clone, Copy, Default, Deserialize, PartialEq)]
#[serde(rename_all = "lowercase")]
enum RadiationEntry {
    #[default]
    Xray,
    Neutron,
    Electron,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LineEntry {
    wavelength: f64,
    weight: f64,
    #[serde(default)]
    width: f64,
    /// Adds `pattern/wavelength2` for the second line, and so on, which stays where
    /// `pattern/wavelength` is refined.
    #[serde(default)]
    own_wavelength: bool,
    /// Adds `pattern/U2`, `pattern/V2` and `pattern/W2` for the second line, and so on.
    #[serde(default)]
    own_widths: bool,
    /// Adds `pattern/ratio2` for the second line, and so on: its intensity over that of the first,
    /// which starts from the ratio of the weights.
    #[serde(default)]
    own_ratio: bool,
    /// That of the capillary for this line, as `pattern/muR2` for the second, and so on.
    mu_r: Option<f64>,
    /// That of the plate in transmission for this line, as `pattern/mu_t2` for the second, and so on.
    mu_t: Option<f64>,
    /// That of the plate in reflection for this line, as `pattern/mu2` for the second, and so on.
    mu_per_cm: Option<f64>,
}

impl Instrument {
    fn radiation(&self) -> Result<Radiation, Error> {
        if self.energy_dispersive.is_some() {
            return match (self.radiation, &self.polarization) {
                (RadiationEntry::Xray, None) => Ok(Radiation::XRay { polarization: 1.0 }),
                (RadiationEntry::Neutron | RadiationEntry::Electron, _) => {
                    Err("energy_dispersive is for X-rays".into())
                }
                _ => Err(
                    "energy_dispersive takes no polarization: at one angle it is part of \
                          the scale"
                        .into(),
                ),
            };
        }
        match (self.radiation, &self.polarization) {
            (RadiationEntry::Xray, Some(polarization)) => Ok(Radiation::XRay {
                polarization: polarization.fraction()?,
            }),
            (RadiationEntry::Xray, None) => Err("an X-ray instrument needs a polarization".into()),
            (RadiationEntry::Neutron, None) => Ok(Radiation::Neutron),
            (RadiationEntry::Electron, None) => Ok(Radiation::Electron),
            (RadiationEntry::Neutron | RadiationEntry::Electron, Some(_)) => {
                Err("polarization is for X-rays alone".into())
            }
        }
    }

    fn is_bank(&self) -> bool {
        self.time_of_flight.is_some() || self.energy_dispersive.is_some()
    }

    fn has_wavelength(&self) -> bool {
        self.wavelength.is_some() || !self.lines.is_empty()
    }

    fn lines(&self) -> Result<Vec<Line>, Error> {
        let positive = |v: f64| v.is_finite() && v > 0.0;
        for (given, name) in [
            (self.time_of_flight.is_some(), "time_of_flight"),
            (self.energy_dispersive.is_some(), "energy_dispersive"),
        ] {
            if !given {
                continue;
            }
            if self.has_wavelength() {
                return Err(format!("{name} takes the place of a wavelength and of lines").into());
            }
            return Ok(vec![Line::sharp(1.0)]);
        }
        match (self.wavelength, self.lines.as_slice()) {
            (Some(wavelength), []) if positive(wavelength) => Ok(vec![Line::sharp(wavelength)]),
            (None, [_, ..]) => self
                .lines
                .iter()
                .map(|l| {
                    if !positive(l.wavelength)
                        || !positive(l.weight)
                        || !(l.width == 0.0 || positive(l.width))
                    {
                        return Err("an instrument.line needs a positive wavelength and weight and a non-negative width".into());
                    }
                    Ok(Line {
                        wavelength: l.wavelength,
                        weight: l.weight,
                        width: l.width,
                    })
                })
                .collect(),
            _ => Err("instrument needs a positive wavelength or one or more lines, not both".into()),
        }
    }
}

#[derive(Deserialize)]
#[serde(default, deny_unknown_fields)]
struct Model {
    background_terms: usize,
    max_iterations: usize,
    restraints_by_chi2: bool,
}

impl Default for Model {
    fn default() -> Self {
        Self {
            background_terms: 6,
            max_iterations: 100,
            restraints_by_chi2: false,
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PhaseFile {
    name: String,
    cif: PathBuf,
    /// Names of the `[[pattern]]` that have it, where not all do.
    patterns: Option<Vec<String>>,
    /// For X-rays.
    anomalous: Option<AnomalousEntry>,
    /// For X-rays, by atom: `{ O1 = { gaussians = { terms = [[a, b], …], constant = c } } }`, or
    /// `{ table = [[sin θ/λ, f], …] }`, in place of those of the built-in table.
    form_factors: Option<BTreeMap<String, FormFactor>>,
    /// Atoms spread over a sphere (Å) about their site, with harmonics up to `order`:
    /// `{ C1 = { radius = 3.55, order = 10 } }`.
    shells: Option<BTreeMap<String, Cloud>>,
    /// The layers of the phase and how they follow each other with faults:
    /// `{ layers = [{ name = "A", atoms = ["C1"] }], transitions = [{ from = "A", to = "A",
    /// shift = [0, 0, 1] }, …], count = { mean = 40 } }`.
    faults: Option<Stacked>,
    /// For neutrons: coherent scattering lengths (fm) by atom, `{ Li1 = -2.22 }` or for an
    /// absorber `{ Gd1 = [6.5, -13.82] }` with its imaginary part, in place of
    /// those of the built-in table.
    lengths: Option<BTreeMap<String, ScatteringLength>>,
    march: Option<MarchEntry>,
    texture: Option<TextureEntry>,
    /// Miller indices of the only planes that lie flat: other reflections are left out.
    oriented: Option<[i32; 3]>,
    /// The cell holds one of the layers that lie on each other at random.
    turbostratic: Option<LayersEntry>,
    /// Even degree up to which harmonics describe the preferred orientation.
    texture_order: Option<OrderEntry>,
    strain: Option<StrainEntry>,
    correlated_strain: Option<CorrelatedStrainEntry>,
    directed_strain: Option<DirectedStrainEntry>,
    harmonic_strain: Option<HarmonicStrainEntry>,
    size: Option<SizeEntry>,
    /// Shifts by reflection indices.
    #[serde(default)]
    shifts: Vec<HklShift>,
    /// Miller indices of the reflections with a width and a shift of their own.
    #[serde(default)]
    single: Vec<[i32; 3]>,
    extinction: Option<ExtinctionEntry>,
    becker_coppens: Option<BeckerCoppensEntry>,
    /// Displacement of the whole phase (Å²) to start from, one parameter for each pattern.
    b_overall: Option<f64>,
    /// Adds shifts of the lines of this phase alone: `<phase>/zero`, `<phase>/shift_cos_theta` and
    /// `<phase>/shift_sin_2theta`; over times of flight and energies `<phase>/zero` alone.
    #[serde(default)]
    own_shifts: bool,
    /// The same with `<phase>/shift_cos_2theta` besides.
    #[serde(default)]
    own_shift_cos_2theta: bool,
    /// Unknowns `<phase>/amplitude_<name>` for the ties of its structure.
    #[serde(default)]
    amplitudes: Vec<String>,
    /// Parameters U, V, W, X, Y of this phase besides those of the pattern.
    #[serde(default)]
    own_widths: bool,
    /// Adds `<phase>/U2`, `<phase>/V2` and `<phase>/W2` for the second line, 2, and so on.
    #[serde(default)]
    own_line_widths: Vec<usize>,
    /// A fit takes the intensities of this phase from the data and those of the others from their
    /// structure.
    #[serde(default)]
    lebail: bool,
    /// Which intensities that leaves as they are, and how it divides those that overlap.
    extraction: Option<ExtractionEntry>,
    /// Atoms with an anisotropic displacement, `*` for any text; left out, those the CIF gives
    /// a tensor for.
    anisotropic: Option<Vec<String>>,
    /// Diameter, for the weight fractions; in every phase or in none.
    particle_um: Option<f64>,
    /// In place of that of the instrument.
    shape: Option<PeakShape>,
    /// Operations and lattices that generate a space group in place of that of the CIF.
    #[serde(default)]
    symmetry: Vec<String>,
    /// In place of those of the atoms.
    intensities: Option<IntensitiesEntry>,
    /// For neutrons: a [`Magnetic`], whose form factors are as [`form_factor`] takes them.
    magnetic: Option<toml::Table>,
    /// Those after the first, with their shares `<phase>/domain2` and so on, in a list of a crystal.
    #[serde(default)]
    magnetic_domains: Vec<MagneticDomain>,
    /// For the moments of a magnetic CIF, by atom, as [`form_factor`] takes them.
    magnetic_form_factors: Option<BTreeMap<String, toml::Value>>,
    /// A [`Modulated`], whose form factors are as [`form_factor`] takes them.
    modulated: Option<toml::Table>,
    /// Parameters of the widths and the shift of the magnetic lines alone.
    #[serde(default)]
    magnetic_widths: bool,
    /// A Lorentzian width of the satellites alone, by harmonic.
    #[serde(default)]
    satellite_widths: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ExtractionEntry {
    region: Option<[f64; 2]>,
    only: Option<Part>,
    listed: Option<ListedEntry>,
    held: Option<HeldEntry>,
    start: Option<HeldEntry>,
    overlap: Option<Overlap>,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum HeldEntry {
    /// A file with h, k, l and the value on each line.
    Path(PathBuf),
    List(Vec<[f64; 4]>),
}

#[derive(Deserialize)]
#[serde(untagged)]
enum FactorsEntry {
    Bare(HeldEntry),
    With {
        list: HeldEntry,
        /// The reflections that are not in the list are left out of the pattern.
        only_listed: bool,
    },
}

#[derive(Deserialize)]
#[serde(untagged)]
enum ListedEntry {
    /// A file with h, k and l on each line.
    Path(PathBuf),
    List(Vec<[f64; 3]>),
}

impl ListedEntry {
    fn read(&self, directory: &Path) -> Result<Vec<[f64; 3]>, EngineError> {
        match self {
            Self::List(list) => Ok(list.clone()),
            Self::Path(path) => lines_of(&directory.join(path), braggfit_engine::read_indices),
        }
    }
}

/// What `read` makes of a file, with its name in every error.
fn lines_of<T>(
    path: &Path,
    read: impl Fn(&str) -> Result<T, EngineError>,
) -> Result<T, EngineError> {
    let explain = |error: String| EngineError::Unsupported(format!("{}: {error}", path.display()));
    let text = braggfit_io::text(path).map_err(|error| explain(error.to_string()))?;
    read(&text).map_err(|error| explain(error.to_string()))
}

impl HeldEntry {
    fn read(&self, directory: &Path) -> Result<Vec<Held>, EngineError> {
        match self {
            Self::List(list) => {
                let of = |&[h, k, l, area]: &[f64; 4]| Held {
                    hkl: [h, k, l],
                    area,
                };
                Ok(list.iter().map(of).collect())
            }
            Self::Path(path) => lines_of(&directory.join(path), braggfit_engine::read_held),
        }
    }
}

/// A file with two title lines, then h, k, l, multiplicity and value.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct IntensitiesEntry {
    path: PathBuf,
    amount: Amount,
}

impl IntensitiesEntry {
    fn read(&self, directory: &Path) -> Result<Listing, EngineError> {
        let path = directory.join(&self.path);
        let named = |error: &dyn std::fmt::Display| {
            EngineError::Unsupported(format!("{}: {error}", path.display()))
        };
        let text = braggfit_io::text(&path).map_err(|error| named(&error))?;
        let listed = braggfit_engine::read_intensities(&text);
        Ok(Listing {
            amount: self.amount,
            reflections: listed.map_err(|error| named(&error))?,
        })
    }
}

/// What a phase has of its own in a pattern. One of the strains takes the place of all of them.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Broadening {
    strain: Option<StrainEntry>,
    correlated_strain: Option<CorrelatedStrainEntry>,
    directed_strain: Option<DirectedStrainEntry>,
    harmonic_strain: Option<HarmonicStrainEntry>,
    size: Option<SizeEntry>,
    #[serde(default)]
    shifts: Vec<HklShift>,
}

impl Broadening {
    fn has_strain(&self) -> bool {
        self.strain.is_some()
            || self.correlated_strain.is_some()
            || self.directed_strain.is_some()
            || self.harmonic_strain.is_some()
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct StrainEntry {
    /// Root mean square Δd/d in every direction to start from.
    start: f64,
    /// Lorentzian share.
    mixing: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CorrelatedStrainEntry {
    components: Vec<StrainComponent>,
    /// Lorentzian share.
    mixing: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct DirectedStrainEntry {
    parts: Vec<DirectedPart>,
    /// Lorentzian share.
    mixing: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct HarmonicStrainEntry {
    /// Δd/d (rms) in every direction, to start from.
    start: f64,
    /// Even degree of the harmonics.
    order: usize,
    /// Lorentzian share.
    mixing: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SizeEntry {
    /// In every direction (Å), to start from.
    diameter: f64,
    /// Lorentzian share.
    mixing: f64,
    /// `{ harmonics = 4 }` or `"quadratic"`; one size without it.
    #[serde(default = "sphere")]
    shape: SizeShape,
    #[serde(default)]
    extra: Vec<ExtraSize>,
}

fn sphere() -> SizeShape {
    SizeShape::Harmonics(0)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ExtinctionEntry {
    model: ExtinctionModel,
    /// Value of the parameter to start from.
    #[serde(default)]
    start: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BeckerCoppensEntry {
    #[serde(default)]
    solution: BeckerCoppensForm,
    #[serde(default)]
    distribution: MosaicSpread,
    part: ExtinctionPart,
    /// Of the crystallites, µm, to start from.
    radius: Option<f64>,
    /// g, per radian, to start from.
    mosaic: Option<f64>,
    /// Mean way through the crystal, mm.
    path: Option<f64>,
}

impl BeckerCoppensEntry {
    fn build(&self, index: usize, phase: &Phase) -> Result<BeckerCoppens, String> {
        for (value, is_used, key) in [
            (self.radius, self.part.has_radius(), "radius"),
            (self.mosaic, self.part.has_mosaic(), "mosaic"),
            (self.path, self.part.has_path(), "path"),
        ] {
            if value.is_some() != is_used {
                let what = if is_used { "needs" } else { "has no" };
                return Err(format!(
                    "{}: becker_coppens: this part of the extinction {what} `{key}`",
                    phase.name
                ));
            }
        }
        let of = (self.solution, self.distribution, self.part);
        let start = [self.radius, self.mosaic].map(Option::unwrap_or_default);
        let path = self.path.unwrap_or_default();
        BeckerCoppens::new(index, phase, of, start, path).map_err(|e| e.to_string())
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LayersEntry {
    stacking: CellAxis,
    /// How many layer spacings the cell is long.
    layers: u32,
    /// FWHM of its reflections in steps of the rods.
    #[serde(default)]
    broadening: f64,
}

#[derive(Clone, Copy, Deserialize)]
#[serde(untagged)]
enum OrderEntry {
    /// About the axis of the specimen.
    Bare(usize),
    With {
        order: usize,
        axis: TextureAxis,
    },
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MarchEntry {
    /// Miller indices of the planes whose normals gather at the texture axis if r < 1.
    direction: [i32; 3],
    r: f64,
    /// That of the specimen if it is left out.
    axis: Option<TextureAxis>,
}

/// Several preferred orientations, `parts = [{ direction, coefficient, share }, …]`.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct TextureEntry {
    /// `"march"` with r or `"exponential"` with G as the coefficients.
    density: PoleDensity,
    parts: Vec<PoleShare>,
    /// What the shares leave, `{ direction, coefficient }`; without it that lies at random.
    rest: Option<Poles>,
    /// That of the specimen if it is left out.
    axis: Option<TextureAxis>,
}

/// `"table"`, `"none"`, or a table by atom: `{ Pb1 = [f′, f″] }` holds for every emission line,
/// `{ Pb1 = [[f′, f″], …] }` has one pair per line. Atoms left out come from the built-in table.
#[derive(Deserialize)]
#[serde(untagged)]
enum AnomalousEntry {
    Named(AnomalousSource),
    Sites(BTreeMap<String, Pairs>),
}

impl AnomalousEntry {
    fn read(&self) -> Anomalous {
        match self {
            Self::Named(AnomalousSource::None) => Anomalous::default(),
            Self::Named(AnomalousSource::Table) => Anomalous {
                table: true,
                sites: BTreeMap::new(),
            },
            Self::Sites(sites) => Anomalous {
                table: true,
                sites: (sites.iter())
                    .map(|(label, pairs)| {
                        let pairs = match pairs {
                            Pairs::Every(pair) => vec![*pair],
                            Pairs::ByLine(pairs) => pairs.clone(),
                        };
                        (label.clone(), pairs)
                    })
                    .collect(),
            },
        }
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "lowercase")]
enum AnomalousSource {
    Table,
    None,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum Pairs {
    Every([f64; 2]),
    ByLine(Vec<[f64; 2]>),
}

impl PhaseFile {
    fn read(&self, directory: &Path) -> Result<Structure, EngineError> {
        let mut structure = read_structure(&self.name, &directory.join(&self.cif))?;
        let phase = &mut structure.phase;
        phase.own_widths = self.own_widths;
        phase.lebail = self.lebail;
        if let Some(entry) = &self.extraction {
            let areas = |own: &Option<HeldEntry>| {
                let own = own.as_ref().map(|own| own.read(directory));
                Ok::<_, EngineError>(own.transpose()?.unwrap_or_default())
            };
            let listed = entry.listed.as_ref().map(|own| own.read(directory));
            phase.extraction = Extraction {
                region: entry.region,
                only: entry.only,
                listed: listed.transpose()?.unwrap_or_default(),
                held: areas(&entry.held)?,
                start: areas(&entry.start)?,
                overlap: entry.overlap,
            };
        }
        phase.particle_um = self.particle_um;
        phase.shape = self.shape.clone();
        if let Some(patterns) = &self.anisotropic {
            let sites = phase.sites();
            for pattern in patterns {
                if !sites.iter().any(|site| matches(pattern, &site.label)) {
                    return Err(EngineError::Unsupported(format!(
                        "{}: no atom matches {pattern}",
                        self.name
                    )));
                }
            }
            phase.set_anisotropic(|label| patterns.iter().any(|p| matches(p, label)))?;
        }
        if !self.symmetry.is_empty() {
            phase.set_symmetry(&self.symmetry)?;
        }
        if let Some(entry) = &self.intensities {
            phase.intensities = Some(entry.read(directory)?);
        }
        if let Some(entry) = &self.magnetic {
            let magnetic = magnetic(entry.clone(), directory, phase);
            phase.magnetic = Some(magnetic.map_err(|error| {
                EngineError::Unsupported(format!("{}: magnetic: {error}", self.name))
            })?);
        }
        if let Some(given) = &self.magnetic_form_factors {
            let read = with_form_factors(phase, given, directory);
            read.map_err(|error| {
                let name = &self.name;
                EngineError::Unsupported(format!("{name}: magnetic_form_factors: {error}"))
            })?;
        }
        if let Some(entry) = &self.modulated {
            let modulated = modulated(entry.clone(), directory, phase);
            phase.modulated = Some(modulated.map_err(|error| {
                EngineError::Unsupported(format!("{}: modulated: {error}", self.name))
            })?);
        }
        Ok(structure)
    }

    fn has_wave_moments(&self) -> bool {
        let atoms = self.modulated.as_ref().and_then(|own| own.get("atoms"));
        let mut atoms = atoms.and_then(|v| v.as_array()).into_iter().flatten();
        atoms.any(|atom| atom.get("moment").is_some())
    }
}

/// The ties between parameters that there are, and the names of the others.
fn kept(
    ties: impl IntoIterator<Item = (String, Formula)>,
    params: &braggfit_engine::Params,
) -> (BTreeMap<String, Formula>, Vec<String>) {
    let mut params = params.clone();
    for param in params.values_mut() {
        param.state = State::Fixed;
    }
    let (mut kept, mut lost) = (BTreeMap::new(), Vec::new());
    for (name, tie) in ties {
        if let Some(param) = params.get_mut(&name) {
            param.state = State::Tied(tie.clone());
            if braggfit_engine::check_ties(&params).is_ok() {
                kept.insert(name, tie);
                continue;
            }
            if let Some(param) = params.get_mut(&name) {
                param.state = State::Fixed;
            }
        }
        lost.push(name);
    }
    (kept, lost)
}

fn read_table(directory: &Path) -> impl Fn(&str) -> Result<String, String> {
    move |path| ion_table(&directory.join(path))
}

/// The form factor and multipoles of an entry with a moment, with the label of its atom.
fn read_density(
    entry: &mut toml::Value,
    site: Option<toml::Value>,
    directory: &Path,
    phase: &Phase,
) -> Result<(), Error> {
    if let Some(own) = entry.get_mut("form_factor") {
        let mut given = serde_json::to_value(&*own)?;
        let label = site.as_ref().and_then(|site| site.as_str());
        resolve_axes(&mut given, phase, label.unwrap_or_default())?;
        *own = toml::Value::try_from(form_factor(given, read_table(directory))?)?;
    }
    if let Some(own) = entry.get_mut("multipoles") {
        let found = multipoles(serde_json::to_value(&*own)?, read_table(directory))?;
        *own = toml::Value::try_from(found)?;
    }
    Ok(())
}

fn with_form_factors(
    phase: &mut Phase,
    given: &BTreeMap<String, toml::Value>,
    directory: &Path,
) -> Result<(), Error> {
    let placed = phase.clone();
    let mut own: Vec<(&str, &mut braggfit_engine::MagneticFormFactor)> = Vec::new();
    if let Some(Moments::Atoms(atoms)) = phase.magnetic.as_mut().map(|own| &mut own.moments) {
        own.extend((atoms.iter_mut()).map(|atom| (&*atom.site, &mut atom.form_factor)));
    }
    for atom in phase.modulated.iter_mut().flat_map(|own| &mut own.atoms) {
        if let Some(moment) = &mut atom.moment {
            own.push((&atom.site, &mut moment.form_factor));
        }
    }
    if own.is_empty() {
        return Err("only for the moments that a magnetic CIF gives by atom".into());
    }
    for (label, value) in given {
        let mut value = serde_json::to_value(value)?;
        resolve_axes(&mut value, &placed, label)?;
        let found = form_factor(value, read_table(directory))?;
        let mut is_known = false;
        for (_, factor) in own.iter_mut().filter(|(site, _)| site == label) {
            **factor = found.clone();
            is_known = true;
        }
        if !is_known {
            return Err(format!("no moment at an atom {label}").into());
        }
    }
    Ok(())
}

fn modulated(mut entry: toml::Table, directory: &Path, phase: &Phase) -> Result<Modulated, Error> {
    let atoms = entry.get_mut("atoms").and_then(|v| v.as_array_mut());
    for atom in atoms.into_iter().flatten() {
        let site = atom.get("site").cloned();
        if let Some(moment) = atom.get_mut("moment") {
            read_density(moment, site, directory, phase)?;
        }
    }
    Ok(entry.try_into()?)
}

fn magnetic(mut entry: toml::Table, directory: &Path, phase: &Phase) -> Result<Magnetic, Error> {
    let axes = SphericalAxes::new(phase.cell())?;
    let moments = entry.get_mut("moments").and_then(|v| v.as_table_mut());
    let atoms = moments.into_iter().flat_map(|kinds| kinds.iter_mut());
    let atoms = atoms
        .filter_map(|(_, atoms)| atoms.as_array_mut())
        .flatten();
    for atom in atoms {
        let site = atom.get("site").cloned();
        read_density(atom, site, directory, phase)?;
    }
    let atoms = entry.get_mut("moments").and_then(|v| v.get_mut("atoms"));
    for atom in atoms.and_then(|v| v.as_array_mut()).into_iter().flatten() {
        if let Some(atom) = atom.as_table_mut() {
            to_components(atom, &axes)?;
        }
    }
    Ok(entry.try_into()?)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SizeAndAngles {
    size: f64,
    #[serde(default)]
    theta: f64,
    #[serde(default)]
    phi: f64,
}

/// Where the moments are helices, their components.
fn helices(name: &str, moments: &mut [toml::Value], axes: &SphericalAxes) -> Result<bool, Error> {
    let is_helix = |moment: &toml::Value| moment.get("size").is_some();
    if !moments.iter().any(is_helix) {
        return Ok(false);
    }
    if !moments.iter().all(is_helix) {
        return Err(format!("{name}: give all its moments as a helix or none").into());
    }
    for moment in moments {
        let read = moment
            .clone()
            .try_into::<braggfit_mcp::magnetic::GivenHelix>();
        let read = read.map_err(|error| error.to_string());
        let parts = read.and_then(|helix| helix.components(axes));
        let [real, imaginary] = parts.map_err(|error| format!("{name}: {error}"))?;
        let parts = [("real", real), ("imaginary", imaginary)];
        let parts = parts.map(|(key, part)| Ok((key.to_owned(), toml::Value::try_from(part)?)));
        *moment = toml::Value::Table(parts.into_iter().collect::<Result<_, Error>>()?);
    }
    Ok(true)
}

/// An atom with its moments by size and angles, or as a helix, is refined by them.
fn to_components(atom: &mut toml::Table, axes: &SphericalAxes) -> Result<(), Error> {
    let name = atom.get("name").and_then(|v| v.as_str()).unwrap_or("atom");
    let name = name.to_owned();
    if let Some(form) = atom.remove("spherical") {
        atom.entry("form").or_insert(form);
    }
    if let Some(moments) = atom.get_mut("moments").and_then(|v| v.as_array_mut())
        && helices(&name, moments, axes)?
    {
        atom.insert("form".into(), "helix".into());
        return Ok(());
    }
    let moments = atom.get_mut("moments").and_then(|v| v.as_array_mut());
    let parts = moments
        .into_iter()
        .flatten()
        .filter_map(|moment| moment.as_table_mut())
        .flat_map(|moment| moment.iter_mut());
    let (mut by_angles, mut by_components) = (false, false);
    for (_, part) in parts {
        if !part.is_table() {
            by_components = true;
            continue;
        }
        by_angles = true;
        let SizeAndAngles { size, theta, phi } = part
            .clone()
            .try_into()
            .map_err(|error| format!("{name}: {error}"))?;
        // Components do not keep an angle that means nothing.
        let lost = match size == 0.0 {
            true => theta != 0.0 || phi != 0.0,
            false => (theta == 0.0 || theta == 180.0) && phi != 0.0,
        };
        if size < 0.0 || !(0.0..=180.0).contains(&theta) {
            return Err(format!("{name}: a size is 0 or more, and theta from 0 to 180").into());
        }
        if lost {
            return Err(format!(
                "{name}: a moment of size 0 has no angles and one along z no phi; leave them out \
                 here, and give their start under [parameters]"
            )
            .into());
        }
        let components = axes.components(Spherical { size, theta, phi });
        *part = toml::Value::try_from(components)?;
    }
    if by_angles && by_components {
        return Err(format!("{name}: give all its moments by components or all by angles").into());
    }
    if by_angles {
        atom.insert("form".into(), "spherical".into());
    }
    Ok(())
}

#[derive(Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
struct Entry {
    value: Option<f64>,
    #[serde(default)]
    refine: bool,
    min: Option<f64>,
    max: Option<f64>,
    tie: Option<String>,
    factor: Option<f64>,
    offset: Option<f64>,
}

/// A bare number is the value alone.
struct Given(Entry);

impl<'de> Deserialize<'de> for Given {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct Either;

        impl<'de> Visitor<'de> for Either {
            type Value = Given;

            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("a number or a table such as { value = 0.5, refine = true }")
            }

            fn visit_f64<E: serde::de::Error>(self, value: f64) -> Result<Given, E> {
                Ok(Given(Entry {
                    value: Some(value),
                    ..Entry::default()
                }))
            }

            fn visit_i64<E: serde::de::Error>(self, value: i64) -> Result<Given, E> {
                self.visit_f64(value as f64)
            }

            fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Given, A::Error> {
                Entry::deserialize(MapAccessDeserializer::new(map)).map(Given)
            }
        }

        deserializer.deserialize_any(Either)
    }
}

fn entries<'de, D: Deserializer<'de>>(
    deserializer: D,
) -> Result<BTreeMap<String, Entry>, D::Error> {
    let given = BTreeMap::<String, Given>::deserialize(deserializer)?;
    Ok(given
        .into_iter()
        .map(|(name, given)| (name, given.0))
        .collect())
}

/// Parameters freed in addition to those of earlier stages.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Stage {
    free: Vec<String>,
}

fn missing(experiment: &Experiment, pattern: &str) -> Error {
    match pattern.contains('*') {
        true => format!("no parameter matches {pattern}").into(),
        false => {
            braggfit_engine::explain(experiment, EngineError::UnknownParameter(pattern.into()))
                .into()
        }
    }
}

/// `*` in a pattern stands for any text.
fn matches(pattern: &str, name: &str) -> bool {
    let Some((prefix, rest)) = pattern.split_once('*') else {
        return pattern == name;
    };
    name.strip_prefix(prefix).is_some_and(|tail| {
        (0..=tail.len())
            .filter(|&i| tail.is_char_boundary(i))
            .any(|i| matches(rest, &tail[i..]))
    })
}

impl Input {
    pub fn read(path: &Path) -> Result<Self, Error> {
        let of_file = |error: &dyn std::fmt::Display| format!("{}: {error}", path.display());
        let is =
            |ending: &str| (path.extension()).is_some_and(|own| own.eq_ignore_ascii_case(ending));
        let text = braggfit_io::text(path).map_err(|error| of_file(&error))?;
        let read = toml::from_str(&text).map_err(|error| match () {
            () if is("toml") => of_file(&error),
            () if is("gpx") => of_file(
                &"a project of GSAS-II is not read: start a new refinement from its CIF, data and \
                  .instprm",
            ),
            () if Self::is_structure(path) => of_file(
                &"a structure alone: this needs a project or an input file, which has the \
                  instrument",
            ),
            () => of_file(&"neither a project (.json) nor an input file (.toml)"),
        });
        Ok(read?)
    }

    /// Whether the file at `path` is a structure alone.
    pub fn is_structure(path: &Path) -> bool {
        (path.extension()).is_some_and(|own| {
            ["cif", "mcif"]
                .iter()
                .any(|cif| own.eq_ignore_ascii_case(cif))
        })
    }

    /// As [`Self::read`], or the phase of a CIF, in neutrons of 1 Å.
    pub fn read_or_structure(path: &Path) -> Result<Self, Error> {
        if !Self::is_structure(path) {
            return Self::read(path);
        }
        let stem = path.file_stem().unwrap_or_default().to_string_lossy();
        let name = stem.replace(
            |c: char| !(c.is_ascii_alphanumeric() || "_-".contains(c)),
            "_",
        );
        let name = if name == "pattern" { "phase" } else { &*name };
        let file = Path::new(path.file_name().unwrap_or_default());
        Ok(serde_json::from_value(serde_json::json!({
            "instrument": { "wavelength": 1.0, "radiation": "neutron" },
            "phase": [{ "name": name, "cif": file }],
        }))?)
    }

    /// The input, or one without anything else, with the stages of a file that has only those.
    pub fn staged(input: Option<Self>, path: &Path) -> Result<Self, Error> {
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Stages {
            stage: Vec<Stage>,
        }
        let of_file = |error: &dyn std::fmt::Display| format!("{}: {error}", path.display());
        let text = braggfit_io::text(path).map_err(|error| of_file(&error))?;
        let Stages { stage } = toml::from_str(&text).map_err(|error| of_file(&error))?;
        Ok(Self {
            stages: stage,
            ..input.unwrap_or_default()
        })
    }

    /// The input with a flat pattern in place of `[data]`, for work that does not look at it.
    /// As it is if it has data.
    #[must_use]
    pub fn without_data(mut self) -> Self {
        if self.data.is_some() || !self.patterns.is_empty() {
            return self;
        }
        self.data = Some(Data {
            file: PathBuf::new(),
            frame: None,
            layout: None,
            sampling: Some(SamplingEntry::Point),
            intensities: None,
            pair_distribution: None,
            min: None,
            max: None,
            excluded: Vec::new(),
            weighting: Some(Weighting::Unit),
            smallest_d: None,
            smallest_magnetic_d: None,
            smallest_satellite_d: None,
            least_measured: None,
            reflection_factors: BTreeMap::new(),
            absent: true,
        });
        self
    }

    fn setup(&self, own: &Own, phases: &[Phase], directory: &Path) -> Result<Setup, Error> {
        let instrument = own.instrument;
        let mut terms: Vec<Arc<dyn Term>> = Vec::new();
        if let Some(factor) = instrument.lorentz {
            terms.push(Arc::new(Lorentz { factor }));
        }
        if instrument.variable_slit {
            terms.push(Arc::new(VariableSlit));
        }
        if let Some(two_theta) = instrument.overflow_below {
            terms.push(Arc::new(Overflow::new(two_theta)?));
        }
        if let Some(curve) = &instrument.intensity_curve {
            terms.push(Arc::new(IntensityCurve::new(curve.clone())?));
        }
        if instrument.refine_wavelength {
            terms.push(Arc::new(Wavelength));
        }
        let lines = instrument.lines.iter().enumerate();
        for (line, entry) in lines {
            if entry.own_wavelength {
                terms.push(Arc::new(LineWavelength { line }));
            }
            if entry.own_widths {
                terms.push(Arc::new(LineWidths { line }));
            }
            if entry.own_ratio {
                terms.push(Arc::new(LineRatio { line }));
            }
            if let Some(mu_r) = entry.mu_r {
                terms.push(Arc::new(LineAbsorption::new(line, mu_r)));
            }
            if let Some(mu_t) = entry.mu_t {
                terms.push(Arc::new(LineThickness::new(line, mu_t)));
            }
        }
        let mut calibration = None;
        if let Some(resolution) = &instrument.resolution {
            let file = resolution.read(directory)?;
            calibration = resolution.calibration.then(|| file.calibration());
            terms.push(Arc::new(file));
        }
        let relative_bins = own.data.relative_bins();
        if let Some(bank) = &instrument.time_of_flight {
            let bank = bank.read(relative_bins, calibration.as_ref(), directory)?;
            terms.push(TermSpec::TimeOfFlight(bank).build(phases)?);
        } else if relative_bins.is_some() {
            return Err("a relative_bin_width needs time_of_flight of the instrument".into());
        }
        if let Some(detector) = &instrument.energy_dispersive {
            let detector = detector.read(directory)?;
            terms.push(TermSpec::EnergyDispersive(detector).build(phases)?);
        }
        let xray = instrument.radiation != RadiationEntry::Neutron;
        let listed = own.data.intensities.as_ref();
        let listed = listed.and_then(|list| list.phase.as_ref());
        let seen = |entry: &PhaseFile, phase: &Phase| {
            let magnetic = phase.magnetic.as_ref();
            let patterns = entry.patterns.as_ref();
            patterns.is_none_or(|all| all.iter().any(|one| Some(one.as_str()) == own.name))
                && listed.is_none_or(|name| phase.name == *name)
                && (!xray
                    || self.has_waves_alone(phase)
                    || magnetic.is_none_or(|magnetic| magnetic.nuclear))
        };
        let (entries, mut phases): (Vec<_>, Vec<_>) = (self.phases.iter().zip(phases.to_vec()))
            .filter(|(entry, phase)| seen(entry, phase))
            .unzip();
        let of_plate = instrument.lines.iter().enumerate();
        let of_plate: Vec<PlateLine> = of_plate
            .filter_map(|(line, entry)| {
                let mu_per_cm = entry.mu_per_cm?;
                Some(PlateLine { line, mu_per_cm })
            })
            .collect();
        let absorbs = matches!(
            own.specimen,
            Some(Specimen::Plate {
                mu_per_cm: Some(_),
                ..
            })
        );
        if !of_plate.is_empty() && !absorbs {
            return Err("mu_per_cm of an emission line needs that of [specimen.plate]".into());
        }
        if let Some(specimen) = own.specimen {
            let of_specimen = specimen.terms(instrument.radius_mm, of_plate, &phases)?;
            terms.splice(0..0, of_specimen);
        }
        let list = own.data.intensities.as_ref().map(|given| {
            let file = Intensities::read(&directory.join(&own.data.file), given.format)?;
            let (list, data) = given.take(&file, &phases)?;
            Ok::<_, Error>((list, own.data.cut(data), file))
        });
        let list = list.transpose()?;
        let pairs = own.data.pair_distribution.as_ref();
        if list.is_some() && pairs.is_some() {
            return Err("the data are a list of intensities or G(r), not both".into());
        }
        // Beside patterns a phase can have what is only for them, and what is only for a crystal.
        let has_peaks = list.is_none() && pairs.is_none();
        let is_beside = !has_peaks && !self.patterns.is_empty();
        let of_crystal = |own: &IntensityList| own.kind == ListKind::Crystal;
        let has_lines = !is_beside;
        let has_texture = !(is_beside && list.as_ref().is_none_or(|(own, ..)| of_crystal(own)));
        let has_extinction = list.is_some()
            || !is_beside && (self.patterns.iter()).all(|own| own.data.intensities.is_none());
        // The profile beside a list does not tell the domains apart, and X-rays see none.
        let mut others = self
            .patterns
            .iter()
            .filter(|one| Some(one.name.as_str()) != own.name);
        let has_domains =
            !xray && (list.is_some() || others.all(|one| one.data.intensities.is_none()));
        for (index, (entry, phase)) in entries.into_iter().zip(&mut phases).enumerate() {
            let axis = |field: &str| {
                let bank = instrument.time_of_flight.as_ref();
                let axis = own.specimen.and_then(Specimen::texture_axis);
                let axis = axis.or_else(|| bank.and_then(BankEntry::texture_axis));
                let detector = instrument.energy_dispersive.as_ref();
                let axis = axis.or_else(|| detector.and_then(DetectorEntry::texture_axis));
                axis.ok_or_else(|| {
                    let name = &entry.name;
                    format!("{name}: {field} needs [specimen.capillary], [specimen.plate] or another with an axis")
                })
            };
            if let Some(given) = entry.texture_order.filter(|_| has_texture) {
                let (order, axis) = match given {
                    OrderEntry::Bare(order) => (order, axis("texture_order")?),
                    OrderEntry::With { order, axis } => (order, axis),
                };
                let texture = Harmonics::new(index, phase, order, axis)?;
                terms.push(Arc::new(texture));
            }
            let smallest = own.data.smallest_d.as_ref();
            if let Some(d) = smallest.and_then(|given| given.of(&entry.name)) {
                terms.push(Arc::new(SmallestSpacing::new(index, phase, d)?));
            }
            if !has_lines {
                phase.own_widths = false;
                phase.lebail = false;
                phase.particle_um = None;
                phase.shape = None;
            }
            let of_pattern = own.broadening.and_then(|given| given.get(&entry.name));
            let of_strain = of_pattern.filter(|own| own.has_strain());
            let (strain, correlated, directed, harmonic) = match of_strain {
                Some(own) => (
                    &own.strain,
                    &own.correlated_strain,
                    &own.directed_strain,
                    &own.harmonic_strain,
                ),
                None => (
                    &entry.strain,
                    &entry.correlated_strain,
                    &entry.directed_strain,
                    &entry.harmonic_strain,
                ),
            };
            let size = of_pattern.and_then(|own| own.size.as_ref());
            let size = size.or(entry.size.as_ref());
            let shifts = of_pattern.map(|own| &own.shifts);
            let shifts = shifts
                .filter(|own| !own.is_empty())
                .unwrap_or(&entry.shifts);
            let strain = strain.as_ref().filter(|_| has_lines);
            if let Some(&StrainEntry { start, mixing }) = strain {
                terms.push(Arc::new(Strain::new(index, phase, start, mixing)?));
            }
            let strain = correlated.as_ref().filter(|_| has_lines);
            if let Some(CorrelatedStrainEntry { components, mixing }) = strain {
                let strain = CorrelatedStrain::new(index, phase, components, *mixing)?;
                terms.push(Arc::new(strain));
            }
            let strain = directed.as_ref().filter(|_| has_lines);
            if let Some(DirectedStrainEntry { parts, mixing }) = strain {
                terms.push(Arc::new(DirectedStrain::new(index, phase, parts, *mixing)?));
            }
            let strain = harmonic.as_ref().filter(|_| has_lines);
            if let Some(&HarmonicStrainEntry {
                start,
                order,
                mixing,
            }) = strain
            {
                let strain = HarmonicStrain::new(index, phase, start, order, mixing)?;
                terms.push(Arc::new(strain));
            }
            if let Some(size) = size.filter(|_| has_lines) {
                let SizeEntry {
                    diameter,
                    mixing,
                    shape,
                    extra,
                } = size;
                let size = Size::new(index, phase, *diameter, *mixing, *shape, extra)?;
                terms.push(Arc::new(size));
            }
            if has_lines && !shifts.is_empty() {
                terms.push(Arc::new(HklShifts::new(index, phase, shifts)?));
            }
            if has_lines && !entry.single.is_empty() {
                let mut single = Single::new(index, phase, &entry.single)?;
                let mut listed = entry.single.clone();
                if xray && !self.has_waves_alone(phase) {
                    let mut bare = phase.clone();
                    bare.magnetic = None;
                    listed.retain(|&hkl| Single::new(index, &bare, &[hkl]).is_ok());
                    single = Single::new(index, &bare, &listed)?;
                }
                if instrument.is_bank() {
                    single = single.of_axis();
                }
                let bank = instrument.time_of_flight.as_ref();
                if bank.is_some_and(|bank| bank.pulse != PulseShape::Symmetric) {
                    single = single.with_pulse();
                } else {
                    let shape = own.shapes.and_then(|given| given.get(&entry.name));
                    let shape = shape.or(phase.shape.as_ref()).or(instrument.shape.as_ref());
                    single = single.with_sides(shape.map_or(0, PeakShape::sides))?;
                }
                if !listed.is_empty() {
                    terms.push(Arc::new(single));
                }
            }
            for &line in entry.own_line_widths.iter().filter(|_| has_lines) {
                if (2..=instrument.lines.len()).contains(&line) {
                    let line = line - 1;
                    terms.push(Arc::new(PhaseLineWidths { phase: index, line }));
                }
            }
            if instrument.is_bank() && entry.own_shifts && !entry.own_shift_cos_2theta {
                terms.push(Arc::new(PhaseZero::new(index, phase)));
            } else if has_lines && entry.own_shift_cos_2theta {
                terms.push(Arc::new(PhaseShift::new(index, phase).with_cos_2theta()));
            } else if has_lines && entry.own_shifts {
                terms.push(Arc::new(PhaseShift::new(index, phase)));
            }
            if !entry.amplitudes.is_empty() {
                terms.push(Arc::new(ModeAmplitudes::new(
                    index,
                    phase,
                    &entry.amplitudes,
                )?));
            }
            if !entry.magnetic_domains.is_empty() && has_domains {
                let own = MagneticDomains::new(index, phase, &entry.magnetic_domains)?;
                terms.push(Arc::new(own));
            }
            if let Some(b) = entry.b_overall {
                terms.push(Arc::new(OverallDisplacement::new(index, phase, b)));
            }
            let extinction = entry.extinction.as_ref().filter(|_| has_extinction);
            if let Some(&ExtinctionEntry { model, start }) = extinction {
                terms.push(Arc::new(Extinction::new(index, phase, model, start)));
            }
            if let Some(entry) = entry.becker_coppens.as_ref().filter(|_| has_extinction) {
                terms.push(Arc::new(entry.build(index, phase)?));
            }
            if let Some(&MarchEntry {
                direction,
                r,
                axis: given,
            }) = entry.march.as_ref().filter(|_| has_texture)
            {
                let axis = given.map_or_else(|| axis("march"), Ok)?;
                terms.push(Arc::new(March::new(index, phase, direction, axis, r)?));
            }
            if let Some(given) = entry.texture.as_ref().filter(|_| has_texture) {
                let axis = given.axis.map_or_else(|| axis("texture"), Ok)?;
                let (density, parts) = (given.density, &given.parts);
                let texture = TextureMixture::new(index, phase, axis, density, parts, given.rest)?;
                terms.push(Arc::new(texture));
            }
            if let Some(direction) = entry.oriented.filter(|_| has_texture) {
                terms.push(Arc::new(Oriented::new(index, phase, direction)?));
            }
            if let Some(given) = own.data.reflection_factors.get(&entry.name) {
                let (list, only_listed) = match given {
                    FactorsEntry::Bare(list) => (list, false),
                    &FactorsEntry::With {
                        ref list,
                        only_listed,
                    } => (list, only_listed),
                };
                let list = list.read(directory)?.into_iter();
                let list = list.map(|Held { hkl, area }| HklFactor { hkl, value: area });
                let list: Vec<_> = list.collect();
                let known = HklFactors::new(index, phase, &list)?;
                terms.push(match only_listed {
                    true => Arc::new(known.with_only_listed()),
                    false => Arc::new(known),
                });
            }
            if let Some(given) = entry.turbostratic.as_ref().filter(|_| has_texture) {
                let &LayersEntry {
                    stacking,
                    layers,
                    broadening,
                } = given;
                let term = Turbostratic::new(index, phase, stacking, layers)?;
                terms.push(Arc::new(term.with_broadening(broadening)?));
            }
            let shape = own.shapes.and_then(|given| given.get(&entry.name));
            if let Some(shape) = shape {
                phase.shape = Some(shape.clone());
            }
            let given = own.intensities.and_then(|given| given.get(&entry.name));
            if let Some(given) = given {
                phase.intensities = Some(given.read(directory)?);
            }
            // X-rays have no lines of a magnetic structure that neutrons share the phase with.
            let mut without = false;
            match instrument.radiation {
                RadiationEntry::Xray | RadiationEntry::Electron => {
                    if instrument.radiation == RadiationEntry::Xray {
                        let given = own.anomalous.and_then(|given| given.get(&entry.name));
                        let given = given.or(entry.anomalous.as_ref());
                        phase.anomalous = given.map(AnomalousEntry::read).unwrap_or_default();
                    }
                    let given = own.form_factors.and_then(|given| given.get(&entry.name));
                    let given = given.or(entry.form_factors.as_ref());
                    phase.form_factors = given.cloned().unwrap_or_default();
                    if !self.has_waves_alone(phase) {
                        without = phase.magnetic.take().is_some();
                    }
                }
                RadiationEntry::Neutron => {
                    if has_lines && entry.magnetic_widths {
                        terms.push(Arc::new(MagneticLines::new(index, phase)?));
                    }
                    let given = own.lengths.and_then(|given| given.get(&entry.name));
                    let given = given.or(entry.lengths.as_ref());
                    phase.lengths = given.cloned().unwrap_or_default();
                }
            }
            phase.shells = entry.shells.clone().unwrap_or_default();
            phase.faults.clone_from(&entry.faults);
            if has_lines && entry.satellite_widths && !without {
                terms.push(Arc::new(SatelliteSize::new(index, phase)?));
            }
            let least = match &own.data.smallest_magnetic_d {
                Some(SmallestD::All(_)) if phase.magnetic.is_none() => None,
                given => given.as_ref().and_then(|given| given.of(&entry.name)),
            };
            if let Some(d) = least {
                terms.push(Arc::new(SmallestMagneticSpacing::new(index, phase, d)?));
            }
            let least = match &own.data.smallest_satellite_d {
                Some(SmallestD::All(_)) if phase.modulated.is_none() => None,
                given => given.as_ref().and_then(|given| given.of(&entry.name)),
            };
            if let Some(d) = least {
                terms.push(Arc::new(SmallestSatelliteSpacing::new(index, phase, d)?));
            }
        }
        if let Some(iterations) = own.background.as_ref().and_then(|own| own.held) {
            terms.push(Arc::new(HeldBackground::new(iterations)?));
        }
        if let Some(share) = own.data.least_measured {
            if !has_peaks {
                return Err("least_measured is for a pattern with peaks".into());
            }
            terms.push(Arc::new(LeastMeasured::new(share)?));
        }
        for (field, given) in [
            ("smallest_d", &own.data.smallest_d),
            ("smallest_magnetic_d", &own.data.smallest_magnetic_d),
            ("smallest_satellite_d", &own.data.smallest_satellite_d),
        ] {
            let Some(given) = given else { continue };
            if list.is_some() {
                return Err(
                    format!("{field} is for a pattern, not for a list of intensities").into(),
                );
            }
            if let SmallestD::ByPhase(given) = given
                && let Some(name) =
                    (given.keys()).find(|name| !phases.iter().any(|phase| phase.name == **name))
            {
                return Err(format!("{field}: no phase is named {name}").into());
            }
        }
        for name in own.anomalous.into_iter().flat_map(BTreeMap::keys) {
            if instrument.radiation != RadiationEntry::Xray {
                return Err(format!("{name}: anomalous is for X-rays").into());
            }
            if !phases.iter().any(|phase| phase.name == *name) {
                return Err(format!("anomalous: no phase is named {name}").into());
            }
        }
        for name in own.form_factors.into_iter().flat_map(BTreeMap::keys) {
            if instrument.radiation == RadiationEntry::Neutron {
                return Err(format!("{name}: form_factors is for X-rays and electrons").into());
            }
            if !phases.iter().any(|phase| phase.name == *name) {
                return Err(format!("form_factors: no phase is named {name}").into());
            }
        }
        for name in own.lengths.into_iter().flat_map(BTreeMap::keys) {
            if instrument.radiation != RadiationEntry::Neutron {
                return Err(format!("{name}: lengths is for neutrons").into());
            }
            if !phases.iter().any(|phase| phase.name == *name) {
                return Err(format!("lengths: no phase is named {name}").into());
            }
        }
        for name in own.data.reflection_factors.keys() {
            if !phases.iter().any(|phase| phase.name == *name) {
                return Err(format!("reflection_factors: no phase is named {name}").into());
            }
        }
        for name in own.shapes.into_iter().flat_map(BTreeMap::keys) {
            if !phases.iter().any(|phase| phase.name == *name) {
                return Err(format!("shapes: no phase is named {name}").into());
            }
        }
        for name in own.broadening.into_iter().flat_map(BTreeMap::keys) {
            if !phases.iter().any(|phase| phase.name == *name) {
                return Err(format!("broadening: no phase is named {name}").into());
            }
        }
        for name in own.intensities.into_iter().flat_map(BTreeMap::keys) {
            if !phases.iter().any(|phase| phase.name == *name) {
                return Err(format!("intensities: no phase is named {name}").into());
            }
        }
        let (data, lines, radiation) = if let Some((list, data, file)) = list {
            let lines = match file.wavelength {
                Some(wavelength) if !instrument.has_wavelength() => vec![Line::sharp(wavelength)],
                _ => instrument.lines()?,
            };
            let radiation = match (instrument.radiation, &instrument.polarization) {
                // The intensities of a crystal are corrected for it.
                (RadiationEntry::Xray, None)
                    if of_crystal(&list) || file.polarization.is_some() =>
                {
                    Radiation::XRay { polarization: 0.5 }
                }
                (RadiationEntry::Xray, Some(_)) if file.polarization.is_some() => {
                    return Err("both the instrument and the list have a polarization".into());
                }
                _ => instrument.radiation()?,
            };
            let (radiation, absorption) = ListFile::conditions(&file, radiation)?;
            if let Some(absorption) = absorption {
                let is_capillary =
                    |term: &Arc<dyn Term>| matches!(term.spec(), Some(TermSpec::Capillary { .. }));
                if terms.iter().any(is_capillary) {
                    return Err("both the capillary and the list have a mu_r".into());
                }
                terms.push(absorption.build(&phases)?);
            }
            terms.push(TermSpec::Intensities(list).build(&phases)?);
            (data, lines, radiation)
        } else if let Some(pairs) = pairs {
            let Loaded { pattern, .. } = own.data.read_over(Axis::Distance, directory)?;
            if instrument.has_wavelength() || instrument.polarization.is_some() {
                return Err("G(r) takes neither a wavelength nor a polarization".into());
            }
            terms.push(TermSpec::PairDistribution(pairs.read(&phases)?).build(&phases)?);
            let radiation = match instrument.radiation {
                RadiationEntry::Xray => Radiation::XRay { polarization: 1.0 },
                RadiationEntry::Neutron => Radiation::Neutron,
                RadiationEntry::Electron => Radiation::Electron,
            };
            (pattern, vec![Line::sharp(1.0)], radiation)
        } else {
            let axis = match (&instrument.time_of_flight, &instrument.energy_dispersive) {
                (Some(_), _) => Axis::Time,
                (None, Some(_)) => Axis::Energy,
                (None, None) => Axis::Angle,
            };
            let Loaded { pattern, azint, .. } = own.data.read_over(axis, directory)?;
            let lines = match azint.and_then(|azint| azint.wavelength) {
                Some(wavelength) if !instrument.has_wavelength() => vec![Line::sharp(wavelength)],
                _ => instrument.lines()?,
            };
            (pattern, lines, instrument.radiation()?)
        };
        let weighting = own.data.weighting;
        let ignored = weighting.is_some_and(|w| !w.takes_sigma());
        if ignored && data.sigma.is_some() {
            return Err("the data carry their own uncertainties".into());
        }
        let mut setup = Setup {
            data: Arc::new(data),
            sampling: own.data.sampling()?,
            weighting,
            lines,
            radiation,
            axial: instrument.axial,
            radius_mm: instrument.radius_mm,
            shape: instrument.shape.clone(),
            phases,
            background_terms: match has_peaks {
                true => own.background_terms,
                false => 0,
            },
            background_parts: Vec::new(),
            background_least: own.background.as_ref().and_then(|b| b.least),
            background_filter: own.background.and_then(|b| b.filter),
            max_iterations: self.model.max_iterations,
            terms,
        };
        if let Some(background) = own.background {
            setup.background_parts = background.parts(&setup, &own.data.excluded, directory)?;
        }
        Ok(setup)
    }

    /// Whether an entry places atoms of a rigid body that the file of the phase has.
    fn replaces(&self, body: &Body) -> bool {
        self.bodies.iter().any(|own| {
            own.phase.as_ref().is_none_or(|phase| *phase == body.phase)
                && (body.atoms.iter().flatten()).any(|label| own.atoms.contains(label))
        })
    }

    fn structures(&self, directory: &Path) -> Result<Vec<Structure>, EngineError> {
        self.phases.iter().map(|own| own.read(directory)).collect()
    }

    fn experiment(&self, directory: &Path, phases: Vec<Phase>) -> Result<Experiment, Error> {
        let bodies = self.bodies.iter().map(|own| {
            let body = own.read(&phases);
            body.map_err(|error| Error::from(format!("rigid body {}: {error}", own.name)))
        });
        let bodies = bodies.collect::<Result<Vec<_>, _>>()?;
        let background_terms = self.model.background_terms;
        if self.patterns.is_empty() {
            let (Some(data), Some(instrument)) = (&self.data, &self.instrument) else {
                return Err("needs [data] and [instrument], or one or more [[pattern]]".into());
            };
            self.used_somewhere(&[instrument], &phases)?;
            let own = Own {
                name: None,
                data,
                instrument,
                specimen: self.specimen.as_ref(),
                background_terms,
                background: self.background.as_ref(),
                anomalous: None,
                form_factors: None,
                lengths: None,
                shapes: None,
                broadening: None,
                intensities: None,
            };
            return Ok(Experiment {
                bodies,
                ..self.setup(&own, &phases, directory)?.into()
            });
        }
        if self.data.is_some()
            || self.instrument.is_some()
            || self.specimen.is_some()
            || self.background.is_some()
        {
            return Err(
                "with [[pattern]], data, instrument, specimen and background belong to each".into(),
            );
        }
        let instruments: Vec<&Instrument> = self.patterns.iter().map(|p| &p.instrument).collect();
        self.used_somewhere(&instruments, &phases)?;
        let members = self.patterns.iter().map(|pattern| {
            let own = Own {
                name: Some(&pattern.name),
                data: &pattern.data,
                instrument: &pattern.instrument,
                specimen: pattern.specimen.as_ref(),
                background_terms: pattern.background_terms.unwrap_or(background_terms),
                background: pattern.background.as_ref(),
                anomalous: Some(&pattern.anomalous),
                form_factors: Some(&pattern.form_factors),
                lengths: Some(&pattern.lengths),
                shapes: Some(&pattern.shapes),
                broadening: Some(&pattern.broadening),
                intensities: Some(&pattern.intensities),
            };
            let setup = self.setup(&own, &phases, directory);
            Ok(Member {
                name: pattern.name.clone(),
                weight: pattern.weight,
                setup: setup.map_err(|error| format!("{}: {error}", pattern.name))?,
            })
        });
        Ok(Experiment {
            patterns: members.collect::<Result<_, Error>>()?,
            restraints: Vec::new(),
            restraints_by_chi2: false,
            bodies,
        })
    }

    /// Whether X-rays take the satellites of `phase`: they are extracted, and no neutrons share
    /// the phase, whose magnetic structure they would be.
    fn has_waves_alone(&self, phase: &Phase) -> bool {
        let own = self.instrument.iter();
        let mut all = own.chain(self.patterns.iter().map(|p| &p.instrument));
        phase.lebail
            && (phase.magnetic.as_ref()).is_some_and(|magnetic| !magnetic.has_moments())
            && all.all(|instrument| instrument.radiation != RadiationEntry::Neutron)
    }

    /// Refuses values of a phase for a radiation that no pattern has.
    fn used_somewhere(&self, instruments: &[&Instrument], phases: &[Phase]) -> Result<(), Error> {
        let has = |radiation| instruments.iter().any(|i| i.radiation == radiation);
        for (phase, made) in self.phases.iter().zip(phases) {
            let (field, meant) = if phase.lengths.is_some() && !has(RadiationEntry::Neutron) {
                ("lengths", "neutrons")
            } else if phase.magnetic.is_some()
                && !has(RadiationEntry::Neutron)
                && !self.has_waves_alone(made)
            {
                ("magnetic", "neutrons")
            } else if phase.magnetic_form_factors.is_some() && !has(RadiationEntry::Neutron) {
                ("magnetic_form_factors", "neutrons")
            } else if phase.has_wave_moments() && !has(RadiationEntry::Neutron) {
                ("the moment of modulated", "neutrons")
            } else if phase.magnetic_widths && !has(RadiationEntry::Neutron) {
                ("magnetic_widths", "neutrons")
            } else if phase.anomalous.is_some() && !has(RadiationEntry::Xray) {
                ("anomalous", "X-rays")
            } else if phase.form_factors.is_some()
                && !has(RadiationEntry::Xray)
                && !has(RadiationEntry::Electron)
            {
                ("form_factors", "X-rays and electrons")
            } else {
                continue;
            };
            return Err(format!("{}: {field} is for {meant}", phase.name).into());
        }
        for phase in &self.phases {
            let Some(patterns) = &phase.patterns else {
                continue;
            };
            let is_none = |name: &&String| self.patterns.iter().all(|own| own.name != **name);
            let wrong = match patterns.iter().find(is_none) {
                Some(name) => format!("there is no [[pattern]] {name}"),
                None if patterns.is_empty() => "it names none".into(),
                None => continue,
            };
            return Err(format!("{}: patterns: {wrong}", phase.name).into());
        }
        for phase in &self.phases {
            let is_one = |line| {
                instruments
                    .iter()
                    .any(|i| (2..=i.lines.len()).contains(line))
            };
            if let Some(line) = phase.own_line_widths.iter().find(|line| !is_one(line)) {
                return Err(format!(
                    "{}: own_line_widths is for the second [[instrument.line]] and the following, \
                     there is no such line {line}",
                    phase.name
                )
                .into());
            }
        }
        Ok(())
    }

    fn every_data(&self) -> impl Iterator<Item = &Data> {
        self.data
            .iter()
            .chain(self.patterns.iter().map(|p| &p.data))
    }

    /// What a person has to know about the data and the stages of `project`, beside
    /// [`braggfit_project::Snapshot::notes`].
    #[must_use]
    pub fn notes(&self, directory: &Path, project: &Project) -> Vec<String> {
        let snapshot = project.snapshot();
        let patterns = &snapshot.experiment.patterns;
        let mut notes = Vec::new();
        for (member, data) in patterns.iter().zip(self.every_data()) {
            if data.absent || data.intensities.is_some() {
                continue;
            }
            let path = directory.join(&data.file);
            for note in
                braggfit_project::azint::notes(&path, data.frame, data.layout, &member.setup)
            {
                notes.push(match patterns.len() {
                    1 => note,
                    _ => format!("{}: {note}", member.name),
                });
            }
        }
        for structure in self.structures(directory).unwrap_or_default() {
            notes.extend(structure.notes);
            for body in structure.bodies.iter().filter(|body| self.replaces(body)) {
                notes.push(format!(
                    "the rigid body {} is left out: this input has another of its atoms",
                    body.name
                ));
            }
            for name in kept(structure.ties, &snapshot.params).1 {
                notes.push(format!("the tie of {name} is left out: this input has other parameters than the structure file"));
            }
        }
        let is_freed = |name: &str| {
            let mut free = self.stages.iter().flat_map(|stage| &stage.free);
            free.any(|pattern| matches(pattern, name))
        };
        notes.extend(LeftOut::of(&snapshot).notes_of_stages(&snapshot, is_freed));
        notes
    }

    pub fn project(&self, directory: &Path) -> Result<Project, Error> {
        let (mut phases, mut ties, mut restraints) = (Vec::new(), BTreeMap::new(), Vec::new());
        let mut bodies = Vec::new();
        for structure in self.structures(directory)? {
            bodies.extend((structure.bodies.into_iter()).filter(|body| !self.replaces(body)));
            phases.push(structure.phase);
            ties.extend(structure.ties);
            restraints.extend(structure.restraints);
        }
        let of_files = bodies
            .iter()
            .map(|own: &Body| format!("{}/{}/", own.phase, own.name));
        let of_files: Vec<String> = of_files.collect();
        let mut experiment = self.experiment(directory, phases)?;
        experiment.bodies.extend(bodies);
        let excluded = (experiment.patterns.iter().zip(self.every_data()))
            .map(|(member, data)| (member.name.clone(), data.excluded.clone()));
        let excluded = excluded.collect();
        let project = match &self.data {
            Some(data) if data.absent => Project::without_data(experiment)?,
            _ => Project::excluding(experiment, excluded)?,
        };
        self.take_calibrations(&project)?;
        let snapshot = project.snapshot();
        let placed = braggfit_engine::placed(&*snapshot.experiment, &snapshot.params)?;
        let mut left_out = LeftOut::of(&snapshot);
        let gone = left_out.names().clone();
        // Entries that give a pattern its own value of a shared parameter.
        let mut separate = Vec::new();
        for pattern in self.parameters.keys() {
            let mut names = snapshot.params.keys().chain(&gone);
            if !names.any(|name| matches(pattern, name)) {
                if braggfit_engine::shared(&*snapshot.experiment, pattern)?.is_none() {
                    return Err(missing(&snapshot.experiment, pattern));
                }
                separate.push(pattern);
            }
        }
        let (ties, _) = kept(ties, &snapshot.params);
        let mut commands = Vec::new();
        for name in snapshot.params.keys().chain(&gone).chain(separate) {
            // A pattern of names is not meant for what the file of the phase ties either.
            if let (Some(tie), false) = (ties.get(name), self.parameters.contains_key(name)) {
                commands.push(Command::SetState {
                    name: name.clone(),
                    state: State::Tied(tie.clone()),
                });
                continue;
            }
            let Some(entry) = self.entry(name)? else {
                continue;
            };
            // A pattern of names is not meant for what a rigid body gives, nor for what is rigid in
            // one that the file of the phase has.
            let is_inside = |body: &String| {
                (name.strip_prefix(body.as_str())).is_some_and(|rest| rest.contains('/'))
            };
            if (placed.contains_key(name) || of_files.iter().any(is_inside))
                && !self.parameters.contains_key(name)
            {
                continue;
            }
            if let Some(value) = entry.value {
                commands.push(Command::Set {
                    name: name.clone(),
                    value,
                });
            }
            let state = if let Some(formula) = &entry.tie {
                if entry.refine {
                    return Err(format!("{name}: a tied parameter has no refine").into());
                }
                let formula = Formula::parse(formula)?
                    .linear(entry.factor.unwrap_or(1.0), entry.offset.unwrap_or(0.0))?;
                State::Tied(match (entry.min, entry.max) {
                    (None, None) => formula,
                    (min, max) => formula.within([min, max])?,
                })
            } else if entry.refine {
                State::Free {
                    min: entry.min,
                    max: entry.max,
                }
            } else {
                State::Fixed
            };
            commands.push(Command::SetState {
                name: name.clone(),
                state,
            });
        }
        let commands = left_out.commands(&snapshot, commands)?;
        project.change(Caller::default(), commands)?;
        self.estimate_scales(&project)?;
        for own in &self.restraints {
            restraints.push(own.read(&self.phases, &project)?);
        }
        left_out.restraints(&mut restraints);
        if !restraints.is_empty() {
            project.execute(Command::SetRestraints(restraints))?;
        }
        if self.model.restraints_by_chi2 {
            project.execute(Command::SetRestraintsByChi2(true))?;
        }
        project.begin(left_out.notes());
        Ok(project)
    }

    /// Those that no entry gives, at the peak widths that the entries give.
    fn estimate_scales(&self, project: &Project) -> Result<(), Error> {
        let snapshot = project.snapshot();
        let mut given = BTreeSet::new();
        for name in snapshot.params.keys() {
            if self.entry(name)?.is_some_and(|entry| entry.value.is_some()) {
                given.insert(name.clone());
            }
        }
        let is_width = |name: &String| group(&snapshot.experiment, name) == Group::Widths;
        if snapshot.experiment.patterns.is_empty() || !given.iter().any(is_width) {
            return Ok(());
        }
        let scaled =
            braggfit_engine::estimated_scales(&*snapshot.experiment, &snapshot.params, |n| {
                given.contains(n)
            })?;
        let changed = scaled
            .into_iter()
            .filter(|(name, param)| snapshot.params[name] != *param);
        let commands = changed.map(|(name, param)| Command::Set {
            name,
            value: param.value,
        });
        project.change(Caller::default(), commands.collect())?;
        Ok(())
    }

    fn take_calibrations(&self, project: &Project) -> Result<(), Error> {
        let snapshot = project.snapshot();
        let members = &snapshot.experiment.patterns;
        let instruments =
            (self.instrument.iter()).chain(self.patterns.iter().map(|p| &p.instrument));
        for (instrument, member) in instruments.zip(members) {
            if !(instrument.resolution.as_ref()).is_some_and(|resolution| resolution.calibration) {
                continue;
            }
            let bank = Bank::of(&member.setup)?;
            if bank
                .as_ref()
                .is_none_or(|bank| bank.calibration().is_empty())
            {
                return Err("resolution: the file has no calibration of a bank".into());
            }
            let unknown = bank.and_then(|bank| bank.unknown_calibration());
            if let Some(name) = unknown {
                return Err(format!(
                    "resolution: the file has a {name}, which the pulse of the bank has not"
                )
                .into());
            }
            if calibration::offered(&snapshot, &member.name).is_some() {
                project.execute(Command::TakeCalibration {
                    pattern: member.name.clone(),
                    refined: false,
                })?;
            }
        }
        Ok(())
    }

    /// The entry of a parameter: under its own name, else under the matching pattern with the
    /// most text besides `*`.
    fn entry(&self, name: &str) -> Result<Option<&Entry>, Error> {
        if let Some(entry) = self.parameters.get(name) {
            return Ok(Some(entry));
        }
        let length = |pattern: &str| pattern.chars().filter(|c| *c != '*').count();
        let mut found: Vec<_> = (self.parameters.iter())
            .filter(|(pattern, _)| matches(pattern, name))
            .collect();
        found.sort_by_key(|(pattern, _)| std::cmp::Reverse(length(pattern)));
        if let [(a, _), (b, _), ..] = found[..]
            && length(a) == length(b)
        {
            return Err(format!("{a} and {b} both match {name}: give it its own entry").into());
        }
        Ok(found.first().map(|(_, entry)| *entry))
    }

    /// Tries every stage on a copy of `project`, so that none is refused after others were fitted.
    pub fn check_stages(&self, project: &Project) -> Result<(), Error> {
        let scratch = Project::without_data((*project.snapshot().experiment).clone())?;
        scratch.take_over(Caller::default(), project, true)?;
        for (stage, number) in self.stages.iter().zip(1..) {
            let tried = self.free_stage(&scratch, stage);
            tried.map_err(|error| format!("stage {number}: {error}"))?;
        }
        Ok(())
    }

    /// All that the stage frees is one step to undo.
    pub fn free_stage(&self, project: &Project, stage: &Stage) -> Result<(), Error> {
        let snapshot = project.snapshot();
        let placed = braggfit_engine::placed(&*snapshot.experiment, &snapshot.params)?;
        let left_out = LeftOut::of(&snapshot);
        let mut commands = Vec::new();
        // Shared parameters that a pattern of the stage gets its own one of.
        let mut separate: Vec<&String> = Vec::new();
        for pattern in &stage.free {
            let mut names: Vec<&String> = (snapshot.params.keys())
                .chain(separate.iter().copied())
                .filter(|name| matches(pattern, name))
                .filter(|name| *name == pattern || !placed.contains_key(*name))
                .collect();
            if names.is_empty()
                && braggfit_engine::shared(&*snapshot.experiment, pattern)?.is_some()
            {
                names.push(pattern);
                separate.push(pattern);
            }
            if names.is_empty() && !left_out.names().iter().any(|own| matches(pattern, own)) {
                return Err(missing(&snapshot.experiment, pattern));
            }
            for name in names {
                let entry = self.entry(name)?;
                if entry.is_some_and(|e| e.tie.is_some()) {
                    continue;
                }
                commands.push(Command::SetState {
                    name: name.clone(),
                    state: State::Free {
                        min: entry.and_then(|e| e.min),
                        max: entry.and_then(|e| e.max),
                    },
                });
            }
        }
        project.change(Caller::default(), commands)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use braggfit_engine::{HklRule, MagneticCurve, StrainLaw, TermSpec};

    use super::*;

    fn project(parameters: &str) -> Result<Project, Error> {
        project_with(parameters, |text| text)
    }

    fn project_with(parameters: &str, change: impl Fn(String) -> String) -> Result<Project, Error> {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = change(std::fs::read_to_string(directory.join("tiny.toml"))?);
        let input: Input = toml::from_str(&format!("{text}\n{parameters}"))?;
        let project = input.project(&directory)?;
        for stage in &input.stages {
            input.free_stage(&project, stage)?;
        }
        Ok(project)
    }

    #[test]
    fn the_entries_of_an_input_are_its_start() {
        let project = project(
            "[parameters]\n\"pattern/zero\" = 0.02\n\"g/scale\" = { value = 3.0, refine = true }",
        );
        let project = project.unwrap();
        assert!(project.execute(Command::Undo).is_err());
        assert_eq!(project.snapshot().params["pattern/zero"].value, 0.02);
    }

    #[test]
    fn a_bare_number_is_the_value_of_a_parameter() {
        let of = |text: &str| project(&format!("[parameters]\n\"pattern/zero\" = {text}"));
        for (short, long) in [("0.02", "{ value = 0.02 }"), ("1", "{ value = 1.0 }")] {
            let [short, long] = [short, long].map(|text| of(text).unwrap().snapshot());
            assert_eq!(short.params, long.params);
            assert_ne!(short.params["pattern/zero"].value, 0.0);
        }
        for (wrong, told) in [
            (
                "\"0.02\"",
                "expected a number or a table such as { value = 0.5",
            ),
            (
                "[0.02]",
                "expected a number or a table such as { value = 0.5",
            ),
            ("{ valeu = 0.02 }", "unknown field `valeu`"),
        ] {
            let error = of(wrong).err().unwrap().to_string();
            assert!(error.contains(told), "{error}");
        }
    }

    #[test]
    fn excluded_regions_leave_their_points_out() {
        let of = |regions: &str| {
            let entry = format!("file = \"tiny.xye\"\nexcluded = {regions}");
            project_with("", |text| text.replace("file = \"tiny.xye\"", &entry))
        };
        let whole = project("").unwrap().snapshot();
        let all = whole.measured("pattern").unwrap();
        let x = &all.two_theta;
        let project = of(&format!("[[{}, {}]]", x[3], x[5])).unwrap().snapshot();
        assert_eq!(project.measured("pattern"), Some(all));
        let used = &project.experiment.patterns[0].setup.data.two_theta;
        assert_eq!(**used, [&x[..3], &x[6..]].concat());
        assert!(of("[[21.0, 20.0]]").is_err());
        assert!(of("[[0.0, 180.0]]").is_err());
    }

    #[test]
    fn data_with_uncertainties_take_the_likelihood_alone_for_weighting() {
        let of = |file: &str, weighting: &str| {
            let entry = format!("file = \"{file}\"\nweighting = \"{weighting}\"");
            let project = project_with("", |text| text.replace("file = \"tiny.xye\"", &entry))?;
            Ok::<_, Error>(project.snapshot().experiment.patterns[0].setup.weighting)
        };
        assert_eq!(
            of("tiny.xye", "likelihood").unwrap(),
            Some(Weighting::Likelihood)
        );
        for name in ["sqrt", "unit"] {
            let error = of("tiny.xye", name).unwrap_err().to_string();
            assert_eq!(error, "the data carry their own uncertainties");
        }
        let error = of("tiny.xye", "none").unwrap_err().to_string();
        assert!(
            error.contains("expected one of `sqrt`, `unit`, `likelihood`, `shelx`"),
            "{error}"
        );
    }

    #[test]
    fn an_exact_name_goes_before_a_pattern_and_a_long_pattern_before_a_short_one() {
        let project = project(
            r#"
            [[stage]]
            free = ["g/*/uiso", "g/*/x"]
            [parameters]
            "g/*" = { refine = true }
            "g/*/uiso" = { value = 0.02, min = 0.0, max = 0.05 }
            "g/S1/uiso" = { tie = "2 * {g/Pb1/uiso}", offset = 0.001, max = 0.08 }
            "g/Pb1/occ" = { value = 0.9 }
            "#,
        )
        .unwrap();
        let params = &project.snapshot().params;
        let free = |min, max| State::Free { min, max };
        assert_eq!(params["g/Pb1/x"].state, free(None, None));
        assert_eq!(params["g/Pb1/occ"].state, State::Fixed);
        assert_eq!(params["g/Pb1/occ"].value, 0.9);
        assert_eq!(params["g/Pb1/uiso"].value, 0.02);
        assert_eq!(params["g/Pb1/uiso"].state, free(Some(0.0), Some(0.05)));
        assert_eq!(
            params["g/S1/uiso"].state,
            State::Tied(Formula::parse("2 * {g/Pb1/uiso} + 0.001 to 0.08").unwrap())
        );
        assert_eq!(params["pattern/zero"].state, State::Fixed);
    }

    #[test]
    fn bad_entries_are_named() {
        for (entries, message) in [
            (r#""g/q*" = {}"#, "no parameter matches g/q*"),
            (r#""g/q" = {}"#, "unknown parameter g/q"),
            (r#""g/beta" = {}"#, "g/beta is fixed at 90 by symmetry"),
            (
                "\"g/*/x\" = {}\n\"g/S1/*\" = {}\n\"g/Pb*\" = {}",
                "g/*/x and g/Pb* both match g/Pb1/x",
            ),
            (
                r#""g/a" = { tie = "g/b", refine = true }"#,
                "g/a: a tied parameter has no refine",
            ),
            (r#""g/a" = { tie = "2 * {g/b" }"#, "cannot read"),
            (r#""g/*/x" = { tie = "g/Pb1/x" }"#, "ties form a cycle"),
        ] {
            let Err(error) = project(&format!("[parameters]\n{entries}")) else {
                panic!("{entries} is accepted");
            };
            assert!(error.to_string().starts_with(message), "{error}");
        }
    }

    #[test]
    fn anomalous_scattering_from_the_table_and_by_atom() {
        let anomalous = |entry: &str| {
            let project = project(&format!("anomalous = {entry}"))?;
            Ok::<_, Error>(
                project.snapshot().experiment.patterns[0].setup.phases[0]
                    .anomalous
                    .clone(),
            )
        };
        let table = anomalous("\"table\"").unwrap();
        assert!(table.table && table.sites.is_empty());
        assert_eq!(anomalous("\"none\"").unwrap(), Anomalous::default());
        let mixed = anomalous("{ Pb1 = [-4.0, 8.5] }").unwrap();
        assert!(mixed.table);
        assert_eq!(mixed.sites["Pb1"], [[-4.0, 8.5]]);
        for (entry, message) in [
            ("{ Pb7 = [-4.0, 8.5] }", "f′ and f″ are given for g/Pb7"),
            ("{ Pb1 = [[1.0, 2.0], [1.0, 2.0]] }", "g/Pb1 has 2 pairs"),
            ("{ Pb1 = [1.0, -2.0] }", "g/Pb1 needs a finite"),
        ] {
            let error = anomalous(entry).unwrap_err().to_string();
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn a_phase_takes_the_space_group_of_its_operations() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let input = format!("{text}\nsymmetry = [\"-x, y+1/2, -z+1/2\"]");
        let input: Input = toml::from_str(&input).unwrap();
        let project = input.project(&directory).unwrap();
        assert!(project.snapshot().params.contains_key("g/beta"));
    }

    #[test]
    fn a_body_is_made_of_the_atoms_of_the_phase() {
        let project = |more: &str| {
            project(&format!(
                "[[body]]\nname = \"m\"\natoms = [\"S1\", \"O1\", \"Pb1\"]\n{more}"
            ))
        };
        let plain = super::tests::project("").unwrap().snapshot();
        let axes = r#"centre = "S1"
            along = "O1"
            beside = "Pb1"
            "#;
        for form in ["cartesian", "spherical", "z_matrix"] {
            let own = project(&format!("{axes} form = \"{form}\"")).unwrap();
            let own = own.snapshot();
            assert_eq!(own.experiment.bodies.len(), 1);
            for (name, param) in &plain.params {
                let value = own.params[name].value;
                assert!((value - param.value).abs() < 1e-9, "{form} {name}");
            }
            if form == "z_matrix" {
                assert!(own.params.contains_key("g/m/Pb1/angle"));
            }
        }
        let given = r#"centre = [0.1, 0.2, 0.3]
            angles = [90.0, 0.0, 0.0]
            z_matrix = [{}, {distance = 1.5}, {distance = 2.0, angle = 90, to = [0]}]
            tls = { t = [0.01, 0.01, 0.01, 0, 0, 0] }

            [parameters]
            "g/m/z" = { value = 0.4 }
            "g/*/x" = { refine = true }
            "#;
        let own = project(given).unwrap().snapshot();
        let value = |name: &str| own.params[name].value;
        assert!((value("g/S1/z") - 0.4).abs() < 1e-12);
        assert!((value("g/O1/uiso") - 0.01).abs() < 1e-12);
        // z of the body along a of the crystal.
        let distance = 1.5 / value("g/a");
        assert!((value("g/O1/x") - 0.1 - distance).abs() < 1e-9);
        assert_eq!(own.params["g/S1/x"].state, State::Fixed);
        assert_ne!(own.params["g/m/x"].state, State::Fixed);

        for (more, message) in [
            ("centre = \"S1\"", "rigid body m: it needs either along"),
            ("centre = \"Q\"", "rigid body m: g has no atom Q"),
            (
                "centre = [0, 0, 0]\nz_matrix = [{angle = 1}]",
                "rigid body m: a line of a Z-matrix is",
            ),
            (
                "centre = \"S1\"\nalong = \"Pb1\"\nbeside = \"O1\"\nform = \"z_matrix\"",
                "rigid body m: for a Z-matrix the first",
            ),
        ] {
            let error = project(more).err().unwrap().to_string();
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn a_restraint_finds_the_nearest_atom() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let project = |more: &str| -> Result<Project, Error> {
            let own = format!("{text}\n[[restraint]]\ntarget = 1.5\nsigma = 0.01\n{more}");
            toml::from_str::<Input>(&own)?.project(&directory)
        };
        let given = project(r#"distance = ["S1", "O1"]"#).unwrap();
        let snapshot = given.snapshot();
        let own = &snapshot.experiment.restraints[0];
        let nearest = own.quantity.measure(
            &snapshot.experiment.patterns[0].setup.phases,
            &snapshot.params,
        );
        let request = Command::Geometry {
            revision: None,
            reach: 5.0,
        };
        let Reply::Geometry { found, .. } = given.execute(request).unwrap() else {
            panic!("the reply to this request")
        };
        let lengths = found.iter().filter_map(|own| match &own.quantity {
            Quantity::Distance { atoms: [a, b], .. } if a.label == "S1" && b.label == "O1" => {
                Some(own.value)
            }
            _ => None,
        });
        assert_eq!(
            nearest.unwrap().value,
            lengths.fold(f64::INFINITY, f64::min)
        );

        let held = Restraint {
            quantity: Quantity::Moment {
                phase: "g".into(),
                atom: "Fe1".into(),
            },
            target: 4.0,
            sigma: 0.1,
        };
        #[derive(Deserialize)]
        struct Written {
            restraint: Vec<RestraintEntry>,
        }
        let written: Written = toml::from_str(&restraint(&held)).unwrap();
        assert_eq!(written.restraint[0].read(&[], &given).unwrap(), held);
        let held = Restraint {
            quantity: Quantity::RealPart {
                phase: "g".into(),
                atom: "Fe1".into(),
                wave: 2,
            },
            ..held
        };
        let written: Written = toml::from_str(&restraint(&held)).unwrap();
        assert_eq!(written.restraint[0].read(&[], &given).unwrap(), held);
        for wrong in [
            "moment = \"Fe1\"\nwave = 1",
            "moment = \"Fe1\"\nreal_part = \"Fe1\"",
        ] {
            assert!(project(wrong).is_err(), "{wrong}");
        }
        let refused = project("moment = \"Fe1\"").err().unwrap().to_string();
        assert!(refused.contains("no magnetic structure"), "{refused}");

        let angle = project(r#"angle = ["O1", "S1", "O1"]"#).unwrap();
        let Quantity::Angle {
            atoms: [a, _, b], ..
        } = &angle.snapshot().experiment.restraints[0].quantity
        else {
            panic!("an angle")
        };
        assert_ne!(a, b);
        let given = project(r#"torsion = ["O1", "S1", "O1", "Pb1 x,y,z+1"]"#).unwrap();
        let held = given.snapshot().experiment.restraints[0].clone();
        let Quantity::Torsion { atoms, .. } = &held.quantity else {
            panic!("a torsion")
        };
        assert_ne!(atoms[0], atoms[2]);
        let written: Written = toml::from_str(&restraint(&held)).unwrap();
        assert_eq!(written.restraint[0].read(&[], &given).unwrap(), held);
        let refused = project(r#"torsion = ["Pb1", "S1", "O1", "S1"]"#).err();
        assert!(refused.unwrap().to_string().contains("operation"));

        let alike = project(r#"difference = [["S1", "O1"], ["S1", "O1"]]"#).unwrap();
        let Quantity::Difference {
            atoms: [[_, a], [_, b]],
            ..
        } = &alike.snapshot().experiment.restraints[0].quantity
        else {
            panic!("a difference")
        };
        assert_ne!(a, b);
        project(r#"difference = [["S1", "O1"], ["Pb1", "O1"]]"#).unwrap();
        project(r#"sum = [[1.0, "g/O1/x"], [-1.0, "g/S1/x"]]"#).unwrap();
        for (more, message) in [
            ("", "a restraint is of one of"),
            (r#"distance = ["S1", "Q"]"#, "g: no Q within 5 Å of S1"),
            (
                r#"distance = ["S1 -x,-y,-z", "O1"]"#,
                "O1: with an operation",
            ),
            (r#"sum = [[1.0, "g/Q/x"]]"#, "unknown parameter g/Q/x"),
        ] {
            let error = project(more).err().unwrap().to_string();
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn a_phase_takes_the_intensities_of_a_file() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let given = "intensities = { path = \"tiny.int\", amount = \"area\" }";
        let input: Input = toml::from_str(&format!("{text}\n{given}")).unwrap();
        let project = input.project(&directory).unwrap();
        let names = project.snapshot().params.clone().into_keys();
        let own: Vec<_> = names.filter(|name| name.starts_with("g/")).collect();
        assert_eq!(own, ["g/a", "g/b", "g/c", "g/scale"]);
    }

    #[test]
    fn a_pattern_takes_intensities_of_its_own_for_a_phase() {
        let given = |phase: &str| {
            let list = format!("intensities.{phase} = {{ path = 'tiny.int', amount = 'area' }}");
            let text = TWO.replace(
                "background_terms = 4",
                &format!("background_terms = 4\n{list}"),
            );
            let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
            toml::from_str::<Input>(&text).unwrap().project(&directory)
        };
        let snapshot = given("g").unwrap().snapshot();
        let listed = |name: &str| {
            let mut all = snapshot.experiment.patterns.iter();
            let own = all.find(|own| own.name == name).unwrap();
            own.setup.phases[0].intensities.is_some()
        };
        assert!(listed("n") && !listed("x"));
        let error = given("q").err().unwrap().to_string();
        assert!(
            error.contains("intensities: no phase is named q"),
            "{error}"
        );
    }

    #[test]
    fn neutrons_take_lengths_and_no_polarization() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let polarization = text
            .lines()
            .find(|l| l.starts_with("polarization"))
            .unwrap();
        let project = |instrument: &str, phase: &str| -> Result<Project, Error> {
            let text = text.replace(polarization, instrument);
            toml::from_str::<Input>(&format!("{text}\n{phase}"))?.project(&directory)
        };
        let neutron = "radiation = \"neutron\"";
        let given = project(neutron, "lengths = { Pb1 = 9.5, O1 = [5.8, -0.1] }").unwrap();
        let setup = &given.snapshot().experiment.patterns[0].setup;
        assert_eq!(setup.radiation, Radiation::Neutron);
        assert_eq!(setup.phases[0].lengths["Pb1"], 9.5.into());
        assert_eq!(setup.phases[0].lengths["O1"], [5.8, -0.1].into());
        let factors = "form_factors = { S1 = { table = [[0, 16], [2, 1]] }, \
                       Pb1 = { gaussians = { terms = [[70, 3]], constant = 1 } } }";
        let given = project(polarization, factors).unwrap();
        let own = &given.snapshot().experiment.patterns[0].setup.phases[0].form_factors;
        assert_eq!(own["S1"], FormFactor::Table(vec![[0.0, 16.0], [2.0, 1.0]]));
        assert_eq!(own.len(), 2);
        let electron = "radiation = \"electron\"";
        let given = project(electron, factors).unwrap().snapshot();
        let setup = &given.experiment.patterns[0].setup;
        assert_eq!(setup.radiation, Radiation::Electron);
        assert_eq!(setup.phases[0].form_factors.len(), 2);
        for instrument in [neutron, polarization, electron] {
            let given = project(instrument, "shells = { O1 = { radius = 0.4, order = 1 } }");
            let snapshot = given.unwrap().snapshot();
            assert_eq!(snapshot.params["g/O1/radius"].value, 0.4);
            assert_eq!(
                serde_json::json!(snapshot.experiment.patterns[0].setup.phases[0].shells["O1"])["order"],
                1
            );
        }
        let stack = "symmetry = [\"x,y,z\"]\nfaults = { layers = [{ name = \"A\", atoms = [\"Pb1\", \"S1\", \"O1\"] }], \
                     transitions = [{ from = \"A\", to = \"A\", shift = [0, 0, 1] }, \
                     { from = \"A\", to = \"A\", probability = 0.1, shift = [0, 0.5, 1], \
                     spread = [0.02, 0.01, 0.01, 0, 0, 0.005] }], \
                     count = { mean = 40 } }";
        let given = project(neutron, stack).unwrap().snapshot();
        assert_eq!(given.params["g/stacking_2_probability"].value, 0.1);
        assert_eq!(given.params["g/layers"].value, 40.0);
        assert_eq!(given.params["g/stacking_1_spread_normal"].value, 0.0);
        assert_eq!(given.params["g/stacking_2_spread_12"].value, 0.005);
        let three = stack.replace("0.01, 0.01, 0, 0, 0.005", "0.01, 0.01");
        let error = project(neutron, &three).err().unwrap().to_string();
        assert!(error.contains("a spread has two numbers"), "{error}");
        for (instrument, phase, message) in [
            ("", "", "an X-ray instrument needs a polarization"),
            (
                polarization,
                "lengths = { Pb1 = 9.5 }",
                "g: lengths is for neutrons",
            ),
            (
                neutron,
                "anomalous = \"table\"",
                "g: anomalous is for X-rays",
            ),
            (neutron, factors, "g: form_factors is for X-rays"),
            (
                electron,
                "anomalous = \"table\"",
                "g: anomalous is for X-rays",
            ),
            (
                electron,
                "lengths = { Pb1 = 9.5 }",
                "g: lengths is for neutrons",
            ),
            (
                &format!("{electron}\n{polarization}"),
                "",
                "polarization is for X-rays",
            ),
            (
                &format!("{neutron}\n{polarization}"),
                "",
                "polarization is for X-rays",
            ),
        ] {
            let error = project(instrument, phase).unwrap_err().to_string();
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn an_instrument_is_a_bank_of_times() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let project = |sampling: &str, instrument: &str| -> Result<Project, Error> {
            let text = text
                .replace("sampling = \"point\"", &format!("sampling = {sampling}"))
                .replace("wavelength = 1.2\npolarization = 0.5", instrument);
            toml::from_str::<Input>(&text)?.project(&directory)
        };
        let bank = "radiation = \"neutron\"\n[instrument.time_of_flight]\ntwo_theta = 90\n\
                    dif_c = 20\npulse = ";
        let bins = "{ relative_bin_width = 7e-4 }";
        let terms = |rest: &str| -> Result<Vec<TermSpec>, Error> {
            let project = project(bins, &format!("{bank}{rest}"))?;
            let setup = &project.snapshot().experiment.patterns[0].setup;
            Ok(setup
                .terms
                .iter()
                .map(|term| term.spec().unwrap())
                .collect())
        };
        let expected = |pulse, spectrum, absorption| {
            vec![TermSpec::TimeOfFlight(TimeOfFlight {
                relative_bins: Some(7.0e-4),
                spectrum,
                absorption,
                ..TimeOfFlight::new(90.0, 20.0, pulse)
            })]
        };
        assert_eq!(
            terms("\"ikeda_carpenter\"").unwrap(),
            expected(PulseShape::IkedaCarpenter, None, None)
        );
        assert_eq!(
            terms("\"symmetric\"").unwrap(),
            expected(PulseShape::Symmetric, None, None)
        );
        let TermSpec::TimeOfFlight(curved) =
            &terms("\"symmetric\"\ncurve = { range = [5, 90], terms = 3 }").unwrap()[0]
        else {
            panic!("no bank");
        };
        let curve = SpectrumCurve {
            range: [5.0, 90.0],
            terms: 3,
        };
        assert_eq!(curved.curve, Some(curve));
        let measured = Pattern::read(&directory.join("tiny.xye")).unwrap();
        let points = measured.two_theta.iter().zip(&measured.intensity);
        let table = IncidentSpectrum::Table(points.map(|(t, y)| [*t, *y]).collect());
        assert_eq!(
            terms(
                "\"back_to_back\"\nspectrum = { file = \"tiny.xye\" }\n\
                 absorption = { cylinder = { per_angstrom = 0.16 } }"
            )
            .unwrap(),
            expected(
                PulseShape::BackToBack,
                Some(table),
                Some(BeamAbsorption::Cylinder {
                    mu_r: 0.0,
                    per_angstrom: 0.16,
                    smallest: None,
                })
            )
        );
        let with_single = text.replace("[[phase]]", "[[phase]]\nsingle = [[1, 1, 1]]");
        let instrument = format!("{bank}\"back_to_back\"");
        let with_single = with_single.replace("wavelength = 1.2\npolarization = 0.5", &instrument);
        let with_single = with_single.replace("[[phase]]", "[[phase]]\nown_widths = true");
        let made = toml::from_str::<Input>(&with_single).unwrap();
        let made = made.project(&directory).unwrap().snapshot();
        let of_phase = |name: &str| made.params.keys().any(|own| own.ends_with(name));
        assert!(of_phase("/sigma_times_d") && !of_phase("/U"));
        assert!(made.experiment.patterns[0].setup.phases[0].own_widths);
        let made = made.experiment.patterns[0].setup.terms.clone();
        let single = TermSpec::Single {
            phase: 0,
            reflections: vec![[1, 1, 1]],
            of_axis: true,
            pulse: true,
            sides: 0,
        };
        assert!(
            made.iter()
                .any(|term| term.spec().as_ref() == Some(&single))
        );
        for (shape, sides) in [("thompson_cox_hastings", 0), ("split_pseudo_voigt", 2)] {
            let own = format!("shape = {{ name = \"{shape}\" }}\nown_widths = true");
            let own = with_single.replace("own_widths = true", &own);
            let own = own.replace("pulse = \"back_to_back\"", "pulse = \"symmetric\"");
            let own = toml::from_str::<Input>(&own).unwrap();
            let own = own.project(&directory).unwrap().snapshot();
            let terms = &own.experiment.patterns[0].setup.terms;
            let mut specs = terms.iter().filter_map(|term| term.spec());
            let is_it = |spec| matches!(spec, TermSpec::Single { pulse: false, sides: own, .. } if own == sides);
            assert!(specs.any(is_it), "{shape}");
        }
        let mut coefficients = [0.0; 12];
        coefficients[0] = 2.0;
        assert_eq!(
            terms(
                "\"crossover\"\nspectrum = { range = [1, 1000], coefficients = \
                 [2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] }\n\
                 absorption = { exponential = { coefficient = 0.1 } }"
            )
            .unwrap(),
            expected(
                PulseShape::Crossover,
                Some(IncidentSpectrum::Coefficients {
                    range: [1.0, 1000.0],
                    coefficients
                }),
                Some(BeamAbsorption::Exponential { coefficient: 0.1 })
            )
        );
        for (sampling, instrument, message) in [
            (
                bins,
                "wavelength = 1.2\npolarization = 0.5".to_owned(),
                "a relative_bin_width needs time_of_flight",
            ),
            (
                "\"point\"",
                format!("wavelength = 1.2\n{bank}\"back_to_back\""),
                "time_of_flight takes the place of a wavelength",
            ),
        ] {
            let error = project(sampling, &instrument).unwrap_err().to_string();
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn reads_g_of_r() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let project = |instrument: &str, pairs: &str| -> Result<Project, Error> {
            let own = format!("[data.pair_distribution]\n{pairs}\n{instrument}[instrument]");
            let text = text.replacen("[instrument]", &own, 1);
            let text = text.replacen("sampling = \"point\"\n", "", 1);
            let text = text.replace("wavelength = 1.2\npolarization = 0.5", "");
            toml::from_str::<Input>(&text)?.project(&directory)
        };
        let phase = |line: &&str| line.starts_with("name = ");
        let name = text.lines().find(phase).unwrap()[7..].trim_matches('"');
        let made = "qmax = 25\nwithin = 3\ndiameters = { NAME = 50 }".replace("NAME", name);
        let made = project("", &made).unwrap();
        let setup = &made.snapshot().experiment.patterns[0].setup;
        let mut wanted = PairDistribution {
            qmax: Some(25.0),
            within: 3.0,
            molecules: Vec::new(),
            exponential: false,
            spheres: vec![Sphere {
                phase: 0,
                diameter: 50.0,
                degree: None,
            }],
            sheets: Vec::new(),
        };
        assert_eq!(PairDistribution::of(setup), Some(wanted.clone()));
        assert_eq!(setup.background_terms, 0);
        let made = "qmax = 25\nwithin = 3\ndiameters = { NAME = { mean = 50, degree = 4 } }";
        let made = project("", &made.replace("NAME", name)).unwrap();
        wanted.spheres[0].degree = Some(4);
        let setup = &made.snapshot().experiment.patterns[0].setup;
        assert_eq!(PairDistribution::of(setup), Some(wanted));
        let made = project("", &format!("thicknesses = {{ {name} = 20 }}")).unwrap();
        let setup = &made.snapshot().experiment.patterns[0].setup;
        let sheet = Sheet {
            phase: 0,
            thickness: 20.0,
        };
        assert_eq!(PairDistribution::of(setup).unwrap().sheets, [sheet]);
        let listed = ["S1", "S1 -x,-y,1+z"].map(String::from).to_vec();
        for (own, atoms) in [
            ("\"all\"", Vec::new()),
            ("[[\"S1\", \"S1 -x,-y,1+z\"]]", listed),
        ] {
            let own = format!("exponential = true\nmolecules = {{ {name} = {own} }}");
            let made = project("", &own).unwrap();
            let setup = &made.snapshot().experiment.patterns[0].setup;
            let found = PairDistribution::of(setup).unwrap();
            assert!(found.exponential);
            assert_eq!(found.molecules, [Molecule { phase: 0, atoms }]);
        }
        let error = project("", "molecules = { other = \"all\" }").unwrap_err();
        assert!(error.to_string().contains("other"), "{error}");
        let error = project("", "diameters = { other = 50 }").unwrap_err();
        assert!(error.to_string().contains("other"), "{error}");
    }

    #[test]
    fn reads_a_detector_of_energies() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let project = |instrument: &str| -> Result<Project, Error> {
            let text = text.replace("wavelength = 1.2\npolarization = 0.5", instrument);
            toml::from_str::<Input>(&text)?.project(&directory)
        };
        let detector = "[instrument.energy_dispersive]\ntwo_theta = 40\n";
        let absorption = "absorption = { shape = \"cylinder\", size_mm = 0.1, coefficients = \
                          [[1, 9.0], [50, 1.5], [50, 4.5], [170, 0.2]] }";
        let curve = "curve = { range = [11, 23], terms = 3 }";
        let made = format!("{detector}spectrum = \"tiny.xye\"\n{curve}\n{absorption}");
        let made = project(&made).unwrap();
        let setup = &made.snapshot().experiment.patterns[0].setup;
        assert_eq!(setup.radiation, Radiation::XRay { polarization: 1.0 });
        let measured = Pattern::read(&directory.join("tiny.xye")).unwrap();
        let points = measured.two_theta.iter().zip(&measured.intensity);
        assert_eq!(
            EnergyDispersive::of(setup),
            Some(EnergyDispersive {
                spectrum: Some(points.map(|(e, y)| [*e, *y]).collect()),
                curve: Some(SpectrumCurve {
                    range: [11.0, 23.0],
                    terms: 3,
                }),
                absorption: Some(EnergyAbsorption {
                    shape: SpecimenShape::Cylinder,
                    size_mm: 0.1,
                    coefficients: vec![[1.0, 9.0], [50.0, 1.5], [50.0, 4.5], [170.0, 0.2]],
                }),
                ..EnergyDispersive::new(40.0)
            })
        );
        let shifted = text
            .replace("wavelength = 1.2\npolarization = 0.5", detector)
            .replace("[[phase]]", "[[phase]]\nown_shifts = true");
        let shifted = toml::from_str::<Input>(&shifted).unwrap();
        let shifted = shifted.project(&directory).unwrap();
        let setup = &shifted.snapshot().experiment.patterns[0].setup;
        let mut specs = setup.terms.iter().filter_map(|term| term.spec());
        assert!(specs.any(|spec| spec == TermSpec::PhaseZero { phase: 0 }));
        for (before, message) in [
            (
                "wavelength = 1.2\n",
                "energy_dispersive takes the place of a wavelength",
            ),
            (
                "polarization = 0.5\n",
                "energy_dispersive takes no polarization",
            ),
            (
                "radiation = \"neutron\"\n",
                "energy_dispersive is for X-rays",
            ),
        ] {
            let error = project(&format!("{before}{detector}"))
                .unwrap_err()
                .to_string();
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn magnetic_reflections_have_a_smallest_d_of_their_own() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let polarization = text.lines().find(|l| l.starts_with("polarization"));
        let text = text.replace(polarization.unwrap(), "radiation = \"neutron\"");
        let magnetic = "[phase.magnetic]\nwaves = [[0.5, 0, 0]]\n\
                        [[phase.magnetic.moments.atoms]]\nname = \"m\"\nsite = \"Pb1\"\n\
                        form_factor = { table = \"made_up_ions.txt\", ion = \"MX2\", c2 = 0.5 }\n\
                        moments = [{ real = [0, 0, 3] }]";
        let given = |entry: &str, phase: &str| {
            let entry = format!("[data]\nsmallest_magnetic_d = {entry}");
            let text = text.replacen("[data]", &entry, 1);
            let input: Input = toml::from_str(&format!("{text}\n{phase}"))?;
            let snapshot = input.project(&directory)?.snapshot();
            let terms = &snapshot.experiment.patterns[0].setup.terms;
            let least = TermSpec::SmallestMagneticSpacing { phase: 0, d: 1.5 };
            Ok::<_, Error>(
                terms
                    .iter()
                    .any(|term| term.spec().as_ref() == Some(&least)),
            )
        };
        for entry in ["1.5", "{ g = 1.5 }"] {
            assert!(given(entry, magnetic).unwrap(), "{entry}");
        }
        assert!(!given("1.5", "").unwrap());
        for (entry, wanted) in [
            ("{ g = 1.5 }", "without a magnetic structure"),
            ("{ h = 1.5 }", "smallest_magnetic_d: no phase is named h"),
        ] {
            let told = given(entry, "").unwrap_err().to_string();
            assert!(told.contains(wanted), "{told}");
        }
    }

    #[test]
    fn satellites_have_a_smallest_d_of_their_own() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let modulated = "[phase.modulated]\nwave = [0.31, 0, 0]\noperations = [\
                         \"-x+1/2,-y,z+1/2,-x4\", \"-x,y+1/2,-z+1/2,-x4\"]\n\
                         period = { incommensurate = { order = 1 } }";
        let given = |entry: &str, phase: &str| {
            let entry = format!("[data]\nsmallest_satellite_d = {entry}");
            let text = text.replacen("[data]", &entry, 1);
            let input: Input = toml::from_str(&format!("{text}\n{phase}"))?;
            let snapshot = input.project(&directory)?.snapshot();
            let terms = &snapshot.experiment.patterns[0].setup.terms;
            let least = TermSpec::SmallestSatelliteSpacing { phase: 0, d: 1.5 };
            let mut own = terms.iter().filter_map(|term| term.spec());
            Ok::<_, Error>(own.any(|own| own == least))
        };
        for entry in ["1.5", "{ g = 1.5 }"] {
            assert!(given(entry, modulated).unwrap(), "{entry}");
        }
        assert!(!given("1.5", "").unwrap());
        let told = given("{ g = 1.5 }", "").unwrap_err().to_string();
        assert!(told.contains("not modulated"), "{told}");
    }

    #[test]
    fn a_pattern_has_factors_for_the_reflections_of_a_phase() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let file = std::env::temp_dir().join(format!("{}-known.hkl", std::process::id()));
        std::fs::write(&file, "# h k l factor\n1 1 1 0.8 measured\n").unwrap();
        let given = |entry: &str| {
            let entry = format!("[data]\nreflection_factors = {entry}");
            let input: Input = toml::from_str(&text.replacen("[data]", &entry, 1))?;
            let snapshot = input.project(&directory)?.snapshot();
            let terms = &snapshot.experiment.patterns[0].setup.terms;
            Ok::<_, Error>(terms.iter().find_map(|term| match term.spec() {
                Some(TermSpec::HklFactors {
                    phase: 0,
                    factors,
                    only_listed,
                }) => Some((factors, only_listed)),
                _ => None,
            }))
        };
        let hkl = [1.0; 3];
        let path = format!("{:?}", file.display().to_string());
        for (entry, only) in [
            ("[[1, 1, 1, 0.8]]", false),
            (&path, false),
            (&format!("{{ list = {path}, only_listed = true }}"), true),
        ] {
            let found = given(&format!("{{ g = {entry} }}")).unwrap();
            let list = vec![HklFactor { hkl, value: 0.8 }];
            assert_eq!(found, Some((list, only)), "{entry}");
        }
        std::fs::remove_file(&file).unwrap();
        let told = given("{ h = [[1, 1, 1, 0.8]] }").unwrap_err().to_string();
        assert!(told.contains("no phase is named h"), "{told}");
    }

    #[test]
    fn a_phase_has_a_magnetic_structure() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let polarization = text
            .lines()
            .find(|l| l.starts_with("polarization"))
            .unwrap();
        let project = |instrument: &str, phase: &str| -> Result<Project, Error> {
            let text = text.replace(polarization, instrument);
            toml::from_str::<Input>(&format!("{text}\n{phase}"))?.project(&directory)
        };
        let neutron = "radiation = \"neutron\"";
        let from_table = "{ table = \"made_up_ions.txt\", ion = \"MX2\", c2 = 0.5 }";
        let atoms = |form_factor: &str| {
            format!(
                "magnetic_widths = true\nsatellite_widths = true\n[phase.magnetic]\nwaves = [[0.5, 0, 0]]\n\
                 [[phase.magnetic.moments.atoms]]\nname = \"m\"\nsite = \"Pb1\"\n\
                 form_factor = {form_factor}\nmoments = [{{ real = [0, 0, 3] }}]"
            )
        };
        let given = project(neutron, &atoms(from_table)).unwrap();
        let snapshot = given.snapshot();
        let phase = &snapshot.experiment.patterns[0].setup.phases[0];
        let Moments::Atoms(found) = &phase.magnetic.as_ref().unwrap().moments else {
            panic!("no atoms");
        };
        let MagneticCurve::Integrals(terms) = &found[0].form_factor.curve else {
            panic!("no integrals");
        };
        assert_eq!(found[0].form_factor.ion.as_deref(), Some("MX2"));
        assert_eq!(terms.len(), 2);
        assert_eq!((terms[0].order, terms[0].constant), (0, 0.125));
        assert_eq!((terms[1].weight, terms[1].gaussians[0]), (0.5, [1.5, 18.0]));
        assert_eq!(snapshot.params["g/m/mz"].value, 3.0);
        assert!(snapshot.params.contains_key("g/magnetic_X"));
        assert!(snapshot.params.contains_key("g/satellite_size1"));

        let far = "{ ion = \"Mn3+\", table = [[0, 1], [0.5, 0.4], [2, 0.02]] }";
        assert!(project(neutron, &atoms(far)).is_ok());

        let one = "[{ weight = 1, order = 0, gaussians = [[1, 8], [0, 0], [0, 0]], constant = 0 }]";
        let modes = format!(
            "[phase.magnetic]\nnuclear = false\nwaves = [[0, 0, 0]]\n\
             [[phase.magnetic.moments.modes]]\nname = \"m\"\nsite = \"Pb1\"\n\
             images = [\"x,y,z\"]\nform_factor = {one}\n\
             modes = [{{ amplitudes = [[[1, 0], [0, 0], [0, 0]]], real = 2 }}]"
        );
        let given = project(neutron, &modes).unwrap();
        assert_eq!(given.snapshot().params["g/m/c1"].value, 2.0);

        let bare =
            "[phase.magnetic]\nnuclear = false\nwaves = [[0.5, 0, 0]]\nmoments = { atoms = [] }";
        let given = project(
            polarization,
            &format!("lebail = true\nsatellite_widths = true\n{bare}"),
        );
        let snapshot = given.unwrap().snapshot();
        let phase = &snapshot.experiment.patterns[0].setup.phases[0];
        assert!(!phase.magnetic.as_ref().unwrap().nuclear);
        assert!(snapshot.params.contains_key("g/satellite_size1"));

        let unknown = from_table.replace("MX2", "QQ9");
        for (instrument, phase, message) in [
            (polarization, atoms(one), "g: magnetic is for neutrons"),
            (
                polarization,
                format!("lebail = true\n{}", atoms(one)),
                "g: magnetic is for neutrons",
            ),
            (polarization, bare.into(), "g: magnetic is for neutrons"),
            (
                polarization,
                "magnetic_widths = true".into(),
                "g: magnetic_widths is for neutrons",
            ),
            (
                neutron,
                "magnetic_widths = true".into(),
                "g: widths of magnetic lines without",
            ),
            (
                neutron,
                "satellite_widths = true".into(),
                "g: a width of satellites without satellites",
            ),
            (neutron, atoms(&unknown), "g: magnetic: "),
            (
                neutron,
                atoms(one).replace("waves", "wave"),
                "g: magnetic: unknown field `wave`",
            ),
        ] {
            let error = project(instrument, &phase).err().map(|e| e.to_string());
            let error = error.unwrap_or_else(|| panic!("no refusal: {message}"));
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn a_capillary_has_a_parameter_when_its_absorption_is_given() {
        let value = |specimen: &str| {
            let project = project(specimen).unwrap();
            (project.snapshot().params.get("pattern/muR")).map(|p| (p.value, p.state.clone()))
        };
        assert_eq!(value(""), None);
        assert_eq!(value("[specimen.capillary]"), None);
        let given = value("[specimen.capillary]\nmu_r = 0.7");
        assert_eq!(given, Some((0.7, State::Fixed)));
        assert!(project("[specimen.capillary]\nmuR = 0.7").is_err());
    }

    #[test]
    fn the_wavelength_is_a_parameter_when_asked_for() {
        let given = |more: &str| {
            let put = |text: String| {
                text.replace(
                    "[instrument]",
                    &format!(
                        "[instrument]
{more}"
                    ),
                )
            };
            let project = project_with("", put).unwrap();
            let snapshot = project.snapshot();
            let param = snapshot.params.get("pattern/wavelength");
            param.map(|p| (p.value, p.state.clone()))
        };
        assert_eq!(given(""), None);
        assert_eq!(given("refine_wavelength = true"), Some((1.2, State::Fixed)));
    }

    #[test]
    fn the_second_line_has_values_of_its_own_when_asked_for() {
        let own = |own: &str, names: [&str; 3]| {
            let line =
                |more| format!("[[instrument.line]]\nwavelength = 1.5\nweight = 0.5\n{more}\n");
            let put = |text: String| {
                let lines = format!("{}{}", line("").replace("0.5", "2.0"), line(own));
                format!("{text}\n{lines}").replace("wavelength = 1.2\n", "")
            };
            let project = project_with("", put).unwrap();
            let snapshot = project.snapshot();
            names.map(|name| snapshot.params.get(name).map(|p| p.value))
        };
        let widths = ["pattern/U2", "pattern/V2", "pattern/W2"];
        assert_eq!(own("", widths), [None; 3]);
        assert_eq!(own("own_widths = true", widths), [Some(0.0); 3]);
        let of_phase = |lines: &str| {
            let put = |text: String| {
                let line = |wavelength| {
                    format!("[[instrument.line]]\nwavelength = {wavelength}\nweight = 1\n")
                };
                let text = text.replace("wavelength = 1.2\n", "");
                let lines = format!("{}{}[[phase]]", line("1.2"), line("1.5"));
                text.replace("[[phase]]", &lines)
            };
            let project = project_with(&format!("own_line_widths = {lines}"), put)?;
            let params = &project.snapshot().params;
            let names = ["g/U2", "g/V2", "g/W2"];
            Ok::<_, Error>(names.map(|name| params.get(name).map(|p| p.value)))
        };
        assert_eq!(of_phase("[]").unwrap(), [None; 3]);
        assert_eq!(of_phase("[2]").unwrap(), [Some(0.0); 3]);
        let thick = own(
            "mu_t = 0.4\n[specimen.transmission]\nmu_t = 0.2",
            ["pattern/mu_t", "pattern/mu_t2", "pattern/mu_t3"],
        );
        assert_eq!(thick, [Some(0.2), Some(0.4), None]);
        let opaque = own(
            "mu_per_cm = 80\n[specimen.plate]\nmu_per_cm = 50\nthickness_mm = 0.2",
            ["pattern/mu", "pattern/mu2", "pattern/mu3"],
        );
        assert_eq!(opaque, [Some(50.0), Some(80.0), None]);
        for specimen in ["[specimen.plate]", "[specimen.capillary]\nmu_r = 1"] {
            let first = "[[instrument.line]]\nwavelength = 1.2\nweight = 1\nmu_per_cm = 80";
            let put = |text: String| {
                let text = text.replace("wavelength = 1.2\n", "");
                format!("{text}\n{first}\n{specimen}\n")
            };
            let refused = project_with("", put).map(|_| ()).unwrap_err().to_string();
            assert!(refused.contains("[specimen.plate]"), "{refused}");
        }
        for none in ["[1]", "[3]"] {
            let error = of_phase(none).unwrap_err().to_string();
            assert!(error.contains("no such line"), "{error}");
        }
        let lengths = ["", "2", "3"].map(|line| format!("pattern/wavelength{line}"));
        let lengths = lengths.each_ref().map(String::as_str);
        assert_eq!(own("", lengths), [None; 3]);
        let second = [None, Some(1.5), None];
        assert_eq!(own("own_wavelength = true", lengths), second);
        let ratios = ["pattern/ratio", "pattern/ratio1", "pattern/ratio2"];
        assert_eq!(own("", ratios), [None; 3]);
        assert_eq!(own("own_ratio = true", ratios), [None, None, Some(0.25)]);
    }

    #[test]
    fn a_flat_specimen_has_one_geometry() {
        let march = "march = { direction = [0, 0, 1], r = 0.8 }";
        let value = |entries: &str, name: &str| -> Result<f64, Error> {
            let project = project(entries)?;
            let params = &project.snapshot().params;
            Ok(params.get(name).map_or(f64::NAN, |param| param.value))
        };
        let film = "[specimen.film]\nlayers = [{ phase = \"g\", mu_t = 0.2 }]";
        assert_eq!(value(film, "g/mu_t").unwrap(), 0.2);
        let other = film.replace("\"g\"", "\"h\"");
        let error = value(&other, "g/mu_t").unwrap_err().to_string();
        assert_eq!(error, "specimen.film: no phase is named h");
        let through = "[specimen.transmission]\nmu_t = 0.3";
        assert_eq!(value(through, "pattern/mu_t").unwrap(), 0.3);
        assert!(value(&format!("{march}\n{through}"), "g/march").is_ok());
        // The normal turns against the scattering vector.
        for fixed in [
            format!("{through}\nincidence = 80"),
            "[specimen.fixed_incidence]\nincidence = 5".into(),
        ] {
            assert!(value(&fixed, "g/scale").is_ok());
            assert!(value(&format!("{march}\n{fixed}"), "g/march").is_err());
        }
        assert_eq!(value("own_shifts = true", "g/zero").unwrap(), 0.0);
        let across = "g/shift_cos_2theta";
        assert!(value("own_shifts = true", across).unwrap().is_nan());
        assert_eq!(value("own_shift_cos_2theta = true", across).unwrap(), 0.0);
    }

    #[test]
    fn every_specimen_beside_the_axis_has_an_offset() {
        let with_radius =
            |text: String| text.replace("[instrument]", "[instrument]\nradius_mm = 200");
        for specimen in [
            "capillary]",
            "transmission]\nmu_t = 0.3",
            "fixed_incidence]\nincidence = 5",
        ] {
            let offset = format!("[specimen.{specimen}\noffset = true");
            let error = project(&offset).unwrap_err().to_string();
            assert!(error.contains("needs radius_mm"), "{error}");
            let project = project_with(&offset, with_radius).unwrap();
            let params = &project.snapshot().params;
            assert_eq!(params["pattern/offset_across"].value, 0.0, "{specimen}");
        }
    }

    #[test]
    fn a_plate_in_reflection_can_be_rough() {
        let film = "film]\nlayers = [{ phase = \"g\", mu_t = 0.2 }]";
        let fixed = "fixed_incidence]\nincidence = 5";
        let of = |specimen: &str, roughness: &str| {
            let project = project(&format!("[specimen.{specimen}\nroughness = {roughness}"));
            project.map(|project| project.snapshot().params.clone())
        };
        for specimen in [film, fixed] {
            let params = of(specimen, "[0.4, 0.1]").unwrap();
            assert_eq!(params["pattern/roughness_p"].value, 0.4, "{specimen}");
        }
        let pitschke = "{ c = 0.8, tau = 0.02 }";
        assert_eq!(
            of(film, pitschke).unwrap()["pattern/roughness_c"].value,
            0.8
        );
        let error = of(fixed, pitschke).unwrap_err().to_string();
        assert!(error.contains("that of Suortti takes both"), "{error}");
        assert!(of("transmission]\nmu_t = 0.3", "[0.4, 0.1]").is_err());
    }

    #[test]
    fn march_needs_a_geometry() {
        let march = "march = { direction = [0, 0, 1], r = 0.8 }";
        for specimen in ["capillary", "plate"] {
            let project = project(&format!("{march}\n[specimen.{specimen}]")).unwrap();
            assert_eq!(project.snapshot().params["g/march"].value, 0.8);
        }
        let error = project(march).unwrap_err().to_string();
        assert!(error.starts_with("g: march needs [specimen"), "{error}");
    }

    #[test]
    fn a_plate_absorbs_when_that_has_an_effect() {
        let names = |specimen: &str| -> Result<Vec<String>, Error> {
            let project = project(&format!("[specimen.plate]\n{specimen}"))?;
            let params = project.snapshot().params.clone();
            Ok((params.into_keys())
                .filter(|n| {
                    ["pattern/mu", "pattern/roughness", "pattern/thickness"]
                        .iter()
                        .any(|start| n.starts_with(start))
                })
                .collect())
        };
        assert!(names("").unwrap().is_empty());
        assert_eq!(
            names("mu_per_cm = 50.0\nthickness_mm = 0.2").unwrap(),
            ["pattern/mu", "pattern/thickness"]
        );
        assert_eq!(
            names("roughness = [0.4, 0.1]").unwrap(),
            ["pattern/roughness_p", "pattern/roughness_q"]
        );
        assert_eq!(
            names("roughness = { c = 0.8, tau = 0.02 }").unwrap(),
            ["pattern/roughness_c", "pattern/roughness_tau"]
        );
        assert_eq!(
            names("mu_r = 0.4\nroughness = { c = 0.8, tau = 0.02 }").unwrap(),
            [
                "pattern/muR",
                "pattern/roughness_c",
                "pattern/roughness_tau"
            ]
        );
        assert!(names("roughness = { c = 0.8, tau = 0.02, p = 1 }").is_err());
        assert!(names("mu_per_cm = 50.0").is_err());
        assert!(names("thickness_mm = 0.2").is_err());
    }

    #[test]
    fn a_phase_has_strain_size_shifts_and_texture() {
        let of = |entries: &str| {
            let project = project(entries)?;
            let snapshot = project.snapshot();
            Ok::<_, Error>(
                snapshot.experiment.patterns[0]
                    .setup
                    .terms
                    .iter()
                    .map(|t| t.spec().unwrap())
                    .collect::<Vec<_>>(),
            )
        };
        let rule = HklRule::new([1, -1, 0], 3, 1).unwrap();
        let found = of(r#"
            texture_order = 4
            strain = { start = 1e-3, mixing = 0.5 }
            size = { diameter = 500, mixing = 1, shape = { harmonics = 2 }, extra = [
                { platelet = [0, 0, 1] },
                { rule = { coefficients = [1, -1, 0], modulus = 3, remainder = 1 } },
            ] }
            shifts = [{ cosine = [0, 0, 1] }, { form = 2 }]
            single = [[1, 1, 1]]
            extinction = { model = "empirical", start = 0.1 }
            march = { direction = [0, 0, 1], r = 0.8, axis = "scattering_vector" }
            [specimen.capillary]
            "#)
        .unwrap();
        let expected = [
            TermSpec::Harmonics {
                phase: 0,
                order: 4,
                axis: TextureAxis::Spindle,
            },
            TermSpec::Strain {
                phase: 0,
                strain: 1.0e-3,
                mixing: 0.5,
            },
            TermSpec::Size {
                phase: 0,
                diameter: 500.0,
                mixing: 1.0,
                shape: SizeShape::Harmonics(2),
                extra: vec![ExtraSize::Platelet([0, 0, 1]), ExtraSize::Rule(rule)],
            },
            TermSpec::HklShifts {
                phase: 0,
                shifts: vec![HklShift::Cosine([0, 0, 1]), HklShift::Form(2)],
            },
            TermSpec::Single {
                phase: 0,
                reflections: vec![[1, 1, 1]],
                of_axis: false,
                pulse: false,
                sides: 0,
            },
            TermSpec::Extinction {
                phase: 0,
                model: ExtinctionModel::Empirical,
                start: 0.1,
            },
            TermSpec::March {
                phase: 0,
                direction: [0, 0, 1],
                axis: TextureAxis::ScatteringVector,
                r: 0.8,
            },
        ];
        assert_eq!(found, expected);
        let found = of(
            "correlated_strain = { components = [{ form = [1, 0, 0, 0, 0, 0], start = 1e-4 }], \
             mixing = 0 }",
        );
        let first = StrainComponent {
            form: [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            start: 1.0e-4,
        };
        let expected = TermSpec::CorrelatedStrain {
            phase: 0,
            components: vec![first],
            mixing: 0.0,
        };
        assert_eq!(found.unwrap(), [expected]);
        let found = of(
            "directed_strain = { parts = [{ law = { stretch = [1, 1, 0] }, start = 1e-3 }, \
             { law = \"l4\", start = 0 }], mixing = 0 }",
        );
        let harmonic = of("harmonic_strain = { start = 1e-3, order = 4, mixing = 0.5 }");
        let expected = TermSpec::HarmonicStrain {
            phase: 0,
            strain: 1.0e-3,
            order: 4,
            mixing: 0.5,
        };
        assert_eq!(harmonic.unwrap(), [expected]);
        let part = |law, start| DirectedPart { law, start };
        let expected = TermSpec::DirectedStrain {
            phase: 0,
            parts: vec![
                part(StrainLaw::Stretch([1, 1, 0]), 1.0e-3),
                part(StrainLaw::L4, 0.0),
            ],
            mixing: 0.0,
        };
        assert_eq!(found.unwrap(), [expected]);
        let found = of(
            "texture = { density = \"exponential\", axis = \"beam\", parts = \
             [{ direction = [0, 0, 1], coefficient = -2, share = 0.6 }] }\noriented = [0, 0, 1]\n\
             turbostratic = { stacking = \"c\", layers = 15, broadening = 2 }",
        );
        let direction = [0, 0, 1];
        let expected = [
            TermSpec::TextureMixture {
                phase: 0,
                axis: TextureAxis::Beam,
                density: PoleDensity::Exponential,
                parts: vec![PoleShare {
                    poles: Poles {
                        direction,
                        coefficient: -2.0,
                    },
                    share: 0.6,
                }],
                rest: None,
            },
            TermSpec::Oriented {
                phase: 0,
                direction,
            },
            TermSpec::Turbostratic {
                phase: 0,
                stacking: CellAxis::C,
                layers: 15,
                broadening: 2.0,
            },
        ];
        assert_eq!(found.unwrap(), expected);
        let found = of("texture_order = { order = 4, axis = \"scattering_vector\" }");
        let expected = TermSpec::Harmonics {
            phase: 0,
            order: 4,
            axis: TextureAxis::ScatteringVector,
        };
        assert_eq!(found.unwrap(), [expected]);
        let error = of("texture_order = 4").unwrap_err().to_string();
        assert!(
            error.starts_with("g: texture_order needs [specimen"),
            "{error}"
        );
    }

    #[test]
    fn a_background_has_parts_and_a_filter() {
        let names = |entries: &str| {
            let project = project(&format!("[background]\n{entries}"))?;
            let snapshot = project.snapshot();
            let filter = snapshot.experiment.patterns[0].setup.background_filter;
            let names = snapshot
                .params
                .keys()
                .filter_map(|n| n.strip_prefix("pattern/background/"));
            let names = names
                .filter(|n| n.parse::<usize>().is_err())
                .map(str::to_owned);
            Ok::<_, Error>((names.collect::<Vec<_>>(), filter))
        };
        let (found, filter) = names(
            "points = [[10, 5], [90, 6]]\ninterpolation = \"spline\"\ndistances = [1.6]\n\
             file = \"tiny.xye\"\nfilter = 80\n\
             peaks = [{ position = 40, area = 9, fwhm = [5, 8], eta = 0.5 }]\n\
             inverse = { at = 10, terms = 2 }",
        )
        .unwrap();
        let expected = [
            "area1",
            "debye1",
            "distance1",
            "eta1",
            "file_offset",
            "file_scale",
            "file_shift",
            "file_stretch",
            "fwhm_left1",
            "fwhm_right1",
            "inverse1",
            "inverse2",
            "point1",
            "point2",
            "position1",
        ];
        assert_eq!(
            (found.as_slice(), filter),
            (&expected.map(String::from)[..], Some(80))
        );
        assert!(names("interpolation = \"linear\"").is_err());
        assert!(names("file = \"none.xye\"").is_err());
    }

    #[test]
    fn points_of_the_background_are_found_in_the_data() {
        let made = |entry: &str| {
            let without =
                |text: String| text.replacen("background_terms = 2", "background_terms = 0", 1);
            let snapshot = project_with(&format!("[background]\n{entry}"), without)?.snapshot();
            Ok::<_, Error>(background::points(&snapshot, "pattern")?)
        };
        let found = made("find_points = 5").unwrap();
        assert!((2..=5).contains(&found.len()), "{found:?}");
        let both = made("find_points = 5\npoints = [[20, 1], [30, 1]]");
        assert!(both.unwrap_err().to_string().contains("not both"));
        let over = project("[background]\nfind_points = 5").map(|_| ());
        assert!(
            over.unwrap_err()
                .to_string()
                .contains("background_terms = 0")
        );
    }

    #[test]
    fn a_background_has_a_least_value() {
        let least = |entry: &str| {
            let snapshot = project(&format!("[background]\n{entry}"))?.snapshot();
            Ok::<_, Error>(snapshot.experiment.patterns[0].setup.background_least)
        };
        assert_eq!(least("least = 0").unwrap(), Some(0.0));
        assert_eq!(least("distances = [1.6]").unwrap(), None);
    }

    #[test]
    fn an_instrument_has_a_resolution_file() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let read = |file: &str| {
            let entry = format!("[instrument]\nresolution = {{ file = \"{file}\", res = 1 }}");
            let text = text.replacen("[instrument]", &entry, 1);
            toml::from_str::<Input>(&text).unwrap().project(&directory)
        };
        let project = read("tiny.irf").unwrap();
        let terms = &project.snapshot().experiment.patterns[0].setup.terms;
        assert!(matches!(
            terms[0].spec(),
            Some(TermSpec::ResolutionFile { res: 1, .. })
        ));
        let error = read("tiny.xye").err().unwrap().to_string();
        assert!(error.contains("tiny.xye: "), "{error}");
    }

    #[test]
    fn a_bank_has_a_resolution_file_over_times() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let read = |instrument: &str| {
            let text = text.replace("wavelength = 1.2\npolarization = 0.5", instrument);
            toml::from_str::<Input>(&text).unwrap().project(&directory)
        };
        let axis = "[instrument.time_of_flight]\ntwo_theta = 90\ndif_c = 20\n\
                    pulse = \"symmetric\"\n[background]\ndistances = [1.6]";
        let project = read(&format!("radiation = \"neutron\"\n{axis}")).unwrap();
        let part = &project.snapshot().experiment.patterns[0]
            .setup
            .background_parts[0];
        assert_eq!(
            part.spec(),
            Some(braggfit_engine::BackgroundSpec::DebyeOverTime {
                dif_c: 20.0,
                distances: vec![1.6],
            })
        );
        let file = "resolution = { file = \"flight.irf\", res = 5 }\n";
        let bank = "[instrument.time_of_flight]\ntwo_theta = 90\ndif_c = 20\n\
                    pulse = \"back_to_back\"";
        let project = read(&format!("radiation = \"neutron\"\n{file}{bank}")).unwrap();
        let of = |name: &str| project.snapshot().params[&format!("pattern/{name}")].value;
        assert_eq!((of("sigma1"), of("alpha1"), of("beta0")), (0.0, 0.0, 0.0));
        let file = "resolution = { file = \"flight.irf\", res = 5, calibration = true }\n";
        let bank = "[instrument.time_of_flight]\ntwo_theta = 91\ndif_c = 20\n\
                    pulse = \"back_to_back\"\n[parameters]\n\"pattern/zero\" = 0.5";
        let taken = read(&format!("radiation = \"neutron\"\n{file}{bank}")).unwrap();
        let setup = &taken.snapshot().experiment.patterns[0].setup;
        assert_eq!(TimeOfFlight::of(setup).unwrap().two_theta, 90.0);
        assert_eq!(taken.snapshot().params["pattern/zero"].value, 0.5);
        let bank = "[instrument.time_of_flight]\npulse = \"back_to_back\"";
        let refused = |file: &str, reason: &str| {
            let error = read(&format!("radiation = \"neutron\"\n{file}{bank}")).err();
            let error = error.unwrap().to_string();
            assert!(error.contains(reason), "{error}");
        };
        refused("", "needs two_theta, or a resolution file");
        refused(file, "neither the input nor the resolution file has dif_c");
        let of_file = file.replace("flight", "calibrated");
        refused(&of_file.replace("true", "false"), "needs two_theta");
        let of_other = file.replace("flight", "over_d");
        let of_other = of_other.replace("res = 5", "res = 6");
        let crossover = bank.replace("back_to_back", "crossover");
        let error = read(&format!("radiation = \"neutron\"\n{of_other}{crossover}"));
        let error = error.err().unwrap().to_string();
        assert!(error.contains("has a difB_e, which the pulse"), "{error}");
        let taken = read(&format!("radiation = \"neutron\"\n{of_file}{bank}")).unwrap();
        let snapshot = taken.snapshot();
        let spec = TimeOfFlight::of(&snapshot.experiment.patterns[0].setup).unwrap();
        assert_eq!((spec.two_theta, spec.dif_c), (90.0, 21.0));
        let of = |name: &str| snapshot.params[&format!("pattern/{name}")].value;
        assert_eq!((of("zero"), of("difC")), (1.5, 21.0));
        assert_eq!((of("difA"), of("difB")), (-0.2, 0.5));
        let angles = format!("wavelength = 1.2\npolarization = 0.5\n{file}");
        let error = read(&angles).err().unwrap().to_string();
        assert!(error.contains("needs a time-of-flight pattern"), "{error}");
    }

    const TWO: &str = r#"
        [model]
        background_terms = 2
        [[pattern]]
        name = "x"
        [pattern.data]
        file = "tiny.xye"
        sampling = "point"
        [pattern.instrument]
        wavelength = 1.2
        polarization = 0.5
        [[pattern]]
        name = "n"
        weight = 2.0
        background_terms = 4
        [pattern.data]
        file = "tiny.xye"
        sampling = { bin_width = 0.01 }
        [pattern.instrument]
        wavelength = 1.9
        radiation = "neutron"
        [[phase]]
        name = "g"
        cif = "../../../braggfit-engine/tests/data/general.cif"
        anomalous = "table"
        lengths = { Pb1 = 9.5 }
    "#;

    fn two(more: &str) -> Result<Project, Error> {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let input: Input = toml::from_str(&format!("{TWO}\n{more}"))?;
        let project = input.project(&directory)?;
        for stage in &input.stages {
            input.free_stage(&project, stage)?;
        }
        Ok(project)
    }

    #[test]
    fn a_pattern_takes_a_smallest_d_for_all_phases_or_by_phase() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let given = |entry: &str| {
            let text = TWO.replacen(
                "sampling = \"point\"",
                &format!("sampling = \"point\"\nsmallest_d = {entry}"),
                1,
            );
            let project = toml::from_str::<Input>(&text)?.project(&directory)?;
            let snapshot = project.snapshot();
            let patterns = snapshot.experiment.patterns.iter();
            let found = patterns.map(|member| SmallestSpacing::of(&member.setup, 0));
            Ok::<_, Error>(found.collect::<Vec<_>>())
        };
        for entry in ["1.5", "{ g = 1.5 }"] {
            assert_eq!(given(entry).unwrap(), [Some(1.5), None]);
        }
        let told = given("{ other = 1.5 }").unwrap_err().to_string();
        assert!(
            told.contains("smallest_d: no phase is named other"),
            "{told}"
        );
        let told = given("0.0").unwrap_err().to_string();
        assert!(told.contains("a smallest d of 0 Å"), "{told}");
    }

    #[test]
    fn a_pattern_takes_scattering_factors_of_its_own_by_phase() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let given = |x: &str, n: &str| {
            let mut patterns = TWO.split("[[pattern]]");
            let head = patterns.next().unwrap();
            let [first, second] = [x, n].map(|more| {
                let own = patterns.next().unwrap();
                format!("[[pattern]]\n{more}\n{own}")
            });
            let text = format!("{head}{first}{second}");
            toml::from_str::<Input>(&text)?.project(&directory)
        };
        let table = "form_factors = { g = { Pb1 = { table = [[0, 82], [2, 20]] } } }";
        let project = given(table, "lengths = { g = { Pb1 = 8.0 } }").unwrap();
        let snapshot = project.snapshot();
        let [x, n] = &snapshot.experiment.patterns[..] else {
            panic!("two patterns")
        };
        let (x, n) = (&x.setup.phases[0], &n.setup.phases[0]);
        assert!(x.form_factors.contains_key("Pb1") && x.lengths.is_empty());
        assert!(n.form_factors.is_empty() && n.lengths["Pb1"] == 8.0.into());
        for (x, n, words) in [
            ("", table, "g: form_factors is for X-rays"),
            (
                "lengths = { g = { Pb1 = 8.0 } }",
                "",
                "g: lengths is for neutrons",
            ),
            (
                "form_factors = { h = {} }",
                "",
                "form_factors: no phase is named h",
            ),
            ("", "lengths = { h = {} }", "lengths: no phase is named h"),
        ] {
            let told = given(x, n).err().unwrap().to_string();
            assert!(told.contains(words), "{told}");
        }
    }

    #[test]
    fn a_phase_can_be_in_only_some_of_the_patterns() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let given = |patterns: &str| {
            let phase = TWO[TWO.find("[[phase]]").unwrap()..].replacen("\"g\"", "\"extra\"", 1);
            let phase = phase.split_inclusive('\n').take(3).collect::<String>();
            let text = format!("{TWO}\n{phase}\npatterns = {patterns}\nlebail = true\n");
            let project = toml::from_str::<Input>(&text)?.project(&directory)?;
            let snapshot = project.snapshot();
            let names = snapshot.experiment.patterns.iter().map(|member| {
                let phases = member.setup.phases.iter();
                phases.map(|own| own.name.clone()).collect::<Vec<_>>()
            });
            Ok::<_, Error>(names.collect::<Vec<_>>())
        };
        assert_eq!(given("[\"n\"]").unwrap(), [vec!["g"], vec!["g", "extra"]]);
        for (entry, words) in [("[\"m\"]", "no [[pattern]] m"), ("[]", "names none")] {
            let told = given(entry).unwrap_err().to_string();
            assert!(told.contains(words), "{told}");
        }
    }

    #[test]
    fn patterns_share_the_phase_and_keep_the_rest() {
        let project = two(r#"
            [[stage]]
            free = ["*/zero", "n/g/b"]
            [parameters]
            "n/g/a" = { tie = "0.999 * {g/a}" }
        "#)
        .unwrap();
        let snapshot = project.snapshot();
        let free = State::Free {
            min: None,
            max: None,
        };
        for name in ["x/zero", "n/zero", "n/g/b"] {
            assert_eq!(snapshot.params[name].state, free, "{name}");
        }
        assert!(matches!(snapshot.params["n/g/a"].state, State::Tied(_)));
        assert!(!snapshot.params.contains_key("x/background/2"));
        assert!(snapshot.params.contains_key("n/background/3"));
        let [x, n] = &snapshot.experiment.patterns[..] else {
            panic!("two patterns")
        };
        assert_eq!((x.weight, n.weight), (1.0, 2.0));
        let (x, n) = (&x.setup.phases[0], &n.setup.phases[0]);
        assert!(x.anomalous.table && x.lengths.is_empty());
        assert!(!n.anomalous.table && n.lengths["Pb1"] == 9.5.into());
    }

    #[test]
    fn a_file_that_cannot_be_opened_is_named_with_what_can() {
        let directory = std::env::temp_dir().join(format!("braggfit-named-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let refused = |file: &str, content: &[u8]| {
            let path = directory.join(file);
            std::fs::write(&path, content).unwrap();
            let told = Input::read(&path).err().unwrap().to_string();
            let place = format!("{}: ", path.display());
            told.strip_prefix(&place).expect(&told).to_owned()
        };
        assert!(refused("a.xye", b"1 2 3\n").starts_with("neither a project"));
        assert!(refused("a.gpx", b"\x80\x02]q\x00").starts_with("a project of GSAS-II"));
        assert!(refused("a.toml", b"1 2 3\n").starts_with("TOML parse error"));
        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn only_neutrons_have_a_single_reflection_of_the_magnetic_structure() {
        let of = |single: &str, magnetic: &str| {
            let input = format!("{TWO}\nsingle = {single}\n{magnetic}");
            let input: Input = toml::from_str(&input).unwrap();
            let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
            let snapshot = input.project(&directory)?.snapshot();
            let names = snapshot
                .params
                .keys()
                .filter(|name| name.contains("/shift_"));
            Ok::<Vec<String>, Error>(names.cloned().collect())
        };
        let magnetic = "[phase.magnetic]\nwaves = [[0, 0, 0]]\n\
                        operations = [\"-x+1/2,-y,z+1/2,-1\", \"-x,y+1/2,-z+1/2,1\"]\n\
                        [[phase.magnetic.moments.atoms]]\nname = \"m\"\nsite = \"Pb1\"\n\
                        form_factor = { table = [[0, 1], [0.5, 0.4], [2, 0.02]] }\n\
                        moments = [{ real = [1, 0, 0] }]";
        let both = of("[[0, 1, 0], [1, 1, 1]]", magnetic).unwrap();
        assert_eq!(
            both,
            ["n/g/shift_0_1_0", "n/g/shift_1_1_1", "x/g/shift_1_1_1"]
        );
        assert_eq!(of("[[0, 1, 0]]", magnetic).unwrap(), ["n/g/shift_0_1_0"]);
        for (single, magnetic) in [("[[1, 0, 0]]", magnetic), ("[[0, 1, 0]]", "")] {
            let error = of(single, magnetic).unwrap_err().to_string();
            assert!(error.contains("is no reflection of this phase"), "{error}");
        }
    }

    const CRYSTAL: &str = r#"
        [[pattern]]
        name = "c"
        [pattern.data]
        file = "crystal.hkl"
        min = 2
        excluded = [[3, 3]]
        weighting = { shelx = { a = 0.05 } }
        [pattern.data.intensities]
        format = "hklf5"
        phase = "g"
        [pattern.instrument]
        wavelength = 0.71
        [pattern.anomalous]
        g = "table"
    "#;

    #[test]
    fn only_a_list_tells_the_magnetic_domains_apart() {
        let shares = |rest: &str| {
            let phase = "magnetic_domains = [{ rotation = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]] }]\n\
                         [phase.magnetic]\nwaves = [[0, 0, 0]]\n\
                         operations = [\"-x+1/2,-y,z+1/2,-1\", \"-x,y+1/2,-z+1/2,1\"]\n\
                         [[phase.magnetic.moments.atoms]]\nname = \"m\"\nsite = \"Pb1\"\n\
                         form_factor = { table = [[0, 1], [0.5, 0.4], [2, 0.02]] }\n\
                         moments = [{ real = [1, 0, 0] }]";
            let snapshot = two(&format!("{phase}\n{rest}"))?.snapshot();
            braggfit_engine::calculate_all(&*snapshot.experiment, &snapshot.params)?;
            let names = snapshot.params.keys();
            let names = names.filter(|name| name.contains("/domain"));
            Ok::<Vec<String>, Error>(names.cloned().collect())
        };
        let neutrons = "wavelength = 0.71\nradiation = \"neutron\"";
        let crystal = CRYSTAL.split("[pattern.anomalous]").next().unwrap();
        let crystal = crystal.replace("wavelength = 0.71", neutrons);
        assert_eq!(shares(&crystal).unwrap(), ["c/g/domain2"]);
        let powder = crystal.replace("\"hklf5\"", "\"hklf4\"\nkind = \"powder\"");
        assert_ne!(powder, crystal);
        assert_eq!(shares(&powder).unwrap(), ["c/g/domain2"]);
        let error = shares("").unwrap_err().to_string();
        assert!(error.contains("need a list of intensities"), "{error}");
    }

    #[test]
    fn a_crystal_beside_patterns_takes_only_what_is_for_it() {
        let powder = TWO.replace(
            "[[phase]]",
            r#"[pattern.specimen.capillary]
            mu_r = 0.0
            [[phase]]"#,
        );
        let of_phase = r#"
            strain = { start = 0.001, mixing = 0.5 }
            particle_um = 2.0
            extinction = { model = "anisotropic" }
            b_overall = 0.3
            march = { direction = [0, 0, 1], r = 0.9 }
            [[phase]]
            name = "other"
            cif = "../../../braggfit-engine/tests/data/general.cif"
            anomalous = "table"
        "#;
        let powder = powder.replace(
            "polarization = 0.5",
            "polarization = 0.5\n[pattern.specimen.capillary]\nmu_r = 0.0",
        );
        let input = format!("{powder}\n{of_phase}\n{CRYSTAL}");
        let input: Input = toml::from_str(&input).unwrap();
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let project = input.project(&directory).unwrap();
        let snapshot = project.snapshot();
        let [x, _, crystal] = &snapshot.experiment.patterns[..] else {
            panic!("three patterns")
        };
        assert_eq!(x.setup.phases.len(), 2);
        let has = |name: &str| snapshot.params.keys().any(|key| key.ends_with(name));
        assert!(has("g/extinction11") && has("g/twin2") && has("g/march"));
        let of = |setup: &Setup| -> Vec<String> {
            let specs = setup.terms.iter().filter_map(|term| term.spec());
            specs.map(|spec| format!("{spec:?}")).collect()
        };
        let counts = |setup: &Setup, what: &str| {
            of(setup)
                .iter()
                .filter(|spec| spec.starts_with(what))
                .count()
        };
        for (what, beside, own) in [
            ("Strain", 1, 0),
            ("March", 1, 0),
            ("Extinction", 0, 1),
            ("OverallDisplacement", 1, 1),
            ("Intensities", 0, 1),
        ] {
            let found = (counts(&x.setup, what), counts(&crystal.setup, what));
            assert_eq!(found, (beside, own), "{what}: {:?}", of(&crystal.setup));
        }
        let own = &crystal.setup;
        assert_eq!(own.phases.len(), 1);
        assert_eq!(own.phases[0].particle_um, None);
        assert_eq!(own.data.two_theta, [2.0, 4.0]);
        assert_eq!((own.background_terms, own.lines[0].wavelength), (0, 0.71));
        assert_eq!(IntensityList::of(own).unwrap().kind, ListKind::Crystal);
        assert!(matches!(own.weighting, Some(Weighting::Shelx { .. })));
        braggfit_engine::calculate_all(&*snapshot.experiment, &snapshot.params).unwrap();
    }

    #[test]
    fn a_powder_list_brings_its_polarization_and_absorption() {
        let of = |head: &str, instrument: &str, specimen: &str| {
            let name = format!("powder-list-{:x}.hkl", head.len() * 100 + instrument.len());
            let path = std::env::temp_dir().join(format!("{}-{name}", std::process::id()));
            let line = "   1   1   1    5.00    1.00\n";
            std::fs::write(&path, format!("t\n(3i4,2f8.2)\n{head}\n{line}{line}")).unwrap();
            let anomalous = if instrument.contains("neutron") {
                ""
            } else {
                "anomalous = \"none\""
            };
            let text = format!(
                r#"
                [data]
                file = {path:?}
                [data.intensities]
                format = "fullprof"
                [instrument]
                {instrument}
                {specimen}
                [[phase]]
                name = "g"
                cif = "../../../braggfit-engine/tests/data/general.cif"
                {anomalous}
                "#
            );
            let input: Input = toml::from_str(&text).unwrap();
            let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
            let project = input.project(&directory).map_err(|e| e.to_string());
            std::fs::remove_file(&path).unwrap();
            project
        };
        let given = of("0.71 0 2\n 1.0 0.2", "", "").unwrap();
        let polarization = 0.8;
        assert_eq!(
            given.snapshot().experiment.patterns[0].setup.radiation,
            Radiation::XRay { polarization }
        );
        let twice = of("0.71 0 2\n 1.0 0.2", "polarization = 0.5", "");
        assert!(twice.err().unwrap().contains("have a polarization"));
        let neutrons = "radiation = \"neutron\"";
        let given = of("0.71 0 2 0.5", neutrons, "").unwrap();
        assert_eq!(given.snapshot().params["pattern/muR"].value, 0.5);
        let twice = of("0.71 0 2 0.5", neutrons, "[specimen.capillary]\nmu_r = 0.1");
        assert!(twice.err().unwrap().contains("have a mu_r"));
    }

    #[test]
    fn only_a_pattern_has_a_sampling() {
        let error = |from: &str, to: &str| {
            let text = format!("{TWO}\n{CRYSTAL}");
            assert!(text.contains(from));
            let input: Input = toml::from_str(&text.replacen(from, to, 1)).unwrap();
            let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
            input.project(&directory).err().unwrap().to_string()
        };
        let without = error("sampling = \"point\"", "");
        assert!(without.contains("x: data needs its sampling"), "{without}");
        let with = error("min = 2", "sampling = \"point\"");
        assert!(with.contains("c: a list of intensities has no"), "{with}");
        let unknown = error("wavelength = 0.71", "");
        assert!(unknown.contains("wavelength"), "{unknown}");
    }

    #[test]
    fn a_part_of_the_extinction_takes_only_its_own_keys() {
        let cif = "../braggfit-engine/tests/data/general.cif";
        let phase = Phase::from_cif("g", cif.as_ref()).unwrap();
        let built = |text: &str| {
            let entry: BeckerCoppensEntry = toml::from_str(text).unwrap();
            entry.build(0, &phase).map(drop)
        };
        assert_eq!(
            built("part = \"both\"\nradius = 2\nmosaic = 500\npath = 1.5"),
            Ok(())
        );
        assert_eq!(built("part = \"primary\"\nradius = 2"), Ok(()));
        let error = built("part = \"type_1\"\nmosaic = 500").unwrap_err();
        assert!(error.contains("needs `path`"), "{error}");
        let error = built("part = \"type_2\"\nradius = 2\npath = 1\nmosaic = 500").unwrap_err();
        assert!(error.contains("has no `mosaic`"), "{error}");
    }

    #[test]
    fn x_rays_see_nothing_of_a_magnetic_structure() {
        let magnetic = |rest: &str| {
            format!(
                r#"
                [phase.magnetic]
                {rest}
                waves = [[0, 0, 0]]
                [[phase.magnetic.moments.atoms]]
                name = "m"
                site = "Pb1"
                form_factor = {{ table = "made_up_ions.txt", ion = "MX2" }}
                moments = [{{ real = [0, 0, 3] }}]
                "#
            )
        };
        let (with, alone) = (magnetic(""), magnetic("nuclear = false"));
        let cif = "\n[[phase]]\nname = \"h\"\ncif = \"../../../braggfit-engine/tests/data/general.cif\"\n";
        let project = two(&format!("{with}{cif}{alone}")).unwrap();
        let snapshot = project.snapshot();
        let seen = snapshot.experiment.patterns.iter().map(|member| {
            let phases = member.setup.phases.iter();
            let phases = phases.map(|p| (p.name.as_str(), p.magnetic.is_some()));
            phases.collect::<Vec<_>>()
        });
        let expected = [vec![("g", false)], vec![("g", true), ("h", true)]];
        assert_eq!(seen.collect::<Vec<_>>(), expected);
        assert!(snapshot.params.contains_key("h/m/mz"));
    }

    #[test]
    fn waves_of_a_phase_are_in_every_pattern() {
        let modulated = r#"
            [phase.modulated]
            operations = ["-x1,1/2+x2,1/2-x3,-x4,1", "1/2+x1,1/2-x2,-x3,-x4,1"]
            wave = [0, 0, 0.31]
            period = { incommensurate = { order = 1 } }
            [[phase.modulated.atoms]]
            site = "Pb1"
            occupancy = [[0.1, 0]]
            position = [{ cosine = [0.01, 0, 0], sine = [0, 0.02, 0] }]
            displacement = [{ cosine = [0.002] }]
            crenel = { centre = 0.3, width = 0.7, position = [[0, 0.01, 0]] }
            "#;
        let moment = r#"
            [phase.modulated.atoms.moment]
            form_factor = { table = "made_up_ions.txt", ion = "MX2", c2 = 0.5 }
            waves = [{ cosine = [3, 0, 0] }]
            "#;
        let with = format!("{modulated}{moment}");
        let project = two(&with).unwrap();
        let snapshot = project.snapshot();
        for member in &snapshot.experiment.patterns {
            let own = member.setup.phases[0].modulated.as_ref().unwrap();
            let form_factor = &own.atoms[0].moment.as_ref().unwrap().form_factor;
            assert_eq!(form_factor.ion.as_deref(), Some("MX2"));
            let found = &form_factor.curve;
            assert!(matches!(found, MagneticCurve::Integrals(terms) if terms.len() == 2));
        }
        let value = |name: &str| snapshot.params[name].value;
        let names = ["g/kz", "g/Pb1/occ_c1", "g/Pb1/y_s1", "g/Pb1/mx_c1"];
        assert_eq!(names.map(value), [0.31, 0.1, 0.02, 3.0]);
        let names = ["uiso_c1", "crenel_centre", "crenel_width", "y_l1"];
        let names = names.map(|name| format!("g/Pb1/{name}"));
        assert_eq!(names.each_ref().map(|n| value(n)), [0.002, 0.3, 0.7, 0.01]);

        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let text = std::fs::read_to_string(directory.join("tiny.toml")).unwrap();
        let alone = |phase: &str| {
            let input: Input = toml::from_str(&format!("{text}\n{phase}")).unwrap();
            input.project(&directory)
        };
        assert!(alone(modulated).is_ok());
        for (phase, message) in [
            (with.as_str(), "g: the moment of modulated is for neutrons"),
            (
                &modulated.replace("wave =", "waves ="),
                "g: modulated: unknown field `waves`",
            ),
        ] {
            let error = alone(phase).err().unwrap().to_string();
            assert!(error.starts_with(message), "{error}");
        }
    }

    #[test]
    fn a_pattern_has_a_strain_and_a_size_of_its_own() {
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let made = |own: &str| {
            let own = format!("background_terms = 4\n{own}");
            let text = TWO.replace("background_terms = 4", &own);
            let of_phase =
                "strain = { start = 1e-3, mixing = 0.5 }\nsize = { diameter = 500, mixing = 1 }";
            let input: Input = toml::from_str(&format!("{text}\n{of_phase}")).unwrap();
            input.project(&directory)
        };
        let params = |own: &str| made(own).unwrap().snapshot().params.clone();
        let strains = |own: &str| {
            let params = params(own);
            ["n/g/s400", "n/g/strain_0_0", "x/g/s400", "x/g/strain_0_0"]
                .map(|name| params.contains_key(name))
        };
        assert_eq!(strains(""), [true, false, true, false]);
        let harmonics = "broadening.g.harmonic_strain = { start = 1e-3, order = 2, mixing = 0 }";
        assert_eq!(strains(harmonics), [false, true, true, false]);
        let small = "broadening.g.size = { diameter = 90, mixing = 1 }";
        assert_eq!(strains(small), [true, false, true, false]);
        let differing = |own: &str| {
            let params = params(own);
            let sizes = params
                .iter()
                .filter(|(name, _)| name.starts_with("n/g/size_"));
            let other = |name: &str| params[&name.replacen('n', "x", 1)].value;
            sizes.filter(|(name, own)| own.value != other(name)).count()
        };
        assert_eq!(differing(harmonics), 0);
        assert_eq!(differing(small), 1);
        let error = made("broadening.other.size = { diameter = 90, mixing = 1 }")
            .err()
            .unwrap();
        assert!(
            error.to_string().contains("no phase is named other"),
            "{error}"
        );
    }

    #[test]
    fn a_shape_is_that_of_the_pattern_the_phase_or_the_phase_in_a_pattern() {
        let own = |project: &Project| {
            let params = project.snapshot().params.clone();
            let of_shape = params.into_iter().filter(|(name, _)| {
                let last = name.split('/').next_back().unwrap();
                ["eta", "m", "asymmetry"].iter().any(|start| {
                    let rest = last.strip_prefix(start);
                    rest.is_some_and(|rest| rest.is_empty() || rest.starts_with('_'))
                })
            });
            of_shape
                .map(|(n, param)| (n, param.value))
                .collect::<Vec<_>>()
        };
        let named = |names: &[(&str, f64)]| {
            let names = names.iter().map(|(name, value)| (name.to_string(), *value));
            names.collect::<Vec<_>>()
        };
        let of_phase = r#"shape = { name = "pseudo_voigt", eta = [0.3, 0.001] }"#;
        assert!(own(&two("").unwrap()).is_empty());
        assert_eq!(
            own(&two(of_phase).unwrap()),
            named(&[
                ("n/g/eta", 0.3),
                ("n/g/eta_slope", 0.001),
                ("x/g/eta", 0.3),
                ("x/g/eta_slope", 0.001),
            ])
        );
        let mixed = TWO
            .replace("wavelength = 1.2", "wavelength = 1.2\nshape = { name = \"pearson_vii\" }")
            .replace(
                "background_terms = 4",
                r#"background_terms = 4
                shapes.g = { name = "gaussian", asymmetry = [-0.1, 0, 0, 0], asymmetry_below = 50 }"#,
            );
        let input: Input = toml::from_str(&mixed).unwrap();
        let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        assert_eq!(
            own(&input.project(&directory).unwrap()),
            named(&[
                ("n/g/asymmetry_1", -0.1),
                ("n/g/asymmetry_2", 0.0),
                ("n/g/asymmetry_3", 0.0),
                ("n/g/asymmetry_4", 0.0),
                ("x/m", 2.0),
                ("x/m_1", 0.0),
                ("x/m_2", 0.0),
            ])
        );
        let [name, other] = ["thompson_cox_hastings", "pearson_vii"].map(|name| {
            let text = TWO.replacen(
                "wavelength = 1.2",
                &format!(
                    "wavelength = 1.2\naxial = [0.01, 0.02]\n\
                     shape = {{ name = \"{name}\", asymmetry = [-0.1, 0, 0, 0] }}"
                ),
                1,
            );
            toml::from_str::<Input>(&text).unwrap().project(&directory)
        });
        let params = name.unwrap().snapshot().params.clone();
        assert_eq!(params["x/asymmetry_1"].value, -0.1);
        assert_eq!(params["x/S_L"].value, 0.01);
        let error = other.err().unwrap().to_string();
        assert!(error.contains("Thompson-Cox-Hastings"), "{error}");
        for (shape, message) in [
            (r#"{ name = "voigt" }"#, "unknown variant `voigt`"),
            (
                r#"{ name = "gaussian", m = [1, 0, 0] }"#,
                "m does not belong",
            ),
            (
                r#"{ name = "split_pseudo_voigt", asymmetry = [-0.1, 0, 0, 0] }"#,
                "asymmetry does not belong",
            ),
            (
                r#"{ name = "gaussian", asymmetry_below = 9 }"#,
                "asymmetry_below needs",
            ),
            (
                r#"{ name = "triple_pseudo_voigt", satellites = [0.2, 0.3] }"#,
                "needs satellites and offset",
            ),
            (
                r#"{ name = "numerical", angles = [50] }"#,
                "angles and table",
            ),
            (
                r#"{ name = "gaussian", angles = [50] }"#,
                "belong to the shape numerical",
            ),
            (
                r#"{ name = "numerical", angles = [50], table = [[-1, 0], [0, 1]] }"#,
                "three or more",
            ),
        ] {
            let error = two(&format!("shape = {shape}")).err().unwrap().to_string();
            assert!(error.contains(message), "{error}");
        }
    }

    #[test]
    fn a_pattern_beside_the_single_one_is_refused() {
        for (more, message) in [
            (
                "[data]\nfile = \"tiny.xye\"\nsampling = \"point\"",
                "with [[pattern]]",
            ),
            ("[parameters]\n\"n/g/q\" = {}", "unknown parameter n/g/q"),
        ] {
            let Err(error) = two(more) else {
                panic!("{more} is accepted");
            };
            assert!(error.to_string().starts_with(message), "{error}");
        }
    }
}
