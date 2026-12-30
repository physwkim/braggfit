//! Refinements of a whole pattern as the guide of `pawley` describes them, written as the control
//! file that asks for the same.

use std::collections::BTreeMap;
use std::fmt::Write;

use crate::engine::{Cause, Extraction, Held, Overlap, Part, Tie};
use crate::magnetic::Operation;
use phasesmith_crystallography::{SpaceGroup, SymmetryOperation, UnitCell};
use phasesmith_io::{space_group_by_hall_symbol, space_group_by_number};

use super::{Block, Item, Statement, parse, statements, symmetry, value};
use crate::pcr::convert::bns::{self, Element, Kind};
use crate::pcr::convert::{
    BackgroundPeak, Crystal, Folded, MagneticOperations, OwnStrain, PeakForm, RefinedWidth,
    SampleWidth, SampleWidths, SizeShare, asked_for, average, constants, in_space, listed_image,
    members, quartic_terms, space_group, standard, wave_directions, whole_indices,
};
use crate::pcr::model::{Coded, Param, Pcr, Superspace};
use crate::pcr::text::{At, Issue, Number};

/// Whether a crystal file (.cfl) says how to refine a pattern without a structure.
pub fn asks_for_pawley(text: &str) -> bool {
    let of = |line: &Statement| line.keyword == "PAWLEY" || line.keyword.starts_with("PATTERN_");
    statements(text).iter().any(of)
}

/// A control file made of a crystal file.
#[derive(Clone, Debug, Default)]
pub struct Rewritten {
    pub text: String,
    /// Of the crystal file, for each line of `text`.
    pub lines: Vec<usize>,
    /// Name of the data file of each pattern; one without data is simulated.
    pub data: Vec<Option<String>>,
    /// By the number of the phase, from 1.
    pub extraction: BTreeMap<usize, Extraction>,
    /// Gaussian share of the size that depends on the direction, by the number of the phase, from
    /// 1, and the place of the pattern.
    pub sizes: BTreeMap<(usize, usize), SizeShare>,
    /// What the special reflections add to the FWHM and to η, by the same.
    pub peak_forms: BTreeMap<(usize, usize), Vec<PeakForm>>,
    /// What crystallites alike in all directions add to the widths, by the same.
    pub sample_widths: BTreeMap<(usize, usize), SampleWidths>,
    /// Broad peaks of the background of each pattern.
    pub background_peaks: Vec<Vec<BackgroundPeak>>,
    /// Chebyshev coefficients of the background of each pattern after the 24 of the control file.
    pub further_background: Vec<Vec<Coded>>,
    /// Below which no background may fall.
    pub least_background: Option<f64>,
    /// For how many iterations the background stays as it is.
    pub held_background: usize,
    /// Shape that the instrument alone gives the peaks of each pattern.
    pub folded: Vec<Option<Folded>>,
    /// Whether the peaks of each pattern have two sides over times of flight.
    pub split_over_times: Vec<bool>,
    /// The codeword of the ratio of the two wavelengths of each pattern; 0 is none.
    pub ratio_codes: Vec<Number>,
    /// By the number of the phase, from 1.
    pub magnetic_operations: BTreeMap<usize, MagneticOperations>,
    pub notes: Vec<Issue>,
    /// What has no counterpart.
    pub unsupported: Vec<Issue>,
}

impl Rewritten {
    /// With the line of the crystal file for that of `text`.
    pub fn placed(&self, issue: Issue) -> Issue {
        let line = self.lines.get(issue.line.wrapping_sub(1)).copied();
        Issue {
            line: line.unwrap_or(1),
            ..issue
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Profile {
    PseudoVoigt,
    Thompson { axial: bool },
    Split,
    SplitOverTimes,
    Pulse { lorentzian: bool },
}

const WIDTHS: [&str; 6] = ["U", "V", "W", "X", "Y", "G"];
const ASYMMETRY: [&str; 4] = ["ASYM1", "ASYM2", "ASYM3", "ASYM4"];
const LEFT: [&str; 5] = ["SPVL_U", "SPVL_V", "SPVL_W", "SPVL_ETA0", "SPVL_ETAX"];
const RIGHT: [&str; 5] = ["SPVR_U", "SPVR_V", "SPVR_W", "SPVR_ETA0", "SPVR_ETAX"];
const SIGMAS: [&str; 3] = ["SIG2", "SIG1", "SIG0"];
const GAMMAS: [&str; 3] = ["GAM2", "GAM1", "GAM0"];
const RISES: [&str; 2] = ["ALPHA0", "ALPHA1"];
const FALLS: [&str; 2] = ["BETA0", "BETA1"];
const SHIFTS: [&str; 3] = ["ZERO", "SYCOS", "SYSIN"];
const TIMES: [&str; 4] = ["ZERO", "DTT1", "DTT2", "DTT_1OVERD"];
const RATIO: &str = "RATIO";
const OWN_SHIFTS: [&str; 3] = ["PHZERO", "PHSYCOS", "PHSYSIN"];
const PEAK: [&str; 3] = ["BCKPV_X", "BCKPV_FWHM", "BCKPV_ETA"];
const SPLIT_PEAK: [&str; 5] = [
    "BCKSPV_X",
    "BCKSPV_FWHM_L",
    "BCKSPV_FWHM_R",
    "BCKSPV_ETA_L",
    "BCKSPV_ETA_R",
];
const PEAK_AREA: &str = "BCK_AREA";
/// The components of each wave vector.
const WAVES: [[&str; 3]; 3] = [
    ["KX", "KY", "KZ"],
    ["KX_2", "KY_2", "KZ_2"],
    ["KX_3", "KY_3", "KZ_3"],
];
const WAVE: [&str; 3] = WAVES[0];
const EDGES: [&str; 6] = ["A", "B", "C", "ALPHA", "BETA", "GAMMA"];
/// What stands for one number of the file with a unit of its own in the control file.
const SIZE: &str = "ISO_SIZE";
const STRAIN: &str = "ISO_STRAIN";
/// The part of each with the other shape than the usual one.
const SIZE_SHARE: &str = "GAUSS_FRACT";
const STRAIN_SHARE: &str = "LORENTZ_FRACT";
/// The same of the size and the strain that depend on the direction.
const DIRECTED_SIZE_SHARE: &str = "GAUSS_ANIS_FRACT";
const DIRECTED_STRAIN_SHARE: &str = "LORENTZ_ANIS_FRACT";
const DEGREE: f64 = 180.0 / std::f64::consts::PI;
/// FWHM of a Gaussian by its standard deviation.
const FWHM: f64 = 2.354_820_045_030_949;

impl Profile {
    fn names(self) -> Vec<&'static str> {
        let mut names = match self {
            Self::PseudoVoigt => vec!["U", "V", "W", "ETA0", "ETAX"],
            Self::Thompson { axial } => {
                let ends: &[&str] = if axial { &["SL", "SD"] } else { &[] };
                [&WIDTHS[..], ends].concat()
            }
            Self::Split | Self::SplitOverTimes => [LEFT, RIGHT].concat(),
            Self::Pulse { lorentzian } => {
                let tails: &[&str] = if lorentzian { &GAMMAS } else { &[] };
                [&SIGMAS[..], tails, &RISES, &FALLS].concat()
            }
        };
        if !self.is_timed() {
            names.extend(ASYMMETRY);
        }
        names
    }

    fn is_timed(self) -> bool {
        matches!(self, Self::SplitOverTimes | Self::Pulse { .. })
    }

    /// What a reflection has of its own: a Gaussian and a Lorentzian width, or what is added to η
    /// and to the FWHM, by side.
    fn of_special(self) -> &'static [&'static str] {
        match self {
            Self::Split | Self::SplitOverTimes => &["SPOS", "SGAU", "SLOR", "SGAUR", "SLORR"],
            Self::Pulse { lorentzian: false } => &["SPOS"],
            _ => &["SPOS", "SGAU", "SLOR"],
        }
    }

    /// Whether a special reflection adds to η and to the FWHM.
    fn has_form(self) -> bool {
        matches!(self, Self::PseudoVoigt | Self::Split | Self::SplitOverTimes)
    }

    fn number(self) -> i32 {
        match self {
            Self::PseudoVoigt => 5,
            // Those over times go to the lines of the function that is alike on both sides.
            Self::Thompson { .. } | Self::SplitOverTimes => 7,
            Self::Split => 11,
            Self::Pulse { .. } => 9,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Place {
    Pattern(usize),
    /// Of a phase in a pattern.
    Both(usize, usize),
    /// A free parameter of the cell of a phase.
    Cell(usize),
}

type Key = (Place, String);

/// The number of a variable, from 0, and what it is multiplied with.
type Code = (usize, f64);

#[derive(Default)]
struct Model {
    values: BTreeMap<Key, f64>,
    codes: BTreeMap<Key, Code>,
    variables: usize,
    limits: Vec<(usize, Key, [f64; 2])>,
}

impl Model {
    fn value(&self, place: Place, name: &str) -> f64 {
        let own = self.values.get(&(place, name.to_owned()));
        own.copied().unwrap_or(0.0)
    }

    fn code(&self, place: Place, name: &str) -> Option<Code> {
        self.codes.get(&(place, name.to_owned())).copied()
    }

    fn variable(&mut self) -> usize {
        self.variables += 1;
        self.variables - 1
    }

    fn free(&mut self, keys: &[Key], together: bool) {
        let fixed: Vec<&Key> = (keys.iter())
            .filter(|key| !self.codes.contains_key(key))
            .collect();
        let mut own = None;
        for key in fixed {
            let number = match own {
                Some(number) if together => number,
                _ => self.variable(),
            };
            own = Some(number);
            self.codes.insert(key.clone(), (number, 1.0));
        }
    }

    fn tie(&mut self, keys: &[Key]) {
        let Some(value) = keys.first().and_then(|key| self.values.get(key).copied()) else {
            return;
        };
        let number = self.variable();
        for key in keys {
            self.values.insert(key.clone(), value);
            self.codes.insert(key.clone(), (number, 1.0));
        }
    }
}

struct Pattern<'a> {
    block: &'a Block<'a>,
    /// As the file counts them.
    number: usize,
    profile: Profile,
    is_neutron: bool,
    wavelength: f64,
    data: Option<String>,
    /// Peaks of the background: the line, and whether the sides differ.
    peaks: Vec<(usize, bool)>,
    folded: Option<Folded>,
}

#[derive(Clone, Copy, PartialEq)]
enum Law {
    Quartic,
    Harmonics,
    /// The square of the cosine to a vector of the reciprocal lattice.
    Axial([f64; 3]),
}

impl Law {
    /// `Str` of the control file.
    fn kind(self) -> i32 {
        match self {
            Self::Quartic => 1,
            Self::Harmonics => 4,
            Self::Axial(_) => 0,
        }
    }
}

/// A strain that depends on the direction.
#[derive(Clone, Copy)]
struct Strain {
    line: usize,
    law: Law,
    model: i32,
    count: usize,
}

/// A size that depends on the direction.
#[derive(Clone)]
enum Shape {
    /// d² times a form of the second degree.
    Quadratic,
    Platelet([f64; 3]),
    Needle([f64; 3]),
    /// n₁h + n₂k + n₃l = n₄n + n₅, with the number of its size; those without one keep their
    /// reflections from the rules behind them. That at `satellites` stands for all satellites.
    Rules {
        own: Vec<([f64; 5], Option<usize>)>,
        satellites: Option<usize>,
    },
    /// One size of all satellites.
    Satellites,
    /// By the size model of the control file.
    Harmonics(i32),
}

#[derive(Clone)]
struct Size {
    line: usize,
    shape: Shape,
}

impl Size {
    fn is_quadratic(&self) -> bool {
        matches!(self.shape, Shape::Quadratic)
    }

    fn has_satellites(&self) -> bool {
        matches!(
            self.shape,
            Shape::Satellites
                | Shape::Rules {
                    satellites: Some(_),
                    ..
                }
        )
    }

    fn model(&self) -> i32 {
        match &self.shape {
            Shape::Quadratic => 0,
            Shape::Platelet(_) => 1,
            Shape::Needle(_) => -1,
            Shape::Rules { own, .. } => -(own.len() as i32),
            Shape::Satellites => 8,
            Shape::Harmonics(model) => *model,
        }
    }
}

struct Special {
    line: usize,
    hkl: [i32; 3],
}

/// That of a superspace group whose satellites the phase has.
struct Waves {
    /// How often each wave vector is in its satellites, without the opposite ones.
    satellites: Vec<Vec<i32>>,
    /// Which of the reflections `Reflections` and `Pawley_Only` leave to be fitted.
    only: Option<Part>,
    /// With their lines, separated by commas.
    generators: Vec<At<String>>,
    /// By component of one vector after the other: whether the group holds it.
    is_still: Vec<bool>,
    /// Whether it moves another one with it.
    is_tied: Vec<bool>,
}

struct Phase<'a> {
    block: &'a Block<'a>,
    /// Places of its patterns.
    patterns: Vec<usize>,
    group: SpaceGroup,
    symbol: String,
    waves: Option<Waves>,
    cell: [f64; 6],
    /// By edge or angle and free parameter.
    slopes: Vec<[f64; 6]>,
    strains: BTreeMap<usize, Strain>,
    sizes: BTreeMap<usize, Size>,
    size: BTreeMap<usize, usize>,
    strain: BTreeMap<usize, usize>,
    special: BTreeMap<usize, Vec<Special>>,
}

impl Phase<'_> {
    /// `Str` of the control file, which all patterns of the phase share.
    fn generalised(&self) -> i32 {
        if self.has_several_laws() {
            return 0;
        }
        let mut sizes = self.sizes.values();
        let has_form = sizes.any(Size::is_quadratic);
        match (has_form, self.strains.values().next().map(|own| own.law)) {
            (false, None) | (_, Some(Law::Axial(_))) => 0,
            (_, Some(Law::Harmonics)) => 4,
            (false, Some(Law::Quartic)) => 1,
            (true, None) => 2,
            (true, Some(Law::Quartic)) => -1,
        }
    }

    /// With `Str` for the quartic strain of one pattern, every other has the lines too.
    fn strain_of(&self, p: usize) -> Option<Strain> {
        if self.has_several_laws() {
            let own = self.strains.get(&p).copied();
            return own.filter(|own| matches!(own.law, Law::Axial(_)));
        }
        let others = self.strains.values().find(|own| own.law == Law::Quartic);
        self.strains.get(&p).or(others).copied()
    }

    /// `Str` is one for all patterns of the phase: strains of several kinds go beside the control
    /// file, but for those along an axis.
    fn has_several_laws(&self) -> bool {
        let mut kinds = self.strains.values().map(|own| own.law.kind());
        kinds
            .next()
            .is_some_and(|first| kinds.any(|kind| kind != first))
    }
}

struct Maker<'a> {
    patterns: Vec<Pattern<'a>>,
    phases: Vec<Phase<'a>>,
    model: Model,
    is_background_fixed: bool,
    /// Coefficients of the backgrounds that have a number so far.
    grounds: usize,
    made: Rewritten,
}

/// The control file for the crystal file (.cfl) `text`. `beside` has the texts of the files that it
/// names, but for the data.
pub fn rewrite_pawley(
    text: &str,
    beside: &dyn Fn(&str) -> Option<String>,
) -> Result<Rewritten, Issue> {
    let file = parse(text)?;
    let mut maker = Maker {
        patterns: Vec::new(),
        phases: Vec::new(),
        model: Model::default(),
        is_background_fixed: false,
        grounds: 0,
        made: Rewritten::default(),
    };
    let missing = |what: &str| Issue::new(1, what, "missing: there is no pattern to refine");
    for block in file.blocks("PATTERN") {
        maker.pattern(block)?;
    }
    if maker.patterns.is_empty() {
        return Err(missing("PATTERN_"));
    }
    for block in file.blocks("PHASE") {
        maker.phase(block, beside)?;
    }
    if maker.phases.is_empty() {
        return Err(missing("PHASE_"));
    }
    let cycles = maker.options(&file, beside)?;
    for block in file.blocks("COMMANDS") {
        maker.commands(block)?;
    }
    maker.title(&file);
    maker.write(cycles)?;
    Ok(maker.made)
}

fn is_true(word: &str) -> bool {
    matches!(
        word.to_uppercase().as_str(),
        "T" | "TRUE" | ".TRUE." | "YES"
    )
}

/// All numbers of a line.
fn every(line: &Statement, from: usize) -> Result<Vec<f64>, Issue> {
    (from..line.words.len())
        .map(|i| line.number(i, "a value"))
        .collect()
}

/// A line of the peak shape: the names of what it gives.
fn shape(line: &Statement) -> Option<&'static [&'static str]> {
    Some(match line.keyword.as_str() {
        "UVW" => &WIDTHS[..3],
        "UVWX" => &WIDTHS[..4],
        "UVWXY" => &WIDTHS[..5],
        "UVWXYG" => &WIDTHS,
        "ETA0_X" | "ETAX" => &["ETA0", "ETAX"],
        "SL_DL" | "ASYM" => &["SL", "SD"],
        "B_ASYMM" => &ASYMMETRY,
        "SPV_LEFT" => &LEFT,
        "SPV_RIGHT" => &RIGHT,
        "SIGMA" => &SIGMAS,
        "GAMMA" => &GAMMAS,
        "ALPHA" => &RISES,
        "BETA" => &FALLS,
        _ => return None,
    })
}

fn profile(line: &Statement, is_neutron: bool, is_timed: bool) -> Result<Profile, Issue> {
    let word = line.words.first().map(|word| word.to_uppercase());
    let word = word.unwrap_or_default();
    let known = match (word.as_str(), is_timed) {
        ("PVOIGT", false) => Profile::PseudoVoigt,
        ("TCH_PVOIGT", false) => Profile::Thompson { axial: false },
        ("TCH_PVOIGT_AXIAL" | "TCH_FCJ", false) => Profile::Thompson { axial: true },
        ("SPLIT_PVOIGT", false) => Profile::Split,
        ("JORGENSEN", true) if is_neutron => Profile::Pulse { lorentzian: false },
        ("JORGENSEN_VONDREELE", true) if is_neutron => Profile::Pulse { lorentzian: true },
        ("SPLIT_PVOIGT", true) => Profile::SplitOverTimes,
        _ => return Err(line.refuse(format!("{word:?} is no profile of this kind of pattern"))),
    };
    Ok(known)
}

impl<'a> Maker<'a> {
    fn unsupported(&mut self, line: &Statement, reason: &str) {
        self.made.unsupported.push(line.refuse(reason));
    }

    fn note(&mut self, line: &Statement, reason: impl Into<String>) {
        self.made.notes.push(line.refuse(reason));
    }

    fn pattern(&mut self, block: &'a Block<'a>) -> Result<(), Issue> {
        let place = Place::Pattern(self.patterns.len());
        let kind = block.line("PATT_TYPE").ok_or_else(|| {
            let reason = "missing: neutrons or X-rays, at constant wavelength or over times";
            Issue::new(block.head.line, "Patt_Type", reason)
        })?;
        let words: Vec<String> = kind.words.iter().map(|word| word.to_uppercase()).collect();
        let is_neutron = words.iter().any(|word| word.starts_with("NEUTRON"));
        let is_timed = words.iter().any(|word| word == "TOF");
        if !is_neutron && !words.iter().any(|word| word.starts_with('X')) {
            return Err(kind.refuse("neither neutrons nor X-rays"));
        }
        if is_timed && !is_neutron {
            return Err(kind.refuse(
                "the program takes X-rays over times of flight for those of one wavelength",
            ));
        }
        let named = block
            .line("PROFILE_FUNCTION")
            .ok_or_else(|| Issue::new(block.head.line, "Profile_function", "missing"))?;
        let profile = profile(named, is_neutron, is_timed)?;
        let number = match block.head.words.first() {
            Some(_) => block.head.number(0, "the number of the pattern")? as usize,
            None => self.patterns.len() + 1,
        };
        for name in if is_timed { &TIMES[..] } else { &SHIFTS } {
            self.model.values.insert((place, (*name).to_owned()), 0.0);
        }
        let mut wavelength = 0.0;
        let mut data = None;
        for line in block.lines() {
            let names: &[&str] = match line.keyword.as_str() {
                "ZERO" => &["ZERO"],
                "SYCOS" => &["SYCOS"],
                "SYSIN" => &["SYSIN"],
                "DTT1" => &["DTT1"],
                "DTT2" => &["DTT2"],
                "DTT_1OVERD" => &["DTT_1OVERD"],
                "ZERO_SY" => &SHIFTS,
                "D2TOF" => &TIMES,
                "LAMBDA" => {
                    wavelength = line.number(0, "the wavelength")?;
                    if line.words.len() > 1 {
                        let [_, second, ratio] = line.numbers::<3>(0, "the wavelengths")?;
                        if ratio > 0.0 && second != wavelength {
                            (self.model.values).insert((place, RATIO.to_owned()), ratio);
                        }
                    }
                    continue;
                }
                "PATT_FILE" => {
                    data = Some(line.word(0, "the name of the data file")?.to_owned());
                    continue;
                }
                "IRF_UVW" | "IRF_XY" | "IRF_SIGMA" | "IRF_GAMMA" | "IRF_SPV_LEFT"
                | "IRF_SPV_RIGHT" | "PATT_TYPE" | "PROFILE_FUNCTION" | "FORMAT_FILE"
                | "GEN_PATT" | "TOF_RANGE" | "NAME_PATT" | "WDT" | "CTHM" | "ASYM_LIMIT"
                | "LP_GEOMETRY" | "BANK_ANGLE" => {
                    continue;
                }
                _ if shape(line).is_some() => continue,
                _ => {
                    self.unsupported(line, "not known in a pattern");
                    continue;
                }
            };
            for (i, value) in every(line, 0)?.into_iter().enumerate() {
                let key = names.get(i).map(|name| (place, (*name).to_owned()));
                let own = key.and_then(|key| self.model.values.get_mut(&key));
                *own.ok_or_else(|| line.refuse("does not go with this kind of pattern"))? = value;
            }
        }
        if !is_timed && wavelength <= 0.0 {
            return Err(Issue::new(
                block.head.line,
                "Lambda",
                "missing or not above 0",
            ));
        }
        let peaks = self.background_peaks(place, block)?;
        let folded = self.folded(block, profile)?;
        for inner in block.items.iter() {
            if let Item::Block(inner) = inner
                && !matches!(inner.kind.as_str(), "BACKGD" | "EXCLUDED_REGIONS")
            {
                self.unsupported(&inner.head, "not known in a pattern");
            }
        }
        self.patterns.push(Pattern {
            block,
            number,
            profile,
            is_neutron,
            wavelength,
            data,
            peaks,
            folded,
        });
        Ok(())
    }

    /// The program takes the side that is not written, or the kind of width, as nothing.
    fn folded(&mut self, block: &Block, profile: Profile) -> Result<Option<Folded>, Issue> {
        let is_timed = profile.is_timed();
        let mut found = None;
        for line in block.lines() {
            let (of_split, at, count) = match line.keyword.as_str() {
                "IRF_UVW" if !is_timed => (false, 0, 3),
                "IRF_XY" if !is_timed => (false, 3, 2),
                "IRF_SIGMA" if is_timed => (false, 0, 3),
                "IRF_GAMMA" if is_timed => (false, 3, 3),
                "IRF_SPV_LEFT" => (true, 0, 5),
                "IRF_SPV_RIGHT" => (true, 5, 5),
                "IRF_SIGMA" | "IRF_GAMMA" => return Err(line.refuse("is for times of flight")),
                "IRF_UVW" | "IRF_XY" => return Err(line.refuse("is for angles")),
                _ => continue,
            };
            if let Profile::Pulse { .. } = profile
                && !of_split
            {
                self.note(line, "without effect with this profile");
                continue;
            }
            let does_go = match profile {
                Profile::Split | Profile::SplitOverTimes => !of_split,
                Profile::Thompson { axial } => of_split && !axial,
                _ => false,
            };
            if !does_go {
                return Err(line.refuse("does not go with this profile"));
            }
            let values = every(line, 0)?;
            if values.len() < count {
                return Err(line.refuse(format!("fewer than {count} values")));
            }
            if values.len() > count {
                self.note(line, "the program has no use for the last number");
            }
            if found.is_none() && !of_split {
                let reason = "the program and a project take the two shapes apart a little \
                              differently, so a refined Lorentzian share is not the same number";
                self.note(line, reason);
            }
            let own = found.get_or_insert([0.0; 10]);
            own[at..at + count].copy_from_slice(&values[..count]);
        }
        Ok(found.map(|[a, b, c, d, e, right @ ..]| match profile {
            Profile::Split => Folded::Split([a, b, c, d, e]),
            Profile::SplitOverTimes => Folded::SplitOverTimes([a, b, c, d, e, right[0]]),
            _ => Folded::ThompsonCoxHastings([[a, b, c, d, e], right]),
        }))
    }

    fn background_peaks(
        &mut self,
        place: Place,
        block: &Block,
    ) -> Result<Vec<(usize, bool)>, Issue> {
        let mut found = Vec::new();
        for own in block.blocks("BACKGD") {
            let mut lines = own.lines().skip_while(|line| line.keyword != "PEAKS");
            let Some(head) = lines.next() else {
                continue;
            };
            let kind = head.word(0, "the shape of the peaks")?.to_uppercase();
            let is_split = match kind.as_str() {
                "PVOIGT" => false,
                "SPLIT-PVOIGT" | "SPLIT_PVOIGT" => true,
                _ => return Err(head.refuse(format!("{kind}: no shape of a background peak"))),
            };
            let (stems, count): (&[&str], usize) = if is_split {
                (&SPLIT_PEAK, 6)
            } else {
                (&PEAK, 4)
            };
            for _ in 0..head.number(1, "how many peaks")? as usize {
                let line = lines.next().filter(|line| line.keyword.is_empty());
                let line = line.ok_or_else(|| head.refuse("fewer peaks follow"))?;
                let values = every(line, 0)?;
                if values.len() != count {
                    return Err(line.refuse(format!("a peak has {count} numbers")));
                }
                found.push((line.line, is_split));
                let area = [PEAK_AREA].into_iter().zip([values[1]]);
                let others = std::iter::once(values[0]).chain(values[2..].iter().copied());
                for (stem, value) in area.chain(stems.iter().copied().zip(others)) {
                    let key = (place, format!("{stem}_{}", found.len()));
                    self.model.values.insert(key, value);
                }
            }
        }
        Ok(found)
    }

    fn phase(
        &mut self,
        block: &'a Block<'a>,
        beside: &dyn Fn(&str) -> Option<String>,
    ) -> Result<(), Issue> {
        let index = self.phases.len();
        let line = block
            .line("CELL")
            .ok_or_else(|| Issue::new(block.head.line, "Cell", "missing"))?;
        let [a, b, c, alpha, beta, gamma]: [f64; 6] = line.numbers(0, "a b c alpha beta gamma")?;
        let (group, symbol, waves) = if let Some((group, symbol, own)) = magnetic(block)? {
            if let Some(line) = block.line("SHUB")
                && let Some(text) = other_name(line)
            {
                self.note(line, text);
            }
            self.made.magnetic_operations.insert(index + 1, own);
            (group, symbol, None)
        } else if let Some((group, symbol, own, waves)) = superspace(block)? {
            if let Some(own) = own.filter(|_| waves.is_none()) {
                self.made.magnetic_operations.insert(index + 1, own);
            }
            (group, symbol, waves)
        } else {
            let (group, symbol) = named_group(block)?;
            (group, symbol, None)
        };
        let given = UnitCell {
            a_angstrom: a,
            b_angstrom: b,
            c_angstrom: c,
            alpha_deg: alpha,
            beta_deg: beta,
            gamma_deg: gamma,
        };
        let odd = || line.refuse("no cell of the space group can be made of it");
        let (lattice, own) = asked_for(&group, given).ok_or_else(odd)?;
        let free = lattice.values_from_cell(own).map_err(|_| odd())?;
        let table = lattice.cell_jacobian(&free).map_err(|_| odd())?;
        let slopes = (0..free.len()).map(|i| std::array::from_fn(|e| table[e * free.len() + i]));

        let mut patterns: Vec<usize> = (0..self.patterns.len()).collect();
        if let Some(line) = block.line("CONTRIBUTES_TO_PATTERNS") {
            let numbers = every(line, 0)?;
            patterns.retain(|&p| numbers.contains(&(self.patterns[p].number as f64)));
            if patterns.is_empty() {
                return Err(line.refuse("none of these patterns is here"));
            }
        }
        for (i, _) in free.iter().enumerate() {
            let key = (Place::Cell(index), i.to_string());
            self.model.values.insert(key, free[i]);
        }
        let waves = waves.map(|(waves, vectors)| {
            for (name, value) in WAVES.iter().flatten().zip(vectors.into_iter().flatten()) {
                let key = (Place::Cell(index), (*name).to_owned());
                self.model.values.insert(key, value);
            }
            waves
        });
        let mut phase = Phase {
            block,
            patterns,
            group,
            symbol,
            waves,
            cell: constants(own),
            slopes: slopes.collect(),
            strains: BTreeMap::new(),
            sizes: BTreeMap::new(),
            size: BTreeMap::new(),
            strain: BTreeMap::new(),
            special: BTreeMap::new(),
        };
        for p in phase.patterns.clone() {
            self.contribution(&mut phase, index, p, beside)?;
        }
        for line in block.lines() {
            match line.keyword.as_str() {
                "CELL"
                | "SPGR"
                | "SHUB"
                | "SSG"
                | "SUPER"
                | "SPACEG"
                | "HALL"
                | "CONTRIBUTES_TO_PATTERNS"
                | "ISO_SIZE"
                | "ISO_STRAIN"
                | "ANISO_SIZE"
                | "ANISO_STRAIN"
                | "SPECIAL_REFLECTIONS"
                | "PAWLEY_REGION"
                | "PAWLEY_ONLY"
                | "FIXED_INTENSITIES" => {}
                "REFLECTIONS" => {
                    let kind = line.word(0, "which reflections")?.to_uppercase();
                    let has_wave = phase.waves.is_some() && kind == "MAGNETIC";
                    let own = self.made.magnetic_operations.get(&(index + 1));
                    if has_wave || own.is_some_and(|own| own.cause == Cause::Magnetic) {
                        let is_neutron = |p: &usize| self.patterns[*p].is_neutron;
                        if !phase.patterns.iter().all(is_neutron) {
                            let reason = "magnetic reflections alone are for neutrons";
                            return Err(line.refuse(reason));
                        }
                    }
                }
                // Next to the symbol of a space group the program does without them.
                "NKVECT" | "KVECT" | "NHARM" | "Q_COEFF" | "SINTL" | "SATELLITES" | "MMAX"
                | "GEN" | "GENR" | "SYMM" | "GENLIST" => {}
                _ => self.unsupported(line, "not known in a phase"),
            }
        }
        for inner in &block.items {
            if let Item::Block(inner) = inner
                && !matches!(inner.kind.as_str(), "PH_PATTERN" | "SPECIAL_REFLECTIONS")
            {
                self.unsupported(&inner.head, "not known in a phase");
            }
        }
        self.phases.push(phase);
        Ok(())
    }

    /// The profile of phase `index` in pattern `p`: that of the pattern but for what the phase has.
    fn contribution(
        &mut self,
        phase: &mut Phase<'a>,
        index: usize,
        p: usize,
        beside: &dyn Fn(&str) -> Option<String>,
    ) -> Result<(), Issue> {
        let place = Place::Both(index, p);
        let (kind, whole) = (self.patterns[p].profile, self.patterns[p].block);
        let is_timed = kind.is_timed();
        for name in kind.names() {
            self.model.values.insert((place, name.to_owned()), 0.0);
        }
        if !is_timed {
            for name in OWN_SHIFTS {
                self.model.values.insert((place, name.to_owned()), 0.0);
            }
        }
        let number = self.patterns[p].number as f64;
        let own = phase.block.blocks("PH_PATTERN");
        let own: Vec<&Block> = own
            .filter(|own| own.head.words.first().and_then(|w| value(w)) == Some(number))
            .collect();
        let of_pattern: Vec<&Statement> = own.iter().flat_map(|own| own.lines()).collect();
        for line in whole.lines().chain(of_pattern.iter().copied()) {
            let alone = [match line.keyword.as_str() {
                "PH_ZERO" | "PHZERO" => "PHZERO",
                "PH_SYCOS" | "PHSYCOS" => "PHSYCOS",
                "PH_SYSIN" | "PHSYSIN" => "PHSYSIN",
                _ => "",
            }];
            let names: &[&str] = match shape(line) {
                Some(names) => names,
                None if !alone[0].is_empty() => &alone,
                None => continue,
            };
            let mut values = every(line, 0)?;
            let has_one_more = matches!(line.keyword.as_str(), "SIGMA" | "ALPHA" | "BETA");
            if has_one_more && values.len() == names.len() + 1 {
                self.note(line, "the program has no use for the last number");
                values.pop();
            }
            for (i, value) in values.into_iter().enumerate() {
                let key = names.get(i).map(|name| (place, (*name).to_owned()));
                let own = key.and_then(|key| self.model.values.get_mut(&key));
                *own.ok_or_else(|| line.refuse("does not go with the profile"))? = value;
            }
        }
        for &line in &of_pattern {
            let is_known = shape(line).is_some()
                || matches!(
                    line.keyword.as_str(),
                    "PH_ZERO"
                        | "PHZERO"
                        | "PH_SYCOS"
                        | "PHSYCOS"
                        | "PH_SYSIN"
                        | "PHSYSIN"
                        | "ISO_SIZE"
                        | "ISO_STRAIN"
                        | "ANISO_SIZE"
                        | "ANISO_STRAIN"
                        | "SPECIAL_REFLECTIONS"
                );
            if !is_known {
                self.unsupported(line, "not known for a phase in a pattern");
            }
        }

        // The last one counts, and that of the pattern before that of the phase.
        let of_sample = |keyword: &str| {
            let own = of_pattern.iter().rev().find(|line| line.keyword == keyword);
            own.copied().or_else(|| phase.block.line(keyword))
        };
        for (keyword, share) in [(SIZE, SIZE_SHARE), (STRAIN, STRAIN_SHARE)] {
            let Some(line) = of_sample(keyword) else {
                continue;
            };
            if !matches!(
                kind,
                Profile::Thompson { .. } | Profile::Pulse { lorentzian: true }
            ) {
                self.note(line, "without effect with this profile");
                continue;
            }
            let own = line.number(0, "the value")?;
            let mut fraction = 0.0;
            if let Some(word) = line.words.get(1) {
                if word.to_uppercase() != share {
                    return Err(line.refuse(format!("{word}: not known here")));
                }
                fraction = line.number(2, share)?;
            }
            if own < 0.0 || !(0.0..=1.0).contains(&fraction) {
                return Err(line.refuse("below 0, or its fraction not between 0 and 1"));
            }
            let all = if keyword == SIZE {
                &mut phase.size
            } else {
                &mut phase.strain
            };
            all.insert(p, line.line);
            for (name, value) in [(keyword, own), (share, fraction)] {
                self.model.values.insert((place, name.to_owned()), value);
            }
        }
        if let Some(line) = of_sample("ANISO_SIZE") {
            if !matches!(
                kind,
                Profile::Thompson { .. } | Profile::Pulse { lorentzian: true }
            ) {
                self.note(line, "without effect with this profile");
            } else {
                let crystal = Crystal::new(&phase.group, phase.cell);
                let (size, gaussian, values) = directed(line, &crystal)?;
                if size.has_satellites() && phase.waves.is_none() {
                    return Err(line.refuse("SATEL: the phase has no satellites"));
                }
                for (i, value) in values.into_iter().enumerate() {
                    let key = (place, format!("SIZ{}", i + 1));
                    self.model.values.insert(key, value);
                }
                let key = (place, DIRECTED_SIZE_SHARE.to_owned());
                self.model.values.insert(key, gaussian);
                phase.sizes.insert(p, size);
            }
        }
        if let Some(line) = of_sample("ANISO_STRAIN") {
            if !matches!(
                kind,
                Profile::Thompson { .. } | Profile::Pulse { lorentzian: true }
            ) {
                self.note(line, "without effect with this profile");
            } else {
                let (strain, lorentzian, values) = strained(line, &phase.symbol)?;
                if strain.law == Law::Harmonics && matches!(strain.model, 11 | 12) {
                    let reason = "left out: the program does not widen by them for a hexagonal \
                                  crystal; `harmonic_strain` of a project does";
                    self.note(line, reason);
                } else {
                    let key = (place, DIRECTED_STRAIN_SHARE.to_owned());
                    self.model.values.insert(key, lorentzian);
                    for (i, value) in values.into_iter().enumerate() {
                        let key = (place, format!("STR{}", i + 1));
                        self.model.values.insert(key, value);
                    }
                    phase.strains.insert(p, strain);
                }
            }
        }
        let inner = own.iter().rev().chain(std::iter::once(&phase.block));
        let mut inner = inner.flat_map(|block| {
            block.items.iter().filter_map(|item| match item {
                Item::Block(own) if own.kind == "SPECIAL_REFLECTIONS" => {
                    Some((&own.head, Some(own)))
                }
                Item::Line(own) if own.keyword == "SPECIAL_REFLECTIONS" => Some((own, None)),
                _ => None,
            })
        });
        let Some((head, inside)) = inner.next() else {
            return Ok(());
        };
        let text;
        let read: Vec<Statement>;
        let (all, from): (Vec<&Statement>, Option<usize>) = match inside {
            Some(own) => (own.lines().collect(), None),
            None => {
                let name = head.word(1, "the name of the file")?;
                text = beside(name)
                    .ok_or_else(|| head.refuse(format!("the file {name} is missing")))?;
                read = statements(&text);
                (read.iter().collect(), Some(head.line))
            }
        };
        let mut found = Vec::new();
        for (i, line) in all.into_iter().enumerate() {
            let hkl: [f64; 3] = line.numbers(0, "h k l")?;
            let hkl = whole_indices(&hkl)
                .ok_or_else(|| line.refuse("indices that are not whole numbers below 1000"))?;
            let at = from.unwrap_or(line.line);
            let own = every(line, 3)?;
            let names = kind.of_special();
            if names.len() == 1 && own.iter().skip(1).any(|v| *v != 0.0) {
                let reason = "the program has no use for the widths with this profile";
                let told = &mut self.made.notes;
                told.push(Issue::new(at, "Special_Reflections", reason));
            }
            for (j, name) in names.iter().enumerate() {
                let key = (place, format!("{name}_{}", i + 1));
                self.model
                    .values
                    .insert(key, own.get(j).copied().unwrap_or(0.0));
            }
            found.push(Special {
                line: at,
                hkl: listed_image(hkl, &phase.group, phase.cell),
            });
        }
        phase.special.insert(p, found);
        Ok(())
    }

    /// What the extraction is told, and the number of cycles.
    fn options(
        &mut self,
        file: &Block<'a>,
        beside: &dyn Fn(&str) -> Option<String>,
    ) -> Result<usize, Issue> {
        let (mut within, mut weight, mut cycles) = (0.1, 1.0, 30);
        let mut least: Option<f64> = None;
        let blocks: Vec<&Block> = file.blocks("PAWLEY").collect();
        for line in blocks.iter().flat_map(|block| block.lines()) {
            match line.keyword.as_str() {
                "OVERLAP_FRACTION" => within = line.number(0, "the fraction")?,
                "RESTRAINT_WEIGHT" => weight = line.number(0, "the weight")?,
                "NCYCLES" => cycles = line.number(0, "the number of cycles")?.max(0.0) as usize,
                "BCK_FIXED" => {
                    let word = line.word(0, "T, F or a number of cycles")?;
                    self.is_background_fixed = is_true(word);
                    self.made.held_background =
                        value(word).map_or(0, |cycles| cycles.max(0.0) as usize);
                }
                "BCK_MIN" => {
                    let v = line.number(0, "the least background")?;
                    least = Some(least.map_or(v, |least| least.max(v)));
                }
                "BCK_POSITIVE" => {
                    if line.words.first().is_none_or(|word| is_true(word)) {
                        least = Some(least.map_or(0.0, |least| least.max(0.0)));
                    }
                }
                "GENERATE_IRF" => {
                    if line.words.first().is_none_or(|word| is_true(word)) {
                        self.note(line, "no resolution file is written");
                    }
                }
                "COINC_TOL" | "LEBAIL_INIT" | "CONV_CHI2" | "CLUSTER_FRACTION" | "INT_OUTPUT" => {}
                _ => self.unsupported(line, "not known in PAWLEY"),
            }
        }
        self.made.least_background = least;
        for index in 0..self.phases.len() {
            let mut own = Extraction::default();
            if within > 0.0 && weight > 0.0 {
                own.overlap = Some(Overlap {
                    within,
                    tie: Tie::Weight(weight),
                });
            }
            let phase = &self.phases[index];
            let block = phase.block;
            let at = Place::Cell(index);
            own.only = phase.waves.as_ref().and_then(|waves| waves.only);
            let waves = (phase.waves.as_ref()).map(|own| {
                let vectors = WAVES[..own.is_still.len() / 3].iter();
                vectors
                    .map(|names| names.map(|name| self.model.value(at, name)))
                    .collect::<Vec<_>>()
            });
            let cause = (self.made.magnetic_operations.get(&(index + 1)))
                .map_or(Cause::Nuclear, |own| own.cause);
            for line in block.lines() {
                match line.keyword.as_str() {
                    "PAWLEY_REGION" => own.region = Some(line.numbers(0, "xmin xmax")?),
                    "PAWLEY_ONLY" => {
                        let kind = line.word(0, "which reflections")?.to_uppercase();
                        match (kind.as_str(), &waves) {
                            ("NUCLEAR", None) if cause == Cause::Nuclear => {}
                            ("MAGNETIC", None) if cause == Cause::Magnetic => {}
                            ("NUCLEAR", None) if cause == Cause::Both => {
                                own.only = Some(Part::Main);
                            }
                            ("MAGNETIC", None) if cause == Cause::Both => {
                                own.only = Some(Part::Magnetic);
                            }
                            ("SATELLITES", Some(_)) => own.only = Some(Part::Satellites),
                            // See `of_kind`.
                            ("NUCLEAR" | "MAGNETIC", Some(_)) => {}
                            _ => return Err(line.refuse("this phase has none of them")),
                        }
                    }
                    "FIXED_INTENSITIES" => {
                        let name = line.word(0, "the name of the file")?;
                        let text = beside(name)
                            .ok_or_else(|| line.refuse(format!("the file {name} is missing")))?;
                        own.held = held(line, name, &text, waves.as_deref())?;
                    }
                    _ => {}
                }
            }
            self.made.extraction.insert(index + 1, own);
        }
        Ok(cycles)
    }

    fn title(&mut self, file: &Block) {
        let title = file
            .line("TITLE")
            .map_or(String::new(), |line| line.words.join(" "));
        let title = if title.is_empty() {
            "Pawley refinement".to_owned()
        } else {
            title
        };
        self.push(file.line("TITLE").map_or(1, |line| line.line), title);
        for line in file.lines() {
            if line.keyword != "TITLE" {
                self.unsupported(line, "not known outside the blocks");
            }
        }
        for item in &file.items {
            if let Item::Block(own) = item
                && !matches!(
                    own.kind.as_str(),
                    "PATTERN" | "PHASE" | "PAWLEY" | "COMMANDS"
                )
            {
                self.unsupported(&own.head, "not known here");
            }
        }
    }
}

/// The group with its symbol and operators, of a phase with a magnetic space group or one that has
/// the magnetic reflections of an ordinary group.
fn magnetic(block: &Block) -> Result<Option<(SpaceGroup, String, MagneticOperations)>, Issue> {
    let wanted = match block.line("REFLECTIONS") {
        Some(line) => line.word(0, "which reflections")?.to_uppercase(),
        None => "AUTO".to_owned(),
    };
    let waves = block
        .line("NKVECT")
        .map(|line| line.number(0, "their number"));
    let has_wave = waves.transpose()?.is_some_and(|count| count != 0.0);
    let is_symbol = |line: &&Statement| matches!(line.keyword.as_str(), "SPGR" | "SPACEG" | "HALL");
    let (line, given) = if let Some(line) = block.line("SHUB") {
        (line.line, named_operators(line)?)
    } else if block.lines().any(|line| is_symbol(&line)) {
        let has_moments = matches!(wanted.as_str(), "ALL" | "MAGNETIC");
        if !has_moments || has_wave {
            return Ok(None);
        }
        let own = named_group(block)?.0.operations().to_vec();
        let shift = |o: &SymmetryOperation| {
            (o.translation()).map(|t| t.numerator() as f64 / t.denominator() as f64)
        };
        let line = block
            .lines()
            .find(is_symbol)
            .map_or(block.head.line, |line| line.line);
        (
            line,
            own.iter().map(|o| (o.rotation(), shift(o), 1)).collect(),
        )
    } else {
        if has_wave {
            return Ok(None);
        }
        if operators(block).iter().any(|own| own.item.contains('t')) {
            return Ok(None);
        }
        let mut given = Vec::new();
        for own in operators(block) {
            let refuse = || Issue::new(own.line, "operators", "not x,y,z and 1 or -1");
            given.push(bns::read(&own.item).ok_or_else(refuse)?);
        }
        match operators(block).first() {
            Some(own) => (own.line, given),
            None => return Ok(None),
        }
    };
    let refuse = |reason: &str| Issue::new(line, "magnetic group", reason);
    let all = bns::closure(&given).ok_or_else(|| refuse("the operators make no group"))?;
    let kind = bns::kind(&all);
    let cause = match (wanted.as_str(), kind) {
        ("AUTO", Kind::BlackAndWhite) => Cause::Both,
        ("ALL", Kind::BlackAndWhite | Kind::Colourless) => Cause::Both,
        ("MAGNETIC", Kind::BlackAndWhite | Kind::Colourless) => Cause::Magnetic,
        ("MAGNETIC", Kind::Grey) => {
            return Err(refuse(
                "with time reversal itself there are no magnetic reflections",
            ));
        }
        ("AUTO" | "ALL" | "NUCLEAR", _) => Cause::Nuclear,
        _ => return Err(refuse("Reflections is Auto, All, Nuclear or Magnetic")),
    };
    let operators: Vec<String> = all.iter().map(bns::text).collect();
    let place = |item: &String| At {
        line,
        item: item.clone(),
    };
    let places: Vec<_> = operators.iter().map(place).collect();
    let (info, own) = in_space(&places, "the operators")?;
    let made = MagneticOperations { operators, cause };
    Ok(Some((own.group, info.hm_symbol, made)))
}

/// `SHUB P2_1'/c :: -a-c,a,-b;3/4,0,0`, the axes of the file by the standard ones.
fn named_operators(line: &Statement) -> Result<Vec<Element>, Issue> {
    let (symbol, setting) = symbol_and_axes(line);
    let named = || bns::named(&symbol).map(|own| own.elements);
    let standard = bns::elements(&symbol).or_else(named).ok_or_else(|| {
        line.refuse(format!(
            "{symbol} is neither a symbol of a magnetic space group nor its BNS number; write the \
             operators of the group in lines Genr; `braggfit magnetic-group` prints those of a BNS or \
             OG number"
        ))
    })?;
    let Some(setting) = setting else {
        return Ok(standard);
    };
    let own = bns::Setting::parse_reversed(&setting)
        .ok_or_else(|| line.refuse(format!("{setting:?} is not axes and an origin")))?;
    own.of(&standard).map_err(|reason| line.refuse(reason))
}

fn symbol_and_axes(line: &Statement) -> (String, Option<String>) {
    let text = line.words.join(" ");
    match text.split_once("::") {
        Some((symbol, setting)) => (symbol.trim().to_owned(), Some(setting.trim().to_owned())),
        None => (text.trim().to_owned(), None),
    }
}

/// The symbol of Belov, Neronova and Smirnova of a group that is given by another name.
fn other_name(line: &Statement) -> Option<String> {
    let (symbol, _) = symbol_and_axes(line);
    if bns::elements(&symbol).is_some() {
        return None;
    }
    let own = bns::named(&symbol)?.symbol;
    Some(format!(
        "{symbol} is {own} of Belov, Neronova and Smirnova; its operators are written for the \
         standard axes of that symbol, which the cell has to follow"
    ))
}

fn operators(block: &Block) -> Vec<At<String>> {
    let mut all = Vec::new();
    for line in block.lines() {
        if matches!(line.keyword.as_str(), "GEN" | "GENR" | "SYMM" | "GENLIST") {
            let text = line.words.concat().to_lowercase();
            let own = text.split(';').filter(|text| !text.is_empty());
            all.extend(own.map(|text| At {
                line: line.line,
                item: text.to_owned(),
            }));
        }
    }
    all
}

type Modulated = (
    SpaceGroup,
    String,
    Option<MagneticOperations>,
    Option<(Waves, Vec<[f64; 3]>)>,
);

/// The average group with its symbol, or its operators where it has none, and the waves unless
/// all satellites are left out, of a group given by operators on x, y, z, t, u and v.
fn superspace(block: &Block) -> Result<Option<Modulated>, Issue> {
    let is_symbol = |line: &Statement| matches!(line.keyword.as_str(), "SPGR" | "SPACEG" | "HALL");
    if block.lines().any(is_symbol) {
        return Ok(None);
    }
    let named = block
        .lines()
        .find(|line| matches!(line.keyword.as_str(), "SSG" | "SUPER"));
    let mut generators = operators(block);
    let Some(first) = named
        .map(|line| line.line)
        .or(generators.first().map(|own| own.line))
    else {
        return Ok(None);
    };
    let refuse = |reason: &str| Issue::new(first, "operators", reason);
    let count = |keyword: &str| -> Result<Option<Vec<f64>>, Issue> {
        block.line(keyword).map(|line| every(line, 0)).transpose()
    };
    let waves = match count("NKVECT")?.as_deref() {
        Some([1.0, ..]) => 1,
        Some([2.0, ..]) => 2,
        Some([3.0, ..]) => 3,
        _ => {
            return Err(refuse(
                "only those of a superspace group with one to three waves are converted",
            ));
        }
    };
    let all_of = |keyword: &'static str| block.lines().filter(move |line| line.keyword == keyword);
    let mut vectors: Vec<[f64; 3]> = Vec::new();
    for line in all_of("KVECT") {
        vectors.push(line.numbers(0, "kx ky kz")?);
    }
    let Some(line) = block.line("KVECT").filter(|_| vectors.len() == waves) else {
        return Err(refuse("needs one line KVECT for each wave"));
    };
    if let Some(line) = named {
        if !generators.is_empty() {
            return Err(line.refuse("a symbol beside operators says the group twice"));
        }
        let place = |item: String| At {
            line: line.line,
            item,
        };
        if waves > 1 {
            return Err(line.refuse("the symbol is read with one wave; write the operators"));
        }
        let own = bns::superspace(&line.words.concat(), vectors[0]);
        let own = own.map_err(|reason| line.refuse(reason))?;
        generators = own.into_iter().map(place).collect();
    }
    let satellites = satellites(block, waves)?;
    let group = Superspace {
        generators,
        kinds: At {
            line: first,
            item: String::new(),
        },
        harmonics: Vec::new(),
        orders: vec![
            At {
                line: first,
                item: 1
            };
            waves
        ],
        limits: Vec::new(),
    };
    let all = members(&group)?;
    let (satellites, only) = of_kind(block, satellites, &all)?;
    let (triclinic, own) = average(&group, "the operators")?;
    let (average, symbol, operators) = match standard(&own.group) {
        Some(info) => (info.space_group, info.hm_symbol, None),
        None => {
            let given = MagneticOperations {
                operators: (group.generators.iter())
                    .map(|own| own.item.clone())
                    .collect(),
                cause: Cause::Nuclear,
            };
            (own.group, triclinic.hm_symbol, Some(given))
        }
    };
    if satellites.is_empty() {
        return Ok(Some((average, symbol, operators, None)));
    }
    let keeps = |o: &Operation| {
        (vectors.iter().zip(&o.extra)).all(|(vector, own)| {
            (0..3).all(|j| {
                let turned = (0..3).map(|i| vector[i] * f64::from(o.rotation[i][j]));
                let wanted = (own.waves.iter().zip(&vectors)).map(|(n, k)| f64::from(*n) * k[j]);
                let moved = turned.sum::<f64>() - wanted.sum::<f64>();
                (moved - moved.round()).abs() < 1.0e-4
            })
        })
    };
    if !all.iter().all(keeps) {
        return Err(line.refuse("the operators make another wave of it"));
    }
    let free = wave_directions(&all, waves);
    let moves = |direction: &[f64], i: usize| direction[i].abs() > 1.0e-9;
    let waves = Waves {
        satellites,
        only,
        generators: group.generators,
        is_still: (0..3 * waves)
            .map(|i| !free.iter().any(|(_, own)| moves(own, i)))
            .collect(),
        is_tied: (0..3 * waves)
            .map(|i| {
                let others = |own: &[f64]| (0..own.len()).any(|j| j != i && moves(own, j));
                (free.iter()).any(|(_, own)| moves(own, i) && others(own))
            })
            .collect(),
    };
    Ok(Some((average, symbol, operators, Some((waves, vectors)))))
}

/// The satellites that `Reflections` and `Pawley_Only` leave, and the part of the reflections that is
/// fitted. An operation that reverses time and shifts the waves alone, by half a period, leaves
/// moments the satellites of an odd order and the nuclei all others.
fn of_kind(
    block: &Block,
    mut satellites: Vec<Vec<i32>>,
    all: &[Operation],
) -> Result<(Vec<Vec<i32>>, Option<Part>), Issue> {
    let is_whole = |shift: f64| (shift - shift.round()).abs() < 1.0e-6;
    let stays = |o: &Operation| o.translation.iter().all(|t| is_whole(*t));
    let halving = all.iter().find(|o| {
        let is_same = (0..3).all(|i| (0..3).all(|j| o.rotation[i][j] == i32::from(i == j)));
        let is_wave = |(w, own): (usize, &crate::magnetic::Fourth)| {
            own.index == [0; 3]
                && (own.waves.iter().enumerate()).all(|(v, n)| *n == i32::from(v == w))
        };
        o.reverses_time && is_same && stays(o) && o.extra.iter().enumerate().all(is_wave)
    });
    let mut only = None;
    for line in block.lines() {
        let is_fit = line.keyword == "PAWLEY_ONLY";
        if !is_fit && line.keyword != "REFLECTIONS" {
            continue;
        }
        let kind = line.word(0, "which reflections")?.to_uppercase();
        let wants_moments = match kind.as_str() {
            "MAGNETIC" => true,
            "NUCLEAR" => false,
            _ => continue,
        };
        let Some(halving) = halving else {
            let is_plain = all.iter().all(|o| !o.reverses_time && stays(o));
            if !is_plain {
                let reason = "nuclear and magnetic reflections are told apart where an operation \
                              reverses time and shifts the waves alone";
                return Err(line.refuse(reason));
            }
            if is_fit && wants_moments {
                return Err(line.refuse("this phase has none of them"));
            }
            continue;
        };
        let is_wanted = |orders: &Vec<i32>| {
            let shifts = orders.iter().zip(&halving.extra);
            let shift: f64 = shifts.map(|(n, own)| f64::from(*n) * own.translation).sum();
            is_whole(shift) != wants_moments
        };
        if wants_moments && !satellites.iter().any(is_wanted) {
            return Err(line.refuse("this phase has none of them"));
        }
        if wants_moments {
            only = Some(Part::Satellites);
        }
        if is_fit && block.line("FIXED_INTENSITIES").is_some() {
            let wanted = satellites.iter().filter(|own| is_wanted(own)).count();
            if wanted == 0 {
                only = Some(Part::Main);
            } else if wanted < satellites.len() || !wants_moments {
                let reason = "beside fixed intensities the satellites need to be of one kind";
                return Err(line.refuse(reason));
            }
        } else {
            satellites.retain(is_wanted);
        }
    }
    Ok((satellites, only))
}

/// Those of the lines `Q_COEFF`, or all up to `SATELLITES` times each wave vector; of a satellite and
/// its opposite the one whose first number other than 0 is positive.
fn satellites(block: &Block, waves: usize) -> Result<Vec<Vec<i32>>, Issue> {
    let read = |line: &Statement| -> Result<Vec<i32>, Issue> {
        let own = (0..waves).map(|i| {
            let value = line.number(i, "a number for each wave")?;
            if value.fract() != 0.0 || value.abs() > 12.0 {
                return Err(line.refuse("satellites up to an order from 0 to 12 are converted"));
            }
            Ok(value as i32)
        });
        own.collect()
    };
    let limit = block.line("MMAX").or(block.line("SATELLITES"));
    let mut made: Vec<Vec<i32>> = Vec::new();
    let mut own = Vec::new();
    match limit {
        Some(line) => {
            let most = read(line)?;
            if most.iter().any(|n| *n < 0) || most.iter().sum::<i32>() > 12 {
                return Err(line.refuse("satellites up to an order from 0 to 12 are converted"));
            }
            own.push(Vec::new());
            for n in most {
                let longer = |start: Vec<i32>| {
                    (-n..=n).map(move |next| start.iter().copied().chain([next]).collect())
                };
                own = own.into_iter().flat_map(longer).collect();
            }
            own.sort_by_key(|orders| orders.iter().map(|n| n.abs()).sum::<i32>());
        }
        None => {
            for line in block.lines().filter(|line| line.keyword == "Q_COEFF") {
                own.push(read(line)?);
            }
        }
    }
    for orders in own {
        let Some(first) = orders.iter().find(|n| **n != 0) else {
            continue;
        };
        let upright: Vec<i32> = orders.iter().map(|n| n * first.signum()).collect();
        if !made.contains(&upright) {
            made.push(upright);
        }
    }
    Ok(made)
}

fn named_group(block: &Block) -> Result<(SpaceGroup, String), Issue> {
    let group = symmetry(block)?.ok_or_else(|| {
        Issue::new(
            block.head.line,
            "Spgr",
            "missing: the space group makes the reflections",
        )
    })?;
    let line = block
        .lines()
        .find(|line| matches!(line.keyword.as_str(), "SPGR" | "SPACEG" | "HALL"));
    let line = line.expect("the group has been read from it");
    let written = line.words.join(" ");
    let other = match (line.keyword.as_str(), written.parse()) {
        ("HALL", _) => space_group_by_hall_symbol(&written).ok(),
        (_, Ok(number)) => space_group_by_number(number).ok(),
        _ => return Ok((group, written)),
    };
    let other = other.expect("the group has been read from it");
    // The control file has the symbol alone.
    match space_group(&other.hm_symbol) {
        Some(same) if same.hall_symbol == other.hall_symbol => Ok((group, other.hm_symbol)),
        _ => Err(line.refuse("give the symbol of the space group")),
    }
}

fn held(
    line: &Statement,
    name: &str,
    text: &str,
    waves: Option<&[[f64; 3]]>,
) -> Result<Vec<Held>, Issue> {
    let mut all = Vec::new();
    for own in statements(text) {
        let odd =
            |issue: Issue| line.refuse(format!("{name}, line {}: {}", own.line, issue.reason));
        let mut hkl: [f64; 3] = own.numbers(0, "h k l I").map_err(odd)?;
        let waves = waves.unwrap_or_default();
        for (n, wave) in waves.iter().enumerate() {
            let order = own.number(3 + n, "h k l, an order for each wave, I");
            let order = order.map_err(odd)?;
            for (value, own) in hkl.iter_mut().zip(wave) {
                *value += order * own;
            }
        }
        let area = own.number(3 + waves.len(), "I").map_err(odd)?;
        all.push(Held { hkl, area });
    }
    Ok(all)
}

const CLASSES: [(&str, i32); 14] = [
    ("-1", 1),
    ("2/M", 2),
    ("MMM", 3),
    ("4/M", 4),
    ("4/MMM", 5),
    ("-3 R", 6),
    ("-3M R", 7),
    ("-3", 8),
    ("-3M1", 9),
    ("-31M", 10),
    ("6/M", 11),
    ("6/MMM", 12),
    ("M-3", 13),
    ("M-3M", 14),
];

/// Sets of reflections that one rule holds: |h| < 100 everywhere.
const SETS: [(&str, [f64; 5]); 4] = [
    ("HKL_HODD", [1.0, 0.0, 0.0, 2.0, 1.0]),
    ("H00", [0.0, 1.0, 100.0, 0.0, 0.0]),
    ("0K0", [1.0, 0.0, 100.0, 0.0, 0.0]),
    ("00L", [1.0, 100.0, 0.0, 0.0, 0.0]),
];

/// Planes without the two rows of `SETS` along their axes.
const PLANES: [(&str, [usize; 2], [f64; 5]); 3] = [
    ("HK0", [1, 2], [0.0, 0.0, 1.0, 0.0, 0.0]),
    ("H0L", [1, 3], [0.0, 1.0, 0.0, 0.0, 0.0]),
    ("0KL", [2, 3], [1.0, 0.0, 0.0, 0.0, 0.0]),
];

fn holds([n1, n2, n3, modulus, remainder]: [f64; 5], [h, k, l]: [f64; 3]) -> bool {
    let rest = n1 * h + n2 * k + n3 * l - remainder;
    rest == 0.0 || (modulus != 0.0 && rest % modulus == 0.0)
}

/// The rules in the order of their numbers, with those that a plane needs before it.
fn in_order(line: &Statement, own: &[Set], crystal: &Crystal) -> Result<Shape, Issue> {
    // 0 = 1, which never holds.
    const NEVER: [f64; 5] = [0.0, 0.0, 0.0, 0.0, 1.0];
    let mut satellites = None;
    let mut rules: Vec<([f64; 5], Option<usize>)> = Vec::new();
    for (i, set) in own.iter().enumerate() {
        match *set {
            Set::Satellites if satellites.is_some() => return Err(line.refuse("SATEL twice")),
            Set::Satellites => {
                satellites = Some(rules.len());
                rules.push((NEVER, Some(i + 1)));
            }
            Set::Rule(rule) => rules.push((rule, Some(i + 1))),
            Set::Plane(rows, rule) => {
                for row in rows {
                    let (name, along) = SETS[row];
                    let is_met = |n: i32| {
                        let hkl = std::array::from_fn(|e| f64::from(n * i32::from(e == row - 1)));
                        own[i + 1..].iter().any(|set| match *set {
                            Set::Rule(rule) => holds(rule, hkl),
                            Set::Plane(..) => false,
                            Set::Satellites => true,
                        })
                    };
                    if (1..=60).any(|n| is_met(n) || is_met(-n)) {
                        let reason = format!("{name} by a rule behind that of a plane with it");
                        return Err(line.refuse(reason));
                    }
                    rules.push((along, None));
                }
                rules.push((rule, Some(i + 1)));
            }
        }
    }
    let is_split = rules.iter().any(|rule| crystal.is_split_by(rule.0));
    if is_split && !crystal.is_listed_alike() {
        let reason = "a rule for some of the equivalent reflections: the program asks it of \
                      another one of them than the refinement program in this Laue class";
        return Err(line.refuse(reason));
    }
    if rules.len() == 1 {
        // One rule alone has no number in the control file.
        rules.push((NEVER, None));
    }
    if own.is_empty() {
        return Err(line.refuse("a rule with its size is missing"));
    }
    Ok(Shape::Rules {
        own: rules,
        satellites,
    })
}

enum Set {
    Rule([f64; 5]),
    /// Places in `SETS`, and the plane.
    Plane([usize; 2], [f64; 5]),
    Satellites,
}

const ACROSS: &str = "the program measures these harmonics from an axis across that of the \
                      crystal, so that reflections alike by symmetry differ; only the first is \
                      converted";

/// `model [Axis a b c] [Gauss_Fract x] p1 p2 …`
fn directed(line: &Statement, crystal: &Crystal) -> Result<(Size, f64, Vec<f64>), Issue> {
    let kind = line.word(0, "the model")?.to_uppercase();
    let mut axis = None;
    let mut gaussian = 0.0;
    let mut values = Vec::new();
    let mut rules = Vec::new();
    let is_ruled = matches!(kind.as_str(), "CONDIT_HKL" | "HKL");
    let mut next = 1;
    while let Some(word) = line.words.get(next) {
        match word.to_uppercase().as_str() {
            "AXIS" => {
                axis = Some(line.numbers(next + 1, "the axis")?);
                next += 4;
            }
            "GAUSS_FRACT" => {
                gaussian = line.number(next + 1, "the fraction")?;
                next += 2;
            }
            "LAUE" => return Err(line.refuse("the Laue class is that of the group")),
            name if is_ruled => {
                let own = SETS.iter().find(|set| set.0 == name);
                let own = own.map(|set| Set::Rule(set.1)).or_else(|| {
                    let plane = PLANES.iter().find(|plane| plane.0 == name);
                    plane.map(|plane| Set::Plane(plane.1, plane.2))
                });
                let own = own.or_else(|| (name == "SATEL").then_some(Set::Satellites));
                let (rule, words) = match own {
                    Some(set) => (set, 1),
                    None if name.parse::<f64>().is_ok() => {
                        (Set::Rule(line.numbers(next, "a rule")?), 5)
                    }
                    None => {
                        let reason = format!("{name}: the program knows no such reflections");
                        return Err(line.refuse(reason));
                    }
                };
                next += words;
                rules.push(rule);
                values.push(line.number(next, "the size of a rule")?);
                next += 1;
            }
            _ => {
                values.push(line.number(next, "a size")?);
                next += 1;
            }
        }
    }
    if !(0.0..=1.0).contains(&gaussian) {
        return Err(line.refuse("its fraction is not between 0 and 1"));
    }
    let axis = || axis.ok_or_else(|| line.refuse("give the axis behind `Axis`"));
    let (shape, count) = match kind.as_str() {
        "QUADRATIC_FORM" => (Shape::Quadratic, 6),
        "PLATELET" => (Shape::Platelet(axis()?), 1),
        "NEEDLE" => (Shape::Needle(axis()?), 1),
        "CONDIT_HKL" | "HKL" => {
            // The widths of the satellites alone have no Gaussian share.
            let shape = match rules[..] {
                [Set::Satellites] if gaussian == 0.0 => Shape::Satellites,
                _ => in_order(line, &rules, crystal)?,
            };
            (shape, 15)
        }
        "SPHERICAL_HARMONICS" => {
            let mut own = [15, 17, 18, 22].into_iter();
            let model = own.find(|model| crystal.is_of(*model));
            match model {
                Some(15) => (Shape::Harmonics(15), 9),
                Some(17) => (Shape::Harmonics(17), 3),
                Some(model) => (Shape::Harmonics(model), 6),
                None => (Shape::Harmonics(22), 1),
            }
        }
        _ => return Err(line.refuse(format!("{kind}: this model is not converted"))),
    };
    if values.len() > count {
        if matches!(shape, Shape::Harmonics(22)) && count == 1 {
            return Err(line.refuse(ACROSS));
        }
        return Err(line.refuse(format!("more than the {count} sizes of the model")));
    }
    let all = match (&shape, count) {
        (Shape::Quadratic, _) => 6,
        // The fourth is not converted, but `ANIS_SIZE` frees it too.
        (Shape::Harmonics(17), _) => 4,
        (Shape::Harmonics(_), 1) => 2,
        (Shape::Harmonics(_), _) => count,
        _ => values.len(),
    };
    values.resize(all, 0.0);
    let size = Size {
        line: line.line,
        shape,
    };
    Ok((size, gaussian, values))
}

/// `model [Laue "class"] [Axis a b c] [Lorentz_Fract z] p1 p2 …`
fn strained(line: &Statement, symbol: &str) -> Result<(Strain, f64, Vec<f64>), Issue> {
    let kind = line.word(0, "the model")?.to_uppercase();
    let is_axial = kind == "UNIAXIAL_STRAIN";
    let mut model = None;
    let mut lorentzian = 0.0;
    let mut next = 1;
    let mut values = Vec::new();
    while let Some(word) = line.words.get(next) {
        next += 1;
        match word.to_uppercase().as_str() {
            "LAUE" => {
                let mut class = String::new();
                while let Some(word) = line.words.get(next) {
                    next += 1;
                    write!(class, " {word}").expect("a string takes it");
                    if class.matches('"').count() != 1 {
                        break;
                    }
                }
                let class = class.replace('"', "").trim().to_uppercase();
                let own = CLASSES.iter().find(|(name, _)| *name == class);
                let own = own.ok_or_else(|| line.refuse(format!("{class}: no Laue class")))?;
                model = Some(own.1);
            }
            "LORENTZ_FRACT" => {
                lorentzian = line.number(next, "the fraction")?;
                next += 1;
            }
            "AXIS" if is_axial => {}
            "AXIS" => return Err(line.refuse("this model has no axis")),
            _ => values.push(line.number(next - 1, "a coefficient")?),
        }
    }
    let limited = |values: Vec<f64>, count: usize| {
        if values.len() > count {
            let reason = format!("more than the {count} coefficients of its Laue class");
            return Err(line.refuse(reason));
        }
        Ok(values
            .into_iter()
            .chain(std::iter::repeat(0.0))
            .take(count)
            .collect::<Vec<f64>>())
    };
    if is_axial {
        let [a, b, c, own @ ..] = values.as_slice() else {
            return Err(line.refuse("give the axis, a b c, and the strain"));
        };
        let strain = Strain {
            line: line.line,
            law: Law::Axial([*a, *b, *c]),
            model: 7,
            count: 1,
        };
        return Ok((strain, lorentzian, limited(own.to_vec(), 1)?));
    }
    let law = match kind.as_str() {
        "QUARTIC_FORM" => Law::Quartic,
        "SPHERICAL_HARMONICS" => Law::Harmonics,
        _ => return Err(line.refuse(format!("{kind}: this model is not converted"))),
    };
    let of_group = || {
        let number = space_group(symbol)?.number;
        Some(match number {
            1..=2 => 1,
            3..=15 => 2,
            16..=74 => 3,
            75..=88 => 4,
            89..=142 => 5,
            146 | 148 => 6,
            143..=147 => 8,
            168..=176 => 11,
            177..=194 => 12,
            195..=206 => 13,
            207..=230 => 14,
            _ => return None,
        })
    };
    let model = model.or_else(of_group);
    let model = model.ok_or_else(|| line.refuse("give the Laue class behind `Laue`"))?;
    let count = match (law, model) {
        (Law::Harmonics, 7 | 8) => {
            return Err(line.refuse("the program takes no harmonics of a strain for this class"));
        }
        (Law::Harmonics, 13 | 14) => {
            let reason = "the program does not calculate with harmonics of the strain of a cubic \
                          crystal; `harmonic_strain` of a project does";
            return Err(line.refuse(reason));
        }
        (Law::Harmonics, _) => harmonic_counts(model).iter().sum(),
        _ => quartic_terms(model).expect("a class of the table"),
    };
    let strain = Strain {
        line: line.line,
        law,
        model,
        count,
    };
    Ok((strain, lorentzian, limited(values, count)?))
}

/// Numbers in the lines of the control file for a strain model of `Str` 4.
fn harmonic_counts(model: i32) -> &'static [usize] {
    match model {
        1 => &[5, 1],
        2 => &[5, 4],
        3 => &[6],
        4 => &[4, 4],
        5 | 11 => &[4, 2],
        6 | 12 => &[4, 1],
        _ => &[4, 3],
    }
}

/// The single parameters behind a name of a command.
fn single_names(name: &str, is_timed: bool) -> Vec<String> {
    let list = |names: &[&str]| names.iter().map(|&name| name.to_owned()).collect();
    match name {
        "ZERO_SY" => list(&SHIFTS),
        "D2TOF" => list(&TIMES),
        "DTT" => list(&TIMES[1..]),
        "UVW" => list(&WIDTHS[..3]),
        "UVWX" => list(&WIDTHS[..4]),
        "UVWXY" => list(&WIDTHS[..5]),
        "UVWXYG" => list(&WIDTHS),
        "ETA" => list(&["ETA0", "ETAX"]),
        "SD_SL" | "SL_SD" | "SL_DL" => list(&["SL", "SD"]),
        "ASYM" | "B_ASYMM" => list(&ASYMMETRY),
        "SPVL" => list(&LEFT),
        "SPVR" => list(&RIGHT),
        "SIG" => list(&SIGMAS),
        "GAM" => list(&GAMMAS),
        "ALPHA" if is_timed => list(&RISES),
        "BETA" if is_timed => list(&FALLS),
        "PH_ZERO" => list(&["PHZERO"]),
        "PH_SYCOS" => list(&["PHSYCOS"]),
        "PH_SYSIN" => list(&["PHSYSIN"]),
        "BCKPV" => list(&PEAK),
        "BCKSPV" => list(&SPLIT_PEAK),
        "ANIS_SIZE" => (1..=15).map(|i| format!("SIZ{i}")).collect(),
        "ANIS_STRAIN" => (1..=15).map(|i| format!("STR{i}")).collect(),
        _ => vec![name.to_owned()],
    }
}

/// `target = a * source + b`
fn relation(line: &Statement) -> Option<(String, f64, String, f64)> {
    let text = line.words.concat().to_uppercase();
    let (target, right) = text.split_once('=')?;
    let (factor, right) = match right.split_once('*') {
        Some((factor, right)) => (value(factor)?, right),
        None => (1.0, right),
    };
    let end = right.find(|c: char| !c.is_ascii_alphanumeric() && c != '_');
    let (source, rest) = right.split_at(end.unwrap_or(right.len()));
    let added = match rest.strip_prefix('+').unwrap_or(rest) {
        "" => 0.0,
        rest => value(rest)?,
    };
    let is_whole = !target.is_empty() && !source.is_empty();
    is_whole.then(|| (target.to_owned(), factor, source.to_owned(), added))
}

/// Where a command stands.
#[derive(Clone, Copy)]
enum Scope {
    Pattern(usize),
    Phase(usize),
}

impl<'a> Maker<'a> {
    fn commands(&mut self, block: &Block<'a>) -> Result<(), Issue> {
        for item in &block.items {
            let own = match item {
                Item::Line(line) => {
                    return Err(line.refuse("not in the block of a pattern or phase"));
                }
                Item::Block(own) => own,
            };
            let is_same = |block: &Block| block.name.eq_ignore_ascii_case(own.name);
            let scope = match own.kind.as_str() {
                "PATTERN" => self
                    .patterns
                    .iter()
                    .position(|p| is_same(p.block))
                    .map(Scope::Pattern),
                "PHASE" => self
                    .phases
                    .iter()
                    .position(|p| is_same(p.block))
                    .map(Scope::Phase),
                _ => return Err(own.head.refuse("neither a pattern nor a phase")),
            };
            let scope = scope.ok_or_else(|| own.head.refuse("there is none of this name"))?;
            for line in own.lines() {
                self.command(line, scope)?;
            }
        }
        Ok(())
    }

    /// What a name of one parameter stands for here.
    fn keys(&self, name: &str, scope: Scope) -> Vec<Key> {
        let places: Vec<Place> = match scope {
            Scope::Pattern(p) => {
                let phases = (0..self.phases.len()).map(|index| Place::Both(index, p));
                std::iter::once(Place::Pattern(p)).chain(phases).collect()
            }
            Scope::Phase(index) => {
                let patterns = self.phases[index].patterns.iter();
                patterns.map(|&p| Place::Both(index, p)).collect()
            }
        };
        let of = |stem: &str| -> Vec<String> {
            let stem = format!("{stem}_");
            let names = self.model.values.keys().map(|key| &key.1);
            let own = names.filter(|name| name.starts_with(&stem)).cloned();
            own.collect()
        };
        let names = match name {
            "SPOS" | "SGAU" | "SLOR" | "SGAUR" | "SLORR" => of(name),
            _ if PEAK.contains(&name) || SPLIT_PEAK.contains(&name) => of(name),
            _ => vec![name.to_owned()],
        };
        let keys = places
            .iter()
            .flat_map(|&place| names.iter().map(move |name| (place, name.clone())));
        let waves = (places.iter())
            .filter_map(|place| match place {
                Place::Both(index, _) if WAVE.contains(&name) => Some(Place::Cell(*index)),
                _ => None,
            })
            .map(|place| (place, name.to_owned()));
        let mut keys: Vec<Key> = keys
            .chain(waves)
            .filter(|key| self.model.values.contains_key(key))
            .collect();
        keys.sort();
        keys.dedup();
        keys
    }

    fn named(&self, line: &Statement, name: &str, scope: Scope) -> Result<Vec<Vec<Key>>, Issue> {
        let is_timed = match scope {
            Scope::Pattern(p) => self.patterns[p].profile.is_timed(),
            Scope::Phase(_) => false,
        };
        let singles = single_names(name, is_timed);
        let all = singles.iter().map(|name| self.keys(name, scope));
        let all: Vec<Vec<Key>> = all.filter(|keys| !keys.is_empty()).collect();
        let needed = if matches!(name, "ANIS_STRAIN" | "ANIS_SIZE") {
            1
        } else {
            singles.len()
        };
        if all.len() < needed {
            return Err(line.refuse(format!("{name}: no such parameter here")));
        }
        Ok(all)
    }

    fn command(&mut self, line: &Statement, scope: Scope) -> Result<(), Issue> {
        let words: Vec<String> = line.words.iter().map(|word| word.to_uppercase()).collect();
        match line.keyword.as_str() {
            "VARY" | "FIX" => {
                for name in &words {
                    if name.starts_with('K') {
                        self.wave(line, name, scope)?;
                        continue;
                    }
                    if let Scope::Phase(index) = scope
                        && let Some(entries) = edges(name)
                    {
                        self.cell(index, &entries, line.keyword == "VARY");
                        continue;
                    }
                    for keys in self.named(line, name, scope)? {
                        if line.keyword == "VARY" {
                            let is_of_phases =
                                matches!(scope, Scope::Pattern(_)) && !name.starts_with("BCK");
                            self.model.free(&keys, is_of_phases);
                        } else {
                            for key in keys {
                                self.model.codes.remove(&key);
                            }
                        }
                    }
                }
            }
            "TIE" | "EQUAL" => {
                let mut all = Vec::new();
                for name in &words {
                    all.extend(self.named(line, name, scope)?);
                }
                if all.iter().all(|keys| keys.len() == 1) {
                    self.model.tie(&all.concat());
                } else {
                    for keys in all {
                        self.model.tie(&keys);
                    }
                }
            }
            "LIMITS" => {
                let Some(count) = words.len().checked_sub(2).filter(|count| *count > 0) else {
                    return Err(line.refuse("needs parameters, a lower and an upper limit"));
                };
                let ends = [line.number(count, "low")?, line.number(count + 1, "high")?];
                if ends[0] >= ends[1] {
                    return Err(line.refuse("the lower limit is not below the upper"));
                }
                for name in &words[..count] {
                    for key in self.named(line, name, scope)?.concat() {
                        let value = self.model.values.get_mut(&key).expect("a key of the model");
                        *value = value.clamp(ends[0], ends[1]);
                        self.model.limits.push((line.line, key, ends));
                    }
                }
            }
            "CONSTRAIN" => {
                let odd = || line.refuse("is not `target = a * source + b`");
                let (target, factor, source, added) = relation(line).ok_or_else(odd)?;
                let targets = self.named(line, &target, scope)?.concat();
                let sources = self.named(line, &source, scope)?.concat();
                if targets.len() != sources.len() {
                    return Err(line.refuse("the two do not stand for as many parameters"));
                }
                for (target, source) in targets.into_iter().zip(sources) {
                    self.model.free(std::slice::from_ref(&source), false);
                    let (number, own) = self.model.codes[&source];
                    let value = factor * self.model.values[&source] + added;
                    self.model.values.insert(target.clone(), value);
                    self.model.codes.insert(target, (number, own * factor));
                }
            }
            _ => return Err(line.refuse("not known in COMMANDS")),
        }
        Ok(())
    }

    /// `VARY` or `FIX` of the wave vectors: the program knows a component only in all of them.
    fn wave(&mut self, line: &Statement, name: &str, scope: Scope) -> Result<(), Issue> {
        let own = match scope {
            Scope::Phase(index) => (self.phases[index].waves.as_ref()).map(|waves| (index, waves)),
            Scope::Pattern(_) => None,
        };
        let Some((index, waves)) = own else {
            return Err(line.refuse(format!("{name}: no such parameter here")));
        };
        let named: Vec<usize> = match (name, WAVE.iter().position(|own| *own == name)) {
            ("KVECT", _) => vec![0, 1, 2],
            (_, Some(i)) => vec![i],
            _ => {
                let reason = "KVECT, KX, KY and KZ stand for all wave vectors of the phase";
                return Err(line.refuse(format!("{name}: {reason}")));
            }
        };
        let named = (0..waves.is_still.len()).filter(|i| named.contains(&(i % 3)));
        // The program leaves alone what the group holds.
        let named = named.filter(|&i| !waves.is_still[i]);
        let named: Vec<usize> = named.collect();
        if line.keyword == "VARY" && named.iter().any(|&i| waves.is_tied[i]) {
            let reason = "components of the wave vectors that the group ties to each other move \
                          together here, and each by itself in the program";
            self.made.notes.push(line.refuse(reason));
        }
        for key in named
            .iter()
            .map(|&i| (Place::Cell(index), WAVES[i / 3][i % 3].to_owned()))
        {
            if line.keyword == "VARY" {
                self.model.free(&[key], false);
            } else {
                self.model.codes.remove(&key);
            }
        }
        Ok(())
    }

    fn cell(&mut self, index: usize, entries: &[usize], is_free: bool) {
        let slopes = &self.phases[index].slopes;
        let own = slopes
            .iter()
            .enumerate()
            .filter(|(_, slope)| entries.iter().any(|&e| slope[e] != 0.0));
        let keys: Vec<Key> = own
            .map(|(i, _)| (Place::Cell(index), i.to_string()))
            .collect();
        if is_free {
            self.model.free(&keys, false);
        } else {
            for key in keys {
                self.model.codes.remove(&key);
            }
        }
    }
}

fn edges(name: &str) -> Option<Vec<usize>> {
    if name == "CELL" {
        return Some((0..6).collect());
    }
    Some(vec![EDGES.iter().position(|edge| *edge == name)?])
}

fn number(value: f64) -> String {
    if value == 0.0 || (1.0e-4..1.0e7).contains(&value.abs()) {
        format!("{value}")
    } else {
        format!("{value:e}")
    }
}

/// Values and codes of a line of the control file.
#[derive(Default)]
struct Row {
    values: Vec<f64>,
    codes: Vec<f64>,
}

impl Row {
    fn add(&mut self, value: f64, code: f64) {
        self.values.push(value);
        self.codes.push(code);
    }

    fn fixed(&mut self, values: &[f64]) {
        for value in values {
            self.add(*value, 0.0);
        }
    }

    fn joined(numbers: &[f64]) -> String {
        numbers
            .iter()
            .map(|v| number(*v))
            .collect::<Vec<_>>()
            .join(" ")
    }

    fn pairs(&self) -> String {
        let pairs = self.values.iter().zip(&self.codes);
        let pairs = pairs.map(|(value, code)| format!("{} {}", number(*value), number(*code)));
        pairs.collect::<Vec<_>>().join(" ")
    }
}

/// Limits of a variable, by how far it may move from its start.
struct Limited {
    line: usize,
    number: usize,
    /// None where values that move one to one with it start apart.
    start: Option<f64>,
    moves: [f64; 2],
}

impl Maker<'_> {
    fn push(&mut self, line: usize, text: impl AsRef<str>) {
        self.made.text.push_str(text.as_ref());
        self.made.text.push('\n');
        self.made.lines.push(line);
    }

    fn rows(&mut self, line: usize, row: &Row) {
        self.push(line, Row::joined(&row.values));
        self.push(line, Row::joined(&row.codes));
    }

    /// The number the file has for a variable; those that nothing refers to have none.
    fn numbered(&mut self) {
        // A codeword has room for factors below 10 alone; what counts is how they compare.
        let mut largest: BTreeMap<usize, f64> = BTreeMap::new();
        for (number, factor) in self.model.codes.values() {
            let own = largest.entry(*number).or_insert(*factor);
            if factor.abs() > own.abs() {
                *own = *factor;
            }
        }
        let mut order = BTreeMap::new();
        for (number, factor) in self.model.codes.values_mut() {
            if largest[number].abs() >= 10.0 {
                *factor /= largest[number];
            }
            let next = order.len() + 1;
            *number = *order.entry(*number).or_insert(next);
        }
        self.model.variables = order.len();
    }

    fn code(&self, place: Place, name: &str) -> f64 {
        let own = self.model.code(place, name);
        own.map_or(0.0, |(number, factor)| {
            (10.0 * number as f64 + factor.abs()).copysign(factor)
        })
    }

    fn row(&self, place: Place, names: &[&str]) -> Row {
        let mut row = Row::default();
        for name in names {
            row.add(self.model.value(place, name), self.code(place, name));
        }
        row
    }

    /// The program counts directions from c and a*, the control file from others by the model.
    fn harmonics(&mut self) -> Result<(), Issue> {
        for index in 0..self.phases.len() {
            for (p, size) in self.phases[index].sizes.clone() {
                let Shape::Harmonics(model) = size.shape else {
                    continue;
                };
                let place = Place::Both(index, p);
                let refuse = |reason: &str| Err(Issue::new(size.line, "Aniso_SIZE", reason));
                let is_free = |maker: &Self, i: usize| maker.code(place, &format!("SIZ{i}")) != 0.0;
                let crystal = Crystal::new(&self.phases[index].group, self.phases[index].cell);
                if model == 17 && is_free(self, 4) {
                    return refuse(
                        "the fourth is not a harmonic of a cubic crystal; refine the others by name",
                    );
                }
                if !crystal.is_of(model) {
                    if (2..=15).any(|i| is_free(self, i)) {
                        return refuse(ACROSS);
                    }
                    continue;
                }
                let turned = self.turned(place, "SIZ", crystal.counted_from_c(model));
                turned.or_else(|reason| refuse(&reason))?;
            }
            self.harmonics_of_strain(index)?;
        }
        Ok(())
    }

    fn harmonics_of_strain(&mut self, index: usize) -> Result<(), Issue> {
        for (p, strain) in self.phases[index].strains.clone() {
            if strain.law != Law::Harmonics {
                continue;
            }
            let place = Place::Both(index, p);
            let refuse = |reason: &str| Err(Issue::new(strain.line, "Aniso_STRAIN", reason));
            let crystal = Crystal::new(&self.phases[index].group, self.phases[index].cell);
            match strain.model {
                1 | 2 => {
                    let turned = self.turned(place, "STR", crystal.strain_from_c(strain.model));
                    turned.or_else(|reason| refuse(&reason))?;
                }
                // Those over sin 3φ and cos 3φ stand the other way round, one with its sign.
                6 => self.moved(place, [("STR4", "STR5", 1.0), ("STR5", "STR4", -1.0)]),
                7 | 9 | 10 => {
                    for name in ["STR4", "STR6"] {
                        if self.model.value(place, name) != 0.0 || self.code(place, name) != 0.0 {
                            return refuse(&format!(
                                "{name}, over cos 3φ from a, does not have the symmetry of -3m1 \
                                 and has no counterpart for -31m; refine the others by name"
                            ));
                        }
                    }
                    self.moved(place, [("STR7", "STR7", -1.0)]);
                }
                _ => {}
            }
            let is_refined = |i: &usize| self.code(place, &format!("STR{i}")) != 0.0;
            if (1..=strain.count).filter(is_refined).count() > 1 {
                let reason = "the program moves the harmonics of a strain that it refines \
                              together by one amount; here each is refined by itself";
                let issue = Issue::new(strain.line, "Aniso_STRAIN", reason);
                self.made.notes.push(issue);
            }
        }
        Ok(())
    }

    /// Gives parameters other names, some with the other sign.
    fn moved<const N: usize>(&mut self, place: Place, names: [(&str, &str, f64); N]) {
        let model = &mut self.model;
        let of = |(from, to, sign): (&str, &str, f64)| {
            let [from, to] = [from, to].map(|name| (place, name.to_owned()));
            let value = model.values.remove(&from);
            let code = model.codes.remove(&from);
            (from, to, sign, value, code)
        };
        let taken = names.map(of);
        for (_, key, ends) in &mut model.limits {
            if let Some((_, to, sign, ..)) = taken.iter().find(|own| own.0 == *key) {
                *key = to.clone();
                *ends = ends.map(|end| sign * end);
                ends.sort_by(f64::total_cmp);
            }
        }
        for (_, to, sign, value, code) in taken {
            if let Some(value) = value {
                model.values.insert(to.clone(), sign * value);
            }
            if let Some((number, factor)) = code {
                model.codes.insert(to, (number, sign * factor));
            }
        }
    }

    /// Replaces parameters by sums of them: their places, from 1, and each in turn as such a sum.
    fn turned(
        &mut self,
        place: Place,
        stem: &str,
        sums: Vec<(Vec<usize>, Vec<Vec<f64>>)>,
    ) -> Result<(), String> {
        for (places, by) in sums {
            let names: Vec<String> = places.iter().map(|i| format!("{stem}{i}")).collect();
            let codes = names.iter().map(|name| self.model.code(place, name));
            let codes: Vec<Option<Code>> = codes.collect();
            if codes.iter().any(Option::is_some) {
                let is_own = |name: &String| {
                    let is_limited =
                        |limit: &(usize, Key, [f64; 2])| limit.1.0 == place && limit.1.1 == *name;
                    self.users(place, name) == 1 && !self.model.limits.iter().any(is_limited)
                };
                if !(codes.iter().all(Option::is_some) && names.iter().all(is_own)) {
                    let all = names.join(", ");
                    return Err(format!(
                        "{all} become sums of each other; refine all or none of them, without \
                         ties or limits"
                    ));
                }
            }
            let values = names.iter().map(|name| self.model.value(place, name));
            let values: Vec<f64> = values.collect();
            for (j, name) in names.into_iter().enumerate() {
                let sum = values.iter().zip(&by).map(|(value, row)| value * row[j]);
                self.model.values.insert((place, name.clone()), sum.sum());
                if let Some(code) = self.model.codes.get_mut(&(place, name)) {
                    code.1 = 1.0;
                }
            }
        }
        Ok(())
    }

    /// The program shares the area of a background peak that is alike on both sides between its two
    /// shapes, a project the height, as the program does with the others.
    fn shares_of_height(&mut self) {
        let of_height = |share: f64| {
            let share = share.clamp(0.0, 1.0);
            let lorentzian = share / std::f64::consts::PI.sqrt();
            lorentzian / (lorentzian + (1.0 - share) * std::f64::consts::LN_2.sqrt())
        };
        let is_share = |key: &Key| key.1.starts_with(PEAK[2]);
        let own: Vec<Key> = (self.model.values.keys())
            .filter(|key| is_share(key))
            .cloned()
            .collect();
        for key in own {
            if let Some((number, factor)) = self.model.codes.get(&key).copied() {
                let mut others = self.model.codes.iter().filter(|other| other.1.0 == number);
                if factor != 1.0 || others.any(|(key, code)| !is_share(key) || code.1 != 1.0) {
                    let reason = "a share that is tied to another by a factor or to something \
                                  else has no counterpart";
                    let issue = Issue::new(1, &key.1, reason);
                    self.made.unsupported.push(issue);
                }
            }
            if let Some(value) = self.model.values.get_mut(&key) {
                *value = of_height(*value);
            }
            for (_, _, ends) in self.model.limits.iter_mut().filter(|limit| limit.1 == key) {
                *ends = ends.map(of_height);
            }
        }
    }

    fn broad(&self, place: Place, peaks: &[(usize, bool)]) -> Vec<BackgroundPeak> {
        let of = |(i, &(line, is_split)): (usize, &(usize, bool))| {
            let own = |stem: &str| -> Param {
                let name = format!("{stem}_{}", i + 1);
                let item = Coded {
                    value: Number::new(self.model.value(place, &name)).unwrap_or_default(),
                    code: Number::new(self.code(place, &name)).unwrap_or_default(),
                };
                At { line, item }
            };
            let sides = match (is_split, PEAK, SPLIT_PEAK) {
                (false, [_, fwhm, eta], _) => vec![[own(fwhm), own(eta)]],
                (true, _, [_, fwhm, right, eta, eta_right]) => {
                    vec![[own(fwhm), own(eta)], [own(right), own(eta_right)]]
                }
            };
            BackgroundPeak {
                position: own(if is_split { SPLIT_PEAK[0] } else { PEAK[0] }),
                area: own(PEAK_AREA),
                sides,
            }
        };
        peaks.iter().enumerate().map(of).collect()
    }

    /// How many numbers of the file go with the same variable.
    fn users(&self, place: Place, name: &str) -> usize {
        let own = self.model.code(place, name).map(|code| code.0);
        let all = self.model.codes.values();
        all.filter(|code| Some(code.0) == own).count()
    }

    fn has_gaussian_form(&self, index: usize, p: usize) -> bool {
        let place = Place::Both(index, p);
        let has = |name: &str, none: f64| {
            let own = self.model.values.get(&(place, name.to_owned()));
            own.is_some_and(|&own| own != none)
        };
        let is_refined = self
            .made
            .sizes
            .get(&(index + 1, p))
            .is_some_and(|own| own.refined.is_some());
        is_refined
            || self.model.code(place, DIRECTED_STRAIN_SHARE).is_some()
            || has(DIRECTED_SIZE_SHARE, 0.0)
            || has(DIRECTED_STRAIN_SHARE, 1.0)
    }

    /// The Gaussian shares of the sizes that depend on the direction, which no line of the control
    /// file takes.
    fn directed_shares(&mut self) {
        for index in 0..self.phases.len() {
            if self.phases[index].generalised() == -1 || self.phases[index].has_several_laws() {
                for &p in &self.phases[index].patterns {
                    (self.made.sizes).insert((index + 1, p), SizeShare::default());
                }
            }
            for (p, size) in self.phases[index].sizes.clone() {
                let place = Place::Both(index, p);
                let key = (place, DIRECTED_SIZE_SHARE.to_owned());
                let mut share = SizeShare {
                    gaussian: self.model.values[&key],
                    refined: None,
                    form: None,
                    strain: None,
                    satellites: match size.shape {
                        Shape::Rules { satellites, .. } => satellites,
                        _ => None,
                    },
                };
                let ends = self.model.limits.iter().rev().find(|limit| limit.1 == key);
                let [low, high] = ends.map_or([0.0, 1.0], |limit| limit.2);
                let [low, high] = [low.max(0.0), high.min(1.0)];
                if let Some((_, factor)) = self.model.code(place, DIRECTED_SIZE_SHARE) {
                    let names: Vec<String> = (1..=15).map(|i| format!("SIZ{i}")).collect();
                    let users_here = |name: &String| {
                        let own = self.model.code(place, name).map(|code| code.0);
                        let here = names.iter().filter_map(|name| self.model.code(place, name));
                        here.filter(|code| Some(code.0) == own).count()
                    };
                    let is_shared = |name: &String| self.users(place, name) != users_here(name);
                    let is_limited = |name: &String| {
                        let mut limits = self.model.limits.iter();
                        limits.any(|limit| limit.1.0 == place && limit.1.1 == *name)
                    };
                    let is_moved = |name: &String| {
                        self.model.value(place, name) != 0.0
                            || self.model.code(place, name).is_some()
                    };
                    let reason = if self.users(place, DIRECTED_SIZE_SHARE) != 1 || factor != 1.0 {
                        Some("refined with a tie: it has no counterpart")
                    } else if !names.iter().any(is_moved) {
                        Some("no size whose share could be refined")
                    } else if names.iter().any(|name| is_shared(name) || is_limited(name)) {
                        Some(
                            "refined beside a size with limits or tied to another phase or pattern: \
                             it has no counterpart",
                        )
                    } else {
                        (low >= high).then_some("its limits leave no share between 0 and 1")
                    };
                    match reason {
                        Some(reason) => {
                            let own = Issue::new(size.line, DIRECTED_SIZE_SHARE, reason);
                            self.made.unsupported.push(own);
                        }
                        None => share.refined = Some([low, high]),
                    }
                    self.model.codes.remove(&key);
                }
                self.made.sizes.insert((index + 1, p), share);
            }
        }
    }

    /// The program refines the size and the strain, a project the width that they make.
    fn isotropic(&mut self) {
        let mut found = Vec::new();
        for p in 0..self.patterns.len() {
            let phases: Vec<usize> = (0..self.phases.len())
                .filter(|&index| self.phases[index].patterns.contains(&p))
                .collect();
            let is_timed = self.patterns[p].profile.is_timed();
            // Of a size of 1 Å, of a strain of 1e-4.
            let (of_size, of_strain) = if is_timed {
                let per_angstrom = self.model.value(Place::Pattern(p), "DTT1");
                let of_strain = per_angstrom * 1.0e-4 * FWHM / 2.0;
                (per_angstrom * std::f64::consts::FRAC_2_PI, of_strain)
            } else {
                let of_size = DEGREE * self.patterns[p].wavelength;
                (of_size, DEGREE * 1.0e-4 * FWHM)
            };
            let made = |keyword: &str, value: f64| match keyword {
                SIZE => of_size / value,
                _ => of_strain * value,
            };
            for (keyword, share) in [(SIZE, SIZE_SHARE), (STRAIN, STRAIN_SHARE)] {
                let own = |index: usize| match keyword {
                    SIZE => self.phases[index].size.get(&p).copied(),
                    _ => self.phases[index].strain.get(&p).copied(),
                };
                let is_refined = |index: usize| {
                    let code = |name: &str| self.model.code(Place::Both(index, p), name);
                    code(keyword).is_some() || code(share).is_some()
                };
                let is_everywhere = phases.iter().all(|&index| is_refined(index));
                for &index in &phases {
                    let Some(line) = own(index) else {
                        continue;
                    };
                    let place = Place::Both(index, p);
                    let value = self.model.value(place, keyword);
                    let gaussian_of = |share: f64| match keyword {
                        SIZE => share,
                        _ => 1.0 - share,
                    };
                    let gaussian = gaussian_of(self.model.value(place, share).clamp(0.0, 1.0));
                    let mut width = SampleWidth {
                        fwhm: match keyword {
                            SIZE if value <= 0.0 => 0.0,
                            _ => made(keyword, value),
                        },
                        gaussian,
                        ..SampleWidth::default()
                    };
                    let (lorentzian, squares): (&[&str], &[&str]) = match (is_timed, keyword) {
                        (true, SIZE) => (&["GAM2"], &["SIG2"]),
                        (true, _) => (&["GAM1"], &["SIG1"]),
                        (false, SIZE) => (&["Y"], &["U", "W"]),
                        (false, _) => (&["X"], &["U"]),
                    };
                    let has_share = self.model.code(place, share).is_some();
                    let has_value = self.model.code(place, keyword).is_some();
                    let names = match gaussian {
                        1.0 if !has_share => squares.to_vec(),
                        0.0 if !has_share => lorentzian.to_vec(),
                        _ => [lorentzian, squares].concat(),
                    };
                    let limits_of = |name: &str| {
                        let key = (place, name.to_owned());
                        let mut limits = self.model.limits.iter().filter(|own| own.1 == key);
                        limits.next_back().map(|limit| limit.2)
                    };
                    let is_tied = |name: &str| {
                        let code = self.model.code(place, name);
                        code.is_some_and(|code| self.users(place, name) != 1 || code.1 != 1.0)
                    };
                    let mut reason = None;
                    if has_share && !has_value && width.fwhm == 0.0 {
                        reason = Some("no width whose share could be refined");
                    } else if has_value || has_share {
                        let codes = |index: usize| -> Vec<Option<Code>> {
                            let place = Place::Both(index, p);
                            let codes = names.iter().map(|name| self.model.code(place, name));
                            codes.collect()
                        };
                        let is_shared = phases.iter().all(|&other| codes(other) == codes(index));
                        let is_coded = |names: &[&str]| {
                            let mut codes = names.iter().map(|name| self.model.code(place, name));
                            codes.all(|code| code.is_some())
                        };
                        let is_double = match has_value && has_share {
                            true => is_coded(lorentzian) || is_coded(squares),
                            false => is_coded(&names),
                        };
                        reason = if is_tied(keyword) || is_tied(share) {
                            Some("refined with a tie: it has no counterpart")
                        } else if !is_shared || is_double && is_everywhere {
                            Some(
                                "refined beside a width that does the same: only their sum is known",
                            )
                        } else if !has_share {
                            let ordered = |[a, b]: [f64; 2]| [a.min(b), a.max(b)];
                            // A size of zero makes a width without end, one of 1 Å is no crystal.
                            let ends = limits_of(keyword).map(|ends| {
                                ordered(ends.map(|end| match keyword {
                                    SIZE => made(keyword, end.max(1.0)),
                                    _ => made(keyword, end),
                                }))
                            });
                            width.refined = RefinedWidth::Width(ends);
                            None
                        } else if !has_value {
                            let [low, high] = limits_of(share).unwrap_or([0.0, 1.0]);
                            let [low, high] = [low.max(0.0), high.min(1.0)].map(gaussian_of);
                            width.refined = RefinedWidth::Share([low.min(high), low.max(high)]);
                            (low == high).then_some("its limits leave no share between 0 and 1")
                        } else {
                            width.refined = RefinedWidth::Both;
                            let is_limited =
                                [keyword, share].iter().any(|n| limits_of(n).is_some());
                            is_limited.then_some(
                                "its limits have no counterpart where width and share are refined",
                            )
                        };
                    }
                    found.push((index, p, line, keyword, width, reason));
                }
            }
        }
        for (index, p, line, keyword, width, mut reason) in found {
            let share = if keyword == SIZE {
                SIZE_SHARE
            } else {
                STRAIN_SHARE
            };
            for name in [keyword, share] {
                let key = (Place::Both(index, p), name.to_owned());
                self.model.codes.remove(&key);
            }
            let own = self.made.sample_widths.entry((index + 1, p)).or_default();
            // The width in tan²θ is then their sum, and moves with the size.
            let is_timed = self.patterns[p].profile.is_timed();
            let is_lorentzian = match own.size.refined {
                RefinedWidth::Nothing => true,
                RefinedWidth::Width(_) => own.size.gaussian == 0.0,
                RefinedWidth::Share(_) | RefinedWidth::Both => false,
            };
            let has_limits = matches!(width.refined, RefinedWidth::Width(Some(_)));
            if !is_timed && !is_lorentzian && width.gaussian == 1.0 && has_limits {
                reason = Some("its limits have no counterpart beside a refined Gaussian size");
            }
            match keyword {
                SIZE => own.size = width,
                _ => own.strain = width,
            }
            if let Some(reason) = reason {
                self.made
                    .unsupported
                    .push(Issue::new(line, keyword, reason));
            } else if width.refined != RefinedWidth::Nothing {
                let reason = "refined as the width that it makes";
                self.made.notes.push(Issue::new(line, keyword, reason));
            }
        }
    }

    fn write(&mut self, cycles: usize) -> Result<(), Issue> {
        self.isotropic();
        self.directed_shares();
        self.harmonics()?;
        self.shares_of_height();
        if !self.is_background_fixed {
            let all = self.model.values.keys();
            let areas = all.filter(|key| key.1.starts_with(PEAK_AREA)).cloned();
            self.model.free(&areas.collect::<Vec<_>>(), false);
        }
        self.numbered();
        self.made.ratio_codes = (0..self.patterns.len())
            .map(|p| Number::new(self.code(Place::Pattern(p), RATIO)).unwrap_or_default())
            .collect();
        self.made.background_peaks = (self.patterns.iter().enumerate())
            .map(|(p, pattern)| self.broad(Place::Pattern(p), &pattern.peaks))
            .collect();
        self.made.folded = self.patterns.iter().map(|p| p.folded).collect();
        self.made.split_over_times = (self.patterns.iter())
            .map(|p| p.profile == Profile::SplitOverTimes)
            .collect();
        let mut limits = self.limits();
        let count = self.patterns.len();
        self.push(1, format!("NPATT {count}{}", " 1".repeat(count)));
        self.push(1, format!("W_PAT{}", " 1.0".repeat(count)));
        self.push(
            1,
            format!("{} 0 0 {} 0 0 0", self.phases.len(), limits.len()),
        );
        let mut heads = Vec::new();
        for p in 0..count {
            heads.push(self.head(p)?);
        }
        self.made.further_background = heads.iter().map(|head| head.further.clone()).collect();
        for head in &heads {
            self.push(head.line, &head.control);
        }
        for (p, head) in heads.iter().enumerate() {
            let line = head.line;
            let name = self.patterns[p].data.clone();
            self.push(line, name.as_deref().unwrap_or("none"));
            self.made.data.push(name);
        }
        self.push(1, "1 0 0 0 0 0");
        for head in &heads {
            self.push(head.line, format!("0 0 0 0 0 0 3 {} 0 0 0", head.format));
        }
        for head in &heads {
            self.push(head.line, &head.optics);
        }
        self.push(1, format!("{cycles} 0.1 1 1 1 1"));
        for head in &heads {
            self.push(head.line, &head.range);
        }
        for head in &heads {
            for (line, text) in head.points.iter().chain(&head.excluded) {
                self.push(*line, text);
            }
        }
        let of_sample = self.made.sample_widths.values();
        let of_sample = of_sample.flat_map(|own| [own.size, own.strain]);
        let of_sample: usize = (of_sample.map(|width| match width.refined {
            RefinedWidth::Nothing => 0,
            RefinedWidth::Width(_) | RefinedWidth::Share(_) => 1,
            RefinedWidth::Both => 2,
        }))
        .sum();
        let of_directed = self.made.sizes.values();
        let of_directed = of_directed.filter(|own| own.refined.is_some()).count();
        let of_heads: usize = heads.iter().map(|head| head.free).sum();
        let refined = self.model.variables + of_heads + of_sample + of_directed;
        self.push(1, format!("{refined}"));
        for (p, head) in heads.iter().enumerate() {
            let place = Place::Pattern(p);
            let block = self.patterns[p].block;
            let is_timed = self.patterns[p].profile.is_timed();
            let own = if is_timed {
                let angle = block.line("BANK_ANGLE");
                let angle = angle.map_or(Ok(90.0), |line| line.number(0, "the angle"))?;
                format!("{} {}", self.row(place, &TIMES).pairs(), number(angle))
            } else {
                format!("{} 0.0 0.0 0", self.row(place, &SHIFTS).pairs())
            };
            self.push(head.line, own);
            for (line, row) in &head.background {
                self.rows(*line, row);
            }
        }
        for index in 0..self.phases.len() {
            self.write_phase(index)?;
        }
        let unlimited = (self.made.text.len(), self.made.lines.len());
        self.finish(&limits, &heads);
        if limits.iter().any(|limit| limit.start.is_none()) {
            // Limits are of the first value in the file with the number.
            let first = Pcr::parse(&self.made.text).map(|reading| reading.pcr.numbered);
            let first = first.unwrap_or_default();
            for limit in limits.iter_mut().filter(|limit| limit.start.is_none()) {
                let first =
                    (u32::try_from(limit.number).ok()).and_then(|number| first.get(&number));
                let whole = first.filter(|first| first.item.multiplier() == 1.0);
                limit.start = whole.map(|first| first.item.value.get());
                if limit.start.is_none() {
                    let reason = "limits of numbers that move together from different starts, \
                                  the first of them by a factor or outside of the profiles, \
                                  have no counterpart";
                    let own = Issue::new(limit.line, "LIMITS", reason);
                    self.made.unsupported.push(own);
                    (limit.start, limit.moves) = (Some(0.0), [-1.0e9, 1.0e9]);
                }
            }
            self.made.text.truncate(unlimited.0);
            self.made.lines.truncate(unlimited.1);
            self.finish(&limits, &heads);
        }
        Ok(())
    }

    fn finish(&mut self, limits: &[Limited], heads: &[Head]) {
        for limit in limits {
            let start = limit.start.unwrap_or(0.0);
            let ends = Row::joined(&limit.moves.map(|by| start + by));
            self.push(limit.line, format!("{} {ends} 0.0 0 limited", limit.number));
        }
        for head in heads {
            self.push(head.line, "0.0 0.0 1");
        }
    }

    fn limits(&mut self) -> Vec<Limited> {
        let mut found: BTreeMap<usize, Limited> = BTreeMap::new();
        for (line, (place, name), ends) in std::mem::take(&mut self.model.limits) {
            let converted = [SIZE, STRAIN, SIZE_SHARE, STRAIN_SHARE, DIRECTED_SIZE_SHARE];
            if converted.contains(&name.as_str()) {
                continue;
            }
            let Some((number, factor)) = self.model.code(place, &name) else {
                continue;
            };
            // The control file limits those that move one to one with the variable.
            let as_written = |(place, name): &Key, value: f64| {
                let of = self.special_of(*place, name);
                of.map_or(value, |(index, p, hkl)| self.widened(index, p, hkl, value))
            };
            let mut starts = (self.model.codes.iter())
                .filter(|(_, code)| **code == (number, 1.0))
                .map(|(key, _)| as_written(key, self.model.values[key]));
            let start = starts
                .next()
                .filter(|first| starts.all(|start| start == *first));
            let key = (place, name);
            let own = as_written(&key, self.model.value(place, &key.1));
            let [one, other] = ends.map(|end| (as_written(&key, end) - own) / factor);
            let limit = found.entry(number).or_insert(Limited {
                line,
                number,
                start,
                moves: [f64::NEG_INFINITY, f64::INFINITY],
            });
            limit.line = line;
            limit.moves[0] = limit.moves[0].max(one.min(other));
            limit.moves[1] = limit.moves[1].min(one.max(other));
        }
        found.into_values().collect()
    }

    fn write_phase(&mut self, index: usize) -> Result<(), Issue> {
        let head = &self.phases[index].block.head;
        let (line, name) = (head.line, self.phases[index].block.name.to_owned());
        self.push(
            line,
            if name.is_empty() {
                format!("Phase {}", index + 1)
            } else {
                name
            },
        );
        let strain = self.phases[index].generalised();
        let waves = (self.phases[index].waves.as_ref()).map_or(0, |own| own.is_still.len() / 3);
        let (isy, nvk) = (if waves > 0 { 2 } else { 0 }, waves);
        self.push(line, format!("0 0 0 2 {isy} {strain} 0 0.0 {nvk} 0"));
        let own = self.phases[index].patterns.clone();
        let flags = (0..self.patterns.len()).map(|p| if own.contains(&p) { "1" } else { "0" });
        let flags = flags.collect::<Vec<_>>().join(" ");
        self.push(line, flags);
        for &p in &own {
            let pattern = &self.patterns[p];
            let profile = pattern.profile.number();
            let radiation = match pattern.profile {
                kind if kind.is_timed() => -1,
                _ => i32::from(pattern.is_neutron),
            };
            let place = Place::Both(index, p);
            let count = self.phases[index].special.get(&p).map_or(0, Vec::len);
            let moves = OWN_SHIFTS
                .iter()
                .any(|name| self.model.value(place, name) != 0.0 || self.code(place, name) != 0.0);
            let moves = i32::from(moves);
            self.push(line, format!("0 {profile} {radiation} {count} {moves}"));
            self.push(line, "0.0 0.0 1.0 1.0 0.0 0.0 0.0");
        }
        let symbol = self.phases[index].symbol.clone();
        self.push(line, symbol);
        if let Some(own) = &self.phases[index].waves {
            let (generators, satellites) = (own.generators.clone(), own.satellites.clone());
            for own in generators {
                self.push(own.line, format!("GENR {}", own.item));
            }
            self.push(line, format!("N_qc {}", satellites.len()));
            self.push(line, "Q_coeff");
            for orders in satellites {
                let orders: Vec<String> = orders.iter().map(ToString::to_string).collect();
                self.push(line, orders.join(" "));
            }
        }
        for p in own {
            self.write_contribution(index, p, line)?;
        }
        for names in &WAVES[..waves] {
            let mut row = self.row(Place::Cell(index), names);
            row.fixed(&[1.0, 0.0]);
            self.push(line, Row::joined(&row.values));
            self.push(line, Row::joined(&row.codes[..3]));
        }
        let more = (self.phases[index].waves.as_ref()).map_or(0, |own| own.satellites.len());
        for p in self.phases[index].patterns.clone() {
            let size = self.phases[index].sizes.get(&p);
            if more > 1 && size.is_some_and(|size| matches!(size.shape, Shape::Satellites)) {
                let row = self.row(Place::Both(index, p), &vec!["SIZ1"; more - 1]);
                self.rows(line, &row);
            }
        }
        Ok(())
    }

    fn cell_row(&self, index: usize) -> Row {
        let phase = &self.phases[index];
        let mut row = Row::default();
        for e in 0..6 {
            let mut code = 0.0;
            for (i, slope) in phase.slopes.iter().enumerate() {
                let own = self.model.code(Place::Cell(index), &i.to_string());
                if let Some((number, _)) = own.filter(|_| slope[e] != 0.0) {
                    code = (10.0 * number as f64 + slope[e].abs()).copysign(slope[e]);
                }
            }
            row.add(phase.cell[e], code);
        }
        row
    }

    fn write_contribution(&mut self, index: usize, p: usize, line: usize) -> Result<(), Issue> {
        let place = Place::Both(index, p);
        let profile = self.patterns[p].profile;
        let cell = self.cell_row(index);
        let special: Vec<(usize, [i32; 3])> = (self.phases[index].special.get(&p))
            .map_or(Vec::new(), |all| {
                all.iter().map(|own| (own.line, own.hkl)).collect()
            });
        let own_strain = self.phases[index].strain_of(p);
        let strain_model = own_strain.map_or(0, |own| own.model);
        let along = |maker: &Self, scale: &mut Row| {
            if own_strain.is_some_and(|own| matches!(own.law, Law::Axial(_))) {
                scale.values[3] = maker.model.value(place, "STR1");
                scale.codes[3] = maker.code(place, "STR1");
            }
        };
        let size_model = self.phases[index].sizes.get(&p).map_or(0, Size::model);
        let has_one_size = matches!(size_model, 1 | -1 | 8);
        if profile.is_timed() {
            let mut scale = Row::default();
            scale.fixed(&[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
            along(self, &mut scale);
            self.push(
                line,
                format!("{} {strain_model}", Row::joined(&scale.values)),
            );
            self.push(line, Row::joined(&scale.codes));
            let is_split = profile == Profile::SplitOverTimes;
            let (gaussian, others, tail) = if is_split {
                let [u, v, w, eta, slope] = RIGHT;
                (
                    ["SPVL_U", "SPVL_V", "SPVL_W"],
                    ["SPVL_ETA0", "SPVL_ETAX", ""],
                    [u, v, w, eta, slope, ""],
                )
            } else {
                let tail = ["ALPHA0", "BETA0", "ALPHA1", "BETA1", "", ""];
                (SIGMAS, GAMMAS, tail)
            };
            let mut widths = self.row(place, &gaussian);
            widths.fixed(&[0.0; 4]);
            if has_one_size {
                widths.values[6] = self.model.value(place, "SIZ1");
                widths.codes[6] = self.code(place, "SIZ1");
            }
            self.push(
                line,
                format!("{} {size_model}", Row::joined(&widths.values)),
            );
            self.push(line, Row::joined(&widths.codes));
            let mut widths = self.row(place, &others);
            widths.fixed(&[0.0; 2]);
            self.rows(line, &widths);
            self.rows(line, &cell);
            let mut tails = Row::default();
            tails.fixed(&[1.0, 0.0]);
            let own = self.row(place, &tail);
            for (value, code) in own.values.iter().zip(&own.codes) {
                tails.add(*value, *code);
            }
            self.rows(line, &tails);
            self.push(line, "0.0 0.0 0.0 0.0");
        } else {
            let mut scale = Row::default();
            let first = match profile {
                Profile::PseudoVoigt => "ETA0",
                Profile::Split => "SPVL_ETA0",
                _ => "",
            };
            scale.fixed(&[1.0]);
            scale.add(self.model.value(place, first), self.code(place, first));
            scale.fixed(&[0.0; 4]);
            along(self, &mut scale);
            self.push(
                line,
                format!("{} {strain_model}", Row::joined(&scale.values)),
            );
            self.push(line, Row::joined(&scale.codes));
            let names = match profile {
                Profile::PseudoVoigt => ["U", "V", "W", "ETAX", "", "", ""],
                Profile::Split => ["SPVL_U", "SPVL_V", "SPVL_W", "SPVL_ETAX", "", "", ""],
                _ => ["U", "V", "W", "X", "Y", "G", ""],
            };
            let mut widths = self.row(place, &names);
            if has_one_size {
                widths.values[6] = self.model.value(place, "SIZ1");
                widths.codes[6] = self.code(place, "SIZ1");
            }
            self.push(
                line,
                format!("{} {size_model}", Row::joined(&widths.values)),
            );
            self.push(line, Row::joined(&widths.codes));
            if profile == Profile::Split {
                self.rows(
                    line,
                    &self.row(
                        place,
                        &["SPVR_U", "SPVR_V", "SPVR_W", "SPVR_ETA0", "SPVR_ETAX"],
                    ),
                );
            }
            self.rows(line, &cell);
            let mut tails = Row::default();
            tails.fixed(&[1.0, 0.0]);
            let mut names = ASYMMETRY.to_vec();
            if matches!(profile, Profile::Thompson { .. }) {
                names.extend(["SL", "SD"]);
            }
            let own = self.row(place, &names);
            for (value, code) in own.values.iter().zip(&own.codes) {
                tails.add(*value, *code);
            }
            self.rows(line, &tails);
            let shifts = self.row(place, &OWN_SHIFTS);
            if shifts.values.iter().chain(&shifts.codes).any(|v| *v != 0.0) {
                self.rows(line, &shifts);
            }
            if profile == Profile::Split {
                self.push(line, "0.0 0.0 0.0 0.0");
            }
        }
        self.write_directed(index, p, line);
        for (i, (line, [h, k, l])) in special.into_iter().enumerate() {
            let own = |name: &str| format!("{name}_{}", i + 1);
            let shift = self.row(place, &[&own("SPOS")]);
            if profile.has_form() {
                let form = ["SLOR", "SGAU", "SLORR", "SGAUR"].map(|name| Coded {
                    value: Number::new(self.model.value(place, &own(name))).unwrap_or_default(),
                    code: Number::new(self.code(place, &own(name))).unwrap_or_default(),
                });
                (self.made.peak_forms.entry((index + 1, p)).or_default()).push(form);
                self.push(
                    line,
                    format!("{h} {k} {l} 0 0.0 0.0 0.0 0.0 {}", shift.pairs()),
                );
                continue;
            }
            let gaussian = self.model.value(place, &own("SGAU"));
            let mut code = self.code(place, &own("SGAU"));
            if code != 0.0 && self.users(place, &own("SGAU")) > 1 {
                let reason = "a Gaussian width of a reflection that moves with another number has \
                              no counterpart: its square is refined";
                self.made
                    .unsupported
                    .push(Issue::new(line, "Special_Reflections", reason));
                code = 0.0;
            }
            let mut row = Row::default();
            row.add(self.widened(index, p, [h, k, l], gaussian), code);
            if gaussian != 0.0 && self.has_gaussian_form(index, p) {
                let reason = "a Gaussian width of a reflection beside a size or strain by \
                              direction that has a Gaussian part has no counterpart";
                self.made
                    .unsupported
                    .push(Issue::new(line, "Special_Reflections", reason));
            }
            row.add(
                self.model.value(place, &own("SLOR")),
                self.code(place, &own("SLOR")),
            );
            self.push(
                line,
                format!("{h} {k} {l} 0 {} {}", row.pairs(), shift.pairs()),
            );
        }
        Ok(())
    }

    /// The sizes and strains that depend on the direction.
    fn write_directed(&mut self, index: usize, p: usize, line: usize) {
        let place = Place::Both(index, p);
        let own_strain = self.phases[index].strain_of(p);
        let has_form = matches!(self.phases[index].generalised(), -1 | 2);
        let size = self.phases[index].sizes.get(&p).cloned();
        let coded = |maker: &mut Self, line: usize, name: &str, counts: &[usize]| {
            let mut next = 1;
            for count in counts {
                let names = (next..next + count).map(|i| format!("{name}{i}"));
                let names: Vec<String> = names.collect();
                let names: Vec<&str> = names.iter().map(String::as_str).collect();
                let row = maker.row(place, &names);
                maker.rows(line, &row);
                next += count;
            }
        };
        match size.as_ref().map(|size| (size.line, &size.shape)) {
            Some((line, Shape::Platelet(axis) | Shape::Needle(axis))) => {
                self.push(line, Row::joined(axis));
            }
            Some((line, Shape::Rules { own, .. })) => {
                for (rule, number) in own {
                    let name = number.map_or(String::new(), |i| format!("SIZ{i}"));
                    let size = self.row(place, &[&name]);
                    let rule = Row::joined(rule);
                    self.push(line, format!("{rule} {}", size.pairs()));
                }
            }
            Some((line, Shape::Harmonics(model))) => {
                let counts: &[usize] = match model {
                    15 => &[6, 3],
                    17 => &[5],
                    _ => &[6],
                };
                coded(self, line, "SIZ", counts);
            }
            Some((_, Shape::Quadratic | Shape::Satellites)) | None => {}
        }
        if has_form {
            match size.filter(Size::is_quadratic) {
                Some(size) => coded(self, size.line, "SIZ", &[6]),
                None => {
                    let mut none = Row::default();
                    none.fixed(&[0.0; 6]);
                    self.rows(line, &none);
                }
            }
        } else if size.is_some_and(|size| size.is_quadratic()) {
            let form = std::array::from_fn(|i| {
                let name = format!("SIZ{}", i + 1);
                Coded {
                    value: Number::new(self.model.value(place, &name)).unwrap_or_default(),
                    code: Number::new(self.code(place, &name)).unwrap_or_default(),
                }
            });
            if let Some(share) = self.made.sizes.get_mut(&(index + 1, p)) {
                share.form = Some(form);
            }
        }
        if let Some(strain) = own_strain {
            let line = strain.line;
            match (strain.law, strain.count) {
                (Law::Axial(axis), _) => self.push(line, Row::joined(&axis)),
                (Law::Harmonics, _) => {
                    coded(self, line, "STR", harmonic_counts(strain.model));
                    if strain.model == 1 {
                        self.push(line, "0.0 0.0 0.0");
                    }
                }
                (Law::Quartic, 15) => coded(self, line, "STR", &[5, 5, 5]),
                (Law::Quartic, 9) => coded(self, line, "STR", &[5, 4]),
                (Law::Quartic, count) => coded(self, line, "STR", &[count]),
            }
            let share = self.row(place, &[DIRECTED_STRAIN_SHARE]);
            self.push(line, share.pairs());
        } else if let Some(&strain) = self.phases[index].strains.get(&p) {
            let coded = |name: &str| Coded {
                value: Number::new(self.model.value(place, name)).unwrap_or_default(),
                code: Number::new(self.code(place, name)).unwrap_or_default(),
            };
            let mut terms = [Coded::default(); 15];
            for (i, term) in terms.iter_mut().enumerate().take(strain.count) {
                *term = coded(&format!("STR{}", i + 1));
            }
            let own = OwnStrain {
                str: strain.law.kind(),
                model: strain.model,
                terms,
                lorentzian: coded(DIRECTED_STRAIN_SHARE),
            };
            if let Some(share) = self.made.sizes.get_mut(&(index + 1, p)) {
                share.strain = Some(own);
            }
        }
    }

    /// The reflection to whose Gaussian width the number is added.
    fn special_of(&self, place: Place, name: &str) -> Option<(usize, usize, [i32; 3])> {
        let Place::Both(index, p) = place else {
            return None;
        };
        let count: usize = name.strip_prefix("SGAU_")?.parse().ok()?;
        let own = self.phases[index].special.get(&p)?;
        if self.patterns[p].profile.has_form() {
            return None;
        }
        Some((index, p, own.get(count.checked_sub(1)?)?.hkl))
    }

    /// What the square of the Gaussian width of a reflection gains by `more` on the width: degrees²,
    /// or over times the variance in µs².
    fn widened(&self, index: usize, p: usize, hkl: [i32; 3], more: f64) -> f64 {
        if more == 0.0 {
            return 0.0;
        }
        let place = Place::Both(index, p);
        let cell = &self.phases[index].cell;
        let gained = |square: f64, more: f64| {
            let width = (square.max(0.0).sqrt() + more).max(0.0);
            width * width - square.max(0.0)
        };
        if self.patterns[p].profile.is_timed() {
            let square = reciprocal(cell, hkl).powi(-2);
            let [two, one, zero] = SIGMAS.map(|name| self.model.value(place, name));
            return gained((two * square + one) * square + zero, more / FWHM);
        }
        let sine = self.patterns[p].wavelength * reciprocal(cell, hkl) / 2.0;
        if sine >= 1.0 {
            return 0.0;
        }
        let tangent = sine / (1.0 - sine * sine).sqrt();
        let [u, v, w, g] = ["U", "V", "W", "G"].map(|name| self.model.value(place, name));
        let square = (u * tangent + v) * tangent + w + g / (1.0 - sine * sine);
        gained(square, more)
    }

    fn head(&mut self, p: usize) -> Result<Head, Issue> {
        let block = self.patterns[p].block;
        let line = block.head.line;
        let (is_neutron, wavelength) = (self.patterns[p].is_neutron, self.patterns[p].wavelength);
        let profile = self.patterns[p].profile;
        let is_timed = profile.is_timed();
        let one = |keyword: &str, usual: f64| -> Result<f64, Issue> {
            block
                .line(keyword)
                .map_or(Ok(usual), |line| line.number(0, "the value"))
        };
        let mut excluded = Vec::new();
        for own in block.blocks("EXCLUDED_REGIONS") {
            for line in own.lines() {
                let mut ends = Vec::new();
                for word in std::iter::once(line.keyword.as_str()).chain(line.words.iter().copied())
                {
                    if !word.is_empty() {
                        ends.push(
                            value(word)
                                .ok_or_else(|| line.refuse(format!("{word} is no number")))?,
                        );
                    }
                }
                if ends.len() % 2 != 0 {
                    return Err(line.refuse("a region needs both of its ends"));
                }
                excluded.extend(ends.chunks(2).map(|pair| (line.line, Row::joined(pair))));
            }
        }
        let mut geometry = 0;
        if let Some(line) = block.line("LP_GEOMETRY") {
            let word = line.word(0, "the geometry")?.to_uppercase();
            geometry = match word.as_str() {
                "VARIABLE_SLIT" if !is_neutron => 7,
                "BRAGG_BRENTANO" | "DEBYE_SCHERRER" | "VARIABLE_SLIT" => 0,
                _ => return Err(line.refuse(format!("{word} is not known"))),
            };
        }
        let format = match block.line("FORMAT_FILE") {
            None if self.patterns[p].data.is_none() => 0,
            None => return Err(Issue::new(line, "FORMAT_FILE", "missing")),
            Some(line) => {
                let word = line.word(0, "the format")?.to_uppercase();
                match word.as_str() {
                    "XYSIGMA" => 10,
                    "NLS" => 4,
                    "D1A" | "D2B" | "3T2" | "G42" => 6,
                    "D1B" | "D20" => 3,
                    "DMC" => 8,
                    "GSAS" => 12,
                    "SOCABIM" => 9,
                    _ => 0,
                }
            }
        };
        let range = match (block.line("GEN_PATT"), block.line("TOF_RANGE")) {
            (Some(line), _) => line.numbers::<3>(0, "xmin step xmax")?,
            (None, Some(line)) => {
                let [low, high, step] = line.numbers::<3>(0, "tof_min tof_max step")?;
                [low, step, high]
            }
            (None, None) if is_timed => [0.0, 10.0, 20000.0],
            (None, None) => [0.0, 0.01, 180.0],
        };
        let width = one("WDT", 20.0)?;
        let optics = if is_timed {
            format!(
                "{} {} 1",
                number((range[0] + range[2]) / 2.0),
                number(width)
            )
        } else {
            let own = block.line("LAMBDA").expect("read before");
            let of_model = (self.model.values).get(&(Place::Pattern(p), RATIO.to_owned()));
            let ratio = match of_model {
                Some(&ratio) if ratio > 0.0 => ratio,
                Some(_) => return Err(own.refuse("COMMANDS leave no positive ratio")),
                None if own.words.len() > 2 => own.number(2, "the ratio")?,
                None => 0.0,
            };
            let second = if ratio != 0.0 {
                own.number(1, "the second")?
            } else {
                wavelength
            };
            let below = one("ASYM_LIMIT", 180.0)?;
            let cosine = if is_neutron { 0.0 } else { one("CTHM", 0.0)? };
            Row::joined(&[
                wavelength, second, ratio, 40.0, width, cosine, 0.0, below, 0.0, 0.0,
            ])
        };
        let mut head = Head {
            line,
            control: String::new(),
            format,
            optics,
            range: Row::joined(&range),
            points: Vec::new(),
            excluded,
            background: Vec::new(),
            further: Vec::new(),
            free: 0,
        };
        let kind = self.ground(p, &mut head)?;
        let mut range = Row::joined(&range);
        if !is_timed {
            range.push_str(" 0.0 0.0");
        }
        head.range = range;
        let job = match (is_timed, is_neutron) {
            (true, _) => -1,
            (false, own) => i32::from(own),
        };
        let job = if self.patterns[p].data.is_none() && !is_timed {
            job + 2
        } else {
            job
        };
        let regions = head.excluded.len();
        head.control = format!(
            "{job} {} {kind} {regions} 0 0 0 {geometry} 0 0 {} 0 0 0",
            profile.number(),
            i32::from(is_timed),
        );
        Ok(head)
    }

    /// The background of pattern `p`; the number of its kind.
    fn ground(&mut self, p: usize, head: &mut Head) -> Result<i32, Issue> {
        let mut found = None;
        for own in self.patterns[p].block.blocks("BACKGD") {
            let mut lines = own.lines().peekable();
            while let Some(line) = lines.next() {
                let count = if line.words.is_empty() {
                    0.0
                } else {
                    line.number(0, "how many").unwrap_or(0.0)
                };
                let mut more = |needed: usize| -> Result<Vec<(usize, f64)>, Issue> {
                    let mut values = Vec::new();
                    while values.len() < needed {
                        let own = lines.next_if(|line| {
                            line.keyword.is_empty() || value(&line.keyword).is_some()
                        });
                        let own = own.ok_or_else(|| {
                            line.refuse(format!("{needed} numbers are to follow"))
                        })?;
                        for v in every(own, 0)? {
                            values.push((own.line, v));
                        }
                    }
                    values.truncate(needed);
                    Ok(values)
                };
                let count = count as usize;
                match line.keyword.as_str() {
                    "CHEBYCHEV" | "CHEBYSHEV" => {
                        found = Some((line, true, more(count.saturating_add(1))?));
                    }
                    "LINEAR_INTERPOLATION" => {
                        let mut own = more(count.saturating_mul(2))?;
                        match count {
                            0 => return Err(line.refuse("no point")),
                            // The program holds it over the whole range.
                            1 => found = Some((line, true, own.split_off(1))),
                            _ => found = Some((line, false, own)),
                        }
                    }
                    "POLYNOMIAL" => {
                        if self.is_background_fixed {
                            let reason = "with fixed coefficients: the guide does not say what \
                                          they multiply, and the program finds no pattern";
                            return Err(line.refuse(reason));
                        }
                        let mut own = more(count.saturating_add(1))?;
                        own.iter_mut().for_each(|(_, value)| *value = 0.0);
                        found = Some((line, true, own));
                        let reason = "refined as Chebyshev terms of the same degree, which make \
                                      the same curves, from 0 on; the program itself finds no \
                                      pattern with it";
                        self.note(line, reason);
                    }
                    "PEAKS" => while lines.next_if(|line| line.keyword.is_empty()).is_some() {},
                    _ => return Err(line.refuse("not known in BACKGD")),
                }
            }
        }
        let line = self.patterns[p].block.head.line;
        let (line, is_series, values) = match found {
            Some((line, is_series, values)) => (line.line, is_series, values),
            None => (line, true, vec![(line, 0.0)]),
        };
        let first = self.model.variables;
        let is_free = !self.is_background_fixed;
        let before: usize = self.grounds;
        let code = |i: usize| {
            if is_free {
                (10 * (first + before + i + 1) + 1) as f64
            } else {
                0.0
            }
        };
        if is_series {
            for block in 0..4 {
                let mut row = Row::default();
                for i in 6 * block..6 * (block + 1) {
                    match values.get(i) {
                        Some((_, value)) => row.add(*value, code(i)),
                        None => row.add(0.0, 0.0),
                    }
                }
                head.background.push((line, row));
            }
            let further = values.iter().enumerate().skip(24);
            head.further = further
                .map(|(i, (_, value))| Coded {
                    value: Number::new(*value).unwrap_or_default(),
                    code: Number::new(code(i)).unwrap_or_default(),
                })
                .collect();
            head.free = if is_free { values.len() } else { 0 };
            self.grounds += head.free;
            return Ok(-5);
        }
        let points = values.chunks(2).enumerate();
        head.points = points
            .map(|(i, pair)| (pair[0].0, Row::joined(&[pair[0].1, pair[1].1, code(i)])))
            .collect();
        head.free = if is_free { head.points.len() } else { 0 };
        self.grounds += head.free;
        Ok(head.points.len() as i32)
    }
}

/// What the control file says of a pattern.
struct Head {
    line: usize,
    control: String,
    format: i32,
    optics: String,
    range: String,
    points: Vec<(usize, String)>,
    excluded: Vec<(usize, String)>,
    background: Vec<(usize, Row)>,
    further: Vec<Coded>,
    free: usize,
}

/// 1/d of a reflection.
fn reciprocal(cell: &[f64; 6], hkl: [i32; 3]) -> f64 {
    let [
        a_angstrom,
        b_angstrom,
        c_angstrom,
        alpha_deg,
        beta_deg,
        gamma_deg,
    ] = *cell;
    let cell = UnitCell {
        a_angstrom,
        b_angstrom,
        c_angstrom,
        alpha_deg,
        beta_deg,
        gamma_deg,
    };
    let metric = cell
        .geometry()
        .expect("a cell of the space group")
        .reciprocal_metric;
    let hkl = hkl.map(f64::from);
    let sum: f64 = (0..3)
        .flat_map(|i| (0..3).map(move |j| (i, j)))
        .map(|(i, j)| hkl[i] * metric[i][j] * hkl[j])
        .sum();
    sum.sqrt()
}
