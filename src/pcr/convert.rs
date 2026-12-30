//! A control file as a project of BraggFit.

pub(crate) mod anisotropy;
mod background;
pub(crate) mod bns;
mod commands;
mod cone;
mod correction;
mod density;
pub(crate) use density::{
    BOHR, cartesian, expanded, frame, harmonic, mean_size, orders, symmetrized,
};
mod domains;
mod energy;
pub(crate) use energy::{SMALLEST_ANGLE, per_wavelength, strain_unit};
mod flight;
pub(crate) use flight::INTENSITY as TIMES;
mod helix;
mod layers;
mod links;
mod list;
mod magnetic;
mod modes;
mod objects;
pub(crate) use objects::rotations_at;
mod order;
mod partial;
mod peaks;
mod poles;
mod reflections;
mod resolution;
mod restraints;
mod rigid;
mod search;
mod shubnikov;
mod simulation;
mod specimen;
mod spline;
mod sums;
mod superspace;
pub(crate) mod symmetry;
mod texture;

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{LN_2, PI};
use std::fmt::Write;

use crate::engine::{
    Cause, Extraction, Held, Lattice, Overlap, Part, TabulatedLength, Tie, centring_vectors,
    tabulated_length,
};
use phasesmith_crystallography::{SpaceGroup, UnitCell, xray_species_metadata};
use phasesmith_io::{SpaceGroupInfo, space_group_by_symbol};
use phasesmith_workflows::SiteCoordinateModel;

use crate::pcr::data::Data;
use crate::pcr::model::{
    Atom, Background, Beta, Coded, Contribution, Crenel, ELECTRONS, Form, Microabsorption, Param,
    Pattern, Pcr, Phase, Point, SimulatedList, Symmetry, Temperature, WHITE,
};
use crate::pcr::text::{At, Issue, Number};
use anisotropy::{Axis, anisotropy};
pub(crate) use anisotropy::{Crystal, listed_image, quartic_terms, whole_indices};
use links::{Links, Move, Unit};
pub(crate) use magnetic::{cis, triplet};
use magnetic::{element, is_magnetic, is_nuclear, magnetic, satellites};
use objects::Shell;
use reflections::Known;
use restraints::{restraints, restraints_of_moments};
use rigid::{Bodies, Place, bodies};
pub(crate) use rigid::{Matrix, Vector, apply, between, cross, dot, sum, times, turn, z_place};
use specimen::Specimen;
use spline::Corners;
pub(crate) use spline::Spline;
pub(crate) use superspace::{
    Harmonic, Keepers, Matrix as WaveMatrix, average, axial, group as group_of, in_space, members,
    names_of, polar, repeats as repeats_of, scalar, standard, tensor, wave_directions,
};
use superspace::{Site, superspace};
pub(crate) use symmetry::written;
use symmetry::{centred_triclinic, closure, own_group};

#[derive(Clone, Copy, Debug, Default)]
pub struct Options {
    /// The only pattern to convert, from 1, in place of all that are switched on.
    pub pattern: Option<usize>,
    /// Radius of the goniometer, which the control file does not hold.
    pub radius_mm: Option<f64>,
    /// Leave out what a project cannot hold instead of failing.
    pub drop_unsupported: bool,
}

/// How the specimen is held.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Geometry {
    /// Flat, in symmetric reflection.
    Plate,
    Capillary,
}

/// What a pattern reads besides the control file.
#[derive(Clone, Debug, Default)]
pub struct Input {
    /// May be missing when only a calculation is wanted.
    pub data: Option<Data>,
    /// Text of the integrated intensities, in place of `data` where [`Pattern::list`] is there.
    pub list: Option<String>,
    /// Text of the resolution file, whose name [`Pattern::resolution`] holds.
    pub resolution: Option<String>,
    /// Text of the file with corrections of the intensities, for `Cor`: the name of the control file,
    /// or `cor`, with `.cor`; of several patterns with `_` and the number of the pattern before that.
    pub correction: Option<String>,
    /// Text of the points of a profile over the reflections of `list`, which a search compares for
    /// `Ipr` −1 and −2: the name of the control file, or the one it gives, with `.spr`.
    pub points: Option<String>,
    /// The measured background, which has the name of the control file or the data, with `.bac`.
    pub background: Option<Data>,
    /// Text of the intensities of a phase, by its number from 1: the file has the name of the
    /// control file with this number, or `hkl` with it, and the extension `.hkl`; behind the number
    /// may stand `_` and that of the pattern. For a list of several phases that is not one file, the
    /// list of each, with the extension `.int`. [`Phase::named_list`] goes before these names.
    pub intensities: BTreeMap<usize, String>,
    /// Text of the table of magnetic form factors that `scripts/fetch-magnetic-form-factors.sh`
    /// makes, for phases with moments.
    pub magnetic_form_factors: Option<String>,
    /// Table of the peak shape for `Npr` 8: the name of the control file with `.shp`, or
    /// `global.shp`.
    pub profile: Option<String>,
    /// Without it, what the control file shows of it.
    pub geometry: Option<Geometry>,
    /// Of the sample, in K; without it, that of the data.
    pub temperature: Option<f64>,
    /// More of the extraction of the intensities of a phase, by its number from 1.
    pub extraction: BTreeMap<usize, Extraction>,
    /// The peaks move with cos θ for `SyCos`, also where the program would take cos 2θ.
    pub shifts_with_cos_theta: bool,
    /// Gaussian share of the size that depends on the direction, by the number of the phase from 1,
    /// for a program that has one. The size then acts beside a strain, too.
    pub size_shares: BTreeMap<usize, SizeShare>,
    /// What the special reflections of a phase, by its number from 1 and in the order of the control
    /// file, add to the FWHM and to η, for a program that has that.
    pub peak_forms: BTreeMap<usize, Vec<PeakForm>>,
    /// Widths of the peaks of a phase, by its number from 1, that add to those of the control file,
    /// for a program that tells the crystallites from the instrument.
    pub sample_widths: BTreeMap<usize, SampleWidths>,
    /// Added to the background, for a program that has them.
    pub background_peaks: Vec<BackgroundPeak>,
    /// Chebyshev coefficients of the background after the 24 of the control file.
    pub further_background: Vec<Coded>,
    /// The background is kept at this height or above, for a program that has that.
    pub least_background: Option<f64>,
    /// For how many iterations the background stays as it is, for a program that has that.
    pub held_background: usize,
    /// For a program that lets a function of the background fall below zero.
    pub background_below_zero: bool,
    /// Folded with the peaks of all phases, for a program that has it.
    pub folded: Option<Folded>,
    /// Peaks with two sides over times of flight, for a program that has them. The control file has
    /// no function for them, so theirs is that of Thompson, Cox and Hastings: `U V W Shape1 X` of
    /// the split function are on the left Sigma-2 to Sigma-0, Gamma-2 and Gamma-1, and on the right
    /// alph0, beta0, alph1, beta1 and alphQ.
    pub split_over_times: bool,
    /// The codeword of the ratio of the two wavelengths, for which the control file has no place.
    pub ratio_code: Number,
    /// The magnetic group of a phase whose intensities are extracted, by its number from 1, for a
    /// program that takes one there.
    pub magnetic_operations: BTreeMap<usize, MagneticOperations>,
}

/// Operators `x,y,z,-1`, with −1 for time reversal.
#[derive(Clone, Debug, PartialEq)]
pub struct MagneticOperations {
    pub operators: Vec<String>,
    /// Which reflections of the group there are.
    pub cause: Cause,
}

impl MagneticOperations {
    fn section(&self) -> String {
        if self.cause == Cause::Nuclear {
            return String::new();
        }
        format!(
            "\n[phase.magnetic]\nnuclear = {}\nwaves = [[0.0, 0.0, 0.0]]\noperations = {:?}\n\
             moments = {{ atoms = [] }}\n",
            self.cause == Cause::Both,
            self.operators
        )
    }
}

/// The Gaussian part of the full width at half maximum that a size makes.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SizeShare {
    pub gaussian: f64,
    /// The limits between which it is refined.
    pub refined: Option<[f64; 2]>,
    /// The generalised size beside a strain that leaves the control file no lines for it.
    pub form: Option<[Coded; 6]>,
    /// The place of the rule that stands for all satellites, for which the control file has none.
    pub satellites: Option<usize>,
    /// The strain by direction of this pattern, where another has one of another kind.
    pub strain: Option<OwnStrain>,
}

/// FWHM and η, of a function with two sides those of the left one and then of the right one.
pub type PeakForm = [Coded; 4];

/// A strain by direction with its own `Str` and strain model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OwnStrain {
    pub str: i32,
    pub model: i32,
    pub terms: [Coded; 15],
    pub lorentzian: Coded,
}

/// What crystallites alike in all directions add to the widths of a phase.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SampleWidths {
    pub size: SampleWidth,
    pub strain: SampleWidth,
}

/// A width as the control file writes those of a pattern, for a peak of d = 1 Å over times and for
/// 1/cos θ or tan θ = 1 by angle.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SampleWidth {
    pub fwhm: f64,
    /// Gaussian share of `fwhm`.
    pub gaussian: f64,
    pub refined: RefinedWidth,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum RefinedWidth {
    #[default]
    Nothing,
    /// The width at a fixed share, within limits of the width.
    Width(Option<[f64; 2]>),
    /// The share at a fixed width, within limits of the share.
    Share([f64; 2]),
    Both,
}

/// What the instrument alone gives a peak, by the shape of the sample with which it is folded, as
/// the control file writes such numbers for a phase.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Folded {
    /// `U V W X Y`.
    Split([f64; 5]),
    /// `U V W Shape1 X` of the split function, on the left and on the right.
    ThompsonCoxHastings([[f64; 5]; 2]),
    /// `Sigma-2 Sigma-1 Sigma-0 Gamma-2 Gamma-1 Gamma-0` over times of flight.
    SplitOverTimes([f64; 6]),
}

/// A broad peak of the background, a pseudo-Voigt.
#[derive(Clone, Debug)]
pub struct BackgroundPeak {
    pub position: Param,
    pub area: Param,
    /// FWHM and Lorentzian share of the height; two of them for a peak whose sides differ, the lower one first.
    pub sides: Vec<[Param; 2]>,
}

impl Options {
    /// Index of the patterns that a conversion takes; for each it wants an [`Input`].
    pub fn patterns(&self, pcr: &Pcr) -> Result<Vec<usize>, Issue> {
        let count = pcr.patterns.len();
        let fail = |reason: String| Err(Issue::new(pcr.control.line, "NPATT", reason));
        match self.pattern {
            Some(number) if (1..=count).contains(&number) => Ok(vec![number - 1]),
            Some(number) => fail(format!("no pattern {number} among {count}")),
            None if count == 1 => Ok(vec![0]),
            None => {
                let on = |i: &usize| pcr.patterns[*i].active.item;
                let chosen: Vec<usize> = (0..count).filter(on).collect();
                if chosen.is_empty() {
                    return fail("no pattern is switched on".into());
                }
                Ok(chosen)
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct Conversion {
    /// Name and contents: `project.toml`, `data.xye`, one CIF per phase, and a resolution file and
    /// a measured background where the pattern has them. Of several patterns, the files of the
    /// first begin with `p1.` and so on.
    pub files: Vec<(String, String)>,
    /// What differs from the program, or was left out.
    pub notes: Vec<Issue>,
}

/// What a conversion has to say, by weight.
#[derive(Default)]
pub(crate) struct Log {
    fatal: Vec<Issue>,
    /// Effects that the control file asks for and a project cannot hold.
    dropped: Vec<Issue>,
    notes: Vec<Issue>,
}

impl Log {
    fn fatal(&mut self, line: usize, item: &str, reason: impl Into<String>) {
        self.refuse(Issue::new(line, item, reason));
    }

    fn refuse(&mut self, issue: Issue) {
        add(&mut self.fatal, issue);
    }

    fn drop(&mut self, line: usize, item: &str, reason: impl Into<String>) {
        add(&mut self.dropped, Issue::new(line, item, reason));
    }

    fn note(&mut self, line: usize, item: &str, reason: impl Into<String>) {
        add(&mut self.notes, Issue::new(line, item, reason));
    }
}

/// Phases and patterns that share a line give the same reason more than once.
fn add(issues: &mut Vec<Issue>, issue: Issue) {
    if !issues.contains(&issue) {
        issues.push(issue);
    }
}

/// FWHM² to variance.
pub(crate) const VARIANCE: f64 = 1.0 / (8.0 * LN_2);
/// B to U.
pub(crate) const DISPLACEMENT: f64 = 1.0 / (8.0 * PI * PI);
/// Order of the U_ij of a project.
pub(crate) const INDICES: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];
pub(crate) const COMPONENTS: [&str; 6] = ["u11", "u22", "u33", "u23", "u13", "u12"];
/// The engine's, for site symmetry.
pub(crate) const TOLERANCE: f64 = 1.0e-4;
/// Bound coherent scattering length of ²H in fm (Sears, Neutron News 3 (1992) 26).
const DEUTERIUM: f64 = 6.671;
/// Whose f₀ in the table of the engine is far from that of the program: International Tables C,
/// table 6.1.1.4, and for O²⁻ a curve of another source.
pub(crate) const OTHER_CURVES: [&str; 5] = ["H", "H1-", "O2-", "Ru4+", "Bi5+"];

const DEFAULT_RADIUS: f64 = 200.0;
const DATA: &str = "data.xye";
/// The type of an atom that is a mere place.
const MARKER: &str = "ZE";
const RESOLUTION: &str = "resolution.irf";
const BACKGROUND: &str = "background.xye";
/// The program's intensities over ours for neutrons at the same scale.
pub(crate) const NEUTRON: f64 = 0.005;

fn is_rough(given: Microabsorption) -> bool {
    [given.p0, given.cp].into_iter().any(is_active)
}

fn is_active(param: Param) -> bool {
    param.item.value.get() != 0.0 || param.item.is_refined()
}

/// Letters, digits, `_` and `-` alone, and different from the names in `taken`.
pub(crate) fn plain_name(text: &str, fallback: &str, taken: &[String]) -> String {
    let words = text.split(|c: char| !(c.is_ascii_alphanumeric() || "_-".contains(c)));
    let words: Vec<&str> = words.filter(|w| !w.is_empty()).collect();
    let stem = match words.join("_") {
        joined if joined.is_empty() || joined == "pattern" => fallback.to_owned(),
        joined => joined,
    };
    let numbered = (2..).map(|i| format!("{stem}_{i}"));
    let mut names = std::iter::once(stem.clone()).chain(numbered);
    names.find(|name| !taken.contains(name)).expect("endless")
}

/// The integers of a record that are not zero, as `Label = value`.
fn set(labels: &[&str], values: &[i32]) -> Vec<String> {
    let both = labels.iter().zip(values).filter(|(_, v)| **v != 0);
    both.map(|(label, value)| format!("{label} = {value}"))
        .collect()
}

struct Setting<'a> {
    pcr: &'a Pcr,
    pattern: &'a Pattern,
    /// Of the pattern in the control file, from 1.
    number: usize,
    input: &'a Input,
    /// Of the resolution file over times of flight, with its place in the file.
    bank: Option<(usize, crate::io::Bank)>,
    /// The phases in the pattern.
    phases: Vec<Member<'a>>,
    /// Name of the pattern in the project, when it has several.
    scope: Option<String>,
    /// Whether the program moves the peaks with cos 2θ for `SyCos`, as beside an axis, and not with
    /// cos θ. The control file alone says so, whatever is in the resolution file.
    shifts_about_an_axis: bool,
    /// Of the sample, in K, as far as it is known.
    temperature: Option<f64>,
}

impl Setting<'_> {
    /// Whether a restraint acts at the temperature of the sample, with a word on it if not.
    fn acts(&self, when: Option<Temperature>, line: usize, what: &str, log: &mut Log) -> bool {
        let Some(when) = when else { return true };
        let Some(now) = self.temperature else {
            let reason = "it depends on a temperature that is not known here; give the \
                          temperature of the sample";
            log.drop(line, what, reason);
            return false;
        };
        if !when.holds(now) {
            let reason = format!("does not act at {now} K; left out");
            log.note(line, what, reason);
        }
        when.holds(now)
    }
}

struct Member<'a> {
    phase: &'a Phase,
    contribution: &'a Contribution,
    /// In the control file, from 1.
    number: usize,
    /// In the project.
    name: String,
    /// Of [`Input::size_shares`].
    size_share: Option<SizeShare>,
    /// Of [`Input::peak_forms`].
    peak_forms: Option<&'a [PeakForm]>,
    /// Of [`Input::sample_widths`].
    sample_widths: Option<SampleWidths>,
    /// How many images are at the place of each atom, where it is not one.
    counts: &'a [f64],
}

impl Setting<'_> {
    /// Name of a table of the pattern.
    fn table(&self, name: &str) -> String {
        match self.scope {
            Some(_) => format!("pattern.{name}"),
            None => name.to_owned(),
        }
    }

    /// Name of a file of the pattern.
    fn file(&self, name: &str) -> String {
        match &self.scope {
            Some(scope) => format!("{scope}.{name}"),
            None => name.to_owned(),
        }
    }

    /// The program takes no notice of the ratio of two equal wavelengths.
    fn has_two_lines(&self) -> bool {
        let optics = self.pattern.optics.item;
        optics.ratio.get() != 0.0 && optics.lambda1.get() != optics.lambda2.get()
    }

    fn has_second_widths(&self) -> bool {
        self.pattern.optics.item.ratio.get() < 0.0
    }

    /// The roughness of a plate or the absorption of a cylinder tells; if neither is there, the
    /// user, or else the shifts of the program.
    fn specimen(&self) -> Specimen {
        specimen::of(self.pattern).unwrap_or(Specimen::Common)
    }

    fn geometry(&self) -> Geometry {
        let rough = self.pattern.microabsorption.is_some_and(is_rough);
        if self.pattern.flight.is_none() && self.specimen().is_plate() {
            return Geometry::Plate;
        }
        let optics = self.pattern.optics.item;
        let absorbs = optics.mu_r.get() != 0.0 || optics.second_mu_r.get() > 0.0;
        match (self.input.geometry, rough, absorbs) {
            (None, true, false) => Geometry::Plate,
            (None, _, true) => Geometry::Capillary,
            (Some(given), ..) => given,
            (None, false, false) => {
                let shifts = self.pattern.shifts;
                let is_shifted = is_active(shifts.sycos) || is_active(shifts.sysin);
                let is_round = if is_shifted {
                    self.shifts_about_an_axis
                } else {
                    is_about_an_axis(self.pattern)
                };
                if is_round {
                    Geometry::Capillary
                } else {
                    Geometry::Plate
                }
            }
        }
    }

    /// Whether the specimen itself has a place for `SySin`, along the beam.
    fn has_offset_along(&self) -> bool {
        self.geometry() == Geometry::Capillary || self.specimen().is_through()
    }

    fn line(&self) -> usize {
        self.pattern.control.line
    }

    fn wavelength(&self) -> Option<f64> {
        if let Some(own) = self.simulated() {
            Some(own.item.wavelength.get())
        } else if !self.pattern.is_list {
            Some(self.pattern.optics.item.lambda1.get())
        } else if self.is_white() {
            None
        } else {
            list::wavelength(self.input)
        }
    }

    /// The list to calculate; the program does so for the first phase alone.
    fn simulated(&self) -> Option<At<SimulatedList>> {
        self.phases.first()?.contribution.list.as_ref()?.simulated
    }

    fn is_neutron(&self) -> bool {
        is_of_neutrons(self.pattern)
    }

    fn is_electron(&self) -> bool {
        self.pattern.control.item.job == ELECTRONS
    }

    /// Whether each reflection of the list has a wavelength of its own.
    fn is_white(&self) -> bool {
        is_white(self.pattern) && self.simulated().is_none()
    }
}

fn is_white(pattern: &Pattern) -> bool {
    pattern.is_list && pattern.control.item.job == WHITE
}

fn is_of_neutrons(pattern: &Pattern) -> bool {
    [1, 3].contains(&pattern.control.item.job.abs())
}

/// What `extraction` has of a phase beside its reflections, and the file of those that it holds.
fn extraction(own: &Extraction, name: &str) -> (Vec<String>, Option<(String, String)>) {
    let mut keys = Vec::new();
    if let Some([low, high]) = own.region {
        keys.push(format!("region = [{low:?}, {high:?}]"));
    }
    if let Some(only) = own.only {
        let only = match only {
            Part::Main => "main",
            Part::Satellites => "satellites",
            Part::Magnetic => "magnetic",
        };
        keys.push(format!("only = {only:?}"));
    }
    if let Some(Overlap { within, tie }) = own.overlap {
        let tie = match tie {
            Tie::Weight(weight) => format!("weight = {weight:?}"),
            Tie::Spread(spread) => format!("spread = {spread:?}"),
        };
        keys.push(format!("overlap = {{ within = {within:?}, {tie} }}"));
    }
    if own.held.is_empty() {
        return (keys, None);
    }
    let file = format!("{name}.held.hkl");
    keys.push(format!("held = \"{file}\""));
    let mut lines = String::new();
    for Held {
        hkl: [h, k, l],
        area,
    } in &own.held
    {
        writeln!(lines, "{h} {k} {l} {area}").expect("a string takes it");
    }
    (keys, Some((file, lines)))
}

/// `Ilo` 3 and −2 say so whatever the specimen is.
fn is_about_an_axis(pattern: &Pattern) -> bool {
    is_of_neutrons(pattern) || matches!(pattern.control.item.ilo, 3 | -2)
}

/// [`convert_with`] the data alone.
pub fn convert(
    pcr: &Pcr,
    data: Option<&Data>,
    options: &Options,
) -> Result<Conversion, Vec<Issue>> {
    let data = data.cloned();
    let input = Input {
        data,
        ..Input::default()
    };
    convert_with(pcr, &[input], options)
}

/// Convert the patterns that [`Options::patterns`] names, each with its input; one without gets an
/// empty one. The error holds every reason against the conversion.
pub fn convert_with(
    pcr: &Pcr,
    inputs: &[Input],
    options: &Options,
) -> Result<Conversion, Vec<Issue>> {
    let mut log = Log::default();
    let files = files(pcr, inputs, options, &mut log);
    let Log {
        mut fatal,
        mut dropped,
        mut notes,
    } = log;
    if !options.drop_unsupported {
        fatal.append(&mut dropped);
    }
    fatal.sort_by_key(|issue| issue.line);
    let Some(files) = files.filter(|_| fatal.is_empty()) else {
        return Err(fatal);
    };
    for mut issue in dropped {
        issue.reason = format!("left out: {}", issue.reason);
        notes.push(issue);
    }
    notes.sort_by_key(|issue| issue.line);
    Ok(Conversion { files, notes })
}

fn files(
    pcr: &Pcr,
    inputs: &[Input],
    options: &Options,
    log: &mut Log,
) -> Option<Vec<(String, String)>> {
    let chosen = match options.patterns(pcr) {
        Ok(chosen) => chosen,
        Err(issue) => {
            log.fatal.push(issue);
            return None;
        }
    };
    if inputs.len() > chosen.len() {
        let reason = format!("{} data for {} patterns", inputs.len(), chosen.len());
        log.fatal(pcr.control.line, "NPATT", reason);
        return None;
    }
    if chosen.len() < pcr.patterns.len() {
        let reason = match chosen.len() {
            1 => "the other patterns and the weight of this one are left out",
            _ => "the patterns that are switched off are left out",
        };
        log.note(pcr.control.line, "NPATT", reason);
    }
    if pcr.title.item.contains("print_pcr") {
        let reason = "\"print_pcr\" only writes the lines of the file as they are read";
        log.note(pcr.title.line, "COMM", reason);
    }
    let as_given = pcr;
    let resolved = resolution::applied(pcr, &chosen, inputs, log);
    let pcr = resolved.as_ref().unwrap_or(pcr);
    let commanded = commands::applied(pcr, log);
    let pcr = commanded.as_ref().unwrap_or(pcr);
    let with_cells = reflections::applied(pcr, &chosen, inputs, log);
    let pcr = with_cells.as_ref().unwrap_or(pcr);
    let emptied = without_scattering(pcr, log);
    let pcr = emptied.as_ref().unwrap_or(pcr);
    let (without_modes, amplitudes) = modes::applied(pcr, log).unzip();
    let pcr = without_modes.as_ref().unwrap_or(pcr);
    let listed = shubnikov::listed(pcr, log);
    let pcr = listed.as_ref().unwrap_or(pcr);
    let parted = list::parted(pcr, &chosen, inputs, log)?;
    let (pcr, chosen, inputs) = (&parted.pcr, &parted.chosen, &parted.inputs);
    let scopes: Vec<String> = match chosen.len() {
        1 => Vec::new(),
        count => (1..=count).map(|i| format!("p{i}")).collect(),
    };
    let mut taken = scopes.clone();
    let mut names = Vec::new();
    for phase in &pcr.phases {
        let is_used = |&i: &usize| matches!(phase.contributions.get(i), Some(Some(_)));
        names.push(chosen.iter().any(is_used).then(|| {
            let name = plain_name(&phase.name.item, "phase", &taken);
            taken.push(name.clone());
            name
        }));
    }
    let none = Input::default();
    let of_the_data = match &inputs[..] {
        [only] if pcr.patterns.len() == 1 => only.data.as_ref().and_then(|data| data.temperature),
        _ => None,
    };
    let given = inputs.iter().find_map(|input| input.temperature);
    let temperature = given.or(of_the_data);
    let mut settings = Vec::new();
    for (place, &index) in chosen.iter().enumerate() {
        let phases = pcr.phases.iter().zip(&names).enumerate();
        let phases = phases.filter_map(|(i, (phase, name))| {
            Some(Member {
                phase,
                number: i + 1,
                contribution: phase.contributions.get(index)?.as_ref()?,
                name: name.clone()?,
                counts: &[],
                size_share: inputs
                    .get(place)
                    .unwrap_or(&none)
                    .size_shares
                    .get(&(i + 1))
                    .copied(),
                peak_forms: (inputs.get(place).unwrap_or(&none).peak_forms)
                    .get(&(i + 1))
                    .map(Vec::as_slice),
                sample_widths: inputs
                    .get(place)
                    .and_then(|input| input.sample_widths.get(&(i + 1)))
                    .copied(),
            })
        });
        let phases: Vec<Member> = phases.collect();
        let origin = parted.origins[place];
        let setting = Setting {
            pcr,
            pattern: &pcr.patterns[index],
            number: origin + 1,
            input: inputs.get(place).unwrap_or(&none),
            bank: resolution::bank(as_given, origin, inputs.get(place).unwrap_or(&none))
                .and_then(Result::ok),
            phases,
            scope: scopes.get(place).cloned(),
            shifts_about_an_axis: is_about_an_axis(&as_given.patterns[origin])
                && !inputs.get(place).unwrap_or(&none).shifts_with_cos_theta,
            temperature,
        };
        if setting.phases.is_empty() {
            log.fatal(setting.line(), "phases", "none contributes to this pattern");
            return None;
        }
        settings.push(setting);
    }
    let own_widths = settings.iter().any(peaks::own_widths);
    let mut members = settings.iter().flat_map(|setting| &setting.phases);
    let has_sample_widths = members.any(|member| member.sample_widths.is_some());

    let mut links = Links::new(pcr.control.item.aut != 0, pcr.refined.item)
        .with_amplitudes(amplitudes.unwrap_or_default(), &names, log)
        .with_numbered(pcr.numbered.clone())
        .with_constraints(pcr.constraints.clone());
    if !links.is_active() {
        let reason = "the number of refined parameters is 0, so all stay fixed";
        log.note(pcr.refined.line, "codewords", reason);
    }
    let mut files = vec![(String::new(), String::new())];
    let mut toml = String::new();
    let mut entries: Vec<Entry> = Vec::new();
    for setting in &settings {
        links.enter(setting.scope.clone());
        toml.push_str(&pattern_tables(
            setting,
            options,
            own_widths,
            &mut entries,
            &mut files,
            &mut links,
            log,
        )?);
    }
    if !scopes.is_empty() {
        let (lists, others): (Vec<_>, Vec<_>) =
            (settings.iter()).partition(|setting| setting.pattern.is_list);
        for alike in [lists, others] {
            let scopes: Vec<String> = alike.iter().filter_map(|s| s.scope.clone()).collect();
            for entry in &mut entries {
                let own = scopes.iter().filter(|scope| entry.patterns.contains(scope));
                let own: Vec<String> = own.cloned().collect();
                let apart = entry.settle(&own, &mut toml);
                links.neutral(&own, &entry.name, &apart);
            }
        }
    }
    let mut tables = String::new();
    for Entry {
        name,
        patterns,
        keys,
        magnetic,
        tables: own,
        ..
    } in entries
    {
        tables.extend(own);
        write!(
            toml,
            "\n[[phase]]\nname = \"{name}\"\ncif = \"{name}.cif\"\n"
        )
        .ok()?;
        if patterns.len() < scopes.len() {
            writeln!(toml, "patterns = {patterns:?}").ok()?;
        }
        for key in keys {
            writeln!(toml, "{key}").ok()?;
        }
        if own_widths || has_sample_widths {
            toml.push_str("own_widths = true\n");
        }
        toml.push_str(&magnetic);
    }
    toml.push_str(&tables);
    toml.push_str(&sums::restraints(&settings, &links, log));
    if toml.contains("\n[[restraint]]\n") {
        const BY_CHI2: &str = "restraints_by_chi2 = true\n";
        match toml.find("\n[model]\n") {
            Some(at) => toml.insert_str(at + "\n[model]\n".len(), BY_CHI2),
            None => write!(toml, "\n[model]\n{BY_CHI2}").ok()?,
        }
    }
    toml.push_str(&search::search(pcr, &settings, &mut files, &links, log));
    toml.push('\n');
    toml.push_str(&links.toml(pcr.refined.line, &pcr.limits, log));
    if toml.contains(&format!("table = {:?}", magnetic::TABLE)) {
        let table = (inputs.iter()).find_map(|input| input.magnetic_form_factors.clone());
        files.push((magnetic::TABLE.into(), table?));
    }
    files[0] = ("project.toml".into(), toml);
    Some(files)
}

/// `[[phase]]` of a project, which all patterns share.
struct Entry {
    name: String,
    /// Those that have it, by name; none for a single pattern.
    patterns: Vec<String>,
    /// Lines `key = value`.
    keys: Vec<String>,
    /// `[phase.magnetic]`, or empty.
    magnetic: String,
    /// Cell of the first pattern with the phase.
    cell: Vec<Param>,
    /// Tables of rigid bodies and restraints.
    tables: Vec<String>,
    /// By pattern, the keys of strain, size and shifts by direction.
    broadening: Vec<(String, Vec<String>)>,
}

/// Keys that one pattern can have in place of those of the phase, and the labels of the parameters
/// that belong to them.
#[derive(Clone, Copy, PartialEq)]
pub enum Broadening {
    Strain,
    Size,
    Shifts,
}

impl Broadening {
    fn of_key(line: &str) -> Option<Self> {
        match line.split(" = ").next()? {
            "strain" | "correlated_strain" | "directed_strain" | "harmonic_strain" => {
                Some(Self::Strain)
            }
            "size" => Some(Self::Size),
            "shifts" => Some(Self::Shifts),
            _ => None,
        }
    }

    fn has(self, label: &str) -> bool {
        match self {
            Self::Strain => {
                let of_form = label.strip_prefix('s');
                label.starts_with("strain")
                    || of_form.is_some_and(|rest| rest.starts_with(|c: char| c.is_ascii_digit()))
            }
            Self::Size => label.starts_with("size_"),
            // Those of single reflections and of the whole phase have more than one part.
            Self::Shifts => (label.strip_prefix("shift_")).is_some_and(|rest| !rest.contains('_')),
        }
    }
}

impl Entry {
    /// Gives the phase the strain, the size and the shifts that are the same in all of `scopes`,
    /// and the `[[pattern]]` of `toml` the others, which are returned.
    fn settle(&mut self, scopes: &[String], toml: &mut String) -> Vec<Broadening> {
        let all = std::mem::take(&mut self.broadening);
        let (own, others): (Vec<_>, Vec<_>) = all
            .into_iter()
            .partition(|(scope, _)| scopes.contains(scope));
        self.broadening = others;
        let mut apart = Vec::new();
        for family in [Broadening::Strain, Broadening::Size, Broadening::Shifts] {
            let is_of = |key: &&String| Broadening::of_key(key) == Some(family);
            let of = |keys: &[String]| keys.iter().filter(is_of).cloned().collect::<Vec<_>>();
            let given: Vec<Vec<String>> = own.iter().map(|(_, keys)| of(keys)).collect();
            if given.windows(2).all(|two| two[0] == two[1]) {
                self.keys
                    .extend(given.into_iter().next().unwrap_or_default());
                continue;
            }
            apart.push(family);
            for ((scope, _), keys) in own.iter().zip(given) {
                let head = format!("[[pattern]]\nname = \"{scope}\"\n");
                let at = toml.find(&head).map_or(toml.len(), |at| at + head.len());
                for key in keys {
                    toml.insert_str(at, &format!("broadening.{}.{key}\n", self.name));
                }
            }
        }
        apart
    }

    /// Add what another pattern gives the phase.
    fn join(&mut self, keys: Vec<String>, line: usize, log: &mut Log) {
        // The start of a texture stands also in `[parameters]`, for each pattern.
        let meaning = |key: &str| {
            let is_texture = ["march = ", "texture = "]
                .iter()
                .any(|k| key.starts_with(k));
            let is_start = |part: &&str| {
                let starts = ["r = ", "coefficient = ", "share = "];
                is_texture && starts.iter().any(|start| part.starts_with(start))
            };
            let parts: Vec<&str> = key.split(", ").filter(|part| !is_start(part)).collect();
            parts.join(", ")
        };
        for key in keys {
            let label = key.split(" = ").next().unwrap_or(&key).to_owned();
            let before = self
                .keys
                .iter_mut()
                .find(|k| k.split(" = ").next() == Some(&label));
            match before {
                None => self.keys.push(key),
                Some(before) if meaning(before) == meaning(&key) => {}
                // The terms of a reflection are zero in the patterns that do not name it.
                Some(before) if label == "single" => *before = united(before, &key),
                Some(before) if label == "texture_order" => {
                    let order = |key: &str| key.rsplit(' ').next()?.parse::<u32>().ok();
                    if order(before) < order(&key) {
                        *before = key;
                    }
                }
                Some(_) => log.fatal(
                    line,
                    &label,
                    "differs between the patterns, and a project has one for all",
                ),
            }
        }
    }
}

/// Two lines `single = [[h, k, l], …]` as one.
fn united(first: &str, second: &str) -> String {
    let hkls = |key: &str| -> Vec<String> {
        let list = key.trim_start_matches("single = [[").trim_end_matches("]]");
        list.split("], [").map(str::to_owned).collect()
    };
    let all: BTreeSet<String> = hkls(first).into_iter().chain(hkls(second)).collect();
    let all: Vec<String> = all.into_iter().collect();
    format!("single = [[{}]]", all.join("], ["))
}

/// The tables of one pattern; its phases go to `entries` and `files`.
fn pattern_tables(
    setting: &Setting,
    options: &Options,
    own_widths: bool,
    entries: &mut Vec<Entry>,
    files: &mut Vec<(String, String)>,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    check_pattern(setting, links, log);
    let extracted = |member: &&Member| is_extracted(member.phase);
    if let Some(first) = setting.phases.iter().find(extracted) {
        let line = first.phase.control.line;
        if setting.phases.iter().all(|member| extracted(&member)) {
            let reason = "the intensities are drawn from the data: run this project as braggfit \
                          lebail; braggfit calc cannot draw its curve";
            log.note(line, "Jbt", reason);
        }
    }
    let (mut tables, list, intensity, terms) = if setting.pattern.is_list {
        let (tables, list, intensity) = list::tables(setting, files, log)?;
        (tables, Some(list), intensity, None)
    } else {
        let (tables, intensity, terms) = curve(setting, options, own_widths, files, links, log)?;
        (tables, None, intensity, Some(terms))
    };
    let mut of_phases = String::new();
    let mut factors = String::new();
    for member in &setting.phases {
        let Member {
            contribution, name, ..
        } = member;
        let lebail = is_extracted(member.phase);
        check_phase(setting, member, log);
        let place = entries.iter().position(|entry| entry.name == *name);
        let cell = contribution.cell.values().to_vec();
        let line = cell[0].line;
        links.reenter(place.map(|_| name.clone()));
        let before = place.map(|i| &entries[i].cell);
        let is_same = |before: &Vec<Param>| before.iter().zip(&cell).all(|(a, b)| a.item == b.item);
        let owner = match (&setting.scope, before) {
            (Some(scope), Some(before)) if !is_same(before) => format!("{scope}/{name}"),
            _ => name.clone(),
        };
        let Some(converted) = structure(setting, member, &owner, intensity, links, log) else {
            continue;
        };
        if let Some(at) = list.as_ref().and_then(|own| own.factors_at) {
            // From 10⁻¹² cm and the part of the cell that the program sums over.
            tables.insert_str(at, &format!("partial = {:?}\n", 10.0 * converted.repeats));
        }
        if list.is_none() && !lebail {
            let scale = contribution.sample.scale;
            let height = energy::height(setting, contribution);
            let unit = Unit::scale(intensity * height * converted.intensity * converted.textured);
            let name = format!("{name}/scale");
            links.set(&name, unit.of(scale.item.value.get()));
            links.refine(&name, scale, unit, log);
        }
        let shape = if list.is_some() {
            None
        } else if setting.pattern.flight.is_some() {
            flight::shape(setting, member, links, log)
        } else if setting.pattern.energy.is_some() {
            energy::shape(setting, member, links, log)
        } else {
            peaks::shape(setting, member, links, log)
        };
        if own_widths && list.is_none() && setting.pattern.flight.is_none() {
            match energy::law(setting, log) {
                Some(law) => energy::widths(setting, &law, name, contribution, links, log),
                None => peaks::widths(setting, name, contribution, links, log),
            }
        }
        if let Some(own) = &member.sample_widths {
            peaks::sample_widths(setting, name, own, links);
        }
        let mut keys: Vec<String> = converted.toml.lines().map(str::to_owned).collect();
        if peaks::own_line_widths(setting) {
            keys.push("own_line_widths = [2]".into());
        }
        let bov = contribution.sample.bov;
        if !lebail && (bov.item.value.get() != 0.0 || links.is_coded(bov)) {
            keys.push("b_overall = 0.0".into());
            let name = format!("{name}/b_overall");
            links.set(&name, bov.item.value.get());
            links.refine(&name, bov, Unit::scale(1.0), log);
        }
        if let Some(list) = &list {
            let unit = intensity * converted.intensity;
            keys.extend(list::scale(setting, member, list, unit, links, log));
        } else if !lebail {
            let extinction = flight::extinction(member, converted.intensity, links, log);
            keys.extend(extinction.map(str::to_owned));
        }
        let mut broadening = Vec::new();
        if let Some(scope) = &setting.scope {
            if !setting.pattern.is_list {
                let is_own = |key: &mut String| Broadening::of_key(key).is_some();
                broadening.push((scope.clone(), keys.extract_if(.., is_own).collect()));
            }
            // What the pattern can hold need not agree with the others.
            for own in ["anomalous", "form_factors", "intensities", "lengths"] {
                let is_own = |key: &mut String| key.split(" = ").next() == Some(own);
                for key in keys.extract_if(.., is_own) {
                    let value = &key[own.len() + " = ".len()..];
                    writeln!(of_phases, "{own}.{name} = {value}").ok()?;
                }
            }
            if let Some(shape) = shape {
                writeln!(of_phases, "shapes.{name} = {shape}").ok()?;
            }
        } else if let Some(shape) = shape {
            keys.push(format!("shape = {shape}"));
        }
        let own = setting.input.extraction.get(&member.number);
        let (mut own, held) = own.map_or_else(Default::default, |own| extraction(own, name));
        match &converted.known {
            Some(known @ Known::Extracted(list)) => {
                let file = format!("{name}.hkl");
                own.insert(0, format!("listed = \"{file}\""));
                if list.iter().any(|(_, area)| area.is_some()) {
                    own.insert(1, format!("start = \"{file}\""));
                }
                if place.is_none() {
                    files.push((file, known.text()));
                }
            }
            Some(known @ Known::Factors(_)) => {
                let file = setting.file(&format!("{name}.hkl"));
                let own = format!("{name} = {{ list = \"{file}\", only_listed = true }}\n");
                factors.push_str(&own);
                files.push((file, known.text()));
            }
            None => {}
        }
        if listed(member.phase).is_some() {
            match setting.input.intensities.get(&member.number) {
                Some(text) => {
                    if reflections::is_first_swallowed(text) {
                        let reason = "line 3 of the file of the intensities counts here; the program \
                                      takes it for a title, since the second line starts with !";
                        log.note(member.phase.control.line, "Irf", reason);
                    }
                    files.push((setting.file(&format!("{name}.int")), text.clone()));
                }
                None => log.fatal(
                    member.phase.control.line,
                    "Irf",
                    "the file of the intensities is missing",
                ),
            }
        }
        if !own.is_empty() {
            keys.push(format!("extraction = {{ {} }}", own.join(", ")));
            if place.is_none() {
                files.extend(held);
            }
        }
        match place {
            Some(place) => {
                entries[place].patterns.extend(setting.scope.clone());
                entries[place].join(keys, line, log);
                entries[place].broadening.extend(broadening);
            }
            None => {
                entries.push(Entry {
                    name: name.clone(),
                    patterns: setting.scope.iter().cloned().collect(),
                    magnetic: converted.magnetic,
                    tables: converted.tables,
                    broadening,
                    keys,
                    cell,
                });
                files.push((format!("{name}.cif"), converted.cif));
            }
        }
    }
    if list.is_none() {
        peaks::second_widths(setting, links, log);
    }
    if !factors.is_empty() {
        let table = setting.table("data");
        write!(tables, "\n[{table}.reflection_factors]\n{factors}").ok()?;
    }
    let Some(scope) = &setting.scope else {
        return Some(tables);
    };
    let weight = setting
        .pattern
        .weight
        .as_ref()
        .map_or(1.0, |w| w.item.get());
    let of_list = if setting.pattern.is_list {
        list::weight(setting)
    } else {
        1.0
    };
    let weight = of_list * weight;
    let terms = terms.map_or(String::new(), |terms| {
        format!("background_terms = {terms}\n")
    });
    Some(format!(
        "[[pattern]]\nname = \"{scope}\"\nweight = {weight:?}\n{terms}{of_phases}\n{tables}\n"
    ))
}

/// The tables of a pattern without its phases, by how much the program's intensities exceed ours at
/// the same scale, and the number of background terms.
fn curve(
    setting: &Setting,
    options: &Options,
    own_widths: bool,
    files: &mut Vec<(String, String)>,
    links: &mut Links,
    log: &mut Log,
) -> Option<(String, f64, usize)> {
    let mut data = observed(setting, setting.input.data.as_ref(), log)?;
    if setting.pattern.control.item.iwg == 2 {
        data.weigh_evenly();
        let reason = "all points have the standard uncertainty 1 beside what follows the \
                      intensity, as in the program, in place of that of the data";
        log.note(setting.pattern.control.line, "Iwg", reason);
    }
    let is_likelihood =
        setting.pattern.control.item.iwg == 1 && data.kept.intensity.iter().all(|y| *y >= 0.0);
    if is_likelihood && data.kept.sigma.is_some() && !holds_counters(setting) {
        data.forget_errors();
        let reason = "the weights are one over the calculated intensity, as in the program, which \
                      leaves out the standard uncertainties of the data; they are left out of the \
                      data here";
        log.note(setting.pattern.control.line, "Iwg", reason);
    }
    let measured = setting.file(DATA);
    let mut tables = format!(
        "[{}]\nfile = \"{measured}\"\nsampling = \"point\"\n",
        setting.table("data")
    );
    if !data.regions.is_empty() {
        writeln!(tables, "excluded = {:?}", data.regions).ok()?;
    }
    for (which, key) in ["smallest_d", "smallest_magnetic_d"].iter().enumerate() {
        let least = setting.phases.iter().filter_map(|member| {
            let limit = commands::smallest_spacings(member.phase, setting.number)[which]?;
            if which == 1 && !is_magnetic(member.phase) {
                return None;
            }
            let d = commands::spacing_of_cell(setting, limit)?;
            Some(format!("{} = {d:?}", member.name))
        });
        let least: Vec<String> = least.collect();
        if !least.is_empty() {
            writeln!(tables, "{key} = {{ {} }}", least.join(", ")).ok()?;
        }
    }
    let satellites = (setting.phases.iter())
        .filter_map(|member| Some((&member.name, superspace::least_satellite(setting, member)?)));
    let satellites: Vec<String> = satellites.map(|(p, d)| format!("{p} = {d:?}")).collect();
    if !satellites.is_empty() {
        let least = satellites.join(", ");
        writeln!(tables, "smallest_satellite_d = {{ {least} }}").ok()?;
    }
    if setting.pcr.control.item.dum == 3 {
        let limit = setting.pattern.optics.item.wdt.get();
        let share = peaks::least_measured(limit);
        writeln!(tables, "least_measured = {share:.4}").ok()?;
        let reason = format!(
            "the program leaves the reflections within {limit} widths of an excluded region or an \
             end of the data out of the R values and lists; a project goes by the share of the \
             peak that was measured, here the {share:.4} that a Lorentzian peak has there"
        );
        log.note(setting.pcr.control.line, "Dum", reason);
    }
    let control = &setting.pattern.control;
    if control.item.iwg == 1 && !is_likelihood {
        let reason = "negative intensities have no likelihood; the weights are those of the data";
        log.note(control.line, "Iwg", reason);
    }
    match (control.item.iwg, &data.kept.sigma) {
        (2 | 3, _) => {
            let weighting = list::weighting(setting.pattern, log)?;
            writeln!(tables, "weighting = {weighting}").ok()?;
        }
        _ if is_likelihood => tables.push_str("weighting = \"likelihood\"\n"),
        (_, None) => tables.push_str("weighting = \"sqrt\"\n"),
        _ => {}
    }
    write!(tables, "\n[{}]\n", setting.table("instrument")).ok()?;
    correction::curve(setting, &data.kept.two_theta, &mut tables, log)?;
    let law = energy::law(setting, log);
    let intensity = match (&setting.pattern.flight, &setting.pattern.energy) {
        (Some(flight), _) => flight::optics(setting, flight, &mut tables, links, log)?,
        (_, Some(energy)) => {
            energy::optics(setting, energy, law.as_ref()?, &mut tables, links, log)?;
            1.0
        }
        _ => {
            let angles = &data.kept.two_theta;
            let ends: Vec<f64> = [angles.first(), angles.get(angles.len() / 2), angles.last()]
                .into_iter()
                .flatten()
                .copied()
                .collect();
            peaks::cut(setting, &ends, log);
            optics(setting, options, &mut tables, links, log)?
        }
    };
    let mut terms = 1;
    let mut parts = background(setting, &data, &mut terms, links, log);
    if !setting.input.background_below_zero {
        cut_background(setting, &data, law.as_ref(), log);
    }
    parts.push_str(&background_peaks(
        &setting.input.background_peaks,
        links,
        log,
    ));
    if let Some(least) = setting.input.least_background {
        writeln!(parts, "least = {least:?}").ok()?;
    }
    if setting.input.held_background > 0 {
        writeln!(parts, "held = {}", setting.input.held_background).ok()?;
    }
    if setting.scope.is_none() {
        writeln!(tables, "\n[model]\nbackground_terms = {terms}").ok()?;
    }
    if !parts.is_empty() {
        write!(tables, "\n[{}]\n{parts}", setting.table("background")).ok()?;
    }
    if setting.pattern.flight.is_some() {
        flight::widths(setting, links, log);
    } else if let Some(law) = &law {
        if own_widths {
            for label in ["sigma2", "sigma1", "sigma0", "gamma1", "gamma0"] {
                links.set(format!("pattern/{label}"), 0.0);
            }
        } else {
            let first = setting.phases[0].contribution;
            energy::widths(setting, law, "pattern", first, links, log);
        }
    } else if own_widths {
        for label in ["U", "V", "W", "X", "Y"] {
            links.set(format!("pattern/{label}"), 0.0);
        }
    } else {
        let first = setting.phases[0].contribution;
        peaks::widths(setting, "pattern", first, links, log);
    }
    files.push((measured, data.whole.text()));
    if let Some(text) = &setting.input.resolution
        && setting.pattern.control.item.res != 0
        && law.is_none()
    {
        let text = resolution::written(setting.pattern.control.item.npr, text);
        files.push((setting.file(RESOLUTION), text));
    }
    if let Background::File(_) | Background::Filter(_) = setting.pattern.background
        && let Some(measured) = &setting.input.background
    {
        files.push((setting.file(BACKGROUND), measured.text()));
    }
    Some((tables, intensity, terms))
}

fn is_extracted(phase: &Phase) -> bool {
    phase.control.item.jbt.abs() == 2
}

fn check_pattern(setting: &Setting, links: &Links, log: &mut Log) {
    let (pcr, pattern) = (setting.pcr, setting.pattern);
    let At {
        line,
        item: control,
    } = pattern.control;
    if pattern.flight.is_none()
        && pattern.energy.is_none()
        && !pattern.is_list
        && !(0..=3).contains(&control.job)
    {
        let reason = format!("{}: only constant wavelengths, 0 to 3", control.job);
        log.fatal(line, "Job", reason);
    }
    if control.res != 0 && setting.input.resolution.is_none() {
        let name = pattern.resolution.as_ref().map_or("", |name| &name.item);
        log.fatal(
            line,
            "Res",
            format!("the resolution file {name:?} is missing"),
        );
    }
    if let Some(Err(reason)) = correction::read(setting) {
        log.drop(line, "Cor", reason);
    }
    if !pattern.active.item {
        log.note(
            pattern.active.line,
            "pattern",
            "is switched off in the control file",
        );
    }
    let cycles = pcr.cycles.item;
    if [cycles.r_at, cycles.r_an, cycles.r_pr, cycles.r_gl]
        .iter()
        .any(|r| r.get() != 1.0)
    {
        log.note(
            pcr.cycles.line,
            "relaxation factors",
            "the result does not depend on them: a refinement here chooses its own steps",
        );
    }
    let shifts = pattern.shifts;
    if pattern.flight.is_some() && links.is_coded(shifts.lambda) {
        let reason = "a time of flight has no wavelength to refine";
        log.drop(shifts.lambda.line, "Lambda", reason);
    }
}

struct Observed {
    /// With the points in excluded regions.
    whole: Data,
    regions: Vec<[f64; 2]>,
    kept: Data,
    /// First and last angle before regions were taken out.
    scan: [f64; 2],
}

impl Observed {
    fn weigh_evenly(&mut self) {
        for data in [&mut self.whole, &mut self.kept] {
            data.sigma = Some(vec![1.0; data.intensity.len()]);
        }
    }

    fn forget_errors(&mut self) {
        self.whole.sigma = None;
        self.kept.sigma = None;
    }
}

/// Whether the data are means over counters, whose numbers the program does use in the weights of
/// maximum likelihood. The data of GSAS have either counters or uncertainties.
fn holds_counters(setting: &Setting) -> bool {
    let is_whole = |number: f64| number > 0.5 && (number - number.round()).abs() < 1.0e-6;
    match setting.pattern.output.item.ins {
        1 | 3 | 6 => true,
        12 => setting.input.data.as_ref().is_some_and(|data| {
            let sigma = data.sigma.iter().flatten();
            (data.intensity.iter().zip(sigma)).all(|(y, sigma)| is_whole(y / (sigma * sigma)))
        }),
        _ => false,
    }
}

fn holds_restraints(setting: &Setting) -> bool {
    let of_a_phase = |member: &Member| {
        let phase = member.phase;
        !is_extracted(phase) && !(phase.restraints.is_empty() && phase.sizes.is_empty())
    };
    !setting.pcr.sums.is_empty() || setting.phases.iter().any(of_a_phase)
}

fn observed(setting: &Setting, data: Option<&Data>, log: &mut Log) -> Option<Observed> {
    let range = setting.pattern.range;
    let [min, step, max] = [range.item.min, range.item.step, range.item.max].map(Number::get);
    let simulates = setting.pattern.control.item.job > 1 && Data::blank(min, step, max).is_some();
    if simulates && data.is_some() {
        let reason = "the program simulates a pattern and does not read the data; neither does \
                      the project";
        log.note(setting.pattern.control.line, "Job", reason);
    }
    let data = data.filter(|_| !simulates);
    let is_given = data.is_some();
    let data = match data {
        Some(data) => data.clone(),
        None => {
            log.note(
                range.line,
                "data",
                "none given; the intensities are zero, for calculation only",
            );
            let Some(blank) = Data::blank(min, step, max) else {
                log.fatal(
                    range.line,
                    "Thmin Step Thmax",
                    "give no pattern without data",
                );
                return None;
            };
            blank
        }
    };
    for remark in &data.remarks {
        log.note(setting.pattern.output.line, "Ins", remark.as_str());
    }
    let has_times = data.two_theta.last().is_some_and(|last| *last > 180.0);
    if setting.pattern.output.item.ins == 12 && has_times != setting.pattern.flight.is_some() {
        let reason = if has_times {
            "the file has times of flight and the pattern angles"
        } else {
            "the file has angles and the pattern times of flight"
        };
        log.fatal(setting.pattern.output.line, "Ins", reason);
        return None;
    }
    if setting.pattern.output.item.ins == 6 && is_given {
        let reason = "the last line of points is left out, as the program does with this format";
        log.note(setting.pattern.output.line, "Ins", reason);
    }
    let limits = setting.bank.as_ref().and_then(|(_, bank)| bank.range);
    let mut data = match limits {
        Some([first, _, last]) if first < last => {
            let reason = format!(
                "TOFRG of the resolution file limits the data to {first} to {last}, as the \
                 program does"
            );
            log.note(setting.pattern.control.line, "Res", reason);
            data.only(|_, x| (first..=last).contains(&x))
        }
        _ => data,
    };
    if is_given {
        correction::divide(setting, &mut data, log)?;
    }
    let every = setting.pattern.control.item.ste.max(1) as usize;
    let scan = data.only(|i, _| i % every == 0);
    let ends = |data: &Data| Some([*data.two_theta.first()?, *data.two_theta.last()?]);
    let scan_ends = ends(&scan);
    let whole = weighted(setting, scan, log)?;
    let mut regions = Vec::new();
    for region in &setting.pattern.excluded {
        let [a, b] = region.item.map(Number::get);
        if a > b {
            log.note(
                region.line,
                "excluded region",
                "is reversed and excludes nothing",
            );
        } else {
            regions.push([a, b]);
        }
    }
    let kept = whole.only(|_, x| {
        let written = (x * 1.0e6).round() / 1.0e6;
        !regions.iter().any(|[a, b]| (*a..=*b).contains(&written))
    });
    let (Some(scan), Some([first, last])) = (scan_ends, ends(&kept).filter(|e| e[0] < e[1])) else {
        log.fatal(
            range.line,
            "range",
            "the data have fewer than two points in it",
        );
        return None;
    };
    for region in &setting.pattern.excluded {
        let [a, b] = region.item.map(Number::get);
        if is_extracted(setting.phases[0].phase) && a > first && b < last && a < b {
            let reason = "intensities of peaks inside this gap in the data are not determined";
            log.note(region.line, "excluded region", reason);
        }
    }
    Some(Observed {
        whole,
        regions,
        kept,
        scan,
    })
}

/// Without the points that have no uncertainty, and with one reading at every angle.
fn weighted(setting: &Setting, mut data: Data, log: &mut Log) -> Option<Data> {
    let line = setting.pattern.range.line;
    if data
        .sigma
        .as_ref()
        .is_some_and(|s| s.iter().any(|s| *s <= 0.0))
    {
        let sigma = data.sigma.take().expect("just seen");
        let before = sigma.len();
        data.sigma = Some(sigma.clone());
        data = data.only(|i, _| sigma[i] > 0.0);
        let reason = format!(
            "{} points without an uncertainty are left out",
            before - data.two_theta.len()
        );
        log.note(line, "data", reason);
        if data.two_theta.len() < 2 {
            log.fatal(line, "data", "no uncertainty is positive");
            return None;
        }
    }
    let points = data.two_theta.len();
    let is_weighted = setting.pattern.control.item.iwg == 0;
    let has_twins = data.two_theta.windows(2).any(|pair| pair[0] == pair[1]);
    let merged = match data.merged() {
        Some(merged) if is_weighted || !has_twins => merged,
        _ => {
            let reason = "an angle comes twice, and without weights 1/σ² the two readings are not \
                          one";
            log.fatal(line, "data", reason);
            return None;
        }
    };
    if has_twins {
        let reason = format!(
            "{} readings at the angle of the one before are averaged with it",
            points - merged.two_theta.len()
        );
        log.note(line, "data", reason);
    }
    Some(merged)
}

/// `[instrument]` and `[specimen]`, zero and displacement. Returns by how much the program's
/// intensities exceed ours at the same scale.
fn optics(
    setting: &Setting,
    options: &Options,
    toml: &mut String,
    links: &mut Links,
    log: &mut Log,
) -> Option<f64> {
    let pattern = setting.pattern;
    let At { line, item: optics } = pattern.optics;
    let [mut first, second, ratio] =
        [optics.lambda1, optics.lambda2, optics.ratio].map(Number::get);
    let lambda = pattern.shifts.lambda;
    if links.is_coded(lambda) && lambda.item.value.get() > 0.0 {
        first = lambda.item.value.get();
    }
    if first <= 0.0 || (ratio != 0.0 && second <= 0.0) {
        log.fatal(line, "Lambda1 Lambda2", "the wavelengths must be positive");
        return None;
    }
    let split = setting.has_two_lines();
    if !split {
        writeln!(toml, "wavelength = {first:?}").ok()?;
    }
    let ilo = pattern.control.item.ilo;
    let Some(specimen) = specimen::of(pattern) else {
        let reason = match ilo {
            6 => "6: the program gives no number for any intensity with it".to_owned(),
            _ => format!("{ilo}: the program has -2 to 5 and 7"),
        };
        log.fatal(pattern.control.line, "Ilo", reason);
        return None;
    };
    let mut intensity = specimen.factor(optics.mu_r.get(), setting.is_neutron());
    if setting.is_neutron() {
        toml.push_str("radiation = \"neutron\"\n");
        intensity *= NEUTRON;
    } else {
        let [whole, constant] = specimen::polarization(specimen, setting, log)?;
        writeln!(toml, "polarization = {:?}", constant / whole).ok()?;
        intensity *= whole;
    }
    match specimen {
        Specimen::Corrected => toml.push_str("lorentz = \"corrected\"\n"),
        Specimen::VariableSlit => toml.push_str("variable_slit = true\n"),
        _ => (),
    }
    let sent0 = pattern.range.item.sent0.get();
    if sent0 > pattern.range.item.min.get().max(0.0) {
        if ilo == 0 && !setting.is_neutron() {
            writeln!(toml, "overflow_below = {sent0:?}").ok()?;
        } else {
            let reason = "has an effect in the program with X-rays and Ilo = 0 alone";
            log.note(pattern.range.line, "Sent0", reason);
        }
    }
    let res = pattern.control.item.res;
    if res != 0 {
        let file = setting.file(RESOLUTION);
        write!(toml, "resolution = {{ file = \"{file}\", res = {res}").ok()?;
        if split {
            write!(toml, ", wavelengths = [{first:?}, {second:?}]").ok()?;
        }
        toml.push_str(" }\n");
    }
    let shifts = pattern.shifts;
    if links.refines(lambda) {
        toml.push_str("refine_wavelength = true\n");
        links.set("pattern/wavelength", first);
        let unit = Unit::meeting(1.0, lambda.item.value.get(), first);
        links.refine("pattern/wavelength", lambda, unit, log);
    }
    peaks::axial(setting, toml, links, log);

    links.set("pattern/zero", shifts.zero.item.value.get());
    links.refine("pattern/zero", shifts.zero, Unit::scale(1.0), log);
    let radius = options.radius_mm.unwrap_or(DEFAULT_RADIUS);
    let assumed = |log: &mut Log, line: usize, item: &str| {
        if options.radius_mm.is_none() {
            let reason = format!(
                "the goniometer radius is taken as {DEFAULT_RADIUS} mm; the pattern does not \
                 depend on it, the value of our parameter does"
            );
            log.note(line, item, reason);
        }
    };
    let round = setting.geometry() == Geometry::Capillary;
    // The sign chooses between two formulas for the same cylinder.
    let mut mu_r = optics.mu_r.get().abs();
    if mu_r > 0.0 && !specimen::has_mu_r(pattern) {
        if !matches!(specimen, Specimen::Transmission(_)) {
            log.note(
                line,
                "muR",
                format!("has no effect in the program with Ilo = {ilo}"),
            );
        }
        mu_r = 0.0;
    }
    let mut constant = 1.0;
    let mut rough = pattern.microabsorption.filter(|&given| is_rough(given));
    if let Some(ignored) = rough.filter(|_| !matches!(ilo, -2 | -1 | 0 | 3)) {
        let mut reason = format!("has no effect in the program with Ilo = {ilo}");
        let of = match specimen {
            Specimen::Film => Some("specimen.film"),
            Specimen::Common | Specimen::VariableSlit if !round => Some("specimen.plate"),
            Specimen::FixedIncidence(_) => {
                reason += "; [specimen.fixed_incidence] has the `roughness` of Suortti, of two \
                           other numbers";
                None
            }
            _ => None,
        };
        let left = 1.0 - ignored.p0.item.value.get();
        if let Some(table) = of.filter(|_| left > 0.0) {
            let c = ignored.cp.item.value.get() / left;
            let tau = ignored.tau.item.value.get();
            write!(
                reason,
                "; `roughness = {{ c = {c}, tau = {tau} }}` under [{}] takes it up",
                setting.table(table)
            )
            .expect("a String");
        }
        log.note(ignored.p0.line, "P0 Cp Tau", reason);
        rough = None;
    }
    if let Some(ignored) = rough
        && round
    {
        let reason = "without it the intensities at low angles are too high: this is the roughness \
                      of a flat plate, but the specimen is a capillary by its absorption muR or \
                      by the choice of the user; if it is a flat plate, convert with the \
                      geometry plate";
        log.drop(ignored.p0.line, "P0 Cp Tau", reason);
        rough = None;
    }
    if mu_r > 0.0 && !round {
        let reason = "this is the absorption of a capillary, but the specimen was given as a \
                      flat plate";
        log.drop(line, "muR", reason);
        mu_r = 0.0;
    }
    // The program takes the first one for a second one that is not positive.
    let is_through_plate = matches!(specimen, Specimen::Transmission(_));
    let is_crossed = is_through_plate && optics.mu_r.get() > 0.0;
    let of_first = if is_crossed { optics.mu_r.get() } else { mu_r };
    let other = Some(optics.second_mu_r.get());
    let other = other.filter(|&own| split && own > 0.0 && own != of_first);
    let second_mu_t = other.filter(|_| is_crossed);
    let second_mu_r = other.filter(|_| round && specimen::has_mu_r(pattern));
    if other.is_some() && !is_through_plate && !specimen::has_mu_r(pattern) {
        let reason = format!("has no effect in the program with Ilo = {ilo}");
        log.note(line, "2nd-muR", reason);
    } else if other.is_some() && second_mu_r.is_none() && second_mu_t.is_none() {
        let reason = match is_through_plate {
            true => {
                "absorption of the second wavelength in a plate that takes up none of the first"
            }
            false => {
                "this is the absorption of a capillary, but the specimen was given as a flat plate"
            }
        };
        log.drop(line, "2nd-muR", reason);
    }
    let is_shifted = is_active(shifts.sycos) || is_active(shifts.sysin);
    let is_through = specimen.is_through();
    let is_across = round || is_through && setting.shifts_about_an_axis;
    let is_along = setting.has_offset_along();
    let offset = is_active(shifts.sycos) && !is_across && !is_through;
    let beside_axis = is_across && is_active(shifts.sycos) || is_along && is_active(shifts.sysin);
    let is_as_usual = round && setting.is_neutron() && setting.shifts_about_an_axis;
    if is_shifted && !is_through && !is_as_usual {
        shifted(setting, round, rough.is_some() || mu_r > 0.0, log);
    }
    if options.radius_mm.is_some() || offset || beside_axis {
        writeln!(toml, "radius_mm = {radius:?}").ok()?;
        let unit = Unit::scale(-radius * PI / 360.0);
        let name = "pattern/displacement";
        if !is_through {
            links.set(name, 0.0);
        }
        if offset {
            links.set(name, unit.of(shifts.sycos.item.value.get()));
            links.refine(name, shifts.sycos, unit, log);
            assumed(log, shifts.sycos.line, "SyCos");
        }
    }
    if beside_axis {
        let per_mm = radius * PI / 180.0;
        for (param, item, name, unit) in [
            (shifts.sycos, "SyCos", "pattern/offset_across", per_mm),
            (shifts.sysin, "SySin", "pattern/offset_along", -per_mm),
        ] {
            if item == "SyCos" && !is_across {
                links.set(name, 0.0);
                continue;
            }
            let unit = Unit::scale(unit);
            links.set(name, unit.of(param.item.value.get()));
            links.refine(name, param, unit, log);
            if is_active(param) {
                assumed(log, param.line, item);
            }
        }
    }
    if split {
        // Of a plate at an angle the program's intensities go with the thickness.
        let thicker = match (specimen, second_mu_t) {
            (Specimen::Transmission(Some(_)), Some(own)) => own / of_first,
            _ => 1.0,
        };
        let second_weight = ratio.abs() * thicker;
        for (wavelength, weight) in [(first, 1.0), (second, second_weight)] {
            writeln!(
                toml,
                "\n[[{}]]\nwavelength = {wavelength:?}\nweight = {weight:?}",
                setting.table("instrument.line")
            )
            .ok()?;
        }
        if let Some(own) = second_mu_r {
            writeln!(toml, "mu_r = {own:?}").ok()?;
            links.set("pattern/muR2", own);
        }
        if let Some(own) = second_mu_t {
            writeln!(toml, "mu_t = {own:?}").ok()?;
            links.set("pattern/mu_t2", own);
        }
        if links.refines(lambda) {
            toml.push_str("own_wavelength = true\n");
            links.set("pattern/wavelength2", second);
        }
        let mut coded = pattern.ratio;
        if setting.input.ratio_code.get() != 0.0 {
            coded.item.code = setting.input.ratio_code;
        }
        if links.refines(coded) {
            toml.push_str("own_ratio = true\n");
            links.set("pattern/ratio2", second_weight);
            let unit = Unit::scale(ratio.signum() * thicker);
            links.refine("pattern/ratio2", coded, unit, log);
        }
        if setting.has_second_widths() && !peaks::own_line_widths(setting) {
            toml.push_str("own_widths = true\n");
        }
    }

    let textured = texture::is_there(setting);
    let table = specimen.table(setting, log);
    if !table.is_empty() {
        toml.push_str(&table);
    } else if mu_r > 0.0 || second_mu_r.is_some() || beside_axis || round && textured {
        let table = setting.table("specimen.capillary");
        writeln!(toml, "\n[{table}]").ok()?;
    }
    if beside_axis {
        writeln!(toml, "offset = true").ok()?;
    }
    if mu_r > 0.0 || second_mu_r.is_some() {
        writeln!(toml, "mu_r = {mu_r:?}").ok()?;
        log.note(
            line,
            "muR",
            if optics.mu_r.get() < 0.0 {
                "its size is used, and the intensities may differ from those of the program: the \
                 negative sign chooses another formula there, here it is always the integral over \
                 the cylinder"
            } else {
                "below 1 the intensities are close to those of the program; above 1 they \
                 differ and B refines to another value: absorption is integrated over the \
                 cylinder here, a polynomial there"
            },
        );
    } else if specimen.is_reflecting() && (rough.is_some() || textured && !round) {
        writeln!(toml, "\n[{}]", setting.table("specimen.plate")).ok()?;
    }
    if let Some(rough) = rough {
        constant = roughness(rough, toml, links, log)?;
    }
    Some(intensity * constant)
}

/// Says which specimen the shifts of the peaks are taken for, and where the program moves them
/// otherwise than that specimen does.
fn shifted(setting: &Setting, round: bool, is_seen: bool, log: &mut Log) {
    let shifts = setting.pattern.shifts;
    let (specimen, other) = if round {
        ("a capillary beside the axis", "a flat plate")
    } else {
        ("a flat plate off the axis", "a capillary")
    };
    if setting.input.geometry.is_none() && !is_seen {
        let reason = format!(
            "the file does not say how the specimen was held; the peak shifts are taken as those \
             of {specimen}. If it was {other}, choose {}",
            other.trim_start_matches("a ")
        );
        log.note(shifts.sycos.line, "SyCos SySin", reason);
    }
    let value = shifts.sycos.item.value.get();
    if round != setting.shifts_about_an_axis && value != 0.0 {
        let end = setting.pattern.range.item.max.get();
        let cos = |angle: f64| angle.to_radians().cos();
        let apart = (value * (cos(end) - cos(end / 2.0))).abs();
        let reason = format!(
            "the peaks stand up to {apart:.4}° from those of the program until SyCos is refined \
             again: with this Ilo it moves them by the rule for {other}, and the project by the \
             rule for {specimen}"
        );
        log.note(shifts.sycos.line, "SyCos", reason);
    }
}

/// The shifts that a phase has besides those of its pattern, with `SyCos` and `SySin` of the pattern
/// where the specimen has none of that form.
fn own_shifts(
    setting: &Setting,
    contribution: &Contribution,
    phase: &str,
    links: &mut Links,
    log: &mut Log,
) -> &'static str {
    let pattern = setting.pattern;
    let is_by_angle = pattern.flight.is_none() && pattern.energy.is_none() && !pattern.is_list;
    let of_all = |param, is_missing: bool| {
        Some(param).filter(|&param| is_by_angle && is_active(param) && is_missing)
    };
    let sine_of_all = of_all(pattern.shifts.sysin, !setting.has_offset_along());
    let about_axis = setting.shifts_about_an_axis;
    let cosine_of_all = of_all(
        pattern.shifts.sycos,
        setting.specimen().is_through() && !about_axis,
    );
    let across = if about_axis {
        "shift_cos_2theta"
    } else {
        "shift_cos_theta"
    };
    let mut taken = vec![];
    if let &[zero, cosine, sine] = &contribution.shifts[..]
        && let Some(first) = [zero, cosine, sine].into_iter().find(|&own| is_active(own))
    {
        if pattern.flight.is_some() || pattern.energy.is_some() {
            let reason = "left out: they move no line over times and energies in the program";
            log.note(first.line, "Zero_ph, SyCos_ph and SySin_ph", reason);
        } else {
            taken.extend([(zero, "zero"), (cosine, across), (sine, "shift_sin_2theta")]);
        }
    }
    taken.extend(cosine_of_all.map(|param| (param, across)));
    taken.extend(sine_of_all.map(|param| (param, "shift_sin_2theta")));
    if taken.is_empty() {
        return "";
    }
    for own in ["zero", across, "shift_sin_2theta"] {
        let name = format!("{phase}/{own}");
        let parts: Vec<Param> = (taken.iter())
            .filter(|(_, other)| *other == own)
            .map(|(param, _)| *param)
            .collect();
        let whole = parts.iter().map(|param| param.item.value.get()).sum();
        links.set(&name, whole);
        for param in parts {
            let unit = Unit::meeting(1.0, param.item.value.get(), whole);
            links.refine(&name, param, unit, log);
        }
    }
    if about_axis {
        "own_shift_cos_2theta = true\n"
    } else {
        "own_shifts = true\n"
    }
}

/// The `roughness` of a plate. Returns the constant part of the factor, which a project has in the
/// scale.
fn roughness(
    rough: Microabsorption,
    toml: &mut String,
    links: &mut Links,
    log: &mut Log,
) -> Option<f64> {
    let line = rough.p0.line;
    let constant = 1.0 - rough.p0.item.value.get();
    if constant <= 0.0 {
        log.fatal(line, "P0", "leaves no intensity");
        return None;
    }
    if links.is_coded(rough.p0) {
        let reason = "is a factor of the scales here, with which it is refined";
        log.note(line, "P0", reason);
    }
    let unit = Unit::scale(constant.recip());
    let c = unit.of(rough.cp.item.value.get());
    let tau = rough.tau.item.value.get();
    writeln!(toml, "roughness = {{ c = {c:?}, tau = {tau:?} }}").ok()?;
    for (name, param, unit, value) in [
        ("pattern/roughness_c", rough.cp, unit, c),
        ("pattern/roughness_tau", rough.tau, Unit::scale(1.0), tau),
    ] {
        links.set(name, value);
        links.refine(name, param, unit, log);
    }
    Some(constant)
}

/// Whether a value and its codeword are the same in every phase, so that the pattern can hold it.
fn is_shared(setting: &Setting, of: impl Fn(&Contribution) -> Param) -> bool {
    let mut params = setting.phases.iter().map(|m| of(m.contribution));
    let first = params.next().expect("checked for phases");
    let own = setting.pcr.control.item.aut != 0
        && first.item.is_refined()
        && first.item.parameter() == 0
        && setting.phases.len() > 1;
    !own && params.all(|param| param.item == first.item)
}

/// The constant of the engine's polynomial, zero.
fn no_polynomial(terms: &mut usize, links: &mut Links) {
    *terms = 1;
    links.set("pattern/background/0", 0.0);
}

/// Of the highest intensity: a background no further below zero counts as zero.
pub(crate) const VISIBLE: f64 = 1.0e-3;

/// Where the first cosine of the background is −1.
fn first_node(setting: &Setting, data: &Observed) -> f64 {
    match setting.pattern.flight {
        Some(_) => data.scan[1],
        None => 180.0,
    }
}

/// The program takes a function below zero as zero at each point, but not a line through points.
fn cut_background(setting: &Setting, data: &Observed, law: Option<&energy::Law>, log: &mut Log) {
    let given = &setting.pattern.background;
    let momentum = |x: f64| match (&setting.pattern.flight, law) {
        (Some(flight), _) => 2.0 * PI / flight::spacing(flight, x),
        (_, Some(law)) => law.momentum(x),
        _ => {
            let wavelength = setting.pattern.optics.item.lambda1.get();
            4.0 * PI * (0.5 * x).to_radians().sin() / wavelength
        }
    };
    let origin = setting.pattern.optics.item.bkpos.get();
    let half = first_node(setting, data);
    let lowest = given.lowest(&data.kept.two_theta, origin, half, data.scan, momentum);
    let highest = data.kept.intensity.iter().copied().fold(0.0, f64::max);
    let Some(lowest) = lowest.filter(|lowest| *lowest < -VISIBLE * highest) else {
        return;
    };
    let reason = format!("falls to {lowest:.3}, which the program takes as zero");
    let parts = [given.smooth(), given.inverse(), &given.waves()].concat();
    if parts.iter().any(|param| param.item.is_refined()) {
        log.note(given.line(), "background", reason);
    } else {
        log.drop(given.line(), "background", reason);
    }
}

/// The background; returns the keys of its table besides the polynomial of `terms` terms.
fn background(
    setting: &Setting,
    data: &Observed,
    terms: &mut usize,
    links: &mut Links,
    log: &mut Log,
) -> String {
    let mut given = setting.pattern.background.clone();
    let line = given.line();
    if let Background::Chebyshev(all) = &mut given {
        let further = setting.input.further_background.iter();
        all.extend(further.map(|&item| At { line, item }));
    }
    let given = &given;
    let two_theta = &data.kept.two_theta;
    let range = [two_theta[0], two_theta[two_theta.len() - 1]];
    match given {
        Background::Linear(points) | Background::Spline(points) => {
            no_polynomial(terms, links);
            return through_points(given, points, data.scan, range, links, log);
        }
        Background::File(_) | Background::Filter(_) => {
            no_polynomial(terms, links);
            if setting.input.background.is_none() {
                log.fatal(line, "background", "its file (.bac) is missing");
            }
            return from_file(setting, given, data.whole.two_theta.len(), links, log);
        }
        _ => {}
    }
    let mut keys = String::new();
    if let Background::Debye {
        amplitudes,
        distances,
        ..
    } = given
    {
        let used: Vec<(&Param, &Param)> = amplitudes
            .iter()
            .zip(distances)
            .filter(|(amplitude, _)| is_active(**amplitude))
            .collect();
        if !used.is_empty() {
            let one = Unit::scale(1.0);
            let mut starts = Vec::new();
            for (i, (amplitude, distance)) in used.into_iter().enumerate() {
                for (label, param) in [("debye", amplitude), ("distance", distance)] {
                    let name = format!("pattern/background/{label}{}", i + 1);
                    links.set(&name, param.item.value.get());
                    links.refine(name, *param, one, log);
                }
                starts.push(distance.item.value.get());
            }
            if starts.iter().any(|r| *r <= 0.0) {
                log.fatal(line, "background", "a distance is not positive");
            }
            keys = format!("distances = {starts:?}\n");
        }
    }
    let inverse = given.inverse();
    if inverse.iter().any(|param| is_active(*param)) {
        for (n, param) in (1..).zip(inverse) {
            let name = format!("pattern/background/inverse{n}");
            links.set(&name, param.item.value.get());
            links.refine(name, *param, Unit::scale(1.0), log);
        }
        keys = format!("inverse = {{ at = 1.0, terms = {} }}\n", inverse.len());
    }
    let origin = setting.pattern.optics.item.bkpos.get();
    if origin == 0.0 {
        log.fatal(setting.pattern.optics.line, "Bkpos", "is zero");
        return keys;
    }
    let half = first_node(setting, data);
    let coefficients = given.smooth();
    let unit = |i: usize| {
        let mut row = vec![0.0; coefficients.len()];
        row[i] = 1.0;
        row
    };
    let mut moves = moves(coefficients.iter().copied().enumerate(), unit, links);
    let rates: Vec<Vec<f64>> = moves.iter().map(|m| m.rates.clone()).collect();
    let series = given.series(&rates, origin, half, data.scan, range);
    if series.deviation > 0.0 {
        let reason = format!(
            "fitted with {} Chebyshev terms, off by up to {:.3}",
            series.coefficients.len(),
            series.deviation
        );
        log.note(line, "background", reason);
    }
    *terms = series.coefficients.len();
    for (one, rates) in moves.iter_mut().zip(series.moves) {
        one.rates = rates;
    }
    let name = |i| format!("pattern/background/{i}");
    links.curve(series.coefficients, moves, name);
    keys
}

fn background_peaks(peaks: &[BackgroundPeak], links: &mut Links, log: &mut Log) -> String {
    if peaks.is_empty() {
        return String::new();
    }
    let value = |param: Param| param.item.value.get();
    let mut texts = Vec::new();
    for (i, peak) in peaks.iter().enumerate() {
        let of = |j: usize| {
            let own: Vec<f64> = peak.sides.iter().map(|side| value(side[j])).collect();
            match own[..] {
                [one] => format!("{one:?}"),
                _ => format!("{own:?}"),
            }
        };
        texts.push(format!(
            "{{ position = {:?}, area = {:?}, fwhm = {}, eta = {} }}",
            value(peak.position),
            value(peak.area),
            of(0),
            of(1)
        ));
        let mut own = vec![("position", peak.position), ("area", peak.area)];
        match peak.sides[..] {
            [[fwhm, eta]] => own.extend([("fwhm", fwhm), ("eta", eta)]),
            [left, right] => own.extend([
                ("fwhm_left", left[0]),
                ("fwhm_right", right[0]),
                ("eta_left", left[1]),
                ("eta_right", right[1]),
            ]),
            _ => {}
        }
        for (label, param) in own {
            let name = format!("pattern/background/{label}{}", i + 1);
            links.set(&name, value(param));
            links.refine(name, param, Unit::scale(1.0), log);
        }
    }
    format!("peaks = [{}]\n", texts.join(", "))
}

/// What a refinement can change: for each number the sum over its bearers of the multiplier times
/// `effect`, for a parameter refined without a number its own.
fn moves(
    params: impl IntoIterator<Item = (usize, Param)>,
    effect: impl Fn(usize) -> Vec<f64>,
    links: &mut Links,
) -> Vec<Move> {
    let mut moves: BTreeMap<(u32, usize), Move> = BTreeMap::new();
    for (i, param) in params {
        if !links.refines(param) || param.item.multiplier() == 0.0 {
            continue;
        }
        let number = param.item.parameter();
        let effect = effect(i);
        let own = if number == 0 { i } else { 0 };
        let entry = moves.entry((number, own)).or_insert_with(|| Move {
            param,
            rates: vec![0.0; effect.len()],
        });
        for (sum, one) in entry.rates.iter_mut().zip(effect) {
            *sum += param.item.multiplier() * one;
        }
    }
    moves.into_values().collect()
}

/// Whether it is the same value of the control file, not only an equal one.
fn is_one(a: &Param, b: &Param) -> bool {
    a.line == b.line && a == b
}

/// A corner of the background: `height` and, by its `share`, the height of the `next` point.
struct Knot {
    at: f64,
    height: Param,
    next: Param,
    share: f64,
}

impl Knot {
    fn new(at: f64, height: Param) -> Self {
        Self {
            at,
            height,
            next: height,
            share: 0.0,
        }
    }
}

/// By calculations with the program it goes through the points as they are written and takes the
/// line to the next once a position is reached. A point not beyond those before it thus makes a
/// step at the farthest of them, down or up to the line from this point to the next.
fn walk(points: &[Point]) -> Vec<Knot> {
    const STEP: f64 = 1e-9;
    let mut knots = vec![Knot::new(points[0].two_theta.get(), points[0].value)];
    let mut is_behind = false;
    for (i, point) in points.iter().enumerate().skip(1) {
        let (at, farthest) = (point.two_theta.get(), knots[knots.len() - 1].at);
        if at <= farthest {
            is_behind = true;
            if i + 1 < points.len() {
                continue;
            }
        }
        if is_behind {
            let last = knots.len() - 1;
            knots[last].at -= STEP * farthest.abs();
            let from = if at <= farthest {
                point
            } else {
                &points[i - 1]
            };
            let start = from.two_theta.get();
            let share = if at <= farthest {
                0.0
            } else {
                (farthest - start) / (at - start)
            };
            knots.push(Knot {
                at: farthest,
                height: from.value,
                next: point.value,
                share,
            });
            is_behind = false;
        }
        if at > farthest {
            knots.push(Knot::new(at, point.value));
        }
    }
    knots
}

fn through_points(
    given: &Background,
    points: &[Point],
    scan: [f64; 2],
    range: [f64; 2],
    links: &mut Links,
    log: &mut Log,
) -> String {
    let line = given.line();
    let is_spline = matches!(given, Background::Spline(_));
    if points.len() < 2 {
        log.fatal(line, "background", "it needs two points");
        return String::new();
    }
    let (first, last) = (points[0].value, points[points.len() - 1].value);
    let mut knots;
    if is_spline {
        // By calculations with the program the last height is also that at the end of the data,
        // and below the first point the background is level.
        knots = Vec::from_iter(points.iter().map(|p| Knot::new(p.two_theta.get(), p.value)));
        if knots[knots.len() - 1].at < scan[1] {
            knots.push(Knot::new(scan[1], last));
        }
        if range[0] < knots[0].at || !knots.windows(2).all(|w| w[0].at < w[1].at) {
            return through_corners(&knots, range, line, links, log);
        }
    } else {
        knots = walk(points);
        // The program keeps the outer heights, the engine goes on with the slope.
        if range[0] < knots[0].at {
            knots.insert(0, Knot::new(range[0], first));
        }
        if range[1] > knots[knots.len() - 1].at {
            knots.push(Knot::new(range[1], last));
        }
    }
    let mut list = Vec::new();
    let mut heights: Vec<(Param, Vec<(String, Unit)>)> = Vec::new();
    for (i, knot) in knots.into_iter().enumerate() {
        let name = format!("pattern/background/point{}", i + 1);
        let of = |param: Param| param.item.value.get();
        let (mut own, next) = (1.0 - knot.share, knot.share);
        let value = own * of(knot.height) + next * of(knot.next);
        links.set(&name, value);
        list.push(format!("[{:?}, {value:?}]", knot.at));
        let mut parts = Vec::new();
        let first = if next == 0.0 {
            (knot.height, Unit::scale(1.0))
        } else {
            let (a, b) = (knot.height.item, knot.next.item);
            let is_same = a.parameter() == b.parameter() && a.parameter() != 0;
            if is_same && links.refines(knot.height) && a.multiplier() != 0.0 {
                own += next * b.multiplier() / a.multiplier();
            } else {
                let unit = Unit::meeting(next, of(knot.next), value);
                parts.push((knot.next, unit));
            }
            (knot.height, Unit::meeting(own, of(knot.height), value))
        };
        parts.push(first);
        for (param, unit) in parts {
            let named = (name.clone(), unit);
            match heights.iter_mut().find(|(other, _)| is_one(other, &param)) {
                Some((_, names)) => names.push(named),
                None => heights.push((param, vec![named])),
            }
        }
    }
    for (height, names) in heights {
        links.refine_together(names, height, log);
    }
    let kind = if is_spline { "spline" } else { "linear" };
    format!(
        "points = [{}]\ninterpolation = \"{kind}\"\n",
        list.join(", ")
    )
}

/// A spline that the engine does not draw, by straight lines.
fn through_corners(
    points: &[Knot],
    range: [f64; 2],
    line: usize,
    links: &mut Links,
    log: &mut Log,
) -> String {
    let at: Vec<f64> = points.iter().map(|p| p.at).collect();
    let heights: Vec<f64> = (points.iter().map(|p| p.height.item.value.get())).collect();
    let Some(spline) = Spline::new(&at) else {
        let reason = "two points of the spline are at one place, for which there is no curve";
        log.fatal(line, "background", reason);
        return String::new();
    };
    let Some(Corners { at, shares }) = spline.corners(&heights, range) else {
        let reason = "the spline swings too far between two of its points";
        log.fatal(line, "background", reason);
        return String::new();
    };
    let height =
        |knot: usize| -> f64 { shares.iter().zip(&heights).map(|(s, y)| s[knot] * y).sum() };
    // The height at the end of the data is that of the last point.
    let mut effects: Vec<(Param, Vec<f64>)> = Vec::new();
    for (point, shares) in points.iter().zip(&shares) {
        match effects.last_mut() {
            Some((param, sum)) if is_one(param, &point.height) => {
                sum.iter_mut().zip(shares).for_each(|(sum, s)| *sum += s);
            }
            _ => effects.push((point.height, shares.clone())),
        }
    }
    let params = effects.iter().map(|(param, _)| *param).enumerate();
    let moves = moves(params, |i| effects[i].1.clone(), links);
    let coefficients: Vec<f64> = (0..at.len()).map(height).collect();
    let reason = format!(
        "the spline of the program, whose points are not in order or begin above the data, as \
         straight lines between {} points",
        at.len()
    );
    log.note(line, "background", reason);
    let list = at.iter().zip(&coefficients);
    let list: Vec<String> = list.map(|(x, y)| format!("[{x:?}, {y:?}]")).collect();
    let name = |i| format!("pattern/background/point{}", i + 1);
    links.curve(coefficients, moves, name);
    format!(
        "points = [{}]\ninterpolation = \"linear\"\n",
        list.join(", ")
    )
}

fn from_file(
    setting: &Setting,
    given: &Background,
    points: usize,
    links: &mut Links,
    log: &mut Log,
) -> String {
    let mut keys = format!("file = \"{}\"\n", setting.file(BACKGROUND));
    match given {
        Background::File(parameters) => {
            for (label, param) in ["scale", "offset", "stretch", "shift"]
                .into_iter()
                .zip(parameters)
            {
                let mut param = *param;
                if label == "scale" && param.item.value.get() == 0.0 {
                    param.item.value = Number::new(1.0).expect("finite");
                }
                let name = format!("pattern/background/file_{label}");
                links.set(&name, param.item.value.get());
                links.refine(name, param, Unit::scale(1.0), log);
            }
        }
        Background::Filter(At { line, item: given }) => {
            match given.first().copied().map(usize::try_from) {
                Some(Ok(mut window)) if window > 0 => {
                    if 6 * window < points {
                        // By runs of the program.
                        let least = (points as f64 / 6.0).round() as usize + 1;
                        let reason = format!(
                            "{window} of {points} points; the program takes no less than a sixth \
                             of them, and {least} here"
                        );
                        log.note(*line, "FWINDOW", reason);
                        window = least;
                    }
                    if given.get(1).is_some_and(|cycles| *cycles > 1) {
                        let reason = "left out: it says in which cycles the program renews the \
                                  background, and here peaks and background are found together";
                        log.note(*line, "win_cyc", reason);
                    }
                    writeln!(keys, "filter = {window}").expect("a String takes all");
                }
                _ => log.fatal(*line, "FWINDOW", "is not positive"),
            }
        }
        _ => {}
    }
    keys
}

fn check_phase(setting: &Setting, member: &Member, log: &mut Log) {
    let Member {
        phase,
        contribution,
        ..
    } = member;
    let At {
        line,
        item: control,
    } = contribution.control;
    let own: &[i32] = if setting.pattern.flight.is_some() {
        &[0, -1, -3]
    } else if setting.is_white() {
        &[0, 1, 3, -1, -3]
    } else if setting.is_electron() {
        &[0, ELECTRONS]
    } else if setting.is_neutron() {
        &[0, 1, 3]
    } else {
        &[0, 2]
    };
    // Without a list the flag does nothing: a calculated curve is the same for any value.
    let is_list = contribution.list.is_some();
    if is_list && !own.contains(&control.jtyp) {
        let reason = format!("{}: not the radiation of the pattern", control.jtyp);
        log.fatal(line, "Jtyp", reason);
    }
    if setting.is_electron() && is_magnetic(phase) {
        log.fatal(
            phase.control.line,
            "Jbt",
            "moments, which electrons are not scattered by here",
        );
    }
    if is_list {
        // See `list::tables`.
    } else if is_extracted(phase) {
        if !matches!(control.irf, 0..=2) {
            let of = match phase.waves.is_empty() {
                true if control.irf > 0 => {
                    "for all reflections of the group, with those its file leaves out"
                }
                true => "for all reflections of the group",
                false => "for all satellites, and for all main reflections if there are any",
            };
            let reason = format!("extraction starts from equal intensities, {of}");
            log.note(line, "Irf", reason);
        }
    } else if control.irf == -1 && is_magnetic(phase) {
        // Its reflections come from the symbol all the same.
    } else if control.irf == 3 && phase.superspace.is_some() {
        // See `reflections::known`.
    } else if !matches!(control.irf, 0..=2) && listed(phase).is_none() {
        log.drop(
            line,
            "Irf",
            format!("{}: reflections from a file", control.irf),
        );
    }
    if let Some(extra) = phase.extra {
        let item = extra.item;
        let labels = ["Hel", "Ter", "N_Domains"];
        let domains = if is_list { 0 } else { item.domains };
        let is_read = matches!(phase.control.item.jbt.abs(), 1 | 10);
        let helix = if is_read { 0 } else { item.hel };
        for text in set(&labels, &[helix, item.ter, domains]) {
            log.drop(extra.line, "Hel Ter N_Domains", text);
        }
    }
    let orientation = contribution.orientation;
    let own = [
        orientation.item.rmu_a,
        orientation.item.rmu_b,
        orientation.item.rmu_c,
    ];
    let has_effect = is_list || setting.specimen() == Specimen::Film;
    if !has_effect && own.iter().any(|v| v.get() != 0.0) {
        let reason = "have no effect in the program with this kind of pattern";
        log.note(orientation.line, "RMua RMub RMuc", reason);
    }
    for command in &phase.commands {
        let mut reason = format!("{:?}", command.item);
        let keyword = command.item.split_whitespace().next().unwrap_or_default();
        let keyword = keyword.to_uppercase();
        const WRITES: [(&str, &str); 5] = [
            ("SAVE_MAG_STRF", "the magnetic structure factors"),
            ("MAG_MERGE", "a merged list of magnetic reflections"),
            ("MULTCELL", "the magnetic structure in a supercell"),
            ("CONTENT", "the input of another program"),
            ("GENERATE_NEW_IRF", "a resolution file"),
        ];
        if let Some((_, what)) = WRITES.iter().find(|(word, _)| *word == keyword) {
            reason += " only writes ";
            reason += what;
            let ours = match keyword.as_str() {
                "MAG_MERGE" => Some("reflections RESULT --out merged.int"),
                "SAVE_MAG_STRF" => Some("reflections RESULT --out factors.mstf"),
                "GENERATE_NEW_IRF" => Some("resolution RESULT --out own.irf"),
                "MULTCELL" => Some("draw RESULT --out cells.mcif"),
                "CONTENT" => Some("reflections RESULT --out own.cdr"),
                _ => None,
            };
            if let Some(ours) = ours {
                reason += &format!(", as `braggfit {ours}` does");
            }
            log.note(command.line, "command", reason);
            continue;
        }
        if ["DLIM", "MDLIM"].contains(&keyword.as_str()) && !is_list {
            if keyword == "MDLIM" && !is_magnetic(phase) {
                reason += " has no effect: the phase has no moments";
                log.note(command.line, "command", reason);
            } else if keyword == "MDLIM" && !(is_nuclear(phase) && phase.waves.is_empty()) {
                reason += " holds for all that the moments scatter, where FullProf cuts it at the \
                           reflections of the nuclei alone and leaves satellites and purely \
                           magnetic phases whole";
                log.note(command.line, "command", reason);
            }
            continue;
        }
        if magnetic::is_effective(&command.item) && is_magnetic(phase) {
            if magnetic::effective(phase).is_some() {
                continue;
            }
            if phase.control.item.nvk >= 0 {
                reason += " has no effect without a negative Nvk";
                log.note(command.line, "command", reason);
                continue;
            }
        }
        if layers::is_layer(&command.item) && !is_extracted(phase) {
            continue;
        }
        if keyword == "FILE_HKL" && listed(phase).is_some() {
            continue;
        }
        // Of cones, of a superspace and beside extracted intensities there are none.
        if domains::is_domain(&command.item) && matches!(phase.control.item.jbt.abs(), 1 | 10) {
            continue;
        }
        log.drop(command.line, "command", reason);
    }
}

/// What the numbers are in the file of a phase of constant relative intensities.
fn listed(phase: &Phase) -> Option<&'static str> {
    match phase.control.item.jbt {
        3 => Some("area"),
        -3 => Some("reduced_amplitude"),
        _ => None,
    }
}

/// `param` for a quantity that the engine refuses below zero: held there, without its codeword.
fn nonnegative(param: Param, item: &str, links: &Links, log: &mut Log) -> Param {
    let given = param.item.value.get();
    if given >= 0.0 {
        return param;
    }
    let mut reason = format!("{given} is negative; zero takes its place");
    if links.can_move(param) {
        reason += match param.item.parameter() {
            0 => " and stays fixed".to_owned(),
            number => format!(", without its tie to the other values of number {number}"),
        }
        .as_str();
    }
    log.drop(param.line, item, reason);
    At {
        line: param.line,
        item: Coded::default(),
    }
}

/// The place with its cut-off digits mended where symmetry needs the fraction itself; what is free
/// on the site stays as given.
fn settled(group: &SpaceGroup, given: [f64; 3]) -> [f64; 3] {
    let near = given.map(exact);
    let mut sum = [0.0; 3];
    let mut count = 0.0;
    for operation in group.operations() {
        let shift = magnetic::translation(operation);
        let rotation = operation.rotation().map(|row| row.map(f64::from));
        let image = |xyz: [f64; 3]| -> [f64; 3] {
            let turned = apply(&rotation, xyz);
            std::array::from_fn(|i| turned[i] + shift[i])
        };
        let moved = image(near);
        let cells: [f64; 3] = std::array::from_fn(|i| (moved[i] - near[i]).round());
        if (0..3).all(|i| (moved[i] - near[i] - cells[i]).abs() <= TOLERANCE) {
            let own = image(given);
            sum = std::array::from_fn(|i| sum[i] + own[i] - cells[i]);
            count += 1.0;
        }
    }
    std::array::from_fn(|i| {
        let mean = sum[i] / count;
        let is_same = |value: &f64| (mean - value).abs() < 1.0e-12;
        [given[i], near[i]]
            .into_iter()
            .find(is_same)
            .unwrap_or(mean)
    })
}

/// The twelfth that a coordinate cut off after a few digits stands for.
fn exact(value: f64) -> f64 {
    let twelfth = (12.0 * value).round() / 12.0;
    if (value - twelfth).abs() < 5.0e-5 {
        twelfth
    } else {
        value
    }
}

/// E_tot/mc² of an atom: Lunney, Pearson & Thibault, Rev. Mod. Phys. 75 (2003) 1021, eq. (A4).
fn binding(z: u8) -> f64 {
    let z = f64::from(z);
    (14.4381 * z.powf(2.39) + 1.55468e-6 * z.powf(5.35)) / 510_998.95
}

/// Kα1, Kα2 or their mean.
fn is_cobalt(wavelength: f64) -> bool {
    (1.785..1.796).contains(&wavelength)
}

/// The file with each atom of type `ZE`, which marks a place and scatters nothing, as an empty
/// site, or none without any.
fn without_scattering(pcr: &Pcr, log: &mut Log) -> Option<Pcr> {
    let named = pcr.patterns.iter().flat_map(|pattern| &pattern.scattering);
    if (named.clone()).any(|own| own.item.name.eq_ignore_ascii_case(MARKER)) {
        return None;
    }
    let mut pcr = pcr.clone();
    let atoms = pcr.phases.iter_mut().flat_map(|phase| &mut phase.atoms);
    let mut found = false;
    for atom in atoms.filter(|atom| atom.kind.eq_ignore_ascii_case(MARKER)) {
        let reason = "scatters nothing; it is written as carbon that fills none of its site";
        log.note(atom.numbers.line, &atom.label, reason);
        atom.kind = "C".into();
        atom.site.occ.item = Coded::default();
        atom.site.biso.item.code = Number::default();
        found = true;
    }
    found.then_some(pcr)
}

/// `TI+4` is Ti4+ in the tables.
pub(crate) fn species(kind: &str) -> Option<String> {
    let letters: String = kind.chars().take_while(char::is_ascii_alphabetic).collect();
    let mut symbol = letters.to_ascii_lowercase();
    symbol.get_mut(..1)?.make_ascii_uppercase();
    if symbol == "D" {
        symbol = "H".into();
    }
    xray_species_metadata(&symbol)?;
    let rest = &kind[letters.len()..];
    let digits: String = rest.chars().filter(char::is_ascii_digit).collect();
    let signs: String = rest.chars().filter(|c| !c.is_ascii_digit()).collect();
    match (signs.as_str(), digits.as_str()) {
        ("", "") => Some(symbol),
        ("+" | "-", "") => Some(format!("{symbol}1{signs}")),
        ("+" | "-", _) => Some(format!("{symbol}{digits}{signs}")),
        _ => None,
    }
}

/// Pairs of sin θ/λ and f.
fn table(points: &[At<[Number; 2]>]) -> String {
    let points: Vec<_> = (points.iter())
        .map(|p| format!("[{:?}, {:?}]", p.item[0].get() / 2000.0, p.item[1].get()))
        .collect();
    format!("table = [{}]", points.join(", "))
}

/// f₀ of an atom that does not take it from the tables.
fn form_factor(form: &Form) -> Option<String> {
    match form {
        Form::Tabulated => None,
        Form::Gaussians(values) => {
            let value = |i: usize| values.item.get(i).map_or(0.0, |v| v.get());
            let terms: Vec<_> = (0..4)
                .map(|i| format!("[{:?}, {:?}]", value(2 * i), value(2 * i + 1)))
                .collect();
            let (terms, constant) = (terms.join(", "), value(8));
            Some(format!(
                "{{ gaussians = {{ terms = [{terms}], constant = {constant:?} }} }}"
            ))
        }
        Form::Table(points) => Some(format!("{{ {} }}", table(points))),
    }
}

/// Where the program puts the origin: at a centre of symmetry, if it has a choice.
pub(crate) fn space_group(symbol: &str) -> Option<SpaceGroupInfo> {
    let symbol = symbol.trim();
    let mut words: Vec<String> = symbol.split_whitespace().map(str::to_lowercase).collect();
    words.first_mut()?.make_ascii_uppercase();
    let symbol = words.join(" ");
    if !symbol.contains(':')
        && let Ok(found) = space_group_by_symbol(&format!("{symbol}:2"))
    {
        return Some(found);
    }
    space_group_by_symbol(&symbol).ok()
}

/// Lengths, and angles, that agree to the digits a file holds made equal.
fn without_rounding(cell: UnitCell) -> UnitCell {
    let equal = |value: f64, others: &[f64]| {
        let mut others = others.iter().copied();
        others
            .find(|o| (value - o).abs() <= 1.0e-5 * o)
            .unwrap_or(value)
    };
    let UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    } = cell;
    UnitCell {
        b_angstrom: equal(b, &[a]),
        c_angstrom: equal(c, &[a, b]),
        beta_deg: equal(beta, &[alpha]),
        gamma_deg: equal(gamma, &[alpha, beta]),
        ..cell
    }
}

pub(crate) fn constants(cell: UnitCell) -> [f64; 6] {
    [
        cell.a_angstrom,
        cell.b_angstrom,
        cell.c_angstrom,
        cell.alpha_deg,
        cell.beta_deg,
        cell.gamma_deg,
    ]
}

/// The cell that the group makes of one that does not go with it, from its first constants: that
/// of the system with as many free constants as the group has.
pub(crate) fn asked_for(group: &SpaceGroup, cell: UnitCell) -> Option<(Lattice, UnitCell)> {
    let [a, b, c, alpha, beta, gamma] = constants(cell);
    let of = |[a, b, c, alpha, beta, gamma]: [f64; 6]| UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    };
    let rounded = without_rounding(cell);
    if let Ok(lattice) = Lattice::new(group.clone(), rounded) {
        return Some((lattice, rounded));
    }
    let systems = [
        (4, [a, b, c, 90.0, beta, 90.0]),
        (4, [a, b, c, 90.0, 90.0, gamma]),
        (4, [a, b, c, alpha, 90.0, 90.0]),
        (3, [a, b, c, 90.0, 90.0, 90.0]),
        (2, [a, a, c, 90.0, 90.0, 90.0]),
        (2, [a, a, c, 90.0, 90.0, 120.0]),
        (2, [a, a, a, alpha, alpha, alpha]),
        (1, [a, a, a, 90.0, 90.0, 90.0]),
    ];
    systems.into_iter().find_map(|(free, system)| {
        let lattice = Lattice::new(group.clone(), of(system)).ok()?;
        (lattice.parameter_names().len() == free).then(|| (lattice, of(system)))
    })
}

/// By how much a structure factor exceeds that over the operations without centring and inversion,
/// which the program has in some places.
pub(crate) fn repeats(group: &SpaceGroup) -> f64 {
    let turned = group
        .rotations()
        .contains(&[[-1, 0, 0], [0, -1, 0], [0, 0, -1]]);
    ((1 + centring_vectors(group).len()) * if turned { 2 } else { 1 }) as f64
}

struct Structure {
    toml: String,
    cif: String,
    /// By how much the program's intensities exceed ours at the same scale.
    intensity: f64,
    /// See [`repeats`].
    repeats: f64,
    /// The mean of the program's preferred orientation, which is one here.
    textured: f64,
    /// Of the atoms, in their order.
    labels: Vec<String>,
    /// Of bodies and restraints.
    tables: Vec<String>,
    known: Option<Known>,
    /// `[phase.magnetic]`, or empty.
    magnetic: String,
    sizes: Vec<Result<magnetic::Held, &'static str>>,
}

fn structure(
    setting: &Setting,
    member: &Member,
    cell_owner: &str,
    polarized: f64,
    links: &mut Links,
    log: &mut Log,
) -> Option<Structure> {
    let Member {
        phase,
        contribution,
        name,
        ..
    } = member;
    let control = &phase.control;
    let lebail = is_extracted(phase);
    if control.item.nvk != 0 && !is_magnetic(phase) && !lebail {
        let reason =
            "the satellites of a phase without moments; only a magnetic structure has them";
        log.drop(control.line, "Nvk", reason);
    }
    let symbol = &phase.space_group;
    let wave = phase.superspace.as_ref();
    let average = match wave.map(|wave| superspace::average(wave, &symbol.item)) {
        Some(Err(issue)) => {
            log.fatal(issue.line, &issue.item, issue.reason);
            return None;
        }
        Some(Ok(average)) => {
            let unit = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
            let members = average.1.group.operations();
            let lattice = members.iter().filter(|o| o.rotation() == unit).count();
            if lattice == 1 && !symbol.item.starts_with(['P', 'p']) {
                let reason = format!(
                    "{}: no centring among the generators, so the lattice is primitive, as in FullProf",
                    symbol.item
                );
                log.note(symbol.line, "superspace group", reason);
            }
            Some(average)
        }
        None => None,
    };
    let known = match average {
        None if let Some(own) = setting.input.magnetic_operations.get(&member.number) => {
            let place = |text: &String| symbol.at(text.clone());
            let places: Vec<_> = own.operators.iter().map(place).collect();
            match superspace::in_space(&places, &symbol.item) {
                Ok((info, own)) => Some((info, Some(own))),
                Err(issue) => {
                    log.fatal(issue.line, &issue.item, issue.reason);
                    return None;
                }
            }
        }
        Some((_, own)) if lebail && let Some(info) = superspace::standard(&own.group) => {
            Some((info, None))
        }
        Some((info, own)) => Some((info, Some(own))),
        None => space_group(&symbol.item).map(|info| (info, None)),
    };
    let Some((info, mut own)) = known.or_else(|| {
        let (primitive, own) = centred_triclinic(&symbol.item)?;
        Some((space_group(primitive)?, Some(own)))
    }) else {
        log.fatal(
            symbol.line,
            "space group",
            format!("{:?} is not a known symbol", symbol.item),
        );
        return None;
    };
    if let Some(user) = &phase.symmetry {
        let of_symbol = own.as_ref().map_or(&info.space_group, |own| &own.group);
        let own_group = match is_nuclear(phase) {
            true => own_group,
            false => closure,
        };
        match own_group(user, &symbol.item, of_symbol) {
            Ok(given) => own = Some(given),
            Err(issue) => {
                log.fatal(issue.line, &issue.item, issue.reason);
                return None;
            }
        }
    }
    let group = own.as_ref().map_or(&info.space_group, |own| &own.group);
    let cell = contribution.cell;
    let [a, b, c, alpha, beta, gamma] = cell.values()[..] else {
        unreachable!("six items")
    };
    let value = |param: Param| param.item.value.get();
    let unit_cell = UnitCell {
        a_angstrom: value(a),
        b_angstrom: value(b),
        c_angstrom: value(c),
        alpha_deg: value(alpha),
        beta_deg: value(beta),
        gamma_deg: value(gamma),
    };
    let mut made = Lattice::new(group.clone(), unit_cell).map(|lattice| (lattice, unit_cell));
    if made.is_err()
        && let Some((lattice, asked)) = asked_for(group, unit_cell)
    {
        let list = |cell: UnitCell| constants(cell).map(|x| x.to_string()).join(" ");
        let reason = format!(
            "the symmetry asks for {}, which the program takes for {}",
            list(asked),
            list(unit_cell)
        );
        log.note(a.line, "cell", reason);
        made = Ok((lattice, asked));
    }
    let (lattice, unit_cell) = match made {
        Ok(made) => made,
        Err(error) => {
            let of = match &phase.symmetry {
                Some(_) => "the operators of the phase",
                None => symbol.item.as_str(),
            };
            log.fatal(a.line, "cell", format!("does not go with {of}: {error}"));
            return None;
        }
    };
    refine_cell(&lattice, &unit_cell, &cell.values(), cell_owner, links, log);
    let partial = match lebail || listed(phase).is_some() {
        true => None,
        false => partial::partial(member, group, log),
    };
    let split;
    let (member, phase, group) = match &partial {
        Some(partial) => {
            let group = &partial.own.group;
            partial::hold_cell(&lattice, group, unit_cell, cell_owner, links);
            split = Member {
                phase: &partial.phase,
                name: name.clone(),
                counts: &partial.counts,
                ..*member
            };
            (&split, &split.phase, group)
        }
        None => (member, phase, group),
    };

    let mut toml = String::new();
    if lebail {
        toml.push_str("lebail = true\n");
    }
    let mut textured = 1.0;
    if !lebail {
        let (key, factor) = poles::texture(setting, contribution, name, links, log);
        toml.push_str(&key);
        textured = factor;
    }

    toml.push_str(own_shifts(setting, contribution, name, links, log));
    let amplitudes = links.amplitudes(name);
    if !amplitudes.is_empty() {
        writeln!(toml, "amplitudes = {amplitudes:?}").ok()?;
    }

    let own = partial
        .as_ref()
        .map(|partial| &partial.own)
        .or(own.as_ref());
    if let Some(own) = own {
        writeln!(toml, "symmetry = {:?}", own.entries).ok()?;
    }
    let crystal = Crystal::new(group, std::array::from_fn(|i| value(cell.values()[i])));
    let npr = peaks::function(setting, member.contribution);
    if contribution.list.is_none() {
        let axis = match (&setting.pattern.flight, &setting.pattern.energy) {
            (Some(flight), _) => Some(Axis::Time(value(flight.law.dtt1))),
            (_, Some(_)) => Some(Axis::Energy(energy::law(setting, log)?.strain())),
            _ => {
                let wavelength = setting.pattern.optics.item.lambda1.get();
                (npr == 7 || member.peak_forms.is_some()).then_some(Axis::Degrees(wavelength))
            }
        };
        for line in anisotropy(member, axis, group, &crystal, links, log) {
            toml.push_str(&line);
            toml.push('\n');
        }
    } else if !contribution.anisotropic.is_empty() {
        let reason = "special reflections of integrated intensities: without effect in the program";
        log.note(contribution.control.line, "Nsp_Ref", reason);
    }

    let mut cif = format!("data_{name}\n");
    for (tag, value) in [
        ("length_a", unit_cell.a_angstrom),
        ("length_b", unit_cell.b_angstrom),
        ("length_c", unit_cell.c_angstrom),
        ("angle_alpha", unit_cell.alpha_deg),
        ("angle_beta", unit_cell.beta_deg),
        ("angle_gamma", unit_cell.gamma_deg),
    ] {
        writeln!(cif, "_cell_{tag} {value}").ok()?;
    }
    writeln!(cif, "_symmetry_space_group_name_H-M '{}'", info.hm_symbol).ok()?;
    writeln!(
        cif,
        "_symmetry_space_group_name_Hall '{}'",
        info.hall_symbol
    )
    .ok()?;
    if let Some(given) = contribution.texture().filter(|_| !lebail) {
        let entries = own.map_or(&[][..], |own| &own.entries);
        let cell = std::array::from_fn(|i| value(cell.values()[i]));
        let phase = (name.as_str(), cif.as_str(), entries);
        let key = texture::series(setting, given, phase, (&crystal, cell), links, log);
        toml.extend(key);
    }
    let mut intensity = 1.0;
    let mut labels = Vec::new();
    let mut tables = Vec::new();
    let mut magnetic = String::new();
    let mut sizes = Vec::new();
    if !phase.atoms.is_empty() && (lebail || listed(phase).is_some()) {
        let reason = "are not used in profile matching";
        log.note(phase.control.line, "atoms", reason);
    }
    if let Some(amount) = listed(phase) {
        let line = phase.control.line;
        if contribution.control.item.irf != 2 {
            log.fatal(
                line,
                "Irf",
                "constant relative intensities need the value 2",
            );
        }
        writeln!(
            toml,
            "intensities = {{ path = \"{}\", amount = \"{amount}\" }}",
            setting.file(&format!("{name}.int"))
        )
        .ok()?;
        intensity = if amount == "area" {
            // As observed: the polarisation is in them.
            1.0 / polarized
        } else {
            let unit = if setting.is_neutron() { 100.0 } else { 1.0 };
            unit / repeats(group).powi(2)
        };
    } else if lebail {
        magnetic = satellites(setting, member, group, links, log)?;
    } else {
        Sites {
            intensity,
            labels,
            tables,
            magnetic,
            sizes,
        } = atoms(
            setting,
            member,
            (group, unit_cell),
            &mut toml,
            &mut cif,
            links,
            log,
        )?;
        if let Some(partial) = &partial {
            partial.tie(name, &labels, unit_cell, links)?;
        }
        if phase.atoms.iter().any(|atom| atom.density.is_some()) {
            intensity /= repeats(group).powi(2);
        }
    }
    let mut structure = Structure {
        toml,
        cif,
        intensity,
        repeats: repeats(group),
        textured,
        labels,
        tables,
        magnetic,
        known: reflections::known(setting.input, member, group, log),
        sizes,
    };
    if !lebail {
        let own = restraints(phase, name, group, &structure, log);
        structure.tables.extend(own);
        let own = restraints_of_moments(setting, phase, name, &structure, log);
        structure.tables.extend(own);
    }
    Some(structure)
}

fn refine_cell(
    lattice: &Lattice,
    cell: &UnitCell,
    params: &[Param],
    phase: &str,
    links: &mut Links,
    log: &mut Log,
) {
    let jacobian = (lattice.values_from_cell(*cell)).and_then(|v| lattice.cell_jacobian(&v));
    let Ok(jacobian) = jacobian else {
        log.fatal(params[0].line, "cell", "is not a possible one");
        return;
    };
    let names = lattice.parameter_names();
    for row in 3..6 {
        let number = params[row].item.parameter();
        let is_of_edge = (params[..3].iter()).any(|edge| edge.item.parameter() == number);
        let is_fixed = jacobian[row * names.len()..][..names.len()]
            .iter()
            .all(|share| *share == 0.0);
        if is_fixed && links.can_move(params[row]) && !is_of_edge {
            let reason = "the symmetry fixes this angle, so its codeword is left out";
            log.note(
                params[row].line,
                ["alpha", "beta", "gamma"][row - 3],
                reason,
            );
        }
    }
    for (j, name) in names.iter().enumerate() {
        let name = name.trim_end_matches("_angstrom").trim_end_matches("_deg");
        let moved = (0..6).filter(|row| jacobian[row * names.len() + j] != 0.0);
        // A pattern's own cell differs from that of the CIF.
        if phase.contains('/')
            && let Some(row) = moved.clone().next()
        {
            links.set(format!("{phase}/{name}"), params[row].item.value.get());
        }
        if let Some(row) = moved.into_iter().find(|&row| links.refines(params[row])) {
            // The codewords move 1/d² = Ah² + … + Fhk: with F as A and B, 120° stays.
            let edges = [0, 1, 2].map(|i| params[i]);
            let number = params[row].item.parameter();
            let shares = |p: &Param| number != 0 && p.item.parameter() == number;
            if row >= 3 && edges.iter().any(shares) {
                let beside: Vec<&Param> =
                    (0..3).filter(|i| i + 3 != row).map(|i| &edges[i]).collect();
                let is_kept = params[row].item.value.get() == 120.0
                    && beside[0].item.value == beside[1].item.value
                    && beside
                        .iter()
                        .all(|p| shares(p) && p.item.multiplier() == params[row].item.multiplier());
                if !is_kept {
                    let reason = "shares its codeword with an edge of the cell; it stays fixed";
                    log.drop(params[row].line, name, reason);
                }
                continue;
            }
            links.refine(
                format!("{phase}/{name}"),
                params[row],
                Unit::scale(1.0),
                log,
            );
        }
    }
}

/// Reduced echelon form of the row-major `N × n` directions values can move in, as the engine
/// names them by the one each starts at.
pub(crate) fn directions<const N: usize>(basis: &[f64]) -> Vec<(usize, [f64; N])> {
    let own = directions_of(N, basis).into_iter();
    own.map(|(axis, direction)| (axis, std::array::from_fn(|i| direction[i])))
        .collect()
}

/// The same for a number of values that is known only at run time.
fn directions_of(len: usize, basis: &[f64]) -> Vec<(usize, Vec<f64>)> {
    let count = basis.len() / len;
    let mut columns: Vec<Vec<f64>> = (0..count)
        .map(|k| (0..len).map(|axis| basis[axis * count + k]).collect())
        .collect();
    let mut axes = Vec::new();
    for axis in 0..len {
        let done = axes.len();
        let Some(pivot) = (done..count).find(|&k| columns[k][axis].abs() > 1.0e-9) else {
            continue;
        };
        columns.swap(done, pivot);
        let scale = columns[done][axis];
        let direction: Vec<f64> = columns[done].iter().map(|v| v / scale).collect();
        for column in &mut columns {
            let factor = column[axis];
            for (value, along) in column.iter_mut().zip(&direction) {
                *value -= factor * along;
            }
        }
        columns[done] = direction;
        axes.push(axis);
    }
    axes.into_iter().zip(columns).collect()
}

/// Free the values of a site that codewords move, along the directions symmetry leaves, and tell
/// which of those directions nothing moves.
fn refine_site(
    names: impl AsRef<[String]>,
    params: impl AsRef<[Param]>,
    units: impl AsRef<[Unit]>,
    free: &[(usize, impl AsRef<[f64]>)],
    links: &mut Links,
    log: &mut Log,
) -> Vec<usize> {
    let (names, params, units) = (names.as_ref(), params.as_ref(), units.as_ref());
    let free: Vec<(usize, &[f64])> = free.iter().map(|(i, d)| (*i, d.as_ref())).collect();
    let mut at_rest = Vec::new();
    let bare = |p: Param| p.item.parameter() == 0;
    let mut follows = vec![0.0; params.len()];
    let mut movers: Vec<Param> = Vec::new();
    let (moving, resting): (Vec<_>, Vec<_>) =
        (free.iter()).partition(|(axis, _)| links.refines(params[*axis]));
    for &(axis, direction) in moving.into_iter().chain(resting) {
        let own = params[axis];
        // A codeword on a dependent value alone moves the free one with it, unless the value
        // already moves as asked along the directions before.
        let is_met = |i: usize, param: Param| {
            let same = |m: &Param| m.item.parameter() == param.item.parameter();
            movers.iter().any(same) && (follows[i] - param.item.multiplier()).abs() < 1.0e-3
        };
        let mover = (0..params.len())
            .find(|&i| direction[i] != 0.0 && links.refines(params[i]) && !is_met(i, params[i]));
        let mover = if links.refines(own) {
            Some(axis)
        } else {
            mover
        };
        let Some(mover) = mover else {
            at_rest.push(axis);
            continue;
        };
        let moved = params[mover];
        let slope = 1.0 / direction[mover];
        let shift = own.item.value.get() - slope * moved.item.value.get();
        let unit = Unit {
            gain: units[axis].gain * slope,
            shift: units[axis].of(shift),
        };
        links.refine(&names[axis], moved, unit, log);
        movers.push(moved);
        for i in 0..params.len() {
            follows[i] += direction[i] * slope * moved.item.multiplier();
        }
    }
    for (i, &param) in params.iter().enumerate() {
        let moves = links.refines(param);
        let asked = if moves { param.item.multiplier() } else { 0.0 };
        let is_free = free.iter().any(|(axis, _)| *axis == i);
        if (is_free && !moves && follows[i] == 0.0) || (follows[i] - asked).abs() < 1.0e-3 {
            continue;
        }
        if links.is_active() && !(bare(param) && moves) {
            let reason = format!(
                "the codeword of {} does not go with the symmetry of the site, which decides \
                 instead",
                names[i]
            );
            log.note(param.line, "codeword", reason);
        }
    }
    at_rest
}

/// The β a site allows: their mean over the operations that leave it in place, in the order 11,
/// 22, 33, 23, 13, 12.
pub(crate) fn tensors(group: &SpaceGroup, xyz: [f64; 3]) -> Vec<(usize, [f64; 6])> {
    let mut sum = [0.0; 36];
    for operation in group.operations() {
        let image = operation.apply_fractional(xyz);
        let is_fixed = image.iter().zip(xyz).all(|(a, b)| {
            let apart = a - b;
            (apart - apart.round()).abs() <= TOLERANCE
        });
        if !is_fixed {
            continue;
        }
        let r = operation.rotation().map(|row| row.map(f64::from));
        for (row, (i, j)) in INDICES.into_iter().enumerate() {
            for (column, (k, l)) in INDICES.into_iter().enumerate() {
                sum[6 * row + column] += r[i][k] * r[j][l];
                if k != l {
                    sum[6 * row + column] += r[i][l] * r[j][k];
                }
            }
        }
    }
    // The length of a basis is of no consequence, so the sum serves as the mean.
    directions(&sum)
}

struct Placed<'a> {
    atom: &'a Atom,
    label: String,
    xyz: [f64; 3],
    /// Of an atom in a rigid body.
    place: Option<Place>,
    /// Occupancy per unit of the program's Occ, before normalisation.
    per_occ: f64,
    orbit: Vec<[f64; 3]>,
}

impl Placed<'_> {
    fn is_at(&self, xyz: [f64; 3]) -> bool {
        self.orbit.iter().any(|p| {
            (0..3).all(|i| {
                let apart = p[i] - xyz[i];
                (apart - apart.round()).abs() < 1.0e-3
            })
        })
    }
}

struct Sites {
    /// Ratio of |F|² to the program's.
    intensity: f64,
    labels: Vec<String>,
    /// Of rigid bodies.
    tables: Vec<String>,
    /// `[phase.magnetic]`, or empty.
    magnetic: String,
    sizes: Vec<Result<magnetic::Held, &'static str>>,
}

/// The sites, into the CIF and as parameters.
fn atoms(
    setting: &Setting,
    member: &Member,
    (group, cell): (&SpaceGroup, UnitCell),
    toml: &mut String,
    cif: &mut String,
    links: &mut Links,
    log: &mut Log,
) -> Option<Sites> {
    let Member {
        phase,
        contribution,
        name,
        ..
    } = member;
    if phase.atoms.is_empty() {
        log.fatal(
            phase.control.line,
            "Nat",
            "a phase without atoms needs profile matching",
        );
        return None;
    }
    let mut labels: Vec<String> = Vec::new();
    for atom in &phase.atoms {
        let label = plain_name(&atom.label, "atom", &labels);
        if label != atom.label {
            log.note(atom.numbers.line, &atom.label, format!("is called {label}"));
        }
        labels.push(label);
    }
    let edges: [f64; 6] = std::array::from_fn(|i| contribution.cell.values()[i].item.value.get());
    let Bodies {
        places,
        toml: tables,
    } = if phase.control.item.jbt == 4 {
        bodies(phase, name, &labels, (group, edges), links, log)?
    } else {
        Bodies::default()
    };
    let mut units = [Unit::scale(1.0); 3];
    if let Some(layer) = layers::layer(setting, phase, log) {
        toml.push_str(&layer.toml());
        units = layer.units(&edges);
        layer.check(&contribution.cell.values(), links, log);
    }
    let order = group.operations().len() as f64;
    let mut placed: Vec<Placed> = Vec::new();
    for (i, atom) in phase.atoms.iter().enumerate() {
        let line = atom.numbers.line;
        let place = places.get(i).copied().flatten();
        let xyz = place.map_or_else(
            || {
                let given = [atom.site.x, atom.site.y, atom.site.z];
                let given = std::array::from_fn(|i| units[i].of(given[i].item.value.get()));
                settled(group, given)
            },
            |place| place.xyz,
        );
        let orbit = match group.expand_sites(&[xyz], TOLERANCE) {
            Ok(sites) => sites.fractional_xyz,
            Err(error) => {
                log.fatal(line, &atom.label, error.to_string());
                return None;
            }
        };
        let count = member.counts.get(i).copied().unwrap_or(1.0);
        let per_occ = count * order / orbit.len() as f64;
        placed.push(Placed {
            atom,
            label: labels[i].clone(),
            xyz,
            place,
            per_occ,
            orbit,
        });
    }
    let mut modulated = None;
    let mut moments = None;
    if is_magnetic(phase) {
        let positions: Vec<[f64; 3]> = placed.iter().map(|p| p.xyz).collect();
        if let Some(wave) = &phase.superspace {
            let made = superspace(setting, member, wave, &labels, &positions, links, log);
            modulated = Some(made?);
        } else {
            let made = magnetic(setting, member, group, &labels, &positions, links, log);
            moments = Some(made?);
        }
    }
    // The program sums over half of the operators where nuclei and moments share a phase, and with
    // basis functions.
    let has_centre = |s: &Symmetry| s.header.item[1] == 2;
    let is_half = is_magnetic(phase)
        && (is_nuclear(phase) || domains::functions(phase).is_some())
        && phase.symmetry.as_ref().is_some_and(has_centre);
    let centre = if is_half { 0.5 } else { 1.0 };
    if let Some(moments) = &moments {
        for (site, per_occ) in placed.iter_mut().zip(&moments.per_occ) {
            site.per_occ = per_occ.unwrap_or(site.per_occ);
        }
        let mut mates = moments.mates.iter();
        placed.retain(|_| !mates.next().is_some_and(|is_mate| *is_mate));
    }
    // Records of one atom for different propagation vectors do not share the site.
    let vector = |site: &Placed| site.atom.moment.as_ref().map(|m| m.numbers.item[1]);
    // The program leaves the unit of Occ open: at the fullest site the atoms add up to one.
    let full = |site: &Placed| {
        let there = (placed.iter()).filter(|p| p.is_at(site.xyz) && vector(p) == vector(site));
        there
            .map(|p| p.per_occ * p.atom.site.occ.item.value.get())
            .sum::<f64>()
    };
    let fullest = placed.iter().map(full).fold(0.0, f64::max);
    let line = phase.atoms[0].numbers.line;
    let mut unit = 1.0;
    if fullest > 1.01 {
        unit = fullest;
        let reason =
            format!("{name}: Occ is {unit:.4} times m/M; the fullest site is taken as full");
        log.note(line, "Occ", reason);
    } else if fullest < 0.99 {
        let reason =
            format!("{name}: Occ is taken as m/M times the occupancy; no site is then full");
        log.note(line, "Occ", reason);
    }

    cif.push_str(
        "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n",
    );
    let reciprocal = match cell.geometry() {
        Ok(geometry) => geometry.reciprocal_metric,
        Err(error) => {
            log.fatal(contribution.cell.a.line, "cell", error.to_string());
            return None;
        }
    };
    let rhombohedral = phase
        .space_group
        .item
        .trim()
        .to_uppercase()
        .starts_with('R')
        && cell.gamma_deg != 120.0;
    let mut anomalous = Vec::new();
    let mut from_table: Option<(u8, String)> = None;
    let mut lengths = Vec::new();
    let mut forms = Vec::new();
    let mut shells = Vec::new();
    let mut other_curves: Vec<String> = Vec::new();
    let mut tensor_loop = Vec::new();
    for (
        index,
        Placed {
            atom,
            label,
            xyz,
            place,
            per_occ,
            ..
        },
    ) in placed.iter().enumerate()
    {
        let line = atom.numbers.line;
        let shell = match &atom.object {
            Some(object) => match Shell::new(atom, object, (group, edges, *xyz), log) {
                Some(shell) => Some(shell),
                None => continue,
            },
            None => None,
        };
        let given = (setting.pattern.scattering.iter())
            .find(|s| s.item.name.eq_ignore_ascii_case(&atom.kind));
        if let (Some(given), Some(_)) = (given, &atom.density) {
            let reason = "scattering of a kind of density: the program leaves its moment out then; \
                          a line for the element sets the length of the nucleus";
            log.fatal(given.line, &given.item.name, reason);
            continue;
        }
        let form = given.and_then(|s| form_factor(&s.item.form));
        if let Some(Form::Table(_)) = given.map(|s| &s.item.form) {
            let reason = "FullProf joins the points of the form factor by straight lines, here a \
                          spline goes through them; the curve differs where they are far apart";
            log.note(line, label, reason);
        }
        let mut guess = || {
            // Only the start of a free name can tell the element: OIN, CAIN.
            let start = |n| atom.kind.get(..n).and_then(species);
            let kind = [2, 1].into_iter().find_map(start)?;
            let reason = format!(
                "{:?} is taken for {kind}, with its own form factor",
                atom.kind
            );
            log.note(line, label, reason);
            Some(kind)
        };
        // Of a neutron pattern the length says all.
        let has_all = form.is_some() || given.is_some() && setting.is_neutron();
        let of_moment = atom.moment.as_ref().and_then(|_| element(atom));
        let written = shell
            .as_ref()
            .map_or(atom.kind.as_str(), |shell| shell.element);
        let known = of_moment.clone().or_else(|| species(written));
        let Some(kind) = known.or_else(|| has_all.then(&mut guess).flatten()) else {
            let reason = format!("{:?} is not a known kind of atom", atom.kind);
            log.fatal(line, label, reason);
            continue;
        };
        let prefix = format!("{name}/{label}");
        let site = atom.site;
        let model = match SiteCoordinateModel::new(group, *xyz, TOLERANCE) {
            Ok(model) => model,
            Err(error) => {
                log.fatal(line, label, error.to_string());
                continue;
            }
        };
        if place.is_none() {
            let names = ["x", "y", "z"].map(|axis| format!("{prefix}/{axis}"));
            let at_rest = refine_site(
                names.clone(),
                [site.x, site.y, site.z],
                units,
                &directions::<3>(model.basis()),
                links,
                log,
            );
            links.rest(at_rest.into_iter().map(|axis| names[axis].clone()));
        }

        let count = shell.as_ref().map_or(1.0, Shell::count);
        let occ = Unit::scale(per_occ / unit * count);
        let occupancy = occ.of(site.occ.item.value.get());
        links.set(format!("{prefix}/occ"), occupancy);
        links.refine(format!("{prefix}/occ"), site.occ, occ, log);
        if let Some(shell) = &shell {
            let each = per_occ / unit * site.occ.item.value.get();
            shell.refine((atom, &prefix), each, links, log);
            shells.push(format!("{label} = {}", shell.toml()));
        }

        let tensor = place.and_then(|place| place.tensor);
        if let Some(tensor) = tensor {
            tensor_loop.push((label.clone(), tensor));
        }
        let edges: [f64; 3] = std::array::from_fn(|i| reciprocal[i][i].sqrt());
        let sphere = INDICES.map(|(i, j)| reciprocal[i][j] / (edges[i] * edges[j]));
        let mut b = site.biso.item.value.get();
        let is_given =
            |beta: &Beta| is_nuclear(phase) || beta.values().iter().any(|&p| is_active(p));
        let beta = atom.beta.filter(is_given);
        if let Some(beta) = beta {
            b = equivalent(&beta.values(), &contribution.cell.values());
            let Beta {
                b11,
                b22,
                b33,
                b12,
                b13,
                b23,
            } = beta;
            let params = [b11, b22, b33, b23, b13, b12];
            let units: [Unit; 6] = std::array::from_fn(|k| {
                let (i, j) = INDICES[k];
                let length = (reciprocal[i][i] * reciprocal[j][j]).sqrt();
                Unit::scale(1.0 / (2.0 * PI * PI * length))
            });
            let u: [f64; 6] = std::array::from_fn(|k| units[k].of(params[k].item.value.get()));
            tensor_loop.push((label.clone(), u));
            let names = COMPONENTS.map(|c| format!("{prefix}/{c}"));
            refine_site(names, params, units, &tensors(group, *xyz), links, log);
        }
        let b_unit = Unit::scale(DISPLACEMENT);
        let has_tensor_waves = modulated.is_some()
            && (atom.modulation.as_ref()).is_some_and(|waves| {
                let of_crenel = |c: &Crenel| !c.tensors.is_empty();
                !waves.tensors.is_empty() || waves.crenel.as_ref().is_some_and(of_crenel)
            });
        let is_round = beta.is_none() && has_tensor_waves;
        let tensor = if is_round {
            let u = b_unit.of(b);
            tensor_loop.push((label.clone(), sphere.map(|part| u * part)));
            let free = tensors(group, *xyz).into_iter().map(|(pivot, _)| pivot);
            let free = free.filter(|pivot| sphere[*pivot].abs() > 1.0e-9);
            let names = free.map(|pivot| {
                let unit = Unit::scale(DISPLACEMENT * sphere[pivot]);
                (format!("{prefix}/{}", COMPONENTS[pivot]), unit)
            });
            links.refine_together(names.collect(), site.biso, log);
            Some(sphere.map(|part| u * part))
        } else {
            tensor
        };
        if let Some(modulated) = &mut modulated {
            let own = Site {
                index,
                label,
                prefix: &prefix,
                position: *xyz,
                occupancy: occ,
                sphere: (beta.is_some() || is_round).then_some(sphere),
                edges,
            };
            modulated.add(atom, &own, links, log);
        }
        let u = match tensor {
            Some(u) => (u[0] + u[1] + u[2]) / 3.0,
            None => b_unit.of(b),
        };
        let u_name = format!("{prefix}/uiso");
        if beta.is_none() && tensor.is_none() {
            links.set(&u_name, u);
            links.refine(&u_name, site.biso, b_unit, log);
        }
        let [x, y, z] = xyz;
        // PhaseSmith reads no atom whose Uiso is negative; the parameter holds the value.
        let u = u.max(0.0);
        // A CIF takes none below zero; the project gives the value.
        let listed = occupancy.max(0.0);
        writeln!(cif, "{label} {kind} {x:?} {y:?} {z:?} {listed:?} {u:?}").ok()?;

        if !setting.is_neutron()
            && form.is_none()
            && OTHER_CURVES.contains(&kind.as_str())
            && !other_curves.contains(&kind)
        {
            other_curves.push(kind.clone());
        }
        if shell.as_ref().is_some_and(|shell| shell.is_ball) {
            if setting.is_neutron() {
                lengths.push(format!("{label} = 10.0"));
            } else {
                forms.push(format!(
                    "{label} = {{ gaussians = {{ terms = [], constant = 1.0 }} }}"
                ));
                anomalous.push(format!("{label} = [0.0, 0.0]"));
            }
        } else if setting.is_neutron() {
            // The line of a magnetic kind gives no length: that is the element's, by its own line.
            let of_length = match &of_moment {
                Some(element) => (setting.pattern.scattering.iter())
                    .find(|s| s.item.name.eq_ignore_ascii_case(element)),
                _ => given,
            };
            match of_length {
                Some(given) => {
                    let [real, imaginary] =
                        [given.item.dfp, given.item.dfpp].map(|part| 10.0 * part.get());
                    lengths.push(match imaginary {
                        0.0 => format!("{label} = {real:?}"),
                        _ => format!("{label} = [{real:?}, {imaginary:?}]"),
                    });
                }
                None if written.eq_ignore_ascii_case("D") => {
                    lengths.push(format!("{label} = {DEUTERIUM:?}"));
                }
                None => {
                    let line = setting.pattern.optics.line;
                    let reason = "scattering lengths come from the table of the engine and may \
                                  differ from those of the program that wrote the control file";
                    log.note(line, "scattering lengths", reason);
                    let element = kind.trim_end_matches(|c: char| !c.is_alphabetic());
                    let note = match tabulated_length(element, None) {
                        TabulatedLength::Agreed(_) => None,
                        TabulatedLength::Disputed(_, note) => Some(note),
                        TabulatedLength::Refused(reason) => Some(format!(
                            "{reason}: nothing is calculated before `lengths` of the phase gives it"
                        )),
                    };
                    if let Some(note) = note {
                        log.note(line, "scattering lengths", note);
                    }
                }
            }
        } else if setting.is_electron() {
            forms.extend(form.map(|form| format!("{label} = {form}")));
        } else if let Some(given) = given {
            let [real, imaginary] = [given.item.dfp, given.item.dfpp].map(Number::get);
            anomalous.push(format!("{label} = [{real:?}, {imaginary:?}]"));
            forms.extend(form.map(|form| format!("{label} = {form}")));
        } else {
            let element = kind.trim_end_matches(|c: char| !c.is_alphabetic());
            let number = xray_species_metadata(element).map(|s| s.atomic_number);
            from_table = from_table.max(number.map(|z| (z, element.to_owned())));
        }
    }
    if !other_curves.is_empty() {
        let kinds = other_curves.join(" and ");
        let reason = format!(
            "the occupancy and B of {kinds} in {name} will refine to other values than in the \
             program, which has another curve of f₀ for it; to keep that of the program, give its \
             coefficients as form_factors of the phase"
        );
        log.note(setting.pattern.optics.line, "scattering factors", reason);
    }
    if let Some((z, element)) = from_table {
        let line = setting.pattern.optics.line;
        let reason = format!(
            "the intensities differ from those of the program, most for the heaviest atoms, and B \
             and the scale refine to other values, because f′ and f″ come from a newer table; to \
             keep those of the program, give them as anomalous of the phase. The older \
             relativistic term of the program alone makes its f′ lower by {:.3} for {element}, \
             the heaviest such element of {name}",
            2.0 / 3.0 * binding(z)
        );
        log.note(line, "scattering factors", reason);
        if setting.wavelength().is_some_and(is_cobalt) {
            let reason = "the intensities differ from those of the program with Co Kα, for which it \
                          takes f′ and f″ of Cu Kα; those here belong to the wavelength itself";
            log.note(line, "scattering factors", reason);
        }
    }
    if !tensor_loop.is_empty() {
        cif.push_str("loop_\n_atom_site_aniso_label\n");
        for (i, j) in INDICES {
            writeln!(cif, "_atom_site_aniso_U_{}{}", i.min(j) + 1, i.max(j) + 1).ok()?;
        }
        for (label, u) in tensor_loop {
            let u = u.map(|v| format!("{v:?}")).join(" ");
            writeln!(cif, "{label} {u}").ok()?;
        }
    }
    if !lengths.is_empty() {
        writeln!(toml, "lengths = {{ {} }}", lengths.join(", ")).ok()?;
    }
    if !shells.is_empty() {
        writeln!(toml, "shells = {{ {} }}", shells.join(", ")).ok()?;
    }
    if !forms.is_empty() {
        writeln!(toml, "form_factors = {{ {} }}", forms.join(", ")).ok()?;
    }
    match anomalous.is_empty() {
        true if setting.is_neutron() || setting.is_electron() => {}
        true => toml.push_str("anomalous = \"table\"\n"),
        false => writeln!(toml, "anomalous = {{ {} }}", anomalous.join(", ")).ok()?,
    }
    // On rhombohedral axes the program's |F|² is that of the hexagonal cell.
    let points = if rhombohedral { 3.0 } else { 1.0 };
    let (mut magnetic, sizes) = moments.map_or_else(Default::default, |m| {
        toml.push_str(&m.domains);
        (m.toml, m.sizes)
    });
    let mut repeats = 1.0;
    if let Some(modulated) = modulated {
        magnetic = modulated.toml();
        repeats = modulated.repeats();
    }
    Some(Sites {
        intensity: (unit * points * centre * repeats).powi(2),
        labels,
        tables,
        magnetic,
        sizes,
    })
}

/// B of the same mean square displacement as the dimensionless β of exp(−h²β₁₁ − … − 2hkβ₁₂ …).
fn equivalent(beta: &[Param], cell: &[Param]) -> f64 {
    let value = |p: &Param| p.item.value.get();
    let [a, b, c, alpha, beta_angle, gamma] = std::array::from_fn(|i| value(&cell[i]));
    let angle = |v: f64| v.to_radians().cos();
    let metric = [
        a * a,
        b * b,
        c * c,
        2.0 * a * b * angle(gamma),
        2.0 * a * c * angle(beta_angle),
        2.0 * b * c * angle(alpha),
    ];
    let sum: f64 = beta.iter().zip(metric).map(|(b, g)| value(b) * g).sum();
    4.0 / 3.0 * sum
}
