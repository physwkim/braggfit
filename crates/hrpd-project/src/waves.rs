//! The propagation vector of the peaks that the reflections of the phases leave over.

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::Instant;

use hrpd_engine::{Control, Phase};
use hrpd_index::form::{Hkl, System, at, reach};
use hrpd_index::wave::{Basic, search};
pub use hrpd_index::wave::{Indexed, Kind, Options, Satellite, Solution, Wave};
use hrpd_index::{Line, inverse, supercells};
pub use hrpd_index::{MOST_TIMES, Supercell};
use phasesmith_crystallography::{Rational, SymmetryOperation};
use serde::{Deserialize, Serialize};

use crate::index::{all_lines, pattern};
use crate::{ProjectError, Snapshot, structures};

mod around;

pub use around::Around;
use around::supercells_around;

/// What [`crate::Command::Waves`] looks for.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Waves {
    /// Whose list of peaks it is; the only one if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pattern: Option<String>,
    /// Whose cell the satellites are of; the only one if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase: Option<String>,
    /// Every peak in use is a satellite, also where a phase has a reflection.
    #[serde(default)]
    pub all: bool,
    /// How many of the first extra peaks are used.
    #[serde(default = "usual")]
    pub lines: usize,
    #[serde(default)]
    pub options: Options,
    /// Looks for a multiple of the cell instead of a vector, with each edge up to so many times as
    /// long. Of the options only the impurities count then.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub supercell: Option<[i32; 3]>,
    /// By how much a, b, c (Å), α, β and γ (degrees) of the cell may be off in the search for a
    /// multiple. What the symmetry ties stays tied. The cell is as given if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_within: Option<[f64; 6]>,
    /// 0 for all processors.
    #[serde(default)]
    pub threads: usize,
    /// After which the search ends with what it has; 0 for no limit, [`Waves::MINUTES`] if left
    /// out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub minutes: Option<f64>,
}

fn usual() -> usize {
    Waves::LINES
}

impl Default for Waves {
    fn default() -> Self {
        Self {
            pattern: None,
            phase: None,
            all: false,
            lines: Self::LINES,
            options: Options::default(),
            supercell: None,
            cell_within: None,
            threads: 0,
            minutes: None,
        }
    }
}

/// What a search for the propagation vector found.
#[derive(Clone, Debug, PartialEq)]
pub struct Found {
    pub pattern: String,
    pub phase: String,
    /// The best first.
    pub solutions: Vec<Solution>,
    /// The best first, if a multiple of the cell was asked for.
    pub supercells: Option<Vec<Supercell>>,
    /// If the cell was free to move.
    pub around: Option<Around>,
    /// Places of the peaks that the vectors had to explain.
    pub extra: Vec<f64>,
    /// How many of them may belong to something else.
    pub spare: usize,
    /// Peaks in use that a phase has a reflection at.
    pub known: usize,
    /// The minutes after which the search ended before all was tried.
    pub ended_after: Option<f64>,
}

/// A rank that some vector may reach by chance now and then.
const CHANCE: f64 = 3.0;
/// A second vector this near to the first in rank may as well be the right one.
const RIVAL: f64 = 3.0;
/// A cell whose figure of merit is below so many times the next is no surer than the next.
const AHEAD: f64 = 2.0;
/// Told of all that were tried.
const TOLD: usize = 20;
/// A peak within so many widths of a reflection is that reflection.
pub(crate) const APART: f64 = 0.5;

impl Found {
    /// What speaks against the best vector.
    #[must_use]
    pub fn doubts(&self) -> Vec<String> {
        let mut doubts = Vec::new();
        if let Some(minutes) = self.ended_after {
            doubts.push(format!(
                "the search ended after {minutes} min, before all was tried: allow more time, or \
                 only points and lines of the zone"
            ));
        }
        if self.known == 0 && self.around.is_none() {
            doubts.push(format!(
                "no peak is at a reflection of a phase: refine the cell of {} first, or the shift \
                 of the pattern",
                self.phase
            ));
        }
        if let Some(cells) = &self.supercells {
            doubts.extend(self.of_supercells(cells));
            return doubts;
        }
        let Some(best) = self.solutions.first() else {
            doubts.push(
                "no propagation vector explains the extra peaks: allow more of them to be left \
                 over, higher orders, or two vectors"
                    .into(),
            );
            return doubts;
        };
        let free: usize = best.waves.iter().map(|own| own.kind as usize).sum();
        if best.explained <= free {
            doubts.push(format!(
                "{} extra peaks are explained by a vector of {free} free components: more peaks \
                 are needed than components",
                best.explained
            ));
        } else if best.rank < CHANCE {
            doubts.push(format!(
                "the best vector has a rank of {:.1}: below {CHANCE} it may agree by chance",
                best.rank
            ));
        }
        let rival = self.solutions.get(1);
        if rival.is_some_and(|own| own.rank > best.rank - RIVAL) {
            doubts.push("the second vector explains the peaks about as well".into());
        }
        if !best.alike.is_empty() {
            let others: Vec<String> = best.alike.iter().map(written).collect();
            doubts.push(format!(
                "the places of the peaks do not tell the best vector from {}: only the \
                 intensities do",
                others.join(", ")
            ));
        }
        doubts
    }

    fn of_supercells(&self, cells: &[Supercell]) -> Vec<String> {
        let mut doubts = Vec::new();
        let Some(best) = cells.first() else {
            return doubts;
        };
        let left = self.extra.len() - best.explained;
        if left > self.spare {
            doubts.push(format!(
                "the best cell leaves {left} of {} extra peaks: allow longer edges, or look for a \
                 propagation vector, which need not be a fraction",
                self.extra.len()
            ));
        }
        if let Some(Around { free, at_limit }) = self.around {
            if best.explained <= free {
                doubts.push(format!(
                    "{} extra peaks are explained with {free} free constants of the cell: more \
                     peaks are needed than constants",
                    best.explained
                ));
            }
            if at_limit {
                doubts.push("the best cell is at the limit of how far it may move".into());
            }
        }
        // A multiple of the best cell explains the same peaks in any case.
        let holds = |cell: &Supercell| {
            let within = |own: &[i32; 3]| (0..3).all(|i| cell.times[i] % own[i] == 0);
            within(&best.times) || best.alike.iter().any(within)
        };
        let next = cells[1..].iter().find(|cell| !holds(cell));
        if next.is_some_and(|next| best.merit < AHEAD * next.merit) {
            doubts.push(
                "the figure of merit of another cell is about as good: more extra peaks are \
                 needed to tell them apart"
                    .into(),
            );
        }
        if !best.alike.is_empty() {
            let others: Vec<String> = best.alike.iter().map(multiples).collect();
            doubts.push(format!(
                "the places of the peaks do not tell the best cell from {}",
                others.join(", ")
            ));
        }
        doubts
    }
}

/// 2 × 1 × 3
#[must_use]
pub fn multiples([a, b, c]: &[i32; 3]) -> String {
    format!("{a} × {b} × {c}")
}

/// (0.5, 0, 0.2873)
#[must_use]
pub fn written(k: &[f64; 3]) -> String {
    let [x, y, z] = k.map(component);
    format!("({x}, {y}, {z})")
}

/// To four decimals, without zeros at the end.
#[must_use]
pub fn component(x: f64) -> String {
    let text = format!("{x:.4}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" { "0" } else { text }.to_owned()
}

/// 1/d² and indices of the reflections of a phase up to `most`, with l from 0.
pub(crate) fn reflections(phase: &Phase, most: f64) -> Result<Vec<(f64, Hkl)>, String> {
    let long = || {
        format!(
            "{}: the cell is too large for the places of the peaks",
            phase.name
        )
    };
    let own = inverse(phase.cell()).ok_or_else(long)?;
    let [h, k, l] = reach(own, most).ok_or_else(long)?;
    let group = phase.space_group();
    let mut all = Vec::new();
    for h in -h..=h {
        for k in -k..=k {
            for l in 0..=l {
                let q = at(&System::Triclinic.row([h, k, l]), &own);
                let seen = group.is_systematically_absent([h, k, l]) != Ok(true);
                if q > 0.0 && q <= most && seen {
                    all.push((q, [h, k, l]));
                }
            }
        }
    }
    Ok(all)
}

/// The cell of a phase with its centring and rotations.
pub(crate) fn basic(phase: &Phase) -> Basic {
    let group = phase.space_group();
    let turn = |own: &SymmetryOperation| own.rotation();
    let still = turn(&SymmetryOperation::identity());
    let shift = |own: &SymmetryOperation| own.translation().map(Rational::as_f64);
    let centrings = group.operations().iter().filter(|own| turn(own) == still);
    let centrings: Vec<_> = centrings.map(shift).filter(|t| *t != [0.0; 3]).collect();
    let rotations = group.operations().iter().map(turn).collect();
    Basic::new(phase.cell(), &centrings, rotations)
}

struct Sought<'a> {
    pattern: &'a str,
    phase: Phase,
    extra: Vec<Line>,
    known: usize,
}

impl Waves {
    /// Of a search that says nothing about its time.
    pub const MINUTES: f64 = 5.0;
    pub const LINES: usize = 24;
    /// Å and degrees.
    pub const MOST_WITHIN: f64 = 5.0;

    /// One number for the edges, two for edges and angles, or one for each constant of the cell.
    pub fn within(given: &[f64]) -> Result<[f64; 6], String> {
        match *given {
            [edge] => Ok([edge, edge, edge, 0.0, 0.0, 0.0]),
            [edge, angle] => Ok([edge, edge, edge, angle, angle, angle]),
            [a, b, c, alpha, beta, gamma] => Ok([a, b, c, alpha, beta, gamma]),
            _ => Err(
                "how far the cell may move is one number for the edges (Å), two for edges and \
                 angles (degrees), or six"
                    .into(),
            ),
        }
    }

    fn sought<'a>(&'a self, snapshot: &'a Snapshot) -> Result<Sought<'a>, String> {
        let pattern = pattern(self.pattern.as_deref(), snapshot)?;
        let mut patterns = structures(snapshot)?.into_iter();
        let phases = patterns.find(|(name, _)| name == pattern);
        let phases = phases.map_or_else(Vec::new, |(_, own)| own);
        let phase = match (&self.phase, phases.as_slice()) {
            (Some(name), all) => (all.iter().find(|own| own.name == *name))
                .ok_or_else(|| format!("{pattern} has no phase {name}"))?,
            (None, [only]) => only,
            (None, []) => {
                return Err("a propagation vector needs a phase with the cell it is of".into());
            }
            (None, _) => return Err("say of which phase the extra peaks are".into()),
        };
        let lines = all_lines(snapshot, pattern);
        let peaks = snapshot.peaks(pattern).iter().zip(lines);
        let used = peaks.filter(|(own, _)| own.used);
        let used = used.map(|(own, line)| Ok((line?, own.peak.fwhm)));
        let used: Vec<(Line, f64)> = used.collect::<Result<_, String>>()?;
        let most = used.iter().map(|(own, _)| own.q).fold(0.0, f64::max) * 1.02;
        let mut places = Vec::new();
        for phase in &phases {
            places.extend(reflections(phase, most)?.into_iter().map(|(q, _)| q));
        }
        let is_known = |(own, fwhm): &(Line, f64)| {
            let within = own.slope.abs() * own.tolerance.max(APART * fwhm);
            places.iter().any(|q| (q - own.q).abs() <= within)
        };
        let known = used.iter().filter(|own| is_known(own)).count();
        let extra = used.iter().filter(|own| self.all || !is_known(own));
        let mut extra: Vec<Line> = extra.map(|(own, _)| *own).collect();
        extra.sort_by(|a, b| a.q.total_cmp(&b.q));
        extra.truncate(self.lines);
        Ok(Sought {
            pattern,
            phase: phase.clone(),
            extra,
            known,
        })
    }

    pub(crate) fn check(&self, snapshot: &Snapshot) -> Result<(), ProjectError> {
        let check = || {
            self.options.check().map_err(|error| error.to_string())?;
            if (self.minutes).is_some_and(|own| !(own >= 0.0 && own.is_finite())) {
                return Err("the minutes are a number from 0, which is no limit".into());
            }
            if (self.supercell).is_some_and(|all| all.iter().any(|n| !(1..=MOST_TIMES).contains(n)))
            {
                return Err(format!("an edge can be multiplied by 1 to {MOST_TIMES}"));
            }
            if let Some(within) = self.cell_within {
                if self.supercell.is_none() {
                    return Err("only the search for a supercell moves the cell".into());
                }
                let is_far = |own: &f64| !(0.0..=Self::MOST_WITHIN).contains(own);
                if within.iter().any(is_far) || within == [0.0; 6] {
                    return Err(format!(
                        "a constant of the cell can move by 0 to {} Å or degrees, and one of them \
                         has to",
                        Self::MOST_WITHIN
                    ));
                }
            }
            if !(1..=Options::MOST_LINES).contains(&self.lines) {
                return Err(format!(
                    "from 1 to {} extra peaks can be used",
                    Options::MOST_LINES
                ));
            }
            let sought = self.sought(snapshot)?;
            if sought.extra.is_empty() {
                return Err(match sought.known {
                    0 => format!("{} has no peaks in use: find them first", sought.pattern),
                    known => format!(
                        "all {known} peaks in use are at reflections of the phases: add the extra \
                         ones to the list"
                    ),
                });
            }
            Ok(())
        };
        check().map_err(ProjectError::Refused)
    }

    /// Whether it was cancelled, and what it had found by then.
    pub(crate) fn run(
        &self,
        snapshot: &Snapshot,
        control: &Control,
        told: &(dyn Fn(u64) + Sync),
    ) -> Result<(bool, Arc<Found>), String> {
        let sought = self.sought(snapshot)?;
        let basic = basic(&sought.phase);
        let threads = match self.threads {
            0 => std::thread::available_parallelism().map_or(1, usize::from),
            threads => threads,
        };
        let minutes = self.minutes.unwrap_or(Self::MINUTES);
        let start = Instant::now();
        let ended = AtomicBool::new(false);
        let stop = || {
            let late = minutes > 0.0 && start.elapsed().as_secs_f64() > 60.0 * minutes;
            if late {
                ended.store(true, Ordering::Relaxed);
            }
            late || control.is_cancelled()
        };
        let tried = AtomicU64::new(0);
        let count = |more| told(tried.fetch_add(more, Ordering::Relaxed) + more);
        let options = &self.options;
        let spare = options.left(sought.extra.len());
        let words = |error: hrpd_index::IndexError| error.to_string();
        let mut around = None;
        let (solutions, cells) = match (self.supercell, self.cell_within) {
            (None, _) => {
                let all = search(&basic, &sought.extra, options, threads, &count, &stop);
                (all.map_err(words)?, None)
            }
            (Some(most), Some(within)) => {
                let lines = (&*sought.extra, spare);
                let (phase, asked) = (&sought.phase, (most, within));
                let (mut all, own) =
                    supercells_around(phase, lines, asked, threads, &count, &stop)?;
                all.truncate(TOLD);
                around = Some(own);
                (Vec::new(), Some(all))
            }
            (Some(most), None) => {
                let cell = sought.phase.cell();
                let mut all =
                    supercells(cell, &sought.extra, spare, most, &count, &stop).map_err(words)?;
                all.truncate(TOLD);
                (Vec::new(), Some(all))
            }
        };
        let found = Found {
            pattern: sought.pattern.to_owned(),
            phase: sought.phase.name.clone(),
            solutions,
            supercells: cells,
            around,
            spare,
            extra: sought.extra.iter().map(|own| own.place).collect(),
            known: sought.known,
            ended_after: ended.into_inner().then_some(minutes),
        };
        Ok((control.is_cancelled(), Arc::new(found)))
    }
}
