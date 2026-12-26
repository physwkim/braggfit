//! The cell of an unknown phase, from the places of the peaks of a pattern.

use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Instant;

use hrpd_engine::Control;
pub use hrpd_index::{
    Assigned, Cell, Content, Conventional, Conventionals, Known, Lattice, Limits, Method, Options,
    Stage, System, Zone, conventional,
};
use hrpd_index::{IndexError, Line, Peak, merged};
use serde::{Deserialize, Serialize};

use crate::axis::Axis;
use crate::compare::Trial;
pub use crate::places::{PlaceKind, Places};
use crate::{ProjectError, Snapshot, peaks};

/// What [`crate::Command::Index`] looks for.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Index {
    /// Whose list of peaks it is; the only one if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pattern: Option<String>,
    /// These instead of the peaks of a pattern.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub places: Option<Places>,
    #[serde(default)]
    pub options: Options,
    /// Only these are refined on the lines and judged, without a search: a, b, c in Å, then α, β, γ
    /// in degrees.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cells: Vec<[f64; 6]>,
    /// 0 for all processors.
    #[serde(default)]
    pub threads: usize,
    /// After which the search ends with what it has; 0 for no limit, [`Index::MINUTES`] if left
    /// out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub minutes: Option<f64>,
}

/// The cells of a summary of CRYSFIRE, to be given to [`Index::cells`].
pub fn cells_of(path: &Path) -> Result<Vec<[f64; 6]>, String> {
    let text = hrpd_io::text(path).map_err(|error| format!("{}: {error}", path.display()))?;
    let cells = hrpd_io::summary_cells(&text);
    match cells.is_empty() {
        true => Err(format!(
            "{} has no line of a summary of CRYSFIRE: peaks, merit, volume, its multiple, \
             lattice, program and cell",
            path.display()
        )),
        false => Ok(cells),
    }
}

/// Two cells with edges nearer than this, as a part, are the same.
const SAME: f64 = 1.0e-4;

/// What a search for the cell found.
#[derive(Clone, Debug, PartialEq)]
pub struct Found {
    /// None for a list of places.
    pub pattern: Option<String>,
    /// The best first.
    pub cells: Vec<Cell>,
    /// How many of the first peaks in use the cells had to explain.
    pub lines: usize,
    /// Cells that were given and explain too few of the peaks to be refined.
    pub unfit: Vec<[f64; 6]>,
    /// The planes of the reciprocal lattice that hold most of the peaks, the best first: looked
    /// for with the method of zones, and where no cell is sure.
    pub zones: Vec<Zone>,
    /// The minutes after which the search ended before all was tried.
    pub ended_after: Option<f64>,
}

/// Below it a cell is not to be relied on (de Wolff, J. Appl. Cryst. 1 (1968) 108).
const TRUSTED: f64 = 10.0;
/// A rank that some cell of so many reaches by chance now and then.
const CHANCE: f64 = 10.0;
/// A second cell this near to the first in rank may as well be the right one.
const RIVAL: f64 = 3.0;

impl Found {
    /// What speaks against the best cell.
    #[must_use]
    pub fn doubts(&self) -> Vec<String> {
        let mut doubts = Vec::new();
        if let Some(minutes) = self.ended_after {
            doubts.push(format!(
                "the search ended after {minutes} min, before all was tried: allow more time, or \
                 name fewer crystal systems"
            ));
        }
        const NAMED: usize = 3;
        if self.unfit.len() > NAMED {
            doubts.push(format!(
                "{} of the cells given explain too few of the peaks to be refined",
                self.unfit.len()
            ));
        }
        let named = self.unfit.iter().filter(|_| self.unfit.len() <= NAMED);
        for [a, b, c, alpha, beta, gamma] in named {
            doubts.push(format!(
                "the cell {a} {b} {c} {alpha} {beta} {gamma} explains too few of the peaks to be \
                 refined"
            ));
        }
        let sure = self.cells.first().is_some_and(|best| best.rank >= CHANCE);
        if let Some(zone) = self.zones.iter().find(|own| own.holds_the_first())
            && !sure
        {
            let [one, two, angle] = zone.mesh();
            doubts.push(format!(
                "the first six peaks lie in one zone, of {one:.3} and {two:.3} Å at {angle:.1}°: \
                 the third axis may be short, which the method of zones finds best"
            ));
        }
        let Some(best) = self.cells.first() else {
            if !self.unfit.is_empty() {
                return doubts;
            }
            doubts.push(
                "no cell explains the peaks: leave out those that may be of another phase, allow \
                 more lines left over, or a larger volume"
                    .into(),
            );
            return doubts;
        };
        if best.m < TRUSTED {
            doubts.push(format!(
                "M({}) of the best cell is {:.1}: below {TRUSTED} a cell is often wrong",
                best.explained, best.m
            ));
        }
        if best.rank < CHANCE {
            doubts.push(format!(
                "the best cell has a rank of {:.1}: below {CHANCE} it may agree by chance; compare \
                 the first cells by the whole pattern",
                best.rank
            ));
        }
        let axes = match best.system {
            System::Orthorhombic | System::Monoclinic | System::Triclinic => ["a", "b", "c"],
            _ => [""; 3],
        };
        for (i, axis) in axes.iter().enumerate().filter(|(_, axis)| !axis.is_empty()) {
            let across = |own: &&Assigned| own.hkl.is_some_and(|hkl| hkl[i] != 0);
            if best.lines.iter().filter(across).count() == 1 {
                doubts.push(format!(
                    "a single peak gives {axis}, and any peak fits some {axis}: use more peaks"
                ));
            }
        }
        if self.lines < 15 {
            doubts.push(format!(
                "it rests on {} peaks only: 20 make sure of a cell",
                self.lines
            ));
        }
        let rival = self.cells.get(1).filter(|c| c.rank > best.rank - RIVAL);
        if rival.is_some() {
            doubts.push("the second cell explains the peaks about as well".into());
        }
        doubts
    }
}

/// The pattern of that name, or the only one.
pub(crate) fn pattern<'a>(
    name: Option<&'a str>,
    snapshot: &'a Snapshot,
) -> Result<&'a str, String> {
    match (name, &snapshot.experiment.patterns[..]) {
        (Some(name), all) if all.iter().any(|own| own.name == *name) => Ok(name),
        (Some(name), _) => Err(format!("there is no pattern {name}")),
        (None, [only]) => Ok(&only.name),
        (None, _) => Err("say of which pattern the peaks are".into()),
    }
}

/// The peaks in use, for the search.
pub(crate) fn lines(snapshot: &Snapshot, pattern: &str) -> Result<Vec<Line>, String> {
    let peaks = snapshot.peaks(pattern).iter();
    let used = peaks
        .zip(all_lines(snapshot, pattern))
        .filter(|(own, _)| own.used);
    used.map(|(_, line)| line).collect()
}

/// Which peaks a cell explains, of those in use and the others.
pub(crate) fn explained(
    snapshot: &Snapshot,
    pattern: &str,
    cell: &Trial,
) -> Result<Vec<bool>, String> {
    let lines: Vec<Line> = all_lines(snapshot, pattern)
        .into_iter()
        .collect::<Result<_, _>>()?;
    let by = |zero: f64| {
        hrpd_index::explained((cell.system, cell.lattice), cell.cell, zero, &lines)
            .ok_or("this is no cell, or one with too many reflections")
    };
    // A fit since the search may have taken the shift into the parameters of the pattern.
    let (own, none) = (by(cell.zero)?, by(0.0)?);
    let count = |all: &[bool]| all.iter().filter(|own| **own).count();
    Ok(if count(&none) > count(&own) {
        none
    } else {
        own
    })
}

pub(crate) fn all_lines(snapshot: &Snapshot, pattern: &str) -> Vec<Result<Line, String>> {
    let mut patterns = snapshot.experiment.patterns.iter();
    let member = patterns.find(|own| own.name == pattern);
    let axis = member.map_or_else(Axis::default, |own| Axis::of(&own.setup));
    let places = match peaks::places(snapshot, pattern) {
        Ok(places) => places,
        Err(reason) => return vec![Err(reason)],
    };
    let all: Vec<Peak> = (snapshot.peaks(pattern).iter())
        .map(|own| own.peak.clone())
        .collect();
    let all = snapshot.peaks(pattern).iter().zip(merged(&all));
    let line = |(own, merged): (&peaks::Listed, f64)| {
        let sharp = own.tolerance(axis);
        let tolerance = match own.within {
            Some(own) => own,
            None => sharp.hypot(merged),
        };
        let at = own.peak.at;
        let q = |at: f64| Some(places.spacing(places.unshifted(at))?.powi(-2));
        let step = 0.1 * own.peak.fwhm;
        let line = || {
            Some(Line {
                place: at,
                q: q(at)?,
                slope: (q(at + step)? - q(at - step)?) / (2.0 * step),
                tolerance,
                weight: sharp / tolerance,
            })
        };
        line().ok_or_else(|| format!("{pattern}: the peak at {at} has no spacing"))
    };
    all.map(line).collect()
}

impl Index {
    /// Of a search that says nothing about its time.
    pub const MINUTES: f64 = 5.0;

    /// The lines with the pattern they are of, and the options for them.
    fn asked(&self, snapshot: &Snapshot) -> Result<(Vec<Line>, Option<String>, Options), String> {
        let mut options = self.options.clone();
        let Some(places) = &self.places else {
            let own = pattern(self.pattern.as_deref(), snapshot)?;
            return Ok((lines(snapshot, own)?, Some(own.to_owned()), options));
        };
        if self.pattern.is_some() {
            return Err("give a pattern or a list of places, not both".into());
        }
        if places.kind != PlaceKind::TwoTheta {
            if options.zero.is_some_and(|own| own != 0.0) {
                return Err("only angles have a zero shift".into());
            }
            options.zero = Some(0.0);
        }
        Ok((places.lines()?, None, options))
    }

    pub(crate) fn check(&self, snapshot: &Snapshot) -> Result<(), ProjectError> {
        let check = || {
            let words = |error: IndexError| error.to_string();
            self.options.check().map_err(words)?;
            (self.cells.iter()).try_for_each(|own| hrpd_index::sound(own).map_err(words))?;
            if (self.minutes).is_some_and(|own| !(own >= 0.0 && own.is_finite())) {
                return Err("the minutes are a number from 0, which is no limit".into());
            }
            let count = self.asked(snapshot)?.0.len();
            if count < Options::LEAST_LINES {
                return Err(format!(
                    "a cell needs {} peaks at least, and the list has {count} in use: find or add \
                     some",
                    Options::LEAST_LINES
                ));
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
        told: &mut dyn FnMut(Stage),
    ) -> Result<(bool, Arc<Found>), String> {
        let (lines, pattern, options) = self.asked(snapshot)?;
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
        let words = |error: IndexError| error.to_string();
        let mut unfit = Vec::new();
        let cells = if self.cells.is_empty() {
            hrpd_index::index(&lines, &options, threads, told, &stop).map_err(words)?
        } else {
            let all = hrpd_index::refined(&lines, &self.cells, &options).map_err(words)?;
            let mut cells = Vec::new();
            for (given, cell) in self.cells.iter().zip(all) {
                match cell {
                    Some(cell) => cells.push(cell),
                    None => unfit.push(*given),
                }
            }
            cells.sort_by(|a, b| b.rank.total_cmp(&a.rank));
            // Several programs find the same cell.
            let mut other: Vec<Cell> = Vec::new();
            for cell in cells {
                let known = |own: &Cell| {
                    let [one, two] = [own, &cell].map(|own| (own.cell, own.lattice));
                    own.system == cell.system && hrpd_index::same_lattice(one, two, SAME)
                };
                if !other.iter().any(known) {
                    other.push(cell);
                }
            }
            other
        };
        let sure = cells.first().is_some_and(|best| best.rank >= CHANCE);
        let asked = options.methods.contains(&Method::Zones);
        let zones = if self.cells.is_empty() && (asked || !sure) {
            hrpd_index::zones(&lines, &options, threads).map_err(words)?
        } else {
            Vec::new()
        };
        let found = Found {
            pattern,
            lines: match cells.first() {
                Some(cell) => cell.lines.len(),
                None => lines.len().min(options.lines),
            },
            cells,
            unfit,
            zones,
            ended_after: ended.into_inner().then_some(minutes),
        };
        Ok((control.is_cancelled(), Arc::new(found)))
    }
}
