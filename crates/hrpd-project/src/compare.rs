//! Which cell and which space groups go with a pattern: fits of the whole pattern that differ in
//! the reflections that there may be, and in nothing else.

use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, PoisonError};

use hrpd_engine::Control;
pub(crate) use hrpd_engine::setting_symbol as symbol;
use hrpd_index::whole::{Decomposed, REACH, Reflection, Whole, reach};
use hrpd_index::{Data, Lattice, Line, Peak, System, same_lattice};
use phasesmith_crystallography::{CrystalSystem, SpaceGroup, UnitCell};
use phasesmith_io::{SpaceGroupInfo, space_group_settings_for_cell};
use serde::{Deserialize, Serialize};

use crate::{ProjectError, Snapshot, index, peaks};

/// A cell to compare.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Trial {
    pub system: System,
    pub lattice: Lattice,
    /// a, b, c in Å, then α, β, γ in degrees.
    pub cell: [f64; 6],
    /// What to take off the places of the pattern.
    #[serde(default)]
    pub zero: f64,
}

impl From<&index::Cell> for Trial {
    fn from(cell: &index::Cell) -> Self {
        Self {
            system: cell.system,
            lattice: cell.lattice,
            cell: cell.cell,
            zero: cell.zero,
        }
    }
}

/// What [`crate::Command::Compare`] compares.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Compare {
    /// The only one if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pattern: Option<String>,
    pub cells: Vec<Trial>,
    /// 0 for all processors.
    #[serde(default)]
    pub threads: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Group {
    pub number: i32,
    pub symbol: String,
    /// Says the setting too.
    pub hall: String,
}

/// A reflection that a group forbids and the pattern shows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Seen {
    pub hkl: [i32; 3],
    pub place: f64,
    /// By how many standard deviations.
    pub signal: f64,
}

/// The groups of a cell that allow the same reflections in the range of the comparison.
#[derive(Clone, Debug, PartialEq)]
pub struct Candidate {
    /// Which of [`Compared::cells`], from 0.
    pub cell: usize,
    pub groups: Vec<Group>,
    pub rwp: f64,
    /// Those that the pattern can tell apart.
    pub reflections: usize,
    /// ln of the odds of the best candidate against this one.
    pub behind: f64,
    /// The clearest first.
    pub seen: Vec<Seen>,
}

/// A cell, refined with all reflections of its lattice.
#[derive(Clone, Debug, PartialEq)]
pub struct Tried {
    pub trial: Trial,
    pub rwp: f64,
    pub reflections: usize,
    /// Peaks that it does not explain.
    pub foreign: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Compared {
    pub pattern: String,
    /// What was compared, on the axis of the pattern.
    pub range: [f64; 2],
    /// In the order they were given in, with the reason where there is no comparison.
    pub cells: Vec<Result<Tried, String>>,
    /// The best first.
    pub candidates: Vec<Candidate>,
}

/// Below it the odds do not decide: 150 to 1.
pub const UNDECIDED: f64 = 5.0;
/// The range of the comparison ends where the cell with the most reflections has so many, or after
/// so many peaks: absences show at large spacings, and beyond them everything overlaps.
const REFLECTIONS: f64 = 200.0;
const PEAKS: usize = 60;
/// But not before so many peaks.
const LEAST_PEAKS: usize = 20;
/// A splitting below this share of a width may as well be an error of the shape.
const SPLITTING: f64 = 0.2;
/// By how many standard deviations a reflection has to rise for the pattern to show it.
const SHOWS: f64 = 3.0;
/// A peak beside those of the cell needs a place and a height.
const PER_PEAK: f64 = 2.0;
const MOST_SEEN: usize = 5;

impl Compared {
    pub fn best(&self) -> Option<&Candidate> {
        self.candidates.first()
    }

    /// The best groups that a cell, counted from 0, has.
    pub fn best_of(&self, cell: usize) -> Option<&Candidate> {
        self.candidates.iter().find(|own| own.cell == cell)
    }

    /// Why the first candidate may not be the one.
    pub fn doubts(&self) -> Vec<String> {
        let mut doubts = Vec::new();
        for (i, own) in self.cells.iter().enumerate() {
            if let Err(reason) = own {
                doubts.push(format!("cell {} was not compared: {reason}", i + 1));
            }
        }
        let Some(best) = self.best() else {
            return doubts;
        };
        let near = |other: &&Candidate| other.behind < UNDECIDED;
        let rivals = self.candidates[1..].iter().filter(near);
        let (same, other): (Vec<_>, Vec<_>) = rivals.partition(|own| own.cell == best.cell);
        if let Some(own) = other.first() {
            doubts.push(format!(
                "cell {} goes with the pattern about as well as cell {}",
                own.cell + 1,
                best.cell + 1
            ));
        }
        if !same.is_empty() {
            doubts.push(format!(
                "the first {} rows of cell {} differ in reflections too weak to decide",
                same.len() + 1,
                best.cell + 1
            ));
        }
        if best.groups.len() > 1 {
            doubts.push(
                "groups in one row forbid the same reflections: only the structure tells them apart"
                    .into(),
            );
        }
        if let Some(Ok(cell)) = self.cells.get(best.cell)
            && !cell.foreign.is_empty()
        {
            doubts.push(format!(
                "cell {} leaves {} peaks unexplained",
                best.cell + 1,
                cell.foreign.len()
            ));
        }
        doubts
    }
}

type Hkl = [i32; 3];

fn words(error: impl std::fmt::Display) -> String {
    error.to_string()
}

/// R is on hexagonal axes.
#[must_use]
pub fn has_lattice(group: &SpaceGroup, lattice: Lattice) -> bool {
    let vectors = hrpd_engine::centring_vectors(group);
    let allowed = |hkl: &Hkl| {
        vectors.iter().all(|v| {
            let phase: f64 = v.iter().zip(hkl).map(|(v, h)| v * f64::from(*h)).sum();
            (phase - phase.round()).abs() < 1.0e-6
        })
    };
    let mut near =
        (-2..=2).flat_map(|h| (-2..=2).flat_map(move |k| (-2..=2).map(move |l| [h, k, l])));
    (vectors.len() + 1) as f64 == lattice.points()
        && near.all(|hkl| !allowed(&hkl) || lattice.allows(hkl))
}

pub(crate) fn system(own: CrystalSystem) -> System {
    match own {
        CrystalSystem::Cubic => System::Cubic,
        CrystalSystem::Hexagonal => System::Hexagonal,
        CrystalSystem::Trigonal => System::Trigonal,
        CrystalSystem::Tetragonal => System::Tetragonal,
        CrystalSystem::Orthorhombic => System::Orthorhombic,
        CrystalSystem::Monoclinic => System::Monoclinic,
        CrystalSystem::Triclinic => System::Triclinic,
    }
}

/// Every setting that has the system and the lattice of a cell. A search calls a cell P also where
/// too few of its lines are seen to tell a centring, so that P stands for each lattice.
pub(crate) fn settings(trial: &Trial) -> Result<Vec<SpaceGroupInfo>, String> {
    let [a, b, c, alpha, beta, gamma] = trial.cell;
    let cell = UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    };
    let all = space_group_settings_for_cell(cell)
        .map_err(|_| format!("there is no such cell as {:?}", trial.cell))?;
    let fits = |own: &SpaceGroupInfo| {
        let own_system = system(own.space_group.crystal_system());
        let trigonal = [own_system, trial.system] == [System::Trigonal, System::Hexagonal];
        (own_system == trial.system || trigonal)
            && (trial.lattice == Lattice::P || has_lattice(&own.space_group, trial.lattice))
    };
    Ok(all.into_iter().filter(fits).collect())
}

/// A cell with the settings of its groups by the reflections that they allow.
struct Sorted {
    decomposed: Decomposed,
    /// How many constants the cell has free.
    constants: usize,
    classes: Vec<(Vec<bool>, Vec<SpaceGroupInfo>)>,
}

/// Which of the reflections a group allows. Reflections with the same spacing by the symmetry of
/// the lattice count as one, which is there if any of them is.
pub(crate) fn present(group: &SpaceGroupInfo, orbits: &[Vec<Hkl>]) -> Vec<bool> {
    let allowed = |hkl: &Hkl| {
        !group
            .space_group
            .is_systematically_absent(*hkl)
            .unwrap_or(false)
    };
    orbits
        .iter()
        .map(|orbit| orbit.iter().any(allowed))
        .collect()
}

/// All that the symmetry of the lattice, the highest of `settings`, makes of each set.
pub(crate) fn orbits(
    settings: &[SpaceGroupInfo],
    lattice: Lattice,
    sets: &[Vec<Hkl>],
) -> Result<Vec<Vec<Hkl>>, String> {
    let whole = (settings.iter())
        .filter(|own| has_lattice(&own.space_group, lattice))
        .max_by_key(|own| own.space_group.operations().len());
    let whole = &whole.ok_or("no space group has this cell")?.space_group;
    let orbit = |hkls: &Vec<Hkl>| {
        let mut orbit = hkls.clone();
        for hkl in hkls {
            orbit.extend(whole.reflection_orbit(*hkl, true).map_err(words)?);
        }
        Ok(orbit)
    };
    sets.iter().map(orbit).collect()
}

/// Each group by one of its settings with the same symbol.
pub(crate) fn listed(mut groups: Vec<SpaceGroupInfo>) -> Vec<Group> {
    let order = |own: &SpaceGroupInfo| own.space_group.operations().len();
    // Of two origins the one at a centre of symmetry, by which the tables name the second.
    groups.sort_by_key(|own| {
        (
            std::cmp::Reverse(order(own)),
            own.number,
            own.setting != "2",
        )
    });
    groups.dedup_by(|b, a| a.number == b.number && symbol(a) == symbol(b));
    let group = |own: &SpaceGroupInfo| Group {
        number: own.number,
        symbol: symbol(own),
        hall: own.hall_symbol.clone(),
    };
    groups.iter().map(group).collect()
}

fn sorted(decomposed: Decomposed, trial: &Trial) -> Result<Sorted, String> {
    let cell = decomposed.cell;
    let settings = settings(&Trial { cell, ..*trial })?;
    let sets: Vec<_> = (decomposed.reflections.iter())
        .map(|own| own.hkls.clone())
        .collect();
    let orbits = orbits(&settings, trial.lattice, &sets)?;
    let mut classes: BTreeMap<Vec<bool>, Vec<SpaceGroupInfo>> = BTreeMap::new();
    for own in settings {
        classes.entry(present(&own, &orbits)).or_default().push(own);
    }
    Ok(Sorted {
        decomposed,
        constants: trial.system.size(),
        classes: classes.into_iter().collect(),
    })
}

struct Range<'a> {
    peaks: Vec<&'a Peak>,
    lines: Vec<Line>,
    aside: Vec<f64>,
    ends: [f64; 2],
}

fn range<'a>(snapshot: &'a Snapshot, pattern: &str, trials: &[Trial]) -> Result<Range<'a>, String> {
    let listed = snapshot.peaks(pattern);
    let used = listed.iter().filter(|own| own.used);
    let lines = index::lines(snapshot, pattern)?;
    let mut both: Vec<(&Peak, Line)> = used.map(|own| &own.peak).zip(lines).collect();
    both.sort_by(|a, b| a.1.q.total_cmp(&b.1.q));
    let reach = trials
        .iter()
        .map(|own| reach((own.system, own.lattice), own.cell, REFLECTIONS));
    let reach = reach.fold(f64::INFINITY, f64::min);
    let within = both.partition_point(|(_, line)| line.q < reach);
    let within = within.clamp(LEAST_PEAKS, PEAKS).min(both.len());
    let start = [f64::INFINITY, f64::NEG_INFINITY];
    let ends = both[..within].iter().fold(start, |ends, (own, _)| {
        let around = 6.0 * own.fwhm;
        [ends[0].min(own.at - around), ends[1].max(own.at + around)]
    });
    let reaches = |own: &Peak| {
        let around = REACH * own.fwhm;
        own.at + around > ends[0] && own.at - around < ends[1]
    };
    both.retain(|(own, _)| reaches(own));
    let (peaks, lines) = both.into_iter().unzip();
    let aside = listed.iter().filter(|own| !own.used && reaches(&own.peak));
    Ok(Range {
        peaks,
        lines,
        aside: aside.map(|own| own.peak.at).collect(),
        ends,
    })
}

impl Compare {
    pub(crate) fn check(&self, snapshot: &Snapshot) -> Result<(), ProjectError> {
        let check = || {
            let pattern = index::pattern(self.pattern.as_deref(), snapshot)?;
            if self.cells.is_empty() {
                return Err("there is no cell to compare".into());
            }
            let count = index::lines(snapshot, pattern)?.len();
            if count < 5 {
                return Err(format!(
                    "the list of {pattern} has {count} peaks in use, and a comparison needs 5: \
                     find or add some"
                ));
            }
            for (i, trial) in self.cells.iter().enumerate() {
                if settings(trial).unwrap_or_default().is_empty() {
                    return Err(format!(
                        "cell {}: no {:?} space group with the lattice {} has the cell {:?}",
                        i + 1,
                        trial.system,
                        trial.lattice.letter(),
                        trial.cell
                    ));
                }
            }
            Ok(())
        };
        check().map_err(ProjectError::Refused)
    }

    /// Whether it was cancelled, and what came out. `told` gets how many cells are done.
    pub(crate) fn run(
        &self,
        snapshot: &Snapshot,
        control: &Control,
        told: &mut (dyn FnMut(usize) + Send),
    ) -> Result<(bool, Arc<Compared>), String> {
        let pattern = index::pattern(self.pattern.as_deref(), snapshot)?;
        let (data, wavelengths) = peaks::data(snapshot, pattern).map_err(words)?;
        let places = peaks::places(snapshot, pattern)?;
        let range = range(snapshot, pattern, &self.cells)?;
        let first = data.places.partition_point(|x| *x < range.ends[0]);
        let last = data.places.partition_point(|x| *x <= range.ends[1]);
        let whole = Whole {
            data: Data {
                places: &data.places[first..last],
                counts: &data.counts[first..last],
                errors: data.errors.map(|own| &own[first..last]),
            },
            wavelengths: &wavelengths,
            peaks: &range.peaks,
            lines: &range.lines,
            aside: &range.aside,
            place: &|d| places.place(d),
        };
        let stop = || control.is_cancelled();
        let one = |trial: &Trial| {
            let kind = (trial.system, trial.lattice);
            let decomposed = whole.decompose(kind, trial.cell, trial.zero, &stop);
            sorted(decomposed.map_err(words)?, trial)
        };
        let threads = match self.threads {
            0 => std::thread::available_parallelism().map_or(1, usize::from),
            threads => threads,
        };
        let next = AtomicUsize::new(0);
        let done = Mutex::new((Vec::new(), told));
        std::thread::scope(|scope| {
            for _ in 0..threads.min(self.cells.len()) {
                scope.spawn(|| {
                    while let Some(i) = Some(next.fetch_add(1, Ordering::Relaxed))
                        && let Some(trial) = self.cells.get(i)
                    {
                        let own = one(trial);
                        let mut done = done.lock().unwrap_or_else(PoisonError::into_inner);
                        done.0.push((i, own));
                        let count = done.0.len();
                        (done.1)(count);
                    }
                });
            }
        });
        let (mut done, _) = done.into_inner().unwrap_or_else(PoisonError::into_inner);
        done.sort_by_key(|(i, _)| *i);
        let mut sorted: Vec<Result<Sorted, String>> = Vec::new();
        for (i, own) in done {
            let trial = &self.cells[i];
            let place = |own: &Sorted| (own.decomposed.cell, trial.lattice);
            let same = |(other, before): (&Trial, &Result<Sorted, String>)| {
                let (Ok(own), Ok(before)) = (&own, before) else {
                    return false;
                };
                (other.system, other.lattice) == (trial.system, trial.lattice)
                    && same_lattice(place(own), place(before), 1.0e-3)
            };
            let same = self.cells.iter().zip(&sorted).position(same);
            sorted.push(match same {
                Some(other) => Err(format!("the fit makes it the same as cell {}", other + 1)),
                None => own,
            });
        }
        // A cell called P leaves the groups of a centring to the cell that is listed with it.
        let centred: Vec<(Trial, [f64; 6])> = (self.cells.iter().zip(&sorted))
            .filter(|(trial, _)| trial.lattice != Lattice::P)
            .filter_map(|(trial, own)| Some((*trial, own.as_ref().ok()?.decomposed.cell)))
            .collect();
        for (trial, own) in self.cells.iter().zip(&mut sorted) {
            let (Lattice::P, Ok(own)) = (trial.lattice, own) else {
                continue;
            };
            let cell = own.decomposed.cell;
            let lattices = trial.system.lattices().iter().chain(&[Lattice::R]);
            for &lattice in lattices.filter(|own| **own != Lattice::P) {
                let listed = |(other, place): &(Trial, [f64; 6])| {
                    same_lattice((cell, lattice), (*place, other.lattice), 1.0e-3)
                };
                if centred.iter().any(listed) {
                    for (_, groups) in &mut own.classes {
                        groups.retain(|own| !has_lattice(&own.space_group, lattice));
                    }
                }
            }
            own.classes.retain(|(_, groups)| !groups.is_empty());
        }
        let compared = Compared {
            pattern: pattern.to_owned(),
            range: range.ends,
            candidates: candidates(&sorted),
            cells: (sorted.iter().zip(&self.cells))
                .map(|(own, trial)| {
                    Ok(tried(
                        &own.as_ref().map_err(Clone::clone)?.decomposed,
                        trial,
                    ))
                })
                .collect(),
        };
        Ok((control.is_cancelled(), Arc::new(compared)))
    }
}

fn tried(own: &Decomposed, trial: &Trial) -> Tried {
    Tried {
        trial: Trial {
            cell: own.cell,
            zero: own.zero,
            ..*trial
        },
        rwp: own.rwp,
        reflections: own.determined(&vec![true; own.reflections.len()], own.of_one()),
        foreign: own.foreign.clone(),
    }
}

/// By how many standard deviations each reflection rises.
fn signals(own: &Decomposed, of_one: f64) -> Vec<f64> {
    let count = own.reflections.len();
    let without = |i: usize| {
        let others: Vec<bool> = (0..count).map(|other| other != i).collect();
        ((own.squares_with(&others) - own.squares).max(0.0) / of_one).sqrt()
    };
    (0..count).map(without).collect()
}

/// The reflections of a more symmetric cell that those of this one fall on, if all that the
/// pattern shows do. Then the places do not tell the two cells apart (Mighell and Santoro,
/// J. Appl. Cryst. 8 (1975) 372).
struct Like<'a> {
    other: &'a Sorted,
    on: Vec<Option<usize>>,
}

fn like<'a>(own: &Sorted, signals: &[f64], others: &[(usize, &'a Sorted)]) -> Option<Like<'a>> {
    let on = |other: &Sorted| -> Vec<Option<usize>> {
        let all = &other.decomposed.reflections;
        let near = |own: &Reflection| {
            all.iter()
                .position(|other| (other.place - own.place).abs() < SPLITTING * own.width)
        };
        own.decomposed.reflections.iter().map(near).collect()
    };
    let foreign = own.decomposed.foreign.len();
    let mut others: Vec<&Sorted> = others.iter().map(|(_, other)| *other).collect();
    others.retain(|other| {
        other.constants < own.constants && other.decomposed.foreign.len() == foreign
    });
    others.sort_by_key(|other| other.constants);
    others.into_iter().find_map(|other| {
        let on = on(other);
        let all = on.iter().zip(signals);
        let falls = all
            .into_iter()
            .all(|(on, signal)| on.is_some() || *signal < SHOWS);
        falls.then_some(Like { other, on })
    })
}

/// By the criterion of Schwarz, Ann. Stat. 6 (1978) 461: each reflection that a candidate has more
/// must lower the squares by what one more unknown costs.
fn candidates(all: &[Result<Sorted, String>]) -> Vec<Candidate> {
    let sorted: Vec<(usize, &Sorted)> = (all.iter().enumerate())
        .filter_map(|(i, own)| Some((i, own.as_ref().ok()?)))
        .collect();
    let squares = |own: &&(usize, &Sorted)| own.1.decomposed.squares;
    let best = (sorted.iter()).min_by(|a, b| squares(a).total_cmp(&squares(b)));
    let Some((_, best)) = best else {
        return Vec::new();
    };
    let of_one = best.decomposed.of_one();
    let independent = best.decomposed.squares / of_one;
    let mut candidates = Vec::new();
    for (cell, own) in &sorted {
        let all = &own.decomposed;
        let signals = signals(all, of_one);
        let like = like(own, &signals, &sorted);
        for (present, groups) in &own.classes {
            let fitted = all.squares_with(present);
            let reflections = all.determined(present, of_one);
            let (squares, heights) = match &like {
                None => (fitted, reflections),
                Some(Like { other, on }) => {
                    let mut there = vec![false; other.decomposed.reflections.len()];
                    let mut beside = 0;
                    for (on, _) in on.iter().zip(present).filter(|(_, present)| **present) {
                        match on {
                            Some(on) => there[*on] = true,
                            None => beside += 1,
                        }
                    }
                    let other = &other.decomposed;
                    let on_it = other.determined(&there, of_one);
                    (other.squares_with(&there), on_it + beside)
                }
            };
            let spent = (heights + own.constants) as f64 + PER_PEAK * all.foreign.len() as f64;
            let mut seen: Vec<Seen> = (all.reflections.iter().zip(&signals).zip(present))
                .filter(|((_, signal), present)| !**present && **signal > SHOWS)
                .map(|((own, signal), _)| Seen {
                    hkl: own.hkls[0],
                    place: own.place,
                    signal: *signal,
                })
                .collect();
            seen.sort_by(|a, b| b.signal.total_cmp(&a.signal));
            seen.truncate(MOST_SEEN);
            candidates.push(Candidate {
                cell: *cell,
                groups: listed(groups.clone()),
                rwp: all.rwp * (fitted / all.squares).sqrt(),
                reflections,
                behind: 0.5 * (independent * squares.ln() + spent * independent.ln()),
                seen,
            });
        }
    }
    candidates.sort_by(|a, b| a.behind.total_cmp(&b.behind));
    let least = candidates.first().map_or(0.0, |own| own.behind);
    for own in &mut candidates {
        own.behind -= least;
    }
    candidates
}
