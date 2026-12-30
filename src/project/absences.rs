//! Which space groups go with a list of intensities that a fit without a structure took from a
//! powder pattern: those that forbid no reflection that is seen.

use std::collections::BTreeMap;

use crate::index::{Lattice, System};
use phasesmith_io::SpaceGroupInfo;

use crate::project::Snapshot;
use crate::project::compare::{
    Group, Trial, has_lattice, listed, orbits, present, settings, system,
};
use crate::project::reflections::Reflections;

/// One of the list, with all equivalents by the symmetry of the lattice.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reflection {
    pub hkl: [i32; 3],
    pub intensity: f64,
    pub esd: Option<f64>,
    /// On the axis of the pattern.
    pub place: f64,
    /// FWHM
    pub width: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Judge {
    /// Reflections nearer to each other than so many widths count as one.
    pub apart: f64,
    /// What is seen, in percent of the strongest.
    pub seen: f64,
    /// And above so many σ, where the list has them.
    pub sigmas: f64,
    /// The places that are used.
    pub range: [f64; 2],
    /// Groups with a centred lattice too.
    pub centred: bool,
}

impl Default for Judge {
    fn default() -> Self {
        Self {
            apart: 1.0,
            seen: 1.0,
            sigmas: 3.0,
            range: [f64::NEG_INFINITY, f64::INFINITY],
            centred: true,
        }
    }
}

/// Reflections at one place that a group forbids and the list shows.
#[derive(Clone, Debug, PartialEq)]
pub struct Against {
    pub hkls: Vec<[i32; 3]>,
    /// In percent of the strongest.
    pub percent: f64,
    pub over_sigma: Option<f64>,
}

/// The groups that forbid the same reflections of the list.
#[derive(Clone, Debug, PartialEq)]
pub struct Candidate {
    pub groups: Vec<Group>,
    /// Reflections of the list that they allow.
    pub allowed: usize,
    /// The strongest first; empty for a possible group.
    pub against: Vec<Against>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Absences {
    pub system: System,
    /// That of all reflections of the list, which says nothing about other lattices.
    pub lattice: Lattice,
    pub reflections: usize,
    /// Places that can be told apart, and those of them that are seen.
    pub places: usize,
    pub seen: usize,
    /// The possible ones, those with the fewest reflections first, then those with one place
    /// against them.
    pub candidates: Vec<Candidate>,
    /// Sets of groups with more against them.
    pub refused: usize,
}

/// A cell that has the system and nothing more.
const fn example(system: System) -> [f64; 6] {
    match system {
        System::Cubic => [7.0, 7.0, 7.0, 90.0, 90.0, 90.0],
        System::Hexagonal | System::Trigonal => [7.0, 7.0, 11.0, 90.0, 90.0, 120.0],
        System::Tetragonal => [7.0, 7.0, 11.0, 90.0, 90.0, 90.0],
        System::Orthorhombic => [7.0, 9.0, 11.0, 90.0, 90.0, 90.0],
        System::Monoclinic => [7.0, 9.0, 11.0, 90.0, 100.0, 90.0],
        System::Triclinic => [7.0, 9.0, 11.0, 80.0, 100.0, 95.0],
    }
}

/// The lines of an .hkl file of FullProf: h k l, the multiplicity, the intensity, its σ, the place
/// and the FWHM. The headings are passed over.
pub fn parse(text: &str) -> Result<Vec<Reflection>, String> {
    let mut list = Vec::new();
    for (at, line) in text.lines().enumerate() {
        let words: Vec<&str> = line.split_whitespace().collect();
        let whole = words.iter().take(4).map(|own| own.parse::<i32>().ok());
        let Some([h, k, l, _]) = (whole.collect::<Option<Vec<_>>>())
            .and_then(|own| <[i32; 4]>::try_from(own).ok())
            .filter(|_| words.len() >= 8)
        else {
            if list.is_empty() || words.is_empty() {
                continue;
            }
            return Err(format!(
                "line {}: a reflection is h k l, multiplicity, intensity, σ, place and FWHM",
                at + 1
            ));
        };
        let number = |i: usize| {
            let own = words[i].parse::<f64>().ok().filter(|own| own.is_finite());
            own.ok_or_else(|| format!("line {}: {} is no number", at + 1, words[i]))
        };
        list.push(Reflection {
            hkl: [h, k, l],
            intensity: number(4)?,
            esd: Some(number(5)?).filter(|own| *own > 0.0),
            place: number(6)?,
            width: number(7)?,
        });
    }
    match list.is_empty() {
        true => Err(
            "no line has h k l, multiplicity, intensity, σ, place and FWHM, as the .hkl file of \
             FullProf has them"
                .into(),
        ),
        false => Ok(list),
    }
}

/// The intensities that a fit took from the pattern for one phase, with the system of its group.
pub fn of_phase(
    snapshot: &Snapshot,
    found: &Reflections,
) -> Result<(System, Vec<Reflection>), String> {
    let name = &found.list.first().ok_or("there are no reflections")?.phase;
    if found.list.iter().any(|own| own.phase != *name) {
        return Err("say which phase".into());
    }
    let member = (snapshot.experiment.patterns.iter()).find(|own| own.name == found.pattern);
    let phase = member.and_then(|own| own.setup.phases.iter().find(|own| own.name == *name));
    let phase = phase.ok_or_else(|| format!("there is no phase {name}"))?;
    if !phase.lebail {
        return Err(format!(
            "{name} has a structure, which decides how its reflections share the pattern: fit it \
             by Le Bail or Pawley"
        ));
    }
    let list = found.list.iter().filter(|own| !own.magnetic && !own.joined);
    let list = list.filter_map(|own| {
        let hkl = own.hkl.map(f64::round);
        let whole = own
            .hkl
            .iter()
            .zip(&hkl)
            .all(|(a, b)| (a - b).abs() < 1.0e-6);
        Some(Reflection {
            hkl: whole.then(|| hkl.map(|h| h as i32))?,
            intensity: own.observed?,
            esd: own.esd,
            place: own.position,
            width: own.width?,
        })
    });
    let system = system(phase.space_group().crystal_system());
    Ok((system, list.collect()))
}

/// The groups of `system`, in every setting, against the list.
pub fn absences(system: System, list: &[Reflection], judge: &Judge) -> Result<Absences, String> {
    if !(judge.apart >= 0.0 && judge.seen > 0.0 && judge.seen < 100.0) {
        return Err(
            "the distance is in widths, from 0 up, and what is seen between 0 and 100 %".into(),
        );
    }
    if !(judge.sigmas >= 0.0 && judge.sigmas.is_finite()) {
        return Err("what is seen is above a number of σ, from 0 up".into());
    }
    let [from, to] = judge.range;
    let mut list: Vec<Reflection> = list.to_vec();
    list.retain(|own| own.place >= from && own.place <= to);
    list.sort_by(|a, b| a.place.total_cmp(&b.place));
    if list.is_empty() {
        return Err("no reflection of the list is in the range".into());
    }
    let every = |lattice: &Lattice| list.iter().all(|own| lattice.allows(own.hkl));
    let lattices = system.lattices().iter().copied().chain([Lattice::P]);
    let lattice = lattices.filter(every);
    let lattice = lattice.max_by(|a, b| a.points().total_cmp(&b.points()));
    let lattice = lattice.unwrap_or(Lattice::P);

    // Of the same spacing are those of the whole hexagonal lattice, also where it is trigonal.
    let of_lattice = match (system, lattice) {
        (System::Trigonal, Lattice::P) => System::Hexagonal,
        _ => system,
    };
    let trial = |system| Trial {
        system,
        lattice,
        cell: example(system),
        zero: 0.0,
    };
    let whole = settings(&trial(of_lattice))?;
    let mut groups = settings(&trial(system))?;
    groups.retain(|own| judge.centred || has_lattice(&own.space_group, lattice));
    let hkls: Vec<_> = list.iter().map(|own| vec![own.hkl]).collect();
    let orbits = orbits(&whole, lattice, &hkls)?;

    let mut places: Vec<Vec<usize>> = Vec::new();
    for (i, own) in list.iter().enumerate() {
        let near = i > 0 && {
            let before = &list[i - 1];
            own.place - before.place < judge.apart * 0.5 * (own.width + before.width)
        };
        match places.last_mut().filter(|_| near) {
            Some(place) => place.push(i),
            None => places.push(vec![i]),
        }
    }
    let sum = |place: &Vec<usize>| place.iter().map(|i| list[*i].intensity).sum::<f64>();
    let strongest = places.iter().map(sum).fold(0.0, f64::max);
    if strongest <= 0.0 {
        return Err("no reflection of the list has an intensity".into());
    }
    let seen = |place: &Vec<usize>| {
        let intensity = sum(place);
        let esds: Option<Vec<f64>> = place.iter().map(|i| list[*i].esd).collect();
        // The sum of places that overlap is better known than its parts.
        let esd = esds.map(|own| own.iter().map(|esd| esd * esd).sum::<f64>().sqrt());
        let over_sigma = esd.map(|esd| intensity / esd);
        let percent = 100.0 * intensity / strongest;
        (percent >= judge.seen && over_sigma.is_none_or(|own| own > judge.sigmas)).then_some((
            place.clone(),
            percent,
            over_sigma,
        ))
    };
    let mut shown: Vec<_> = places.iter().filter_map(seen).collect();
    shown.sort_by(|a, b| b.1.total_cmp(&a.1));

    let mut classes: BTreeMap<Vec<bool>, Vec<SpaceGroupInfo>> = BTreeMap::new();
    for own in groups {
        classes.entry(present(&own, &orbits)).or_default().push(own);
    }
    let mut candidates: Vec<Candidate> = classes
        .into_iter()
        .map(|(present, groups)| {
            let against = (shown.iter())
                .filter(|(place, ..)| place.iter().all(|i| !present[*i]))
                .map(|(place, percent, over_sigma)| Against {
                    hkls: place.iter().map(|i| list[*i].hkl).collect(),
                    percent: *percent,
                    over_sigma: *over_sigma,
                });
            Candidate {
                against: against.collect(),
                allowed: present.iter().filter(|own| **own).count(),
                groups: listed(groups),
            }
        })
        .collect();
    let all = candidates.len();
    candidates.retain(|own| own.against.len() < 2);
    candidates.sort_by_key(|own| (own.against.len(), own.allowed));
    Ok(Absences {
        system,
        lattice,
        reflections: list.len(),
        places: places.len(),
        seen: shown.len(),
        refused: all - candidates.len(),
        candidates,
    })
}
