//! `[search]` from the settings of a Monte Carlo search or of simulated annealing.

use std::fmt::Write;

use crate::io::{Intensities, IntensityFormat, Ratios};

use super::links::{Links, Searched};
use super::magnetic::is_magnetic;
use super::{Log, Setting, list};
use crate::pcr::model::Pcr;
use crate::pcr::text::Number;

const POINTS: &str = "points.spr";
const POSITIONS: [&str; 6] = ["x", "y", "z", "theta", "phi", "chi"];
const COMPONENTS: [&str; 6] = ["mx", "my", "mz", "ix", "iy", "iz"];
const ANGLES: [&str; 6] = ["size", "theta", "phi", "isize", "itheta", "iphi"];

fn last(name: &str) -> &str {
    name.rsplit('/').next().unwrap_or(name)
}

fn is_amplitude(name: &str) -> bool {
    last(name).starts_with("amplitude_")
}

fn is_position(name: &str) -> bool {
    is_amplitude(name) || POSITIONS.contains(&last(name))
}

/// Of a moment given by its size and angles.
fn is_spherical(name: &str) -> bool {
    let last = last(name);
    ANGLES.contains(&last.split('_').next().unwrap_or(last))
}

fn is_moment(name: &str) -> bool {
    let last = last(name);
    let numbered = |of: char| {
        let rest = last.strip_prefix(of);
        rest.is_some_and(|n| !n.is_empty() && n.chars().all(|c| c.is_ascii_digit()))
    };
    is_amplitude(name)
        || COMPONENTS.contains(&last.split('_').next().unwrap_or(last))
        || numbered('c')
        || numbered('s')
}

fn is_of_atoms(name: &str) -> bool {
    is_position(name) || last(name).starts_with("extinction")
}

/// Whether the list is of a powder, or why the search cannot have it.
fn is_powder(setting: &Setting, files: &[(String, String)]) -> Result<bool, &'static str> {
    if setting.is_white() {
        return Err("reflections with wavelengths of their own");
    }
    let name = setting.file(list::FILE);
    let text = files.iter().find(|(own, _)| *own == name);
    let text = text.map_or("", |(_, text)| text);
    if matches!(Ratios::parse(text), Ok(Some(_))) {
        return Err("flipping ratios");
    }
    match Intensities::parse(text, IntensityFormat::Fullprof) {
        Ok(read) => Ok(read.powder == Some(true)),
        Err(_) => Err("a list of this kind"),
    }
}

/// The largest size, if every moment is searched with both its angles.
fn largest(searched: &[Searched], links: &Links) -> Option<f64> {
    let is_searched = |name: &str| searched.iter().any(|own| own.names.contains(&name));
    let mut own = links.names().filter(|name| is_spherical(name));
    if !own.all(is_searched) {
        return None;
    }
    let sizes = searched
        .iter()
        .filter(|own| last(own.first).contains("size"));
    let ends = sizes.map(|own| {
        let limit = own.limit?;
        Some(limit.high.get().abs().max(limit.low.get().abs()))
    });
    let all: Option<Vec<f64>> = ends.collect();
    all?.into_iter().reduce(f64::max).filter(|size| *size > 0.0)
}

struct Found {
    toml: String,
    points: Option<String>,
    /// What is refined and not searched.
    others: Vec<String>,
}

/// The points of the profile that the search compares in place of the list.
fn points(setting: &Setting, log: &mut Log) -> Option<String> {
    let output = &setting.pattern.output;
    if ![-1, -2].contains(&output.item.ipr) {
        return None;
    }
    if setting.input.points.is_none() {
        let reason = "the file with the points of the profile is missing, and the search compares \
                      the values of the list";
        log.drop(output.line, "Ipr", reason);
    }
    setting.input.points.clone()
}

/// The tables, or why there are none.
fn tables(
    pcr: &Pcr,
    settings: &[Setting],
    files: &[(String, String)],
    links: &Links,
    log: &mut Log,
) -> Result<Found, &'static str> {
    let [setting] = settings else {
        return Err("several patterns");
    };
    let [member] = &setting.phases[..] else {
        return Err("several phases");
    };
    if !setting.pattern.is_list {
        return Err("a pattern in place of a list of intensities");
    }
    let is_powder = is_powder(setting, files)?;
    if member.contribution.control.item.irf < 0 {
        return Err("partial structure factors");
    }
    if member.phase.superspace.is_some() {
        return Err("a modulated structure");
    }
    let of_moments = is_magnetic(member.phase);
    let is_own = |name: &str| match of_moments {
        true => is_moment(name) || is_spherical(name),
        false => is_position(name),
    };
    let (own, others): (Vec<Searched>, Vec<Searched>) = (links.searched(&pcr.limits).into_iter())
        .partition(|searched| searched.names.iter().any(|name| is_own(name)));
    if own.is_empty() {
        return Err(match of_moments {
            true => "a magnetic structure whose moments are all fixed",
            false => "a structure whose positions are all fixed",
        });
    }
    let has_angles = of_moments && links.names().any(is_spherical);
    let size = match has_angles {
        true => Some(largest(&own, links).ok_or("moments of which a size or an angle is fixed")?),
        false => None,
    };

    let mut keys = Vec::new();
    let points = points(setting, log);
    if (is_powder || points.is_some()) && !of_moments {
        keys.push(format!("intensities = {:?}", setting.file(list::FILE)));
    }
    if points.is_some() {
        keys.push(format!("points = {:?}", setting.file(POINTS)));
    }
    let is_searched = |name: &str| own.iter().any(|own| own.names.contains(&name));
    let fixed: Vec<&str> = match of_moments {
        true => (links.names())
            .filter(|name| is_moment(name) && !is_searched(name))
            .collect(),
        false => links.at_rest().collect(),
    };
    if !fixed.is_empty() {
        keys.push(format!("fixed = {fixed:?}"));
    }
    let periodic: Vec<&str> = (own.iter())
        .filter(|own| !has_angles && own.limit.is_some_and(|limit| limit.bound == 1))
        .map(|own| own.first)
        .collect();
    if !periodic.is_empty() {
        keys.push(format!("periodic = {periodic:?}"));
    }
    let value = |line: usize, place: usize| {
        let row = pcr.search.get(line)?;
        row.item.get(place).copied().map(Number::get)
    };
    let is_annealing = pcr.control.item.cry == 3;
    if is_annealing {
        let options = [
            (value(0, 1).filter(|v| *v > 0.0 && *v < 1.0)).map(|v| format!("cooling = {v:?}")),
            (value(1, 0).filter(|v| *v >= 1.0)).map(|v| format!("cycles = {v:.0}")),
            (value(0, 6).filter(|v| *v >= 0.0)).map(|v| format!("seed = {v:.0}")),
        ];
        let options: Vec<String> = options.into_iter().flatten().collect();
        if !options.is_empty() {
            keys.push(format!("options = {{ {} }}", options.join(", ")));
        }
    }
    // A lowest acceptance below 0 makes χ² the cost of an annealing, in place of the R factor.
    let is_weighted = is_annealing && value(0, 2).is_some_and(|v| v < 0.0);
    if !is_weighted {
        keys.push("overlap = { equal = true }".into());
    }
    let mut toml = String::from("\n[search]\n");
    keys.iter()
        .for_each(|key| toml.extend([key.as_str(), "\n"]));
    if of_moments {
        let is_scale = |name: &&str| last(name) == "scale";
        let is_free = others.iter().any(|own| own.names.iter().any(is_scale));
        let given = if is_annealing {
            value(1, 3)
        } else {
            value(0, 3)
        };
        let is_fitted = is_free || given.is_some_and(|v| v != 0.0);
        let scale = if is_fitted { "fitted" } else { "kept" };
        let size = size.map_or_else(String::new, |size| format!("largest = {size:?}\n"));
        write!(toml, "\n[search.moments]\nscale = {scale:?}\n{size}").expect("a String");
    }
    let others = others.iter().map(|own| own.first);
    let others = others.filter(|name| last(name) != "scale");
    Ok(Found {
        toml,
        points,
        others: others.map(str::to_owned).collect(),
    })
}

pub fn search(
    pcr: &Pcr,
    settings: &[Setting],
    files: &mut Vec<(String, String)>,
    links: &Links,
    log: &mut Log,
) -> String {
    let kind = pcr.control.item.cry;
    if !matches!(kind, 2 | 3) {
        return String::new();
    }
    let line = pcr.control.line;
    let found = match tables(pcr, settings, files, links, log) {
        Ok(found) => found,
        Err(why) => {
            let reason = format!(
                "{kind}: a search with {why} is left out; the project starts a refinement from \
                 the values of the file"
            );
            log.note(line, "Cry", reason);
            return String::new();
        }
    };
    let Found {
        toml,
        points,
        others,
    } = found;
    if let Some(text) = points {
        files.push((settings[0].file(POINTS), text));
    }
    let own = match kind {
        2 => "simulated annealing within the same limits takes the place of the random trials",
        _ => {
            "the search finds its first temperature and its steps by itself, and ends when nothing \
             moves any more"
        }
    };
    let reason = format!("{kind}: {own}; it takes every reflection of the list");
    log.note(line, "Cry", reason);
    if !others.is_empty() {
        let mut reason = format!("{kind}: the search leaves {} as given", others.join(", "));
        if toml.contains("[search.moments]") && others.iter().any(|name| is_of_atoms(name)) {
            reason += "; with `atoms = true` under [search.moments] it moves positions and \
                       extinction between their limits too";
        }
        log.note(line, "Cry", reason);
    }
    let exchange = pcr.search.last().filter(|_| kind == 3);
    if let Some(row) = exchange.filter(|row| row.item.iter().any(|v| v.get() != 0.0)) {
        let reason = "the search exchanges atoms by itself; coefficients that are either real or \
                      imaginary go as pairs into `either` of [search.moments]";
        log.note(row.line, "ISwap", reason);
    }
    toml
}
