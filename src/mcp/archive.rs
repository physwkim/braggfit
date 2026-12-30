//! A refinement as one CIF for an archive, by the names of the core and the powder dictionary of
//! the IUCr.

use std::collections::BTreeSet;
use std::fmt::Write as _;

use crate::engine::{Fraction, Image, Phase, Quantity, Status, atomic_mass, identity_first};
use crate::io::cif::{Word, name, words};
use crate::project::axis::Axis;
use crate::project::numbers::{number, with_esd};
use crate::project::{Method, Project, Snapshot, structures};
use phasesmith_crystallography::{Rational, SymmetryOperation};

use crate::mcp::cif::{self, Agreement, Facts, agreement, data_name, element, orbits, quoted};
use crate::mcp::curves::Curves;
use crate::mcp::reflections;
use crate::mcp::structure::Rule;
use crate::mcp::view::{self, esd_of};

/// The largest that the geometry of a project goes to.
const FARTHEST: f64 = 5.0;
/// Mg in one Å³ filled with 1 u, over m³.
const DENSITY: f64 = 1.660_539_066_60;

/// A phase as one or more patterns have it.
struct Placed {
    phase: Phase,
    patterns: Vec<String>,
    block: String,
    /// Of its cell and atoms.
    text: String,
}

/// `items` is the text of a CIF with what a refinement does not know, such as the authors, the
/// temperature and the instrument. A block of it named like a pattern goes to the block of that
/// pattern, one named like a phase to that of the phase, any other to the first phase.
pub fn archive(
    project: &Project,
    revision: Option<u64>,
    items: Option<&str>,
) -> Result<String, String> {
    let made = made(project, revision, items)?;
    Ok(made.into_iter().map(|own| own.text).collect())
}

/// The blocks of the archive.
pub(crate) fn made(
    project: &Project,
    revision: Option<u64>,
    items: Option<&str>,
) -> Result<Vec<Made>, String> {
    let snapshot = &*view::shown(project, revision)?;
    let mut placed = placed(snapshot)?;
    let curves = view::curves(project, snapshot)?;
    let together = placed.len() == 1 && curves.len() == 1;
    let mut names = BTreeSet::new();
    let mut own_block = |wanted: String| {
        let mut block = wanted.clone();
        let mut count = 1;
        while !names.insert(block.to_ascii_lowercase()) {
            count += 1;
            block = format!("{wanted}_{count}");
        }
        block
    };
    for i in 0..placed.len() {
        let name = placed[i].phase.name.clone();
        let differs = placed.iter().filter(|own| own.phase.name == name).count() > 1;
        placed[i].block = own_block(data_name(&match differs {
            true => format!("{name}_{}", placed[i].patterns[0]),
            false => name,
        }));
    }
    let blocks: Vec<String> = (curves.iter())
        .map(|own| match together {
            true => placed[0].block.clone(),
            false => own_block(data_name(&own.pattern)),
        })
        .collect();

    let mut made: Vec<Made> = Vec::new();
    for (i, own) in placed.iter().enumerate() {
        let is_first = (placed[..i].iter()).all(|other| other.phase.name != own.phase.name);
        let mut text = own.text.clone();
        text += &refinement(snapshot);
        if !together {
            let _ = writeln!(text, "_pd_block_id {}", own.block);
            text += "loop_\n_pd_block_diffractogram_id\n";
            for (curves, block) in curves.iter().zip(&blocks) {
                if own.patterns.contains(&curves.pattern) {
                    let _ = writeln!(text, "{block}");
                }
            }
            if let [only] = &curves[..] {
                let found = agreement(snapshot, &only.pattern)?;
                let found = found.iter().find(|fit| fit.phase == own.phase.name);
                text += &found.map_or(String::new(), Agreement::items);
            }
        }
        text += &match is_first {
            true => bonds(project, revision, &own.phase)?,
            false => format!("# The distances are in the block {}\n", {
                let first = placed.iter().find(|one| one.phase.name == own.phase.name);
                first.map_or("", |first| &first.block)
            }),
        };
        made.push(Made {
            names: vec![own.phase.name.clone(), own.block.clone()],
            pattern: None,
            remarks: Vec::new(),
            text,
        });
    }
    for (own, block) in curves.iter().zip(&blocks) {
        let text = pattern_text(project, revision, snapshot, own, &placed, together)?;
        match together {
            true => {
                let whole = &mut made[0];
                whole.names.push(own.pattern.clone());
                whole.pattern = Some(own.pattern.clone());
                let _ = write!(whole.text, "_pd_block_id {block}\n{text}");
            }
            false => made.push(Made {
                names: vec![own.pattern.clone(), block.clone()],
                pattern: Some(own.pattern.clone()),
                remarks: Vec::new(),
                text: format!("data_{block}\n_pd_block_id {block}\n{text}"),
            }),
        }
    }
    for own in &mut made {
        let remarks = own.text.lines().filter_map(|line| line.strip_prefix("# "));
        own.remarks = remarks.map(str::to_owned).collect();
    }
    if let Some(items) = items {
        add(&mut made, items)?;
    }
    Ok(made)
}

fn placed(snapshot: &Snapshot) -> Result<Vec<Placed>, String> {
    let covariance = (snapshot.fit.as_ref()).and_then(|fit| fit.covariance.as_ref());
    let volumes = crate::engine::volumes(&*snapshot.experiment, &snapshot.params, covariance)
        .map_err(|error| error.to_string())?;
    let mut placed: Vec<Placed> = Vec::new();
    for (pattern, phases) in structures(snapshot)? {
        for phase in phases {
            let volume = (volumes.iter())
                .find(|own| own.phase == format!("{pattern}/{}", phase.name))
                .or_else(|| volumes.iter().find(|own| own.phase == phase.name));
            let esd = |parameter: &str| esd_of(snapshot, &pattern, &phase.name, parameter);
            let text = cif::write(&phase, volume.and_then(|own| own.esd), esd)?;
            let same = |own: &&mut Placed| own.phase.name == phase.name && own.text == text;
            match placed.iter_mut().find(same) {
                Some(own) => own.patterns.push(pattern.clone()),
                None => placed.push(Placed {
                    phase,
                    patterns: vec![pattern.clone()],
                    block: String::new(),
                    text,
                }),
            }
        }
    }
    if placed.is_empty() {
        return Err("there is no phase to archive".into());
    }
    for own in &mut placed {
        own.text += &content(&own.phase)?;
    }
    Ok(placed)
}

/// What follows from the cell and its atoms, and what the block leaves out.
fn content(phase: &Phase) -> Result<String, String> {
    let mut text = format!("_pd_phase_name {}\n", quoted(&phase.name));
    let mut mass = Some(0.0);
    for (site, count) in phase.sites().iter().zip(orbits(phase)?) {
        let own = atomic_mass(&element(&site.element));
        mass = mass
            .zip(own)
            .map(|(sum, own)| sum + own * site.occupancy * count as f64);
    }
    let facts = Facts::of(phase)?;
    if let Some(mass) = mass.filter(|mass| *mass > 0.0) {
        let density = DENSITY * mass / facts.volume;
        let _ = writeln!(text, "_exptl_crystal_density_diffrn {density:.4}");
        if let Some((units, _)) = facts.formula {
            let weight = mass / f64::from(units);
            let _ = writeln!(text, "_chemical_formula_weight {weight:.3}");
        }
    }
    if phase.magnetic.is_some() {
        text += "# The moments are left out: a magnetic CIF holds them\n";
    }
    if phase.modulated.is_some() {
        text += "# The average structure: the waves of the phase are left out\n";
    }
    Ok(text)
}

fn refinement(snapshot: &Snapshot) -> String {
    let program = concat!("'BraggFit ", env!("CARGO_PKG_VERSION"), "'");
    let mut text = format!("_audit_creation_method {program}\n");
    let Some((method, report)) = snapshot.refined() else {
        text += "# Not refined: the values are those of the model\n";
        return text;
    };
    let _ = writeln!(text, "_computing_structure_refinement {program}");
    let method = match method {
        Method::Rietveld => "Rietveld",
        Method::LeBail => "Le Bail",
    };
    let end = match &report.status {
        Status::Converged => "converged",
        Status::NotConverged(_) => "did not converge",
        Status::Cancelled => "was cancelled",
    };
    let _ = writeln!(
        text,
        "_refine_special_details '{method} refinement, which {end}; iterations: {}'",
        report.iterations
    );
    let _ = writeln!(text, "_refine_ls_matrix_type full");
    let _ = writeln!(text, "_refine_ls_number_parameters {}", report.factors.free);
    let _ = writeln!(
        text,
        "_refine_ls_number_restraints {}",
        snapshot.experiment.restraints.len()
    );
    text
}

/// The atoms bound to every atom of the list, and the angles between them, by the rule that the
/// window draws bonds by.
fn bonds(project: &Project, revision: Option<u64>, phase: &Phase) -> Result<String, String> {
    let sites = phase.sites();
    let elements: Vec<String> = sites.iter().map(|site| element(&site.element)).collect();
    let rule = Rule::of(elements.iter().map(String::as_str), None);
    let reach = rule.reach();
    if reach <= 0.0 {
        return Ok(String::new());
    }
    let (_, found) = view::geometry(project, revision, reach.min(FARTHEST))?;
    let at = |image: &Image| sites.iter().position(|site| site.label == image.label);
    let is_bond = |one: &Image, two: &Image, length: f64| {
        at(one)
            .zip(at(two))
            .is_some_and(|(one, two)| rule.bound(one, two, length))
    };
    let operations = identity_first(phase.space_group());
    let mut bound: Vec<[&Image; 2]> = Vec::new();
    let (mut distances, mut angles) = (String::new(), String::new());
    for own in &found {
        match &own.quantity {
            Quantity::Distance {
                phase: name,
                atoms: [centre, other],
            } if *name == phase.name && is_bond(centre, other, own.value) => {
                bound.push([centre, other]);
                let _ = writeln!(
                    distances,
                    "{} {} {} {} yes",
                    quoted(&centre.label),
                    quoted(&other.label),
                    with_esd(own.value, own.esd),
                    code(&operations, other)
                );
            }
            Quantity::Angle {
                phase: name,
                atoms: [one, centre, other],
            } if *name == phase.name
                && bound.contains(&[centre, one])
                && bound.contains(&[centre, other]) =>
            {
                let _ = writeln!(
                    angles,
                    "{} {} {} {} {} {} yes",
                    quoted(&one.label),
                    quoted(&centre.label),
                    quoted(&other.label),
                    with_esd(own.value, own.esd),
                    code(&operations, one),
                    code(&operations, other)
                );
            }
            _ => {}
        }
    }
    let mut text = String::new();
    if !distances.is_empty() {
        text += "loop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n\
                 _geom_bond_distance\n_geom_bond_site_symmetry_2\n_geom_bond_publ_flag\n";
        text += &distances;
    }
    if !angles.is_empty() {
        text += "loop_\n_geom_angle_atom_site_label_1\n_geom_angle_atom_site_label_2\n\
                 _geom_angle_atom_site_label_3\n_geom_angle\n_geom_angle_site_symmetry_1\n\
                 _geom_angle_site_symmetry_3\n_geom_angle_publ_flag\n";
        text += &angles;
    }
    Ok(text)
}

/// Such as `4_655`: the number of the operation in the list of the block and the cells added to it,
/// counted from 5.
fn code(operations: &[SymmetryOperation], image: &Image) -> String {
    let own = operations.iter().enumerate().find_map(|(i, operation)| {
        if operation.rotation() != image.rotation {
            return None;
        }
        let part = |own: Rational| own.numerator() as f64 / own.denominator() as f64;
        let translation = operation.translation().map(part);
        let cells: [f64; 3] = std::array::from_fn(|k| image.translation[k] - translation[k]);
        let whole = cells.iter().all(|own| (own - own.round()).abs() < 1e-6);
        whole.then(|| (i + 1, cells.map(|own| 5 + own.round() as i64)))
    });
    match own {
        Some((1, [5, 5, 5])) => ".".to_owned(),
        Some((number, cells)) if cells.iter().all(|own| (0..=9).contains(own)) => {
            let [a, b, c] = cells;
            format!("{number}_{a}{b}{c}")
        }
        _ => "?".to_owned(),
    }
}

fn pattern_text(
    project: &Project,
    revision: Option<u64>,
    snapshot: &Snapshot,
    own: &Curves,
    placed: &[Placed],
    together: bool,
) -> Result<String, String> {
    let pattern = &own.pattern;
    let phases: Vec<&Placed> = (placed.iter())
        .filter(|one| one.patterns.contains(pattern))
        .collect();
    let is_alone = snapshot.experiment.patterns.len() == 1;
    let only = match &phases[..] {
        [only] if together || !is_alone => Some(only.phase.name.as_str()),
        _ => None,
    };
    let mut text = cif::measurement(snapshot, pattern, only)?;
    if only.is_none() && !is_alone {
        for fit in agreement(snapshot, pattern)? {
            for line in fit.items().lines() {
                let _ = writeln!(text, "# {}: {line}", fit.phase);
            }
        }
    }
    let report = snapshot.refined().map(|(_, report)| &report.patterns);
    let report = report.and_then(|all| all.iter().find(|own| own.name == *pattern));
    // Empty for a phase alone, and where one has no known mass.
    let shares = report.map_or(&[][..], |report| &report.fractions);
    text += "loop_\n_pd_phase_id\n_pd_phase_block_id\n";
    if !shares.is_empty() {
        text += "_pd_phase_mass_%\n";
    }
    for own in &phases {
        let name = &own.phase.name;
        let _ = write!(text, "{} {}", quoted(name), own.block);
        if !shares.is_empty() {
            let share = shares.iter().find(|share| share.phase == *name);
            let percent =
                |share: &Fraction| with_esd(100.0 * share.value, share.esd.map(|esd| 100.0 * esd));
            let _ = write!(text, " {}", share.map_or("?".to_owned(), percent));
        }
        text.push('\n');
    }
    let list = match reflections::reflections(project, revision, Some(pattern), None) {
        Ok(found) => match &found.merged {
            Some(Ok(merged)) => reflections::merged_loop(merged, own.ratios),
            _ => reflections::cif_loops(&found),
        },
        // A pattern far from every reflection has none; a list may not be mergeable.
        Err(why) => format!("# {}\n", why.replace('\n', " ")),
    };
    text += &profile(snapshot, own);
    text += &list;
    Ok(text)
}

/// The data and the curves point by point.
fn profile(snapshot: &Snapshot, own: &Curves) -> String {
    // The dictionary counts energies in eV.
    let (item, factor) = match own.axis {
        Axis::Angle => ("_pd_meas_2theta_scan", 1.0),
        Axis::Time => ("_pd_meas_time_of_flight", 1.0),
        Axis::Energy => ("_pd_proc_energy_detection", 1000.0),
        Axis::Distance => return "# No dictionary has names for the points of a G(r)\n".to_owned(),
        Axis::Number => return String::new(),
    };
    let mut text = String::new();
    let _ = writeln!(text, "_pd_proc_number_of_points {}", own.two_theta.len());
    let left = view::excluded(snapshot, &own.pattern);
    if !left.is_empty() {
        let left = left.iter().map(|region| {
            let [low, high] = region.map(|end| number(end * factor));
            format!("{low} to {high}")
        });
        let left = left.collect::<Vec<_>>().join(", ");
        let _ = writeln!(text, "_pd_proc_info_excluded_regions '{left}'");
    }
    let _ = writeln!(
        text,
        "loop_\n_pd_data_point_id\n{item}\n_pd_proc_intensity_total\n_pd_proc_ls_weight\n\
         _pd_calc_intensity_total\n_pd_proc_intensity_bkg_calc"
    );
    for i in 0..own.two_theta.len() {
        let sigma = own.weighted_by.as_ref().map(|all| all[i]);
        let _ = writeln!(
            text,
            "{} {} {} {} {} {}",
            i + 1,
            number(own.two_theta[i] * factor),
            number(own.observed[i]),
            sigma.map_or(".".to_owned(), |sigma| number(sigma.powi(-2))),
            number(own.calculated[i]),
            number(own.background[i]),
        );
    }
    text
}

/// A block of the file, with the names that further items may call it by.
pub(crate) struct Made {
    pub names: Vec<String>,
    /// Whose points are in it.
    pub pattern: Option<String>,
    /// The comments, which are lost to one who reads the items.
    pub remarks: Vec<String>,
    pub text: String,
}

/// An item, or a loop of them.
pub(crate) struct Items<'a> {
    /// As written.
    pub names: Vec<&'a str>,
    pub values: Vec<Word<'a>>,
    pub is_loop: bool,
}

/// The items of every data block, with its name.
pub(crate) fn blocks(text: &str) -> Result<Vec<(&str, Vec<Items<'_>>)>, String> {
    let words = words(text);
    let mut all: Vec<(&str, Vec<Items>)> = Vec::new();
    let is = |word: &Word, start: &str| {
        !word.0 && (word.1.get(..start.len())).is_some_and(|own| own.eq_ignore_ascii_case(start))
    };
    let ends = |word: &Word| {
        name(word).is_some()
            || ["data_", "loop_", "save_"]
                .iter()
                .any(|start| is(word, start))
    };
    let mut at = 0;
    while let Some(word) = words.get(at) {
        at += 1;
        if is(word, "data_") {
            all.push((&word.1["data_".len()..], Vec::new()));
            continue;
        }
        let is_loop = is(word, "loop_");
        let names: Vec<&str> = match is_loop {
            true => {
                let own = words[at..].iter().take_while(|word| name(word).is_some());
                own.map(|word| word.1).collect()
            }
            false if name(word).is_some() => vec![word.1],
            false => return Err(format!("{} is no item of a CIF", shortened(word.1))),
        };
        if is_loop {
            at += names.len();
        }
        let values = words[at..].iter().take_while(|word| !ends(word));
        let values: Vec<Word> = values.copied().collect();
        at += values.len();
        let whole = match is_loop {
            true => {
                !values.is_empty() && !names.is_empty() && values.len().is_multiple_of(names.len())
            }
            false => values.len() == 1,
        };
        if !whole {
            let name = names.first().copied().unwrap_or("loop_");
            return Err(format!("the values of {name} do not fit its names"));
        }
        let Some((_, items)) = all.last_mut() else {
            return Err("an item stands before the first data_".into());
        };
        items.push(Items {
            names,
            values,
            is_loop,
        });
    }
    Ok(all)
}

fn shortened(text: &str) -> String {
    text.chars().take(40).collect()
}

fn add(made: &mut [Made], items: &str) -> Result<(), String> {
    let plain = |name: &str| name.to_ascii_lowercase().replace('.', "_");
    let found = blocks(items).map_err(|why| format!("the further items: {why}"))?;
    if found.is_empty() {
        return Err("the further items have no data_ block".into());
    }
    for (block, items) in found {
        let own = (made.iter()).position(|own| {
            (own.names.iter()).any(|name| data_name(name).eq_ignore_ascii_case(&data_name(block)))
        });
        let own = &mut made[own.unwrap_or(0)];
        let mut there: BTreeSet<String> = (blocks(&own.text)?.iter())
            .flat_map(|(_, items)| items)
            .flat_map(|items| items.names.iter().map(|name| plain(name)))
            .collect();
        for items in items {
            // A form that is filled in later has these.
            if items.values.iter().all(|own| *own == (false, "?")) {
                continue;
            }
            for name in &items.names {
                if !there.insert(plain(name)) {
                    return Err(format!(
                        "the further items give {name} of data_{block}, which is there already: \
                         take it out"
                    ));
                }
            }
            own.text += &written(&items);
        }
    }
    Ok(())
}

fn written(items: &Items) -> String {
    let word = |(in_quotes, text): &Word| match in_quotes {
        false => (*text).to_owned(),
        true if text.contains('\n') || (text.contains('\'') && text.contains('"')) => {
            format!("\n;{text}\n;\n")
        }
        true if text.contains('\'') => format!("\"{text}\""),
        true => format!("'{text}'"),
    };
    let mut text = String::new();
    if !items.is_loop {
        let _ = writeln!(text, "{} {}", items.names[0], word(&items.values[0]));
        return text;
    }
    let _ = writeln!(text, "loop_\n{}", items.names.join("\n"));
    for row in items.values.chunks(items.names.len()) {
        let row: Vec<String> = row.iter().map(word).collect();
        let _ = writeln!(text, "{}", row.join(" "));
    }
    text
}
