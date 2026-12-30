//! The reflections of a snapshot, as a table and as a CIF.

use std::fmt::Write as _;
use std::path::Path;

use crate::engine::{Mean, Merged};
use crate::project::axis::Axis;
use crate::project::numbers::number;
use crate::project::reflections::{Listed, Reflections, listed};
use crate::project::{Command, Project, Reply, Snapshot};
use serde_json::{Map, Value, json};

use crate::mcp::charge_flipping;
use crate::mcp::cif::{measurement, quoted};
use crate::mcp::shelxs;
use crate::mcp::view::{self, one, words};
use crate::mcp::xlens;
pub use crate::mcp::xlens::Pow;

/// Those of `pattern`, or of the only one, and of one phase if it is given.
pub fn reflections(
    project: &Project,
    revision: Option<u64>,
    pattern: Option<&str>,
    phase: Option<&str>,
) -> Result<Reflections, String> {
    let request = Command::Reflections { revision };
    let Reply::Reflections { patterns, .. } = project.execute(request).map_err(words)? else {
        unreachable!("the reply to this request");
    };
    chosen(patterns, pattern, phase)
}

/// Those of a project as it was, without waiting for it.
pub fn reflections_of(
    snapshot: &Snapshot,
    pattern: Option<&str>,
    phase: Option<&str>,
) -> Result<Reflections, String> {
    chosen(listed(snapshot).map_err(words)?, pattern, phase)
}

fn chosen(
    patterns: Vec<Reflections>,
    pattern: Option<&str>,
    phase: Option<&str>,
) -> Result<Reflections, String> {
    let mut found = one(patterns, pattern, "pattern", |own| &own.pattern)?;
    let name = &found.pattern;
    if let Some(merged) = &mut found.merged {
        let merged = (merged.as_mut())
            .map_err(|why| format!("{name}: {why}; its curves are the reflections as they are"))?;
        merged.retain(|own| !own.list.is_empty() && phase.is_none_or(|phase| own.phase == phase));
        if merged.is_empty() {
            let of = phase.map_or(String::new(), |phase| format!(" of {phase}"));
            return Err(format!("{name} has no reflections{of}"));
        }
        return Ok(found);
    }
    if found.list.is_empty() {
        return Err(format!("{name} has no reflections"));
    }
    if let Some(phase) = phase {
        found.list.retain(|own| own.phase == phase);
        if found.list.is_empty() {
            return Err(format!("{} has no reflections of {phase}", found.pattern));
        }
    }
    Ok(found)
}

/// Of a list merged intensities, a table or a list to load again (.int). Of a pattern, by the end
/// of the name, a CIF (.cif), the sums over reflections that overlap in a Le Bail fit (.int), the
/// input of a program that looks for a density without phases (.inflip) or for the atoms in it
/// (.edma), the magnetic structure factors (.mstf), or else a table. Of either the crystal and
/// |F|² for SHELXS (.ins, .hkl) and SIR97 (.sir, .hkl); of a pattern also for XLENS (.cdr, .pow).
pub fn file_text(
    project: &Project,
    revision: Option<u64>,
    found: &Reflections,
    path: &Path,
    layout: Pow,
) -> Result<String, String> {
    let end = path.extension().and_then(|end| end.to_str());
    let end = end.unwrap_or("").to_ascii_lowercase();
    if layout != Pow::default() && end != "pow" {
        return Err(format!(
            "{} is no .pow file, the only one with two layouts",
            path.display()
        ));
    }
    match end.as_str() {
        "ins" => return shelxs::ins(&*view::shown(project, revision)?, found),
        "sir" => {
            let stem = charge_flipping::stem(path)?;
            return shelxs::sir(&*view::shown(project, revision)?, found, &stem);
        }
        "cdr" => return xlens::cdr(&*view::shown(project, revision)?, found),
        "pow" => return xlens::pow(&*view::shown(project, revision)?, found, layout),
        "hkl" => return shelxs::hkl(&*view::shown(project, revision)?, found),
        _ => {}
    }
    if let Some(Ok(merged)) = &found.merged {
        return match end.as_str() {
            "cif" | "inflip" | "edma" | "mstf" => Err(format!(
                "{} is a list of intensities: merged it is written as a table or as .int",
                found.pattern
            )),
            "int" => intensities(&*view::shown(project, revision)?, &found.pattern, merged),
            _ => Ok(text(found)),
        };
    }
    match end.as_str() {
        "int" => {
            let phase = &found.list[0].phase;
            if found.list.iter().any(|own| own.phase != *phase) {
                return Err("an .int file holds one phase: choose it".into());
            }
            view::shown(project, revision)?.overlap_list(&found.pattern, phase)
        }
        "cif" => cif(&*view::shown(project, revision)?, found),
        "inflip" => charge_flipping::superflip(project, revision, found, path),
        "edma" => charge_flipping::edma(project, revision, found, path),
        "mstf" => magnetic_factors(found),
        _ => Ok(text(found)),
    }
}

type Column = (&'static str, fn(&Listed) -> Option<f64>);

const COLUMNS: [Column; 19] = [
    ("fwhm", |r| r.width),
    ("f2_observed", |r| r.squared_observed),
    ("f2_esd", |r| r.squared_esd),
    ("f2_calculated", |r| r.squared_calculated),
    ("a", |r| r.factor.map(|[a, _]| a)),
    ("b", |r| r.factor.map(|[_, b]| b)),
    ("area_observed", |r| r.observed),
    ("area_esd", |r| r.esd),
    ("area_calculated", |r| r.calculated),
    ("size", |r| r.size),
    ("strain", |r| r.strain),
    ("measured", |r| r.measured),
    ("magnetic", |r| Some(f64::from(u8::from(r.magnetic)))),
    ("joined", |r| Some(f64::from(u8::from(r.joined)))),
    ("mixed", |r| Some(f64::from(u8::from(r.mixed)))),
    ("gaussian", |r| r.voigt.map(|own| own.gaussian[0])),
    ("lorentzian", |r| r.voigt.map(|own| own.lorentzian[0])),
    ("gaussian_high", |r| r.voigt.map(|own| own.gaussian[1])),
    ("lorentzian_high", |r| r.voigt.map(|own| own.lorentzian[1])),
];

/// Of the columns, in every answer and file.
pub const ABOUT: &str = "d in Å; fwhm as the position; f2 = |F|² of one cell in e² or fm², \
     a and b the real and imaginary part of F without absorption, areas of the reference line; \
     esd from the σ of the data, the model taken as exact, or those of a Le Bail fit; \
     size = λ/(β cos θ) in Å and strain = β/(4 tan θ) from the integral breadths of the model; \
     measured = share of the profile on measured points; \
     joined = an extracted sum of a nuclear and a magnetic reflection; \
     mixed = the phase has a nuclear and a magnetic one at this place, each listed by itself; \
     gaussian and lorentzian = FWHM of the parts of a pseudo-Voigt function, as fwhm, of the low \
     side, and gaussian_high and lorentzian_high of the high side";

pub const ABOUT_MERGED: &str = "means over the equivalents by the magnetic group of a phase with \
     moments, or else by its space group, weighted by 1/σ²; esd from the σ, or from the scatter \
     where that is larger; what the model forbids is left out";

/// h, k and l with the propagation vector of a satellite.
/// Its h, k and l with the propagation vector.
pub fn place(own: &Mean) -> [f64; 3] {
    std::array::from_fn(|i| f64::from(own.component.hkl[i]) + own.wave[i])
}

fn merged_text(pattern: &str, merged: &[Merged]) -> String {
    let mut text = format!("# {pattern}\n# {ABOUT_MERGED}\n");
    text.push_str("# h k l domain count observed esd calculated\n");
    for own in merged {
        let _ = writeln!(text, "# phase {}: {}", own.phase, told(own));
        for mean in &own.list {
            let [h, k, l] = place(mean).map(number);
            let [observed, esd, calculated] =
                [mean.observed, mean.esd, mean.calculated].map(number);
            let _ = writeln!(
                text,
                "{h} {k} {l} {} {} {observed} {esd} {calculated}",
                mean.component.domain + 1,
                mean.count
            );
        }
    }
    text
}

fn told(own: &Merged) -> String {
    let mut told = format!(
        "{} observations, {} unique",
        own.observations,
        own.list.len()
    );
    if let Some(r) = own.r_internal {
        let _ = write!(told, ", R_int {:.2} %", 100.0 * r);
    }
    if let Some(mean) = own.nothing_over_sigma {
        let _ = write!(
            told,
            ", {} forbidden left out with a mean I/σ of {mean:.1}",
            own.nothing
        );
    }
    told
}

/// The layout that `IntensityFormat::Fullprof` reads, of one phase.
fn intensities(snapshot: &Snapshot, pattern: &str, merged: &[Merged]) -> Result<String, String> {
    let [own] = merged else {
        return Err("an .int file holds one phase: choose it".into());
    };
    if own
        .list
        .iter()
        .any(|mean| mean.component.partial != [0.0; 2])
    {
        return Err("partial structure factors do not go into an .int file".into());
    }
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|member| member.name == pattern);
    let line = member.and_then(|member| member.setup.lines.first());
    let wavelength = line.ok_or("the list has no wavelength")?.wavelength;
    let mut waves: Vec<[f64; 3]> = Vec::new();
    for mean in &own.list {
        if !waves.contains(&mean.wave) {
            waves.push(mean.wave);
        }
    }
    if waves == [[0.0; 3]] {
        waves.clear();
    }
    let least = (own.list.iter()).fold(f64::INFINITY, |least, mean| least.min(mean.esd));
    let digits = (2.0 - least.log10().floor()).clamp(0.0, 9.0) as usize;
    let largest = own
        .list
        .iter()
        .flat_map(|mean| [mean.observed.abs(), mean.esd]);
    let largest = largest.fold(0.0, f64::max);
    let width = format!("{largest:.digits$}").len() + 2;
    let indices = if waves.is_empty() { 3 } else { 4 };
    let mut text = format!(
        "{pattern} {}: {}\n({indices}i5,2f{width}.{digits},i4)\n{} 0 0\n",
        own.phase,
        told(own),
        number(wavelength),
    );
    if !waves.is_empty() {
        let _ = writeln!(text, "{}", waves.len());
        for (n, wave) in (1..).zip(&waves) {
            let [x, y, z] = wave.map(number);
            let _ = writeln!(text, "{n} {x} {y} {z}");
        }
    }
    for mean in &own.list {
        for index in mean.component.hkl {
            let _ = write!(text, "{index:5}");
        }
        if let Some(n) = waves.iter().position(|wave| *wave == mean.wave) {
            let _ = write!(text, "{:5}", n + 1);
        }
        let _ = writeln!(
            text,
            "{:width$.digits$}{:width$.digits$}{:4}",
            mean.observed,
            mean.esd,
            mean.component.domain + 1
        );
    }
    Ok(text)
}

/// What an answer says of merged reflections, at most `most` of each phase.
pub fn shown_merged(merged: &[Merged], most: usize) -> Value {
    let phases = merged.iter().map(|own| {
        let shown = own.list.iter().take(most).map(|mean| {
            json!({
                "hkl": place(mean),
                "domain": mean.component.domain + 1,
                "count": mean.count,
                "observed": brief(mean.observed),
                "esd": brief(mean.esd),
                "calculated": brief(mean.calculated),
            })
        });
        json!({
            "phase": own.phase,
            "observations": own.observations,
            "count": own.list.len(),
            "r_int_percent": own.r_internal.map(|r| brief(100.0 * r)),
            "forbidden": own.nothing,
            "forbidden_over_sigma": own.nothing_over_sigma.map(brief),
            "reflections": shown.collect::<Vec<_>>(),
        })
    });
    phases.collect()
}

fn brief(value: f64) -> Value {
    let rounded = format!("{value:.5e}").parse().unwrap_or(value);
    json!(rounded)
}

pub fn text(found: &Reflections) -> String {
    if let Some(Ok(merged)) = &found.merged {
        return merged_text(&found.pattern, merged);
    }
    let mut text = format!("# {}\n# {ABOUT}\n", found.pattern);
    let mut phases: Vec<&str> = Vec::new();
    for own in &found.list {
        if !phases.contains(&&*own.phase) {
            phases.push(&own.phase);
        }
    }
    let _ = write!(text, "# h k l multiplicity d {}", found.axis.column());
    for (name, _) in COLUMNS {
        let _ = write!(text, " {name}");
    }
    text.push('\n');
    for phase in phases {
        let _ = writeln!(text, "# phase {phase}");
        for own in found.list.iter().filter(|own| own.phase == phase) {
            let [h, k, l] = own.hkl.map(number);
            let (d, position) = (number(own.d), number(own.position));
            let _ = write!(text, "{h} {k} {l} {} {d} {position}", own.multiplicity);
            for (_, of) in COLUMNS {
                let value = of(own).map_or("nan".to_owned(), number);
                let _ = write!(text, " {value}");
            }
            text.push('\n');
        }
    }
    text
}

const ABOUT_MOMENTS: &str = "of one cell in μB: m = ∫ M(r) exp(2πi q·r) dr, the magnetic structure \
     factor, and p, its part across q, the magnetic interaction vector, by their real (r) and \
     imaginary (i) components along unit vectors parallel to a, b and c; \
     f2_calculated = |p|² in fm²; d in Å; the magnetic domain and its share, by which its \
     f2_calculated adds to that of the crystal";

/// The magnetic structure factors and interaction vectors of the reflections from moments.
fn magnetic_factors(found: &Reflections) -> Result<String, String> {
    let list: Vec<_> = (found.list.iter())
        .flat_map(|own| own.moments.iter().enumerate().map(move |of| (own, of)))
        .collect();
    if list.is_empty() {
        return Err(format!(
            "{} has no reflection with a magnetic structure factor: a phase with moments that are \
             not of a modulated structure, and is no Le Bail fit, has them",
            found.pattern
        ));
    }
    let mut text = format!("# {}\n# {ABOUT_MOMENTS}\n", found.pattern);
    text.push_str("# h k l multiplicity d f2_calculated");
    for name in ["m", "p"] {
        for axis in ["a", "b", "c"] {
            let _ = write!(text, " {name}{axis}_r {name}{axis}_i");
        }
    }
    text.push_str(" domain share\n");
    let mut phase = None;
    for (own, (domain, moment)) in list {
        if phase != Some(&own.phase) {
            let _ = writeln!(text, "# phase {}", own.phase);
            phase = Some(&own.phase);
        }
        let [h, k, l] = own.hkl.map(number);
        let (d, squared) = (number(own.d), number(moment.squared));
        let _ = write!(text, "{h} {k} {l} {} {d} {squared}", own.multiplicity);
        for part in (moment.whole.iter().chain(&moment.across)).flatten() {
            let _ = write!(text, " {part:.6}");
        }
        let _ = write!(text, " {} {}", domain + 1, number(moment.share));
        text.push('\n');
    }
    Ok(text)
}

/// By the names of the core and the powder dictionary of the IUCr, which have none for a size and a
/// strain and take no broken indices.
pub fn cif(snapshot: &Snapshot, found: &Reflections) -> Result<String, String> {
    let mut text = String::from("data_reflections\n");
    let _ = writeln!(text, "_pd_block_id {}", quoted(&found.pattern));
    let mut phases = found.list.iter().map(|own| own.phase.as_str());
    let first = phases.next();
    let only = first.filter(|first| phases.all(|own| own == *first));
    text += &measurement(snapshot, &found.pattern, only)?;
    text += &cif_loops(found);
    Ok(text)
}

/// The means over the equivalents, on the scale of the list.
pub(crate) fn merged_loop(merged: &[Merged], are_ratios: bool) -> String {
    let plain = |mean: &&Mean| mean.wave == [0.0; 3] && mean.component.domain == 0;
    let all: Vec<(&str, &Mean)> = (merged.iter())
        .flat_map(|own| own.list.iter().map(|mean| (own.phase.as_str(), mean)))
        .collect();
    let kept: Vec<_> = all.iter().filter(|(_, mean)| plain(mean)).collect();
    if are_ratios || kept.is_empty() {
        return "# The list is left out: no dictionary has names for what was measured\n".into();
    }
    let mut text = String::new();
    if kept.len() < all.len() {
        let left = all.len() - kept.len();
        let _ = writeln!(
            text,
            "# {left} satellites and reflections of further domains are left out"
        );
    }
    text += "loop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n_pd_refln_phase_id\n\
             _refln_intensity_meas\n_refln_intensity_sigma\n_refln_intensity_calc\n";
    for (phase, mean) in kept {
        let [h, k, l] = mean.component.hkl;
        let [observed, esd, calculated] = [mean.observed, mean.esd, mean.calculated].map(number);
        let phase = quoted(phase);
        let _ = writeln!(text, "{h} {k} {l} {phase} {observed} {esd} {calculated}");
    }
    text
}

/// The reflections and, over angles, their peaks.
pub(crate) fn cif_loops(found: &Reflections) -> String {
    let mut text = String::new();
    let whole = |own: &&Listed| own.hkl.iter().all(|h| h.fract() == 0.0);
    let list: Vec<&Listed> = found.list.iter().filter(whole).collect();
    if list.len() < found.list.len() {
        let left = found.list.len() - list.len();
        let _ = writeln!(text, "# {left} satellites are left out");
    }
    let mut names = vec![
        "_refln_index_h",
        "_refln_index_k",
        "_refln_index_l",
        "_pd_refln_phase_id",
        "_refln_symmetry_multiplicity",
        "_refln_d_spacing",
        "_refln_F_squared_meas",
        "_refln_F_squared_sigma",
        "_refln_F_squared_calc",
        "_refln_A_calc",
        "_refln_B_calc",
        "_pd_refln_peak_id",
    ];
    let has_factors = list.iter().any(|own| own.factor.is_some());
    if !has_factors {
        names.retain(|name| !["_refln_A_calc", "_refln_B_calc"].contains(name));
    }
    let _ = writeln!(text, "loop_\n{}", names.join("\n"));
    let value = |value: Option<f64>| value.map_or("?".to_owned(), number);
    for (id, own) in (1..).zip(&list) {
        let [h, k, l] = own.hkl.map(number);
        let _ = write!(
            text,
            "{h} {k} {l} {} {} {} {} {} {} ",
            quoted(&own.phase),
            own.multiplicity,
            number(own.d),
            value(own.squared_observed),
            value(own.squared_esd),
            value(own.squared_calculated),
        );
        if has_factors {
            let [a, b] = [0, 1].map(|i| value(own.factor.map(|factor| factor[i])));
            let _ = write!(text, "{a} {b} ");
        }
        let _ = writeln!(text, "{id}");
    }
    if found.axis == Axis::Angle {
        text.push_str(
            "loop_\n_pd_peak_id\n_pd_peak_2theta_maximum\n_pd_peak_width_2theta\n\
             _pd_peak_d_spacing\n",
        );
        for (id, own) in (1..).zip(&list) {
            let (position, width) = (number(own.position), value(own.width));
            let _ = writeln!(text, "{id} {position} {width} {}", number(own.d));
        }
    }
    text
}

/// One reflection of an answer, without what it does not have.
pub fn shown(axis: Axis, own: &Listed) -> Value {
    let mut told = Map::new();
    told.insert("phase".into(), json!(own.phase));
    told.insert("hkl".into(), json!(own.hkl));
    told.insert("multiplicity".into(), json!(own.multiplicity));
    told.insert("d".into(), brief(own.d));
    told.insert(axis.column().into(), json!(axis.round(own.position)));
    for (name, of) in COLUMNS {
        match (name, of(own)) {
            ("magnetic" | "joined" | "mixed", Some(value)) => {
                if value != 0.0 {
                    told.insert(name.into(), json!(true));
                }
            }
            (_, None) => {}
            (_, Some(value)) => {
                told.insert(name.into(), brief(value));
            }
        }
    }
    Value::Object(told)
}
