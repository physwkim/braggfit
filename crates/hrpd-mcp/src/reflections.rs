//! The reflections of a snapshot, as a table and as a CIF.

use std::fmt::Write as _;
use std::path::Path;

use hrpd_project::axis::Axis;
use hrpd_project::numbers::number;
use hrpd_project::reflections::{Listed, Reflections};
use hrpd_project::{Command, Project, Reply, Snapshot};
use serde_json::{Map, Value, json};

use crate::charge_flipping;
use crate::cif::{measurement, quoted};
use crate::view::{self, one, words};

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
    let mut found = one(patterns, pattern, "pattern", |own| &own.pattern)?;
    if found.list.is_empty() {
        let name = &found.pattern;
        return Err(match found.axis {
            Axis::Number => {
                format!("{name} is a list of intensities: its curves are the reflections")
            }
            _ => format!("{name} has no reflections"),
        });
    }
    if let Some(phase) = phase {
        found.list.retain(|own| own.phase == phase);
        if found.list.is_empty() {
            return Err(format!("{} has no reflections of {phase}", found.pattern));
        }
    }
    Ok(found)
}

/// By the end of the name a CIF (.cif), the input of a program that looks for a density without
/// phases (.inflip) or for the atoms in it (.edma), or else a table.
pub fn file_text(
    project: &Project,
    revision: Option<u64>,
    found: &Reflections,
    path: &Path,
) -> Result<String, String> {
    let end = path.extension().and_then(|end| end.to_str());
    match end.unwrap_or("").to_ascii_lowercase().as_str() {
        "cif" => cif(&*view::shown(project, revision)?, found),
        "inflip" => charge_flipping::superflip(project, revision, found, path),
        "edma" => charge_flipping::edma(project, revision, found, path),
        _ => Ok(text(found)),
    }
}

type Column = (&'static str, fn(&Listed) -> Option<f64>);

const COLUMNS: [Column; 13] = [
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
];

/// Of the columns, in every answer and file.
pub const ABOUT: &str = "d in Å; fwhm as the position; f2 = |F|² of one cell in e² or fm², \
     a and b the real and imaginary part of F without absorption, areas of the reference line; \
     esd from the σ of the data, the model taken as exact, or those of a Le Bail fit; \
     size = λ/(β cos θ) in Å and strain = β/(4 tan θ) from the integral breadths of the model; \
     measured = share of the profile on measured points";

pub fn text(found: &Reflections) -> String {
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

/// By the names of the core and the powder dictionary of the IUCr, which have none for a size and a
/// strain and take no broken indices.
pub fn cif(snapshot: &Snapshot, found: &Reflections) -> Result<String, String> {
    let mut text = String::from("data_reflections\n");
    let _ = writeln!(text, "_pd_block_id {}", quoted(&found.pattern));
    let mut phases = found.list.iter().map(|own| own.phase.as_str());
    let first = phases.next();
    let only = first.filter(|first| phases.all(|own| own == *first));
    text += &measurement(snapshot, &found.pattern, only)?;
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
    Ok(text)
}

/// One reflection of an answer, without what it does not have.
pub fn shown(axis: Axis, own: &Listed) -> Value {
    let brief = |value: f64| -> Value {
        let rounded = format!("{value:.5e}").parse().unwrap_or(value);
        json!(rounded)
    };
    let mut told = Map::new();
    told.insert("phase".into(), json!(own.phase));
    told.insert("hkl".into(), json!(own.hkl));
    told.insert("multiplicity".into(), json!(own.multiplicity));
    told.insert("d".into(), brief(own.d));
    told.insert(axis.column().into(), json!(axis.round(own.position)));
    for (name, of) in COLUMNS {
        match (name, of(own)) {
            ("magnetic", _) if own.magnetic => {
                told.insert(name.into(), json!(true));
            }
            ("magnetic", _) | (_, None) => {}
            (_, Some(value)) => {
                told.insert(name.into(), brief(value));
            }
        }
    }
    Value::Object(told)
}
