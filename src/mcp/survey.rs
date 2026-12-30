//! Bond valences of many structures side by side: what is asked, a table and a summary.

use std::fmt::Write as _;
use std::path::PathBuf;
use std::sync::Arc;

use crate::engine::{Answer, Inquiry, Passage, Valences};
use crate::project::{End, JobStatus, Survey, Surveyed};
use serde_json::{Value, json};

use crate::mcp::landscape::Asked;

/// How many structures a client gets at once.
const PAGE: usize = 50;

pub const HEADS: [&str; 14] = [
    "file", "charges", "net", "GII", "GII list", "mean", "ion", "lowest", "open %", "open Å3", "a",
    "b", "c", "3D",
];

/// The map of `asked` is made with `map`; its phase and revision have no meaning here.
pub fn survey(files: Vec<PathBuf>, asked: &Asked, map: bool) -> Result<Survey, String> {
    let of_map = !asked.ion.trim().is_empty()
        || asked.energy
        || !asked.wells.is_empty()
        || [asked.reach, asked.step, asked.above]
            .iter()
            .any(Option::is_some);
    if of_map && !map {
        return Err("an ion, energies, reach, step and above are for a map: ask for one".into());
    }
    let (passing, pairs, table) = asked.passing()?;
    Ok(Survey {
        files,
        asked: Inquiry {
            valences: Valences {
                charges: asked.charges.clone(),
                pairs,
                ..Valences::default()
            },
            ions: match asked.energy {
                true => table.ions,
                false => Vec::new(),
            },
            map: map.then_some(passing),
        },
    })
}

fn charges(own: &Answer) -> String {
    let parts = (own.charges.iter()).map(|(name, charge)| format!("{name}={charge}"));
    parts.collect::<Vec<_>>().join(", ")
}

fn passage(own: &Passage) -> [String; 8] {
    let height = |value: f64| format!("{value:.3}");
    let [a, b, c] = own.along.map(height);
    [
        own.ion.to_string(),
        height(own.lowest),
        format!("{:.2}", 100.0 * own.share),
        format!("{:.2}", own.volume),
        a,
        b,
        c,
        height(own.directions[2]),
    ]
}

/// What was asked of a structure and could not be told, or why it has no line at all.
pub fn troubles(row: &Surveyed) -> Vec<String> {
    let own = match &row.answer {
        Ok(own) => own,
        Err(reason) => return vec![reason.clone()],
    };
    let mut out = Vec::new();
    if !own.neutral {
        out.push(format!("the charges leave {:+.2} in the cell", own.net));
    }
    if let Some(Err(reason)) = &own.instability {
        out.push(format!("no instability index: {reason}"));
    }
    if let Some(Err(reason)) = &own.passage {
        out.push(format!("no map: {reason}"));
    }
    out
}

/// By [`HEADS`]; empty where there is nothing to tell.
pub fn cells(row: &Surveyed) -> [String; HEADS.len()] {
    let mut out: [String; HEADS.len()] = std::array::from_fn(|_| String::new());
    out[0] = row.file.display().to_string();
    let Ok(own) = &row.answer else {
        return out;
    };
    out[1] = charges(own);
    out[2] = format!("{:.2}", own.net + 0.0);
    if let Some(Ok(index)) = &own.instability {
        for (cell, value) in out[3..6]
            .iter_mut()
            .zip([index.cell, index.list, index.mean])
        {
            *cell = format!("{value:.4}");
        }
    }
    if let Some(Ok(found)) = &own.passage {
        for (cell, value) in out[6..].iter_mut().zip(passage(found)) {
            *cell = value;
        }
    }
    out
}

/// What the columns are.
pub fn legend(rows: &[Arc<Surveyed>]) -> Vec<String> {
    let answers = || rows.iter().filter_map(|row| row.answer.as_ref().ok());
    let mut out = vec![
        "charges that were neither given nor in the file are a guess; net: what they leave in the cell"
            .to_owned(),
    ];
    if answers().any(|own| own.instability.is_some()) {
        out.push(
            "GII: global instability index over the atoms of the cell, GII list: over those of the \
             list, mean: mean of |sum − charge|, in valence units"
                .to_owned(),
        );
    }
    let passage = |own: &Answer| own.passage.clone()?.ok();
    if let Some(own) = answers().find_map(passage) {
        let Passage { unit, above, .. } = own;
        out.push(format!(
            "ion: that of the map, in {unit}; lowest: its minimum; open: the part of the cell at most \
             {above} above it; a, b, c: how far above it a way goes on without end along each, 3D: in \
             all directions"
        ));
    }
    out
}

/// The least of `value` and whose it is.
fn least(
    rows: &[Arc<Surveyed>],
    value: impl Fn(&Answer) -> Option<f64>,
) -> Option<(f64, &Surveyed)> {
    let answers = rows.iter().filter_map(|row| {
        let own = row.answer.as_ref().ok()?;
        Some((value(own)?, row.as_ref()))
    });
    answers.min_by(|a, b| a.0.total_cmp(&b.0))
}

/// The whole in a few sentences; `count` is that of the files that were named.
pub fn summary(rows: &[Arc<Surveyed>], count: usize, unused: &[String]) -> Vec<String> {
    let done = rows.len();
    let read = rows.iter().filter(|row| row.answer.is_ok()).count();
    let mut out = vec![match done == count {
        true => format!("{read} of {count} structures"),
        false => format!("{read} structures; {done} of {count} files were looked at"),
    }];
    let clean = (rows.iter()).filter(|row| troubles(row).is_empty()).count();
    if clean < done {
        out.push(format!(
            "{} of them with something to look at",
            done - clean
        ));
    }
    let named = |row: &Surveyed| row.file.display().to_string();
    let index = |own: &Answer| Some(own.instability.as_ref()?.as_ref().ok()?.cell);
    if let Some((value, row)) = least(rows, index) {
        out.push(format!(
            "least instability index {value:.4}: {}",
            named(row)
        ));
    }
    for (what, dimension) in [("one direction", 0), ("all directions", 2)] {
        let way = |own: &Answer| {
            let own = own.passage.as_ref()?.as_ref().ok()?;
            Some(own.directions[dimension])
        };
        if let Some((value, row)) = least(rows, way) {
            let passage =
                (row.answer.as_ref().ok()).and_then(|own| own.passage.as_ref()?.as_ref().ok());
            let ion = passage.map_or_else(String::new, |own| format!(" for {}", own.ion));
            out.push(format!(
                "lowest way in {what} {value:.3}{ion}: {}",
                named(row)
            ));
        }
    }
    if !unused.is_empty() {
        let names = unused.join(", ");
        out.push(format!(
            "no structure has {names}, which a charge was given for"
        ));
    }
    out
}

/// Columns that nothing stands in are left out, except the first.
pub fn columns(rows: &[[String; HEADS.len()]]) -> Vec<usize> {
    let filled = |&i: &usize| i == 0 || rows.iter().any(|row| !row[i].is_empty());
    (0..HEADS.len()).filter(filled).collect()
}

/// Of a survey that ended, `None` for any other job.
pub fn text(status: &JobStatus) -> Option<String> {
    let Some(End::Survey { unused, .. }) = &status.end else {
        return None;
    };
    let rows: Vec<_> = status.surveyed.iter().map(|row| cells(row)).collect();
    let mut text = String::new();
    for line in legend(&status.surveyed) {
        let _ = writeln!(text, "# {line}");
    }
    let columns = columns(&rows);
    let widest = |i: usize| {
        let cells = rows.iter().map(|row| row[i].chars().count());
        cells.max().unwrap_or(0).max(HEADS[i].chars().count())
    };
    let widths: Vec<usize> = columns.iter().map(|&i| widest(i)).collect();
    let mut line = |cells: [&str; HEADS.len()]| {
        let parts = columns.iter().zip(&widths).map(|(&i, &width)| match i {
            0 | 1 => format!("{:<width$}", cells[i]),
            _ => format!("{:>width$}", cells[i]),
        });
        let _ = writeln!(text, "{}", parts.collect::<Vec<_>>().join("  ").trim_end());
    };
    line(HEADS);
    for row in &rows {
        line(std::array::from_fn(|i| row[i].as_str()));
    }
    for row in &status.surveyed {
        for trouble in troubles(row) {
            let _ = writeln!(text, "# {}: {trouble}", row.file.display());
        }
    }
    for line in summary(&status.surveyed, status.survey_count, unused) {
        let _ = writeln!(text, "# {line}");
    }
    Some(text)
}

/// All columns and the remarks, for a spreadsheet.
pub fn table(status: &JobStatus) -> String {
    let quoted = |cell: &str| match cell.contains([',', '"', '\n']) {
        true => format!("\"{}\"", cell.replace('"', "\"\"")),
        false => cell.to_owned(),
    };
    let mut text = format!("{},remarks\n", HEADS.join(","));
    for row in &status.surveyed {
        let mut parts: Vec<String> = cells(row).iter().map(|cell| quoted(cell)).collect();
        parts.push(quoted(&troubles(row).join("; ")));
        let _ = writeln!(text, "{}", parts.join(","));
    }
    text
}

fn of_row(row: &Surveyed) -> Value {
    let mut value = json!({ "file": row.file, "problems": troubles(row) });
    let Ok(own) = &row.answer else {
        return value;
    };
    value["charges"] = json!(own.charges);
    value["mobile_ion"] = json!(own.mobile.as_ref().map(ToString::to_string));
    if let Some(Ok(index)) = &own.instability {
        value["global_instability_index"] = json!(index.cell);
        value["mean_mismatch"] = json!(index.mean);
    }
    if let Some(Ok(own)) = &own.passage {
        value["map"] = json!({
            "ion": own.ion.to_string(),
            "unit": own.unit,
            "lowest": own.lowest,
            "open_share": own.share,
            "open_volume": own.volume,
            "above_lowest_along_a_b_c": own.along,
            "above_lowest_in_1_2_3_directions": own.directions,
        });
    }
    value
}

/// Adds what a survey found so far to the `value` of its job, from the structure `first` or the
/// last ones.
pub(crate) fn progress(status: &JobStatus, first: Option<usize>, value: &mut Value) {
    let done = status.surveyed.len();
    let first = first.unwrap_or((done + 1).saturating_sub(PAGE)).max(1);
    value["files_done"] = json!(done);
    value["file_count"] = json!(status.survey_count);
    value["first_file"] = json!(first);
    let page = status.surveyed.iter().skip(first - 1).take(PAGE);
    value["structures"] = page.map(|row| of_row(row)).collect();
    if let Some(End::Survey { unused, .. }) = &status.end {
        value["summary"] = json!(summary(&status.surveyed, status.survey_count, unused));
    }
}
