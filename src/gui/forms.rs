//! Corrections, shapes and background parts as fields, whatever they hold.

use serde_json::{Value, json};

use crate::gui::corrections;

#[derive(Clone, Debug, PartialEq)]
pub struct Leaf {
    /// As in [`Value::pointer`].
    pub pointer: String,
    pub label: String,
    pub value: Value,
}

fn plain(value: &Value) -> bool {
    match value {
        Value::Array(items) => items.iter().all(|item| match item {
            Value::Array(inner) => inner
                .iter()
                .all(|value| !value.is_array() && !value.is_object()),
            Value::Object(_) => false,
            _ => true,
        }),
        Value::Object(_) => false,
        _ => true,
    }
}

/// What can be typed in one field each: single values, lists and lists of lists.
pub fn leaves(value: &Value) -> Vec<Leaf> {
    fn collect(value: &Value, pointer: String, label: String, all: &mut Vec<Leaf>) {
        let mut inner = |name: &str, value: &Value| {
            let key = name.replace('~', "~0").replace('/', "~1");
            let shown = name.replace('_', " ");
            let label = match label.is_empty() {
                true => shown,
                false => format!("{label} {shown}"),
            };
            collect(value, format!("{pointer}/{key}"), label, all);
        };
        // Each entry of such a list can go by itself, one that is a mere name too.
        let has_entries = |items: &[Value]| !items.is_empty() && corrections::is_list(&pointer);
        match value {
            Value::Object(fields) => fields.iter().for_each(|(name, value)| inner(name, value)),
            Value::Array(items) if !plain(value) || has_entries(items) => {
                let items = items.iter().enumerate();
                items.for_each(|(index, value)| {
                    let label = format!("{label} {}", index + 1);
                    collect(value, format!("{pointer}/{index}"), label, all);
                });
            }
            _ => all.push(Leaf {
                pointer,
                label,
                value: value.clone(),
            }),
        }
    }
    // A correction that is a mere name.
    if value.is_string() {
        return Vec::new();
    }
    let mut all = Vec::new();
    collect(value, String::new(), String::new(), &mut all);
    all
}

pub fn show(value: &Value) -> String {
    let join = |items: &[Value], by: &str| {
        let items: Vec<String> = items.iter().map(show).collect();
        items.join(by)
    };
    match value {
        Value::Null => String::new(),
        Value::String(text) => text.clone(),
        Value::Array(items) if items.iter().any(Value::is_array) => join(items, "; "),
        Value::Array(items) => join(items, " "),
        other => other.to_string(),
    }
}

/// The peak of the background that a field belongs to, from 1 as its parameters count, and what of
/// the peak it is.
pub fn of_peak(pointer: &str) -> Option<(usize, &str)> {
    let (index, what) = pointer.strip_prefix("/peaks/")?.split_once('/')?;
    Some((index.parse::<usize>().ok()? + 1, what))
}

/// The atoms of a molecule: an operation behind an atom has spaces and commas of its own.
pub fn atoms(text: &str) -> Vec<String> {
    match text.trim() {
        "all" => Vec::new(),
        text => text.split('|').map(|atom| atom.trim().into()).collect(),
    }
}

fn of_molecule(pointer: &str) -> bool {
    pointer.contains("/molecules/") && pointer.ends_with("/atoms")
}

/// [`show`] for the field at a place.
pub fn show_at(pointer: &str, value: &Value) -> String {
    match value {
        Value::Array(atoms) if of_molecule(pointer) => match atoms.is_empty() {
            true => "all".into(),
            false => atoms.iter().map(show).collect::<Vec<_>>().join(" | "),
        },
        value => show(value),
    }
}

/// [`read`] for the field at a place.
pub fn read_at(pointer: &str, text: &str, now: &Value) -> Result<Value, String> {
    if of_molecule(pointer) {
        return Ok(json!(atoms(text)));
    }
    if pointer.ends_with("/listed/signs") {
        return match text.trim().is_empty() {
            true => Ok(Value::Null),
            false => read(text, &json!([0])),
        };
    }
    if pointer.ends_with("/flipping/twin_fields") {
        return read(text, &json!([[0.0, 0.0, 0.0]]));
    }
    if !matches!(of_peak(pointer), Some((_, "fwhm" | "eta"))) {
        return read(text, now);
    }
    let Value::Array(mut sides) = read(text, &json!([0.0]))? else {
        return Err("write one number, or two of the left and the right side".into());
    };
    match sides.len() {
        1 => Ok(sides.remove(0)),
        2 => Ok(Value::Array(sides)),
        _ => Err("write one number, or two of the left and the right side".into()),
    }
}

/// The value that `text` stands for in the place of `now`.
pub fn read(text: &str, now: &Value) -> Result<Value, String> {
    let text = text.trim();
    if text.starts_with(['[', '{']) {
        return serde_json::from_str(text).map_err(|error| error.to_string());
    }
    let list = |text: &str, like: &Value| -> Result<Value, String> {
        words(text).map(|word| read(word, like)).collect()
    };
    match now {
        Value::Array(rows) if rows.iter().any(Value::is_array) => {
            let like = rows[0].get(0).cloned().unwrap_or(json!(0.0));
            // A field has one line, so that columns that are pasted come without their ends.
            if let Some(columns) = columns(rows)
                && !text.contains(';')
                && words(text).count() > columns
            {
                let all: Vec<_> = words(text).collect();
                if !all.len().is_multiple_of(columns) {
                    let count = all.len();
                    return Err(format!("{count} numbers do not make lines of {columns}"));
                }
                let rows = all.chunks(columns);
                return rows.map(|row| list(&row.join(" "), &like)).collect();
            }
            let rows = text.split(';').filter(|row| !row.trim().is_empty());
            rows.map(|row| list(row, &like)).collect()
        }
        Value::Array(items) => list(text, items.first().unwrap_or(&json!(0.0))),
        Value::Null if text.is_empty() => Ok(Value::Null),
        // A number that need not be there.
        Value::Null => Ok(number(text).unwrap_or_else(|_| json!(text))),
        Value::Number(number) if number.is_f64() => match text.is_empty() {
            true => Ok(Value::Null),
            false => crate::gui::cells::parse_value(text).map(|value| json!(value)),
        },
        Value::Number(_) => number(text),
        Value::Bool(_) => match text {
            "true" | "yes" => Ok(json!(true)),
            "false" | "no" => Ok(json!(false)),
            _ => Err(format!("“{text}” is neither yes nor no")),
        },
        _ => Ok(json!(text.replace(' ', "_"))),
    }
}

fn words(text: &str) -> impl Iterator<Item = &str> {
    let words = text.split(|c: char| c == ',' || c.is_whitespace());
    words.filter(|word| !word.is_empty())
}

/// Of a table whose lines are of one length.
fn columns(rows: &[Value]) -> Option<usize> {
    let length = |row: &Value| Some(row.as_array()?.len());
    let first = length(rows.first()?).filter(|length| *length > 1)?;
    rows.iter()
        .all(|row| length(row) == Some(first))
        .then_some(first)
}

fn number(text: &str) -> Result<Value, String> {
    match text.parse::<i64>() {
        Ok(whole) => Ok(json!(whole)),
        Err(_) => crate::gui::cells::parse_value(text).map(|value| json!(value)),
    }
}

/// `whole` with another value at one place.
pub fn with(whole: &Value, pointer: &str, value: Value) -> Value {
    let mut whole = whole.clone();
    if let Some(place) = whole.pointer_mut(pointer) {
        *place = value;
    }
    whole
}

/// With an empty place for the signs that a listed size need not have.
pub fn with_signs(spec: &Value) -> Value {
    let mut spec = spec.clone();
    let extra = spec
        .pointer_mut("/size/extra")
        .and_then(Value::as_array_mut);
    for part in extra.into_iter().flatten() {
        if let Some(Value::Object(rule)) = part.get_mut("listed") {
            rule.entry("signs").or_insert(Value::Null);
        }
    }
    spec
}

/// The kind of a correction or a background part: its only key, or all of it.
pub fn kind(spec: &Value) -> &str {
    if let Value::String(name) = spec {
        return name;
    }
    let mut keys = spec
        .as_object()
        .into_iter()
        .flat_map(|fields| fields.keys());
    keys.next().map_or("unknown", String::as_str)
}

/// Parts that need not be there and are one of several kinds.
pub const PARTS: [&str; 6] = [
    "/time_of_flight/absorption",
    "/time_of_flight/absorption/annulus/wall",
    "/time_of_flight/spectrum",
    "/energy_dispersive/absorption",
    "/energy_dispersive/spectrum",
    "/energy_dispersive/curve",
];

/// The kind of such a part, which is its shape where it has one.
pub fn part_kind(part: &Value) -> &str {
    match part {
        Value::Null => "none",
        Value::Array(_) => "table",
        part if part.get("terms").is_some() => "polynomial",
        part if part.get("thickness").is_some() => "of the holder",
        part => part["shape"].as_str().unwrap_or_else(|| kind(part)),
    }
}

/// `next` in the place of `now`, with the numbers of `now` if only the shape is another.
pub fn part_after(now: &Value, next: &Value) -> Value {
    match (now.get("shape"), next.get("shape")) {
        (Some(_), Some(shape)) => with(now, "/shape", shape.clone()),
        _ => next.clone(),
    }
}

/// The words that a field takes, where they are few.
pub fn choices(label: &str) -> &'static [&'static str] {
    match label {
        "axis" => &["scattering_vector", "spindle", "beam"],
        "density" => &["march", "exponential"],
        "factor" => &["corrected", "in_plane"],
        "kind" => &["crystal", "powder"],
        "model" => &["sabine", "empirical", "anisotropic"],
        "part" => &["primary", "type_1", "type_2", "both"],
        "solution" => &["1974", "2026"],
        "distribution" => &["gaussian", "lorentzian", "fresnel"],
        "stacking" => &["a", "b", "c"],
        "pulse" => &["back_to_back", "ikeda_carpenter", "crossover", "symmetric"],
        "interpolation" => &["linear", "spline"],
        "law" => &[
            "uniform",
            "l4",
            "h2l2_k2l2",
            "h2k2_k2l2",
            "h2k2_plus_k2l2_over_n2",
            "h2k2",
        ],
        _ => &[],
    }
}

#[cfg(test)]
mod tests {
    use crate::engine::{BackgroundSpec, PeakShape, TermSpec};
    use crate::mcp::view::{self, Axis};
    use serde::de::DeserializeOwned;

    use super::*;

    fn round<T: DeserializeOwned>(example: &Value) {
        for leaf in leaves(example) {
            let typed = read_at(
                &leaf.pointer,
                &show_at(&leaf.pointer, &leaf.value),
                &leaf.value,
            )
            .unwrap();
            let again = with(example, &leaf.pointer, typed);
            assert_eq!(&again, example, "{}", leaf.label);
        }
        serde_json::from_value::<T>(example.clone()).unwrap_or_else(|e| panic!("{example}: {e}"));
    }

    #[test]
    fn every_example_survives_its_fields() {
        view::corrections().iter().for_each(round::<TermSpec>);
        view::background_parts()
            .iter()
            .for_each(round::<BackgroundSpec>);
        view::shapes().iter().for_each(round::<PeakShape>);
        view::diverging_shapes().iter().for_each(round::<PeakShape>);
        for axis in [Axis::Time, Axis::Energy] {
            view::shapes_by(axis).iter().for_each(round::<PeakShape>);
        }
    }

    #[test]
    fn the_atoms_of_a_molecule_are_all_or_named_with_their_operations() {
        let place = "/pair_distribution/molecules/0/atoms";
        let all = json!([]);
        assert_eq!(show_at(place, &all), "all");
        assert_eq!(read_at(place, "all", &all), Ok(all.clone()));
        let some = json!(["C1", "O1 -x, -y, z"]);
        assert_eq!(read_at(place, "C1 | O1 -x, -y, z", &all), Ok(some));
    }

    #[test]
    fn the_first_field_of_a_twin_is_read_into_an_empty_list() {
        let read = |text| read_at("/intensities/flipping/twin_fields", text, &json!([]));
        assert_eq!(read(""), Ok(json!([])));
        assert_eq!(read("0 0 1"), Ok(json!([[0.0, 0.0, 1.0]])));
        let two = json!([[0.0, 0.0, 1.0], [0.0, 1.0, 0.0]]);
        assert_eq!(read("0 0 1; 0 1 0"), Ok(two));
    }

    #[test]
    fn a_broad_peak_takes_one_number_or_one_for_each_side() {
        let read = |text| read_at("/peaks/0/fwhm", text, &json!(8.0));
        assert_eq!(read("9"), Ok(json!(9.0)));
        assert_eq!(read("8 12"), Ok(json!([8.0, 12.0])));
        assert!(read("8 12 13").is_err() && read("").is_err());
        assert!(read_at("/peaks/0/area", "8 12", &json!(8.0)).is_err());
    }

    #[test]
    fn the_choices_are_those_of_the_engine() {
        let examples = view::corrections()
            .into_iter()
            .chain(view::background_parts())
            .chain([json!({ "intensities": { "kind": "crystal", "observations": [] } })]);
        let accepted = |changed: Value| {
            serde_json::from_value::<TermSpec>(changed.clone()).is_ok()
                || serde_json::from_value::<BackgroundSpec>(changed).is_ok()
        };
        for example in examples {
            for leaf in leaves(&example) {
                let name = leaf.pointer.rsplit('/').next().unwrap();
                // An entry that is a mere name is chosen when it is added.
                let is_entry = corrections::entry(&leaf.pointer).is_some_and(|e| e.1.is_empty());
                if leaf.value.is_string() && name != "shape" && !is_entry {
                    let other = with(&example, &leaf.pointer, json!("no such"));
                    let term = serde_json::from_value::<TermSpec>(other.clone()).err();
                    let part = serde_json::from_value::<BackgroundSpec>(other).err();
                    let errors = [term.unwrap().to_string(), part.unwrap().to_string()];
                    let error = errors.iter().find(|e| e.contains("`no such`")).unwrap();
                    let (_, names) = error.split_once("expected").unwrap();
                    let names = names.split('`').skip(1).step_by(2);
                    // A law with a direction is more than its name.
                    let names: Vec<_> = names
                        .filter(|choice| {
                            name != "law" || accepted(with(&example, &leaf.pointer, json!(choice)))
                        })
                        .collect();
                    assert_eq!(choices(name), names, "{name}");
                }
                for choice in choices(name) {
                    let changed = with(&example, &leaf.pointer, json!(choice));
                    assert!(accepted(changed), "{name} {choice}");
                }
            }
        }
    }

    #[test]
    fn another_shape_keeps_the_numbers() {
        let now = json!({ "shape": "plate", "size_mm": 0.7 });
        let next = json!({ "shape": "cylinder", "size_mm": 0.5 });
        assert_eq!(part_kind(&now), "plate");
        let wanted = json!({ "shape": "cylinder", "size_mm": 0.7 });
        assert_eq!(part_after(&now, &next), wanted);
        assert_eq!(part_after(&json!(null), &next), next);
        assert_eq!(part_after(&now, &json!(null)), json!(null));
    }

    #[test]
    fn columns_that_are_pasted_are_a_table() {
        let now = json!([[1.0, 2.0], [3.0, 4.0]]);
        let three = json!([[10.0, 0.5], [20.0, 1.5], [30.0, 0.25]]);
        for text in ["10\t0.5 20\t1.5 30\t0.25", "10, 0.5; 20, 1.5; 30, 0.25"] {
            assert_eq!(read(text, &now).unwrap(), three, "{text}");
        }
        assert_eq!(read("10 0.5", &now).unwrap(), json!([[10.0, 0.5]]));
        assert!(read("10 0.5 20", &now).unwrap_err().contains("lines of 2"));
        // Lines of several lengths need their ends.
        let uneven = json!([[1.0], [2.0, 3.0]]);
        assert_eq!(
            read("1 2 3 4", &uneven).unwrap(),
            json!([[1.0, 2.0, 3.0, 4.0]])
        );
    }

    #[test]
    fn lists_are_typed_with_spaces_and_semicolons() {
        assert_eq!(read("0, 0 1", &json!([1, 0, 0])), Ok(json!([0, 0, 1])));
        assert_eq!(
            read("1 2; 3 4.5;", &json!([[1.0, 2.0]])),
            Ok(json!([[1.0, 2.0], [3.0, 4.5]]))
        );
        assert_eq!(read("", &json!(null)), Ok(json!(null)));
        assert!(read("a b", &json!([1, 2])).is_err());
    }
}
