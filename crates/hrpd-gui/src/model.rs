//! Parts of the model as JSON, and the commands that put changed ones in their place.

use hrpd_engine::{Member, PeakShape, Weighting};
use hrpd_mcp::view;
use hrpd_project::Command;
use serde_json::Value;

pub type Commands = Result<Vec<Command>, String>;

pub fn corrections(member: &Member) -> Vec<Value> {
    let terms = member.setup.terms.iter().filter_map(|term| term.spec());
    terms.map(|spec| view::brief(&spec)).collect()
}

pub fn set_corrections(member: &Member, asked: Vec<Value>) -> Commands {
    let loaded = member.setup.terms.iter().filter_map(|term| term.spec());
    Ok(vec![Command::SetTerms {
        pattern: member.name.clone(),
        terms: view::terms(asked, loaded.collect())?,
    }])
}

#[derive(Clone, Debug, PartialEq)]
pub struct Background {
    pub terms: usize,
    pub parts: Vec<Value>,
    pub filter: Option<usize>,
}

pub fn background(member: &Member) -> Background {
    let parts = member.setup.background_parts.iter();
    let parts = parts.filter_map(|part| part.spec());
    Background {
        terms: member.setup.background_terms,
        parts: parts.map(|spec| view::brief(&spec)).collect(),
        filter: member.setup.background_filter,
    }
}

pub fn set_background(member: &Member, asked: Background) -> Commands {
    let loaded = member.setup.background_parts.iter();
    let loaded = loaded.filter_map(|part| part.spec());
    Ok(vec![Command::SetBackground {
        pattern: member.name.clone(),
        terms: asked.terms,
        parts: view::parts(asked.parts, loaded.collect())?,
        filter: asked.filter,
    }])
}

/// `null` is the default of a pattern, or the shape of the pattern for a phase.
pub fn set_shape(member: &Member, phase: Option<&str>, shape: Value) -> Commands {
    let shape: Option<PeakShape> =
        serde_json::from_value(shape).map_err(|error| error.to_string())?;
    Ok(vec![Command::SetShape {
        pattern: member.name.clone(),
        phase: phase.map(str::to_owned),
        shape,
    }])
}

pub fn shape_name(shape: &Value) -> &str {
    shape["name"].as_str().unwrap_or_default()
}

pub fn weighting(weighting: Weighting) -> &'static str {
    match weighting {
        Weighting::Sqrt => "1/intensity",
        Weighting::Unit => "equal",
        Weighting::Likelihood => "likelihood of counts",
    }
}

pub fn added(list: &[Value], example: &Value) -> Vec<Value> {
    let mut list = list.to_vec();
    list.push(example.clone());
    list
}

pub fn without(list: &[Value], index: usize) -> Vec<Value> {
    let mut list = list.to_vec();
    list.remove(index);
    list
}

pub fn replaced(list: &[Value], index: usize, spec: Value) -> Vec<Value> {
    let mut list = list.to_vec();
    list[index] = spec;
    list
}

/// Name of an example among others of its kind.
pub fn example_name(example: &Value) -> String {
    let kind = crate::forms::kind(example).replace('_', " ");
    match &example["size"]["shape"] {
        Value::Null => kind,
        Value::String(shape) => format!("{kind}, {shape}"),
        _ => format!("{kind}, harmonics"),
    }
}

/// Whether a command holds more of the model than what is changed.
pub fn composed(command: &Command) -> bool {
    matches!(
        command,
        Command::SetTerms { .. } | Command::SetBackground { .. } | Command::SetShape { .. }
    )
}

/// Without a value for it a data file keeps its whole range.
pub fn range(text: &str) -> Result<[Option<f64>; 2], String> {
    let text = text.trim();
    let (min, max) = text.split_once(" to ").unwrap_or((text, ""));
    let end = |text: &str| match text.is_empty() {
        true => Ok(None),
        false => crate::cells::parse_value(text).map(Some),
    };
    Ok([end(min)?, end(max)?])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_range_may_miss_either_end() {
        assert_eq!(range(""), Ok([None, None]));
        assert_eq!(range("10 to 120"), Ok([Some(10.0), Some(120.0)]));
        assert_eq!(range("10"), Ok([Some(10.0), None]));
        assert!(range("ten").is_err());
    }

    #[test]
    fn a_list_is_changed_in_one_place() {
        let list = [Value::from(1), Value::from(2)];
        assert_eq!(without(&list, 0), [Value::from(2)]);
        assert_eq!(replaced(&list, 1, 3.into()), [1, 3].map(Value::from));
        assert_eq!(added(&list, &3.into()), [1, 2, 3].map(Value::from));
    }
}
