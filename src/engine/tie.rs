//! Parameters calculated from others.

use std::collections::BTreeMap;
use std::fmt;

use serde::{Deserialize, Serialize};

use crate::engine::EngineError;
use crate::engine::model::{Params, State};

/// A formula of other parameters with + - * / and parentheses, their names in braces:
/// `1 - {A/Fe/occ}`. Text without braces is the name of one parameter. After braces can follow
/// limits that a refinement keeps the tied parameter within: `from 0 to 1`, `from 0` or `to 1`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(into = "String", try_from = "String")]
pub struct Formula {
    /// Without the limits.
    text: String,
    root: Node,
    limits: [Option<f64>; 2],
}

#[derive(Clone, Debug, PartialEq)]
enum Node {
    Number(f64),
    Name(String),
    Negative(Box<Node>),
    Pair(Box<Node>, char, Box<Node>),
}

impl fmt::Display for Formula {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(&self.text)?;
        for (word, limit) in ["from", "to"].iter().zip(self.limits) {
            if let Some(limit) = limit {
                write!(f, " {word} {limit}")?;
            }
        }
        Ok(())
    }
}

impl From<Formula> for String {
    fn from(formula: Formula) -> Self {
        formula.to_string()
    }
}

impl TryFrom<String> for Formula {
    type Error = EngineError;

    fn try_from(text: String) -> Result<Self, EngineError> {
        Self::parse(&text)
    }
}

impl Formula {
    pub fn parse(text: &str) -> Result<Self, EngineError> {
        if !text.contains(['{', '}']) {
            return Ok(Self {
                text: text.trim().to_owned(),
                root: Node::Name(text.trim().to_owned()),
                limits: [None; 2],
            });
        }
        let mut parser = Parser { text, rest: text };
        let root = parser.sum()?;
        let own = &text[..text.len() - parser.rest.len()];
        let mut limits = [None; 2];
        for (word, limit) in ["from ", "to "].into_iter().zip(&mut limits) {
            if let Some(rest) = parser.rest.trim_start().strip_prefix(word) {
                let rest = rest.trim_start();
                let (number, after) = rest.split_at(rest.find(' ').unwrap_or(rest.len()));
                *limit = Some(number.parse().map_err(|_| parser.error())?);
                parser.rest = after;
            }
        }
        if !parser.rest.trim_start().is_empty() {
            return Err(parser.error());
        }
        Self {
            text: own.trim().to_owned(),
            root,
            limits: [None; 2],
        }
        .within(limits)
    }

    /// The same between other limits.
    pub fn within(mut self, limits: [Option<f64>; 2]) -> Result<Self, EngineError> {
        let [low, high] = [
            limits[0].unwrap_or(f64::NEG_INFINITY),
            limits[1].unwrap_or(f64::INFINITY),
        ];
        if !(low < high && limits.iter().flatten().all(|limit| limit.is_finite())) {
            return Err(EngineError::Unsupported(format!(
                "{}: the lower limit has to be below the upper one",
                self.text
            )));
        }
        // A name alone could go on with the words of the limits.
        if let (Node::Name(name), [_, Some(_)] | [Some(_), _]) = (&self.root, limits) {
            self.text = format!("{{{name}}}");
        }
        self.limits = limits;
        Ok(self)
    }

    #[must_use]
    pub fn limits(&self) -> [Option<f64>; 2] {
        self.limits
    }

    /// `factor × self + offset`, between the same limits.
    pub fn linear(self, factor: f64, offset: f64) -> Result<Self, EngineError> {
        if factor == 1.0 && offset == 0.0 {
            return Ok(self);
        }
        let mut text = self.text;
        if let Node::Name(name) = self.root {
            text = format!("{{{name}}}");
        }
        if factor != 1.0 {
            text = format!("{factor} * ({text})");
        }
        if offset != 0.0 {
            text = format!("{text} + {offset}");
        }
        Self::parse(&text)?.within(self.limits)
    }

    #[must_use]
    pub fn names(&self) -> Vec<&str> {
        fn collect<'a>(node: &'a Node, names: &mut Vec<&'a str>) {
            match node {
                Node::Number(_) => {}
                Node::Name(name) => names.push(name),
                Node::Negative(node) => collect(node, names),
                Node::Pair(a, _, b) => {
                    collect(a, names);
                    collect(b, names);
                }
            }
        }
        let mut names = Vec::new();
        collect(&self.root, &mut names);
        names
    }
}

struct Parser<'a> {
    text: &'a str,
    rest: &'a str,
}

impl Parser<'_> {
    fn error(&self) -> EngineError {
        let at = self.text.len() - self.rest.trim_start().len();
        EngineError::Unsupported(format!(
            "cannot read {:?} from {:?} on: use numbers, {{names}}, + - * / and parentheses, then \
             limits as in from 0 to 1",
            self.text,
            &self.text[at..]
        ))
    }

    fn take(&mut self, wanted: &[char]) -> Option<char> {
        let rest = self.rest.trim_start();
        let first = rest.chars().next().filter(|c| wanted.contains(c))?;
        self.rest = &rest[first.len_utf8()..];
        Some(first)
    }

    fn sum(&mut self) -> Result<Node, EngineError> {
        self.chain(&['+', '-'], Self::product)
    }

    fn product(&mut self) -> Result<Node, EngineError> {
        self.chain(&['*', '/'], Self::factor)
    }

    fn chain(
        &mut self,
        operators: &[char],
        operand: fn(&mut Self) -> Result<Node, EngineError>,
    ) -> Result<Node, EngineError> {
        let mut left = operand(self)?;
        while let Some(operator) = self.take(operators) {
            left = Node::Pair(Box::new(left), operator, Box::new(operand(self)?));
        }
        Ok(left)
    }

    fn factor(&mut self) -> Result<Node, EngineError> {
        match self.take(&['-', '(', '{']) {
            Some('-') => Ok(Node::Negative(Box::new(self.factor()?))),
            Some('(') => {
                let inner = self.sum()?;
                self.take(&[')']).ok_or_else(|| self.error())?;
                Ok(inner)
            }
            Some(_) => {
                let (name, rest) = self.rest.split_once('}').ok_or_else(|| self.error())?;
                self.rest = rest;
                Ok(Node::Name(name.trim().to_owned()))
            }
            None => self.number(),
        }
    }

    fn number(&mut self) -> Result<Node, EngineError> {
        let rest = self.rest.trim_start();
        let mut end = 0;
        for (i, c) in rest.char_indices() {
            let exponent_sign = "+-".contains(c) && rest[..i].ends_with(['e', 'E']);
            if !(c.is_ascii_digit() || ".eE".contains(c) || exponent_sign) {
                break;
            }
            end = i + 1;
        }
        let number = rest[..end].parse().map_err(|_| self.error())?;
        self.rest = &rest[end..];
        Ok(Node::Number(number))
    }
}

/// A value and its derivatives by the free parameters.
#[derive(Clone, Debug)]
struct Dual {
    value: f64,
    slopes: Vec<f64>,
}

impl Dual {
    /// `value` with slopes `a × self + b × other`.
    fn join(self, a: f64, other: &Self, b: f64, value: f64) -> Self {
        let slopes = self.slopes.iter().zip(&other.slopes);
        Self {
            value,
            slopes: slopes.map(|(s, o)| a * s + b * o).collect(),
        }
    }
}

impl Node {
    fn evaluate(&self, count: usize, at: &dyn Fn(&str) -> Dual) -> Dual {
        match self {
            Self::Number(value) => Dual {
                value: *value,
                slopes: vec![0.0; count],
            },
            Self::Name(name) => at(name),
            Self::Negative(node) => {
                let Dual { value, slopes } = node.evaluate(count, at);
                Dual {
                    value: -value,
                    slopes: slopes.iter().map(|s| -s).collect(),
                }
            }
            Self::Pair(left, operator, right) => {
                let (l, r) = (left.evaluate(count, at), right.evaluate(count, at));
                let (x, y) = (l.value, r.value);
                match operator {
                    '+' => l.join(1.0, &r, 1.0, x + y),
                    '-' => l.join(1.0, &r, -1.0, x - y),
                    '*' => l.join(y, &r, x, x * y),
                    _ => l.join(1.0 / y, &r, -x / (y * y), x / y),
                }
            }
        }
    }
}

/// Tied parameters, each after the ones it is calculated from.
fn order(params: &Params) -> Result<Vec<(&str, &Formula)>, EngineError> {
    fn visit<'a>(
        name: &'a str,
        params: &'a Params,
        path: &mut Vec<&'a str>,
        done: &mut Vec<(&'a str, &'a Formula)>,
    ) -> Result<(), EngineError> {
        let param = params
            .get(name)
            .ok_or_else(|| EngineError::UnknownParameter(name.to_owned()))?;
        let State::Tied(formula) = &param.state else {
            return Ok(());
        };
        if done.iter().any(|(other, _)| *other == name) {
            return Ok(());
        }
        path.push(name);
        if let Some(first) = path.iter().position(|other| *other == name)
            && first + 1 < path.len()
        {
            return Err(EngineError::Unsupported(format!(
                "ties form a cycle: {}",
                path[first..].join(" → ")
            )));
        }
        for source in formula.names() {
            visit(source, params, path, done)?;
        }
        path.pop();
        done.push((name, formula));
        Ok(())
    }
    let mut done = Vec::new();
    for name in params.keys() {
        visit(name, params, &mut Vec::new(), &mut done)?;
    }
    Ok(done)
}

/// Whether every tie names known parameters and none depends on itself.
pub fn check_ties(params: &Params) -> Result<(), EngineError> {
    order(params).map(drop)
}

/// Parameters with the values of the tied ones filled in.
pub struct Resolved {
    pub params: Params,
    pub free: Vec<String>,
    /// Derivatives by `free`, of the tied parameters that depend on a free one.
    pub slopes: BTreeMap<String, Vec<f64>>,
}

impl Resolved {
    /// The free parameters that `name` moves with: itself, or what it is tied to.
    pub fn follows(&self, name: &str) -> Vec<&String> {
        let slopes = self.slopes.get(name);
        let along = |(i, free): &(usize, &String)| match slopes {
            Some(slopes) => slopes[*i] != 0.0,
            None => free.as_str() == name,
        };
        let free = self.free.iter().enumerate().filter(along);
        free.map(|(_, free)| free).collect()
    }

    pub fn new(params: &Params) -> Result<Self, EngineError> {
        let is_free = |name: &&String| matches!(params[*name].state, State::Free { .. });
        let free: Vec<String> = params.keys().filter(is_free).cloned().collect();
        let mut resolved = Self {
            params: params.clone(),
            free,
            slopes: BTreeMap::new(),
        };
        for (name, formula) in order(params)? {
            let dual = formula.root.evaluate(resolved.free.len(), &|name| Dual {
                value: resolved.params[name].value,
                slopes: resolved.slopes(name),
            });
            if !dual.value.is_finite() || dual.slopes.iter().any(|s| !s.is_finite()) {
                return Err(EngineError::Unsupported(format!(
                    "{name} = {formula} has no finite value here"
                )));
            }
            resolved.params.get_mut(name).expect("same keys").value = dual.value;
            if dual.slopes.iter().any(|s| *s != 0.0) {
                resolved.slopes.insert(name.to_owned(), dual.slopes);
            }
        }
        Ok(resolved)
    }

    /// Derivatives of any parameter by the free ones.
    pub fn slopes(&self, name: &str) -> Vec<f64> {
        self.slopes.get(name).cloned().unwrap_or_else(|| {
            let own = |other: &String| f64::from(u8::from(other == name));
            self.free.iter().map(own).collect()
        })
    }

    /// The derivatives `by` any parameters as derivatives by the free ones.
    pub fn gradient(&self, by: &BTreeMap<String, f64>) -> Result<Vec<f64>, EngineError> {
        let mut sum = vec![0.0; self.free.len()];
        for (name, slope) in by {
            if !self.params.contains_key(name) {
                return Err(EngineError::UnknownParameter(name.clone()));
            }
            for (sum, by_free) in sum.iter_mut().zip(self.slopes(name)) {
                *sum += slope * by_free;
            }
        }
        Ok(sum)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::Param;

    const FREE: State = State::Free {
        min: None,
        max: None,
    };

    fn tied(text: &str) -> State {
        State::Tied(Formula::parse(text).unwrap())
    }

    fn params(list: &[(&str, f64, State)]) -> Params {
        list.iter()
            .map(|(name, value, state)| {
                let (value, state) = (*value, state.clone());
                ((*name).to_owned(), Param { value, state })
            })
            .collect()
    }

    #[test]
    fn formulas_follow_the_usual_rules() {
        let given = params(&[("p/a-1", 2.0, State::Fixed), ("p/b", 5.0, State::Fixed)]);
        for (text, expected) in [
            ("p/a-1", 2.0),
            ("{p/a-1}-1", 1.0),
            ("1 + 2 * {p/b} - 4 / {p/a-1} / 2", 10.0),
            ("-({p/b} - 1.5e-1) * --{p/a-1}", -9.7),
            ("2E+1*{p/b}", 100.0),
        ] {
            let mut all = given.clone();
            all.extend(params(&[("t", 0.0, tied(text))]));
            let value = Resolved::new(&all).unwrap().params["t"].value;
            assert!((value - expected).abs() < 1e-12, "{text} = {value}");
        }
        for text in [
            "{p/b",
            "p/b}",
            "{p/b} 2",
            "2 * ({p/b}",
            "{p/b} +",
            "x*{p/b}",
            "{p/b} from",
            "{p/b} from 1 to 0",
            "{p/b} to 1 from 0",
            "{p/b} from inf",
            "{p/b} from 0 to 1 2",
        ] {
            assert!(Formula::parse(text).is_err(), "{text}");
        }
        let linear = Formula::parse("p/b").unwrap().linear(2.0, -1.0).unwrap();
        assert_eq!(linear.to_string(), "2 * ({p/b}) + -1");
        for (text, limits) in [
            ("1 - {p/b} from -0.5 to 1", [Some(-0.5), Some(1.0)]),
            ("{p/b} from 0", [Some(0.0), None]),
            ("{p/b} to 1", [None, Some(1.0)]),
            ("p/b from 0 to 1", [None; 2]),
        ] {
            let formula = Formula::parse(text).unwrap();
            assert_eq!(
                (formula.to_string(), formula.limits()),
                (text.into(), limits)
            );
        }
        let limited = Formula::parse("p/b").unwrap().within([Some(0.0), None]);
        assert_eq!(limited.unwrap().to_string(), "{p/b} from 0");
        assert!(
            Formula::parse("p/b")
                .unwrap()
                .linear(f64::NAN, 0.0)
                .is_err()
        );
    }

    #[test]
    fn slopes_through_a_chain_match_finite_differences() {
        // `a` sorts first and depends on the end of the chain.
        let mut given = params(&[
            ("a", 0.0, tied("{m} * {m} / (1 - {y})")),
            ("m", 0.0, tied("3 * {x} - {y} / {x}")),
            ("x", 0.7, FREE),
            ("y", 0.3, FREE),
        ]);
        let slopes = Resolved::new(&given).unwrap().slopes("a");
        for (name, slope) in ["x", "y"].into_iter().zip(slopes) {
            let value = given[name].value;
            let mut at = |value: f64| {
                given.get_mut(name).unwrap().value = value;
                Resolved::new(&given).unwrap().params["a"].value
            };
            let numeric = (at(value + 1e-5) - at(value - 1e-5)) / 2e-5;
            at(value);
            assert!((slope - numeric).abs() < 1e-7, "{name}: {slope} {numeric}");
        }
    }

    #[test]
    fn cycles_and_unknown_names_are_rejected() {
        let message = |list: &[(&str, f64, State)]| {
            let error = check_ties(&params(list)).unwrap_err();
            error.to_string()
        };
        let cycle = [
            ("a", 0.0, tied("b")),
            ("b", 0.0, tied("2 * {c}")),
            ("c", 0.0, tied("{b} + {d}")),
            ("d", 0.0, FREE),
        ];
        assert_eq!(message(&cycle), "ties form a cycle: b → c → b");
        assert_eq!(
            message(&[("a", 0.0, tied("a"))]),
            "ties form a cycle: a → a"
        );
        assert_eq!(
            message(&[("a", 0.0, tied("1 - {q}"))]),
            "unknown parameter q"
        );
    }

    #[test]
    fn a_formula_without_a_finite_value_is_rejected() {
        let given = params(&[("a", 0.0, tied("1 / {b}")), ("b", 0.0, FREE)]);
        assert!(Resolved::new(&given).is_err());
    }
}
