//! Values and codewords as the parameters of a project.

use std::collections::BTreeMap;
use std::fmt::Write;

use super::Log;
use crate::model::{Limit, Param};
use crate::text::At;

/// What refines a value: a numbered parameter of the control file, or one of its own.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Owner {
    Number(u32),
    Own(usize),
}

/// A refined value: it moves by `slope` when the parameter of the control file moves by one.
struct Link {
    line: usize,
    name: String,
    multiplier: f64,
    /// Change of our value with the program's.
    gain: f64,
    value: f64,
    /// Our value minus `gain` times the program's.
    shift: f64,
    /// Whether a tie to it can hold beyond the present values.
    linear: bool,
}

/// How a value of the control file becomes ours: `gain`·value + `shift`.
#[derive(Clone, Copy)]
pub struct Unit {
    pub gain: f64,
    pub shift: f64,
}

impl Unit {
    pub fn scale(gain: f64) -> Self {
        Self { gain, shift: 0.0 }
    }

    pub fn of(self, value: f64) -> f64 {
        self.gain * value + self.shift
    }
}

pub struct Links {
    /// Whether `Aut` lets a bare 1.00 stand for a parameter of its own.
    automatic: bool,
    /// Whether the file refines anything; `Aut` counts the parameters itself.
    active: bool,
    values: BTreeMap<String, f64>,
    owned: BTreeMap<Owner, Vec<Link>>,
    count: usize,
}

impl Links {
    pub fn new(automatic: bool, count: i32) -> Self {
        Self {
            automatic,
            active: automatic || count != 0,
            values: BTreeMap::new(),
            owned: BTreeMap::new(),
            count: 0,
        }
    }

    pub fn is_active(&self) -> bool {
        self.active
    }

    pub fn set(&mut self, name: impl Into<String>, value: f64) {
        self.values.insert(name.into(), value);
    }

    /// Free `name`, unless its codeword refines nothing.
    pub fn refine(&mut self, name: impl Into<String>, param: Param, unit: Unit, log: &mut Log) {
        self.link(vec![(name.into(), unit)], param, true, log);
    }

    /// The same for several values that one codeword moves at once.
    pub fn refine_together(&mut self, names: Vec<(String, Unit)>, param: Param, log: &mut Log) {
        self.link(names, param, true, log);
    }

    /// The same for a value that no straight line gives; no other can be tied to it.
    pub fn refine_alone(
        &mut self,
        name: impl Into<String>,
        param: Param,
        ours: f64,
        log: &mut Log,
    ) {
        let unit = Unit {
            gain: 0.0,
            shift: ours,
        };
        self.link(vec![(name.into(), unit)], param, false, log);
    }

    /// Free `name` in a way of the project's own.
    pub fn free(&mut self, name: String, value: f64) {
        if !self.active {
            return;
        }
        self.count += 1;
        let link = Link {
            line: 0,
            name,
            multiplier: 1.0,
            gain: 1.0,
            value,
            shift: 0.0,
            linear: true,
        };
        self.owned.insert(Owner::Own(self.count), vec![link]);
    }

    fn link(&mut self, names: Vec<(String, Unit)>, param: Param, linear: bool, log: &mut Log) {
        let coded = param.item;
        let Some((first, _)) = names.first() else {
            return;
        };
        if !coded.is_refined() || coded.multiplier() == 0.0 {
            return;
        }
        if !self.active {
            return;
        }
        let owner = match coded.parameter() {
            0 if self.automatic => {
                self.count += 1;
                Owner::Own(self.count)
            }
            0 => {
                let reason = format!("{first} has a multiplier but no parameter; it stays fixed");
                log.note(param.line, "codeword", reason);
                return;
            }
            number => Owner::Number(number),
        };
        let links = self.owned.entry(owner).or_default();
        for (name, unit) in names {
            if links.iter().any(|link| link.name == name) {
                continue;
            }
            links.push(Link {
                line: param.line,
                name,
                multiplier: coded.multiplier(),
                gain: unit.gain,
                value: unit.of(coded.value.get()),
                shift: unit.shift,
                linear,
            });
        }
    }

    /// The tables of `[parameters]`.
    pub fn toml(mut self, limits: &[At<Limit>], log: &mut Log) -> String {
        let mut states: BTreeMap<String, String> = BTreeMap::new();
        for limit in limits.iter().filter(|_| self.active) {
            let number = u32::try_from(limit.item.parameter).unwrap_or(0);
            if !self.owned.contains_key(&Owner::Number(number)) {
                log.note(
                    limit.line,
                    "limits",
                    format!("nothing here is refined as number {number}"),
                );
            }
        }
        for (owner, links) in std::mem::take(&mut self.owned) {
            let place = links.iter().position(|l| l.multiplier == 1.0).unwrap_or(0);
            let limit = (limits.iter())
                .find(|l| owner == Owner::Number(u32::try_from(l.item.parameter).unwrap_or(0)));
            let master = &links[place];
            for (i, link) in links.iter().enumerate() {
                if i == place || !link.linear || !master.linear {
                    if i != place {
                        let reason = format!(
                            "{} is refined without its tie to {}",
                            link.name, master.name
                        );
                        log.note(link.line, "codeword", reason);
                    }
                    let mut state = "refine = true".to_owned();
                    if let Some(limit) = limit.filter(|_| i == place) {
                        state.push_str(&bounds(link, &limit.item));
                    }
                    states.insert(link.name.clone(), state);
                    continue;
                }
                let factor = link.multiplier * link.gain / (master.multiplier * master.gain);
                // Values of the control file have the digits it prints them with.
                let offset = link.value - factor * master.value;
                let offset = if offset.abs() < 1.0e-9 { 0.0 } else { offset };
                let mut state = format!("tie = \"{{{}}}\", factor = {factor:?}", master.name);
                if offset != 0.0 {
                    write!(state, ", offset = {offset:?}").expect("a String takes all");
                }
                states.insert(link.name.clone(), state);
            }
            for link in links {
                self.values.entry(link.name).or_insert(link.value);
            }
        }
        let mut text = String::from("[parameters]\n");
        for (name, value) in &self.values {
            let state = states
                .remove(name)
                .map(|s| format!(", {s}"))
                .unwrap_or_default();
            writeln!(text, "\"{name}\" = {{ value = {value:?}{state} }}")
                .expect("a String takes all");
        }
        text
    }
}

/// Limits of the program hold for the first value that moves one to one with the parameter.
fn bounds(link: &Link, limit: &Limit) -> String {
    let ours = |v: f64| match link.linear {
        true => link.gain * v + link.shift,
        false => v,
    };
    let (a, b) = (ours(limit.low.get()), ours(limit.high.get()));
    if a == b {
        return String::new();
    }
    format!(", min = {:?}, max = {:?}", a.min(b), a.max(b))
}
