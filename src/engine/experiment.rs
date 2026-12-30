//! Patterns refined together, and what a parameter name of the whole means in each of them.

use std::collections::{BTreeMap, BTreeSet};

use crate::engine::energy::GAIN;
use crate::engine::known::Known;
use crate::engine::model::{Param, Params, Phase, Setup, State};
use crate::engine::pattern::{Column, Evaluation, Floor, Intensities, Memory, Model, execution};
use crate::engine::restraints::{Quantity, Restraint};
use crate::engine::rigid::Body;
use crate::engine::terms::Condition;
use crate::engine::tie::Resolved;
use crate::engine::tof::DIF_C;
use crate::engine::{EngineError, unsupported};

/// One pattern of an [`Experiment`].
#[derive(Clone, Debug)]
pub struct Member {
    pub name: String,
    /// Multiplies this pattern's part of χ². The esds stay those of the σ of the data.
    pub weight: f64,
    pub setup: Setup,
}

/// Patterns with one structural model. A single one keeps the names of its [`Setup`]. With
/// several, `pattern/zero` is `<pattern>/zero` and what a phase has in each pattern, its scale,
/// widths and texture, is `<pattern>/<phase>/scale`; cell, coordinates, occupancies and
/// displacements are shared as `<phase>/a`, except in a pattern that has `<pattern>/<phase>/a`.
#[derive(Clone, Debug)]
pub struct Experiment {
    pub patterns: Vec<Member>,
    /// Observations beside the patterns. A distance or angle in a phase whose every pattern has
    /// its own parameters is that of the first of them. A Le Bail fit has a use only for sums of
    /// parameters that it can refine.
    pub restraints: Vec<Restraint>,
    /// Their part of χ² is multiplied by the reduced χ² of all patterns, as FullProf does.
    pub restraints_by_chi2: bool,
    /// They give the coordinates of their atoms, which stay fixed parameters. A pattern with
    /// coordinates of its own keeps these.
    pub bodies: Vec<Body>,
}

impl From<Setup> for Experiment {
    fn from(setup: Setup) -> Self {
        Self {
            patterns: vec![Member {
                name: "pattern".into(),
                weight: 1.0,
                setup,
            }],
            restraints: Vec::new(),
            restraints_by_chi2: false,
            bodies: Vec::new(),
        }
    }
}

/// A borrowed [`Experiment`], or a [`Setup`] as one.
#[derive(Clone, Debug)]
pub struct Patterns<'a> {
    members: Vec<(&'a str, f64, &'a Setup)>,
    pub(crate) restraints: &'a [Restraint],
    /// What multiplies their part of χ², where it follows that of the patterns.
    pub(crate) pull: Option<f64>,
    pub(crate) bodies: &'a [Body],
}

impl<'a> From<&'a Setup> for Patterns<'a> {
    fn from(setup: &'a Setup) -> Self {
        Self {
            members: vec![("pattern", 1.0, setup)],
            restraints: &[],
            pull: None,
            bodies: &[],
        }
    }
}

impl<'a> From<&'a Experiment> for Patterns<'a> {
    fn from(experiment: &'a Experiment) -> Self {
        let members = experiment.patterns.iter();
        Self {
            members: members.map(|m| (&*m.name, m.weight, &m.setup)).collect(),
            restraints: &experiment.restraints,
            pull: experiment.restraints_by_chi2.then_some(1.0),
            bodies: &experiment.bodies,
        }
    }
}

impl<'a> Patterns<'a> {
    pub(crate) fn setups(&self) -> impl Iterator<Item = &'a Setup> {
        self.members.iter().map(|&(_, _, setup)| setup)
    }

    pub(crate) fn names(&self) -> impl Iterator<Item = &'a str> {
        self.members.iter().map(|&(name, _, _)| name)
    }

    /// The same patterns with other setups, one for each.
    pub(crate) fn with_setups<'b>(&self, setups: &'b [Setup]) -> Patterns<'b>
    where
        'a: 'b,
    {
        let members = self.members.iter().zip(setups);
        Patterns {
            members: members
                .map(|(&(name, weight, _), setup)| (name, weight, setup))
                .collect(),
            restraints: self.restraints,
            pull: self.pull,
            bodies: self.bodies,
        }
    }

    pub(crate) fn pulled(&self, pull: f64) -> Self {
        Self {
            pull: Some(pull),
            ..self.clone()
        }
    }

    fn check(&self) -> Result<(), EngineError> {
        let refuse = |reason: String| Err(EngineError::Unsupported(reason));
        if self.members.is_empty() {
            return refuse("no pattern".into());
        }
        if self.members.len() == 1 {
            return Ok(());
        }
        let mut phases: Vec<&Phase> = Vec::new();
        for phase in self.setups().flat_map(|setup| &setup.phases) {
            match phases.iter().find(|other| other.name == phase.name) {
                None => phases.push(phase),
                Some(other) if other.same_structure(phase) => {}
                Some(_) => {
                    return refuse(format!(
                        "phase {} has another space group or other atoms in another pattern",
                        phase.name
                    ));
                }
            }
        }
        for (i, &(name, weight, _)) in self.members.iter().enumerate() {
            if !Phase::valid_name(name)
                || phases.iter().any(|phase| phase.name == name)
                || self.members[..i].iter().any(|other| other.0 == name)
            {
                return refuse(format!(
                    "invalid pattern name {name:?}: letters, digits, _ and -, not that of a phase \
                     or of another pattern"
                ));
            }
            if !(weight.is_finite() && weight > 0.0) {
                return refuse(format!("the weight of {name} is {weight}, not above 0"));
            }
        }
        Ok(())
    }
}

pub(crate) enum Reflections<'a> {
    None,
    /// None either, but a pattern may have a value of its own in these.
    Placed(&'a Params),
    Calculated(&'a Params),
    Observed(&'a Params),
}

pub(crate) struct Part<'a> {
    pub name: &'a str,
    pub weight: f64,
    pub setup: &'a Setup,
    pub model: Model<'a>,
    memory: Memory,
    /// Place of its first point among those of all patterns.
    pub offset: usize,
    alone: bool,
    /// Every parameter as the model and as the whole name it.
    pub names: Vec<(String, String)>,
}

impl Part<'_> {
    fn own_name(&self, local: &str) -> String {
        match local.strip_prefix("pattern/") {
            _ if self.alone => local.to_owned(),
            Some(rest) => format!("{}/{rest}", self.name),
            None => format!("{}/{local}", self.name),
        }
    }

    pub fn local(&self, params: &Params) -> Result<Params, EngineError> {
        let names = self.names.iter();
        names
            .map(|(local, name)| {
                let param = params.get(name);
                let param = param.ok_or_else(|| EngineError::UnknownParameter(name.clone()))?;
                Ok((local.clone(), param.clone()))
            })
            .collect()
    }

    /// The inverse of [`Self::local`].
    pub fn global(&self, local: Params) -> impl Iterator<Item = (String, Param)> {
        self.names
            .iter()
            .zip(local)
            .map(|((own, name), (key, param))| {
                debug_assert_eq!(*own, key);
                (name.clone(), param)
            })
    }

    fn local_name(&self, name: &str) -> Option<&str> {
        let mut names = self.names.iter();
        names.find(|(_, n)| n == name).map(|(local, _)| &**local)
    }

    pub fn range(&self) -> std::ops::Range<usize> {
        self.offset..self.offset + self.setup.data.intensity.len()
    }

    /// Text of the model, which knows this pattern only.
    pub fn say(&self, text: String) -> String {
        match self.alone {
            true => text,
            false => said_of(self.name, &text),
        }
    }

    /// Conditions of the model, by the names that all patterns together have.
    fn outside(&self, conditions: Vec<Condition>) -> impl Iterator<Item = Condition> {
        conditions.into_iter().map(|condition| {
            let shared = |local: String| {
                let name = self.names.iter().find(|(l, _)| *l == local);
                name.map_or(local, |(_, name)| name.clone())
            };
            let terms = condition.terms.into_iter();
            Condition {
                terms: terms.map(|(local, c)| (shared(local), c)).collect(),
                beside: condition.beside.into_iter().map(shared).collect(),
                broken: self.say(condition.broken),
                ..condition
            }
        })
    }

    pub fn explain(&self, error: EngineError) -> EngineError {
        match self.alone {
            true => error,
            false => explained(self.name, error),
        }
    }
}

fn said_of(pattern: &str, text: &str) -> String {
    let own = text.replace("pattern/", &format!("{pattern}/"));
    format!("{pattern}: {own}")
}

fn explained(pattern: &str, error: EngineError) -> EngineError {
    match error {
        EngineError::Unsupported(text) => EngineError::Unsupported(said_of(pattern, &text)),
        error => error,
    }
}

/// The models of all patterns, whose points follow each other.
pub(crate) struct Stack<'a> {
    pub parts: Vec<Part<'a>>,
    pub known: Known<'a>,
    /// Of [`Patterns::pull`].
    pub pull: Option<f64>,
}

impl<'a> Stack<'a> {
    pub fn new(patterns: &Patterns<'a>, reflections: &Reflections) -> Result<Self, EngineError> {
        patterns.check()?;
        let alone = patterns.members.len() == 1;
        let mut parts: Vec<Part> = Vec::new();
        let now = match reflections {
            Reflections::None => None,
            Reflections::Placed(params)
            | Reflections::Calculated(params)
            | Reflections::Observed(params) => Some(Resolved::new(params)?),
        };
        for &(name, weight, setup) in &patterns.members {
            let explain = |error| match alone {
                true => error,
                false => explained(name, error),
            };
            let mut part = Part {
                name,
                weight: if alone { 1.0 } else { weight },
                setup,
                model: Model::new(setup).map_err(explain)?,
                memory: Memory::default(),
                offset: parts.last().map_or(0, |part| part.range().end),
                alone,
                names: Vec::new(),
            };
            let params = now.as_ref().map(|now| &now.params);
            part.names = (part.model.defaults())
                .map(|(local, _)| {
                    let own = part.own_name(local);
                    let separate = params.is_some_and(|params| params.contains_key(&own));
                    let shared = part.model.is_structural(local) && !separate;
                    (local.clone(), if shared { local.clone() } else { own })
                })
                .collect();
            if let Some(now) = &now {
                let names: BTreeMap<_, _> = part.names.iter().cloned().collect();
                part.model = part.model.with_steps(|local| now.slopes(&names[local]));
            }
            let model = match reflections {
                Reflections::None | Reflections::Placed(_) => Ok(part.model),
                Reflections::Calculated(params) => {
                    let local = part.local(params)?;
                    part.model.with_reflections(&local)
                }
                Reflections::Observed(params) => {
                    let local = part.local(params)?;
                    part.model.with_observed_reflections(&local)
                }
            };
            part.model = model.map_err(explain)?;
            parts.push(part);
        }
        let known = Known::new(patterns)?;
        let mut stack = Self {
            parts,
            known,
            pull: patterns.pull,
        };
        if stack.parts.iter().all(|part| part.model.is_extraction()) {
            let mut idle = BTreeSet::new();
            for restraint in &stack.known.restraints {
                if let Quantity::Sum(terms) = &restraint.quantity {
                    let names = terms.iter().map(|(_, name)| name.as_str());
                    idle.extend(names.filter(|name| stack.no_lebail(name).is_some()));
                }
            }
            stack.known.without_atoms(|name| idle.contains(name));
        }
        Ok(stack)
    }

    pub fn defaults(&self) -> Params {
        let bodies = self.known.parameters.iter();
        let mut params: Params = bodies
            .map(|own| {
                let (value, state) = (own.default, State::Fixed);
                (own.name.clone(), Param { value, state })
            })
            .collect();
        for part in &self.parts {
            for ((_, name), (_, value)) in part.names.iter().zip(part.model.defaults()) {
                let state = State::Fixed;
                (params.entry(name.clone())).or_insert(Param { value, state });
            }
        }
        params
    }

    /// The shared parameter that `name` would replace in its pattern.
    pub fn shared(&self, name: &str) -> Option<&str> {
        self.parts.iter().find_map(|part| {
            let mut names = part.names.iter().filter(|_| !part.alone);
            let found = names.find(|(local, now)| local == now && part.own_name(local) == name);
            found.map(|(local, _)| &**local)
        })
    }

    /// Refuse to refine a wavelength, or the constant of a detector, that nothing holds. The lines
    /// depend on its ratio to the cell alone, so a fixed one of either is needed in the pattern, or
    /// in others that share a cell or a wavelength with it, also by a tie.
    pub fn check_wavelengths(&self, now: &Resolved) -> Result<(), EngineError> {
        let moves = |name: &String| now.free.contains(name) || now.slopes.contains_key(name);
        let global = |part: &Part, local: &str| {
            let mut names = part.names.iter();
            names
                .find(|(l, _)| l == local)
                .map(|(_, name)| name.clone())
        };
        let count = now.free.len();
        // Unknown are the changes of the free parameters and of the logarithm of the factor of
        // each pattern; every row is a sum of them that has to stay 0.
        let mut rows: Vec<Vec<f64>> = Vec::new();
        let mut refined: Vec<Option<String>> = Vec::new();
        for (i, part) in self.parts.iter().enumerate() {
            let one = |local: &str| global(part, local).filter(|name| moves(name));
            let lines = part.model.wavelengths().unwrap_or_default();
            // A line that stays holds the pattern.
            let lines: Option<Vec<String>> = lines.iter().map(|local| one(local)).collect();
            let mut lines = lines.unwrap_or_default();
            // These go with the inverse of the lengths.
            let inverse = lines.is_empty();
            if inverse {
                lines.extend([DIF_C, GAIN].into_iter().find_map(one));
            }
            if lines.is_empty() {
                let mut held = vec![0.0; count + self.parts.len()];
                held[count + i] = 1.0;
                rows.push(held);
            }
            let lengths = part.model.cell_lengths();
            let lengths = lengths.filter_map(|name| global(part, name));
            let lengths = lengths.map(|name| (name, -1.0));
            let scale = if inverse { 1.0 } else { -1.0 };
            for (name, sign) in lengths.chain(lines.iter().map(|name| (name.clone(), scale))) {
                let mut row = now.slopes(&name);
                row.resize(count + self.parts.len(), 0.0);
                row[count + i] = sign * now.params[&name].value;
                rows.push(row);
            }
            refined.push(lines.into_iter().next());
        }
        let left = undetermined(rows, count).into_iter();
        let Some(name) = left.filter_map(|i| refined[i].as_ref()).next() else {
            return Ok(());
        };
        Err(EngineError::Unsupported(format!(
            "{name} cannot be refined with the cell of every phase: the lines give only their \
             ratio. Fix it, or the cell of one phase whose cell is known"
        )))
    }

    /// Refuse to refine a cell that only lists of intensities have: their reflections have no places.
    pub fn check_cells(&self, now: &Resolved) -> Result<(), EngineError> {
        let cells = |of_lists: bool| {
            let parts = (self.parts.iter()).filter(move |part| part.model.is_list() == of_lists);
            parts.flat_map(|part| {
                let own = part.model.lattice_names();
                own.filter_map(|local| {
                    let mut names = part.names.iter();
                    names.find(|(l, _)| l == local).map(|(_, name)| name)
                })
            })
        };
        let placed: BTreeSet<&String> = cells(false).flat_map(|name| now.follows(name)).collect();
        let told = |name: &String| now.follows(name).iter().all(|free| placed.contains(free));
        match cells(true).find(|name| !told(name)) {
            Some(name) => Err(unsupported(format!(
                "{name} cannot be refined: a list of intensities says nothing of the cell"
            ))),
            None => Ok(()),
        }
    }

    /// The error for a name that is not a parameter.
    pub fn missing(&self, name: &str) -> EngineError {
        for part in &self.parts {
            let own = name
                .strip_prefix(part.name)
                .and_then(|n| n.strip_prefix('/'));
            for local in [Some(name), own].into_iter().flatten() {
                if let error @ EngineError::Symmetry(_) = part.model.missing(local) {
                    return error;
                }
            }
        }
        EngineError::UnknownParameter(name.to_owned())
    }

    /// Why the extraction of intensities leaves nothing to determine a parameter by.
    pub fn no_lebail(&self, name: &str) -> Option<String> {
        if self.known.parameters.iter().any(|own| own.name == name) {
            let all = self.parts.iter().all(|part| part.model.is_extraction());
            return all.then(|| format!("{name} is not a Le Bail parameter"));
        }
        let mut first = None;
        for part in &self.parts {
            if let Some(local) = part.local_name(name) {
                let reason = part.model.no_lebail(local)?;
                first.get_or_insert_with(|| part.say(reason));
            }
        }
        first
    }

    /// What the models of all patterns allow; `None` for a name that is not a parameter.
    pub fn limits(&self, name: &str, params: &Params) -> Result<Option<[f64; 2]>, EngineError> {
        let mut bodies = self.known.parameters.iter();
        let mut limits = bodies.find(|own| own.name == name).map(|own| own.limits);
        for part in &self.parts {
            if let Some(local) = part.local_name(name) {
                let found = part.model.limits(local, &part.local(params)?);
                let [low, high] = found.map_err(|error| part.explain(error))?;
                let [a, b] = limits.unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
                limits = Some([low.max(a), high.min(b)]);
            }
        }
        Ok(limits)
    }

    pub fn may_go_below_zero(&self, name: &str) -> bool {
        self.parts.iter().any(|part| {
            let local = part.local_name(name);
            local.is_some_and(|local| part.model.may_go_below_zero(local))
        })
    }

    /// Parameters that mean nothing at these values.
    pub fn idle(&self, params: &Params) -> Result<Vec<String>, EngineError> {
        let mut found = Vec::new();
        for part in &self.parts {
            let idle = part.model.idle(&part.local(params)?);
            for local in idle.map_err(|error| part.explain(error))? {
                let mut names = part.names.iter();
                let name = names.find(|(l, _)| *l == local);
                found.push(name.map_or(local, |(_, name)| name.clone()));
            }
        }
        Ok(found)
    }

    pub fn check_conditions(&self, params: &Params) -> Result<(), EngineError> {
        self.parts.iter().try_for_each(|part| {
            let checked = part.model.check_conditions(&part.local(params)?);
            checked.map_err(|error| part.explain(error))
        })
    }

    /// Those that stay ≥ 0.
    pub fn conditions(&self, params: &Params) -> Result<Vec<Condition>, EngineError> {
        let mut found = Vec::new();
        for part in &self.parts {
            let conditions = part.model.conditions(&part.local(params)?);
            let conditions = conditions.map_err(|error| part.explain(error))?;
            found.extend(part.outside(conditions));
        }
        Ok(found)
    }

    /// See [`Model::floor`]; by the names that all patterns together have.
    pub fn floors(&self, params: &Params) -> Result<Vec<Floor>, EngineError> {
        let mut found = Vec::new();
        for part in &self.parts {
            if part.setup.background_least.is_none() {
                continue;
            }
            let floor = part.model.floor(&part.local(params)?);
            let floor = floor.map_err(|error| part.explain(error))?;
            found.extend(floor.map(|mut floor| {
                for (name, _) in &mut floor.slopes {
                    let own = part.names.iter().find(|(local, _)| local == name);
                    name.clone_from(&own.expect("a name of the model").1);
                }
                floor
            }));
        }
        Ok(found)
    }

    /// With the constant term of each background, where it is free, raised to where the background
    /// is nowhere below its least value.
    pub fn raised(&self, params: &Params) -> Result<Params, EngineError> {
        let mut raised = params.clone();
        for part in &self.parts {
            if part.setup.background_least.is_none() {
                continue;
            }
            let now = self.known.resolve(&raised)?.params;
            let short = part.model.shortfall(&part.local(&now)?)?;
            let constant = part
                .names
                .iter()
                .find(|(l, _)| *l == "pattern/background/0");
            if let Some((_, name)) = constant
                && short > 0.0
                && let Some(param) = raised.get_mut(name)
                && let State::Free { max, .. } = param.state
            {
                param.value = (param.value + short).min(max.unwrap_or(f64::INFINITY));
            }
        }
        Ok(raised)
    }

    /// See [`Model::mixtures`].
    pub fn mixtures(&self) -> Vec<Condition> {
        let parts = self.parts.iter();
        parts
            .flat_map(|part| part.outside(part.model.mixtures()))
            .collect()
    }

    pub fn same_reflections(&self, other: &Self) -> bool {
        let mut pairs = self.parts.iter().zip(&other.parts);
        pairs.all(|(own, other)| own.model.same_reflections(&other.model))
    }

    pub fn nodes_serve(&self, params: &Params) -> Result<bool, EngineError> {
        for part in &self.parts {
            let serve = part.model.nodes_serve(&part.local(params)?);
            if !serve.map_err(|error| part.explain(error))? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether what an extraction holds and ties is the same with both.
    pub fn division_serves(&self, start: &Params, end: &Params) -> Result<bool, EngineError> {
        for part in self
            .parts
            .iter()
            .filter(|part| part.model.extracted_count() > 0)
        {
            let of = |params: &Params| {
                let division = part.model.division(&part.local(params)?);
                division.map_err(|error| part.explain(error))
            };
            if !of(start)?.serves(&of(end)?) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// All patterns with their derivatives by `count` free parameters and then by the
    /// intensities that are `extracted`. Without a count nothing is differentiated by parameters.
    pub fn evaluate(
        &self,
        now: &Resolved,
        count: usize,
        extracted: &[f64],
    ) -> Result<Evaluation, EngineError> {
        let mut all = Evaluation {
            y: Vec::new(),
            background: Vec::new(),
            columns: vec![
                Column {
                    start: 0,
                    values: Vec::new(),
                };
                count
            ],
            reflections: Vec::new(),
        };
        let mut rest = extracted;
        let own: Vec<&[f64]> = (self.parts.iter())
            .map(|part| {
                let (own, others) = rest.split_at(part.model.extracted_count());
                rest = others;
                own
            })
            .collect();
        let evaluated = execution().map_ordered(self.parts.len(), 2, |i| {
            let part = &self.parts[i];
            let intensities = Intensities::Extracted(own[i]);
            let (wanted, names): (Vec<String>, Vec<&String>) = (part.names.iter())
                .filter(|(_, name)| {
                    // The atoms of a rigid body stay fixed and move with it.
                    let moves =
                        now.params[name].state != State::Fixed || now.slopes.contains_key(name);
                    count > 0 && moves
                })
                .map(|(local, name)| (local.clone(), name))
                .unzip();
            let local = part.local(&now.params)?;
            let own = (part.model)
                .evaluate_with(&part.memory, &local, &intensities, &wanted)
                .map_err(|error| part.explain(error))?;
            Ok((names, part.model.filtered(own, &local, &wanted)?))
        });
        for (part, evaluated) in self.parts.iter().zip(evaluated) {
            let (names, own) = evaluated?;
            for (name, column) in names.into_iter().zip(&own.columns) {
                for (target, slope) in all.columns.iter_mut().zip(now.slopes(name)) {
                    if slope != 0.0 {
                        add(target, part.offset, column, slope);
                    }
                }
            }
            all.y.extend(own.y);
            all.background.extend(own.background);
            all.reflections
                .extend(own.reflections.into_iter().map(|c| Column {
                    start: part.offset + c.start,
                    ..c
                }));
        }
        Ok(all)
    }
}

/// Patterns come in order, so a target grows at its end only.
pub(crate) fn add(target: &mut Column, offset: usize, source: &Column, factor: f64) {
    let start = offset + source.start;
    if target.values.is_empty() {
        target.start = start;
    }
    let first = start - target.start;
    let end = first + source.values.len();
    if target.values.len() < end {
        target.values.resize(end, 0.0);
    }
    for (t, s) in target.values[first..].iter_mut().zip(&source.values) {
        *t += factor * s;
    }
}

/// Which of the unknowns from number `first` on the homogeneous equations `rows` leave open.
fn undetermined(mut rows: Vec<Vec<f64>>, first: usize) -> Vec<usize> {
    /// Of the largest coefficient of its row.
    const ROUNDING: f64 = 1.0e-9;
    let largest = |row: &[f64]| row.iter().fold(0.0_f64, |most, v| most.max(v.abs()));
    rows.retain(|row| largest(row) > 0.0);
    for row in &mut rows {
        let scale = largest(row);
        row.iter_mut().for_each(|v| *v /= scale);
    }
    let count = rows.first().map_or(0, Vec::len);
    let mut determined = vec![None; count];
    let mut done = 0;
    for (column, own) in determined.iter_mut().enumerate() {
        let size = |row: usize| rows[row][column].abs();
        let Some(best) = (done..rows.len()).max_by(|a, b| size(*a).total_cmp(&size(*b))) else {
            break;
        };
        if size(best) <= ROUNDING {
            continue;
        }
        rows.swap(done, best);
        let pivot = rows[done][column];
        rows[done].iter_mut().for_each(|v| *v /= pivot);
        let lead = rows[done].clone();
        for (_, row) in rows.iter_mut().enumerate().filter(|(i, _)| *i != done) {
            let times = row[column];
            for (v, lead) in row.iter_mut().zip(&lead) {
                *v -= times * lead;
            }
        }
        *own = Some(done);
        done += 1;
    }
    let alone = |row: &[f64]| row.iter().filter(|v| v.abs() > ROUNDING).count() == 1;
    (first..count)
        .filter(|&column| determined[column].is_none_or(|row| !alone(&rows[row])))
        .map(|column| column - first)
        .collect()
}
