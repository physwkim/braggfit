//! Points of the background as they are placed in a plot.

use hrpd_engine::{BackgroundSpec, Interpolation, Member, State};

use crate::axis::Axis;
use crate::{Command, Snapshot};

/// What to do with the points of a background; a place is [position, intensity of the background].
#[derive(Clone, Debug, PartialEq)]
pub enum Pick {
    Add(Vec<[f64; 2]>),
    /// The point with this index, from 0.
    Move(usize, [f64; 2]),
    Remove(usize),
}

struct Point {
    at: f64,
    /// Its parameter, which a refinement moves away from the height in the model.
    height: f64,
    state: State,
}

struct Points<'a> {
    member: &'a Member,
    prefix: String,
    /// Its place among the parts of the background.
    part: Option<usize>,
    interpolation: Interpolation,
    points: Vec<Point>,
}

impl<'a> Points<'a> {
    fn of(snapshot: &'a Snapshot, pattern: &str) -> Result<Self, String> {
        let patterns = &snapshot.experiment.patterns;
        let member = patterns.iter().find(|member| member.name == pattern);
        let member = member.ok_or_else(|| format!("there is no pattern {pattern}"))?;
        let prefix = match patterns.len() {
            1 => "pattern/".to_owned(),
            _ => format!("{pattern}/"),
        };
        let mut found = Self {
            member,
            prefix,
            part: None,
            interpolation: Interpolation::Linear,
            points: Vec::new(),
        };
        for (index, part) in member.setup.background_parts.iter().enumerate() {
            if let Some(BackgroundSpec::Points {
                points,
                interpolation,
            }) = part.spec()
            {
                found.part = Some(index);
                found.interpolation = interpolation;
                for (index, [at, _]) in points.into_iter().enumerate() {
                    let name = found.name(index);
                    let param = snapshot.params.get(&name);
                    let param = param.ok_or_else(|| format!("there is no parameter {name}"))?;
                    found.points.push(Point {
                        at,
                        height: param.value,
                        state: param.state.clone(),
                    });
                }
                break;
            }
        }
        Ok(found)
    }

    fn name(&self, index: usize) -> String {
        format!("{}background/point{}", self.prefix, index + 1)
    }

    /// What the other parts of the background add at a position.
    fn others(&self, snapshot: &Snapshot, at: f64) -> Result<f64, String> {
        let parts = self.member.setup.background_parts.iter().enumerate();
        let others = parts.filter(|(index, _)| Some(*index) != self.part);
        let mut sum = 0.0;
        for (_, part) in others {
            let values = part.parameters().into_iter().map(|parameter| {
                let own = parameter.name.strip_prefix("pattern/");
                let name = format!("{}{}", self.prefix, own.unwrap_or(&parameter.name));
                let param = snapshot.params.get(&name);
                let param = param.ok_or_else(|| format!("there is no parameter {name}"))?;
                Ok(param.value)
            });
            let values = values.collect::<Result<Vec<_>, String>>()?;
            sum += part.evaluate(&[at], &values).value[0];
        }
        Ok(sum)
    }

    /// Refuses where the curve would not pass through a placed point.
    fn check(&self, snapshot: &Snapshot) -> Result<(), String> {
        let setup = &self.member.setup;
        if Axis::of(setup) == Axis::Number {
            return Err("a list of intensities has no background".into());
        }
        if setup.background_filter.is_some() {
            return Err(
                "the Fourier filter follows the data and not the points: take it out of the \
                 background first"
                    .into(),
            );
        }
        if self.part.is_some() && setup.background_terms > 0 {
            return Err(format!(
                "a polynomial of {} terms is added to the points: set its terms to 0 first",
                setup.background_terms
            ));
        }
        let own = format!("{}background/point", self.prefix);
        let tied = snapshot
            .params
            .iter()
            .find(|(_, param)| match &param.state {
                State::Tied(formula) => formula.to_string().contains(&own),
                _ => false,
            });
        match tied {
            // The numbers of the points change with their order.
            Some((name, _)) => Err(format!(
                "{name} is tied to a point of the background: untie it first"
            )),
            None => Ok(()),
        }
    }
}

/// The points of the background of a pattern, [position, height], where its curve passes through
/// them now; none without such points.
pub fn points(snapshot: &Snapshot, pattern: &str) -> Result<Vec<[f64; 2]>, String> {
    let found = Points::of(snapshot, pattern)?;
    let places = found.points.iter().map(|point| {
        let others = found.others(snapshot, point.at)?;
        Ok([point.at, point.height + others])
    });
    places.collect()
}

/// The commands that place, move or remove points and leave the height and the state of every
/// other one as it is. The first points take the place of the polynomial.
pub fn pick(snapshot: &Snapshot, pattern: &str, pick: Pick) -> Result<Vec<Command>, String> {
    let mut found = Points::of(snapshot, pattern)?;
    found.check(snapshot)?;
    let axis = Axis::of(&found.member.setup);
    let placed = |found: &Points<'_>, [at, height]: [f64; 2], state| {
        let at = axis.round(at);
        let height = height - found.others(snapshot, at)?;
        Ok::<_, String>(Point { at, height, state })
    };
    let missing = |index: usize| format!("there is no point {} in the background", index + 1);
    match pick {
        Pick::Add(places) => {
            for place in places {
                let point = placed(&found, place, State::Fixed)?;
                found.points.push(point);
            }
        }
        Pick::Move(index, place) => {
            let old = found.points.get(index).ok_or_else(|| missing(index))?;
            if let State::Tied(_) = old.state {
                let name = found.name(index);
                return Err(format!(
                    "{name} is tied to other parameters: untie it first"
                ));
            }
            found.points[index] = placed(&found, place, old.state.clone())?;
        }
        Pick::Remove(index) => {
            found.points.get(index).ok_or_else(|| missing(index))?;
            found.points.remove(index);
        }
    }
    if found.points.len() < 2 {
        return Err("a background of points needs two of them".into());
    }
    found.points.sort_by(|a, b| a.at.total_cmp(&b.at));
    if let Some(pair) = (found.points.windows(2)).find(|pair| pair[0].at == pair[1].at) {
        let unit = axis.unit();
        return Err(format!("there is a point at {}{unit} already", pair[0].at));
    }

    let points = found.points.iter().map(|point| [point.at, point.height]);
    let spec = BackgroundSpec::Points {
        points: points.collect(),
        interpolation: found.interpolation,
    };
    let parts = found.member.setup.background_parts.iter();
    let parts = parts.map(|part| {
        part.spec()
            .ok_or("a part of the background has no text form")
    });
    let mut parts = parts.collect::<Result<Vec<_>, _>>()?;
    let kept = match found.part {
        Some(index) => std::mem::replace(&mut parts[index], spec.clone()) == spec,
        None => {
            parts.push(spec);
            false
        }
    };
    let points = found.points.iter().enumerate();
    let named = points.map(|(index, point)| (found.name(index), point));
    // A part that is given as it was keeps its parameters, so the heights go into them.
    if kept {
        let moved = named.filter(|(name, point)| snapshot.params[name].value != point.height);
        let set = moved.map(|(name, point)| Command::Set {
            name,
            value: point.height,
        });
        return Ok(set.collect());
    }
    let mut commands = vec![Command::SetBackground {
        pattern: pattern.to_owned(),
        terms: 0,
        parts,
        filter: None,
    }];
    let states = named.filter(|(_, point)| point.state != State::Fixed);
    commands.extend(states.map(|(name, point)| Command::SetState {
        name,
        state: point.state.clone(),
    }));
    Ok(commands)
}
