//! A stack of layers with faults in the terms of a phase: which of its atoms make up a layer, and
//! how the layers follow each other. The intensity itself is that of [`crate::engine::faults`].

use phasesmith_crystallography::SpaceGroup;
use serde::{Deserialize, Serialize};

use crate::engine::displacement::{Displacement, INDICES, matrix};
use crate::engine::experiment::{Patterns, Reflections, Stack};
use crate::engine::faults::{Atom, Count, Spread, Stacking, Thermal, Transition, Which};
use crate::engine::magnetic::AXES;
use crate::engine::pattern::Model;
use crate::engine::terms::Condition;
use crate::engine::texture::TextureAxis;
use crate::engine::{EngineError, Params, Phase, unsupported};

mod structure;
pub use structure::StackOrder;

/// Fractional, between two images of one atom.
const APART: f64 = 1.0e-4;
const MOST_DRAWN: usize = 5000;

/// Å, of a layer.
const LEAST_WIDTH: f64 = 1.0;
const MARCH: [f64; 2] = [0.1, 10.0];

/// Takes the place of the order of the layers in a phase. The cell of the phase is that of one
/// layer: a and b lie in it, and c goes from a layer to the next where a transition has no shift
/// of its own. The space group is that of a single layer.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Stacked {
    pub layers: Vec<StackLayer>,
    pub transitions: Vec<StackTransition>,
    #[serde(default)]
    pub count: StackCount,
    /// Whose reflections are marked under the pattern; without it those of the cell of a layer.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub average: Option<Average>,
    /// Mean widths of the layers (Å), weighted by volume: along a, and in their plane normal to
    /// it. Without them the layers have no end.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub width: Option<[f64; 2]>,
    /// Layers that lie flat, or upright.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub texture: Option<StackTexture>,
}

/// March-Dollase density of the normals of the layers: Dollase, J. Appl. Cryst. 19 (1986) 267.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackTexture {
    /// The scattering vector or the spindle.
    #[serde(default = "of_a_plate")]
    pub axis: TextureAxis,
    /// 1 is a powder without texture; below 1 the normals gather at the axis.
    pub march: f64,
}

fn of_a_plate() -> TextureAxis {
    TextureAxis::ScatteringVector
}

/// A crystal near to the stack. The intensities do not depend on it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(
    untagged,
    deny_unknown_fields,
    expecting = "the average is { cell = [a, b, c, alpha, beta, gamma], group = \"R -3 m\" } or has \
                 a `cycle` of transitions in place of the cell"
)]
pub enum Average {
    Cell {
        cell: [f64; 6],
        /// Symbol of Hermann and Mauguin or of Hall.
        group: String,
    },
    Cycle {
        /// Transitions by number from 1, the last of them back to the first layer.
        cycle: Vec<usize>,
        group: String,
    },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackLayer {
    pub name: String,
    /// Labels of atoms of the phase. An atom may be in more than one layer.
    pub atoms: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackTransition {
    pub from: String,
    pub to: String,
    /// That `to` comes after `from`. Without one it is what the other transitions of the same
    /// `from` leave, which one of them has to be.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub probability: Option<f64>,
    /// From the origin of one layer to that of the next, in cell edges.
    pub shift: [f64; 3],
    #[serde(default, skip_serializing_if = "sharp")]
    pub spread: Spread,
}

/// Layers of a crystal.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StackCount {
    #[default]
    Infinite,
    Exactly(u32),
    /// Of a geometric distribution.
    Mean(f64),
    /// One stack of layers in this order, by name.
    Layers(Vec<String>),
    /// One stack in the order of these transitions, by number from 1: for layers between which
    /// more than one leads.
    Transitions(Vec<usize>),
}

/// Layers whose order [`Stacked::drawn`] leaves as it is.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackPiece {
    /// Of the first and the last layer of the piece, from 1.
    pub from: usize,
    pub to: usize,
    /// Names, in turn.
    pub layers: Vec<String>,
}

fn sharp(spread: &Spread) -> bool {
    *spread == Spread::default()
}

/// What a parameter of a stack is.
#[derive(Clone, Copy, Debug)]
enum Kind {
    Probability(usize),
    Shift(usize, usize),
    Spread(usize, usize),
    Count,
    Width(usize),
    March,
}

struct Image {
    site: usize,
    rotation: [[i32; 3]; 3],
    translation: [f64; 3],
}

/// The sites of a phase as they are now.
pub(crate) struct Sites<'a> {
    pub xyz: &'a [[f64; 3]],
    pub occupancy: &'a [f64],
    pub displacements: &'a [Displacement],
}

/// By what a strength of a phase has a slope.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Column {
    Cell(usize),
    Coordinate(usize, usize),
    Occupancy(usize),
    Isotropic(usize),
    Tensor(usize, usize),
    /// Index in [`Stacked::parameters`].
    Own(usize),
}

pub(crate) struct StackModel {
    contents: Vec<Vec<Image>>,
    layers: Vec<usize>,
}

impl Stacked {
    fn kinds(&self) -> Vec<Kind> {
        let mut kinds = Vec::new();
        for (t, transition) in self.transitions.iter().enumerate() {
            if !self.is_given() {
                kinds.extend(transition.probability.map(|_| Kind::Probability(t)));
            }
            kinds.extend((0..3).map(|axis| Kind::Shift(t, axis)));
            let spread = transition.spread.values().iter().enumerate();
            kinds.extend(spread.map(|(way, _)| Kind::Spread(t, way)));
        }
        if let StackCount::Mean(_) = self.count {
            kinds.push(Kind::Count);
        }
        if self.width.is_some() {
            kinds.extend((0..2).map(Kind::Width));
        }
        kinds.extend(self.texture.map(|_| Kind::March));
        kinds
    }

    /// The names after that of the phase, the values they start from and their limits.
    pub(crate) fn parameters(&self) -> Vec<(String, f64, [f64; 2])> {
        let kinds = self.kinds().into_iter();
        kinds
            .map(|kind| match kind {
                Kind::Probability(t) => (
                    format!("stacking_{}_probability", t + 1),
                    self.transitions[t].probability.unwrap_or_default(),
                    [0.0, 1.0],
                ),
                Kind::Shift(t, axis) => (
                    format!("stacking_{}_{}", t + 1, AXES[axis]),
                    self.transitions[t].shift[axis],
                    [f64::NEG_INFINITY, f64::INFINITY],
                ),
                Kind::Spread(t, way) => {
                    let spread = &self.transitions[t].spread;
                    let (name, least) = match spread {
                        Spread::Plane(_) => (["", "_normal"][way], 0.0),
                        Spread::Tensor(_) => (
                            ["_11", "_22", "_33", "_23", "_13", "_12"][way],
                            if way < 3 { 0.0 } else { f64::NEG_INFINITY },
                        ),
                    };
                    (
                        format!("stacking_{}_spread{name}", t + 1),
                        spread.values()[way],
                        [least, f64::INFINITY],
                    )
                }
                Kind::Count => (
                    "layers".into(),
                    match self.count {
                        StackCount::Mean(mean) => mean,
                        _ => f64::INFINITY,
                    },
                    [1.0, f64::INFINITY],
                ),
                Kind::Width(i) => (
                    ["layer_width_a", "layer_width_b"][i].into(),
                    self.width.map_or(f64::INFINITY, |width| width[i]),
                    [LEAST_WIDTH, f64::INFINITY],
                ),
                Kind::March => (
                    "layer_march".into(),
                    self.texture.map_or(1.0, |texture| texture.march),
                    MARCH,
                ),
            })
            .collect()
    }

    /// With the values that `params` has for the phase of this name.
    #[must_use]
    pub fn with_values(&self, phase: &str, params: &Params) -> Self {
        let own = self.parameters().into_iter();
        let own = own.map(|(name, start, _)| {
            let param = params.get(&format!("{phase}/{name}"));
            param.map_or(start, |param| param.value)
        });
        let mut now = self.clone();
        now.set(&own.collect::<Vec<_>>());
        now
    }

    /// `values` are those of [`Self::parameters`].
    pub(crate) fn set(&mut self, values: &[f64]) {
        for (kind, &value) in self.kinds().into_iter().zip(values) {
            match kind {
                Kind::Probability(t) => self.transitions[t].probability = Some(value),
                Kind::Shift(t, axis) => self.transitions[t].shift[axis] = value,
                Kind::Spread(t, way) => self.transitions[t].spread.values_mut()[way] = value,
                Kind::Count => self.count = StackCount::Mean(value),
                Kind::Width(i) => {
                    if let Some(width) = &mut self.width {
                        width[i] = value;
                    }
                }
                Kind::March => {
                    if let Some(texture) = &mut self.texture {
                        texture.march = value;
                    }
                }
            }
        }
    }

    /// That the probabilities given for what follows a layer leave none below 0.
    pub(crate) fn conditions(&self, phase: &str) -> Vec<Condition> {
        if self.is_given() {
            return Vec::new();
        }
        let after = |layer: &StackLayer| {
            let own = self.transitions.iter().enumerate();
            let own = own.filter(|(_, own)| own.from == layer.name && own.probability.is_some());
            let terms: Vec<_> = own
                .map(|(t, _)| (format!("{phase}/stacking_{}_probability", t + 1), -1.0))
                .collect();
            (terms.len() > 1).then(|| Condition {
                offset: 1.0,
                terms,
                beside: Vec::new(),
                slack: 1.0e-12,
                broken: format!(
                    "{phase}: the probabilities of what follows the layer {} add up to more than 1",
                    layer.name
                ),
            })
        };
        self.layers.iter().filter_map(after).collect()
    }

    /// The same layers and transitions, whatever their values.
    pub(crate) fn same_kind(&self, other: &Self) -> bool {
        let mut pairs = self.transitions.iter().zip(&other.transitions);
        self.layers == other.layers
            && self.transitions.len() == other.transitions.len()
            && self.width.is_some() == other.width.is_some()
            && self.texture.map(|own| own.axis) == other.texture.map(|own| own.axis)
            && pairs.all(|(own, other)| {
                let kind =
                    |own: &StackTransition| (own.probability.is_some(), own.spread.values().len());
                (&own.from, &own.to, kind(own)) == (&other.from, &other.to, kind(other))
            })
            && match self.is_given() {
                true => self.count == other.count,
                false => {
                    std::mem::discriminant(&self.count) == std::mem::discriminant(&other.count)
                }
            }
    }

    /// Index in [`Self::parameters`].
    pub(crate) fn march(&self) -> Option<usize> {
        let mut kinds = self.kinds().into_iter();
        kinds.position(|kind| matches!(kind, Kind::March))
    }

    fn layer(&self, name: &str) -> Option<usize> {
        self.layers.iter().position(|layer| layer.name == name)
    }

    fn is_given(&self) -> bool {
        matches!(
            self.count,
            StackCount::Layers(_) | StackCount::Transitions(_)
        )
    }

    /// The first layer and the transitions after it, of an order that is given.
    pub(crate) fn order(&self) -> Result<Option<(usize, Vec<usize>)>, String> {
        let layer = |name: &String| {
            let own = self.layer(name);
            own.ok_or_else(|| format!("no layer of the stack is named {name}"))
        };
        match &self.count {
            StackCount::Layers(names) => {
                let first = layer(names.first().ok_or("an order of no layers")?)?;
                let steps = names.windows(2).enumerate().map(|(i, pair)| {
                    layer(&pair[1])?;
                    let all = self.transitions.iter().enumerate();
                    let mut found = all.filter(|(_, own)| own.from == pair[0] && own.to == pair[1]);
                    match (found.next(), found.next()) {
                        (Some((t, _)), None) => Ok(t),
                        (None, _) => Err(format!(
                            "no transition leads from {} to {}, layers {} and {} of the order",
                            pair[0],
                            pair[1],
                            i + 1,
                            i + 2
                        )),
                        _ => Err(format!(
                            "more than one transition leads from {} to {}; give the order as \
                             transitions = [1, 2, …]",
                            pair[0], pair[1]
                        )),
                    }
                });
                Ok(Some((first, steps.collect::<Result<_, String>>()?)))
            }
            StackCount::Transitions(numbers) => {
                let mut at: Option<&String> = None;
                for number in numbers {
                    let own = number.checked_sub(1).and_then(|t| self.transitions.get(t));
                    let own =
                        own.ok_or_else(|| format!("no transition has the number {number}"))?;
                    if at.is_some_and(|at| *at != own.from) {
                        return Err(format!(
                            "transition {number} begins at {}, not where the one before it ends",
                            own.from
                        ));
                    }
                    at = Some(&own.to);
                }
                let first = numbers.first().ok_or("an order of no transitions")?;
                let first = layer(&self.transitions[first - 1].from)?;
                Ok(Some((first, numbers.iter().map(|t| t - 1).collect())))
            }
            _ => Ok(None),
        }
    }

    /// The transitions, by number from 1, of a stack of this many layers drawn with the
    /// probabilities of the transitions, given that `pieces` have the order they say.
    pub fn drawn(
        &self,
        layers: usize,
        seed: u64,
        pieces: &[StackPiece],
    ) -> Result<Vec<usize>, String> {
        if !(2..=MOST_DRAWN).contains(&layers) {
            return Err(format!("a stack is drawn with 2 to {MOST_DRAWN} layers"));
        }
        let mut held: Vec<Option<usize>> = vec![None; layers];
        for piece in pieces {
            if piece.layers.is_empty() || !(1..=piece.to).contains(&piece.from) || piece.to > layers
            {
                return Err(format!(
                    "a piece from layer {} to {} of a stack of {layers}",
                    piece.from, piece.to
                ));
            }
            for (at, name) in (piece.from..=piece.to).zip(piece.layers.iter().cycle()) {
                let own = self.layer(name);
                let own = own.ok_or_else(|| format!("no layer of the stack is named {name}"))?;
                if held[at - 1].is_some_and(|other| other != own) {
                    return Err(format!("two pieces have layer {at}"));
                }
                held[at - 1] = Some(own);
            }
        }
        let ends = (self.transitions.iter())
            .map(|own| Some([self.layer(&own.from)?, self.layer(&own.to)?]));
        let ends: Option<Vec<[usize; 2]>> = ends.collect();
        let ends = ends.ok_or("a transition between layers that are not there")?;
        let probabilities = self.probabilities();
        // By layer of the stack and type, how probable what is held after it is.
        let types = self.layers.len();
        let mut ahead = vec![vec![1.0; types]; layers];
        for at in (0..layers).rev() {
            if at + 1 < layers {
                let mut sum = vec![0.0; types];
                for (&[from, to], probability) in ends.iter().zip(&probabilities) {
                    sum[from] += probability.max(0.0) * ahead[at + 1][to];
                }
                ahead[at] = sum;
            }
            for (own, chance) in ahead[at].iter_mut().enumerate() {
                if held[at].is_some_and(|held| held != own) {
                    *chance = 0.0;
                }
            }
            let most = ahead[at].iter().copied().fold(0.0, f64::max);
            if most <= 0.0 {
                return Err(format!(
                    "no order that the transitions allow has the layers that are held from layer \
                     {} on",
                    at + 1
                ));
            }
            ahead[at].iter_mut().for_each(|chance| *chance /= most);
        }
        let mut random = Random(seed);
        let first: Vec<f64> = (self.with_count(StackCount::Infinite).shares().iter())
            .zip(&ahead[0])
            .map(|(share, chance)| share * chance)
            .collect();
        let mut layer = random
            .choose(&first)
            .ok_or("the layers that are held at the start never occur")?;
        let mut found = Vec::with_capacity(layers - 1);
        for next in &ahead[1..] {
            let chances = ends.iter().zip(&probabilities).map(|(&[from, to], own)| {
                let own = own.max(0.0) * next[to];
                if from == layer { own } else { 0.0 }
            });
            let t = random
                .choose(&chances.collect::<Vec<_>>())
                .ok_or("a layer that nothing follows")?;
            layer = ends[t][1];
            found.push(t + 1);
        }
        Ok(found)
    }

    fn with_count(&self, count: StackCount) -> Self {
        Self {
            count,
            ..self.clone()
        }
    }

    /// By transition, with what the others leave.
    fn probabilities(&self) -> Vec<f64> {
        let given = |from: &str| -> f64 {
            let same = self.transitions.iter().filter(|other| other.from == from);
            same.filter_map(|other| other.probability).sum()
        };
        let all = self.transitions.iter();
        all.map(|own| own.probability.unwrap_or_else(|| 1.0 - given(&own.from)))
            .collect()
    }

    /// Of all layers, by layer.
    pub(crate) fn shares(&self) -> Vec<f64> {
        let count = self.layers.len();
        if let Ok(Some((first, steps))) = self.order() {
            let mut shares = vec![0.0; count];
            let share = 1.0 / (steps.len() + 1) as f64;
            shares[first] += share;
            for t in steps {
                if let Some(to) = self.layer(&self.transitions[t].to) {
                    shares[to] += share;
                }
            }
            return shares;
        }
        // Half of the time nothing happens, so that layers that follow each other in turn have
        // shares too.
        let mut steps = vec![vec![0.0; count]; count];
        for (l, row) in steps.iter_mut().enumerate() {
            row[l] = 0.5;
        }
        for (transition, probability) in self.transitions.iter().zip(self.probabilities()) {
            if let (Some(from), Some(to)) =
                (self.layer(&transition.from), self.layer(&transition.to))
            {
                steps[from][to] += 0.5 * probability;
            }
        }
        for _ in 0..64 {
            steps = (steps.iter())
                .map(|row| {
                    let next = (0..count)
                        .map(|to| (0..count).map(|via| row[via] * steps[via][to]).sum::<f64>());
                    let next: Vec<f64> = next.collect();
                    let sum: f64 = next.iter().sum();
                    next.iter().map(|share| share / sum).collect()
                })
                .collect();
        }
        steps.swap_remove(0)
    }
}

/// The stack of a phase with the values of `params`, and the cell of a layer.
pub fn stack_at<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    [pattern, phase]: [&str; 2],
) -> Result<(Stacked, [f64; 6]), EngineError> {
    in_pattern(patterns.into(), params, pattern, |model, local| {
        model.stack_at(phase, local)
    })
}

/// |F|² per layer of a phase with faults, for the content of a cell of one layer, at points of
/// reciprocal space whose l need not be whole. `count` stands for the number of layers of the phase.
pub fn stack_intensities<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    [pattern, phase]: [&str; 2],
    count: Option<&StackCount>,
    points: &[[f64; 3]],
) -> Result<Vec<f64>, EngineError> {
    in_pattern(patterns.into(), params, pattern, |model, local| {
        model.stack_intensities(phase, local, count, points)
    })
}

/// The layers in this order as a phase without symmetry, with the values of `params`.
pub fn stack_structure<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    [pattern, phase]: [&str; 2],
    order: &StackOrder,
) -> Result<Phase, EngineError> {
    in_pattern(patterns.into(), params, pattern, |model, local| {
        model.stack_structure(phase, local, order)
    })
}

fn in_pattern<T>(
    patterns: Patterns,
    params: &Params,
    pattern: &str,
    of: impl Fn(&Model, &Params) -> Result<T, EngineError>,
) -> Result<T, EngineError> {
    let stack = Stack::new(&patterns, &Reflections::None)?;
    let params = stack.known.resolve(params)?.params;
    let part = stack.parts.iter().find(|part| part.name == pattern);
    let part = part.ok_or_else(|| unsupported(format!("no pattern is named {pattern}")))?;
    of(&part.model, &part.local(&params)?).map_err(|error| part.explain(error))
}

/// SplitMix64: Steele, Lea & Flood, OOPSLA (2014) 453, so that a seed gives the same stack
/// everywhere.
struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn choose(&mut self, weights: &[f64]) -> Option<usize> {
        let mut left = self.next() * weights.iter().sum::<f64>();
        let last = weights.iter().rposition(|weight| *weight > 0.0)?;
        for (i, weight) in weights.iter().enumerate() {
            if *weight > 0.0 && (left < *weight || i == last) {
                return Some(i);
            }
            left -= weight;
        }
        None
    }
}

impl StackModel {
    pub(crate) fn new(
        own: &Stacked,
        phase: &Phase,
        group: &SpaceGroup,
    ) -> Result<Self, EngineError> {
        let refuse = |why: String| Err(unsupported(format!("{}: {why}", phase.name)));
        if own.layers.is_empty() {
            return refuse("a stack needs a layer".into());
        }
        for (l, layer) in own.layers.iter().enumerate() {
            if own.layer(&layer.name) != Some(l) {
                return refuse(format!("two layers are named {}", layer.name));
            }
        }
        for transition in &own.transitions {
            let named = [&transition.from, &transition.to];
            if let Some(name) = named.iter().find(|name| own.layer(name).is_none()) {
                return refuse(format!("no layer of the stack is named {name}"));
            }
        }
        if let Err(why) = own.order() {
            return refuse(why);
        }
        if let Some(texture) = own.texture {
            if texture.axis == TextureAxis::Beam {
                return refuse(
                    "the texture of the layers is about the scattering vector or the spindle"
                        .into(),
                );
            }
            if !(MARCH[0]..=MARCH[1]).contains(&texture.march) {
                return refuse(format!(
                    "a texture of the layers with march = {}; it goes from {} to {}",
                    texture.march, MARCH[0], MARCH[1]
                ));
            }
        }
        let sites = phase.atoms();
        let loose = sites.iter().find(|site| {
            let mut layers = own.layers.iter();
            !layers.any(|layer| layer.atoms.contains(&site.site_id))
        });
        if let Some(site) = loose {
            return refuse(format!("{} is in no layer of the stack", site.site_id));
        }
        let operations = operations(group, &phase.name)?;
        let lengths = phase
            .structure
            .cell
            .geometry()
            .map_err(crate::engine::upstream)?;
        let lengths = crate::engine::displacement::reciprocal_lengths(&lengths);
        let mut contents: Vec<Vec<Image>> = Vec::new();
        let mut layers = Vec::new();
        for (l, layer) in own.layers.iter().enumerate() {
            let same = (own.layers[..l].iter()).position(|other| other.atoms == layer.atoms);
            if let Some(same) = same {
                layers.push(layers[same]);
                continue;
            }
            let mut images = Vec::new();
            for (i, label) in layer.atoms.iter().enumerate() {
                let Some(site) = sites.iter().position(|site| site.site_id == *label) else {
                    return refuse(format!("layer {} has no atom {label} to take", layer.name));
                };
                if layer.atoms[..i].contains(label) {
                    return refuse(format!("layer {} has {label} twice", layer.name));
                }
                let atom = &sites[site];
                let mut places: Vec<[f64; 3]> = Vec::new();
                for &(rotation, translation) in &operations {
                    let place = moved(atom.fractional_xyz, &rotation, translation);
                    if places.iter().any(|other| same_place(*other, place)) {
                        continue;
                    }
                    let mixes = (0..3).flat_map(|i| (0..3).map(move |j| (i, j)));
                    let uneven = mixes
                        .filter(|&(i, j)| rotation[i][j] != 0)
                        .any(|(i, j)| (lengths[i] / lengths[j] - 1.0).abs() > 1.0e-6);
                    if uneven && atom.anisotropic_displacement.is_some() {
                        return refuse(format!(
                            "{label}: anisotropic displacements in a stack are for a symmetry \
                             that exchanges only axes of one length"
                        ));
                    }
                    places.push(place);
                    images.push(Image {
                        site,
                        rotation,
                        translation,
                    });
                }
            }
            layers.push(contents.len());
            contents.push(images);
        }
        Ok(Self { contents, layers })
    }

    /// By atom of the contents, in the order of [`Stacking::contents`].
    pub(crate) fn sites(&self) -> Vec<Vec<usize>> {
        let contents = self.contents.iter();
        contents
            .map(|images| images.iter().map(|image| image.site).collect())
            .collect()
    }

    /// Atoms of a mean layer, by site at full occupancy.
    pub(crate) fn atoms(&self, own: &Stacked, sites: usize) -> Vec<f64> {
        let mut atoms = vec![0.0; sites];
        for (share, content) in own.shares().iter().zip(&self.layers) {
            for image in &self.contents[*content] {
                atoms[image.site] += share;
            }
        }
        atoms
    }

    pub(crate) fn stacking(&self, own: &Stacked, cell: [f64; 6], sites: &Sites) -> Stacking {
        let atom = |image: &Image| Atom {
            xyz: moved(sites.xyz[image.site], &image.rotation, image.translation),
            occupancy: sites.occupancy[image.site],
            thermal: match sites.displacements[image.site] {
                Displacement::Isotropic(u) => Thermal::Isotropic(u),
                Displacement::Anisotropic(tensor) => {
                    let (u, r) = (matrix(tensor), image.rotation.map(|row| row.map(f64::from)));
                    Thermal::Anisotropic(INDICES.map(|(i, j)| {
                        (0..3)
                            .flat_map(|k| (0..3).map(move |l| (k, l)))
                            .map(|(k, l)| r[i][k] * u[k][l] * r[j][l])
                            .sum()
                    }))
                }
            },
        };
        let transition = |given: &StackTransition| Transition {
            from: own.layer(&given.from).unwrap_or_default(),
            to: own.layer(&given.to).unwrap_or_default(),
            probability: given.probability,
            shift: given.shift,
            spread: given.spread,
        };
        Stacking {
            cell,
            contents: (self.contents.iter())
                .map(|images| images.iter().map(atom).collect())
                .collect(),
            layers: self.layers.clone(),
            transitions: own.transitions.iter().map(transition).collect(),
            count: match (&own.count, own.order()) {
                (StackCount::Exactly(count), _) => Count::Exactly(*count),
                (StackCount::Mean(mean), _) => Count::Mean(*mean),
                (_, Ok(Some((first, steps)))) => Count::Given(first, steps),
                _ => Count::Infinite,
            },
            width: own.width,
        }
    }

    /// What the slopes by `columns` are made of: each is the sum over its own of a slope of the
    /// stack times a factor.
    pub(crate) fn wanted(
        &self,
        own: &Stacked,
        columns: &[Column],
    ) -> Vec<(Which, Vec<(usize, f64)>)> {
        let kinds = own.kinds();
        let mut wanted: Vec<(Which, Vec<(usize, f64)>)> = Vec::new();
        let mut add = |which: Which, column: usize, factor: f64| {
            if factor == 0.0 {
                return;
            }
            match wanted.iter_mut().find(|(other, _)| *other == which) {
                Some((_, parts)) => parts.push((column, factor)),
                None => wanted.push((which, vec![(column, factor)])),
            }
        };
        let images = |site: usize| {
            let contents = self.contents.iter().enumerate();
            contents.flat_map(move |(c, images)| {
                let images = images.iter().enumerate();
                images
                    .filter(move |(_, image)| image.site == site)
                    .map(move |(a, image)| (c, a, &image.rotation))
            })
        };
        for (k, &column) in columns.iter().enumerate() {
            match column {
                Column::Cell(i) => add(Which::Cell(i), k, 1.0),
                Column::Own(i) => {
                    let which = match kinds[i] {
                        Kind::Probability(t) => Which::Probability(t),
                        Kind::Shift(t, axis) => Which::Shift(t, axis),
                        Kind::Spread(t, way) => Which::Spread(t, way),
                        Kind::Count => Which::Count,
                        Kind::Width(i) => Which::Width(i),
                        // Of the powder, not of the stack.
                        Kind::March => continue,
                    };
                    add(which, k, 1.0);
                }
                Column::Coordinate(site, axis) => {
                    for (c, a, rotation) in images(site) {
                        for (i, row) in rotation.iter().enumerate() {
                            add(Which::Position(c, a, i), k, f64::from(row[axis]));
                        }
                    }
                }
                Column::Occupancy(site) => {
                    images(site).for_each(|(c, a, _)| add(Which::Occupancy(c, a), k, 1.0));
                }
                Column::Isotropic(site) => {
                    images(site).for_each(|(c, a, _)| add(Which::Displacement(c, a, 0), k, 1.0));
                }
                Column::Tensor(site, component) => {
                    let (m, n) = INDICES[component];
                    for (c, a, r) in images(site) {
                        for (to, (i, j)) in INDICES.into_iter().enumerate() {
                            let mut factor = r[i][m] * r[j][n];
                            if m != n {
                                factor += r[i][n] * r[j][m];
                            }
                            add(Which::Displacement(c, a, to), k, f64::from(factor));
                        }
                    }
                }
            }
        }
        wanted
    }
}

type Operation = ([[i32; 3]; 3], [f64; 3]);

/// The identity first.
fn operations(group: &SpaceGroup, phase: &str) -> Result<Vec<Operation>, EngineError> {
    let mut found = vec![([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3])];
    for operation in group.operations() {
        let rotation = operation.rotation();
        let translation = operation.translation().map(|part| part.as_f64());
        let keeps = rotation[2][..2] == [0, 0] && rotation[0][2] == 0 && rotation[1][2] == 0;
        if !keeps || translation[2] != 0.0 {
            return Err(unsupported(format!(
                "{phase}: the space group of a stack is that of one layer, whose operations turn \
                 no axis of its plane out of it and have no translation along c; take one without \
                 such operations and the atoms of one layer"
            )));
        }
        if (rotation, translation) != found[0] {
            found.push((rotation, translation));
        }
    }
    Ok(found)
}

fn moved(xyz: [f64; 3], rotation: &[[i32; 3]; 3], translation: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| {
        let turned = rotation[i].iter().zip(xyz);
        turned.map(|(r, x)| f64::from(*r) * x).sum::<f64>() + translation[i]
    })
}

fn same_place(a: [f64; 3], b: [f64; 3]) -> bool {
    a.iter().zip(b).all(|(a, b)| {
        let distance = (a - b).rem_euclid(1.0);
        distance.min(1.0 - distance) <= APART
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stack() -> Stacked {
        let link = |from: &str, to: &str, probability| StackTransition {
            from: from.into(),
            to: to.into(),
            probability,
            shift: [0.0, 0.0, 1.0],
            spread: Spread::default(),
        };
        let layer = |name: &str| StackLayer {
            name: name.into(),
            atoms: Vec::new(),
        };
        Stacked {
            layers: ["A", "B", "C"].map(layer).into(),
            transitions: vec![
                link("A", "B", Some(0.7)),
                link("A", "C", None),
                link("B", "A", None),
                link("B", "B", Some(0.4)),
                link("C", "B", None),
            ],
            count: StackCount::Infinite,
            average: None,
            width: None,
            texture: None,
        }
    }

    fn names(steps: &[usize]) -> String {
        let own = stack();
        let first = std::iter::once(&own.transitions[steps[0] - 1].from);
        let rest = steps.iter().map(|t| &own.transitions[t - 1].to);
        first.chain(rest).map(String::as_str).collect()
    }

    #[test]
    fn a_drawn_stack_follows_the_probabilities() {
        let own = stack();
        let mut counts = [0.0; 5];
        for seed in 0..40 {
            for t in own.drawn(5000, seed, &[]).unwrap() {
                counts[t - 1] += 1.0;
            }
        }
        let from_a: f64 = counts[..2].iter().sum();
        let from_b: f64 = counts[2..4].iter().sum();
        // Within four standard deviations of the fraction.
        for (found, wanted, all) in [
            (counts[0] / from_a, 0.7, from_a),
            (counts[3] / from_b, 0.4, from_b),
        ] {
            let sigma = (wanted * (1.0 - wanted) / all).sqrt();
            assert!((found - wanted).abs() < 4.0 * sigma, "{found} {wanted}");
        }
        assert_eq!(own.drawn(50, 3, &[]), own.drawn(50, 3, &[]));
        assert_ne!(own.drawn(50, 3, &[]), own.drawn(50, 4, &[]));
    }

    /// Of A x B, x is B with 0.7 · 0.4 against C with 0.3 · 1.
    #[test]
    fn what_is_held_acts_on_the_layers_before_it() {
        let piece = |from, to, layers: &[&str]| StackPiece {
            from,
            to,
            layers: layers.iter().map(|&name| name.into()).collect(),
        };
        let own = stack();
        let held = [piece(1, 1, &["A"]), piece(3, 6, &["B", "A"])];
        let mut by_b = 0.0;
        for seed in 0..4000 {
            let order = names(&own.drawn(6, seed, &held).unwrap());
            assert_eq!((&order[..1], &order[2..]), ("A", "BABA"));
            by_b += f64::from(u8::from(&order[1..2] == "B")) / 4000.0;
        }
        assert!((by_b - 0.28 / 0.58).abs() < 0.032, "{by_b}");
        for bad in [
            vec![piece(2, 3, &["C", "A"])],
            vec![piece(0, 3, &["A"])],
            vec![piece(2, 7, &["B"])],
            vec![piece(2, 3, &["X"])],
            vec![piece(2, 3, &["B"]), piece(3, 4, &["A"])],
        ] {
            assert!(own.drawn(6, 0, &bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn an_order_is_read_by_layers_or_transitions() {
        let order = |count| stack().with_count(count).order();
        let layers = |names: &str| StackCount::Layers(names.chars().map(String::from).collect());
        assert_eq!(order(layers("ABBAC")), Ok(Some((0, vec![0, 3, 2, 1]))));
        assert_eq!(
            order(StackCount::Transitions(vec![1, 4, 3, 2])),
            order(layers("ABBAC"))
        );
        assert_eq!(order(layers("C")), Ok(Some((2, Vec::new()))));
        for bad in [
            layers(""),
            layers("AA"),
            layers("AX"),
            StackCount::Transitions(vec![1, 1]),
            StackCount::Transitions(vec![0]),
            StackCount::Transitions(vec![6]),
            StackCount::Transitions(Vec::new()),
        ] {
            assert!(order(bad.clone()).is_err(), "{bad:?}");
        }
        let mut own = stack().with_count(layers("ABBAC"));
        assert_eq!(own.shares(), [0.4, 0.4, 0.2]);
        own.transitions.push(own.transitions[3].clone());
        assert!(own.order().unwrap_err().contains("transitions = [1, 2, …]"));
    }
}
