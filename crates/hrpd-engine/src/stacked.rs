//! A stack of layers with faults in the terms of a phase: which of its atoms make up a layer, and
//! how the layers follow each other. The intensity itself is that of [`crate::faults`].

use phasesmith_crystallography::SpaceGroup;
use serde::{Deserialize, Serialize};

use crate::displacement::{Displacement, INDICES, matrix};
use crate::faults::{Atom, Count, Stacking, Thermal, Transition, Which};
use crate::magnetic::AXES;
use crate::terms::Condition;
use crate::{EngineError, Params, Phase, unsupported};

/// Fractional, between two images of one atom.
const APART: f64 = 1.0e-4;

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
    /// Mean square deviation (Å²) from the shift, in the plane of the layers and normal to it.
    #[serde(default, skip_serializing_if = "sharp")]
    pub spread: [f64; 2],
}

/// Layers of a crystal.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StackCount {
    #[default]
    Infinite,
    Exactly(u32),
    /// Of a geometric distribution.
    Mean(f64),
}

fn sharp(spread: &[f64; 2]) -> bool {
    *spread == [0.0; 2]
}

/// What a parameter of a stack is.
#[derive(Clone, Copy, Debug)]
enum Kind {
    Probability(usize),
    Shift(usize, usize),
    Spread(usize, usize),
    Count,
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
            kinds.extend(transition.probability.map(|_| Kind::Probability(t)));
            kinds.extend((0..3).map(|axis| Kind::Shift(t, axis)));
            kinds.extend((0..2).map(|way| Kind::Spread(t, way)));
        }
        if let StackCount::Mean(_) = self.count {
            kinds.push(Kind::Count);
        }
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
                Kind::Spread(t, way) => (
                    format!("stacking_{}_{}", t + 1, ["spread", "spread_normal"][way]),
                    self.transitions[t].spread[way],
                    [0.0, f64::INFINITY],
                ),
                Kind::Count => (
                    "layers".into(),
                    match self.count {
                        StackCount::Mean(mean) => mean,
                        _ => f64::INFINITY,
                    },
                    [1.0, f64::INFINITY],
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
                Kind::Spread(t, way) => self.transitions[t].spread[way] = value,
                Kind::Count => self.count = StackCount::Mean(value),
            }
        }
    }

    /// That the probabilities given for what follows a layer leave none below 0.
    pub(crate) fn conditions(&self, phase: &str) -> Vec<Condition> {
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
            && pairs.all(|(own, other)| {
                (&own.from, &own.to, own.probability.is_some())
                    == (&other.from, &other.to, other.probability.is_some())
            })
            && std::mem::discriminant(&self.count) == std::mem::discriminant(&other.count)
    }

    fn layer(&self, name: &str) -> Option<usize> {
        self.layers.iter().position(|layer| layer.name == name)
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
        let sites = phase.atoms();
        let loose = sites.iter().find(|site| {
            let mut layers = own.layers.iter();
            !layers.any(|layer| layer.atoms.contains(&site.site_id))
        });
        if let Some(site) = loose {
            return refuse(format!("{} is in no layer of the stack", site.site_id));
        }
        let operations = operations(group, &phase.name)?;
        let lengths = phase.structure.cell.geometry().map_err(crate::upstream)?;
        let lengths = crate::displacement::reciprocal_lengths(&lengths);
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
            count: match own.count {
                StackCount::Infinite => Count::Infinite,
                StackCount::Exactly(count) => Count::Exactly(count),
                StackCount::Mean(mean) => Count::Mean(mean),
            },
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
