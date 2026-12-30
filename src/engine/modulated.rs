//! Modulated structure of a phase in terms of the sites of its average one. The intensity itself
//! is that of `crate::magnetic`.

use crate::magnetic;
use magnetic::superspace::{Member, close};
use magnetic::{Complex64, ModulatedParameter, ModulatedPart, Operation, SatelliteNumbers, Term};
use serde::{Deserialize, Serialize};
use std::f64::consts::TAU;

use crate::engine::density::{Density, Multipole, Shape};
use crate::engine::displacement::{COMPONENTS, Displacement, INDICES};
use crate::engine::harmonics::Metric;
use crate::engine::magnetic::{
    AXES, Built, By, Densities, Kind, MagneticFormFactor, MagneticModel, Now, Nuclear, Own,
    SiteNow, Tied, UNBOUNDED, allowed, cells, from_integer, moved, of_crate, refusal, tie,
    wave_ties,
};
use crate::engine::{EngineError, Phase, RayKind, unsupported};

/// Harmonics, or orders of Legendre polynomials, of one atom.
const MOST: usize = 12;
/// Of an atom, the part of the wave that it fills and its displacement parameters along it.
pub(crate) type AlongWave = (f64, Vec<magnetic::Displacement>);

/// Of a crenel, in periods.
const NARROWEST: f64 = 1.0e-3;

/// Waves of position, occupancy, displacement parameters and moment along a phase, whose own atoms
/// are the average structure. With r the average position of an atom, its cell included, x₄ = k·r,
/// and harmonic n is `cosine`·cos(2πn x₄) + `sine`·sin(2πn x₄).
///
/// With `further_waves` k₂ and k₃ there are x₅ = k₂·r and x₆ = k₃·r besides, and harmonic n goes by
/// h₁x₄ + h₂x₅ + h₃x₆ with the numbers at n − 1 of `harmonics`. Waves that the symmetry takes to
/// each other keep to it when they move, and so do the harmonics of an atom that lies on it.
///
/// [`crate::engine::Magnetic`] counts its waves from the cell R of an atom at r = R + x instead: the same
/// moments have `real` + i `imaginary` = (`cosine` + i `sine`)·exp(−2πi k·x) there.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Modulated {
    /// Generators of the superspace group, as `x1,-x2,x3,-x4+1/2` with −1 as a fifth item for time
    /// reversal, centring translations included. Without x₄ they are the space group of the phase.
    #[serde(default)]
    pub operations: Vec<String>,
    /// In reciprocal lattice units.
    pub wave: [f64; 3],
    /// Up to two.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub further_waves: Vec<[f64; 3]>,
    /// By harmonic, one number for each wave. Left out, harmonic n is n times the one wave, or the
    /// first of wave n of several.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub harmonics: Vec<Vec<i32>>,
    /// The only satellites that a pattern has, by their order in each wave vector, with those that
    /// symmetry takes them to. Left out, it has all of the `period`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub satellites: Vec<Vec<i32>>,
    pub period: Period,
    #[serde(default)]
    pub atoms: Vec<ModulatedAtom>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Period {
    /// With satellites up to ± `order`, which is the sum of the orders in each wave, and those that
    /// the symmetry takes them to.
    Incommensurate { order: u32 },
    /// The wave vector is a fraction and stays; x₄ = k·r + `phase`.
    Commensurate { phase: f64 },
}

/// Harmonic n is at n − 1 of each list.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModulatedAtom {
    /// Label of an atom of the phase; one that is not in the list has no waves.
    pub site: String,
    /// Added to the occupancy: `[cosine, sine]`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub occupancy: Vec<[f64; 2]>,
    /// Added to the position, in parts of a, b and c.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub position: Vec<Harmonic>,
    /// Added to the displacement parameters.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub displacement: Vec<DisplacementWave>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub crenel: Option<Crenel>,
    /// Neutrons alone see it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub moment: Option<ModulatedMoment>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Harmonic {
    #[serde(default)]
    pub cosine: [f64; 3],
    #[serde(default)]
    pub sine: [f64; 3],
}

/// Å², one number each for an isotropic atom, u11, u22, u33, u23, u13 and u12 for an anisotropic one.
/// Nothing stands for zeros.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DisplacementWave {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cosine: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sine: Vec<f64>,
}

/// Petříček, van der Lee & Evain, Acta Cryst. A51 (1995) 529: the atom is there for x₄ from `centre`
/// − `width`/2 to `centre` + `width`/2 alone, and its occupancy is that inside. From one end to the
/// other t goes from −1 to 1, and the Legendre polynomial Pₙ(t) is at n − 1 of each list.
/// Where the symmetry of the site moves it, the site is the mean over what its operations make.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Crenel {
    /// What stands in place of x₄: with several waves a number for each, one of them 1 or −1.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub along: Vec<i32>,
    pub centre: f64,
    /// In periods, up to 1.
    pub width: f64,
    /// Added to the position, in parts of a, b and c.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub position: Vec<[f64; 3]>,
    /// Added to the displacement parameters, as in [`DisplacementWave`].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub displacement: Vec<Vec<f64>>,
}

/// μ_B along unit vectors parallel to a, b and c.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModulatedMoment {
    pub form_factor: MagneticFormFactor,
    /// As in [`crate::engine::MagneticAtom`]; the same at every x₄.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub multipoles: Vec<Multipole>,
    #[serde(default)]
    pub mean: [f64; 3],
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub waves: Vec<Harmonic>,
}

fn three(own: &[i32]) -> [i32; 3] {
    std::array::from_fn(|i| own.get(i).copied().unwrap_or(0))
}

impl Modulated {
    /// The labels of the sites with moments.
    pub(crate) fn carriers(&self) -> Vec<&str> {
        let atoms = self.atoms.iter().filter(|atom| atom.moment.is_some());
        atoms.map(|atom| atom.site.as_str()).collect()
    }

    /// The same but for the values that a refinement moves.
    pub(crate) fn same_structure(&self, other: &Self) -> bool {
        let still = |modulated: &Self| {
            let mut still = modulated.clone();
            if matches!(still.period, Period::Incommensurate { .. }) {
                still.wave = [0.0; 3];
                still.further_waves.fill([0.0; 3]);
            }
            for (_, _, value) in still.values() {
                *value = 0.0;
            }
            still
        };
        still(self) == still(other)
    }

    /// All wave vectors.
    pub fn waves(&self) -> impl Iterator<Item = [f64; 3]> + '_ {
        std::iter::once(self.wave).chain(self.further_waves.iter().copied())
    }

    /// Of the satellites. Those of a commensurate structure have the lowest of the orders that fall
    /// on their place, which is at most half the period of the wave.
    pub fn numbers(&self) -> SatelliteNumbers {
        // Operations that cannot be read are refused where the structure is made.
        let operations = self.operations.iter().map(|text| Operation::parse(text));
        let operations: Vec<_> = operations.flatten().collect();
        let all = SatelliteNumbers::new(&operations, self.waves().count(), self.highest_order());
        let chosen: Vec<[i32; 3]> = self.satellites.iter().map(|own| three(own)).collect();
        // Another refusal of there.
        all.clone().choose(&chosen).unwrap_or(all)
    }

    /// How often each wave is in harmonic `place` + 1.
    pub fn harmonic(&self, place: usize) -> [i32; 3] {
        match (self.harmonics.get(place), self.further_waves.is_empty()) {
            (Some(own), _) => three(own),
            (None, true) => [place as i32 + 1, 0, 0],
            (None, false) => std::array::from_fn(|i| i32::from(i == place)),
        }
    }

    /// The number of the satellite with twice the orders of another, if there is one.
    pub(crate) fn twice(&self, number: i32) -> Option<i32> {
        if matches!(self.period, Period::Commensurate { .. }) {
            return Some(2 * number);
        }
        let numbers = self.numbers();
        let twice = numbers.number(numbers.orders(number)?.map(|m| 2 * m))?;
        (twice.unsigned_abs() as usize <= numbers.count()).then_some(twice)
    }

    fn highest_order(&self) -> u32 {
        match self.period {
            Period::Incommensurate { order } => order,
            Period::Commensurate { .. } => {
                // With the tolerances by which `crate::magnetic` finds the fractions.
                let wave = self.wave.map(|c| {
                    let nearest = (24.0 * c).round() / 24.0;
                    if (c - nearest).abs() < 5.0e-4 {
                        nearest
                    } else {
                        c
                    }
                });
                let is_period = |n: &usize| {
                    let n = *n as f64;
                    (wave.iter()).all(|c| ((c * n).round() / n - c).abs() < 1.0e-6)
                };
                (1..=1000)
                    .find(is_period)
                    .map_or(0, |period| period as u32 / 2)
            }
        }
    }

    /// At the cell and atoms of `phase`, for neutrons: with the moments.
    pub fn structure(&self, phase: &Phase) -> Result<magnetic::ModulatedStructure, EngineError> {
        let model = ModulatedModel::new(self, &phase.nuclear()?, true)?;
        let own: Vec<f64> = model.own.iter().map(|own| own.default).collect();
        model.built(phase.cell(), &phase.nuclear()?.sites, &own)
    }

    /// Where in 0 to 1 a crenel of an atom, with this [`Crenel::along`], has its centre when the
    /// symmetry of the site leaves it in its place; `None`: anywhere.
    pub fn crenel_centres(
        &self,
        phase: &Phase,
        site: &str,
        along: &[i32],
    ) -> Result<Option<Vec<f64>>, EngineError> {
        let waves: Vec<[f64; 3]> = self.waves().collect();
        let along = combination(site, along, waves.len())?;
        let nuclear = phase.nuclear()?;
        let bare = Self {
            atoms: Vec::new(),
            ..self.clone()
        };
        ModulatedModel::new(&bare, &nuclear, false)?;
        let place = nuclear.labels.iter().position(|label| *label == site);
        let place = place.ok_or_else(|| unsupported(format!("{site}: no such atom")))?;
        let position = nuclear.sites[place].position;
        let generators = self.operations.iter().map(|text| Operation::parse(text));
        let generators = generators.collect::<Result<Vec<_>, _>>().map_err(refusal)?;
        let members = close(&generators, &waves).map_err(refusal)?;
        let keepers: Vec<&Member> = members.iter().filter(|m| keeps(m, position)).collect();
        Ok(centres(&keepers, position, along))
    }

    /// Every coefficient with the place of its atom in the list and what it is.
    fn values(&mut self) -> Vec<(usize, ModulatedPart, &mut f64)> {
        const TERMS: [Term; 2] = [Term::Cosine, Term::Sine];
        let moves = matches!(self.period, Period::Incommensurate { .. });
        let mut all = Vec::new();
        for (a, atom) in self.atoms.iter_mut().enumerate() {
            for (harmonic, pair) in atom.occupancy.iter_mut().enumerate() {
                let pair = TERMS.into_iter().zip(pair);
                all.extend(pair.map(|(term, v)| (a, ModulatedPart::Filling { harmonic, term }, v)));
            }
            for (harmonic, wave) in atom.position.iter_mut().enumerate() {
                for (term, vector) in TERMS.into_iter().zip([&mut wave.cosine, &mut wave.sine]) {
                    all.extend(vector.iter_mut().enumerate().map(|(axis, v)| {
                        let part = ModulatedPart::Shift {
                            harmonic,
                            term,
                            axis,
                        };
                        (a, part, v)
                    }));
                }
            }
            for (harmonic, wave) in atom.displacement.iter_mut().enumerate() {
                let count = wave.cosine.len().max(wave.sine.len());
                for (term, list) in TERMS.into_iter().zip([&mut wave.cosine, &mut wave.sine]) {
                    list.resize(count, 0.0);
                    all.extend(list.iter_mut().enumerate().map(|(component, v)| {
                        let part = ModulatedPart::Vibration {
                            harmonic,
                            term,
                            component,
                        };
                        (a, part, v)
                    }));
                }
            }
            if let Some(crenel) = &mut atom.crenel {
                if moves {
                    all.push((a, ModulatedPart::Centre, &mut crenel.centre));
                    all.push((a, ModulatedPart::Width, &mut crenel.width));
                }
                for (order, vector) in crenel.position.iter_mut().enumerate() {
                    let parts = vector.iter_mut().enumerate();
                    all.extend(
                        parts.map(|(axis, v)| (a, ModulatedPart::WindowShift { order, axis }, v)),
                    );
                }
                for (order, list) in crenel.displacement.iter_mut().enumerate() {
                    all.extend(list.iter_mut().enumerate().map(|(component, v)| {
                        (a, ModulatedPart::WindowVibration { order, component }, v)
                    }));
                }
            }
            if let Some(moment) = &mut atom.moment {
                let mean = moment.mean.iter_mut().enumerate();
                all.extend(mean.map(|(axis, v)| (a, ModulatedPart::MeanMoment(axis), v)));
                for (harmonic, wave) in moment.waves.iter_mut().enumerate() {
                    for (term, vector) in TERMS.into_iter().zip([&mut wave.cosine, &mut wave.sine])
                    {
                        all.extend(vector.iter_mut().enumerate().map(|(axis, v)| {
                            let part = ModulatedPart::Moment {
                                harmonic,
                                term,
                                axis,
                            };
                            (a, part, v)
                        }));
                    }
                }
            }
        }
        all
    }
}

fn keeps(member: &Member, position: [f64; 3]) -> bool {
    let to = moved(&member.rotation, member.translation, position);
    cells(to, position).is_some()
}

fn along(index: [i32; 3], v: [f64; 3]) -> f64 {
    (0..3).map(|i| f64::from(index[i]) * v[i]).sum()
}

/// The rows that the harmonics of an orbit have to be orthogonal to: of each its N components,
/// cosines before sines. `turn` is what an operation makes of the components, without the wave.
fn wave_rows<const N: usize>(
    model: &magnetic::ModulatedModel,
    keepers: &[&Member],
    orbit: &[usize],
    position: [f64; 3],
    turn: impl Fn(&Member, usize, usize) -> f64,
) -> Vec<Vec<f64>> {
    let mut rows = Vec::new();
    for member in keepers {
        let shift = member.delay(position);
        let column = |c: usize| {
            let (own, unit) = (c / (2 * N), [Complex64::ONE, Complex64::I][c % (2 * N) / N]);
            let turned = (0..N).map(|i| unit * turn(member, i, c % N));
            let (place, image) = member.wave(model, orbit[own], shift, turned);
            let mut made = vec![Complex64::ZERO; N * orbit.len()];
            let to = (orbit.iter().position(|n| *n == place)).expect("an orbit is closed");
            made[N * to..][..N].copy_from_slice(&image);
            made[N * own + c % N] -= unit;
            made
        };
        let columns: Vec<_> = (0..2 * N * orbit.len()).map(column).collect();
        for i in 0..N * orbit.len() {
            rows.push(columns.iter().map(|c| c[i].re).collect());
            rows.push(columns.iter().map(|c| c[i].im).collect());
        }
    }
    rows
}

/// The rows that what is the same at all x₄ has to be orthogonal to. `turn` is what an operation
/// makes of it.
fn still_rows(
    keepers: &[&Member],
    width: usize,
    turn: impl Fn(&Member, usize, usize) -> f64,
) -> Vec<Vec<f64>> {
    let mut rows = Vec::new();
    for member in keepers {
        for i in 0..width {
            let row = (0..width).map(|j| turn(member, i, j) - f64::from(u8::from(i == j)));
            rows.push(row.collect());
        }
    }
    rows
}

/// The harmonics of an atom, by place, with those together that the operations keeping it take to
/// each other.
fn orbits(
    model: &magnetic::ModulatedModel,
    keepers: &[&Member],
    count: usize,
    what: &str,
) -> Result<Vec<Vec<usize>>, EngineError> {
    let mut all: Vec<Vec<usize>> = Vec::new();
    for first in 0..count {
        if all.iter().flatten().any(|own| *own == first) {
            continue;
        }
        let from = model.combination(first);
        let mut own = vec![first];
        for member in keepers {
            let (place, _) = (model.place(member.image(from)))
                .expect("the list holds the images of its combinations");
            if place >= count {
                return Err(unsupported(format!(
                    "{what}: the symmetry of its site takes harmonic {} to harmonic {}; give both",
                    first + 1,
                    place + 1
                )));
            }
            if !own.contains(&place) {
                own.push(place);
            }
        }
        own.sort_unstable();
        all.push(own);
    }
    Ok(all)
}

/// Of x₄, x₅ and x₆ in a [`Crenel`].
fn combination(site: &str, along: &[i32], waves: usize) -> Result<[i32; 3], EngineError> {
    match along {
        [] => Ok([1, 0, 0]),
        own if own.len() == waves && own.iter().any(|n| n.abs() == 1) => Ok(three(own)),
        own => Err(unsupported(format!(
            "modulated atom {site}: a crenel along {own:?}; it needs one number for each of the \
             {waves} waves, one of them 1 or -1"
        ))),
    }
}

/// 1 if an operation takes the combination of a crenel to itself, −1 if to its opposite.
fn sense(member: &Member, along: [i32; 3]) -> Option<i32> {
    let image = member.image(along);
    let is = |sign: &i32| image == along.map(|n| sign * n);
    [1, -1].into_iter().find(is)
}

/// Whether an operation that keeps the site leaves a crenel in its place.
fn is_still(member: &Member, position: [f64; 3], along: [i32; 3], centre: f64) -> bool {
    sense(member, along).is_some_and(|sense| {
        let moved = delay(member, position, along) + f64::from(sense) * centre;
        from_integer(moved - centre) < 1.0e-3
    })
}

fn delay(member: &Member, position: [f64; 3], along: [i32; 3]) -> f64 {
    self::along(along, member.delay(position))
}

/// Where in 0 to 1 every operation that keeps a site leaves a crenel in its place; `None`: anywhere.
fn centres(keepers: &[&Member], position: [f64; 3], along: [i32; 3]) -> Option<Vec<f64>> {
    let still = |centre: &f64| {
        keepers
            .iter()
            .all(|m| is_still(m, position, along, *centre))
    };
    match keepers.iter().find(|m| sense(m, along) == Some(-1)) {
        Some(turned) => {
            let both = [0.0, 0.5]
                .map(|half| (0.5 * delay(turned, position, along) + half).rem_euclid(1.0));
            Some(both.into_iter().filter(still).collect())
        }
        None if still(&0.0) => None,
        None => Some(Vec::new()),
    }
}

/// With its slopes by the parameters of the waves, the cell and the average position.
pub(crate) struct MomentSize {
    pub(crate) size: f64,
    pub(crate) by_own: Vec<f64>,
    pub(crate) by_cell: [f64; 6],
    pub(crate) by_position: [f64; 3],
}

/// Means of exp(2πi·m·x) over the values that x₄, x₅ and x₆ have where an atom is.
enum Means {
    Everywhere,
    Within {
        centre: f64,
        width: f64,
    },
    /// With weights that add up to 1.
    At(Vec<(f64, f64)>),
}

impl Means {
    /// `None` for an atom that is nowhere.
    fn new(start: f64, period: Option<i32>, window: Option<&magnetic::Window>) -> Option<Self> {
        let Some(period) = period else {
            return Some(window.map_or(Self::Everywhere, |window| Self::Within {
                centre: window.centre,
                width: window.width,
            }));
        };
        let share = |x: f64| {
            window.map_or(1.0, |window| {
                let away = x - window.centre;
                let nearest = away - away.round();
                let turns = [-1.0, 0.0, 1.0].iter();
                let shares = turns.map(|turn| {
                    let outside = (nearest + turn).abs() - 0.5 * window.width;
                    match outside.abs() < 1.0e-9 {
                        true => 0.5,
                        false => f64::from(u8::from(outside < 0.0)),
                    }
                });
                shares.sum::<f64>()
            })
        };
        let places = (0..period).map(|n| start + f64::from(n) / f64::from(period));
        let mut places: Vec<_> = places.map(|x| (x, share(x))).collect();
        let whole: f64 = places.iter().map(|place| place.1).sum();
        places.iter_mut().for_each(|place| place.1 /= whole);
        (whole > 0.0).then_some(Self::At(places))
    }

    /// With the slopes by a move of all values and by the width.
    fn at(&self, m: [i32; 3]) -> [Complex64; 3] {
        let zero = Complex64::ZERO;
        if m == [0; 3] {
            return [Complex64::ONE, zero, zero];
        }
        let turn = TAU * f64::from(m[0]);
        let moved = Complex64::I * turn;
        match self {
            Self::Everywhere => [zero; 3],
            Self::Within { centre, width } => {
                let half = 0.5 * turn * width;
                let there = Complex64::cis(turn * centre);
                let mean = there * half.sin() / half;
                [mean, moved * mean, (there * half.cos() - mean) / *width]
            }
            Self::At(places) => {
                let mean = places.iter().map(|(x, w)| w * Complex64::cis(turn * x));
                let mean: Complex64 = mean.sum();
                [mean, moved * mean, zero]
            }
        }
    }
}

#[derive(Clone)]
pub(crate) struct ModulatedModel {
    pub(crate) own: Vec<Own>,
    /// As given, with an atom for every site of the phase.
    template: magnetic::ModulatedModel,
    /// Three for each wave.
    wave: Vec<Tied>,
    numbers: SatelliteNumbers,
    /// Of the coefficients in the order of [`Modulated::values`]; the site is that of the phase.
    raw: Vec<(usize, ModulatedPart, Tied)>,
    /// By site, for each harmonic and operation that keeps it: how a move of the site turns the
    /// harmonic against its image.
    turning: Vec<Vec<[i32; 3]>>,
    /// By site.
    shapes: Vec<Option<Shape>>,
}

impl ModulatedModel {
    /// Without `moments` nothing is left of them, as X-rays have it.
    pub(crate) fn new(
        spec: &Modulated,
        nuclear: &Nuclear,
        moments: bool,
    ) -> Result<Self, EngineError> {
        let generators: Vec<Operation> = (spec.operations.iter())
            .map(|text| Operation::parse(text).map_err(refusal))
            .collect::<Result<_, _>>()?;
        let given: Vec<[f64; 3]> = spec.waves().collect();
        if !given.iter().flatten().all(|v| v.is_finite()) {
            return Err(unsupported("a wave vector without numbers".into()));
        }
        let period = match spec.period {
            Period::Incommensurate { order } => magnetic::Period::Incommensurate { order },
            Period::Commensurate { phase } if phase.is_finite() => {
                magnetic::Period::Commensurate { phase }
            }
            Period::Commensurate { .. } => {
                return Err(unsupported("a phase that is not a number".into()));
            }
        };
        if spec.harmonics.iter().any(|own| own.len() != given.len()) {
            return Err(unsupported(format!(
                "a harmonic of a modulated structure needs one number for each of its {} waves",
                given.len()
            )));
        }
        if spec.satellites.iter().any(|own| own.len() != given.len()) {
            return Err(unsupported(format!(
                "a satellite of a modulated structure needs one order for each of its {} waves",
                given.len()
            )));
        }
        let unit = |wave: usize| std::array::from_fn(|i| i32::from(i == wave));
        let harmonics = match (spec.harmonics.is_empty(), given.len()) {
            (true, 1) => Vec::new(),
            (true, count) => (0..count).map(unit).collect(),
            (false, _) => (spec.harmonics.iter()).map(|own| three(own)).collect(),
        };
        let mut template = magnetic::ModulatedModel {
            cell: nuclear.cell,
            operations: generators,
            waves: given.clone(),
            harmonics,
            satellites: spec.satellites.iter().map(|own| three(own)).collect(),
            period,
            atoms: Vec::new(),
        };
        // Refuses what does not close or does not keep the wave.
        let bare = magnetic::ModulatedStructure::new(template.clone()).map_err(refusal)?;
        let members = close(&template.operations, &given).map_err(refusal)?;
        check_group(&members, nuclear)?;

        let mut model = Self {
            own: Vec::new(),
            template: template.clone(),
            wave: Vec::new(),
            numbers: bare.numbers().clone(),
            raw: Vec::new(),
            turning: Vec::new(),
            shapes: vec![None; nuclear.sites.len()],
        };
        let turns: Vec<_> = members.iter().map(|m| (m.rotation, m.waves)).collect();
        let still = matches!(spec.period, Period::Commensurate { .. });
        model.wave = wave_ties(&mut model.own, &given, &turns, still, 0);

        template.atoms = (nuclear.sites.iter())
            .map(|site| magnetic::ModulatedAtom {
                position: site.position,
                occupancy: site.occupancy,
                displacement: of_crate(site.displacement),
                fillings: Vec::new(),
                shifts: Vec::new(),
                vibrations: Vec::new(),
                window: None,
                magnetism: None,
            })
            .collect();
        let mut places = Vec::new();
        for atom in &spec.atoms {
            let named = nuclear.labels.iter().position(|label| *label == atom.site);
            let site = named.ok_or_else(|| {
                unsupported(format!(
                    "modulated atom {}: the phase has no such atom",
                    atom.site
                ))
            })?;
            if places.contains(&site) {
                return Err(unsupported(format!(
                    "modulated atom {}: it is in the list twice",
                    atom.site
                )));
            }
            places.push(site);
            let waves = atom.moment.iter().map(|moment| moment.waves.len());
            let own = [
                atom.occupancy.len(),
                atom.position.len(),
                atom.displacement.len(),
            ];
            let crenel = atom.crenel.iter();
            let orders = crenel.flat_map(|c| [c.position.len(), c.displacement.len()]);
            let most = waves.chain(own).max().unwrap_or(0);
            if most.max(orders.max().unwrap_or(0)) > MOST {
                return Err(unsupported(format!(
                    "modulated atom {}: more than {MOST} harmonics",
                    atom.site
                )));
            }
            let known = template.harmonics.len();
            if known > 0 && most > known {
                return Err(unsupported(format!(
                    "modulated atom {}: {most} harmonics, but the list of them has {known}",
                    atom.site
                )));
            }
            let made = &mut template.atoms[site];
            made.fillings = vec![[0.0; 2]; atom.occupancy.len()];
            made.shifts = vec![magnetic::Harmonic::default(); atom.position.len()];
            made.vibrations = vec![magnetic::Vibration::default(); atom.displacement.len()];
            if let Some(crenel) = &atom.crenel {
                made.window = Some(magnetic::Window {
                    along: combination(&atom.site, &crenel.along, given.len())?,
                    centre: crenel.centre,
                    width: crenel.width,
                    shifts: vec![[0.0; 3]; crenel.position.len()],
                    vibrations: vec![[0.0; 6]; crenel.displacement.len()],
                });
            }
            if let (true, Some(moment)) = (moments, &atom.moment) {
                made.magnetism = Some(magnetic::Magnetism {
                    form_factor: moment.form_factor.plain()?,
                    mean: [0.0; 3],
                    waves: vec![magnetic::Harmonic::default(); moment.waves.len()],
                });
            }
        }
        model.template = template;
        model.turning = vec![Vec::new(); nuclear.sites.len()];
        for (atom, &site) in spec.atoms.iter().zip(&places) {
            let position = nuclear.sites[site].position;
            let keepers: Vec<&Member> = members.iter().filter(|m| keeps(m, position)).collect();
            model.turning[site] = model.turning(site, &keepers);
            model.add_atom(atom, site, nuclear, &keepers, moments)?;
            if let (true, Some(moment)) = (moments, &atom.moment) {
                model.shapes[site] = Shape::new(
                    &atom.site.replace('/', "_"),
                    &moment.form_factor.curve,
                    &moment.multipoles,
                    &nuclear.keepers(site),
                    nuclear.cell,
                    &mut model.own,
                )?;
            }
        }
        Ok(model)
    }

    fn turning(&self, site: usize, keepers: &[&Member]) -> Vec<[i32; 3]> {
        let atom = &self.template.atoms[site];
        let mut own = self.template.combinations(atom);
        own.extend(atom.window.as_ref().map(|window| window.along));
        let turned = own.iter().flat_map(|&harmonic| {
            keepers.iter().map(move |member| {
                let image = member.image(harmonic);
                std::array::from_fn(|i| (0..3).map(|w| image[w] * member.index[w][i]).sum())
            })
        });
        turned.filter(|own| *own != [0; 3]).collect()
    }

    /// Ties every coefficient of an atom to what the operations that keep it leave free.
    fn add_atom(
        &mut self,
        atom: &ModulatedAtom,
        site: usize,
        nuclear: &Nuclear,
        keepers: &[&Member],
        moments: bool,
    ) -> Result<(), EngineError> {
        // Every harmonic of an orbit, the cosine before the sine.
        let each = |orbit: &[usize]| {
            let terms = [(Term::Cosine, "c"), (Term::Sine, "s")];
            let parts = |&n: &usize| terms.map(|(term, letter)| (n, term, letter));
            orbit.iter().flat_map(parts).collect::<Vec<_>>().into_iter()
        };
        let coefficients = |waves: &[Harmonic], orbit: &[usize]| -> Vec<f64> {
            let own = |&n: &usize| [waves[n].cosine, waves[n].sine].concat();
            orbit.iter().flat_map(own).collect()
        };
        let position = nuclear.sites[site].position;
        let what = format!("modulated atom {}", atom.site);
        let prefix = atom.site.replace('/', "_");
        let polar = |m: &Member, i: usize, j: usize| f64::from(m.rotation[i][j]);
        let axial = |m: &Member, i: usize, j: usize| m.moment_sign() * polar(m, i, j);
        let window = self.template.atoms[site].window.as_ref();
        let along = window.map_or([1, 0, 0], |window| window.along);
        if let Some(crenel) = &atom.crenel {
            let is_fixed = keepers.iter().any(|m| {
                sense(m, along) == Some(-1) && is_still(m, position, along, crenel.centre)
            });
            self.add_window(crenel, site, is_fixed, &prefix)?;
        }
        let mut add = |parts: Vec<(ModulatedPart, String)>,
                       given: &[f64],
                       rows: Vec<Vec<f64>>,
                       seen: bool| {
            let directions = allowed(rows, given.len());
            let (parts, names): (Vec<_>, Vec<_>) = parts.into_iter().unzip();
            let mut unseen = Vec::new();
            let own = if seen { &mut self.own } else { &mut unseen };
            let tied = tie(own, &what, names, given, &directions)?;
            if seen {
                let tied = parts.into_iter().zip(tied);
                self.raw.extend(tied.map(|(part, tied)| (site, part, tied)));
            }
            Ok::<_, EngineError>(())
        };
        let template = &self.template;
        let orbits = |count| orbits(template, keepers, count, &what);
        for orbit in orbits(atom.occupancy.len())? {
            let parts = each(&orbit).map(|(harmonic, term, letter)| {
                let name = format!("{prefix}/occ_{letter}{}", harmonic + 1);
                (ModulatedPart::Filling { harmonic, term }, name)
            });
            let given: Vec<f64> = orbit.iter().flat_map(|&n| atom.occupancy[n]).collect();
            let rows = wave_rows::<1>(template, keepers, &orbit, position, |_, _, _| 1.0);
            add(parts.collect(), &given, rows, true)?;
        }
        for orbit in orbits(atom.position.len())? {
            let parts = each(&orbit).flat_map(|(harmonic, term, letter)| {
                let name = move |axis| format!("{}_{letter}{}", AXES[axis], harmonic + 1);
                (0..3).map(move |axis| {
                    let part = ModulatedPart::Shift {
                        harmonic,
                        term,
                        axis,
                    };
                    (part, name(axis))
                })
            });
            let parts = parts.map(|(part, name)| (part, format!("{prefix}/{name}")));
            let rows = wave_rows::<3>(template, keepers, &orbit, position, polar);
            let given = coefficients(&atom.position, &orbit);
            add(parts.collect(), &given, rows, true)?;
        }
        let names: &[&str] = match nuclear.sites[site].displacement {
            Displacement::Isotropic(_) => &["uiso"],
            Displacement::Anisotropic(_) => &COMPONENTS,
        };
        let complete = |given: &[f64]| match given.len() == names.len() {
            true => Ok(()),
            false => Err(unsupported(format!(
                "{what}: a wave of its displacement parameters needs {} numbers ({}), not {}",
                names.len(),
                names.join(", "),
                given.len()
            ))),
        };
        let edges: [f64; 3] = std::array::from_fn(|i| {
            let unit = std::array::from_fn(|j| f64::from(u8::from(i == j)));
            Metric::new(nuclear.cell).q_squared(unit).0.sqrt()
        });
        // What it makes of component b in component a.
        let tensor = |m: &Member, a: usize, b: usize| {
            let r = |i: usize, j: usize| f64::from(m.rotation[i][j]) * edges[j] / edges[i];
            let ((i, j), (k, l)) = (INDICES[a], INDICES[b]);
            let other = if k == l { 0.0 } else { r(i, l) * r(j, k) };
            r(i, k) * r(j, l) + other
        };
        let first = |_: &Member, _: usize, _: usize| 1.0;
        for orbit in orbits(atom.displacement.len())? {
            let mut given = Vec::new();
            for &harmonic in &orbit {
                let wave = &atom.displacement[harmonic];
                for own in [&wave.cosine, &wave.sine] {
                    if own.is_empty() {
                        given.resize(given.len() + names.len(), 0.0);
                    } else {
                        complete(own)?;
                        given.extend(own);
                    }
                }
            }
            let parts = each(&orbit).flat_map(|(harmonic, term, letter)| {
                let prefix = &prefix;
                (names.iter().enumerate()).map(move |(component, name)| {
                    let part = ModulatedPart::Vibration {
                        harmonic,
                        term,
                        component,
                    };
                    (part, format!("{prefix}/{name}_{letter}{}", harmonic + 1))
                })
            });
            let rows = match names.len() {
                1 => wave_rows::<1>(template, keepers, &orbit, position, first),
                _ => wave_rows::<6>(template, keepers, &orbit, position, tensor),
            };
            add(parts.collect(), &given, rows, true)?;
        }
        if let Some(crenel) = &atom.crenel {
            // What moves the crenel makes the inside of another one from this.
            let still = keepers.iter().copied();
            let still: Vec<_> = still
                .filter(|m| is_still(m, position, along, crenel.centre))
                .collect();
            // Order n of the polynomials goes with (−1)ⁿ where x₄ is turned round.
            let sign = |m: &Member, order: usize| match sense(m, along) == Some(-1)
                && order.is_multiple_of(2)
            {
                true => -1.0,
                false => 1.0,
            };
            for (order, given) in crenel.position.iter().enumerate() {
                let parts = (0..3).map(|axis| {
                    let name = format!("{prefix}/{}_l{}", AXES[axis], order + 1);
                    (ModulatedPart::WindowShift { order, axis }, name)
                });
                let rows = still_rows(&still, 3, |m, i, j| sign(m, order) * polar(m, i, j));
                add(parts.collect(), given, rows, true)?;
            }
            for (order, given) in crenel.displacement.iter().enumerate() {
                complete(given)?;
                let parts = names.iter().enumerate().map(|(component, name)| {
                    let part = ModulatedPart::WindowVibration { order, component };
                    (part, format!("{prefix}/{name}_l{}", order + 1))
                });
                let rows = match names.len() {
                    1 => still_rows(&still, 1, |m, _, _| sign(m, order)),
                    _ => still_rows(&still, 6, |m, i, j| sign(m, order) * tensor(m, i, j)),
                };
                add(parts.collect(), given, rows, true)?;
            }
        }
        let Some(moment) = &atom.moment else {
            return Ok(());
        };
        let parts = (0..3).map(|axis| {
            let name = format!("{prefix}/m{}", AXES[axis]);
            (ModulatedPart::MeanMoment(axis), name)
        });
        let rows = still_rows(keepers, 3, axial);
        add(parts.collect(), &moment.mean, rows, moments)?;
        for orbit in orbits(moment.waves.len())? {
            let parts = each(&orbit).flat_map(|(harmonic, term, letter)| {
                let name = move |axis| format!("m{}_{letter}{}", AXES[axis], harmonic + 1);
                (0..3).map(move |axis| {
                    let part = ModulatedPart::Moment {
                        harmonic,
                        term,
                        axis,
                    };
                    (part, name(axis))
                })
            });
            let parts = parts.map(|(part, name)| (part, format!("{prefix}/{name}")));
            let rows = wave_rows::<3>(template, keepers, &orbit, position, axial);
            let given = coefficients(&moment.waves, &orbit);
            add(parts.collect(), &given, rows, moments)?;
        }
        Ok(())
    }

    /// The ends of the window of a commensurate structure stay: it changes by jumps with them. A
    /// centre on which the symmetry turns x₄ round is fixed: a step to either side gives the same.
    fn add_window(
        &mut self,
        crenel: &Crenel,
        site: usize,
        is_fixed: bool,
        prefix: &str,
    ) -> Result<(), EngineError> {
        let Crenel { centre, width, .. } = *crenel;
        if !(centre.is_finite() && (NARROWEST..=1.0).contains(&width)) {
            return Err(unsupported(format!(
                "modulated atom {prefix}: a crenel needs a centre and a width from {NARROWEST} to 1"
            )));
        }
        if matches!(self.template.period, magnetic::Period::Commensurate { .. }) {
            return Ok(());
        }
        let ends = [
            (ModulatedPart::Centre, "centre", centre, UNBOUNDED, is_fixed),
            (
                ModulatedPart::Width,
                "width",
                width,
                [NARROWEST, 1.0],
                false,
            ),
        ];
        for (part, name, default, limits, is_fixed) in ends {
            let name = format!("{prefix}/crenel_{name}");
            let mut tied = Tied {
                name: name.clone(),
                reference: default,
                by: Vec::new(),
            };
            if !is_fixed {
                tied.reference = 0.0;
                tied.by.push((self.own.len(), 1.0));
                self.own.push(Own {
                    name,
                    default,
                    kind: Kind::Coefficient,
                    limits,
                });
            }
            self.raw.push((site, part, tied));
        }
        Ok(())
    }

    pub(crate) fn has(&self, satellite: i32) -> bool {
        self.numbers.orders(satellite).is_some()
    }

    /// Itself and what the symmetry takes to it.
    pub fn equivalent(&self, satellite: i32) -> Vec<i32> {
        self.numbers.equivalent(satellite)
    }

    /// Whether a move of the site turns the waves that its symmetry allows. The coefficients would
    /// then not keep their directions, so that the coordinate is held.
    pub(crate) fn holds(&self, site: usize, direction: [f64; 3]) -> bool {
        (self.turning[site].iter()).any(|&index| along(index, direction).abs() > 1.0e-9)
    }

    fn waves_at(&self, own: &[f64]) -> impl Iterator<Item = [f64; 3]> {
        let three = |tied: &[Tied]| std::array::from_fn(|i| tied[i].at(own));
        self.wave.chunks(3).map(three)
    }

    fn built(
        &self,
        cell: [f64; 6],
        sites: &[SiteNow],
        own: &[f64],
    ) -> Result<magnetic::ModulatedStructure, EngineError> {
        let mut model = self.template.clone();
        model.cell = cell;
        model.waves = self.waves_at(own).collect();
        for (atom, site) in model.atoms.iter_mut().zip(sites) {
            atom.position = site.position;
            atom.occupancy = site.occupancy;
            atom.displacement = of_crate(site.displacement);
        }
        for (site, atom) in model.atoms.iter_mut().enumerate() {
            self.put(site, atom, own);
        }
        magnetic::ModulatedStructure::new(model).map_err(refusal)
    }

    /// Gives the atom of a site the coefficients of its waves.
    pub(crate) fn put(&self, site: usize, atom: &mut magnetic::ModulatedAtom, own: &[f64]) {
        for (_, part, tied) in self.raw.iter().filter(|raw| raw.0 == site) {
            *coefficient(atom, *part) = tied.at(own);
        }
    }

    /// Size of the moment of a site in μ_B: the root of its mean square over the values of x₄ where
    /// the atom is.
    pub(crate) fn size(
        &self,
        site: usize,
        cell: [f64; 6],
        position: [f64; 3],
        own: &[f64],
    ) -> Result<MomentSize, EngineError> {
        let mut atom = self.template.atoms[site].clone();
        self.put(site, &mut atom, own);
        let exact = magnetic::ModulatedStructure::new(self.template.clone()).map_err(refusal)?;
        let wave = exact.model().waves[0];
        let start = match self.template.period {
            magnetic::Period::Commensurate { phase } => {
                phase + (0..3).map(|i| wave[i] * position[i]).sum::<f64>()
            }
            magnetic::Period::Incommensurate { .. } => 0.0,
        };
        let means = Means::new(start, exact.period(), atom.window.as_ref())
            .ok_or_else(|| unsupported("the atom of a moment is in no cell".into()))?;

        // Each component is a sum of Re(unit·exp(2πi·h·x)).
        let raw: Vec<_> = (self.raw.iter().filter(|raw| raw.0 == site))
            .filter_map(|(_, part, tied)| {
                let (h, unit, axis) = match *part {
                    ModulatedPart::MeanMoment(axis) => ([0; 3], Complex64::ONE, axis),
                    ModulatedPart::Moment {
                        harmonic,
                        term,
                        axis,
                    } => {
                        let unit = match term {
                            Term::Cosine => Complex64::ONE,
                            Term::Sine => -Complex64::I,
                        };
                        (self.template.combination(harmonic), unit, axis)
                    }
                    _ => return None,
                };
                Some((h, unit, axis, tied.at(own), tied))
            })
            .collect();
        let mut size = MomentSize {
            size: 0.0,
            by_own: vec![0.0; own.len()],
            by_cell: [0.0; 6],
            by_position: [0.0; 3],
        };
        let (mut by_start, mut by_width) = (0.0, 0.0);
        for (h, unit, axis, value, tied) in &raw {
            let mut slope = 0.0;
            for (other_h, other_unit, other_axis, other, _) in &raw {
                let of = |sign: i32, unit: Complex64| {
                    let mean = means.at(std::array::from_fn(|i| h[i] + sign * other_h[i]));
                    mean.map(|mean| 0.5 * (unit * mean).re)
                };
                let sum = of(1, unit * other_unit);
                let difference = of(-1, unit * other_unit.conj());
                let [mean, along, wider] = std::array::from_fn(|i| sum[i] + difference[i]);
                let (cosine, angle) = match axis == other_axis {
                    true => (1.0, None),
                    false => {
                        let angle = 6 - axis - other_axis;
                        (cell[angle].to_radians().cos(), Some(angle))
                    }
                };
                slope += mean * cosine * other;
                by_start += along * cosine * value * other;
                by_width += wider * cosine * value * other;
                if let Some(angle) = angle {
                    let sine = cell[angle].to_radians().sin().to_radians();
                    size.by_cell[angle] -= mean * sine * value * other;
                }
            }
            size.size += slope * value;
            for (i, weight) in &tied.by {
                size.by_own[*i] += 2.0 * slope * weight;
            }
        }
        for (_, part, tied) in self.raw.iter().filter(|raw| raw.0 == site) {
            let slope = match part {
                ModulatedPart::Centre => by_start,
                ModulatedPart::Width => by_width,
                _ => continue,
            };
            for (i, weight) in &tied.by {
                size.by_own[*i] += slope * weight;
            }
        }
        if exact.period().is_some() {
            size.by_position = wave.map(|k| k * by_start);
        }
        size.size = size.size.max(0.0).sqrt();
        let scale = match size.size {
            0.0 => 0.0,
            size => 0.5 / size,
        };
        let slopes = (size.by_own.iter_mut())
            .chain(&mut size.by_cell)
            .chain(&mut size.by_position);
        slopes.for_each(|slope| *slope *= scale);
        Ok(size)
    }

    /// Of `atoms`, every coefficient that is not fixed by the symmetry: whether it is the centre of
    /// a crenel, the parameters it follows, and its value.
    pub(crate) fn coefficients(
        &self,
        atoms: &[magnetic::ModulatedAtom],
    ) -> impl Iterator<Item = (bool, &[(usize, f64)], f64)> {
        self.raw.iter().map(|(site, part, tied)| {
            let value = *coefficient(&mut atoms[*site].clone(), *part);
            (matches!(part, ModulatedPart::Centre), &*tied.by, value)
        })
    }

    /// The sites whose waves have some of these parameters; `None` if one of them is of no wave.
    pub(crate) fn touched(&self, own: impl Iterator<Item = usize>) -> Option<Vec<usize>> {
        let mut found = Vec::new();
        for i in own {
            let with = |raw: &&(usize, ModulatedPart, Tied)| raw.2.by.iter().any(|by| by.0 == i);
            let sites: Vec<usize> = self.raw.iter().filter(with).map(|raw| raw.0).collect();
            if sites.is_empty() {
                return None;
            }
            found.extend(sites);
        }
        found.sort_unstable();
        found.dedup();
        Some(found)
    }

    fn at(&self, cell: [f64; 6], sites: &[SiteNow], own: &[f64]) -> Result<Now, EngineError> {
        let built = self.built(cell, sites, own)?;
        let add = |tied: &Tied| -> Vec<(By, f64)> {
            tied.by.iter().map(|&(n, w)| (By::Own(n), w)).collect()
        };
        let of_shapes = (self.shapes.iter().flatten())
            .flat_map(Shape::own)
            .map(|n| vec![(By::Own(n), 1.0)]);
        let targets = (built.parameters().iter())
            .map(|parameter| match *parameter {
                ModulatedParameter::Cell(i) => vec![(By::Cell(i), 1.0)],
                ModulatedParameter::Wave { wave, axis } => add(&self.wave[3 * wave + axis]),
                ModulatedParameter::Atom { atom, part } => match part {
                    ModulatedPart::Position(i) => vec![(By::Coordinate(atom, i), 1.0)],
                    ModulatedPart::Occupancy => vec![(By::Occupancy(atom), 1.0)],
                    ModulatedPart::Displacement(i) => match sites[atom].displacement {
                        Displacement::Isotropic(_) => {
                            vec![(By::Isotropic(atom), 1.0)]
                        }
                        Displacement::Anisotropic(_) => {
                            vec![(By::Tensor(atom, i), 1.0)]
                        }
                    },
                    part => (self.raw.iter())
                        .find(|(site, own, _)| *site == atom && *own == part)
                        .map(|(.., tied)| add(tied))
                        .unwrap_or_default(),
                },
            })
            .chain(of_shapes)
            .collect();
        // `crate::magnetic` turns q into the frame of the site itself.
        let still = vec![[[1, 0, 0], [0, 1, 0], [0, 0, 1]]];
        let density =
            |shape: &Option<Shape>| Some(Density::new(shape.clone()?, own, still.clone()));
        Ok(Now {
            built: Built::Modulated(Box::new(built)),
            targets,
            densities: Densities::new(cell, self.shapes.iter().map(density).collect()),
        })
    }

    /// Of every site the filled part, and the displacements that the waves give it.
    pub(crate) fn seen(
        &self,
        cell: [f64; 6],
        sites: &[SiteNow],
        own: &[f64],
    ) -> Result<Vec<(f64, Vec<magnetic::Displacement>)>, EngineError> {
        let built = self.built(cell, sites, own)?;
        let all = (0..sites.len()).map(|site| (built.filling(site), built.displacements(site)));
        Ok(all.collect())
    }

    /// The structure at other values, to be saved. X-rays leave the moments as they were.
    pub(crate) fn refined(&self, spec: &Modulated, labels: &[&str], own: &[f64]) -> Modulated {
        let mut spec = spec.clone();
        let mut waves = self.waves_at(own);
        spec.wave = waves.next().expect("a modulated structure has a wave");
        spec.further_waves = waves.collect();
        let sites: Vec<Option<usize>> = (spec.atoms.iter())
            .map(|atom| labels.iter().position(|label| *label == atom.site))
            .collect();
        for (atom, part, value) in spec.values() {
            let found =
                (self.raw.iter()).find(|(site, own, _)| Some(*site) == sites[atom] && *own == part);
            if let Some((.., tied)) = found {
                *value = tied.at(own);
            }
        }
        spec
    }

    fn absent(&self, name: &str) -> Option<(f64, Vec<&str>)> {
        let defaults: Vec<f64> = self.own.iter().map(|own| own.default).collect();
        let raw = self.raw.iter().map(|(.., tied)| tied);
        let tied = (self.wave.iter().chain(raw)).find(|tied| tied.name == name)?;
        let sources = (tied.by.iter()).map(|&(n, _)| self.own[n].name.as_str());
        Some((tied.at(&defaults), sources.collect()))
    }
}

fn coefficient(atom: &mut magnetic::ModulatedAtom, part: ModulatedPart) -> &mut f64 {
    fn of(wave: &mut magnetic::Harmonic, term: Term, axis: usize) -> &mut f64 {
        match term {
            Term::Cosine => &mut wave.cosine[axis],
            Term::Sine => &mut wave.sine[axis],
        }
    }
    const WINDOW: &str = "an atom with a window";
    let magnetism = atom.magnetism.as_mut();
    let window = atom.window.as_mut();
    match part {
        ModulatedPart::Filling { harmonic, term } => {
            &mut atom.fillings[harmonic][usize::from(term == Term::Sine)]
        }
        ModulatedPart::Shift {
            harmonic,
            term,
            axis,
        } => of(&mut atom.shifts[harmonic], term, axis),
        ModulatedPart::Vibration {
            harmonic,
            term: Term::Cosine,
            component,
        } => &mut atom.vibrations[harmonic].cosine[component],
        ModulatedPart::Vibration {
            harmonic,
            term: Term::Sine,
            component,
        } => &mut atom.vibrations[harmonic].sine[component],
        ModulatedPart::Centre => &mut window.expect(WINDOW).centre,
        ModulatedPart::Width => &mut window.expect(WINDOW).width,
        ModulatedPart::WindowShift { order, axis } => {
            &mut window.expect(WINDOW).shifts[order][axis]
        }
        ModulatedPart::WindowVibration { order, component } => {
            &mut window.expect(WINDOW).vibrations[order][component]
        }
        ModulatedPart::MeanMoment(axis) => {
            &mut magnetism.expect("an atom with a moment").mean[axis]
        }
        ModulatedPart::Moment {
            harmonic,
            term,
            axis,
        } => of(
            &mut magnetism.expect("an atom with a moment").waves[harmonic],
            term,
            axis,
        ),
        ModulatedPart::Position(axis) => &mut atom.position[axis],
        ModulatedPart::Occupancy => &mut atom.occupancy,
        ModulatedPart::Displacement(i) => match &mut atom.displacement {
            magnetic::Displacement::Isotropic(u) => u,
            magnetic::Displacement::Anisotropic(u) => &mut u[i],
        },
    }
}

/// The average structure is that of the phase, whose space group generates its atoms.
fn check_group(members: &[Member], nuclear: &Nuclear) -> Result<(), EngineError> {
    let same = |rotation: &[[i32; 3]; 3], translation: [f64; 3], member: &Member| {
        *rotation == member.rotation
            && (0..3).all(|i| from_integer(translation[i] - member.translation[i]) < 1.0e-3)
    };
    let shown = |rotation: &[[i32; 3]; 3], translation: [f64; 3]| {
        let row = |i: usize| {
            let mut text = String::new();
            for (j, axis) in AXES.iter().enumerate() {
                match rotation[i][j] {
                    0 => {}
                    1 if text.is_empty() => text += axis,
                    1 => text += &format!("+{axis}"),
                    _ => text += &format!("-{axis}"),
                }
            }
            let shift = translation[i].rem_euclid(1.0);
            match from_integer(shift) < 1.0e-3 {
                true => text,
                false => format!("{text}+{shift:.4}"),
            }
        };
        [0, 1, 2].map(row).join(",")
    };
    for (rotation, translation) in &nuclear.group {
        if !members.iter().any(|m| same(rotation, *translation, m)) {
            return Err(unsupported(format!(
                "the superspace operations have nothing for {} of the space group; give it an x4, \
                 or give the phase the symmetry of its average structure",
                shown(rotation, *translation)
            )));
        }
    }
    let extra = (members.iter()).find(|m| {
        let mut group = nuclear.group.iter();
        !group.any(|(rotation, translation)| same(rotation, *translation, m))
    });
    match extra {
        None => Ok(()),
        Some(member) => Err(unsupported(format!(
            "the superspace operation on {} is not one of the space group",
            shown(&member.rotation, member.translation)
        ))),
    }
}

/// What gives a phase reflections besides those of its space group.
pub(crate) enum Waves {
    Magnetic(MagneticModel),
    /// All reflections of the phase are its own, the main ones included.
    Modulated(ModulatedModel),
}

/// `hkl` + `order`·k of propagation vector `wave`; of a modulated structure `wave` is 0 and `order`
/// the number that [`SatelliteNumbers`] gives.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Satellite {
    pub(crate) hkl: [i32; 3],
    pub(crate) wave: usize,
    pub(crate) order: i32,
    pub(crate) spacing: f64,
    pub(crate) multiplicity: u32,
    /// Of the magnetic ones of the phase.
    pub(crate) domain: usize,
}

impl Waves {
    /// Whether the reflections of the space group are apart from these.
    pub(crate) fn nuclear(&self) -> bool {
        match self {
            Self::Magnetic(magnetic) => magnetic.nuclear,
            Self::Modulated(_) => false,
        }
    }

    pub(crate) fn is_magnetic(&self) -> bool {
        matches!(self, Self::Magnetic(_))
    }

    pub(crate) fn own(&self) -> &[Own] {
        match self {
            Self::Magnetic(magnetic) => &magnetic.own,
            Self::Modulated(modulated) => &modulated.own,
        }
    }

    pub(crate) fn kind(&self, satellite: &Satellite) -> RayKind {
        let number = match self {
            Self::Magnetic(_) => satellite.wave + 1,
            Self::Modulated(_) => satellite.order.unsigned_abs() as usize,
        };
        RayKind {
            magnetic: self.is_magnetic(),
            satellite: (number > 0).then_some(number),
            main: Some(satellite.hkl),
        }
    }

    fn tied(&self) -> &[Tied] {
        match self {
            Self::Magnetic(magnetic) => &magnetic.waves,
            Self::Modulated(modulated) => &modulated.wave,
        }
    }

    pub(crate) fn wave_count(&self) -> usize {
        self.tied().len() / 3
    }

    /// The waves whose sum a satellite has besides its hkl, and how often each is in it.
    pub(crate) fn orders(&self, satellite: &Satellite) -> impl Iterator<Item = (usize, f64)> {
        let orders = match self {
            Self::Magnetic(_) => [satellite.order, 0, 0],
            Self::Modulated(modulated) => (modulated.numbers.orders(satellite.order))
                .expect("the number is one of the structure"),
        };
        let first = satellite.wave;
        let orders = orders
            .into_iter()
            .enumerate()
            .filter(|(_, order)| *order != 0);
        orders.map(move |(wave, order)| (first + wave, f64::from(order)))
    }

    /// What a satellite has besides its hkl.
    pub(crate) fn along(&self, satellite: &Satellite, own: &[f64]) -> [f64; 3] {
        let mut along = [0.0; 3];
        for (wave, order) in self.orders(satellite) {
            let wave = &self.tied()[3 * wave..][..3];
            (along.iter_mut().zip(wave)).for_each(|(sum, tied)| *sum += order * tied.at(own));
        }
        along
    }

    pub(crate) fn is_of_lattice(&self, satellite: &Satellite, own: &[f64]) -> bool {
        match self {
            Self::Magnetic(magnetic) => {
                magnetic.is_of_lattice(satellite.hkl, self.along(satellite, own))
            }
            Self::Modulated(_) => true,
        }
    }

    /// Derivative of [`Self::along`] by a parameter.
    pub(crate) fn along_by(&self, satellite: &Satellite, own: usize) -> [f64; 3] {
        let mut along = [0.0; 3];
        for (wave, order) in self.orders(satellite) {
            let by = self.wave_by(wave, own);
            (along.iter_mut().zip(by)).for_each(|(sum, by)| *sum += order * by);
        }
        along
    }

    /// Derivative of a propagation vector by a parameter.
    pub(crate) fn wave_by(&self, wave: usize, own: usize) -> [f64; 3] {
        let wave = &self.tied()[3 * wave..][..3];
        std::array::from_fn(|i| {
            let by = wave[i].by.iter().find(|(n, _)| *n == own);
            by.map_or(0.0, |(_, weight)| *weight)
        })
    }

    /// Largest sum of the |orders| of a satellite whose place a wave vector can move.
    pub(crate) fn highest_order(&self) -> u32 {
        match self {
            Self::Magnetic(_) => 1,
            Self::Modulated(modulated) => match modulated.template.period {
                magnetic::Period::Incommensurate { .. } => {
                    let numbers = &modulated.numbers;
                    let orders = (1..=numbers.count() as i32).filter_map(|n| numbers.orders(n));
                    let sums = orders.map(|own| own.iter().map(|m| m.unsigned_abs()).sum());
                    sums.max().unwrap_or(0)
                }
                magnetic::Period::Commensurate { .. } => 0,
            },
        }
    }

    pub(crate) fn absent(&self, name: &str) -> Option<(f64, Vec<&str>)> {
        match self {
            Self::Magnetic(magnetic) => magnetic.absent(name),
            Self::Modulated(modulated) => modulated.absent(name),
        }
    }

    /// As [`ModulatedModel::seen`]; nothing for a magnetic structure.
    pub(crate) fn seen(
        &self,
        cell: [f64; 6],
        sites: &[SiteNow],
        own: &[f64],
    ) -> Result<Option<Vec<AlongWave>>, EngineError> {
        match self {
            Self::Magnetic(_) => Ok(None),
            Self::Modulated(modulated) => modulated.seen(cell, sites, own).map(Some),
        }
    }

    pub(crate) fn idle(&self, cell: [f64; 6], own: &[f64]) -> Result<Vec<&Own>, EngineError> {
        match self {
            Self::Magnetic(magnetic) => magnetic.idle(cell, own),
            Self::Modulated(_) => Ok(Vec::new()),
        }
    }

    pub(crate) fn at(
        &self,
        cell: [f64; 6],
        sites: &[SiteNow],
        own: &[f64],
    ) -> Result<Now, EngineError> {
        match self {
            Self::Magnetic(magnetic) => magnetic.at(cell, sites, own),
            Self::Modulated(modulated) => modulated.at(cell, sites, own),
        }
    }
}
