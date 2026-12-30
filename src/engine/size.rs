//! Broadening by the size of the crystallites and shifts by faults, by reflection indices.

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_2_PI, PI};

use phasesmith_crystallography::CellGeometry;
use serde::{Deserialize, Serialize};

use crate::engine::harmonics::{Basis, HIGHEST, Metric};
use crate::engine::model::{Phase, unit_cell};
use crate::engine::representative::listed_image;
use crate::engine::strain::{Invariant, Rotation, directions, geometry, image, invariants};
use crate::engine::terms::{
    Breadths, Condition, Effect, Parameter, Ray, Sample, Term, TermSpec, Widths, whole,
};
use crate::engine::{EngineError, upstream};

/// 1/D is refined in units of this (Å⁻¹).
const UNIT: f64 = 1.0e-3;

/// The reflections with n₁h + n₂k + n₃l = n₄n + n₅ for a whole n. Opposite reflections coincide
/// in a powder, so one of the two is enough.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "WrittenRule")]
pub struct HklRule {
    coefficients: [i32; 3],
    modulus: i32,
    remainder: i32,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct WrittenRule {
    coefficients: [i32; 3],
    #[serde(default)]
    modulus: i32,
    #[serde(default)]
    remainder: i32,
}

impl TryFrom<WrittenRule> for HklRule {
    type Error = &'static str;

    fn try_from(written: WrittenRule) -> Result<Self, Self::Error> {
        Self::new(written.coefficients, written.modulus, written.remainder)
            .ok_or("the coefficients of a rule cannot be all 0")
    }
}

impl HklRule {
    /// With a `modulus` of 0 the sum has to be equal to `remainder`. `None` if the coefficients
    /// are all 0.
    #[must_use]
    pub fn new(coefficients: [i32; 3], modulus: i32, remainder: i32) -> Option<Self> {
        (coefficients != [0; 3]).then_some(Self {
            coefficients,
            modulus,
            remainder,
        })
    }

    fn sum(&self, hkl: [i32; 3]) -> i128 {
        (self.coefficients.iter().zip(hkl))
            .map(|(&n, i)| i128::from(n) * i128::from(i))
            .sum()
    }

    /// n₄n of the sum, if it is that for a whole n.
    fn rest(&self, sum: i128) -> Option<i128> {
        let rest = sum - i128::from(self.remainder);
        let is_multiple = match self.modulus {
            0 => rest == 0,
            n => rest % i128::from(n) == 0,
        };
        is_multiple.then_some(rest)
    }

    #[must_use]
    pub fn holds(&self, hkl: [i32; 3]) -> bool {
        let sum = self.sum(hkl);
        [sum, -sum].iter().any(|&sum| self.rest(sum).is_some())
    }
}

/// A rule for the one of the equivalent reflections that FullProf lists.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "WrittenListedSize")]
pub struct ListedSize {
    #[serde(flatten)]
    rule: HklRule,
    #[serde(skip_serializing_if = "Option::is_none")]
    signs: Option<[i32; 3]>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct WrittenListedSize {
    coefficients: [i32; 3],
    #[serde(default)]
    modulus: i32,
    #[serde(default)]
    remainder: i32,
    #[serde(default)]
    signs: Option<[i32; 3]>,
}

impl TryFrom<WrittenListedSize> for ListedSize {
    type Error = &'static str;

    fn try_from(written: WrittenListedSize) -> Result<Self, Self::Error> {
        let WrittenListedSize {
            coefficients,
            modulus,
            remainder,
            signs,
        } = written;
        let rule = WrittenRule {
            coefficients,
            modulus,
            remainder,
        };
        Self::new(rule.try_into()?, signs).ok_or("the signs of a rule are 1, 0 or -1 each")
    }
}

impl ListedSize {
    /// With `signs` the indices also have to have these, 0 for an index of 0. `None` if one is
    /// not 1, 0 or −1.
    #[must_use]
    pub fn new(rule: HklRule, signs: Option<[i32; 3]>) -> Option<Self> {
        let is_sign = |sign: &i32| (-1..=1).contains(sign);
        (signs.iter().flatten().all(is_sign)).then_some(Self { rule, signs })
    }

    fn holds(&self, hkl: [i32; 3]) -> bool {
        // Not of the opposite reflection too: only one of the two is listed.
        (self.signs).is_none_or(|signs| hkl.map(i32::signum) == signs) && self.rule.holds(hkl)
    }
}

/// A value and its derivatives by a, b, c, α, β, γ.
pub(crate) type Sloped = (f64, [f64; 6]);

/// A function of the indices, averaged over the equivalent reflections.
#[derive(Clone, Debug)]
enum Selector {
    /// |cos φ| of the angle to a lattice vector.
    Cosine([i32; 3]),
    /// sin φ.
    Sine([i32; 3]),
    /// 1 for the reflections that follow it, and for the satellites of these.
    Rule(HklRule),
}

impl Selector {
    fn check(&self, phase: &Phase) -> Result<(), EngineError> {
        match self {
            Self::Cosine([0, 0, 0]) | Self::Sine([0, 0, 0]) => {
                Err(EngineError::Unsupported(format!(
                    "{}: the axis of a size or a shift cannot be 0 0 0",
                    phase.name
                )))
            }
            _ => Ok(()),
        }
    }

    fn value(&self, ray: &Ray, metric: &Metric, rotations: &[Rotation]) -> Sloped {
        let (own, kind) = (ray.hkl, ray.kind);
        // Neither root has a slope at zero.
        let root = |square: f64, by_cell: [f64; 6]| {
            let root = square.sqrt();
            let slope = if root > 0.0 { 0.5 / root } else { 0.0 };
            (root, by_cell.map(|by| slope * by))
        };
        let mut sum: Sloped = (0.0, [0.0; 6]);
        let share = 1.0 / rotations.len() as f64;
        for rotation in rotations {
            let hkl = image(own, rotation);
            let (value, by_cell) = match self {
                Self::Cosine(axis) => {
                    let (square, by_cell) = metric.cosine_squared(*axis, hkl);
                    root(square, by_cell)
                }
                Self::Sine(axis) => {
                    let (square, by_cell) = metric.cosine_squared(*axis, hkl);
                    root(1.0 - square, by_cell.map(|by| -by))
                }
                Self::Rule(rule) => {
                    let main = kind.main.map(|main| image(main.map(f64::from), rotation));
                    let holds = whole(main.unwrap_or(hkl)).is_some_and(|hkl| rule.holds(hkl));
                    (f64::from(u8::from(holds)), [0.0; 6])
                }
            };
            sum.0 += share * value;
            for (total, by) in sum.1.iter_mut().zip(by_cell) {
                *total += share * by;
            }
        }
        sum
    }
}

/// How the size depends on the direction of the scattering vector.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SizeShape {
    /// 1/D as harmonics with the symmetry of the crystal up to this even degree; 0 is one size.
    /// `<phase>/size_l_m+` and `…-`, of which `size_0_0` is the mean 1/D.
    Harmonics(usize),
    /// 1/D = d² Σ a_HKL h^H k^K l^L with H + K + L = 2: `<phase>/size_HKL`. The surface D is an
    /// ellipsoid only to first order in its anisotropy.
    Quadratic,
}

/// Broadening on top of a [`SizeShape`]; 1/D grows by a parameter times a factor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExtraSize {
    /// Factor |cos φ|, φ from this lattice vector, the normal of the plates: `<phase>/size_plate`.
    Platelet([i32; 3]),
    /// Factor sin φ, φ from this lattice vector, the length of the needles: `<phase>/size_needle`.
    Needle([i32; 3]),
    /// The reflections that follow a rule, as those that faults broaden: `<phase>/size_rule1`, …
    Rule(HklRule),
    /// Like [`Self::Rule`] and counted with those, but asked of the one of the equivalent
    /// reflections that FullProf lists, and in the order of the list: the first that holds is the
    /// only one that counts, also with a parameter of 0. By calculations with the program.
    Listed(ListedSize),
    /// All satellites, in the order of the rules of [`Self::Listed`] and counted with them. By
    /// calculations with the Pawley program of the FullProf suite.
    Satellites,
}

#[derive(Debug)]
enum ExtraPart {
    Of(Selector),
    Listed(ListedSize),
    Satellites,
}

/// Which of the equivalent reflections FullProf lists, by the rotations of the Laue class.
#[derive(Debug)]
struct Listing(Vec<Rotation>);

impl Listing {
    fn new(rotations: &[Rotation]) -> Self {
        let opposite = rotations.iter().map(|own| own.map(|row| row.map(|v| -v)));
        let laue: BTreeSet<Rotation> = opposite.chain(rotations.iter().copied()).collect();
        Self(laue.into_iter().collect())
    }

    fn check(&self, phase: &Phase, what: &str) -> Result<(), EngineError> {
        if listed_image([1, 2, 4], &self.0).is_some() {
            return Ok(());
        }
        Err(EngineError::Unsupported(format!(
            "{}: which of the equivalent reflections FullProf lists is not known for this setting \
             of the axes, so a listed {what} has no meaning",
            phase.name
        )))
    }

    /// The indices FullProf lists the reflection by, or its main reflection.
    fn of(&self, ray: &Ray) -> Option<[i32; 3]> {
        listed_image(ray.kind.main.or_else(|| whole(ray.hkl))?, &self.0)
    }
}

#[derive(Debug)]
enum Shape {
    Harmonics(Basis),
    Quadratic(Vec<Invariant>),
}

impl Shape {
    fn labels(&self) -> Vec<String> {
        match self {
            Self::Harmonics(basis) => basis.labels().map(str::to_owned).collect(),
            Self::Quadratic(forms) => forms.iter().map(Invariant::label).collect(),
        }
    }

    fn values(&self, hkl: [f64; 3], cell: [f64; 6]) -> Vec<Sloped> {
        match self {
            Self::Harmonics(basis) => {
                let functions = basis.at(hkl, cell);
                functions.iter().map(|f| (f.value, f.by_cell)).collect()
            }
            Self::Quadratic(forms) => {
                let (q, q_by_cell) = Metric::new(cell).q_squared(hkl);
                let value = |form: &Invariant| {
                    let value = form.value(hkl) / q;
                    (value, q_by_cell.map(|by| -value * by / q))
                };
                forms.iter().map(value).collect()
            }
        }
    }

    /// The parameters for 1/D = 1 in every direction.
    fn one(&self, geometry: &CellGeometry) -> Vec<f64> {
        match self {
            Self::Harmonics(basis) => (0..basis.labels().count())
                .map(|i| if i == 0 { 1.0 } else { 0.0 })
                .collect(),
            Self::Quadratic(forms) => {
                let of = |form: &Invariant| {
                    let index = |i: &usize| form.powers[*i] > 0;
                    let first = (0..3).find(index).expect("degree 2");
                    let last = (0..3).rfind(index).expect("degree 2");
                    let g = geometry.reciprocal_metric[first][last];
                    if first == last { g } else { 2.0 * g }
                };
                forms.iter().map(of).collect()
            }
        }
    }
}

/// Size broadening that depends on the direction: integral breadth β = λ / (D cos θ), with the
/// volume-weighted D of Scherrer's equation without a shape constant. The parameters add up to
/// 1000/D (Å⁻¹). A Lorentzian peak has the breadth ζβ and a Gaussian one (1 - ζ)β; ζ is
/// `<phase>/size_mixing`.
#[derive(Debug)]
pub struct Size {
    spec: TermSpec,
    phase: usize,
    name: String,
    rotations: Vec<Rotation>,
    listing: Listing,
    shape: Shape,
    extra: Vec<ExtraPart>,
    /// Without the mixing.
    parameters: Vec<Parameter>,
    mixing: f64,
    /// Values of the shape's functions where 1/D must not be negative.
    positive: Vec<([i32; 3], Vec<f64>)>,
}

impl Size {
    /// Starts from the size `diameter` (Å) in every direction and no extra broadening. `index` is
    /// the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(
        index: usize,
        phase: &Phase,
        diameter: f64,
        mixing: f64,
        shape: SizeShape,
        extra: &[ExtraSize],
    ) -> Result<Self, EngineError> {
        let refuse = |what: &str| Err(EngineError::Unsupported(format!("{}: {what}", phase.name)));
        if !(diameter > 0.0 && diameter.is_finite() && (0.0..=1.0).contains(&mixing)) {
            return refuse("the size needs a start above 0 and a mixing between 0 and 1");
        }
        let spec = TermSpec::Size {
            phase: index,
            diameter,
            mixing,
            shape,
            extra: extra.to_vec(),
        };
        let geometry = geometry(phase)?;
        let rotations = phase.structure.space_group.rotations().to_vec();
        let shape = match shape {
            SizeShape::Harmonics(order) if order % 2 == 0 && order <= HIGHEST => {
                Shape::Harmonics(Basis::new(&rotations, phase.cell(), order))
            }
            SizeShape::Harmonics(order) => {
                return refuse(&format!(
                    "the size needs an even order up to {HIGHEST}, not {order}"
                ));
            }
            SizeShape::Quadratic => Shape::Quadratic(invariants(&rotations, 2)),
        };
        let start = shape.one(&geometry);
        let mut parameters: Vec<Parameter> = (shape.labels().iter().zip(start))
            .map(|(label, one)| {
                let name = format!("{}/size_{label}", phase.name);
                Parameter::new(&name, one / (UNIT * diameter))
            })
            .collect();
        let listing = Listing::new(&rotations);
        let mut parts = Vec::new();
        let mut rules = 0;
        let mut next_rule = || {
            rules += 1;
            format!("rule{rules}")
        };
        for part in extra {
            let (label, part) = match *part {
                ExtraSize::Platelet(axis) => {
                    ("plate".to_owned(), ExtraPart::Of(Selector::Cosine(axis)))
                }
                ExtraSize::Needle(axis) => {
                    ("needle".to_owned(), ExtraPart::Of(Selector::Sine(axis)))
                }
                ExtraSize::Rule(rule) => (next_rule(), ExtraPart::Of(Selector::Rule(rule))),
                ExtraSize::Listed(rule) => {
                    listing.check(phase, "size")?;
                    (next_rule(), ExtraPart::Listed(rule))
                }
                ExtraSize::Satellites => (next_rule(), ExtraPart::Satellites),
            };
            if let ExtraPart::Of(selector) = &part {
                selector.check(phase)?;
            }
            parts.push(part);
            parameters.push(Parameter {
                limits: [0.0, f64::INFINITY],
                ..Parameter::new(&format!("{}/size_{label}", phase.name), 0.0)
            });
        }
        let positive = directions(phase)?.into_iter().map(|hkl| {
            let values = shape.values(hkl.map(f64::from), phase.cell());
            (hkl, values.iter().map(|v| v.0).collect())
        });
        Ok(Self {
            spec,
            phase: index,
            name: phase.name.clone(),
            positive: positive.collect(),
            rotations,
            listing,
            shape,
            extra: parts,
            parameters,
            mixing,
        })
    }
}

impl Term for Size {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        let mut parameters = self.parameters.clone();
        parameters.push(Parameter {
            limits: [0.0, 1.0],
            ..Parameter::new(&format!("{}/size_mixing", self.name), self.mixing)
        });
        parameters
    }

    /// The extra parts cannot be negative by their limits.
    fn conditions(&self, _values: &[f64]) -> Vec<Condition> {
        let names = || self.parameters.iter().map(|p| p.name.clone());
        let condition = |(hkl, values): &([i32; 3], Vec<f64>)| Condition {
            offset: 0.0,
            terms: names().zip(values.iter().copied()).collect(),
            beside: Vec::new(),
            slack: 1.0e-9,
            broken: format!("{}: the size is negative along {hkl:?}", self.name),
        };
        self.positive.iter().map(condition).collect()
    }

    fn sample(&self, ray: &Ray, values: &[f64], _is_resolved: bool) -> Option<Sample> {
        Some(Sample {
            size: Breadths::of(&self.widths(ray, values)?),
            ..Sample::default()
        })
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        if ray.phase != self.phase {
            return None;
        }
        let metric = Metric::new(ray.cell);
        let mut parts = self.shape.values(ray.hkl, ray.cell);
        let is_listed = |part: &ExtraPart| matches!(part, ExtraPart::Listed(_));
        let listed = (self.extra.iter().any(is_listed)).then(|| self.listing.of(ray));
        let listed = listed.flatten();
        let first = self.extra.iter().position(|part| match part {
            ExtraPart::Of(_) => false,
            ExtraPart::Listed(rule) => listed.is_some_and(|hkl| rule.holds(hkl)),
            ExtraPart::Satellites => ray.kind.satellite.is_some(),
        });
        let extra = self.extra.iter().enumerate();
        parts.extend(extra.map(|(i, part)| match part {
            ExtraPart::Of(selector) => selector.value(ray, &metric, &self.rotations),
            ExtraPart::Listed(_) | ExtraPart::Satellites => {
                (f64::from(u8::from(first == Some(i))), [0.0; 6])
            }
        }));
        let theta = (0.5 * ray.two_theta).to_radians();
        let per_sum = (UNIT * ray.line.wavelength / theta.cos()).to_degrees();
        let angle = Angle {
            per_sum,
            // d(1/cos θ)/d(2θ) · cos θ, per degree
            by_two_theta: 0.5 * theta.tan() * 1.0_f64.to_radians(),
            by_wavelength: 1.0,
        };
        // Variance of a Gaussian over the square of its breadth, and FWHM of a Lorentzian.
        Some(linear_widths(&parts, values, &angle, [0.5 / PI, FRAC_2_PI]))
    }
}

/// How a width that is a sum over functions of the direction depends on the angle.
pub(crate) struct Angle {
    /// Degrees.
    pub per_sum: f64,
    /// Relative slopes of `per_sum`, by degrees and by the logarithm of the wavelength.
    pub by_two_theta: f64,
    pub by_wavelength: f64,
}

/// Those of the breadth b = Σ value · part, with the mixing ζ as the last of `values`: the variance
/// `square` ((1 - ζ) b)² and the FWHM `fwhm` ζ b.
pub(crate) fn linear_widths(
    parts: &[Sloped],
    values: &[f64],
    angle: &Angle,
    [square, fwhm]: [f64; 2],
) -> Widths {
    let (own, mixing) = values.split_at(parts.len());
    let mixing = mixing[0];
    let sum: f64 = own.iter().zip(parts).map(|(p, f)| p * f.0).sum();
    let sum_by_cell = |i: usize| -> f64 { own.iter().zip(parts).map(|(p, f)| p * f.1[i]).sum() };
    // Between the directions of the conditions the sum may dip below zero.
    let (breadth, slope) = match sum < 0.0 {
        true => (0.0, 0.0),
        false => (angle.per_sum * sum, angle.per_sum),
    };
    let effect = |value: f64, power: f64, by_breadth: f64, by_mixing: f64| {
        let by_parts = parts.iter().map(|f| by_breadth * slope * f.0);
        Effect {
            value,
            by_two_theta: power * value * angle.by_two_theta,
            by_wavelength: power * value * angle.by_wavelength,
            by_cell: std::array::from_fn(|i| by_breadth * slope * sum_by_cell(i)),
            by_parameters: by_parts.chain([by_mixing]).collect(),
        }
    };
    let gaussian = 1.0 - mixing;
    Widths {
        variance: effect(
            square * (gaussian * breadth).powi(2),
            2.0,
            2.0 * square * gaussian * gaussian * breadth,
            -2.0 * square * gaussian * breadth * breadth,
        ),
        lorentzian: effect(fwhm * mixing * breadth, 1.0, fwhm * mixing, fwhm * breadth),
        form: None,
    }
}

/// Lorentzian broadening of the satellites alone, for a modulation or a magnetic order that keeps
/// its phase over a distance D shorter than the crystallites: FWHM = (2/π) λ / (D cos θ), as LorSiz
/// with size model 8 in the FullProf manual. The parameters are 1000/D (Å⁻¹),
/// `<phase>/satellite_size1` for [`crate::engine::RayKind::satellite`] = 1 and so on.
#[derive(Debug)]
pub struct SatelliteSize {
    phase: usize,
    names: Vec<String>,
}

impl SatelliteSize {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(index: usize, phase: &Phase) -> Result<Self, EngineError> {
        let count = match (&phase.magnetic, &phase.modulated) {
            (_, Some(modulated)) => modulated.numbers().count(),
            (Some(magnetic), None) => magnetic.waves.len(),
            (None, None) => 0,
        };
        if count == 0 {
            return Err(EngineError::Unsupported(format!(
                "{}: a width of satellites without satellites",
                phase.name
            )));
        }
        let name = |n| format!("{}/satellite_size{n}", phase.name);
        Ok(Self {
            phase: index,
            names: (1..=count).map(name).collect(),
        })
    }
}

impl Term for SatelliteSize {
    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::SatelliteSize { phase: self.phase })
    }

    fn parameters(&self) -> Vec<Parameter> {
        let parameter = |name: &String| Parameter {
            limits: [0.0, f64::INFINITY],
            ..Parameter::new(name, 0.0)
        };
        self.names.iter().map(parameter).collect()
    }

    fn sample(&self, ray: &Ray, values: &[f64], _is_resolved: bool) -> Option<Sample> {
        Some(Sample {
            size: Breadths::of(&self.widths(ray, values)?),
            ..Sample::default()
        })
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        let own = ray.kind.satellite.filter(|_| ray.phase == self.phase)? - 1;
        let theta = (0.5 * ray.two_theta).to_radians();
        let by_own = FRAC_2_PI * (UNIT * ray.line.wavelength / theta.cos()).to_degrees();
        let value = by_own * values[own];
        let mut lorentzian = Effect::constant(value, values.len());
        lorentzian.by_two_theta = value * 0.5 * theta.tan() * 1.0_f64.to_radians();
        lorentzian.by_wavelength = value;
        lorentzian.by_parameters[own] = by_own;
        Some(Widths {
            variance: Effect::constant(0.0, values.len()),
            lorentzian,
            form: None,
        })
    }
}

/// A shift of some reflections of a phase.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HklShift {
    /// p |cos φ|, φ from this lattice vector: `<phase>/shift_cos` in the unit of the axis, degrees
    /// 2θ, µs or keV.
    Cosine([i32; 3]),
    /// p sin φ: `<phase>/shift_sin`.
    Sine([i32; 3]),
    /// Δ2θ = 0.02 p d² tan θ (degrees) for the reflections that follow a rule:
    /// `<phase>/shift_rule1`, …
    Rule(HklRule),
    /// The same for all, with p = Σ D_HKL h^H k^K l^L of this degree, 2 or 4, as far as the
    /// symmetry allows it: `<phase>/shift_HKL`.
    Form(u8),
    /// Like [`Self::Rule`] and counted with those, but asked of the one of the equivalent
    /// reflections that FullProf lists, and in the order of the list: the first that holds is the
    /// only one that counts, and one whose sum n₁h + n₂k + n₃l is 0 ends the search without a
    /// shift. The sum must not be below n₅. By calculations with the program.
    Listed(HklRule),
    /// p times the form with these coefficients of h², k², l², kl, hl and hk, of the one of the
    /// equivalent reflections that FullProf lists: `<phase>/shift_form1`, …
    ListedForm([i32; 6]),
}

#[derive(Debug)]
enum ShiftPart {
    Angle(Selector),
    Spacing(Selector),
    Form(Invariant),
    Listed(HklRule),
    ListedForm([i32; 6]),
}

/// Peak shifts by reflection indices. The mean over the equivalent reflections stands for them
/// all: a powder shows the shift of each, which this does not split.
#[derive(Debug)]
pub struct HklShifts {
    spec: TermSpec,
    phase: usize,
    names: Vec<String>,
    rotations: Vec<Rotation>,
    listing: Listing,
    parts: Vec<ShiftPart>,
}

impl HklShifts {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(index: usize, phase: &Phase, shifts: &[HklShift]) -> Result<Self, EngineError> {
        unit_cell(phase.cell()).geometry().map_err(upstream)?;
        let rotations = phase.structure.space_group.rotations().to_vec();
        let listing = Listing::new(&rotations);
        let mut names = Vec::new();
        let mut parts = Vec::new();
        let mut rules = 0;
        let mut forms = 0;
        for shift in shifts {
            if matches!(shift, HklShift::Listed(_) | HklShift::ListedForm(_)) {
                listing.check(phase, "shift")?;
            }
            let mut add = |label: &str, part| {
                names.push(format!("{}/shift_{label}", phase.name));
                parts.push(part);
            };
            match *shift {
                HklShift::Cosine(axis) => add("cos", ShiftPart::Angle(Selector::Cosine(axis))),
                HklShift::Sine(axis) => add("sin", ShiftPart::Angle(Selector::Sine(axis))),
                HklShift::Rule(rule) => {
                    rules += 1;
                    let part = ShiftPart::Spacing(Selector::Rule(rule));
                    add(&format!("rule{rules}"), part);
                }
                HklShift::Form(degree @ (2 | 4)) => {
                    for form in invariants(&rotations, degree) {
                        add(&form.label(), ShiftPart::Form(form));
                    }
                }
                HklShift::Listed(rule) => {
                    rules += 1;
                    add(&format!("rule{rules}"), ShiftPart::Listed(rule));
                }
                HklShift::ListedForm([0, 0, 0, 0, 0, 0]) => {
                    return Err(EngineError::Unsupported(format!(
                        "{}: the coefficients of a listed form cannot be all 0",
                        phase.name
                    )));
                }
                HklShift::ListedForm(form) => {
                    forms += 1;
                    add(&format!("form{forms}"), ShiftPart::ListedForm(form));
                }
                HklShift::Form(degree) => {
                    return Err(EngineError::Unsupported(format!(
                        "{}: a shift needs a form of degree 2 or 4, not {degree}",
                        phase.name
                    )));
                }
            }
        }
        for part in &parts {
            if let ShiftPart::Angle(selector) = part {
                selector.check(phase)?;
            }
        }
        Ok(Self {
            spec: TermSpec::HklShifts {
                phase: index,
                shifts: shifts.to_vec(),
            },
            phase: index,
            names,
            rotations,
            listing,
            parts,
        })
    }

    /// The only one of the listed rules that shifts the reflection.
    fn first_listed(&self, hkl: [i32; 3]) -> Option<usize> {
        for (i, part) in self.parts.iter().enumerate() {
            let ShiftPart::Listed(rule) = part else {
                continue;
            };
            let sum = rule.sum(hkl);
            if sum == 0 {
                return None;
            }
            if rule.rest(sum).is_some_and(|rest| rest >= 0) {
                return Some(i);
            }
        }
        None
    }

    /// The shift by one kind of parts.
    fn of_kind(&self, ray: &Ray, values: &[f64], on_axis: bool) -> Option<Effect> {
        let is_on_axis = |part: &ShiftPart| matches!(part, ShiftPart::Angle(_));
        let mut kinds = self.parts.iter().map(is_on_axis);
        if ray.phase != self.phase || !kinds.any(|own| own == on_axis) {
            return None;
        }
        let metric = Metric::new(ray.cell);
        let theta = (0.5 * ray.two_theta).to_radians();
        let tan = theta.tan();
        let (q, q_by_cell) = metric.q_squared(ray.hkl);
        let per_d2 = 0.02 / q;
        let by_angle = 0.5 * 1.0_f64.to_radians() / theta.cos().powi(2);
        let selected = |s: &Selector| s.value(ray, &metric, &self.rotations);
        let is_listed = |part| matches!(part, &ShiftPart::Listed(_) | &ShiftPart::ListedForm(_));
        let listed = (self.parts.iter().any(is_listed))
            .then(|| self.listing.of(ray))
            .flatten();
        let first = listed.and_then(|hkl| self.first_listed(hkl));
        // `unit` d² tan θ
        let spaced = |unit: f64| {
            let f = per_d2 * unit;
            (f * tan, f * by_angle, q_by_cell.map(|by| -f * tan * by / q))
        };
        let mut effect = Effect::constant(0.0, values.len());
        for (i, (part, p)) in self.parts.iter().zip(values).enumerate() {
            if is_on_axis(part) != on_axis {
                continue;
            }
            let (factor, slope, by_cell) = match part {
                ShiftPart::Angle(selector) => {
                    let (value, by_cell) = selected(selector);
                    (value, 0.0, by_cell)
                }
                ShiftPart::Spacing(selector) => spaced(selected(selector).0),
                ShiftPart::Form(form) => spaced(form.value(ray.hkl)),
                ShiftPart::Listed(_) => spaced(f64::from(u8::from(first == Some(i)))),
                ShiftPart::ListedForm(form) => spaced(listed.map_or(0.0, |hkl| {
                    let [h, k, l] = hkl.map(f64::from);
                    let products = [h * h, k * k, l * l, k * l, h * l, h * k];
                    (form.iter().zip(products))
                        .map(|(&n, product)| f64::from(n) * product)
                        .sum()
                })),
            };
            effect.value += p * factor;
            effect.by_two_theta += p * slope;
            for (total, by) in effect.by_cell.iter_mut().zip(by_cell) {
                *total += p * by;
            }
            effect.by_parameters[i] = factor;
        }
        Some(effect)
    }
}

impl Term for HklShifts {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        let names = self.names.iter();
        names.map(|name| Parameter::new(name, 0.0)).collect()
    }

    fn shift(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        self.of_kind(ray, values, false)
    }

    fn shift_on_axis(&self, ray: &Ray, values: &[f64]) -> Option<Effect> {
        self.of_kind(ray, values, true)
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::LN_2;
    use std::path::Path;

    use super::*;
    use crate::engine::strain::Strain;
    use crate::engine::strain::tests::laue_classes;
    use crate::engine::terms::tests::{RAY, check_at};

    const INDICES: [[f64; 3]; 6] = [
        [1.0, 2.0, 3.0],
        [5.0, -2.0, 1.0],
        [0.0, 3.0, -4.0],
        [7.0, 7.0, 2.0],
        [0.0, 0.0, 1.0],
        [1.5, 0.27, -1.0],
    ];
    const FAULT: HklRule = HklRule {
        coefficients: [1, 1, 0],
        modulus: 2,
        remainder: 1,
    };

    fn phase(file: &str) -> Phase {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data");
        Phase::from_cif("g", &data.join(file)).unwrap()
    }

    fn defaults(term: &dyn Term) -> Vec<f64> {
        term.parameters().iter().map(|p| p.default).collect()
    }

    #[test]
    fn a_width_of_satellites_is_that_of_a_lorentzian_size() {
        let mut phase = phase("general.cif");
        assert!(SatelliteSize::new(0, &phase).is_err());
        let wave = |period, wave| crate::engine::Modulated {
            operations: Vec::new(),
            wave,
            further_waves: Vec::new(),
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period,
            atoms: Vec::new(),
        };
        let count = |modulated: crate::engine::Modulated| modulated.numbers().count();
        let commensurate = crate::engine::Period::Commensurate { phase: 0.0 };
        assert_eq!(count(wave(commensurate, [0.0, 0.5, 0.0])), 1);
        assert_eq!(count(wave(commensurate, [0.0, 0.3333, 0.25])), 6);
        assert_eq!(count(wave(commensurate, [0.0, 0.0, 0.4])), 2);
        let two = crate::engine::Period::Incommensurate { order: 2 };
        phase.modulated = Some(wave(two, [0.0, 0.0, 0.31]));
        let term = SatelliteSize::new(0, &phase).unwrap();
        let values = [0.0, 2.0];
        let of = |satellite| Ray {
            kind: crate::engine::RayKind {
                magnetic: false,
                satellite,
                main: None,
            },
            two_theta: 60.0,
            ..RAY
        };
        assert!(term.widths(&of(None), &values).is_none());
        let first = term.widths(&of(Some(1)), &values).unwrap();
        assert_eq!(first.lorentzian.value, 0.0);
        let second = term.widths(&of(Some(2)), &values).unwrap();
        let size = Size::new(0, &phase, 500.0, 1.0, SizeShape::Harmonics(0), &[]).unwrap();
        let same = size.widths(&of(None), &defaults(&size)).unwrap();
        let near = |a: f64, b: f64| assert!((a - b).abs() < 1.0e-12 * b.abs(), "{a} {b}");
        near(second.lorentzian.value, same.lorentzian.value);
        near(second.lorentzian.by_two_theta, same.lorentzian.by_two_theta);
        near(
            second.lorentzian.by_wavelength,
            same.lorentzian.by_wavelength,
        );
        near(
            second.lorentzian.by_parameters[1],
            second.lorentzian.value / 2.0,
        );
        assert_eq!(second.lorentzian.by_parameters[0], 0.0);
    }

    fn all_extra() -> [ExtraSize; 3] {
        [
            ExtraSize::Platelet([1, 0, 2]),
            ExtraSize::Needle([0, 1, 1]),
            ExtraSize::Rule(FAULT),
        ]
    }

    #[test]
    fn a_rule_selects_its_reflections() {
        let rule = |n, m, r| HklRule::new(n, m, r).unwrap();
        for (rule, yes, no) in [
            (FAULT, [2, 1, 5], [1, 1, 0]),
            (rule([1, 0, 0], 0, 2), [-2, 1, 0], [1, 1, 0]),
            (rule([-1, 1, 1], 3, 0), [1, 0, 1], [1, 0, 0]),
            // -h + k + l = 3n + 1 for 0 0 1, and for the opposite of 0 0 2.
            (rule([-1, 1, 1], 3, 1), [0, 0, 2], [0, 0, 3]),
            (rule([1, 1, 0], -2, 1), [0, -1, 0], [0, 0, 1]),
            (rule([0, 0, 1], 0, 0), [3, 1, 0], [0, 0, 1]),
        ] {
            assert!(rule.holds(yes) && !rule.holds(no), "{rule:?}");
            assert!(rule.holds(yes.map(|i: i32| -i)));
        }
        assert_eq!(HklRule::new([0; 3], 2, 1), None);
        let largest = rule([i32::MAX; 3], i32::MIN, i32::MIN);
        let _ = largest.holds([i32::MAX; 3]);
    }

    #[test]
    fn a_satellite_follows_the_rule_of_its_main_reflection() {
        let phase = phase("general.cif");
        let rule = HklRule::new([0, 0, 1], 2, 1).unwrap();
        let extra = [ExtraSize::Rule(rule)];
        let size = Size::new(0, &phase, 500.0, 1.0, SizeShape::Harmonics(0), &extra).unwrap();
        let shifts = HklShifts::new(0, &phase, &[HklShift::Rule(rule)]).unwrap();
        for (main, hkl, holds) in [
            ([1, 0, 1], [1.0, 0.0, 1.31], true),
            ([1, 0, 2], [1.0, 0.0, 1.69], false),
            // By k = 0 0 1, where the indices of the satellite are whole too.
            ([1, 0, 1], [1.0, 0.0, 2.0], true),
            ([1, 0, 2], [1.0, 0.0, 3.0], false),
        ] {
            let mut ray = Ray {
                hkl,
                two_theta: 60.0,
                ..RAY
            };
            ray.kind.satellite = Some(1);
            ray.kind.main = Some(main);
            let widths = size.widths(&ray, &defaults(&size)).unwrap();
            assert_eq!(widths.lorentzian.by_parameters[1] > 0.0, holds, "{hkl:?}");
            let shift = shifts.shift(&ray, &[1.0]).unwrap();
            assert_eq!(shift.value > 0.0, holds, "{hkl:?}");
        }
    }

    #[test]
    fn satellites_take_their_place_among_the_listed_rules() {
        let phase = phase("general.cif");
        let odd = ExtraSize::Listed(
            ListedSize::new(HklRule::new([0, 0, 1], 2, 1).unwrap(), None).unwrap(),
        );
        for (extra, of_odd, of_even) in [
            ([ExtraSize::Satellites, odd], 1, 1),
            ([odd, ExtraSize::Satellites], 1, 2),
        ] {
            let shape = SizeShape::Harmonics(0);
            let size = Size::new(0, &phase, 500.0, 1.0, shape, &extra).unwrap();
            let acting = |satellite, main: [i32; 3]| {
                let mut ray = Ray {
                    hkl: main.map(f64::from),
                    two_theta: 60.0,
                    ..RAY
                };
                ray.kind.satellite = satellite;
                ray.kind.main = Some(main);
                let widths = size.widths(&ray, &defaults(&size)).unwrap();
                let slopes = widths.lorentzian.by_parameters;
                (1..=2).filter(|&i| slopes[i] > 0.0).collect::<Vec<_>>()
            };
            assert_eq!(acting(Some(1), [1, 0, 1]), [of_odd], "{extra:?}");
            assert_eq!(acting(Some(1), [1, 0, 2]), [of_even], "{extra:?}");
            let place = 1 + usize::from(extra[0] != odd);
            assert_eq!(acting(None, [1, 0, 1]), [place], "{extra:?}");
            assert_eq!(acting(None, [1, 0, 2]), [0; 0], "{extra:?}");
        }
    }

    /// Everything the terms are made of, for every operation of every class.
    #[test]
    fn the_parts_are_the_same_for_equivalent_reflections() {
        for class in laue_classes() {
            let geometry = unit_cell(class.cell).geometry().unwrap();
            let metric = Metric::new(class.cell);
            let shapes = [
                Shape::Harmonics(Basis::new(&class.rotations, class.cell, 8)),
                Shape::Quadratic(invariants(&class.rotations, 2)),
            ];
            let selectors = [
                Selector::Cosine([1, 0, 2]),
                Selector::Sine([0, 1, 1]),
                Selector::Rule(FAULT),
            ];
            let all = |hkl| {
                let mut all: Vec<f64> = (shapes.iter())
                    .flat_map(|s| s.values(hkl, class.cell))
                    .map(|(value, _)| value)
                    .collect();
                let ray = Ray { hkl, ..RAY };
                let selected = |s: &Selector| s.value(&ray, &metric, &class.rotations).0;
                all.extend(selectors.iter().map(selected));
                all
            };
            for hkl in INDICES {
                let own = all(hkl);
                for rotation in &class.rotations {
                    for (a, b) in own.iter().zip(all(image(hkl, rotation))) {
                        assert!((a - b).abs() < 1e-12, "{} {hkl:?} {a} {b}", class.name);
                    }
                }
            }
            for shape in &shapes {
                let one = shape.one(&geometry);
                for hkl in INDICES {
                    let values = shape.values(hkl, class.cell);
                    let sum: f64 = one.iter().zip(values).map(|(a, (b, _))| a * b).sum();
                    assert!((sum - 1.0).abs() < 1e-12, "{} {hkl:?}", class.name);
                }
            }
        }
    }

    #[test]
    fn plates_are_thin_along_their_normal_and_needles_across() {
        let phase = phase("corundum.cif");
        let part = |extra, hkl| {
            let size = Size::new(0, &phase, 500.0, 1.0, SizeShape::Harmonics(0), &[extra]).unwrap();
            let cell = phase.cell();
            let ray = Ray { hkl, cell, ..RAY };
            let slopes = size.widths(&ray, &defaults(&size)).unwrap().lorentzian;
            slopes.by_parameters[1] / slopes.by_parameters[0]
        };
        for (hkl, plate, needle) in [([0.0, 0.0, 6.0], 1.0, 0.0), ([1.0, 1.0, 0.0], 0.0, 1.0)] {
            assert!((part(ExtraSize::Platelet([0, 0, 1]), hkl) - plate).abs() < 1e-12);
            assert!((part(ExtraSize::Needle([0, 0, 1]), hkl) - needle).abs() < 1e-12);
        }
    }

    #[test]
    fn size_matches_finite_differences() {
        for (file, cell) in [("general.cif", RAY.cell), ("corundum.cif", [0.0; 6])] {
            let phase = phase(file);
            let cell = if cell[0] > 0.0 { cell } else { phase.cell() };
            for shape in [SizeShape::Harmonics(4), SizeShape::Quadratic] {
                for mixing in [0.0, 0.3, 1.0] {
                    let size = Size::new(0, &phase, 200.0, 0.5, shape, &all_extra()).unwrap();
                    let mut values = defaults(&size);
                    let count = values.len();
                    for (i, value) in values.iter_mut().enumerate() {
                        *value += 0.02 * i as f64;
                    }
                    values[count - 1] = mixing;
                    let ray = Ray { cell, ..RAY };
                    let widths = |ray: &Ray, v: &[f64]| size.widths(ray, v).unwrap();
                    check_at("variance", &ray, &values, &|r, v| widths(r, v).variance);
                    check_at("lorentzian", &ray, &values, &|r, v| widths(r, v).lorentzian);
                }
            }
        }
    }

    #[test]
    fn shifts_match_finite_differences() {
        let kinds = [
            HklShift::Cosine([1, 0, 2]),
            HklShift::Sine([0, 1, 1]),
            HklShift::Rule(FAULT),
            HklShift::Form(2),
            HklShift::Form(4),
            HklShift::Listed(HklRule::new([1, 0, 0], 1, 1).unwrap()),
            HklShift::ListedForm([1, 1, 1, 2, 1, -1]),
        ];
        let shifts = HklShifts::new(0, &phase("general.cif"), &kinds).unwrap();
        let values: Vec<f64> = (0..shifts.names.len())
            .map(|i| 0.02 + 0.01 * i as f64)
            .collect();
        let other = Ray { phase: 1, ..RAY };
        for (what, part) in [
            ("shift", HklShifts::shift as fn(&_, &_, &[f64]) -> _),
            ("shift on the axis", HklShifts::shift_on_axis),
        ] {
            check_at(what, &RAY, &values, &|ray, v| {
                part(&shifts, ray, v).unwrap()
            });
            let none = part(&shifts, &RAY, &vec![0.0; values.len()]).unwrap();
            assert_eq!(none.value, 0.0);
            assert!(part(&shifts, &other, &values).is_none());
        }
    }

    #[test]
    fn the_first_listed_rule_that_holds_counts() {
        // Of the class mmm, where h, k and l of the listed reflection are 0 or more.
        let phase = phase("general.cif");
        let rule = |n, m, r| HklShift::Listed(HklRule::new(n, m, r).unwrap());
        let kinds = [
            rule([1, 0, -1], 3, 1),
            rule([0, 1, 0], 2, 1),
            HklShift::ListedForm([1, 0, 0, 0, -1, 0]),
        ];
        let shifts = HklShifts::new(0, &phase, &kinds).unwrap();
        let names = ["g/shift_rule1", "g/shift_rule2", "g/shift_form1"];
        assert_eq!(shifts.names, names);
        for (hkl, first, form) in [
            ([1, 0, 0], Some(0), 1.0),
            ([5, 2, 1], Some(0), 20.0),
            // Both hold.
            ([2, 1, 1], Some(0), 2.0),
            ([3, 1, 1], Some(1), 6.0),
            // The sum of the opposite one is 1.
            ([0, 1, 1], Some(1), 0.0),
            ([0, 0, 1], None, 0.0),
            // A sum of 0 ends the search.
            ([1, 1, 1], None, 0.0),
        ] {
            let [h, k, l] = hkl;
            for image in [hkl, [-h, k, l], [h, -k, l], [-h, -k, -l]] {
                let ray = Ray {
                    hkl: image.map(f64::from),
                    cell: phase.cell(),
                    two_theta: 60.0,
                    ..RAY
                };
                let q = Metric::new(ray.cell).q_squared(ray.hkl).0;
                let unit = 0.02 / q * 30.0_f64.to_radians().tan();
                let expected = [0, 1].map(|i| if first == Some(i) { unit } else { 0.0 });
                let found = shifts.shift(&ray, &[1.0; 3]).unwrap().by_parameters;
                assert_eq!(found[..2], expected, "{image:?}");
                assert!((found[2] - unit * form).abs() < 1e-15, "{image:?}");
            }
        }
    }

    #[test]
    fn the_first_listed_size_that_holds_counts() {
        let phase = phase("general.cif");
        let listed = |n, m, r| {
            ExtraSize::Listed(ListedSize::new(HklRule::new(n, m, r).unwrap(), None).unwrap())
        };
        let extra = [
            listed([1, 0, -1], 3, 1),
            ExtraSize::Rule(HklRule::new([0, 0, 1], 0, 0).unwrap()),
            listed([0, 1, 0], 2, 1),
        ];
        let size = Size::new(0, &phase, 100.0, 1.0, SizeShape::Harmonics(0), &extra).unwrap();
        let names: Vec<String> = size.parameters().into_iter().map(|own| own.name).collect();
        assert_eq!(
            names[1..4],
            ["g/size_rule1", "g/size_rule2", "g/size_rule3"]
        );
        for (hkl, own) in [
            ([1, 0, 0], [1.0, 1.0, 0.0]),
            // The first and the third hold.
            ([2, 1, 1], [1.0, 0.0, 0.0]),
            // By the opposite indices.
            ([0, 1, 1], [1.0, 0.0, 0.0]),
            ([3, 1, 3], [0.0, 0.0, 1.0]),
            ([3, 2, 3], [0.0, 0.0, 0.0]),
        ] {
            let [h, k, l] = hkl;
            for image in [hkl, [-h, k, l], [h, -k, l], [-h, -k, -l]] {
                let ray = Ray {
                    hkl: image.map(f64::from),
                    cell: phase.cell(),
                    two_theta: 60.0,
                    ..RAY
                };
                // A rule whose own size is 0 keeps the later ones out all the same.
                let widths = size.widths(&ray, &[0.0, 0.0, 0.0, 5.0, 1.0]).unwrap();
                let by = &widths.lorentzian.by_parameters;
                assert_eq!([1, 2, 3].map(|i| by[i] / by[0]), own, "{image:?}");
                assert_eq!(widths.lorentzian.value > 0.0, own[2] > 0.0, "{image:?}");
            }
        }
        let other = super::tests::phase("rhombohedral.cif");
        let own = [listed([1, 0, 0], 2, 1)];
        let refused = Size::new(0, &other, 100.0, 1.0, SizeShape::Harmonics(0), &own);
        let reason = refused.unwrap_err().to_string();
        assert!(reason.contains("a listed size"), "{reason}");
    }

    #[test]
    fn a_listed_size_asks_the_signs_of_the_indices() {
        // Of the class -1, where l of the listed reflection is 0 or more.
        let phase = phase("oblique.cif");
        let rule = |signs| ListedSize::new(HklRule::new([1, 0, 1], 2, 0).unwrap(), signs);
        let by = |signs, hkl: [i32; 3]| {
            let extra = [ExtraSize::Listed(rule(signs).unwrap())];
            let size = Size::new(0, &phase, 100.0, 1.0, SizeShape::Harmonics(0), &extra).unwrap();
            let ray = Ray {
                hkl: hkl.map(f64::from),
                cell: phase.cell(),
                two_theta: 60.0,
                ..RAY
            };
            let widths = size.widths(&ray, &[0.0, 0.0, 1.0]).unwrap();
            widths.lorentzian.by_parameters[1] > 0.0
        };
        let signs = Some([-1, 0, 1]);
        for (hkl, plain, own) in [
            ([-1, 0, 1], true, true),
            ([1, 0, -1], true, true),
            ([-3, 0, 1], true, true),
            // The sum does not hold.
            ([-2, 0, 1], false, false),
            // The signs do not.
            ([1, 0, 1], true, false),
            ([-1, 1, 1], true, false),
            ([-2, 0, 0], true, false),
        ] {
            assert_eq!([by(None, hkl), by(signs, hkl)], [plain, own], "{hkl:?}");
        }
        assert_eq!(rule(Some([2, 0, 1])), None);
        let read = |text| serde_json::from_str::<ListedSize>(text);
        let text = r#"{"coefficients":[1,0,1],"modulus":2,"remainder":0,"signs":[-1,0,1]}"#;
        assert_eq!(read(text).unwrap(), rule(signs).unwrap());
        assert_eq!(serde_json::to_string(&rule(signs)).unwrap(), text);
        assert_eq!(
            read(r#"{"coefficients":[1,0,1],"modulus":2}"#).unwrap(),
            rule(None).unwrap()
        );
        assert!(read(&text.replace("-1", "-2")).is_err());
    }

    #[test]
    fn a_listed_shift_needs_a_known_setting() {
        let known = phase("corundum.cif");
        let listed = [HklShift::ListedForm([1, 1, 1, 0, 0, 0])];
        assert!(HklShifts::new(0, &known, &listed).is_ok());
        assert!(HklShifts::new(0, &known, &[HklShift::ListedForm([0; 6])]).is_err());
        let other = phase("rhombohedral.cif");
        let reason = HklShifts::new(0, &other, &listed).unwrap_err().to_string();
        assert!(reason.contains("setting of the axes"), "{reason}");
    }

    /// The shift of a form that is a change of the lattice is the shift of the new lattice.
    #[test]
    fn a_quadratic_shift_is_a_small_change_of_the_cell() {
        let phase = phase("fluorite.cif");
        let shifts = HklShifts::new(0, &phase, &[HklShift::Form(2)]).unwrap();
        assert_eq!(shifts.names, ["g/shift_200"]);
        let a = phase.cell()[0];
        let ray = Ray {
            hkl: [3.0, 1.0, 1.0],
            cell: phase.cell(),
            ..RAY
        };
        let bragg = |a: f64| {
            let d = a / 11.0_f64.sqrt();
            2.0 * (0.5 * ray.line.wavelength / d).asin().to_degrees()
        };
        let two_theta = bragg(a);
        const CHANGE: f64 = 1.0e-6;
        let expected = bragg(a * (1.0 - CHANGE)) - two_theta;
        // Δ(1/d²) = 2·10⁻⁶ / a² · (h² + k² + l²)
        let p = (2.0 * CHANGE / (a * a)).to_degrees() / 0.02;
        let found = shifts.shift(&Ray { two_theta, ..ray }, &[p]).unwrap().value;
        assert!((found / expected - 1.0).abs() < 1e-5, "{found} {expected}");
    }

    /// Balzar et al., J. Appl. Cryst. 37 (2004) 911, Table 4 for the ESRF data: a volume-weighted
    /// size of 223 Å with a Gaussian share, by their eqs. (9) and (18) for the breadths, and the
    /// strain e = 1.5·10⁻⁴.
    #[test]
    fn a_cubic_size_is_that_of_the_round_robin() {
        const SIZE: f64 = 223.0;
        let phase = phase("fluorite.cif");
        for shape in [
            SizeShape::Harmonics(0),
            SizeShape::Harmonics(6),
            SizeShape::Quadratic,
        ] {
            for mixing in [0.0, 1.0] {
                let size = Size::new(0, &phase, SIZE, mixing, shape, &[]).unwrap();
                let values = defaults(&size);
                for hkl in [[1.0, 1.0, 1.0], [2.0, 0.0, 0.0], [5.0, 3.0, 1.0]] {
                    let ray = Ray {
                        hkl,
                        cell: phase.cell(),
                        two_theta: 70.0,
                        ..RAY
                    };
                    let widths = size.widths(&ray, &values).unwrap();
                    let breadth = match mixing > 0.5 {
                        true => widths.lorentzian.value * PI / 2.0,
                        false => {
                            let fwhm = (8.0 * LN_2 * widths.variance.value).sqrt();
                            fwhm * (PI / LN_2).sqrt() / 2.0
                        }
                    };
                    let expected = ray.line.wavelength / (SIZE * 35.0_f64.to_radians().cos());
                    assert!((breadth / expected.to_degrees() - 1.0).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn a_direction_without_size_has_no_width() {
        let phase = phase("corundum.cif");
        let size = Size::new(0, &phase, 100.0, 0.5, SizeShape::Quadratic, &[]).unwrap();
        let names: Vec<String> = size.parameters().into_iter().map(|p| p.name).collect();
        assert_eq!(names, ["g/size_200", "g/size_002", "g/size_mixing"]);
        let ray = Ray {
            hkl: [0.0, 0.0, 6.0],
            cell: phase.cell(),
            two_theta: 60.0,
            ..RAY
        };
        let mut values = defaults(&size);
        for (along, allowed) in [(0.0, true), (-1.0, false)] {
            values[1] = along;
            let widths = size.widths(&ray, &values).unwrap();
            assert_eq!([widths.variance.value, widths.lorentzian.value], [0.0; 2]);
            assert_eq!(widths.lorentzian.by_parameters[1] > 0.0, allowed);
            let least = |c: &Condition| {
                let sum: f64 = c.terms.iter().zip(&values).map(|((_, x), v)| x * v).sum();
                sum >= -c.slack
            };
            assert_eq!(size.conditions(&values).iter().all(least), allowed);
        }
    }

    #[test]
    fn what_cannot_be_is_refused() {
        let phase = phase("general.cif");
        let size = |diameter, mixing, shape, extra: &[ExtraSize]| {
            Size::new(0, &phase, diameter, mixing, shape, extra).is_err()
        };
        let one = SizeShape::Harmonics(0);
        assert!(size(0.0, 0.5, one, &[]));
        assert!(size(f64::NAN, 0.5, one, &[]));
        assert!(size(100.0, 1.5, one, &[]));
        assert!(size(100.0, 0.5, SizeShape::Harmonics(3), &[]));
        assert!(size(100.0, 0.5, one, &[ExtraSize::Platelet([0; 3])]));
        assert!(!size(100.0, 0.5, one, &all_extra()));
        for shift in [HklShift::Sine([0; 3]), HklShift::Form(3)] {
            assert!(HklShifts::new(0, &phase, &[shift]).is_err());
        }
        let other = Ray { phase: 1, ..RAY };
        let size = Size::new(0, &phase, 100.0, 0.5, one, &[]).unwrap();
        assert!(size.widths(&other, &defaults(&size)).is_none());
        let strain = Strain::new(0, &phase, 1.0e-3, 0.5).unwrap();
        let names = |term: &dyn Term| term.parameters().into_iter().map(|p| p.name);
        assert!(names(&size).all(|name| names(&strain).all(|other| other != name)));
    }
}
