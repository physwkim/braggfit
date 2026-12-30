//! Strain broadening that depends on the direction in the crystal.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::LN_2;

use phasesmith_crystallography::CellGeometry;
use serde::{Deserialize, Serialize};

use crate::engine::harmonics::{Basis, HIGHEST, Metric};
use crate::engine::model::{Phase, unit_cell};
use crate::engine::size::{Angle, Sloped, linear_widths};
use crate::engine::terms::{
    Breadths, Condition, Effect, Parameter, Ray, Sample, Term, TermSpec, Widths,
};
use crate::engine::{EngineError, upstream};

pub(crate) type Rotation = [[i32; 3]; 3];

/// S_HKL are refined in units of this (Å⁻⁴).
const UNIT: f64 = 1.0e-8;
/// Indices up to this one stand for all directions where a width must not be negative.
const GRID: i32 = 4;

/// The indices of an equivalent reflection.
pub(crate) fn image(hkl: [f64; 3], rotation: &Rotation) -> [f64; 3] {
    std::array::from_fn(|j| (0..3).map(|i| hkl[i] * f64::from(rotation[i][j])).sum())
}

/// Coefficients of h^H k^K l^L by [H, K, L].
type Polynomial = BTreeMap<[u8; 3], f64>;

fn product(a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut product = Polynomial::new();
    for (p, x) in a {
        for (q, y) in b {
            *product
                .entry(std::array::from_fn(|i| p[i] + q[i]))
                .or_default() += x * y;
        }
    }
    product
}

fn monomials(degree: u8) -> Vec<[u8; 3]> {
    let mut all: Vec<[u8; 3]> = (0..=degree)
        .flat_map(|h| (0..=degree - h).map(move |k| [h, k, degree - h - k]))
        .collect();
    all.sort_by_key(|&powers| {
        let mut falling = powers;
        falling.sort_unstable();
        falling.reverse();
        let odd = powers.iter().filter(|&p| p % 2 == 1).count();
        (odd, std::cmp::Reverse((falling, powers)))
    });
    all
}

/// A polynomial in h, k, l that the symmetry keeps.
#[derive(Clone, Debug)]
pub(crate) struct Invariant {
    /// The monomial whose coefficient is the free one: it is 1 here and 0 in the other invariants.
    pub powers: [u8; 3],
    terms: Vec<([u8; 3], f64)>,
}

impl Invariant {
    pub fn value(&self, x: [f64; 3]) -> f64 {
        let term = |(powers, c): &([u8; 3], f64)| {
            c * (0..3).map(|i| x[i].powi(powers[i].into())).product::<f64>()
        };
        self.terms.iter().map(term).sum()
    }

    /// The exponents as in S_HKL.
    pub fn label(&self) -> String {
        self.powers.iter().map(u8::to_string).collect()
    }
}

/// All invariants of one degree: the reduced echelon form of the monomials averaged over the
/// rotations, which act on the indices from the right.
pub(crate) fn invariants(rotations: &[Rotation], degree: u8) -> Vec<Invariant> {
    let monomials = monomials(degree);
    let mut rows: Vec<Vec<f64>> = Vec::new();
    for powers in &monomials {
        let mut sum = Polynomial::new();
        for rotation in rotations {
            let mut image = Polynomial::from([([0; 3], 1.0)]);
            for (j, &power) in powers.iter().enumerate() {
                let index: Polynomial = (0..3)
                    .map(|i| {
                        let mut unit = [0; 3];
                        unit[i] = 1;
                        (unit, f64::from(rotation[i][j]))
                    })
                    .collect();
                for _ in 0..power {
                    image = product(&image, &index);
                }
            }
            for (powers, c) in image {
                *sum.entry(powers).or_default() += c;
            }
        }
        let coefficient = |m| sum.get(m).copied().unwrap_or(0.0);
        rows.push(monomials.iter().map(coefficient).collect());
    }
    let mut pivots: Vec<usize> = Vec::new();
    for column in 0..monomials.len() {
        let done = pivots.len();
        let size = |row: &Vec<f64>| row[column].abs();
        let Some(best) =
            (done..rows.len()).max_by(|&a, &b| size(&rows[a]).total_cmp(&size(&rows[b])))
        else {
            break;
        };
        if size(&rows[best]) < 1.0e-9 {
            continue;
        }
        rows.swap(done, best);
        let scale = rows[done][column];
        for x in &mut rows[done] {
            *x /= scale;
        }
        let pivot = rows[done].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            let factor = row[column];
            if i != done {
                for (x, p) in row.iter_mut().zip(&pivot) {
                    *x -= factor * p;
                }
            }
        }
        pivots.push(column);
    }
    (pivots.iter().zip(&rows))
        .map(|(&pivot, row)| Invariant {
            powers: monomials[pivot],
            terms: (monomials.iter().copied().zip(row.iter().copied()))
                .filter(|(_, c)| c.abs() > 1.0e-9)
                .collect(),
        })
        .collect()
}

/// Of the variance over 1/d⁴ in units of 10⁻⁸.
const SLACK: f64 = 1.0e-9;

/// One reflection for each family of directions with indices up to [`GRID`].
pub(crate) fn directions(phase: &Phase) -> Result<Vec<[i32; 3]>, EngineError> {
    let mut seen = BTreeSet::new();
    let mut found = Vec::new();
    for h in -GRID..=GRID {
        for k in -GRID..=GRID {
            for l in -GRID..=GRID {
                let hkl = [h, k, l];
                let multiple = (2..=GRID).any(|n| hkl.iter().all(|i| i % n == 0));
                if multiple || seen.contains(&hkl) {
                    continue;
                }
                let group = &phase.structure.space_group;
                let family = group.reflection_orbit(hkl, true).map_err(upstream)?;
                seen.extend(family.iter().flat_map(|&m| [m, m.map(|i| -i)]));
                found.push(hkl);
            }
        }
    }
    Ok(found)
}

pub(crate) fn geometry(phase: &Phase) -> Result<CellGeometry, EngineError> {
    let geometry = unit_cell(phase.cell()).geometry();
    geometry.map_err(upstream)
}

/// The coefficients of 1/d⁴.
fn isotropic(quartics: &[Invariant], geometry: &CellGeometry) -> Vec<f64> {
    let mut square = Polynomial::new();
    for (i, row) in geometry.reciprocal_metric.iter().enumerate() {
        for (j, g) in row.iter().enumerate() {
            let mut powers = [0; 3];
            powers[i] += 1;
            powers[j] += 1;
            *square.entry(powers).or_default() += g;
        }
    }
    let fourth = product(&square, &square);
    quartics.iter().map(|s| fourth[&s.powers]).collect()
}

/// Spread of the cells among the crystallites: Stephens, J. Appl. Cryst. 32 (1999) 281. The
/// variance of 1/d² is Σ S_HKL h^H k^K l^L with H + K + L = 4, without multiplicity factors, and
/// `<phase>/sHKL` (10⁻⁸ Å⁻⁴) are the coefficients that the symmetry leaves free. Of the width
/// Γ (FWHM) that belongs to it, ξΓ is Lorentzian and (1 - ξ)Γ Gaussian; ξ is
/// `<phase>/strain_mixing`.
///
/// With ξ held at 0 the variance only adds to that of the other terms and may be negative, as long
/// as their sum is not. Γ of a Lorentzian share would be the root of a negative number.
#[derive(Debug)]
pub struct Strain {
    spec: TermSpec,
    phase: usize,
    name: String,
    quartics: Vec<Invariant>,
    start: Vec<f64>,
    mixing: f64,
    /// Values of the quartics over 1/d⁴ where the variance must not be negative.
    positive: Vec<([i32; 3], Vec<f64>)>,
}

impl Strain {
    /// Starts from the same root-mean-square Δd/d, `strain`, in every direction. `index` is the
    /// position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(index: usize, phase: &Phase, strain: f64, mixing: f64) -> Result<Self, EngineError> {
        if !(strain > 0.0 && strain.is_finite() && (0.0..=1.0).contains(&mixing)) {
            return Err(EngineError::Unsupported(format!(
                "{}: the strain needs a start above 0 and a mixing between 0 and 1",
                phase.name
            )));
        }
        let quartics = invariants(phase.structure.space_group.rotations(), 4);
        let geometry = geometry(phase)?;
        let positive = directions(phase)?.into_iter().map(|hkl| {
            let q = geometry.q_squared(hkl);
            let values = quartics
                .iter()
                .map(|s| s.value(hkl.map(f64::from)) / (q * q));
            (hkl, values.collect())
        });
        Ok(Self {
            phase: index,
            spec: TermSpec::Strain {
                phase: index,
                strain,
                mixing,
            },
            name: phase.name.clone(),
            positive: positive.collect(),
            start: (isotropic(&quartics, &geometry).iter())
                .map(|c| 4.0 * strain * strain / UNIT * c)
                .collect(),
            quartics,
            mixing,
        })
    }

    fn names(&self) -> impl Iterator<Item = String> {
        let quartics = self.quartics.iter();
        quartics.map(|s| format!("{}/s{}", self.name, s.label()))
    }
}

impl Term for Strain {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        let mut parameters: Vec<Parameter> = (self.names().zip(&self.start))
            .map(|(name, &start)| Parameter::new(&name, start))
            .collect();
        parameters.push(Parameter {
            limits: [0.0, 1.0],
            ..Parameter::new(&format!("{}/strain_mixing", self.name), self.mixing)
        });
        parameters
    }

    fn conditions(&self, _values: &[f64]) -> Vec<Condition> {
        let condition = |(hkl, values): &([i32; 3], Vec<f64>)| Condition {
            offset: 0.0,
            terms: self.names().zip(values.iter().copied()).collect(),
            beside: Vec::new(),
            slack: SLACK,
            broken: format!(
                "{}: the strain variance is negative along {hkl:?}",
                self.name
            ),
        };
        self.positive.iter().map(condition).collect()
    }

    fn lifts_conditions(&self) -> Option<String> {
        Some(format!("{}/strain_mixing", self.name))
    }

    fn sample(&self, ray: &Ray, values: &[f64], _is_resolved: bool) -> Option<Sample> {
        Some(Sample {
            strain: Breadths::of(&self.widths(ray, values)?),
            ..Sample::default()
        })
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        if ray.phase != self.phase {
            return None;
        }
        let quartics: Vec<f64> = self.quartics.iter().map(|s| s.value(ray.hkl)).collect();
        let (s, mixing) = values.split_at(quartics.len());
        let sum: f64 = s.iter().zip(&quartics).map(|(a, b)| a * b).sum();
        let slopes = quartics.iter().map(|x| UNIT * x).collect();
        let is_signed = mixing[0] == 0.0;
        Some(widths(
            ray,
            (UNIT * sum, [0.0; 6]),
            slopes,
            mixing[0],
            is_signed,
        ))
    }
}

/// Those of a variance of 1/d² (Å⁻⁴), given with its slopes by the cell, and its `slopes` by the
/// parameters before the mixing.
fn widths(
    ray: &Ray,
    (variance, mut by_cell): (f64, [f64; 6]),
    mut slopes: Vec<f64>,
    mixing: f64,
    is_signed: bool,
) -> Widths {
    let (q, q_by_cell) = Metric::new(ray.cell).q_squared(ray.hkl);
    let theta = (0.5 * ray.two_theta).to_radians();
    // d(2θ) = tan θ d(1/d²) / (1/d²)
    let per_q = theta.tan().to_degrees() / q;
    let mut total = variance * per_q * per_q;
    let all = slopes.iter_mut().chain(&mut by_cell);
    all.for_each(|by| *by *= per_q * per_q);
    // Between the directions of the conditions the variance may dip below zero, and by rounding at
    // their border.
    if total < 0.0 && !(is_signed && variance < -UNIT * SLACK * q * q) {
        total = 0.0;
        slopes.fill(0.0);
        by_cell.fill(0.0);
    }
    // d(tan θ)/d(2θ) / tan θ, per degree
    let by_angle = 1.0_f64.to_radians() / (2.0 * theta.sin() * theta.cos());
    let effect = |value: f64, power: f64, by_total: f64, by_mixing: f64| Effect {
        value,
        by_two_theta: power * value * by_angle,
        by_wavelength: 0.0,
        by_cell: std::array::from_fn(|i| by_total * by_cell[i] - power * value * q_by_cell[i] / q),
        by_parameters: (slopes.iter().map(|by| by_total * by))
            .chain([by_mixing])
            .collect(),
    };
    let gaussian = 1.0 - mixing;
    let fwhm = (8.0 * LN_2 * total.max(0.0)).sqrt();
    // The square root has no slope at zero.
    let by_total = if total > 0.0 {
        0.5 * mixing * fwhm / total
    } else {
        0.0
    };
    Widths {
        variance: effect(
            gaussian * gaussian * total,
            2.0,
            gaussian * gaussian,
            -2.0 * gaussian * total,
        ),
        lorentzian: effect(mixing * fwhm, 1.0, by_total, fwhm),
        form: None,
    }
}

/// One of the quantities whose spread is a [`CorrelatedStrain`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StrainComponent {
    /// Coefficients of h², k², l², kl, hl and hk in what 1/d² (Å⁻²) gains by one unit of it:
    /// `[1, 0, 0, 0, 0, 0]` for the first coefficient of 1/d², `[2/a², 0, 0, 0, 0, 0]` for the
    /// relative change of a* at right angles.
    pub form: [f64; 6],
    /// Standard deviation to start from, in its units.
    pub start: f64,
}

impl StrainComponent {
    fn value(&self, [h, k, l]: [f64; 3]) -> f64 {
        let products = [h * h, k * k, l * l, k * l, h * l, h * k];
        self.form.iter().zip(products).map(|(c, x)| c * x).sum()
    }
}

/// Spread of the cells by standard deviations and correlations: Rodríguez-Carvajal,
/// Fernández-Díaz & Martínez, J. Phys. Condens. Matter 3 (1991) 3215. The variance of 1/d² is
/// Σ Cᵢⱼ σᵢ σⱼ Qᵢ Qⱼ with the forms Qᵢ of the components, σᵢ ≥ 0, -1 ≤ Cᵢⱼ ≤ 1 and Cᵢᵢ = 1. Counted
/// from 1, `<phase>/strainI` are the σᵢ in units of 10⁻⁴, `<phase>/strainI_J` the Cᵢⱼ, 0 to start
/// from; `<phase>/strain_mixing` is as in [`Strain`].
///
/// Correlations of three or more components can each be within their limits and still ask for a
/// negative variance; these are refused by the reflections, as for [`Strain`].
#[derive(Debug)]
pub struct CorrelatedStrain {
    spec: TermSpec,
    phase: usize,
    name: String,
    components: Vec<StrainComponent>,
    mixing: f64,
    /// The forms over 1/d² where the variance must not be negative.
    positive: Vec<([i32; 3], Vec<f64>)>,
}

impl CorrelatedStrain {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(
        index: usize,
        phase: &Phase,
        components: &[StrainComponent],
        mixing: f64,
    ) -> Result<Self, EngineError> {
        let refuse = |reason: &str| {
            let text = format!("{}: the correlated strain {reason}", phase.name);
            Err(EngineError::Unsupported(text))
        };
        if components.is_empty() || !(0.0..=1.0).contains(&mixing) {
            return refuse("needs a component and a mixing between 0 and 1");
        }
        for StrainComponent { form, start } in components {
            if !(form.iter().all(|c| c.is_finite()) && form.iter().any(|c| *c != 0.0)) {
                return refuse("has a component without a form");
            }
            if !(*start > 0.0 && start.is_finite()) {
                return refuse("needs starts above 0");
            }
        }
        let forms = |hkl| -> Vec<f64> { components.iter().map(|c| c.value(hkl)).collect() };
        // Fourth degree has 15 coefficients; a point without a relation among its powers tells
        // two such polynomials apart.
        let point = [1.0, std::f64::consts::PI, std::f64::consts::E];
        let own = forms(point);
        for rotation in phase.structure.space_group.rotations() {
            let turned = forms(image(point, rotation));
            for (i, j) in pairs(own.len()).chain((0..own.len()).map(|i| (i, i))) {
                let size = (own[i] * own[j]).abs().max((turned[i] * turned[j]).abs());
                if (own[i] * own[j] - turned[i] * turned[j]).abs() > 1.0e-6 * size {
                    return refuse("has forms without the symmetry of the space group");
                }
            }
        }
        let mut positive = Vec::new();
        // Two cannot do it within the limits.
        if components.len() > 2 {
            let geometry = geometry(phase)?;
            for hkl in directions(phase)? {
                let q = geometry.q_squared(hkl);
                let values = forms(hkl.map(f64::from));
                positive.push((hkl, values.iter().map(|x| x / q).collect()));
            }
        }
        Ok(Self {
            spec: TermSpec::CorrelatedStrain {
                phase: index,
                components: components.to_vec(),
                mixing,
            },
            phase: index,
            name: phase.name.clone(),
            components: components.to_vec(),
            mixing,
            positive,
        })
    }

    fn names(&self) -> Vec<String> {
        let count = self.components.len();
        let single = (1..=count).map(|i| format!("{}/strain{i}", self.name));
        let pair = pairs(count).map(|(i, j)| format!("{}/strain{}_{}", self.name, i + 1, j + 1));
        single.chain(pair).collect()
    }

    /// Σ Cᵢⱼ σᵢ σⱼ Qᵢ Qⱼ and its slopes by the σᵢ and Cᵢⱼ.
    fn variance(&self, forms: &[f64], values: &[f64]) -> (f64, Vec<f64>) {
        let count = forms.len();
        let (sigma, correlations) = values.split_at(count);
        let parts: Vec<f64> = sigma.iter().zip(forms).map(|(s, q)| s * q).collect();
        let mut total: f64 = parts.iter().map(|x| x * x).sum();
        let mut slopes: Vec<f64> = parts.iter().zip(forms).map(|(x, q)| 2.0 * q * x).collect();
        for ((i, j), c) in pairs(count).zip(correlations) {
            total += 2.0 * c * parts[i] * parts[j];
            slopes[i] += 2.0 * forms[i] * c * parts[j];
            slopes[j] += 2.0 * forms[j] * c * parts[i];
            slopes.push(2.0 * parts[i] * parts[j]);
        }
        (total, slopes)
    }
}

/// i < j
fn pairs(count: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..count).flat_map(move |i| (i + 1..count).map(move |j| (i, j)))
}

impl Term for CorrelatedStrain {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        let count = self.components.len();
        let starts = self.components.iter().map(|c| c.start / UNIT.sqrt());
        let mut parameters: Vec<Parameter> = (self.names().iter().enumerate())
            .zip(starts.chain(std::iter::repeat(0.0)))
            .map(|((i, name), start)| Parameter {
                limits: match i < count {
                    true => [0.0, f64::INFINITY],
                    false => [-1.0, 1.0],
                },
                ..Parameter::new(name, start)
            })
            .collect();
        parameters.push(Parameter {
            limits: [0.0, 1.0],
            ..Parameter::new(&format!("{}/strain_mixing", self.name), self.mixing)
        });
        parameters
    }

    fn conditions(&self, values: &[f64]) -> Vec<Condition> {
        let names = self.names();
        let count = self.components.len();
        let condition = |(hkl, forms): &([i32; 3], Vec<f64>)| {
            // The variance over S = Σ σᵢ |Qᵢ| has its sign and is of the first degree in σ, so
            // that its tangent lets all σ go to 0.
            let size: f64 = values.iter().zip(forms).map(|(s, q)| s * q.abs()).sum();
            if size <= 0.0 {
                return None;
            }
            let (variance, slopes) = self.variance(forms, &values[..names.len()]);
            let ratio = variance / size;
            let mut offset = ratio;
            let mut terms = Vec::new();
            for (i, name) in names.iter().enumerate() {
                let by_size = if i < count { forms[i].abs() } else { 0.0 };
                let slope = (slopes[i] - ratio * by_size) / size;
                offset -= slope * values[i];
                terms.push((name.clone(), slope));
            }
            Some(Condition {
                offset,
                terms,
                beside: Vec::new(),
                slack: 1.0e-9 * size,
                broken: format!(
                    "{}: the strain variance is negative along {hkl:?} with these correlations",
                    self.name
                ),
            })
        };
        self.positive.iter().filter_map(condition).collect()
    }

    fn sample(&self, ray: &Ray, values: &[f64], _is_resolved: bool) -> Option<Sample> {
        Some(Sample {
            strain: Breadths::of(&self.widths(ray, values)?),
            ..Sample::default()
        })
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        if ray.phase != self.phase {
            return None;
        }
        let forms: Vec<f64> = self.components.iter().map(|c| c.value(ray.hkl)).collect();
        let (mixing, own) = values.split_last()?;
        let (variance, mut slopes) = self.variance(&forms, own);
        slopes.iter_mut().for_each(|by| *by *= UNIT);
        Some(widths(
            ray,
            (UNIT * variance, [0.0; 6]),
            slopes,
            *mixing,
            false,
        ))
    }
}

/// How the spread of Δd/d depends on the direction or the indices of a reflection.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StrainLaw {
    /// The same everywhere.
    Uniform,
    /// The lattice is stretched along this vector: Δd/d goes with cos² of the angle φ to it.
    /// FullProf Manual, strain models 3 and 4 with the diagonals of the a b plane.
    Stretch([i32; 3]),
    /// Δd/d goes with cos φ. FullProf Manual, strain model 7.
    Cosine([i32; 3]),
    /// The variance goes with l⁴ / (h² + k² + l²)². After Thompson, Reilly & Hastings,
    /// J. Less-Common Met. 129 (1987) 105, eq. 14, for LaNi₅, as the next four. There the sum of
    /// the parts is a variance, and single ones are below 0.
    #[serde(rename = "l4")]
    L4,
    /// (h²l² + k²l²) / (h² + k² + l²)², the third part as derived there, eq. A4.
    #[serde(rename = "h2l2_k2l2")]
    H2l2K2l2,
    /// (h²k² + k²l²) / (h² + k² + l²)², the third part as printed in eq. 14, which is not the same
    /// for h and k.
    #[serde(rename = "h2k2_k2l2")]
    H2k2K2l2,
    /// h²k² + k²l² / (h² + k² + l²)², which grows with the order of a reflection. FullProf has it
    /// in strain model 9 in the place of [`Self::H2k2K2l2`].
    #[serde(rename = "h2k2_plus_k2l2_over_n2")]
    H2k2PlusK2l2OverN2,
    /// h²k² / (h² + k² + l²)²
    #[serde(rename = "h2k2")]
    H2k2,
}

impl StrainLaw {
    /// Whether a part is a term of a polynomial, which only as a whole is a variance. That without
    /// a common denominator would outgrow the others at high orders.
    fn is_signed(self) -> bool {
        matches!(
            self,
            Self::L4 | Self::H2l2K2l2 | Self::H2k2K2l2 | Self::H2k2
        )
    }

    /// The variance of Δd/d for one unit of the parameter, with its slopes by the cell.
    fn value(self, hkl: [f64; 3], metric: &Metric) -> (f64, [f64; 6]) {
        let [h2, k2, l2] = hkl.map(|i| i * i);
        let by_indices = |x: f64| (x / (h2 + k2 + l2).powi(2), [0.0; 6]);
        match self {
            Self::Uniform => (1.0, [0.0; 6]),
            Self::Stretch(axis) => {
                let (square, by_cell) = metric.cosine_squared(axis, hkl);
                (square * square, by_cell.map(|by| 2.0 * square * by))
            }
            Self::Cosine(axis) => metric.cosine_squared(axis, hkl),
            Self::L4 => by_indices(l2 * l2),
            Self::H2l2K2l2 => by_indices((h2 + k2) * l2),
            Self::H2k2K2l2 => by_indices(h2 * k2 + k2 * l2),
            Self::H2k2PlusK2l2OverN2 => (h2 * k2 + by_indices(k2 * l2).0, [0.0; 6]),
            Self::H2k2 => by_indices(h2 * k2),
        }
    }
}

/// One of the independent parts of a [`DirectedStrain`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DirectedPart {
    pub law: StrainLaw,
    /// Standard deviation of Δd/d to start from, where the factor of the law is 1.
    pub start: f64,
}

/// Strain whose variances add up, each with a direction of its own. Counted from 1,
/// `<phase>/strain_varianceI` are the variances of Δd/d in units of 10⁻⁸; `<phase>/strain_mixing`
/// is as in [`Strain`].
///
/// Where the symmetry turns the axis, the crystallites with each of its images contribute to the
/// same peak, whose variance is the mean of theirs.
#[derive(Debug)]
pub struct DirectedStrain {
    spec: TermSpec,
    phase: usize,
    name: String,
    rotations: Vec<Rotation>,
    parts: Vec<DirectedPart>,
    mixing: f64,
    /// Factors of the parts where the variance must not be negative.
    positive: Vec<([i32; 3], Vec<f64>)>,
}

impl DirectedStrain {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(
        index: usize,
        phase: &Phase,
        parts: &[DirectedPart],
        mixing: f64,
    ) -> Result<Self, EngineError> {
        let refuse = |reason: &str| {
            let text = format!("{}: the directed strain {reason}", phase.name);
            Err(EngineError::Unsupported(text))
        };
        if parts.is_empty() || !(0.0..=1.0).contains(&mixing) {
            return refuse("needs a part and a mixing between 0 and 1");
        }
        for (i, DirectedPart { law, start }) in parts.iter().enumerate() {
            if matches!(
                law,
                StrainLaw::Stretch([0, 0, 0]) | StrainLaw::Cosine([0, 0, 0])
            ) {
                return refuse("cannot have the axis 0 0 0");
            }
            if !(*start >= 0.0 && start.is_finite()) {
                return refuse("needs starts of 0 or more");
            }
            if parts[..i].iter().any(|before| before.law == *law) {
                return refuse("has the same law twice");
            }
        }
        let rotations = phase.structure.space_group.rotations().to_vec();
        let mut positive = Vec::new();
        if parts.iter().any(|part| part.law.is_signed()) {
            let metric = Metric::new(phase.cell());
            for hkl in directions(phase)? {
                let factor =
                    |part: &DirectedPart| mean(part.law, hkl.map(f64::from), &rotations, &metric).0;
                positive.push((hkl, parts.iter().map(factor).collect()));
            }
        }
        Ok(Self {
            spec: TermSpec::DirectedStrain {
                phase: index,
                parts: parts.to_vec(),
                mixing,
            },
            phase: index,
            name: phase.name.clone(),
            rotations,
            parts: parts.to_vec(),
            mixing,
            positive,
        })
    }

    fn names(&self) -> impl Iterator<Item = String> {
        (1..=self.parts.len()).map(|i| format!("{}/strain_variance{i}", self.name))
    }
}

/// The factor of a law over the equivalent reflections, with its slopes by the cell.
fn mean(law: StrainLaw, hkl: [f64; 3], rotations: &[Rotation], metric: &Metric) -> (f64, [f64; 6]) {
    let count = rotations.len() as f64;
    let mut sum = (0.0, [0.0; 6]);
    for rotation in rotations {
        let (factor, by_cell) = law.value(image(hkl, rotation), metric);
        sum.0 += factor / count;
        for (by, slope) in sum.1.iter_mut().zip(by_cell) {
            *by += slope / count;
        }
    }
    sum
}

impl Term for DirectedStrain {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        let part = |(name, part): (String, &DirectedPart)| Parameter {
            limits: match part.law.is_signed() {
                true => [f64::NEG_INFINITY, f64::INFINITY],
                false => [0.0, f64::INFINITY],
            },
            ..Parameter::new(&name, part.start * part.start / UNIT)
        };
        let mixing = Parameter {
            limits: [0.0, 1.0],
            ..Parameter::new(&format!("{}/strain_mixing", self.name), self.mixing)
        };
        let parts = self.names().zip(&self.parts).map(part);
        parts.chain([mixing]).collect()
    }

    fn conditions(&self, _values: &[f64]) -> Vec<Condition> {
        let condition = |(hkl, factors): &([i32; 3], Vec<f64>)| Condition {
            offset: 0.0,
            terms: self.names().zip(factors.iter().copied()).collect(),
            beside: Vec::new(),
            slack: SLACK,
            broken: format!(
                "{}: the strain variance is negative along {hkl:?}",
                self.name
            ),
        };
        self.positive.iter().map(condition).collect()
    }

    fn sample(&self, ray: &Ray, values: &[f64], _is_resolved: bool) -> Option<Sample> {
        Some(Sample {
            strain: Breadths::of(&self.widths(ray, values)?),
            ..Sample::default()
        })
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        if ray.phase != self.phase {
            return None;
        }
        let (mixing, own) = values.split_last()?;
        let metric = Metric::new(ray.cell);
        let (q, q_by_cell) = metric.q_squared(ray.hkl);
        // Δ(1/d²) = -2 (1/d²) Δd/d
        let unit = 4.0 * q * q * UNIT;
        let mut variance = 0.0;
        let mut by_cell = [0.0; 6];
        let mut slopes = Vec::with_capacity(own.len());
        for (part, value) in self.parts.iter().zip(own) {
            let (factor, factor_by_cell) = mean(part.law, ray.hkl, &self.rotations, &metric);
            for (by, slope) in by_cell.iter_mut().zip(factor_by_cell) {
                *by += unit * value * slope;
            }
            variance += unit * value * factor;
            slopes.push(unit * factor);
        }
        for (by, q_by) in by_cell.iter_mut().zip(q_by_cell) {
            *by += 2.0 * variance * q_by / q;
        }
        Some(widths(ray, (variance, by_cell), slopes, *mixing, false))
    }
}

/// Root-mean-square Δd/d as harmonics with the symmetry of the crystal, `<phase>/strain_l_m+` and
/// `…-` in units of 10⁻⁴, of which `strain_0_0` is the mean over all directions;
/// `<phase>/strain_mixing` is as in [`Strain`].
///
/// Linear in the strain itself, where the quartic form of [`Strain`] is in its square.
#[derive(Debug)]
pub struct HarmonicStrain {
    spec: TermSpec,
    phase: usize,
    name: String,
    basis: Basis,
    strain: f64,
    mixing: f64,
    /// Values of the harmonics where the strain must not be negative.
    positive: Vec<([i32; 3], Vec<f64>)>,
}

/// Δd/d is refined in units of this.
const LINEAR: f64 = 1.0e-4;

impl HarmonicStrain {
    /// Starts from the same `strain` in every direction, with harmonics up to the even `order`.
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`].
    pub fn new(
        index: usize,
        phase: &Phase,
        strain: f64,
        order: usize,
        mixing: f64,
    ) -> Result<Self, EngineError> {
        let refuse = |what: &str| Err(EngineError::Unsupported(format!("{}: {what}", phase.name)));
        if !(strain > 0.0 && strain.is_finite() && (0.0..=1.0).contains(&mixing)) {
            return refuse("the strain needs a start above 0 and a mixing between 0 and 1");
        }
        if !order.is_multiple_of(2) || order > HIGHEST {
            return refuse(&format!(
                "the strain needs an even order up to {HIGHEST}, not {order}"
            ));
        }
        let rotations = phase.structure.space_group.rotations();
        let basis = Basis::new(rotations, phase.cell(), order);
        let positive = directions(phase)?.into_iter().map(|hkl| {
            let values = basis.at(hkl.map(f64::from), phase.cell());
            (hkl, values.iter().map(|y| y.value).collect())
        });
        Ok(Self {
            spec: TermSpec::HarmonicStrain {
                phase: index,
                strain,
                order,
                mixing,
            },
            phase: index,
            name: phase.name.clone(),
            positive: positive.collect(),
            basis,
            strain,
            mixing,
        })
    }

    fn names(&self) -> impl Iterator<Item = String> {
        let label = |label| format!("{}/strain_{label}", self.name);
        self.basis.labels().map(label)
    }
}

impl Term for HarmonicStrain {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        let own = self.names().enumerate().map(|(i, name)| {
            let start = if i == 0 { self.strain / LINEAR } else { 0.0 };
            Parameter::new(&name, start)
        });
        let mixing = Parameter {
            limits: [0.0, 1.0],
            ..Parameter::new(&format!("{}/strain_mixing", self.name), self.mixing)
        };
        own.chain([mixing]).collect()
    }

    fn conditions(&self, _values: &[f64]) -> Vec<Condition> {
        let condition = |(hkl, values): &([i32; 3], Vec<f64>)| Condition {
            offset: 0.0,
            terms: self.names().zip(values.iter().copied()).collect(),
            beside: Vec::new(),
            slack: SLACK,
            broken: format!("{}: the strain is negative along {hkl:?}", self.name),
        };
        self.positive.iter().map(condition).collect()
    }

    fn sample(&self, ray: &Ray, values: &[f64], _is_resolved: bool) -> Option<Sample> {
        Some(Sample {
            strain: Breadths::of(&self.widths(ray, values)?),
            ..Sample::default()
        })
    }

    fn widths(&self, ray: &Ray, values: &[f64]) -> Option<Widths> {
        if ray.phase != self.phase {
            return None;
        }
        let harmonics = self.basis.at(ray.hkl, ray.cell);
        let parts: Vec<Sloped> = harmonics.iter().map(|y| (y.value, y.by_cell)).collect();
        let theta = (0.5 * ray.two_theta).to_radians();
        let angle = Angle {
            // d(2θ) = 2 tan θ Δd/d
            per_sum: (2.0 * LINEAR * theta.tan()).to_degrees(),
            // d(tan θ)/d(2θ) / tan θ, per degree
            by_two_theta: 1.0_f64.to_radians() / (2.0 * theta.sin() * theta.cos()),
            by_wavelength: 0.0,
        };
        let fwhm = (8.0 * LN_2).sqrt();
        Some(linear_widths(&parts, values, &angle, [1.0, fwhm]))
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use std::path::Path;

    use super::*;
    use crate::engine::terms::tests::{RAY, check_at};

    pub(crate) const INVERSION: Rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
    const TWO_A: Rotation = [[1, 0, 0], [0, -1, 0], [0, 0, -1]];
    const TWO_B: Rotation = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]];
    const TWO_C: Rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]];
    const FOUR: Rotation = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
    const THREE: Rotation = [[0, -1, 0], [1, -1, 0], [0, 0, 1]];
    const THREE_R: Rotation = [[0, 0, 1], [1, 0, 0], [0, 1, 0]];
    const TWO_110: Rotation = [[0, 1, 0], [1, 0, 0], [0, 0, -1]];
    const TWO_110_BAR: Rotation = [[0, -1, 0], [-1, 0, 0], [0, 0, -1]];

    pub(crate) struct Laue {
        pub name: &'static str,
        pub rotations: Vec<Rotation>,
        pub cell: [f64; 6],
        pub quartics: usize,
    }

    fn times(a: &Rotation, b: &Rotation) -> Rotation {
        std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
    }

    /// Every Laue class, the settings of the axes that change its coefficients, and the number of
    /// fourth-order ones.
    pub(crate) fn laue_classes() -> Vec<Laue> {
        const HEXAGONAL: [f64; 6] = [5.0, 5.0, 7.0, 90.0, 90.0, 120.0];
        const RHOMBOHEDRAL: [f64; 6] = [5.0, 5.0, 5.0, 70.0, 70.0, 70.0];
        const TETRAGONAL: [f64; 6] = [5.0, 5.0, 7.0, 90.0, 90.0, 90.0];
        const CUBIC: [f64; 6] = [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];
        let class = |name, generators: &[Rotation], cell, order: usize, quartics| {
            let mut rotations = vec![INVERSION];
            rotations.extend(generators);
            let mut i = 0;
            while i < rotations.len() {
                for j in 0..rotations.len() {
                    let next = times(&rotations[i], &rotations[j]);
                    if !rotations.contains(&next) {
                        rotations.push(next);
                    }
                }
                i += 1;
            }
            assert_eq!(rotations.len(), order, "{name}");
            Laue {
                name,
                rotations,
                cell,
                quartics,
            }
        };
        vec![
            class("-1", &[], [4.0, 5.0, 6.0, 80.0, 100.0, 95.0], 2, 15),
            class("2/m a", &[TWO_A], [4.0, 5.0, 6.0, 100.0, 90.0, 90.0], 4, 9),
            class("2/m b", &[TWO_B], [4.0, 5.0, 6.0, 90.0, 100.0, 90.0], 4, 9),
            class("2/m c", &[TWO_C], [4.0, 5.0, 6.0, 90.0, 90.0, 100.0], 4, 9),
            class(
                "mmm",
                &[TWO_A, TWO_B],
                [4.0, 5.0, 6.0, 90.0, 90.0, 90.0],
                8,
                6,
            ),
            class("4/m", &[FOUR], TETRAGONAL, 8, 5),
            class("4/mmm", &[FOUR, TWO_A], TETRAGONAL, 16, 4),
            class("-3", &[THREE], HEXAGONAL, 6, 5),
            class("-3 R", &[THREE_R], RHOMBOHEDRAL, 6, 5),
            class("-3m1", &[THREE, TWO_110], HEXAGONAL, 12, 4),
            class("-31m", &[THREE, TWO_110_BAR], HEXAGONAL, 12, 4),
            class("-3m R", &[THREE_R, TWO_110_BAR], RHOMBOHEDRAL, 12, 4),
            class("6/m", &[THREE, TWO_C], HEXAGONAL, 12, 3),
            class("6/mmm", &[THREE, TWO_C, TWO_110], HEXAGONAL, 24, 3),
            class("m-3", &[TWO_A, TWO_B, THREE_R], CUBIC, 24, 2),
            class("m-3m", &[FOUR, THREE_R], CUBIC, 48, 2),
        ]
    }

    /// Molien's formula: the mean over the rotations of the character of their action on the
    /// polynomials of a degree, from the traces of their powers.
    fn dimension(rotations: &[Rotation], degree: u8) -> usize {
        let sum: i32 = rotations
            .iter()
            .map(|r| {
                let mut power = *r;
                let [p1, p2, p3, p4] = std::array::from_fn(|_| {
                    let trace = power[0][0] + power[1][1] + power[2][2];
                    power = times(&power, r);
                    trace
                });
                match degree {
                    2 => (p1 * p1 + p2) / 2,
                    4 => (p1.pow(4) + 6 * p1 * p1 * p2 + 3 * p2 * p2 + 8 * p1 * p3 + 6 * p4) / 24,
                    _ => unreachable!(),
                }
            })
            .sum();
        assert_eq!(sum % rotations.len() as i32, 0);
        sum as usize / rotations.len()
    }

    #[test]
    fn every_laue_class_has_its_number_of_coefficients() {
        for class in laue_classes() {
            let labels: Vec<String> = invariants(&class.rotations, 4)
                .iter()
                .map(Invariant::label)
                .collect();
            println!("{}: {labels:?}", class.name);
            assert_eq!(labels.len(), class.quartics, "{}", class.name);
            assert_eq!(
                labels.len(),
                dimension(&class.rotations, 4),
                "{}",
                class.name
            );
            let quadratics = invariants(&class.rotations, 2);
            assert_eq!(quadratics.len(), dimension(&class.rotations, 2));
        }
    }

    #[test]
    fn the_invariants_are_the_same_for_equivalent_reflections() {
        for class in laue_classes() {
            for degree in [2, 4] {
                for invariant in invariants(&class.rotations, degree) {
                    for hkl in [
                        [1.0, 2.0, 3.0],
                        [5.0, -2.0, 1.0],
                        [0.0, 3.0, -4.0],
                        [7.0, 7.0, 2.0],
                    ] {
                        let own = invariant.value(hkl);
                        for rotation in &class.rotations {
                            let off = invariant.value(image(hkl, rotation)) - own;
                            assert!(off.abs() <= 1e-12 * own.abs().max(1.0), "{}", class.name);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn the_same_strain_everywhere_is_allowed_in_every_class() {
        for class in laue_classes() {
            let geometry = unit_cell(class.cell).geometry().unwrap();
            let quartics = invariants(&class.rotations, 4);
            let start = isotropic(&quartics, &geometry);
            for hkl in [[1.0, 2.0, 3.0], [5.0, -2.0, 1.0], [0.0, 3.0, -4.0]] {
                let sum: f64 = (quartics.iter().zip(&start))
                    .map(|(s, c)| c * s.value(hkl))
                    .sum();
                let expected = geometry.q_squared(hkl.map(|x| x as i32)).powi(2);
                assert!((sum / expected - 1.0).abs() < 1e-12, "{}", class.name);
            }
        }
    }

    /// (h² + hk + k²)² and (h² + k² + l²)² written out.
    #[test]
    fn dependent_coefficients_follow_the_free_ones() {
        let terms = |name: &str, label: &str| -> Vec<(String, f64)> {
            let classes = laue_classes();
            let class = classes.iter().find(|c| c.name == name).unwrap();
            let all = invariants(&class.rotations, 4);
            let one = all.iter().find(|i| i.label() == label).unwrap();
            let named = one.terms.iter();
            named
                .map(|(p, c)| (p.iter().map(u8::to_string).collect(), *c))
                .collect()
        };
        let expect = |found: Vec<(String, f64)>, expected: &[(&str, f64)]| {
            assert_eq!(found.len(), expected.len(), "{found:?}");
            for (label, c) in expected {
                let same = |(l, x): &(String, f64)| l == label && (x - c).abs() < 1e-12;
                assert!(found.iter().any(same), "{label} {found:?}");
            }
        };
        expect(
            terms("6/mmm", "400"),
            &[
                ("400", 1.0),
                ("040", 1.0),
                ("220", 3.0),
                ("310", 2.0),
                ("130", 2.0),
            ],
        );
        expect(
            terms("6/mmm", "202"),
            &[("202", 1.0), ("022", 1.0), ("112", 1.0)],
        );
        expect(
            terms("m-3m", "220"),
            &[("220", 1.0), ("202", 1.0), ("022", 1.0)],
        );
        expect(terms("4/m", "310"), &[("310", 1.0), ("130", -1.0)]);
    }

    fn phase(file: &str) -> Phase {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data");
        Phase::from_cif("g", &data.join(file)).unwrap()
    }

    fn defaults(term: &dyn Term) -> Vec<f64> {
        term.parameters().iter().map(|p| p.default).collect()
    }

    #[test]
    fn strain_matches_finite_differences() {
        let phase = phase("general.cif");
        for mixing in [0.0, 0.3, 1.0] {
            let strain = Strain::new(0, &phase, 1.0e-3, 0.5).unwrap();
            let mut values = defaults(&strain);
            values[1] *= 1.7;
            values[3] *= 0.4;
            *values.last_mut().unwrap() = mixing;
            let widths = |ray: &Ray, v: &[f64]| strain.widths(ray, v).unwrap();
            check_at("variance", &RAY, &values, &|r, v| widths(r, v).variance);
            check_at("lorentzian", &RAY, &values, &|r, v| widths(r, v).lorentzian);
        }
    }

    /// Balzar et al., J. Appl. Cryst. 37 (2004) 911, eqs. (10), (16) and (17), their Table 4 for
    /// the ESRF data: a maximum strain e = 1.5·10⁻⁴ is an integral breadth of 4 e tan θ. A cubic
    /// crystal has it in every direction when S220 = 2 S400.
    #[test]
    fn an_isotropic_cubic_strain_is_that_of_the_round_robin() {
        let phase = phase("fluorite.cif");
        const E: f64 = 1.5e-4;
        let cell = phase.cell();
        let to_rms = |fwhm_over_breadth: f64| 2.0 * E * fwhm_over_breadth / (8.0 * LN_2).sqrt();
        let gaussian = 2.0 * (LN_2 / std::f64::consts::PI).sqrt();
        let lorentzian = std::f64::consts::FRAC_2_PI;
        for (mixing, ratio) in [(0.0, gaussian), (1.0, lorentzian)] {
            let strain = Strain::new(0, &phase, to_rms(ratio), mixing).unwrap();
            let values = defaults(&strain);
            assert_eq!(values.len(), 3);
            assert!((values[1] / values[0] - 2.0).abs() < 1e-12);
            for hkl in [[1.0, 1.0, 1.0], [2.0, 0.0, 0.0], [5.0, 3.0, 1.0]] {
                let ray = Ray {
                    hkl,
                    cell,
                    two_theta: 70.0,
                    ..RAY
                };
                let widths = strain.widths(&ray, &values).unwrap();
                let breadth = match mixing > 0.5 {
                    true => widths.lorentzian.value / lorentzian,
                    false => (8.0 * LN_2 * widths.variance.value).sqrt() / gaussian,
                };
                let expected = (4.0 * E * 35.0_f64.to_radians().tan()).to_degrees();
                assert!((breadth / expected - 1.0).abs() < 1e-12, "{hkl:?}");
            }
        }
    }

    #[test]
    fn a_direction_without_strain_has_no_width_and_a_finite_slope() {
        let strain = Strain::new(0, &phase("general.cif"), 1.0e-3, 0.5).unwrap();
        let mut values = defaults(&strain);
        let ray = Ray {
            two_theta: 60.0,
            hkl: [1.0, 0.0, 0.0],
            ..RAY
        };
        for (s400, slope) in [(0.0, true), (-1.0, false)] {
            values[0] = s400;
            let widths = strain.widths(&ray, &values).unwrap();
            assert_eq!([widths.variance.value, widths.lorentzian.value], [0.0; 2]);
            assert_eq!(widths.variance.by_parameters[0] > 0.0, slope);
            assert_eq!(widths.lorentzian.by_parameters[0], 0.0);
            let least = |c: &Condition| {
                let names: Vec<String> = strain.names().collect();
                let term = |(name, x): &(String, f64)| {
                    x * values[names.iter().position(|n| n == name).unwrap()]
                };
                c.terms.iter().map(term).sum::<f64>() >= -c.slack
            };
            assert_eq!(strain.conditions(&values).iter().all(least), slope);
        }
    }

    fn component(form: [f64; 6], start: f64) -> StrainComponent {
        StrainComponent { form, start }
    }

    /// 2/a² h², 2/b² k² and 2/c² l².
    fn lengths(phase: &Phase, start: f64) -> Vec<StrainComponent> {
        let cell = phase.cell();
        let form = |i: usize| std::array::from_fn(|j| f64::from(i == j) * 2.0 / cell[i].powi(2));
        (0..3).map(|i| component(form(i), start)).collect()
    }

    fn correlated(phase: &Phase, components: &[StrainComponent]) -> CorrelatedStrain {
        CorrelatedStrain::new(0, phase, components, 0.5).unwrap()
    }

    #[test]
    fn a_correlated_strain_matches_finite_differences() {
        let phase = phase("general.cif");
        let strain = correlated(&phase, &lengths(&phase, 1.0e-3));
        for mixing in [0.0, 0.3, 1.0] {
            let values = [9.0, 14.0, 5.0, 0.4, -0.3, 0.2, mixing];
            let widths = |ray: &Ray, v: &[f64]| strain.widths(ray, v).unwrap();
            check_at("variance", &RAY, &values, &|r, v| widths(r, v).variance);
            check_at("lorentzian", &RAY, &values, &|r, v| widths(r, v).lorentzian);
        }
    }

    /// S400 = σ₁², S220 = 2 C₁₂ σ₁ σ₂ and so on.
    #[test]
    fn a_correlated_strain_is_that_of_its_quartic_form() {
        let phase = phase("general.cif");
        let unit = |i: usize| component(std::array::from_fn(|j| f64::from(i == j)), 1.0e-4);
        let own = correlated(&phase, &[unit(0), unit(1), unit(2)]);
        let quartic = Strain::new(0, &phase, 1.0e-3, 0.5).unwrap();
        let ([a, b, c], [ab, ac, bc]) = ([3.0, 2.0, 4.0], [0.5, -0.4, 0.1]);
        let form = |name: &str| match name.rsplit("/s").next().unwrap() {
            "400" => a * a,
            "040" => b * b,
            "004" => c * c,
            "220" => 2.0 * ab * a * b,
            "202" => 2.0 * ac * a * c,
            "022" => 2.0 * bc * b * c,
            _ => 0.3,
        };
        let names = quartic.parameters();
        let quartics: Vec<f64> = names.iter().map(|p| form(&p.name)).collect();
        for hkl in [[1.0, 2.0, 3.0], [2.0, 0.0, 1.0], [0.0, 4.0, 1.0]] {
            let ray = Ray {
                hkl,
                two_theta: 60.0,
                ..RAY
            };
            let x = own.widths(&ray, &[a, b, c, ab, ac, bc, 0.3]).unwrap();
            let y = quartic.widths(&ray, &quartics).unwrap();
            assert!((x.variance.value / y.variance.value - 1.0).abs() < 1e-12);
            assert!((x.lorentzian.value / y.lorentzian.value - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn a_correlated_strain_needs_the_symmetry_of_the_group() {
        let first = component([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], 1.0e-3);
        let allowed = |file: &str, form: [f64; 6]| {
            CorrelatedStrain::new(0, &phase(file), &[component(form, 1.0e-3)], 0.0).is_ok()
        };
        assert!(allowed("general.cif", first.form));
        // The sign of a form counts only beside another one.
        let product = component([0.0, 0.0, 0.0, 0.0, 0.0, 1.0], 1.0e-3);
        assert!(allowed("general.cif", product.form));
        let both = [first.clone(), product];
        assert!(CorrelatedStrain::new(0, &phase("general.cif"), &both, 0.0).is_err());
        assert!(!allowed("wurtzite.cif", first.form));
        assert!(allowed("wurtzite.cif", [1.0, 1.0, 0.0, 0.0, 0.0, 1.0]));
        for form in [[0.0; 6], [f64::NAN; 6]] {
            assert!(!allowed("general.cif", form));
        }
        let general = phase("general.cif");
        for (start, mixing) in [(0.0, 0.0), (-1.0, 0.0), (1.0e-3, 1.1)] {
            let components = [component(first.form, start)];
            assert!(CorrelatedStrain::new(0, &general, &components, mixing).is_err());
        }
        assert!(CorrelatedStrain::new(0, &general, &[], 0.0).is_err());
    }

    /// Each correlation is within its limits, but not every three of them go together.
    #[test]
    fn correlations_that_do_not_go_together_break_a_condition() {
        let phase = phase("general.cif");
        let strain = correlated(&phase, &lengths(&phase, 1.0e-3));
        let holds = |values: &[f64]| {
            let names: Vec<String> = strain.parameters().into_iter().map(|p| p.name).collect();
            strain.conditions(values).iter().all(|c| {
                let term = |(name, x): &(String, f64)| {
                    x * values[names.iter().position(|n| n == name).unwrap()]
                };
                c.offset + c.terms.iter().map(term).sum::<f64>() >= -c.slack
            })
        };
        assert!(holds(&[9.0, 14.0, 5.0, 0.4, -0.3, 0.2, 0.0]));
        assert!(!holds(&[9.0, 14.0, 5.0, -0.9, -0.9, -0.9, 0.0]));
        // Lengths a and b apart, a and c alike; with σ above 0 no direction is below 0.
        assert!(holds(&[9.0, 14.0, 5.0, -1.0, 1.0, 0.0, 0.0]));
        assert!(holds(&[0.0, 0.0, 0.0, -0.9, -0.9, -0.9, 0.0]));
        let two = correlated(&phase, &lengths(&phase, 1.0e-3)[..2]);
        assert!(two.conditions(&[9.0, 14.0, -1.0, 0.0]).is_empty());
    }

    fn directed(phase: &Phase, laws: &[StrainLaw]) -> DirectedStrain {
        let part = |&law| DirectedPart { law, start: 1.0e-3 };
        let parts: Vec<DirectedPart> = laws.iter().map(part).collect();
        DirectedStrain::new(0, phase, &parts, 0.5).unwrap()
    }

    #[test]
    fn a_directed_strain_matches_finite_differences() {
        let laws = [
            StrainLaw::Uniform,
            StrainLaw::Stretch([1, 1, 0]),
            StrainLaw::Cosine([1, 0, 2]),
            StrainLaw::L4,
            StrainLaw::H2k2K2l2,
            StrainLaw::H2k2PlusK2l2OverN2,
            StrainLaw::H2k2,
            StrainLaw::H2l2K2l2,
        ];
        let strain = directed(&phase("general.cif"), &laws);
        for mixing in [0.0, 0.3, 1.0] {
            let values = [9.0, 140.0, 50.0, 2.0, 3.0, 4.0, -5.0, mixing];
            let widths = |ray: &Ray, v: &[f64]| strain.widths(ray, v).unwrap();
            check_at("variance", &RAY, &values, &|r, v| widths(r, v).variance);
            check_at("lorentzian", &RAY, &values, &|r, v| widths(r, v).lorentzian);
        }
    }

    /// Mean of cos² over the six directions of ⟨100⟩ is 1/3, that of cos⁴ is Σ nᵢ⁴ / 3; the laws
    /// of the indices are those of one reflection where the symmetry leaves h², k² and l².
    #[test]
    fn a_directed_strain_is_the_mean_over_the_equivalent_axes() {
        let cubic = phase("fluorite.cif");
        let at = |phase: &Phase, law, hkl: [f64; 3]| {
            let ray = Ray {
                hkl,
                cell: phase.cell(),
                two_theta: 60.0,
                ..RAY
            };
            let widths = directed(phase, &[law]).widths(&ray, &[1.0, 0.0]).unwrap();
            let per_strain = 2.0 * 30.0_f64.to_radians().tan().to_degrees();
            widths.variance.value / (1.0e-8 * per_strain * per_strain)
        };
        for hkl in [[2.0, 0.0, 0.0], [1.0, 1.0, 1.0], [5.0, 3.0, 1.0]] {
            let square: f64 = hkl.iter().map(|x| x * x).sum();
            let fourth: f64 = hkl.iter().map(|x| x.powi(4)).sum();
            let axis = [0, 0, 1];
            for (law, expected) in [
                (StrainLaw::Uniform, 1.0),
                (StrainLaw::Cosine(axis), 1.0 / 3.0),
                (StrainLaw::Stretch(axis), fourth / square.powi(2) / 3.0),
            ] {
                let found = at(&cubic, law, hkl);
                assert!((found - expected).abs() < 1e-12, "{law:?} {hkl:?} {found}");
            }
        }
        let general = phase("general.cif");
        for (law, expected) in [
            (StrainLaw::L4, 81.0 / 196.0),
            (StrainLaw::H2k2K2l2, 40.0 / 196.0),
            (StrainLaw::H2k2PlusK2l2OverN2, 4.0 + 36.0 / 196.0),
            (StrainLaw::H2k2, 4.0 / 196.0),
            (StrainLaw::H2l2K2l2, 45.0 / 196.0),
        ] {
            let found = at(&general, law, [1.0, 2.0, 3.0]);
            assert!((found - expected).abs() < 1e-12, "{law:?} {found}");
        }
    }

    /// Stretched along a, 1/d² loses 2 Δa/a h²/a².
    #[test]
    fn a_stretch_along_an_axis_is_the_spread_of_its_length() {
        let phase = phase("general.cif");
        let lengths = correlated(&phase, &lengths(&phase, 1.0e-3)[..1]);
        let stretch = directed(&phase, &[StrainLaw::Stretch([1, 0, 0])]);
        for hkl in [[1.0, 2.0, 3.0], [2.0, 0.0, 1.0]] {
            let ray = Ray {
                hkl,
                cell: phase.cell(),
                two_theta: 60.0,
                ..RAY
            };
            let x = lengths.widths(&ray, &[7.0, 0.3]).unwrap();
            let y = stretch.widths(&ray, &[49.0, 0.3]).unwrap();
            assert!((x.variance.value / y.variance.value - 1.0).abs() < 1e-12);
            assert!((x.lorentzian.value / y.lorentzian.value - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn a_directed_strain_needs_an_axis_and_different_laws() {
        let phase = phase("general.cif");
        let refused = |laws: &[StrainLaw], start: f64, mixing: f64| {
            let part = |&law| DirectedPart { law, start };
            let parts: Vec<DirectedPart> = laws.iter().map(part).collect();
            DirectedStrain::new(0, &phase, &parts, mixing).is_err()
        };
        let one = [StrainLaw::Uniform];
        assert!(!refused(&one, 0.0, 0.0));
        assert!(refused(&[], 0.0, 0.0) && refused(&one, -1.0, 0.0) && refused(&one, 0.0, 1.1));
        assert!(refused(&[StrainLaw::Cosine([0; 3])], 0.0, 0.0));
        assert!(refused(&[StrainLaw::L4, StrainLaw::L4], 0.0, 0.0));
    }

    #[test]
    fn a_harmonic_strain_matches_finite_differences() {
        for file in ["general.cif", "corundum.cif"] {
            let phase = phase(file);
            let strain = HarmonicStrain::new(0, &phase, 1.0e-3, 4, 0.5).unwrap();
            let ray = Ray {
                cell: phase.cell(),
                ..RAY
            };
            for mixing in [0.0, 0.3, 1.0] {
                let mut values = defaults(&strain);
                for (i, value) in values.iter_mut().enumerate() {
                    *value += 0.2 * i as f64;
                }
                *values.last_mut().unwrap() = mixing;
                let widths = |ray: &Ray, v: &[f64]| strain.widths(ray, v).unwrap();
                check_at("variance", &ray, &values, &|r, v| widths(r, v).variance);
                check_at("lorentzian", &ray, &values, &|r, v| widths(r, v).lorentzian);
            }
        }
    }

    #[test]
    fn a_harmonic_strain_is_that_of_its_functions() {
        let phase = phase("fluorite.cif");
        let quartic = Strain::new(0, &phase, 1.0e-3, 0.0).unwrap();
        let harmonic = HarmonicStrain::new(0, &phase, 1.0e-3, 4, 0.0).unwrap();
        let ray = |hkl| Ray {
            hkl,
            cell: phase.cell(),
            two_theta: 60.0,
            ..RAY
        };
        let of = |term: &dyn Term, hkl: [f64; 3], values: &[f64]| {
            term.widths(&ray(hkl), values).unwrap().variance.value
        };
        let start = [defaults(&quartic), defaults(&harmonic)];
        for hkl in [[1.0, 0.0, 0.0], [1.0, 1.0, 1.0], [5.0, 3.0, 1.0]] {
            let one = of(&quartic, hkl, &start[0]);
            let other = of(&harmonic, hkl, &start[1]);
            assert!(
                (one / other - 1.0).abs() < 1.0e-12,
                "{hkl:?}: {one} {other}"
            );
        }
        // Of cubic crystals the strain of order four is that of n₁⁴ + n₂⁴ + n₃⁴ less its mean 3/5.
        let mut bent = start[1].clone();
        bent[1] = 2.0;
        let excess = |hkl: [f64; 3]| {
            let ratio = of(&harmonic, hkl, &bent) / of(&harmonic, hkl, &start[1]);
            ratio.sqrt() - 1.0
        };
        let ratio = excess([1.0, 0.0, 0.0]) / excess([1.0, 1.0, 1.0]);
        assert!(
            (ratio - (1.0 - 0.6) / (1.0 / 3.0 - 0.6)).abs() < 1.0e-9,
            "{ratio}"
        );
    }

    #[test]
    fn a_harmonic_strain_is_nowhere_negative() {
        let phase = phase("general.cif");
        let new = |strain, order, mixing| HarmonicStrain::new(0, &phase, strain, order, mixing);
        assert!(new(0.0, 4, 0.0).is_err() && new(1.0e-3, 3, 0.0).is_err());
        assert!(new(1.0e-3, HIGHEST + 2, 0.0).is_err() && new(1.0e-3, 4, 1.1).is_err());
        let strain = new(1.0e-3, 2, 0.0).unwrap();
        let names: Vec<String> = strain.parameters().into_iter().map(|p| p.name).collect();
        let mut values = defaults(&strain);
        let holds = |values: &[f64]| {
            strain.conditions(values).iter().all(|condition| {
                let of = |name: &String| values[names.iter().position(|own| own == name).unwrap()];
                let sum: f64 = condition.terms.iter().map(|(name, by)| by * of(name)).sum();
                condition.offset + sum >= -condition.slack
            })
        };
        assert!(holds(&values));
        values[1] = 20.0;
        assert!(!holds(&values));
    }

    #[test]
    fn another_phase_is_left_alone() {
        let strain = Strain::new(1, &phase("general.cif"), 1.0e-3, 0.5).unwrap();
        assert!(strain.widths(&RAY, &defaults(&strain)).is_none());
        assert!(Strain::new(0, &phase("general.cif"), 0.0, 0.5).is_err());
    }
}
