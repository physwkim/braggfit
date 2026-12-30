//! Magnetization densities that depend on the direction in the atom, or on numbers of their own.

use std::f64::consts::PI;
use std::sync::Arc;

use crate::magnetic::{self, Aspherical, Complex64};
use serde::{Deserialize, Serialize};

use crate::engine::harmonics::{Basis, Metric, harmonics};
use crate::engine::magnetic::{
    Kind, MagneticCurve, MagneticFormFactor, Own, RadialTerm, UNBOUNDED,
};
use crate::engine::{EngineError, unsupported};

/// A function of the distance times the harmonics that the space group allows at the site: it adds
/// Σ iˡ C ⟨j_l⟩ y(Q) to the form factor, y of mean square 1, with every C a parameter.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Multipole {
    /// The ⟨j_l⟩ of a table, l = 2, 4 or 6: `multipole_<l>_<m>`.
    Integral(RadialTerm),
    /// C ⟨j_l⟩, the same in all directions, as the orbital part of a moment: `isotropic_<l>`.
    Isotropic { isotropic: RadialTerm },
    /// `multipole_<l>_<m>` and `multipole_zeta_<l>`. That of l = 0 is a second spherical part.
    Slater { slater: SlaterMultipole },
}

/// ζ^(n+3)/(n+2)! rⁿ exp(−ζr) (Hansen & Coppens, Acta Cryst. A34 (1978) 909, eq. 3).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SlaterMultipole {
    /// l, up to 6.
    pub order: u8,
    /// n.
    pub power: u8,
    /// Å⁻¹.
    pub zeta: f64,
}

/// As [`SlaterMultipole`], for the spherical density in place of a form factor: `zeta`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SlaterDensity {
    pub power: u8,
    /// Å⁻¹.
    pub zeta: f64,
}

/// The density |Σ c R(r) y_m|² of one unpaired electron, normalized. Where the symmetry of the site
/// has other orientations of it, their mean counts.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Orbitals {
    /// l: 1, 2 or 3.
    pub degree: u8,
    pub radial: OrbitalRadial,
    /// The first one sets the scale and is no parameter; the others are `orbital_<m>`, with
    /// `orbital_i_<m>` for an imaginary part.
    pub coefficients: Vec<OrbitalCoefficient>,
    /// An s orbital mixed in: `orbital_s`, `orbital_i_s` and `zeta_s`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub s: Option<SOrbital>,
    /// Lattice vectors along z and towards +x of the orbitals; without them z is along the axis of
    /// the highest order of the site, or c, and x is towards a.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axes: Option<[[f64; 3]; 2]>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OrbitalCoefficient {
    /// Of cos mφ, or of sin |m|φ below zero: 0, 1, −1, 2, −2 of l = 2 are z², xz, yz, x²−y², xy.
    pub m: i8,
    pub real: f64,
    /// Without it there is no parameter for it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub imaginary: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SOrbital {
    pub radial: OrbitalRadial,
    pub real: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub imaginary: Option<f64>,
}

/// The functions with ζ, a parameter `zeta`, go as exp(−ζr) far out: ζ = Z/(n a₀) for a nucleus of
/// charge Z.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum OrbitalRadial {
    /// ⟨j_0⟩, ⟨j_2⟩ … to 2l of a table.
    Integrals(Vec<RadialTerm>),
    /// That of the shell n of a hydrogen atom.
    Hydrogen { shell: u8, zeta: f64 },
    /// rⁿ exp(−ζr), normalized.
    Slater { power: u8, zeta: f64 },
}

fn factorial(n: usize) -> f64 {
    (1..=n).map(|i| i as f64).product()
}

/// ∫ t^µ exp(−t) j_l(xt) dt from 0 to ∞ for µ > l, and its derivative by x > 0. From the Laplace
/// transform of the spherical Bessel functions (Abramowitz & Stegun 11.4.36 with 10.1.1) and
/// Bessel's equation.
fn transform(l: usize, power: usize, x: f64) -> (f64, f64) {
    let one = |l: usize, power: usize| {
        let scale = 1.0 + x * x;
        let mut before = 0.0;
        let mut value = (2.0 * x).powi(l as i32) * factorial(l) / scale.powi(l as i32 + 1);
        for m in l + 1..power {
            let next = (2 * m) as f64 * value - ((m + l) * (m - l - 1)) as f64 * before;
            (before, value) = (value, next / scale);
        }
        value
    };
    let value = one(l, power);
    (value, l as f64 / x * value - one(l + 1, power + 1))
}

/// A function of Q with its derivatives by Q and by two exponents.
#[derive(Clone, Copy, Default)]
struct Curve {
    value: f64,
    by_q: f64,
    by_zeta: [f64; 2],
}

/// ⟨j_l⟩ of ζ^(n+3)/(n+2)! rⁿ exp(−ζr).
fn slater(l: usize, power: usize, zeta: f64, q: f64) -> Curve {
    let (value, slope) = transform(l, power + 2, q / zeta);
    let norm = factorial(power + 2);
    Curve {
        value: value / norm,
        by_q: slope / (zeta * norm),
        by_zeta: [-slope * q / (zeta * zeta * norm), 0.0],
    }
}

/// Σ a ζ^(p+3/2) r^p exp(−ζr): powers p and coefficients a.
type Polynomial = Vec<(usize, f64)>;

/// ∫ R₁ R₂ j_l(Qr) r² dr.
fn product(l: usize, one: (&Polynomial, f64), two: (&Polynomial, f64), q: f64) -> Curve {
    let zetas = [one.1, two.1];
    let zeta = one.1 + two.1;
    let x = q / zeta;
    let mut sum = Curve::default();
    for (i, a) in one.0 {
        for (j, b) in two.0 {
            let powers = [*i as f64 + 1.5, *j as f64 + 1.5];
            let all = (i + j + 3) as i32;
            let c = a * b * zetas[0].powf(powers[0]) * zetas[1].powf(powers[1]) / zeta.powi(all);
            let (value, slope) = transform(l, i + j + 2, x);
            sum.value += c * value;
            sum.by_q += c * slope / zeta;
            for n in 0..2 {
                let inner = powers[n] / zetas[n] - f64::from(all) / zeta;
                sum.by_zeta[n] += c * (value * inner - slope * x / zeta);
            }
        }
    }
    sum
}

impl OrbitalRadial {
    /// Of an orbital with this l; `None` for a table.
    fn polynomial(&self, l: usize) -> Result<Option<(Polynomial, f64)>, &'static str> {
        let (polynomial, zeta) = match *self {
            Self::Integrals(_) => return Ok(None),
            Self::Hydrogen { shell, zeta } => {
                let n = usize::from(shell);
                if !(l + 1..=9).contains(&n) {
                    return Err("the shell of an orbital is above its l and at most 9");
                }
                // R_nl with 2ζr in the associated Laguerre polynomial of degree n − l − 1.
                let nodes = n - l - 1;
                let norm = 8.0 * factorial(nodes) / ((2 * n) as f64 * factorial(n + l));
                let term = |k: usize| {
                    let choose =
                        factorial(n + l) / (factorial(nodes - k) * factorial(2 * l + 1 + k));
                    let sign = if k % 2 == 1 { -1.0 } else { 1.0 };
                    let scale = 2.0_f64.powi((l + k) as i32);
                    (l + k, sign * norm.sqrt() * scale * choose / factorial(k))
                };
                ((0..=nodes).map(term).collect(), zeta)
            }
            Self::Slater { power, zeta } => {
                let p = usize::from(power);
                if !(l..=9).contains(&p) {
                    return Err("the power of r in an orbital is its l or more, and at most 9");
                }
                let norm = 2.0_f64.powi(2 * p as i32 + 3) / factorial(2 * p + 2);
                (vec![(p, norm.sqrt())], zeta)
            }
        };
        if !(zeta.is_finite() && zeta > 0.0) {
            return Err("an exponent ζ is above 0");
        }
        Ok(Some((polynomial, zeta)))
    }
}

#[derive(Clone, Copy, Debug)]
enum Number {
    Fixed(f64),
    /// Among the parameters of the density.
    Own(usize),
}

impl Number {
    fn at(self, own: &[f64]) -> f64 {
        match self {
            Self::Fixed(value) => value,
            Self::Own(n) => own[n],
        }
    }
}

#[derive(Clone, Debug)]
enum Radial {
    Integral(magnetic::FormFactor),
    Slater { power: usize, zeta: usize },
}

#[derive(Clone, Debug)]
enum Part {
    /// Functions of the basis, each with a coefficient, and one radial function.
    Functions {
        first: usize,
        coefficients: Vec<Number>,
        degree: usize,
        radial: Radial,
    },
    Orbitals(Box<Mixed>),
}

/// [`Orbitals`] with the s orbital, if any, after the others.
#[derive(Clone, Debug)]
struct Mixed {
    degree: usize,
    values: Vec<[Number; 2]>,
    /// ⟨j_0⟩, ⟨j_2⟩ … or polynomial and exponent.
    radial: Result<Vec<magnetic::FormFactor>, (Polynomial, usize)>,
    s: Option<(Polynomial, usize)>,
    /// Of every function of the basis with every two orbitals, the mean of the product of the three.
    means: Vec<Vec<f64>>,
}

/// What an atom has beside the form factor that depends on Q² alone.
#[derive(Clone, Debug)]
pub(crate) struct Shape {
    basis: Arc<Basis>,
    parts: Vec<Part>,
    /// Of the first parameter in `MagneticModel::own`.
    first: usize,
    count: usize,
}

struct Builder<'a> {
    name: &'a str,
    own: &'a mut Vec<Own>,
    first: usize,
}

impl Builder<'_> {
    fn add(&mut self, name: &str, default: f64, limits: [f64; 2]) -> usize {
        self.own.push(Own {
            name: format!("{}/{name}", self.name),
            default,
            kind: Kind::Coefficient,
            limits,
        });
        self.own.len() - 1 - self.first
    }

    fn exponent(&mut self, name: &str, zeta: f64) -> usize {
        self.add(name, zeta, [0.1 * zeta, f64::INFINITY])
    }

    fn orbital(&mut self, m: &str, real: f64, imaginary: Option<f64>) -> [Number; 2] {
        [
            Number::Own(self.add(&format!("orbital_{m}"), real, UNBOUNDED)),
            match imaginary {
                Some(value) => Number::Own(self.add(&format!("orbital_i_{m}"), value, UNBOUNDED)),
                None => Number::Fixed(0.0),
            },
        ]
    }
}

impl Shape {
    /// `None` for a form factor that says all. `keepers` are the rotations of the site.
    pub(crate) fn new(
        name: &str,
        curve: &MagneticCurve,
        multipoles: &[Multipole],
        keepers: &[[[i32; 3]; 3]],
        cell: [f64; 6],
        own: &mut Vec<Own>,
    ) -> Result<Option<Self>, EngineError> {
        let refusal = |why: &str| unsupported(format!("magnetic atom {name}: {why}"));
        let mut multipoles = multipoles.to_vec();
        multipoles.sort_by_key(|own| (own.degree(), matches!(own, Multipole::Isotropic { .. })));
        for own in &multipoles {
            own.check().map_err(refusal)?;
        }
        let same = |two: &[Multipole]| match two {
            [
                Multipole::Isotropic { isotropic: a },
                Multipole::Isotropic { isotropic: b },
            ] => a.order == b.order,
            [Multipole::Isotropic { .. }, _] | [_, Multipole::Isotropic { .. }] => false,
            [a, b] => a.degree() == b.degree(),
            _ => false,
        };
        let twice = |i: usize| (0..i).any(|j| same(&[multipoles[i], multipoles[j]]));
        if (0..multipoles.len()).any(twice) {
            return Err(refusal("a multipole of the same order twice"));
        }
        let mut degrees: Vec<usize> = multipoles.iter().map(Multipole::degree).collect();
        match curve {
            MagneticCurve::Integrals(_) | MagneticCurve::Table(_) => {}
            MagneticCurve::Slater(_) => degrees.push(0),
            MagneticCurve::Orbitals(orbitals) => {
                let l = usize::from(orbitals.degree);
                if !(1..=3).contains(&l) {
                    return Err(refusal("orbitals are of l = 1, 2 or 3"));
                }
                degrees.extend((0..=l).map(|half| 2 * half));
                degrees.extend(orbitals.s.as_ref().map(|_| l));
            }
        }
        if degrees.is_empty() {
            return Ok(None);
        }
        degrees.sort_unstable();
        degrees.dedup();
        let basis = Basis::of(keepers, cell, degrees.into_iter());
        let first = own.len();
        let mut builder = Builder { name, own, first };
        let mut parts = Vec::new();
        match curve {
            MagneticCurve::Integrals(_) | MagneticCurve::Table(_) => {}
            MagneticCurve::Slater(SlaterDensity { power, zeta }) => {
                if !(zeta.is_finite() && *zeta > 0.0 && *power <= 9) {
                    return Err(refusal(
                        "a Slater function has ζ above 0 and a power up to 9",
                    ));
                }
                parts.push(Part::Functions {
                    first: 0,
                    coefficients: vec![Number::Fixed(1.0)],
                    degree: 0,
                    radial: Radial::Slater {
                        power: usize::from(*power),
                        zeta: builder.exponent("zeta", *zeta),
                    },
                });
            }
            MagneticCurve::Orbitals(orbitals) => {
                let mixed = orbitals.mixed(&basis, cell, &mut builder);
                parts.push(Part::Orbitals(Box::new(mixed.map_err(refusal)?)));
            }
        }
        for multipole in &multipoles {
            let degree = multipole.degree();
            let first = (basis.degrees().position(|l| l == degree)).unwrap_or(0);
            let count = basis.degrees().filter(|l| *l == degree).count();
            // The space group may allow none of this order.
            if count == 0 {
                continue;
            }
            let labels = basis.labels().skip(first).take(count);
            let coefficients = |prefix: &str| {
                labels
                    .map(|m| Number::Own(builder.add(&format!("{prefix}_{m}"), 0.0, UNBOUNDED)))
                    .collect()
            };
            parts.push(match multipole {
                Multipole::Integral(term) => Part::Functions {
                    first,
                    coefficients: coefficients("multipole"),
                    degree,
                    radial: Radial::Integral(term.alone()),
                },
                Multipole::Isotropic { isotropic } => Part::Functions {
                    first,
                    coefficients: vec![Number::Own(builder.add(
                        &format!("isotropic_{}", isotropic.order),
                        0.0,
                        UNBOUNDED,
                    ))],
                    degree,
                    radial: Radial::Integral(isotropic.alone()),
                },
                Multipole::Slater { slater } => Part::Functions {
                    first,
                    coefficients: coefficients("multipole"),
                    degree,
                    radial: Radial::Slater {
                        power: usize::from(slater.power),
                        zeta: builder.exponent(&format!("multipole_zeta_{degree}"), slater.zeta),
                    },
                },
            });
        }
        let count = own.len() - first;
        Ok(Some(Self {
            basis: Arc::new(basis),
            parts,
            first,
            count,
        }))
    }

    pub(crate) fn own(&self) -> std::ops::Range<usize> {
        self.first..self.first + self.count
    }
}

impl Multipole {
    /// Of the harmonics.
    fn degree(&self) -> usize {
        match self {
            Self::Integral(term) => usize::from(term.order),
            Self::Isotropic { .. } => 0,
            Self::Slater { slater } => usize::from(slater.order),
        }
    }

    fn check(&self) -> Result<(), &'static str> {
        match self {
            Self::Integral(term) | Self::Isotropic { isotropic: term } => {
                if !matches!(term.order, 2 | 4 | 6) {
                    return Err("multipoles are of ⟨j_l⟩ with l = 2, 4 or 6");
                }
                if !term.is_finite() {
                    return Err("a multipole without numbers");
                }
            }
            Self::Slater { slater } => {
                let least = slater.order.saturating_sub(1);
                if slater.order > 6 || !(least..=9).contains(&slater.power) {
                    return Err(
                        "a Slater multipole has an order l up to 6 and a power of r from l − 1 to 9",
                    );
                }
                if !(slater.zeta.is_finite() && slater.zeta > 0.0) {
                    return Err("an exponent ζ is above 0");
                }
            }
        }
        Ok(())
    }
}

impl RadialTerm {
    fn alone(&self) -> magnetic::FormFactor {
        magnetic::FormFactor::Integrals(vec![self.weighted()])
    }
}

impl Orbitals {
    fn mixed(
        &self,
        basis: &Basis,
        cell: [f64; 6],
        builder: &mut Builder<'_>,
    ) -> Result<Mixed, &'static str> {
        let l = usize::from(self.degree);
        let place = |m: i8| match m {
            0 => 0,
            m if m > 0 => 2 * usize::from(m.unsigned_abs()) - 1,
            m => 2 * usize::from(m.unsigned_abs()),
        };
        let places: Vec<usize> = self.coefficients.iter().map(|c| place(c.m)).collect();
        let reference = self.coefficients.first().ok_or("no orbitals")?;
        if (places.iter().enumerate()).any(|(i, p)| *p > 2 * l || places[..i].contains(p)) {
            return Err("an orbital has m from −l to l, each once");
        }
        if reference.real == 0.0 || reference.imaginary.is_some() {
            return Err("the first orbital sets the scale: its coefficient is real and not 0");
        }
        let numbers = (self.coefficients.iter()).flat_map(|c| [Some(c.real), c.imaginary]);
        let of_s = self.s.iter().flat_map(|s| [Some(s.real), s.imaginary]);
        if !numbers.chain(of_s).flatten().all(f64::is_finite) {
            return Err("an orbital without numbers");
        }
        let axes = match self.axes {
            None => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            Some([z, x]) => (basis.axes(z, x, cell)).ok_or(
                "the axes of the orbitals are two lattice vectors in different directions",
            )?,
        };
        let radial = match (&self.radial, self.radial.polynomial(l)?) {
            (OrbitalRadial::Integrals(terms), _) => {
                if self.s.is_some() {
                    return Err("orbitals with an s part need hydrogen or Slater functions");
                }
                let of = |order: usize| {
                    let mut found = terms.iter().filter(|t| usize::from(t.order) == order);
                    match (found.next(), found.next()) {
                        (Some(term), None) if term.is_finite() => Ok(term.alone()),
                        _ => Err("orbitals need ⟨j_0⟩, ⟨j_2⟩ … to 2l of their ion, each once"),
                    }
                };
                Ok((0..=l).map(|half| of(2 * half)).collect::<Result<_, _>>()?)
            }
            (_, Some((polynomial, zeta))) => Err((polynomial, builder.exponent("zeta", zeta))),
            (_, None) => return Err("orbitals without a radial function"),
        };
        let mut values = vec![[Number::Fixed(reference.real), Number::Fixed(0.0)]];
        for c in &self.coefficients[1..] {
            let m = match c.m {
                0 => "0".to_owned(),
                m => format!("{}{}", m.unsigned_abs(), if m > 0 { "+" } else { "-" }),
            };
            values.push(builder.orbital(&m, c.real, c.imaginary));
        }
        let s = match &self.s {
            None => None,
            Some(s) => {
                let (polynomial, zeta) =
                    (s.radial.polynomial(0)?).ok_or("an s orbital is a hydrogen or Slater one")?;
                values.push(builder.orbital("s", s.real, s.imaginary));
                Some((polynomial, builder.exponent("zeta_s", zeta)))
            }
        };
        let pairs = |n: [f64; 3]| {
            let own = axes.map(|axis| (0..3).map(|i| axis[i] * n[i]).sum());
            let all = harmonics(l, own);
            let mut each: Vec<f64> = places.iter().map(|p| all[*p].value).collect();
            each.extend(self.s.as_ref().map(|_| 1.0));
            let products = each.iter().flat_map(|a| each.iter().map(move |b| a * b));
            products.collect()
        };
        Ok(Mixed {
            degree: l,
            values,
            radial,
            s,
            means: basis.means(2 * l, pairs),
        })
    }
}

/// [`Shape`] at some values of its parameters.
pub(crate) struct Density {
    shape: Shape,
    values: Vec<f64>,
    /// Of each image that `crate::magnetic` does not know as such, or as it numbers them.
    rotations: Vec<[[i32; 3]; 3]>,
}

/// The part of the form factor that a function of the basis has, without the iˡ.
struct Share {
    function: usize,
    value: f64,
    by_q: f64,
    by_own: Vec<(usize, f64)>,
}

impl Density {
    pub(crate) fn new(shape: Shape, own: &[f64], rotations: Vec<[[i32; 3]; 3]>) -> Self {
        Self {
            values: own[shape.own()].to_vec(),
            shape,
            rotations,
        }
    }

    pub(crate) fn count(&self) -> usize {
        self.shape.count
    }

    pub(crate) fn at(
        &self,
        image: usize,
        q: [f64; 3],
        cell: [f64; 6],
        metric: &Metric,
    ) -> Aspherical {
        let rotation = &self.rotations[image];
        let q = crate::engine::magnetic::turned(q, rotation);
        let (square, square_by) = metric.q_squared(q);
        let square_by_index = metric.q_squared_by_index(q);
        let size = 2.0 * PI * square.sqrt();
        let functions = self.shape.basis.at(q, cell);
        let degrees: Vec<usize> = self.shape.basis.degrees().collect();
        let mut value = Complex64::ZERO;
        let mut by_square = Complex64::ZERO;
        let mut by_index = [Complex64::ZERO; 3];
        let mut by_cell = [Complex64::ZERO; 6];
        let mut by_own = vec![Complex64::ZERO; self.shape.count];
        for part in &self.shape.parts {
            for share in part.shares(&self.values, size, &degrees) {
                let y = &functions[share.function];
                let turn = Complex64::I.powu((degrees[share.function] % 4) as u32);
                let radial = turn * share.value;
                value += radial * y.value;
                by_square += turn * (share.by_q * 2.0 * PI * PI / size * y.value);
                for (sum, slope) in by_cell.iter_mut().zip(y.by_cell) {
                    *sum += radial * slope;
                }
                for (sum, slope) in by_index.iter_mut().zip(y.by_index) {
                    *sum += radial * slope;
                }
                for (n, slope) in share.by_own {
                    by_own[n] += turn * (slope * y.value);
                }
            }
        }
        for (sum, square) in by_cell.iter_mut().zip(square_by) {
            *sum += by_square * square;
        }
        for (sum, square) in by_index.iter_mut().zip(square_by_index) {
            *sum += by_square * square;
        }
        Aspherical {
            value,
            by_index: std::array::from_fn(|i| {
                (0..3)
                    .map(|j| by_index[j] * f64::from(rotation[i][j]))
                    .sum()
            }),
            by_cell,
            by_own,
        }
    }
}

fn integral(of: &magnetic::FormFactor, q: f64) -> Curve {
    let scale = 1.0 / (4.0 * PI).powi(2);
    let (value, slope) = of.at(scale * q * q);
    Curve {
        value,
        by_q: 2.0 * scale * q * slope,
        by_zeta: [0.0; 2],
    }
}

impl Part {
    fn shares(&self, own: &[f64], q: f64, degrees: &[usize]) -> Vec<Share> {
        match self {
            Self::Functions {
                first,
                coefficients,
                degree,
                radial,
            } => {
                let (curve, zeta) = match radial {
                    Radial::Integral(of) => (integral(of, q), None),
                    Radial::Slater { power, zeta } => {
                        (slater(*degree, *power, own[*zeta], q), Some(*zeta))
                    }
                };
                let share = |(n, c): (usize, &Number)| {
                    let mut by_own = Vec::new();
                    if let Number::Own(i) = c {
                        by_own.push((*i, curve.value));
                    }
                    let c = c.at(own);
                    by_own.extend(zeta.map(|i| (i, c * curve.by_zeta[0])));
                    Share {
                        function: first + n,
                        value: c * curve.value,
                        by_q: c * curve.by_q,
                        by_own,
                    }
                };
                coefficients.iter().enumerate().map(share).collect()
            }
            Self::Orbitals(mixed) => mixed.shares(own, q, degrees),
        }
    }
}

impl Mixed {
    fn shares(&self, own: &[f64], q: f64, degrees: &[usize]) -> Vec<Share> {
        let l = self.degree;
        let count = self.values.len();
        let is_s = |a: usize| self.s.is_some() && a + 1 == count;
        // Both of l, one of them s, both s.
        let curves = |order: usize| -> [Curve; 3] {
            let mut found = [Curve::default(); 3];
            if order.is_multiple_of(2) && order <= 2 * l {
                found[0] = match &self.radial {
                    Ok(integrals) => integral(&integrals[order / 2], q),
                    Err((p, zeta)) => product(order, (p, own[*zeta]), (p, own[*zeta]), q),
                };
            }
            if let (Err((p, zeta)), Some((s, zeta_s))) = (&self.radial, &self.s) {
                if order == l {
                    found[1] = product(order, (p, own[*zeta]), (s, own[*zeta_s]), q);
                }
                if order == 0 {
                    found[2] = product(order, (s, own[*zeta_s]), (s, own[*zeta_s]), q);
                }
            }
            found
        };
        let values: Vec<[f64; 2]> = self.values.iter().map(|v| v.map(|n| n.at(own))).collect();
        let norm: f64 = values.as_flattened().iter().map(|v| v * v).sum();
        let mut each: Vec<(usize, [Curve; 3])> = Vec::new();
        let mut shares = Vec::new();
        for (function, (&order, means)) in degrees.iter().zip(&self.means).enumerate() {
            if each.last().is_none_or(|(l, _)| *l != order) {
                each.push((order, curves(order)));
            }
            let curves = &each[each.len() - 1].1;
            // Σ over two orbitals of their coefficients, the mean and something of the curve.
            let form = |of: &dyn Fn(usize, &Curve) -> f64| {
                let entry = |a: usize, b: usize| {
                    let class = usize::from(is_s(a)) + usize::from(is_s(b));
                    means[a * count + b] * of(class, &curves[class])
                };
                let along = |a: usize, part: usize| -> f64 {
                    (0..count).map(|b| entry(a, b) * values[b][part]).sum()
                };
                let slopes: Vec<[f64; 2]> =
                    (0..count).map(|a| [along(a, 0), along(a, 1)]).collect();
                let pairs = slopes.as_flattened().iter().zip(values.as_flattened());
                (pairs.map(|(s, v)| s * v).sum::<f64>() / norm, slopes)
            };
            let (value, slopes) = form(&|_, curve| curve.value);
            let mut by_own = Vec::new();
            for ((names, slope), at) in self.values.iter().zip(&slopes).zip(&values) {
                for part in 0..2 {
                    if let Number::Own(n) = names[part] {
                        by_own.push((n, 2.0 * (slope[part] - value * at[part]) / norm));
                    }
                }
            }
            if let Err((_, zeta)) = &self.radial {
                let slope = form(&|class, curve| match class {
                    0 => curve.by_zeta[0] + curve.by_zeta[1],
                    1 => curve.by_zeta[0],
                    _ => 0.0,
                });
                by_own.push((*zeta, slope.0));
            }
            if let Some((_, zeta)) = &self.s {
                let slope = form(&|class, curve| match class {
                    0 => 0.0,
                    1 => curve.by_zeta[1],
                    _ => curve.by_zeta[0] + curve.by_zeta[1],
                });
                by_own.push((*zeta, slope.0));
            }
            shares.push(Share {
                function,
                value,
                by_q: form(&|_, curve| curve.by_q).0,
                by_own,
            });
        }
        shares
    }
}

impl MagneticFormFactor {
    /// The part that depends on Q² alone and has no parameters: none of a density with its own.
    pub(crate) fn plain(&self) -> Result<magnetic::FormFactor, EngineError> {
        match self.curve {
            MagneticCurve::Slater(_) | MagneticCurve::Orbitals(_) => {
                Ok(magnetic::FormFactor::Integrals(Vec::new()))
            }
            MagneticCurve::Integrals(_) | MagneticCurve::Table(_) => self.prepared(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const IDENTITY: [[i32; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    const OBLIQUE: [f64; 6] = [5.0, 6.0, 7.0, 82.0, 97.0, 108.0];
    const CUBE: [f64; 6] = [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];

    /// By the series for small x, where the recurrence cancels.
    fn bessel(l: usize, x: f64) -> f64 {
        if x > 1.0 + l as f64 {
            let mut before = x.sin() / x;
            let mut value = (before - x.cos()) / x;
            if l == 0 {
                return before;
            }
            for n in 1..l {
                (before, value) = (value, (2 * n + 1) as f64 / x * value - before);
            }
            return value;
        }
        let mut term = (1..=l).fold(1.0, |t, n| t * x / (2 * n + 1) as f64);
        let mut sum = term;
        for k in 1..60 {
            term *= -x * x / (2 * k * (2 * (l + k) + 1)) as f64;
            sum += term;
        }
        sum
    }

    /// ∫ f(r) dr by Simpson's rule far enough out for exponents above 1.
    fn integrated(f: impl Fn(f64) -> f64) -> f64 {
        let (count, end) = (40_000, 60.0);
        let step = end / f64::from(count);
        let weight = |i: i32| match i {
            0 => 1.0,
            i if i == count => 1.0,
            i if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        let all = (0..=count).map(|i| weight(i) * f(step * f64::from(i)));
        all.sum::<f64>() * step / 3.0
    }

    #[test]
    fn a_slater_function_has_its_bessel_transform() {
        for (l, power) in [
            (0, 0),
            (0, 4),
            (1, 1),
            (2, 1),
            (2, 4),
            (3, 4),
            (4, 4),
            (6, 5),
        ] {
            for q in [0.3, 2.5, 11.0] {
                let zeta: f64 = 1.7;
                let norm = zeta.powi(power as i32 + 3) / factorial(power + 2);
                let wanted = integrated(|r| {
                    norm * r.powi(power as i32 + 2) * (-zeta * r).exp() * bessel(l, q * r)
                });
                let found = slater(l, power, zeta, q).value;
                assert!(
                    (found - wanted).abs() < 1.0e-9,
                    "{l} {power} {q}: {found} {wanted}"
                );
            }
        }
    }

    #[test]
    fn orbitals_have_the_transform_of_their_products() {
        let of = |radial: OrbitalRadial, l| radial.polynomial(l).unwrap().unwrap();
        let radials = [
            (
                of(
                    OrbitalRadial::Hydrogen {
                        shell: 4,
                        zeta: 1.3,
                    },
                    1,
                ),
                1,
            ),
            (
                of(
                    OrbitalRadial::Hydrogen {
                        shell: 3,
                        zeta: 1.6,
                    },
                    2,
                ),
                2,
            ),
            (
                of(
                    OrbitalRadial::Slater {
                        power: 2,
                        zeta: 1.9,
                    },
                    0,
                ),
                0,
            ),
        ];
        let value = |(p, zeta): &(Polynomial, f64), r: f64| -> f64 {
            let terms = (p.iter()).map(|(n, a)| a * zeta.powf(*n as f64 + 1.5) * r.powi(*n as i32));
            terms.sum::<f64>() * (-zeta * r).exp()
        };
        for (radial, l) in &radials {
            let norm = integrated(|r| (r * value(radial, r)).powi(2));
            assert!((norm - 1.0).abs() < 1.0e-9, "l = {l}: {norm}");
        }
        // Text books: R of 3d goes as r² exp(−ζr), that of 1s has ⟨j0⟩ = (1 + (Q/2ζ)²)⁻².
        assert_eq!(radials[1].0.0.len(), 1);
        let (p, zeta) = of(
            OrbitalRadial::Hydrogen {
                shell: 1,
                zeta: 2.0,
            },
            0,
        );
        let found = product(0, (&p, zeta), (&p, zeta), 3.0).value;
        assert!((found - (1.0_f64 + 0.5625).powi(-2)).abs() < 1.0e-14);
        for (a, b, l) in [(0, 0, 2), (1, 1, 4), (0, 2, 1), (2, 2, 0)] {
            let [(one, _), (two, _)] = [&radials[a], &radials[b]];
            for q in [0.4, 3.0, 9.0] {
                let wanted =
                    integrated(|r| r * r * value(one, r) * value(two, r) * bessel(l, q * r));
                let found = product(l, (&one.0, one.1), (&two.0, two.1), q).value;
                assert!((found - wanted).abs() < 1.0e-9, "{l} {q}: {found} {wanted}");
            }
        }
    }

    fn made(
        curve: &MagneticCurve,
        multipoles: &[Multipole],
        keepers: &[[[i32; 3]; 3]],
        cell: [f64; 6],
    ) -> (Shape, Vec<Own>) {
        let mut own = Vec::new();
        let shape = Shape::new("m", curve, multipoles, keepers, cell, &mut own);
        (shape.unwrap().unwrap(), own)
    }

    fn value(shape: &Shape, own: &[f64], q: [f64; 3], cell: [f64; 6]) -> Aspherical {
        let density = Density::new(shape.clone(), own, vec![IDENTITY]);
        density.at(0, q, cell, &Metric::new(cell))
    }

    fn orbital(m: i8, real: f64, imaginary: Option<f64>) -> OrbitalCoefficient {
        OrbitalCoefficient { m, real, imaginary }
    }

    fn mixed() -> MagneticCurve {
        MagneticCurve::Orbitals(Box::new(Orbitals {
            degree: 1,
            radial: OrbitalRadial::Hydrogen {
                shell: 3,
                zeta: 4.0,
            },
            coefficients: vec![
                orbital(0, 1.0, None),
                orbital(1, 0.4, Some(-0.3)),
                orbital(-1, -0.7, None),
            ],
            s: Some(SOrbital {
                radial: OrbitalRadial::Slater {
                    power: 1,
                    zeta: 5.0,
                },
                real: 0.5,
                imaginary: Some(0.2),
            }),
            axes: Some([[1.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
        }))
    }

    fn numbers() -> Vec<Multipole> {
        let isotropic = RadialTerm {
            weight: 1.0,
            order: 2,
            gaussians: [[1.1, 18.0], [1.4, 7.0], [0.4, 2.6]],
            constant: 0.002,
        };
        let slater = |order, zeta| Multipole::Slater {
            slater: SlaterMultipole {
                order,
                power: 4,
                zeta,
            },
        };
        vec![
            slater(3, 6.0),
            slater(0, 9.0),
            Multipole::Isotropic { isotropic },
        ]
    }

    #[test]
    fn derivatives_are_those_of_the_value() {
        let (shape, own) = made(&mixed(), &numbers(), &[IDENTITY], OBLIQUE);
        let names: Vec<&str> = own.iter().map(|own| &own.name[2..]).collect();
        assert_eq!(
            names[..6],
            [
                "zeta",
                "orbital_1+",
                "orbital_i_1+",
                "orbital_1-",
                "orbital_s",
                "orbital_i_s"
            ]
        );
        assert_eq!(names[6..9], ["zeta_s", "multipole_0_0", "multipole_zeta_0"]);
        assert_eq!(
            (names[9], names[17], names.len()),
            ("isotropic_2", "multipole_zeta_3", 18)
        );
        let mut at: Vec<f64> = own.iter().map(|own| own.default).collect();
        for (n, value) in at.iter_mut().enumerate().filter(|(_, v)| **v == 0.0) {
            *value = 0.1 + 0.03 * n as f64;
        }
        let q = [1.0, -2.0, 1.5];
        let found = value(&shape, &at, q, OBLIQUE);
        let step = 1.0e-5;
        let near = |by: Complex64, sides: [Complex64; 2], what: &str| {
            let slope = (sides[1] - sides[0]) / (2.0 * step);
            assert!((slope - by).norm() < 1.0e-8, "{what}: {by} {slope}");
        };
        let signs = [-step, step];
        for (n, name) in names.iter().enumerate() {
            let sides = signs.map(|d| {
                let mut own = at.clone();
                own[n] += d;
                value(&shape, &own, q, OBLIQUE).value
            });
            near(found.by_own[n], sides, name);
        }
        for i in 0..3 {
            let sides = signs.map(|d| {
                let mut q = q;
                q[i] += d;
                value(&shape, &at, q, OBLIQUE).value
            });
            near(found.by_index[i], sides, "index");
        }
        for i in 0..6 {
            let sides = signs.map(|d| {
                let mut cell = OBLIQUE;
                cell[i] += d;
                value(&shape, &at, q, cell).value
            });
            near(found.by_cell[i], sides, "cell");
        }
    }

    /// The density of (a x + b y + c z)² by numbers: f = Σ iˡ D ⟨j_l⟩ y as in the coefficients of
    /// the products of two p functions.
    #[test]
    fn a_p_orbital_has_the_coefficients_of_its_square() {
        let [a, b, c] = [0.6, -0.5, 1.0];
        let zeta = 4.0;
        let curve = MagneticCurve::Orbitals(Box::new(Orbitals {
            degree: 1,
            radial: OrbitalRadial::Slater { power: 1, zeta },
            coefficients: vec![
                orbital(0, c, None),
                orbital(1, a, None),
                orbital(-1, b, None),
            ],
            s: None,
            axes: None,
        }));
        let (shape, own) = made(&curve, &[], &[IDENTITY], CUBE);
        let own: Vec<f64> = own.iter().map(|own| own.default).collect();
        let q = [1.0, 2.0, -1.0];
        let n = q.map(|h| h / 6.0_f64.sqrt());
        let size = 2.0 * PI * 6.0_f64.sqrt() / CUBE[0];
        let along: f64 = [a, b, c].iter().zip(n).map(|(a, n)| a * n).sum();
        let square = a * a + b * b + c * c;
        let radial = OrbitalRadial::Slater { power: 1, zeta };
        let (p, _) = radial.polynomial(1).unwrap().unwrap();
        let j = |l| product(l, (&p, zeta), (&p, zeta), size).value;
        // 3 (v·r)² = |v|² + 2 |v|² P₂, whose transform is ⟨j0⟩ − 2 P₂(v·n) ⟨j2⟩.
        let wanted = j(0) - (3.0 * along * along / square - 1.0) * j(2);
        let found = value(&shape, &own, q, CUBE).value;
        assert!((found - wanted).norm() < 1.0e-12, "{found} {wanted}");
    }

    /// One eg orbital in a cubic field counts as the mean of the two:
    /// f = ⟨j0⟩ + 3/2 A ⟨j4⟩ (Weiss & Freeman, J. Phys. Chem. Solids 10 (1959) 147, γ = 1).
    #[test]
    fn an_orbital_is_averaged_over_the_symmetry_of_the_site() {
        let mut keepers = Vec::new();
        for order in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            for signs in 0..8 {
                let entry = |i: usize, j: usize| match order[i] == j {
                    true if signs >> i & 1 == 1 => -1,
                    true => 1,
                    false => 0,
                };
                keepers.push(std::array::from_fn(|i| {
                    std::array::from_fn(|j| entry(i, j))
                }));
            }
        }
        let radial = OrbitalRadial::Hydrogen {
            shell: 3,
            zeta: 4.0,
        };
        let (p, zeta) = radial.polynomial(2).unwrap().unwrap();
        for m in [0, 2] {
            let curve = MagneticCurve::Orbitals(Box::new(Orbitals {
                degree: 2,
                radial: radial.clone(),
                coefficients: vec![orbital(m, 1.0, None)],
                s: None,
                axes: None,
            }));
            let (shape, own) = made(&curve, &[], &keepers, CUBE);
            let own: Vec<f64> = own.iter().map(|own| own.default).collect();
            for q in [[1.0, 2.0, 0.0], [1.0, 1.0, 1.0], [3.0, -1.0, 2.0]] {
                let [h, k, l] = q.map(|h| h * h);
                let all: f64 = h + k + l;
                let a = (h * h + k * k + l * l - 3.0 * (h * k + k * l + l * h)) / (all * all);
                let size = 2.0 * PI * all.sqrt() / CUBE[0];
                let j = |l| product(l, (&p, zeta), (&p, zeta), size).value;
                let found = value(&shape, &own, q, CUBE).value;
                let wanted = j(0) + 1.5 * a * j(4);
                assert!(
                    (found - wanted).norm() < 1.0e-12,
                    "{m} {q:?} {found} {wanted}"
                );
            }
        }
    }

    #[test]
    fn what_has_no_meaning_is_refused() {
        let slater = |order, power, zeta| Multipole::Slater {
            slater: SlaterMultipole { order, power, zeta },
        };
        let plain = MagneticCurve::Table(Vec::new());
        let error = |curve: &MagneticCurve, multipoles: &[Multipole]| {
            let made = Shape::new("m", curve, multipoles, &[IDENTITY], CUBE, &mut Vec::new());
            made.unwrap_err().to_string()
        };
        for (multipoles, why) in [
            (vec![slater(3, 1, 5.0)], "l − 1"),
            (vec![slater(2, 2, 0.0)], "above 0"),
            (vec![slater(2, 2, 3.0), slater(2, 3, 3.0)], "twice"),
        ] {
            assert!(error(&plain, &multipoles).contains(why));
        }
        type Change = fn(&mut Orbitals);
        let changed = |change: Change| {
            let MagneticCurve::Orbitals(mut own) = mixed() else {
                unreachable!()
            };
            change(&mut own);
            error(&MagneticCurve::Orbitals(own), &[])
        };
        let changes: [(Change, &str); 5] = [
            (|own| own.coefficients[0].real = 0.0, "sets the scale"),
            (|own| own.coefficients[1].m = 2, "from −l to l"),
            (
                |own| {
                    own.radial = OrbitalRadial::Hydrogen {
                        shell: 1,
                        zeta: 4.0,
                    }
                },
                "shell",
            ),
            (
                |own| own.radial = OrbitalRadial::Integrals(Vec::new()),
                "s part",
            ),
            (|own| own.axes = Some([[1.0, 0.0, 0.0]; 2]), "axes"),
        ];
        for (change, why) in changes {
            let error = changed(change);
            assert!(error.contains(why), "{error}");
        }
    }
}
