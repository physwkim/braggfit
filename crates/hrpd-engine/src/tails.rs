//! Moments of exponential tails under a pseudo-Voigt, of which the pulse shapes of time-of-flight
//! neutrons are made: T_n(x) = ∫₀^∞ tⁿ e^(-kt) P(x - t) dt.

use std::f64::consts::{FRAC_1_PI, LN_2, PI};
use std::ops::{Add, Mul, Sub};
use std::sync::LazyLock;

use fearless_simd::{Level, dispatch};

use crate::shapes::pseudo_voigt;
use crate::tof::PulseShape;

/// The most moments anything here asks for.
const MOMENTS: usize = 14;
/// Euler's constant.
const GAMMA: f64 = 0.577_215_664_901_532_9;

/// T_n of one n, with its slopes by x and by the width of P: the variance of a Gaussian, the half
/// width of a Lorentzian, the FWHM and η of a pseudo-Voigt.
#[derive(Clone, Copy, Debug)]
struct Moment<const W: usize> {
    value: f64,
    by_x: f64,
    by_width: [f64; W],
}

impl<const W: usize> Moment<W> {
    const NONE: Self = Self {
        value: 0.0,
        by_x: 0.0,
        by_width: [0.0; W],
    };
}

impl<const W: usize> Add for Moment<W> {
    type Output = Self;

    fn add(self, other: Self) -> Self {
        Self {
            value: self.value + other.value,
            by_x: self.by_x + other.by_x,
            by_width: std::array::from_fn(|i| self.by_width[i] + other.by_width[i]),
        }
    }
}

impl<const W: usize> Mul<f64> for Moment<W> {
    type Output = Self;

    fn mul(self, by: f64) -> Self {
        Self {
            value: self.value * by,
            by_x: self.by_x * by,
            by_width: self.by_width.map(|v| v * by),
        }
    }
}

impl<const W: usize> Sub for Moment<W> {
    type Output = Self;

    fn sub(self, other: Self) -> Self {
        self + other * -1.0
    }
}

#[derive(Clone, Copy, Debug)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    fn square(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    fn inverse(self) -> Self {
        let square = self.square();
        Self::new(self.re / square, -self.im / square)
    }

    fn times(self, other: Self) -> Self {
        Self::new(
            self.re * other.re - self.im * other.im,
            self.re * other.im + self.im * other.re,
        )
    }

    fn plus(self, other: Self) -> Self {
        Self::new(self.re + other.re, self.im + other.im)
    }

    fn scaled(self, by: f64) -> Self {
        Self::new(self.re * by, self.im * by)
    }

    fn exp(self) -> Self {
        let (sin, cos) = self.im.sin_cos();
        Self::new(cos, sin).scaled(self.re.exp())
    }

    fn ln(self) -> Self {
        Self::new(self.re.hypot(self.im).ln(), self.im.atan2(self.re))
    }
}

/// From here on the asymptotic series of the moments reach the last digits.
const FAR: f64 = 40.0;

/// e^z E₁(z) for |z| < [`FAR`]: Abramowitz & Stegun, eqs. 5.1.11 and 5.1.22. The series loses
/// e^(|z| + Re z) of its digits, and the fraction converges the slower the smaller that is.
fn summed_e1(z: Complex) -> Complex {
    let size = z.re.hypot(z.im);
    if size + z.re < 4.0 {
        let mut power = Complex::new(-1.0, 0.0);
        let mut sum = Complex::new(-GAMMA, 0.0).plus(z.ln().scaled(-1.0));
        for n in 1..=200 {
            let n = f64::from(n);
            power = power.times(z).scaled(-1.0 / n);
            sum = sum.plus(power.scaled(1.0 / n));
            if n > size && power.square() < 1.0e-34 * n * n * sum.square() {
                break;
            }
        }
        return z.exp().times(sum);
    }
    // 1 / (z + 1 - 1/(z + 3 - 4/(z + 5 - …))), the even part of eq. 5.1.22.
    let terms = (200.0 / (size + z.re)).ceil() as usize + 12;
    let mut tail = z.plus(Complex::new(2.0 * terms as f64 + 1.0, 0.0));
    for n in (1..=terms).rev() {
        let n = n as f64;
        tail = z
            .plus(Complex::new(2.0 * n - 1.0, 0.0))
            .plus(tail.inverse().scaled(-n * n));
    }
    tail.inverse()
}

/// Distance of the points of [`GRID`].
const STEP: f64 = 0.5;
/// Points along half an axis.
const HALF: usize = (FAR / STEP) as usize;

fn on_grid(row: usize, column: usize) -> Complex {
    Complex::new(
        (column as f64 + 0.5) * STEP - FAR,
        (row as f64 + 0.5) * STEP,
    )
}

/// e^z E₁(z) in the middles of squares over the half circle Im z > 0, |z| < [`FAR`].
static GRID: LazyLock<Vec<Complex>> = LazyLock::new(|| {
    let places = (0..HALF).flat_map(|row| (0..2 * HALF).map(move |column| on_grid(row, column)));
    places.map(summed_e1).collect()
});

/// e^z E₁(z) for |z| < [`FAR`] and Im z >= 0. Of f' = f - 1/z follows its Taylor series, which
/// converges as (distance / |z|)ⁿ.
fn scaled_e1(z: Complex) -> Complex {
    if z.square() < 4.0 {
        return summed_e1(z);
    }
    let row = ((z.im / STEP) as usize).min(HALF - 1);
    let column = (((z.re + FAR) / STEP) as usize).min(2 * HALF - 1);
    let middle = on_grid(row, column);
    let mut term = GRID[row * 2 * HALF + column];
    let mut sum = term;
    let away = z.plus(middle.scaled(-1.0));
    let ratio = away.times(middle.inverse()).scaled(-1.0);
    let mut power = Complex::new(1.0, 0.0);
    for n in 1..40 {
        power = power.times(ratio);
        term = away.times(term).plus(power).scaled(1.0 / f64::from(n));
        sum = sum.plus(term);
        if term.square() < 1.0e-35 * sum.square() {
            break;
        }
    }
    sum
}

/// Under (h/π) / (x² + h²). With w = x - ih it is -Im N_n / π, where
/// N_n = ∫ tⁿ e^(-kt) / (t - w) dt, N₀ = e^(-kw) E₁(-kw) and N_(n+1) = n!/k^(n+1) + w N_n.
fn lorentzian<const COUNT: usize>(k: f64, x: f64, h: f64) -> [Moment<1>; COUNT] {
    let w = Complex::new(x, -h);
    let inverse = w.inverse();
    let mut n = [Complex::new(0.0, 0.0); COUNT];
    let p = w.scaled(-k);
    if p.re.hypot(p.im) < FAR {
        n[0] = scaled_e1(p);
        let mut constant = 1.0 / k;
        for i in 1..COUNT {
            n[i] = w.times(n[i - 1]).plus(Complex::new(constant, 0.0));
            constant *= i as f64 / k;
        }
    } else {
        // N_n = -Σ (n + j)! / (k^(n+j+1) w^(j+1)); the recurrence would cancel.
        let step = inverse.scaled(1.0 / k);
        let mut factor = 1.0 / k;
        for (i, moment) in n.iter_mut().enumerate() {
            if i > 0 {
                factor *= i as f64 / k;
            }
            let mut term = inverse.scaled(-factor);
            let mut before = f64::INFINITY;
            for j in 1..60 {
                *moment = moment.plus(term);
                term = term.times(step).scaled((i + j) as f64);
                let size = term.re.abs() + term.im.abs();
                if size >= before || size < 1.0e-17 * moment.im.abs() {
                    break;
                }
                before = size;
            }
        }
    }
    std::array::from_fn(|i| {
        // By w.
        let slope = n[i].scaled(-k).plus(match i {
            0 => inverse.scaled(-1.0),
            _ => n[i - 1].scaled(i as f64),
        });
        Moment {
            value: -FRAC_1_PI * n[i].im,
            by_x: -FRAC_1_PI * slope.im,
            // dw/dh = -i
            by_width: [FRAC_1_PI * slope.re],
        }
    })
}

/// e^(y²) erfc(y) for y >= 0.
pub(crate) fn scaled_erfc(y: f64) -> f64 {
    if y < 2.0 {
        // Σ of A&S eq. 7.1.6 for erf.
        let (mut term, mut sum, mut n) = (y, y, 1.0);
        while term > 1.0e-18 * sum {
            term *= 2.0 * y * y / (2.0 * n + 1.0);
            sum += term;
            n += 1.0;
        }
        return (y * y).exp() - 2.0 / PI.sqrt() * sum;
    }
    // A&S eq. 7.1.14
    let terms = (200.0 / (y * y)).ceil() as usize + 12;
    let mut tail = y;
    for n in (1..=terms).rev() {
        tail = y + 0.5 * n as f64 / tail;
    }
    1.0 / (PI.sqrt() * tail)
}

/// Complementary error function.
#[must_use]
pub fn erfc(x: f64) -> f64 {
    let positive = (-x * x).exp() * scaled_erfc(x.abs());
    if x < 0.0 { 2.0 - positive } else { positive }
}

/// Under a Gaussian g of variance v: T₀ = ½ e^(k²v/2 - kx) erfc((kv - x) / √(2v)),
/// T₁ = v g - κv T₀ and T_(n+1) = n v T_(n-1) - κv T_n with κ = k - x/v.
fn gaussian<const COUNT: usize>(k: f64, x: f64, v: f64) -> [Moment<1>; COUNT] {
    // The slopes by x need two more.
    const MOST: usize = MOMENTS + 2;
    assert!(COUNT <= MOMENTS);
    let bell = (-0.5 * x * x / v).exp();
    let height = bell / (2.0 * PI * v).sqrt();
    let y = (k * v - x) / (2.0 * v).sqrt();
    if y > 0.0 && bell == 0.0 {
        return [Moment::NONE; COUNT];
    }
    let drop = k * v - x;
    let mut t = [0.0; MOST];
    let (by_x, twice): ([f64; COUNT], [f64; COUNT]);
    if y > 1.4 {
        // Upwards the recurrence would cancel. Downwards the ratios T_n / T_(n-1) forget where
        // they began as e^(-2y√(2n)) falls.
        let needed = COUNT + 2;
        let begin = ((needed as f64).sqrt() + 13.0 / y).powi(2).ceil() as usize;
        let mut ratio = 0.0;
        let mut ratios = [0.0; MOST];
        for n in (1..=begin).rev() {
            ratio = n as f64 * v / (drop + ratio);
            if n < needed {
                ratios[n] = ratio;
            }
        }
        t[0] = v * height / (drop + ratio);
        for n in 1..needed {
            t[n] = t[n - 1] * ratios[n];
        }
        let first: [f64; MOST] = std::array::from_fn(|n| match t.get(n + 1) {
            Some(next) if n <= COUNT => (next - x * t[n]) / v,
            _ => 0.0,
        });
        by_x = std::array::from_fn(|n| first[n]);
        twice = std::array::from_fn(|n| (first[n + 1] - t[n] - x * first[n]) / v);
    } else {
        let outside = |y: f64| 0.5 * bell * if bell == 0.0 { 0.0 } else { scaled_erfc(y) };
        t[0] = match y < 0.0 {
            false => outside(y),
            true => (0.5 * k * k * v - k * x).exp() - outside(-y),
        };
        t[1] = v * height - drop * t[0];
        for n in 2..COUNT {
            t[n] = (n - 1) as f64 * v * t[n - 2] - drop * t[n - 1];
        }
        let slopes = |of: &[f64], first: f64| -> [f64; COUNT] {
            std::array::from_fn(|n| match n {
                0 => first - k * of[0],
                _ => n as f64 * of[n - 1] - k * of[n],
            })
        };
        by_x = slopes(&t, height);
        twice = slopes(&by_x, -x / v * height);
    }
    std::array::from_fn(|n| Moment {
        value: t[n],
        by_x: by_x[n],
        // A Gaussian spreads as heat does.
        by_width: [0.5 * twice[n]],
    })
}

/// The width of a pseudo-Voigt.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Width {
    pub fwhm: f64,
    pub eta: f64,
    /// Whether the slope by η is asked for; else it is 0 where η is.
    pub by_eta: bool,
}

/// Under a pseudo-Voigt; the slopes are by its FWHM and by η.
fn moments<const COUNT: usize>(k: f64, x: f64, width: Width) -> [Moment<2>; COUNT] {
    let Width { fwhm, eta, by_eta } = width;
    let v = fwhm * fwhm / (8.0 * LN_2);
    let gauss = gaussian::<COUNT>(k, x, v);
    let by_fwhm = 2.0 * v / fwhm;
    if eta == 0.0 && !by_eta {
        return gauss.map(|g| Moment {
            value: g.value,
            by_x: g.by_x,
            by_width: [g.by_width[0] * by_fwhm, 0.0],
        });
    }
    let lorentz = lorentzian::<COUNT>(k, x, 0.5 * fwhm);
    std::array::from_fn(|n| {
        let (g, l) = (gauss[n], lorentz[n]);
        Moment {
            value: (1.0 - eta) * g.value + eta * l.value,
            by_x: (1.0 - eta) * g.by_x + eta * l.by_x,
            by_width: [
                (1.0 - eta) * g.by_width[0] * by_fwhm + eta * l.by_width[0] * 0.5,
                l.value - g.value,
            ],
        }
    })
}

/// How the moderator lets the neutrons of one wavelength out. All rates are per µs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Pulse {
    /// αβ/(α + β) · (e^(αt) before 0 and e^(-βt) after it): Von Dreele, Jorgensen & Windsor,
    /// J. Appl. Cryst. 15 (1982) 581.
    BackToBack,
    /// (1 - R) S(t) + R β S(t) ⊗ e^(-βt) with S(t) = ½ α³ t² e^(-αt) after 0: Ikeda & Carpenter,
    /// Nucl. Instrum. Methods A239 (1985) 536.
    IkedaCarpenter,
}

/// Slopes by position, FWHM, η, α, β and R.
pub(crate) const SLOPES: usize = 6;

/// S(t) ⊗ β e^(-βt) with its slopes by α and β. `fast` are the moments at α.
fn delayed(
    fast: &[Moment<2>; 4],
    x: f64,
    width: Width,
    [alpha, beta]: [f64; 2],
) -> (Moment<2>, [f64; 2]) {
    let gap = alpha - beta;
    let norm = alpha.powi(3) * beta;
    // α³β/gap³ (e^(-βt) - e^(-αt) (1 + gap t + gap² t²/2)), which is
    // α³β e^(-αt) Σ gap^m t^(m+3) / (m+3)!
    if gap.abs() < 0.05 * alpha {
        let all = moments::<MOMENTS>(alpha, x, width);
        let (mut sum, mut by_gap, mut by_rate) = (Moment::NONE, 0.0, 0.0);
        let (mut factor, mut before) = (1.0 / 6.0, 0.0);
        for m in 0..MOMENTS - 4 {
            sum = sum + all[m + 3] * factor;
            by_gap += m as f64 * before * all[m + 3].value;
            by_rate -= factor * all[m + 4].value;
            before = factor / (m + 4) as f64;
            factor = gap * before;
        }
        let by_alpha = 3.0 / alpha * sum.value + by_gap + by_rate;
        let by_beta = sum.value / beta - by_gap;
        return (sum * norm, [norm * by_alpha, norm * by_beta]);
    }
    let late = moments::<2>(beta, x, width);
    let norm = norm / gap.powi(3);
    let inner = late[0] - fast[0] - fast[1] * gap - fast[2] * (0.5 * gap * gap);
    let by_alpha = (3.0 / alpha - 3.0 / gap) * inner.value + 0.5 * gap * gap * fast[3].value;
    let by_beta = (1.0 / beta + 3.0 / gap) * inner.value - late[1].value
        + fast[1].value
        + gap * fast[2].value;
    (inner * norm, [norm * by_alpha, norm * by_beta])
}

/// [`Pulse`] at `x` from its time 0 under a pseudo-Voigt; its value and slopes.
pub(crate) fn pulse(
    kind: Pulse,
    x: f64,
    width: Width,
    [alpha, beta, share]: [f64; 3],
) -> [f64; 1 + SLOPES] {
    let (total, by) = match kind {
        Pulse::BackToBack => {
            let mut rise = moments::<2>(alpha, -x, width);
            for part in &mut rise {
                part.by_x = -part.by_x;
            }
            let fall = moments::<2>(beta, x, width);
            let sum = alpha + beta;
            let norm = alpha * beta / sum;
            let both = rise[0] + fall[0];
            let by =
                |other: f64, own: Moment<2>| (other / sum).powi(2) * both.value - norm * own.value;
            (both * norm, [by(beta, rise[1]), by(alpha, fall[1]), 0.0])
        }
        Pulse::IkedaCarpenter => {
            let fast = moments::<4>(alpha, x, width);
            let half = 0.5 * alpha.powi(3);
            let prompt = fast[2] * half;
            let prompt_by = 3.0 / alpha * prompt.value - half * fast[3].value;
            let (slow, slow_by) = delayed(&fast, x, width, [alpha, beta]);
            (
                prompt * (1.0 - share) + slow * share,
                [
                    (1.0 - share) * prompt_by + share * slow_by[0],
                    share * slow_by[1],
                    slow.value - prompt.value,
                ],
            )
        }
    };
    let [by_fwhm, by_eta] = total.by_width;
    [
        total.value,
        -total.by_x,
        by_fwhm,
        by_eta,
        by[0],
        by[1],
        by[2],
    ]
}

/// Points of [`Far`] at once.
pub(crate) const BLOCK: usize = 128;
/// Of the Chebyshev series, enough where it begins.
const TERMS: usize = 20;

/// A pulse so far from its peak that the exponentials and the Gaussian have ended. Only the tail of
/// the Lorentzian is left, which times x² is smooth in 1/x: a Chebyshev series through the values
/// of [`pulse`].
pub(crate) struct Far {
    /// Of 1/x where the series is at 0, and per unit of its variable.
    middle: f64,
    half: f64,
    terms: [[f64; TERMS]; 1 + SLOPES],
}

impl Far {
    /// The distance from the time 0 at which the tails begin.
    pub fn begins(kind: Pulse, fwhm: f64, [alpha, beta, _]: [f64; 3]) -> f64 {
        let slowest = alpha.min(beta);
        let last = match kind {
            Pulse::BackToBack => FAR,
            // The moments up to t³ need longer.
            Pulse::IkedaCarpenter => 1.5 * FAR,
        };
        last / slowest + 9.0 * fwhm / (8.0 * LN_2).sqrt()
    }

    /// Whether the series is less work than that many points.
    pub fn pays(points: usize) -> bool {
        points > TERMS
    }

    /// Between two distances on one side.
    pub fn new(kind: Pulse, ends: [f64; 2], width: Width, rates: [f64; 3]) -> Self {
        static COSINES: LazyLock<[[f64; TERMS]; TERMS]> = LazyLock::new(|| {
            let angle = |node: usize| (node as f64 + 0.5) * PI / TERMS as f64;
            std::array::from_fn(|term| {
                std::array::from_fn(|node| (term as f64 * angle(node)).cos())
            })
        });
        let [one, other] = ends.map(f64::recip);
        let (middle, half) = (0.5 * (one + other), 0.5 * (one - other));
        let values: [[f64; 1 + SLOPES]; TERMS] = std::array::from_fn(|node| {
            let x = (middle + half * COSINES[1][node]).recip();
            pulse(kind, x, width, rates).map(|value| value * x * x)
        });
        let terms = std::array::from_fn(|column| {
            std::array::from_fn(|term| {
                let by_node = COSINES[term].iter().zip(&values);
                let sum: f64 = by_node.map(|(cosine, value)| cosine * value[column]).sum();
                sum * if term == 0 { 1.0 } else { 2.0 } / TERMS as f64
            })
        });
        Self {
            middle,
            half,
            terms,
        }
    }

    /// The value and its slopes in columns, at no more than [`BLOCK`] points.
    pub fn at(&self, x: &[f64], wanted: [bool; SLOPES], columns: &mut [[f64; BLOCK]; 1 + SLOPES]) {
        dispatch!(Level::new(), _simd => self.at_with(x, wanted, columns));
    }

    #[inline(always)]
    fn at_with(&self, x: &[f64], wanted: [bool; SLOPES], columns: &mut [[f64; BLOCK]; 1 + SLOPES]) {
        let (mut square, mut twice) = ([0.0; BLOCK], [0.0; BLOCK]);
        for ((square, twice), x) in square.iter_mut().zip(&mut twice).zip(x) {
            let inverse = 1.0 / x;
            *square = inverse * inverse;
            *twice = 2.0 * (inverse - self.middle) / self.half;
        }
        let all = self.terms.iter().zip(columns).enumerate();
        for (_, (terms, column)) in all.filter(|(i, _)| *i == 0 || wanted[i - 1]) {
            // Clenshaw's recurrence.
            let (mut next, mut after) = ([0.0; BLOCK], [0.0; BLOCK]);
            for term in terms[1..].iter().rev() {
                for i in 0..BLOCK {
                    let sum = twice[i] * next[i] - after[i] + term;
                    after[i] = next[i];
                    next[i] = sum;
                }
            }
            for i in 0..BLOCK {
                column[i] = square[i] * (0.5 * twice[i] * next[i] - after[i] + terms[0]);
            }
        }
    }
}

/// Back-to-back exponentials of area 1 under a pseudo-Voigt, at `x` from the time 0 of the pulse;
/// the rates of rise and fall are above zero. The value, and its slopes by position, FWHM, η, rise
/// and fall.
#[must_use]
pub fn back_to_back(x: f64, [fwhm, eta]: [f64; 2], [rise, fall]: [f64; 2]) -> [f64; 6] {
    let width = Width {
        fwhm,
        eta,
        by_eta: true,
    };
    let [value, position, fwhm, eta, rise, fall, _] =
        pulse(Pulse::BackToBack, x, width, [rise, fall, 0.0]);
    [value, position, fwhm, eta, rise, fall]
}

/// A peak of area 1 with this pulse under a pseudo-Voigt, at `x` from the time 0 of the pulse, with
/// the rates of rise and fall, which are above zero, and the slow share. The value, and its slopes
/// by position, FWHM, η, rise, fall and share; the last three are 0 for a pulse without them.
#[must_use]
pub fn pulsed(shape: PulseShape, x: f64, widths: [f64; 2], tails: [f64; 3]) -> [f64; 7] {
    let [fwhm, eta] = widths;
    if let Some(kind) = shape.exponentials() {
        let by_eta = true;
        return pulse(kind, x, Width { fwhm, eta, by_eta }, tails);
    }
    let [value, by_x, by_fwhm, by_eta] = pseudo_voigt(x, fwhm, eta);
    [value, -by_x, by_fwhm, by_eta, 0.0, 0.0, 0.0]
}

#[cfg(test)]
mod tests;
