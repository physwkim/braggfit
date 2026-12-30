//! One law of the peak shapes over times of flight fitted to all peaks of a pattern together, and
//! after it shapes of their own for single peaks: the pulse of the source under the pseudo-Voigt
//! function of Thompson, Cox & Hastings.

use std::f64::consts::{LN_2, PI};
use std::ops::Range;

use crate::index::resolution::voigt;
use crate::index::solve::{invert, times};
pub use crate::index::together::Fitted;
use crate::index::together::{Depth, Shared, Together, fit};
use crate::index::{Data, IndexError, Peak, refuse};

/// What the constants give at a d-spacing: the Gaussian variance (µs²), the Lorentzian FWHM (µs),
/// for the pulse the rates of rise and fall (1/µs) or their times (µs), and κ. 0 beyond those that
/// the pulse has.
pub type Parts = [f64; MOST_PARTS];
pub const MOST_PARTS: usize = 5;
/// The first two, which every pulse has.
pub const WIDTH_PARTS: usize = 2;
const SIGMA: usize = 0;
const GAMMA: usize = 1;
const RISE: usize = 2;
const FALL: usize = 3;
const KAPPA: usize = 4;

/// How the pulse of the source looks at the detector, each with the parameters that a pattern has
/// for it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Exponentials with rates.
    BackToBack,
    /// Ikeda & Carpenter, Nucl. Instrum. Methods A 239 (1985) 536, with times 1/α by the
    /// wavelength and 1/β, and the slow share exp(-81.799/(κ λ²)).
    IkedaCarpenter,
    /// Exponentials with times mixed of those of epithermal and of thermal neutrons.
    Crossover,
    /// The pseudo-Voigt function alone.
    Symmetric,
}

/// A constant of the law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Term {
    pub name: &'static str,
    /// Where it adds to; `None` for the two that say where and how sharply the epithermal neutrons
    /// end.
    pub part: Option<usize>,
    /// Of d, or of the wavelength for the rise of Ikeda and Carpenter.
    power: f64,
    /// Whether a pattern has it among its parameters; the others are laws of other programs, for a
    /// list by d-spacing.
    pub of_pattern: bool,
}

const fn term(name: &'static str, part: usize, power: f64) -> Term {
    Term {
        name,
        part: Some(part),
        power,
        of_pattern: true,
    }
}

const fn alone(name: &'static str, part: usize, power: f64) -> Term {
    Term {
        of_pattern: false,
        ..term(name, part, power)
    }
}

const fn ending(name: &'static str) -> Term {
    Term {
        part: None,
        ..term(name, 0, 0.0)
    }
}

const WIDTHS: [Term; 8] = [
    term("sigma0", SIGMA, 0.0),
    term("sigma1", SIGMA, 2.0),
    term("sigma2", SIGMA, 4.0),
    term("sigma_over_d2", SIGMA, -2.0),
    term("sigma_times_d", SIGMA, 1.0),
    term("gamma0", GAMMA, 0.0),
    term("gamma1", GAMMA, 1.0),
    term("gamma2", GAMMA, 2.0),
];

const fn with<const N: usize>(pulse: &[Term]) -> [Term; N] {
    let mut all = [WIDTHS[0]; N];
    let mut i = 0;
    while i < N {
        all[i] = match i < WIDTHS.len() {
            true => WIDTHS[i],
            false => pulse[i - WIDTHS.len()],
        };
        i += 1;
    }
    all
}

static BACK_TO_BACK: [Term; 16] = with(&[
    term("alpha0", RISE, 0.0),
    term("alpha1", RISE, -1.0),
    term("alphaQ", RISE, -0.5),
    alone("alpha_over_d2", RISE, -2.0),
    term("beta0", FALL, 0.0),
    term("beta1", FALL, -4.0),
    term("betaQ", FALL, -2.0),
    alone("beta_over_d", FALL, -1.0),
]);
static IKEDA_CARPENTER: [Term; 12] = with(&[
    term("alpha0", RISE, 0.0),
    term("alpha1", RISE, 1.0),
    term("beta0", FALL, 0.0),
    term("kappa", KAPPA, 0.0),
]);
static CROSSOVER: [Term; 18] = with(&[
    term("alpha0_e", RISE, 0.0),
    term("alpha1_e", RISE, 1.0),
    term("alpha0_t", RISE, 0.0),
    term("alpha1_t", RISE, -1.0),
    term("beta0_e", FALL, 0.0),
    term("beta1_e", FALL, 1.0),
    term("beta0_t", FALL, 0.0),
    term("beta1_t", FALL, -1.0),
    ending("crossover"),
    ending("crossover_width"),
]);

impl Kind {
    #[must_use]
    pub fn law(self) -> &'static [Term] {
        match self {
            Self::BackToBack => &BACK_TO_BACK,
            Self::IkedaCarpenter => &IKEDA_CARPENTER,
            Self::Crossover => &CROSSOVER,
            Self::Symmetric => &WIDTHS_ALONE,
        }
    }

    /// Of [`Parts`], as many as it has.
    #[must_use]
    pub fn part_names(self) -> &'static [&'static str] {
        match self {
            Self::BackToBack => &["sigma²", "gamma", "alpha", "beta"],
            Self::IkedaCarpenter => &["sigma²", "gamma", "1/alpha", "1/beta", "kappa"],
            Self::Crossover => &["sigma²", "gamma", "1/alpha", "1/beta"],
            Self::Symmetric => &["sigma²", "gamma"],
        }
    }

    /// Below which a constant cannot be.
    #[must_use]
    pub fn least(self, constant: usize) -> f64 {
        match self.law()[constant] {
            Term {
                part: Some(GAMMA), ..
            }
            | Term {
                name: "crossover_width",
                ..
            } => 0.0,
            Term {
                part: Some(FALL | KAPPA),
                ..
            } if self == Self::IkedaCarpenter => LEAST,
            _ => f64::NEG_INFINITY,
        }
    }
}

static WIDTHS_ALONE: [Term; 8] = WIDTHS;
/// Of beta0 and kappa in the pulse of Ikeda and Carpenter, as in a pattern.
const LEAST: f64 = 1.0e-3;

/// Value and slopes by position, FWHM, η, rise, fall and slow share of a peak of area 1, at a time
/// from that of the pulse, for FWHM and η, and for the rates of rise and fall and the slow share.
pub type Draw = fn(Kind, f64, [f64; 2], [f64; 3]) -> [f64; 7];

#[derive(Clone, Copy, Debug)]
pub struct Pulse {
    pub kind: Kind,
    pub draw: Draw,
    pub erfc: fn(f64) -> f64,
    /// Of a d-spacing of 1 Å.
    pub wavelength: f64,
}

#[derive(Clone, Debug)]
pub struct Start {
    /// By [`Kind::law`]. Where they do not give a shape for every peak, the widths of the peaks give
    /// the start of those that are free.
    pub values: Vec<f64>,
    pub free: Vec<bool>,
    /// The parts of which every peak, or group of peaks that overlap, gets a value of its own
    /// after the fit of the law.
    pub own: [bool; MOST_PARTS],
    /// As of [`crate::index::resolution::Start::place_error`].
    pub place_error: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Shaped {
    pub peak: Fitted,
    pub spacing: f64,
    pub parts: Parts,
    /// Of those that are its own, else 0; infinite where the peak does not determine the value.
    pub esds: Parts,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Found {
    pub values: Vec<f64>,
    /// Infinite where the peaks do not determine the value, 0 for one that was held.
    pub esds: Vec<f64>,
    /// Those that ended at [`Kind::least`].
    pub at_least: Vec<bool>,
    /// As they were given.
    pub peaks: Vec<Shaped>,
    pub rwp: f64,
    /// Reduced.
    pub chi2: f64,
    pub points: usize,
}

impl Pulse {
    /// What a constant of each part is multiplied with there; 0 for the two that belong to none.
    fn factors(&self, values: &[f64], spacing: f64) -> Vec<f64> {
        let law = self.kind.law();
        let epithermal = self.epithermal(values, spacing)[0];
        let factor = |own: &Term| {
            let power = spacing.powf(own.power);
            match (self.kind, own.part, own.name) {
                (_, None, _) => 0.0,
                (Kind::IkedaCarpenter, Some(RISE), _) => self.wavelength.powf(own.power) * power,
                (Kind::Crossover, _, name) if name.ends_with("_e") => epithermal * power,
                (Kind::Crossover, _, "alpha1_t" | "beta1_t") => (epithermal - 1.0) * power,
                (Kind::Crossover, _, "alpha0_t" | "beta0_t") => (1.0 - epithermal) * power,
                _ => power,
            }
        };
        law.iter().map(factor).collect()
    }

    /// Their share, with its slopes by where and how sharply they end.
    fn epithermal(&self, values: &[f64], spacing: f64) -> [f64; 3] {
        let &[.., place, width] = values else {
            return [0.0; 3];
        };
        if self.kind != Kind::Crossover {
            return [0.0; 3];
        }
        let far = place - spacing.recip();
        let slope = -(-(width * far).powi(2)).exp() / PI.sqrt();
        [0.5 * (self.erfc)(width * far), slope * width, slope * far]
    }

    #[must_use]
    pub fn parts(&self, values: &[f64], spacing: f64) -> Parts {
        let mut parts = [0.0; MOST_PARTS];
        let all = self.factors(values, spacing);
        for ((own, value), factor) in self.kind.law().iter().zip(values).zip(all) {
            if let Some(part) = own.part {
                parts[part] += value * factor;
            }
        }
        parts
    }

    /// Of every part by each constant.
    fn slopes(&self, values: &[f64], spacing: f64) -> Vec<Parts> {
        let law = self.kind.law();
        let factors = self.factors(values, spacing);
        let mut all = vec![[0.0; MOST_PARTS]; law.len()];
        for ((own, to), factor) in law.iter().zip(&mut all).zip(factors) {
            if let Some(part) = own.part {
                to[part] = factor;
            }
        }
        if self.kind == Kind::Crossover {
            let [_, by_place, by_width] = self.epithermal(values, spacing);
            let last = law.len() - 2;
            for (part, first) in [(RISE, WIDTHS.len()), (FALL, WIDTHS.len() + 4)] {
                let own = &values[first..first + 4];
                let step = own[0] + own[1] * spacing - own[2] + own[3] / spacing;
                all[last][part] = by_place * step;
                all[last + 1][part] = by_width * step;
            }
        }
        all
    }

    /// The rates of rise and fall and the slow share, each with its slope by its part.
    fn tails(&self, parts: Parts, spacing: f64) -> [[f64; 2]; 3] {
        let inverse = |time: f64| [time.recip(), -time.powi(-2)];
        let [rise, fall] = [parts[RISE], parts[FALL]];
        match self.kind {
            Kind::BackToBack => [[rise, 1.0], [fall, 1.0], [0.0; 2]],
            Kind::Crossover => [inverse(rise), inverse(fall), [0.0; 2]],
            Kind::Symmetric => [[0.0; 2]; 3],
            Kind::IkedaCarpenter => {
                let square = (self.wavelength * spacing).powi(2);
                let exponent = 81.799 / (parts[KAPPA] * square);
                let share = (-exponent).exp();
                let slow = [share, exponent / parts[KAPPA] * share];
                [inverse(rise), inverse(fall), slow]
            }
        }
    }

    /// Whether there is a peak with these parts.
    #[must_use]
    pub fn is_shape(&self, parts: Parts) -> bool {
        let count = self.kind.part_names().len();
        (0..count).all(|i| parts[i] > 0.0 || (i == GAMMA && parts[i] == 0.0))
    }

    /// Where the whole shape of these parts at this spacing is highest, from the time of the pulse,
    /// and its FWHM.
    #[must_use]
    pub fn top_and_fwhm(&self, parts: Parts, spacing: f64) -> [f64; 2] {
        let widths = voigt(parts[SIGMA], parts[GAMMA]);
        let tails = self.tails(parts, spacing).map(|own| own[0]);
        let times: f64 = (tails[..2].iter())
            .filter(|rate| **rate > 0.0)
            .map(|rate| rate.recip())
            .sum();
        // The rise of Ikeda and Carpenter goes with t² exp(-α t), highest at 2/α.
        let reach = widths[0] + 3.0 * times;
        let value = |x: f64| (self.draw)(self.kind, x, widths, tails)[0];
        // The peak has one top, so thirds of the range close in on it.
        let [mut low, mut high] = [-reach, reach];
        for _ in 0..80 {
            let third = (high - low) / 3.0;
            if value(low + third) < value(high - third) {
                low += third;
            } else {
                high -= third;
            }
        }
        let top = 0.5 * (low + high);
        let half = 0.5 * value(top);
        let side = |to: f64| {
            let [mut inside, mut outside] = [top, top + to];
            // The first step is beyond the half height, unless the parts are out of all proportion.
            let mut steps = 0..60;
            while value(outside) > half && steps.next().is_some() {
                outside += to;
            }
            for _ in 0..60 {
                let middle = 0.5 * (inside + outside);
                if value(middle) > half {
                    inside = middle;
                } else {
                    outside = middle;
                }
            }
            inside
        };
        [top, side(reach) - side(-reach)]
    }

    /// The curve of a peak and, by `slopes`, those by the constants from those by the parts.
    fn curve(
        &self,
        parts: Parts,
        [at, spacing]: [f64; 2],
        x: &[f64],
        depth: Depth,
        slopes: impl Fn(Parts, &mut Vec<f64>),
    ) -> Vec<f64> {
        let [variance, lorentz] = [parts[SIGMA], parts[GAMMA]];
        let widths = voigt(variance, lorentz);
        // FWHM and η by the variance and by the Lorentzian width.
        let by = |low: [f64; 2], high: [f64; 2], step: f64| -> [f64; 2] {
            std::array::from_fn(|i| (high[i] - low[i]) / step)
        };
        let step = 1.0e-4 * variance;
        let by_variance = by(
            voigt(variance - step, lorentz),
            voigt(variance + step, lorentz),
            2.0 * step,
        );
        let step = 1.0e-4 * widths[0];
        let low = (lorentz - step).max(0.0);
        let by_lorentz = by(
            voigt(variance, low),
            voigt(variance, lorentz + step),
            lorentz + step - low,
        );
        let tails = self.tails(parts, spacing);
        let rates = tails.map(|own| own[0]);
        let mut drawn = Vec::new();
        for x in x {
            let all = (self.draw)(self.kind, x - at, widths, rates);
            let [value, by_place, by_fwhm, by_eta, by_tails @ ..] = all;
            drawn.push(value);
            if depth != Depth::Value {
                drawn.push(by_place);
            }
            if depth == Depth::All {
                let of = |[fwhm, eta]: [f64; 2]| by_fwhm * fwhm + by_eta * eta;
                let [rise, fall, share] = std::array::from_fn(|i| by_tails[i] * tails[i][1]);
                slopes(
                    [of(by_variance), of(by_lorentz), rise, fall, share],
                    &mut drawn,
                );
            }
        }
        drawn
    }
}

struct Times<'a> {
    pulse: Pulse,
    spacing: &'a dyn Fn(f64) -> f64,
    least: Parts,
}

impl Times<'_> {
    /// Kept where there is a peak.
    fn kept(&self, constants: &[f64], at: f64) -> Parts {
        let parts = self.pulse.parts(constants, (self.spacing)(at));
        std::array::from_fn(|i| parts[i].max(self.least[i]))
    }
}

impl Shared for Times<'_> {
    fn len(&self) -> usize {
        self.pulse.kind.law().len()
    }

    fn bounds(&self, constant: usize) -> [f64; 2] {
        [self.pulse.kind.least(constant), f64::INFINITY]
    }

    fn lines(&self, at: f64) -> Vec<[f64; 3]> {
        vec![[at, 1.0, 1.0]]
    }

    fn draw(&self, constants: &[f64], at: f64, x: &[f64], depth: Depth) -> Vec<f64> {
        let spacing = (self.spacing)(at);
        let by_constant = self.pulse.slopes(constants, spacing);
        let slopes = |by_part: Parts, drawn: &mut Vec<f64>| {
            let of = |own: &Parts| own.iter().zip(by_part).map(|(a, b)| a * b).sum::<f64>();
            drawn.extend(by_constant.iter().map(of));
        };
        let parts = self.kept(constants, at);
        self.pulse.curve(parts, [at, spacing], x, depth, slopes)
    }

    fn fwhm(&self, constants: &[f64], at: f64) -> f64 {
        let parts = self.kept(constants, at);
        self.pulse.top_and_fwhm(parts, (self.spacing)(at))[1]
    }
}

/// Parts that belong to one peak each, or to several that are nearer to each other than their
/// width, beside those of the law. The constants are those parts themselves, peak after peak.
struct Singly<'a> {
    law: &'a Times<'a>,
    constants: &'a [f64],
    own: &'a [usize],
    /// Where the peaks began, with the number of the first peak that shares its values.
    tops: Vec<(f64, usize)>,
}

impl Singly<'_> {
    /// Where the constants of the peak at `at` begin.
    fn first(&self, at: f64) -> usize {
        let after = self.tops.partition_point(|top| top.0 < at);
        let near = [after.saturating_sub(1), after.min(self.tops.len() - 1)];
        let far = |i: usize| (self.tops[i].0 - at).abs();
        let nearest = near[usize::from(far(near[1]) < far(near[0]))];
        self.tops[nearest].1 * self.own.len()
    }

    fn parts(&self, constants: &[f64], at: f64) -> Parts {
        let mut parts = self.law.kept(self.constants, at);
        for (&part, value) in self.own.iter().zip(&constants[self.first(at)..]) {
            parts[part] = *value;
        }
        parts
    }
}

impl Shared for Singly<'_> {
    fn len(&self) -> usize {
        self.own.len() * self.tops.len()
    }

    fn bounds(&self, constant: usize) -> [f64; 2] {
        let part = self.own[constant % self.own.len()];
        [self.law.least[part], f64::INFINITY]
    }

    fn lines(&self, at: f64) -> Vec<[f64; 3]> {
        self.law.lines(at)
    }

    fn draw(&self, constants: &[f64], at: f64, x: &[f64], depth: Depth) -> Vec<f64> {
        let first = self.first(at);
        let slopes = |by_part: Parts, drawn: &mut Vec<f64>| {
            let from = drawn.len();
            drawn.resize(from + self.len(), 0.0);
            for (i, &part) in self.own.iter().enumerate() {
                drawn[from + first + i] = by_part[part];
            }
        };
        let parts = self.parts(constants, at);
        let place = [at, (self.law.spacing)(at)];
        self.law.pulse.curve(parts, place, x, depth, slopes)
    }

    fn fwhm(&self, constants: &[f64], at: f64) -> f64 {
        let parts = self.parts(constants, at);
        self.law.pulse.top_and_fwhm(parts, (self.law.spacing)(at))[1]
    }
}

/// Values that give about the widths of these peaks: spacing and FWHM.
fn from_widths(pulse: &Pulse, peaks: &[[f64; 2]], start: &Start) -> Vec<f64> {
    let law = pulse.kind.law();
    let mut values = start.values.clone();
    let targets = |fwhm: f64| -> Parts {
        let variance = (0.7 * fwhm).powi(2) / (8.0 * LN_2);
        let [rise, fall] = match pulse.kind {
            Kind::BackToBack => [5.0 / fwhm, 2.5 / fwhm],
            _ => [fwhm / 5.0, fwhm / 2.5],
        };
        [variance, 0.15 * fwhm, rise, fall, 50.0]
    };
    let factors: Vec<Vec<f64>> = (peaks.iter())
        .map(|own| pulse.factors(&start.values, own[0]))
        .collect();
    for part in 0..pulse.kind.part_names().len() {
        let of_part = (0..law.len()).filter(|i| law[*i].part == Some(part));
        let (free, held): (Vec<usize>, Vec<usize>) = of_part.partition(|i| start.free[*i]);
        let Some(&first) = free.first() else {
            continue;
        };
        for &i in &free {
            values[i] = 0.0;
        }
        // What is left for the free ones, by what is wanted.
        let left = peaks.iter().zip(&factors).map(|(&[_, fwhm], factors)| {
            let held: f64 = held.iter().map(|&i| values[i] * factors[i]).sum();
            let target = targets(fwhm)[part];
            (factors, target, ((target - held) / target).max(0.1))
        });
        let left: Vec<(&Vec<f64>, f64, f64)> = left.collect();
        let n = free.len();
        let (mut matrix, mut right) = (vec![0.0; n * n], vec![0.0; n]);
        for &(factors, target, share) in &left {
            for a in 0..n {
                let of_a = factors[free[a]] / target;
                right[a] += of_a * share;
                for b in 0..n {
                    matrix[a * n + b] += of_a * factors[free[b]] / target;
                }
            }
        }
        let found = invert(&matrix, n).map(|inverse| times(&inverse, &right));
        let good = found.filter(|found| {
            let bounded = free.iter().zip(found);
            let bounded = { bounded }.all(|(&i, value)| *value >= pulse.kind.least(i));
            bounded
                && left.iter().all(|&(factors, target, share)| {
                    let own = free.iter().zip(found).map(|(&i, value)| value * factors[i]);
                    own.sum::<f64>() > 0.2 * share * target
                })
        });
        if let Some(good) = good {
            for (&i, value) in free.iter().zip(good) {
                values[i] = value;
            }
        } else {
            let mut one: Vec<f64> = (left.iter())
                .map(|&(factors, target, share)| share * target / factors[first])
                .collect();
            one.sort_by(f64::total_cmp);
            values[first] = one[one.len() / 2];
        }
    }
    values
}

/// Fits the constants that are free with the times and areas of these peaks, which are times of
/// flight in µs, by rising time; `spacing` gives the d-spacing (Å) of a time.
pub fn law(
    data: &Data<'_>,
    pulse: Pulse,
    spacing: &dyn Fn(f64) -> f64,
    peaks: &[Peak],
    from: &Start,
) -> Result<Found, IndexError> {
    if !from.free.contains(&true) && !from.own.contains(&true) {
        return refuse("no constant is free");
    }
    let (law, names) = (pulse.kind.law(), pulse.kind.part_names());
    if peaks.is_empty() {
        return refuse("there are no peaks");
    }
    for (part, name) in names.iter().enumerate() {
        let wanted = (0..law.len()).filter(|&i| from.free[i] && law[i].part == Some(part));
        let wanted = wanted.count();
        if wanted > peaks.len() {
            return refuse(format!(
                "{wanted} constants of {name} need as many peaks, and there are {}",
                peaks.len()
            ));
        }
    }
    if !peaks.is_sorted_by(|a, b| a.at < b.at) {
        return refuse("the peaks have to be by rising place, no two at one");
    }
    let of = |peak: &Peak| [spacing(peak.at), peak.fwhm];
    let widths: Vec<[f64; 2]> = peaks.iter().map(of).collect();
    let good = |own: &[f64; 2]| own.iter().all(|value| *value > 0.0 && value.is_finite());
    if !widths.iter().all(good) {
        return refuse("the peaks have to be times with a d-spacing and a width");
    }
    let wide = || widths.iter().map(|own| own[1]);
    let narrowest = wide().fold(f64::INFINITY, f64::min);
    let widest = wide().fold(0.0, f64::max);
    let least_of_tail = match pulse.kind {
        Kind::BackToBack => 0.02 / widest,
        _ => 1.0e-3 * narrowest,
    };
    let shared = Times {
        pulse,
        spacing,
        least: [
            1.0e-4 * narrowest * narrowest / (8.0 * LN_2),
            0.0,
            least_of_tail,
            least_of_tail,
            LEAST,
        ],
    };
    let refuse_below = |values: &[f64], at: f64, least: Parts| {
        let parts = pulse.parts(values, spacing(at));
        let below =
            (0..names.len()).find(|&i| parts[i] < least[i] || (i != GAMMA && parts[i] <= least[i]));
        match below {
            Some(i) => refuse(format!(
                "no {} is left for the peak at {at:.1}: free other constants of it or hold it at a \
                 value",
                names[i]
            )),
            None => Ok(parts),
        }
    };
    let good = |values: &Vec<f64>| {
        let mut all = widths.iter().map(|own| pulse.parts(values, own[0]));
        all.all(|parts| pulse.is_shape(parts))
    };
    let guess = from_widths(&pulse, &widths, from);
    let starts: Vec<Vec<f64>> = [from.values.clone(), guess.clone()]
        .into_iter()
        .filter(good)
        .collect();
    if starts.is_empty() {
        let at = |own: &&Peak| !pulse.is_shape(pulse.parts(&guess, spacing(own.at)));
        let first = peaks.iter().find(at).map_or(0.0, |peak| peak.at);
        refuse_below(&guess, first, [0.0; MOST_PARTS])?;
    }
    let free: Vec<usize> = (0..law.len()).filter(|i| from.free[*i]).collect();
    // The place of a peak is the time of its pulse, which its top follows.
    let begins = |peak: &Peak| {
        let own = starts.last().map(|own| shared.kept(own, peak.at));
        let after = own.map_or(0.0, |own| pulse.top_and_fwhm(own, spacing(peak.at))[0]);
        Peak {
            at: peak.at - after,
            ..peak.clone()
        }
    };
    let peaks: Vec<Peak> = peaks.iter().map(begins).collect();
    if !peaks.is_sorted_by(|a, b| a.at < b.at) {
        return refuse("two of the peaks are too near to each other for their widths");
    }
    let peaks = &peaks[..];
    let all = fit(data, &shared, peaks, &starts, &free, from.place_error)?;
    let mut shapes = Vec::with_capacity(peaks.len());
    for peak in &all.peaks {
        shapes.push(Shaped {
            peak: *peak,
            spacing: spacing(peak.at),
            parts: refuse_below(&all.constants, peak.at, shared.least)?,
            esds: [0.0; MOST_PARTS],
        });
    }
    let own: Vec<usize> = (0..names.len()).filter(|part| from.own[*part]).collect();
    let mut sums = measure(&all);
    if !own.is_empty() {
        sums = [0.0; 4];
        for group in &all.groups {
            let (one, singly) = by_themselves(data, &shared, peaks, &all, group, &own, from)?;
            for (sum, own) in sums.iter_mut().zip(measure(&one)) {
                *sum += own;
            }
            for (i, peak) in group.clone().zip(&one.peaks) {
                let first = singly.first(peak.at);
                let mut parts = refuse_below(&all.constants, peak.at, shared.least)?;
                let kept = singly.parts(&one.constants, peak.at);
                own.iter().for_each(|&part| parts[part] = kept[part]);
                let mut esds = [0.0; MOST_PARTS];
                for (&part, constant) in own.iter().zip(first..) {
                    // At its least value a part says nothing but that it is small.
                    esds[part] = match one.at_bound[constant] {
                        true => f64::INFINITY,
                        false => one.esds[constant],
                    };
                }
                shapes[i] = Shaped {
                    peak: *peak,
                    spacing: spacing(peak.at),
                    parts,
                    esds,
                };
            }
        }
    }
    let [chi2, total, points, parameters] = sums;
    Ok(Found {
        values: all.constants,
        esds: all.esds,
        at_least: all.at_bound,
        peaks: shapes,
        rwp: (chi2 / total).sqrt(),
        chi2: chi2 / (points - parameters),
        points: points as usize,
    })
}

/// Fits the peaks of a group with values of `own` for each, from those of the law.
fn by_themselves<'a>(
    data: &Data<'_>,
    law: &'a Times<'a>,
    peaks: &[Peak],
    all: &'a Together,
    group: &Range<usize>,
    own: &'a [usize],
    from: &Start,
) -> Result<(Together, Singly<'a>), IndexError> {
    let fitted = &all.peaks[group.clone()];
    let near = fitted
        .iter()
        .zip(&peaks[group.clone()])
        .map(|(own, peak)| Peak {
            at: own.at,
            area: own.area,
            ..peak.clone()
        });
    let near: Vec<Peak> = near.collect();
    let mut tops: Vec<(f64, usize)> = Vec::with_capacity(near.len());
    let mut start = Vec::with_capacity(near.len() * own.len());
    for (i, peak) in fitted.iter().enumerate() {
        let shares = tops
            .last()
            .filter(|_| peak.at - fitted[i - 1].at < peak.fwhm);
        tops.push((peak.at, shares.map_or(i, |before| before.1)));
        let parts = law.kept(&all.constants, peak.at);
        start.extend(own.iter().map(|part| parts[*part]));
    }
    let free = tops.iter().enumerate().filter(|(i, top)| *i == top.1);
    let free = free.flat_map(|(i, _)| i * own.len()..(i + 1) * own.len());
    let free: Vec<usize> = free.collect();
    let singly = Singly {
        law,
        constants: &all.constants,
        own,
        tops,
    };
    let one = fit(data, &singly, &near, &[start], &free, from.place_error)?;
    Ok((one, singly))
}

fn measure(of: &Together) -> [f64; 4] {
    [of.chi2, of.total, of.points as f64, of.parameters as f64]
}
