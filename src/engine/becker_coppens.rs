//! Extinction in a mosaic crystal of spherical shape after Becker and Coppens.

use serde::{Deserialize, Serialize};

use crate::engine::EngineError;
use crate::engine::extinction::{Beam, Extinguished, MICROMETRE, volume};
use crate::engine::model::Phase;
use crate::engine::terms::{Effect, Parameter, Ray, Term, TermSpec};

const MILLIMETRE: f64 = 1.0e7;

/// Which fit to the integrated transfer equations gives the factor for x and θ.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum BeckerCoppensForm {
    /// Becker & Coppens, Acta Cryst. A30 (1974) 129, equations (37), (38), (43) and (44): fitted for
    /// x < 30, to about 0.03. Where it stops falling or nears its pole it is held here.
    #[serde(rename = "1974")]
    Published,
    /// Kittelmann, DiJulio, Xu & Márquez Damián, Acta Cryst. A82 (2026) 163, algorithms 5 to 8: the
    /// same equations, within 10⁻⁶ of the smaller of y and 1 - y for x < 1000.
    #[default]
    #[serde(rename = "2026")]
    Revised,
}

/// Of the directions of the crystallites.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MosaicSpread {
    Gaussian,
    #[default]
    Lorentzian,
    Fresnel,
}

/// Which extinction there is.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExtinctionPart {
    /// Within crystallites of this radius.
    Primary,
    /// Secondary, with a mosaic spread much wider than what the size of the crystallites gives.
    #[default]
    #[serde(rename = "type_1")]
    TypeOne,
    /// Secondary, with crystallites so small that the mosaic spread does not matter.
    #[serde(rename = "type_2")]
    TypeTwo,
    /// Primary, and secondary of both causes.
    Both,
}

impl ExtinctionPart {
    #[must_use]
    pub fn has_radius(self) -> bool {
        self != Self::TypeOne
    }

    #[must_use]
    pub fn has_mosaic(self) -> bool {
        matches!(self, Self::TypeOne | Self::Both)
    }

    /// Whether the way through the crystal matters.
    #[must_use]
    pub fn has_path(self) -> bool {
        self != Self::Primary
    }
}

/// y = y_p(x_p) y_s(x_s) with x_p = 3/2 (λ r F / V)² and x_s = λ³ F² T ψ / V²: part II of the paper of
/// 1974, Acta Cryst. A30, 148, equations (A2) to (A10). `<phase>/extinction_radius` is r in µm and
/// `<phase>/extinction_mosaic` is g per radian.
#[derive(Clone, Debug, PartialEq)]
pub struct BeckerCoppens {
    phase: usize,
    name: String,
    form: BeckerCoppensForm,
    distribution: MosaicSpread,
    part: ExtinctionPart,
    /// Of r and g.
    start: [f64; 2],
    /// Mean way of a ray through the crystal, mm.
    path: f64,
}

/// A factor and its derivatives by x and sin θ.
#[derive(Clone, Copy, Debug)]
struct Curve {
    y: f64,
    by_x: f64,
    by_sine: f64,
}

#[derive(Clone, Copy, Debug)]
enum Law {
    Primary,
    Secondary(MosaicSpread),
}

/// Polynomials, lowest power first: up to `WEAK` in x, above it in (√x - 1) / (√x + 1).
struct Recipe {
    weak: &'static [f64],
    strong: &'static [f64],
    back_weak: &'static [f64],
    back_strong: &'static [f64],
    /// Of x beyond `REACH`.
    power: f64,
}

const WEAK: f64 = 0.02;
const REACH: f64 = 1.0e3;

const PRIMARY: Recipe = Recipe {
    weak: &[
        1.00000000000000,
        -0.94285714285714,
        0.82043290043290,
        -0.59332136724729,
        0.36445371604802,
        -0.19428532960037,
    ],
    strong: &[
        0.5181739142759,
        -0.9312354258708,
        0.1838441456426,
        1.1362742358000,
        -0.6439499617823,
        -2.206331176315,
        1.140630599466,
        5.318659095481,
        -1.818212320215,
        -14.55391219715,
        10.87410353778,
        45.03938805729,
        -110.6857924368,
        -174.6473769273,
        720.5710673832,
        736.1717109119,
        -3106.3643946590,
        -2617.9118876400,
        9418.7869744170,
        6988.5575901010,
        -20670.3508395600,
        -13504.2139290700,
        33107.1374313600,
        18520.0726479800,
        -38415.1544083100,
        -17532.5152780200,
        31492.9687049400,
        10877.4593405300,
        -17311.1506419100,
        -3975.1706843250,
        5724.9618923450,
        647.8950238727,
        -860.4745834869,
    ],
    back_weak: &[
        0.00000000000000,
        0.00000000000000,
        0.41021645021645,
        -1.1866427344946,
        2.3689491543122,
        -4.1771345864079,
    ],
    back_strong: &[
        0.05508580666571,
        0.1171543796275,
        -0.2094959893224,
        -0.5753610003144,
        0.5029926535087,
        1.8275285919950,
        -0.9343233427577,
        -5.560154682465,
        1.67846357379,
        21.02643609634,
        -13.57802643233,
        -107.3363063748,
        151.8892352219,
        576.5632688968,
        -1071.234226007,
        -2533.754063934,
        5066.801335663,
        8223.815227808,
        -16955.150783600,
        -18939.970897270,
        40926.644925680,
        29716.049010010,
        -71039.438142050,
        -29047.979106480,
        86612.379154780,
        12774.943627950,
        -70438.231896880,
        4826.668786858,
        34308.559213830,
        -8466.342245127,
        -7568.031380324,
        2978.804894556,
    ],
    power: -0.5,
};

const GAUSSIAN: Recipe = Recipe {
    weak: &[
        1.00000000000000,
        -1.06066017177980,
        0.92376043070340,
        -0.66666666666667,
        0.40888100159996,
        -0.21773242158073,
    ],
    strong: &[
        0.45898433395,
        -1.03988856720,
        0.23347432787,
        1.33205649360,
        -0.65964335645,
        -2.45735543470,
        1.18584524520,
        6.01010204140,
        -0.42409952962,
        -16.1099539240,
        -7.6979330841,
        40.8448964120,
        38.2821419990,
        -90.5295047170,
        -109.9305303400,
        168.2906881600,
        216.7454266200,
        -254.0440716600,
        -301.2337625500,
        299.8369230400,
        290.3548101600,
        -262.9383083000,
        -184.6196860400,
        159.1462741600,
        69.5206255500,
        -58.6982942020,
        -11.7156533340,
        9.8564365005,
    ],
    back_weak: &[
        0.0000000000000,
        0.0000000000000,
        0.4618802153517,
        -1.3333333333333,
        2.6577265103997,
        -4.6812470639856,
    ],
    back_strong: &[
        0.06224953019339,
        0.1328158690775,
        -0.2367417222630,
        -0.6589627718965,
        0.5420212226156,
        2.0364632565520,
        -0.9728847856700,
        -5.8461710667040,
        0.4786858467243,
        16.524678957710,
        5.177873225504,
        -43.26855122074,
        -23.12266235959,
        97.49162419575,
        52.38175330609,
        -176.31369678400,
        -68.31348886279,
        238.61002614690,
        41.13149813131,
        -222.44110698820,
        10.56142327328,
        125.80547281660,
        -30.66189892098,
        -32.28090591464,
        13.18049019718,
    ],
    power: -0.933,
};

const LORENTZIAN: Recipe = Recipe {
    weak: &[
        1.00000000000000,
        -1.00000000000000,
        1.06666666666670,
        -0.98765432098765,
        0.79012345679012,
        -0.55308641975309,
    ],
    strong: &[
        0.5336441259,
        -0.8429114501,
        0.1770013802,
        0.6797417272,
        -0.8189326070,
        -0.7066833263,
        2.153895064,
        0.942873933,
        -5.438402926,
        -2.034470992,
        12.911491870,
        5.399270166,
        -26.433495430,
        -11.997102740,
        43.386202650,
        19.315046540,
        -54.092916520,
        -21.303615450,
        48.715587910,
        15.198148410,
        -29.658152010,
        -6.299367184,
        10.864784520,
        1.149070359,
        -1.800708025,
    ],
    back_weak: &[
        0.00000000000000,
        0.00000000000000,
        0.53333333333333,
        -1.9753086419753,
        5.1358024691358,
        -11.891358024691,
    ],
    back_strong: &[
        0.05157982383,
        0.08702046572,
        -0.1993537680,
        -0.2899285322,
        0.6378148804,
        0.5502529572,
        -1.9569811190,
        -0.9631382051,
        5.546084990,
        2.048515280,
        -14.455281590,
        -4.719780698,
        32.739161170,
        8.241956395,
        -59.639898210,
        -7.439708561,
        81.011824300,
        -2.531706779,
        -75.528068930,
        14.430928200,
        42.644626690,
        -14.480780740,
        -10.922807770,
        5.137685796,
    ],
    power: -0.5,
};

const FRESNEL: Recipe = Recipe {
    weak: &[
        1.00000000000000,
        -1.00000000000000,
        0.88000000000000,
        -0.63915343915344,
        0.39352481733434,
        -0.2100936347603,
    ],
    strong: &[
        0.4932694837076,
        -0.9650580607045,
        0.2391707300191,
        1.2317755015110,
        -0.7162749186493,
        -2.397392257122,
        1.286159487187,
        6.190338565047,
        -2.15799495722,
        -21.93947896347,
        11.66646771202,
        103.9329908487,
        -110.3774765187,
        -526.4911824684,
        699.0096620504,
        2257.913301253,
        -2982.947865414,
        -7410.986462373,
        9068.355396232,
        18053.438673940,
        -20188.121928040,
        -32202.670988070,
        33154.229800870,
        41377.097675800,
        -39805.342874390,
        -37198.467553650,
        33994.957284690,
        22166.485072680,
        -19545.170217510,
        -7852.794063735,
        6769.652644110,
        1249.922350984,
        -1064.555223624,
    ],
    back_weak: &[
        0.0000000000000,
        0.0000000000000,
        0.4400000000000,
        -1.2783068783069,
        2.5579113126732,
        -4.5170131473465,
    ],
    back_strong: &[
        0.05839675969497,
        0.1215403942474,
        -0.2327031821943,
        -0.6169197748584,
        0.5576924427279,
        1.9664717236130,
        -0.9739495091226,
        -5.8565717879220,
        0.3468732618105,
        19.938249996390,
        5.120295352620,
        -85.660776506430,
        -6.233382554383,
        410.7966508641,
        -135.2115982125,
        -1733.3584924230,
        1061.0001154690,
        5627.1011896810,
        -4404.5941427410,
        -13334.6703181300,
        12107.0045564300,
        22313.1140298000,
        -23062.6919126700,
        -25123.7363119600,
        30242.4973634900,
        17135.3481235800,
        -26106.2429547100,
        -4932.4365117150,
        13365.1295697400,
        -1204.6653860400,
        -3074.5208215060,
        921.6011306758,
    ],
    power: -0.5,
};

/// The value at `x` and its derivative.
fn polynomial(coefficients: &[f64], x: f64) -> (f64, f64) {
    (coefficients.iter().rev()).fold((0.0, 0.0), |(value, slope), c| {
        (value * x + c, slope * x + value)
    })
}

/// Of the two polynomials of a curve, by x.
fn joined(weak: &[f64], strong: &[f64], x: f64) -> (f64, f64) {
    if x < WEAK {
        return polynomial(weak, x);
    }
    let root = x.sqrt();
    let (value, slope) = polynomial(strong, (root - 1.0) / (root + 1.0));
    (value, slope / (root * (root + 1.0).powi(2)))
}

impl Recipe {
    fn at(&self, x: f64, sine: f64) -> Curve {
        if x > REACH {
            let last = self.at(REACH, sine);
            let fall = (x / REACH).powf(self.power);
            return Curve {
                y: last.y * fall,
                by_x: self.power * last.y * fall / x,
                by_sine: last.by_sine * fall,
            };
        }
        let root = sine.sqrt();
        let (forward, forward_by_x) = joined(self.weak, self.strong, x);
        let (back, back_by_u) = joined(self.back_weak, self.back_strong, x * root);
        Curve {
            y: forward + sine * root * back,
            by_x: forward_by_x + sine * sine * back_by_u,
            by_sine: 1.5 * root * back + 0.5 * sine * x * back_by_u,
        }
    }
}

/// c, then A and B with their derivatives by cos 2θ, of (1 + c x + A x² / (1 + B x))^-½.
fn published(law: Law, cos: f64) -> (f64, [f64; 2], [f64; 2]) {
    let squared = |top: f64, factor: f64, middle: f64| {
        let off = middle - cos;
        [top - factor * off * off, 2.0 * factor * off]
    };
    match law {
        Law::Primary => (2.0, [0.20 + 0.45 * cos, 0.45], squared(0.22, 0.12, 0.5)),
        Law::Secondary(MosaicSpread::Gaussian) => (
            2.12,
            [0.58 + (0.48 + 0.24 * cos) * cos, 0.48 + 0.48 * cos],
            [0.02 - 0.025 * cos, -0.025],
        ),
        Law::Secondary(MosaicSpread::Lorentzian) => {
            let b = match cos > 0.0 {
                true => squared(0.15, 0.2, 0.75),
                false => [-0.45 * cos, -0.45],
            };
            (2.0, [0.025 + 0.285 * cos, 0.285], b)
        }
        Law::Secondary(MosaicSpread::Fresnel) => {
            (2.0, [0.48 + 0.6 * cos, 0.6], squared(0.20, 0.06, 0.2))
        }
    }
}

/// Where the curve of 1974 is held from on, and how that moves with cos 2θ if the curve still falls
/// there.
fn end_of_published(c: f64, [a, _]: [f64; 2], [b, b_by_cos]: [f64; 2]) -> Option<(f64, f64)> {
    if a < 0.0 {
        // The first place without a slope: (cB² + AB) x² + 2 (cB + A) x + c = 0.
        let (square, half) = (b * (c * b + a), c * b + a);
        let under = half * half - square * c;
        let turn = c / (under.max(0.0).sqrt() - half);
        return (under >= 0.0 && turn > 0.0).then_some((turn, 0.0));
    }
    // Half way to the pole.
    (b < 0.0).then_some((-0.5 / b, 0.5 * b_by_cos / (b * b)))
}

fn curve(form: BeckerCoppensForm, law: Law, x: f64, sine: f64) -> Curve {
    if form == BeckerCoppensForm::Revised {
        let recipe = match law {
            Law::Primary => &PRIMARY,
            Law::Secondary(MosaicSpread::Gaussian) => &GAUSSIAN,
            Law::Secondary(MosaicSpread::Lorentzian) => &LORENTZIAN,
            Law::Secondary(MosaicSpread::Fresnel) => &FRESNEL,
        };
        return recipe.at(x, sine);
    }
    let (c, a, b) = published(law, 1.0 - 2.0 * sine * sine);
    let held = end_of_published(c, a, b).filter(|(end, _)| x > *end);
    let own = held.map_or(x, |(end, _)| end);
    let base = 1.0 + b[0] * own;
    let square = own * own / base;
    let y = (1.0 + c * own + a[0] * square).sqrt().recip();
    let by_sum = -0.5 * y.powi(3);
    let by_x = by_sum * (c + a[0] * own * (1.0 + base) / (base * base));
    let by_cos = by_sum * (a[1] * square - a[0] * square * own / base * b[1]);
    let moves = held.map_or(0.0, |(_, by_cos)| by_x * by_cos);
    Curve {
        y,
        by_x: if held.is_some() { 0.0 } else { by_x },
        by_sine: -4.0 * sine * (by_cos + moves),
    }
}

/// ψ and its derivatives by ρ = r/λ, g and sin 2θ.
fn width(
    part: ExtinctionPart,
    distribution: MosaicSpread,
    [rho, g]: [f64; 2],
    sin: f64,
) -> [f64; 4] {
    match part {
        ExtinctionPart::Primary => [0.0; 4],
        ExtinctionPart::TypeOne => [g / sin, 0.0, 1.0 / sin, -g / (sin * sin)],
        ExtinctionPart::TypeTwo => [rho, 1.0, 0.0, 0.0],
        ExtinctionPart::Both => {
            let along = rho * sin;
            if along == 0.0 && g == 0.0 {
                return [0.0, 1.0, 0.0, 0.0];
            }
            let (of_g, of_rho, slope) = match distribution {
                MosaicSpread::Lorentzian => {
                    let sum = g + along;
                    let (g, along) = (g / sum, along / sum);
                    (g, along, [g * g, along * along])
                }
                MosaicSpread::Gaussian | MosaicSpread::Fresnel => {
                    let sum = g.hypot(along);
                    let (g, along) = (g / sum, along / sum);
                    (g, along, [g.powi(3), along.powi(3)])
                }
            };
            let by_sin = match distribution {
                MosaicSpread::Lorentzian => -rho * of_g * of_rho,
                MosaicSpread::Gaussian | MosaicSpread::Fresnel => -rho * of_g * of_rho * of_rho,
            };
            [rho * of_g, slope[0], slope[1] / sin, by_sin / sin]
        }
    }
}

impl BeckerCoppens {
    /// `index` is the position of `phase` in [`crate::engine::Setup::phases`]; `start` has the radius (µm)
    /// and g, of which the one `part` does not have is not read, as is `path` (mm) of the primary.
    pub fn new(
        index: usize,
        phase: &Phase,
        (form, distribution, part): (BeckerCoppensForm, MosaicSpread, ExtinctionPart),
        start: [f64; 2],
        path: f64,
    ) -> Result<Self, EngineError> {
        let refused = |reason: &str| {
            Err(EngineError::Unsupported(format!(
                "{}: the extinction of Becker and Coppens needs {reason}",
                phase.name
            )))
        };
        let positive = |value: f64| value.is_finite() && value > 0.0;
        if part.has_radius() && !positive(start[0]) {
            return refused("a radius of the crystallites above 0 µm to start from");
        }
        if part.has_mosaic() && !positive(start[1]) {
            return refused("a g of the mosaic spread above 0 to start from");
        }
        if part.has_path() && !positive(path) {
            return refused("the mean way through the crystal, above 0 mm");
        }
        Ok(Self {
            phase: index,
            name: format!("{}/extinction", phase.name),
            form,
            distribution,
            part,
            start,
            path,
        })
    }

    /// What the reflection keeps in this form.
    fn of_form(
        &self,
        form: BeckerCoppensForm,
        (ray, square, beam): (&Ray, f64, Beam),
        values: &[f64],
    ) -> Extinguished {
        let wavelength = ray.line.wavelength;
        let (sin, cos) = ray.two_theta.to_radians().sin_cos();
        let (sine, cosine) = (0.5 * ray.two_theta).to_radians().sin_cos();
        let mut own = values.iter().copied();
        let radius = if self.part.has_radius() {
            own.next()
        } else {
            None
        };
        let g = own.next().unwrap_or(0.0);
        let (volume, volume_by_cell) = volume(ray.cell);
        let radius = radius.unwrap_or(0.0) * MICROMETRE;
        let rate = (beam.unit / volume).powi(2);
        // x_p and x_s of |F|² = 1.
        let primary = match self.part {
            ExtinctionPart::Primary | ExtinctionPart::Both => 1.5 * rate * wavelength.powi(2),
            ExtinctionPart::TypeOne | ExtinctionPart::TypeTwo => 0.0,
        };
        let secondary = match self.part.has_path() {
            true => rate * wavelength.powi(3) * self.path * MILLIMETRE,
            false => 0.0,
        };
        let rho = radius / wavelength;
        let [psi, by_rho, by_g, by_sin] = width(self.part, self.distribution, [rho, g], sin);
        let (x_p, x_s) = (primary * radius * radius, secondary * psi);
        // For the component of the field that sees this much of |F|²: y with its derivatives by x_p
        // and x_s of the whole, by sin θ and by that share.
        let component = |share: f64| {
            let of = |law, x: f64| curve(form, law, x * square * share, sine);
            let first = of(Law::Primary, x_p);
            let second = of(Law::Secondary(self.distribution), x_s);
            let by_p = first.by_x * second.y;
            let by_s = first.y * second.by_x;
            [
                first.y * second.y,
                by_p * share,
                by_s * share,
                first.by_sine * second.y + first.y * second.by_sine,
                (by_p * x_p + by_s * x_s) * square,
            ]
        };
        let [value, by_p, by_s, by_sine, by_cos] = match beam.polarization {
            None => {
                let [value, by_p, by_s, by_sine, _] = component(1.0);
                [value, by_p, by_s, by_sine, 0.0]
            }
            Some(polarization) => {
                let share = cos * cos;
                let across = component(1.0);
                let within = component(share);
                let weight = (1.0 - polarization) * share;
                let whole = polarization + weight;
                if whole == 0.0 {
                    [1.0, 0.0, 0.0, 0.0, 0.0]
                } else {
                    let mut mean: [f64; 5] = std::array::from_fn(|i| {
                        (polarization * across[i] + weight * within[i]) / whole
                    });
                    let by_share =
                        ((1.0 - polarization) * (within[0] - mean[0]) + weight * within[4]) / whole;
                    mean[4] = 2.0 * cos * by_share;
                    mean
                }
            }
        };
        let degree = 1f64.to_radians();
        let by_square = by_p * x_p + by_s * x_s;
        let (by_p, by_s) = (by_p * square, by_s * square);
        let (along_p, along_s) = (by_p * x_p, by_s * x_s);
        let mut by_parameters = Vec::new();
        if self.part.has_radius() {
            let of_primary = by_p * 2.0 * primary * radius;
            let of_secondary = by_s * secondary * by_rho / wavelength;
            by_parameters.push((of_primary + of_secondary) * MICROMETRE);
        }
        if self.part.has_mosaic() {
            by_parameters.push(by_s * secondary * by_g);
        }
        Extinguished {
            factor: Effect {
                value,
                by_two_theta: degree
                    * (0.5 * cosine * by_sine - sin * by_cos + by_s * secondary * by_sin * cos),
                by_wavelength: 2.0 * along_p + 3.0 * along_s - by_s * secondary * by_rho * rho,
                by_cell: volume_by_cell.map(|by| -2.0 * (along_p + along_s) * by / volume),
                by_parameters,
            },
            by_square,
        }
    }
}

impl Term for BeckerCoppens {
    fn parameters(&self) -> Vec<Parameter> {
        let own = |label: &str, start| Parameter {
            limits: [0.0, f64::INFINITY],
            intensity_only: true,
            ..Parameter::new(&format!("{}_{label}", self.name), start)
        };
        let mut all = Vec::new();
        if self.part.has_radius() {
            all.push(own("radius", self.start[0]));
        }
        if self.part.has_mosaic() {
            all.push(own("mosaic", self.start[1]));
        }
        all
    }

    fn spec(&self) -> Option<TermSpec> {
        Some(TermSpec::BeckerCoppens {
            phase: self.phase,
            solution: self.form,
            distribution: self.distribution,
            part: self.part,
            radius: self.start[0],
            mosaic: self.start[1],
            path: self.path,
        })
    }

    fn extinction(
        &self,
        ray: &Ray,
        square: f64,
        beam: Beam,
        values: &[f64],
    ) -> Option<Extinguished> {
        (ray.phase == self.phase).then(|| self.of_form(self.form, (ray, square, beam), values))
    }

    fn extinction_error(&self, ray: &Ray, square: f64, beam: Beam, values: &[f64]) -> Option<f64> {
        if ray.phase != self.phase || self.form == BeckerCoppensForm::Revised {
            return None;
        }
        let of = |form| self.of_form(form, (ray, square, beam), values).factor.value;
        Some(of(self.form) / of(BeckerCoppensForm::Revised) - 1.0)
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;
    use crate::engine::extinction::{ELECTRON, FEMTOMETRE};
    use crate::engine::model::Line;

    const LAWS: [Law; 4] = [
        Law::Primary,
        Law::Secondary(MosaicSpread::Gaussian),
        Law::Secondary(MosaicSpread::Lorentzian),
        Law::Secondary(MosaicSpread::Fresnel),
    ];
    const FORMS: [BeckerCoppensForm; 2] =
        [BeckerCoppensForm::Published, BeckerCoppensForm::Revised];

    /// What a spherical crystallite keeps at a cross-section s, at θ = 0 and at 90°: equations (31)
    /// and (32) of the paper of 1974.
    fn forward(s: f64) -> f64 {
        if s < 0.05 {
            let terms = [
                1.0,
                -3.0 / 2.0,
                8.0 / 5.0,
                -4.0 / 3.0,
                32.0 / 35.0,
                -8.0 / 15.0,
                256.0 / 945.0,
                -64.0 / 525.0,
            ];
            return polynomial(&terms, s).0;
        }
        let fall = (-4.0 * s).exp();
        3.0 / (64.0 * s.powi(3)) * (8.0 * s * s + 4.0 * s * fall - (1.0 - fall))
    }

    fn back(s: f64) -> f64 {
        if s < 0.02 {
            let term = |n: i32| 3.0 * (-2.0 * s).powi(n) / f64::from(n + 3);
            return (0..12).map(term).sum();
        }
        0.75 / s.powi(3) * (s * s - s + 0.5 * (2.0 * s).ln_1p())
    }

    /// Its cross-section off the Bragg angle for x = 1.
    fn profile(law: Law, t: f64) -> f64 {
        match law {
            Law::Primary if t < 1.0e-2 => 1.0 - 2.0 / 9.0 * t * t,
            Law::Primary => (t * t - t * (2.0 * t).sin() + t.sin().powi(2)) / t.powi(4),
            Law::Secondary(MosaicSpread::Gaussian) => (-9.0 * t * t / (16.0 * PI)).exp(),
            Law::Secondary(MosaicSpread::Lorentzian) => 4.0 / 3.0 / (1.0 + t * t),
            Law::Secondary(MosaicSpread::Fresnel) if t == 0.0 => 1.0,
            Law::Secondary(MosaicSpread::Fresnel) => ((0.75 * t).sin() / (0.75 * t)).powi(2),
        }
    }

    /// Equations (34) and (36), over the angles off the Bragg angle.
    fn integral(law: Law, x: f64, sine: f64) -> f64 {
        const STEPS: i32 = 60_000;
        const LAST: f64 = 7.5;
        let root = sine.sqrt();
        let kept = |s: f64| forward(s) + sine * root * (back(s * root) - forward(s * root));
        // Beyond the last angle, where nothing is lost.
        let rest = match law {
            Law::Primary => 1.0,
            Law::Secondary(MosaicSpread::Gaussian) => 0.0,
            Law::Secondary(MosaicSpread::Lorentzian) => 4.0 / 3.0,
            Law::Secondary(MosaicSpread::Fresnel) => 8.0 / 9.0,
        } / LAST.sinh();
        let (mut top, mut whole) = (rest, rest);
        for i in 0..STEPS {
            let u = LAST * (f64::from(i) + 0.5) / f64::from(STEPS);
            let height = profile(law, u.sinh());
            let weight = height * u.cosh() * LAST / f64::from(STEPS);
            top += weight * kept(x * height);
            whole += weight;
        }
        top / whole
    }

    /// Values of data/bcdata_*table1pts.json of the repository of the paper of 2026, whose stated
    /// precision is better than all digits here, at θ = 0, 30 and 90° (THIRD-PARTY-NOTICES.md).
    #[test]
    fn the_form_of_2026_and_the_integral_have_the_published_values() {
        let expected: [[[f64; 3]; 3]; 4] = [
            [
                [0.913_359_883_6, 0.518_173_974_9, 0.160_692_615_7],
                [0.913_955_328_9, 0.533_654_723_0, 0.177_819_023_5],
                [0.916_476_606_0, 0.573_259_725_0, 0.201_806_603_5],
            ],
            [
                [0.902_543_729_5, 0.458_984_396_4, 0.080_718_026_8],
                [0.903_214_438_9, 0.476_466_897_2, 0.099_462_549_4],
                [0.906_054_964_1, 0.521_233_816_2, 0.124_386_304_4],
            ],
            [
                [0.909_752_819_0, 0.533_643_992_3, 0.183_933_260_1],
                [0.910_487_695_0, 0.548_772_214_3, 0.200_617_729_1],
                [0.913_527_312_1, 0.585_223_847_4, 0.225_580_067_2],
            ],
            [
                [0.908_198_193_1, 0.493_269_588_2, 0.138_895_150_9],
                [0.908_836_311_6, 0.509_735_940_3, 0.156_027_042_0],
                [0.911_537_084_7, 0.551_666_325_3, 0.179_149_979_7],
            ],
        ];
        for (law, expected) in LAWS.into_iter().zip(expected) {
            for (sine, expected) in [0.0, 0.5, 1.0].into_iter().zip(expected) {
                for (x, expected) in [0.1, 1.0, 10.0].into_iter().zip(expected) {
                    let own = curve(BeckerCoppensForm::Revised, law, x, sine).y;
                    let margin = 1.0e-6 * expected.min(1.0 - expected);
                    assert!((own - expected).abs() < margin, "{law:?} {x} {sine}: {own}");
                    let own = integral(law, x, sine);
                    assert!((own - expected).abs() < 3.0e-6, "{law:?} {x} {sine}: {own}");
                }
            }
        }
    }

    #[test]
    fn the_form_of_1974_is_near_the_integral_where_it_was_fitted() {
        for law in LAWS {
            for sine in [0.05, 0.3, 0.6] {
                for x in [0.0, 0.05, 0.4, 2.0, 9.0] {
                    let [old, new] = FORMS.map(|form| curve(form, law, x, sine).y);
                    assert!((old - new).abs() < 0.03, "{law:?} {x} {sine}: {old} {new}");
                }
            }
        }
    }

    #[test]
    fn both_forms_fall_from_one_and_stay_above_zero() {
        for form in FORMS {
            for law in LAWS {
                for sine in [0.0, 0.2, 0.7, 0.95, 1.0] {
                    let slope = curve(form, law, 0.0, sine).by_x;
                    assert!((-1.07..-0.94).contains(&slope), "{form:?} {law:?} {slope}");
                    let mut last = 1.0;
                    for i in -40..=60 {
                        let x = 10f64.powf(0.1 * f64::from(i));
                        let y = curve(form, law, x, sine).y;
                        assert!(y > 0.0 && y <= last, "{form:?} {law:?} {x} {sine}: {y}");
                        last = y;
                    }
                }
            }
        }
    }

    #[test]
    fn slopes_of_the_curves_are_those_of_differences() {
        for form in FORMS {
            for law in LAWS {
                for sine in [0.01, 0.2, 0.6, 0.8, 0.97] {
                    for x in [0.004, 0.3, 4.0, 60.0, 400.0, 2.0e3] {
                        let own = curve(form, law, x, sine);
                        let difference = |h: f64, at: &dyn Fn(f64) -> f64| {
                            (at(-2.0 * h) - 8.0 * at(-h) + 8.0 * at(h) - at(2.0 * h)) / (12.0 * h)
                        };
                        let h = 1.0e-4 * x;
                        let by_x = difference(h, &|h| curve(form, law, x + h, sine).y);
                        let label = format!("{form:?} {law:?} {x} {sine}");
                        assert!((own.by_x - by_x).abs() < 1.0e-6 * own.y / x, "{label} x");
                        let by_sine =
                            difference(1.0e-4 * sine, &|h| curve(form, law, x, sine + h).y);
                        assert!((own.by_sine - by_sine).abs() < 1.0e-6, "{label} {by_sine}");
                    }
                }
            }
        }
    }

    fn phase() -> Phase {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/engine/data/oblique.cif");
        Phase::from_cif("p", path.as_ref()).unwrap()
    }

    fn ray(two_theta: f64, cell: [f64; 6], wavelength: f64) -> Ray {
        Ray {
            phase: 1,
            hkl: [1.0, 0.0, 2.0],
            kind: crate::engine::RayKind::default(),
            cell,
            line: Line {
                wavelength,
                weight: 1.0,
                width: 0.0,
            },
            source: 0,
            two_theta,
        }
    }

    const CELL: [f64; 6] = [5.0, 6.0, 7.0, 82.0, 97.0, 108.0];
    const NEUTRON: Beam = Beam {
        unit: FEMTOMETRE,
        polarization: None,
    };
    const PARTS: [ExtinctionPart; 4] = [
        ExtinctionPart::Primary,
        ExtinctionPart::TypeOne,
        ExtinctionPart::TypeTwo,
        ExtinctionPart::Both,
    ];

    fn term(form: BeckerCoppensForm, spread: MosaicSpread, part: ExtinctionPart) -> BeckerCoppens {
        BeckerCoppens::new(1, &phase(), (form, spread, part), [4.0, 5.0e3], 1.5).unwrap()
    }

    fn values(part: ExtinctionPart, radius: f64, g: f64) -> Vec<f64> {
        let own = [(part.has_radius(), radius), (part.has_mosaic(), g)];
        own.into_iter()
            .filter_map(|(is_there, v)| is_there.then_some(v))
            .collect()
    }

    /// 2θ, |F|², the wavelength, the cell and the parameters.
    #[test]
    fn derivatives_are_those_of_differences() {
        let xray = |polarization| Beam {
            unit: ELECTRON,
            polarization: Some(polarization),
        };
        for form in FORMS {
            for spread in [
                MosaicSpread::Gaussian,
                MosaicSpread::Lorentzian,
                MosaicSpread::Fresnel,
            ] {
                for part in PARTS {
                    for (beam, square, path) in [
                        (NEUTRON, 2.0e4, 4.0),
                        (xray(0.5), 2.0e3, 1.0),
                        (xray(0.9), 2.0e3, 1.0),
                    ] {
                        let own = term(form, spread, part);
                        for two_theta in [12.0, 75.0, 140.0] {
                            let mut all = vec![two_theta, square, 1.3];
                            all.extend(CELL);
                            all.extend(values(part, path, 9.0e3));
                            let at = |all: &[f64]| {
                                let cell = std::array::from_fn(|i| all[3 + i]);
                                let ray = ray(all[0], cell, all[2]);
                                own.extinction(&ray, all[1], beam, &all[9..]).unwrap()
                            };
                            let found = at(&all);
                            let effect = &found.factor;
                            let mut slopes = vec![effect.by_two_theta, found.by_square];
                            slopes.push(effect.by_wavelength / all[2]);
                            slopes.extend(effect.by_cell);
                            slopes.extend(&effect.by_parameters);
                            assert_eq!(slopes.len(), all.len());
                            for (i, slope) in slopes.into_iter().enumerate() {
                                let h = 1.0e-4 * all[i];
                                let side = |by: f64| {
                                    let mut moved = all.clone();
                                    moved[i] += by * h;
                                    at(&moved).factor.value
                                };
                                let expected = (side(-2.0) - 8.0 * side(-1.0) + 8.0 * side(1.0)
                                    - side(2.0))
                                    / (12.0 * h);
                                assert!(
                                    ((slope - expected) * all[i]).abs() < 1.0e-8,
                                    "{form:?} {spread:?} {part:?} {two_theta} {i}: {slope} \
                                     {expected}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    /// x of the paper worked out by hand, and what the kinds of secondary extinction go over to.
    #[test]
    fn x_is_that_of_the_paper() {
        let ray = ray(40.0, CELL, 1.3);
        let square = 900.0;
        let of = |part, spread, radius: f64, g: f64| {
            let own = term(BeckerCoppensForm::Revised, spread, part);
            let found = own.extinction(&ray, square, NEUTRON, &values(part, radius, g));
            found.unwrap().factor.value
        };
        let sine = 20f64.to_radians().sin();
        let kept = |law, x| curve(BeckerCoppensForm::Revised, law, x, sine).y;
        let (cell, _) = volume(CELL);
        // |F| = 30 fm in Å; r = 20 µm, T = 1.5 mm.
        let strength = 3.0e-4 * 1.3 / cell;
        let x = 1.5 * (strength * 2.0e5).powi(2);
        let spread = MosaicSpread::Lorentzian;
        let own = of(ExtinctionPart::Primary, spread, 20.0, 0.0);
        assert!((own - kept(Law::Primary, x)).abs() < 1.0e-12);
        for spread in [MosaicSpread::Gaussian, MosaicSpread::Lorentzian] {
            let law = Law::Secondary(spread);
            let secondary = strength.powi(2) * 1.3 * 1.5e7;
            let own = of(ExtinctionPart::TypeOne, spread, 0.0, 5.0e3);
            let x = secondary * 5.0e3 / 40f64.to_radians().sin();
            assert!((own - kept(law, x)).abs() < 1.0e-12);
            let own = of(ExtinctionPart::TypeTwo, spread, 0.6, 0.0);
            assert!((own - kept(law, secondary * 6.0e3 / 1.3)).abs() < 1.0e-12);
            // A wide mosaic, and large crystallites.
            let both = |radius, g| {
                of(ExtinctionPart::Both, spread, radius, g)
                    / of(ExtinctionPart::Primary, spread, radius, 0.0)
            };
            let small = both(0.6, 1.0e9) / of(ExtinctionPart::TypeTwo, spread, 0.6, 0.0);
            assert!((small - 1.0).abs() < 1.0e-4, "{small}");
            let large = both(20.0, 5.0) / of(ExtinctionPart::TypeOne, spread, 0.0, 5.0);
            assert!((large - 1.0).abs() < 1.0e-4, "{large}");
        }
    }

    #[test]
    fn nothing_is_lost_without_crystallites_and_the_field_in_the_plane_loses_less() {
        for part in PARTS {
            let own = term(BeckerCoppensForm::Revised, MosaicSpread::Gaussian, part);
            for two_theta in [1.0, 90.0, 179.0] {
                let ray = ray(two_theta, CELL, 1.3);
                let kept = |beam, values: &[f64]| {
                    own.extinction(&ray, 900.0, beam, values)
                        .unwrap()
                        .factor
                        .value
                };
                assert_eq!(kept(NEUTRON, &values(part, 0.0, 0.0)), 1.0);
                let mixed = Beam {
                    polarization: Some(0.5),
                    ..NEUTRON
                };
                let some = values(part, 30.0, 4.0e4);
                let [whole, mixed] = [NEUTRON, mixed].map(|beam| kept(beam, &some));
                assert!(whole < 1.0 && mixed >= whole - 1.0e-12, "{whole} {mixed}");
            }
        }
    }

    #[test]
    fn a_start_that_no_fit_leaves_is_refused() {
        let new = |part, start, path| {
            let of = (BeckerCoppensForm::Revised, MosaicSpread::Gaussian, part);
            BeckerCoppens::new(1, &phase(), of, start, path)
        };
        assert!(new(ExtinctionPart::Primary, [0.0, 0.0], 0.0).is_err());
        assert!(new(ExtinctionPart::Primary, [1.0, 0.0], 0.0).is_ok());
        assert!(new(ExtinctionPart::TypeOne, [0.0, 1.0], 0.0).is_err());
        assert!(new(ExtinctionPart::TypeOne, [0.0, 1.0], 1.0).is_ok());
        assert!(new(ExtinctionPart::Both, [1.0, 0.0], 1.0).is_err());
    }
}
