//! The horizontal axis of a pattern: angles, or times of flight in a bank of detectors.

use hrpd_engine::{Bank, Line, Params, Ray, Setup, Term as _, TimeOfFlight};
use serde::Serialize;

/// What the abscissa of a pattern is, which the engine calls `two_theta` in either case.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub enum Axis {
    #[default]
    #[serde(rename = "two_theta")]
    Angle,
    #[serde(rename = "time_us")]
    Time,
}

impl Axis {
    pub fn of(setup: &Setup) -> Self {
        match TimeOfFlight::of(setup) {
            Some(_) => Self::Time,
            None => Self::Angle,
        }
    }

    pub fn title(self) -> &'static str {
        match self {
            Self::Angle => "2θ (°)",
            Self::Time => "time of flight (µs)",
        }
    }

    pub fn unit(self) -> &'static str {
        match self {
            Self::Angle => "°",
            Self::Time => "µs",
        }
    }

    /// In a file and in the answers of the server.
    pub fn column(self) -> &'static str {
        match self {
            Self::Angle => "two_theta",
            Self::Time => "time_us",
        }
    }

    fn quantity(self) -> &'static str {
        match self {
            Self::Angle => "2θ",
            Self::Time => "time",
        }
    }

    fn after(self) -> &'static str {
        match self {
            Self::Angle => "°",
            Self::Time => " µs",
        }
    }

    /// Such as `20.0000°`.
    pub fn place(self, at: f64) -> String {
        match self {
            Self::Angle => format!("{at:.4}°"),
            Self::Time => format!("{at:.2} µs"),
        }
    }

    /// Such as `2θ 20.0000°`.
    pub fn named(self, at: f64) -> String {
        format!("{} {}", self.quantity(), self.place(at))
    }

    /// Such as `10 to 120°`, with the digits that the numbers have.
    pub fn range(self, [from, to]: [f64; 2]) -> String {
        format!("{from} to {to}{}", self.after())
    }

    pub fn named_range(self, range: [f64; 2]) -> String {
        format!("{} {}", self.quantity(), self.range(range))
    }

    /// A width such as `0.02°`.
    pub fn width(self, width: f64) -> String {
        format!("{width}{}", self.after())
    }

    /// `at` in steps finer than those of any data.
    pub fn round(self, at: f64) -> f64 {
        let steps = match self {
            Self::Angle => 1.0e4,
            Self::Time => 1.0e2,
        };
        (at * steps).round() / steps
    }
}

/// How spacings and places on the axis of a pattern go together.
#[derive(Debug)]
pub enum Places {
    Angle {
        wavelength: f64,
        zero: f64,
        displacement: f64,
        radius: Option<f64>,
    },
    Time {
        bank: Box<Bank>,
        /// In the order of the parameters of `bank`.
        values: Vec<f64>,
        two_theta: f64,
    },
}

/// Added on either side to the places that a list of reflections is made for, before their shifts
/// are known: degrees, and a share of the spacing.
const MARGIN: [f64; 2] = [1.0, 0.01];

impl Places {
    /// For the first line of the pattern, or for its bank.
    pub fn of(setup: &Setup, params: &Params, pattern: &str) -> Result<Self, String> {
        let own = |name: &str| Some(params.get(&format!("{pattern}/{name}"))?.value);
        if let Some(spec) = TimeOfFlight::of(setup) {
            let bank = Bank::new(&spec).map_err(|error| error.to_string())?;
            let values = bank.parameters().into_iter().map(|parameter| {
                let name = parameter.name.strip_prefix("pattern/");
                name.and_then(own).unwrap_or(parameter.default)
            });
            return Ok(Self::Time {
                values: values.collect(),
                bank: Box::new(bank),
                two_theta: spec.two_theta,
            });
        }
        Ok(Self::Angle {
            wavelength: setup.lines.first().ok_or("no wavelength")?.wavelength,
            zero: own("zero").unwrap_or(0.0),
            displacement: own("displacement").unwrap_or(0.0),
            radius: setup.radius_mm,
        })
    }

    /// Where a reflection of spacing `d` (Å) stands.
    pub fn place(&self, d: f64) -> f64 {
        match self {
            Self::Angle {
                wavelength,
                zero,
                displacement,
                radius,
            } => {
                let half = (0.5 * wavelength / d).min(1.0).asin();
                let moved = radius.map_or(0.0, |radius| {
                    -(2.0 * displacement * half.cos() / radius).to_degrees()
                });
                2.0 * half.to_degrees() + zero + moved
            }
            Self::Time {
                bank,
                values,
                two_theta,
            } => {
                let ray = Ray {
                    phase: 0,
                    hkl: [0.0; 3],
                    magnetic: false,
                    cell: [1.0, 1.0, 1.0, 90.0, 90.0, 90.0],
                    line: Line::sharp(2.0 * d * (0.5 * two_theta).to_radians().sin()),
                    source: 0,
                    two_theta: *two_theta,
                };
                bank.shift(&ray, values).map_or(f64::NAN, |time| time.value)
            }
        }
    }

    /// The spacing (Å) at a place: of an angle by Bragg's law without the shifts, of a time by the
    /// calibration.
    pub fn spacing(&self, at: f64) -> Option<f64> {
        match self {
            Self::Angle { wavelength, .. } => {
                let sine = (0.5 * at).to_radians().sin();
                (at > 0.0 && sine > 0.0 && *wavelength > 0.0).then(|| wavelength / (2.0 * sine))
            }
            Self::Time { .. } => {
                // The time has a pole at d = 0 and need not grow everywhere, so the search starts
                // at any spacing that is long enough and goes down.
                let mut high = (at > 0.0).then_some(1.0e-3)?;
                while self.place(high) < at || self.place(2.0 * high) < self.place(high) {
                    high *= 2.0;
                    if high > 1.0e4 {
                        return None;
                    }
                }
                let mut low = high;
                while self.place(low) > at {
                    low *= 0.98;
                    if low < 1.0e-4 {
                        return None;
                    }
                }
                for _ in 0..60 {
                    let middle = 0.5 * (low + high);
                    match self.place(middle) < at {
                        true => low = middle,
                        false => high = middle,
                    }
                }
                Some(high)
            }
        }
    }

    /// The smallest and the largest spacing with a reflection between two places, and a bit more.
    pub(crate) fn spacings(&self, [from, to]: [f64; 2]) -> Result<[f64; 2], String> {
        let (low, high) = match self {
            Self::Angle { .. } => {
                let from = (from - MARGIN[0]).max(0.1);
                let to = (to + MARGIN[0]).min(179.9);
                (self.spacing(to), self.spacing(from))
            }
            Self::Time { .. } => (
                self.spacing(from).map(|d| d * (1.0 - MARGIN[1])),
                self.spacing(to).map(|d| d * (1.0 + MARGIN[1])),
            ),
        };
        let both = low.zip(high).filter(|(low, high)| low < high);
        let both = both.ok_or_else(|| format!("no spacings from {from} to {to}"))?;
        Ok(both.into())
    }
}

#[cfg(test)]
mod tests {
    use hrpd_engine::PulseShape;

    use super::*;

    fn bank(values: [f64; 4]) -> Places {
        let spec = TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack);
        let bank = Bank::new(&spec).unwrap();
        let mut all: Vec<f64> = bank.parameters().iter().map(|p| p.default).collect();
        for (name, value) in ["zero", "difC", "difA", "difB"].into_iter().zip(values) {
            let names = bank.parameters();
            let index = names
                .iter()
                .position(|p| p.name == format!("pattern/{name}"));
            all[index.unwrap()] = value;
        }
        Places::Time {
            bank: Box::new(bank),
            values: all,
            two_theta: spec.two_theta,
        }
    }

    #[test]
    fn a_spacing_comes_back_from_its_time() {
        for values in [
            [0.0, 5000.0, 0.0, 0.0],
            [-900.0, 5000.0, -4.0, 0.0],
            [300.0, 5000.0, 10.0, 40.0],
            [5.0, 48000.0, -20.0, -30.0],
        ] {
            let places = bank(values);
            for d in [0.3, 1.0, 7.0, 40.0] {
                let [zero, c, a, b] = values;
                let time = zero + c * d + a * d * d + b / d;
                assert!((places.place(d) - time).abs() < 1.0e-9 * time.abs());
                if time > 0.0 {
                    let back = places.spacing(time).unwrap();
                    assert!((back - d).abs() < 1.0e-9 * d, "{values:?} {d} {back}");
                }
            }
            assert_eq!(places.spacing(0.0), None);
        }
    }

    #[test]
    fn a_spacing_comes_from_an_angle_by_braggs_law() {
        let places = Places::Angle {
            wavelength: 1.5,
            zero: 0.1,
            displacement: 0.0,
            radius: None,
        };
        assert!((places.spacing(60.0).unwrap() - 1.5).abs() < 1.0e-12);
        assert!((places.place(1.5) - 60.1).abs() < 1.0e-12);
        assert_eq!(places.spacing(0.0), None);
        let [low, high] = places.spacings([20.0, 60.0]).unwrap();
        assert!(low < 1.5 && high > places.spacing(20.0).unwrap());
    }
}
