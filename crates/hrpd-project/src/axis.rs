//! The horizontal axis of a pattern: angles, times of flight in a bank of detectors, energies in a
//! detector that tells them apart, or the numbers of the reflections in a list of intensities.

use std::f64::consts::TAU;
use std::sync::Arc;

use hrpd_engine::{
    Bank, EnergyDetector, EnergyDispersive, Experiment, ExtinctionModel, IntensityList, Line,
    ListKind, PairDistribution, Parameter, Params, PulseShape, Ray, RayKind, Setup, Term, TermSpec,
    TimeOfFlight,
};
use serde::{Deserialize, Serialize};

use crate::mirror;

/// What the abscissa of a pattern is, which the engine calls `two_theta` in every case.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub enum Axis {
    #[default]
    #[serde(rename = "two_theta")]
    Angle,
    #[serde(rename = "time_us")]
    Time,
    #[serde(rename = "energy_kev")]
    Energy,
    #[serde(rename = "number")]
    Number,
    /// Between two atoms, of G(r).
    #[serde(rename = "r_angstrom")]
    Distance,
}

impl Axis {
    pub fn of(setup: &Setup) -> Self {
        let mut specs = setup.terms.iter().filter_map(|term| term.spec());
        let of_term = specs.find_map(|spec| match spec {
            TermSpec::TimeOfFlight(_) => Some(Self::Time),
            TermSpec::EnergyDispersive(_) => Some(Self::Energy),
            TermSpec::Intensities(_) => Some(Self::Number),
            TermSpec::PairDistribution(_) => Some(Self::Distance),
            _ => None,
        });
        of_term.unwrap_or_default()
    }

    /// Whether reflections have places on it.
    #[must_use]
    pub fn has_places(self) -> bool {
        !matches!(self, Self::Number | Self::Distance)
    }

    /// Whether a correction goes with such a pattern. What says the kind of its data comes with
    /// them.
    pub fn takes(setup: &Setup, term: &TermSpec) -> bool {
        let axis = Self::of(setup);
        let list = IntensityList::of(setup).map(|list| list.kind);
        match term {
            TermSpec::TimeOfFlight(_) => axis == Self::Time,
            TermSpec::EnergyDispersive(_) => axis == Self::Energy,
            TermSpec::Intensities(_) => axis == Self::Number,
            TermSpec::PairDistribution(_) => axis == Self::Distance,
            TermSpec::ModeAmplitudes { .. } => true,
            _ if axis == Self::Distance => false,
            TermSpec::Extinction {
                model: ExtinctionModel::Anisotropic,
                ..
            } => list == Some(ListKind::Crystal),
            TermSpec::MagneticDomains { .. } => list == Some(ListKind::Crystal),
            TermSpec::OverallDisplacement { .. }
            | TermSpec::Extinction { .. }
            | TermSpec::BeckerCoppens { .. } => true,
            TermSpec::Capillary { .. }
            | TermSpec::March { .. }
            | TermSpec::TextureMixture { .. }
            | TermSpec::Oriented { .. }
            | TermSpec::HklFactors { .. }
            | TermSpec::Turbostratic { .. }
            | TermSpec::Harmonics { .. }
                if axis == Self::Number =>
            {
                list == Some(ListKind::Powder)
            }
            _ if axis == Self::Number => false,
            TermSpec::Single { of_axis: true, .. } | TermSpec::PhaseZero { .. }
                if axis == Self::Angle =>
            {
                false
            }
            TermSpec::Single { pulse: true, .. } if axis != Self::Time => false,
            TermSpec::ResolutionFile { res, .. } => {
                let needs = match hrpd_engine::is_of_times(*res) {
                    true => Self::Time,
                    false => Self::Angle,
                };
                axis == needs
            }
            _ if axis == Self::Angle => true,
            TermSpec::Capillary { .. }
            | TermSpec::LineAbsorption { .. }
            | TermSpec::LineThickness { .. }
            | TermSpec::Plate { .. }
            | TermSpec::FixedIncidence { .. }
            | TermSpec::Transmission { .. }
            | TermSpec::Film { .. }
            | TermSpec::VariableSlit
            | TermSpec::Overflow { .. }
            | TermSpec::Lorentz { .. }
            | TermSpec::PhaseShift { .. }
            | TermSpec::Roughness { .. }
            | TermSpec::Pitschke { .. }
            | TermSpec::Wavelength
            | TermSpec::LineWavelength { .. }
            | TermSpec::LineWidths { .. }
            | TermSpec::PhaseLineWidths { .. }
            | TermSpec::LineRatio { .. }
            | TermSpec::Offset { .. } => false,
            // X-rays have none.
            TermSpec::MagneticLines { .. } | TermSpec::SmallestMagneticSpacing { .. } => {
                axis != Self::Energy
            }
            _ => true,
        }
    }

    pub fn title(self) -> &'static str {
        match self {
            Self::Angle => "2θ (°)",
            Self::Time => "time of flight (µs)",
            Self::Energy => "energy (keV)",
            Self::Number => "reflection number",
            Self::Distance => "r (Å)",
        }
    }

    pub fn unit(self) -> &'static str {
        match self {
            Self::Angle => "°",
            Self::Time => "µs",
            Self::Energy => "keV",
            Self::Number => "",
            Self::Distance => "Å",
        }
    }

    /// In a file and in the answers of the server.
    pub fn column(self) -> &'static str {
        match self {
            Self::Angle => "two_theta",
            Self::Time => "time_us",
            Self::Energy => "energy_kev",
            Self::Number => "number",
            Self::Distance => "r_angstrom",
        }
    }

    fn quantity(self) -> &'static str {
        match self {
            Self::Angle => "2θ",
            Self::Time => "time",
            Self::Energy => "energy",
            Self::Number => "reflection",
            Self::Distance => "r",
        }
    }

    fn after(self) -> &'static str {
        match self {
            Self::Angle => "°",
            Self::Time => " µs",
            Self::Energy => " keV",
            Self::Number => "",
            Self::Distance => " Å",
        }
    }

    /// Such as `20.0000°`.
    pub fn place(self, at: f64) -> String {
        match self {
            Self::Angle => format!("{at:.4}°"),
            Self::Time => format!("{at:.2} µs"),
            Self::Energy => format!("{at:.4} keV"),
            Self::Number => format!("{at:.0}"),
            Self::Distance => format!("{at:.4} Å"),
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
        if self == Self::Number && range[0] == range[1] {
            return self.named(range[0]);
        }
        format!("{} {}", self.quantity(), self.range(range))
    }

    /// A width such as `0.02°`.
    pub fn width(self, width: f64) -> String {
        format!("{width}{}", self.after())
    }

    /// `at` in steps finer than those of any data.
    pub fn round(self, at: f64) -> f64 {
        let steps = match self {
            Self::Angle | Self::Energy | Self::Distance => 1.0e4,
            Self::Time => 1.0e2,
            Self::Number => 1.0,
        };
        (at * steps).round() / steps
    }
}

/// What the curves of a pattern are drawn over.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Across {
    /// The axis that the pattern was measured on.
    #[default]
    Measured,
    /// The spacing d.
    D,
    /// Q = 2π/d.
    Q,
    /// s = 1/d.
    S,
}

impl Across {
    pub const ALL: [Self; 4] = [Self::Measured, Self::D, Self::Q, Self::S];

    pub fn title(self, axis: Axis) -> &'static str {
        match self {
            Self::Measured => axis.title(),
            Self::D => "d (Å)",
            Self::Q => "Q (1/Å)",
            Self::S => "1/d (1/Å)",
        }
    }

    pub fn word(self, axis: Axis) -> &'static str {
        match self {
            Self::Measured => axis.quantity(),
            Self::D => "d",
            Self::Q => "Q",
            Self::S => "1/d",
        }
    }

    /// From a spacing, and back again. Not for [`Self::Measured`].
    fn turn(self, value: f64) -> f64 {
        match self {
            Self::Measured | Self::D => value,
            Self::Q => TAU / value,
            Self::S => value.recip(),
        }
    }
}

/// Takes the places of a pattern to where they are drawn, and back.
#[derive(Clone, Debug, Default)]
pub struct Ruler {
    across: Across,
    places: Option<Arc<Places>>,
}

impl Ruler {
    /// Without places the measured axis is the only one.
    pub fn new(across: Across, places: Option<Arc<Places>>) -> Self {
        Self {
            across: places.as_ref().map_or(Across::Measured, |_| across),
            places,
        }
    }

    pub fn across(&self) -> Across {
        self.across
    }

    pub fn places(&self) -> Option<&Places> {
        self.places.as_deref()
    }

    /// Infinite where no spacing is long enough.
    pub fn drawn(&self, at: f64) -> f64 {
        match (self.across, &self.places) {
            (Across::Measured, _) | (_, None) => at,
            (across, Some(places)) => across.turn(places.spacing_or_end(at)),
        }
    }

    pub fn measured(&self, drawn: f64) -> f64 {
        match (self.across, &self.places) {
            (Across::Measured, _) | (_, None) => drawn,
            (across, Some(places)) => places.undo(across.turn(drawn.max(1.0e-3))),
        }
    }

    /// The ends of a range where they are drawn, the lower first.
    pub fn range(&self, range: [f64; 2]) -> [f64; 2] {
        sorted(range.map(|at| self.drawn(at)))
    }

    pub fn measured_range(&self, drawn: [f64; 2]) -> [f64; 2] {
        sorted(drawn.map(|at| self.measured(at)))
    }
}

fn sorted([a, b]: [f64; 2]) -> [f64; 2] {
    [a.min(b), a.max(b)]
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
    /// All at one scattering angle.
    Detector {
        term: Box<dyn Term>,
        /// In the order of the parameters of `term`.
        values: Vec<f64>,
        two_theta: f64,
        /// Whether the places grow with the spacing, as times do, or with its inverse.
        with_spacing: bool,
    },
}

/// Added on either side to the places that a list of reflections is made for, before their shifts
/// are known: degrees, and a share of the spacing.
const MARGIN: [f64; 2] = [1.0, 0.01];

impl Places {
    /// Times of zero + difC d + difA d² + difB / d, from the four in this order.
    pub fn bank(values: [f64; 4]) -> Result<Self, String> {
        // The angle of the bank does not enter the places.
        let spec = TimeOfFlight::new(90.0, values[1], PulseShape::BackToBack);
        let bank = Bank::new(&spec).map_err(|error| error.to_string())?;
        let named = ["zero", "difC", "difA", "difB"].map(|name| format!("pattern/{name}"));
        let own = |name: &str| Some(values[named.iter().position(|own| own == name)?]);
        let of = |parameter: Parameter| own(&parameter.name).unwrap_or(parameter.default);
        Ok(Self::Detector {
            values: bank.parameters().into_iter().map(of).collect(),
            term: Box::new(bank),
            two_theta: spec.two_theta,
            with_spacing: true,
        })
    }

    /// Energies in a detector at this angle.
    pub fn detector(two_theta: f64) -> Result<Self, String> {
        let term = EnergyDetector::new(&EnergyDispersive::new(two_theta));
        let term = term.map_err(|error| error.to_string())?;
        Ok(Self::Detector {
            values: (term.parameters().iter()).map(|own| own.default).collect(),
            term: Box::new(term),
            two_theta,
            with_spacing: false,
        })
    }

    /// For the first line of the pattern, or for its detector.
    pub fn of(experiment: &Experiment, params: &Params, pattern: &str) -> Result<Self, String> {
        let mut members = experiment.patterns.iter();
        let member = members.find(|own| own.name == pattern);
        let setup = &member
            .ok_or_else(|| format!("there is no pattern {pattern}"))?
            .setup;
        let owner = mirror::owner(experiment, pattern);
        let own = |name: &str| mirror::present(experiment, params, &format!("{owner}/{name}"));
        let detector = |term: Box<dyn Term>, two_theta, with_spacing| {
            let values = term.parameters().into_iter().map(|parameter| {
                let name = parameter.name.strip_prefix("pattern/");
                name.and_then(own).unwrap_or(parameter.default)
            });
            Ok(Self::Detector {
                values: values.collect(),
                term,
                two_theta,
                with_spacing,
            })
        };
        if let Some(spec) = TimeOfFlight::of(setup) {
            let bank = Bank::of(setup).map_err(|error| error.to_string())?;
            let bank = bank.ok_or("no bank")?;
            return detector(Box::new(bank), spec.two_theta, true);
        }
        if let Some(spec) = EnergyDispersive::of(setup) {
            let energies = EnergyDetector::new(&spec).map_err(|error| error.to_string())?;
            return detector(Box::new(energies), spec.two_theta, false);
        }
        if IntensityList::of(setup).is_some() {
            return Err("the reflections of a list have numbers, not places".into());
        }
        if PairDistribution::of(setup).is_some() {
            return Err("G(r) has no reflections".into());
        }
        let lines = mirror::present_lines(experiment, params, pattern);
        Ok(Self::Angle {
            wavelength: lines.first().ok_or("no wavelength")?.wavelength,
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
            Self::Detector {
                term,
                values,
                two_theta,
                ..
            } => {
                let ray = Ray {
                    phase: 0,
                    hkl: [0.0; 3],
                    kind: RayKind::default(),
                    cell: [1.0, 1.0, 1.0, 90.0, 90.0, 90.0],
                    line: Line::sharp(2.0 * d * (0.5 * two_theta).to_radians().sin()),
                    source: 0,
                    two_theta: *two_theta,
                };
                term.shift(&ray, values)
                    .map_or(f64::NAN, |place| place.value)
            }
        }
    }

    /// The spacing (Å) at a place: of an angle by Bragg's law without the shifts, of others by the
    /// calibration.
    pub fn spacing(&self, at: f64) -> Option<f64> {
        match self {
            Self::Angle { wavelength, .. } => {
                let sine = (0.5 * at).to_radians().sin();
                (at > 0.0 && sine > 0.0 && *wavelength > 0.0).then(|| wavelength / (2.0 * sine))
            }
            Self::Detector { with_spacing, .. } => {
                let spacing = |x: f64| if *with_spacing { x } else { x.recip() };
                let place = |x: f64| self.place(spacing(x));
                // The time has a pole at d = 0 and need not grow everywhere, so the search starts
                // at any spacing that is long enough and goes down.
                let mut high = (at > 0.0).then_some(1.0e-3)?;
                while place(high) < at || place(2.0 * high) < place(high) {
                    high *= 2.0;
                    if high > 1.0e4 {
                        return None;
                    }
                }
                let mut low = high;
                while place(low) > at {
                    low *= 0.98;
                    if low < 1.0e-4 {
                        return None;
                    }
                }
                // By chords; an end that stays twice has its miss halved, or the other crawls.
                let mut miss = [low, high].map(|x| place(x) - at);
                let mut stays = 0;
                for _ in 0..60 {
                    let chord = high - miss[1] * (high - low) / (miss[1] - miss[0]);
                    if !(low < chord && chord < high) {
                        break;
                    }
                    let off = place(chord) - at;
                    if off < 0.0 {
                        (low, miss[0]) = (chord, off);
                        miss[1] *= if stays == 1 { 0.5 } else { 1.0 };
                        stays = 1;
                    } else {
                        (high, miss[1]) = (chord, off);
                        miss[0] *= if stays == -1 { 0.5 } else { 1.0 };
                        stays = -1;
                    }
                    if off.abs() <= 1.0e-13 * at {
                        return Some(spacing(chord));
                    }
                }
                Some(spacing(high))
            }
        }
    }

    /// [`Self::spacing`], or zero or infinity where the axis goes on beyond all spacings.
    fn spacing_or_end(&self, at: f64) -> f64 {
        self.spacing(at).unwrap_or_else(|| {
            let grows = matches!(
                self,
                Self::Detector {
                    with_spacing: true,
                    ..
                }
            );
            match (at < self.undo(1.0)) == grows {
                true => 0.0,
                false => f64::INFINITY,
            }
        })
    }

    /// The place that [`Self::spacing`] takes back to `d`.
    fn undo(&self, d: f64) -> f64 {
        match self {
            Self::Angle { wavelength, .. } => {
                2.0 * (0.5 * wavelength / d).min(1.0).asin().to_degrees()
            }
            Self::Detector { .. } => self.place(d),
        }
    }

    /// A place without the shifts that the parameters have now, for [`Self::spacing`].
    pub fn unshifted(&self, at: f64) -> f64 {
        match self {
            Self::Angle {
                zero,
                displacement,
                radius,
                ..
            } => {
                let half = (0.5 * (at - zero)).to_radians();
                let moved = radius.map_or(0.0, |radius| {
                    -(2.0 * displacement * half.cos() / radius).to_degrees()
                });
                at - zero - moved
            }
            Self::Detector { .. } => at,
        }
    }

    /// The smallest and the largest spacing with a reflection between two places, and a bit more.
    pub fn spacings(&self, [from, to]: [f64; 2]) -> Result<[f64; 2], String> {
        let (low, high) = match self {
            Self::Angle { .. } => {
                let from = (from - MARGIN[0]).max(0.1);
                let to = (to + MARGIN[0]).min(179.9);
                (self.spacing(to), self.spacing(from))
            }
            Self::Detector { with_spacing, .. } => {
                let ends = if *with_spacing {
                    [from, to]
                } else {
                    [to, from]
                };
                let [low, high] = ends.map(|at| self.spacing(at));
                (
                    low.map(|d| d * (1.0 - MARGIN[1])),
                    high.map(|d| d * (1.0 + MARGIN[1])),
                )
            }
        };
        let both = low.zip(high).filter(|(low, high)| low < high);
        let both = both.ok_or_else(|| format!("no spacings from {from} to {to}"))?;
        Ok(both.into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bank(values: [f64; 4]) -> Places {
        Places::bank(values).unwrap()
    }

    #[test]
    fn a_place_comes_back_from_where_it_is_drawn() {
        let angles = Places::Angle {
            wavelength: 1.54,
            zero: 0.3,
            displacement: 0.0,
            radius: None,
        };
        let times = bank([-3.0, 5000.0, 2.0, 1.0]);
        for (places, at, low) in [
            (angles, [10.0, 60.0, 150.0], 0.0),
            (times, [2.0e3, 9.0e3, 3.0e4], 0.0),
        ] {
            let places = Arc::new(places);
            for across in Across::ALL {
                let ruler = Ruler::new(across, Some(Arc::clone(&places)));
                for at in at {
                    let back = ruler.measured(ruler.drawn(at));
                    assert!((back - at).abs() < 1.0e-8 * at, "{across:?} {at} {back}");
                }
                let [from, to] = ruler.range([at[0], at[2]]);
                assert!(from < to);
                assert!(!ruler.drawn(low).is_nan());
            }
            let [d, q, s] = [Across::D, Across::Q, Across::S]
                .map(|across| Ruler::new(across, Some(Arc::clone(&places))).drawn(at[1]));
            assert!((q * d - TAU).abs() < 1.0e-12 && (s * d - 1.0).abs() < 1.0e-12);
        }
        assert_eq!(Ruler::new(Across::D, None).across(), Across::Measured);
    }

    #[test]
    fn a_spacing_comes_back_from_its_energy() {
        for [zero, gain, bend] in [[0.0, 1.0, 0.0], [0.4, 0.99, 1.0e-5], [-0.3, 1.02, -2.0e-5]] {
            let term = EnergyDetector::new(&EnergyDispersive::new(14.0)).unwrap();
            let mut values: Vec<f64> = term.parameters().iter().map(|p| p.default).collect();
            values[..3].copy_from_slice(&[zero, gain, bend]);
            let places = Places::Detector {
                term: Box::new(term),
                values,
                two_theta: 14.0,
                with_spacing: false,
            };
            for d in [0.4, 1.0, 5.0] {
                let energy = 12.398_419_84 / (2.0 * d * 7.0f64.to_radians().sin());
                let place = zero + gain * energy + bend * energy * energy;
                assert!((places.place(d) - place).abs() < 1.0e-6 * place);
                let back = places.spacing(places.place(d)).unwrap();
                assert!((back - d).abs() < 1.0e-9 * d, "{d} {back}");
            }
            assert_eq!(places.spacing(0.0), None);
            let [low, high] = places.spacings([20.0, 60.0]).unwrap();
            assert!(low < places.spacing(60.0).unwrap() && places.spacing(20.0).unwrap() < high);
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
        assert!((places.unshifted(60.1) - 60.0).abs() < 1.0e-12);
        let moved = Places::Angle {
            wavelength: 1.5,
            zero: 0.1,
            displacement: 0.2,
            radius: Some(200.0),
        };
        assert!((moved.unshifted(moved.place(1.5)) - 60.0).abs() < 1.0e-4);
        let [low, high] = places.spacings([20.0, 60.0]).unwrap();
        assert!(low < 1.5 && high > places.spacing(20.0).unwrap());
    }
}
