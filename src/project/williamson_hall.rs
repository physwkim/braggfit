//! Size and strain from the breadths of the peaks of the list: the line of Williamson & Hall and
//! the average of size and strain.

use std::fmt::Write as _;
use std::path::Path;

use crate::engine::{Phase, Ray, RayKind, Setup, Term, TermSpec};
use crate::index::Peak;
use crate::index::form::Hkl;
use crate::index::resolution::{Law, breadth, divided, voigt};

use crate::project::axis::{Axis, Places};
use crate::project::index::all_lines;
use crate::project::waves::{APART, reflections};
use crate::project::{Snapshot, mirror, peaks, structures};

/// What is drawn against what.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Kind {
    /// β* against 1/d: β* = 1/D + 2ε/d, the breadths of size and strain added, as of two Lorentz
    /// functions. Acta Metall. 1 (1953) 22.
    #[default]
    WilliamsonHall,
    /// (β* d)² against β* d²: (β* d)² = β* d²/D + (2ε)², for a Lorentz function of the size and a
    /// Gaussian of the strain. Acta Cryst. 20 (1966) 312.
    Average,
}

impl Kind {
    pub const ALL: [Self; 2] = [Self::WilliamsonHall, Self::Average];

    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::WilliamsonHall => "williamson_hall",
            Self::Average => "average",
        }
    }

    /// Of x and y.
    #[must_use]
    pub fn titles(self) -> [&'static str; 2] {
        match self {
            Self::WilliamsonHall => ["1/d (Å⁻¹)", "β* (Å⁻¹)"],
            Self::Average => ["β* d² (Å)", "(β* d)²"],
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Point {
    /// Place of the peak in the pattern.
    pub at: f64,
    /// The phase and the indices of the nearest reflection, if one is near enough.
    pub reflection: Option<(String, Hkl)>,
    /// 1/d (Å⁻¹).
    pub s: f64,
    /// Integral breadth in 1/d (Å⁻¹).
    pub breadth: f64,
    /// `None` where the peak does not determine it.
    pub esd: Option<f64>,
}

/// y = intercept + slope x, each with its error.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Straight {
    pub intercept: [f64; 2],
    pub slope: [f64; 2],
    /// Reduced; `None` without the errors of all points, or for two points.
    pub chi2: Option<f64>,
}

/// What a [`Straight`] stands for, each with its error.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Specimen {
    /// D (Å); `None` where the line gives none above 0.
    pub size: Option<[f64; 2]>,
    /// ε = Δd/d.
    pub strain: Option<[f64; 2]>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct WilliamsonHall {
    pub pattern: String,
    pub without_instrument: bool,
    pub points: Vec<Point>,
    /// By [`Kind::ALL`].
    pub lines: [Straight; 2],
    pub notes: Vec<String>,
}

impl Point {
    #[must_use]
    pub fn of(&self, kind: Kind) -> [f64; 2] {
        let (s, b) = (self.s, self.breadth);
        match kind {
            Kind::WilliamsonHall => [s, b],
            Kind::Average => [b / (s * s), (b / s).powi(2)],
        }
    }

    /// Of y less `slope` times x: both hold the breadth in [`Kind::Average`].
    fn spread(&self, kind: Kind, slope: f64) -> Option<f64> {
        let esd = self.esd?;
        Some(match kind {
            Kind::WilliamsonHall => esd,
            Kind::Average => esd * (2.0 * self.breadth - slope).max(self.breadth) / self.s.powi(2),
        })
    }

    /// Of y alone.
    #[must_use]
    pub fn error(&self, kind: Kind) -> Option<f64> {
        self.spread(kind, 0.0)
    }
}

/// By least squares; without all `esds` every point counts the same and the scatter gives the
/// errors.
fn straight(points: &[[f64; 2]], esds: Option<&[f64]>) -> Option<Straight> {
    let weight = |i: usize| esds.map_or(1.0, |esds| esds[i].powi(-2));
    let sum = |of: &dyn Fn([f64; 2]) -> f64| -> f64 {
        let all = points.iter().enumerate();
        all.map(|(i, own)| weight(i) * of(*own)).sum()
    };
    let all = sum(&|_| 1.0);
    let [x, y] = [0, 1].map(|i| sum(&|own| own[i]) / all);
    let xx = sum(&|own| (own[0] - x).powi(2));
    let far = points.iter().map(|own| own[0].abs()).fold(0.0, f64::max);
    if points.len() < 2 || xx / all <= (1.0e-9 * far).powi(2) {
        return None;
    }
    let slope = sum(&|own| (own[0] - x) * (own[1] - y)) / xx;
    let intercept = y - slope * x;
    let free = (points.len() - 2) as f64;
    let chi2 = sum(&|own| (own[1] - intercept - slope * own[0]).powi(2)) / free;
    let scale = match esds {
        Some(_) => 1.0,
        None => chi2,
    };
    let by = |variance: f64| match points.len() == 2 && esds.is_none() {
        true => f64::INFINITY,
        false => (scale * variance).sqrt(),
    };
    Some(Straight {
        intercept: [intercept, by(1.0 / all + x * x / xx)],
        slope: [slope, by(1.0 / xx)],
        chi2: (esds.is_some() && points.len() > 2).then_some(chi2),
    })
}

fn line(points: &[Point], kind: Kind) -> Option<Straight> {
    let own: Vec<[f64; 2]> = points.iter().map(|point| point.of(kind)).collect();
    let mut found: Option<Straight> = None;
    for _ in 0..20 {
        let slope = found.map_or(0.0, |own| own.slope[0]);
        let esds = points.iter().map(|point| point.spread(kind, slope));
        let esds: Option<Vec<f64>> = esds.map(|esd| esd.filter(|esd| *esd > 0.0)).collect();
        found = Some(straight(&own, esds.as_deref())?);
        if kind == Kind::WilliamsonHall {
            break;
        }
    }
    found
}

/// What the instrument alone gives a peak: variance of the Gaussian and FWHM of the Lorentzian part.
struct Instrument<'a> {
    law: Law,
    files: Vec<&'a dyn Term>,
    line: crate::engine::Line,
}

impl<'a> Instrument<'a> {
    fn of(snapshot: &Snapshot, pattern: &str, setup: &'a Setup) -> Result<Self, String> {
        if Axis::of(setup) != Axis::Angle {
            return Err(format!(
                "the instrument can be taken off a scan of angles alone, and {pattern} is none"
            ));
        }
        let terms = setup.terms.iter();
        let of_lines = |term: &TermSpec| matches!(term, TermSpec::LineWidths { .. });
        if terms
            .clone()
            .filter_map(|term| term.spec())
            .any(|term| of_lines(&term))
        {
            return Err(format!("the lines of {pattern} have widths of their own"));
        }
        let is_file = |term: &TermSpec| matches!(term, TermSpec::ResolutionFile { .. });
        let files = terms.filter(|term| term.spec().is_some_and(|spec| is_file(&spec)));
        let owner = mirror::owner(&snapshot.experiment, pattern);
        let params = crate::engine::resolve(&*snapshot.experiment, &snapshot.params);
        let params = params.map_err(|error| error.to_string())?;
        let of = |name: &str| {
            let own = params.get(&format!("{owner}/{name}"));
            own.map_or(0.0, |own| own.value)
        };
        let lines = mirror::lines(snapshot, pattern);
        Ok(Self {
            law: Law {
                widths: ["U", "V", "W", "X", "Y"].map(of),
                axial: ["S_L", "H_L"].map(of),
            },
            files: files.map(|term| &**term).collect(),
            line: *lines.first().ok_or("the pattern has no wavelength")?,
        })
    }

    fn parts(&self, two_theta: f64) -> [f64; 2] {
        let [mut variance, mut lorentz] = self.law.parts(two_theta);
        let theta = (0.5 * two_theta).to_radians();
        lorentz += (2.0 * theta.tan() * self.line.width / self.line.wavelength).to_degrees();
        let ray = Ray {
            phase: usize::MAX,
            hkl: [0.0; 3],
            kind: RayKind::default(),
            cell: [0.0; 6],
            line: self.line,
            source: 0,
            two_theta,
        };
        for own in self.files.iter().filter_map(|term| term.widths(&ray, &[])) {
            variance += own.variance.value;
            lorentz += own.lorentzian.value;
        }
        [variance.max(0.0), lorentz.max(0.0)]
    }
}

/// Integral breadth in the unit of the axis less `parts`, and whether one of the parts is not
/// broader than that of the instrument.
fn without(fwhm: f64, eta: f64, parts: [f64; 2]) -> (f64, bool) {
    let own = divided(fwhm, eta.clamp(0.0, 1.0));
    let left = [own[0] - parts[0], own[1] - parts[1]];
    let below = left.iter().any(|part| *part < 0.0);
    let left = left.map(|part| part.max(0.0));
    match left == [0.0; 2] {
        true => (0.0, true),
        false => {
            let [fwhm, eta] = voigt(left[0], left[1]);
            (breadth(fwhm, eta), below)
        }
    }
}

struct Lines {
    phases: Vec<(String, Vec<(f64, Hkl)>)>,
}

impl Lines {
    fn of(phases: &[Phase], most: f64) -> Result<Self, String> {
        let own = |phase: &Phase| Ok((phase.name.clone(), reflections(phase, most)?));
        Ok(Self {
            phases: phases.iter().map(own).collect::<Result<_, String>>()?,
        })
    }

    /// The nearest to `q` and at most `within` away; of equal ones that with the fewest minus
    /// signs and the largest h, k and l in turn.
    fn near(&self, q: f64, within: f64) -> Option<(String, Hkl)> {
        let mut best: Option<(f64, &str, Hkl)> = None;
        for (name, all) in &self.phases {
            for (own, hkl) in all {
                let off = (own - q).abs();
                if off > within {
                    continue;
                }
                let order = |hkl: &Hkl| (hkl.iter().filter(|i| **i < 0).count(), hkl.map(|i| -i));
                let hkl = [*hkl, hkl.map(|i| -i)].into_iter().min_by_key(order);
                let better = best.is_none_or(|(least, by, was)| {
                    let same = (off - least).abs() <= 1.0e-9 * q;
                    match same && by == name {
                        true => hkl.as_ref().map(order) < Some(order(&was)),
                        false => off < least && !same,
                    }
                });
                if let (true, Some(hkl)) = (better, hkl) {
                    best = Some((off, name, hkl));
                }
            }
        }
        best.map(|(_, name, hkl)| (name.to_owned(), hkl))
    }
}

/// Integral breadth in 1/d of a peak that is `wide` in the unit of the axis.
fn reciprocal(places: &Places, at: f64, wide: f64) -> Option<f64> {
    let s = |at: f64| places.spacing(places.unshifted(at)).map(f64::recip);
    Some((s(at + 0.5 * wide)? - s(at - 0.5 * wide)?).abs())
}

impl WilliamsonHall {
    /// Of the peaks in use. `without_instrument` takes the widths that the pattern has off, with
    /// its Gaussian and Lorentzian part each by itself.
    pub fn of(
        snapshot: &Snapshot,
        pattern: &str,
        without_instrument: bool,
    ) -> Result<Self, String> {
        let mut members = snapshot.experiment.patterns.iter();
        let member = members.find(|own| own.name == pattern);
        let member = member.ok_or_else(|| format!("there is no pattern {pattern}"))?;
        let places = peaks::places(snapshot, pattern)?;
        let instrument = match without_instrument {
            true => Some(Instrument::of(snapshot, pattern, &member.setup)?),
            false => None,
        };
        let listed = snapshot
            .peaks(pattern)
            .iter()
            .zip(all_lines(snapshot, pattern));
        let used: Vec<_> = listed.filter(|(own, _)| own.used).collect();
        if used.is_empty() {
            return Err(format!("{pattern} has no peaks in use: find them first"));
        }
        let mut known = structures(snapshot)?.into_iter();
        let phases = known.find(|(name, _)| name == pattern);
        let phases = phases.map_or_else(Vec::new, |(_, own)| own);
        let most = used.iter().filter_map(|(_, line)| line.as_ref().ok());
        let most = most.map(|line| line.q).fold(0.0, f64::max) * 1.02;
        let lines = Lines::of(&phases, most)?;

        let mut notes = Vec::new();
        let (mut points, mut below, mut narrow) = (Vec::new(), 0, Vec::new());
        for (own, line) in used {
            let Peak {
                at,
                fwhm,
                fwhm_esd,
                eta,
                ..
            } = own.peak;
            let line = line?;
            let own = |fwhm: f64| match &instrument {
                None => (breadth(fwhm, eta), false),
                Some(own) => without(fwhm, eta, own.parts(places.unshifted(at))),
            };
            let (wide, is_below) = own(fwhm);
            if wide <= 0.0 {
                narrow.push(format!("{at:.3}"));
                continue;
            }
            below += usize::from(is_below);
            let of = |wide: f64| {
                let none = || format!("the peak at {at} is too broad for a breadth in 1/d");
                reciprocal(&places, at, wide).ok_or_else(none)
            };
            let step = 1.0e-3 * fwhm;
            let slope = (own(fwhm + step).0 - own(fwhm - step).0) / (2.0 * step);
            let value = of(wide)?;
            let esd = value / wide * slope.abs() * fwhm_esd;
            let within = line.slope.abs() * line.tolerance.max(APART * fwhm);
            points.push(Point {
                at,
                reflection: lines.near(line.q, within),
                s: line.q.sqrt(),
                breadth: value,
                esd: (esd.is_finite() && esd > 0.0).then_some(esd),
            });
        }
        points.sort_by(|a, b| a.s.total_cmp(&b.s));
        if !narrow.is_empty() {
            notes.push(format!(
                "left out, as they are not broader than the instrument: {}",
                narrow.join(", ")
            ));
        }
        if below > 0 {
            notes.push(format!(
                "{below} peaks have a Gaussian or a Lorentzian part below that of the instrument; \
                 it counts as 0"
            ));
        }
        notes.push(match &instrument {
            None => "the breadths are as measured, with that of the instrument in them".into(),
            Some(_) => "the widths that the pattern has now are taken off as those of the \
                        instrument: they must come from a standard"
                .to_owned(),
        });
        if (instrument.as_ref()).is_some_and(|own| own.law.axial.iter().any(|part| *part > 0.0)) {
            notes.push("what the axial divergence adds at low angles stays in the breadths".into());
        }
        let nameless = points.iter().filter(|own| own.reflection.is_none()).count();
        if nameless > 0 && !phases.is_empty() {
            notes.push(format!(
                "{nameless} peaks are at no reflection of a phase: they may be of something else"
            ));
        }
        if points.iter().any(|own| own.esd.is_none()) {
            notes.push("not all breadths have an error, so every peak counts the same".into());
        }
        let few = || "a line needs two peaks of different spacing that have a breadth".to_owned();
        let of = |kind| line(&points, kind).ok_or_else(few);
        let lines = [of(Kind::WilliamsonHall)?, of(Kind::Average)?];
        Ok(Self {
            pattern: pattern.into(),
            without_instrument,
            points,
            lines,
            notes,
        })
    }

    #[must_use]
    pub fn line(&self, kind: Kind) -> &Straight {
        &self.lines[kind as usize]
    }

    #[must_use]
    pub fn specimen(&self, kind: Kind) -> Specimen {
        let Straight {
            intercept, slope, ..
        } = *self.line(kind);
        let inverse =
            |[value, esd]: [f64; 2]| (value > 0.0).then_some([1.0 / value, esd / (value * value)]);
        match kind {
            Kind::WilliamsonHall => Specimen {
                size: inverse(intercept),
                strain: (slope[0] >= 0.0).then(|| slope.map(|part| 0.5 * part)),
            },
            Kind::Average => Specimen {
                size: inverse(slope),
                strain: (intercept[0] > 0.0).then(|| {
                    let root = intercept[0].sqrt();
                    [0.5 * root, 0.25 * intercept[1] / root]
                }),
            },
        }
    }

    /// The points for WinPLOTR, by the ending of the name: x, y and the indices, which are 0 0 0
    /// for a peak without a reflection.
    pub fn file(&self, path: &Path) -> Result<String, String> {
        let ending = path.extension().and_then(|own| own.to_str()).unwrap_or("");
        let (kind, scale) = match ending.to_ascii_lowercase().as_str() {
            "whp" => (Kind::WilliamsonHall, 1000.0),
            "ass" => (Kind::Average, 1.0),
            _ => return Err("the name of the file has to end in .whp or .ass".into()),
        };
        let mut text = String::new();
        for point in &self.points {
            let [x, y] = point.of(kind);
            let [h, k, l] = point.reflection.as_ref().map_or([0; 3], |(_, hkl)| *hkl);
            let y = scale * y;
            let _ = match kind {
                Kind::WilliamsonHall => writeln!(text, "{x:12.6} {y:12.6} {h:4} {k:4} {l:4}"),
                Kind::Average => writeln!(text, "{x:14.6} {y:14.6e} {h:4} {k:4} {l:4}"),
            };
        }
        Ok(text)
    }
}
