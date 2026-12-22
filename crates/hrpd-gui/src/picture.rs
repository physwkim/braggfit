//! What the plots draw, from the curves of a snapshot.

use hrpd_mcp::view::{Curves, Mark};
use hrpd_project::Snapshot;

/// The reflections of each phase, by angle.
pub type Rows = Vec<(String, Vec<Mark>)>;

/// The observed data alone, where nothing can be calculated.
#[derive(Clone, Debug, Default)]
pub struct Observed {
    pub two_theta: Vec<f64>,
    pub observed: Vec<f64>,
    pub calculated: Option<Calculated>,
}

#[derive(Clone, Debug)]
pub struct Calculated {
    pub calculated: Vec<f64>,
    pub background: Vec<f64>,
    pub difference: Vec<f64>,
}

impl Observed {
    pub fn of(snapshot: &Snapshot, pattern: &str) -> Option<Self> {
        let mut members = snapshot.experiment.patterns.iter();
        let data = &members.find(|member| member.name == pattern)?.setup.data;
        Some(Self {
            two_theta: data.two_theta.clone(),
            observed: data.intensity.clone(),
            calculated: None,
        })
    }
}

impl From<&Curves> for Observed {
    fn from(curves: &Curves) -> Self {
        Self {
            two_theta: curves.two_theta.clone(),
            observed: curves.observed.clone(),
            calculated: Some(Calculated {
                difference: curves.difference(),
                calculated: curves.calculated.clone(),
                background: curves.background.clone(),
            }),
        }
    }
}

/// A step this many times those beside it is a region without data.
const GAP: f64 = 5.0;

/// Where a region is left out between two points: the index of the point after it.
pub fn gaps(two_theta: &[f64]) -> Vec<usize> {
    let step = |i: usize| {
        two_theta
            .get(i + 1)
            .zip(two_theta.get(i))
            .map(|(b, a)| b - a)
    };
    let missing = |i: &usize| {
        let Some(own) = step(*i) else { return false };
        let before = i.checked_sub(1).and_then(step);
        let beside = [before, step(i + 1)];
        beside.iter().flatten().count() > 0
            && beside.iter().flatten().all(|other| own > GAP * other)
    };
    let steps = 0..two_theta.len().saturating_sub(1);
    steps.filter(missing).map(|i| i + 1).collect()
}

/// `values` with a break before each of `gaps`.
pub fn broken(values: &[f64], gaps: &[usize]) -> Vec<f64> {
    let mut out = Vec::with_capacity(values.len() + gaps.len());
    let mut from = 0;
    for &gap in gaps {
        out.extend(&values[from..gap]);
        out.push(f64::NAN);
        from = gap;
    }
    out.extend(&values[from..]);
    out
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Scale {
    #[default]
    Linear,
    SquareRoot,
}

impl Scale {
    pub fn apply(self, value: f64) -> f64 {
        match self {
            Self::Linear => value,
            Self::SquareRoot => value.signum() * value.abs().sqrt(),
        }
    }
}

/// The smallest and largest finite value with a twentieth of the span around them.
pub fn span<'a>(values: impl IntoIterator<Item = &'a f64>) -> Option<(f64, f64)> {
    let finite = values.into_iter().filter(|value| value.is_finite());
    let (low, high) = finite.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), v| {
        (low.min(*v), high.max(*v))
    });
    if low > high {
        return None;
    }
    let margin = match high - low {
        0.0 => 1.0,
        span => span / 20.0,
    };
    Some((low - margin, high + margin))
}

/// The points between two angles.
pub fn window(two_theta: &[f64], from: f64, to: f64) -> std::ops::Range<usize> {
    let start = two_theta.partition_point(|angle| *angle < from);
    start..two_theta.partition_point(|angle| *angle <= to).max(start)
}

pub fn d_spacing(two_theta: f64, wavelength: f64) -> Option<f64> {
    let sine = (two_theta.to_radians() / 2.0).sin();
    (sine > 0.0 && wavelength > 0.0).then(|| wavelength / (2.0 * sine))
}

pub fn nearest(rows: &Rows, two_theta: f64) -> Option<(&str, &Mark)> {
    let candidates = rows.iter().flat_map(|(phase, marks)| {
        let after = marks.partition_point(|mark| mark.two_theta < two_theta);
        let beside = [after.checked_sub(1), Some(after)];
        let marks = beside.into_iter().flatten().filter_map(|i| marks.get(i));
        marks.map(move |mark| (phase.as_str(), mark))
    });
    candidates.min_by(|(_, a), (_, b)| {
        let far = |mark: &Mark| (mark.two_theta - two_theta).abs();
        far(a).total_cmp(&far(b))
    })
}

pub fn hkl([h, k, l]: [i32; 3]) -> String {
    format!("({h} {k} {l})")
}

/// What the cursor points at.
pub fn read(data: &Observed, rows: &Rows, wavelength: f64, two_theta: f64) -> String {
    let mut text = format!("2θ {two_theta:.4}°");
    if let Some(d) = d_spacing(two_theta, wavelength) {
        text += &format!("   d {d:.5} Å");
    }
    let angles = &data.two_theta;
    let after = angles.partition_point(|angle| *angle < two_theta);
    let index = match after {
        0 => 0,
        i if i == angles.len() => i - 1,
        i if two_theta - angles[i - 1] < angles[i] - two_theta => i - 1,
        i => i,
    };
    if let Some(observed) = data.observed.get(index) {
        text += &format!("   observed {observed:.1}");
        if let Some(curves) = &data.calculated {
            text += &format!("   calculated {:.1}", curves.calculated[index]);
        }
    }
    if let Some((phase, mark)) = nearest(rows, two_theta) {
        text += &format!(
            "   nearest {phase} {} at {:.4}°",
            hkl(mark.hkl),
            mark.two_theta
        );
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_region_left_out_is_a_gap_and_a_change_of_step_is_not() {
        assert_eq!(gaps(&[1.0, 1.1, 1.2, 5.0, 5.1, 5.2]), [3]);
        assert_eq!(gaps(&[1.0, 1.1, 1.2, 2.2, 3.2, 4.2]), [0; 0]);
        assert_eq!(gaps(&[]), [0; 0]);
        assert_eq!(gaps(&[1.0, 2.0]), [0; 0]);
        let cut = broken(&[1.0, 2.0, 3.0], &[1]);
        assert!(cut[1].is_nan());
        assert_eq!([cut[0], cut[2], cut[3]], [1.0, 2.0, 3.0]);
    }

    #[test]
    fn the_square_root_keeps_the_sign() {
        assert_eq!(Scale::SquareRoot.apply(9.0), 3.0);
        assert_eq!(Scale::SquareRoot.apply(-4.0), -2.0);
        assert_eq!(Scale::Linear.apply(-4.0), -4.0);
    }

    #[test]
    fn the_nearest_reflection_is_that_of_any_phase() {
        let mark = |two_theta, h| Mark {
            two_theta,
            hkl: [h, 0, 0],
            d: 1.0,
        };
        let rows = vec![
            ("a".to_owned(), vec![mark(10.0, 1), mark(20.0, 2)]),
            ("b".to_owned(), vec![mark(14.0, 3)]),
            ("c".to_owned(), Vec::new()),
        ];
        for (at, phase, h) in [
            (0.0, "a", 1),
            (13.0, "b", 3),
            (17.5, "a", 2),
            (90.0, "a", 2),
        ] {
            let (found, mark) = nearest(&rows, at).unwrap();
            assert_eq!((found, mark.hkl[0]), (phase, h), "{at}");
        }
        assert!(nearest(&Vec::new(), 1.0).is_none());
        let d = d_spacing(60.0, 1.5).unwrap();
        assert!((d - 1.5).abs() < 1e-12);
        assert_eq!(d_spacing(0.0, 1.5), None);
    }

    #[test]
    fn a_window_holds_the_points_between_its_ends() {
        let angles = [1.0, 2.0, 3.0];
        assert_eq!(window(&angles, 1.5, 3.0), 1..3);
        assert_eq!(window(&angles, 3.5, 4.0), 3..3);
        assert_eq!(window(&angles, 2.9, 2.0), 2..2);
        assert_eq!(span(&[]), None);
        assert_eq!(span(&[1.0, 1.0]), Some((0.0, 2.0)));
        assert_eq!(span(&[0.0, 20.0, f64::NAN]), Some((-1.0, 21.0)));
    }
}
