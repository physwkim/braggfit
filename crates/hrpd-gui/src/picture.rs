//! What the plots draw, from the curves of a snapshot.

use hrpd_mcp::view::{self, Axis, Curves, Mark, MarkRow, Scattering};
use hrpd_project::Snapshot;

/// The reflections of each phase, in the order of their places.
pub type Rows = Vec<MarkRow>;

/// The observed data alone, where nothing can be calculated.
#[derive(Clone, Debug, Default)]
pub struct Observed {
    pub axis: Axis,
    pub two_theta: Vec<f64>,
    pub observed: Vec<f64>,
    pub calculated: Option<Calculated>,
    pub excluded: Excluded,
    pub list: Option<List>,
}

/// What the points are when they are the reflections of a list of intensities.
#[derive(Clone, Debug, Default)]
pub struct List {
    pub numbers: Vec<f64>,
    pub names: Vec<String>,
    /// Whether the points stand at their calculated intensity on the scale of the plot, in the
    /// place of `two_theta`, and not at their number.
    pub against: bool,
}

/// What is in the data and not in the fit.
#[derive(Clone, Debug, Default)]
pub struct Excluded {
    pub two_theta: Vec<f64>,
    pub observed: Vec<f64>,
    /// In order and apart from each other.
    pub regions: Vec<[f64; 2]>,
}

impl Excluded {
    fn of(snapshot: &Snapshot, pattern: &str) -> Self {
        let regions = joined(snapshot.excluded(pattern));
        let Some(all) = snapshot.measured(pattern) else {
            return Self::default();
        };
        let ranges = regions
            .iter()
            .map(|[low, high]| window(&all.two_theta, *low, *high));
        let points: Vec<usize> = ranges.flatten().collect();
        Self {
            two_theta: points.iter().map(|i| all.two_theta[*i]).collect(),
            observed: points.iter().map(|i| all.intensity[*i]).collect(),
            regions,
        }
    }

    pub fn holds(&self, two_theta: f64) -> bool {
        let mut regions = self.regions.iter();
        regions.any(|[low, high]| (*low..=*high).contains(&two_theta))
    }
}

/// The same angles by regions that do not touch.
fn joined(regions: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut sorted = regions.to_vec();
    sorted.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut out: Vec<[f64; 2]> = Vec::new();
    for [low, high] in sorted {
        match out.last_mut() {
            Some(last) if low <= last[1] => last[1] = last[1].max(high),
            _ => out.push([low, high]),
        }
    }
    out
}

/// What a drag from one place to another marks.
pub fn marked(axis: Axis, from: f64, to: f64) -> Option<[f64; 2]> {
    let (low, high) = (axis.round(from.min(to)), axis.round(from.max(to)));
    (low < high).then_some([low, high])
}

#[derive(Clone, Debug)]
pub struct Calculated {
    pub calculated: Vec<f64>,
    pub background: Vec<f64>,
    pub difference: Vec<f64>,
}

impl Observed {
    pub fn of(snapshot: &Snapshot, pattern: &str) -> Option<Self> {
        snapshot.measured(pattern)?;
        let mut members = snapshot.experiment.patterns.iter();
        let setup = &members.find(|member| member.name == pattern)?.setup;
        let data = &setup.data;
        Some(Self {
            axis: Axis::of(setup),
            two_theta: data.two_theta.clone(),
            observed: data.intensity.clone(),
            calculated: None,
            excluded: Excluded::of(snapshot, pattern),
            list: List::of(Axis::of(setup), &data.two_theta, || {
                view::reflections(setup)
            }),
        })
    }

    pub fn with(curves: &Curves, snapshot: &Snapshot, pattern: &str) -> Self {
        Self {
            axis: curves.axis,
            excluded: Excluded::of(snapshot, pattern),
            two_theta: curves.two_theta.clone(),
            observed: curves.observed.clone(),
            calculated: Some(Calculated {
                difference: curves.difference(),
                calculated: curves.calculated.clone(),
                background: curves.background.clone(),
            }),
            list: List::of(curves.axis, &curves.two_theta, || {
                curves.reflections.clone()
            }),
        }
    }

    /// A list of intensities has its observed ones against the calculated ones, where there are
    /// any.
    #[must_use]
    pub fn against(mut self, scale: Scale) -> Self {
        let (Some(curves), Some(list)) = (&mut self.calculated, &mut self.list) else {
            return self;
        };
        let mut order: Vec<usize> = (0..curves.calculated.len()).collect();
        order.sort_by(|a, b| curves.calculated[*a].total_cmp(&curves.calculated[*b]));
        for values in [
            &mut self.observed,
            &mut curves.calculated,
            &mut curves.background,
            &mut curves.difference,
            &mut list.numbers,
        ] {
            *values = order.iter().map(|i| values[*i]).collect();
        }
        list.names = (order.iter())
            .map(|i| list.names.get(*i).cloned().unwrap_or_default())
            .collect();
        list.against = true;
        self.two_theta = curves.calculated.iter().map(|v| scale.apply(*v)).collect();
        self.excluded = Excluded::default();
        self
    }

    /// Of the curves as they are drawn, so that it is their distance on either scale.
    pub fn differences(&self, scale: Scale) -> Vec<f64> {
        let Some(curves) = &self.calculated else {
            return vec![0.0; self.observed.len()];
        };
        if scale == Scale::Linear {
            return curves.difference.clone();
        }
        let pairs = self.observed.iter().zip(&curves.calculated);
        let distance = pairs.map(|(o, c)| scale.apply(*o) - scale.apply(*c));
        distance.collect()
    }

    /// At the nearest point that is not excluded.
    pub fn calculated_at(&self, two_theta: f64) -> Option<f64> {
        let curves = self.calculated.as_ref()?;
        if self.excluded.holds(two_theta) {
            return None;
        }
        let index = closest(&self.two_theta, two_theta);
        curves.calculated.get(index).copied()
    }

    pub fn is_against(&self) -> bool {
        self.list.as_ref().is_some_and(|list| list.against)
    }

    /// From where to where the reflections with these numbers stand.
    pub fn place_of(&self, from: f64, to: f64) -> (f64, f64) {
        let Some(list) = self.list.as_ref().filter(|list| list.against) else {
            return (from, to);
        };
        let numbers = list.numbers.iter().zip(&self.two_theta);
        let inside = numbers.filter(|(number, _)| (from..=to).contains(number));
        let ends = |(low, high): (f64, f64), at: &f64| (low.min(*at), high.max(*at));
        let (low, high) = (inside.map(|(_, at)| at)).fold((f64::INFINITY, f64::NEG_INFINITY), ends);
        let whole = (self.two_theta.iter()).fold((f64::INFINITY, f64::NEG_INFINITY), ends);
        if low > high {
            return whole;
        }
        let around = 0.05 * (whole.1 - whole.0);
        (low - around, high + around)
    }
}

impl List {
    fn of(axis: Axis, numbers: &[f64], names: impl FnOnce() -> Vec<String>) -> Option<Self> {
        (axis == Axis::Number).then(|| Self {
            numbers: numbers.to_vec(),
            names: names(),
            against: false,
        })
    }
}

/// A step this many times those beside it is a region without data.
const GAP: f64 = 5.0;

/// Where a line between two points would cross angles without data or an excluded region: the
/// index of the point after it.
pub fn breaks(two_theta: &[f64], regions: &[[f64; 2]]) -> Vec<usize> {
    let mut all = gaps(two_theta);
    let after = |[low, _]: &[f64; 2]| two_theta.partition_point(|angle| angle < low);
    let inside = 1..two_theta.len();
    all.extend(regions.iter().map(after).filter(|i| inside.contains(i)));
    all.sort_unstable();
    all.dedup();
    all
}

fn gaps(two_theta: &[f64]) -> Vec<usize> {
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

/// `values` with a break before each of `breaks`.
pub fn broken(values: &[f64], breaks: &[usize]) -> Vec<f64> {
    let mut out = Vec::with_capacity(values.len() + breaks.len());
    let mut from = 0;
    for &at in breaks {
        out.extend(&values[from..at]);
        out.push(f64::NAN);
        from = at;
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

    /// The value that is drawn at `height`.
    pub fn undo(self, height: f64) -> f64 {
        match self {
            Self::Linear => height,
            Self::SquareRoot => height.signum() * height * height,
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

fn closest(angles: &[f64], angle: f64) -> usize {
    match angles.partition_point(|other| *other < angle) {
        0 => 0,
        i if i == angles.len() => i - 1,
        i if angle - angles[i - 1] < angles[i] - angle => i - 1,
        i => i,
    }
}

/// The points between two angles.
pub fn window(two_theta: &[f64], from: f64, to: f64) -> std::ops::Range<usize> {
    let start = two_theta.partition_point(|angle| *angle < from);
    start..two_theta.partition_point(|angle| *angle <= to).max(start)
}

/// The reflection of a list of number `index` in the picture.
pub fn read_reflection(data: &Observed, index: usize) -> String {
    let Some(list) = &data.list else {
        return String::new();
    };
    let mut text = Axis::Number.named(list.numbers[index]);
    if let Some(name) = list.names.get(index) {
        text += &format!(" {name}");
    }
    text += &format!("   observed {:.2}", data.observed[index]);
    if let Some(curves) = &data.calculated {
        let [calculated, difference] = [&curves.calculated, &curves.difference].map(|v| v[index]);
        text += &format!("   calculated {calculated:.2}   difference {difference:+.2}");
    }
    text
}

pub fn nearest(rows: &Rows, two_theta: f64) -> Option<(&MarkRow, &Mark)> {
    let candidates = rows.iter().flat_map(|row| {
        let marks = &row.marks;
        let after = marks.partition_point(|mark| mark.two_theta < two_theta);
        let beside = [after.checked_sub(1), Some(after)];
        let marks = beside.into_iter().flatten().filter_map(|i| marks.get(i));
        marks.map(move |mark| (row, mark))
    });
    candidates.min_by(|(_, a), (_, b)| {
        let far = |mark: &Mark| (mark.two_theta - two_theta).abs();
        far(a).total_cmp(&far(b))
    })
}

/// What the cursor points at, where the spacing is `d`.
pub fn read(data: &Observed, rows: &Rows, d: Option<f64>, two_theta: f64) -> String {
    let mut text = data.axis.named(two_theta);
    if let Some(d) = d {
        text += &format!("   d {d:.5} Å");
    }
    let excluded = data.excluded.holds(two_theta) && !data.excluded.two_theta.is_empty();
    let (angles, observed) = match excluded {
        true => (&data.excluded.two_theta, &data.excluded.observed),
        false => (&data.two_theta, &data.observed),
    };
    let index = closest(angles, two_theta);
    if let Some(observed) = observed.get(index) {
        text += &format!("   observed {observed:.1}");
        if excluded {
            text += " (excluded)";
        } else if let Some(curves) = &data.calculated {
            text += &format!("   calculated {:.1}", curves.calculated[index]);
        }
    }
    if let Some((row, mark)) = nearest(rows, two_theta) {
        let kind = match row.scattering {
            Scattering::Nuclear => "",
            Scattering::Magnetic => "magnetic ",
            Scattering::Satellites => "satellite ",
        };
        let (phase, indices) = (&row.phase, mark.indices());
        text += &format!(
            "   nearest {kind}{phase} {indices} at {}",
            data.axis.place(mark.two_theta)
        );
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;
    use hrpd_mcp::view::Added;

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
    fn a_line_does_not_cross_an_excluded_region() {
        let angles = [1.0, 2.0, 5.0, 6.0, 7.0];
        assert_eq!(breaks(&angles, &[]), [0; 0]);
        assert_eq!(breaks(&angles, &[[3.0, 4.0]]), [2]);
        assert_eq!(breaks(&angles, &[[6.2, 6.4], [0.0, 0.5], [8.0, 9.0]]), [4]);
        assert_eq!(breaks(&angles, &[[3.0, 3.1], [4.0, 4.1]]), [2]);
    }

    #[test]
    fn regions_that_touch_are_drawn_as_one() {
        let regions = [[5.0, 6.0], [1.0, 4.0], [2.0, 3.0], [4.0, 4.5]];
        assert_eq!(joined(&regions), [[1.0, 4.5], [5.0, 6.0]]);
        assert!(joined(&[]).is_empty());
    }

    #[test]
    fn a_drag_marks_the_same_region_in_either_direction() {
        let angles = |from, to| marked(Axis::Angle, from, to);
        assert_eq!(angles(20.12344, 21.0), Some([20.1234, 21.0]));
        assert_eq!(angles(21.0, 20.12344), Some([20.1234, 21.0]));
        assert_eq!(angles(20.0, 20.00001), None);
        let times = marked(Axis::Time, 9000.0, 8000.12344);
        assert_eq!(times, Some([8000.12, 9000.0]));
        let energies = marked(Axis::Energy, 41.5, 40.12344);
        assert_eq!(energies, Some([40.1234, 41.5]));
    }

    #[test]
    fn the_cursor_reads_an_excluded_point_as_such() {
        let data = Observed {
            axis: Axis::Angle,
            two_theta: vec![1.0, 4.0],
            observed: vec![10.0, 40.0],
            calculated: Some(Calculated {
                calculated: vec![11.0, 41.0],
                background: vec![0.0; 2],
                difference: vec![-1.0; 2],
            }),
            excluded: Excluded {
                two_theta: vec![2.0, 3.0],
                observed: vec![20.0, 30.0],
                regions: vec![[1.5, 3.5]],
            },
            list: None,
        };
        let read = |angle| read(&data, &Vec::new(), None, angle);
        assert!(
            read(2.9).ends_with("observed 30.0 (excluded)"),
            "{}",
            read(2.9)
        );
        assert!(read(3.6).ends_with("observed 40.0   calculated 41.0"));
    }

    #[test]
    fn a_list_stands_at_its_calculated_intensities() {
        let data = Observed {
            axis: Axis::Number,
            two_theta: vec![1.0, 2.0, 5.0],
            observed: vec![90.0, 12.0, 26.0],
            calculated: Some(Calculated {
                calculated: vec![100.0, 9.0, 25.0],
                background: vec![0.0; 3],
                difference: vec![-10.0, 3.0, 1.0],
            }),
            excluded: Excluded::default(),
            list: List::of(Axis::Number, &[1.0, 2.0, 5.0], || {
                ["(1 0 0)", "(1 1 0)", "(2 0 0)"].map(String::from).to_vec()
            }),
        };
        assert_eq!(data.place_of(2.0, 2.0), (2.0, 2.0));
        let data = data.against(Scale::SquareRoot);
        assert_eq!(data.two_theta, [3.0, 5.0, 10.0]);
        assert_eq!(data.observed, [12.0, 26.0, 90.0]);
        assert_eq!(
            read_reflection(&data, 1),
            "reflection 5 (2 0 0)   observed 26.00   calculated 25.00   difference +1.00"
        );
        let (from, to) = data.place_of(5.0, 5.0);
        assert!((from - 4.65).abs() < 1.0e-9 && (to - 5.35).abs() < 1.0e-9);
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
            added: Added::Nothing,
            d: 1.0,
        };
        let row = |phase: &str, scattering, marks| MarkRow {
            phase: phase.to_owned(),
            scattering,
            marks,
        };
        let mut satellite = mark(30.0, 0);
        satellite.added = Added::Wave(1);
        let rows = vec![
            row("a", Scattering::Nuclear, vec![mark(10.0, 1), mark(20.0, 2)]),
            row("b", Scattering::Nuclear, vec![mark(14.0, 3)]),
            row("c", Scattering::Nuclear, Vec::new()),
            row("a", Scattering::Magnetic, vec![satellite]),
        ];
        for (at, phase, h) in [
            (0.0, "a", 1),
            (13.0, "b", 3),
            (17.5, "a", 2),
            (90.0, "a", 0),
        ] {
            let (found, mark) = nearest(&rows, at).unwrap();
            assert_eq!((&*found.phase, mark.hkl[0]), (phase, h), "{at}");
        }
        let text = |angle| read(&Observed::default(), &rows, None, angle);
        assert!(text(29.0).ends_with("nearest magnetic a (0 0 0) + k2 at 30.0000°"));
        assert!(text(19.0).ends_with("nearest a (2 0 0) at 20.0000°"));
        assert!(nearest(&Vec::new(), 1.0).is_none());
        let times = Observed {
            axis: Axis::Time,
            ..Observed::default()
        };
        assert_eq!(
            read(&times, &rows, Some(1.5), 19.0),
            "time 19.00 µs   d 1.50000 Å   nearest a (2 0 0) at 20.00 µs"
        );
        let energies = Observed {
            axis: Axis::Energy,
            ..Observed::default()
        };
        assert_eq!(
            read(&energies, &rows, Some(1.5), 19.0),
            "energy 19.0000 keV   d 1.50000 Å   nearest a (2 0 0) at 20.0000 keV"
        );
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
