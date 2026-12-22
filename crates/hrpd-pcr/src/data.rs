//! The data files a control file goes with.

use std::fmt::Write;

use crate::text::Issue;

/// An observed pattern.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Data {
    pub two_theta: Vec<f64>,
    pub intensity: Vec<f64>,
    /// Standard uncertainties, when the file has them.
    pub sigma: Option<Vec<f64>>,
}

/// Lines of a header the program skips at most.
const HEADER: usize = 7;
/// Lines it always skips before two or three columns.
const COLUMNS_HEADER: usize = 6;
/// A step no scan has; it bounds what a corrupted header can ask for.
const MOST_POINTS: f64 = 1.0e7;

type Numbered<'a> = (usize, &'a str);

fn numbers(text: &str) -> Vec<f64> {
    (text.split([' ', '\t', ',']).filter(|word| !word.is_empty()))
        .map_while(|word| word.parse().ok().filter(|v: &f64| v.is_finite()))
        .collect()
}

/// First angle, step and number of points of `Ti step Tf`.
fn grid(text: &str) -> Option<(f64, f64, usize)> {
    let &[first, step, last, ..] = numbers(text).as_slice() else {
        return None;
    };
    let count = (last - first) / step + 1.5;
    (step > 0.0 && (4.0..MOST_POINTS).contains(&count)).then_some((first, step, count as usize))
}

impl Data {
    /// `ins` is the format as the control file numbers it. An issue names a line of `text`.
    pub fn parse(text: &str, ins: i32) -> Result<Self, Issue> {
        let lines: Vec<Numbered> = (1..).zip(text.lines()).collect();
        match ins {
            0 => stepped(&lines, 1),
            4 | -4 => stepped(&lines, 2),
            10 => headed_columns(&lines),
            _ => Err(Issue::new(
                1,
                "Ins",
                format!("{ins}: this data format is not supported"),
            )),
        }
    }

    /// A measured background: the first angle, the step and the last one before the heights, or a
    /// comment before pairs of angle and height.
    pub fn parse_background(text: &str) -> Result<Self, Issue> {
        let lines: Vec<Numbered> = (1..).zip(text.lines()).collect();
        if let Some(first) = lines.first()
            && grid(first.1).is_some()
            && let Ok(data) = stepped(&lines, 1)
        {
            return Ok(data);
        }
        columns(lines.get(1..).unwrap_or_default(), [1.0, 1.0])
    }

    /// Columns of 2θ, intensity and σ if there is one.
    pub(crate) fn text(&self) -> String {
        let mut text = String::new();
        for (i, (x, y)) in self.two_theta.iter().zip(&self.intensity).enumerate() {
            // The angles of a step scan are sums, whose last digits mean nothing.
            write!(text, "{x:.6} {y:?}").expect("a String takes all");
            if let Some(sigma) = &self.sigma {
                write!(text, " {:?}", sigma[i]).expect("a String takes all");
            }
            text.push('\n');
        }
        text
    }

    /// Zero intensity from `min` to `max`, for a calculation without data.
    #[must_use]
    pub(crate) fn blank(min: f64, step: f64, max: f64) -> Option<Self> {
        let (first, step, count) = grid(&format!("{min} {step} {max}"))?;
        Some(Self {
            two_theta: (0..count).map(|i| first + step * i as f64).collect(),
            intensity: vec![0.0; count],
            sigma: None,
        })
    }

    /// The points whose index and angle `keep` holds for.
    pub(crate) fn only(&self, keep: impl Fn(usize, f64) -> bool) -> Self {
        let kept: Vec<usize> = (0..self.two_theta.len())
            .filter(|&i| keep(i, self.two_theta[i]))
            .collect();
        let pick = |values: &Vec<f64>| kept.iter().map(|&i| values[i]).collect();
        Self {
            two_theta: pick(&self.two_theta),
            intensity: pick(&self.intensity),
            sigma: self.sigma.as_ref().map(pick),
        }
    }
}

/// `Ti step Tf` and then the intensities, or with `rows` = 2 rows of ten intensities and rows of
/// their uncertainties in turn.
fn stepped(lines: &[Numbered], rows: usize) -> Result<Data, Issue> {
    let found = (lines.iter().take(HEADER).enumerate())
        .find_map(|(i, (number, text))| Some((i, *number, grid(text)?)));
    let Some((header, number, (first, step, count))) = found else {
        let reason = format!("no line of first angle, step and last angle in the first {HEADER}");
        return Err(Issue::new(1, "header", reason));
    };
    let mut columns = vec![Vec::new(); rows];
    let filled = (lines[header + 1..].iter()).filter(|(_, text)| !text.trim().is_empty());
    for (i, (number, text)) in filled.enumerate() {
        let column = &mut columns[i % rows];
        if column.len() >= count {
            break;
        }
        let words = text
            .split([' ', '\t', ','])
            .filter(|w| !w.is_empty())
            .count();
        let read = numbers(text);
        if read.len() < words {
            return Err(Issue::new(
                *number,
                "intensity",
                format!("{text:?} is not all numbers"),
            ));
        }
        column.extend(read);
    }
    for column in &mut columns {
        if column.len() < count {
            let reason = format!("{} values follow where it announces {count}", column.len());
            return Err(Issue::new(number, "header", reason));
        }
        column.truncate(count);
    }
    let sigma = (rows == 2).then(|| columns.pop().expect("two columns"));
    Ok(Data {
        two_theta: (0..count).map(|i| first + step * i as f64).collect(),
        intensity: columns.pop().expect("one column"),
        sigma,
    })
}

/// 2θ, intensity and perhaps σ after six lines, which with `XYDATA` may hold factors.
fn headed_columns(lines: &[Numbered]) -> Result<Data, Issue> {
    let (header, body) = lines.split_at(COLUMNS_HEADER.min(lines.len()));
    let mut factors = [1.0, 1.0];
    if header
        .first()
        .is_some_and(|(_, t)| t.trim_start().starts_with("XYDATA"))
    {
        for (number, text) in header {
            let Some(rest) = text.trim_start().strip_prefix("INTER") else {
                continue;
            };
            if let [x, y, interpolate, ..] = numbers(rest)[..] {
                if interpolate == 1.0 {
                    let reason = "data to be interpolated to a constant step are not supported";
                    return Err(Issue::new(*number, "Interpol", reason));
                }
                factors = [x, y].map(|f| if f == 0.0 { 1.0 } else { f });
            }
        }
    }
    columns(body, factors)
}

fn columns(body: &[Numbered], factors: [f64; 2]) -> Result<Data, Issue> {
    let mut data = Data::default();
    let mut sigma = Vec::new();
    for (number, text) in body {
        if text.trim().is_empty() || text.starts_with(['!', '#']) {
            continue;
        }
        let row = numbers(text);
        let [x, y, ..] = row[..] else {
            return Err(Issue::new(
                *number,
                "point",
                format!("{text:?} is not 2θ and intensity"),
            ));
        };
        let x = x * factors[0];
        if let Some(before) = data.two_theta.last().filter(|&&before| x <= before) {
            let reason = format!("{x} does not come after {before}");
            return Err(Issue::new(*number, "2θ", reason));
        }
        if sigma.len()
            != if row.len() > 2 {
                data.two_theta.len()
            } else {
                0
            }
        {
            let reason = "only some of the points have an uncertainty";
            return Err(Issue::new(*number, "σ", reason));
        }
        data.two_theta.push(x);
        data.intensity.push(y * factors[1]);
        sigma.extend(row.get(2).map(|s| s * factors[1]));
    }
    data.sigma = (!sigma.is_empty()).then_some(sigma);
    Ok(data)
}
