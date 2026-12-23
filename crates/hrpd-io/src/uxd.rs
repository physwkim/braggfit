//! The `.uxd` text files of a laboratory diffractometer.

use std::collections::BTreeMap;

use crate::{Pattern, PatternError};

/// Why a line cannot be read.
#[derive(Clone, Debug, PartialEq, thiserror::Error)]
#[error("line {line}: {item}: {reason}")]
pub struct UxdError {
    pub line: usize,
    pub item: String,
    pub reason: String,
}

impl UxdError {
    fn new(line: usize, item: impl Into<String>, reason: impl Into<String>) -> Self {
        Self {
            line,
            item: item.into(),
            reason: reason.into(),
        }
    }
}

/// All scans of a file as one.
#[derive(Clone, Debug, PartialEq)]
pub struct Uxd {
    pub pattern: Pattern,
    /// How scans were put together, if they were.
    pub remark: Option<String>,
}

fn numbers(text: &str) -> Vec<f64> {
    (text.split([' ', '\t', ',']).filter(|word| !word.is_empty()))
        .map_while(|word| word.parse().ok().filter(|v: &f64| v.is_finite()))
        .collect()
}

struct Point {
    two_theta: f64,
    counts: f64,
    /// Seconds.
    time: Option<f64>,
}

struct Scan {
    line: usize,
    drive: Option<String>,
    is_rate: bool,
    points: Vec<Point>,
}

/// The settings of a scan, which stay for the next one until it gives them again.
#[derive(Default)]
struct Header {
    start: Option<f64>,
    step: Option<f64>,
    time: Option<f64>,
    drive: Option<String>,
}

impl Header {
    fn take(&mut self, line: usize, key: &str, value: &str) -> Result<(), UxdError> {
        let place = match key {
            "_START" | "_2THETA" => &mut self.start,
            "_STEPSIZE" => &mut self.step,
            "_STEPTIME" => &mut self.time,
            "_DRIVE" => {
                self.drive = Some(value.trim_matches('\'').to_uppercase());
                return Ok(());
            }
            _ => return Ok(()),
        };
        let Some(number) = numbers(value).first().copied() else {
            return Err(UxdError::new(
                line,
                key,
                format!("{value:?} is not a number"),
            ));
        };
        *place = Some(number);
        Ok(())
    }

    fn time(&self) -> Option<f64> {
        self.time.filter(|time| *time > 0.0)
    }

    fn scan(&self, line: usize, kind: &str, values: &[f64]) -> Result<Scan, UxdError> {
        let missing = |key: &str| UxdError::new(line, kind, format!("needs {key} before it"));
        let width = match kind {
            "_COUNTS" | "_CPS" => 1,
            "_2THETACOUNTS" | "_2THETACPS" => 2,
            "_2THETACOUNTSTIME" => 3,
            _ => {
                return Err(UxdError::new(
                    line,
                    kind,
                    "this kind of data is not supported",
                ));
            }
        };
        if values.is_empty() || !values.len().is_multiple_of(width) {
            let reason = format!("{} numbers do not make points of {width}", values.len());
            return Err(UxdError::new(line, kind, reason));
        }
        let is_rate = kind.ends_with("CPS");
        let rows = values.chunks_exact(width);
        let points = match width {
            1 => {
                let start = self.start.ok_or_else(|| missing("_START"))?;
                let step = (self.step.filter(|s| *s > 0.0)).ok_or_else(|| missing("_STEPSIZE"))?;
                rows.enumerate()
                    .map(|(i, row)| Point {
                        two_theta: start + step * i as f64,
                        counts: row[0],
                        time: self.time(),
                    })
                    .collect()
            }
            _ => rows
                .map(|row| Point {
                    two_theta: row[0],
                    counts: row[1],
                    time: (row.get(2).copied()).or(self.time()),
                })
                .collect(),
        };
        let mut scan = Scan {
            line,
            drive: self.drive.clone(),
            is_rate,
            points,
        };
        if kind == "_2THETACPS" {
            scan.count().ok_or_else(|| missing("_STEPTIME"))?;
        }
        Ok(scan)
    }
}

impl Scan {
    /// Turns counts per second into counts. `None` when there is a point without a time.
    fn count(&mut self) -> Option<()> {
        for point in &mut self.points {
            let time = point.time.filter(|time| *time > 0.0)?;
            if self.is_rate {
                point.counts *= time;
            }
        }
        self.is_rate = false;
        Some(())
    }
}

fn scans(text: &str) -> Result<Vec<Scan>, UxdError> {
    let mut header = Header::default();
    let mut scans = Vec::new();
    let mut open: Option<(usize, String, Vec<f64>)> = None;
    for (number, line) in (1..).zip(text.lines()) {
        let line = line.split(';').next().unwrap_or_default().trim();
        if line.is_empty() {
            continue;
        }
        if !line.starts_with('_') {
            let Some((_, _, values)) = &mut open else {
                let reason = "is neither a comment nor a keyword, and no data have begun";
                return Err(UxdError::new(number, "line", reason));
            };
            let found = numbers(line);
            if found.len()
                != line
                    .split([' ', '\t', ','])
                    .filter(|w| !w.is_empty())
                    .count()
            {
                return Err(UxdError::new(
                    number,
                    "data",
                    "has something else than numbers",
                ));
            }
            values.extend(found);
            continue;
        }
        if let Some((line, kind, values)) = open.take() {
            scans.push(header.scan(line, &kind, &values)?);
        }
        match line.split_once('=') {
            Some((key, value)) => {
                header.take(number, &key.trim().to_uppercase(), value.trim())?;
            }
            None => open = Some((number, line.to_uppercase(), Vec::new())),
        }
    }
    if let Some((line, kind, values)) = open {
        scans.push(header.scan(line, &kind, &values)?);
    }
    Ok(scans)
}

/// Whether `text` begins as these files do, with a comment or a keyword.
pub(crate) fn is_uxd(text: &str) -> bool {
    let mut lines = text.lines().map(str::trim);
    lines
        .find(|line| !line.is_empty() && !line.starts_with(';'))
        .is_some_and(|line| line.starts_with('_'))
}

impl Uxd {
    /// Each scan isbrought from its counting time to the mean of all points.
    pub fn parse(text: &str) -> Result<Self, UxdError> {
        let mut scans = scans(text)?;
        let Some(first) = scans.first() else {
            return Err(UxdError::new(1, "data", "the file has no scan"));
        };
        if let Some(other) = scans.iter().find(|scan| scan.drive != first.drive) {
            let name = |scan: &Scan| scan.drive.clone().unwrap_or("nothing".into());
            let reason = format!("{} was driven, and {} before", name(other), name(first));
            return Err(UxdError::new(other.line, "_DRIVE", reason));
        }
        let count = scans.len();
        let is_constant = |scan: &Scan| scan.points.iter().all(|p| p.time == scan.points[0].time);
        if let [scan] = &scans[..]
            && is_constant(scan)
        {
            let sigma = match scan.points[0].time {
                Some(time) if scan.is_rate => Some(
                    scan.points
                        .iter()
                        .map(|p| (p.counts * time).max(1.0).sqrt() / time)
                        .collect(),
                ),
                _ => None,
            };
            return Ok(Self {
                pattern: Pattern {
                    two_theta: scan.points.iter().map(|p| p.two_theta).collect(),
                    intensity: scan.points.iter().map(|p| p.counts).collect(),
                    sigma,
                },
                remark: None,
            });
        }
        let mut sums: BTreeMap<i64, Point> = BTreeMap::new();
        let mut times = Vec::new();
        for scan in &mut scans {
            if scan.count().is_none() {
                let reason =
                    "scans are put together by their counting times, and this one has none";
                return Err(UxdError::new(scan.line, "_STEPTIME", reason));
            }
            for point in &scan.points {
                times.extend(point.time);
                // Angles equal but for the rounding of start + i·step.
                let sum = (sums.entry((point.two_theta * 1.0e5).round() as i64)).or_insert(Point {
                    two_theta: point.two_theta,
                    counts: 0.0,
                    time: Some(0.0),
                });
                sum.counts += point.counts;
                sum.time = sum.time.zip(point.time).map(|(a, b)| a + b);
            }
        }
        let mean = times.iter().sum::<f64>() / times.len() as f64;
        let remark = format!(
            "the points of the file (scans: {count}) are brought to the mean counting time, {mean:.4} s"
        );
        let mut two_theta = Vec::with_capacity(sums.len());
        let mut intensity = Vec::with_capacity(sums.len());
        let mut sigma = Vec::with_capacity(sums.len());
        for point in sums.into_values() {
            let factor = mean / point.time.unwrap_or(mean);
            two_theta.push(point.two_theta);
            intensity.push(point.counts * factor);
            sigma.push(point.counts.max(1.0).sqrt() * factor);
        }
        Ok(Self {
            pattern: Pattern {
                two_theta,
                intensity,
                sigma: Some(sigma),
            },
            remark: Some(remark),
        })
    }

    /// The pattern alone, for those who need its points in order.
    pub(crate) fn pattern(text: &str) -> Result<Pattern, PatternError> {
        let read = Self::parse(text).map_err(|error| PatternError::Content(error.to_string()))?;
        let pattern = read.pattern;
        if pattern.two_theta.len() < 2 {
            return Err(PatternError::TooShort);
        }
        if pattern.two_theta.windows(2).any(|pair| pair[1] <= pair[0]) {
            let reason = "the angles of the scan are not strictly increasing";
            return Err(PatternError::Content(reason.into()));
        }
        Ok(pattern)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TWO: &str = "; made up\n_FILEVERSION=2\n_DRIVE='COUPLED'\n_STEPTIME=1.0\n_STEPSIZE=0.5\n\
                       _START=10.0\n_COUNTS\n100 200 300\n_STEPTIME=3.0\n_START=11.0\n_COUNTS\n\
                       900 1600\n";

    #[test]
    fn a_pattern_puts_the_scans_together_by_their_counting_times() {
        let pattern = Pattern::parse(TWO).unwrap();
        assert_eq!(pattern.two_theta, [10.0, 10.5, 11.0, 11.5]);
        // The mean time of the five points is 1.8 s; that at 11 degrees was counted for 4 s.
        let expected = [180.0, 360.0, 1200.0 * 1.8 / 4.0, 1600.0 * 1.8 / 3.0];
        let sigma = pattern.sigma.unwrap();
        for (found, expected) in pattern.intensity.iter().zip(expected) {
            assert!((found - expected).abs() < 1e-9);
        }
        assert!((sigma[2] - 1200.0_f64.sqrt() * 1.8 / 4.0).abs() < 1e-9);
    }

    #[test]
    fn a_pattern_says_where_a_scan_cannot_be_read() {
        let message = |text: &str| Pattern::parse(text).unwrap_err().to_string();
        let timeless = TWO
            .replace("_STEPTIME=1.0\n", "")
            .replace("_STEPTIME=3.0\n", "");
        assert!(message(&timeless).starts_with("line 6: _STEPTIME"));
        assert!(message("_2THETACOUNTS\n10 1\n9 1\n").contains("strictly increasing"));
        assert!(message("; nothing\n_START=1\n").contains("no scan"));
    }
}
