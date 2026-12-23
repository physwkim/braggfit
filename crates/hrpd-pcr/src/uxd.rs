//! The `.uxd` text files of a laboratory diffractometer.

use std::collections::BTreeMap;

use crate::data::{Data, numbers};
use crate::text::Issue;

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
    fn take(&mut self, line: usize, key: &str, value: &str) -> Result<(), Issue> {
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
            return Err(Issue::new(line, key, format!("{value:?} is not a number")));
        };
        *place = Some(number);
        Ok(())
    }

    fn time(&self) -> Option<f64> {
        self.time.filter(|time| *time > 0.0)
    }

    fn scan(&self, line: usize, kind: &str, values: &[f64]) -> Result<Scan, Issue> {
        let missing = |key: &str| Issue::new(line, kind, format!("needs {key} before it"));
        let width = match kind {
            "_COUNTS" | "_CPS" => 1,
            "_2THETACOUNTS" | "_2THETACPS" => 2,
            "_2THETACOUNTSTIME" => 3,
            _ => return Err(Issue::new(line, kind, "this kind of data is not supported")),
        };
        if values.is_empty() || !values.len().is_multiple_of(width) {
            let reason = format!("{} numbers do not make points of {width}", values.len());
            return Err(Issue::new(line, kind, reason));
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

fn scans(text: &str) -> Result<Vec<Scan>, Issue> {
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
                return Err(Issue::new(number, "line", reason));
            };
            let found = numbers(line);
            if found.len()
                != line
                    .split([' ', '\t', ','])
                    .filter(|w| !w.is_empty())
                    .count()
            {
                return Err(Issue::new(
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

/// All scans of the file as one, each brought from its counting time to the mean of all points.
pub(crate) fn parse(text: &str) -> Result<Data, Issue> {
    let mut scans = scans(text)?;
    let Some(first) = scans.first() else {
        return Err(Issue::new(1, "data", "the file has no scan"));
    };
    if let Some(other) = scans.iter().find(|scan| scan.drive != first.drive) {
        let name = |scan: &Scan| scan.drive.clone().unwrap_or("nothing".into());
        let reason = format!("{} was driven, and {} before", name(other), name(first));
        return Err(Issue::new(other.line, "_DRIVE", reason));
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
        return Ok(Data {
            two_theta: scan.points.iter().map(|p| p.two_theta).collect(),
            intensity: scan.points.iter().map(|p| p.counts).collect(),
            sigma,
            ..Data::default()
        });
    }
    let mut sums: BTreeMap<i64, Point> = BTreeMap::new();
    let mut times = Vec::new();
    for scan in &mut scans {
        if scan.count().is_none() {
            let reason = "scans are put together by their counting times, and this one has none";
            return Err(Issue::new(scan.line, "_STEPTIME", reason));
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
    let mut data = Data {
        remarks: vec![format!(
            "the points of the file (scans: {count}) are brought to the mean counting time, {mean:.4} s"
        )],
        ..Data::default()
    };
    let mut sigma = Vec::with_capacity(sums.len());
    for point in sums.into_values() {
        let factor = mean / point.time.unwrap_or(mean);
        data.two_theta.push(point.two_theta);
        data.intensity.push(point.counts * factor);
        sigma.push(point.counts.max(1.0).sqrt() * factor);
    }
    data.sigma = Some(sigma);
    Ok(data)
}
