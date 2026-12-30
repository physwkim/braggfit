//! The files of PANalytical and Philips diffractometers: `.xrdml`, `.udf` and `.csv`.

use roxmltree::{Document, Node};

use crate::io::unreadable::numbers;
use crate::io::uxd::Point;
use crate::io::{Measurement, Pattern, Unreadable, Uxd};

/// Whether `text` is one of these files.
pub(crate) fn is_one(text: &str) -> bool {
    text.contains("<xrdMeasurement")
        || text.contains("[Scan points]")
        || (text.lines()).any(|line| {
            line.split(',')
                .next()
                .is_some_and(|w| w.trim() == "RawScan")
        })
}

/// The kind is told by what stands in the file, not by its name.
pub fn parse(text: &str) -> Result<Measurement, Unreadable> {
    let data = if text
        .trim_start_matches('\u{feff}')
        .trim_start()
        .starts_with('<')
    {
        measurements(text)?
    } else if text.contains("[Scan points]") {
        table(text)?
    } else {
        list(text)?
    };
    match data.pattern.intensity.len() {
        0 => Err(Unreadable::new(1, "data", "no intensities")),
        _ => Ok(data),
    }
}

fn angles(first: f64, step: f64, count: usize) -> Vec<f64> {
    (0..count).map(|i| first + step * i as f64).collect()
}

fn at(node: &Node, reason: impl Into<String>) -> Unreadable {
    let line = node.document().text_pos_at(node.range().start).row;
    Unreadable::new(line as usize, node.tag_name().name(), reason)
}

fn inner<'a, 'b>(node: &Node<'a, 'b>, name: &str) -> Option<Node<'a, 'b>> {
    let mut within = node.descendants();
    within.find(|n| n.tag_name().name() == name)
}

fn values(node: &Node) -> Result<Vec<f64>, Unreadable> {
    let words = node.text().unwrap_or_default().split_whitespace();
    let read = words.map(|word| {
        let value = word.parse().ok().filter(|v: &f64| v.is_finite());
        value.ok_or_else(|| at(node, format!("{word:?} is not a number")))
    });
    read.collect()
}

fn added(scans: &[(Node, Pattern)]) -> Result<Measurement, Unreadable> {
    let Some(((_, first), others)) = scans.split_first() else {
        return Ok(Measurement::of(Vec::new(), Vec::new()));
    };
    let is_first = |own: &Pattern| {
        first.two_theta.len() == own.two_theta.len()
            && (first.two_theta.iter().zip(&own.two_theta)).all(|(a, b)| (a - b).abs() < 1.0e-4)
    };
    let Some((other, _)) = others.iter().find(|(_, own)| !is_first(own)) else {
        let mut data = Measurement::of(first.two_theta.clone(), first.intensity.clone());
        for (_, own) in others {
            for (sum, y) in data.pattern.intensity.iter_mut().zip(&own.intensity) {
                *sum += y;
            }
        }
        if !others.is_empty() {
            data.remarks
                .push(format!("the sum of {} scans", scans.len()));
        }
        return Ok(data);
    };
    let mut points = Vec::new();
    for (node, own) in scans {
        let time = inner(node, "commonCountingTime").map(|time| values(&time));
        let time = time.transpose()?.and_then(|own| own.first().copied());
        let time = time.filter(|time| *time > 0.0).ok_or_else(|| {
            let reason = "is at other angles than the first one, and scans over different points \
                          are put together by the counting time of each, which is missing";
            at(other, reason)
        })?;
        points.extend(
            own.two_theta
                .iter()
                .zip(&own.intensity)
                .map(|(x, y)| Point {
                    two_theta: *x,
                    counts: *y,
                    time: Some(time),
                }),
        );
    }
    let Uxd { pattern, remark } = Uxd::together(points, scans.len());
    Ok(Measurement {
        pattern,
        remarks: remark.into_iter().collect(),
    })
}

/// The scans of the first measurement, one on top of the other.
fn measurements(text: &str) -> Result<Measurement, Unreadable> {
    let document = Document::parse(text)
        .map_err(|error| Unreadable::new(error.pos().row as usize, "XML", error.to_string()))?;
    let root = document.root_element();
    let mut all = (root.descendants()).filter(|n| n.tag_name().name() == "xrdMeasurement");
    let first = all.next().ok_or_else(|| at(&root, "no xrdMeasurement"))?;
    let others = all.count();
    let scans = first
        .descendants()
        .filter(|n| n.tag_name().name() == "scan");
    let mut all = Vec::new();
    let mut is_attenuated = false;
    for scan in scans {
        is_attenuated |= inner(&scan, "beamAttenuationFactors")
            .map(|node| values(&node))
            .transpose()?
            .is_some_and(|factors| factors.iter().any(|f| *f != 1.0));
        all.push((scan, one_scan(&scan)?));
    }
    let mut data = added(&all)?;
    if others > 0 {
        let remark = format!("the first measurement of the file; {others} more are left out");
        data.remarks.push(remark);
    }
    if is_attenuated {
        let remark = "the factors of the beam attenuator in the file are not applied, as in the \
                      program";
        data.remarks.push(remark.into());
    }
    Ok(data)
}

fn one_scan(scan: &Node) -> Result<Pattern, Unreadable> {
    let counts = inner(scan, "intensities").or_else(|| inner(scan, "counts"));
    let counts = counts.ok_or_else(|| at(scan, "has no intensities"))?;
    if let Some(unit) = counts.attribute("unit").filter(|unit| *unit != "counts") {
        return Err(at(&counts, format!("are in {unit}, not in counts")));
    }
    let intensity = values(&counts)?;
    let mut positions = (scan.descendants()).filter(|n| n.tag_name().name() == "positions");
    let positions = positions
        .find(|n| n.attribute("axis") == Some("2Theta"))
        .ok_or_else(|| at(scan, "has no positions of 2Theta"))?;
    let number = |name: &str| -> Result<f64, Unreadable> {
        let node = inner(&positions, name);
        let node = node.ok_or_else(|| at(&positions, format!("without {name}")))?;
        let value = values(&node)?.first().copied();
        value.ok_or_else(|| at(&node, "is empty"))
    };
    let two_theta = match inner(&positions, "listPositions") {
        Some(node) => values(&node)?,
        None => {
            let (first, last) = (number("startPosition")?, number("endPosition")?);
            let steps = intensity.len().saturating_sub(1).max(1);
            angles(first, (last - first) / steps as f64, intensity.len())
        }
    };
    if two_theta.len() != intensity.len() {
        let reason = format!("{} for {} angles", intensity.len(), two_theta.len());
        return Err(at(&counts, reason));
    }
    if two_theta.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err(at(&positions, "do not rise"));
    }
    Ok(Pattern {
        two_theta,
        intensity,
        sigma: None,
    })
}

/// Angle and intensity after the line `[Scan points]` and the names of the columns.
fn table(text: &str) -> Result<Measurement, Unreadable> {
    let (mut two_theta, mut intensities) = (Vec::new(), Vec::new());
    let lines = (1..).zip(text.lines());
    let mut rows = lines.skip_while(|(_, line)| !line.starts_with("[Scan points]"));
    let names = rows.nth(1);
    if let Some((number, names)) = names
        && !names.replace(' ', "").starts_with("Angle,Intensity")
    {
        let reason = format!("{names:?} are not Angle,Intensity");
        return Err(Unreadable::new(number, "columns", reason));
    }
    for (number, line) in rows.filter(|(_, line)| !line.trim().is_empty()) {
        let [angle, intensity, ..] = numbers(line)[..] else {
            let reason = format!("{line:?} is not an angle and an intensity");
            return Err(Unreadable::new(number, "point", reason));
        };
        if two_theta.last().is_some_and(|last| *last >= angle) {
            return Err(Unreadable::new(number, "Angle", "does not rise"));
        }
        two_theta.push(angle);
        intensities.push(intensity);
    }
    Ok(Measurement::of(two_theta, intensities))
}

/// Lines `name, value, … /`, and the counts from the line behind `RawScan` to a `/`.
fn list(text: &str) -> Result<Measurement, Unreadable> {
    let mut lines = (1..).zip(text.lines());
    let (mut range, mut step) = (None, None);
    let mut is_there = false;
    for (_, line) in lines.by_ref() {
        let (name, rest) = line.split_once(',').unwrap_or((line, ""));
        match name.trim() {
            "DataAngleRange" => range = numbers(rest).first().copied(),
            "ScanStepSize" => step = numbers(rest).first().copied(),
            "RawScan" => {
                is_there = true;
                break;
            }
            _ => {}
        }
    }
    if !is_there {
        let reason = "neither .xrdml, nor .udf with RawScan, nor .csv with [Scan points]";
        return Err(Unreadable::new(1, "Ins", reason));
    }
    let (Some(first), Some(step)) = (range, step.filter(|step| *step > 0.0)) else {
        let reason = "DataAngleRange or ScanStepSize is missing";
        return Err(Unreadable::new(1, "RawScan", reason));
    };
    let mut intensity = Vec::new();
    for (number, line) in lines {
        let (counts, end) = line
            .split_once('/')
            .map_or((line, false), |(c, _)| (c, true));
        for word in counts.split([',', ' ', '\t']).filter(|w| !w.is_empty()) {
            let value: Option<f64> = word.parse().ok().filter(|v: &f64| v.is_finite());
            let reason = format!("{word:?} is not a number");
            intensity.push(value.ok_or_else(|| Unreadable::new(number, "RawScan", reason))?);
        }
        if end {
            break;
        }
    }
    Ok(Measurement::of(
        angles(first, step, intensity.len()),
        intensity,
    ))
}
