//! The files of PANalytical and Philips diffractometers: `.xrdml`, `.udf` and `.csv`.

use roxmltree::{Document, Node};

use crate::data::{Data, angles, numbers};
use crate::text::Issue;

/// `Ins` = 13. The program goes by the extension of the name, which is not known here.
pub fn parse(text: &str) -> Result<Data, Issue> {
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
    match data.intensity.len() {
        0 => Err(Issue::new(1, "data", "no intensities")),
        _ => Ok(data),
    }
}

fn at(node: &Node, reason: impl Into<String>) -> Issue {
    let line = node.document().text_pos_at(node.range().start).row;
    Issue::new(line as usize, node.tag_name().name(), reason)
}

fn inner<'a, 'b>(node: &Node<'a, 'b>, name: &str) -> Option<Node<'a, 'b>> {
    let mut within = node.descendants();
    within.find(|n| n.tag_name().name() == name)
}

fn values(node: &Node) -> Result<Vec<f64>, Issue> {
    let words = node.text().unwrap_or_default().split_whitespace();
    let read = words.map(|word| {
        let value = word.parse().ok().filter(|v: &f64| v.is_finite());
        value.ok_or_else(|| at(node, format!("{word:?} is not a number")))
    });
    read.collect()
}

/// The scans of the first measurement, one on top of the other.
fn measurements(text: &str) -> Result<Data, Issue> {
    let document = Document::parse(text)
        .map_err(|error| Issue::new(error.pos().row as usize, "XML", error.to_string()))?;
    let root = document.root_element();
    let mut all = (root.descendants()).filter(|n| n.tag_name().name() == "xrdMeasurement");
    let first = all.next().ok_or_else(|| at(&root, "no xrdMeasurement"))?;
    let others = all.count();
    let scans = first
        .descendants()
        .filter(|n| n.tag_name().name() == "scan");
    let mut data = Data::default();
    let mut count = 0;
    let mut is_attenuated = false;
    for scan in scans {
        let own = one_scan(&scan)?;
        is_attenuated |= inner(&scan, "beamAttenuationFactors")
            .map(|node| values(&node))
            .transpose()?
            .is_some_and(|factors| factors.iter().any(|f| *f != 1.0));
        count += 1;
        if count == 1 {
            data = own;
            continue;
        }
        let is_same = data.two_theta.len() == own.two_theta.len()
            && (data.two_theta.iter().zip(&own.two_theta)).all(|(a, b)| (a - b).abs() < 1.0e-4);
        if !is_same {
            let reason = "is at other angles than the first one, and only scans over the same \
                          points are added up";
            return Err(at(&scan, reason));
        }
        for (sum, y) in data.intensity.iter_mut().zip(&own.intensity) {
            *sum += y;
        }
    }
    if count > 1 {
        data.remarks.push(format!("the sum of {count} scans"));
    }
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

fn one_scan(scan: &Node) -> Result<Data, Issue> {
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
    let number = |name: &str| -> Result<f64, Issue> {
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
    Ok(Data {
        two_theta,
        intensity,
        ..Data::default()
    })
}

/// Angle and intensity after the line `[Scan points]` and the names of the columns.
fn table(text: &str) -> Result<Data, Issue> {
    let mut data = Data::default();
    let lines = (1..).zip(text.lines());
    let mut rows = lines.skip_while(|(_, line)| !line.starts_with("[Scan points]"));
    let names = rows.nth(1);
    if let Some((number, names)) = names
        && !names.replace(' ', "").starts_with("Angle,Intensity")
    {
        let reason = format!("{names:?} are not Angle,Intensity");
        return Err(Issue::new(number, "columns", reason));
    }
    for (number, line) in rows.filter(|(_, line)| !line.trim().is_empty()) {
        let [angle, intensity, ..] = numbers(line)[..] else {
            let reason = format!("{line:?} is not an angle and an intensity");
            return Err(Issue::new(number, "point", reason));
        };
        if data.two_theta.last().is_some_and(|last| *last >= angle) {
            return Err(Issue::new(number, "Angle", "does not rise"));
        }
        data.two_theta.push(angle);
        data.intensity.push(intensity);
    }
    Ok(data)
}

/// Lines `name, value, … /`, and the counts from the line behind `RawScan` to a `/`.
fn list(text: &str) -> Result<Data, Issue> {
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
        return Err(Issue::new(1, "Ins", reason));
    }
    let (Some(first), Some(step)) = (range, step.filter(|step| *step > 0.0)) else {
        let reason = "DataAngleRange or ScanStepSize is missing";
        return Err(Issue::new(1, "RawScan", reason));
    };
    let mut intensity = Vec::new();
    for (number, line) in lines {
        let (counts, end) = line
            .split_once('/')
            .map_or((line, false), |(c, _)| (c, true));
        for word in counts.split([',', ' ', '\t']).filter(|w| !w.is_empty()) {
            let value: Option<f64> = word.parse().ok().filter(|v: &f64| v.is_finite());
            let reason = format!("{word:?} is not a number");
            intensity.push(value.ok_or_else(|| Issue::new(number, "RawScan", reason))?);
        }
        if end {
            break;
        }
    }
    Ok(Data {
        two_theta: angles(first, step, intensity.len()),
        intensity,
        ..Data::default()
    })
}
