//! The file of `Cor`: a factor of the intensities over the angle.

use std::fmt::Write;

use super::{Log, Setting};
use crate::data::{Data, numbers};

/// What the file of `Cor` has.
pub enum Correction {
    /// Angle and factor of the integrated intensities, with straight lines between them.
    Points(Vec<[f64; 2]>),
    /// Coefficients of 1, 2θ, (2θ)² … of a factor of the integrated intensities.
    Polynomial(Vec<f64>),
    /// The same, of what the measured points are divided by.
    Divisor(Vec<f64>),
}

/// `None` without `Cor`.
pub fn read(setting: &Setting) -> Option<Result<Correction, String>> {
    let pattern = setting.pattern;
    match pattern.control.item.cor {
        0 => None,
        _ if pattern.flight.is_some() || pattern.energy.is_some() => Some(Err(
            "a correction of the intensities over anything but angles".into(),
        )),
        _ if pattern.list.is_some() => {
            Some(Err("a correction of a list of single intensities".into()))
        }
        cor => Some(match &setting.input.correction {
            None => Err("the file with intensity corrections (.cor) is missing".into()),
            Some(text) => parse(text, cor),
        }),
    }
}

fn parse(text: &str, cor: i32) -> Result<Correction, String> {
    let mut lines = text.lines().skip(1).map(numbers);
    match cor {
        1 => {
            let points: Vec<[f64; 2]> = lines
                .map_while(|line| line.first_chunk().copied())
                .collect();
            let grows = points.windows(2).all(|pair| pair[0][0] < pair[1][0]);
            if points.is_empty() || !grows || points.iter().any(|p| p[1] <= 0.0) {
                return Err("its file needs growing angles with factors above 0".into());
            }
            Ok(Correction::Points(points))
        }
        2 => {
            let head = lines.next().unwrap_or_default();
            let Some([kind, function, count]) = head.first_chunk().copied() else {
                return Err("the second line of its file needs three numbers".into());
            };
            if function != 1.0 {
                return Err(format!(
                    "function {function} of its file: over angles the program calculates another \
                     one than its manual gives"
                ));
            }
            // The program reads uncertainties beside the coefficients for the measured points alone.
            let numbers: Vec<f64> = match kind {
                1.0 => lines.flatten().collect(),
                2.0 => lines.map_while(|line| line.first().copied()).collect(),
                _ => return Err(format!("kind {kind} of its file: there are 1 and 2")),
            };
            let count = count as usize;
            let coefficients = numbers.get(..count).filter(|_| count > 0);
            let coefficients = coefficients
                .ok_or_else(|| format!("its file has not {count} coefficients"))?
                .to_vec();
            Ok(match kind {
                1.0 => Correction::Polynomial(coefficients),
                _ => Correction::Divisor(coefficients),
            })
        }
        _ => Err(format!("{cor}: the program has 1 and 2")),
    }
}

/// Divides the measured points by the factor, if the file is for them.
pub fn divide(setting: &Setting, data: &mut Data, log: &mut Log) -> Option<()> {
    let Some(Ok(Correction::Divisor(coefficients))) = read(setting) else {
        return Some(());
    };
    let line = setting.pattern.control.line;
    let factor = |x: &f64| coefficients.iter().rev().fold(0.0, |sum, c| sum * x + c);
    let factors: Vec<f64> = data.two_theta.iter().map(factor).collect();
    if factors.iter().any(|factor| *factor <= 0.0) {
        log.fatal(line, "Cor", "its factor is not above 0 at every point");
        return None;
    }
    let sigma = data.sigma.take().unwrap_or_else(|| {
        let counts = data.intensity.iter();
        counts.map(|y| y.max(1.0).sqrt()).collect()
    });
    let divided =
        |values: &[f64]| -> Vec<f64> { values.iter().zip(&factors).map(|(v, f)| v / f).collect() };
    data.sigma = Some(divided(&sigma));
    data.intensity = divided(&data.intensity);
    let reason = "the data of the project are divided by the function of its file";
    log.note(line, "Cor", reason);
    Some(())
}

/// The key of `[instrument]` for a factor of the integrated intensities.
pub fn curve(setting: &Setting, angles: &[f64], toml: &mut String, log: &mut Log) -> Option<()> {
    match read(setting) {
        Some(Ok(Correction::Points(mut points))) => {
            let start = *angles.first()?;
            if let [[x, y], [next, other], ..] = points[..]
                && start < x
            {
                let before = y + (other - y) / (next - x) * (start - x);
                if before <= 0.0 {
                    let reason = "its first line reaches 0 within the data";
                    log.fatal(setting.pattern.control.line, "Cor", reason);
                    return None;
                }
                points.insert(0, [start, before]);
            }
            let last = points.last()?[0];
            if *angles.last()? > last {
                let reason = format!(
                    "above {last} degrees, where its file ends, the factor stays as it is there; \
                     the program goes on with a slope that is not that of the last line"
                );
                log.note(setting.pattern.control.line, "Cor", reason);
            }
            writeln!(toml, "intensity_curve = {{ points = {points:?} }}").ok()
        }
        Some(Ok(Correction::Polynomial(coefficients))) => writeln!(
            toml,
            "intensity_curve = {{ polynomial = {coefficients:?} }}"
        )
        .ok(),
        _ => Some(()),
    }
}
