//! The file of `Cor`: a factor of the intensities over the angle, the time of flight or the energy.

use std::fmt::Write;

use super::{Log, Setting};
use crate::data::{Data, numbers};

/// What the file of `Cor` has.
pub enum Correction {
    /// Place in the pattern and factor of the integrated intensities, with straight lines between them.
    Points(Vec<[f64; 2]>),
    /// Coefficients of 1, x, x² … of a factor of the integrated intensities.
    Polynomial(Function),
    /// What the measured points are divided by.
    Divisor(Function),
}

pub struct Function {
    /// 1 for a polynomial, 2 for an exponential and a Maxwellian.
    kind: f64,
    coefficients: Vec<f64>,
}

impl Function {
    fn at(&self, x: f64) -> f64 {
        let c = &self.coefficients;
        if self.kind == 1.0 {
            return c.iter().rev().fold(0.0, |sum, c| sum * x + c);
        }
        let maxwellian = match c[..] {
            [_, height, rate, ..] => height * (-rate / (x * x)).exp() / x.powi(5),
            [_, height] => height / x.powi(5),
            _ => 0.0,
        };
        let (pairs, _) = c.get(3..).unwrap_or_default().as_chunks::<2>();
        let exponentials = pairs
            .iter()
            .map(|[height, rate]| height * (-rate * x * x).exp());
        c[0] + maxwellian + exponentials.sum::<f64>()
    }
}

/// `None` without `Cor`.
pub fn read(setting: &Setting) -> Option<Result<Correction, String>> {
    let pattern = setting.pattern;
    match pattern.control.item.cor {
        0 => None,
        _ if pattern.is_list => Some(Err("a correction of a list of single intensities".into())),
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
                return Err("its file needs growing places with factors above 0".into());
            }
            Ok(Correction::Points(points))
        }
        2 => {
            let head = lines.next().unwrap_or_default();
            let Some([kind, function, count]) = head.first_chunk().copied() else {
                return Err("the second line of its file needs three numbers".into());
            };
            if function != 1.0 && function != 2.0 {
                return Err(format!(
                    "function {function} of its file: there are 1 and 2"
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
            let function = Function {
                kind: function,
                coefficients,
            };
            Ok(match kind {
                1.0 => Correction::Polynomial(function),
                _ => Correction::Divisor(function),
            })
        }
        _ => Err(format!("{cor}: the program has 1 and 2")),
    }
}

/// Divides the measured points by the factor, if the file is for them.
pub fn divide(setting: &Setting, data: &mut Data, log: &mut Log) -> Option<()> {
    let Some(Ok(Correction::Divisor(function))) = read(setting) else {
        return Some(());
    };
    let line = setting.pattern.control.line;
    let factors: Vec<f64> = data.two_theta.iter().map(|x| function.at(*x)).collect();
    if factors
        .iter()
        .any(|factor| !factor.is_finite() || *factor <= 0.0)
    {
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
    if function.kind == 2.0 && function.coefficients.len() > 4 {
        let reason = "with more than four coefficients the program puts 1 for the points of few \
                      counts; those of the project are divided like the others";
        log.note(line, "Cor", reason);
    }
    Some(())
}

/// The key of `[instrument]` for a factor of the integrated intensities.
pub fn curve(setting: &Setting, places: &[f64], toml: &mut String, log: &mut Log) -> Option<()> {
    let line = setting.pattern.control.line;
    let unit = if setting.pattern.flight.is_some() {
        "µs"
    } else {
        "degrees"
    };
    match read(setting) {
        Some(Ok(Correction::Points(_) | Correction::Polynomial(_)))
            if setting.pattern.energy.is_some() =>
        {
            let reason = "its file changes nothing: over energies the program corrects only the \
                          measured points, not the calculated intensities";
            log.note(line, "Cor", reason);
            Some(())
        }
        Some(Ok(Correction::Points(mut points))) => {
            let start = *places.first()?;
            if let [[x, y], [next, other], ..] = points[..]
                && start < x
            {
                let before = y + (other - y) / (next - x) * (start - x);
                if before <= 0.0 {
                    let reason = "its first line reaches 0 within the data";
                    log.fatal(line, "Cor", reason);
                    return None;
                }
                points.insert(0, [start, before]);
            }
            let last = points.last()?[0];
            if *places.last()? > last {
                let reason = format!(
                    "above {last} {unit}, where its file ends, the factor stays as it is there; \
                     the program goes on with a slope that is not that of the last line"
                );
                log.note(line, "Cor", reason);
            }
            writeln!(toml, "intensity_curve = {{ points = {points:?} }}").ok()
        }
        Some(Ok(Correction::Polynomial(function))) => {
            if function.kind != 1.0 {
                let reason = "function 2 of its file: for the integrated intensities the program \
                              calculates the polynomial all the same";
                log.note(line, "Cor", reason);
            }
            let coefficients = function.coefficients;
            writeln!(
                toml,
                "intensity_curve = {{ polynomial = {coefficients:?} }}"
            )
            .ok()
        }
        _ => Some(()),
    }
}
