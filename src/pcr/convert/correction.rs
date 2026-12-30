//! The file of `Cor`: a factor of the intensities over the angle, the time of flight or the energy.

use std::fmt::Write;

use super::{Log, Setting};
use crate::pcr::data::{Data, numbers};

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
    /// None for a factor of the integrated intensities.
    uncertainties: Vec<f64>,
}

impl Function {
    fn at(&self, x: f64) -> f64 {
        let slopes = self.slopes(x);
        // The rates stand in exponents; what their terms add is in the slope by the height.
        let terms = self.coefficients.iter().zip(slopes).enumerate();
        let linear = terms.filter(|(place, _)| !self.is_rate(*place));
        linear.map(|(_, (value, slope))| value * slope).sum()
    }

    fn is_rate(&self, place: usize) -> bool {
        self.kind == 2.0 && place >= 2 && place.is_multiple_of(2)
    }

    /// Derivatives by the coefficients.
    fn slopes(&self, x: f64) -> Vec<f64> {
        let c = &self.coefficients;
        let mut slopes = vec![0.0; c.len()];
        slopes[0] = 1.0;
        if self.kind == 1.0 {
            for place in 1..c.len() {
                slopes[place] = slopes[place - 1] * x;
            }
            return slopes;
        }
        if let Some(height) = c.get(1) {
            let rate = c.get(2).unwrap_or(&0.0);
            slopes[1] = (-rate / (x * x)).exp() / x.powi(5);
            if c.len() > 2 {
                slopes[2] = -height * slopes[1] / (x * x);
            }
        }
        for place in (4..c.len()).step_by(2) {
            slopes[place - 1] = (-c[place] * x * x).exp();
            slopes[place] = -c[place - 1] * slopes[place - 1] * x * x;
        }
        slopes
    }

    fn variance(&self, x: f64) -> f64 {
        let each = self.uncertainties.iter().zip(self.slopes(x));
        each.map(|(own, slope)| (own * slope).powi(2)).sum()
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
            let (numbers, mut uncertainties): (Vec<f64>, Vec<f64>) = match kind {
                1.0 => (lines.flatten().collect(), Vec::new()),
                2.0 => lines
                    .map_while(|line| Some((*line.first()?, line.get(1).copied().unwrap_or(0.0))))
                    .unzip(),
                _ => return Err(format!("kind {kind} of its file: there are 1 and 2")),
            };
            let count = count as usize;
            let coefficients = numbers.get(..count).filter(|_| count > 0);
            let coefficients = coefficients
                .ok_or_else(|| format!("its file has not {count} coefficients"))?
                .to_vec();
            uncertainties.truncate(count);
            let function = Function {
                kind: function,
                coefficients,
                uncertainties,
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
    let points = data.two_theta.iter().zip(&data.intensity);
    let sigma = points.zip(sigma.iter().zip(&factors));
    let sigma = sigma.map(|((x, y), (sigma, factor))| {
        let of_factor = if *y > 0.0 {
            function.variance(*x) / y
        } else {
            0.0
        };
        (sigma / factor).hypot(of_factor.sqrt())
    });
    data.sigma = Some(sigma.collect());
    let intensity = data.intensity.iter().zip(&factors);
    data.intensity = intensity.map(|(y, factor)| y / factor).collect();
    let reason = "the data of the project are divided by the function of its file";
    log.note(line, "Cor", reason);
    let mut given = function.uncertainties.iter().enumerate();
    if given.any(|(place, own)| *own != 0.0 && function.is_rate(place)) {
        let reason = "the program does not carry the uncertainty of the exponents of function 2 \
                      to the points by the derivative of the function; the project does";
        log.note(line, "Cor", reason);
    }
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
