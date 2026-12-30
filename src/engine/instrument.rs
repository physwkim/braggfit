//! Widths of the instrument from a resolution file.

use std::f64::consts::LN_2;

use crate::io::{Bank, Form, Irf, Resolution};

use crate::engine::EngineError;
use crate::engine::terms::{Effect, Parameter, Ray, Term, TermSpec, Widths};
use crate::engine::tof::Calibration;

/// Half the step (degrees) of the slope by 2θ.
const STEP: f64 = 1.0e-4;

/// Widths that a resolution file gives, on top of U, V, W, X, Y and the terms of the sample. It
/// has no parameters. One over times of flight gives nothing by itself: the
/// [`Bank`](crate::engine::Bank) of the pattern takes it in.
#[derive(Debug)]
pub struct ResolutionFile {
    spec: TermSpec,
    bank: Bank,
    /// Where the constants of the second line begin to hold, if they differ from the first ones.
    /// The lines of an emission profile go with the nearer of the two.
    border: Option<Border>,
}

#[derive(Debug)]
struct Border {
    wavelength: f64,
    second_is_longer: bool,
}

impl ResolutionFile {
    /// From the text of a file, the number Res that says how to read it, and the place of the
    /// bank in it. `wavelengths` are the two that its two sets of constants belong to; without
    /// them those in the file count.
    pub fn new(
        text: &str,
        res: i32,
        number: usize,
        wavelengths: Option<[f64; 2]>,
    ) -> Result<Self, EngineError> {
        let refuse =
            |reason: String| EngineError::Unsupported(format!("resolution file: {reason}"));
        let form = Form::from_res(res).ok_or_else(|| refuse(format!("Res = {res} is unknown")))?;
        let irf = Irf::parse(text, form).map_err(|error| refuse(error.to_string()))?;
        let count = irf.banks.len();
        let bank = (irf.banks.into_iter().nth(number)).ok_or_else(|| {
            refuse(format!(
                "bank {number} is missing, there are {count} from 0"
            ))
        })?;
        let border = match &bank.resolution {
            Resolution::Law(..) if bank.scans_energy => {
                return Err(refuse("it is for a scan of the energy".into()));
            }
            Resolution::Law(_, [first, second]) if first != second => {
                let given = bank.wavelengths.map(|[first, second, _]| [first, second]);
                match wavelengths.or(given) {
                    Some([first, second]) if first > 0.0 && second > 0.0 && first != second => {
                        Some(Border {
                            wavelength: 0.5 * (first + second),
                            second_is_longer: second > first,
                        })
                    }
                    _ => {
                        return Err(refuse(
                            "it has constants for two lines and needs their two wavelengths".into(),
                        ));
                    }
                }
            }
            _ => None,
        };
        Ok(Self {
            spec: TermSpec::ResolutionFile {
                text: text.to_owned(),
                res,
                bank: number,
                wavelengths,
            },
            bank,
            border,
        })
    }

    pub(crate) fn bank(&self) -> &Bank {
        &self.bank
    }

    /// Empty for a scan of 2θ.
    #[must_use]
    pub fn calibration(&self) -> Calibration {
        let Resolution::TimeOfFlight(flight) = &self.bank.resolution else {
            return Calibration::default();
        };
        let crossover = matches!(self.spec, TermSpec::ResolutionFile { res: 6, .. });
        let (names, over_d): (&[&'static str], _) = match crossover {
            true => (&["zero_e", "difC_e"], "difB_e"),
            false => (&["zero", "difC", "difA"], "difB"),
        };
        // Without a Dtt1 there is no such line in the file.
        let time = Some(flight.time).filter(|time| time[1] != 0.0);
        let mut values: Vec<(&'static str, f64)> = (names.iter().copied())
            .zip(time.into_iter().flatten())
            .collect();
        if flight.over_d != 0.0 {
            values.push((over_d, flight.over_d));
        }
        // TOFt = Zerot + Dtt1t d - Dtt2t/d.
        if let Some([zero, first, second, cross, width]) = flight.thermal_time
            && crossover
        {
            values.extend([
                ("zero", zero),
                ("difC", first),
                ("difB", -second),
                ("crossover", cross),
                ("crossover_width", width),
            ]);
        }
        Calibration {
            two_theta: self.bank.two_theta,
            values,
        }
    }

    /// Squared Gaussian and Lorentzian FWHM; a table keeps its end values beyond its ends.
    fn at(&self, second: bool, two_theta: f64) -> [f64; 2] {
        let two_theta = match self.table() {
            Some([low, high]) => two_theta.clamp(low, high),
            None => two_theta,
        };
        (self.bank.widths(second, two_theta)).expect("within the table of a scan of 2θ")
    }

    fn table(&self) -> Option<[f64; 2]> {
        let ends = |first: Option<f64>, last: Option<f64>| Some([first?, last?]);
        match &self.bank.resolution {
            Resolution::Table(rows) => ends(rows.first().map(|r| r[0]), rows.last().map(|r| r[0])),
            Resolution::AsymmetryTable(rows) => {
                ends(rows.first().map(|r| r[0]), rows.last().map(|r| r[0]))
            }
            Resolution::Law(..) | Resolution::TimeOfFlight(_) => None,
        }
    }
}

impl Term for ResolutionFile {
    fn spec(&self) -> Option<TermSpec> {
        Some(self.spec.clone())
    }

    fn parameters(&self) -> Vec<Parameter> {
        Vec::new()
    }

    fn widths(&self, ray: &Ray, _: &[f64]) -> Option<Widths> {
        if matches!(self.bank.resolution, Resolution::TimeOfFlight(_)) {
            return None;
        }
        let second = (self.border.as_ref())
            .is_some_and(|b| (ray.line.wavelength > b.wavelength) == b.second_is_longer);
        let [here, before, after] = [0.0, -STEP, STEP]
            .map(|step| self.at(second, ray.two_theta + step).map(|w| w.max(0.0)));
        let effect = |i: usize, unit: f64| Effect {
            value: unit * here[i],
            by_two_theta: unit * (after[i] - before[i]) / (2.0 * STEP),
            by_wavelength: 0.0,
            by_cell: [0.0; 6],
            by_parameters: Vec::new(),
        };
        Some(Widths {
            variance: effect(0, 1.0 / (8.0 * LN_2)),
            lorentzian: effect(1, 1.0),
            form: None,
        })
    }

    fn warnings(&self, [first, last]: [f64; 2]) -> Vec<String> {
        const POINTS: usize = 200;
        let mut warnings = Vec::new();
        if matches!(self.bank.resolution, Resolution::TimeOfFlight(_)) {
            return warnings;
        }
        if let Some([low, high]) = self.table()
            && (first < low || high < last)
        {
            warnings.push(format!(
                "the resolution file goes from {low:.2} to {high:.2}° and the data from \
                 {first:.2} to {last:.2}°: its end values are taken beyond"
            ));
        }
        let at = |i: usize| first + (last - first) * i as f64 / POINTS as f64;
        let negative = (0..=POINTS).map(at).find(|&two_theta| {
            let both = [false, self.border.is_some()];
            both.iter()
                .any(|&second| self.at(second, two_theta).iter().any(|w| *w < 0.0))
        });
        if let Some(two_theta) = negative {
            warnings.push(format!(
                "the resolution file gives a negative width at 2θ = {two_theta:.2}°, taken as 0"
            ));
        }
        if matches!(self.bank.resolution, Resolution::AsymmetryTable(_)) {
            warnings.push(
                "the asymmetry in the resolution file is not used: give one for the pattern".into(),
            );
        }
        warnings
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::Line;

    fn ray(wavelength: f64, two_theta: f64) -> Ray {
        Ray {
            phase: 0,
            hkl: [1.0, 0.0, 0.0],
            kind: crate::engine::RayKind::default(),
            cell: [4.0, 4.0, 4.0, 90.0, 90.0, 90.0],
            line: Line::sharp(wavelength),
            source: 0,
            two_theta,
        }
    }

    fn fwhm(term: &ResolutionFile, wavelength: f64, two_theta: f64) -> [f64; 2] {
        let widths = term.widths(&ray(wavelength, two_theta), &[]).unwrap();
        let gauss = widths.variance.value * 8.0 * LN_2;
        [gauss, widths.lorentzian.value]
    }

    const TWO: &str = "Two lines\n0.02 -0.01 0.01 0.01 0.02 0\n\
                       0.03 -0.01 0.02 0.02 0.03 0\n";

    #[test]
    fn a_line_has_the_constants_of_the_nearer_wavelength() {
        for lines in [[1.5406, 1.5444], [1.5444, 1.5406]] {
            let term = ResolutionFile::new(TWO, 1, 0, Some(lines)).unwrap();
            for (line, w) in lines.into_iter().zip([0.01, 0.02]) {
                for near in [line - 5.0e-4, line, line + 5.0e-4] {
                    let [gauss, _] = fwhm(&term, near, 90.0);
                    // U tan² 45° + V tan 45° + W
                    assert!((gauss - (if w == 0.01 { 0.02 } else { 0.04 })).abs() < 1e-12);
                }
            }
        }
        let error = ResolutionFile::new(TWO, 1, 0, None).unwrap_err();
        assert!(error.to_string().contains("two wavelengths"), "{error}");
    }

    #[test]
    fn a_table_keeps_its_ends_and_says_so() {
        let text = "Table\n10 0.1 0.01\n20 0.2 0.03\n40 0.4 0.03\n";
        let term = ResolutionFile::new(text, 4, 0, None).unwrap();
        for (two_theta, [gauss, lorentz]) in [
            (5.0, [0.1f64, 0.01]),
            (10.0, [0.1, 0.01]),
            (15.0, [0.15, 0.02]),
            (50.0, [0.4, 0.03]),
        ] {
            let found = fwhm(&term, 1.0, two_theta);
            assert!((found[0] - gauss * gauss).abs() < 1e-12, "{found:?}");
            assert!((found[1] - lorentz).abs() < 1e-12, "{found:?}");
        }
        let slope = term.widths(&ray(1.0, 15.0), &[]).unwrap();
        assert!((slope.lorentzian.by_two_theta - 0.002).abs() < 1e-9);
        for (range, count) in [([10.0, 40.0], 0), ([9.9, 40.0], 1), ([10.0, 40.1], 1)] {
            assert_eq!(term.warnings(range).len(), count, "{range:?}");
        }
    }

    #[test]
    fn a_negative_width_counts_as_none_and_is_reported() {
        let text = "Law\n0.02 -0.03 0.01 0.01 0.02 0\n";
        let term = ResolutionFile::new(text, 1, 0, None).unwrap();
        // tan² θ - 1.5 tan θ + 0.5 is negative between tan θ = 0.5 and 1.
        assert_eq!(fwhm(&term, 1.0, 70.0)[0], 0.0);
        assert_eq!(term.warnings([10.0, 53.0]).len(), 0);
        assert_eq!(term.warnings([10.0, 60.0]).len(), 1);
    }

    #[test]
    fn other_files_are_refused() {
        for (text, res, bank) in [
            (TWO, 9, 0),
            ("Made up\nEND\n", 5, 0),
            (TWO, 1, 1),
            ("", 1, 0),
        ] {
            let made = ResolutionFile::new(text, res, bank, Some([1.0, 2.0]));
            assert!(made.is_err(), "{res} {bank}");
        }
    }
}
