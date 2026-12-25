//! Instrument resolution files as FullProf reads them (.irf).

use std::path::Path;

use crate::PatternError;

/// Laws of the squared Gaussian and the Lorentzian FWHM (degrees) in six constants, which are
/// U, V, W, X, Y, Z except in the last.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Law {
    /// (U tan θ + V) tan θ + W and X tan θ + Y / cos θ + Z.
    Tangent,
    /// (U tan θ + V) tan θ + W and (2θ X + Y) 2θ + Z.
    Mixed,
    /// (2θ U + V) 2θ + W and (2θ X + Y) 2θ + Z.
    Angle,
    /// U, V, W, η₀, X, Y: a pseudo-Voigt of squared FWHM (U tan θ + V) tan θ + W and mixing
    /// η₀ + (2θ Y + X) 2θ, split into both widths.
    Mixing,
}

/// What a file holds. It does not say so itself: the control file does, as its number Res.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    Law(Law),
    Table,
    /// A table with the asymmetry at every 2θ.
    AsymmetryTable,
    TimeOfFlight,
}

impl Form {
    #[must_use]
    pub fn from_res(res: i32) -> Option<Self> {
        match res {
            1 => Some(Self::Law(Law::Tangent)),
            2 => Some(Self::Law(Law::Mixed)),
            3 => Some(Self::Law(Law::Angle)),
            -1 => Some(Self::Law(Law::Mixing)),
            4 => Some(Self::Table),
            8 => Some(Self::AsymmetryTable),
            5 | 6 => Some(Self::TimeOfFlight),
            _ => None,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Resolution {
    /// The constants for both wavelengths.
    Law(Law, [[f64; 6]; 2]),
    /// 2θ, Gaussian and Lorentzian FWHM (degrees), in the order of 2θ.
    Table(Vec<[f64; 3]>),
    /// The same with S_L and D_L.
    AsymmetryTable(Vec<[f64; 5]>),
    TimeOfFlight(Box<TimeOfFlight>),
}

/// Values to add to those of the control file; 0 where the file has none. Times are in µs, d in Å.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TimeOfFlight {
    /// Zero, Dtt1 and Dtt2: zero + Dtt1 d + Dtt2 d².
    pub time: [f64; 3],
    /// Dtt_1overd, the factor of 1/d in the time.
    pub over_d: f64,
    /// Zerot, Dtt1t, Dtt2t, x-cross and width of the thermal neutrons.
    pub thermal_time: Option<[f64; 5]>,
    /// Factors of d⁴, d² and 1 in the Gaussian variance.
    pub sigma: [f64; 3],
    /// Sigma-Q, the factor of 1/d² in the Gaussian variance.
    pub sigma_q: f64,
    /// Factors of d², d and 1 in the Lorentzian FWHM.
    pub gamma: [f64; 3],
    /// alpha0, beta0, alpha1, beta1.
    pub rise_and_decay: [f64; 4],
    /// alphQ and betaQ.
    pub rise_and_decay_by_q: [f64; 2],
    pub thermal_rise_and_decay: Option<[f64; 4]>,
    /// d, σ² and γ to interpolate, in place of `sigma` and `gamma`. All lists are in the order of d.
    pub widths_by_d: Vec<[f64; 3]>,
    /// d, α and β, in place of `rise_and_decay`.
    pub rise_and_decay_by_d: Vec<[f64; 3]>,
    /// d and the shift of the reflection (µs).
    pub shift_by_d: Vec<[f64; 2]>,
}

/// One detector bank. What the file leaves out is `None`.
#[derive(Clone, Debug, PartialEq)]
pub struct Bank {
    pub resolution: Resolution,
    /// Kind of radiation as the file writes it: `neut`, `neuc`, `xr`, `xrc`, `tof` or `tofc`.
    pub job: Option<String>,
    /// Number of the profile function and its shapes.
    pub profile: Option<(i32, [f64; 3])>,
    /// Both wavelengths (Å) and the intensity of the second over that of the first.
    pub wavelengths: Option<[f64; 3]>,
    /// First, step and last of the scan: 2θ, energy (keV) or time of flight.
    pub range: Option<[f64; 3]>,
    /// cos² 2θ of the monochromator.
    pub polarization: Option<f64>,
    /// S_L and D_L.
    pub asymmetry: Option<[f64; 2]>,
    /// 2θ of the bank; unlike the other values it replaces that of the control file.
    pub two_theta: Option<f64>,
    /// S2E1, S2E2 and zero of an energy-dispersive bank.
    pub energy: Option<[f64; 3]>,
    pub scans_energy: bool,
    /// Keywords without a say in the values above, with their lines: those of the program itself,
    /// and in a file with a law all behind its constants.
    pub passed_over: Vec<(String, usize)>,
}

impl Bank {
    /// Squared Gaussian and Lorentzian FWHM at this 2θ (degrees) for the first or the second
    /// wavelength. A law may give a negative square. `None` if the file does not say: outside
    /// a table, and for a bank that does not scan 2θ.
    #[must_use]
    pub fn widths(&self, second: bool, two_theta: f64) -> Option<[f64; 2]> {
        match &self.resolution {
            Resolution::Law(law, lines) if !self.scans_energy => {
                Some(law.widths(&lines[usize::from(second)], two_theta))
            }
            Resolution::Table(rows) => {
                let [_, gauss, lorentz] = interpolate(rows, two_theta)?;
                Some([gauss * gauss, lorentz])
            }
            Resolution::AsymmetryTable(rows) => {
                let [_, gauss, lorentz, ..] = interpolate(rows, two_theta)?;
                Some([gauss * gauss, lorentz])
            }
            Resolution::Law(..) | Resolution::TimeOfFlight(_) => None,
        }
    }

    /// S_L and D_L at this 2θ (degrees).
    #[must_use]
    pub fn asymmetry_at(&self, two_theta: f64) -> Option<[f64; 2]> {
        let Resolution::AsymmetryTable(rows) = &self.resolution else {
            return self.asymmetry;
        };
        interpolate(rows, two_theta).map(|[_, _, _, s, d]| [s, d])
    }
}

impl Law {
    fn widths(self, constants: &[f64; 6], two_theta: f64) -> [f64; 2] {
        let &[u, v, w, x, y, z] = constants;
        let theta = (0.5 * two_theta).to_radians();
        let tan = theta.tan();
        let square = |t: f64| (u * t + v) * t + w;
        let by_angle = (x * two_theta + y) * two_theta + z;
        match self {
            Self::Tangent => [square(tan), x * tan + y / theta.cos() + z],
            Self::Mixed => [square(tan), by_angle],
            Self::Angle => [square(two_theta), by_angle],
            Self::Mixing => {
                // Thompson, Cox & Hastings, J. Appl. Cryst. 20 (1987) 79, inverted.
                let eta = x + (z * two_theta + y) * two_theta;
                let gauss = 1.0 - eta * (0.74417 + eta * (0.24781 + eta * 0.00810));
                let lorentz = eta * (0.72928 + eta * (0.19289 + eta * 0.07783));
                [square(tan) * gauss, square(tan).max(0.0).sqrt() * lorentz]
            }
        }
    }
}

/// Between the rows on both sides of `x`; `None` outside of them.
fn interpolate<const N: usize>(rows: &[[f64; N]], x: f64) -> Option<[f64; N]> {
    let after = rows.partition_point(|row| row[0] < x);
    let next = rows.get(after)?;
    if next[0] == x {
        return Some(*next);
    }
    let before = rows[after.checked_sub(1)?];
    let part = (x - before[0]) / (next[0] - before[0]);
    Some(std::array::from_fn(|i| {
        before[i] + part * (next[i] - before[i])
    }))
}

#[derive(Clone, Debug, PartialEq)]
pub struct Irf {
    pub title: String,
    /// At least one.
    pub banks: Vec<Bank>,
}

impl Irf {
    pub fn read(path: &Path, form: Form) -> Result<Self, PatternError> {
        let bytes = std::fs::read(path).map_err(|source| PatternError::Read {
            path: path.display().to_string(),
            source,
        })?;
        Self::parse(&String::from_utf8_lossy(&bytes), form)
    }

    /// The first line is the title. `!` starts a comment, as does `#` at the start of a line.
    pub fn parse(text: &str, form: Form) -> Result<Self, PatternError> {
        let mut banks = Vec::new();
        let mut open = Open::default();
        let mut last = 1;
        for (index, raw) in text.lines().enumerate().skip(1) {
            let line = index + 1;
            let fail = |reason| PatternError::Line { line, reason };
            let content = raw.split('!').next().unwrap_or_default().trim();
            if content.is_empty() || content.starts_with('#') {
                continue;
            }
            last = line;
            if content.eq_ignore_ascii_case("END") {
                banks.push(std::mem::take(&mut open).close(form).map_err(fail)?);
            } else {
                open.add(content, form, line).map_err(fail)?;
            }
        }
        if banks.is_empty() || open != Open::default() {
            let fail = |reason| PatternError::Line { line: last, reason };
            banks.push(open.close(form).map_err(fail)?);
        }
        let title = text.lines().next().unwrap_or_default();
        Ok(Self {
            title: title.trim_start_matches('!').trim().to_owned(),
            banks,
        })
    }
}

/// A file with [`Law::Tangent`], which a control file reads with Res = 1.
#[derive(Clone, Debug, PartialEq)]
pub struct TangentLaw {
    pub title: String,
    /// As [`Bank::job`].
    pub job: Option<&'static str>,
    pub wavelengths: Option<[f64; 3]>,
    /// S_L and D_L.
    pub asymmetry: Option<[f64; 2]>,
    /// U, V, W, X, Y and Z of both wavelengths.
    pub constants: [f64; 6],
}

impl TangentLaw {
    #[must_use]
    pub fn text(&self) -> String {
        let mut text = format!("! {}\n", self.title.replace(['\n', '\r', '!'], " "));
        if let Some(job) = self.job {
            text += &format!("JOBT {job}\n");
        }
        if let Some([first, second, ratio]) = self.wavelengths {
            text += &format!("WAVE {first} {second} {ratio}\n");
        }
        if let Some([s, d]) = self.asymmetry {
            text += &format!("ASYM {s:.6} {d:.6}\n");
        }
        text += "!       U           V           W           X           Y           Z\n";
        let line: Vec<String> = self.constants.iter().map(|c| format!("{c:11.8}")).collect();
        for _ in 0..2 {
            text += &format!("{}\n", line.join(" "));
        }
        text
    }
}

/// Columns of a list after d.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Columns {
    widths: bool,
    rise_and_decay: bool,
    shift: bool,
}

impl Columns {
    fn of(keyword: &str) -> Option<Self> {
        let (widths, rise_and_decay, shift) = match keyword {
            "LISTSIGGAM" => (true, false, false),
            "LISTALFBET" => (false, true, false),
            "LIST_SHIFT" => (false, false, true),
            "LIST_SIG_GAM_ALF_BET" => (true, true, false),
            "LIST_SIG_GAM_ALF_BET_SHIFT" => (true, true, true),
            _ => return None,
        };
        Some(Self {
            widths,
            rise_and_decay,
            shift,
        })
    }
}

/// A bank whose end has not been reached.
#[derive(Debug, Default, PartialEq)]
struct Open {
    seen: Vec<&'static str>,
    laws: Vec<[f64; 6]>,
    rows: Vec<[f64; 5]>,
    /// Rows the file has announced and not given yet.
    left: Option<usize>,
    columns: Option<Columns>,
    job: Option<String>,
    profile: Option<(i32, [f64; 3])>,
    wavelengths: Option<[f64; 3]>,
    range: Option<[f64; 3]>,
    polarization: Option<f64>,
    asymmetry: Option<[f64; 2]>,
    two_theta: Option<f64>,
    energy: Option<[f64; 3]>,
    flight: TimeOfFlight,
    passed_over: Vec<(String, usize)>,
}

const NOT_A_NUMBER: &str = "not a number";
const TOO_FEW_ROWS: &str = "fewer rows than announced";

fn number(field: &str) -> Result<f64, &'static str> {
    // Fortran also writes 1.0D-3.
    let value: f64 = field
        .replace(['d', 'D'], "e")
        .parse()
        .map_err(|_| NOT_A_NUMBER)?;
    if value.is_finite() {
        Ok(value)
    } else {
        Err("non-finite value")
    }
}

/// The first `N` fields, of which only the first `needed` have to be there; the rest are 0.
fn numbers<const N: usize>(fields: &[&str], needed: usize) -> Result<[f64; N], &'static str> {
    if fields.len() < needed {
        return Err("too few values");
    }
    let mut values = [0.0; N];
    for (value, field) in values.iter_mut().zip(fields) {
        *value = number(field)?;
    }
    Ok(values)
}

fn whole<T: std::str::FromStr>(fields: &[&str]) -> Result<T, &'static str> {
    let field = fields.first().ok_or("too few values")?;
    field.parse().map_err(|_| "not a whole number")
}

const KEYWORDS: [&str; 26] = [
    "TITLE",
    "JOBT",
    "PROF",
    "NPROF",
    "WAVE",
    "THRG",
    "CTHM",
    "ASYM",
    "UVWXYZ",
    "ENRG",
    "S2ENRG",
    "TWOTH",
    "TOFRG",
    "D2TOF",
    "ZD2TOF",
    "D2TOT",
    "ZD2TOT",
    "SIGMA",
    "GAMMA",
    "ALFBE",
    "ALFBT",
    "LISTSIGGAM",
    "LISTALFBET",
    "LIST_SHIFT",
    "LIST_SIG_GAM_ALF_BET",
    "LIST_SIG_GAM_ALF_BET_SHIFT",
];

impl Open {
    fn add(&mut self, content: &str, form: Form, line: usize) -> Result<(), &'static str> {
        let fields: Vec<&str> = content
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|field| !field.is_empty())
            .collect();
        let Some((first, values)) = fields.split_first() else {
            return Err(NOT_A_NUMBER);
        };
        if !first.starts_with(|c: char| c.is_ascii_alphabetic()) {
            return self.add_numbers(&fields, form);
        }
        if self.left.is_some_and(|left| left > 0) {
            return Err(TOO_FEW_ROWS);
        }
        let is_program = ["GEOM", "RKK"]
            .iter()
            .any(|own| own.eq_ignore_ascii_case(first));
        if is_program || self.seen.contains(&"UVWXYZ") {
            self.passed_over.push(((*first).to_owned(), line));
            return Ok(());
        }
        let mut known = KEYWORDS.into_iter();
        let keyword = known
            .find(|keyword| keyword.eq_ignore_ascii_case(first))
            .ok_or("unknown keyword")?;
        if self.seen.contains(&keyword) {
            return Err("keyword given twice in one bank");
        }
        self.seen.push(keyword);
        let by_time = form == Form::TimeOfFlight;
        let by_law = matches!(form, Form::Law(_));
        let flight = &mut self.flight;
        match keyword {
            "TITLE" => {}
            "JOBT" => self.job = Some(values.first().ok_or("too few values")?.to_lowercase()),
            "PROF" | "NPROF" => {
                let shapes = numbers(values.get(1..).unwrap_or_default(), 0)?;
                self.profile = Some((whole(values)?, shapes));
            }
            "TWOTH" => self.two_theta = Some(numbers::<1>(values, 1)?[0]),
            "WAVE" if !by_time => {
                let wave: [f64; 3] = numbers(values, 2)?;
                if wave[0] <= 0.0 || wave[1] < 0.0 {
                    return Err("wavelength must be positive");
                }
                self.wavelengths = Some(wave);
            }
            "CTHM" if !by_time => self.polarization = Some(numbers::<1>(values, 1)?[0]),
            "ASYM" if !by_time => self.asymmetry = Some(numbers(values, 2)?),
            "THRG" if !by_time => self.set_range(values)?,
            "ENRG" if by_law => self.set_range(values)?,
            "TOFRG" if by_time => self.set_range(values)?,
            "UVWXYZ" if by_law => self.add_numbers(values, form)?,
            "S2ENRG" if by_law => self.energy = Some(numbers(values, 1)?),
            "D2TOF" if by_time => {
                let [first, second, third, fourth] = numbers(values, 1)?;
                // Only a fourth number makes the third that of 1/d.
                let (zero, over_d) = match values.len() {
                    0..4 => (third, 0.0),
                    _ => (fourth, third),
                };
                flight.time = [zero, first, second];
                flight.over_d = over_d;
            }
            "ZD2TOF" if by_time => flight.time = numbers(values, 2)?,
            "D2TOT" if by_time => {
                let [first, second, cross, width] = numbers(values, 4)?;
                flight.thermal_time = Some([0.0, first, second, cross, width]);
            }
            "ZD2TOT" if by_time => flight.thermal_time = Some(numbers(values, 5)?),
            "SIGMA" if by_time => {
                let [second, first, constant, by_q] = numbers(values, 3)?;
                flight.sigma = [second, first, constant];
                flight.sigma_q = by_q;
            }
            "GAMMA" if by_time => flight.gamma = numbers(values, 3)?,
            "ALFBE" if by_time => {
                let [alpha0, beta0, alpha1, beta1, alpha_q, beta_q] = numbers(values, 4)?;
                flight.rise_and_decay = [alpha0, beta0, alpha1, beta1];
                flight.rise_and_decay_by_q = [alpha_q, beta_q];
            }
            "ALFBT" if by_time => flight.thermal_rise_and_decay = Some(numbers(values, 4)?),
            list if by_time && Columns::of(list).is_some() => {
                self.left = Some(whole(values)?);
                self.columns = Columns::of(list);
            }
            _ => return Err("keyword of another kind of resolution file"),
        }
        for [one, other] in [
            ["PROF", "NPROF"],
            ["D2TOF", "ZD2TOF"],
            ["D2TOT", "ZD2TOT"],
            ["THRG", "ENRG"],
            ["THRG", "S2ENRG"],
        ] {
            self.not_both(|k| k == one, |k| k == other)?;
        }
        let lists = |pick: fn(Columns) -> bool| move |k: &str| Columns::of(k).is_some_and(pick);
        self.not_both(|k| ["SIGMA", "GAMMA"].contains(&k), lists(|c| c.widths))?;
        self.not_both(
            |k| ["ALFBE", "ALFBT"].contains(&k),
            lists(|c| c.rise_and_decay),
        )?;
        let once = |pick| self.seen.iter().filter(|k| lists(pick)(k)).count() < 2;
        if once(|c| c.widths) && once(|c| c.rise_and_decay) && once(|c| c.shift) {
            Ok(())
        } else {
            Err("the same values in two lists")
        }
    }

    fn not_both(
        &self,
        one: impl Fn(&str) -> bool,
        other: impl Fn(&str) -> bool,
    ) -> Result<(), &'static str> {
        if self.seen.iter().any(|k| one(k)) && self.seen.iter().any(|k| other(k)) {
            return Err("contradicts an earlier keyword of the bank");
        }
        Ok(())
    }

    fn set_range(&mut self, values: &[&str]) -> Result<(), &'static str> {
        self.range = Some(numbers(values, 3)?);
        Ok(())
    }

    fn add_numbers(&mut self, fields: &[&str], form: Form) -> Result<(), &'static str> {
        let columns = match form {
            Form::Law(_) => {
                if self.laws.len() == 2 {
                    return Err("a third line of constants");
                }
                self.laws.push(numbers(fields, 6)?);
                return Ok(());
            }
            Form::Table | Form::AsymmetryTable => {
                if fields.len() == 1 && self.left.is_none() && self.rows.is_empty() {
                    self.left = Some(whole(fields)?);
                    return Ok(());
                }
                // Files in use hold more rows than they announce, and FullProf reads that many.
                if self.left == Some(0) {
                    return Ok(());
                }
                None
            }
            // FullProf also writes the list without its keyword.
            Form::TimeOfFlight => Some(*self.columns.get_or_insert(Columns {
                widths: true,
                rise_and_decay: true,
                shift: false,
            })),
        };
        if let Some(left) = &mut self.left {
            *left = left.checked_sub(1).ok_or("more rows than announced")?;
        }
        let Some(columns) = columns else {
            let needed = if form == Form::Table { 3 } else { 5 };
            let row: [f64; 5] = numbers(&fields[..fields.len().min(needed)], needed)?;
            if row[1] < 0.0 || row[2] < 0.0 {
                return Err("negative width");
            }
            self.rows.push(row);
            return Ok(());
        };
        let flight = &mut self.flight;
        let [d] = numbers(fields, 1)?;
        if d <= 0.0 {
            return Err("d must be positive");
        }
        let mut rest = &fields[1..];
        for (there, list) in [
            (columns.widths, &mut flight.widths_by_d),
            (columns.rise_and_decay, &mut flight.rise_and_decay_by_d),
        ] {
            if there {
                let [a, b] = numbers(rest, 2)?;
                list.push([d, a, b]);
                rest = &rest[2..];
            }
        }
        if columns.shift {
            flight.shift_by_d.push([d, numbers::<1>(rest, 1)?[0]]);
        }
        Ok(())
    }

    fn close(mut self, form: Form) -> Result<Bank, &'static str> {
        if self.left.is_some_and(|left| left > 0) {
            return Err(TOO_FEW_ROWS);
        }
        // Overlapping reflections of a standard are often listed in either order.
        self.rows.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let resolution = match form {
            Form::Law(law) => {
                let first = *self.laws.first().ok_or("no line of constants")?;
                let second = self.laws.get(1).copied().unwrap_or(first);
                Resolution::Law(law, [first, second])
            }
            Form::Table | Form::AsymmetryTable if self.rows.len() < 2 => {
                return Err("a table needs two or more rows");
            }
            Form::Table => {
                let rows = self.rows.iter().map(|&[x, g, l, ..]| [x, g, l]);
                Resolution::Table(rows.collect())
            }
            Form::AsymmetryTable => Resolution::AsymmetryTable(self.rows),
            Form::TimeOfFlight => {
                let mut flight = self.flight;
                if self.seen.is_empty() && flight.widths_by_d.is_empty() {
                    return Err("no values");
                }
                let by_d = |a: &[f64; 3], b: &[f64; 3]| a[0].total_cmp(&b[0]);
                flight.widths_by_d.sort_by(by_d);
                flight.rise_and_decay_by_d.sort_by(by_d);
                flight.shift_by_d.sort_by(|a, b| a[0].total_cmp(&b[0]));
                Resolution::TimeOfFlight(Box::new(flight))
            }
        };
        let energy = ["ENRG", "S2ENRG"];
        Ok(Bank {
            resolution,
            job: self.job,
            profile: self.profile,
            wavelengths: self.wavelengths,
            range: self.range,
            polarization: self.polarization,
            asymmetry: self.asymmetry,
            two_theta: self.two_theta,
            energy: self.energy,
            scans_energy: energy.iter().any(|k| self.seen.contains(k)),
            passed_over: self.passed_over,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LAW: &str = "! A bench diffractometer\n\
        # ireso 1\n\
        JOBT  XR\n\
        WAVE  1.5406, 1.5444 0.5  ! copper\n\
        PROF  7 0.0 0.0 0.0\n\
        CTHM  0.8\n\
        THRG  5.0 0.02 120.\n\
        ASYM  0.03 0.02\n\
        \n\
        0.02 -0.01 0.004 0.05 0.02 1.0D-3 ! U1\n\
        0.03 -0.02 0.005 0.06 0.01 0\n";

    const TIME: &str = "Two banks\n\
        ! first\n\
        NPROF 9\nTOFRG 1000 1 20000.\nD2TOF 1500.5 -0.3 2.5\nTWOTH 30.0\n\
        SIGMA 0 40 1\nGAMMA 0 2 0\nALFBE 0.1 0.02 0.5 0.01\nEND\n\
        ! second\n\
        ZD2TOF 1.5 7000 20\nZD2TOT 0.5 7001 21 1.2 2.3\nTWOTH 145\n\
        LISTSIGGAM 2\n2.0 9.0 1.5\n1.0 8.0 1.0\n\
        LISTALFBET 1\n1.0 0.2 0.1\nLIST_SHIFT 1\n1.0 -0.4\nEND\n";

    const TABLE: &str = "A table\nWAVE 1.5406 1.5444 0.497\n3\n\
        40.0 0.06 0.04 9\n20.0 0.08 0.02 9\n40.0 0.10 0.06 9\n";

    fn parse(text: &str, res: i32) -> Result<Irf, PatternError> {
        Irf::parse(text, Form::from_res(res).unwrap())
    }

    fn close(found: Option<[f64; 2]>, expected: [f64; 2]) {
        let found = found.unwrap();
        for (a, b) in found.iter().zip(expected) {
            assert!((a - b).abs() < 1e-14, "{found:?} {expected:?}");
        }
    }

    #[test]
    fn a_written_law_is_read_again() {
        let law = TangentLaw {
            title: "fitted\nto peaks".into(),
            job: Some("xr"),
            wavelengths: Some([1.5406, 1.5444, 0.5]),
            asymmetry: Some([0.011, 0.012]),
            constants: [0.0123, -0.0045, 0.0067, 0.01, 0.02, 0.0],
        };
        let irf = parse(&law.text(), 1).unwrap();
        assert_eq!(irf.title, "fitted to peaks");
        let bank = &irf.banks[0];
        assert_eq!(
            bank.resolution,
            Resolution::Law(Law::Tangent, [law.constants; 2])
        );
        assert_eq!(bank.wavelengths, law.wavelengths);
        assert_eq!(bank.asymmetry, law.asymmetry);
        assert_eq!(bank.job.as_deref(), law.job);
    }

    #[test]
    fn reads_the_laws() {
        let irf = parse(LAW, 1).unwrap();
        assert_eq!(irf.title, "A bench diffractometer");
        let [bank] = irf.banks.as_slice() else {
            panic!("{irf:?}")
        };
        assert_eq!(bank.job.as_deref(), Some("xr"));
        assert_eq!(bank.wavelengths, Some([1.5406, 1.5444, 0.5]));
        assert_eq!(bank.profile, Some((7, [0.0; 3])));
        assert_eq!(bank.polarization, Some(0.8));
        assert_eq!(bank.range, Some([5.0, 0.02, 120.0]));
        assert_eq!(bank.asymmetry_at(50.0), Some([0.03, 0.02]));
        // tan 45° = 1.
        let cos = 0.5_f64.sqrt();
        close(bank.widths(false, 90.0), [0.014, 0.051 + 0.02 / cos]);
        close(bank.widths(true, 90.0), [0.015, 0.06 + 0.01 / cos]);
        let at = |res| parse(LAW, res).unwrap().banks[0].widths(false, 90.0);
        close(at(2), [0.014, (0.05 * 90.0 + 0.02) * 90.0 + 0.001]);
        close(
            at(3),
            [
                (0.02 * 90.0 - 0.01) * 90.0 + 0.004,
                (0.05 * 90.0 + 0.02) * 90.0 + 0.001,
            ],
        );
        // One line serves both wavelengths, with or without its keyword.
        let one = parse("t\nUVWXYZ 0 0 0.01 0 0 0.2\n", 1).unwrap();
        close(one.banks[0].widths(true, 33.0), [0.01, 0.2]);
    }

    #[test]
    fn splits_a_mixing_into_both_widths() {
        for (eta, expected) in [(0.0, [0.04, 0.0]), (1.0, [0.0, 0.2])] {
            let irf = parse(&format!("t\n0 0 0.04 {eta} 0 0\n"), -1).unwrap();
            let found = irf.banks[0].widths(false, 70.0).unwrap();
            for (a, b) in found.iter().zip(expected) {
                // The published polynomials add up to 1 within 10⁻⁴.
                assert!((a - b).abs() < 1e-4, "{found:?}");
            }
        }
    }

    #[test]
    fn interpolates_tables() {
        let irf = parse(TABLE, 4).unwrap();
        let bank = &irf.banks[0];
        close(bank.widths(false, 30.0), [0.07 * 0.07, 0.03]);
        close(bank.widths(true, 20.0), [0.08 * 0.08, 0.02]);
        close(bank.widths(false, 40.0), [0.06 * 0.06, 0.04]);
        assert_eq!(bank.widths(false, 19.9), None);
        assert_eq!(bank.widths(false, 40.1), None);
        assert_eq!(bank.widths(false, f64::NAN), None);
        assert_eq!(bank.wavelengths, Some([1.5406, 1.5444, 0.497]));
        let longer = parse(&format!("{TABLE}60 0.2 0.1\n"), 4).unwrap();
        assert_eq!(longer.banks[0].widths(false, 60.0), None);

        let irf = parse("t\n20 0.1 0.2 0.01 0.03\n40 0.1 0.2 0.03 0.01\n", 8).unwrap();
        close(irf.banks[0].asymmetry_at(30.0), [0.02, 0.02]);
        assert_eq!(irf.banks[0].asymmetry_at(50.0), None);
    }

    #[test]
    fn reads_banks_of_a_time_of_flight_instrument() {
        let irf = parse(TIME, 5).unwrap();
        let [first, second] = irf.banks.as_slice() else {
            panic!("{irf:?}")
        };
        assert_eq!(first.widths(false, 30.0), None);
        assert_eq!(
            [first.two_theta, second.two_theta],
            [Some(30.0), Some(145.0)]
        );
        let flight = |bank: &Bank| match &bank.resolution {
            Resolution::TimeOfFlight(flight) => flight.clone(),
            other => panic!("{other:?}"),
        };
        assert_eq!(
            *flight(first),
            TimeOfFlight {
                time: [2.5, 1500.5, -0.3],
                sigma: [0.0, 40.0, 1.0],
                gamma: [0.0, 2.0, 0.0],
                rise_and_decay: [0.1, 0.02, 0.5, 0.01],
                ..TimeOfFlight::default()
            }
        );
        assert_eq!(
            *flight(second),
            TimeOfFlight {
                time: [1.5, 7000.0, 20.0],
                thermal_time: Some([0.5, 7001.0, 21.0, 1.2, 2.3]),
                widths_by_d: vec![[1.0, 8.0, 1.0], [2.0, 9.0, 1.5]],
                rise_and_decay_by_d: vec![[1.0, 0.2, 0.1]],
                shift_by_d: vec![[1.0, -0.4]],
                ..TimeOfFlight::default()
            }
        );
        let four = "t\nD2TOF 7000 20 0.5 1.5\nSIGMA 1 2 3 4\nALFBE 1 2 3 4 5 6\n";
        assert_eq!(
            *flight(&parse(four, 5).unwrap().banks[0]),
            TimeOfFlight {
                time: [1.5, 7000.0, 20.0],
                over_d: 0.5,
                sigma: [1.0, 2.0, 3.0],
                sigma_q: 4.0,
                rise_and_decay: [1.0, 2.0, 3.0, 4.0],
                rise_and_decay_by_q: [5.0, 6.0],
                ..TimeOfFlight::default()
            }
        );
        let whole = "t\nLIST_SIG_GAM_ALF_BET_SHIFT 1\n1 2 3 4 5 6 7\n";
        let bare = "t\n1 2 3 4 5\n";
        for (text, shift) in [(whole, vec![[1.0, 6.0]]), (bare, vec![])] {
            let list = flight(&parse(text, 5).unwrap().banks[0]);
            assert_eq!(list.widths_by_d, [[1.0, 2.0, 3.0]]);
            assert_eq!(list.rise_and_decay_by_d, [[1.0, 4.0, 5.0]]);
            assert_eq!(list.shift_by_d, shift);
        }
    }

    #[test]
    fn an_energy_scan_has_no_widths_by_angle() {
        let text = "t\nENRG 4 0.01 130\nS2ENRG 89 0.1 0\nTWOTH 8\n0 0.001 0.03 0 0 0\nEND\n";
        let bank = &parse(text, 1).unwrap().banks[0];
        assert_eq!(bank.energy, Some([89.0, 0.1, 0.0]));
        assert_eq!(bank.widths(false, 8.0), None);
    }

    #[test]
    fn passes_over_what_has_no_say() {
        let text = "t\nGEOM DEBYE\nRKK 0.5\nUVWXYZ 1 2 3 4 5 6\nWAVE 2.0 2.0\nHISTORY none\n";
        let bank = &parse(text, 1).unwrap().banks[0];
        assert_eq!(bank.wavelengths, None);
        assert!(matches!(
            bank.resolution,
            Resolution::Law(_, [[1.0, ..], _])
        ));
        let lines = [("GEOM", 2), ("RKK", 3), ("WAVE", 5), ("HISTORY", 6)];
        assert_eq!(
            bank.passed_over,
            lines.map(|(word, line)| (word.to_owned(), line))
        );
    }

    #[test]
    fn names_the_line_that_is_wrong() {
        for (text, res, line) in [
            ("", 1, 1),
            ("title only\n", 5, 1),
            ("t\n1 2 3\n", 1, 2),
            ("t\n1 2 3 4 5 x\n", 1, 2),
            ("t\n1 2 3 4 5 inf\n", 1, 2),
            ("t\n1 2 3 4 5 6\n1 2 3 4 5 6\n1 2 3 4 5 6\n", 1, 4),
            ("t\nWAVE 1.5\n", 1, 2),
            ("t\nWAVE 0 1 1\n", 1, 2),
            ("t\n! c\nGEOMETRY 1\n", 1, 3),
            ("t\nSIGMA 1 2 3\n", 1, 2),
            ("t\nWAVE 1 1 1\nWAVE 1 1 1\n", 4, 3),
            ("t\nTHRG 1 1 9\nENRG 1 1 9\n", 1, 3),
            ("t\n3\n1 1 1\n2 1 1\n", 4, 4),
            ("t\nLIST_SHIFT 1\n1 1\n2 1\n", 5, 4),
            ("t\n1 1 1\n", 4, 2),
            ("t\n1 1 1\n2 -1 1\n", 4, 3),
            ("t\n1 1 1 1\n", 8, 2),
            ("t\n-3\n", 4, 2),
            ("t\nLISTSIGGAM 2\n1 1 1\nTWOTH 90\n", 5, 4),
            ("t\nLISTSIGGAM 1\n0 1 1\n", 5, 3),
            ("t\nLIST_SHIFT 1\n1\n", 5, 3),
            ("t\nSIGMA 1 1 1\nLISTSIGGAM 1\n", 5, 3),
            ("t\nLISTALFBET 0\nLIST_SIG_GAM_ALF_BET 1\n", 5, 3),
        ] {
            match parse(text, res) {
                Err(PatternError::Line { line: found, .. }) => assert_eq!(found, line, "{text:?}"),
                other => panic!("{text:?}: {other:?}"),
            }
        }
        assert_eq!(Form::from_res(0), None);
        assert_eq!(Form::from_res(7), None);
    }

    /// Cut at every byte, and with every byte replaced: an error or a reading, never a panic.
    #[test]
    fn damage_does_not_panic() {
        for text in [LAW, TIME, TABLE] {
            for res in [-1, 1, 2, 3, 4, 5, 6, 8] {
                for at in 0..text.len() {
                    let _ = parse(&text[..at], res);
                    for by in *b"\0 \n!-9eE," {
                        let mut damaged = text.as_bytes().to_vec();
                        damaged[at] = by;
                        if let Ok(irf) = parse(&String::from_utf8_lossy(&damaged), res) {
                            assert!(!irf.banks.is_empty());
                            let _ = irf.banks[0].widths(true, 33.0);
                        }
                    }
                }
            }
        }
    }
}
