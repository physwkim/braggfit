//! Instrument parameter files of GSAS (`.prm`, `.ins`, `.inst`), after the section "Instrument
//! Parameter File" of its manual (Larson & Von Dreele, Los Alamos report LAUR 86-748, 2004).

#[derive(Clone, Debug, Default, PartialEq)]
pub struct GsasBank {
    pub number: usize,
    /// DIFC, DIFA and ZERO in µs, or two wavelengths in Å and the zero in centidegrees.
    pub constants: [f64; 3],
    pub polarization: Option<f64>,
    /// IPOLA, which of the functions of the polarization it is for.
    pub polarization_kind: i32,
    /// Of the second line to the first.
    pub ratio: Option<f64>,
    /// Scattering angle of a bank of times of flight, degrees.
    pub two_theta: Option<f64>,
    pub incident: Option<GsasIncident>,
    /// The first is the one that the instrument starts with.
    pub profiles: Vec<GsasProfile>,
}

/// The function of the incident intensity; there is none for `kind` 0.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct GsasIncident {
    pub kind: i32,
    /// Milliseconds or degrees.
    pub range: [f64; 2],
    pub coefficients: Vec<f64>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct GsasProfile {
    pub kind: i32,
    pub coefficients: Vec<f64>,
    /// The character that ties its records together.
    mark: char,
}

#[derive(Clone, Debug, PartialEq)]
pub struct GsasInstrument {
    /// HTYPE, as PXCR: powder, X-rays, constant wavelength.
    pub histogram: String,
    pub banks: Vec<GsasBank>,
}

/// Whether the text has the records of such a file, whatever its name ends with.
#[must_use]
pub fn is_gsas_instrument(text: &str) -> bool {
    let is = |line: &str| line.starts_with("INS ") && columns(line, 6, 12).trim() == "HTYPE";
    text.lines().any(is)
}

pub fn read_gsas_instrument(text: &str) -> Result<GsasInstrument, String> {
    let mut histogram = None;
    let mut banks: Vec<GsasBank> = Vec::new();
    for (index, line) in text.lines().enumerate() {
        if !line.starts_with("INS ") {
            continue;
        }
        let words = |error: String| format!("line {}: {error}", index + 1);
        let (key, rest) = (columns(line, 6, 12), columns(line, 12, usize::MAX));
        let own = columns(line, 4, 6).trim();
        if own.is_empty() {
            if key.trim() == "HTYPE" {
                histogram = rest.split_whitespace().next().map(str::to_owned);
            }
            continue;
        }
        // Records of other kinds may have letters there.
        let Ok(number) = own.parse::<usize>() else {
            continue;
        };
        let at = banks.iter().position(|bank| bank.number == number);
        let at = at.unwrap_or_else(|| {
            banks.push(GsasBank {
                number,
                ..GsasBank::default()
            });
            banks.len() - 1
        });
        banks[at].take(key, rest).map_err(words)?;
    }
    let histogram = histogram.ok_or("it has no record INS   HTYPE")?;
    banks.sort_by_key(|bank| bank.number);
    if banks.is_empty() {
        return Err("it has the records of no bank".into());
    }
    for bank in &banks {
        bank.whole()
            .map_err(|error| format!("bank {}: {error}", bank.number))?;
    }
    Ok(GsasInstrument { histogram, banks })
}

impl GsasBank {
    fn take(&mut self, key: &str, rest: &str) -> Result<(), String> {
        match key.trim() {
            "ICONS" => {
                // The fourth is a gap in which experiment files have marks.
                let own = numbers(rest, &[10, 10, 10, 10, 10, 5, 10])?;
                let own = |at: usize| own.get(at).copied().flatten();
                self.constants = [0, 1, 2].map(|at| own(at).unwrap_or_default());
                self.polarization = own(4);
                self.polarization_kind = whole(own(5).unwrap_or_default())?;
                self.ratio = own(6);
            }
            "BNKPAR" => {
                let own = numbers(rest, &[10; 5])?;
                self.two_theta = own.get(1).copied().flatten();
            }
            "I ITYP" => {
                let own = numbers(rest, &[5, 10, 10])?;
                let own = |at: usize| own.get(at).copied().flatten().unwrap_or_default();
                let incident = self.incident.get_or_insert_default();
                incident.kind = whole(own(0))?;
                incident.range = [own(1), own(2)];
            }
            key if key.starts_with("ICOFF") => {
                let into = &mut self.incident.get_or_insert_default().coefficients;
                row(into, key.chars().nth(5), rest)?;
            }
            _ if key.starts_with("PRCF") => {
                let mut ends = key.chars().skip(4);
                let (mark, at) = (ends.next().unwrap_or(' '), ends.next());
                if at.is_none_or(|at| at == ' ') {
                    let own = numbers(rest, &[5, 5, 10])?;
                    let own = |at: usize| own.get(at).copied().flatten();
                    let (Some(kind), Some(count)) = (own(0), own(1)) else {
                        return Err("a profile has a type and a number of coefficients".into());
                    };
                    let count = usize::try_from(whole(count)?).ok().filter(|n| *n <= 36);
                    let count = count.ok_or("a profile has at most 36 coefficients")?;
                    self.profiles.push(GsasProfile {
                        kind: whole(kind)?,
                        coefficients: vec![f64::NAN; count],
                        mark,
                    });
                    return Ok(());
                }
                let mut profiles = self.profiles.iter_mut().rev();
                let profile = profiles.find(|own| own.mark == mark);
                let profile = profile.ok_or("coefficients before the type of their profile")?;
                let count = profile.coefficients.len();
                row(&mut profile.coefficients, at, rest)?;
                profile.coefficients.truncate(count);
            }
            _ => {}
        }
        Ok(())
    }

    fn whole(&self) -> Result<(), String> {
        for own in &self.profiles {
            if own.coefficients.iter().any(|value| value.is_nan()) {
                return Err(format!(
                    "the profile of type {} has fewer than its {} coefficients",
                    own.kind,
                    own.coefficients.len()
                ));
            }
        }
        let incident = self.incident.iter().flat_map(|own| &own.coefficients);
        if incident.copied().any(f64::is_nan) {
            return Err("the incident intensity lacks coefficients between others".into());
        }
        match self.constants[0] > 0.0 {
            true => Ok(()),
            false => Err("it has no wavelength or DIFC (record ICONS)".into()),
        }
    }
}

fn columns(line: &str, from: usize, to: usize) -> &str {
    let at = |count| line.char_indices().nth(count).map_or(line.len(), |c| c.0);
    &line[at(from)..at(to)]
}

/// The four numbers of a row that counts from 1.
fn row(into: &mut Vec<f64>, at: Option<char>, rest: &str) -> Result<(), String> {
    let at = at.and_then(|at| at.to_digit(10)).filter(|at| *at > 0);
    let start = 4 * (at.ok_or("the coefficients have no row number")? as usize - 1);
    for (index, value) in numbers(rest, &[15; 4])?.into_iter().enumerate() {
        let Some(value) = value else { continue };
        if into.len() <= start + index {
            into.resize(start + index + 1, f64::NAN);
        }
        into[start + index] = value;
    }
    Ok(())
}

/// By the columns of the manual where the numbers keep to them, else in their order: many files
/// were typed by hand.
fn numbers(text: &str, widths: &[usize]) -> Result<Vec<Option<f64>>, String> {
    let number = |word: &str| {
        let own = word.replace(['D', 'd'], "E").parse::<f64>().ok();
        own.filter(|value| value.is_finite())
    };
    let letters: Vec<char> = text.chars().collect();
    let mut fixed = Vec::new();
    let mut start = 0;
    for width in widths {
        let end = start + width;
        let cut = (letters.get(end - 1).zip(letters.get(end)))
            .is_some_and(|(a, b)| !a.is_whitespace() && !b.is_whitespace());
        let field = columns(text, start, end).trim();
        fixed.push(match field {
            "" => Some(None),
            _ => number(field).map(Some),
        });
        if cut {
            fixed.push(None);
        }
        start = end;
    }
    if let Some(own) = fixed.into_iter().collect::<Option<Vec<_>>>() {
        return Ok(own);
    }
    let words = text.split_whitespace().take(widths.len());
    let read = |word: &str| number(word).ok_or_else(|| format!("{word:?} is not a number"));
    words.map(|word| read(word).map(Some)).collect()
}

fn whole(value: f64) -> Result<i32, String> {
    let text = value.to_string();
    text.parse()
        .map_err(|_| format!("{text} is not a whole number"))
}

#[cfg(test)]
mod tests {
    use super::*;

    const ANGLES: &str = "            123456789012345678901234567890123456789012345678901234567890\r\n\
        INS   BANK      1\r\n\
        INS   HTYPE   PXCR\r\n\
        INS  1 ICONS  1.540600  1.544400     -1.25         0      0.75    0      0.45\r\n\
        INS  1I HEAD  made up\r\n\
        INS  1I ITYP    0    0.0000  180.0000         1\r\n\
        INS  1PRCF1     3    6   0.00500\r\n\
        INS  1PRCF11   0.300000E+01  -0.200000E+01   0.400000E+01   0.000000E+00\r\n\
        INS  1PRCF12   0.150000E+01   0.250000E+01\r\n\
        INS  1PRCF2     1    2   0.00500\r\n\
        INS  1PRCF21   0.700000E+01   0.800000E+01\r\n";

    #[test]
    fn records_are_read_by_their_columns() {
        let read = read_gsas_instrument(ANGLES).unwrap();
        assert_eq!(read.histogram, "PXCR");
        let [bank] = &read.banks[..] else {
            panic!("{read:?}");
        };
        assert_eq!(bank.constants, [1.5406, 1.5444, -1.25]);
        assert_eq!(bank.polarization, Some(0.75));
        assert_eq!((bank.polarization_kind, bank.ratio), (0, Some(0.45)));
        let own: Vec<_> = bank
            .profiles
            .iter()
            .map(|p| (p.kind, &p.coefficients[..]))
            .collect();
        let first = [3.0, -2.0, 4.0, 0.0, 1.5, 2.5];
        assert_eq!(own, [(3, &first[..]), (1, &[7.0, 8.0][..])]);
        assert!(is_gsas_instrument(ANGLES));
        assert!(!is_gsas_instrument(
            "TITL a crystal\nCELL 0.71 5 5 5 90 90 90\n"
        ));
    }

    #[test]
    fn records_typed_out_of_their_columns_are_read_in_order() {
        let text = "INS   HTYPE   PNTR\n\
                    INS  2 ICONS  4800.5 -1.5   3.25\n\
                    INS  2BNKPAR 1.0 90.0 0.0\n\
                    INS  2PRCF  3 5 0.01\n\
                    INS  2PRCF 1 1.0 2.0 3.0 4.0\n\
                    INS  2PRCF 2 5.0\n";
        let read = read_gsas_instrument(text).unwrap();
        let bank = &read.banks[0];
        assert_eq!(bank.number, 2);
        assert_eq!(bank.constants, [4800.5, -1.5, 3.25]);
        assert_eq!(bank.two_theta, Some(90.0));
        assert_eq!(bank.profiles[0].coefficients, [1.0, 2.0, 3.0, 4.0, 5.0]);
    }

    #[test]
    fn a_file_that_lacks_something_is_refused_with_its_place() {
        let without = |from: &str, to: &str| {
            assert!(ANGLES.contains(from));
            read_gsas_instrument(&ANGLES.replace(from, to)).unwrap_err()
        };
        assert!(without("HTYPE", "OTHER").contains("HTYPE"));
        assert!(without("1.540600", "        ").contains("bank 1: it has no wavelength"));
        assert!(without("1.540600", "1.54o600").contains("line 4"));
        let short = without("INS  1PRCF12", "INS  1OTHER2");
        assert!(short.contains("fewer than its 6"), "{short}");
        assert!(read_gsas_instrument("nothing\n").is_err());
    }
}
