//! Merged powder patterns: 2θ (degrees) or time of flight (µs), intensity and optional standard
//! uncertainty, from text or from NXazint1d files; and instrument resolution files.

use std::fmt::Write as _;
use std::path::Path;

mod azint;
pub mod cif;
mod coefficients;
mod crystal;
mod distances;
mod gsas;
mod gsas_instrument;
mod instprm;
mod intensities;
mod irf;
mod uxd;
mod volume;

pub use azint::{Azint, Loaded, Quantity, frames, is_hdf5, quantities};
pub use coefficients::{Coefficient, USUAL_COLUMNS};
pub use crystal::{CrystalData, CrystalFile, Measured, Spot};
pub use distances::Distances;
pub use gsas_instrument::{
    GsasBank, GsasIncident, GsasInstrument, GsasProfile, is_gsas_instrument, read_gsas_instrument,
};
pub use instprm::{InstprmBank, read_instprm};
pub use intensities::{Beam, Indexed, Intensities, IntensityFormat, Observation};
pub use irf::{Bank, Form, Irf, Law, Resolution, TangentLaw, TimeOfFlight};
pub use uxd::{Uxd, UxdError};
pub use volume::{Grid, Volume, volume};

#[derive(Clone, Debug, PartialEq)]
pub struct Pattern {
    pub two_theta: Vec<f64>,
    pub intensity: Vec<f64>,
    pub sigma: Option<Vec<f64>>,
}

#[derive(Debug, thiserror::Error)]
pub enum PatternError {
    #[error("cannot read {path}: {source}")]
    Read {
        path: String,
        source: std::io::Error,
    },
    #[error("line {line}: {reason}")]
    Line { line: usize, reason: &'static str },
    #[error("pattern has fewer than two points")]
    TooShort,
    #[error("{0}")]
    Content(String),
}

/// The number of a line, from 1, and the columns in it.
type Row = (usize, Vec<f64>);

fn is_cif(line: &str) -> bool {
    line.get(..5)
        .is_some_and(|start| start.eq_ignore_ascii_case("data_"))
}

impl Pattern {
    /// Columns are separated by blanks or commas; lines starting with `#` are comments, as is the
    /// first line `XYDATA` of times of flight. Zeros without an uncertainty at either end lie
    /// outside what was measured and are left out. A `.uxd` file is known by its first keyword,
    /// one of GSAS by its line `BANK`, and one of G(r) by the settings before its points.
    pub fn parse(text: &str) -> Result<Self, PatternError> {
        if uxd::is_uxd(text) {
            return Uxd::in_order(text).map(|read| read.pattern);
        }
        match gsas::rows(text).or_else(|| distances::rows(text)) {
            Some(rows) => Self::from_rows(rows?),
            None => Self::from_rows(Self::rows(text)?),
        }
    }

    fn rows(text: &str) -> Result<Vec<Row>, PatternError> {
        let mut rows = Vec::new();
        for (index, raw) in text.lines().enumerate() {
            let line = index + 1;
            let fail = |reason| PatternError::Line { line, reason };
            let trimmed = raw.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') || trimmed == "XYDATA" {
                continue;
            }
            if rows.is_empty() && is_cif(trimmed) {
                return Err(fail(
                    "this is a CIF, which is read as a structure and not as data",
                ));
            }
            let values = trimmed
                .split([' ', '\t', ','])
                .filter(|field| !field.is_empty())
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| fail("not a number"))?;
            rows.push((line, values));
        }
        Ok(rows)
    }

    fn from_rows(rows: Vec<Row>) -> Result<Self, PatternError> {
        let mut two_theta: Vec<f64> = Vec::new();
        let mut intensity = Vec::new();
        let mut sigma = Vec::new();
        let mut columns = None;
        let mut unmeasured = None;
        for (line, values) in rows {
            let fail = |reason| PatternError::Line { line, reason };
            if !(2..=3).contains(&values.len()) {
                return Err(fail("expected 2 or 3 columns"));
            }
            if *columns.get_or_insert(values.len()) != values.len() {
                return Err(fail("column count changes"));
            }
            if values.iter().any(|value| !value.is_finite()) {
                return Err(fail("non-finite value"));
            }
            if two_theta.last().is_some_and(|last| values[0] <= *last) {
                return Err(fail(
                    "the first column (2theta, time or energy) is not strictly increasing",
                ));
            }
            if values[1..] == [0.0, 0.0] {
                if !two_theta.is_empty() {
                    unmeasured.get_or_insert(line);
                }
                continue;
            }
            if let Some(line) = unmeasured {
                let reason = "sigma must be positive between measured points";
                return Err(PatternError::Line { line, reason });
            }
            two_theta.push(values[0]);
            intensity.push(values[1]);
            if let Some(&value) = values.get(2) {
                if value <= 0.0 {
                    return Err(fail("sigma must be positive"));
                }
                sigma.push(value);
            }
        }
        if two_theta.len() < 2 {
            return Err(PatternError::TooShort);
        }
        Ok(Self {
            two_theta,
            intensity,
            sigma: (!sigma.is_empty()).then_some(sigma),
        })
    }

    /// Text alone; [`Loaded::read`] also reads the pattern of an area detector from HDF5.
    pub fn read(path: &Path) -> Result<Self, PatternError> {
        Self::read_with_remark(path).map(|(pattern, _)| pattern)
    }

    fn read_with_remark(path: &Path) -> Result<(Self, Option<String>), PatternError> {
        if azint::hdf5(path)? {
            let reason = "an HDF5 file cannot be read here, only columns of text";
            return Err(PatternError::Content(reason.into()));
        }
        let text = text(path).map_err(|source| PatternError::Read {
            path: path.display().to_string(),
            source,
        })?;
        if uxd::is_uxd(&text) {
            return Uxd::in_order(&text).map(|read| (read.pattern, read.remark));
        }
        Ok((Self::parse(&text)?, None))
    }

    /// Keep the points with `min <= 2θ <= max`.
    #[must_use]
    pub fn window(&self, min: f64, max: f64) -> Self {
        let keep: Vec<usize> = (0..self.two_theta.len())
            .filter(|&i| (min..=max).contains(&self.two_theta[i]))
            .collect();
        let pick = |values: &[f64]| keep.iter().map(|&i| values[i]).collect();
        Self {
            two_theta: pick(&self.two_theta),
            intensity: pick(&self.intensity),
            sigma: self.sigma.as_deref().map(pick),
        }
    }
}

/// The text of a file that a program or a person wrote, by [`decoded`].
pub fn text(path: &Path) -> std::io::Result<String> {
    std::fs::read(path).map(decoded)
}

/// UTF-8, UTF-16 with its mark, or else Latin-1, which gives every byte a letter.
#[must_use]
pub fn decoded(bytes: Vec<u8>) -> String {
    let wide = |of: fn([u8; 2]) -> u16| {
        let units: Vec<u16> = (bytes[2..].as_chunks::<2>().0.iter())
            .map(|pair| of(*pair))
            .collect();
        String::from_utf16_lossy(&units)
    };
    match bytes.as_slice() {
        [0xff, 0xfe, ..] => wide(u16::from_le_bytes),
        [0xfe, 0xff, ..] => wide(u16::from_be_bytes),
        [0xef, 0xbb, 0xbf, rest @ ..] => decoded(rest.to_vec()),
        _ => String::from_utf8(bytes).unwrap_or_else(|error| {
            error
                .as_bytes()
                .iter()
                .map(|own| char::from(*own))
                .collect()
        }),
    }
}

/// Text table with one `#` header line; values round-trip exactly.
#[must_use]
pub fn table(header: &[&str], columns: &[&[f64]]) -> String {
    let mut text = format!("# {}\n", header.join(" "));
    let rows = columns.first().map_or(0, |column| column.len());
    for row in 0..rows {
        for (index, column) in columns.iter().enumerate() {
            let separator = if index == 0 { "" } else { " " };
            let _ = write!(text, "{separator}{}", column[row]);
        }
        text.push('\n');
    }
    text
}

/// The same for the program that reads files of the ending of `path`: `.itx` is Igor Text, with
/// one wave for a column; `.tsv` has tabs and a line of titles, for KaleidaGraph and spreadsheets;
/// any other is that of [`table`].
#[must_use]
pub fn table_for(path: &Path, header: &[&str], columns: &[&[f64]]) -> String {
    let ending = path.extension().and_then(|own| own.to_str());
    match ending.map(str::to_ascii_lowercase).as_deref() {
        Some("itx") => {
            let numbers = delimited(columns);
            format!(
                "IGOR\nWAVES/D {}\nBEGIN\n{numbers}END\n\n",
                header.join(", ")
            )
        }
        Some("tsv") => header.join("\t") + "\n" + &delimited(columns),
        _ => table(header, columns),
    }
}

fn delimited(columns: &[&[f64]]) -> String {
    let rows = columns.first().map_or(0, |column| column.len());
    let line = |row: usize| {
        let own: Vec<String> = columns.iter().map(|own| own[row].to_string()).collect();
        own.join("\t") + "\n"
    };
    (0..rows).map(line).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_code_of_a_text_is_told() {
        let wanted = "2θ of Müller, 1.54 Å";
        let units = |of: fn(u16) -> [u8; 2]| wanted.encode_utf16().flat_map(of).collect::<Vec<_>>();
        let marked = |mark: &[u8], own: &[u8]| decoded([mark, own].concat());
        assert_eq!(decoded(wanted.into()), wanted);
        assert_eq!(marked(&[0xef, 0xbb, 0xbf], wanted.as_bytes()), wanted);
        assert_eq!(marked(&[0xff, 0xfe], &units(u16::to_le_bytes)), wanted);
        assert_eq!(marked(&[0xfe, 0xff], &units(u16::to_be_bytes)), wanted);
        assert_eq!(decoded(b"M\xfcller, 1.54 \xc5".to_vec()), "Müller, 1.54 Å");
    }

    #[test]
    fn igor_gets_a_wave_and_kaleidagraph_a_titled_column() {
        let columns: [&[f64]; 2] = [&[10.0, 10.5], &[3.0, f64::NAN]];
        let text = table_for(Path::new("a.itx"), &["two_theta", "observed"], &columns);
        let known = "IGOR\nWAVES/D two_theta, observed\nBEGIN\n10\t3\n10.5\tNaN\nEND\n\n";
        assert_eq!(text, known);
        let text = table_for(Path::new("a.TSV"), &["two_theta", "observed"], &columns);
        assert_eq!(text, "two_theta\tobserved\n10\t3\n10.5\tNaN\n");
    }

    #[test]
    fn a_text_in_another_code_keeps_its_numbers() {
        let path = std::env::temp_dir().join(format!("hrpd-io-text-{}", std::process::id()));
        std::fs::write(&path, b"# in \xc5\n1 2\n").unwrap();
        let read = text(&path);
        std::fs::remove_file(&path).unwrap();
        assert!(read.unwrap().ends_with("\n1 2\n"));
        assert!(text(&path).is_err());
    }

    #[test]
    fn parses_two_and_three_columns() {
        let pattern = Pattern::parse("# a\n1,2\n2 3\n").unwrap();
        assert_eq!(pattern.sigma, None);
        let pattern = Pattern::parse("1 2 0.5\n2 3 0.6\n").unwrap();
        assert_eq!(pattern.sigma, Some(vec![0.5, 0.6]));
    }

    #[test]
    fn g_of_r_is_read_after_the_settings_of_its_program() {
        let folder = std::env::temp_dir().join(format!("hrpd-io-distances-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let both = |name: &str, text: &str| {
            let path = folder.join(name);
            std::fs::write(&path, text).unwrap();
            (Distances::of(&path), Pattern::read(&path).unwrap())
        };
        let made = Pattern {
            two_theta: vec![0.1, 0.2],
            intensity: vec![-0.5, 1.5],
            sigma: Some(vec![0.03, 0.04]),
        };
        let bare = Pattern {
            sigma: None,
            ..made.clone()
        };

        let settings = "title=made\nqmin=0.5    qmax=20.5    qgrid=0\noptqmax=18\n";
        let marker = "##### start data\n#S 1    G(r)\n#L r(A)    G(r)    d_r    d_Gr\n";
        let four = format!("{settings}{marker} 0.1 -0.5 0 0.03\n 0.2 1.5 0 0.04\n");
        let (told, read) = both("x2.txt", &four);
        assert_eq!((told.unwrap().qmax, &read), (Some(20.5), &made));
        let unknown = four.replace("0.03", "0").replace("0.04", "0");
        assert_eq!(both("x2.txt", &unknown).1, bare);

        let settings =
            "[DEFAULT]\nversion = 2\nmode = neutron\nqmaxinst = 26.5\nqmax = 26.0\nqdamp=0.03\n";
        for marker in ["#### start data\n#S 1\n", ""] {
            let text = format!("{settings}\n{marker}0.1 -0.5\n0.2 1.5\n");
            let wanted = Distances {
                qmax: Some(26.0),
                qdamp: Some(0.03),
                probe: Some("neutron"),
                ..Distances::default()
            };
            assert_eq!(both("x3.txt", &text), (Some(wanted), bare.clone()));
        }

        let latin = [b"sample=5 \xb5m, 20 \xb0C\n".as_slice(), four.as_bytes()].concat();
        let path = folder.join("latin.gr");
        std::fs::write(&path, latin).unwrap();
        assert_eq!(Loaded::read(&path, None).unwrap().pattern, made);

        let plain = "0.1 -0.5\n0.2 1.5\n";
        assert_eq!(both("plain.GR", plain), (Some(Distances::default()), bare));
        assert_eq!(both("plain.xy", plain).0, None);
        std::fs::remove_dir_all(&folder).unwrap();
    }

    #[test]
    fn a_cif_is_named_as_one() {
        let refused = Pattern::parse("# of a database\ndata_NAC\n_cell_length_a 10\n");
        let reason = refused.unwrap_err().to_string();
        assert!(reason.starts_with("line 2: this is a CIF"), "{reason}");
    }

    #[test]
    fn rejects_bad_input() {
        for text in ["1 2\n1 3\n", "1 2\n2 3 1\n", "1 2 0\n", "1 x\n", "1 2\n"] {
            assert!(Pattern::parse(text).is_err(), "{text:?}");
        }
    }

    #[test]
    fn zeros_without_uncertainty_are_left_out_at_the_ends() {
        let text = "XYDATA\n# made\n1 0 0\n2 0 0\n3 5 1\n4 0 1\n5 6 1\n6 0 0\n7 0 0\n";
        let pattern = Pattern::parse(text).unwrap();
        assert_eq!(pattern.two_theta, [3.0, 4.0, 5.0]);
        let error = Pattern::parse("1 5 1\n2 0 0\n3 6 1\n").unwrap_err();
        assert!(error.to_string().starts_with("line 2: sigma"), "{error}");
    }

    /// The columns mythen-reduce's `write_xye` prints.
    #[test]
    fn reads_a_mythen_reduce_file() {
        let text = "0.901500 1.2345678e2 3.2500000e0\n\
                    0.904500 9.8765432e1 2.8000000e0\n\
                    0.907500 0.0000000e0 1.0000000e-3\n";
        let pattern = Pattern::parse(text).unwrap();
        assert_eq!(pattern.two_theta, [0.9015, 0.9045, 0.9075]);
        assert_eq!(pattern.intensity, [123.45678, 98.765432, 0.0]);
        assert_eq!(pattern.sigma, Some(vec![3.25, 2.8, 0.001]));
    }
}
