//! Lists of peaks as other programs that look for a cell read them, by their public descriptions.

use std::fmt::Write as _;
use std::path::Path;

/// The wavelength (Å) that TREOR, McMaille and CRYSFIRE take spacings to be of.
const COPPER: f64 = 1.5406;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IndexingProgram {
    Dicvol,
    Treor,
    Ito,
    McMaille,
    Crysfire,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IndexingLine {
    /// Å.
    pub d: f64,
    /// Of 2θ in degrees where the list has a wavelength, else of d.
    pub error: f64,
    pub intensity: f64,
}

/// The lines that a cell has to explain.
#[derive(Clone, Debug, PartialEq)]
pub struct IndexingList {
    pub name: String,
    /// Of a pattern by angles, in Å.
    pub wavelength: Option<f64>,
    pub lines: Vec<IndexingLine>,
}

fn two_theta(d: f64, wavelength: f64) -> Option<f64> {
    let sine = 0.5 * wavelength / d;
    (sine < 1.0).then(|| 2.0 * sine.asin().to_degrees())
}

impl IndexingProgram {
    /// By the ending: `.dic`, `.tre`, `.ito`, `.mcm` and `.cdt`.
    #[must_use]
    pub fn of(path: &Path) -> Option<Self> {
        let ending = path.extension()?.to_str()?.to_ascii_lowercase();
        Some(match ending.as_str() {
            "dic" => Self::Dicvol,
            "tre" => Self::Treor,
            "ito" => Self::Ito,
            "mcm" => Self::McMaille,
            "cdt" => Self::Crysfire,
            _ => return None,
        })
    }

    /// The input file, with the usual settings of the program.
    pub fn input(self, list: &IndexingList) -> Result<String, String> {
        let mut lines = list.lines.clone();
        lines.sort_by(|one, other| other.d.total_cmp(&one.d));
        let greatest = lines.iter().map(|own| own.intensity).fold(0.0, f64::max);
        let share = |own: &IndexingLine| match greatest > 0.0 {
            true => (1000.0 * own.intensity / greatest).max(1.0),
            false => 1000.0,
        };
        // Angles as they are, and spacings as they are where there are none.
        let place = |own: &IndexingLine| match list.wavelength {
            Some(wavelength) => two_theta(own.d, wavelength).unwrap_or(f64::NAN),
            None => own.d,
        };
        let title: String = (list.name.chars())
            .map(|own| match own.is_ascii_graphic() && own != '"' {
                true => own,
                false => '_',
            })
            .take(40)
            .collect();
        let wavelength = list.wavelength.unwrap_or(COPPER);
        let mut text = String::new();
        let _ = match self {
            Self::Dicvol => {
                let (count, kind) = (
                    lines.len().min(20),
                    2 + i32::from(list.wavelength.is_none()),
                );
                let _ = write!(
                    text,
                    "peaks of {title}\n{count} {kind} 1 1 1 1 1 1\n0 0 0 0 0 0 0\n\
                     {wavelength:.6} 0 0 0\n1 0 0 0 0 0\n"
                );
                lines.iter().try_for_each(|own| {
                    writeln!(text, "{:.5} {:.5}", place(own), own.error.max(1.0e-5))
                })
            }
            Self::Treor => {
                let _ = writeln!(text, " peaks of {title}");
                for own in &lines {
                    let _ = writeln!(text, "{:16.6}   {:4.0}", own.d, share(own));
                }
                write!(text, "\nCHOICE=4,\nVOL=-2000,\nEND*\n")
            }
            Self::Ito => {
                let _ = write!(text, "peaks of {title}\n{:20}{wavelength:10.5}\n0\n", "9");
                for own in &lines {
                    let _ = writeln!(text, "{:10.5}", place(own));
                }
                write!(text, "0\nEND\n")
            }
            Self::McMaille => {
                let _ = write!(
                    text,
                    "peaks of {title}\n{wavelength:.6} 0.0 3\n! place, intensity\n"
                );
                (lines.iter())
                    .try_for_each(|own| writeln!(text, "{:.5} {:.1}", place(own), share(own)))
            }
            Self::Crysfire => {
                let angles: Vec<_> = (lines.iter())
                    .filter_map(|own| Some((two_theta(own.d, wavelength)?, share(own))))
                    .collect();
                let _ = write!(
                    text,
                    "\"CRYS v9.30c dataset, saved as {title}\"\n\"\"\n\
                     \"To use with CRYS versions prior to v9.30, delete these first 3 lines\"\n\
                     \"{title}\",{},0,0,0,0,{wavelength:.6},0,1,\"P\"\n",
                    angles.len()
                );
                lines.truncate(angles.len());
                (angles.iter())
                    .try_for_each(|(at, share)| writeln!(text, "0,0,0,0,{at:.5},{share:.1}"))
            }
        };
        match lines.is_empty() {
            true => Err("there is no peak in use that has a spacing".into()),
            false => Ok(text),
        }
    }
}

/// How far the volume of a line may be off the one of its cell, as a part.
const ROUNDED: f64 = 5.0e-3;

/// The cells of a summary of CRYSFIRE, in the order of the file: a, b, c in Å and the angles in
/// degrees. A line has the peaks explained, the figure of merit, the volume, its multiple, the
/// lattice, the program with its time and number, the cell and a remark; the others are passed
/// over.
#[must_use]
pub fn summary_cells(text: &str) -> Vec<[f64; 6]> {
    let cell = |line: &str| {
        let words: Vec<Option<f64>> = (line.split_whitespace())
            .map(|word| {
                word.parse()
                    .ok()
                    .filter(|v: &f64| v.is_finite() && *v > 0.0)
            })
            .collect();
        let told = (*words.get(2)?)?;
        // The number of the solution may stand right before the cell.
        words.get(5..)?.windows(6).find_map(|six| {
            let mut cell = [0.0; 6];
            for (own, word) in cell.iter_mut().zip(six) {
                *own = (*word)?;
            }
            ((volume(&cell) / told - 1.0).abs() < ROUNDED).then_some(cell)
        })
    };
    text.lines().filter_map(cell).collect()
}

fn volume([a, b, c, angles @ ..]: &[f64; 6]) -> f64 {
    let [x, y, z] = angles.map(|angle| angle.to_radians().cos());
    a * b * c * (1.0 - x * x - y * y - z * z + 2.0 * x * y * z).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_summary_gives_the_cells_whose_volume_is_the_one_told() {
        let text = "\
I20  FOM       Vol       V/V1 BL Program       Date     Time    soln    a  b  c
20  91.30      71.914  1.00 P ONEv1/log   1Jan20 02:40:54 Cub__1  4.1585   4.1585   4.1585  90.000  90.000  90.000
20  50.2      143.83   2.00 P TWOv6.20h   1Jan20 02:28:02     22  5.8810   5.8810   4.1585  90.000  90.000  90.000 oxide 2
19  40.0       99.0    1.00 P TWOv6.20h   1Jan20 02:28:02     23  5.8810   5.8810   4.1585  90.000  90.000  90.000
18  20.0      124.563  1.00 P TWO/log     1Jan20 02:28:02 Hex__1  5.8810   5.8810   4.1585  90.000  90.000 120.000
";
        assert_eq!(
            summary_cells(text),
            [
                [4.1585, 4.1585, 4.1585, 90.0, 90.0, 90.0],
                [5.8810, 5.8810, 4.1585, 90.0, 90.0, 90.0],
                [5.8810, 5.8810, 4.1585, 90.0, 90.0, 120.0],
            ]
        );
        assert!(summary_cells("2.0 3.0\n").is_empty());
    }

    fn list(wavelength: Option<f64>) -> IndexingList {
        let line = |d, intensity| IndexingLine {
            d,
            error: 0.02,
            intensity,
        };
        IndexingList {
            name: "lab \"6\"".into(),
            wavelength,
            lines: vec![line(2.0, 50.0), line(4.0, 200.0), line(0.6, 10.0)],
        }
    }

    #[test]
    fn each_program_gets_the_lines_in_its_own_columns() {
        let of = |program: IndexingProgram| program.input(&list(Some(1.0))).unwrap();
        let dicvol = of(IndexingProgram::Dicvol);
        let lines: Vec<_> = dicvol.lines().collect();
        assert_eq!(lines[1], "3 2 1 1 1 1 1 1");
        assert_eq!(lines[3], "1.000000 0 0 0");
        assert_eq!(
            lines[5..],
            ["14.36151 0.02000", "28.95502 0.02000", "112.88538 0.02000"]
        );
        let ito = of(IndexingProgram::Ito);
        let lines: Vec<_> = ito.lines().collect();
        assert_eq!(&lines[1][20..], "   1.00000");
        assert_eq!(
            lines[3..],
            ["  14.36151", "  28.95502", " 112.88538", "0", "END"]
        );
        let treor = of(IndexingProgram::Treor);
        let lines: Vec<_> = treor.lines().collect();
        assert_eq!(lines[1], "        4.000000   1000");
        assert_eq!(lines[4..], ["", "CHOICE=4,", "VOL=-2000,", "END*"]);
        let mcmaille = of(IndexingProgram::McMaille);
        assert!(mcmaille.ends_with(
            "0.0 3\n! place, intensity\n14.36151 1000.0\n28.95502 250.0\n112.88538 50.0\n"
        ));
        let crysfire = of(IndexingProgram::Crysfire);
        assert!(
            crysfire
                .contains("\n\"lab__6_\",3,0,0,0,0,1.000000,0,1,\"P\"\n0,0,0,0,14.36151,1000.0\n")
        );
    }

    #[test]
    fn spacings_stay_spacings_where_the_program_takes_them() {
        let of = |program: IndexingProgram| program.input(&list(None)).unwrap();
        assert!(of(IndexingProgram::Dicvol).contains("\n3 3 1 1 1 1 1 1\n"));
        assert!(
            of(IndexingProgram::Dicvol)
                .ends_with("\n4.00000 0.02000\n2.00000 0.02000\n0.60000 0.02000\n")
        );
        assert!(of(IndexingProgram::Ito).contains("\n   4.00000\n   2.00000\n   0.60000\n"));
        // 2 asin(1.5406 / 8); 0.6 Å has no angle at this wavelength.
        let crysfire = of(IndexingProgram::Crysfire);
        assert!(crysfire.contains("_\",2,0,0,0,0,1.540600,0,1,\"P\"\n0,0,0,0,22.20619,1000.0\n"));
        let empty = IndexingList {
            lines: Vec::new(),
            ..list(None)
        };
        assert!(IndexingProgram::Treor.input(&empty).is_err());
    }
}
