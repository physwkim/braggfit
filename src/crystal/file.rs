//! What the files of other programs tell of a crystal.

use std::fmt::{Result as Written, Write};
use std::path::PathBuf;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::lattice::{Matrix, metric};
use crate::crystal::symmetry::read;
use crate::crystal::ub::{AskOrientation, Orientation, orientation};
use crate::crystal::{CrystalError, refuse};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskFile {
    /// By its ending: `.p4p` of SAINT, `.m50` of Jana or `.x` of DENZO.
    pub file: PathBuf,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct CellOf {
    /// a b c α β γ, Å and degrees.
    pub cell: [f64; 6],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sigma: Option<[f64; 6]>,
    pub volume: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub volume_sigma: Option<f64>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct FileOf {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub title: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cell: Option<CellOf>,
    /// Å
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wavelength: Option<f64>,
    /// `X-rays` or `neutrons`
    #[serde(skip_serializing_if = "Option::is_none")]
    pub radiation: Option<&'static str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub operations: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub units: Option<f64>,
    /// Of a modulated structure.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub wave_vectors: Vec<[f64; 3]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub orientation: Option<Orientation>,
    /// What does not agree in the file, and what of it was not read.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub notes: Vec<String>,
}

type Lines<'a> = std::iter::Peekable<std::iter::Enumerate<std::str::Lines<'a>>>;

fn numbers<const N: usize>(line: usize, words: &[&str]) -> Result<[f64; N], String> {
    let own: Option<Vec<f64>> = (words.iter().take(N))
        .map(|word| word.parse().ok().filter(|v: &f64| v.is_finite()))
        .collect();
    own.and_then(|own| own.try_into().ok())
        .ok_or_else(|| format!("line {}: {N} numbers are needed here", line + 1))
}

fn cell(line: usize, words: &[&str]) -> Result<CellOf, String> {
    let cell = numbers(line, words)?;
    let square = crate::crystal::lattice::determinant(
        &metric(cell).map_err(|why| format!("line {}: {why}", line + 1))?,
    );
    Ok(CellOf {
        cell,
        sigma: None,
        volume: square.sqrt(),
        volume_sigma: None,
    })
}

impl FileOf {
    fn turned(&mut self, ub: Matrix) -> Result<(), String> {
        let asked = AskOrientation {
            ub,
            transposed: false,
            multiplied_by: None,
        };
        let found = orientation(&asked).map_err(|why| why.to_string())?;
        if let Some(own) = &self.cell {
            let near = |[from, to]: [usize; 2], within: fn(f64) -> f64| {
                (from..to).all(|i| (found.cell[i] - own.cell[i]).abs() <= within(own.cell[i]))
            };
            if !(near([0, 3], |length| 0.01 * length) && near([3, 6], |_| 1.0)) {
                let note = "the cell of the orientation matrix is another than the one given";
                self.notes.push(note.into());
            }
        }
        self.orientation = Some(found);
        Ok(())
    }
}

/// SAINT, from the parameter file shown in Dix, "Introduction to Integration – SAINT", Bruker
/// users' meeting 2008.
fn p4p(text: &str) -> Result<FileOf, String> {
    let mut own = FileOf::default();
    let mut sigma = None;
    let mut ub: [Option<[f64; 3]>; 3] = [None; 3];
    let mut others = Vec::new();
    for (line, whole) in text.lines().enumerate() {
        let words: Vec<&str> = whole.split_whitespace().collect();
        let Some((&key, rest)) = words.split_first() else {
            continue;
        };
        let key = key.to_ascii_uppercase();
        match key.as_str() {
            "TITLE" if !rest.is_empty() => own.title = Some(rest.join(" ")),
            "CELL" => own.cell = Some(cell(line, rest)?),
            "CELLSD" => {
                let of_volume = rest.get(6).and_then(|word| word.parse::<f64>().ok());
                sigma = Some((numbers::<6>(line, rest)?, of_volume));
            }
            "ORT1" | "ORT2" | "ORT3" => {
                ub[usize::from(key.as_bytes()[3] - b'1')] = Some(numbers(line, rest)?);
            }
            // Target, mean wavelength, then Kα1 and Kα2.
            "SOURCE" => {
                let [mean] = numbers(line, rest.get(1..).unwrap_or_default())?;
                own.wavelength = Some(mean).filter(|own| *own > 0.0);
                own.radiation = Some("X-rays");
            }
            _ => {
                let numbered = |name: &str| {
                    let rest = key.strip_prefix(name).unwrap_or_default();
                    !rest.is_empty() && rest.bytes().all(|own| own.is_ascii_digit())
                };
                if ["CELL", "CELLSD", "ORT"].into_iter().any(numbered) {
                    others.push(key);
                }
            }
        }
    }
    if let (Some(cell), Some((six, of_volume))) = (&mut own.cell, sigma) {
        cell.sigma = Some(six);
        cell.volume_sigma = of_volume;
    }
    if let [Some(a), Some(b), Some(c)] = ub {
        own.turned([a, b, c])?;
    }
    if !others.is_empty() {
        own.notes.push(format!(
            "not read, as of further domains: {}",
            others.join(", ")
        ));
    }
    if own.cell.is_none() && own.orientation.is_none() {
        return Err("no CELL and no ORT1, ORT2 and ORT3".into());
    }
    Ok(own)
}

/// DENZO, from "Understanding the DENZO .x file" in the HKL manual of Gewirth.
fn denzo(text: &str) -> Result<FileOf, String> {
    let lines: Vec<&str> = text.lines().collect();
    if lines.len() < 5 {
        return Err("shorter than the head of a .x file".into());
    }
    let mut own = FileOf {
        title: Some(lines[0].trim().to_owned()).filter(|title| !title.is_empty()),
        radiation: Some("X-rays"),
        ..FileOf::default()
    };
    let words = |line: usize| lines[line].split_whitespace().collect::<Vec<_>>();
    let mut ub = [[0.0; 3]; 3];
    for (i, row) in ub.iter_mut().enumerate() {
        // The other three numbers are the turn alone.
        let six: [f64; 6] = numbers(1 + i, &words(1 + i))?;
        row.copy_from_slice(&six[..3]);
    }
    let [_, _, _, wavelength] = numbers(4, &words(4))?;
    own.wavelength = Some(wavelength);
    // The refined parameters follow the list, which ends with 999.
    for (line, whole) in lines.iter().enumerate().skip(5) {
        let lower = whole.trim().to_ascii_lowercase();
        if let Some(rest) = lower.strip_prefix("unit cell ") {
            let rest: Vec<&str> = rest.split_whitespace().collect();
            own.cell = Some(cell(line, &rest)?);
        } else if let Some(rest) = lower.strip_prefix("space group ") {
            own.group = Some(rest.trim().to_owned());
        }
    }
    own.turned(ub)?;
    Ok(own)
}

/// `1/2-x1` as `1/2-x`.
fn operation(words: &[&str]) -> String {
    let mut whole = words.join(",").to_ascii_lowercase();
    for (own, usual) in [("x1", "x"), ("x2", "y"), ("x3", "z")] {
        whole = whole.replace(own, usual);
    }
    whole
}

/// Jana, from Figure 55 and Table 9 of the manual of JANA98 (Petříček and Dušek, 2000).
fn m50(text: &str) -> Result<FileOf, String> {
    let mut own = FileOf::default();
    let mut lines: Lines<'_> = text.lines().enumerate().peekable();
    let (mut sigma, mut dimensions, mut centred, mut lattice) = (None, 3, false, "P".to_owned());
    let mut rational = Vec::new();
    let mut atoms: Vec<(String, f64)> = Vec::new();
    let mut ended = false;
    while let Some((line, whole)) = lines.next() {
        let words: Vec<&str> = whole.split_whitespace().collect();
        let Some(&first) = words.first() else {
            continue;
        };
        // One command to a line, or several, each with its numbers.
        if first.eq_ignore_ascii_case("end") {
            ended = true;
            break;
        }
        if first.eq_ignore_ascii_case("title") {
            own.title = Some(words[1..].join(" ")).filter(|title| !title.is_empty());
            continue;
        }
        let mut at = 0;
        while at < words.len() {
            let key = words[at].to_ascii_lowercase();
            let rest = &words[at + 1..];
            let one = || numbers::<1>(line, rest).map(|[own]| own);
            at += 1 + match key.as_str() {
                "cell" => {
                    own.cell = Some(cell(line, rest)?);
                    6
                }
                "esdcell" => {
                    let [a, b, c, alpha, gamma, beta] = numbers(line, rest)?;
                    sigma = Some([a, b, c, alpha, beta, gamma]);
                    6
                }
                "lambda" => {
                    let value = one()?;
                    // The sign stood for neutrons in older files.
                    if value < 0.0 {
                        own.radiation = Some("neutrons");
                    }
                    own.wavelength = Some(value.abs()).filter(|own| *own > 0.0);
                    1
                }
                "radtype" => {
                    own.radiation = match one()? {
                        1.0 => Some("X-rays"),
                        2.0 => Some("neutrons"),
                        _ => None,
                    };
                    1
                }
                "ndim" => {
                    dimensions = one()? as usize;
                    1
                }
                "qi" => {
                    own.wave_vectors.push(numbers(line, rest)?);
                    3
                }
                "qr" => {
                    rational.push(numbers::<3>(line, rest)?);
                    3
                }
                "spgroup" => {
                    own.group = rest.first().map(|own| (*own).to_owned());
                    3
                }
                "lattice" => {
                    lattice = rest.first().unwrap_or(&"P").to_ascii_uppercase();
                    1
                }
                "centro" => {
                    centred = true;
                    0
                }
                "symmetry" => {
                    if rest.len() != dimensions {
                        return Err(format!(
                            "line {}: an operation has {dimensions} parts",
                            line + 1
                        ));
                    }
                    own.operations.push(operation(rest));
                    rest.len()
                }
                "unitsnumb" => {
                    own.units = Some(one()?).filter(|own| *own > 0.0);
                    1
                }
                "atom" => {
                    let name = rest.first().copied().unwrap_or_default();
                    atoms.push((name.to_owned(), 0.0));
                    1
                }
                "formula" => {
                    let count = one()?;
                    if let Some(atom) = atoms.last_mut() {
                        atom.1 = count;
                    }
                    1
                }
                "formtab" => {
                    let mut left = one()? as usize;
                    while left > 0 {
                        let Some((_, values)) = lines.next() else {
                            return Err("ends within the table of a form factor".into());
                        };
                        left = left.saturating_sub(values.split_whitespace().count().max(1));
                    }
                    rest.len()
                }
                "twin" => {
                    own.notes
                        .push("the crystal is a twin; its matrices are not read".into());
                    rest.len()
                }
                _ => {
                    // Up to the next command.
                    let number = |word: &&&str| word.parse::<f64>().is_ok();
                    rest.iter().take_while(number).count()
                }
            };
        }
    }
    if !ended {
        return Err("no “end” after the crystal's part".into());
    }
    let Some(cell) = &mut own.cell else {
        return Err("no “cell”".into());
    };
    cell.sigma = sigma.filter(|six| six.iter().any(|own| *own > 0.0));
    for (q, more) in own.wave_vectors.iter_mut().zip(&rational) {
        *q = std::array::from_fn(|i| q[i] + more[i]);
    }
    let words: Vec<String> = (atoms.iter())
        .filter(|(_, count)| *count > 0.0)
        .map(|(name, count)| match *count {
            1.0 => name.clone(),
            _ => format!("{name}{count}"),
        })
        .collect();
    own.formula = Some(words.concat()).filter(|own| !own.is_empty());
    if dimensions == 3 && !own.operations.is_empty() {
        if centred {
            own.operations.push("-x,-y,-z".into());
        }
        match lattice.as_str() {
            "P" => {}
            "X" => own
                .notes
                .push("the centring vectors of the lattice X are not read".into()),
            _ => own.operations.extend(centring(&lattice)),
        }
        own.compare(lattice == "X");
    }
    Ok(own)
}

fn centring(symbol: &str) -> Vec<String> {
    let own: &[&str] = match symbol {
        "A" => &["x,y+1/2,z+1/2"],
        "B" => &["x+1/2,y,z+1/2"],
        "C" => &["x+1/2,y+1/2,z"],
        "I" => &["x+1/2,y+1/2,z+1/2"],
        "F" => &["x,y+1/2,z+1/2", "x+1/2,y,z+1/2"],
        "R" => &["x+2/3,y+1/3,z+1/3"],
        _ => &[],
    };
    own.iter().map(|own| (*own).to_owned()).collect()
}

impl FileOf {
    /// Whether the operations are those of the group in its usual place.
    fn compare(&mut self, incomplete: bool) {
        let Some(group) = self.group.as_deref().filter(|_| !incomplete) else {
            return;
        };
        let listed = read(&self.operations.join("; "));
        let note = match (read(group), listed) {
            (Ok((usual, _)), Ok((own, _))) => {
                let same = usual.operations().len() == own.operations().len()
                    && (own.operations().iter()).all(|one| usual.operations().contains(one));
                if same {
                    return;
                }
                format!("the operations are not those of {group} with the usual axes and origin")
            }
            (Err(_), _) => format!("the group {group} is not known by this symbol"),
            (_, Err(why)) => format!("the operations make no group: {why}"),
        };
        self.notes.push(note);
    }

    pub(crate) fn write(&self, text: &mut String) -> Written {
        if let Some(title) = &self.title {
            writeln!(text, "title       {title}")?;
        }
        if let Some(own) = &self.cell {
            let six = |v: [f64; 6]| {
                let [a, b, c, alpha, beta, gamma] = v;
                format!("{a:.5} {b:.5} {c:.5} Å  {alpha:.4} {beta:.4} {gamma:.4}°")
            };
            writeln!(text, "cell        {}", six(own.cell))?;
            if let Some(sigma) = own.sigma {
                writeln!(text, "σ           {}", six(sigma))?;
            }
            write!(text, "volume      {:.3}", own.volume)?;
            if let Some(sigma) = own.volume_sigma {
                write!(text, " ± {sigma:.3}")?;
            }
            writeln!(text, " Å³")?;
        }
        if let Some(wavelength) = self.wavelength {
            writeln!(text, "wavelength  {wavelength} Å")?;
        }
        if let Some(radiation) = self.radiation {
            writeln!(text, "radiation   {radiation}")?;
        }
        if let Some(group) = &self.group {
            writeln!(text, "group       {group}")?;
        }
        for own in &self.operations {
            writeln!(text, "operation   {own}")?;
        }
        if let Some(formula) = &self.formula {
            writeln!(text, "formula     {formula}")?;
        }
        if let Some(units) = self.units {
            writeln!(text, "units       {units} in the cell")?;
        }
        for [x, y, z] in &self.wave_vectors {
            writeln!(text, "q           {x} {y} {z}")?;
        }
        if let Some(own) = &self.orientation {
            writeln!(text, "of the orientation matrix:")?;
            own.write(text)?;
        }
        for note in &self.notes {
            writeln!(text, "note        {note}")?;
        }
        Ok(())
    }
}

pub fn file(asked: &AskFile) -> Result<FileOf, CrystalError> {
    let path = &asked.file;
    let ending = path.extension().map(|own| own.to_ascii_lowercase());
    let read = match ending.as_ref().and_then(|own| own.to_str()) {
        Some("p4p") => p4p,
        Some("m50") => m50,
        Some("x") => denzo,
        _ => {
            return refuse(format!(
                "{}: a file in .p4p, .m50 or .x is needed",
                path.display()
            ));
        }
    };
    let text = crate::io::text(path).map_err(|error| error.to_string());
    let found = text.and_then(|text| read(&text));
    found.or_else(|why| refuse(format!("{}: {why}", path.display())))
}

#[cfg(test)]
mod tests {
    use super::*;

    const P4P: &str = "FILEID SAINT\nTITLE a cube\n\
        CELL 10.0 10.0 10.0 90.000 90.000 90.000 1000.0\n\
        CELLSD 0.0022 0.0022 0.0022 0.000 0.000 0.000 0.66\n\
        ORT1 0.0 -0.1 0.0\nORT2 1.0e-001 0.0 0.0\nORT3 0.0 0.0 0.1\n\
        SOURCE Cu 1.54184 1.54056 1.54439 2.00000 45.00 90.00\n";

    #[test]
    fn a_p4p_gives_the_cell_the_wavelength_and_the_axes() {
        let own = p4p(P4P).unwrap();
        let cell = own.cell.as_ref().unwrap();
        assert!((cell.volume - 1000.0).abs() < 1.0e-9);
        assert_eq!(
            (cell.sigma.unwrap()[0], cell.volume_sigma),
            (0.0022, Some(0.66))
        );
        assert_eq!((own.wavelength, own.notes.len()), (Some(1.54184), 0));
        let axes = own.orientation.unwrap().axes;
        assert!((axes[0][1] - 10.0).abs() < 1.0e-9 && (axes[1][0] + 10.0).abs() < 1.0e-9);
        let more = P4P.replace("CELL 10.0", "CELL 11.0") + "CELL2 1 1 1 90 90 90\nORT12 0 0 0\n";
        let notes = p4p(&more).unwrap().notes;
        assert!(
            notes[0].contains("another") && notes[1].contains("CELL2, ORT12"),
            "{notes:?}"
        );
        assert!(p4p("SOURCE Cu 1.54\n").is_err());
        assert!(
            p4p("CELL 10 10 x 90 90 90\n")
                .unwrap_err()
                .contains("line 1")
        );
    }

    #[test]
    fn a_denzo_file_gives_its_head_and_its_end() {
        let text = "a crystal\n 0.0 -0.1 0.0 0 -1 0\n 0.05 0.0 0.0 1 0 0\n 0.0 0.0 0.2 0 0 1\n\
            0.0 1.5 1332.8 1.54180 72.1 178.6 170.2 0.25\n\
            -27 7 5 1 249.8 231.0 1.82 20.4 0.919 29.6 684.4 0.172 1529.5\n\
            999 3 3\n 111\n 121\n 111\nspace group p222\nunit cell 20 10 5 90 90 90\n";
        let own = denzo(text).unwrap();
        assert_eq!(own.cell.unwrap().cell, [20.0, 10.0, 5.0, 90.0, 90.0, 90.0]);
        let found = own.orientation.unwrap().cell;
        assert!((found[0] - 20.0).abs() < 1.0e-9 && (found[2] - 5.0).abs() < 1.0e-9);
        assert_eq!(
            (own.wavelength, own.group.as_deref()),
            (Some(1.5418), Some("p222"))
        );
        assert_eq!(own.notes, Vec::<String>::new());
        assert!(denzo("a\nb\n").is_err());
    }

    const M50: &str = "title Testa\ncell 4.8 16 6.4 90 99.36 90\n\
        lambda 0.5609 radtype 1 lpfactor 1 monangle 0\nesdcell 0.001 0.002 0.003 0 0 0.01\n\
        ndim 3\nncomp 1\nspgroup C2/c 15 22\nlattice C\ncentro\nsymmetry x1 x2 x3\n\
        symmetry -x1 x2 1/2-x3\nunitsnumb 4\natom As\natweight 74.922 dmax 3 formula 1\n\
        f' 0.276 f\" 1.331\nformtab 9\n 33 32 31 30 29 28 27 26\n 25\natom O\n\
        atweight 15.999 dmax 3 formula 2.5\nnoofref 4351\nslimits 0.36 0.45\nend\nrefine\ncell 1\n";

    #[test]
    fn an_m50_gives_the_crystal_and_checks_its_group() {
        let own = m50(M50).unwrap();
        assert_eq!(own.title.as_deref(), Some("Testa"));
        let cell = own.cell.unwrap();
        assert_eq!(cell.cell[4], 99.36);
        // β stands last.
        assert_eq!(cell.sigma.unwrap(), [0.001, 0.002, 0.003, 0.0, 0.01, 0.0]);
        assert_eq!(
            (own.wavelength, own.radiation),
            (Some(0.5609), Some("X-rays"))
        );
        assert_eq!(
            (own.formula.as_deref(), own.units),
            (Some("AsO2.5"), Some(4.0))
        );
        assert_eq!(own.operations.len(), 4);
        assert_eq!(own.notes, Vec::<String>::new());
        let moved = M50.replace("1/2-x3", "-x3");
        assert!(m50(&moved).unwrap().notes[0].contains("not those of C2/c"));
        assert!(m50(&M50.replace("end\nrefine", "refine")).is_err());
    }

    #[test]
    fn a_modulated_m50_gives_its_wave_vector() {
        let text = "cell 4.8 16 6.4 90 99.36 90\nndim 4\nqi 0.86 0 0.5\nqr 0 1 0\n\
            spgroup C2/c(a0g) 15 22\nlattice C\ncentro\nsymmetry x1 x2 x3 x4\n\
            symmetry -x1 x2 1/2-x3 -x4\nend\n";
        let own = m50(text).unwrap();
        assert_eq!(own.wave_vectors, [[0.86, 1.0, 0.5]]);
        assert_eq!(own.operations[1], "-x,y,1/2-z,-x4");
        assert!(m50(&text.replace("ndim 4", "ndim 3")).is_err());
    }
}
