//! Lists of the coefficients of a Fourier synthesis, whose columns are named as in the keyword
//! `FORMAT` of the program Fourier (its manual).

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Column {
    H,
    K,
    L,
    Real,
    Imaginary,
    Observed,
    Calculated,
    Phase,
    Sigma,
    Skipped,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Coefficient {
    pub hkl: [i32; 3],
    /// A and B of F = A + iB.
    pub parts: Option<[f64; 2]>,
    pub observed: Option<f64>,
    pub calculated: Option<f64>,
    /// Degrees.
    pub phase: Option<f64>,
    pub sigma: Option<f64>,
}

pub const USUAL_COLUMNS: &str = "h k l A B";

impl Coefficient {
    /// Of a text with the values of `columns` in every line, beside empty ones and those that begin
    /// with # or !.
    pub fn list(text: &str, columns: &str) -> Result<Vec<Self>, String> {
        let columns = parse_columns(columns)?;
        let mut found = Vec::new();
        for (i, line) in text.lines().enumerate() {
            let line = line.trim();
            if line.is_empty() || line.starts_with(['#', '!']) {
                continue;
            }
            let own = Self::of_line(line, &columns);
            found.push(own.map_err(|why| format!("line {}: {why}", i + 1))?);
        }
        Ok(found)
    }

    fn of_line(line: &str, columns: &[Column]) -> Result<Self, String> {
        let words: Vec<&str> = line.split_whitespace().collect();
        if words.len() != columns.len() {
            return Err(format!(
                "{} values, but {} columns are named; - stands for one that is not used",
                words.len(),
                columns.len()
            ));
        }
        let mut own = Self::default();
        let mut parts = [None; 2];
        for (word, column) in words.into_iter().zip(columns) {
            let bad = || format!("{word:?} is no number for this column");
            let real = || {
                let read = word.parse::<f64>().ok();
                read.filter(|v| v.is_finite()).ok_or_else(bad)
            };
            let index = || word.parse::<i32>().map_err(|_| bad());
            match column {
                Column::H => own.hkl[0] = index()?,
                Column::K => own.hkl[1] = index()?,
                Column::L => own.hkl[2] = index()?,
                Column::Real => parts[0] = Some(real()?),
                Column::Imaginary => parts[1] = Some(real()?),
                Column::Observed => own.observed = Some(real()?),
                Column::Calculated => own.calculated = Some(real()?),
                Column::Phase => own.phase = Some(real()?),
                Column::Sigma => own.sigma = Some(real()?),
                Column::Skipped => {}
            }
        }
        own.parts = parts[0].zip(parts[1]).map(|(a, b)| [a, b]);
        Ok(own)
    }
}

fn parse_columns(names: &str) -> Result<Vec<Column>, String> {
    let mut found = Vec::new();
    for name in names.split_whitespace() {
        let column = match name.to_ascii_lowercase().as_str() {
            "h" => Column::H,
            "k" => Column::K,
            "l" => Column::L,
            "a" => Column::Real,
            "b" => Column::Imaginary,
            "fo" => Column::Observed,
            "fc" => Column::Calculated,
            "phase" => Column::Phase,
            "sigma" => Column::Sigma,
            "-" => Column::Skipped,
            _ => {
                return Err(format!(
                    "no column is named {name}: h, k, l, A, B, Fo, Fc, phase, sigma and - for one \
                     that is not used"
                ));
            }
        };
        if column != Column::Skipped && found.contains(&column) {
            return Err(format!("two columns are named {name}"));
        }
        found.push(column);
    }
    let has = |column| found.contains(&column);
    if ![Column::H, Column::K, Column::L].into_iter().all(has) {
        return Err("the columns h, k and l are needed".into());
    }
    if has(Column::Real) != has(Column::Imaginary) {
        return Err("A and B are given together".into());
    }
    Ok(found)
}

#[cfg(test)]
mod tests {
    use super::{Coefficient, USUAL_COLUMNS};

    #[test]
    fn the_columns_say_what_a_line_holds() {
        let text = "! a title\n 1 0 -2  3.5 -4\n\n# end\n0 0 4 1e2 0\n";
        let read = Coefficient::list(text, USUAL_COLUMNS).unwrap();
        assert_eq!([read[0].hkl, read[1].hkl], [[1, 0, -2], [0, 0, 4]]);
        assert_eq!(read[0].parts, Some([3.5, -4.0]));
        assert_eq!(read[1].parts, Some([100.0, 0.0]));

        let all = Coefficient::list("7 1 2 3 9 5 180 0.5", "- H K L fo Fc PHASE sigma").unwrap();
        let known = Coefficient {
            hkl: [1, 2, 3],
            parts: None,
            observed: Some(9.0),
            calculated: Some(5.0),
            phase: Some(180.0),
            sigma: Some(0.5),
        };
        assert_eq!(all, [known]);
    }

    #[test]
    fn a_list_that_is_not_as_named_is_refused() {
        for (text, columns, told) in [
            ("1 2 3 4 5 6", "h k l A B", "line 1: 6 values"),
            ("#\n1 2.5 3 4 5", "h k l A B", "line 2: \"2.5\""),
            ("1 2 3 4 inf", "h k l A B", "\"inf\""),
            ("1 2 3 4", "h k l A", "together"),
            ("1 2 3 4", "h k A B", "h, k and l"),
            ("1 2 3 4 5", "h k l Fo Fo", "two columns"),
            ("1 2 3 4 5", "h k l Fo x", "named x"),
        ] {
            let refused = Coefficient::list(text, columns).unwrap_err();
            assert!(refused.contains(told), "{refused}");
        }
    }
}
