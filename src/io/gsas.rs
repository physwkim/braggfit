//! Powder data of GSAS at constant steps of 2θ, in centidegrees: columns (`FXYE`, `FXY`), or
//! fields of eight characters, which are counts after the number of counters (`STD`) or
//! intensities each with its uncertainty (`ESD`).

use crate::io::{PatternError, Row};

fn fail(line: usize, reason: &'static str) -> PatternError {
    PatternError::Line { line, reason }
}

/// `None` for text without the `BANK` line of such a file, whose fifth word is the kind of steps.
pub(crate) fn rows(text: &str) -> Option<Result<Vec<Row>, PatternError>> {
    let mut banks = text.lines().enumerate().filter_map(|(index, line)| {
        let words: Vec<&str> = line.strip_prefix("BANK ")?.split_whitespace().collect();
        let steps = words.get(3)?.starts_with(char::is_alphabetic);
        steps.then_some((index, words))
    });
    let (index, words) = banks.next()?;
    Some(match banks.next() {
        Some((second, _)) => Err(fail(
            second + 1,
            "a second BANK: say which to read as gsas-times:2 or fullprof:14,2",
        )),
        None => read(text, index, &words),
    })
}

fn read(text: &str, bank: usize, words: &[&str]) -> Result<Vec<Row>, PatternError> {
    let head = |reason| fail(bank + 1, reason);
    if !words[3].starts_with("CONS") {
        return Err(head(
            "data of GSAS are read with constant steps of 2θ (CONST) only, not as times of flight",
        ));
    }
    let number = |at: usize| words.get(at).and_then(|word| word.parse::<f64>().ok());
    let (Some(start), Some(step)) = (number(4), number(5)) else {
        return Err(head("BANK without start and step"));
    };
    let count = words[1].parse::<usize>();
    let count = count.map_err(|_| head("BANK without its number of points"))?;
    let kind = words[4..]
        .iter()
        .find(|w| w.starts_with(char::is_alphabetic));
    let kind = *kind.unwrap_or(&"STD");
    let lines = text.lines().enumerate().skip(bank + 1);
    let lines = lines.filter(|(_, line)| !line.trim().is_empty() && !line.starts_with('#'));
    let mut rows = Vec::new();
    for (index, line) in lines {
        let line_number = index + 1;
        let not_a_number = |_| fail(line_number, "not a number");
        if let "FXYE" | "FXY" = kind {
            let words = line.split_whitespace().map(str::parse::<f64>);
            let mut values = words.collect::<Result<Vec<_>, _>>().map_err(not_a_number)?;
            if let Some(angle) = values.first_mut() {
                *angle /= 100.0;
            }
            rows.push((line_number, values));
            continue;
        }
        if !line.is_ascii() {
            return Err(fail(line_number, "not a number"));
        }
        let field = |from: usize, to: usize| {
            let text = line.get(from..to.min(line.len())).unwrap_or("").trim();
            (!text.is_empty()).then(|| text.parse::<f64>()).transpose()
        };
        let width = match kind {
            "STD" => 8,
            "ESD" => 16,
            _ => {
                return Err(head(
                    "data of GSAS are read of the kinds STD, ESD, FXY and FXYE only",
                ));
            }
        };
        for from in (0..line.len()).step_by(width) {
            if rows.len() == count {
                break;
            }
            let [first, second] = match kind {
                "STD" => [field(from, from + 2), field(from + 2, from + 8)],
                _ => [field(from, from + 8), field(from + 8, from + 16)],
            };
            let (first, second) = (first.map_err(not_a_number)?, second.map_err(not_a_number)?);
            let (intensity, sigma) = match (kind, first, second) {
                (_, None, None) => break,
                ("STD", counters, Some(counts)) => {
                    let counters = counters.unwrap_or(1.0).max(1.0);
                    (counts, (counts.max(1.0) / counters).sqrt())
                }
                ("ESD", Some(intensity), Some(sigma)) => (intensity, sigma),
                _ => return Err(fail(line_number, "a field without a number")),
            };
            let angle = (start + step * rows.len() as f64) / 100.0;
            rows.push((line_number, vec![angle, intensity, sigma]));
        }
    }
    if rows.len() < count {
        return Err(head("fewer points than BANK says"));
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use crate::io::Pattern;

    #[test]
    fn data_of_gsas_at_constant_steps_are_read() {
        let read = |text: &str| Pattern::parse(text).map_err(|error| error.to_string());
        let columns = "A title, 2 words\n# note\nBANK 1 3 3 CONS 50.0 0.1 0 0 FXYE\n  \
                       50.0 239.9 16.0\n50.1 244.1 16.2\n50.2 224.0 15.6\n";
        let pattern = read(columns).unwrap();
        assert_eq!(pattern.intensity, [239.9, 244.1, 224.0]);
        assert_eq!(pattern.sigma.unwrap(), [16.0, 16.2, 15.6]);
        assert!((pattern.two_theta[2] - 0.502).abs() < 1e-12);

        // Without a kind and with it; the zeros after the last point fill the record.
        for kind in ["", "STD"] {
            let counts = format!(
                "title\nBANK 1 11 2 CONST 1000 5 0 0 {kind}\n 4   100{}\n     900       0\n",
                " 1   225".repeat(9)
            );
            let pattern = read(&counts).unwrap();
            assert_eq!(pattern.two_theta.len(), 11);
            assert!((pattern.two_theta[10] - 10.5).abs() < 1e-12);
            let sigma = pattern.sigma.unwrap();
            assert_eq!([sigma[0], sigma[1], sigma[10]], [5.0, 15.0, 30.0]);
        }

        let pairs = "title\nBANK 1 3 1 CONST 1000 5 0 0 ESD\n   100.0    10.0   200.0    14.0   \
                     300.0    17.0\n";
        let pattern = read(pairs).unwrap();
        assert_eq!(pattern.intensity, [100.0, 200.0, 300.0]);
        assert_eq!(pattern.sigma.unwrap(), [10.0, 14.0, 17.0]);

        let told = |from: &str, to: &str| read(&columns.replace(from, to)).unwrap_err();
        assert!(told("CONS 50.0", "RALF 50.0").contains("times of flight"));
        assert!(told("BANK 1 3", "BANK 1 4").contains("fewer points"));
        assert!(
            read(&columns.repeat(2))
                .unwrap_err()
                .contains("second BANK")
        );
    }
}
