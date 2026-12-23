//! Numbers and limits as text, and back.

use hrpd_engine::{Formula, State};
pub use hrpd_mcp::view::{number, parse_value};

/// Shown where nobody edits: as many digits as the uncertainty leaves.
pub fn value(value: f64, esd: Option<f64>) -> String {
    let Some(esd) = esd.filter(|esd| esd.is_finite() && *esd > 0.0) else {
        return number(value);
    };
    let digits = 1 - esd.log10().floor() as i32;
    if (0..=12).contains(&digits) && value.abs() < 1e9 {
        format!("{value:.*}", digits as usize)
    } else {
        number(value)
    }
}

pub fn uncertainty(esd: Option<f64>) -> String {
    esd.map_or_else(String::new, |esd| {
        let rounded: f64 = format!("{esd:.1e}").parse().unwrap_or(esd);
        number(rounded)
    })
}

/// `None` for an empty text.
pub fn parse_optional(text: &str) -> Result<Option<f64>, String> {
    match text.trim() {
        "" => Ok(None),
        text => parse_value(text).map(Some),
    }
}

/// A column or a line of numbers. A decimal comma makes two of one: the caller has to know how many
/// there are.
pub fn parse_list(text: &str) -> Result<Vec<f64>, String> {
    let words = text.split(|c: char| c.is_whitespace() || c == ';' || c == ',');
    words
        .filter(|word| !word.is_empty())
        .map(parse_value)
        .collect()
}

pub fn parse_whole(text: &str) -> Result<usize, String> {
    let text = text.trim();
    text.parse()
        .map_err(|_| format!("“{text}” is not a whole number"))
}

pub fn limits(state: &State) -> String {
    match state {
        State::Fixed
        | State::Free {
            min: None,
            max: None,
        } => String::new(),
        State::Free {
            min: Some(min),
            max: Some(max),
        } => format!("{min} to {max}"),
        State::Free {
            min: Some(min),
            max: None,
        } => format!("from {min}"),
        State::Free {
            min: None,
            max: Some(max),
        } => format!("to {max}"),
        State::Tied(formula) => format!("= {formula}"),
    }
}

/// What the text says a parameter that was in state `now` shall be. Limits free it, a formula ties
/// it, and nothing takes away what there was.
pub fn parse_limits(text: &str, now: &State) -> Result<State, String> {
    let text = text.trim();
    if let Some(formula) = text.strip_prefix('=') {
        if formula.trim().is_empty() {
            return Err("write the name of a parameter or a formula after =".into());
        }
        let formula = Formula::parse(formula.trim()).map_err(|error| error.to_string())?;
        return Ok(State::Tied(formula));
    }
    if text.is_empty() {
        return Ok(match now {
            State::Free { .. } => State::Free {
                min: None,
                max: None,
            },
            State::Fixed | State::Tied(_) => State::Fixed,
        });
    }
    let text = text.strip_prefix("from ").unwrap_or(text);
    let (min, max) = match text.strip_prefix("to ") {
        Some(max) => ("", max),
        None => text.split_once(" to ").unwrap_or((text, "")),
    };
    let explain = |_| format!("“{text}”: write 0 to 1, from 0, to 1, or = and a formula");
    let min = parse_optional(min).map_err(explain)?;
    let max = parse_optional(max).map_err(explain)?;
    if let (Some(min), Some(max)) = (min, max)
        && min >= max
    {
        return Err(format!("the lower limit {min} is not below {max}"));
    }
    Ok(State::Free { min, max })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_value_has_the_digits_its_uncertainty_leaves() {
        assert_eq!(value(4.156_946_12, Some(3.1e-6)), "4.1569461");
        assert_eq!(value(1234.567, Some(20.0)), "1235");
        assert_eq!(value(0.1 + 0.2, None), "0.3");
        assert_eq!(number(1.5e-7), "1.5e-7");
        assert_eq!(uncertainty(Some(3.14159e-3)), "0.0031");
        assert_eq!(uncertainty(None), "");
    }

    #[test]
    fn a_list_is_read_as_it_was_copied() {
        for text in [
            "300 290.5 1e2",
            "300\n290.5\r\n1e2\n",
            "300, 290.5,1e2",
            "300;290.5; 1e2",
        ] {
            assert_eq!(parse_list(text), Ok(vec![300.0, 290.5, 100.0]), "{text:?}");
        }
        assert_eq!(parse_list(" "), Ok(vec![]));
        assert!(parse_list("300 K").is_err());
    }

    #[test]
    fn a_value_is_read_with_and_without_its_uncertainty() {
        assert_eq!(parse_value(" 4.1569(3) "), Ok(4.1569));
        assert_eq!(parse_value("-1e-3"), Ok(-1e-3));
        for text in ["", "a", "nan", "inf", "1(2"] {
            assert!(parse_value(text).is_err(), "{text}");
        }
    }

    #[test]
    fn limits_come_back_as_they_were_shown() {
        let free = |min, max| State::Free { min, max };
        for state in [
            free(None, None),
            free(Some(0.0), Some(1.5)),
            free(Some(-1e-9), None),
            free(None, Some(3.0)),
            State::Tied(Formula::parse("2 * {a/x} + 1").unwrap()),
        ] {
            assert_eq!(parse_limits(&limits(&state), &state), Ok(state));
        }
        assert_eq!(
            parse_limits("0 to 1", &State::Fixed),
            Ok(free(Some(0.0), Some(1.0)))
        );
        let tied = State::Tied(Formula::parse("a").unwrap());
        assert_eq!(parse_limits("", &tied), Ok(State::Fixed));
        for text in ["1 to 0", "1 to 1", "x", "0 1", "= 2 * {a", "="] {
            assert!(parse_limits(text, &State::Fixed).is_err(), "{text}");
        }
    }
}
