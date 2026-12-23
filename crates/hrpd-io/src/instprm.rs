//! Instrument parameter files of GSAS-II (`.instprm`), after its public help on powder data.

use std::collections::BTreeMap;

/// The values of one bank as text, by the names of the file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct InstprmBank {
    /// 1 where the file does not number its banks.
    pub number: usize,
    pub values: BTreeMap<String, String>,
}

/// `name:value` on lines of their own or with `;` between them. `#Bank 2: …` starts a bank, other
/// lines with `#` are comments, and a value in `'''` or `"""` may take several lines.
pub fn read_instprm(text: &str) -> Result<Vec<InstprmBank>, String> {
    let mut banks = vec![InstprmBank {
        number: 1,
        ..InstprmBank::default()
    }];
    let mut open: Option<(&str, usize)> = None;
    for (index, line) in text.trim_start_matches('\u{feff}').lines().enumerate() {
        let number = index + 1;
        let line = line.trim();
        if let Some((quotes, _)) = open {
            if line.contains(quotes) {
                open = None;
            }
            continue;
        }
        if let Some(comment) = line.strip_prefix('#') {
            let own = comment.trim_start().strip_prefix("Bank ");
            let own = own.and_then(|rest| rest.split(':').next()?.trim().parse().ok());
            if let Some(own) = own {
                if banks
                    .iter()
                    .any(|b| b.number == own && !b.values.is_empty())
                {
                    return Err(format!("line {number}: bank {own} is there twice"));
                }
                banks.retain(|bank| !bank.values.is_empty());
                banks.push(InstprmBank {
                    number: own,
                    ..InstprmBank::default()
                });
            }
            continue;
        }
        let quotes = ["'''", "\"\"\""]
            .into_iter()
            .find(|quotes| line.contains(quotes));
        let items = match quotes {
            Some(quotes) => {
                if line.matches(quotes).count() % 2 == 1 {
                    open = Some((quotes, number));
                }
                vec![line]
            }
            None => line.split(';').collect(),
        };
        let bank = banks.last_mut().expect("there is always one");
        for item in items.into_iter().map(str::trim).filter(|i| !i.is_empty()) {
            let (name, value) = (item.split_once(':'))
                .ok_or_else(|| format!("line {number}: not a name, a colon and a value"))?;
            let (name, value) = (name.trim().to_owned(), value.trim().to_owned());
            if bank.values.insert(name.clone(), value).is_some() {
                return Err(format!("line {number}: {name} is there twice"));
            }
        }
    }
    if let Some((_, line)) = open {
        return Err(format!("line {line}: the quotes are not closed"));
    }
    banks.retain(|bank| !bank.values.is_empty());
    if banks.is_empty() {
        return Err("there are no values in it".into());
    }
    Ok(banks)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_read_on_lines_and_in_lists() {
        let text = "#GSAS-II instrument parameter file; do not add/delete items!\n\
                    Type:PXC\nLam1:1.5405;Lam2:1.5443; Zero:0.0\nI(L2)/I(L1):0.5\n\
                    Code:'''first: 1\nU:3\n'''\nU:2.0\n";
        let banks = read_instprm(text).unwrap();
        assert_eq!(banks.len(), 1);
        assert_eq!(banks[0].number, 1);
        let value = |name: &str| banks[0].values[name].as_str();
        assert_eq!(
            ["Type", "Lam2", "I(L2)/I(L1)", "U"].map(value),
            ["PXC", "1.5443", "0.5", "2.0"]
        );
    }

    #[test]
    fn banks_go_by_their_numbers() {
        let head = "GSAS-II instrument parameter file; do not add/delete items!";
        let text = format!("#Bank 1: {head}\nType:PNC\nU:1\n#Bank 3: {head}\nType:PNC\nU:2\n");
        let banks = read_instprm(&text).unwrap();
        let own = |b: &InstprmBank| (b.number, b.values["U"].clone());
        let own: Vec<_> = banks.iter().map(own).collect();
        assert_eq!(own, [(1, "1".to_owned()), (3, "2".to_owned())]);
        assert!(read_instprm("#Bank 1: a\nU:1\n#Bank 1: a\nU:2\n").is_err());
    }

    #[test]
    fn what_is_no_such_file_is_refused_with_its_line() {
        for (text, reason) in [
            ("", "no values"),
            ("U:1\n2.0 3.0\n", "line 2"),
            ("U:1\nU:2\n", "U is there twice"),
            ("U:1\nCode:'''a\n", "line 2: the quotes"),
        ] {
            assert!(read_instprm(text).unwrap_err().contains(reason), "{text}");
        }
    }
}
