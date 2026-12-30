//! The irreducible representations that a user gives BasIreps, the block LITTLE_GROUP of its
//! input file.

use num_complex::Complex64;

use crate::pcr::text::Issue;

/// In the order of the file.
#[derive(Clone, Debug, PartialEq)]
pub struct LittleGroup {
    pub operations: Vec<String>,
    pub representations: Vec<Irrep>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Irrep {
    pub dimension: usize,
    /// By rows, one for each of the operations.
    pub matrices: Vec<Vec<Complex64>>,
}

/// More than any point group has.
const MOST: usize = 48;

pub fn little_group(text: &str) -> Result<LittleGroup, Issue> {
    let lines = text.lines().enumerate().map(|(at, line)| (at + 1, line));
    let mut lines =
        lines.filter(|(_, line)| !line.trim().is_empty() && !line.starts_with(['!', '#']));
    let Some((head, given)) = lines.find(|(_, line)| first(line).0 == "LITTLE_GROUP") else {
        let reason = "is not in the file, so it names no representations of its own: those of the \
                      space group and k are worked out without a file";
        return Err(Issue::new(1, "LITTLE_GROUP", reason));
    };
    let wrong = |reason: &str| Issue::new(head, "LITTLE_GROUP", reason);
    let counts: Option<Vec<i64>> = first(given)
        .1
        .split_whitespace()
        .map(|word| word.parse().ok())
        .collect();
    let counts = counts.unwrap_or_default();
    let [operations, number, dimensions @ ..] = &counts[..] else {
        return Err(wrong(
            "takes the number of operations, of representations and the dimension of each",
        ));
    };
    let count = |value: i64| {
        usize::try_from(value)
            .ok()
            .filter(|&n| (1..=MOST).contains(&n))
    };
    let operations = count(*operations).ok_or_else(|| wrong("takes 1 to 48 operations"))?;
    if count(*number) != Some(dimensions.len()) {
        return Err(wrong("does not have a dimension for each representation"));
    }
    let mut found = LittleGroup {
        operations: Vec::with_capacity(operations),
        representations: Vec::with_capacity(dimensions.len()),
    };
    let mut complex = Vec::with_capacity(dimensions.len());
    for &dimension in dimensions {
        complex.push(dimension < 0);
        found.representations.push(Irrep {
            dimension: count(dimension.saturating_abs())
                .ok_or_else(|| wrong("has a dimension outside 1 to 48"))?,
            matrices: Vec::with_capacity(operations),
        });
    }

    let mut last = head;
    let mut next = |keyword: String| {
        let (line, text) = lines.next().ok_or_else(|| {
            Issue::new(last, keyword.as_str(), "is missing at the end of the file")
        })?;
        last = line;
        let (own, rest) = first(text);
        match own == keyword {
            true => Ok((line, rest)),
            false => Err(Issue::new(
                line,
                own,
                format!("stands where {keyword} is due"),
            )),
        }
    };
    for operation in 1..=operations {
        let (_, text) = next(format!("GK_SYMM{operation}"))?;
        found.operations.push(text.trim().to_owned());
        for (index, irrep) in found.representations.iter_mut().enumerate() {
            let size = irrep.dimension * irrep.dimension;
            let mut row = |keyword: &str| {
                let keyword = format!("{keyword}#{}", index + 1);
                let (line, text) = next(keyword.clone())?;
                let numbers = text.split_whitespace().map(|word| word.parse::<f64>().ok());
                let numbers: Option<Vec<f64>> = numbers
                    .map(|n| n.filter(|value| value.is_finite()))
                    .collect();
                numbers.filter(|all| all.len() == size).ok_or_else(|| {
                    Issue::new(
                        line,
                        keyword,
                        format!("takes {size} numbers, a matrix by rows"),
                    )
                })
            };
            let sizes = row("IRREPR")?;
            let matrix = match complex[index] {
                true => {
                    let turns = row("IRREPI")?;
                    let both = sizes.iter().zip(turns);
                    both.map(|(size, turns)| {
                        Complex64::from_polar(1.0, std::f64::consts::TAU * turns) * size
                    })
                    .collect()
                }
                false => sizes.into_iter().map(Complex64::from).collect(),
            };
            irrep.matrices.push(matrix);
        }
    }
    Ok(found)
}

fn first(line: &str) -> (&str, &str) {
    let line = line.trim_start();
    line.split_once(char::is_whitespace).unwrap_or((line, ""))
}
