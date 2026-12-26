/// Why a line of a measured pattern cannot be read.
#[derive(Clone, Debug, PartialEq, thiserror::Error)]
#[error("line {line}: {item}: {reason}")]
pub struct Unreadable {
    pub line: usize,
    pub item: String,
    pub reason: String,
}

impl Unreadable {
    pub(crate) fn new(line: usize, item: impl Into<String>, reason: impl Into<String>) -> Self {
        Self {
            line,
            item: item.into(),
            reason: reason.into(),
        }
    }
}

/// Those at the start of a line.
pub(crate) fn numbers(text: &str) -> Vec<f64> {
    (text.split([' ', '\t', ',']).filter(|word| !word.is_empty()))
        .map_while(|word| word.parse().ok().filter(|v: &f64| v.is_finite()))
        .collect()
}
