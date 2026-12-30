//! What a sequence came to, in one sentence that every front end shows.

use std::fmt::Write as _;

use crate::project::sequence::FileResult;

/// The most ranges of numbers, parameters and files that a sentence names.
pub(crate) const NAMED: usize = 3;

/// Numbers are those in the sequence, from 1.
#[derive(Clone, Debug, Default)]
pub struct Tally {
    pub done: usize,
    pub accepted: usize,
    pub not_accepted: Vec<usize>,
    /// The name of each of the first [`NAMED`] of these, with the reason.
    refused: Vec<(String, String)>,
    /// Those accepted with a warning.
    pub warned: Vec<usize>,
    /// Those of [`Self::warned`] with an Rwp far above the lowest before them.
    pub risen: Vec<usize>,
    /// Which of [`Self::risen`] the first one is, with the factor it is beyond.
    start: Option<(String, f64)>,
    /// Each parameter at a bound, with the numbers where it is.
    pub at_bounds: Vec<(String, Vec<usize>)>,
    frames: bool,
}

impl Tally {
    pub fn of<'a>(files: impl IntoIterator<Item = &'a FileResult>) -> Self {
        let mut tally = Self::default();
        for file in files {
            tally.add(file);
        }
        tally
    }

    pub(crate) fn add(&mut self, file: &FileResult) {
        self.done += 1;
        self.frames |= file.item.frame.is_some();
        if let Some(reason) = file.end.refusal() {
            self.not_accepted.push(self.done);
            if self.refused.len() < NAMED {
                self.refused.push((file.item.short(), reason));
            }
            return;
        }
        self.accepted += 1;
        if let Some(rise) = file.rise.filter(|rise| rise.warned()) {
            self.start
                .get_or_insert_with(|| (file.item.short(), rise.factor));
            self.risen.push(self.done);
        }
        for value in file.at_bounds() {
            match (self.at_bounds.iter_mut()).find(|(name, _)| *name == value.name) {
                Some((_, numbers)) => numbers.push(self.done),
                None => (self.at_bounds).push((value.name.clone(), vec![self.done])),
            }
        }
        if !file.warnings().is_empty() {
            self.warned.push(self.done);
        }
    }

    /// `count`: how many the sequence has.
    #[must_use]
    pub fn verdict(&self, count: usize) -> String {
        let mut text = self.of_accepted(count);
        let mut sign = "; not accepted: ";
        for (number, (name, reason)) in self.not_accepted.iter().zip(&self.refused) {
            let _ = write!(text, "{sign}number {number} ({name}: {reason})");
            sign = ", ";
        }
        match self.not_accepted.len() - self.refused.len() {
            0 => text,
            more => format!("{text} and {more} more"),
        }
    }

    fn of_accepted(&self, count: usize) -> String {
        let what = if self.frames { "frames" } else { "files" };
        let Self { done, accepted, .. } = self;
        let mut text = format!("{done} of {count} {what} done, {accepted} accepted");
        if *accepted == 0 {
            return text;
        }
        if self.warned.is_empty() {
            return text + ", none with a warning";
        }
        let _ = write!(text, ", {} of them with a warning", self.warned.len());
        let mut sign = ": ";
        if let (Some(first), Some((name, factor))) = (self.risen.first(), &self.start) {
            let _ = write!(
                text,
                "{sign}Rwp above {factor} times the lowest so far in {}, first at number {first} \
                 ({name})",
                self.risen.len()
            );
            sign = "; ";
        }
        for (name, numbers) in self.at_bounds.iter().take(NAMED) {
            let _ = write!(text, "{sign}{name} at its bound in {}", ranges(numbers));
            sign = "; ";
        }
        if self.at_bounds.len() > NAMED {
            let more = self.at_bounds.len() - NAMED;
            let _ = write!(text, "; {more} more parameters at a bound");
        }
        text
    }
}

/// As `number 3` or `numbers 1 to 4, 7`.
fn ranges(numbers: &[usize]) -> String {
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for &number in numbers {
        match runs.last_mut() {
            Some((_, last)) if *last + 1 == number => *last = number,
            _ => runs.push((number, number)),
        }
    }
    let shown = runs.iter().take(NAMED);
    let texts: Vec<String> = shown
        .map(|(first, last)| match first == last {
            true => first.to_string(),
            false => format!("{first} to {last}"),
        })
        .collect();
    let left = runs.iter().skip(NAMED).map(|(a, b)| b - a + 1);
    let more = match left.sum() {
        0 => String::new(),
        left => format!(" and {left} more"),
    };
    let s = if numbers.len() == 1 { "" } else { "s" };
    format!("number{s} {}{more}", texts.join(", "))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_gathered_in_ranges() {
        assert_eq!(ranges(&[4]), "number 4");
        assert_eq!(ranges(&[1, 2, 3, 7]), "numbers 1 to 3, 7");
        assert_eq!(ranges(&[1, 3, 5, 7, 8, 10]), "numbers 1, 3, 5 and 3 more");
    }
}
