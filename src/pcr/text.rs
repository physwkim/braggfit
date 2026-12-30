//! Lines and items of the free format.

use std::collections::BTreeMap;
use std::fmt;

use crate::pcr::model::Param;

/// What was read and the line it stood on. Two are equal when their contents are.
#[derive(Clone, Copy, Debug, Default)]
pub struct At<T> {
    pub line: usize,
    pub item: T,
}

impl<T> At<T> {
    /// Something else that belongs to the same line.
    pub(crate) fn at<U>(&self, item: U) -> At<U> {
        At {
            line: self.line,
            item,
        }
    }
}

impl<T: PartialEq> PartialEq for At<T> {
    fn eq(&self, other: &Self) -> bool {
        self.item == other.item
    }
}

/// Why a line cannot be read, or what in it was passed over.
#[derive(Clone, Debug, PartialEq, thiserror::Error)]
#[error("line {line}: {item}: {reason}")]
pub struct Issue {
    pub line: usize,
    pub item: String,
    pub reason: String,
    pub kind: IssueKind,
}

/// What a program can offer a remedy for.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum IssueKind {
    #[default]
    Other,
    /// `Input::magnetic_form_factors` is needed and was not given.
    FormFactorTableMissing,
    /// `Input::magnetic_form_factors` cannot be read or lacks the ion.
    FormFactorTableUnfit,
}

impl Issue {
    pub(crate) fn new(line: usize, item: impl Into<String>, reason: impl Into<String>) -> Self {
        Self {
            line,
            item: item.into(),
            reason: reason.into(),
            kind: IssueKind::Other,
        }
    }

    pub(crate) fn of_kind(self, kind: IssueKind) -> Self {
        Self { kind, ..self }
    }
}

/// A finite number that prints so that it reads back as itself.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Number(f64);

impl Number {
    #[must_use]
    pub fn new(value: f64) -> Option<Self> {
        value.is_finite().then_some(Self(value))
    }

    #[must_use]
    pub fn get(self) -> f64 {
        self.0
    }

    pub(crate) fn parse(text: &str) -> Option<Self> {
        let known = |c: char| c.is_ascii_digit() || "+-.eEdD".contains(c);
        if !text.chars().all(known) {
            return None;
        }
        Self::new(text.replace(['d', 'D'], "e").parse().ok()?)
    }
}

impl From<i32> for Number {
    fn from(value: i32) -> Self {
        Self(value.into())
    }
}

impl fmt::Display for Number {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let text = format!("{:?}", self.0);
        f.pad(&text)
    }
}

/// The items of a line. A sign starts a new number without a blank, except in an exponent.
fn items(text: &str) -> Vec<&str> {
    let mut items = Vec::new();
    for word in text.split_whitespace() {
        let mut start = 0;
        let bytes = word.as_bytes();
        for i in 1..bytes.len() {
            let sign = matches!(bytes[i], b'-' | b'+');
            if sign && (bytes[i - 1].is_ascii_digit() || bytes[i - 1] == b'.') {
                items.push(&word[start..i]);
                start = i;
            }
        }
        items.push(&word[start..]);
    }
    items
}

#[derive(Clone, Copy)]
pub(crate) struct Line<'a> {
    pub number: usize,
    pub text: &'a str,
}

impl<'a> Line<'a> {
    pub fn at<T>(self, item: T) -> At<T> {
        At {
            line: self.number,
            item,
        }
    }

    /// Without a trailing comment.
    fn body(self) -> &'a str {
        let text = self.text;
        let end = text.find(['!', '#', '<']).unwrap_or(text.len());
        &text[..end]
    }

    pub fn words(self) -> Vec<&'a str> {
        self.body().split_whitespace().collect()
    }

    pub fn is_numeric(self) -> bool {
        self.words().first().is_some_and(|word| {
            items(word)
                .first()
                .is_some_and(|item| Number::parse(item).is_some())
        })
    }

    pub fn first_word(self) -> String {
        self.text
            .split_whitespace()
            .next()
            .unwrap_or_default()
            .to_uppercase()
    }
}

fn number(line: usize, name: &str, text: &str) -> Result<Number, Issue> {
    Number::parse(text)
        .ok_or_else(|| Issue::new(line, name, format!("{text:?} is not a finite number")))
}

/// The lines that are neither blank nor comments.
pub(crate) struct Lines<'a> {
    lines: Vec<Line<'a>>,
    next: usize,
    /// Number of the last line of the file.
    last: usize,
    /// Items the program does not read.
    pub remarks: Vec<Issue>,
    /// The first value with each number of a parameter.
    pub numbered: BTreeMap<u32, Param>,
}

impl<'a> Lines<'a> {
    pub fn new(text: &'a str) -> Self {
        let numbered = text.lines().enumerate().map(|(index, text)| Line {
            number: index + 1,
            text: text.trim_end(),
        });
        Self {
            last: text.lines().count(),
            lines: numbered
                .filter(|line| {
                    let text = line.text.trim_start();
                    !text.is_empty() && !text.starts_with('!')
                })
                .collect(),
            next: 0,
            remarks: Vec::new(),
            numbered: BTreeMap::new(),
        }
    }

    pub fn peek(&self) -> Option<Line<'a>> {
        self.lines.get(self.next).copied()
    }

    /// The value itself; its number is kept.
    pub fn coded(&mut self, param: Param) -> Param {
        let number = param.item.parameter();
        if number != 0 {
            let first = self.numbered.entry(number).or_insert(param);
            if param.line < first.line {
                *first = param;
            }
        }
        param
    }

    pub fn remaining(&self) -> usize {
        self.lines.len() - self.next
    }

    pub fn line(&mut self, what: &str) -> Result<Line<'a>, Issue> {
        let line = self
            .peek()
            .ok_or_else(|| Issue::new(self.last, what, "the file ends before it"))?;
        self.next += 1;
        Ok(line)
    }

    fn items(
        &mut self,
        what: &str,
        names: &[&str],
        optional: usize,
    ) -> Result<(Line<'a>, Vec<&'a str>), Issue> {
        let line = self.line(what)?;
        let mut found = items(line.body());
        if found.len() > names.len() {
            let extra = found.split_off(names.len());
            // Words are a comment.
            let is_number = Number::parse(extra[0]).is_some();
            let is_zero = |word: &&str| Number::parse(word).is_none_or(|n| n.get() == 0.0);
            if is_number && !extra.iter().all(is_zero) {
                self.remarks.push(Issue::new(
                    line.number,
                    what,
                    format!(
                        "{} is left out: the line has {} items",
                        extra.join(" "),
                        names.len()
                    ),
                ));
            }
        }
        if found.len() + optional < names.len() {
            let missing = names[found.len()];
            return Err(Issue::new(
                line.number,
                what,
                format!(
                    "{} items where {} belong; {missing} is missing",
                    found.len(),
                    names.len()
                ),
            ));
        }
        Ok((line, found))
    }

    /// Numbers in the order of `names`, of which the last `optional` may be missing.
    pub fn numbers(
        &mut self,
        what: &str,
        names: &[&str],
        optional: usize,
    ) -> Result<At<Vec<Number>>, Issue> {
        let (line, found) = self.items(what, names, optional)?;
        let values = found
            .iter()
            .zip(names)
            .map(|(text, name)| number(line.number, name, text));
        Ok(line.at(values.collect::<Result<_, _>>()?))
    }

    /// Numbers in the order of `names`. The program takes the missing ones for zero if the line
    /// comes right after `above` and holds nothing but numbers.
    pub fn codewords(
        &mut self,
        what: &str,
        names: &[&str],
        above: usize,
    ) -> Result<Vec<Number>, Issue> {
        let is_plain = self
            .peek()
            .is_some_and(|line| line.number == above + 1 && line.body() == line.text);
        let optional = if is_plain { names.len() - 1 } else { 0 };
        let At { line, mut item } = self.numbers(what, names, optional)?;
        if item.len() < names.len() {
            let reason = format!(
                "{} where {} belong; the rest are 0",
                item.len(),
                names.len()
            );
            self.remarks.push(Issue::new(line, what, reason));
            item.resize(names.len(), Number::default());
        }
        Ok(item)
    }

    /// The items of a line with words in it, `count` or more.
    pub fn mixed(&mut self, what: &str, count: usize) -> Result<(Line<'a>, Vec<&'a str>), Issue> {
        let line = self.line(what)?;
        let words = line.words();
        if words.len() < count {
            return Err(Issue::new(
                line.number,
                what,
                format!("{} items where {count} belong", words.len()),
            ));
        }
        Ok((line, words))
    }
}

/// The numbers in words that follow a name, split like the rest of the free format.
pub(crate) fn split<'a>(words: &[&'a str]) -> Vec<&'a str> {
    words.iter().flat_map(|word| items(word)).collect()
}

pub(crate) fn parse_number(line: Line, name: &str, text: &str) -> Result<Number, Issue> {
    number(line.number, name, text)
}
