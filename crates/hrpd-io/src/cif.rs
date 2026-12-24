//! The words and loops of a CIF.

/// Whether it stood in quotes or between semicolons, and the text without them.
pub type Word<'a> = (bool, &'a str);

/// The words of a CIF; whether one stood in quotes or between semicolons goes with it.
pub fn words(text: &str) -> Vec<Word<'_>> {
    let mut found = Vec::new();
    let mut rest = text;
    let mut starts_line = true;
    loop {
        let trimmed = rest.trim_start_matches(|c: char| c.is_whitespace() && c != '\n');
        let Some(first) = trimmed.chars().next() else {
            return found;
        };
        let at_start = starts_line && trimmed.len() == rest.len();
        starts_line = false;
        match first {
            '\n' => {
                rest = &trimmed[1..];
                starts_line = true;
            }
            '#' => rest = trimmed.find('\n').map_or("", |end| &trimmed[end..]),
            ';' if at_start => {
                let end = trimmed.find("\n;").unwrap_or(trimmed.len());
                found.push((true, &trimmed[1..end]));
                rest = trimmed.get(end + 2..).unwrap_or("");
            }
            '\'' | '"' => {
                let inner = &trimmed[1..];
                let closes = |&(at, _): &(usize, &str)| {
                    let next = inner[at + 1..].chars().next();
                    next.is_none_or(char::is_whitespace)
                };
                let end = inner.match_indices(first).find(closes);
                let end = end.map_or(inner.len(), |(at, _)| at);
                found.push((true, &inner[..end]));
                rest = inner.get(end + 1..).unwrap_or("");
            }
            _ => {
                let end = trimmed.find(char::is_whitespace).unwrap_or(trimmed.len());
                found.push((false, &trimmed[..end]));
                rest = &trimmed[end..];
            }
        }
    }
}

/// A number and, in brackets, its uncertainty.
pub fn with_esd(word: &str) -> Option<[f64; 2]> {
    let Some((value, esd)) = word.split_once('(') else {
        return Some([word.parse().ok()?, 0.0]);
    };
    let digits = value.split_once('.').map_or(0, |(_, part)| part.len());
    let esd: f64 = esd.strip_suffix(')')?.parse().ok()?;
    Some([value.parse().ok()?, esd / 10f64.powi(digits as i32)])
}

/// The name of an item, with the dots of mmCIF as underscores.
#[must_use]
pub fn name(word: &Word) -> Option<String> {
    let is_name = !word.0 && word.1.starts_with('_');
    is_name.then(|| word.1.to_ascii_lowercase().replace('.', "_"))
}

/// A `loop_`.
pub struct Table<'w, 'a> {
    /// Of the data block it is in.
    pub block: &'a str,
    pub names: Vec<String>,
    /// Row after row.
    pub body: &'w [Word<'a>],
}

#[must_use]
pub fn tables<'w, 'a>(words: &'w [Word<'a>]) -> Vec<Table<'w, 'a>> {
    let header = |word: &Word<'a>, start: &str| {
        let found = word.1.get(..start.len())?.eq_ignore_ascii_case(start);
        (found && !word.0).then(|| &word.1[start.len()..])
    };
    let is_loop = |word: &Word| !word.0 && word.1.eq_ignore_ascii_case("loop_");
    let mut found = Vec::new();
    let (mut block, mut at) = ("", 0);
    while let Some(word) = words.get(at) {
        at += 1;
        if let Some(own) = header(word, "data_") {
            block = own;
        }
        if !is_loop(word) {
            continue;
        }
        let names: Vec<String> = words[at..].iter().map_while(name).collect();
        at += names.len();
        let ends = |word: &Word<'a>| {
            let mut headers = ["data_", "save_"].iter();
            name(word).is_some()
                || is_loop(word)
                || headers.any(|start| header(word, start).is_some())
        };
        let length = words[at..].iter().position(ends);
        let body = &words[at..length.map_or(words.len(), |length| at + length)];
        at += body.len();
        found.push(Table { block, names, body });
    }
    found
}
