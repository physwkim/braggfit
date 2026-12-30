//! From text to the structure.

use crate::pcr::model::*;
use crate::pcr::text::{At, Issue, Lines, Number, parse_number, split};

type Result<T> = std::result::Result<T, Issue>;

pub(crate) const LINE_4: &[&str] = &[
    "Job", "Npr", "Nph", "Nba", "Nex", "Nsc", "Nor", "Dum", "Iwg", "Ilo", "Ias", "Res", "Ste",
    "Nre", "Cry", "Uni", "Cor", "Opt", "Aut",
];
pub(crate) const LINE_4_COMMON: &[&str] = &["Nph", "Dum", "Ias", "Nre", "Cry", "Opt", "Aut"];
pub(crate) const LINE_4_PATTERN: &[&str] = &[
    "Job", "Npr", "Nba", "Nex", "Nsc", "Nor", "Iwg", "Ilo", "Res", "Ste", "Uni", "Cor", "Anm",
    "Int",
];
pub(crate) const LINE_7: &[&str] = &[
    "Ipr", "Ppl", "Ioc", "Mat", "Pcr", "Ls1", "Ls2", "Ls3", "NLI", "Prf", "Ins", "Rpa", "Sym",
    "Hkl", "Fou", "Sho", "Ana",
];
pub(crate) const LINE_9: &[&str] = &[
    "NCY", "Eps", "R_at", "R_an", "R_pr", "R_gl", "Thmin", "Step", "Thmax", "PSD", "Sent0",
];
pub(crate) const LINE_19: &[&str] = &[
    "Nat", "Dis", "Ang", "Pr1", "Pr2", "Pr3", "Jbt", "Irf", "Isy", "Str", "Furth", "ATZ", "Nvk",
    "Npr", "More",
];
pub(crate) const LINE_19_COMMON: &[&str] = &[
    "Nat", "Dis", "Ang", "Jbt", "Isy", "Str", "Furth", "ATZ", "Nvk", "More",
];
pub(crate) const LINE_19_1: &[&str] = &[
    "Jvi",
    "Jdi",
    "Hel",
    "Sol",
    "Mom",
    "Ter",
    "Brind",
    "RMua",
    "RMub",
    "RMuc",
    "Jtyp",
    "Nsp_Ref",
    "Ph_Shift",
    "N_Domains",
];

pub(crate) const IABSCOR: &str = "Iabscor";
pub(crate) const FLIGHT_OPTICS: &[&str] = &["Bkpos", "Wdt", IABSCOR];
const FLIGHT_SAMPLE: &[&str] = &["Scale", "Extinc", "Bov", "Str1", "Str2", "Str3"];

/// Items that need not be whole numbers.
const REAL: &[&str] = &[
    "Eps", "R_at", "R_an", "R_pr", "R_gl", "Thmin", "Step", "Thmax", "PSD", "Sent0", "Pr1", "Pr2",
    "Pr3", "ATZ", "Brind", "RMua", "RMub", "RMuc", "Ph_Shift",
];

/// More than all satellites of three waves up to the order 4 of each.
const MOST_HARMONICS: usize = 1000;

/// `Npr` of a pseudo-Voigt function convoluted with back-to-back exponentials, with those of
/// thermal and epithermal neutrons, and with the pulse of Ikeda and Carpenter.
const BACK_TO_BACK: i32 = 9;
pub(crate) const TWO_SPECTRA: i32 = 10;
pub(crate) const IKEDA_CARPENTER: i32 = 13;
const FLIGHT_FUNCTIONS: [i32; 3] = [BACK_TO_BACK, TWO_SPECTRA, IKEDA_CARPENTER];
/// Those that give peaks over energies.
const ENERGY_FUNCTIONS: [i32; 10] = [0, 1, 2, 3, 4, 5, 7, 8, 11, 12];
/// The pseudo-Voigt function alone, by angle and over times.
pub(crate) const THOMPSON_COX_HASTINGS: i32 = 7;

struct Row {
    line: usize,
    names: &'static [&'static str],
    values: Vec<Number>,
}

impl Row {
    fn real(&self, name: &str) -> Option<Number> {
        let index = self.names.iter().position(|n| *n == name)?;
        self.values.get(index).copied()
    }

    fn int(&self, name: &str) -> Option<i32> {
        self.real(name).map(|value| value.get() as i32)
    }

    fn count(&self, name: &str) -> Result<usize> {
        let value = self.int(name).unwrap_or(0);
        usize::try_from(value)
            .map_err(|_| self.issue(name, format!("{value} is not a number of lines")))
    }

    fn at<T>(&self, item: T) -> At<T> {
        At {
            line: self.line,
            item,
        }
    }

    fn issue(&self, name: &str, reason: impl Into<String>) -> Issue {
        Issue::new(self.line, name, reason)
    }
}

fn whole(line: usize, name: &str, value: Number) -> Result<i32> {
    let value = value.get();
    if value.fract() == 0.0 && value.abs() <= f64::from(i32::MAX) {
        Ok(value as i32)
    } else {
        Err(Issue::new(line, name, format!("{value} is not an integer")))
    }
}

fn row(
    lines: &mut Lines,
    what: &str,
    names: &'static [&'static str],
    optional: usize,
) -> Result<Row> {
    let At { line, item: values } = lines.numbers(what, names, optional)?;
    for (name, value) in names.iter().zip(&values) {
        if !REAL.contains(name) {
            whole(line, name, *value)?;
        }
    }
    Ok(Row {
        line,
        names,
        values,
    })
}

fn code_names(names: &[&str]) -> Vec<String> {
    names.iter().map(|name| format!("code of {name}")).collect()
}

fn join(values: At<Vec<Number>>, codes: Vec<Number>, lines: &mut Lines) -> Vec<Param> {
    let pairs = values.item.iter().zip(codes);
    pairs
        .map(|(&value, code)| lines.coded(values.at(Coded { value, code })))
        .collect()
}

/// A line of values and a line of their codewords.
fn coded(lines: &mut Lines, what: &str, names: &[&str]) -> Result<Vec<Param>> {
    let values = lines.numbers(what, names, 0)?;
    let codes = codes(lines, values.line, what, names)?;
    Ok(join(values, codes, lines))
}

/// The codewords of the values on line `above`.
fn codes(lines: &mut Lines, above: usize, what: &str, names: &[&str]) -> Result<Vec<Number>> {
    let names = code_names(names);
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    lines.codewords(&format!("codewords of {what}"), &names, above)
}

/// Values and codewords in turn on one line.
fn pairs(lines: &mut Lines, what: &str, names: &[&str]) -> Result<Vec<Param>> {
    let codes = code_names(names);
    let both: Vec<&str> = names
        .iter()
        .zip(&codes)
        .flat_map(|(name, code)| [*name, code.as_str()])
        .collect();
    let read = lines.numbers(what, &both, 0)?;
    Ok(pair_up(&read, lines))
}

fn pair_up(read: &At<Vec<Number>>, lines: &mut Lines) -> Vec<Param> {
    let (chunks, _) = read.item.as_chunks::<2>();
    chunks
        .iter()
        .map(|&[value, code]| lines.coded(read.at(Coded { value, code })))
        .collect()
}

fn lookup(names: &'static [&'static str], values: Vec<Param>) -> impl Fn(&str) -> Option<Param> {
    move |name| {
        let index = names.iter().position(|n| *n == name)?;
        values.get(index).copied()
    }
}

fn integers(lines: &mut Lines, what: &str, names: &[&str]) -> Result<At<Vec<i32>>> {
    some_integers(lines, what, names, 0)
}

/// The last `optional` may be missing.
fn some_integers(
    lines: &mut Lines,
    what: &str,
    names: &[&str],
    optional: usize,
) -> Result<At<Vec<i32>>> {
    let read = lines.numbers(what, names, optional)?;
    let values = read.item.iter().zip(names);
    let values = values.map(|(value, name)| whole(read.line, name, *value));
    Ok(At {
        line: read.line,
        item: values.collect::<Result<_>>()?,
    })
}

fn repeat<T>(count: usize, mut read: impl FnMut() -> Result<T>) -> Result<Vec<T>> {
    // Not sized in advance: a damaged count may be anything.
    let mut list = Vec::new();
    for _ in 0..count {
        list.push(read()?);
    }
    Ok(list)
}

/// The `WGHT` lines, one for each pattern that asks for one as long as they last.
fn weights(lines: &mut Lines, heads: &[Head]) -> Result<Vec<Option<At<String>>>> {
    let mut given = Vec::new();
    while lines.peek().is_some_and(|l| l.first_word() == "WGHT") {
        given.push(text(lines, "WGHT")?);
    }
    let asks = |head: &&Head| head.control.item.iwg == 3;
    let asking = heads.iter().filter(asks).count();
    if let Some(extra) = given.get(asking) {
        let reason = "more of them than patterns with Iwg = 3";
        return Err(Issue::new(extra.line, "WGHT", reason));
    }
    if let (Some(first), true) = (given.first(), asking > 1) {
        let reason = "taken in the order of the patterns with Iwg = 3; the program gives the last \
                      line to the first of them and the standard weights to the others";
        lines.remarks.push(Issue::new(first.line, "WGHT", reason));
    }
    let mut given = given.into_iter();
    let own = |head: &Head| asks(&head).then(|| given.next()).flatten();
    Ok(heads.iter().map(own).collect())
}

fn text(lines: &mut Lines, what: &str) -> Result<At<String>> {
    let line = lines.line(what)?;
    Ok(line.at(line.text.trim().to_owned()))
}

fn name_of_file(lines: &mut Lines, what: &str) -> Result<At<String>> {
    let (line, words) = lines.mixed(what, 1)?;
    Ok(line.at(words.join(" ")))
}

impl Pcr {
    /// Reads a control file.
    ///
    /// # Errors
    ///
    /// The first line that does not hold what belongs there, or that asks for something the
    /// structure cannot hold.
    pub fn parse(text: &str) -> std::result::Result<Reading, Issue> {
        let mut lines = Lines::new(text);
        let pcr = read(&mut lines)?;
        while let Some(line) = lines.peek() {
            lines.line("")?;
            lines.remarks.push(Issue::new(
                line.number,
                "end of the file",
                format!("not read: {}", line.text.trim()),
            ));
        }
        Ok(Reading {
            pcr,
            remarks: lines.remarks,
        })
    }
}

/// What line 4 says of one pattern, with the numbers of lines to come.
struct Head {
    control: At<PatternControl>,
    nba: i32,
    nex: usize,
    nsc: i32,
    is_list: bool,
}

/// `alone` is whether a list is meant by `Cry` and not by `Int`.
fn head(row: &Row, alone: bool) -> Result<Head> {
    let mut control = PatternControl::find(|name| row.int(name));
    let is_list = alone || control.int != 0;
    if is_list {
        let lines_of = [("Nba", "background"), ("Nex", "excluded regions")];
        for (name, what) in lines_of {
            if row.int(name).unwrap_or(0) != 0 {
                return Err(row.issue(name, format!("a list has no {what}")));
            }
        }
        // The program looks at no unit where each reflection has its wavelength.
        if control.uni == 1 && control.job == WHITE {
            control.uni = 0;
        }
        if control.uni != 0 {
            return Err(row.issue("Uni", "a list has one wavelength"));
        }
    }
    if control.uni == 1 {
        if ![-1, -3].contains(&control.job) {
            let reason = format!("{} is not neutron time of flight", control.job);
            return Err(row.issue("Job", reason));
        }
        if control.npr != THOMPSON_COX_HASTINGS && !FLIGHT_FUNCTIONS.contains(&control.npr) {
            let reason = format!(
                "{}: the time of flight functions are 7, 9, 10 and 13",
                control.npr
            );
            return Err(row.issue("Npr", reason));
        }
    } else if control.uni == 2 {
        if control.job != 0 {
            let reason = format!("{} with energies, which are of X-rays", control.job);
            return Err(row.issue("Job", reason));
        }
        if !ENERGY_FUNCTIONS.contains(&control.npr) {
            let reason = format!(
                "{}: the functions over energies are 0 to 5, 7, 8, 11 and 12",
                control.npr
            );
            return Err(row.issue("Npr", reason));
        }
    } else if control.uni != 0 {
        let reason = format!("{}: angles, times and energies are 0 to 2", control.uni);
        return Err(row.issue("Uni", reason));
    } else if !(0..=3).contains(&control.job)
        && !(is_list && [WHITE, ELECTRONS].contains(&control.job))
    {
        return Err(row.issue(
            "Job",
            format!("{} is not constant wavelength diffraction", control.job),
        ));
    }
    if control.uni == 0 && FLIGHT_FUNCTIONS.contains(&control.npr) {
        return Err(row.issue(
            "Npr",
            format!("{} is a time of flight function", control.npr),
        ));
    }
    Ok(Head {
        control: row.at(control),
        nba: row.int("Nba").unwrap_or(0),
        nex: row.count("Nex")?,
        nsc: row.int("Nsc").unwrap_or(0),
        is_list,
    })
}

fn read(lines: &mut Lines) -> Result<Pcr> {
    let title = text(lines, "COMM")?;
    let start = title.item.to_uppercase();
    if start.starts_with("TITL") {
        return Err(Issue::new(
            title.line,
            "TITL",
            "files in command mode are not supported",
        ));
    }
    let flags = if lines.peek().is_some_and(|l| l.first_word() == "NPATT") {
        Some(pattern_flags(lines)?)
    } else {
        None
    };
    if flags.is_none() && !start.starts_with("COMM") {
        return Err(Issue::new(
            title.line,
            "COMM",
            "the first line of a file without NPATT does not begin with COMM",
        ));
    }
    let layout = if flags.is_some() {
        Layout::Multi
    } else {
        Layout::Single
    };

    let (common, heads) = if let Some(flags) = &flags {
        let common = row(lines, "line of Nph", LINE_4_COMMON, 2)?;
        if job(&common)? == SIMULATED {
            let reason = "4: the program calculates no list for several patterns";
            return Err(common.issue("Cry", reason));
        }
        let heads = repeat(flags.len(), || {
            let row = row(lines, "line of Job", LINE_4_PATTERN, 2)?;
            head(&row, false)
        })?;
        (common, heads)
    } else {
        let row = row(lines, "line of Job", LINE_4, 2)?;
        let alone = job(&row)? != 0;
        let head = head(&row, alone)?;
        (row, vec![head])
    };
    let count = heads.len();
    let mut weights = weights(lines, &heads)?.into_iter();
    let nre = common.count("Nre")?;
    let nph = common.count("Nph")?;

    let mut data = vec![None; count];
    if layout == Layout::Multi {
        for file in &mut data {
            *file = Some(name_of_file(lines, "name of the data file")?);
        }
    }
    let mut resolutions = Vec::new();
    for head in &heads {
        resolutions.push(if head.control.item.res == 0 {
            None
        } else {
            Some(name_of_file(lines, "name of the resolution file")?)
        });
    }

    let mut points = Vec::new();
    let mut with_points = |lines: &mut Lines, row: &Row| {
        let own = row.at(PatternOutput::find(|name| row.int(name)));
        points.push(match own.item.ipr {
            -2 => Some(name_of_file(lines, "name of the file with points")?),
            _ => None,
        });
        Ok(own)
    };
    let (output, outputs) = match layout {
        Layout::Single => {
            let row = row(lines, "line of Ipr", LINE_7, 0)?;
            let own = with_points(lines, &row)?;
            (row.at(Output::find(|name| row.int(name))), vec![own])
        }
        Layout::Multi => {
            let common = row(lines, "line of Mat", Output::LABELS, 0)?;
            let own = repeat(count, || {
                let row = row(lines, "line of Ipr", PatternOutput::LABELS, 0)?;
                with_points(lines, &row)
            })?;
            (common.at(Output::find(|name| common.int(name))), own)
        }
    };

    let mut optics = Vec::new();
    for head in &heads {
        if head.is_list {
            optics.push((head.control.at(Optics::default()), None));
            continue;
        }
        let (what, names, optional) = if head.control.item.uni != 0 {
            ("line of Bkpos", FLIGHT_OPTICS, 0)
        } else {
            ("line of Lambda1", Optics::LABELS, 1)
        };
        let read = lines.numbers(what, names, optional)?;
        let row = Row {
            line: read.line,
            names,
            values: read.item,
        };
        let absorption = match row.real(IABSCOR) {
            Some(kind) => Some(row.at(whole(row.line, IABSCOR, kind)?)),
            None => None,
        };
        optics.push((row.at(Optics::find(|name| row.real(name))), absorption));
    }

    let mut commands = Vec::new();
    while let Some(line) = lines.peek().filter(|line| !line.is_numeric()) {
        if !matches!(line.first_word().as_str(), "VARY" | "FIX") {
            break;
        }
        commands.push(text(lines, "command")?);
    }

    let (cycles, ranges) = match layout {
        Layout::Single => {
            let row = row(lines, "line of NCY", LINE_9, 5)?;
            if matches!(row.values.len(), 7 | 8) {
                return Err(row.issue("line of NCY", "Thmax is missing"));
            }
            let range = row.at(Range::find(|name| row.real(name)));
            (row.at(Cycles::find(|name| row.real(name))), vec![range])
        }
        Layout::Multi => {
            let common = row(lines, "line of NCY", Cycles::LABELS, 0)?;
            let mut own = Vec::new();
            for head in &heads {
                own.push(if head.is_list {
                    head.control.at(Range::default())
                } else {
                    let row = row(lines, "line of Thmin", Range::LABELS, 2)?;
                    row.at(Range::find(|name| row.real(name)))
                });
            }
            (common.at(Cycles::find(|name| common.real(name))), own)
        }
    };

    let mut tables = Vec::new();
    for head in &heads {
        let points = if head.nba > 1 || head.nba < -5 {
            repeat(head.nba.unsigned_abs() as usize, || background_point(lines))?
        } else {
            Vec::new()
        };
        let excluded = repeat(head.nex, || {
            let read = lines.numbers("excluded region", &["low", "high"], 0)?;
            Ok(At {
                line: read.line,
                item: [read.item[0], read.item[1]],
            })
        })?;
        tables.push((points, excluded));
    }
    let mut factors = Vec::new();
    for head in &heads {
        factors.push(repeat(head.nsc.unsigned_abs() as usize, || {
            scattering(lines, head)
        })?);
    }

    let refined = integers(lines, "number of refined parameters", &["Maxs"])?;
    let refined = At {
        line: refined.line,
        item: refined.item[0],
    };

    let mut patterns = Vec::new();
    let flags = flags.unwrap_or_else(|| {
        vec![(
            At {
                line: common.line,
                item: true,
            },
            None,
        )]
    });
    let all = flags.into_iter().zip(heads).zip(data).zip(resolutions);
    let all = all
        .zip(outputs)
        .zip(points)
        .zip(optics)
        .zip(ranges)
        .zip(tables);
    for (item, scattering) in all.zip(factors) {
        let ((((((((flag, head), data), resolution), output), file), optics), range), table) = item;
        let (optics, absorption) = optics;
        let mut more = false;
        let mut own = (Shifts::default(), None, None);
        match absorption {
            Some(iabscor) if head.control.item.uni == 2 => own.2 = Some(energy(lines, iabscor)?),
            Some(iabscor) => own.1 = Some(flight(lines, iabscor, head.control.item.npr)?),
            None if head.is_list => {}
            None => (own.0, more) = shifts(lines)?,
        }
        let (shifts, flight, energy) = own;
        let microabsorption = if more {
            let values = pairs(lines, "line of P0", Microabsorption::LABELS)?;
            Some(Microabsorption::find(lookup(
                Microabsorption::LABELS,
                values,
            )))
        } else {
            None
        };
        let (points, excluded) = table;
        let background = if head.is_list {
            Background::Polynomial(Vec::new())
        } else {
            background(lines, head.nba, points)?
        };
        patterns.push(Pattern {
            active: flag.0,
            weight: flag.1,
            control: head.control,
            data,
            resolution,
            output,
            points: file,
            optics,
            ratio: At {
                line: optics.line,
                item: Coded {
                    value: optics.item.ratio,
                    code: Number::default(),
                },
            },
            flight,
            energy,
            range,
            background,
            excluded,
            scattering,
            shifts,
            microabsorption,
            plot: None,
            is_list: head.is_list,
            weights: weights.next().flatten(),
        });
    }

    let phases = repeat(nph, || phase(lines, layout, &patterns, job(&common)?))?;
    let limits = repeat(nre, || limit(lines))?;
    let search = match job(&common)? {
        2 => &SEARCH[..1],
        3 => &SEARCH[1..],
        _ => &[],
    };
    let search = search
        .iter()
        .map(|(what, names, optional)| lines.numbers(what, names, *optional));
    let search = search.collect::<Result<_>>()?;
    let sums = restrained_sums(lines, &output, job(&common)?)?;
    let constraints = constraints(lines, &output, job(&common)?)?;
    for pattern in &mut patterns {
        if pattern.output.item.ppl == 1 && lines.peek().is_some() {
            pattern.plot = Some(integers(lines, "line of Iscale", &["Iscale", "Idif"])?);
        }
    }
    let mut plots = Vec::new();
    while lines.peek().is_some_and(|line| line.is_numeric()) {
        plots.push(lines.numbers("range to plot", &["2Th1", "2Th2", "pattern"], 1)?);
    }

    if let Some(param) = lines.numbered.get(&u32::MAX) {
        let reason = format!("{} is no codeword", param.item.code);
        return Err(Issue::new(param.line, "codeword", reason));
    }
    Ok(Pcr {
        title,
        layout,
        control: common.at(Control::find(|name| common.int(name))),
        output,
        commands,
        cycles,
        refined,
        patterns,
        phases,
        limits,
        search,
        sums,
        constraints,
        plots,
        numbered: std::mem::take(&mut lines.numbered),
    })
}

fn job(row: &Row) -> Result<i32> {
    match row.int("Cry").unwrap_or(0) {
        cry @ 0..=SIMULATED => Ok(cry),
        cry => Err(row.issue("Cry", format!("{cry}: this kind of job is not supported"))),
    }
}

/// `Cry` of a list that the program calculates.
const SIMULATED: i32 = 4;

/// The line of a Monte Carlo search, and the three of simulated annealing.
const SEARCH: [(&str, &[&str], usize); 4] = [
    (
        "line of Nconfg",
        &["Nconfg", "Nsolu", "Num_Ref", "Nscalef"],
        0,
    ),
    (
        "line of T_ini",
        &[
            "T_ini", "Anneal", "Accept", "NumTemps", "NumThCyc", "InitConf", "Seed",
        ],
        1,
    ),
    (
        "line of NCyclM",
        &["NCyclM", "Nsolu", "Num_Ref", "Nscalef", "NAlgor"],
        1,
    ),
    ("line of ISwap", &["ISwap", "Var-Real/Imag"], 0),
];

/// Whether a pattern takes part, and its weight.
type Flag = (At<bool>, Option<At<Number>>);

/// `NPATT n`, whether each takes part, and `W_PAT`, their weights.
fn pattern_flags(lines: &mut Lines) -> Result<Vec<Flag>> {
    let (line, words) = lines.mixed("NPATT", 2)?;
    let count = parse_number(line, "NPATT", words[1])?;
    let count = whole(line.number, "NPATT", count)?;
    // A pattern has a line of its own below, so there cannot be more of them than lines.
    let count = usize::try_from(count)
        .ok()
        .filter(|count| (1..=lines.remaining()).contains(count))
        .ok_or_else(|| Issue::new(line.number, "NPATT", format!("{count} patterns")))?;
    let mut active = vec![line.at(true); count];
    let flags = split(&words[2..]);
    if !flags.is_empty() && flags.len() != count {
        return Err(Issue::new(
            line.number,
            "NPATT",
            format!("{} flags for {count} patterns", flags.len()),
        ));
    }
    for (active, flag) in active.iter_mut().zip(flags) {
        let flag = parse_number(line, "flag of a pattern", flag)?;
        active.item = whole(line.number, "flag of a pattern", flag)? != 0;
    }
    let mut weights = vec![None; count];
    if lines.peek().is_some_and(|l| l.first_word() == "W_PAT") {
        let (line, words) = lines.mixed("W_PAT", 1 + count)?;
        for (weight, word) in weights.iter_mut().zip(split(&words[1..])) {
            *weight = Some(line.at(parse_number(line, "W_PAT", word)?));
        }
    }
    Ok(active.into_iter().zip(weights).collect())
}

fn background_point(lines: &mut Lines) -> Result<Point> {
    let read = lines.numbers("background point", &["position", "background", "code"], 1)?;
    Ok(Point {
        two_theta: read.item[0],
        value: lines.coded(read.at(Coded {
            value: read.item[1],
            code: read.item.get(2).copied().unwrap_or_default(),
        })),
    })
}

fn scattering(lines: &mut Lines, head: &Head) -> Result<At<Scattering>> {
    const WHAT: &str = "scattering factor";
    let (line, words) = lines.mixed(WHAT, 4)?;
    let numbers = split(&words[1..]);
    if numbers.len() < 3 {
        return Err(Issue::new(line.number, WHAT, "ITY is missing"));
    }
    let ity = parse_number(line, "ITY", numbers[2])?;
    let ity = whole(line.number, "ITY", ity)?;
    let xray = matches!(head.control.item.job, 0 | 2 | ELECTRONS);
    // With electrons the program reads the form factor whatever ITY is.
    let own = match head.control.item.job {
        ELECTRONS => true,
        _ if xray => ity == 0,
        _ => ity == 1,
    };
    let form = if !own {
        Form::Tabulated
    } else if head.nsc > 0 {
        let names: &[&str] = if xray {
            &["A1", "B1", "A2", "B2", "A3", "B3", "A4", "B4", "C"]
        } else {
            &["A", "a", "B", "b", "C", "c", "D"]
        };
        Form::Gaussians(lines.numbers("form factor", names, 0)?)
    } else {
        let mut table = Vec::new();
        loop {
            let read = lines.numbers("form factor", &["2000 sin/lambda", "f"], 1)?;
            if read.item.first().is_some_and(|s| s.get() == -100.0) {
                break;
            }
            let Some(f) = read.item.get(1) else {
                return Err(Issue::new(read.line, "form factor", "f is missing"));
            };
            table.push(At {
                line: read.line,
                item: [read.item[0], *f],
            });
        }
        Form::Table(table)
    };
    Ok(line.at(Scattering {
        name: words[0].to_owned(),
        dfp: parse_number(line, "DFP", numbers[0])?,
        dfpp: parse_number(line, "DFPP", numbers[1])?,
        ity,
        form,
    }))
}

/// Line 14, and whether line 15 follows.
fn shifts(lines: &mut Lines) -> Result<(Shifts, bool)> {
    let names = [
        "Zero", "code", "SyCos", "code", "SySin", "code", "Lambda", "code", "More",
    ];
    let read = lines.numbers("line of Zero", &names, 3)?;
    if read.item.len() == 7 {
        return Err(Issue::new(read.line, "Lambda", "its code is missing"));
    }
    let more = match read.item.get(8) {
        Some(more) => whole(read.line, "More", *more)? != 0,
        None => false,
    };
    let shifts = Shifts::find(lookup(Shifts::LABELS, pair_up(&read, lines)));
    Ok((shifts, more))
}

/// Line 14 of a pattern by time of flight; older files have no `Dtt_1overd`.
fn flight(lines: &mut Lines, iabscor: At<i32>, npr: i32) -> Result<Flight> {
    let names = [
        "Zero",
        "code",
        "Dtt1",
        "code",
        "Dtt2",
        "code",
        "Dtt_1overd",
        "code",
        "2ThetaBank",
    ];
    let mut read = lines.numbers("line of Zero", &names, 2)?;
    if read.item.len() == 8 {
        return Err(Issue::new(read.line, "2ThetaBank", "is missing"));
    }
    let two_theta = At {
        line: read.line,
        item: read.item.pop().unwrap_or_default(),
    };
    let law = FlightLaw::find(lookup(FlightLaw::LABELS, pair_up(&read, lines)));
    let thermal = if npr == TWO_SPECTRA {
        let values = coded(lines, "thermal neutrons", ThermalLaw::LABELS)?;
        Some(ThermalLaw::find(lookup(ThermalLaw::LABELS, values)))
    } else {
        None
    };
    Ok(Flight {
        iabscor,
        law,
        thermal,
        two_theta,
    })
}

/// Line 14 of a pattern by energy.
fn energy(lines: &mut Lines, iabscor: At<i32>) -> Result<Energy> {
    let names = ["Zero", "code", "StE1", "code", "StE2", "code", "2ThetaBank"];
    let mut read = lines.numbers("line of Zero", &names, 0)?;
    let two_theta = At {
        line: read.line,
        item: read.item.pop().unwrap_or_default(),
    };
    Ok(Energy {
        iabscor,
        law: EnergyLaw::find(lookup(EnergyLaw::LABELS, pair_up(&read, lines))),
        two_theta,
    })
}

const TERMS: [&str; 6] = ["1st", "2nd", "3rd", "4th", "5th", "6th"];

fn background(lines: &mut Lines, nba: i32, points: Vec<Point>) -> Result<Background> {
    let mut six = |count: usize| -> Result<Vec<Param>> {
        let blocks = repeat(count, || coded(lines, "background", &TERMS))?;
        Ok(blocks.concat())
    };
    Ok(match nba {
        0 => Background::Polynomial(six(1)?),
        -3 => Background::Polynomial(six(2)?),
        -4 => Background::Cosine(six(3)?),
        -5 => Background::Chebyshev(six(4)?),
        -1 => Background::Debye {
            polynomial: six(1)?,
            amplitudes: six(1)?,
            distances: six(1)?,
        },
        1 => Background::File(coded(
            lines,
            "background from a file",
            &["b1", "b2", "b3", "b4"],
        )?),
        -2 => Background::Filter(some_integers(
            lines,
            "background filter",
            &["FWINDOW", "win_cyc"],
            1,
        )?),
        2.. => Background::Linear(points),
        _ => Background::Spline(points),
    })
}

fn phase(lines: &mut Lines, layout: Layout, patterns: &[Pattern], cry: i32) -> Result<Phase> {
    let name = text(lines, "name of the phase")?;
    let mut commands = Vec::new();
    if lines.peek().is_some_and(|l| l.first_word() == "COMMANDS") {
        lines.line("COMMANDS")?;
        loop {
            let line = lines.line("END_COMMANDS")?;
            let word = line.first_word();
            if word == "END_COMMANDS" || word == "END" {
                break;
            }
            commands.push(line.at(line.text.trim().to_owned()));
        }
    }

    let names = match layout {
        Layout::Single => LINE_19,
        Layout::Multi => LINE_19_COMMON,
    };
    let first = row(lines, "line of Nat", names, 0)?;
    let control = PhaseControl::find(|name| first.int(name));
    supported(&first, &control)?;
    let nat = first.count("Nat")?;
    let furth = first.count("Furth")?;

    let second = if first.int("More") == Some(0) {
        None
    } else {
        Some(match layout {
            Layout::Single => row(lines, "line of Jvi", LINE_19_1, 8)?,
            Layout::Multi => row(lines, "line of Jvi", PhaseExtra::LABELS, 1)?,
        })
    };
    let extra = second
        .as_ref()
        .map(|row| row.at(PhaseExtra::find(|name| row.int(name))));

    let mut heads = Vec::new();
    match layout {
        Layout::Single => {
            let find = |name: &str| {
                let more = second.as_ref().and_then(|row| row.real(name));
                first.real(name).or(more)
            };
            let control = ContributionControl::find(|name| find(name).map(|v| v.get() as i32));
            let orientation = first.at(Orientation::find(find));
            heads.push(Some((first.at(control), orientation)));
        }
        Layout::Multi => {
            let names: Vec<String> = (1..=patterns.len())
                .map(|i| format!("pattern {i}"))
                .collect();
            let names: Vec<&str> = names.iter().map(String::as_str).collect();
            let flags = integers(lines, "contributions to the patterns", &names)?;
            for flag in flags.item {
                if flag == 0 {
                    heads.push(None);
                    continue;
                }
                let row = row(lines, "line of Irf", ContributionControl::LABELS, 2)?;
                let control = row.at(ContributionControl::find(|name| row.int(name)));
                let read = self::row(lines, "line of Pr1", Orientation::LABELS, 0)?;
                let orientation = read.at(Orientation::find(|name| read.real(name)));
                heads.push(Some((control, orientation)));
            }
        }
    }

    let jdi = extra.map_or(0, |extra| extra.item.jdi);
    let bonds = if matches!(jdi.abs(), 3 | 4) {
        bonds(lines)?
    } else {
        Vec::new()
    };

    let is_group = control.isy == 2 && matches!(control.jbt, 10 | -10 | -6);
    let in_superspace = control.jbt.abs() == 7 || control.jbt.abs() == 2 && control.isy == 2;
    let mut kinds = first.at("D".to_owned());
    if in_superspace {
        nuclear_waves(lines, &mut kinds)?;
    }
    let space_group = if in_superspace {
        let (line, words) = lines.mixed("superspace group", 1)?;
        line.at(words[0].to_owned())
    } else if is_group {
        let line = lines.line("magnetic space group")?;
        let end = line.text.find(['<', '!', '#']).unwrap_or(line.text.len());
        line.at(line.text[..end].trim().to_owned())
    } else {
        space_group(lines)?
    };
    let group = if is_group {
        Some(magnetic_group(lines)?)
    } else {
        None
    };
    let symmetry = if control.isy == 0 || in_superspace || is_group {
        None
    } else {
        Some(symmetry(lines, &control)?)
    };
    let mut superspace = if in_superspace {
        Some(superspace(lines, kinds, control.nvk as usize)?)
    } else {
        None
    };
    // Flipping ratios have the atoms at once.
    let has_signs = (lines.peek())
        .is_some_and(|line| line.words().iter().all(|word| word.parse::<f64>().is_ok()));
    let time_reversal = if control.isy == 0 && control.jbt.abs() == 10 && has_signs {
        Some(text(lines, "time reversal of the operators")?)
    } else {
        None
    };
    let atoms = if control.jbt == 5 {
        repeat(nat, || {
            moment_atom(lines, false, Some(COMPONENTS.len() - 1))
        })?
    } else if control.jbt.abs() == 1 {
        let functions = match symmetry.as_ref().and_then(|s| s.moments.as_ref()) {
            Some(MomentSymmetry::Basis { imaginary, .. }) => Some(imaginary.item.len()),
            _ => None,
        };
        repeat(nat, || moment_atom(lines, control.jbt < 0, functions))?
    } else if control.jbt.abs() == 7 {
        let kinds = superspace.as_ref().map_or("", |s| s.kinds.item.as_str());
        repeat(nat, || superspace_atom(lines, kinds, control.jbt < 0))?
    } else if control.jbt == 4 {
        let mut bodies = Vec::new();
        repeat(nat, || rigid_atom(lines, &mut bodies))?
    } else {
        repeat(nat, || {
            let magnetic = matches!(control.jbt, 10 | -10 | -6);
            atom(lines, magnetic, control.jbt == -10)
        })?
    };
    let modes = if control.jbt.abs() == 6 {
        Some(modes(lines)?)
    } else {
        None
    };

    let mut contributions = Vec::new();
    for (head, pattern) in heads.into_iter().zip(patterns) {
        contributions.push(match head {
            Some((own, orientation)) => Some(contribution(
                lines,
                own,
                orientation,
                pattern,
                &control,
                extra.map(|extra| extra.item),
                cry,
            )?),
            None => None,
        });
    }

    // The program reads such lines in phases of rigid bodies alone. With modes `Furth` is the
    // number of their amplitudes.
    let furth = if control.jbt == 4 { furth } else { 0 };
    let user = repeat(furth, || {
        let (line, words) = lines.mixed("user's parameter", 3)?;
        let numbers = split(&words[1..]);
        let value = parse_number(line, "value", numbers[0])?;
        let code = parse_number(line, "code", numbers[1])?;
        Ok((
            words[0].to_owned(),
            lines.coded(line.at(Coded { value, code })),
        ))
    })?;
    let waves = repeat(control.nvk.unsigned_abs() as usize, || {
        if let Some(superspace) = &mut superspace {
            return superspace_wave(lines, superspace);
        }
        let read = coded(lines, "propagation vector", &["kx", "ky", "kz"])?;
        Ok([read[0], read[1], read[2]])
    })?;
    if let Some(superspace) = &superspace {
        satellite_sizes(lines, superspace, &mut contributions)?;
    }
    let restraints = first.count("Dis")? + first.count("Ang")?;
    let restraints = repeat(restraints, || text(lines, "restraint"))?;
    let sizes = second.as_ref().map_or(Ok(0), |row| row.count("Mom"))?;
    let sizes = repeat(sizes, || text(lines, "restraint of a moment"))?;

    Ok(Phase {
        name,
        commands,
        control: first.at(control),
        atz: first.real("ATZ").unwrap_or_default(),
        extra,
        contributions,
        bonds,
        space_group,
        symmetry,
        group,
        time_reversal,
        superspace,
        atoms,
        modes,
        user,
        waves,
        restraints,
        sizes,
    })
}

fn supported(row: &Row, control: &PhaseControl) -> Result<()> {
    let kind = match control.jbt {
        0 | 2 | -2 | 3 | -3 | 4 | 5 | 1 | -1 | 6 | -6 | 7 | -7 | 10 | -10 => None,
        15 | -15 => Some(
            "commensurate modulated structures, which the program itself has given up, are written \
             in superspace, as Jbt 7; so they are",
        ),
        _ => Some("this kind of phase is"),
    };
    if let Some(kind) = kind {
        return Err(row.issue("Jbt", format!("{}: {kind} not supported", control.jbt)));
    }
    if !(-2..=2).contains(&control.isy) {
        return Err(row.issue(
            "Isy",
            format!(
                "{}: this kind of operators, which the manual does not describe, is not supported",
                control.isy
            ),
        ));
    }
    let of_modes = match control.jbt {
        6 => Some(0),
        -6 => Some(2),
        _ => None,
    };
    if let Some(isy) = of_modes.filter(|isy| control.isy != *isy) {
        let reason = format!("{}: with these modes only {isy} is supported", control.isy);
        return Err(row.issue("Isy", reason));
    }
    let moments = matches!(control.jbt, 1 | -1 | 5 | -6 | 7 | -7 | 10 | -10);
    let in_superspace = control.jbt.abs() == 7 || control.jbt.abs() == 2 && control.isy == 2;
    if control.isy.abs() == 2 && !moments && !in_superspace {
        let reason = format!(
            "{}: this group without moments is not supported",
            control.isy
        );
        return Err(row.issue("Isy", reason));
    }
    if control.jbt.abs() == 7 && control.isy != 2 {
        let reason = format!("{}: a phase in superspace has 2", control.isy);
        return Err(row.issue("Isy", reason));
    }
    if in_superspace && !(1..=3).contains(&control.nvk) {
        let reason = format!("{}: a phase in superspace has 1 to 3 waves", control.nvk);
        return Err(row.issue("Nvk", reason));
    }
    if control.isy == 0 && matches!(control.jbt.abs(), 1 | 5) {
        return Err(row.issue("Isy", "0: a magnetic phase needs its operators in the file"));
    }
    Ok(())
}

/// `DIS_MAX ANG_MAX BVS`, with BVS `N_cat N_an Tol` and the names of the ions.
fn bonds(lines: &mut Lines) -> Result<Vec<At<String>>> {
    let mut bonds = vec![text(lines, "line of Max_dst")?];
    if bonds[0].item.to_uppercase().contains("BVS") {
        let line = lines.numbers("numbers of ions", &["cations", "anions", "tolerance"], 1)?;
        let counts = [line.item[0], line.item[1]];
        let printed: Vec<String> = line.item.iter().map(ToString::to_string).collect();
        bonds.push(At {
            line: line.line,
            item: printed.join(" "),
        });
        for (count, what) in counts.into_iter().zip(["cations", "anions"]) {
            if count.get() > 0.0 {
                bonds.push(text(lines, what)?);
            }
        }
    }
    Ok(bonds)
}

fn space_group(lines: &mut Lines) -> Result<At<String>> {
    let line = lines.line("space group")?;
    let end = line.text.find(['<', '!', '#']).unwrap_or(line.text.len());
    let text = line.text[..end].trim();
    let symbol: String = if line.first_word() == "HALL" {
        text.to_owned()
    } else {
        // A comment may stand from the 21st column on.
        let columns: String = line.text[..end].chars().take(20).collect();
        columns.trim().to_owned()
    };
    if !symbol.starts_with(|c: char| c.is_ascii_alphabetic() || c == '-') {
        return Err(Issue::new(
            line.number,
            "space group",
            format!("{text:?} is not a symbol"),
        ));
    }
    Ok(line.at(symbol))
}

fn magnetic_group(lines: &mut Lines) -> Result<MagneticGroup> {
    let mut settings = Vec::new();
    while (lines.peek()).is_some_and(|l| ["TRANSFORM", "PARENT"].contains(&&*l.first_word())) {
        settings.push(text(lines, "setting of the magnetic space group")?);
    }
    if (lines.peek()).is_some_and(|line| line.first_word().parse::<f64>().is_err()) {
        return Ok(MagneticGroup {
            settings,
            cen: None,
            centring: Vec::new(),
            reversing: Vec::new(),
            operators: Vec::new(),
        });
    }
    let names = ["Nsym", "Cen", "N_Clat", "N_Ant"];
    let header = integers(lines, "line of Nsym", &names)?;
    let line = header.line;
    let mut counts = [0; 4];
    for ((count, value), name) in counts.iter_mut().zip(&header.item).zip(names) {
        *count = usize::try_from(*value)
            .map_err(|_| Issue::new(line, name, format!("{value} is not a number of lines")))?;
    }
    let [operators, _, centring, reversing] = counts;
    let mut vectors = |count| {
        repeat(count, || {
            let read = lines.numbers("centring vector", &["x", "y", "z"], 0)?;
            Ok(At {
                line: read.line,
                item: [read.item[0], read.item[1], read.item[2]],
            })
        })
    };
    let (centring, reversing) = (vectors(centring)?, vectors(reversing)?);
    Ok(MagneticGroup {
        settings,
        cen: Some(At {
            line,
            item: header.item[1],
        }),
        centring,
        reversing,
        operators: repeat(operators, || text(lines, "symmetry operator"))?,
    })
}

fn modes(lines: &mut Lines) -> Result<Modes> {
    let mut modes = Modes::default();
    loop {
        let word = lines.peek().map(|line| line.first_word());
        let (of, is_vector) = match word.as_deref() {
            Some("V_MODES") => (&mut modes.displacive, true),
            Some("M_MODES") => (&mut modes.magnetic, true),
            Some("A_MODES") => (&mut modes.displacive, false),
            Some("MA_MODES") => (&mut modes.magnetic, false),
            _ => return Ok(modes),
        };
        let (line, words) = lines.mixed("number of modes", 2)?;
        let count = parse_number(line, "number of modes", words[1])?;
        let count = whole(line.number, "number of modes", count)?;
        let count = usize::try_from(count).map_err(|_| {
            let reason = format!("{count} is not a number of lines");
            Issue::new(line.number, "number of modes", reason)
        })?;
        if is_vector {
            of.modes = repeat(count, || mode(lines))?;
            continue;
        }
        if (lines.peek()).is_some_and(|line| line.first_word() == "MAX_AMPLITUDE") {
            let (line, words) = lines.mixed("Max_Amplitude", 2)?;
            of.limit = Some(line.at(parse_number(line, "Max_Amplitude", words[1])?));
        }
        of.values = repeat(count, || {
            let (line, words) = lines.mixed("amplitude", 3)?;
            let value = parse_number(line, "amplitude", words[1])?;
            let code = parse_number(line, "code", words[2])?;
            Ok((
                words[0].to_owned(),
                lines.coded(line.at(Coded { value, code })),
            ))
        })?;
    }
}

fn mode(lines: &mut Lines) -> Result<At<Mode>> {
    let (line, words) = lines.mixed("mode", 4)?;
    let numbers = split(&words[3..]);
    let names = ["Vx", "Vy", "Vz", "Coeff"];
    if let Some(missing) = names.get(numbers.len()) {
        return Err(Issue::new(
            line.number,
            "mode",
            format!("{missing} is missing"),
        ));
    }
    let read = |index: usize| parse_number(line, names[index], numbers[index]);
    let number = parse_number(line, "number of the mode", words[0])?;
    Ok(line.at(Mode {
        number: whole(line.number, "number of the mode", number)?,
        atom: words[1].to_owned(),
        representation: words[2].to_owned(),
        vector: [read(0)?, read(1)?, read(2)?],
        factor: read(3)?,
    }))
}

fn symmetry(lines: &mut Lines, control: &PhaseControl) -> Result<Symmetry> {
    let of_functions = control.isy == -2;
    let names: &[&str] = if of_functions {
        &["Nsym", "Cen", "Laue", "Ireps", "N_Bas"]
    } else {
        &["Nsym", "Cen", "Laue", "MagMat"]
    };
    let header = integers(lines, "line of Nsym", names)?;
    let line = header.line;
    let count = |index: usize| {
        let value = header.item[index];
        usize::try_from(value).map_err(|_| {
            Issue::new(
                line,
                names[index],
                format!("{value} is not a number of lines"),
            )
        })
    };
    let operators = count(0)?;
    let magnetic = matches!(control.jbt.abs(), 1 | 5 | 10);
    let mut texts = Vec::new();
    let moments = if of_functions {
        let functions = count(4)?;
        if !(1..=9).contains(&functions) {
            return Err(Issue::new(
                line,
                "N_Bas",
                format!("{functions}: 1 to 9 basis functions are supported"),
            ));
        }
        let labels = vec!["ICOMPL"; functions];
        let imaginary = integers(lines, "line of ICOMPL", &labels)?;
        let ireps = header.item[3];
        let parts = if ireps < 0 { 2 } else { 1 };
        let functions = repeat(operators, || {
            texts.push(text(lines, "symmetry operator")?);
            repeat(parts, || text(lines, "basis functions"))
        })?;
        Some(MomentSymmetry::Basis {
            ireps,
            imaginary,
            lines: functions,
        })
    } else {
        let matrices = count(3)?;
        if matrices != 0 && !magnetic {
            return Err(Issue::new(
                line,
                "MagMat",
                "magnetic matrices in a phase that is not magnetic",
            ));
        }
        let matrices = repeat(operators, || {
            let operator = text(lines, "symmetry operator")?;
            let own = operator.item.to_uppercase().starts_with("SHUB");
            texts.push(operator);
            let count = if own { 0 } else { matrices };
            repeat(count, || text(lines, "magnetic matrix"))
        })?;
        magnetic.then_some(MomentSymmetry::Matrices {
            count: header.item[3],
            lines: matrices,
        })
    };
    Ok(Symmetry {
        header: At {
            line,
            item: [header.item[0], header.item[1], header.item[2]],
        },
        operators: texts,
        moments,
    })
}

const COMPONENTS: [&str; 10] = [
    "moment 1", "moment 2", "moment 3", "moment 4", "moment 5", "moment 6", "moment 7", "moment 8",
    "moment 9", "MagPh",
];

/// An atom of a purely magnetic phase; `functions` is the number of basis functions, if the
/// moment is made of these.
fn moment_atom(lines: &mut Lines, spherical: bool, functions: Option<usize>) -> Result<Atom> {
    let (line, words) = lines.mixed("atom", 3)?;
    if parse_number(line, "atom", words[0]).is_ok() {
        return Err(Issue::new(
            line.number,
            "atom",
            "numbers where the label belongs",
        ));
    }
    let numbers = split(&words[2..]);
    let names = [
        "Mag", "Vek", "X", "Y", "Z", "Biso", "Occ", "moment 1", "moment 2", "moment 3",
    ];
    if numbers.len() < names.len() {
        return Err(Issue::new(
            line.number,
            format!("atom {}", words[0]),
            format!("{} is missing", names[numbers.len()]),
        ));
    }
    let values = numbers.iter().zip(names);
    let values = values.map(|(text, name)| parse_number(line, name, text));
    let values: Vec<Number> = values.collect::<Result<_>>()?;
    let numbers = [
        whole(line.number, "Mag", values[0])?,
        whole(line.number, "Vek", values[1])?,
    ];
    let mut first = join(
        line.at(values[2..].to_vec()),
        codes(lines, line.number, "the atom", &names[2..])?,
        lines,
    );
    let mut moment = first.split_off(5);
    let labels: Vec<&str> = if functions.is_some() {
        COMPONENTS[3..].to_vec()
    } else {
        [&COMPONENTS[3..6], &["B11", "B22", "B33"], &COMPONENTS[9..]].concat()
    };
    let mut second = coded(lines, "the moment", &labels)?;
    let beta = if functions.is_some() {
        None
    } else {
        let beta: Vec<Param> = second.drain(3..6).collect();
        Some(Beta::find(lookup(Beta::LABELS, beta)))
    };
    moment.append(&mut second);
    Ok(Atom {
        label: words[0].to_owned(),
        kind: words[1].to_owned(),
        site: Site::find(lookup(Site::LABELS, first)),
        numbers: line.at([0; 3]),
        beta,
        object: None,
        density: None,
        rigid: None,
        moment: Some(Moment {
            numbers: line.at(numbers),
            values: moment,
            spherical,
        }),
        modulation: None,
    })
}

/// The operators, on lines `Genr …` after some about settings or all on one after `generators`,
/// and `N_qc` with the harmonics; `NUC_MOD` can stand before, among or after them.
fn superspace(lines: &mut Lines, mut kinds: At<String>, waves: usize) -> Result<Superspace> {
    let mut generators = Vec::new();
    loop {
        nuclear_waves(lines, &mut kinds)?;
        let line = lines.line("generators of the superspace group")?;
        let text = line.text.trim();
        let rest = text.split_once(char::is_whitespace).map_or("", |(_, r)| r);
        match line.first_word().as_str() {
            "GENR" if !rest.trim().is_empty() => generators.push(line.at(rest.trim().to_owned())),
            "GENERATORS" => {
                let each = rest.split(';').map(str::trim).filter(|g| !g.is_empty());
                generators.extend(each.map(|g| line.at(g.to_owned())));
            }
            "N_QC" if !generators.is_empty() => {
                let words = line.words();
                let word = words.get(1).copied().unwrap_or_default();
                let count = whole(line.number, "N_qc", parse_number(line, "N_qc", word)?)?;
                let Some(count) = usize::try_from(count)
                    .ok()
                    .filter(|n| (1..=MOST_HARMONICS).contains(n))
                else {
                    let reason = format!("{count} is not a number of harmonics");
                    return Err(Issue::new(line.number, "N_qc", reason));
                };
                let heading = lines.line("Q_coeff")?;
                if heading.first_word() != "Q_COEFF" {
                    let reason = format!("{:?} where Q_coeff belongs", heading.text.trim());
                    return Err(Issue::new(heading.number, "Q_coeff", reason));
                }
                let harmonics = repeat(count, || {
                    let own = integers(lines, "Q_coeff", &["n1", "n2", "n3"][..waves])?;
                    match own.item.iter().find(|n| n.unsigned_abs() >= 1000) {
                        Some(n) => {
                            let reason = format!("{n} is no order of a harmonic");
                            Err(Issue::new(own.line, "Q_coeff", reason))
                        }
                        None => Ok(own),
                    }
                })?;
                nuclear_waves(lines, &mut kinds)?;
                return Ok(Superspace {
                    generators,
                    kinds,
                    harmonics,
                    orders: Vec::new(),
                    limits: Vec::new(),
                });
            }
            "TRANSFORM" | "PARENT" if generators.is_empty() => {}
            _ => {
                let reason = format!("{text:?} where a generator or N_qc belongs");
                return Err(Issue::new(line.number, "generators", reason));
            }
        }
    }
}

/// `NUC_MOD` with the letters of the waves that atoms have, if the line is there.
fn nuclear_waves(lines: &mut Lines, kinds: &mut At<String>) -> Result<()> {
    if lines.peek().is_none_or(|l| l.first_word() != "NUC_MOD") {
        return Ok(());
    }
    let line = lines.line("NUC_MOD")?;
    let given: Vec<String> = (line.words()[1..].iter())
        .map(|word| word.to_uppercase())
        .collect();
    let is_known = |word: &&String| ["D", "O", "B", "U", "C"].contains(&word.as_str());
    if let Some(wrong) = given.iter().find(|word| !is_known(word)) {
        let reason = format!("{wrong:?}: not one of D, O, B, U and C");
        return Err(Issue::new(line.number, "NUC_MOD", reason));
    }
    let has = |letter: &char| given.iter().any(|word| word.contains(*letter));
    *kinds = line.at("DOBUC".chars().filter(has).collect());
    Ok(())
}

/// `kx ky kz nharm sintl_lim`, and with size model 8 the widths of the harmonics after the first.
fn superspace_wave(lines: &mut Lines, superspace: &mut Superspace) -> Result<[Param; 3]> {
    const NAMES: [&str; 5] = ["kx", "ky", "kz", "nharm", "sintl_lim"];
    let mut read = lines.numbers("propagation vector", &NAMES, 0)?;
    let own = read.item.split_off(3);
    let at = |item| At {
        line: read.line,
        item,
    };
    superspace.orders.push(At {
        line: read.line,
        item: whole(read.line, NAMES[3], own[0])?,
    });
    superspace.limits.push(at(own[1]));
    let codes = codes(lines, read.line, "the propagation vector", &NAMES[..3])?;
    let wave = join(read, codes, lines);
    Ok([wave[0], wave[1], wave[2]])
}

/// The sizes of the harmonics after the first, which has that of the phase. The model of the last
/// pattern decides for all whether they are there.
fn satellite_sizes(
    lines: &mut Lines,
    superspace: &Superspace,
    contributions: &mut [Option<Contribution>],
) -> Result<()> {
    let more = superspace.harmonics.len() - 1;
    let last = contributions.iter().flatten().next_back();
    if more == 0 || last.is_none_or(|own| own.size_model.item != 8) {
        return Ok(());
    }
    for contribution in contributions.iter_mut().flatten() {
        let names = vec!["LorSiz"; more];
        contribution.broadening = coded(lines, "LorSiz of the harmonics", &names)?;
    }
    Ok(())
}

/// Values after a word, and their codewords.
fn after_word(lines: &mut Lines, word: &str, names: &[&str]) -> Result<Vec<Param>> {
    let (values, codes) = apart_after_word(lines, word, names)?;
    Ok(join(values, codes, lines))
}

fn apart_after_word(
    lines: &mut Lines,
    word: &str,
    names: &[&str],
) -> Result<(At<Vec<Number>>, Vec<Number>)> {
    let (line, words) = lines.mixed(word, 1 + names.len())?;
    if !words[0].to_uppercase().starts_with(&word.to_uppercase()) {
        let reason = format!("{:?} where {word} belongs", words[0]);
        return Err(Issue::new(line.number, word, reason));
    }
    let numbers = split(&words[1..]);
    let values = numbers.iter().zip(names);
    let values = values.map(|(text, name)| parse_number(line, name, text));
    let values = line.at(values.collect::<Result<_>>()?);
    Ok((values, codes(lines, line.number, word, names)?))
}

/// The lines of the waves of an atom, those of one kind for all harmonics before the next kind.
fn modulation(lines: &mut Lines, kinds: &str, harmonics: usize) -> Result<Modulation> {
    let mut waves = Modulation::default();
    for (letter, word, count, own) in [
        ('D', "Dcos-Dsin", 6, &mut waves.positions),
        ('O', "Ocos-Osin", 2, &mut waves.occupancies),
        ('B', "Bcos-Bsin", 2, &mut waves.displacements),
        ('U', "Ucos-Usin", 12, &mut waves.tensors),
    ] {
        for _ in 0..if kinds.contains(letter) { harmonics } else { 0 } {
            own.extend(after_word(lines, word, &vec![word; count])?);
        }
    }
    if kinds.contains('C') {
        let names = ["x40", "delta", "n_Leg", "n_LegU"];
        let (first, mut codes) = apart_after_word(lines, "Crenel", &names)?;
        let line = first.line;
        let orders = [first.item[2], first.item[3]];
        codes.truncate(2);
        let first = join(first, codes, lines);
        let order = |i: usize| {
            let count = whole(line, names[i], orders[i - 2])?;
            let order = usize::try_from(count).ok().filter(|n| *n <= 6);
            order.ok_or_else(|| {
                let reason = format!("{count}: not a number of orders up to 6");
                Issue::new(line, names[i], reason)
            })
        };
        let [positions, tensors] = [(2, "Leg", 3), (3, "LegU", 6)].map(|(i, word, count)| {
            let own = repeat(order(i)?, || after_word(lines, word, &vec![word; count]))?;
            Ok(own.concat())
        });
        waves.crenel = Some(Crenel {
            centre: first[0],
            width: first[1],
            positions: positions?,
            tensors: tensors?,
        });
    }
    Ok(waves)
}

fn superspace_atom(lines: &mut Lines, kinds: &str, spherical: bool) -> Result<Atom> {
    const NAMES: [&str; 7] = ["Max_Qcoeff", "X", "Y", "Z", "Biso", "Occ", "N_type"];
    let (line, words) = lines.mixed("atom", 2 + NAMES.len())?;
    let item = format!("atom {}", words[0]);
    let numbers = split(&words[2..]);
    let values = numbers.iter().zip(NAMES);
    let values = values.map(|(text, name)| parse_number(line, name, text));
    let values: Vec<Number> = values.collect::<Result<_>>()?;
    let count = whole(line.number, NAMES[0], values[0])?;
    let kind = whole(line.number, NAMES[6], values[6])?;
    let harmonics = Some(count.unsigned_abs() as usize).filter(|n| *n <= 12);
    let Some(harmonics) = harmonics.filter(|_| matches!(kind, 1 | 3) || count <= 0) else {
        let reason = format!("{count}: not the harmonics of an atom of N_type {kind}");
        return Err(Issue::new(line.number, item, reason));
    };
    if !(0..=3).contains(&kind) {
        let reason = format!("N_type {kind}: not one from 0 to 3");
        return Err(Issue::new(line.number, item, reason));
    }
    let site = join(
        line.at(values[1..6].to_vec()),
        codes(lines, line.number, "the atom", Site::LABELS)?,
        lines,
    );
    let mut moment = Vec::new();
    if matches!(kind, 1 | 3) {
        let (mean, wave): (_, [&str; 6]) = if spherical {
            let wave = ["Rcos", "Phicos", "Thetacos", "Rsin", "Phisin", "Thetasin"];
            (["R", "Phi", "Theta"], wave)
        } else {
            let wave = ["Mcosx", "Mcosy", "Mcosz", "Msinx", "Msiny", "Msinz"];
            (["Mx", "My", "Mz"], wave)
        };
        moment = after_word(lines, "MagM0", &mean)?;
        for _ in 0..harmonics {
            moment.extend(after_word(lines, "Mcos-Msin", &wave)?);
        }
    }
    let modulation = if count < 0 {
        Some(modulation(lines, kinds, harmonics)?)
    } else {
        None
    };
    let beta = match kind {
        2 | 3 => {
            // Without a word in front the program loses the first value.
            let values = after_word(lines, "Beta", Beta::LABELS)?;
            Some(Beta::find(lookup(Beta::LABELS, values)))
        }
        _ => None,
    };
    Ok(Atom {
        label: words[0].to_owned(),
        kind: words[1].to_owned(),
        site: Site::find(lookup(Site::LABELS, site)),
        numbers: line.at([0; 3]),
        beta,
        object: None,
        density: None,
        rigid: None,
        moment: Some(Moment {
            numbers: line.at([count, 0]),
            values: moment,
            spherical,
        }),
        modulation,
    })
}

/// An atom of a phase that is not purely magnetic; with `magnetic` it has `Mag Vek` as well.
fn atom(lines: &mut Lines, magnetic: bool, spherical: bool) -> Result<Atom> {
    let (line, words) = lines.mixed("atom", 3)?;
    if parse_number(line, "atom", words[0]).is_ok() {
        return Err(Issue::new(
            line.number,
            "atom",
            "numbers where the label belongs",
        ));
    }
    let numbers = split(&words[2..]);
    // `In Fin`, or `Mag Vek` before the coordinates.
    let names = if magnetic {
        ["Mag", "Vek", "X", "Y", "Z", "Biso", "Occ", "N_t", "Spc"]
    } else {
        ["X", "Y", "Z", "Biso", "Occ", "In", "Fin", "N_t", "Spc"]
    };
    if numbers.len() < 8 {
        let missing = names[numbers.len()];
        return Err(Issue::new(
            line.number,
            format!("atom {}", words[0]),
            format!("{missing} is missing"),
        ));
    }
    let values = numbers.iter().zip(names);
    let values = values.map(|(text, name)| parse_number(line, name, text));
    let values: Vec<Number> = values.collect::<Result<_>>()?;
    if numbers.len() > names.len() {
        lines.remarks.push(Issue::new(
            line.number,
            format!("atom {}", words[0]),
            format!("not read: {}", numbers[names.len()..].join(" ")),
        ));
    }
    let int = |index: usize| match values.get(index) {
        Some(value) => whole(line.number, names[index], *value),
        None => Ok(0),
    };
    let kind = words[1].to_owned();
    let n_t = int(7)?;
    let has_density = magnetic && matches!(n_t, 4 | 5);
    let known = matches!(n_t, 0 | 2) || matches!(n_t, 1 | 3) && magnetic || n_t == 4;
    let known = known || has_density;
    if !known {
        return Err(Issue::new(
            line.number,
            "N_t",
            format!(
                "{n_t}: only isotropic (0) and anisotropic (2) atoms and {} are supported",
                if magnetic {
                    "those with a moment (1, 3) or a density (4, 5)"
                } else {
                    "objects (4)"
                }
            ),
        ));
    }
    let codes = codes(lines, line.number, "the atom", Site::LABELS)?;
    let (place, pair) = if magnetic { (2..7, 0) } else { (0..5, 5) };
    let site = join(line.at(values[place].to_vec()), codes, lines);
    let pair = [int(pair)?, int(pair + 1)?];
    let moment = if matches!(n_t, 1 | 3) {
        let labels = [&COMPONENTS[..6], &COMPONENTS[9..]].concat();
        coded(lines, "the moment", &labels)?
    } else {
        Vec::new()
    };
    let moment = magnetic.then(|| Moment {
        numbers: line.at(pair),
        values: moment,
        spherical,
    });
    let [first, last] = if magnetic { [0, 0] } else { pair };
    let density = has_density.then(|| density(lines, line.number, &kind));
    let density = density.transpose()?;
    let beta = if matches!(n_t, 2 | 3 | 5) {
        let values = coded(lines, "anisotropic displacement", Beta::LABELS)?;
        Some(Beta::find(lookup(Beta::LABELS, values)))
    } else {
        None
    };
    let object = match n_t {
        4 if !magnetic => Some(object(lines, &kind)?),
        _ => None,
    };
    Ok(Atom {
        label: words[0].to_owned(),
        kind,
        site: Site::find(lookup(Site::LABELS, site)),
        numbers: line.at([first, last, int(8)?]),
        beta,
        object,
        density,
        rigid: None,
        moment,
        modulation: None,
    })
}

/// The lines of a magnetic density by the type of its atom, in lines of up to seven values.
fn density(lines: &mut Lines, number: usize, kind: &str) -> Result<Density> {
    const WHAT: &str = "a magnetic density";
    let names: Vec<String> = match kind.to_ascii_uppercase().as_str() {
        "MPOL" => series("W", 14),
        "MULT" => {
            let names = "A(00+) Zed(s1) B(00+) Zed(s2) A(11-) A(10+) A(11+) Zed(1) A(22-) A(21-) \
                         A(20+) A(21+) A(22+) Zed(2) A(33-) A(32-) A(31-) A(30+) A(31+) A(32+) \
                         A(33+) Zed(3) A(44-) A(43-) A(42-) A(41-) A(40+) A(41+) A(42+) A(43+) \
                         A(44+) Zed(4)";
            names.split_whitespace().map(str::to_owned).collect()
        }
        "DIPO" | "QUAD" | "DISP" => series("f", 14),
        "HXAP" => series("f", 21),
        other => {
            let reason = format!("{other}: no such type of a magnetic density");
            return Err(Issue::new(number, "Typ", reason));
        }
    };
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let mut values = Vec::new();
    for names in names.chunks(7) {
        values.extend(coded(lines, WHAT, names)?);
    }
    let exponents: &[&str] = match kind.to_ascii_uppercase().as_str() {
        "MPOL" => {
            return Ok(Density {
                values,
                exponents: None,
                frame: None,
            });
        }
        "MULT" => &["ns1", "ns2", "n1", "n2", "n3", "n4"],
        "DISP" => &["np", "ns", "Radial_Model"],
        _ => &["n", "Radial_Model"],
    };
    let exponents = integers(lines, WHAT, exponents)?;
    let (line, words) = lines.mixed("the axes of a density", 4)?;
    let frame = if words[2].parse::<f64>().is_ok() {
        let mut turn = [Number::default(); 4];
        for (value, text) in turn.iter_mut().zip(&words) {
            *value = parse_number(line, "Rot_angle Rx Ry Rz", text)?;
        }
        Axes::Turned(turn)
    } else {
        let Some(names) = words.get(2..6) else {
            let reason = "two numbers of axes and the names of four atoms belong here";
            return Err(Issue::new(line.number, "Ia Ip", reason));
        };
        let axis = |index: usize, name: &str| {
            let value = parse_number(line, name, words[index])?;
            whole(line.number, name, value)
        };
        let names: [String; 4] = std::array::from_fn(|i| names[i].to_owned());
        Axes::Atoms {
            axes: [axis(0, "Ia")?, axis(1, "Ip")?],
            names,
        }
    };
    Ok(Density {
        values,
        exponents: Some(exponents),
        frame: Some(line.at(frame)),
    })
}

fn series(name: &str, count: usize) -> Vec<String> {
    (1..=count).map(|i| format!("{name}{i}")).collect()
}

fn object(lines: &mut Lines, kind: &str) -> Result<Object> {
    const NAMES: [&str; 14] = [
        "f1", "f2", "f3", "f4", "f5", "f6", "f7", "f8", "f9", "f10", "f11", "f12", "f13", "f14",
    ];
    let mut values = coded(lines, "an object", &NAMES[..7])?;
    values.extend(coded(lines, "an object", &NAMES[7..])?);
    if !kind.eq_ignore_ascii_case("SASH") {
        return Ok(Object {
            values,
            harmonics: None,
        });
    }
    let (line, words) = lines.mixed("the harmonics of an object", 2)?;
    let cubic = match words[0].to_ascii_lowercase().as_str() {
        "klj" => true,
        "ylmp" => false,
        other => {
            let reason = format!("{other:?} is neither klj nor ylmp");
            return Err(Issue::new(line.number, "harmonics", reason));
        }
    };
    let numbers = split(&words[1..]);
    let count = parse_number(line, "Ncoeff", numbers[0])?;
    let count = whole(line.number, "Ncoeff", count)?;
    let count = usize::try_from(count).ok();
    let Some(count) = count.filter(|n| (1..=12).contains(n)) else {
        let reason = "an object has 1 to 12 coefficients";
        return Err(Issue::new(line.number, "Ncoeff", reason));
    };
    let axes = match numbers.len() - 1 {
        0 => &["1", "0", "0", "0", "1", "0", "0", "0", "1"][..],
        9 => &numbers[1..],
        n => {
            let reason = format!("{n} elements of a matrix where 9 belong");
            return Err(Issue::new(line.number, "harmonics", reason));
        }
    };
    let axes = axes
        .iter()
        .map(|text| parse_number(line, "harmonics", text));
    let axes: Vec<Number> = axes.collect::<Result<_>>()?;
    let names: &[&str] = if cubic { &["l", "j"] } else { &["l", "m", "p"] };
    let read = integers(lines, "harmonics", &names.repeat(count))?;
    Ok(Object {
        values,
        harmonics: Some(Harmonics {
            cubic,
            axes: line.at(axes),
            indices: read.item.chunks(names.len()).map(<[i32]>::to_vec).collect(),
        }),
    })
}

/// The letters of the label of an atom in a rigid body; a free one has no number or 0. The manual
/// gives a free one lines for its anisotropic displacement, which the program refuses.
pub(crate) fn body_of(label: &str) -> Option<&str> {
    let letters = label.trim_end_matches(|c: char| c.is_ascii_digit());
    let number: u32 = label[letters.len()..].parse().ok()?;
    (number > 0).then_some(letters)
}

fn rigid_atom(lines: &mut Lines, bodies: &mut Vec<String>) -> Result<Atom> {
    const SECOND: [&str; 10] = [
        "P9", "P10", "P11", "X0", "Y0", "Z0", "CHI", "P16", "DEG", "KIND",
    ];
    let (line, words) = lines.mixed("atom", 3)?;
    let what = format!("atom {}", words[0]);
    let body = body_of(words[0]);
    let is_first = body.is_some_and(|body| !bodies.iter().any(|b| b == body));
    let numbers = split(&words[2..]);
    let names = ["X", "Y", "Z", "Biso", "Occ", "P6", "P7", "P8", "Spc"];
    // A comment may follow.
    let numbers = numbers.iter().zip(names);
    let mut values = Vec::new();
    for (text, name) in numbers.take_while(|(text, _)| !text.starts_with(['#', '!'])) {
        values.push(parse_number(line, name, text)?);
    }
    if values.len() < 5 {
        return Err(Issue::new(
            line.number,
            what,
            format!("{} is missing", names[values.len()]),
        ));
    }
    values.resize(names.len(), Number::default());
    let count = if is_first { 8 } else { 5 };
    let mut codes = lines.numbers(&format!("codewords of {what}"), &names[..8], 8 - count)?;
    codes.item.resize(count, Number::default());
    let first = join(line.at(values[..8].to_vec()), codes.item, lines);
    let site = Site::find(lookup(Site::LABELS, first[..5].to_vec()));
    let species = whole(line.number, "Spc", values[8])?;
    let mut atom = Atom {
        label: words[0].to_owned(),
        kind: words[1].to_owned(),
        site,
        numbers: line.at([0, 0, species]),
        beta: None,
        object: None,
        density: None,
        rigid: None,
        moment: None,
        modulation: None,
    };
    let Some(body) = body else {
        return Ok(atom);
    };
    let what = format!("place of {}", atom.label);
    let (names, optional) = if is_first {
        (&SECOND[..], 3)
    } else {
        (&SECOND[..3], 0)
    };
    let mut second = lines.numbers(&what, names, optional)?;
    second.item.resize(SECOND.len(), Number::default());
    let int = |name: &str, value: Number| whole(second.line, name, value);
    let flags = [int("DEG", second.item[8])?, int("KIND", second.item[9])?];
    let (labels, optional) = if is_first {
        (&SECOND[..8], 1)
    } else {
        (&SECOND[..3], 0)
    };
    let mut codes = lines.numbers(&format!("codewords of {what}"), labels, optional)?;
    codes.item.resize(SECOND.len(), Number::default());
    let second = join(second, codes.item, lines);
    let head = is_first.then(|| {
        let mut all = first[5..8].to_vec();
        all.extend(&second[3..8]);
        let kind = match flags[1] {
            0 => Internal::Spherical,
            1 => Internal::Cartesian,
            2 => Internal::Cylindrical,
            3 => Internal::ZMatrix,
            other => {
                let reason = format!("{other} is not 0 to 3");
                return Err(Issue::new(second[0].line, "KIND", reason));
            }
        };
        Ok(BodyHead {
            placement: Placement::find(lookup(Placement::LABELS, all)),
            degrees: flags[0] != 0,
            kind,
        })
    });
    let to = if is_first {
        bodies.push(body.to_owned());
        [0; 3]
    } else {
        let mut to = [0; 3];
        for (k, name) in ["P6", "P7", "P8"].into_iter().enumerate() {
            to[k] = whole(line.number, name, values[5 + k])?;
        }
        to
    };
    atom.rigid = Some(Rigid {
        own: [second[0], second[1], second[2]],
        to,
        head: head.transpose()?,
    });
    Ok(atom)
}

/// Values with an integer at the end, then their codewords.
fn coded_with(
    lines: &mut Lines,
    what: &str,
    names: &[&str],
    last: &str,
) -> Result<(Vec<Param>, At<i32>)> {
    let mut all = names.to_vec();
    all.push(last);
    let mut values = lines.numbers(what, &all, 0)?;
    let model = values.item.pop().unwrap_or_default();
    let model = At {
        line: values.line,
        item: whole(values.line, last, model)?,
    };
    let codes = codes(lines, values.line, what, names)?;
    Ok((join(values, codes, lines), model))
}

fn contribution(
    lines: &mut Lines,
    control: At<ContributionControl>,
    orientation: At<Orientation>,
    pattern: &Pattern,
    phase: &PhaseControl,
    extra: Option<PhaseExtra>,
    cry: i32,
) -> Result<Contribution> {
    if let Some(line) = lines.peek()
        && line.first_word().contains("MODES")
    {
        let reason = "symmetry modes in a phase that is not of Jbt 6 or -6";
        return Err(Issue::new(line.number, line.first_word(), reason));
    }
    let npr = match control.item.npr {
        0 => pattern.control.item.npr,
        npr => npr,
    };
    if pattern.is_list {
        let domains = extra.map_or(0, |extra| extra.domains);
        return list_contribution(lines, control, orientation, domains, cry);
    }
    let sol = extra.map_or(0, |extra| extra.sol);
    if pattern.flight.is_some() {
        if npr != pattern.control.item.npr {
            let reason = format!("{npr}: another function than that of the pattern");
            return Err(Issue::new(control.line, "Npr", reason));
        }
        let nor = pattern.control.item.nor;
        return flight_contribution(lines, control, orientation, phase, (npr, sol, nor));
    }
    let (sample, strain_model) = coded_with(lines, "scale", Sample::LABELS, "Strain-Model")?;
    let (widths, size_model) = coded_with(lines, "widths", Widths::LABELS, "Size-Model")?;
    let right = if npr == 11 {
        coded(lines, "widths", &["Ur", "Vr", "Wr", "Eta0r", "Xr"])?
    } else {
        Vec::new()
    };
    let cell = coded(lines, "cell", Cell::LABELS)?;
    // Older files have no S_L and D_L with Npr = 7 either. With another function they are read for
    // the resolution file, which can make it 7.
    let values = lines.numbers("preferred orientation", Shape::LABELS, 2)?;
    let count = values.item.len();
    if count == 7 {
        return Err(Issue::new(values.line, "D_L", "missing after S_L"));
    }
    let codes = codes(
        lines,
        values.line,
        "preferred orientation",
        &Shape::LABELS[..count],
    )?;
    let shape = join(values, codes, lines);
    let axial = count == 8;
    let shifts = own_shifts(lines, &control.item)?;
    let poles = poles(lines, pattern.control.item.nor)?;
    let second = if pattern.optics.item.ratio.get() < 0.0 {
        coded(lines, "second widths", &["U2", "V2", "W2"])?
    } else {
        Vec::new()
    };
    let shape_more = if npr == 4 || npr > 7 {
        pairs(lines, "additional shape", &["SHP1", "SHP2"])?
    } else {
        Vec::new()
    };
    let mut anisotropic = Vec::new();
    if sol != 0 {
        shift_blocks(lines, &mut anisotropic)?;
    }
    if pattern.control.item.nor == SERIES {
        anisotropic.push(texture(lines)?);
    }
    size_blocks(lines, size_model, &mut anisotropic)?;
    strain_blocks(lines, phase.str, strain_model, npr, &mut anisotropic)?;
    anisotropic.extend(special(lines, control.item.nsp_ref)?);

    Ok(Contribution {
        control,
        orientation,
        sample: Sample::find(lookup(Sample::LABELS, sample)),
        strain_model,
        widths: Widths::find(lookup(Widths::LABELS, widths)),
        size_model,
        broadening: Vec::new(),
        right,
        cell: Cell::find(lookup(Cell::LABELS, cell)),
        shape: Shape::find(lookup(Shape::LABELS, shape)),
        shifts,
        poles,
        flight: None,
        axial,
        thermal: false,
        second,
        shape_more,
        anisotropic,
        list: None,
    })
}

/// Six scales on a line, the first line with their number at its end when there are more; or a
/// scale and the shares of `count` domains.
fn domain_scales(lines: &mut Lines, count: i32) -> Result<DomainScales> {
    const ON_A_LINE: usize = 6;
    const MOST_DOMAINS: usize = 1000;
    let label = |i: usize| format!("Sc{}", i + 1);
    if count > 1 {
        let count = usize::try_from(count).unwrap_or(usize::MAX);
        if count > MOST_DOMAINS {
            let line = lines.line("scale")?.number;
            let reason = format!("{count}: not a number of domains");
            return Err(Issue::new(line, "N_Domains", reason));
        }
        let shares = (1..=count).map(|i| format!("Dom{i}"));
        let names: Vec<String> = std::iter::once("Scale".to_owned()).chain(shares).collect();
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        let mut all = Vec::with_capacity(count);
        for here in DomainScales::lines_of_shares(count) {
            let names = &names[all.len()..all.len() + here];
            let is_last = all.len() + here > count;
            // The last share is the rest, whatever stands there, and has no codeword.
            let coded = here - usize::from(is_last);
            let mut values = lines.numbers("scale and shares", names, usize::from(is_last))?;
            values.item.truncate(coded);
            let codes = codes(lines, values.line, "scale and shares", &names[..coded])?;
            all.extend(join(values, codes, lines));
        }
        let shares = all.split_off(1);
        return Ok(DomainScales::Shares(all[0], shares));
    }
    let names: Vec<String> = (0..ON_A_LINE).map(label).collect();
    let mut names: Vec<&str> = names.iter().map(String::as_str).collect();
    names.push("number of scales");
    let mut values = lines.numbers("scale", &names, 1)?;
    let count = match values.item.len() > ON_A_LINE {
        true => whole(values.line, names[ON_A_LINE], values.item.remove(ON_A_LINE))?,
        false => 0,
    };
    let first = codes(lines, values.line, "scale", &names[..ON_A_LINE])?;
    let mut scales = join(values, first, lines);
    let mut left = usize::try_from(count)
        .unwrap_or(0)
        .saturating_sub(ON_A_LINE);
    while left > 0 {
        let here = left.min(ON_A_LINE);
        let names: Vec<String> = (scales.len()..scales.len() + here).map(label).collect();
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        scales.extend(coded(lines, "scale", &names)?);
        left -= here;
    }
    Ok(DomainScales::Each(scales))
}

fn list_contribution(
    lines: &mut Lines,
    control: At<ContributionControl>,
    orientation: At<Orientation>,
    domains: i32,
    cry: i32,
) -> Result<Contribution> {
    let domains = domain_scales(lines, domains)?;
    let own = ListExtinction::LABELS;
    let (extinction, model) = coded_with(lines, "extinction", own, "Ext-Model")?;
    let cell = coded(lines, "cell", Cell::LABELS)?;
    let names = ["x-Lambda/2", "value 2", "value 3", "value 4", "value 5"];
    let values = lines.numbers("line of x-Lambda/2", &names, 4)?;
    let codes = codes(
        lines,
        values.line,
        "x-Lambda/2",
        &names[..values.item.len()],
    )?;
    let half_wavelength = join(values, codes, lines);
    let simulated = match cry {
        SIMULATED => Some(simulated_list(lines)?),
        _ => None,
    };
    Ok(Contribution {
        control,
        orientation,
        sample: Sample::default(),
        strain_model: control.at(0),
        widths: Widths::default(),
        size_model: control.at(0),
        broadening: Vec::new(),
        right: Vec::new(),
        cell: Cell::find(lookup(Cell::LABELS, cell)),
        shape: Shape::default(),
        shifts: Vec::new(),
        poles: None,
        flight: None,
        axial: false,
        thermal: false,
        second: Vec::new(),
        shape_more: Vec::new(),
        anisotropic: special(lines, control.item.nsp_ref)?,
        list: Some(ListScale {
            domains,
            extinction: ListExtinction::find(lookup(own, extinction)),
            model,
            half_wavelength,
            simulated,
        }),
    })
}

fn simulated_list(lines: &mut Lines) -> Result<At<SimulatedList>> {
    let names = ["Lambda", "itypd", "ipow", "Polarp", "Polarm", "UB_mat"];
    let read = lines.numbers("line of Lambda", &names, 0)?;
    let count = |i: usize| whole(read.line, names[i], read.item[i]);
    let orientation = match count(5)? {
        1 => {
            let mut row = || -> Result<[Number; 3]> {
                let read = lines.numbers("row of UB", &["UB 1", "UB 2", "UB 3"], 0)?;
                Ok(std::array::from_fn(|i| read.item[i]))
            };
            Some([row()?, row()?, row()?])
        }
        _ => None,
    };
    Ok(read.at(SimulatedList {
        wavelength: read.item[0],
        kind: count(1)?,
        power: count(2)?,
        polarizations: [read.item[3], read.item[4]],
        orientation,
    }))
}

fn poles(lines: &mut Lines, nor: i32) -> Result<Option<Poles>> {
    if nor != SEVERAL && nor != BEAM {
        return Ok(None);
    }
    let names = ["naxes", "N_Int_steps"];
    let optional = usize::from(nor == BEAM);
    let head = lines.numbers("number of directions", &names[..=optional], optional)?;
    let count = whole(head.line, "naxes", head.item[0])?;
    if !(1..=5).contains(&count) {
        return Err(Issue::new(
            head.line,
            "naxes",
            format!("{count}: 1 to 5 are possible"),
        ));
    }
    let steps = head.item.get(1);
    let steps = steps.map(|&n| whole(head.line, "N_Int_steps", n));
    let mut parts = Vec::new();
    for _ in 0..count {
        let names = ["h", "k", "l", "MD-r", "code", "Fraction", "code"];
        let read = lines.numbers("direction of preferred orientation", &names, 0)?;
        let mut coded = |i: usize| {
            let own = Coded {
                value: read.item[i],
                code: read.item[i + 1],
            };
            lines.coded(read.at(own))
        };
        let (coefficient, fraction) = (coded(3), coded(5));
        let direction = [read.item[0], read.item[1], read.item[2]];
        parts.push(read.at(Pole {
            direction,
            coefficient,
            fraction,
        }));
    }
    Ok(Some(Poles {
        steps: steps.transpose()?,
        parts,
    }))
}

fn texture(lines: &mut Lines) -> Result<Block> {
    let head = integers(lines, "texture", &["Lmax", "Nterms"])?;
    let mut terms = Vec::new();
    for _ in 0..head.item[1] {
        let names = ["l", "n", "coefficient", "code"];
        let read = lines.numbers("term of the texture", &names, 0)?;
        let l = whole(read.line, "l", read.item[0])?;
        let n = whole(read.line, "n", read.item[1])?;
        let own = Coded {
            value: read.item[2],
            code: read.item[3],
        };
        terms.push(HarmonicTerm {
            degree: read.at([l, n]),
            coefficient: lines.coded(read.at(own)),
        });
    }
    Ok(Block::Texture(head.at(head.item[0]), terms))
}

fn special(lines: &mut Lines, count: i32) -> Result<Vec<Block>> {
    let mut blocks = Vec::new();
    for _ in 0..count {
        // Older files end at the shift.
        let mut read = lines.numbers("special reflection", &SPECIAL, 4)?;
        let own = At {
            line: read.line,
            item: read.item.split_off(4),
        };
        blocks.push(Block::Special(read, pair_up(&own, lines)));
    }
    Ok(blocks)
}

/// Lines 26 to 33 for time of flight.
fn flight_contribution(
    lines: &mut Lines,
    control: At<ContributionControl>,
    orientation: At<Orientation>,
    phase: &PhaseControl,
    (npr, sol, nor): (i32, i32, i32),
) -> Result<Contribution> {
    let (sample, strain_model) = coded_with(lines, "scale", FLIGHT_SAMPLE, "Strain-Model")?;
    let own = FlightProfile::LABELS;
    let (gaussian, size_model) = coded_with(lines, "widths", &own[1..8], "Size-Model")?;
    let lorentzian = coded(lines, "Lorentzian widths", &own[8..13])?;
    let cell = coded(lines, "cell", Cell::LABELS)?;
    let mut labels = Shape::LABELS[..2].to_vec();
    labels.extend(&own[13..19]);
    let values = lines.numbers("preferred orientation", &labels, 2)?;
    let count = values.item.len();
    if count == 7 {
        return Err(Issue::new(values.line, "betaQ", "missing after alphQ"));
    }
    let codes = codes(
        lines,
        values.line,
        "preferred orientation",
        &labels[..count],
    )?;
    let mut pulse = join(values, codes, lines);
    let shape = Shape::find(lookup(Shape::LABELS, pulse.drain(..2).collect()));
    pulse.resize(6, Param::default());
    let thermal = npr == TWO_SPECTRA;
    let of_thermal = if thermal {
        coded(lines, "pulse of the thermal neutrons", &own[21..])?
    } else {
        Vec::new()
    };
    let shifts = own_shifts(lines, &control.item)?;
    let poles = poles(lines, nor)?;
    let absorption = pairs(lines, "absorption", &own[19..21])?;
    let mut anisotropic = Vec::new();
    if sol != 0 {
        shift_blocks(lines, &mut anisotropic)?;
    }
    size_blocks(lines, size_model, &mut anisotropic)?;
    strain_blocks(lines, phase.str, strain_model, npr, &mut anisotropic)?;
    anisotropic.extend(special(lines, control.item.nsp_ref)?);
    let profile = [
        vec![sample[1]],
        gaussian,
        lorentzian,
        pulse,
        absorption,
        of_thermal,
    ]
    .concat();
    Ok(Contribution {
        control,
        orientation,
        sample: Sample::find(lookup(FLIGHT_SAMPLE, sample)),
        strain_model,
        widths: Widths::default(),
        size_model,
        broadening: Vec::new(),
        right: Vec::new(),
        cell: Cell::find(lookup(Cell::LABELS, cell)),
        shape,
        shifts,
        poles,
        flight: Some(FlightProfile::find(lookup(own, profile))),
        axial: false,
        thermal,
        second: Vec::new(),
        shape_more: Vec::new(),
        anisotropic,
        list: None,
    })
}

const AXIS: [&str; 3] = ["axis 1", "axis 2", "axis 3"];
/// The indices h, k and l come first in newer files.
const SHIFTS: &str = "selected shifts";
const CONDITION: [&str; 10] = [
    "h",
    "k",
    "l",
    "n1",
    "n2",
    "n3",
    "n",
    "m",
    "parameter",
    "code",
];
const SPECIAL: [&str; 14] = [
    "h", "k", "l", "nvk", "D-HG^2", "code", "D-HL", "code", "Shift", "code", "Del_U", "code",
    "Del_Y", "code",
];

fn numbered(count: usize) -> Vec<&'static str> {
    TERMS[..count].to_vec()
}

fn coded_blocks(
    lines: &mut Lines,
    what: &str,
    counts: &[usize],
    blocks: &mut Vec<Block>,
) -> Result<()> {
    for count in counts {
        blocks.push(Block::Coded(coded(lines, what, &numbered(*count))?));
    }
    Ok(())
}

fn conditions(lines: &mut Lines, what: &str, model: i32, blocks: &mut Vec<Block>) -> Result<()> {
    for _ in 0..model.unsigned_abs() {
        let read = lines.numbers(what, &CONDITION, 3)?;
        let count = read.item.len();
        if count != 7 && count != 10 {
            return Err(Issue::new(
                read.line,
                what,
                format!("{count} items where 7 or 10 belong"),
            ));
        }
        // Of ten numbers for a shift the program reads the first seven.
        let end = if what == SHIFTS { 7 } else { count };
        let (value, code) = (read.item[end - 2], read.item[end - 1]);
        lines.coded(read.at(Coded { value, code }));
        blocks.push(Block::Plain(read));
    }
    Ok(())
}

fn own_shifts(lines: &mut Lines, control: &ContributionControl) -> Result<Vec<Param>> {
    if control.ph_shift != 1 {
        return Ok(Vec::new());
    }
    coded(lines, "shifts", &["Zero_ph", "SyCos_ph", "SySin_ph"])
}

/// Numbers with codes on each line of a model of generalised shifts.
pub(crate) fn shift_counts(model: i32) -> &'static [usize] {
    match model {
        101 => &[6, 5, 5, 5],
        102 | -102 => &[4, 5, 4],
        103 => &[3, 6],
        104..=107 => &[2, 4],
        108..=112 => &[2, 3],
        113 | 114 => &[1, 2],
        _ => &[],
    }
}

pub(crate) fn size_counts(model: i32) -> &'static [usize] {
    match model {
        15 => &[6, 3],
        16 => &[6, 1],
        17 | 20 => &[5],
        18 | 19 | 22 => &[6],
        21 => &[6, 2],
        _ => &[],
    }
}

/// Of the strain models of `Str` 1 and 4.
pub(crate) fn strain_counts(str: i32, model: i32) -> &'static [usize] {
    match (str, model) {
        (4, 1) => &[5, 1],
        (4, 4) => &[4, 4],
        (4, 5 | 11) => &[4, 2],
        (4, 6 | 8 | 12) => &[4, 1],
        (4, 7 | 9 | 10) => &[4, 3],
        (4, 13) => &[5],
        (4, 14) => &[4],
        (_, 1) => &[5, 5, 5],
        (_, 2 | -2) => &[5, 4],
        (_, 3) => &[6],
        (_, 4..=7) => &[4],
        (_, 8..=12) => &[3],
        (_, 13 | 14) => &[2],
        _ => &[],
    }
}

fn shift_blocks(lines: &mut Lines, blocks: &mut Vec<Block>) -> Result<()> {
    let names = ["Shift1", "Shift2", "Shift3"];
    let (shifts, model) = coded_with(lines, "shifts", &names, "ModS")?;
    blocks.push(Block::Shifts(shifts, model));
    match model.item {
        1 | -1 => blocks.push(Block::Plain(lines.numbers("axis of shifts", &AXIS, 0)?)),
        -10..=-2 => return conditions(lines, SHIFTS, model.item, blocks),
        _ => {}
    }
    let counts = shift_counts(model.item);
    coded_blocks(lines, "generalised shifts", counts, blocks)
}

fn size_blocks(lines: &mut Lines, model: At<i32>, blocks: &mut Vec<Block>) -> Result<()> {
    match model.item {
        1 | -1 => blocks.push(Block::Plain(lines.numbers("axis of size", &AXIS, 0)?)),
        ..=-2 => return conditions(lines, "selected sizes", model.item, blocks),
        _ => {}
    }
    let counts = size_counts(model.item);
    coded_blocks(lines, "size model", counts, blocks)
}

fn strain_blocks(
    lines: &mut Lines,
    str: i32,
    model: At<i32>,
    npr: i32,
    blocks: &mut Vec<Block>,
) -> Result<()> {
    const SIZE: &str = "size parameters";
    const STRAIN: &str = "strain parameters";
    let model = model.item;
    if str == 0 {
        if model == 7 {
            blocks.push(Block::Plain(lines.numbers("axis of strain", &AXIS, 0)?));
        } else if model > 8 {
            coded_blocks(lines, STRAIN, &[5], blocks)?;
        }
    }
    if matches!(str, -1 | 2 | 3) {
        coded_blocks(lines, SIZE, &[6], blocks)?;
    }
    let quartic = matches!(str, 1 | -1) && model != 0;
    if quartic {
        coded_blocks(lines, STRAIN, strain_counts(str, model), blocks)?;
    } else if str == 4 && model != 0 {
        coded_blocks(lines, STRAIN, strain_counts(str, model), blocks)?;
        if model == 1 {
            let above = lines.numbers("line after the strain", &AXIS, 2)?;
            let reason = "not read: the program takes the Lorentzian strain from the line after it";
            (lines.remarks).push(Issue::new(above.line, "strain model 1", reason));
            blocks.push(Block::Plain(above));
        }
    } else if matches!(str, 1 | 3) {
        coded_blocks(lines, STRAIN, &[6, 6], blocks)?;
    }
    if npr >= 7 && (model != 0 || matches!(str, 1 | -1 | 3)) {
        let read = pairs(lines, "Lorentzian strain", &["XI"])?;
        blocks.push(Block::Pairs(read));
    }
    Ok(())
}

/// The most terms of a linear restraint.
const SUM_TERMS: usize = 10;

fn restrained_sums(
    lines: &mut Lines,
    output: &At<Output>,
    job: i32,
) -> Result<Vec<At<RestrainedSum>>> {
    let count = usize::try_from(output.item.nli).unwrap_or(0);
    if count == 0 || job == 3 {
        return Ok(Vec::new());
    }
    // The item was once a flag for the output, with no lines of its own.
    let is_left_out = lines.peek().is_none_or(|line| line.words().len() < 4);
    if is_left_out {
        let reason = format!("{count}, but there are no linear restraints");
        lines.remarks.push(Issue::new(output.line, "NLI", reason));
        return Ok(Vec::new());
    }
    repeat(count, || restrained_sum(lines))
}

fn constraints(lines: &mut Lines, output: &At<Output>, job: i32) -> Result<Vec<At<Constraint>>> {
    let count = usize::try_from(output.item.nli).unwrap_or(0);
    if count == 0 || job != 3 {
        return Ok(Vec::new());
    }
    // What follows an old flag is a range to plot.
    if lines.peek().is_none_or(|line| line.is_numeric()) {
        let reason = format!("{count}, but there are no linear constraints");
        lines.remarks.push(Issue::new(output.line, "NLI", reason));
        return Ok(Vec::new());
    }
    repeat(count, || constraint(lines))
}

fn constraint(lines: &mut Lines) -> Result<At<Constraint>> {
    const WHAT: &str = "linear constraint";
    let (line, words) = lines.mixed(WHAT, 2)?;
    let count = parse_number(line, "number of parameters", words[1])?;
    let count = whole(line.number, "number of parameters", count)?;
    let name = words[0].to_owned();
    let place = line.number;
    let line = lines.line("terms of a linear constraint")?;
    let text = line.text.split('!').next().unwrap_or_default();
    let sides = text.split_once('=');
    let (first, rest) = sides.ok_or_else(|| Issue::new(line.number, WHAT, "it has no ="))?;
    let words: Vec<&str> = rest.split_whitespace().collect();
    let (terms, odd) = words.as_chunks::<2>();
    if !odd.is_empty() || terms.is_empty() || i64::from(count) != terms.len() as i64 + 1 {
        let reason = format!("{} items for {count} parameters", words.len());
        return Err(Issue::new(line.number, WHAT, reason));
    }
    let number = |word: &str| {
        let what = "number of a parameter";
        whole(line.number, what, parse_number(line, what, word)?)
    };
    let terms = terms.iter().map(|[factor, of]| {
        let factor = parse_number(line, "coefficient", factor)?;
        Ok((factor, number(of)?))
    });
    Ok(At {
        line: place,
        item: Constraint {
            name,
            number: number(first.trim())?,
            terms: terms.collect::<Result<_>>()?,
        },
    })
}

fn restrained_sum(lines: &mut Lines) -> Result<At<RestrainedSum>> {
    const WHAT: &str = "linear restraint";
    let line = lines.line(WHAT)?;
    // What the program adds when it writes the file; `<` belongs to a condition here.
    let text = line.text.split("->").next().unwrap_or_default();
    let text = text.split('!').next().unwrap_or_default();
    let words: Vec<&str> = text.split_whitespace().collect();
    let [name, count, target, sigma, rest @ ..] = &words[..] else {
        let reason = format!("{} items where 4 belong", words.len());
        return Err(Issue::new(line.number, WHAT, reason));
    };
    let count = parse_number(line, "number of coefficients", count)?;
    let count = whole(line.number, "number of coefficients", count)?;
    let count = usize::try_from(count).ok();
    let Some(count) = count.filter(|count| (1..=SUM_TERMS).contains(count)) else {
        let reason = format!("not with 1 to {SUM_TERMS} coefficients");
        return Err(Issue::new(line.number, WHAT, reason));
    };
    let when = match rest {
        [] => None,
        [word, ..] => {
            let reason = || format!("{word:?} is not a condition T>x or T<x");
            let when = Temperature::parse(word);
            Some(when.ok_or_else(|| Issue::new(line.number, WHAT, reason()))?)
        }
    };
    let names = ["coefficient", "number of a parameter"].repeat(count);
    let read = lines.numbers("terms of a linear restraint", &names, 0)?;
    let terms = read.item.as_chunks::<2>().0.iter();
    let terms = terms.map(|&[factor, number]| Ok((factor, whole(read.line, names[1], number)?)));
    Ok(line.at(RestrainedSum {
        name: (*name).to_owned(),
        target: parse_number(line, "value", target)?,
        sigma: parse_number(line, "sigma", sigma)?,
        when,
        terms: terms.collect::<Result<_>>()?,
    }))
}

fn limit(lines: &mut Lines) -> Result<At<Limit>> {
    let (line, words) = lines.mixed("limits", 3)?;
    // The name comes last and is free text.
    let numeric = |word: &&str| parse_number(line, "", split(&[word])[0]).is_ok();
    let end = words.iter().take_while(|word| numeric(word)).count();
    let mut numbers = split(&words[..end]);
    let names = ["NUMPAR", "low limit", "high limit", "step", "IBOUND"];
    numbers.truncate(names.len());
    let values = numbers.iter().zip(names);
    let values = values.map(|(text, name)| parse_number(line, name, text));
    let values: Vec<Number> = values.collect::<Result<_>>()?;
    if values.len() < 3 {
        return Err(Issue::new(
            line.number,
            "limits",
            "the high limit is missing",
        ));
    }
    let int = |index: usize| match values.get(index) {
        Some(value) => whole(line.number, names[index], *value),
        None => Ok(0),
    };
    Ok(line.at(Limit {
        parameter: int(0)?,
        low: values[1],
        high: values[2],
        step: values.get(3).copied().unwrap_or_default(),
        bound: int(4)?,
        name: words[end..].join(" "),
    }))
}
