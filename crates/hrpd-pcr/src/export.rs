//! A project as a control file, the way back from [`crate::convert`].

mod codes;
mod crystallite;
mod density;
mod energy;
mod flight;
mod group;
mod list;
mod magnetic;
mod pattern;
mod phase;
mod scattering;
mod shape;
mod superspace;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::sync::Arc;

use hrpd_engine::{EngineError, Experiment, Params, phases_at};
use hrpd_io::Pattern as Curve;

use crate::model::{Coded, Control, Cycles, Layout, Output, Param, Pcr};
use crate::text::{At, Number};
use codes::Codes;

pub struct Source<'a> {
    /// Of the files, without an ending.
    pub stem: &'a str,
    pub title: &'a str,
    pub experiment: &'a Experiment,
    pub params: &'a Params,
    /// By pattern; the experiment has their points no more.
    pub excluded: BTreeMap<String, Vec<[f64; 2]>>,
    /// By pattern, with the points that are excluded.
    pub measured: BTreeMap<String, Arc<Curve>>,
}

/// What is lost by something that a control file cannot say.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Loss {
    /// The start is the same; a refinement goes another way.
    Refinement,
    /// The calculated curve is another one. The file read back shows by how much.
    Curve,
    /// So is that of the program, which the file read back does not show.
    Program,
    /// There is no file to write.
    File,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Left {
    pub what: String,
    pub reason: String,
    pub loss: Loss,
}

#[derive(Debug)]
pub struct Written {
    /// The text of `<stem>.pcr`.
    pub control: String,
    /// Name and text of the files it needs beside it.
    pub files: Vec<(String, String)>,
    pub left: Vec<Left>,
}

#[derive(Debug, thiserror::Error)]
pub enum ExportError {
    #[error(transparent)]
    Engine(#[from] EngineError),
    #[error("there is no .pcr for this project:\n{}", told(.0))]
    Left(Vec<Left>),
}

fn told(left: &[Left]) -> String {
    let lines: Vec<String> = left.iter().map(ToString::to_string).collect();
    lines.join("\n")
}

impl std::fmt::Display for Left {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.what, self.reason)
    }
}

/// Also where the calculated curve is not that of the project; the user is to be told.
pub fn export(source: &Source) -> Result<Written, ExportError> {
    let mut codes = Codes::new(source.params)?;
    build(source, &mut codes)?;
    // The first round finds the value that moves most with each parameter; it gets the factor 1.
    let mut codes = codes.again();
    let (pcr, files) = build(source, &mut codes)?;
    codes.finish();
    let mut left = codes.left;
    left.sort_by_key(|item| std::cmp::Reverse(item.loss));
    if left.iter().any(|item| item.loss == Loss::File) {
        left.retain(|item| item.loss == Loss::File);
        return Err(ExportError::Left(left));
    }
    let text = pcr.to_string();
    let (title, rest) = text.split_once('\n').unwrap_or((&text, ""));
    let mut control = format!("{title}\n");
    for (at, name) in codes.names.iter().enumerate() {
        let _ = writeln!(control, "! {} = {name}", at + 1);
    }
    control.push_str(rest);
    Ok(Written {
        control,
        files,
        left,
    })
}

/// Ending of the file with the ⟨j⟩ of the ions that the .pcr names alone; the program has its own,
/// and our reader wants them.
pub const FORM_FACTORS: &str = "_form_factors.txt";

type Files = Vec<(String, String)>;

fn build(source: &Source, codes: &mut Codes) -> Result<(Pcr, Files), ExportError> {
    let members = &source.experiment.patterns;
    let phases = phases_at(source.experiment, source.params)?;
    if !source.experiment.restraints.is_empty() {
        let reason = "the restraints of the project are not written";
        codes.leave("restraints", reason, Loss::Refinement);
    }
    if !source.experiment.bodies.is_empty() {
        let reason = "the atoms are written free of their bodies";
        codes.leave("bodies", reason, Loss::Refinement);
        for body in &source.experiment.bodies {
            codes.claim_all(&format!("{}/{}/", body.phase, body.name));
        }
    }
    let mut files = Vec::new();
    let mut patterns = Vec::new();
    let mut plans = Vec::new();
    for (member, phases) in members.iter().zip(&phases) {
        let (pattern, plan) = pattern::pattern(source, member, phases, codes, &mut files)?;
        patterns.push(pattern);
        plans.push(plan);
    }
    let kinds = scattering::kinds(&plans, codes)?;
    for (at, pattern) in patterns.iter_mut().enumerate() {
        pattern.scattering = kinds.lines(at, &plans[at], codes);
    }
    let mut table = density::Table::new();
    let (phases, settled) =
        phase::phases(&plans, &kinds, codes, source.stem, &mut files, &mut table)?;
    if !table.is_empty() {
        files.push((
            format!("{}{FORM_FACTORS}", source.stem),
            density::lines(&table),
        ));
    }
    for (pattern, settled) in patterns.iter_mut().zip(settled) {
        pattern.control.item.nor = settled.nor.unwrap_or(1);
        pattern.optics.item.asy_lim = settled.asy_lim;
    }
    let is_single = patterns.iter().all(|own| own.data.is_none());
    let most = members.iter().map(|member| member.setup.max_iterations);
    let is_fit = !codes.names.is_empty();
    let cycles = if is_fit { most.max().unwrap_or(0) } else { 0 };
    let title: String = source.title.lines().next().unwrap_or("").into();
    let pcr = Pcr {
        title: at(format!("COMM {title}")),
        layout: if is_single {
            Layout::Single
        } else {
            Layout::Multi
        },
        control: at(Control {
            cry: i32::from(is_single && patterns.iter().any(|own| own.is_list)),
            ..Control::default()
        }),
        output: at(Output {
            pcr: 1,
            ..Output::default()
        }),
        commands: Vec::new(),
        cycles: at(Cycles {
            ncy: number(cycles.min(99) as f64),
            eps: number(0.1),
            r_at: number(1.0),
            r_an: number(1.0),
            r_pr: number(1.0),
            r_gl: number(1.0),
        }),
        refined: at(codes.names.len() as i32),
        patterns,
        phases,
        limits: codes.limits.clone(),
        search: Vec::new(),
        sums: Vec::new(),
        constraints: Vec::new(),
        plots: Vec::new(),
        numbered: BTreeMap::new(),
    };
    Ok((pcr, files))
}

fn at<T>(item: T) -> At<T> {
    At { line: 0, item }
}

fn constant(value: f64) -> Param {
    at(Coded {
        value: number(value),
        code: Number::default(),
    })
}

/// Nine digits, which is more than the program keeps.
fn number(value: f64) -> Number {
    let rounded = format!("{value:.8e}").parse().unwrap_or(value);
    Number::new(rounded).unwrap_or_default()
}
