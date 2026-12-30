//! Input of Superflip (Palatinus & Chapuis, J. Appl. Cryst. 40 (2007) 786), which finds a density
//! from intensities without phases, and of EDMA (Palatinus et al., Acta Cryst. A68 (2012) 1),
//! which reads the atoms from it.

use std::fmt::Write as _;
use std::path::Path;

use crate::engine::{Phase, centring_vectors, identity_first};
use crate::project::Project;
use crate::project::axis::Axis;
use crate::project::reflections::{Listed, Reflections};

use crate::mcp::cif::{formula, operation_text};
use crate::mcp::magnetic;
use crate::mcp::view::shown;

pub(crate) fn stem(path: &Path) -> Result<String, String> {
    let stem = path.file_stem().and_then(|own| own.to_str());
    let read = |own: &&str| !own.contains(|c: char| c.is_whitespace() || "#!".contains(c));
    match stem.filter(read) {
        Some(own) => Ok(own.to_owned()),
        None => Err(format!(
            "{}: the programs take only names without spaces, # and !",
            path.display()
        )),
    }
}

/// The programs read no more of a line, by their manuals.
const WIDTH: usize = 132;

fn within(text: String) -> Result<String, String> {
    match text.lines().find(|line| line.len() > WIDTH) {
        Some(line) => Err(format!("a line over {WIDTH} characters: {line}")),
        None => Ok(text),
    }
}

fn crystal(phase: &Phase) -> String {
    let mut text = String::from("cell");
    for value in phase.cell() {
        let _ = write!(text, " {value:.6}");
    }
    text.push_str("\ncenters\n0 0 0\n");
    let group = phase.space_group();
    for [x, y, z] in centring_vectors(group) {
        let _ = writeln!(text, "{x:.8} {y:.8} {z:.8}");
    }
    text.push_str("endcenters\nsymmetry\n");
    let mut known = Vec::new();
    for operation in identity_first(group) {
        if !known.contains(&operation.rotation()) {
            known.push(operation.rotation());
            let _ = writeln!(text, "{}", operation_text(operation).replace(',', " "));
        }
    }
    text.push_str("endsymmetry\n");
    text
}

/// The phase of `found`, which is to be of one phase only, as `revision` has it.
fn phase_of(
    project: &Project,
    revision: Option<u64>,
    found: &Reflections,
) -> Result<Phase, String> {
    let mut names: Vec<&str> = found.list.iter().map(|own| own.phase.as_str()).collect();
    names.dedup();
    names.sort_unstable();
    names.dedup();
    match names[..] {
        [name] => {
            let snapshot = shown(project, revision)?;
            magnetic::phase(&snapshot, Some(name))
        }
        _ => Err(format!("say which phase: {}", names.join(", "))),
    }
}

pub fn superflip(
    project: &Project,
    revision: Option<u64>,
    found: &Reflections,
    path: &Path,
) -> Result<String, String> {
    let phase = phase_of(project, revision, found)?;
    let stem = stem(path)?;
    let snapshot = shown(project, revision)?;
    let mut members = snapshot.experiment.patterns.iter();
    let member = members.find(|member| member.name == found.pattern);
    let line = member.and_then(|member| member.setup.lines.first());
    let wavelength = line.filter(|_| found.axis == Axis::Angle);
    let taken = |own: &&Listed| {
        !own.magnetic
            && own.hkl.iter().all(|h| h.fract() == 0.0)
            && own.measured.is_none_or(|share| share >= 0.5)
            && own.squared_observed.is_some()
            && (wavelength.is_none() || own.width.is_some())
    };
    let list: Vec<&Listed> = found.list.iter().filter(taken).collect();
    if list.is_empty() {
        return Err(format!(
            "{} has no observed intensity of a nuclear reflection of {}",
            found.pattern, phase.name
        ));
    }
    let mut text = format!(
        "# {} in {}, |F|² observed in a powder pattern\n",
        phase.name, found.pattern
    );
    let _ = writeln!(
        text,
        "title {}\nperform CF\noutputfile {stem}.xplor\noutputformat xplor\ndimension 3\n\
         voxel AUTO\n{}delta AUTO\nweakratio 0.2\nrandomseed AUTO\nsearchsymmetry average\n\
         derivesymmetry yes\nconvergencemode normal",
        phase.name,
        crystal(&phase)
    );
    if let Some(composition) = formula(&phase, 1.0)? {
        let _ = writeln!(text, "composition {composition}");
    }
    match wavelength {
        Some(line) => {
            let _ = writeln!(
                text,
                "# the widths tell which reflections overlap\nlambda {:.6}\n\
                 dataformat intensity fwhm\nfbegin",
                line.wavelength
            );
        }
        None => text.push_str("dataformat intensity\nfbegin\n"),
    }
    for own in list {
        let [h, k, l] = own.hkl;
        let squared = own.squared_observed.unwrap_or(0.0).max(0.0);
        let _ = write!(text, "{h} {k} {l} {squared:.5}");
        if let Some(width) = own.width.filter(|_| wavelength.is_some()) {
            let _ = write!(text, " {width:.5}");
        }
        text.push('\n');
    }
    text.push_str("endf\n");
    within(text)
}

/// For the density that the input of the same name with .inflip makes Superflip write.
pub fn edma(
    project: &Project,
    revision: Option<u64>,
    found: &Reflections,
    path: &Path,
) -> Result<String, String> {
    let phase = phase_of(project, revision, found)?;
    let stem = stem(path)?;
    let mut text = format!(
        "# {}\ninputfile {stem}.xplor\noutputbase {stem}\nexport {stem}.cif\n\
         centerofcharge yes\nplimit 1.5 sigma\n{}",
        phase.name,
        crystal(&phase)
    );
    text.push_str(&match formula(&phase, 1.0)? {
        Some(own) => format!("composition {own}\nnumberofatoms composition\n"),
        None => "numberofatoms guess\n".to_owned(),
    });
    within(text)
}
