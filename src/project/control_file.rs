//! A project as a control file of FullProf, the way back from [`crate::project::control`].

use std::fmt;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::engine::{
    Control, Experiment, Extracted, IntensityList, Params, Setup, State, TermSpec,
    calculate_extracted, rietveld,
};
pub use crate::pcr::{ExportError, Left, Loss};
use crate::pcr::{FORM_FACTORS, Geometry, Options, Source};

use crate::project::control::{self, Beside};
use crate::project::{Project, Snapshot, bragg, guarded};

/// In % of the highest point: curves no further apart than this count as the same.
pub const SAME: f64 = 0.1;

#[derive(Debug)]
pub struct ControlFile {
    /// Path and text, the control file first.
    pub files: Vec<(PathBuf, String)>,
    pub left: Vec<Left>,
}

/// Reads the input file at a path.
pub type Read<'a> = &'a dyn Fn(&Path) -> Result<Project, String>;

/// The curves of a pattern by the project and by its control file.
#[derive(Clone, Debug)]
pub struct Difference {
    pub pattern: String,
    /// The largest, in % of the highest point of the project's curve.
    pub largest: f64,
    /// Where it is: 2θ, time of flight or number of the intensity.
    pub at: f64,
    /// Against the data, as fractions: by the project and by the file.
    pub rwp: Option<[f64; 2]>,
}

#[derive(Clone, Debug)]
pub enum Compared {
    /// Nothing is left that would change the curve.
    Same,
    /// By pattern.
    Curves(Vec<Difference>),
    /// Why the file could not be read back for it.
    Failed(String),
}

/// What a control file does not say, and what that does to the curve.
#[derive(Clone, Debug)]
pub struct Lost {
    pub left: Vec<Left>,
    pub compared: Compared,
}

impl fmt::Display for Difference {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}: the curve of the file is {:.3} % of the highest point off at most, at {:.3}",
            self.pattern, self.largest, self.at
        )?;
        if let Some([own, other]) = self.rwp.map(|both| both.map(|rwp| 100.0 * rwp)) {
            write!(f, "; Rwp {own:.3} % here, {other:.3} % by the file")?;
        }
        Ok(())
    }
}

impl fmt::Display for Compared {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Same => Ok(()),
            Self::Curves(all) => {
                let all: Vec<String> = all.iter().map(ToString::to_string).collect();
                f.write_str(&all.join("\n"))
            }
            Self::Failed(reason) => {
                write!(f, "how far the curves are apart is not known: {reason}")
            }
        }
    }
}

impl Lost {
    /// For a project that may have no such file, which [`Loss::File`] among `left` then says.
    pub fn of(snapshot: &Snapshot, read: Read<'_>) -> Result<Self, String> {
        match ControlFile::new(snapshot, Path::new("project.pcr")) {
            Ok(made) => Ok(made.lost(snapshot, read)),
            Err(ExportError::Left(left)) => Ok(Self {
                left,
                compared: Compared::Same,
            }),
            Err(error) => Err(error.to_string()),
        }
    }

    /// Whether the file is to be written only for a user who wants it all the same.
    #[must_use]
    pub fn differs(&self) -> bool {
        !self.is_close() || self.left.iter().any(|item| item.loss == Loss::Program)
    }

    fn is_close(&self) -> bool {
        match &self.compared {
            Compared::Same => true,
            Compared::Curves(all) => all.iter().all(|own| own.largest <= SAME),
            Compared::Failed(_) => false,
        }
    }

    /// Whether the curve is another one without `item`, by more than [`Self::differs`] allows.
    #[must_use]
    pub fn moves_curve(&self, item: &Left) -> bool {
        match item.loss {
            Loss::Refinement => false,
            Loss::Curve => !self.is_close(),
            Loss::Program | Loss::File => true,
        }
    }

    /// Everything that was lost, and by how much the curves differ.
    #[must_use]
    pub fn told(&self) -> String {
        self.listed(Loss::Refinement)
    }

    /// Why the file is not to be written.
    #[must_use]
    pub fn refusal(&self) -> Option<String> {
        let words = || {
            format!(
                "a .pcr would not give the curve of this project:\n{}",
                self.listed(Loss::Curve)
            )
        };
        self.differs().then(words)
    }

    fn listed(&self, least: Loss) -> String {
        let left = self.left.iter().filter(|item| item.loss >= least);
        let mut lines: Vec<String> = left.map(ToString::to_string).collect();
        if !matches!(self.compared, Compared::Same) {
            lines.push(self.compared.to_string());
        }
        lines.join("\n")
    }
}

impl ControlFile {
    /// Writes nothing. The files beside it get their names from that of `path`. What the file does
    /// not say may change the curve: see [`Self::lost`].
    pub fn new(snapshot: &Snapshot, path: &Path) -> Result<Self, ExportError> {
        let stem = path.file_stem().unwrap_or_default().to_string_lossy();
        let experiment = &*snapshot.experiment;
        let names = || experiment.patterns.iter().map(|member| &member.name);
        let written = crate::pcr::export(&Source {
            stem: &stem,
            title: &stem,
            experiment,
            params: &snapshot.params,
            excluded: (names())
                .map(|name| (name.clone(), snapshot.excluded(name).to_vec()))
                .collect(),
            measured: (names())
                .filter_map(|name| Some((name.clone(), snapshot.measured(name)?.clone())))
                .collect(),
        })?;
        let mut files = vec![(path.to_owned(), written.control)];
        let beside = written.files.into_iter();
        files.extend(beside.map(|(name, text)| (path.with_file_name(name), text)));
        Ok(Self {
            files,
            left: written.left,
        })
    }

    /// Reads the file back where something in it would change the curve, and compares the curves.
    #[must_use]
    pub fn lost(&self, snapshot: &Snapshot, read: Read<'_>) -> Lost {
        let compared = if self.left.iter().any(|item| item.loss == Loss::Curve) {
            let done = guarded(|| self.compared(snapshot, read));
            done.map_or_else(Compared::Failed, Compared::Curves)
        } else {
            Compared::Same
        };
        Lost {
            left: self.left.clone(),
            compared,
        }
    }

    fn compared(&self, snapshot: &Snapshot, read: Read<'_>) -> Result<Vec<Difference>, String> {
        let folder = Folder::new()?;
        for (path, text) in &self.files {
            std::fs::write(folder.0.join(name(path)), text).map_err(|e| e.to_string())?;
        }
        let control = folder.0.join(name(&self.files[0].0));
        let experiment = &*snapshot.experiment;
        let areas = areas(snapshot)?;
        let own = calculate_extracted(experiment, &snapshot.params, &areas);
        let own = own.map_err(|e| e.to_string())?;
        let mut all = Vec::new();
        for (i, member) in experiment.patterns.iter().enumerate() {
            let setup = &member.setup;
            let back = read_back(&folder.0, &control, i, setup, read)?.snapshot();
            let mut there = Experiment::clone(&back.experiment);
            let Some(other) = there.patterns.first_mut().map(|member| &mut member.setup) else {
                return Err("the file has no pattern".into());
            };
            if !snapshot.has_data() {
                other.data = Arc::clone(&setup.data);
            }
            let areas = areas.get(i).map_or_else(Vec::new, |areas| {
                vec![
                    areas
                        .iter()
                        .map(|area| renamed(area, setup, other))
                        .collect(),
                ]
            });
            let places = Arc::clone(&other.data);
            let curve = calculate_extracted(&there, &back.params, &areas);
            let curve = curve.map_err(|e| e.to_string())?.swap_remove(0).calculated;
            let excluded = snapshot.excluded(&member.name);
            let pairs = pairs(setup, &places.two_theta, excluded)
                .ok_or_else(|| format!("the points of {} come back as others", member.name))?;
            let curves = pairs
                .iter()
                .map(|&(a, b)| (a, [own[i].calculated[a], curve[b]]));
            let curves: Vec<(usize, [f64; 2])> = curves.collect();
            let (largest, at) = largest(setup, &curves);
            let rwp = snapshot.has_data().then(|| setup.sigma()).flatten();
            let rwp = rwp.map(|sigma| {
                let data = &setup.data.intensity;
                [0, 1].map(|which| rwp_of(data, &sigma, &curves, which))
            });
            all.push(Difference {
                pattern: member.name.clone(),
                largest,
                at,
                rwp,
            });
        }
        Ok(all)
    }

    /// All files or none where one is there with other contents: a control file holds the results
    /// of the program, and the others may be data. With `replace` the control file itself may be.
    pub fn write(&self, replace: bool) -> Result<(), String> {
        for (at, (path, text)) in self.files.iter().enumerate() {
            let is_other = std::fs::read(path).is_ok_and(|there| there != text.as_bytes());
            if is_other && !(replace && at == 0) {
                let path = path.display();
                return Err(format!("{path} is there already; choose another name"));
            }
        }
        for (path, text) in &self.files {
            std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))?;
        }
        Ok(())
    }

    /// The names of the files.
    #[must_use]
    pub fn names(&self) -> String {
        let names: Vec<_> = self.files.iter().map(|(path, _)| name(path)).collect();
        names.join(", ")
    }
}

fn name(path: &Path) -> String {
    let name = path.file_name().unwrap_or_default();
    name.to_string_lossy().into_owned()
}

/// Removed with what is in it.
struct Folder(PathBuf);

impl Folder {
    fn new() -> Result<Self, String> {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        let count = COUNT.fetch_add(1, Ordering::Relaxed);
        let name = format!("braggfit-control-file-{}-{count}", std::process::id());
        let path = std::env::temp_dir().join(name);
        std::fs::create_dir(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(Self(path))
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The intensities of the Le Bail phases by pattern: those of the last fit, or what the data give
/// at the present values.
fn areas(snapshot: &Snapshot) -> Result<Vec<Vec<Extracted>>, String> {
    let experiment = &*snapshot.experiment;
    let mut phases = experiment.patterns.iter().flat_map(|own| &own.setup.phases);
    if !snapshot.extracted().is_empty() || !phases.any(|phase| phase.lebail) {
        return Ok(snapshot.extracted().to_vec());
    }
    let what = "comparing the curves of a Le Bail phase";
    snapshot.need_data(what).map_err(|e| e.to_string())?;
    let mut params: Params = snapshot.params.clone();
    for param in params.values_mut() {
        if matches!(param.state, State::Free { .. }) {
            param.state = State::Fixed;
        }
    }
    let fit = rietveld(experiment, &params, &Control::default()).map_err(|e| e.to_string())?;
    Ok(bragg::extracted(experiment, &fit))
}

/// The pattern of that number, from 0, as a project of its own.
fn read_back(
    folder: &Path,
    control: &Path,
    number: usize,
    setup: &Setup,
    read: Read<'_>,
) -> Result<Project, String> {
    let specs = setup.terms.iter().filter_map(|term| term.spec());
    let mut radius_mm = setup.radius_mm;
    let mut geometry = Geometry::Plate;
    for spec in specs {
        match spec {
            TermSpec::Offset { radius_mm: own } => {
                radius_mm = Some(own);
                geometry = Geometry::Capillary;
            }
            TermSpec::Capillary { .. } => geometry = Geometry::Capillary,
            _ => {}
        }
    }
    let stem = control.file_stem().unwrap_or_default().to_string_lossy();
    let table = control.with_file_name(format!("{stem}{FORM_FACTORS}"));
    let beside = Beside {
        magnetic_form_factors: table.is_file().then_some(&table),
        seek: true,
        geometry: Some(geometry),
        ..Beside::default()
    };
    let options = Options {
        pattern: Some(number + 1),
        radius_mm,
        ..Options::default()
    };
    let made = control::convert(control, &name(control), beside, &options)?;
    let folder = folder.join(number.to_string());
    std::fs::create_dir(&folder).map_err(|e| e.to_string())?;
    for (name, text) in &made.files {
        std::fs::write(folder.join(name), text).map_err(|e| e.to_string())?;
    }
    read(&folder.join("project.toml"))
}

/// The intensity under the name that its phase has in the project read back.
fn renamed(area: &Extracted, from: &Setup, to: &Setup) -> Extracted {
    let mut area = area.clone();
    if to.phases.iter().all(|phase| phase.name != area.phase) {
        let place = from
            .phases
            .iter()
            .position(|phase| phase.name == area.phase);
        if let Some(phase) = place.and_then(|place| to.phases.get(place)) {
            area.phase.clone_from(&phase.name);
        }
    }
    area
}

/// The points that both have, by their indices; `None` where one is missing in either that does not
/// lie at the edge of an excluded region, where the rounding of the file decides.
fn pairs(setup: &Setup, there: &[f64], excluded: &[[f64; 2]]) -> Option<Vec<(usize, usize)>> {
    let own = &setup.data.two_theta;
    // The numbers of a list may begin anew where one of its intensities is left out.
    if IntensityList::of(setup).is_some() {
        return (own.len() == there.len()).then(|| (0..own.len()).map(|i| (i, i)).collect());
    }
    let is_same = |a: f64, b: f64| (a - b).abs() <= 1.0e-5 + 1.0e-7 * a.abs();
    let is_edge = |x: f64| excluded.iter().flatten().any(|edge| is_same(x, *edge));
    let mut pairs = Vec::with_capacity(own.len());
    let (mut i, mut j) = (0, 0);
    while i < own.len() || j < there.len() {
        let [a, b] = [own.get(i), there.get(j)].map(|x| x.copied().unwrap_or(f64::INFINITY));
        if is_same(a, b) {
            pairs.push((i, j));
            i += 1;
            j += 1;
        } else if !is_edge(a.min(b)) {
            return None;
        } else if a < b {
            i += 1;
        } else {
            j += 1;
        }
    }
    Some(pairs)
}

/// In % of the highest point of the first curve, and where.
fn largest(setup: &Setup, curves: &[(usize, [f64; 2])]) -> (f64, f64) {
    let highest = curves.iter().map(|(_, [own, _])| own.abs());
    let highest = highest.fold(0.0, f64::max);
    let places = &setup.data.two_theta;
    let mut most = (0.0, places.first().copied().unwrap_or(0.0));
    for (at, [own, other]) in curves {
        let apart = if own == other {
            0.0
        } else {
            100.0 * (own - other).abs() / highest
        };
        if apart > most.0 || apart.is_nan() {
            most = (apart, places[*at]);
        }
    }
    most
}

fn rwp_of(observed: &[f64], sigma: &[f64], curves: &[(usize, [f64; 2])], which: usize) -> f64 {
    let mut sums = [0.0; 2];
    for (at, both) in curves {
        sums[0] += ((observed[*at] - both[which]) / sigma[*at]).powi(2);
        sums[1] += (observed[*at] / sigma[*at]).powi(2);
    }
    (sums[0] / sums[1]).sqrt()
}
