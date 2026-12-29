//! From a pattern to its cell.

#[path = "../../braggfit-index/tests/support/pattern.rs"]
mod pattern;

use std::sync::Arc;

use braggfit_engine::{Experiment, Line, Radiation, Sampling, Setup, State, Weighting};
use braggfit_index::{Search, same_lattice};
use braggfit_io::Pattern;
use braggfit_project::compare::{Compared, Trial};
use braggfit_project::index::{Found, Index, Lattice, Method, Options, PlaceKind, Places, System};
use braggfit_project::peaks::PeakEdit;
use braggfit_project::{AddCell, Command, Compare, End, Job, Kind, Method as Fit, Project, Reply};

type Cell = ([f64; 6], Lattice);

const ZERO: f64 = 0.04;

/// The pattern of a cell with a zero shift and two lines of something else, and its peaks.
fn unknown((cell, lattice): Cell, foreign: &[f64]) -> Project {
    measured(cell, |hkl| lattice.allows(hkl), foreign)
}

fn measured(cell: [f64; 6], allowed: impl Fn([i32; 3]) -> bool, foreign: &[f64]) -> Project {
    let two_theta: Vec<f64> = (0..11_000).map(|i| 3.0 + 0.005 * f64::from(i)).collect();
    let setup = Setup {
        data: Arc::new(Pattern {
            intensity: pattern::counts(&two_theta, cell, allowed, ZERO, foreign),
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.0)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: Vec::new(),
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 5,
        terms: Vec::new(),
    };
    let project = Project::new(setup).unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: Search::default(),
    };
    project.execute(find).unwrap();
    project
}

fn start(project: &Project, index: Index) -> Result<Arc<Job>, String> {
    match project.execute(Command::Index(Box::new(index))) {
        Ok(Reply::Started(job)) => Ok(job),
        Ok(other) => panic!("{other:?}"),
        Err(error) => Err(error.to_string()),
    }
}

fn found(project: &Project, index: Index) -> Arc<Found> {
    match start(project, index).unwrap().wait().end {
        Some(End::Index {
            cancelled: false,
            found,
        }) => found,
        other => panic!("{other:?}"),
    }
}

fn two_threads() -> Index {
    Index {
        pattern: None,
        places: None,
        options: Options::default(),
        cells: Vec::new(),
        threads: 2,
        minutes: None,
    }
}

fn comes_out_first(cell: Cell, foreign: &[f64]) {
    let project = unknown(cell, foreign);
    let found = found(&project, two_threads());
    let best = &found.cells[0];
    let said = (best.cell, best.lattice, best.m, best.zero);
    assert!(
        same_lattice((best.cell, best.lattice), cell, 2.0e-3),
        "{said:?}"
    );
    assert!((best.zero - ZERO).abs() < 0.01, "{said:?}");
    let lines = best.lines.iter();
    let foreign_ones = lines.filter(|line| foreign.iter().any(|at| (line.place - at).abs() < 0.01));
    assert_eq!(foreign_ones.count(), foreign.len());
}

macro_rules! patterns {
    ($($name:ident: $cell:expr, $lattice:ident, $foreign:expr;)*) => { $(
        #[test]
        fn $name() {
            comes_out_first(($cell, Lattice::$lattice), &$foreign);
        }
    )* };
}

patterns! {
    a_cubic_cell: [8.32, 8.32, 8.32, 90.0, 90.0, 90.0], F, [17.3, 25.1];
    a_hexagonal_cell: [6.30, 6.30, 8.84, 90.0, 90.0, 120.0], P, [15.1, 21.7];
    a_trigonal_cell: [4.76, 4.76, 12.99, 90.0, 90.0, 120.0], R, [18.8, 29.4];
    a_tetragonal_cell: [6.60, 6.60, 5.98, 90.0, 90.0, 90.0], I, [15.6, 24.9];
    an_orthorhombic_cell: [8.48, 5.40, 6.96, 90.0, 90.0, 90.0], P, [11.4, 17.7];
    a_monoclinic_cell: [10.81, 8.66, 7.71, 90.0, 102.98, 90.0], P, [7.0, 9.4];
    a_triclinic_cell: [6.54, 9.38, 4.40, 81.5, 104.13, 76.02], P, [8.7, 14.0];
}

const CUBIC: Cell = ([8.32, 8.32, 8.32, 90.0, 90.0, 90.0], Lattice::F);

#[test]
fn the_cell_of_a_second_phase_is_found_from_the_rest() {
    let second = [4.76, 4.76, 6.12, 90.0, 90.0, 120.0];
    let hkls = [
        [1, 0, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 0],
        [0, 0, 2],
        [1, 1, 1],
        [2, 0, 0],
        [1, 0, 2],
        [2, 0, 1],
        [1, 1, 2],
        [2, 0, 2],
        [2, 1, 0],
        [2, 1, 1],
    ];
    let place = |hkl| {
        2.0 * (0.5 * pattern::q::q(second, hkl).sqrt())
            .asin()
            .to_degrees()
            + ZERO
    };
    let project = unknown(CUBIC, &hkls.map(place));
    let asked = || {
        let mut index = two_threads();
        index.options.lines = 30;
        index.options.impurities = 14;
        index.options.methods = vec![Method::Trial];
        index.options.systems = vec![System::Cubic, System::Hexagonal, System::Tetragonal];
        index
    };
    let one = found(&project, asked());
    let first = &one.cells[0];
    assert!(same_lattice((first.cell, first.lattice), CUBIC, 2.0e-3));
    let rest = |cell: Trial| Command::EditPeaks {
        pattern: "pattern".into(),
        edit: PeakEdit::Rest { cell },
    };
    project.execute(rest(first.into())).unwrap();
    let two = found(&project, asked());
    let best = &two.cells[0];
    assert!(
        same_lattice((best.cell, best.lattice), (second, Lattice::P), 2.0e-3),
        "{:?} {:?}",
        best.cell,
        best.lattice
    );
    let again = project.execute(rest(first.into())).unwrap_err();
    assert!(again.to_string().contains("explains no peak"), "{again}");
}

#[test]
fn a_search_changes_nothing_and_tells_where_it_is() {
    let project = unknown(CUBIC, &[]);
    let before = project.snapshot();
    let job = start(&project, two_threads()).unwrap();
    assert!(!job.wait_beyond(0).stages.is_empty());
    let status = job.wait();
    assert_eq!(status.kind, Kind::Index);
    let last = status.stages.last().unwrap();
    assert!(last.best.unwrap() > 20.0, "{last:?}");
    assert!(Arc::ptr_eq(&project.snapshot(), &before));
    let Some(End::Index { found, .. }) = status.end else {
        panic!("{:?}", status.end);
    };
    assert_eq!(found.doubts(), Vec::<String>::new());
    assert_eq!(found.cells[0].methods.len(), 2);
}

#[test]
fn the_cells_that_are_given_are_refined_and_no_other_is_looked_for() {
    let project = unknown(CUBIC, &[17.3]);
    let near = [8.34, 8.34, 8.34, 90.0, 90.0, 90.0];
    let far = [2.1, 2.2, 2.3, 90.0, 90.0, 90.0];
    let given = Index {
        cells: vec![far, near],
        ..two_threads()
    };
    let found = found(&project, given);
    let best = &found.cells[0];
    assert!(same_lattice((best.cell, best.lattice), CUBIC, 1.0e-3));
    assert!(best.methods.is_empty());
    assert_eq!(found.cells.len() + found.unfit.len(), 2);
    let told = found.doubts();
    let unfit = |own: &String| own.contains("2.1 2.2 2.3 90 90 90 explains too few");
    assert_eq!(told.iter().any(unfit), found.unfit == [far], "{told:?}");
}

#[test]
fn a_short_axis_is_told_where_no_cell_is_sure() {
    let cell = ([14.2, 3.1, 17.3, 90.0, 101.0, 90.0], Lattice::P);
    let project = unknown(cell, &[]);
    let by = |methods: Vec<Method>, systems: Vec<System>| Index {
        options: Options {
            methods,
            systems,
            ..Options::default()
        },
        ..two_threads()
    };
    let none = found(&project, by(vec![Method::Trial], vec![System::Cubic]));
    let told = none.doubts();
    assert!(
        told.iter().any(|own| own.contains("lie in one zone")),
        "{told:?}"
    );
    let zones = found(&project, by(vec![Method::Zones], vec![System::Monoclinic]));
    let best = &zones.cells[0];
    assert!(
        same_lattice((best.cell, best.lattice), cell, 2.0e-3),
        "{best:?}"
    );
    assert!(!zones.zones.is_empty());
    assert!(zones.lines > 20);
    let single = |found: &Found| {
        let doubts = found.doubts();
        doubts
            .iter()
            .any(|own| own.contains("a single peak gives b"))
    };
    assert!(!single(&zones));
    let chance = Index {
        cells: vec![[14.2, 8.4163, 17.3, 90.0, 101.0, 90.0]],
        ..two_threads()
    };
    assert!(single(&found(&project, chance)));
}

#[test]
fn a_cancelled_search_ends() {
    let project = unknown(CUBIC, &[]);
    let low = Index {
        options: Options {
            systems: vec![System::Triclinic],
            methods: vec![Method::Dichotomy],
            ..Options::default()
        },
        ..two_threads()
    };
    let job = start(&project, low).unwrap();
    project.execute(Command::Cancel { id: job.id() }).unwrap();
    let end = job.wait().end;
    assert!(
        matches!(
            end,
            Some(End::Index {
                cancelled: true,
                ..
            })
        ),
        "{end:?}"
    );
}

#[test]
fn a_search_ends_at_its_time_with_what_it_has() {
    let project = unknown(CUBIC, &[]);
    let short = |minutes: f64| Index {
        minutes: Some(minutes),
        ..two_threads()
    };
    let end = found(&project, short(1e-7));
    assert_eq!(end.ended_after, Some(1e-7));
    assert!(end.doubts()[0].contains("before all was tried"));
    let end = found(&project, short(0.0));
    assert_eq!(end.ended_after, None);
    assert_eq!(end.cells[0].system, System::Cubic);
}

#[test]
fn what_cannot_be_looked_for_is_refused_at_once() {
    let project = unknown(CUBIC, &[]);
    let refused = |index: Index, words: &str| {
        let error = start(&project, index).unwrap_err();
        assert!(error.contains(words), "{error}");
    };
    let other = Index {
        pattern: Some("other".into()),
        ..two_threads()
    };
    refused(other, "there is no pattern other");
    let nowhere = Options {
        systems: Vec::new(),
        ..Options::default()
    };
    let nowhere = Index {
        options: nowhere,
        ..two_threads()
    };
    refused(nowhere, "system");
    let backwards = Index {
        minutes: Some(-1.0),
        ..two_threads()
    };
    refused(backwards, "minutes");
    let flat = Index {
        cells: vec![[5.0, 5.0, 5.0, 30.0, 30.0, 90.0]],
        ..two_threads()
    };
    refused(flat, "is no cell");
    let edit = PeakEdit::Use {
        peaks: (5..=project.snapshot().peaks("pattern").len()).collect(),
        used: false,
    };
    let pattern = "pattern".into();
    project
        .execute(Command::EditPeaks { pattern, edit })
        .unwrap();
    refused(two_threads(), "the list has 4 in use");
}

fn trial(system: System, (cell, lattice): Cell) -> Trial {
    Trial {
        system,
        lattice,
        cell,
        zero: ZERO,
    }
}

fn compare(project: &Project, cells: Vec<Trial>) -> Result<Arc<Compared>, String> {
    let compare = Compare {
        pattern: None,
        cells,
        threads: 2,
    };
    let started = project.execute(Command::Compare(Box::new(compare)));
    let Reply::Started(job) = started.map_err(|e| e.to_string())? else {
        panic!("this command starts a job");
    };
    match job.wait().end {
        Some(End::Compare {
            cancelled: false,
            compared,
        }) => Ok(compared),
        other => panic!("{other:?}"),
    }
}

/// The groups of the best row, which are those of the first cell.
fn best(system: System, cell: Cell, allowed: impl Fn([i32; 3]) -> bool) -> Vec<String> {
    let project = measured(cell.0, allowed, &[]);
    let before = project.snapshot();
    let compared = compare(&project, vec![trial(system, cell)]).unwrap();
    assert!(Arc::ptr_eq(&project.snapshot(), &before));
    let best = compared.best().unwrap();
    assert_eq!(best.seen, []);
    best.groups.iter().map(|own| own.symbol.clone()).collect()
}

const PBNM: Cell = ([5.40, 6.96, 8.48, 90.0, 90.0, 90.0], Lattice::P);

fn pbnm([h, k, l]: [i32; 3]) -> bool {
    (h != 0 || k % 2 == 0) && (k != 0 || (h + l) % 2 == 0)
}

#[test]
fn the_absences_of_a_glide_and_a_diagonal_glide_are_found() {
    let groups = best(System::Orthorhombic, PBNM, pbnm);
    assert_eq!(groups, ["P b n m", "P b n 21"]);
}

#[test]
fn the_settings_of_a_monoclinic_group_have_their_own_names() {
    let cell = ([7.71, 8.66, 10.81, 90.0, 102.98, 90.0], Lattice::P);
    for (group, glide) in [("c", [0, 1]), ("n", [1, 1]), ("a", [1, 0])] {
        let groups = best(System::Monoclinic, cell, |[h, k, l]| {
            (k != 0 || (glide[0] * h + glide[1] * l) % 2 == 0) && (h != 0 || l != 0 || k % 2 == 0)
        });
        assert_eq!(groups, [format!("P 21/{group}")]);
    }
}

/// The search calls a cell P where it sees too few lines for more.
#[test]
fn a_cell_called_p_is_compared_with_centred_groups_too() {
    let body = |[h, k, l]: [i32; 3]| (h + k + l) % 2 == 0;
    let groups = best(System::Orthorhombic, PBNM, body);
    assert!(groups.contains(&"I m m m".into()), "{groups:?}");
    assert!(groups.iter().all(|own| own.starts_with('I')), "{groups:?}");
    let threefold = ([4.91, 4.91, 5.40, 90.0, 90.0, 120.0], Lattice::P);
    let groups = best(System::Hexagonal, threefold, |hkl| Lattice::R.allows(hkl));
    assert!(groups.contains(&"R -3 m".into()), "{groups:?}");

    let project = measured(PBNM.0, body, &[]);
    let called = trial(System::Orthorhombic, PBNM);
    let centred = trial(System::Orthorhombic, (PBNM.0, Lattice::I));
    let compared = compare(&project, vec![called, centred]).unwrap();
    assert_eq!(compared.best().unwrap().cell, 1);
    for own in compared.candidates.iter().filter(|own| own.cell == 0) {
        assert!(own.groups.iter().all(|own| !own.symbol.starts_with('I')));
    }
    project.execute(add("new", Some("I m m m"))).unwrap();
    project.execute(add("new", None)).unwrap();
    let snapshot = project.snapshot();
    let phase = &snapshot.experiment.patterns[0].setup.phases[0];
    assert_eq!(phase.space_group().operations().len(), 8);
}

#[test]
fn a_wrong_cell_falls_behind_the_right_one() {
    let project = measured(PBNM.0, pbnm, &[15.5]);
    let right = trial(System::Orthorhombic, PBNM);
    let wrong = |edge: usize, factor: f64| {
        let mut own = right;
        own.cell[edge] *= factor;
        own
    };
    let trials = vec![wrong(0, 0.5), right, wrong(2, 1.001), wrong(1, 2.0)];
    let compared = compare(&project, trials).unwrap();
    let best = compared.best().unwrap();
    let names: Vec<&str> = best.groups.iter().map(|own| &*own.symbol).collect();
    assert_eq!((best.cell, names), (1, vec!["P b n m", "P b n 21"]));
    let doubts = compared.doubts();
    let about = |text: &str| doubts.iter().any(|own| own.contains(text));
    assert!(about("cell 3 was not compared"), "{doubts:?}");
    assert!(about("the same as cell 2"), "{doubts:?}");
    assert!(about("cell 2 leaves 1 peaks unexplained"), "{doubts:?}");
    assert!(about("only the structure tells them apart"), "{doubts:?}");
}

#[test]
fn a_peak_that_is_set_aside_is_not_laid_to_the_cell() {
    // On the place of the forbidden 0 1 2.
    let foreign = 15.86 + ZERO;
    let project = measured(PBNM.0, pbnm, &[foreign]);
    let peaks = project.snapshot();
    let peaks = peaks.peaks("pattern").iter();
    let place = peaks
        .map(|own| own.peak.at)
        .position(|at| (at - foreign).abs() < 0.02);
    let edit = PeakEdit::Use {
        peaks: vec![place.unwrap() + 1],
        used: false,
    };
    let edit = Command::EditPeaks {
        pattern: "pattern".into(),
        edit,
    };
    project.execute(edit).unwrap();
    let trials = vec![trial(System::Orthorhombic, PBNM)];
    let compared = compare(&project, trials).unwrap();
    assert_eq!(compared.best().unwrap().groups[0].symbol, "P b n m");
    let cell = compared.cells[0].as_ref().unwrap();
    assert_eq!(cell.foreign, Vec::<f64>::new());
}

#[test]
fn cells_that_cannot_be_compared_are_refused() {
    let project = unknown(CUBIC, &[]);
    let refused = |cells: Vec<Trial>| compare(&project, cells).unwrap_err();
    assert!(refused(Vec::new()).contains("there is no cell to compare"));
    let right = trial(System::Cubic, CUBIC);
    let nonsense = Trial {
        cell: [8.0, 8.0, 8.0, 90.0, 90.0, 190.0],
        ..right
    };
    assert!(refused(vec![right, nonsense]).contains("cell 2: no Cubic space group"));
}

fn add(name: &str, group: Option<&str>) -> Command {
    Command::AddCell(Box::new(AddCell {
        name: name.into(),
        cell: trial(System::Orthorhombic, PBNM),
        group: group.map(str::to_owned),
        pattern: None,
    }))
}

#[test]
fn a_cell_goes_straight_to_a_le_bail_fit() {
    let project = measured(PBNM.0, pbnm, &[]);
    let before = project.snapshot().revision;
    project.execute(add("new", Some("P b n m"))).unwrap();
    assert_eq!(project.snapshot().revision, before + 1);
    let started = project.execute(Command::Refine {
        method: Fit::LeBail,
    });
    let Ok(Reply::Started(job)) = started else {
        panic!("this command starts a job");
    };
    let Some(End::Refined { outcome, committed }) = job.wait().end else {
        panic!("the end of a refinement");
    };
    assert!(committed.is_some());
    assert!(outcome.factors.chi2 < 1.7, "{:?}", outcome.factors);
    let now = project.snapshot();
    for (name, known) in [
        ("new/a", 5.40),
        ("new/b", 6.96),
        ("new/c", 8.48),
        ("pattern/zero", ZERO),
    ] {
        let own = now.params[name].value;
        assert!((own - known).abs() < 0.001, "{name} {own}");
    }
}

#[test]
fn a_cell_frees_what_the_only_pattern_has_under_a_name_of_its_own() {
    let project = measured(PBNM.0, pbnm, &[]);
    let mut experiment = Experiment::clone(&project.snapshot().experiment);
    experiment.patterns[0].name = "lab6".into();
    let project = Project::new(experiment).unwrap();
    project.execute(add("new", Some("P b n m"))).unwrap();
    let now = project.snapshot();
    for name in ["pattern/zero", "pattern/background/0"] {
        let state = &now.params[name].state;
        assert!(matches!(state, State::Free { .. }), "{name} {state:?}");
    }
}

#[test]
fn a_cell_replaces_a_phase_without_atoms_and_needs_a_group_of_its_own() {
    let project = measured(PBNM.0, pbnm, &[]);
    let refused = |command: Command| project.execute(command).unwrap_err().to_string();
    assert!(refused(add("new", Some("F m -3 m"))).contains("no space group F m -3 m"));
    assert!(refused(add("new", Some("no such"))).contains("no such"));
    project.execute(add("new", None)).unwrap();
    let operations = || {
        let snapshot = project.snapshot();
        let phases = &snapshot.experiment.patterns[0].setup.phases;
        assert_eq!(phases.len(), 1);
        phases[0].space_group().operations().len()
    };
    assert_eq!(operations(), 8);
    project.execute(add("new", Some("P b n 21"))).unwrap();
    assert_eq!(operations(), 4);
}

#[test]
fn a_line_is_explained_within_its_own_error() {
    let project = unknown(CUBIC, &[]);
    let at = project.snapshot().peaks("pattern")[3].peak.at;
    let edit = |edit| {
        let pattern = "pattern".into();
        project
            .execute(Command::EditPeaks { pattern, edit })
            .unwrap();
    };
    edit(PeakEdit::Place {
        peak: 4,
        at: at + 0.12,
    });
    let cubic = || Index {
        options: Options {
            systems: vec![System::Cubic],
            ..Options::default()
        },
        ..two_threads()
    };
    let hkl = |found: &Found| found.cells[0].lines[3].hkl;
    assert_eq!(hkl(&found(&project, cubic())), None);
    edit(PeakEdit::Within {
        peaks: vec![4],
        within: Some(0.2),
    });
    assert!(hkl(&found(&project, cubic())).is_some());
}

/// The first d of an orthorhombic cell, each once.
fn spacings([a, b, c]: [f64; 3], count: usize) -> Vec<f64> {
    let mut all = Vec::new();
    for h in 0..8 {
        for k in 0..8 {
            for l in 0..8 {
                let [h, k, l] = [h, k, l].map(f64::from);
                all.push((h / a).powi(2) + (k / b).powi(2) + (l / c).powi(2));
            }
        }
    }
    all.sort_by(f64::total_cmp);
    all.dedup_by(|a, b| (*a - *b).abs() < 1.0e-4);
    let all = all[1..=count].iter();
    all.map(|q| q.sqrt().recip()).collect()
}

#[test]
fn a_plain_list_needs_no_pattern() {
    const WAVELENGTH: f64 = 1.5406;
    let edges = [5.21, 7.13, 9.38];
    let angle = |d: f64| 2.0 * (0.5 * WAVELENGTH / d).asin().to_degrees();
    let empty = braggfit_engine::Experiment {
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
        patterns: Vec::new(),
    };
    let project = Project::new(empty).unwrap();
    for kind in PlaceKind::ALL {
        let (shift, wavelength) = match kind {
            PlaceKind::TwoTheta => (0.03, Some(WAVELENGTH)),
            _ => (0.0, None),
        };
        let place = |d: f64| match kind {
            PlaceKind::D => d,
            PlaceKind::Q => std::f64::consts::TAU / d,
            PlaceKind::TwoTheta => angle(d) + shift,
        };
        let lines = spacings(edges, 20);
        let text: Vec<String> = (lines.iter())
            .map(|d| format!("{:.4} ! a remark", place(*d)))
            .collect();
        let places = Places::parse(kind, wavelength, &text.join("\n")).unwrap();
        let asked = Index {
            places: Some(places),
            ..two_threads()
        };
        let found = found(&project, asked);
        assert_eq!(found.pattern, None);
        let best = &found.cells[0];
        let cell = ([edges[0], edges[1], edges[2], 90.0, 90.0, 90.0], Lattice::P);
        let said = (kind, best.cell, best.lattice, best.zero);
        assert!(
            same_lattice((best.cell, best.lattice), cell, 1.0e-3),
            "{said:?}"
        );
        assert!((best.zero - shift).abs() < 0.003, "{said:?}");
        assert_eq!(best.explained, 20, "{said:?}");
    }
}

#[test]
fn a_list_that_says_too_little_is_refused() {
    let project = unknown(([4.0, 4.0, 4.0, 90.0, 90.0, 90.0], Lattice::P), &[]);
    let list = |kind, wavelength, text: &str| Index {
        places: Some(Places::parse(kind, wavelength, text).unwrap()),
        ..two_threads()
    };
    let five = "10\n20\n30\n40\n50";
    let why = |index: Index| start(&project, index).err().unwrap();
    let angles = why(list(PlaceKind::TwoTheta, None, five));
    assert!(angles.contains("need a wavelength"), "{angles}");
    let spacings = why(list(PlaceKind::D, Some(1.5), five));
    assert!(spacings.contains("only angles"), "{spacings}");
    let beyond = why(list(PlaceKind::TwoTheta, Some(1.5), "10\n20\n30\n40\n190"));
    assert!(beyond.contains("190 is no place"), "{beyond}");
    let intensities = why(list(PlaceKind::D, None, "5 100\n4 80\n3 60\n2 9\n1 7"));
    assert!(intensities.contains("not its intensity"), "{intensities}");
    let few = why(list(PlaceKind::D, None, "5\n4\n3"));
    assert!(few.contains("has 3 in use"), "{few}");
    let both = why(Index {
        pattern: Some("pattern".into()),
        ..list(PlaceKind::D, None, five)
    });
    assert!(both.contains("not both"), "{both}");
    let shifted = why(Index {
        options: Options {
            zero: Some(0.1),
            ..Options::default()
        },
        ..list(PlaceKind::Q, None, five)
    });
    assert!(shifted.contains("only angles"), "{shifted}");
    for text in ["5 0.1\n4", "5 1 2", "five"] {
        assert!(Places::parse(PlaceKind::D, None, text).is_err(), "{text}");
    }
}
