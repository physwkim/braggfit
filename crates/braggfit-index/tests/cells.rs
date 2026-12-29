//! Known cells are found from the places of their reflections.

#[path = "support/q.rs"]
mod q;

use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Duration;

use braggfit_index::{
    Cell as Told, Content, IndexError, Known, Lattice, Limits, Line, Method, Options, System,
    index, refined, same_lattice, zones,
};
use q::q;

const WAVELENGTH: f64 = 1.5406;
const TOLERANCE: f64 = 0.025;

/// Numbers without a pattern that are the same every time.
struct Scatter(u64);

impl Scatter {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    fn normal(&mut self) -> f64 {
        (-2.0 * (1.0 - self.next()).ln()).sqrt() * (std::f64::consts::TAU * self.next()).cos()
    }
}

type Cell = ([f64; 6], Lattice);

fn line(place: f64, tolerance: f64) -> Line {
    let (sine, cosine) = (0.5 * place).to_radians().sin_cos();
    Line {
        place,
        q: (2.0 * sine / WAVELENGTH).powi(2),
        slope: 8.0 * sine * cosine / WAVELENGTH.powi(2) * 0.5_f64.to_radians(),
        tolerance,
        weight: 1.0,
    }
}

/// Twenty lines with a scatter of 0.007°, `foreign` lines of something else among them. `missing`
/// is the share of the reflections that are not seen after so many lines.
fn lines(
    (cell, lattice): Cell,
    zero: f64,
    foreign: usize,
    seed: u64,
    missing: fn(usize) -> f64,
) -> Vec<Line> {
    let mut scatter = Scatter(seed);
    let mut all = Vec::new();
    for h in -9..=9 {
        for k in -9..=9 {
            for l in -9..=9 {
                if [h, k, l] != [0, 0, 0] && lattice.allows([h, k, l]) {
                    all.push(q(cell, [h, k, l]));
                }
            }
        }
    }
    all.sort_by(f64::total_cmp);
    all.dedup_by(|b, a| *b - *a < 1.0e-9);
    let mut found: Vec<[f64; 2]> = Vec::new();
    for q in all {
        if scatter.next() < missing(found.len()) {
            continue;
        }
        let place = 2.0 * (0.5 * WAVELENGTH * q.sqrt()).asin().to_degrees();
        let place = place + 0.007 * scatter.normal();
        match found.last_mut() {
            // Two that are not resolved are seen as one between them.
            Some(last) if place - last[0] < 0.06 => {
                *last = [0.5 * (last[0] + place), last[1].max(0.05)];
            }
            _ => found.push([place, TOLERANCE]),
        }
        if found.len() > 20 - foreign {
            found.pop();
            break;
        }
    }
    let (first, last) = (found[0][0], found[found.len() - 1][0]);
    for _ in 0..foreign {
        found.push([first + (last - first) * scatter.next(), TOLERANCE]);
    }
    found.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let found = found.iter();
    found
        .map(|[place, tolerance]| line(place + zero, *tolerance))
        .collect()
}

fn cells(system: System) -> [Cell; 2] {
    match system {
        System::Cubic => [
            ([8.32, 8.32, 8.32, 90.0, 90.0, 90.0], Lattice::F),
            ([11.46, 11.46, 11.46, 90.0, 90.0, 90.0], Lattice::I),
        ],
        System::Hexagonal => [
            ([12.14, 12.14, 7.10, 90.0, 90.0, 120.0], Lattice::P),
            ([6.30, 6.30, 8.84, 90.0, 90.0, 120.0], Lattice::P),
        ],
        System::Trigonal => [
            ([13.61, 13.61, 6.30, 90.0, 90.0, 120.0], Lattice::R),
            ([4.76, 4.76, 12.99, 90.0, 90.0, 120.0], Lattice::R),
        ],
        System::Tetragonal => [
            ([11.33, 11.33, 7.72, 90.0, 90.0, 90.0], Lattice::P),
            ([6.60, 6.60, 5.98, 90.0, 90.0, 90.0], Lattice::I),
        ],
        System::Orthorhombic => [
            ([8.48, 5.40, 6.96, 90.0, 90.0, 90.0], Lattice::P),
            ([7.03, 9.82, 10.97, 90.0, 90.0, 90.0], Lattice::C),
        ],
        System::Monoclinic => [
            ([10.81, 8.66, 7.71, 90.0, 102.98, 90.0], Lattice::P),
            ([12.10, 4.38, 9.09, 90.0, 113.43, 90.0], Lattice::C),
        ],
        System::Triclinic => [
            ([6.54, 9.38, 4.40, 81.5, 104.13, 76.02], Lattice::P),
            ([5.78, 9.31, 9.90, 104.74, 101.42, 103.43], Lattice::P),
        ],
    }
}

fn first(system: System, methods: &[Method], foreign: usize, zero: Option<f64>) {
    let shift = if zero == Some(0.0) { 0.0 } else { 0.05 };
    for (n, cell) in cells(system).into_iter().enumerate() {
        let lines = lines(cell, shift, foreign, 20 + n as u64, |_| 0.1);
        // Dichotomy alone takes minutes for all of the lower systems.
        let low = methods == [Method::Dichotomy] && system.size() > 2;
        let systems = if low {
            vec![system]
        } else {
            System::ALL.to_vec()
        };
        let options = Options {
            systems,
            methods: methods.to_vec(),
            impurities: foreign,
            zero,
            ..Options::default()
        };
        let found = index(&lines, &options, 2, &mut |_| {}, &|| false).unwrap();
        let best = found
            .first()
            .unwrap_or_else(|| panic!("nothing for {cell:?}"));
        assert!(
            same_lattice((best.cell, best.lattice), cell, 3.0e-3),
            "{cell:?}: {:?} {:?}, M {}",
            best.cell,
            best.lattice,
            best.m
        );
        assert!(
            (best.zero - shift).abs() < 0.02,
            "{cell:?}: zero {}",
            best.zero
        );
        assert!(best.explained + foreign >= lines.len());
        for method in methods {
            assert!(
                best.methods.contains(method),
                "{cell:?}: {:?}",
                best.methods
            );
        }
    }
}

macro_rules! systems {
    ($($name:ident: $system:ident,)*) => { $(
        mod $name {
            use super::*;

            #[test]
            fn is_found_by_both_methods() {
                first(System::$system, &[Method::Trial, Method::Dichotomy], 2, Some(0.1));
            }

            #[test]
            fn is_found_by_trial() {
                first(System::$system, &[Method::Trial], 2, Some(0.1));
            }
        }
    )* };
}

systems! {
    cubic: Cubic,
    hexagonal: Hexagonal,
    trigonal: Trigonal,
    tetragonal: Tetragonal,
    orthorhombic: Orthorhombic,
    monoclinic: Monoclinic,
    triclinic: Triclinic,
}

#[test]
fn dichotomy_alone_finds_the_higher_systems() {
    for system in System::ALL.into_iter().filter(|s| s.size() <= 2) {
        first(system, &[Method::Dichotomy], 2, Some(0.1));
    }
}

#[test]
fn dichotomy_alone_finds_an_orthorhombic_cell() {
    first(System::Orthorhombic, &[Method::Dichotomy], 0, Some(0.1));
}

#[test]
fn dichotomy_alone_finds_a_monoclinic_cell() {
    first(System::Monoclinic, &[Method::Dichotomy], 0, Some(0.0));
}

#[test]
fn dichotomy_alone_finds_a_triclinic_cell() {
    first(System::Triclinic, &[Method::Dichotomy], 0, Some(0.0));
}

#[test]
fn the_largest_volume_holds_where_most_of_the_later_lines_are_missing() {
    let few = |n| if n < 8 { 0.2 } else { 0.9 };
    for (n, cell) in cells(System::Monoclinic).into_iter().enumerate() {
        let lines = lines(cell, 0.0, 0, 40 + n as u64, few);
        let options = Options {
            systems: vec![System::Monoclinic],
            ..Options::default()
        };
        let found = index(&lines, &options, 2, &mut |_| {}, &|| false).unwrap();
        let best = found.first().expect("a cell is found");
        // So few lines do not tell that a cell is centred.
        let whole = 1.0 / q(cell.0, [1, 0, 0]).sqrt() * cell.0[1] * cell.0[2];
        assert!(
            (best.volume / whole - 1.0).abs() < 0.01,
            "{:?} for {cell:?}",
            best.cell
        );
    }
}

fn limited(limits: Limits) -> Options {
    Options {
        limits,
        ..Options::default()
    }
}

#[test]
fn only_cells_within_the_limits_are_told() {
    let known = cells(System::Orthorhombic)[0];
    let lines_of = lines(known, 0.0, 0, 20, |_| 0.1);
    // 4 units of 249.5 g/mol in 318.7 Å³ are 5.2 g/cm³.
    let content = |density| {
        Some(Content {
            weight: 249.5,
            density,
            within: Some(0.05),
        })
    };
    let around = Limits {
        volume: Some(300.0),
        longest: Some([5.5, 7.1, 8.6]),
        beta: None,
        content: content(5.2),
    };
    let short = Limits {
        longest: Some([5.5, 6.8, 8.6]),
        ..Limits::default()
    };
    let dense = Limits {
        content: content(5.4),
        ..Limits::default()
    };
    for method in Method::ALL {
        let found = |limits: &Limits| {
            let options = Options {
                methods: vec![method],
                systems: vec![System::Orthorhombic],
                ..limited(limits.clone())
            };
            index(&lines_of, &options, 2, &mut |_| {}, &|| false).unwrap()
        };
        let best = &found(&around)[0];
        assert!(same_lattice((best.cell, best.lattice), known, 3.0e-3));
        for cell in found(&short) {
            assert!(cell.cell[1] <= 6.8, "{method:?} {:?}", cell.cell);
        }
        for cell in found(&dense) {
            let units = cell.volume * 5.4 / (1.660_539 * 249.5);
            let off = (units - units.round()).abs() / units.round();
            assert!(off <= 0.05 / 5.4 + 1.0e-6, "{method:?} {units}");
        }
    }
}

#[test]
fn a_given_cell_is_refined_and_one_that_is_wrong_is_judged() {
    for system in System::ALL {
        for (n, known) in cells(system).into_iter().enumerate() {
            let lines = lines(known, 0.05, 2, 30 + n as u64, |_| 0.1);
            let mut near = known.0;
            let edges = if system == System::Cubic {
                1.003
            } else {
                1.002
            };
            near[..3].iter_mut().for_each(|edge| *edge *= edges);
            let wrong = [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];
            let both = refined(&lines, &[near, wrong], &Options::default()).unwrap();
            let own = both[0].as_ref().unwrap();
            assert!(
                same_lattice((own.cell, own.lattice), known, 3.0e-3),
                "{known:?} {:?} {:?}",
                own.cell,
                own.lattice
            );
            assert!(own.explained >= 18 && own.methods.is_empty(), "{known:?}");
            assert!((own.zero - 0.05).abs() < 0.02, "{}", own.zero);
            let other = both[1].as_ref();
            assert!(other.is_none_or(|cell| cell.rank < own.rank), "{known:?}");
        }
    }
    let lines = lines(cells(System::Cubic)[0], 0.0, 0, 1, |_| 0.1);
    let flat = [5.0, 5.0, 5.0, 30.0, 30.0, 90.0];
    assert!(refined(&lines, &[flat], &Options::default()).is_err());
}

#[test]
fn zones_find_the_cell() {
    for system in [System::Orthorhombic, System::Monoclinic, System::Triclinic] {
        for (n, known) in cells(system).into_iter().enumerate() {
            let lines = lines(known, 0.0, 2, 50 + n as u64, |_| 0.1);
            let options = Options {
                methods: vec![Method::Zones],
                systems: vec![system],
                impurities: 3,
                ..Options::default()
            };
            let found = index(&lines, &options, 4, &mut |_| {}, &|| false).unwrap();
            let own = |cell: &Told| same_lattice((cell.cell, cell.lattice), known, 3.0e-3);
            assert!(
                found.first().is_some_and(own),
                "{known:?} {:?}",
                found.first()
            );
        }
    }
}

#[test]
fn a_short_axis_puts_the_first_lines_in_one_zone() {
    let known = ([14.2, 5.2, 17.3, 90.0, 101.0, 90.0], Lattice::P);
    let all = lines(known, 0.0, 0, 3, |_| 0.0);
    let found = zones(&all, &Options::default(), 2).unwrap();
    let first = found.iter().find(|zone| zone.holds_the_first()).unwrap();
    let [one, two, angle] = first.mesh();
    let beta = 101.0f64.to_radians().sin();
    assert!((one - 17.3 * beta).abs() < 0.02 && (two - 14.2 * beta).abs() < 0.02);
    assert!((angle - 79.0).abs() < 0.2, "{angle}");
    let options = |own: Known| Options {
        methods: vec![Method::Zones],
        systems: vec![System::Monoclinic],
        zones: own,
        ..Options::default()
    };
    let search = |own| index(&all, &options(own), 4, &mut |_| {}, &|| false);
    let is = |cell: &Told| same_lattice((cell.cell, cell.lattice), known, 3.0e-3);
    let place = |hkl: [i32; 3]| {
        let own = q(known.0, hkl);
        let off = |line: &&Line| (line.q - own).abs();
        let near = all.iter().min_by(|a, b| off(a).total_cmp(&off(b)));
        near.unwrap().place
    };
    for own in [
        Known::default(),
        Known {
            zones: vec![[one, two, angle]],
            pairs: Vec::new(),
        },
        Known {
            zones: Vec::new(),
            pairs: vec![[place([1, 0, 0]), place([0, 0, 1])]],
        },
    ] {
        assert!(is(&search(own.clone()).unwrap()[0]), "{own:?}");
    }
    let flat = Known {
        zones: vec![[5.0, 6.0, 180.0]],
        pairs: Vec::new(),
    };
    assert!(search(flat).is_err());
    let one = place([1, 0, 0]);
    for far in [one + 1.0e-4, 170.0] {
        let own = Known {
            zones: Vec::new(),
            pairs: vec![[one, far]],
        };
        assert!(zones(&all, &options(own.clone()), 2).is_err(), "{far}");
        assert!(search(own).is_err(), "{far}");
    }
}

#[test]
fn the_angle_of_a_monoclinic_cell_is_limited() {
    let known = cells(System::Monoclinic)[0];
    let lines = lines(known, 0.0, 0, 20, |_| 0.1);
    for (beta, holds) in [([100.0, 105.0], true), ([90.0, 100.0], false)] {
        let options = Options {
            systems: vec![System::Monoclinic],
            methods: vec![Method::Trial],
            ..limited(Limits {
                beta: Some(beta),
                ..Limits::default()
            })
        };
        let found = index(&lines, &options, 2, &mut |_| {}, &|| false).unwrap();
        let known =
            |cell: &braggfit_index::Cell| same_lattice((cell.cell, cell.lattice), known, 3.0e-3);
        assert_eq!(found.iter().any(known), holds);
        assert!(
            found
                .iter()
                .all(|c| (beta[0]..=beta[1]).contains(&c.cell[4]))
        );
    }
}

#[test]
fn a_search_is_told_of_and_stops() {
    use std::sync::atomic::{AtomicBool, Ordering};
    let lines = lines(cells(System::Triclinic)[1], 0.05, 2, 21, |_| 0.1);
    let stop = AtomicBool::new(false);
    let mut stages = Vec::new();
    let mut stopped = None;
    let mut told = |stage: braggfit_index::Stage| {
        stages.push(stage);
        if stage.system == System::Orthorhombic {
            stop.store(true, Ordering::Relaxed);
            stopped = Some(std::time::Instant::now());
        }
    };
    index(&lines, &Options::default(), 2, &mut told, &|| {
        stop.load(Ordering::Relaxed)
    })
    .unwrap();
    assert_eq!(stages.last().unwrap().system, System::Orthorhombic);
    assert_eq!(stages[0].impurities, 0);
    assert!(stopped.unwrap().elapsed().as_secs() < 20);
}

#[test]
fn lines_at_spacings_next_to_nothing_end_a_search() {
    let lines: Vec<Line> = (1..=20)
        .map(|n| Line {
            q: f64::from(n) * 1.0e250,
            tolerance: 1.0e246,
            ..line(f64::from(n), TOLERANCE)
        })
        .collect();
    let options = Options {
        methods: vec![Method::Dichotomy],
        systems: vec![System::Orthorhombic],
        volume: Some(100.0),
        ..Options::default()
    };
    let found = index(&lines, &options, 1, &mut |_| {}, &|| false).unwrap();
    assert!(found.is_empty(), "{found:?}");
}

#[test]
fn what_makes_no_sense_is_refused_in_words() {
    let lines = lines(cells(System::Cubic)[0], 0.0, 0, 1, |_| 0.1);
    let refused = |lines: &[Line], options: Options| {
        let answer = index(lines, &options, 1, &mut |_| {}, &|| false);
        let IndexError(text) = answer.unwrap_err();
        text
    };
    let usual = Options::default;
    assert!(refused(&lines[..4], usual()).contains("five lines"));
    for options in [
        Options {
            methods: vec![],
            ..usual()
        },
        Options {
            systems: vec![],
            ..usual()
        },
        Options {
            methods: vec![Method::Zones],
            systems: vec![System::Cubic, System::Hexagonal],
            ..usual()
        },
        Options {
            lines: 3,
            ..usual()
        },
        Options {
            impurities: 16,
            ..usual()
        },
        Options {
            zero: Some(-1.0),
            ..usual()
        },
        Options {
            volume: Some(0.0),
            ..usual()
        },
        Options {
            merit: f64::NAN,
            ..usual()
        },
        limited(Limits {
            volume: Some(f64::NAN),
            ..Limits::default()
        }),
        limited(Limits {
            longest: Some([10.0, 0.0, 10.0]),
            ..Limits::default()
        }),
        limited(Limits {
            beta: Some([80.0, 100.0]),
            ..Limits::default()
        }),
        limited(Limits {
            content: Some(Content {
                weight: 100.0,
                density: 0.0,
                within: None,
            }),
            ..Limits::default()
        }),
        Options {
            volume: Some(400.0),
            ..limited(Limits {
                volume: Some(500.0),
                ..Limits::default()
            })
        },
    ] {
        assert!(refused(&lines, options).len() > 20);
    }
    let mut wrong = lines.clone();
    wrong[3].tolerance = 0.0;
    assert!(refused(&wrong, usual()).contains("tolerance"));
}

#[test]
fn the_rank_tells_cells_by_chance_with_many_lines_left_over() {
    let mut scatter = Scatter(5);
    let mut places: Vec<f64> = (0..20).map(|_| 15.0 + 45.0 * scatter.next()).collect();
    places.sort_by(f64::total_cmp);
    let random: Vec<Line> = places.iter().map(|at| line(*at, TOLERANCE)).collect();
    let options = Options {
        systems: System::ALL.into_iter().filter(|s| s.size() <= 2).collect(),
        methods: vec![Method::Trial],
        impurities: 10,
        ..Options::default()
    };
    let by_chance = index(&random, &options, 2, &mut |_| {}, &|| false).unwrap();
    assert!(by_chance.iter().any(|cell| cell.m > 20.0));
    assert!(by_chance[0].rank < 1.0, "{}", by_chance[0].rank);

    let cell = cells(System::Cubic)[0];
    let half = lines(cell, 0.0, 10, 3, |_| 0.1);
    let best = &index(&half, &options, 2, &mut |_| {}, &|| false).unwrap()[0];
    assert!(same_lattice((best.cell, best.lattice), cell, 3.0e-3));
    assert!(best.rank > 5.0, "{}", best.rank);
}

#[test]
fn more_lines_may_be_left_over_than_a_word_has_bits() {
    let cell = cells(System::Cubic)[0];
    let mut all = lines(cell, 0.0, 6, 3, |_| 0.1);
    let mut scatter = Scatter(9);
    let end = all[all.len() - 1].place;
    all.extend((0..20).map(|_| line(20.0 + (end - 20.0) * scatter.next(), TOLERANCE)));
    all.sort_by(|a, b| a.q.total_cmp(&b.q));
    let options = Options {
        systems: vec![System::Cubic],
        methods: vec![Method::Trial],
        lines: 40,
        impurities: 34,
        ..Options::default()
    };
    let best = &index(&all, &options, 2, &mut |_| {}, &|| false).unwrap()[0];
    assert!(
        same_lattice((best.cell, best.lattice), cell, 3.0e-3),
        "{:?}",
        best.cell
    );
}

/// Reflections of a cell that its strong atoms make all but alone.
fn strong(share: f64) -> Vec<Line> {
    let cell = cells(System::Orthorhombic)[0].0;
    let mut scatter = Scatter(11);
    let mut all = Vec::new();
    for h in 0..=6 {
        for k in 0..=6 {
            for l in 0..=6 {
                if [h, k, l] != [0, 0, 0] && (k + l) % 2 == 0 {
                    all.push(q(cell, [h, k, l]));
                }
            }
        }
    }
    all.sort_by(f64::total_cmp);
    let seen = all.into_iter().filter(|_| scatter.next() < share);
    let place = |q: f64| 2.0 * (0.5 * WAVELENGTH * q.sqrt()).asin().to_degrees();
    seen.take(12).map(|q| line(place(q), TOLERANCE)).collect()
}

#[test]
fn few_lines_make_no_centring() {
    let options = Options {
        systems: vec![System::Orthorhombic],
        methods: vec![Method::Trial],
        impurities: 0,
        zero: Some(0.0),
        ..Options::default()
    };
    for (share, primitive) in [(1.0, false), (0.3, true)] {
        let found = index(&strong(share), &options, 2, &mut |_| {}, &|| false).unwrap();
        let best = &found[0];
        let said = (best.cell, best.lattice, best.rank);
        assert_eq!(best.lattice == Lattice::P, primitive, "{share}: {said:?}");
    }
}

/// The cells of eight threads of which the first of every stage is held back, so that another one
/// is always the first to find something.
fn with_the_first_thread_late(lines: &[Line], options: &Options) -> Vec<Told> {
    let own = std::thread::current().id();
    let is_first = AtomicBool::new(false);
    let stop = || {
        if std::thread::current().id() != own && is_first.swap(false, Ordering::Relaxed) {
            std::thread::sleep(Duration::from_millis(500));
        }
        false
    };
    let mut told = |_| is_first.store(true, Ordering::Relaxed);
    index(lines, options, 8, &mut told, &stop).unwrap()
}

#[test]
fn the_cells_do_not_depend_on_the_threads() {
    let short = ([14.2, 3.1, 17.3, 90.0, 101.0, 90.0], Lattice::P);
    let [primitive, _] = cells(System::Monoclinic);
    let [_, tetragonal] = cells(System::Cubic);
    for (cell, method, system) in [
        (short, Method::Zones, System::Monoclinic),
        (primitive, Method::Zones, System::Monoclinic),
        (primitive, Method::Trial, System::Monoclinic),
        (tetragonal, Method::Dichotomy, System::Orthorhombic),
    ] {
        let lines = lines(cell, 0.0, 0, 3, |_| 0.0);
        let options = Options {
            methods: vec![method],
            systems: vec![system],
            impurities: 0,
            ..Options::default()
        };
        let alone = index(&lines, &options, 1, &mut |_| {}, &|| false).unwrap();
        let late = with_the_first_thread_late(&lines, &options);
        assert!(!alone.is_empty(), "{cell:?} {method:?}");
        assert_eq!(late, alone, "{cell:?} {method:?}");
    }
}
