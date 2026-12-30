//! Propagation vectors from lines that were calculated with one.

use std::collections::HashSet;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Condvar, Mutex};
use std::time::Duration;

use braggfit::index::Line;
use braggfit::index::wave::{Basic, Kind, Options, Solution, search};

const ONE: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
const FOUR: [[i32; 3]; 3] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
const TWO: [[i32; 3]; 3] = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]];
const THREE: [[i32; 3]; 3] = [[0, 0, 1], [1, 0, 0], [0, 1, 0]];

fn tetragonal() -> Basic {
    Basic {
        cell: [5.1, 5.1, 7.3, 90.0, 90.0, 90.0],
        primitive: ONE,
        rotations: vec![FOUR, TWO],
    }
}

/// The first `count` satellites ±k of a right-angled cell, in °2θ at 2.4 Å, each off by up to
/// `off`, seen with 0.03°.
fn lines(basic: &Basic, k: [f64; 3], count: usize, off: f64) -> Vec<Line> {
    let allowed = |hkl: [i32; 3]| {
        basic.primitive.iter().all(|t| {
            let n: f64 = (0..3).map(|i| f64::from(hkl[i]) * t[i]).sum();
            (n - n.round()).abs() < 1.0e-9
        })
    };
    let mut all: Vec<f64> = Vec::new();
    for n in 0..9_i32.pow(3) {
        let hkl = [n / 81 - 4, n / 9 % 9 - 4, n % 9 - 4];
        if allowed(hkl) {
            let part = |i: usize| (f64::from(hkl[i]) + k[i]) / basic.cell[i];
            all.push((0..3).map(|i| part(i).powi(2)).sum());
        }
    }
    all.sort_by(f64::total_cmp);
    all.dedup_by(|a, b| (*a - *b).abs() < 1.0e-4);
    let made = all.into_iter().filter(|q| *q > 1.0e-6).take(count);
    made.enumerate()
        .map(|(n, q)| {
            let wave = 2.4_f64;
            let seen = 2.0 * (0.5 * wave * q.sqrt()).asin().to_degrees();
            let place = seen + off * (2.399 * (n as f64 + 1.0)).sin();
            let half = (0.5 * place).to_radians();
            Line {
                place,
                q: (2.0 * half.sin() / wave).powi(2),
                slope: 4.0 / wave.powi(2) * (2.0 * half).sin() * 1.0_f64.to_radians(),
                tolerance: 0.03,
                weight: 1.0,
            }
        })
        .collect()
}

fn found(basic: &Basic, lines: &[Line], options: &Options) -> Vec<Solution> {
    search(basic, lines, options, 4, &|_| {}, &|| false).unwrap()
}

fn is_near(k: [f64; 3], known: [f64; 3], off: f64) -> bool {
    k.iter().zip(known).all(|(a, b)| (a - b).abs() <= off)
}

#[test]
fn a_special_point_is_found_and_the_first() {
    let basic = tetragonal();
    let own = found(
        &basic,
        &lines(&basic, [0.5, 0.5, 0.0], 8, 0.01),
        &Options::default(),
    );
    let best = &own[0];
    assert!(
        is_near(best.waves[0].k, [0.5, 0.5, 0.0], 1.0e-9),
        "{best:?}"
    );
    assert_eq!((best.waves[0].kind, best.explained), (Kind::Point, 8));
    assert_eq!(best.waves[0].form, "(1/2, 1/2, 0)");
    assert_eq!(best.waves[0].letter.as_deref(), Some("M"));
    assert!(best.waves[0].esd.is_none() && best.rank > 5.0, "{best:?}");
    assert!(
        best.lines
            .iter()
            .all(|line| line.of.unwrap().difference.abs() < 0.011)
    );
}

#[test]
fn a_vector_on_a_line_is_refined() {
    let basic = tetragonal();
    let k = [0.0, 0.0, 0.2873];
    let own = found(&basic, &lines(&basic, k, 10, 0.01), &Options::default());
    let best = &own[0].waves[0];
    let esd = best.esd.unwrap();
    assert!(is_near(best.k, k, 4.0 * esd[2]), "{:?}", own[0]);
    assert!(esd[0] == 0.0 && esd[2] > 0.0 && esd[2] < 2.0e-3, "{esd:?}");
    assert_eq!((best.kind, best.form.as_str()), (Kind::Line, "(0, 0, u)"));
    assert_eq!(best.letter.as_deref(), Some("Λ"));
    assert!(own.get(1).is_none_or(|next| next.rank < own[0].rank - 2.0));
}

#[test]
fn vectors_in_planes_and_in_general_are_found() {
    let basic = tetragonal();
    for (k, kind) in [
        ([0.137, 0.291, 0.0], Kind::Plane),
        ([0.137, 0.291, 0.223], Kind::General),
    ] {
        let own = found(&basic, &lines(&basic, k, 16, 0.006), &Options::default());
        let best = &own[0].waves[0];
        let folded = [
            best.k[0].min(best.k[1]),
            best.k[0].max(best.k[1]),
            best.k[2],
        ];
        assert!(is_near(folded, k, 0.004), "{:?}", own[0]);
        assert_eq!(best.kind, kind);
    }
}

#[test]
fn a_centred_lattice_and_a_cubic_one_have_their_own_zones() {
    let mut basic = tetragonal();
    basic.primitive = [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]];
    let own = found(
        &basic,
        &lines(&basic, [0.0, 0.0, 1.0], 8, 0.005),
        &Options::default(),
    );
    assert_eq!(own[0].waves[0].kind, Kind::Point, "{:?}", own[0]);
    assert!(
        is_near(own[0].waves[0].k, [0.0, 0.0, 1.0], 1.0e-9),
        "{:?}",
        own[0]
    );

    let cubic = Basic {
        cell: [6.2, 6.2, 6.2, 90.0, 90.0, 90.0],
        primitive: ONE,
        rotations: vec![FOUR, THREE],
    };
    let k = [0.1731, 0.1731, 0.1731];
    let own = found(&cubic, &lines(&cubic, k, 12, 0.005), &Options::default());
    let best = &own[0].waves[0];
    assert!(is_near(best.k, k, 0.003), "{:?}", own[0]);
    assert_eq!((best.kind, best.form.as_str()), (Kind::Line, "(u, u, u)"));
    assert_eq!(best.letter.as_deref(), Some("Λ"));
}

#[test]
fn two_vectors_are_told_apart() {
    let basic = tetragonal();
    let mut all = lines(&basic, [0.5, 0.5, 0.0], 6, 0.005);
    all.extend(lines(&basic, [0.0, 0.0, 0.2873], 8, 0.005));
    let options = Options {
        two: Some(true),
        ..Options::default()
    };
    let own = found(&basic, &all, &options);
    let best = &own[0];
    assert_eq!(best.waves.len(), 2, "{best:?}");
    assert!(
        is_near(best.waves[0].k, [0.5, 0.5, 0.0], 1.0e-9),
        "{best:?}"
    );
    assert!(
        is_near(best.waves[1].k, [0.0, 0.0, 0.2873], 0.003),
        "{best:?}"
    );
    assert!(best.explained >= all.len() - 1);
}

#[test]
fn the_smallest_set_of_points_is_the_answer() {
    let basic = tetragonal();
    let points = [[0.5, 0.5, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.5]];
    let options = Options {
        points: Some(100.0),
        ..Options::default()
    };
    for count in 1..=3 {
        let all: Vec<Line> = (points[..count].iter())
            .flat_map(|k| lines(&basic, *k, 6, 0.005))
            .collect();
        let own = found(&basic, &all, &options);
        let best = &own[0];
        let letters = best.waves.iter().map(|own| own.letter.as_deref().unwrap());
        let mut letters: Vec<&str> = letters.collect();
        letters.sort_unstable();
        assert_eq!(
            letters,
            [&["M"][..], &["M", "X"], &["M", "X", "Z"]][count - 1]
        );
        assert!(own.iter().all(|own| own.waves.len() == count));
        for (n, line) in best.lines.iter().enumerate() {
            let k = best.waves[line.of.unwrap().wave].k;
            let right = points[n / 6];
            let near = |k: [f64; 3]| is_near(k, right, 1.0e-9);
            assert!(near(k) || near([k[1], k[0], k[2]]), "{line:?} of {k:?}");
        }
    }

    // A vector on a line is no set of points: the whole search follows.
    let line = lines(&basic, [0.0, 0.0, 0.2873], 10, 0.005);
    let own = found(&basic, &line, &options);
    assert_eq!(own[0].waves[0].kind, Kind::Line);
}

#[test]
fn a_line_of_something_else_does_not_hide_the_vector() {
    let basic = tetragonal();
    let k = [0.0, 0.0, 0.2873];
    let mut all = lines(&basic, k, 10, 0.005);
    let mut stray = all[4];
    stray.place += 0.9;
    stray.q += 0.9 * stray.slope;
    all.push(stray);
    let own = found(&basic, &all, &Options::default());
    assert!(is_near(own[0].waves[0].k, k, 0.003), "{:?}", own[0]);
}

#[test]
fn what_makes_no_search_is_refused() {
    let basic = tetragonal();
    let no = |basic: &Basic, lines: &[Line], options: &Options| {
        search(basic, lines, options, 1, &|_| {}, &|| false)
            .unwrap_err()
            .to_string()
    };
    let seen = lines(&basic, [0.5, 0.5, 0.0], 4, 0.0);
    assert!(no(&basic, &[], &Options::default()).contains("there are 0"));
    let orders = Options {
        orders: 0,
        ..Options::default()
    };
    assert!(no(&basic, &seen, &orders).contains("orders"));
    let mut other = basic.clone();
    other.cell[1] = 5.4;
    assert!(no(&other, &seen, &Options::default()).contains("symmetry of the group"));
}

/// Even numbers from 0 to 1.
fn dice(seed: u64) -> impl FnMut() -> f64 {
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    }
}

#[test]
fn vectors_of_any_kind_are_found_and_lines_of_chance_give_none_that_is_sure() {
    let basic = tetragonal();
    let mut next = dice(7);
    let mut missed = Vec::new();
    for n in 0..40 {
        let [a, b, c] = [next(), next(), next()].map(|x| 0.05 + 0.4 * x);
        let k = [[0.0, 0.0, c], [a, a, 0.0], [a, b, 0.0], [a, b, c]][n % 4];
        let own = found(&basic, &lines(&basic, k, 15, 0.008), &Options::default());
        let near = own.first().is_some_and(|own| {
            let [x, y, z] = own.waves[0].k;
            let same = |x, y| is_near([x, y, z], k, 0.006);
            own.rank > 3.0 && (same(x, y) || same(y, x))
        });
        if !near {
            missed.push((k, own.into_iter().next().map(|own| (own.waves, own.rank))));
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");

    let mut ranks: Vec<f64> = Vec::new();
    for _ in 0..60 {
        let mut chance = lines(&basic, [0.1, 0.2, 0.3], 5, 0.0);
        for line in &mut chance {
            let by = 3.0 * (next() - 0.5);
            line.place += by;
            line.q += by * line.slope;
        }
        let own = found(&basic, &chance, &Options::default());
        ranks.push(own.first().map_or(f64::NEG_INFINITY, |own| own.rank));
    }
    ranks.sort_by(f64::total_cmp);
    println!("{ranks:.1?}");
    assert!(ranks[57] < 3.0, "{ranks:.1?}");
}

#[test]
fn vectors_that_the_lines_do_not_tell_apart_are_named_with_the_first() {
    // Right angles that the group does not ask for.
    let basic = Basic {
        cell: [8.1, 9.7, 12.3, 90.0, 90.0, 90.0],
        primitive: ONE,
        rotations: Vec::new(),
    };
    let k = [0.137, 0.291, 0.223];
    let own = found(&basic, &lines(&basic, k, 16, 0.006), &Options::default());
    let best = &own[0];
    assert!(is_near(best.waves[0].k.map(f64::abs), k, 0.003), "{best:?}");
    assert_eq!(best.alike.len(), 3, "{best:?}");
}

#[test]
fn harmonics_count_as_satellites() {
    let basic = tetragonal();
    let k = [0.0, 0.0, 0.2113];
    let mut all = lines(&basic, k, 8, 0.005);
    all.extend(lines(&basic, k.map(|x| 3.0 * x), 5, 0.005));
    let options = Options {
        orders: 3,
        ..Options::default()
    };
    let own = found(&basic, &all, &options);
    assert!(is_near(own[0].waves[0].k, k, 0.002), "{:?}", own[0]);
    let third = own[0]
        .lines
        .iter()
        .filter(|line| line.of.is_some_and(|of| of.order == 3));
    assert!(third.count() >= 4, "{:?}", own[0]);
}

#[test]
fn the_vectors_do_not_depend_on_the_threads() {
    // Four vectors agree equally well.
    let basic = Basic {
        cell: [8.1, 9.7, 12.3, 90.0, 90.0, 90.0],
        primitive: ONE,
        rotations: Vec::new(),
    };
    let lines = lines(&basic, [0.137, 0.291, 0.223], 16, 0.006);
    let options = Options::default();
    let alone = search(&basic, &lines, &options, 1, &|_| {}, &|| false).unwrap();
    let seen = Mutex::new(HashSet::new());
    // Every other thread is held back.
    let stop = || {
        let late = {
            let mut seen = seen.lock().unwrap();
            seen.insert(std::thread::current().id()) && seen.len() % 2 == 1
        };
        if late {
            std::thread::sleep(Duration::from_millis(100));
        }
        false
    };
    let late = search(&basic, &lines, &options, 8, &|_| {}, &stop).unwrap();
    assert_eq!(format!("{late:?}"), format!("{alone:?}"));
}

#[test]
fn no_more_threads_than_processors_look_for_a_vector() {
    let processors = std::thread::available_parallelism().map_or(1, usize::from);
    let basic = Basic {
        cell: [8.1, 9.7, 12.3, 90.0, 90.0, 90.0],
        primitive: ONE,
        rotations: Vec::new(),
    };
    let lines = lines(&basic, [0.137, 0.291, 0.223], 16, 0.006);
    let (seen, more) = (Mutex::new(HashSet::new()), Condvar::new());
    let (caller, waited) = (std::thread::current().id(), AtomicBool::new(false));
    // The other threads wait until one more than allowed had time to come.
    let stop = || {
        let own = std::thread::current().id();
        let mut all = seen.lock().unwrap();
        all.insert(own);
        more.notify_all();
        if own != caller && !waited.load(Ordering::Relaxed) {
            let few = |all: &mut HashSet<_>| all.len() <= processors;
            drop(more.wait_timeout_while(all, Duration::from_millis(500), few));
            waited.store(true, Ordering::Relaxed);
        }
        waited.load(Ordering::Relaxed)
    };
    let asked = 4 * processors;
    search(&basic, &lines, &Options::default(), asked, &|_| {}, &stop).unwrap();
    assert!(seen.into_inner().unwrap().len() <= processors);
}
