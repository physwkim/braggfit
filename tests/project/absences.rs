//! The space groups that extracted intensities allow.

use braggfit::project::absences::{Absences, Judge, Reflection, absences, parse};
use braggfit::project::index::{Lattice, System};

const CELL: [f64; 3] = [5.40, 6.96, 8.48];

/// Of an orthorhombic cell at 1 Å, the forbidden ones without intensity.
fn list(allowed: impl Fn([i32; 3]) -> bool) -> Vec<Reflection> {
    let mut list = Vec::new();
    for h in 0..5 {
        for k in 0..5 {
            for l in 0..6 {
                let hkl = [h, k, l];
                let q = |i: usize| (f64::from(hkl[i]) / CELL[i]).powi(2);
                let half = 0.5 * (q(0) + q(1) + q(2)).sqrt();
                if half == 0.0 || half > 0.3 {
                    continue;
                }
                list.push(Reflection {
                    hkl,
                    intensity: if allowed(hkl) { 100.0 } else { 0.1 },
                    esd: Some(1.0),
                    place: 2.0 * half.asin().to_degrees(),
                    width: 0.02,
                });
            }
        }
    }
    list
}

fn pbnm([h, k, l]: [i32; 3]) -> bool {
    (h != 0 || k % 2 == 0) && (k != 0 || (h + l) % 2 == 0)
}

fn found(list: &[Reflection]) -> Absences {
    absences(System::Orthorhombic, list, &Judge::default()).unwrap()
}

fn best(found: &Absences) -> Vec<&str> {
    let best = &found.candidates[0];
    assert_eq!(best.against, []);
    best.groups.iter().map(|own| &*own.symbol).collect()
}

#[test]
fn the_groups_with_the_same_absences_come_first() {
    let found = found(&list(pbnm));
    assert_eq!(best(&found), ["P b n m", "P b n 21"]);
    let possible = found.candidates.iter().filter(|own| own.against.is_empty());
    let symbols: Vec<_> = possible.flat_map(|own| &own.groups).collect();
    assert!(symbols.iter().any(|own| own.symbol == "P m m m"));
    assert!(symbols.iter().all(|own| own.symbol != "I m m m"));
}

#[test]
fn one_reflection_against_a_group_is_named() {
    let mut list = list(pbnm);
    let own = list.iter_mut().find(|own| own.hkl == [0, 1, 1]).unwrap();
    own.intensity = 10.0;
    let found = found(&list);
    let mut against = found
        .candidates
        .iter()
        .filter(|own| !own.against.is_empty());
    let pbnm = against.find(|own| own.groups.iter().any(|own| own.symbol == "P b n m"));
    let against = &pbnm.unwrap().against;
    assert_eq!(against.len(), 1);
    assert_eq!(against[0].hkls, [[0, 1, 1]]);
    assert!(against[0].over_sigma.unwrap() > 3.0);
}

#[test]
fn a_weak_reflection_counts_above_the_given_sigmas() {
    let mut list = list(pbnm);
    let own = list.iter_mut().find(|own| own.hkl == [0, 1, 1]).unwrap();
    own.intensity = 4.0;
    let by = |sigmas| {
        let judge = Judge {
            sigmas,
            ..Judge::default()
        };
        absences(System::Orthorhombic, &list, &judge).unwrap()
    };
    assert_ne!(best(&by(3.0)), ["P b n m", "P b n 21"]);
    assert_eq!(best(&by(5.0)), ["P b n m", "P b n 21"]);
    assert_eq!(by(3.0).seen, by(5.0).seen + 1);
}

#[test]
fn a_reflection_that_overlaps_with_an_allowed_one_refutes_nothing() {
    let mut list = list(pbnm);
    let own = list.iter_mut().find(|own| own.hkl == [0, 1, 1]).unwrap();
    own.intensity = 10.0;
    let beside = Reflection {
        hkl: [2, 2, 2],
        place: own.place + 0.01,
        ..*own
    };
    list.push(beside);
    assert_eq!(best(&found(&list)), ["P b n m", "P b n 21"]);
    let apart = Judge {
        apart: 0.0,
        ..Judge::default()
    };
    let apart = absences(System::Orthorhombic, &list, &apart).unwrap();
    assert_ne!(best(&apart), ["P b n m", "P b n 21"]);
}

/// The fit had only the reflections of the lattice, so that it cannot tell a primitive one.
#[test]
fn a_centred_list_is_judged_within_its_lattice() {
    let mut list = list(|_| true);
    list.retain(|own| Lattice::I.allows(own.hkl));
    let found = found(&list);
    assert_eq!(found.lattice, Lattice::I);
    let groups = found.candidates.iter().flat_map(|own| &own.groups);
    let symbols: Vec<_> = groups.map(|own| &*own.symbol).collect();
    assert!(symbols.contains(&"I m m m"));
    assert!(
        symbols.iter().all(|own| own.starts_with('I')),
        "{symbols:?}"
    );
}

#[test]
fn a_rhombohedral_lattice_is_found_on_hexagonal_axes() {
    let mut list = list(|hkl| Lattice::R.allows(hkl));
    list.retain(|own| own.hkl[0] >= own.hkl[1]);
    let found = absences(System::Trigonal, &list, &Judge::default()).unwrap();
    assert_eq!(found.lattice, Lattice::P);
    let first = &found.candidates[0].groups;
    assert!(
        first.iter().all(|own| own.symbol.starts_with('R')),
        "{first:?}"
    );
}

#[test]
fn what_is_not_a_judgement_is_refused() {
    let list = list(pbnm);
    let refused = |judge| absences(System::Orthorhombic, &list, &judge).unwrap_err();
    let far = refused(Judge {
        range: [150.0, 160.0],
        ..Judge::default()
    });
    assert!(far.contains("range"), "{far}");
    let all = refused(Judge {
        seen: 100.0,
        ..Judge::default()
    });
    assert!(all.contains("100 %"), "{all}");
    let below = refused(Judge {
        sigmas: -1.0,
        ..Judge::default()
    });
    assert!(below.contains('σ'), "{below}");
}

#[test]
fn a_list_of_profile_matching_is_read() {
    let text = "Pattern of something\n  h k l mult I sigma 2theta fwhm\n\
                1 0 0 2 100.0 2.0 10.5 0.1\n -1 1 0 2 5.0 0.0 12.5 0.1\n\n";
    let list = parse(text).unwrap();
    assert_eq!(list.len(), 2);
    assert_eq!(list[1].hkl, [-1, 1, 0]);
    assert_eq!((list[0].esd, list[1].esd), (Some(2.0), None));
    let broken = parse(&format!("{text}1 1 0 2 x 1 1 1")).unwrap_err();
    assert_eq!(broken, "line 6: x is no number");
    assert!(parse("1 2 3").is_err());
}
