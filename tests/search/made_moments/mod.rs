//! What the searches for moments take from the made phase.

use std::sync::Arc;

use braggfit::engine::{
    Component, IntensityList, ListKind, MagneticDomain, MagneticDomains, Params, Setup, TermSpec,
    calculate,
};
use braggfit::io::Pattern;
use braggfit::search::ProfilePoint;
use phasesmith_crystallography::UnitCell;

use crate::made::{atom, in_the_cell, known, setup};

/// A cycloid.
pub fn turning() -> Setup {
    let atoms = vec![
        atom("one", "x,y,z", [2.3, 0.0, 0.0], [0.0, 1.4, 0.0]),
        atom("two", "-x,-y,-z", [0.0, 0.0, 1.7], [0.0; 3]),
    ];
    setup([0.5, 0.0, 0.31], atoms)
}

pub const ABOUT_B: [[i32; 3]; 3] = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]];

/// The domains after the first, by the turns of the moments of the first.
pub fn with_domains(mut setup: Setup, turns: &[[[i32; 3]; 3]]) -> Setup {
    let one = |&rotation| MagneticDomain {
        amplitudes: 0,
        rotation,
        turns_atoms: false,
        conjugate: false,
    };
    let all: Vec<MagneticDomain> = turns.iter().map(one).collect();
    let term = MagneticDomains::new(0, &setup.phases[0], &all).unwrap();
    setup.terms.push(Arc::new(term));
    setup
}

/// Where a rotation about b keeps the cell.
pub fn right_angled() -> Setup {
    let mut setup = in_the_cell();
    let own = &mut setup.phases[0];
    let ([a, b, c, ..], sites) = (own.cell(), own.sites());
    own.restore([a, b, c, 90.0, 90.0, 90.0], &sites).unwrap();
    setup
}

/// A list of the reflections of a powder, and points of a profile over them with two peaks each.
pub fn over_a_list() -> (Setup, Params, Vec<ProfilePoint>) {
    let mut setup = in_the_cell();
    let hkls: Vec<[i32; 3]> = (0..=2)
        .flat_map(|h| (-2..=2).flat_map(move |k| (1..=3).map(move |l| [h, k, l])))
        .collect();
    let one = |&hkl: &[i32; 3]| Component {
        hkl,
        multiplicity: Some(2),
        ..Component::default()
    };
    let count = hkls.len();
    setup.data = Arc::new(Pattern {
        two_theta: (1..=count).map(|n| n as f64).collect(),
        intensity: vec![1.0; count],
        sigma: Some(vec![1.0; count]),
    });
    setup.background_terms = 0;
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Powder,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(hkls.iter().map(|hkl| vec![one(hkl)]).collect()),
    });
    setup.terms = vec![list.build(&setup.phases).unwrap()];
    let mut values = known(&setup);
    values.get_mut("A/scale").unwrap().value = 3.0;
    let areas = calculate(&setup, &values).unwrap().calculated;

    let wavelength = setup.lines[0].wavelength;
    let [a, b, c, alpha, beta, gamma] = setup.phases[0].cell();
    let cell = UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    };
    let cell = cell.geometry().unwrap();
    let factor = |hkl: &[i32; 3]| {
        let sine = 0.5 * wavelength * cell.q_squared(*hkl).sqrt();
        1.0 / (sine * sine * (1.0 - sine * sine).sqrt())
    };
    // Each point has two peaks, a quarter and three quarters of them.
    let points: Vec<ProfilePoint> = (0..count - 1)
        .map(|i| ProfilePoint {
            first: i,
            factors: vec![0.25 * factor(&hkls[i]), 0.75 * factor(&hkls[i + 1])],
            value: 0.25 * areas[i] + 0.75 * areas[i + 1],
            sigma: 1.0,
        })
        .collect();
    (setup, values, points)
}
