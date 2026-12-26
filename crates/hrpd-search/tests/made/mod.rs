//! A phase with two atoms and two moments, and what a fit gives of it.

use std::collections::BTreeMap;
use std::sync::Arc;

use hrpd_engine::{
    Component, Extracted, FourierMoment, IntensityList, Line, ListKind, Magnetic, MagneticAtom,
    MagneticDomain, MagneticDomains, MagneticFormFactor, March, Moments, Params, Phase, RadialTerm,
    Radiation, Sampling, ScatteringLength, Setup, State, TermSpec, TextureAxis, calculate,
    observed_intensities, parameters,
};
use hrpd_io::Pattern;
use hrpd_search::{Overlap, ProfilePoint};
use phasesmith_crystallography::UnitCell;

pub type Values = BTreeMap<String, f64>;

pub const EXACT: Overlap = Overlap {
    within: 0.0,
    error: 0.0,
    equal: false,
    first: None,
};

pub const OVERLAP: Overlap = Overlap {
    within: 0.4,
    error: 0.01,
    equal: false,
    first: None,
};

pub fn atom(name: &str, image: &str, real: [f64; 3], imaginary: [f64; 3]) -> MagneticAtom {
    MagneticAtom {
        name: name.into(),
        site: "Mn1".into(),
        image: image.into(),
        multipoles: Vec::new(),
        form_factor: MagneticFormFactor::from(vec![RadialTerm {
            weight: 1.0,
            order: 0,
            gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
            constant: 0.0,
        }]),
        moments: vec![FourierMoment { real, imaginary }],
        form: hrpd_engine::MomentForm::Components,
    }
}

/// Two atoms of manganese in P -1 and one of oxygen, with peaks along c weakened by texture.
pub fn setup(wave: [f64; 3], atoms: Vec<MagneticAtom>) -> Setup {
    let text = "data_made\n_cell_length_a 5.1\n_cell_length_b 6.3\n_cell_length_c 7.4\n\
        _cell_angle_alpha 82\n_cell_angle_beta 97\n_cell_angle_gamma 108\n\
        _symmetry_space_group_name_H-M 'P -1'\nloop_\n_atom_site_label\n\
        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
        _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
        Mn1 Mn 0.15 0.22 0.31 1 0.005\nO1 O 0.4 0.1 0.7 1 0.008\n";
    let mut phase = Phase::from_cif_text("A", text.into()).unwrap();
    for (site, real) in [("Mn1", -3.73), ("O1", 5.803)] {
        let length = ScatteringLength {
            real,
            imaginary: 0.0,
        };
        phase.lengths.insert(site.into(), length);
    }
    phase.magnetic = Some(Magnetic {
        nuclear: wave == [0.0; 3],
        waves: vec![wave],
        operations: Vec::new(),
        moments: Moments::Atoms(atoms),
    });
    let march = March::new(0, &phase, [0, 0, 1], TextureAxis::ScatteringVector, 0.7).unwrap();
    Setup {
        data: Arc::new(Pattern {
            two_theta: (0..1200).map(|i| 5.0 + 0.05 * f64::from(i)).collect(),
            intensity: vec![100.0; 1200],
            sigma: Some(vec![10.0; 1200]),
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.8)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: vec![Arc::new(march)],
    }
}

pub const FERRI: [[f64; 3]; 2] = [[1.2, -0.7, 2.1], [-0.4, 1.9, -1.1]];

pub fn in_the_cell() -> Setup {
    let [one, two] = FERRI;
    let atoms = vec![
        atom("one", "x,y,z", one, [0.0; 3]),
        atom("two", "-x,-y,-z", two, [0.0; 3]),
    ];
    setup([0.0; 3], atoms)
}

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

pub fn known(setup: &Setup) -> Params {
    let mut all = parameters(setup).unwrap();
    all.get_mut("A/scale").unwrap().value = 0.37;
    all
}

/// What a Le Bail fit of the pattern of `setup` gives, with 1 % of error.
pub fn areas(setup: &Setup) -> Vec<Extracted> {
    let mut found = observed_intensities(setup, &known(setup), &[]).unwrap();
    let mut list: Vec<hrpd_engine::Reflection> = Vec::new();
    for own in found.swap_remove(0).reflections {
        match list.iter_mut().find(|other| other.hkl == own.hkl) {
            Some(other) => other.calculated += own.calculated,
            None => list.push(own),
        }
    }
    let largest = list.iter().map(|own| own.calculated).fold(0.0, f64::max);
    let own = |(i, own): (usize, &hrpd_engine::Reflection)| Extracted {
        phase: "A".into(),
        hkl: own.hkl,
        multiplicity: own.multiplicity,
        cause: hrpd_engine::Cause::Nuclear,
        position: own.position,
        width: 0.1,
        voigt: None,
        area: own.calculated * (1.0 + 0.01 * ((i * 7919 % 101) as f64 / 50.0 - 1.0)),
        esd: Some((0.01 * own.calculated).max(1.0e-4 * largest)),
        held: false,
        factor: 1.0,
        covariances: Vec::new(),
    };
    list.iter().enumerate().map(own).collect()
}

pub fn free(all: &mut Params, low: f64, high: f64) {
    for own in all.values_mut() {
        own.state = State::Free {
            min: Some(low),
            max: Some(high),
        };
    }
}

pub fn truth(all: &Params) -> Values {
    all.iter()
        .map(|(name, own)| (name.clone(), own.value))
        .collect()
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
