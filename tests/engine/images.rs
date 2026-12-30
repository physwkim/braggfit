//! The magnetic reflections atom by atom against those of the engine, with the atoms elsewhere.

use std::f64::consts::TAU;
use std::sync::Arc;

use braggfit::engine::{
    BasisVector, Component, FourierMoment, IntensityList, Line, ListKind, Magnetic, MagneticAtom,
    MagneticDomain, MagneticDomains, MagneticFormFactor, MagneticImages, MagneticSite, Modulated,
    Moments, Params, Period, Phase, RadialTerm, Radiation, Sampling, Setup, TermSpec, Weighting,
    calculate, initial_parameters, magnetic_images, observed_intensities,
};
use braggfit::io::Pattern;

const MOMENTS: [[[f64; 3]; 2]; 2] = [
    [[1.2, -0.7, 2.1], [0.4, 1.5, -0.3]],
    [[-1.2, 0.7, -2.1], [0.9, -0.2, 0.6]],
];

fn phase(group: &str, angles: [f64; 3], magnetic: Magnetic) -> Phase {
    let [alpha, beta, gamma] = angles;
    let text = format!(
        "data_o\n_cell_length_a 6\n_cell_length_b 7\n_cell_length_c 8\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
         Pb1 Pb 0.15 0.22 0.31 0.9 0.010\nO1 O 0.60 0.35 0.12 1.0 0.015\n"
    );
    let mut phase = Phase::from_cif_text("g", text.into()).unwrap();
    phase.lengths = [("Pb1", 9.4), ("O1", 5.8)]
        .map(|(label, b)| (label.into(), [b, 0.0].into()))
        .into();
    phase.magnetic = Some(magnetic);
    phase
}

fn form_factor() -> MagneticFormFactor {
    MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[0.4, 12.0], [0.35, 5.0], [0.27, 0.8]],
        constant: -0.02,
    }])
}

/// The moments of the two atoms, the images of the first one given one by one.
fn magnetic(wave: [f64; 3], operations: &[&str], images: &[&str]) -> Magnetic {
    let real = wave.iter().all(|k| (2.0 * k).fract() == 0.0);
    let moment = |atom: usize| {
        let [cosine, sine] = MOMENTS[atom];
        FourierMoment {
            real: cosine,
            imaginary: if real { [0.0; 3] } else { sine },
        }
    };
    let atom = |name: String, site: &str, image: &str, moment| MagneticAtom {
        name,
        site: site.into(),
        image: image.into(),
        form_factor: form_factor(),
        multipoles: Vec::new(),
        moments: vec![moment],
        form: braggfit::engine::MomentForm::Components,
    };
    let mut atoms = vec![atom("two".into(), "O1", "x,y,z", moment(1))];
    for (n, image) in images.iter().enumerate() {
        atoms.push(atom(format!("one{n}"), "Pb1", image, moment(n % 2)));
    }
    Magnetic {
        nuclear: true,
        waves: vec![wave],
        operations: operations.iter().map(|own| (*own).into()).collect(),
        moments: Moments::Atoms(atoms),
    }
}

fn setup(phase: Phase) -> Setup {
    let two_theta: Vec<f64> = (0..1200).map(|i| 6.0 + 0.05 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.8)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: Vec::new(),
    }
}

/// Where the two atoms are put after the images are found.
const PLACES: [[f64; 3]; 2] = [[0.31, 0.47, 0.09], [0.13, 0.72, 0.58]];

fn put(params: &mut Params) {
    for (label, place) in ["Pb1", "O1"].iter().zip(PLACES) {
        for (axis, value) in ["x", "y", "z"].iter().zip(place) {
            params.get_mut(&format!("g/{label}/{axis}")).unwrap().value = value;
        }
    }
}

fn squared(own: &MagneticImages) -> f64 {
    let along = |axis: usize| {
        let mut sum = [0.0; 2];
        for image in &own.images {
            let place = PLACES[image.site];
            let turns: f64 = (0..3).map(|i| image.turned[i] * place[i]).sum();
            let (sin, cos) = (TAU * turns).sin_cos();
            let [re, im] = image.vector[axis];
            sum[0] += re * cos - im * sin;
            sum[1] += re * sin + im * cos;
        }
        sum[0].powi(2) + sum[1].powi(2)
    };
    (0..3).map(along).sum()
}

fn the_sum_is_the_factor(setup: &Setup) {
    let mut params = initial_parameters(setup).unwrap();
    let found = magnetic_images(setup, "g", &params).unwrap();
    put(&mut params);
    let patterns = observed_intensities(setup, &params, &[]).unwrap();
    let theirs = patterns[0].reflections.iter().filter(|own| own.magnetic);
    let mut count = 0;
    for theirs in theirs {
        let same = found.iter().filter(|own| own.hkl == theirs.hkl);
        let [own] = same.collect::<Vec<_>>()[..] else {
            panic!("{:?} is not there once", theirs.hkl);
        };
        assert_eq!(own.multiplicity as usize, theirs.multiplicity);
        assert_eq!((own.share, own.domain), (1.0, 0));
        let (own, squared) = (squared(own), theirs.squared.unwrap());
        assert!(
            (own - squared).abs() < 1.0e-9 * (1.0 + squared),
            "{:?}: {own} for {squared}",
            theirs.hkl
        );
        count += usize::from(squared > 1.0e-3);
    }
    assert!(count > 20, "only {count}");
}

#[test]
fn the_images_add_to_the_factor_of_the_engine() {
    let oblique = [82.0, 97.0, 108.0];
    for wave in [[0.0; 3], [0.5, 0.0, 0.5], [0.13, 0.21, 0.07]] {
        let one = magnetic(wave, &[], &["x,y,z"]);
        the_sum_is_the_factor(&setup(phase("P 1", oblique, one)));
        let two = magnetic(wave, &[], &["x,y,z", "-x,-y,-z"]);
        the_sum_is_the_factor(&setup(phase("P -1", oblique, two)));
    }
}

#[test]
fn the_images_follow_the_magnetic_group() {
    let screws = ["-x+1/2,-y,z+1/2,-1", "-x,y+1/2,-z+1/2,1"];
    let one = magnetic([0.0; 3], &screws, &["x,y,z"]);
    the_sum_is_the_factor(&setup(phase("P 21 21 21", [90.0; 3], one)));
    // Two of the four images are atoms of their own.
    let two = magnetic([0.0; 3], &screws[..1], &["x,y,z", "-x,y+1/2,-z+1/2"]);
    the_sum_is_the_factor(&setup(phase("P 21 21 21", [90.0; 3], two)));
}

#[test]
fn the_images_of_a_centred_cell_are_all_there() {
    let operations = ["x+1/2,y+1/2,z,1", "-x,y,-z,1"];
    for wave in [[0.0; 3], [0.0, 0.0, 0.5]] {
        let own = magnetic(wave, &operations, &["x,y,z"]);
        the_sum_is_the_factor(&setup(phase("C 1 2 1", [90.0, 100.0, 90.0], own)));
    }
}

#[test]
fn every_domain_has_images_of_its_own() {
    let wave = [0.13, 0.0, 0.0];
    let mut magnetic = magnetic(wave, &[], &["x,y,z", "x+1/2,-y+1/2,-z"]);
    magnetic.nuclear = false;
    let own = phase("P 21 21 21", [90.0; 3], magnetic);
    let observations: Vec<Vec<Component>> = (0..24)
        .map(|n| {
            vec![Component {
                hkl: [n % 4, n / 4 % 3 + 1, n / 12 + 1],
                satellite: if n % 2 == 0 { 1 } else { -1 },
                ..Component::default()
            }]
        })
        .collect();
    let turned = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]];
    for (rotation, turns_atoms, conjugate) in [
        ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], false, true),
        (turned, false, false),
        (turned, true, false),
    ] {
        let domain = MagneticDomain {
            amplitudes: 0,
            rotation,
            turns_atoms,
            conjugate,
        };
        let domains = MagneticDomains::new(0, &own, &[domain]).unwrap();
        let mut setup = setup(own.clone());
        setup.data = Arc::new(Pattern {
            two_theta: (1..=observations.len()).map(|n| n as f64).collect(),
            intensity: vec![1.0; observations.len()],
            sigma: None,
        });
        let list = IntensityList {
            kind: ListKind::Crystal,
            half_wavelength: false,
            domain_scales: false,
            weights: Vec::new(),
            flipping: None,
            observations: Arc::new(observations.clone()),
        };
        let list = TermSpec::Intensities(list).build(&setup.phases).unwrap();
        setup.terms = vec![list, Arc::new(domains)];
        let mut params = initial_parameters(&setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 1.0;
        params.get_mut("g/domain2").unwrap().value = 0.3;
        let found = magnetic_images(&setup, "g", &params).unwrap();
        put(&mut params);
        let theirs = calculate(&setup, &params).unwrap().calculated;
        let of_domain = |domain: usize| -> Vec<f64> {
            (observations.iter())
                .map(|own| {
                    let Component { hkl, satellite, .. } = own[0];
                    // The engine takes the opposite of hkl - k.
                    let q: [f64; 3] =
                        std::array::from_fn(|i| f64::from(satellite * hkl[i]) + wave[i]);
                    let near = |own: &&MagneticImages| {
                        own.domain == domain && (0..3).all(|i| (own.hkl[i] - q[i]).abs() < 1.0e-9)
                    };
                    let own = found.iter().find(near).unwrap();
                    own.share * squared(own)
                })
                .collect()
        };
        let [first, second] = [of_domain(0), of_domain(1)];
        for ((a, b), theirs) in first.iter().zip(&second).zip(&theirs) {
            assert!((a + b - theirs).abs() < 1.0e-9 * (1.0 + theirs));
        }
        let mut both = first.iter().zip(&second);
        assert!(both.any(|(a, b)| (a / 0.7 - b / 0.3).abs() > 0.1));
    }
}

#[test]
fn the_images_of_basis_vectors_are_those_of_the_site() {
    let along = |axis: usize, sign: f64, [real, imaginary]: [f64; 2]| {
        let amplitude = |sign: f64| {
            let mut amplitude = [[0.0; 2]; 3];
            amplitude[axis] = [sign, 0.0];
            amplitude
        };
        BasisVector {
            wave: 0,
            amplitudes: vec![amplitude(1.0), amplitude(sign)],
            domains: Vec::new(),
            real,
            imaginary,
        }
    };
    let site = MagneticSite {
        name: "one".into(),
        site: "Pb1".into(),
        images: vec!["x,y,z".into(), "-x+1/2,-y,z+1/2".into()],
        form_factor: form_factor(),
        multipoles: Vec::new(),
        modes: vec![along(0, -1.0, [1.3, 0.4]), along(2, 1.0, [-0.6, 0.9])],
    };
    let modes = Magnetic {
        nuclear: true,
        waves: vec![[0.0, 0.0, 0.21]],
        operations: Vec::new(),
        moments: Moments::Modes(vec![site]),
    };
    the_sum_is_the_factor(&setup(phase("P 21 21 21", [90.0; 3], modes)));
}

#[test]
fn a_modulated_phase_has_no_images() {
    let mut own = phase("P 1", [90.0; 3], magnetic([0.0; 3], &[], &["x,y,z"]));
    own.magnetic = None;
    own.modulated = Some(Modulated {
        wave: [0.0, 0.0, 0.3],
        operations: Vec::new(),
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: Vec::new(),
    });
    let setup = setup(own);
    let error = magnetic_images(&setup, "g", &Default::default()).unwrap_err();
    assert!(error.to_string().contains("is modulated"), "{error}");
}
