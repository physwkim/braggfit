//! The moments of magnetic domains against the Fourier sums that the refinement uses.

use std::f64::consts::TAU;
use std::sync::Arc;

use braggfit::engine::{
    BasisVector, FourierMoment, Magnetic, MagneticAtom, MagneticDomain, MagneticFormFactor,
    MagneticSite, Modulated, ModulatedAtom, ModulatedMoment, Moments, Period, Phase, RadialTerm,
};
use braggfit::magnetic::{
    Atom, Complex64, Displacement, Domain, FormFactor, Model, Moment, Operation, Structure,
};
use braggfit::project::arrows::{Arrow, moments, moments_in};

const QUARTER: [[i32; 3]; 3] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
const MIRROR: [[i32; 3]; 3] = [[1, 0, 0], [0, -1, 0], [0, 0, 1]];
const WAVE: [f64; 3] = [0.0, 0.0, 0.23];
const PLACE: [f64; 3] = [0.1, 0.23, 0.3];
const IMAGES: [&str; 2] = ["x,y,z", "-x,-y,z+1/2"];

fn phase(moments: Moments) -> Phase {
    let [x, y, z] = PLACE;
    let text = format!(
        "data_t\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 7\n_cell_angle_alpha 90\n\
         _cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'P 41'\n\
         loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_U_iso_or_equiv\nFe Fe {x} {y} {z} 0.01\n"
    );
    let mut phase = Phase::from_cif_text("t", Arc::from(text)).unwrap();
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![WAVE],
        operations: Vec::new(),
        moments,
    });
    phase
}

fn curve() -> MagneticFormFactor {
    MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[0.0; 2]; 3],
        constant: 1.0,
    }])
}

fn given() -> [FourierMoment; 2] {
    let of = |real, imaginary| FourierMoment { real, imaginary };
    [
        of([1.0, 0.3, -0.4], [0.2, 1.1, 0.5]),
        of([-0.7, 0.9, 0.1], [0.6, -0.2, 0.8]),
    ]
}

fn atoms() -> Phase {
    let each = IMAGES
        .into_iter()
        .zip(given())
        .map(|(image, moment)| MagneticAtom {
            name: image.into(),
            site: "Fe".into(),
            image: image.into(),
            form_factor: curve(),
            multipoles: Vec::new(),
            moments: vec![moment],
            form: braggfit::engine::MomentForm::Components,
        });
    phase(Moments::Atoms(each.collect()))
}

fn structure() -> Structure {
    let position = |image: &str| {
        let own = Operation::parse(image).unwrap();
        std::array::from_fn(|i| {
            let turned = (0..3).map(|j| f64::from(own.rotation[i][j]) * PLACE[j]);
            turned.sum::<f64>() + own.translation[i]
        })
    };
    let each = IMAGES.into_iter().zip(given()).map(|(image, own)| Atom {
        position: position(image),
        occupancy: 1.0,
        displacement: Displacement::Isotropic(0.0),
        form_factor: FormFactor::Cubics(vec![(0.0, [1.0, 0.0, 0.0, 0.0])]),
        moments: vec![Moment {
            real: own.real,
            imaginary: own.imaginary,
        }],
    });
    Structure::new(Model {
        cell: [5.0, 5.0, 7.0, 90.0, 90.0, 90.0],
        operations: Vec::new(),
        waves: vec![WAVE],
        atoms: each.collect(),
    })
    .unwrap()
}

/// Half of a wave belongs to k, half to −k.
fn sum(arrows: &[Arrow], q: [f64; 3]) -> [Complex64; 3] {
    std::array::from_fn(|i| {
        let each = arrows.iter().map(|own| {
            let (_, wave) = &own.waves[0];
            let turns: f64 = (0..3).map(|j| q[j] * own.position[j]).sum();
            0.5 * Complex64::new(wave.real[i], wave.imaginary[i]) * Complex64::cis(TAU * turns)
        });
        each.sum()
    })
}

fn size(a: &[Complex64; 3], b: &[Complex64; 3]) -> f64 {
    (0..3).map(|i| a[i].conj() * b[i]).sum::<Complex64>().norm()
}

/// Equal but for the phase that another origin gives.
fn check(phase: &Phase, domain: &MagneticDomain) {
    let arrows = moments_in(phase, domain).unwrap();
    assert_eq!(arrows.len(), 2);
    for own in &arrows {
        assert!(
            own.position.iter().all(|x| (0.0..1.0).contains(x)),
            "{own:?}"
        );
    }
    for hkl in [[1, 0, 0], [0, 1, 2], [2, -1, 1], [1, 3, -2], [-2, 1, 3]] {
        let q = std::array::from_fn(|i| f64::from(hkl[i]) + WAVE[i]);
        let ours = sum(&arrows, q);
        let known = structure().coefficient(0, q, &Domain::from(domain), |_, _| None);
        let all = [
            size(&ours, &ours),
            size(&known, &known),
            size(&ours, &known),
        ];
        assert!(all[1] > 1.0e-3);
        assert!(
            all.iter().all(|own| (own - all[1]).abs() < 1.0e-9),
            "{domain:?} {hkl:?} {all:?}"
        );
    }
}

#[test]
fn moments_of_domains_are_those_that_scatter() {
    for turns_atoms in [false, true] {
        for conjugate in [false, true] {
            let domain = MagneticDomain {
                amplitudes: 0,
                rotation: QUARTER,
                turns_atoms,
                conjugate,
            };
            check(&atoms(), &domain);
        }
    }
    check(&atoms(), &MagneticDomain::FIRST);
}

#[test]
fn a_domain_that_puts_atoms_where_none_are_is_refused() {
    let domain = MagneticDomain {
        rotation: MIRROR,
        turns_atoms: true,
        ..MagneticDomain::FIRST
    };
    let refused = moments_in(&atoms(), &domain).unwrap_err();
    assert!(
        refused.contains("takes magnetic atoms to places"),
        "{refused}"
    );
    let moments = MagneticDomain {
        turns_atoms: false,
        ..domain
    };
    check(&atoms(), &moments);
}

#[test]
fn basis_vectors_have_the_amplitudes_of_the_domain() {
    let of = |x: f64, y: f64| vec![[[x, 0.0], [0.0, y], [0.0, 0.0]]];
    let site = MagneticSite {
        name: "m".into(),
        site: "Fe".into(),
        images: vec![IMAGES[0].into()],
        form_factor: curve(),
        multipoles: Vec::new(),
        modes: vec![BasisVector {
            wave: 0,
            amplitudes: of(1.0, 1.0),
            domains: vec![of(1.0, -1.0)],
            real: 2.0,
            imaginary: 0.0,
        }],
    };
    let phase = phase(Moments::Modes(vec![site]));
    let seen = |amplitudes| {
        let domain = MagneticDomain {
            amplitudes,
            ..MagneticDomain::FIRST
        };
        moments_in(&phase, &domain).unwrap()[0].waves[0].1
    };
    let [first, second] = [seen(0), seen(1)];
    assert_eq!(first.real, second.real);
    assert!(first.imaginary[1].abs() > 1.0);
    assert_eq!(first.imaginary[1], -second.imaginary[1]);
}

#[test]
fn the_sum_of_two_wave_vectors_counts_from_the_cell_as_they_do() {
    let whole = atoms().cif().replace("P 41", "P 1");
    let mut phase = Phase::from_cif_text("t", Arc::from(whole)).unwrap();
    let vectors = [WAVE, [0.31, 0.0, 0.0]];
    let harmonics = [[1, 0], [0, 1], [1, 1]];
    let waves = [
        ([1.0, 0.3, -0.4], [0.2, 1.1, 0.5]),
        ([-0.7, 0.9, 0.1], [0.6, -0.2, 0.8]),
        ([0.5, -0.6, 0.2], [-0.3, 0.4, 0.9]),
    ];
    phase.modulated = Some(Modulated {
        operations: Vec::new(),
        wave: vectors[0],
        further_waves: vec![vectors[1]],
        harmonics: harmonics.map(Vec::from).into(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: vec![ModulatedAtom {
            site: "Fe".into(),
            occupancy: Vec::new(),
            position: Vec::new(),
            displacement: Vec::new(),
            crenel: None,
            moment: Some(ModulatedMoment {
                form_factor: curve(),
                multipoles: Vec::new(),
                mean: [0.0; 3],
                waves: waves
                    .map(|(cosine, sine)| braggfit::engine::Harmonic { cosine, sine })
                    .into(),
            }),
        }],
    });
    let arrows = moments(&phase).unwrap();
    assert_eq!(arrows.len(), 1);
    for cell in [[0.0; 3], [1.0, 0.0, 0.0], [3.0, 2.0, 7.0]] {
        let r: [f64; 3] = std::array::from_fn(|i| cell[i] + PLACE[i]);
        let angles = vectors.map(|k| TAU * (0..3).map(|i| k[i] * r[i]).sum::<f64>());
        let found = arrows[0].at(cell);
        for (i, found) in found.into_iter().enumerate() {
            let each = harmonics.iter().zip(&waves).map(|(n, (cosine, sine))| {
                let angle = f64::from(n[0]) * angles[0] + f64::from(n[1]) * angles[1];
                cosine[i] * angle.cos() + sine[i] * angle.sin()
            });
            let expected: f64 = each.sum();
            assert!((found - expected).abs() < 1.0e-9, "{found} {expected}");
        }
    }
}
