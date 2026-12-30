//! Modulated phases against the ordinary paths: a supercell, the average structure and a magnetic
//! phase.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{
    Control, Crenel, DisplacementWave, Experiment, FormFactor, FourierMoment, Harmonic, Line,
    Magnetic, MagneticAtom, MagneticCurve, MagneticFormFactor, Modulated, ModulatedAtom,
    ModulatedMoment, Moments, Multipole, OrbitalCoefficient, OrbitalRadial, Orbitals, Period,
    Phase, Quantity, RadialTerm, Radiation, Restraint, Sampling, Setup, SlaterMultipole,
    SmallestSatelliteSpacing, SmallestSpacing, State, Term, Weighting, calculate,
    initial_parameters, lebail, observed_intensities, rietveld,
};
use braggfit::io::Pattern;

const LABELS: [&str; 3] = ["Pb1", "S1", "O1"];
const LENGTHS: [[f64; 2]; 3] = [[9.4, 0.3], [2.8, 0.0], [5.8, 0.1]];
const PLACES: [[f64; 3]; 3] = [
    [0.150, 0.220, 0.310],
    [0.400, 0.100, 0.700],
    [0.600, 0.350, 0.120],
];
const OCCUPANCIES: [f64; 3] = [0.7, 1.0, 0.8];

fn form_factor() -> MagneticFormFactor {
    MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[0.4, 12.0], [0.35, 5.0], [0.27, 0.8]],
        constant: -0.02,
    }])
}

/// u11, u22, u33, u23, u13, u12.
const STILL: [f64; 6] = [0.012, 0.014, 0.016, 0.001, -0.002, 0.003];

/// Atoms by label, position, occupancy and displacement tensor in P 1.
fn oblique(name: &str, abc: [f64; 3], atoms: &[(String, [f64; 3], f64, [f64; 6])]) -> Phase {
    let [a, b, c] = abc;
    let mut text = format!(
        "data_o\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha 82\n_cell_angle_beta 97\n_cell_angle_gamma 108\n\
         _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n"
    );
    for (label, [x, y, z], occupancy, _) in atoms {
        let element = label.split('1').next().unwrap();
        text += &format!("{label} {element} {x:.12} {y:.12} {z:.12} {occupancy:.12} 0.012\n");
    }
    text += "loop_\n_atom_site_aniso_label\n";
    for part in ["11", "22", "33", "23", "13", "12"] {
        text += &format!("_atom_site_aniso_U_{part}\n");
    }
    for (label, .., tensor) in atoms {
        let numbers = tensor.map(|u| format!("{u:.12}"));
        text += &format!("{label} {}\n", numbers.join(" "));
    }
    let mut phase = Phase::from_cif_text(name, text.into()).unwrap();
    let lengths = atoms.iter().map(|(label, ..)| {
        let known = LABELS.iter().position(|own| label.starts_with(own));
        (label.clone(), LENGTHS[known.unwrap()].into())
    });
    phase.lengths = lengths.collect();
    phase
}

fn average() -> Phase {
    let atoms: Vec<_> = (0..3)
        .map(|i| (LABELS[i].to_string(), PLACES[i], OCCUPANCIES[i], STILL))
        .collect();
    oblique("g", [5.0, 6.0, 7.0], &atoms)
}

fn setup(phase: Phase, radiation: &Radiation) -> Setup {
    let two_theta: Vec<f64> = (0..3000).map(|i| 6.0 + 0.02 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.8)],
        radiation: *radiation,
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

const X_RAYS: Radiation = Radiation::XRay { polarization: 0.5 };

fn pattern(phase: Phase, radiation: &Radiation, scale: f64) -> Vec<f64> {
    pattern_of(phase, radiation, scale, |_| None)
}

/// With other values than those a setup starts from, by the last part of a name.
fn pattern_of(
    phase: Phase,
    radiation: &Radiation,
    scale: f64,
    other: impl Fn(&str) -> Option<f64>,
) -> Vec<f64> {
    let name = format!("{}/scale", phase.name);
    let setup = setup(phase, radiation);
    let mut params = initial_parameters(&setup).unwrap();
    params.get_mut(&name).unwrap().value = scale;
    params.get_mut("pattern/W").unwrap().value = 0.02;
    // Without Lorentzian tails, which are cut by line.
    for name in ["pattern/X", "pattern/Y"] {
        params.get_mut(name).unwrap().value = 0.0;
    }
    for (name, param) in &mut params {
        let last = name.rsplit('/').next().unwrap();
        param.value = other(last).unwrap_or(param.value);
    }
    calculate(&setup, &params).unwrap().calculated
}

/// Orbitals with a multipole of an odd order, whose transform has an imaginary part.
fn density() -> (MagneticFormFactor, Vec<Multipole>) {
    let orbitals = Orbitals {
        degree: 2,
        radial: OrbitalRadial::Slater {
            power: 2,
            zeta: 4.0,
        },
        coefficients: [(0, 1.0, None), (1, 0.6, Some(0.4))]
            .map(|(m, real, imaginary)| OrbitalCoefficient { m, real, imaginary })
            .into(),
        s: None,
        axes: None,
    };
    let slater = SlaterMultipole {
        order: 3,
        power: 4,
        zeta: 5.0,
    };
    let mut form_factor = form_factor();
    form_factor.curve = MagneticCurve::Orbitals(Box::new(orbitals));
    (form_factor, vec![Multipole::Slater { slater }])
}

/// Of the multipoles of [`density`], which start from 0.
fn uneven(last: &str) -> Option<f64> {
    let m = last.strip_prefix("multipole_3_")?;
    Some(match m {
        "0" => 0.5,
        "1+" => -0.4,
        "2-" => 0.7,
        "3+" => 0.3,
        _ => 0.1,
    })
}

fn compare(own: &[f64], other: &[f64], limit: f64) {
    let largest = other.iter().copied().fold(0.0, f64::max);
    let worst = own.iter().zip(other).map(|(a, b)| (a - b).abs());
    let worst = worst.fold(0.0, f64::max) / largest;
    println!("{worst:.1e} of the highest point");
    assert!(largest > 0.0 && worst < limit, "{worst:.1e}");
}

fn harmonic(cosine: [f64; 3], sine: [f64; 3]) -> Harmonic {
    Harmonic { cosine, sine }
}

fn atom(site: &str) -> ModulatedAtom {
    ModulatedAtom {
        site: site.into(),
        occupancy: Vec::new(),
        position: Vec::new(),
        displacement: Vec::new(),
        crenel: None,
        moment: None,
    }
}

fn waves() -> Vec<ModulatedAtom> {
    vec![
        ModulatedAtom {
            occupancy: vec![[0.12, -0.05], [0.0, 0.04]],
            position: vec![
                harmonic([0.020, -0.011, 0.008], [0.006, 0.013, -0.015]),
                harmonic([0.0, 0.004, 0.0], [0.003, 0.0, 0.005]),
            ],
            moment: Some(ModulatedMoment {
                form_factor: form_factor(),
                multipoles: Vec::new(),
                mean: [0.5, 0.0, -1.1],
                waves: vec![harmonic([1.2, -0.7, 2.1], [0.4, 1.5, -0.3])],
            }),
            displacement: vec![DisplacementWave {
                cosine: vec![0.002, -0.001, 0.003, 0.001, -0.002, 0.0005],
                sine: vec![-0.001, 0.002, 0.001, -0.0015, 0.001, 0.002],
            }],
            ..atom("Pb1")
        },
        ModulatedAtom {
            position: vec![harmonic([0.0, 0.017, 0.0], [-0.012, 0.0, 0.009])],
            ..atom("O1")
        },
        ModulatedAtom {
            crenel: Some(Crenel {
                along: Vec::new(),
                centre: 0.4,
                width: 0.6,
                position: vec![[0.010, -0.004, 0.006], [0.002, 0.005, -0.003]],
                displacement: vec![Vec::from(LINEAR)],
            }),
            ..atom("S1")
        },
    ]
}

const LINEAR: [f64; 6] = [0.002, -0.001, 0.001, 0.0005, 0.001, -0.002];

fn at(waves: &[Harmonic], x4: f64) -> [f64; 3] {
    std::array::from_fn(|i| {
        let waves = waves.iter().zip(1..);
        let wave = waves.map(|(wave, n): (_, i32)| {
            let (sin, cos) = (std::f64::consts::TAU * f64::from(n) * x4).sin_cos();
            wave.cosine[i] * cos + wave.sine[i] * sin
        });
        wave.sum()
    })
}

/// k = (0, 0, 1/3): the waves written out atom by atom in a cell three times as long.
#[test]
fn a_commensurate_wave_is_a_supercell() {
    is_a_supercell(waves(), form_factor(), Vec::new());
}

#[test]
fn a_density_goes_with_every_moment_of_a_commensurate_wave() {
    let (form_factor, multipoles) = density();
    let mut waves = waves();
    let moment = waves[0].moment.as_mut().unwrap();
    moment.form_factor = form_factor.clone();
    moment.multipoles = multipoles.clone();
    is_a_supercell(waves, form_factor, multipoles);
}

fn is_a_supercell(
    waves: Vec<ModulatedAtom>,
    form_factor: MagneticFormFactor,
    multipoles: Vec<Multipole>,
) {
    const PHASE: f64 = 0.07;
    let mut modulated = average();
    modulated.modulated = Some(Modulated {
        operations: Vec::new(),
        wave: [0.0, 0.0, 1.0 / 3.0],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Commensurate { phase: PHASE },
        atoms: waves.clone(),
    });
    let mut atoms = Vec::new();
    let mut moments = Vec::new();
    let mut absent = 0;
    for site in 0..3 {
        for cell in 0..3 {
            let label = format!("{}{}", LABELS[site], ["a", "b", "c"][cell]);
            let mut place = PLACES[site];
            let mut occupancy = OCCUPANCIES[site];
            let mut tensor = STILL;
            place[2] += cell as f64;
            let x4 = place[2] / 3.0 + PHASE;
            if let Some(own) = waves.iter().find(|own| own.site == LABELS[site]) {
                let shift = at(&own.position, x4);
                (0..3).for_each(|i| place[i] += shift[i]);
                let fillings = own.occupancy.iter().map(|&[c, s]| harmonic([c; 3], [s; 3]));
                occupancy += at(&fillings.collect::<Vec<_>>(), x4)[0];
                for wave in &own.displacement {
                    let (sin, cos) = (std::f64::consts::TAU * x4).sin_cos();
                    (0..6).for_each(|i| tensor[i] += wave.cosine[i] * cos + wave.sine[i] * sin);
                }
                if let Some(crenel) = &own.crenel {
                    let away = x4 - crenel.centre;
                    let t = 2.0 * (away - away.round()) / crenel.width;
                    if t.abs() > 1.0 {
                        absent += 1;
                        continue;
                    }
                    let second = 0.5 * (3.0 * t * t - 1.0);
                    let [one, two] = [crenel.position[0], crenel.position[1]];
                    (0..3).for_each(|i| place[i] += one[i] * t + two[i] * second);
                    (0..6).for_each(|i| tensor[i] += LINEAR[i] * t);
                }
                if let Some(moment) = &own.moment {
                    let wave = at(&moment.waves, x4);
                    moments.push(MagneticAtom {
                        name: format!("m{cell}"),
                        site: label.clone(),
                        image: "x,y,z".into(),
                        form_factor: form_factor.clone(),
                        multipoles: multipoles.clone(),
                        moments: vec![FourierMoment {
                            real: std::array::from_fn(|i| moment.mean[i] + wave[i]),
                            imaginary: [0.0; 3],
                        }],
                        form: braggfit::engine::MomentForm::Components,
                    });
                }
            }
            place[2] /= 3.0;
            atoms.push((label, place, occupancy, tensor));
        }
    }
    assert_eq!(absent, 1);
    let supercell = oblique("h", [5.0, 6.0, 21.0], &atoms);
    let mut magnetic = supercell.clone();
    magnetic.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: Vec::new(),
        moments: Moments::Atoms(moments),
    });
    for (radiation, supercell) in [(Radiation::Neutron, magnetic), (X_RAYS, supercell)] {
        compare(
            &pattern_of(modulated.clone(), &radiation, 1.0, uneven),
            &pattern_of(supercell, &radiation, 1.0 / 9.0, uneven),
            1.0e-6,
        );
    }
}

fn zincite() -> Phase {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/zincite.cif");
    let text = std::fs::read_to_string(path).unwrap();
    // On the axis to the last digit: three atoms 3e-7 apart would differ from one in between.
    let text = text.replace("0.333333 0.666667", "0.333333333333333 0.666666666666667");
    let mut phase = Phase::from_cif_text("g", text.into()).unwrap();
    phase.lengths = [("Zn1", [5.7, 0.4]), ("O1", [5.8, 0.0])]
        .map(|(label, b)| (label.to_string(), b.into()))
        .into();
    phase
}

/// Of P 6₃ m c.
const HEXAGONAL: [&str; 3] = ["-y,x-y,z,x4", "-x,-y,z+1/2,x4+1/2", "-y,-x,z,x4"];

fn along_c(operations: &[&str], atoms: Vec<ModulatedAtom>) -> Modulated {
    Modulated {
        operations: operations.iter().map(|o| o.to_string()).collect(),
        wave: [0.0, 0.0, 0.29],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 2 },
        atoms,
    }
}

/// The group has no centre, so that f″ and b″ matter.
#[test]
fn waves_of_no_size_leave_the_average_structure() {
    for (average, operations) in [(zincite(), &HEXAGONAL[..]), (average(), &[])] {
        for radiation in [Radiation::Neutron, X_RAYS] {
            let mut still = average.clone();
            still.modulated = Some(along_c(operations, Vec::new()));
            compare(
                &pattern(still, &radiation, 1.0),
                &pattern(average.clone(), &radiation, 1.0),
                1.0e-9,
            );
        }
    }
}

#[test]
fn satellites_end_at_a_spacing_of_their_own() {
    let mut phase = average();
    phase.modulated = Some(along_c(&[], waves()));
    let limit = 2.1;
    let made = |of_all: Option<f64>, of_satellites: Option<f64>| {
        let mut setup = setup(phase.clone(), &Radiation::Neutron);
        if let Some(d) = of_all {
            let own = SmallestSpacing::new(0, &phase, d).unwrap();
            setup.terms.push(Arc::new(own) as Arc<dyn Term>);
        }
        if let Some(d) = of_satellites {
            let own = SmallestSatelliteSpacing::new(0, &phase, d).unwrap();
            setup.terms.push(Arc::new(own));
        }
        let mut params = initial_parameters(&setup).unwrap();
        params
            .get_mut(&format!("{}/scale", phase.name))
            .unwrap()
            .value = 1.0;
        for name in ["pattern/X", "pattern/Y"] {
            params.get_mut(name).unwrap().value = 0.0;
        }
        calculate(&setup, &params).unwrap().calculated
    };
    let cut = made(None, Some(limit));
    let above = made(Some(limit), None);
    let main = made(None, Some(1.0e4));
    let main_above = made(Some(limit), Some(1.0e4));
    let wanted = above.iter().zip(&main).zip(&main_above);
    let wanted: Vec<f64> = wanted.map(|((a, all), above)| a + all - above).collect();
    compare(&cut, &wanted, 1.0e-9);
    assert_ne!(cut, made(None, None));
    assert_ne!(cut, main);
    let still = average();
    assert!(SmallestSatelliteSpacing::new(0, &still, limit).is_err());
}

/// The screw axis with half a period leaves (0 0 l m) with l + m even alone.
#[test]
fn a_phase_without_atoms_gives_the_intensities_of_its_satellites() {
    let mut phase = zincite();
    let wave = harmonic([0.0, 0.0, 0.05], [0.0, 0.0, 0.03]);
    phase.modulated = Some(along_c(
        &HEXAGONAL,
        vec![ModulatedAtom {
            position: vec![wave],
            ..atom("Zn1")
        }],
    ));
    let mut setup = setup(phase, &Radiation::Neutron);
    let mut params = initial_parameters(&setup).unwrap();
    for (name, value) in [("W", 0.02), ("X", 0.0), ("Y", 0.0)] {
        params.get_mut(&format!("pattern/{name}")).unwrap().value = value;
    }
    let mut data = Pattern::clone(&setup.data);
    data.intensity = calculate(&setup, &params).unwrap().calculated;
    data.sigma = Some(vec![1.0e-3; data.two_theta.len()]);
    setup.data = Arc::new(data);
    setup.weighting = None;
    let known = observed_intensities(&setup, &params, &[])
        .unwrap()
        .remove(0);

    let phase = &mut setup.phases[0];
    phase.lebail = true;
    phase.modulated = Some(
        serde_json::from_str(
            r#"{"operations": ["-y,x-y,z,x4", "-x,-y,z+1/2,x4+1/2", "-y,-x,z,x4"],
                "wave": [0, 0, 0.29], "period": {"incommensurate": {"order": 2}}}"#,
        )
        .unwrap(),
    );
    let names = initial_parameters(&setup).unwrap();
    params.retain(|name, _| names.contains_key(name));
    params.get_mut("pattern/W").unwrap().state = State::Free {
        min: None,
        max: None,
    };
    let outcome = lebail(&setup, &params, &Control::default()).unwrap();
    let found = &outcome.patterns[0].extracted;

    let on_axis = found.iter().filter(|r| r.hkl[0] == 0.0 && r.hkl[1] == 0.0);
    let mut on_axis: Vec<_> = on_axis.map(|r| (100.0 * r.hkl[2].abs()).round()).collect();
    on_axis.sort_by(f64::total_cmp);
    // 2k, 1 ± k, 2, 2 ± 2k and 3 − k, as far as the data go.
    assert_eq!(on_axis, [58.0, 71.0, 129.0, 142.0, 200.0, 258.0, 271.0]);

    let mut second = 0;
    for r in found {
        let alone =
            |other: &&braggfit::engine::Extracted| (other.position - r.position).abs() < 0.8;
        if found.iter().filter(alone).count() > 1 {
            continue;
        }
        let same =
            |other: &&braggfit::engine::Reflection| (other.position - r.position).abs() < 1.0e-6;
        let truth = known.reflections.iter().find(same).unwrap().calculated;
        assert!((r.area - truth).abs() < 1.0e-5 * truth, "{r:?} {truth}");
        let turns = (r.hkl[2].abs() * 100.0).round() as i32 % 100;
        second += usize::from([58, 42].contains(&turns));
    }
    assert!(second > 5, "{second}");
}

/// `real` + i `imaginary` = (`cosine` + i `sine`)·exp(−2πi k·x).
#[test]
fn a_wave_of_moments_alone_is_that_of_a_magnetic_phase() {
    let wave = [0.13, 0.21, 0.37];
    let moment = harmonic([1.2, -0.7, 2.1], [0.4, 1.5, -0.3]);
    let mut modulated = average();
    modulated.modulated = Some(Modulated {
        operations: Vec::new(),
        wave,
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: vec![ModulatedAtom {
            moment: Some(ModulatedMoment {
                form_factor: form_factor(),
                multipoles: Vec::new(),
                mean: [0.0; 3],
                waves: vec![moment],
            }),
            ..atom("O1")
        }],
    });
    let turns: f64 = (0..3).map(|i| wave[i] * PLACES[2][i]).sum();
    let (sin, cos) = (std::f64::consts::TAU * turns).sin_cos();
    let mut magnetic = average();
    magnetic.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![wave],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: "O1".into(),
            image: "x,y,z".into(),
            form_factor: form_factor(),
            multipoles: Vec::new(),
            moments: vec![FourierMoment {
                real: std::array::from_fn(|i| moment.cosine[i] * cos + moment.sine[i] * sin),
                imaginary: std::array::from_fn(|i| moment.sine[i] * cos - moment.cosine[i] * sin),
            }],
            form: braggfit::engine::MomentForm::Components,
        }]),
    });
    compare(
        &pattern(modulated, &Radiation::Neutron, 1.0),
        &pattern(magnetic, &Radiation::Neutron, 1.0),
        1.0e-9,
    );
}

/// The images that the operations make, each with its density turned.
#[test]
fn a_wave_of_moments_has_the_symmetry_of_a_magnetic_phase() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/general.cif");
    let mut average = Phase::from_cif("g", &path).unwrap();
    average.lengths = [("Pb1", 9.4), ("S1", 2.8), ("O1", 5.8)]
        .map(|(label, b)| (label.to_string(), [b, 0.0].into()))
        .into();
    let operations = ["-x1+1/2,-x2,x3+1/2,x4+1/2", "-x1,x2+1/2,-x3+1/2,-x4"];
    let operations = Vec::from(operations.map(String::from));
    let wave = [0.0, 0.0, 0.29];
    let moment = harmonic([1.2, -0.7, 2.1], [0.4, 1.5, -0.3]);
    let (sin, cos) = (std::f64::consts::TAU * wave[2] * 0.31).sin_cos();
    let of = |(form_factor, multipoles): (MagneticFormFactor, Vec<Multipole>)| {
        let mut modulated = average.clone();
        modulated.modulated = Some(Modulated {
            operations: operations.clone(),
            wave,
            further_waves: Vec::new(),
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: Period::Incommensurate { order: 1 },
            atoms: vec![ModulatedAtom {
                moment: Some(ModulatedMoment {
                    form_factor: form_factor.clone(),
                    multipoles: multipoles.clone(),
                    mean: [0.0; 3],
                    waves: vec![moment],
                }),
                ..atom("Pb1")
            }],
        });
        let mut magnetic = average.clone();
        magnetic.magnetic = Some(Magnetic {
            nuclear: true,
            waves: vec![wave],
            operations: operations.clone(),
            moments: Moments::Atoms(vec![MagneticAtom {
                name: "m".into(),
                site: "Pb1".into(),
                image: "x,y,z".into(),
                form_factor,
                multipoles,
                moments: vec![FourierMoment {
                    real: std::array::from_fn(|i| moment.cosine[i] * cos + moment.sine[i] * sin),
                    imaginary: std::array::from_fn(|i| {
                        moment.sine[i] * cos - moment.cosine[i] * sin
                    }),
                }],
                form: braggfit::engine::MomentForm::Components,
            }]),
        });
        [modulated, magnetic].map(|phase| pattern_of(phase, &Radiation::Neutron, 1.0, uneven))
    };
    let [spherical, other] = of((form_factor(), Vec::new()));
    compare(&spherical, &other, 1.0e-9);
    let [own, other] = of(density());
    compare(&own, &other, 1.0e-9);
    let away = own.iter().zip(&spherical).map(|(a, b)| (a - b).abs());
    assert!(away.fold(0.0, f64::max) > 1.0);
}

fn own_names(setup: &Setup) -> Vec<String> {
    let names = initial_parameters(setup).unwrap().into_keys();
    let own = |name: &String| {
        let last = name.rsplit('/').next().unwrap();
        let parts = ["_c", "_s", "_l", "crenel"];
        last.starts_with(['k', 'm']) || parts.iter().any(|part| last.contains(part))
    };
    names.filter(own).collect()
}

/// Zn on a threefold axis and two mirrors: only waves along c, and by the mirrors no moment but
/// around them.
#[test]
fn symmetry_leaves_the_free_part_of_a_wave() {
    let mut phase = zincite();
    let along = |v: f64| harmonic([0.0, 0.0, v], [0.0; 3]);
    let zinc = ModulatedAtom {
        occupancy: vec![[-0.1, 0.0]],
        position: vec![along(0.02)],
        ..atom("Zn1")
    };
    phase.modulated = Some(along_c(&HEXAGONAL, vec![zinc.clone()]));
    let both = |phase: &Phase| [Radiation::Neutron, X_RAYS].map(|r| setup(phase.clone(), &r));
    let names = [
        "g/Zn1/occ_c1",
        "g/Zn1/occ_s1",
        "g/Zn1/z_c1",
        "g/Zn1/z_s1",
        "g/kz",
    ];
    for setup in both(&phase) {
        assert_eq!(own_names(&setup), names);
    }

    // The mirror reverses time as well: a moment along c is allowed.
    let mirrors = ["-y,x-y,z,x4", "-x,-y,z+1/2,x4+1/2", "-y,-x,z,x4,-1"];
    let with_moment = ModulatedAtom {
        moment: Some(ModulatedMoment {
            form_factor: form_factor(),
            multipoles: Vec::new(),
            mean: [0.0; 3],
            waves: vec![along(1.4)],
        }),
        ..zinc.clone()
    };
    phase.modulated = Some(along_c(&mirrors, vec![with_moment.clone()]));
    let [neutrons, x_rays] = both(&phase);
    assert_eq!(own_names(&x_rays), names);
    let seen = own_names(&neutrons);
    assert!(
        ["g/Zn1/mz", "g/Zn1/mz_c1", "g/Zn1/mz_s1"]
            .map(String::from)
            .iter()
            .all(|n| seen.contains(n))
    );
    assert_eq!(seen.len(), names.len() + 3);

    let refused = |modulated: Modulated, why: &str| {
        let mut phase = zincite();
        phase.modulated = Some(modulated);
        let error = initial_parameters(&setup(phase, &Radiation::Neutron)).unwrap_err();
        assert!(error.to_string().contains(why), "{error}");
    };
    refused(
        along_c(&HEXAGONAL, vec![with_moment]),
        "against the symmetry",
    );
    let aside = ModulatedAtom {
        position: vec![harmonic([0.01, 0.0, 0.0], [0.0; 3])],
        ..atom("O1")
    };
    refused(along_c(&HEXAGONAL, vec![aside]), "against the symmetry");
    refused(along_c(&HEXAGONAL[..2], Vec::new()), "nothing for");
    refused(
        along_c(&[&HEXAGONAL[..], &["x,y,z+1/2,x4"]].concat(), Vec::new()),
        "not one of the space group",
    );
    refused(along_c(&HEXAGONAL, vec![atom("Fe1")]), "no such atom");
    refused(
        along_c(&HEXAGONAL, vec![atom("O1"), atom("O1")]),
        "in the list twice",
    );
}

/// Of k₁ and k₂ a crenel along x₄ + x₅ knows the sum alone, order n of which is n of each.
#[test]
fn a_crenel_along_a_sum_of_waves_is_that_of_one_wave() {
    let of = |further: &[[f64; 3]], along: &[i32], order| {
        let own = ModulatedAtom {
            crenel: Some(Crenel {
                along: along.to_vec(),
                centre: 0.4,
                width: 0.35,
                position: vec![[0.012, -0.004, 0.006]],
                displacement: vec![Vec::from(LINEAR)],
            }),
            ..atom("Pb1")
        };
        let mut phase = average();
        phase.modulated = Some(Modulated {
            operations: Vec::new(),
            wave: if further.is_empty() {
                [0.31, 0.17, 0.0]
            } else {
                [0.31, 0.0, 0.0]
            },
            further_waves: further.to_vec(),
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: Period::Incommensurate { order },
            atoms: vec![own],
        });
        pattern(phase, &Radiation::Neutron, 1.0)
    };
    compare(
        &of(&[[0.0, 0.17, 0.0]], &[1, 1], 4),
        &of(&[], &[], 2),
        1.0e-9,
    );
}

/// On the axis, which takes it to three others, and off it.
#[test]
fn crenels_along_combinations_are_refined() {
    let own = |site: &str, along: &[i32]| ModulatedAtom {
        crenel: Some(Crenel {
            along: along.to_vec(),
            centre: 0.23,
            width: 0.6,
            position: vec![[0.01, 0.005, 0.015]],
            displacement: Vec::new(),
        }),
        ..atom(site)
    };
    let of = |along: &[i32]| {
        let atoms = vec![own("Fe1", &[0, 1]), own("O1", along)];
        setup(tetragonal(atoms, Vec::new()), &Radiation::Neutron)
    };
    let mut setup = of(&[1, -1]);
    setup.max_iterations = 30;
    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("pattern/W").unwrap().value = 0.02;
    let mut data = Pattern::clone(&setup.data);
    data.intensity = calculate(&setup, &truth).unwrap().calculated;
    data.sigma = Some(vec![1.0e-3; data.two_theta.len()]);
    setup.data = Arc::new(data);
    setup.weighting = None;
    let mut start = truth.clone();
    let names = own_names(&setup);
    let ends = names.iter().filter(|name| name.contains("crenel_")).count();
    assert_eq!(ends, 4, "{names:?}");
    // One turn of both waves is that of an origin along x₄ and x₅, which the axis fixes.
    for name in &names {
        let param = start.get_mut(name).unwrap();
        param.value += if name.contains("/k") { 1.0e-4 } else { 2.0e-3 };
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    for name in &names {
        let (found, truth) = (outcome.params[name].value, truth[name].value);
        assert!((found - truth).abs() < 1.0e-5, "{name}: {found} {truth}");
    }
    for bad in [&[1][..], &[2, 0], &[0, 0], &[1, 0, 0]] {
        let error = initial_parameters(&of(bad)).unwrap_err().to_string();
        assert!(error.contains("one number for each of the 2"), "{error}");
    }
}

/// A centre at Fe1 turns the wave round, and none at O1.
#[test]
fn symmetry_leaves_a_crenel_its_centres() {
    let text = "data_t\n_cell_length_a 5\n_cell_length_b 6\n_cell_length_c 7\n\
                _cell_angle_alpha 82\n_cell_angle_beta 97\n_cell_angle_gamma 108\n\
                _symmetry_space_group_name_H-M 'P -1'\nloop_\n_atom_site_label\n\
                _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                _atom_site_fract_z\nFe1 Fe 0 0 0.5\nO1 O 0.2 0.3 0.15\n";
    let mut phase = Phase::from_cif_text("g", text.into()).unwrap();
    let of = |site: &str, centre: f64| ModulatedAtom {
        displacement: vec![DisplacementWave::default()],
        crenel: Some(Crenel {
            along: Vec::new(),
            centre,
            width: 0.4,
            position: vec![[0.0; 3]; 2],
            displacement: vec![vec![0.0]; 2],
        }),
        ..atom(site)
    };
    let with = |centre| {
        along_c(
            &["-x,-y,-z,-x4+0.2"],
            vec![of("Fe1", centre), of("O1", 0.33)],
        )
    };
    let error = |phase: &Phase| {
        let error = initial_parameters(&setup(phase.clone(), &X_RAYS)).unwrap_err();
        error.to_string()
    };
    let centres = with(0.0)
        .crenel_centres(&phase, "Fe1", &[])
        .unwrap()
        .unwrap();
    assert_eq!(with(0.0).crenel_centres(&phase, "O1", &[]).unwrap(), None);
    phase.modulated = Some(with(0.0));
    // Off them the inversion makes a second one, and all that is in the first is free.
    let names = own_names(&setup(phase.clone(), &X_RAYS));
    let iron = names.iter().filter(|n| n.starts_with("g/Fe1/"));
    assert_eq!(iron.count(), 2 + 1 + 6 + 2);

    phase.modulated = Some(with(centres[1]));
    let names = own_names(&setup(phase.clone(), &X_RAYS));
    let iron: Vec<&str> = names
        .iter()
        .filter_map(|n| n.strip_prefix("g/Fe1/"))
        .collect();
    // Shifts are odd and displacement parameters even about the centre.
    let own = ["crenel_width", "uiso_c1", "uiso_l2", "x_l1", "y_l1", "z_l1"];
    assert_eq!(iron, own);
    let oxygen = names.iter().filter(|n| n.starts_with("g/O1/")).count();
    assert_eq!(oxygen, 2 + 2 + 6 + 2);

    let mut wide = with(centres[1]);
    wide.atoms[1].crenel.as_mut().unwrap().width = 1.2;
    phase.modulated = Some(wide);
    assert!(error(&phase).contains("a width from 0.001 to 1"));
    let mut long = with(centres[1]);
    long.atoms[1].displacement[0].cosine = vec![0.0; 6];
    phase.modulated = Some(long);
    assert!(error(&phase).contains("needs 1 numbers (uiso), not 6"));
}

#[test]
fn waves_go_with_atoms_and_without_a_magnetic_structure() {
    let mut phase = average();
    phase.modulated = Some(along_c(&[], waves()));
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: Vec::new(),
        moments: Moments::Atoms(Vec::new()),
    });
    let error = initial_parameters(&setup(phase, &Radiation::Neutron)).unwrap_err();
    assert!(error.to_string().contains("not beside it"), "{error}");
}

/// A twofold axis along c turns k = (0, β, 1/2) into its opposite and c*, so that the phase that
/// the axis allows depends on z.
#[test]
fn a_coordinate_that_would_turn_the_phase_is_held() {
    let text = "data_t\n_cell_length_a 5\n_cell_length_b 6\n_cell_length_c 7\n\
                _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 95\n\
                _symmetry_space_group_name_H-M 'P 1 1 2'\nloop_\n_atom_site_label\n\
                _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                _atom_site_fract_z\nFe1 Fe 0 0 0\nO1 O 0.2 0.3 0.15\n";
    let mut phase = Phase::from_cif_text("g", text.into()).unwrap();
    let names = |phase: &Phase| -> Vec<String> {
        let names = initial_parameters(&setup(phase.clone(), &X_RAYS)).unwrap();
        names.into_keys().filter(|n| n.ends_with("/z")).collect()
    };
    assert_eq!(names(&phase), ["g/Fe1/z", "g/O1/z"]);
    phase.modulated = Some(Modulated {
        operations: vec!["-x,-y,z,z-x4".into()],
        wave: [0.0, 0.31, 0.5],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: vec![ModulatedAtom {
            occupancy: vec![[-0.1, 0.0]],
            ..atom("Fe1")
        }],
    });
    assert_eq!(names(&phase), ["g/O1/z"]);
}

/// Without shifts, so that no satellite is beyond the order.
#[test]
fn two_waves_with_their_sum_are_a_supercell() {
    const N: usize = 5;
    let moment = [
        harmonic([1.2, -0.7, 2.1], [0.4, 1.5, -0.3]),
        harmonic([0.3, 0.9, -1.1], [-0.8, 0.2, 0.6]),
        harmonic([-0.5, 0.4, 0.7], [0.1, -0.9, 0.3]),
    ];
    let filling = [[0.10, -0.05], [-0.07, 0.08], [0.04, 0.03]];
    let mut modulated = average();
    modulated.modulated = Some(Modulated {
        operations: Vec::new(),
        wave: [1.0 / N as f64, 0.0, 0.0],
        further_waves: vec![[0.0, 1.0 / N as f64, 0.0]],
        harmonics: vec![vec![1, 0], vec![0, 1], vec![1, 1]],
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 2 },
        atoms: vec![
            ModulatedAtom {
                occupancy: filling.to_vec(),
                ..atom("Pb1")
            },
            ModulatedAtom {
                moment: Some(ModulatedMoment {
                    form_factor: form_factor(),
                    multipoles: Vec::new(),
                    mean: [0.5, 0.0, -0.4],
                    waves: moment.to_vec(),
                }),
                ..atom("O1")
            },
        ],
    });
    let mut atoms = Vec::new();
    let mut moments = Vec::new();
    for (site, average) in PLACES.iter().enumerate() {
        for cell in 0..N * N {
            let label = format!("{}{cell}", LABELS[site].replace('1', "1_"));
            let place = [
                average[0] + (cell % N) as f64,
                average[1] + (cell / N) as f64,
                average[2],
            ];
            let [x4, x5] = [place[0] / N as f64, place[1] / N as f64];
            let turns = [x4, x5, x4 + x5].map(|x| (std::f64::consts::TAU * x).sin_cos());
            let mut occupancy = OCCUPANCIES[site];
            if site == 0 {
                let each = filling.iter().zip(turns);
                occupancy += each
                    .map(|([c, s], (sin, cos))| c * cos + s * sin)
                    .sum::<f64>();
            }
            if site == 2 {
                let mut real = [0.5, 0.0, -0.4];
                for (wave, (sin, cos)) in moment.iter().zip(turns) {
                    (0..3).for_each(|i| real[i] += wave.cosine[i] * cos + wave.sine[i] * sin);
                }
                moments.push(MagneticAtom {
                    name: format!("m{cell}"),
                    site: label.clone(),
                    image: "x,y,z".into(),
                    form_factor: form_factor(),
                    multipoles: Vec::new(),
                    moments: vec![FourierMoment {
                        real,
                        imaginary: [0.0; 3],
                    }],
                    form: braggfit::engine::MomentForm::Components,
                });
            }
            let place = [x4, x5, place[2]];
            atoms.push((label, place, occupancy, STILL));
        }
    }
    let mut supercell = oblique("h", [5.0 * N as f64, 6.0 * N as f64, 7.0], &atoms);
    supercell.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: Vec::new(),
        moments: Moments::Atoms(moments),
    });
    compare(
        &pattern(modulated, &Radiation::Neutron, 1.0),
        &pattern(supercell, &Radiation::Neutron, 1.0 / (N as f64).powi(4)),
        1.0e-6,
    );
}

fn tetragonal(atoms: Vec<ModulatedAtom>, harmonics: Vec<Vec<i32>>) -> Phase {
    let text = "data_t\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 7\n\
                _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                _symmetry_space_group_name_H-M 'P 4'\nloop_\n_atom_site_label\n\
                _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                _atom_site_fract_z\n_atom_site_U_iso_or_equiv\n\
                Fe1 Fe 0 0 0 0.01\nO1 O 0.2 0.3 0.15 0.01\n";
    let mut phase = Phase::from_cif_text("g", text.into()).unwrap();
    phase.lengths = [("Fe1", 9.45), ("O1", 5.8)]
        .map(|(label, b)| (label.to_string(), [b, 0.0].into()))
        .into();
    phase.modulated = Some(Modulated {
        operations: vec!["-y,x,z,-x5,x4".into()],
        wave: [0.23, 0.11, 0.0],
        further_waves: vec![[-0.11, 0.23, 0.0]],
        harmonics,
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 2 },
        atoms,
    });
    phase
}

/// The axis takes x₄ to −x₅, so that an atom on it has one cosine for both waves.
#[test]
fn waves_that_symmetry_exchanges_are_refined_together() {
    let along = |v: f64| harmonic([0.0, 0.0, v], [0.0; 3]);
    let around = [
        harmonic([0.0; 3], [0.02, 0.01, 0.0]),
        harmonic([0.0; 3], [-0.01, 0.02, 0.0]),
    ];
    let iron = ModulatedAtom {
        occupancy: vec![[-0.1, 0.0]; 2],
        position: vec![along(0.02), along(0.02)],
        ..atom("Fe1")
    };
    let oxygen = ModulatedAtom {
        position: vec![harmonic([0.02, -0.01, 0.015], [0.01, 0.02, -0.02])],
        ..atom("O1")
    };
    let phase = tetragonal(vec![iron.clone(), oxygen], Vec::new());
    let mut setup = setup(phase, &Radiation::Neutron);
    setup.max_iterations = 30;
    let names = own_names(&setup);
    let first = names.iter().filter(|name| name.starts_with("g/Fe1"));
    let first: Vec<_> = first.cloned().collect();
    assert!(names.contains(&"g/kx".into()) && names.contains(&"g/ky".into()));
    assert!(!names.iter().any(|name| name.contains("_2")), "{names:?}");
    assert_eq!(
        first.iter().filter(|name| name.contains("occ")).count(),
        1,
        "{first:?}"
    );

    let mut truth = initial_parameters(&setup).unwrap();
    truth.get_mut("pattern/W").unwrap().value = 0.02;
    let mut data = Pattern::clone(&setup.data);
    data.intensity = calculate(&setup, &truth).unwrap().calculated;
    data.sigma = Some(vec![1.0e-3; data.two_theta.len()]);
    setup.data = Arc::new(data);
    setup.weighting = None;
    let mut start = truth.clone();
    let mut moved = Vec::new();
    for name in &names {
        let param = start.get_mut(name).unwrap();
        param.value += if name.contains("/k") { 1.0e-4 } else { 2.0e-3 };
        param.state = State::Free {
            min: None,
            max: None,
        };
        moved.push(name);
    }
    let outcome = rietveld(&setup, &start, &Control::default()).unwrap();
    for name in moved {
        let (found, truth) = (outcome.params[name].value, truth[name].value);
        assert!((found - truth).abs() < 1.0e-6, "{name}: {found} {truth}");
    }

    let of = |atoms: Vec<ModulatedAtom>, harmonics: &[[i32; 2]]| {
        let harmonics = harmonics.iter().map(|own| own.to_vec()).collect();
        initial_parameters(&self::setup(
            tetragonal(atoms, harmonics),
            &Radiation::Neutron,
        ))
        .map_err(|error| error.to_string())
    };
    let ring = |position: [Harmonic; 2]| ModulatedAtom {
        position: position.to_vec(),
        ..atom("Fe1")
    };
    assert!(of(vec![ring(around)], &[]).is_ok());
    let error = of(vec![ring([around[0], around[0]])], &[]).unwrap_err();
    assert!(error.contains("against the symmetry"), "{error}");
    let one = ModulatedAtom {
        position: vec![along(0.02)],
        ..atom("Fe1")
    };
    let error = of(vec![one], &[]).unwrap_err();
    assert!(error.contains("give both"), "{error}");
    let error = of(vec![iron.clone()], &[[1, 0], [1, 1]]).unwrap_err();
    assert!(error.contains("[0, 1") || error.contains("0 1"), "{error}");
    let error = of(vec![iron], &[[1, 0]]).unwrap_err();
    assert!(error.contains("give that too"), "{error}");
}

#[test]
fn a_phase_without_a_reflection_in_the_data_adds_nothing() {
    let mut phase = average();
    phase.modulated = Some(along_c(&[], waves()));
    let mut setup = setup(phase, &Radiation::Neutron);
    let two_theta: Vec<f64> = (0..50).map(|i| 0.5 + 0.01 * f64::from(i)).collect();
    setup.data = Arc::new(Pattern {
        intensity: vec![1.0; two_theta.len()],
        two_theta,
        sigma: None,
    });
    let mut params = initial_parameters(&setup).unwrap();
    // The tail of a satellite further up.
    params.get_mut("pattern/X").unwrap().value = 0.0;
    let calculated = calculate(&setup, &params).unwrap().calculated;
    assert_eq!(calculated, [0.0; 50]);
}

/// Of the moment by a + b, a·b = cos γ and so on, for the cell of `oblique`.
fn square(cell: [f64; 6], m: [f64; 3]) -> f64 {
    let cosine = |i: usize| cell[3 + i].to_radians().cos();
    let own: f64 = m.iter().map(|c| c * c).sum();
    let across = m[1] * m[2] * cosine(0) + m[0] * m[2] * cosine(1) + m[0] * m[1] * cosine(2);
    own + 2.0 * across
}

fn magnetic_wave(period: Period, crenel: Option<[f64; 2]>) -> Phase {
    let mut phase = average();
    let iron = ModulatedAtom {
        crenel: crenel.map(|[centre, width]| Crenel {
            along: Vec::new(),
            centre,
            width,
            position: Vec::new(),
            displacement: Vec::new(),
        }),
        moment: Some(ModulatedMoment {
            form_factor: form_factor(),
            multipoles: Vec::new(),
            mean: [0.5, 0.2, -1.1],
            waves: vec![
                harmonic([1.2, -0.7, 2.1], [0.4, 1.5, -0.3]),
                harmonic([0.0, 0.3, -0.2], [0.6, 0.0, 0.1]),
            ],
        }),
        ..atom("Pb1")
    };
    let wave = match period {
        Period::Commensurate { .. } => [0.0, 0.0, 1.0 / 3.0],
        Period::Incommensurate { .. } => [0.0, 0.0, 0.29],
    };
    phase.modulated = Some(Modulated {
        operations: Vec::new(),
        wave,
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period,
        atoms: vec![iron],
    });
    phase
}

fn size_of(atom: &str) -> Quantity {
    Quantity::Moment {
        phase: "g".into(),
        atom: atom.into(),
    }
}

#[test]
fn the_size_of_a_modulated_moment_is_its_mean_square_where_the_atom_is() {
    const STEPS: u32 = 200_000;
    let everywhere = |i: u32| (f64::from(i) + 0.5) / f64::from(STEPS);
    let continuous: Vec<f64> = (0..STEPS).map(everywhere).collect();
    let within: Vec<f64> = continuous.iter().map(|t| 0.4 + 0.6 * (t - 0.5)).collect();
    let cells: Vec<f64> = (0..3)
        .map(|n| (PLACES[0][2] + f64::from(n)) / 3.0 + 0.07)
        .collect();
    let there = |x: &f64| (x - 0.4 - (x - 0.4).round()).abs() < 0.3;
    let some: Vec<f64> = cells.iter().copied().filter(there).collect();
    assert!((1..3).contains(&some.len()), "{some:?}");
    let runs = Period::Incommensurate { order: 2 };
    let locked = Period::Commensurate { phase: 0.07 };
    let cases = [
        (runs, None, continuous),
        (runs, Some([0.4, 0.6]), within),
        (locked, None, cells),
        (locked, Some([0.4, 0.6]), some),
    ];
    for (period, crenel, places) in cases {
        let phase = magnetic_wave(period, crenel);
        let moment = &phase.modulated.as_ref().unwrap().atoms[0].moment;
        let moment = moment.as_ref().unwrap();
        let squares = places.iter().map(|&x| {
            let wave = at(&moment.waves, x);
            let all = std::array::from_fn(|i| moment.mean[i] + wave[i]);
            square([5.0, 6.0, 7.0, 82.0, 97.0, 108.0], all)
        });
        let truth = (squares.sum::<f64>() / places.len() as f64).sqrt();
        let params = initial_parameters(&setup(phase.clone(), &Radiation::Neutron)).unwrap();
        let phases = [phase];
        let found = size_of("Pb1").measure(&phases, &params).unwrap();
        assert!(
            (found.value - truth).abs() < 1e-8,
            "{} {truth}",
            found.value
        );
        for name in params.keys() {
            let at = |step: f64| {
                let mut moved = params.clone();
                moved.get_mut(name).unwrap().value += step;
                size_of("Pb1").measure(&phases, &moved).unwrap().value
            };
            let slope = (at(1e-5) - at(-1e-5)) / 2e-5;
            let own = found.by.get(name).copied().unwrap_or(0.0);
            assert!((own - slope).abs() < 1e-7, "{name}: {own} for {slope}");
        }
    }
}

#[test]
fn a_restraint_holds_the_size_of_a_modulated_moment() {
    let phase = magnetic_wave(Period::Incommensurate { order: 2 }, None);
    let mut setup = setup(phase, &Radiation::Neutron);
    setup.max_iterations = 30;
    let mut start = initial_parameters(&setup).unwrap();
    start.get_mut("pattern/W").unwrap().value = 0.02;
    let mut data = Pattern::clone(&setup.data);
    data.intensity = calculate(&setup, &start).unwrap().calculated;
    setup.data = Arc::new(data);
    let names: Vec<_> = (start.keys().filter(|name| name.starts_with("g/Pb1/m")))
        .cloned()
        .collect();
    assert!(!names.is_empty());
    for name in names {
        start.get_mut(&name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    let phases = setup.phases.clone();
    let mut experiment = Experiment::from(setup);
    let target = 1.02 * size_of("Pb1").measure(&phases, &start).unwrap().value;
    experiment.restraints = vec![Restraint {
        quantity: size_of("Pb1"),
        target,
        sigma: 1.0e-6,
    }];
    let outcome = rietveld(&experiment, &start, &Control::default()).unwrap();
    assert!((outcome.restraints[0].value - target).abs() < 1e-5);

    let error = size_of("O1").measure(&phases, &start).unwrap_err();
    assert!(error.to_string().contains("O1"), "{error}");
}

/// Whether the cell and the wave are fixed or free, satellites beyond 1/λ belong to the phase.
#[test]
fn a_table_of_a_form_factor_can_end_with_the_wavelength() {
    let phase = |end: f64, beside: bool| {
        let mut phase = average();
        // Straight lines, so that a longer table is the same one.
        let table = |top: f64| FormFactor::Table(vec![[0.0, top], [end, top * (1.0 - end)]]);
        phase.form_factors = LABELS.map(|label| (label.to_owned(), table(20.0))).into();
        if beside {
            phase.modulated = Some(along_c(&[], waves()));
        }
        phase
    };
    let limit = 1.0 / 1.8;
    for beside in [false, true] {
        let own = pattern(phase(limit, beside), &X_RAYS, 1.0);
        let longer = pattern(phase(3.0 * limit, beside), &X_RAYS, 1.0);
        compare(&own, &longer, 1.0e-9);

        let mut setup = setup(phase(limit, beside), &X_RAYS);
        setup.max_iterations = 3;
        let mut data = Pattern::clone(&setup.data);
        data.intensity = own.iter().map(|y| y + 1.0).collect();
        setup.data = Arc::new(data);
        let mut params = initial_parameters(&setup).unwrap();
        params.get_mut("pattern/W").unwrap().value = 0.02;
        for (name, param) in &mut params {
            let free = ["g/scale", "g/a", "g/b", "g/c", "g/kz"].contains(&name.as_str());
            param.state = match free {
                true => State::Free {
                    min: None,
                    max: None,
                },
                false => State::Fixed,
            };
        }
        rietveld(&setup, &params, &Control::default()).unwrap();
    }
    let short = setup(phase(0.8 * limit, true), &X_RAYS);
    let params = initial_parameters(&short).unwrap();
    let error = calculate(&short, &params).unwrap_err().to_string();
    assert!(error.contains("does not reach"), "{error}");
}
