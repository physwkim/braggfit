//! Maps of the magnetic moment, and of intensity lists, against sums over the atoms in Cartesian
//! components.

use std::f64::consts::{PI, TAU};
use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{
    Component, Density, EngineError, Flipping, FourierMoment, IntensityList, Line, ListKind,
    Magnetic, MagneticAtom, MagneticDomain, MagneticFormFactor, MapKind, MapOf, Moments, Params,
    Phase, RadialTerm, Radiation, Sampling, Setup, Synthesis, TermSpec, Weighting, calculate,
    density, initial_parameters, observed_intensities,
};
use braggfit::io::Pattern;
use braggfit::magnetic::{Complex64, LENGTH_PER_MAGNETON};

type Vector = [f64; 3];

const LABELS: [&str; 3] = ["Pb1", "S1", "O1"];
const PLACES: [Vector; 3] = [[0.15, 0.22, 0.31], [0.4, 0.1, 0.7], [0.6, 0.35, 0.12]];
const REAL: [Vector; 3] = [[1.2, -0.7, 2.1], [0.4, 1.5, -0.3], [0.0, 0.6, 1.1]];
const IMAGINARY: [Vector; 3] = [[0.3, 1.1, -0.4], [-0.9, 0.2, 0.8], [0.7, 0.0, -0.5]];
const CELL: [f64; 6] = [5.0, 6.0, 7.0, 82.0, 97.0, 108.0];
const U_ISO: f64 = 0.012;
/// The form factor exp(−B s²) is that of a normal distribution.
const WIDE: f64 = 16.0;
const AXIS: Vector = [1.0, -2.0, 1.0];

fn dot(a: Vector, b: Vector) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn cross(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    })
}

fn sum(parts: [Vector; 3], by: Vector) -> Vector {
    std::array::from_fn(|i| (0..3).map(|a| parts[a][i] * by[a]).sum())
}

fn unit(v: Vector) -> Vector {
    v.map(|c| c / dot(v, v).sqrt())
}

/// a, b, c.
fn edges() -> [Vector; 3] {
    let [a, b, c, alpha, beta, gamma] = CELL;
    let [ca, cb, cg] = [alpha, beta, gamma].map(|v: f64| v.to_radians().cos());
    let sg = gamma.to_radians().sin();
    let y = (ca - cb * cg) / sg;
    let z = (1.0 - cb * cb - y * y).sqrt();
    [[a, 0.0, 0.0], [b * cg, b * sg, 0.0], [c * cb, c * y, c * z]]
}

fn volume() -> f64 {
    let [a, b, c] = edges();
    dot(a, cross(b, c))
}

fn reciprocal() -> [Vector; 3] {
    let direct = edges();
    std::array::from_fn(|a| cross(direct[(a + 1) % 3], direct[(a + 2) % 3]).map(|c| c / volume()))
}

fn phase(waves: &[Vector], imaginary: bool) -> Phase {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/oblique.cif");
    let mut phase = Phase::from_cif("g", &path).unwrap();
    phase.set_anisotropic(|_| false).unwrap();
    phase.lengths = (LABELS.iter().zip([9.4, 2.8, 5.8]))
        .map(|(label, b)| ((*label).to_owned(), b.into()))
        .collect();
    let form_factor = MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[1.0, WIDE], [0.0; 2], [0.0; 2]],
        constant: 0.0,
    }]);
    let atoms = (0..3).map(|n| MagneticAtom {
        name: format!("m{n}"),
        site: LABELS[n].to_owned(),
        image: "x,y,z".into(),
        form_factor: form_factor.clone(),
        multipoles: Vec::new(),
        moments: waves
            .iter()
            .map(|_| FourierMoment {
                real: REAL[n],
                imaginary: if imaginary { IMAGINARY[n] } else { [0.0; 3] },
            })
            .collect(),
        form: braggfit::engine::MomentForm::Components,
    });
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: waves.to_vec(),
        operations: Vec::new(),
        moments: Moments::Atoms(atoms.collect()),
    });
    phase
}

/// Every hkl + satellite with d above `d_min`.
fn sphere(waves: &[Vector], satellites: &[i32], d_min: f64) -> Vec<Component> {
    let most = [0, 1, 2].map(|i| (CELL[i] / d_min) as i32 + 1);
    let mut all = Vec::new();
    for &satellite in satellites {
        let along = match satellite {
            0 => [0.0; 3],
            n => waves[n.unsigned_abs() as usize - 1].map(|k| k * f64::from(n.signum())),
        };
        for h in -most[0]..=most[0] {
            for k in -most[1]..=most[1] {
                for l in -most[2]..=most[2] {
                    let hkl = [h, k, l];
                    let q: Vector = std::array::from_fn(|i| f64::from(hkl[i]) + along[i]);
                    let q = sum(reciprocal(), q);
                    let square = dot(q, q);
                    if square > 0.0 && square.sqrt() < 1.0 / d_min {
                        all.push(Component {
                            hkl,
                            satellite,
                            ..Component::default()
                        });
                    }
                }
            }
        }
    }
    all
}

/// The data are the intensities, or flipping ratios, of the model.
fn crystal(phase: Phase, all: Vec<Component>, flipping: Option<Flipping>) -> (Setup, Params) {
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping,
        observations: Arc::new(all.iter().map(|own| vec![*own]).collect()),
    });
    let term = list.build(std::slice::from_ref(&phase)).unwrap();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            two_theta: (1..=all.len()).map(|n| n as f64).collect(),
            intensity: vec![1.0; all.len()],
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Unit),
        lines: vec![Line::sharp(0.5)],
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
        terms: vec![term],
    };
    let mut params = initial_parameters(&setup).unwrap();
    for label in LABELS {
        params.get_mut(&format!("g/{label}/uiso")).unwrap().value = U_ISO;
    }
    params.get_mut("g/scale").unwrap().value = 0.7;
    retake(&mut setup, &params);
    (setup, params)
}

fn retake(setup: &mut Setup, params: &Params) {
    let calculated = calculate(&*setup, params).unwrap().calculated;
    Arc::make_mut(&mut setup.data).intensity = calculated;
}

fn wanted(kind: MapKind) -> Synthesis {
    Synthesis {
        of: MapOf::Moment { along: Some(AXIS) },
        kind,
        ..Synthesis::default()
    }
}

fn map(setup: &Setup, params: &Params, wanted: &Synthesis) -> Result<Density, EngineError> {
    density(setup, params, &[], ["pattern", "g"], wanted)
}

/// The moment of atom `n` in a cell, by the sum over the waves.
fn moment(n: usize, waves: &[Vector], imaginary: bool, cell: Vector) -> Vector {
    let units = edges().map(unit);
    let mut all = [0.0; 3];
    for k in waves {
        let (sin, cos) = (TAU * dot(*k, cell)).sin_cos();
        let own = std::array::from_fn(|i| {
            REAL[n][i] * cos
                + if imaginary {
                    IMAGINARY[n][i] * sin
                } else {
                    0.0
                }
        });
        let own = sum(units, own);
        all = std::array::from_fn(|i| all[i] + own[i]);
    }
    all
}

/// ∫ M exp(2πi q·r) over a cell, of the moments that go with exp(−2πi k·R), in Cartesian
/// components: half of a wave belongs to −k where that is another one.
fn coefficient(q: Vector, imaginary: bool) -> [Complex64; 3] {
    let units = edges().map(unit);
    let along = sum(reciprocal(), q);
    let square = dot(along, along);
    let fall = (-(2.0 * PI * PI * U_ISO + WIDE / 4.0) * square).exp();
    let mut total = [Complex64::ZERO; 3];
    for n in 0..3 {
        let turn = Complex64::cis(TAU * dot(q, PLACES[n])) * fall;
        let (real, other) = (sum(units, REAL[n]), sum(units, IMAGINARY[n]));
        for i in 0..3 {
            let own = match imaginary {
                true => 0.5 * Complex64::new(real[i], other[i]),
                false => real[i].into(),
            };
            total[i] += turn * own;
        }
    }
    total
}

/// The moment of an atom is spread as a normal distribution with the mean square of its own motion
/// and of its form factor.
fn is_the_density_of_the_atoms(waves: &[Vector], satellites: &[i32], imaginary: bool, d: f64) {
    let all = sphere(waves, satellites, d);
    let (setup, params) = crystal(phase(waves, imaginary), all, None);
    let axis = unit(sum(edges(), AXIS));
    let spread = U_ISO + WIDE / (8.0 * PI * PI);
    for kind in [MapKind::Calculated, MapKind::Observed] {
        let found = map(&setup, &params, &wanted(kind)).unwrap();
        assert_eq!(found.unit, "μB");
        let highest = 2.5 * (TAU * spread).powf(-1.5);
        let size = found.size;
        for n in (0..found.values.len()).step_by(found.values.len() / 300) {
            let at = [n % size[0], n / size[0] % size[1], n / size[0] / size[1]];
            let at: Vector =
                std::array::from_fn(|i| (at[i] * found.cells[i]) as f64 / size[i] as f64);
            let mut expected = 0.0;
            for (atom, place) in PLACES.iter().enumerate() {
                let near: Vector = std::array::from_fn(|i| (at[i] - place[i]).round());
                for step in 0..125 {
                    let step = [step % 5, step / 5 % 5, step / 25].map(|s| f64::from(s) - 2.0);
                    let cell: Vector = std::array::from_fn(|i| near[i] + step[i]);
                    let way = std::array::from_fn(|i| at[i] - place[i] - cell[i]);
                    let way = sum(edges(), way);
                    let own = dot(moment(atom, waves, imaginary, cell), axis);
                    let fall = (-dot(way, way) / (2.0 * spread)).exp();
                    expected += own * (TAU * spread).powf(-1.5) * fall;
                }
            }
            let value = f64::from(found.values[n]);
            assert!(
                (value - expected).abs() < 2.0e-3 * highest,
                "{kind:?} at {at:?}: {value} for {expected}"
            );
        }
        // Heaviest first, on the atoms that stand on their own.
        let (label, away) = found.peaks[0].nearest.clone().unwrap();
        assert!(
            LABELS.contains(&&*label) && away < 0.1,
            "{:?}",
            found.peaks[0]
        );
        let moments = (0..3).flat_map(|n| {
            let cells = found.cells;
            (0..cells.iter().product::<usize>()).map(move |step| {
                let [a, b, _] = cells;
                let cell = [step % a, step / a % b, step / (a * b)].map(|s| s as f64);
                dot(moment(n, waves, imaginary, cell), axis)
            })
        });
        let [up, down] = moments.fold([0.0; 2], |[up, down], own| {
            [up + own.max(0.0), down + own.min(0.0)]
        });
        let [found_up, found_down] = found.scattering;
        assert!((up - found_up).abs() < 1.0e-6 && (down - found_down).abs() < 1.0e-6);
    }
}

#[test]
fn a_map_of_moments_that_repeat_with_the_cell_is_the_density_of_the_atoms() {
    is_the_density_of_the_atoms(&[[0.0; 3]], &[0], false, 0.6);
}

#[test]
fn moments_that_turn_over_from_cell_to_cell_have_a_map_of_several_cells() {
    is_the_density_of_the_atoms(&[[0.5, 0.0, 0.5]], &[1], false, 0.6);
}

#[test]
fn a_spiral_has_a_map_of_one_turn() {
    is_the_density_of_the_atoms(&[[0.0, 1.0 / 3.0, 0.0]], &[1, -1], true, 0.6);
}

#[test]
fn two_waves_are_in_one_map() {
    let waves = [[0.0; 3], [0.5, 0.0, 0.0]];
    is_the_density_of_the_atoms(&waves, &[0, 2], false, 0.6);
}

#[test]
fn a_magnetic_reflection_has_its_structure_factor_and_interaction_vector() {
    for (wave, imaginary) in [([0.0; 3], false), ([0.0, 1.0 / 3.0, 0.0], true)] {
        let some = sphere(&[wave], &[1], 2.0);
        let (mut setup, mut params) = crystal(phase(&[wave], imaginary), some, None);
        let angles: Vec<f64> = (0..3000).map(|i| 5.0 + 0.02 * f64::from(i)).collect();
        setup.data = Arc::new(Pattern {
            intensity: vec![1.0; angles.len()],
            two_theta: angles,
            sigma: None,
        });
        setup.terms.clear();
        setup.lines = vec![Line::sharp(1.5)];
        for (name, own) in initial_parameters(&setup).unwrap() {
            params.entry(name).or_insert(own);
        }
        params.get_mut("pattern/W").unwrap().value = 0.02;
        let found = observed_intensities(&setup, &params, &[])
            .unwrap()
            .remove(0);
        let mut count = 0;
        for own in &found.reflections {
            assert_eq!(!own.moments.is_empty(), own.magnetic);
            assert_eq!(own.factor.is_some(), !own.magnetic);
            let Some(moment) = own.moments.first() else {
                continue;
            };
            let whole = coefficient(own.hkl, imaginary);
            let along = unit(sum(reciprocal(), own.hkl));
            let part: Complex64 = (0..3).map(|i| whole[i] * along[i]).sum();
            let across: [Complex64; 3] = std::array::from_fn(|i| whole[i] - part * along[i]);
            let units = edges().map(unit);
            for (found, expected) in [(moment.whole, whole), (moment.across, across)] {
                let [real, other] = [0, 1].map(|n| sum(units, found.map(|own| own[n])));
                for i in 0..3 {
                    let away = (Complex64::new(real[i], other[i]) - expected[i]).norm();
                    assert!(away < 1.0e-9, "{:?} {away}", own.hkl);
                }
            }
            let square: f64 = across.iter().map(Complex64::norm_sqr).sum();
            let squared = LENGTH_PER_MAGNETON.powi(2) * square;
            assert!((own.squared.unwrap() - squared).abs() < 1.0e-9 * squared.max(1.0e-3));
            count += 1;
        }
        assert!(count > 30, "{count}");
    }
}

/// Of moments that are larger in the data than in the model, only the part across the scattering
/// vector is known to be so.
fn grown_by(growth: f64, found: &Density, of: impl Fn([i32; 3]) -> bool) {
    let axis = unit(sum(edges(), AXIS));
    let mut largest = 0.0f64;
    let mut count = 0;
    for own in found.amplitudes().filter(|own| of(own.hkl)) {
        let q = own.hkl.map(f64::from);
        let whole = coefficient(q, false);
        let along = unit(sum(reciprocal(), q));
        let part: Complex64 = (0..3).map(|i| whole[i] * along[i]).sum();
        let expected: Complex64 = (0..3)
            .map(|i| growth * (whole[i] - part * along[i]) * axis[i])
            .sum();
        let away = (Complex64::new(own.factor[0], own.factor[1]) - expected).norm();
        assert!(away < 1.0e-6, "{own:?} for {expected}");
        largest = largest.max(expected.norm());
        count += 1;
    }
    assert!(largest > 0.1 * growth && count > 0, "{largest} {count}");
}

fn grow(params: &Params, growth: f64) -> Params {
    let mut other = params.clone();
    let names: Vec<String> = (params.keys())
        .filter(|name| name.starts_with("g/m") && name.contains("/m"))
        .cloned()
        .collect();
    let mut changed = 0;
    for name in names {
        let own = other.get_mut(&name).unwrap();
        changed += usize::from(own.value != 0.0);
        own.value *= 1.0 + growth;
    }
    assert_eq!(changed, 8, "{:?}", params.keys());
    other
}

#[test]
fn flipping_ratios_give_the_amplitude_of_the_moments() {
    let flipping = Flipping {
        field: [0.0, 1.0, 1.0],
        polarization: 0.93,
        flipper: 0.98,
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
    };
    let all = sphere(&[], &[0], 1.0);
    let (mut setup, params) = crystal(phase(&[[0.0; 3]], false), all, Some(flipping));
    let same = map(&setup, &params, &wanted(MapKind::Difference)).unwrap();
    assert!(same.rms < 1.0e-9, "{}", same.rms);
    retake(&mut setup, &grow(&params, 0.05));
    let found = map(&setup, &params, &wanted(MapKind::Difference)).unwrap();
    assert_eq!(found.unmeasured, 0);
    assert!(found.amplitudes().count() > 100);
    grown_by(0.05, &found, |_| true);

    // Of 1 -4 -3 alone the other solution, 1.157, is nearer to the model.
    retake(&mut setup, &grow(&params, 0.2));
    let found = map(&setup, &params, &wanted(MapKind::Difference)).unwrap();
    grown_by(0.2, &found, |hkl| hkl.map(i32::abs) == [1, 4, 3]);

    let error = map(&setup, &params, &Synthesis::default()).unwrap_err();
    assert!(
        error.to_string().contains("ask for the map of the moment"),
        "{error}"
    );
}

#[test]
fn half_the_wavelength_tells_no_amplitude_of_its_own() {
    let flipping = Flipping {
        field: [0.0, 1.0, 1.0],
        polarization: 0.93,
        flipper: 0.98,
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
    };
    let own = phase(&[[0.0; 3]], false);
    let (mut setup, mut params) = crystal(own, sphere(&[], &[0], 1.0), Some(flipping));
    let amplitudes = |setup: &mut Setup, params: &Params| {
        retake(setup, &grow(params, 0.05));
        let found = map(setup, params, &wanted(MapKind::Difference)).unwrap();
        assert_eq!(found.unmeasured, 0);
        found.amplitudes().map(|own| own.hkl).collect::<Vec<_>>()
    };
    let without = amplitudes(&mut setup, &params);
    let mut list = IntensityList::of(&setup).unwrap();
    list.half_wavelength = true;
    setup.terms = vec![TermSpec::Intensities(list).build(&setup.phases).unwrap()];
    let mut half = initial_parameters(&setup).unwrap();
    let mut half = half.remove("pattern/half_wavelength").unwrap();
    half.value = 0.02;
    params.insert("pattern/half_wavelength".into(), half);
    assert_eq!(amplitudes(&mut setup, &params), without);
}

/// The nuclei are in the same intensities, whose share is that of the model.
#[test]
fn the_nuclear_and_the_magnetic_map_of_a_list_are_apart() {
    let all = sphere(&[], &[0], 1.0);
    let (setup, params) = crystal(phase(&[[0.0; 3]], false), all, None);
    for of in [MapOf::Scattering, MapOf::Moment { along: None }] {
        let of = |kind| Synthesis {
            of,
            kind,
            ..Synthesis::default()
        };
        let observed = map(&setup, &params, &of(MapKind::Observed)).unwrap();
        let calculated = map(&setup, &params, &of(MapKind::Calculated)).unwrap();
        assert!(observed.rms > 0.01);
        for (a, b) in observed.amplitudes().zip(calculated.amplitudes()) {
            assert!((0..2).all(|i| (a.factor[i] - b.factor[i]).abs() < 1.0e-6));
        }
    }
}

#[test]
fn an_atom_the_model_of_a_list_lacks_is_the_first_peak() {
    let mut whole = phase(&[[0.0; 3]], false);
    whole.magnetic = None;
    let (mut setup, params) = crystal(whole, sphere(&[], &[0], 0.8), None);
    let mut less = params.clone();
    less.get_mut("g/O1/occ").unwrap().value = 0.0;
    let data = Arc::make_mut(&mut setup.data);
    data.sigma = Some(data.intensity.iter().map(|y| 0.01 * y + 1.0e-3).collect());
    setup.weighting = None;
    let found = map(&setup, &less, &Synthesis::default()).unwrap();
    let first = &found.peaks[0];
    let (label, away) = first.nearest.clone().unwrap();
    assert!(label == "O1" && away < 0.1, "{first:?}");
    assert!(
        found
            .amplitudes()
            .all(|own| own.esd.is_some_and(|esd| esd > 0.0))
    );
}

/// By the shortest of the vectors to all cells around.
#[test]
fn peaks_have_the_distances_to_each_other() {
    let mut whole = phase(&[[0.0; 3]], false);
    whole.magnetic = None;
    let (setup, params) = crystal(whole, sphere(&[], &[0], 0.8), None);
    let wanted = Synthesis {
        kind: MapKind::Calculated,
        peaks: 3,
        ..Synthesis::default()
    };
    let found = map(&setup, &params, &wanted).unwrap();
    assert_eq!(found.peaks.len(), 3);
    for own in &found.peaks {
        let mut expected = Vec::new();
        for (n, other) in found.peaks.iter().enumerate() {
            for step in 0..343 {
                let step = [step % 7, step / 7 % 7, step / 49].map(|s| f64::from(s) - 3.0);
                let way = std::array::from_fn(|i| other.xyz[i] + step[i] - own.xyz[i]);
                let way = sum(edges(), way);
                let distance = dot(way, way).sqrt();
                if (0.01..=3.5).contains(&distance) {
                    expected.push((distance, n));
                }
            }
        }
        expected.sort_by(|a, b| a.0.total_cmp(&b.0));
        expected.truncate(6);
        assert!(!expected.is_empty());
        assert_eq!(own.others.len(), expected.len());
        for (found, (distance, _)) in own.others.iter().zip(&expected) {
            assert!((found.distance - distance).abs() < 1.0e-9);
            let near = |(d, n): &(f64, usize)| (d - distance).abs() < 1.0e-9 && *n == found.peak;
            assert!(expected.iter().any(near));
        }
    }
}

#[test]
fn what_has_no_map_of_its_moments_is_refused() {
    let refused =
        |phase: Phase, waves: &[Vector], satellite: i32, wanted: &Synthesis, why: &str| {
            let (setup, params) = crystal(phase, sphere(waves, &[satellite], 1.5), None);
            let error = map(&setup, &params, wanted).unwrap_err().to_string();
            assert!(error.contains(why), "{error}");
        };
    let zero = [[0.0; 3]];
    let own = wanted(MapKind::Observed);
    let mut plain = phase(&zero, false);
    plain.magnetic = None;
    refused(plain, &[], 0, &own, "it has no magnetic structure");
    refused(
        phase(&zero, false),
        &[],
        0,
        &wanted(MapKind::Patterson),
        "Patterson",
    );
    let away = [[0.1234, 0.0, 0.0]];
    refused(
        phase(&away, true),
        &away,
        1,
        &own,
        "do not repeat within 12 cells",
    );
    let nowhere = Synthesis {
        of: MapOf::Moment {
            along: Some([0.0; 3]),
        },
        ..own
    };
    refused(phase(&zero, false), &[], 0, &nowhere, "not all 0");

    let beam = Flipping {
        field: AXIS,
        polarization: 0.9,
        flipper: 1.0,
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
    };
    let (mut setup, _) = crystal(phase(&zero, false), sphere(&[], &[0], 1.5), Some(beam));
    let opposite = MagneticDomain {
        rotation: [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
        turns_atoms: false,
        conjugate: false,
        amplitudes: 0,
    };
    let mut of_powder = setup.clone();
    let mut list = IntensityList::of(&setup).unwrap();
    list.kind = ListKind::Powder;
    of_powder.terms = vec![TermSpec::Intensities(list).build(&setup.phases).unwrap()];
    let error = map(&of_powder, &initial_parameters(&setup).unwrap(), &own).unwrap_err();
    assert!(error.to_string().contains("of a powder"), "{error}");

    let domains = TermSpec::MagneticDomains {
        phase: 0,
        domains: vec![opposite],
    };
    setup.terms.push(domains.build(&setup.phases).unwrap());
    let params = initial_parameters(&setup).unwrap();
    let error = map(&setup, &params, &own).unwrap_err().to_string();
    assert!(error.contains("each of its magnetic domains"), "{error}");
}
