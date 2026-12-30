//! Flipping ratios against a sum over the atoms in Cartesian components.

use std::f64::consts::{PI, TAU};
use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{
    BasisVector, Component, Control, EngineError, Extinction, ExtinctionModel, Flipping,
    FourierMoment, IntensityList, Line, ListFile, ListKind, Magnetic, MagneticAtom, MagneticCurve,
    MagneticFormFactor, MagneticSite, Moments, Multipole, OrbitalCoefficient, OrbitalRadial,
    Orbitals, Param, Params, Phase, RadialTerm, Radiation, SOrbital, Sampling, Setup,
    SlaterDensity, SlaterMultipole, State, Status, TermSpec, Weighting, calculate,
    initial_parameters, rietveld,
};
use braggfit::io::{Intensities, IntensityFormat, Pattern};
use braggfit::magnetic::Complex64;

/// γr₀/2 (fm), from the constants of CODATA 2018.
const PER_MAGNETON: f64 = 1.913_042_73 * 2.817_940_326_2 / 2.0;
const LENGTHS: [[f64; 2]; 3] = [[9.4, 1.3], [2.8, 0.0], [5.8, 0.0]];
const PLACES: [[f64; 3]; 3] = [[0.15, 0.22, 0.31], [0.4, 0.1, 0.7], [0.6, 0.35, 0.12]];
const MOMENTS: [[f64; 3]; 3] = [[1.2, -0.7, 2.1], [0.4, 1.5, -0.3], [0.0, 0.6, 1.1]];
const U_ISO: [f64; 3] = [0.012, 0.009, 0.015];
const WIDE: [f64; 2] = [1.0, 11.0];
const CELL: [f64; 6] = [5.0, 6.0, 7.0, 82.0, 97.0, 108.0];
const FIELD: [f64; 3] = [1.0, -2.0, 1.0];
const LABELS: [&str; 3] = ["Pb1", "S1", "O1"];

fn phase() -> Phase {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/engine/data/oblique.cif");
    let mut phase = Phase::from_cif("g", &path).unwrap();
    phase.set_anisotropic(|_| false).unwrap();
    phase.lengths = (LABELS.iter().zip(LENGTHS))
        .map(|(label, b)| ((*label).to_owned(), b.into()))
        .collect();
    let form_factor = MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [WIDE, [0.0; 2], [0.0; 2]],
        constant: 0.0,
    }]);
    let atoms = LABELS
        .iter()
        .zip(MOMENTS)
        .map(|(label, real)| MagneticAtom {
            name: format!("m{label}"),
            site: (*label).to_owned(),
            image: "x,y,z".into(),
            form_factor: form_factor.clone(),
            multipoles: Vec::new(),
            moments: vec![FourierMoment {
                real,
                imaginary: [0.0; 3],
            }],
            form: braggfit::engine::MomentForm::Components,
        });
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: Vec::new(),
        moments: Moments::Atoms(atoms.collect()),
    });
    phase
}

fn hkls() -> Vec<[i32; 3]> {
    let all = (-3..=3).flat_map(|h| (-3..=3).flat_map(move |k| (0..=4).map(move |l| [h, k, l])));
    all.filter(|hkl| *hkl != [0; 3]).collect()
}

fn setup(flipping: Flipping) -> Setup {
    let hkls = hkls();
    let mut setup = Setup {
        data: Arc::new(Pattern {
            two_theta: (1..=hkls.len()).map(|n| n as f64).collect(),
            intensity: vec![1.0; hkls.len()],
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(0.8)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase()],
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 60,
        terms: Vec::new(),
    };
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: Some(flipping),
        observations: Arc::new(
            (hkls.into_iter())
                .map(|hkl| {
                    vec![Component {
                        hkl,
                        ..Component::default()
                    }]
                })
                .collect(),
        ),
    });
    setup.terms = vec![list.build(&setup.phases).unwrap()];
    setup
}

fn beam(polarization: f64, flipper: f64) -> Flipping {
    Flipping {
        field: FIELD,
        polarization,
        flipper,
        listed_nuclei: false,
        twin_fields: Vec::new(),
        angle: None,
    }
}

fn started(setup: &Setup) -> Params {
    let mut params = initial_parameters(setup).unwrap();
    for (label, u) in LABELS.iter().zip(U_ISO) {
        params.get_mut(&format!("g/{label}/uiso")).unwrap().value = u;
    }
    params
}

type Vector = [f64; 3];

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

fn reciprocal() -> [Vector; 3] {
    let direct = edges();
    let volume = dot(direct[0], cross(direct[1], direct[2]));
    std::array::from_fn(|a| cross(direct[(a + 1) % 3], direct[(a + 2) % 3]).map(|c| c / volume))
}

fn inverse_spacing(hkl: [i32; 3]) -> f64 {
    let q = sum(reciprocal(), hkl.map(f64::from));
    dot(q, q).sqrt()
}

/// |⟨out|A|in⟩|² for a spin along the field and one against it, each kept and turned, with
/// A = N + σ·M⊥ and the phases of a plane wave exp(ik·r), so with exp(-2πi h·r) for h = k_f - k_i.
fn channels(hkl: [i32; 3]) -> [[f64; 2]; 2] {
    channels_of(hkl.map(f64::from), FIELD, &[[0.0; 3]], |site, _| {
        MOMENTS[site]
    })
}

/// As [`channels`], for the mean of the cells at these places, each with moments of its own.
fn channels_of(
    hkl: Vector,
    field: Vector,
    cells: &[Vector],
    moments: impl Fn(usize, Vector) -> Vector,
) -> [[f64; 2]; 2] {
    channels_along(unit(sum(reciprocal(), hkl)), hkl, field, cells, moments)
}

/// As [`channels_of`], with the scattering vector `along` from the moments and the field.
fn channels_along(
    along: Vector,
    hkl: Vector,
    field: Vector,
    cells: &[Vector],
    moments: impl Fn(usize, Vector) -> Vector,
) -> [[f64; 2]; 2] {
    let direct = edges();
    let q = sum(reciprocal(), hkl);
    let square = dot(q, q);
    let f = WIDE[0] * (-WIDE[1] * square / 4.0).exp();
    let (mut n, mut m) = (Complex64::ZERO, [Complex64::ZERO; 3]);
    for (site, &cell) in (0..3).flat_map(|site| cells.iter().map(move |cell| (site, cell))) {
        let turns: f64 = (0..3).map(|a| hkl[a] * (PLACES[site][a] + cell[a])).sum();
        let damped = (-2.0 * PI * PI * U_ISO[site] * square).exp() / cells.len() as f64;
        let wave = Complex64::from_polar(damped, -TAU * turns);
        // An absorbing length is b - ib″ for such waves.
        n += wave * Complex64::new(LENGTHS[site][0], -LENGTHS[site][1]);
        let moment = sum(direct.map(unit), moments(site, cell));
        let normal = dot(along, moment);
        for i in 0..3 {
            m[i] += wave * PER_MAGNETON * f * (moment[i] - normal * along[i]);
        }
    }
    let i = Complex64::i();
    let matrix = [[n + m[2], m[0] - i * m[1]], [m[0] + i * m[1], n - m[2]]];
    let [x, y, z] = unit(sum(direct, field));
    // Of the spin along the field and against it.
    let up = [Complex64::from(1.0 + z), Complex64::new(x, y)];
    let down = [Complex64::new(-x, y), Complex64::from(1.0 + z)];
    let size = |spin: [Complex64; 2]| spin.iter().map(Complex64::norm_sqr).sum::<f64>();
    [[up, down], [down, up]].map(|[spin, other]| {
        let out = matrix.map(|row| row[0] * spin[0] + row[1] * spin[1]);
        [spin, other].map(|to| {
            let found = to[0].conj() * out[0] + to[1].conj() * out[1];
            found.norm_sqr() / (size(spin) * size(to))
        })
    })
}

/// Of a beam of polarization `p` along the field, each part weakened by `y` of its own |F|².
fn intensity(hkl: [i32; 3], p: f64, y: impl Fn(f64) -> f64) -> f64 {
    let [up, down] =
        channels(hkl).map(|parts| parts.map(|part| part * y(part)).iter().sum::<f64>());
    0.5 * ((1.0 + p) * up + (1.0 - p) * down)
}

#[test]
fn ratios_are_those_of_spins_on_the_moments() {
    for (polarization, flipper) in [(1.0, 1.0), (0.93, 0.96), (0.9, 1.0 / 0.9)] {
        let setup = setup(beam(polarization, flipper));
        let found = calculate(&setup, &started(&setup)).unwrap().calculated;
        let mut spread = 0.0_f64;
        for (hkl, found) in hkls().into_iter().zip(found) {
            let of = |p: f64| intensity(hkl, p, |_| 1.0);
            let truth = of(polarization) / of(-polarization * flipper);
            assert!(
                (found / truth - 1.0).abs() < 1.0e-7,
                "{hkl:?}: {found} for {truth}"
            );
            spread = spread.max((truth - 1.0).abs());
        }
        assert!(spread > 0.5);
    }
}

const LATE: [[f64; 3]; 3] = [[0.6, 1.4, -0.5], [-0.9, 0.2, 0.8], [1.3, -0.4, 0.0]];

/// Two satellites of every reflection, hkl + k and hkl - k.
fn with_wave(wave: Vector, imaginary: [Vector; 3]) -> Setup {
    let mut setup = setup(beam(0.93, 0.96));
    let magnetic = setup.phases[0].magnetic.as_mut().unwrap();
    magnetic.waves = vec![wave];
    let Moments::Atoms(atoms) = &mut magnetic.moments else {
        unreachable!()
    };
    for (atom, late) in atoms.iter_mut().zip(imaginary) {
        atom.moments[0].imaginary = late;
    }
    let mut list = IntensityList::of(&setup).unwrap();
    let both = hkls().into_iter().flat_map(|hkl| {
        [1, -1].map(|satellite| {
            vec![Component {
                hkl,
                satellite,
                ..Component::default()
            }]
        })
    });
    list.observations = Arc::new(both.collect());
    let count = list.observations.len();
    setup.data = Arc::new(Pattern {
        two_theta: (1..=count).map(|n| n as f64).collect(),
        intensity: vec![1.0; count],
        sigma: None,
    });
    setup.terms = vec![TermSpec::Intensities(list).build(&setup.phases).unwrap()];
    setup
}

/// The moment of the cell at l is that of R cos 2πk·l + I sin 2πk·l.
#[test]
fn ratios_of_satellites_are_those_of_spins_on_the_moments_of_many_cells() {
    for (wave, late) in [([0.25, 0.0, 0.5], LATE), ([0.5, 0.0, 0.5], [[0.0; 3]; 3])] {
        let setup = with_wave(wave, late);
        let found = calculate(&setup, &started(&setup)).unwrap().calculated;
        let cells = (0..4).flat_map(|a| [0.0, 1.0].map(|c| [f64::from(a), 0.0, c]));
        let cells: Vec<_> = cells.collect();
        let signs = hkls()
            .into_iter()
            .flat_map(|hkl| [1.0, -1.0].map(|n| (hkl, n)));
        let (mut spread, mut apart) = (0.0_f64, 0.0_f64);
        let mut last = 1.0;
        for ((hkl, sign), found) in signs.zip(found) {
            let q = std::array::from_fn(|i| f64::from(hkl[i]) + sign * wave[i]);
            let [up, down] = channels_of(q, FIELD, &cells, |site, cell| {
                let (sin, cos) = (TAU * dot(wave, cell)).sin_cos();
                std::array::from_fn(|i| MOMENTS[site][i] * cos + late[site][i] * sin)
            })
            .map(|parts| parts.iter().sum::<f64>());
            let of = |p: f64| (1.0 + p) * up + (1.0 - p) * down;
            let truth = of(0.93) / of(-0.93 * 0.96);
            assert!(
                (found / truth - 1.0).abs() < 1.0e-7,
                "{hkl:?} {sign}: {found} for {truth}"
            );
            spread = spread.max((truth - 1.0).abs());
            if sign < 0.0 {
                apart = apart.max((truth - last).abs());
            }
            last = truth;
        }
        assert!(spread > 0.3 && apart > 0.1, "{spread} {apart}");
    }
}

/// The hand of the moments, which the intensities alone leave open.
#[test]
fn a_fit_to_the_ratios_of_satellites_finds_the_moments() {
    let mut setup = with_wave([0.13, 0.0, 0.21], LATE);
    let truth = started(&setup);
    let ratios = calculate(&setup, &truth).unwrap().calculated;
    setup.data = Arc::new(Pattern {
        two_theta: setup.data.two_theta.clone(),
        sigma: Some(ratios.iter().map(|r| 0.01 * r).collect()),
        intensity: ratios,
    });
    let mut params = truth.clone();
    let freed = ["g/mS1/mx", "g/mS1/my", "g/mS1/mz", "g/mS1/ix", "g/mO1/iy"];
    for name in freed {
        let one = params.get_mut(name).unwrap();
        one.value += 0.2;
        one.state = State::Free {
            min: Some(-20.0),
            max: Some(20.0),
        };
    }
    let fitted = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(fitted.status, Status::Converged);
    for name in freed {
        let found = fitted.values.iter().find(|v| v.name == name).unwrap();
        let off = (found.value - truth[name].value) / found.esd.unwrap();
        assert!(off.abs() < 1.0e-3, "{name}: {off} esd");
    }
}

#[test]
fn basis_vectors_give_the_ratios_of_the_moments() {
    let mut atoms = setup(beam(0.93, 0.96));
    let mut modes = atoms.clone();
    let magnetic = modes.phases[0].magnetic.as_mut().unwrap();
    let Moments::Atoms(own) = &magnetic.moments else {
        unreachable!()
    };
    let sites = own.iter().map(|atom| MagneticSite {
        name: atom.name.clone(),
        site: atom.site.clone(),
        images: vec![atom.image.clone()],
        form_factor: atom.form_factor.clone(),
        multipoles: Vec::new(),
        modes: vec![BasisVector {
            wave: 0,
            amplitudes: vec![atom.moments[0].real.map(|c| [c / 2.0, 0.0])],
            domains: Vec::new(),
            real: 2.0,
            imaginary: 0.0,
        }],
    });
    magnetic.moments = Moments::Modes(sites.collect());
    let of = |setup: &Setup| calculate(setup, &started(setup)).unwrap().calculated;
    for is_powder in [false, true] {
        if is_powder {
            of_powder(&mut atoms, Some(60.0));
            of_powder(&mut modes, Some(60.0));
        }
        for (one, other) in of(&atoms).iter().zip(of(&modes)) {
            assert!((one / other - 1.0).abs() < 1.0e-12);
        }
    }
}

#[test]
fn a_fit_finds_the_moments_and_takes_no_notice_of_the_scale() {
    let mut setup = setup(beam(0.93, 0.96));
    let truth = started(&setup);
    let ratios = calculate(&setup, &truth).unwrap().calculated;
    setup.data = Arc::new(Pattern {
        two_theta: setup.data.two_theta.clone(),
        sigma: Some(ratios.iter().map(|r| 0.01 * r).collect()),
        intensity: ratios,
    });
    let mut params = truth.clone();
    let free = State::Free {
        min: Some(-20.0),
        max: Some(20.0),
    };
    let mut freed = Vec::new();
    for label in LABELS {
        for part in ["mx", "my", "mz"] {
            let name = format!("g/m{label}/{part}");
            let value = truth[&name].value;
            let value = value + 0.2;
            params.insert(
                name.clone(),
                Param {
                    value,
                    state: free.clone(),
                },
            );
            freed.push(name);
        }
    }
    let fitted = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(fitted.status, Status::Converged);
    for name in freed {
        let found = fitted.values.iter().find(|v| v.name == name).unwrap();
        let off = (found.value - truth[&name].value) / found.esd.unwrap();
        assert!(off.abs() < 1.0e-3, "{name}: {off} esd");
    }
    let of = |scale: f64| {
        let mut params = truth.clone();
        params.get_mut("g/scale").unwrap().value = scale;
        calculate(&setup, &params).unwrap().calculated
    };
    for (one, other) in of(1.0).iter().zip(of(7.0)) {
        assert!((one / other - 1.0).abs() < 1.0e-12);
    }
}

/// A hybrid of s and p, a d orbital with a complex coefficient and Slater functions of l = 0 and 3,
/// each away from the truth at the start.
#[test]
fn a_fit_finds_the_density_in_the_atoms() {
    let mut setup = setup(beam(0.93, 0.96));
    let Moments::Atoms(atoms) = &mut setup.phases[0].magnetic.as_mut().unwrap().moments else {
        unreachable!()
    };
    let coefficient = |m, real, imaginary| OrbitalCoefficient { m, real, imaginary };
    let curves = [
        MagneticCurve::Orbitals(Box::new(Orbitals {
            degree: 1,
            radial: OrbitalRadial::Slater {
                power: 1,
                zeta: 3.0,
            },
            coefficients: vec![coefficient(0, 1.0, None), coefficient(-1, 0.3, None)],
            s: Some(SOrbital {
                radial: OrbitalRadial::Slater {
                    power: 1,
                    zeta: 3.0,
                },
                real: 0.3,
                imaginary: None,
            }),
            axes: Some([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]),
        })),
        MagneticCurve::Orbitals(Box::new(Orbitals {
            degree: 2,
            radial: OrbitalRadial::Hydrogen {
                shell: 3,
                zeta: 3.0,
            },
            coefficients: vec![coefficient(0, 1.0, None), coefficient(2, 0.3, Some(0.3))],
            s: None,
            axes: None,
        })),
        MagneticCurve::Slater(SlaterDensity {
            power: 2,
            zeta: 5.0,
        }),
    ];
    for (atom, curve) in atoms.iter_mut().zip(curves) {
        atom.form_factor.curve = curve;
    }
    atoms[2].multipoles = vec![Multipole::Slater {
        slater: SlaterMultipole {
            order: 3,
            power: 4,
            zeta: 5.0,
        },
    }];
    let start = started(&setup);
    let own = start.keys().filter(|name| {
        let mut parts = name.split('/').skip(1);
        parts.next().is_some_and(|atom| atom.starts_with('m'))
            && parts.next().is_some_and(|own| {
                own.starts_with("orbital")
                    || own.starts_with("multipole")
                    || own.starts_with("zeta")
            })
    });
    let own: Vec<String> = own.cloned().collect();
    assert_eq!(own.len(), 3 + 1 + 3 + 1 + 8);
    let mut truth = start.clone();
    for (n, name) in own.iter().enumerate() {
        truth.get_mut(name).unwrap().value += if n % 2 == 0 { 0.2 } else { -0.15 };
    }
    let ratios = calculate(&setup, &truth).unwrap().calculated;
    setup.data = Arc::new(Pattern {
        two_theta: setup.data.two_theta.clone(),
        sigma: Some(ratios.iter().map(|r| 0.01 * r).collect()),
        intensity: ratios,
    });
    let mut params = start;
    for name in &own {
        params.get_mut(name).unwrap().state = State::Free {
            min: None,
            max: None,
        };
    }
    let mut inverted = params.clone();
    let zeta = own.iter().rfind(|name| name.ends_with("/zeta")).unwrap();
    inverted.get_mut(zeta).unwrap().value = -5.0;
    let error = rietveld(&setup, &inverted, &Control::default()).unwrap_err();
    let error = error.to_string();
    assert!(error.contains(&format!("{zeta} starts at -5")), "{error}");
    let fitted = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(fitted.status, Status::Converged);
    for name in own {
        let found = fitted.values.iter().find(|v| v.name == name).unwrap();
        let off = (found.value - truth[&name].value) / found.esd.unwrap();
        assert!(off.abs() < 1.0e-2, "{name}: {off} esd");
    }
}

fn halved(mut setup: Setup) -> Setup {
    let mut list = IntensityList::of(&setup).unwrap();
    list.half_wavelength = true;
    let list = TermSpec::Intensities(list).build(&setup.phases).unwrap();
    setup.terms[0] = list;
    setup
}

const HALF: &str = "pattern/half_wavelength";

#[test]
fn half_the_wavelength_adds_to_both_intensities_of_a_ratio() {
    const X: f64 = 5.0;
    const SHARE: f64 = 0.03;
    let (polarization, flipper) = (0.93, 0.96);
    let mut setup = halved(setup(beam(polarization, flipper)));
    let term = Extinction::new(0, &setup.phases[0], ExtinctionModel::Empirical, X);
    setup.terms.push(Arc::new(term));
    let mut params = started(&setup);
    params.get_mut(HALF).unwrap().value = SHARE;
    let found = calculate(&setup, &params).unwrap().calculated;
    params.get_mut(HALF).unwrap().value = 0.0;
    let without = calculate(&setup, &params).unwrap().calculated;
    let of = |hkl: [i32; 3], wavelength: f64, p: f64| {
        let sin = 0.5 * wavelength * inverse_spacing(hkl);
        let sin_two = 2.0 * sin * (1.0 - sin * sin).sqrt();
        intensity(hkl, p, |square| {
            let x = 1.0e-3 * X * square * wavelength.powi(3) / sin_two;
            (1.0 + x).sqrt().recip()
        })
    };
    let wavelength = setup.lines[0].wavelength;
    let mut change = 0.0_f64;
    for ((hkl, found), without) in hkls().into_iter().zip(found).zip(without) {
        let [up, down] = [polarization, -polarization * flipper]
            .map(|p| of(hkl, wavelength, p) + SHARE * of(hkl.map(|i| 2 * i), 0.5 * wavelength, p));
        let truth = up / down;
        assert!(
            (found / truth - 1.0).abs() < 1.0e-7,
            "{hkl:?}: {found} for {truth}"
        );
        change = change.max((found / without - 1.0).abs());
    }
    assert!(change > 0.02, "{change}");
}

#[test]
fn a_fit_of_ratios_finds_the_share_of_half_the_wavelength() {
    let mut setup = halved(setup(beam(0.93, 0.96)));
    let mut truth = started(&setup);
    truth.get_mut(HALF).unwrap().value = 0.03;
    let ratios = calculate(&setup, &truth).unwrap().calculated;
    setup.data = Arc::new(Pattern {
        two_theta: setup.data.two_theta.clone(),
        sigma: Some(ratios.iter().map(|r| 0.01 * r).collect()),
        intensity: ratios,
    });
    let mut params = truth.clone();
    let mut freed = vec![(HALF.to_owned(), -0.03)];
    for label in LABELS {
        let parts = ["mx", "my", "mz"].into_iter();
        freed.extend(parts.map(|part| (format!("g/m{label}/{part}"), 0.2)));
    }
    for (name, off) in &freed {
        let param = params.get_mut(name).unwrap();
        param.value += off;
        param.state = State::Free {
            min: Some(-20.0),
            max: Some(20.0),
        };
    }
    let fitted = rietveld(&setup, &params, &Control::default()).unwrap();
    assert_eq!(fitted.status, Status::Converged);
    for (name, _) in freed {
        let found = fitted.values.iter().find(|v| v.name == name).unwrap();
        let off = (found.value - truth[&name].value) / found.esd.unwrap();
        assert!(off.abs() < 1.0e-3, "{name}: {off} esd");
    }
}

/// The mean over a beam comes after the extinction, and is not the extinction of a mean.
#[test]
fn every_state_of_the_spin_has_its_own_extinction() {
    const X: f64 = 5.0;
    for (polarization, flipper) in [(1.0, 1.0), (0.7, 0.85)] {
        let mut setup = setup(beam(polarization, flipper));
        let term = Extinction::new(0, &setup.phases[0], ExtinctionModel::Empirical, X);
        setup.terms.push(Arc::new(term));
        let found = calculate(&setup, &started(&setup)).unwrap().calculated;
        let wavelength = setup.lines[0].wavelength;
        let (up, down) = (polarization, -polarization * flipper);
        let mut apart = 0.0_f64;
        for (hkl, found) in hkls().into_iter().zip(found) {
            let sin = 0.5 * wavelength * inverse_spacing(hkl);
            let sin_two = 2.0 * sin * (1.0 - sin * sin).sqrt();
            let y = |square: f64| {
                let x = 1.0e-3 * X * square * wavelength.powi(3) / sin_two;
                (1.0 + x).sqrt().recip()
            };
            let truth = intensity(hkl, up, y) / intensity(hkl, down, y);
            assert!(
                (found / truth - 1.0).abs() < 1.0e-7,
                "{hkl:?}: {found} for {truth}"
            );
            let mixed = |p: f64| {
                let square = intensity(hkl, p, |_| 1.0);
                square * y(square)
            };
            apart = apart.max((mixed(up) / mixed(down) / truth - 1.0).abs());
        }
        assert!(apart > 0.02, "{apart}");
    }
}

fn refusal(change: impl Fn(&mut Setup, &mut IntensityList)) -> String {
    let mut setup = setup(beam(1.0, 1.0));
    let mut list = IntensityList::of(&setup).unwrap();
    change(&mut setup, &mut list);
    let list = TermSpec::Intensities(list);
    let made = list.build(&setup.phases).and_then(|list| {
        setup.terms = vec![list];
        let params: Result<Params, EngineError> = initial_parameters(&setup);
        calculate(&setup, &params?)
    });
    made.unwrap_err().to_string()
}

fn of_powder(setup: &mut Setup, angle: Option<f64>) {
    let mut list = IntensityList::of(setup).unwrap();
    list.kind = ListKind::Powder;
    list.flipping.as_mut().unwrap().angle = angle;
    setup.terms = vec![TermSpec::Intensities(list).build(&setup.phases).unwrap()];
}

/// The crystals lie at every angle about the scattering vector, with either of hkl and -h-k-l along
/// it, and each has its moments in the same place to the field.
#[test]
fn ratios_of_a_powder_are_those_of_the_mean_over_its_crystals() {
    let (p, f) = (0.93, 0.96);
    let to_field = unit(sum(edges(), FIELD));
    let first = unit(cross(to_field, [0.3, 0.5, -0.2]));
    let second = cross(to_field, first);
    let mut before: Option<Vec<f64>> = None;
    for angle in [None, Some(60.0), Some(145.0)] {
        let mut setup = setup(beam(p, f));
        of_powder(&mut setup, angle);
        let found = calculate(&setup, &started(&setup)).unwrap().calculated;
        let (sin, cos) = angle.unwrap_or(90.0).to_radians().sin_cos();
        for (hkl, found) in hkls().into_iter().zip(&found) {
            let mut mean = [0.0; 2];
            for (sign, step) in (0..8).flat_map(|step| [(1, step), (-1, step)]) {
                let (y, x) = (TAU * f64::from(step) / 8.0).sin_cos();
                let along = sum([first, second, to_field], [sin * x, sin * y, cos]);
                let q = hkl.map(|i| f64::from(sign * i));
                let own = channels_along(along, q, FIELD, &[[0.0; 3]], |site, _| MOMENTS[site]);
                (mean.iter_mut().zip(own)).for_each(|(sum, own)| *sum += own[0] + own[1]);
            }
            let of = |p: f64| (1.0 + p) * mean[0] + (1.0 - p) * mean[1];
            let truth = of(p) / of(-p * f);
            assert!(
                (found / truth - 1.0).abs() < 1.0e-7,
                "{hkl:?} at {angle:?}: {found} for {truth}"
            );
        }
        let other = |own: &Vec<f64>| own.iter().zip(&found).any(|(a, b)| (a - b).abs() > 0.1);
        assert!(before.is_none_or(|own| other(&own)));
        before = Some(found);
    }
}

#[test]
fn satellites_of_a_powder_do_not_tell_the_sense_of_a_helix() {
    let mut setup = with_wave([0.0, 0.0, 0.31], LATE);
    let crystal = calculate(&setup, &started(&setup)).unwrap().calculated;
    assert!(crystal.iter().any(|ratio| (ratio - 1.0).abs() > 0.1));
    of_powder(&mut setup, None);
    let powder = calculate(&setup, &started(&setup)).unwrap().calculated;
    assert!(powder.iter().all(|ratio| (ratio - 1.0).abs() < 1.0e-12));
}

#[test]
fn a_ratio_that_makes_no_sense_is_refused() {
    let flipping = |list: &mut IntensityList, change: fn(&mut Flipping)| {
        change(list.flipping.as_mut().unwrap());
    };
    type Change<'a> = &'a dyn Fn(&mut Setup, &mut IntensityList);
    let cases: [(Change, &str); 11] = [
        (
            &|_, list| flipping(list, |own| own.angle = Some(90.0)),
            "of a crystal have the angle",
        ),
        (
            &|_, list| {
                list.kind = ListKind::Powder;
                flipping(list, |own| own.angle = Some(180.0));
            },
            "below 180°",
        ),
        (
            &|_, list| {
                list.kind = ListKind::Powder;
                flipping(list, |own| own.listed_nuclei = true);
            },
            "no amplitudes of the nuclei",
        ),
        (
            &|setup, _| setup.radiation = Radiation::XRay { polarization: 0.5 },
            "are of neutrons",
        ),
        (
            &|_, list| flipping(list, |own| own.field = [0.0; 3]),
            "direction of the field",
        ),
        (
            &|_, list| flipping(list, |own| own.polarization = 1.1),
            "a polarization above 0",
        ),
        (
            &|setup, _| setup.phases[0].magnetic = None,
            "one phase with moments",
        ),
        (
            &|setup, _| {
                setup.phases[0].magnetic.as_mut().unwrap().waves = vec![[0.0, 0.0, 0.5]];
            },
            "no moments with k = 0",
        ),
        (
            &|setup, list| {
                setup.phases[0].magnetic.as_mut().unwrap().waves = vec![[0.0, 0.0, 1.0]];
                Arc::make_mut(&mut list.observations)[0][0].satellite = 1;
            },
            "the two interfere",
        ),
        (
            &|_, list| {
                let own = &mut Arc::make_mut(&mut list.observations)[0][0];
                (own.satellite, own.partial) = (1, [1.0, 0.0]);
                list.flipping.as_mut().unwrap().listed_nuclei = true;
            },
            "for a satellite, which has none",
        ),
        (
            &|_, list| Arc::make_mut(&mut list.observations)[0][0].domain = 1,
            "need twin_fields",
        ),
    ];
    for (change, reason) in cases {
        let said = refusal(change);
        assert!(said.contains(reason), "{said} for {reason}");
    }
}

/// Every place has one reflection of the first crystal and another of its twin, which has the field
/// along other axes.
#[test]
fn ratios_of_twins_have_the_two_intensities_of_both_crystals() {
    let fields = [FIELD, [0.4, 1.0, -0.3]];
    let share = 0.3;
    let mut setup = setup(Flipping {
        twin_fields: vec![fields[1]],
        ..beam(0.93, 0.96)
    });
    let mut list = IntensityList::of(&setup).unwrap();
    let other = |[h, k, l]: [i32; 3]| [k, h, -l];
    for all in Arc::make_mut(&mut list.observations) {
        let first = all[0];
        all.push(Component {
            hkl: other(first.hkl),
            domain: 1,
            ..first
        });
    }
    setup.terms = vec![TermSpec::Intensities(list).build(&setup.phases).unwrap()];
    let mut params = started(&setup);
    params.get_mut("g/twin2").unwrap().value = share;
    let found = calculate(&setup, &params).unwrap().calculated;
    let mut spread = 0.0_f64;
    for (hkl, found) in hkls().into_iter().zip(found) {
        let of = |p: f64| {
            let parts = [(hkl, 1.0 - share), (other(hkl), share)]
                .into_iter()
                .zip(fields);
            let parts = parts.map(|((hkl, share), field)| {
                let q = hkl.map(f64::from);
                let own = channels_of(q, field, &[[0.0; 3]], |site, _| MOMENTS[site]);
                let [up, down] = own.map(|parts| parts.iter().sum::<f64>());
                0.5 * share * ((1.0 + p) * up + (1.0 - p) * down)
            });
            parts.sum::<f64>()
        };
        let truth = of(0.93) / of(-0.93 * 0.96);
        assert!(
            (found / truth - 1.0).abs() < 1.0e-7,
            "{hkl:?}: {found} for {truth}"
        );
        let alone = intensity(hkl, 0.93, |_| 1.0) / intensity(hkl, -0.93 * 0.96, |_| 1.0);
        spread = spread.max((truth - alone).abs());
    }
    assert!(spread > 0.1);
}

/// The field stands still while a crystal is turned by 2° about c.
#[test]
fn the_matrix_of_a_twin_turns_the_field() {
    let (sin, cos) = 2.0_f64.to_radians().sin_cos();
    let back = |[x, y, z]: Vector| [cos * x + sin * y, cos * y - sin * x, z];
    let (direct, reciprocal) = (edges(), reciprocal());
    let onto = |axes: [Vector; 3], v: Vector| axes.map(|axis| dot(axis, v));
    let columns = reciprocal.map(|axis| onto(direct, back(axis)));
    let own = ListFile {
        twins: vec![std::array::from_fn(|i| {
            std::array::from_fn(|j| columns[j][i])
        })],
        flipping: Some(beam(0.93, 0.96)),
        ..ListFile::new(IntensityFormat::Fullprof)
    };
    let (phase, text) = (phase(), listed(true));
    let TermSpec::Intensities(list) = taken(&phase, &own, &text).unwrap().0 else {
        unreachable!()
    };
    let found = list.flipping.unwrap().twin_fields;
    let truth = onto(reciprocal, back(sum(direct, FIELD)));
    assert_eq!(found.len(), 1);
    for (found, truth) in found[0].iter().zip(truth) {
        assert!((found - truth).abs() < 1.0e-9, "{found} for {truth}");
    }

    let mut both = own.clone();
    both.flipping.as_mut().unwrap().twin_fields = vec![[1.0, 0.0, 0.0]];
    let said = taken(&phase, &both, &text).unwrap_err().to_string();
    assert!(said.contains("takes no twin_fields"), "{said}");
}

/// The nuclei of the truth, half of them for a list that takes them times two.
fn listed(across: bool) -> String {
    let direct = edges();
    let along = unit(sum(direct, FIELD));
    let mut text = String::from("made up\n(3i4,2f16.10,i4,3f14.8)\n");
    let switches = if across { "0 0 1" } else { "1 0 1" };
    text += &format!(" 0.8 2 0 0.93 0.8928 {switches}\n");
    if !across {
        let [x, y, z] = FIELD.map(|v| 0.1 * v);
        text += &format!(" 1 0 0 0 1 0 {x} {y} {z}\n");
    }
    for hkl in hkls() {
        let q = sum(reciprocal(), hkl.map(f64::from));
        let square = dot(q, q);
        let mut n = Complex64::ZERO;
        for site in 0..3 {
            let turns: f64 = (0..3).map(|a| f64::from(hkl[a]) * PLACES[site][a]).sum();
            let damped = (-2.0 * PI * PI * U_ISO[site] * square).exp();
            n += Complex64::from_polar(damped, TAU * turns)
                * Complex64::new(LENGTHS[site][0], LENGTHS[site][1]);
        }
        let of = |p: f64| intensity(hkl, p, |_| 1.0);
        let ratio = of(0.93) / of(-0.93 * 0.96);
        let [h, k, l] = hkl;
        text += &format!("{h:4}{k:4}{l:4}{ratio:16.10}{:16.10}   1", 0.01 * ratio);
        if across {
            text += &format!("{:14.8}", 1.0 - dot(q, along).powi(2) / square);
        }
        text += &format!("{:14.8}{:14.8}\n", n.re / 2.0, n.im / 2.0);
    }
    text
}

fn taken(phase: &Phase, list: &ListFile, text: &str) -> Result<(TermSpec, Pattern), EngineError> {
    let file = Intensities::parse(text, IntensityFormat::Fullprof).unwrap();
    let (list, data) = list.take(&file, std::slice::from_ref(phase))?;
    Ok((TermSpec::Intensities(list), data))
}

#[test]
fn listed_nuclei_stand_for_those_of_the_atoms() {
    let own = ListFile {
        partial: Some(2.0),
        ..ListFile::new(IntensityFormat::Fullprof)
    };
    for across in [true, false] {
        let text = listed(across);
        let mut setup = setup(beam(1.0, 1.0));
        // Not the lengths that the list has.
        for length in setup.phases[0].lengths.values_mut() {
            *length = [3.0, 0.0].into();
        }
        let (list, data) = taken(&setup.phases[0], &own, &text).unwrap();
        setup.terms = vec![list.build(&setup.phases).unwrap()];
        setup.data = Arc::new(data);
        setup.weighting = None;
        let truth = started(&setup);
        let found = calculate(&setup, &truth).unwrap().calculated;
        for (found, truth) in found.iter().zip(&setup.data.intensity) {
            assert!((found / truth - 1.0).abs() < 1.0e-4, "{found} for {truth}");
        }

        let mut params = truth.clone();
        for part in ["mx", "my", "mz"] {
            let one = params.get_mut(&format!("g/mPb1/{part}")).unwrap();
            one.value += 0.2;
            one.state = State::Free {
                min: Some(-20.0),
                max: Some(20.0),
            };
        }
        let fitted = rietveld(&setup, &params, &Control::default()).unwrap();
        assert_eq!(fitted.status, Status::Converged);
        for part in ["mx", "my", "mz"] {
            let name = format!("g/mPb1/{part}");
            let found = fitted.values.iter().find(|v| v.name == name).unwrap();
            let off = found.value - truth[&name].value;
            assert!(off.abs() < 1.0e-3, "{name}: {off}");
        }
    }
}

#[test]
fn the_beam_of_the_file_gives_way_to_one_that_is_given() {
    let phase = phase();
    let text = listed(true);
    let flipping = |list: &ListFile| match taken(&phase, list, &text).unwrap().0 {
        TermSpec::Intensities(list) => list.flipping.unwrap(),
        _ => unreachable!(),
    };
    let mut own = ListFile::new(IntensityFormat::Fullprof);
    let read = flipping(&own);
    assert_eq!((read.polarization, read.listed_nuclei), (0.93, false));
    assert!((read.flipper - 0.96).abs() < 1.0e-12);
    own.flipping = Some(beam(0.5, 0.6));
    assert_eq!(flipping(&own), beam(0.5, 0.6));

    own.flipping = None;
    let stronger = text.replace("0.93 0.8928", "0.7 1.0");
    let read = match taken(&phase, &own, &stronger).unwrap().0 {
        TermSpec::Intensities(list) => list.flipping.unwrap(),
        _ => unreachable!(),
    };
    assert!((read.polarization * read.flipper - 1.0).abs() < 1.0e-12);
    let odd = text.replace("0.93 0.8928", "0.8 1.93");
    let said = taken(&phase, &own, &odd).unwrap_err().to_string();
    assert!(said.contains("polarizations"), "{said}");
}
