//! Magnetic structures refined against patterns that [`direct`] sums from the published formulas,
//! without the engine: constant wavelength, neutrons, axial divergence.

use std::collections::BTreeMap;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use braggfit::engine::{
    BasisVector, Capillary, Component, Control, Experiment, Extinction, ExtinctionModel,
    FourierMoment, Harmonic, IntensityList, Line, ListKind, Magnetic, MagneticAtom,
    MagneticFormFactor, MagneticSite, Modulated, ModulatedAtom, ModulatedMoment, Moments, Params,
    Period, Phase, RadialTerm, Radiation, Sampling, Setup, State, Status, Term, TermSpec,
    Weighting, calculate, initial_parameters, rietveld,
};
use braggfit::io::Pattern;
use braggfit::magnetic::{Operation, SpaceGroup};
use direct::{Atom, Cell, Instrument, Reflection, Vector, Waving};

use crate::direct;

/// Model and parameter of the extinction.
type Weak = (ExtinctionModel, f64);

struct Case {
    experiment: Experiment,
    /// Of every parameter that is not at the default.
    truth: Vec<(&'static str, f64)>,
    /// The exact pattern.
    counts: Vec<f64>,
}

/// P 2₁/c or, with `glide` = 0, P 2₁/m; b is the unique axis.
fn monoclinic(glide: f64) -> [direct::Operation; 4] {
    let operation = |[x, y, z]: [f64; 3], half: f64| direct::Operation {
        rotation: [[x, 0.0, 0.0], [0.0, y, 0.0], [0.0, 0.0, z]],
        translation: [0.0, half, glide * half],
        internal: x,
        time: 1.0,
    };
    [
        operation([1.0, 1.0, 1.0], 0.0),
        operation([-1.0, 1.0, -1.0], 0.5),
        operation([-1.0, -1.0, -1.0], 0.0),
        operation([1.0, -1.0, 1.0], 0.5),
    ]
}

/// As in `operations` of a CIF.
const GLIDE: [&str; 4] = ["x,y,z", "-x,y+1/2,-z+1/2", "-x,-y,-z", "x,-y+1/2,z+1/2"];
const MIRROR: [&str; 4] = ["x,y,z", "-x,y+1/2,-z", "-x,-y,-z", "x,-y+1/2,z"];

/// Atoms are Mn1 and O1.
fn phase(cell: [f64; 6], operations: [&str; 4], atoms: [Vector; 2]) -> Phase {
    let mut text = String::from("data_g\n");
    let names = [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ];
    for (name, value) in names.iter().zip(cell) {
        text += &format!("_cell_{name} {value}\n");
    }
    text += "loop_\n_symmetry_equiv_pos_as_xyz\n";
    for operation in operations {
        text += &format!("'{operation}'\n");
    }
    text += "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
             _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
             _atom_site_U_iso_or_equiv\n";
    for (label, [x, y, z]) in ["Mn1 Mn", "O1 O"].iter().zip(atoms) {
        text += &format!("{label} {x} {y} {z} 1.0 0.01\n");
    }
    let mut phase = Phase::from_cif_text("g", text.into()).unwrap();
    phase.lengths = BTreeMap::from([
        ("Mn1".to_owned(), METAL.into()),
        ("O1".to_owned(), OXYGEN.into()),
    ])
    .into_iter()
    .collect();
    phase
}

/// b′ and b″ (fm).
const METAL: [f64; 2] = [-3.7, 0.4];
const OXYGEN: [f64; 2] = [5.8, 0.0];

fn form_factor() -> MagneticFormFactor {
    MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: direct::GAUSSIANS,
        constant: direct::CONSTANT,
    }])
}

impl Case {
    /// `at` gives the calculated reflections down to a spacing; `scale` is that of the engine and
    /// `cells` the number of its cells in the one summed over.
    fn new(
        phase: Phase,
        structure: &[(&'static str, f64)],
        [scale, cells]: [f64; 2],
        mu_r: Option<f64>,
        extinction: Option<Weak>,
        at: impl Fn(f64) -> Vec<Reflection>,
    ) -> Self {
        let instrument = Instrument {
            wavelength: 1.8,
            scale: scale / (cells * cells),
            gaussian: [0.05, -0.04, 0.03],
            lorentzian: [0.03, 0.05],
            zero: 0.04,
            heights: [0.022, 0.013],
            mu_r,
            background: [200.0, -30.0],
        };
        let two_theta: Vec<f64> = (0..=1100).map(|i| 10.0 + 0.1 * f64::from(i)).collect();
        // Tails of lines far beyond the data reach into them.
        let mut reflections = at(0.5 * instrument.wavelength);
        if let Some((model, value)) = extinction {
            let cell = Cell::new(phase.cell());
            let weak: Box<dyn Fn(Reflection) -> f64> = match model {
                ExtinctionModel::Sabine => {
                    Box::new(direct::sabine(&cell, value, instrument.wavelength))
                }
                _ => Box::new(direct::empirical(value, instrument.wavelength)),
            };
            for [inverse, square] in &mut reflections {
                *square *= weak([*inverse, *square / (cells * cells)]);
            }
        }
        let counts = instrument.pattern(&reflections, &two_theta);
        let mut terms: Vec<Arc<dyn Term>> = Vec::new();
        terms.extend(mu_r.map(|mu_r| Arc::new(Capillary::new(mu_r)) as _));
        terms.extend(
            extinction
                .map(|(model, value)| Arc::new(Extinction::new(0, &phase, model, value)) as _),
        );
        let experiment = Experiment::from(Setup {
            data: Arc::new(Pattern {
                intensity: counts.clone(),
                two_theta,
                sigma: None,
            }),
            sampling: Sampling::Point,
            weighting: Some(Weighting::Likelihood),
            lines: vec![Line::sharp(instrument.wavelength)],
            radiation: Radiation::Neutron,
            axial: Some(instrument.heights),
            radius_mm: None,
            shape: None,
            phases: vec![phase],
            background_terms: 2,
            background_parts: Vec::new(),
            background_filter: None,
            background_least: None,
            max_iterations: 200,
            terms,
        });
        let mut truth = structure.to_vec();
        truth.extend([
            ("g/scale", scale),
            ("pattern/U", instrument.gaussian[0]),
            ("pattern/V", instrument.gaussian[1]),
            ("pattern/W", instrument.gaussian[2]),
            ("pattern/X", instrument.lorentzian[0]),
            ("pattern/Y", instrument.lorentzian[1]),
            ("pattern/zero", instrument.zero),
            ("pattern/S_L", instrument.heights[0]),
            ("pattern/H_L", instrument.heights[1]),
            ("pattern/background/0", instrument.background[0]),
            ("pattern/background/1", instrument.background[1]),
        ]);
        truth.extend(mu_r.map(|mu_r| ("pattern/muR", mu_r)));
        truth.extend(extinction.map(|(_, value)| ("g/extinction", value)));
        Self {
            experiment,
            truth,
            counts,
        }
    }

    /// Only the sum of the two heights is well determined by the peaks, so H/L is held.
    fn refined(&self) -> impl Iterator<Item = (&'static str, f64)> {
        (self.truth.iter().copied()).filter(|(name, _)| *name != "pattern/H_L")
    }

    /// The start of a refinement, off the truth.
    fn start(&self) -> Params {
        let mut params = initial_parameters(&self.experiment).unwrap();
        for &(name, value) in &self.truth {
            let param = params
                .get_mut(name)
                .unwrap_or_else(|| panic!("no parameter {name}"));
            param.value = value;
        }
        for (name, truth) in self.refined() {
            let param = params.get_mut(name).unwrap();
            param.value = truth + displaced(name, truth);
            param.state = State::Free {
                min: None,
                max: None,
            };
        }
        params
    }

    /// Fit − truth over the esd, for every refined parameter.
    fn pulls(&self, counts: Vec<f64>) -> Vec<f64> {
        let mut experiment = self.experiment.clone();
        Arc::make_mut(&mut experiment.patterns[0].setup.data).intensity = counts;
        let outcome = rietveld(&experiment, &self.start(), &Control::default()).unwrap();
        assert_eq!(
            outcome.status,
            Status::Converged,
            "{:?}",
            outcome.unresolved
        );
        let pull = |(name, truth): (&str, f64)| {
            let found = outcome.values.iter().find(|v| v.name == name).unwrap();
            (found.value - truth) / found.esd.unwrap()
        };
        self.refined().map(pull).collect()
    }
}

fn displaced(name: &str, truth: f64) -> f64 {
    let own = name.rsplit('/').next().unwrap();
    match own {
        "scale" => 0.15 * truth,
        "a" | "b" | "c" => 0.004,
        "beta" => 0.05,
        "kx" | "kz" => 0.002,
        "x" | "y" | "z" => 0.01,
        "uiso" => 0.004,
        "c1" | "c2" | "c3" | "size" => 0.4,
        "theta" | "phi" => 8.0,
        "U" | "V" => 0.01,
        "W" => 0.005,
        "X" | "Y" => 0.02,
        "zero" => -0.02,
        "S_L" => 0.004,
        "muR" => 0.3,
        "extinction" => 0.2 * truth,
        "0" | "1" => 10.0,
        _ if own.starts_with('m') => 0.3,
        _ => 0.004,
    }
}

/// Mn1 on a general position of P 2₁/c with k = (½, 0, 0), in the representation whose characters
/// are −1 for the screw axis and 1 for the inversion.
fn representation(extinction: Option<Weak>) -> Case {
    let parameters = [5.42, 6.13, 7.31, 90.0, 99.2, 90.0];
    let (metal, oxygen) = ([0.171, 0.112, 0.234], [0.412, 0.331, 0.108]);
    let (u, u_oxygen) = (0.006, 0.011);
    let moment = [2.1, -1.4, 2.6];
    let characters = [1.0, -1.0, 1.0, -1.0];
    let group = monoclinic(1.0);

    let doubled = Cell::new({
        let mut doubled = parameters;
        doubled[0] *= 2.0;
        doubled
    });
    // The components along unit vectors do not depend on the lengths of the edges.
    let mut atoms = Vec::new();
    for (operation, character) in group.iter().zip(characters) {
        let own = operation.moment(moment, doubled.edges);
        for along in 0..2 {
            let place = |r: Vector| {
                let [x, y, z] = operation.position(r);
                [0.5 * (x + f64::from(along)), y, z]
            };
            let sign = character * f64::from(1 - 2 * along);
            atoms.push(Atom {
                position: place(metal),
                length: METAL,
                u,
                moment: doubled.cartesian(own.map(|m| sign * m)),
            });
            atoms.push(Atom {
                position: place(oxygen),
                length: OXYGEN,
                u: u_oxygen,
                moment: [0.0; 3],
            });
        }
    }

    let wave = [0.5, 0.0, 0.0];
    let operations = GLIDE.map(|text| Operation::parse(text).unwrap());
    let star = SpaceGroup::new(parameters, &operations).unwrap().star(wave);
    let wanted = |o: &Operation| {
        let same = |text: &&str| Operation::parse(text).unwrap().rotation == o.rotation;
        characters[GLIDE.iter().position(same).unwrap()]
    };
    let representation = (star.representations().into_iter())
        .find(|r| {
            (r.characters().iter().zip(&star.little_group))
                .all(|(own, o)| (own.re - wanted(o)).abs() < 1e-9 && own.im.abs() < 1e-9)
        })
        .unwrap();
    let mut orbits = star.orbits(metal);
    assert_eq!(orbits.len(), 1);
    let orbit = orbits.remove(0);
    let vectors: Vec<Vec<[[f64; 2]; 3]>> = (star.basis(&orbit, &representation).into_iter())
        .flatten()
        .map(|atoms| {
            atoms
                .iter()
                .map(|a| a.map(|part| [part.re, part.im]))
                .collect()
        })
        .collect();
    let first = (orbit.positions.iter())
        .position(|p| p.iter().zip(metal).all(|(p, r)| (p - r).abs() < 1e-9))
        .unwrap();
    let coefficients = solve(
        std::array::from_fn(|axis| std::array::from_fn(|mode| vectors[mode][first][axis][0])),
        moment,
    );
    assert_eq!(vectors.len(), 3);

    let images = (orbit.images.iter()).map(|image| {
        let own = GLIDE.iter().position(|text| {
            let own = Operation::parse(text).unwrap();
            own.rotation == image.rotation
        });
        let shift: [f64; 3] =
            std::array::from_fn(|i| image.translation[i] - group[own.unwrap()].translation[i]);
        let parts: Vec<String> = (GLIDE[own.unwrap()].split(',').zip(shift))
            .map(|(part, shift)| match shift.round() as i32 {
                0 => part.to_owned(),
                whole => format!("{part}{whole:+}"),
            })
            .collect();
        parts.join(",")
    });
    let mut phase = phase(parameters, GLIDE, [metal, oxygen]);
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![wave],
        operations: Vec::new(),
        moments: Moments::Modes(vec![MagneticSite {
            name: "m".into(),
            site: "Mn1".into(),
            images: images.collect(),
            form_factor: form_factor(),
            multipoles: Vec::new(),
            modes: (vectors.into_iter())
                .map(|amplitudes| BasisVector {
                    wave: 0,
                    amplitudes,
                    domains: Vec::new(),
                    real: 1.0,
                    imaginary: 0.0,
                })
                .collect(),
        }]),
    });
    let structure = [
        ("g/a", parameters[0]),
        ("g/b", parameters[1]),
        ("g/c", parameters[2]),
        ("g/beta", parameters[4]),
        ("g/Mn1/x", metal[0]),
        ("g/Mn1/y", metal[1]),
        ("g/Mn1/z", metal[2]),
        ("g/Mn1/uiso", u),
        ("g/O1/x", oxygen[0]),
        ("g/O1/y", oxygen[1]),
        ("g/O1/z", oxygen[2]),
        ("g/O1/uiso", u_oxygen),
        ("g/m/c1", coefficients[0]),
        ("g/m/c2", coefficients[1]),
        ("g/m/c3", coefficients[2]),
    ];
    Case::new(
        phase,
        &structure,
        [0.15, 2.0],
        None,
        extinction,
        |shortest| direct::crystal(&doubled, &atoms, shortest),
    )
}

/// By Cramer's rule.
fn solve(rows: [[f64; 3]; 3], right: Vector) -> Vector {
    let determinant = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    std::array::from_fn(|column| {
        let mut own = rows;
        for (row, right) in own.iter_mut().zip(right) {
            row[column] = right;
        }
        determinant(own) / determinant(rows)
    })
}

/// P 2₁/m (α 0 γ) 0 0: the places and the moments of Mn1 follow one wave, and the moments have a
/// mean besides.
fn superspace() -> Case {
    let parameters = [5.63, 5.92, 7.14, 90.0, 97.3, 90.0];
    let cell = Cell::new(parameters);
    let wave = [0.127, 0.0, 0.283];
    let (metal, oxygen) = ([0.182, 0.071, 0.224], [0.391, 0.25, 0.664]);
    let (u, u_oxygen) = (0.006, 0.011);
    let shift = [[0.0; 3], [0.014, 0.0, -0.009], [0.0, 0.011, 0.016]];
    let moment = [[0.0, 1.3, 0.0], [2.2, 0.0, 1.1], [0.0, 1.9, 0.0]];

    let mut atoms = Vec::new();
    for (i, operation) in monoclinic(0.0).into_iter().enumerate() {
        atoms.push(Waving {
            position: metal,
            length: METAL,
            u,
            shift,
            moment,
            operation,
        });
        if i % 2 == 0 {
            // On the mirror plane.
            atoms.push(Waving {
                position: oxygen,
                length: OXYGEN,
                u: u_oxygen,
                shift: [[0.0; 3]; 3],
                moment: [[0.0; 3]; 3],
                operation,
            });
        }
    }

    let mut phase = phase(parameters, MIRROR, [metal, oxygen]);
    let operations = [
        "-x1,x2+1/2,-x3,-x4,1",
        "-x1,-x2,-x3,-x4,1",
        "x1,-x2+1/2,x3,x4,1",
    ];
    let harmonic = |wave: direct::Wave| Harmonic {
        cosine: wave[1],
        sine: wave[2],
    };
    phase.modulated = Some(Modulated {
        operations: operations.map(String::from).to_vec(),
        wave,
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 2 },
        atoms: vec![ModulatedAtom {
            site: "Mn1".into(),
            occupancy: Vec::new(),
            position: vec![harmonic(shift)],
            displacement: Vec::new(),
            crenel: None,
            moment: Some(ModulatedMoment {
                form_factor: form_factor(),
                multipoles: Vec::new(),
                mean: moment[0],
                waves: vec![harmonic(moment)],
            }),
        }],
    });
    let structure = [
        ("g/a", parameters[0]),
        ("g/b", parameters[1]),
        ("g/c", parameters[2]),
        ("g/beta", parameters[4]),
        ("g/kx", wave[0]),
        ("g/kz", wave[2]),
        ("g/Mn1/x", metal[0]),
        ("g/Mn1/y", metal[1]),
        ("g/Mn1/z", metal[2]),
        ("g/Mn1/uiso", u),
        ("g/O1/x", oxygen[0]),
        ("g/O1/z", oxygen[2]),
        ("g/O1/uiso", u_oxygen),
        ("g/Mn1/x_c1", shift[1][0]),
        ("g/Mn1/z_c1", shift[1][2]),
        ("g/Mn1/y_s1", shift[2][1]),
        ("g/Mn1/z_s1", shift[2][2]),
        ("g/Mn1/my", moment[0][1]),
        ("g/Mn1/mx_c1", moment[1][0]),
        ("g/Mn1/mz_c1", moment[1][2]),
        ("g/Mn1/my_s1", moment[2][1]),
    ];
    Case::new(phase, &structure, [0.3, 1.0], None, None, |shortest| {
        direct::modulated(&cell, wave, &atoms, 2, shortest)
    })
}

/// P 2₁/c′ in an absorbing cylinder, with the moment by its size and direction.
fn absorbed(extinction: Option<Weak>) -> Case {
    let parameters = [5.71, 6.32, 7.05, 90.0, 102.4, 90.0];
    let cell = Cell::new(parameters);
    let (metal, oxygen) = ([0.151, 0.093, 0.262], [0.384, 0.342, 0.121]);
    let (u, u_oxygen) = (0.006, 0.011);
    let (size, theta, phi) = (4.2, 52.0f64, 34.0f64);
    let mu_r = 1.2;
    let direction = {
        let (up, out) = (theta.to_radians().cos(), theta.to_radians().sin());
        let (sin, cos) = phi.to_radians().sin_cos();
        [out * cos, out * sin, up].map(|v| size * v)
    };
    let unit = |i: usize| cell.cartesian(std::array::from_fn(|j| f64::from(u8::from(i == j))));
    let units = [unit(0), unit(1), unit(2)];
    let moment = solve(
        std::array::from_fn(|x| std::array::from_fn(|i| units[i][x])),
        direction,
    );

    let times = [1.0, 1.0, -1.0, -1.0];
    let mut atoms = Vec::new();
    for (operation, time) in monoclinic(1.0).into_iter().zip(times) {
        let operation = direct::Operation { time, ..operation };
        atoms.push(Atom {
            position: operation.position(metal),
            length: METAL,
            u,
            moment: cell.cartesian(operation.moment(moment, cell.edges)),
        });
        atoms.push(Atom {
            position: operation.position(oxygen),
            length: OXYGEN,
            u: u_oxygen,
            moment: [0.0; 3],
        });
    }

    let mut phase = phase(parameters, GLIDE, [metal, oxygen]);
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: vec!["-x,y+1/2,-z+1/2,1".into(), "-x,-y,-z,-1".into()],
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: "Mn1".into(),
            image: "x,y,z".into(),
            form_factor: form_factor(),
            multipoles: Vec::new(),
            moments: vec![FourierMoment {
                real: moment,
                imaginary: [0.0; 3],
            }],
            form: braggfit::engine::MomentForm::Spherical,
        }]),
    });
    let structure = [
        ("g/a", parameters[0]),
        ("g/b", parameters[1]),
        ("g/c", parameters[2]),
        ("g/beta", parameters[4]),
        ("g/Mn1/x", metal[0]),
        ("g/Mn1/y", metal[1]),
        ("g/Mn1/z", metal[2]),
        ("g/Mn1/uiso", u),
        ("g/O1/x", oxygen[0]),
        ("g/O1/y", oxygen[1]),
        ("g/O1/z", oxygen[2]),
        ("g/O1/uiso", u_oxygen),
        ("g/m/size", size),
        ("g/m/theta", theta),
        ("g/m/phi", phi),
    ];
    Case::new(
        phase,
        &structure,
        [0.65, 1.0],
        Some(mu_r),
        extinction,
        |shortest| direct::crystal(&cell, &atoms, shortest),
    )
}

/// The inversion alone, with time reversal, is left of the glide group: hkl and h-kl keep one
/// nuclear |F|² but have different magnetic ones.
fn low() -> (Phase, Cell, Vec<Atom>) {
    let parameters = [5.71, 6.32, 7.05, 90.0, 102.4, 90.0];
    let cell = Cell::new(parameters);
    let (metal, oxygen) = ([0.151, 0.093, 0.262], [0.384, 0.342, 0.121]);
    let moments = [[3.1, 2.4, -0.8], [0.6, 2.9, 3.5]];
    let mut atoms = Vec::new();
    for (i, operation) in monoclinic(1.0).into_iter().enumerate() {
        let [x, y, z] = cell.cartesian(moments[i % 2]);
        let sign = if i < 2 { 1.0 } else { -1.0 };
        atoms.push(Atom {
            position: operation.position(metal),
            length: METAL,
            u: 0.01,
            moment: [sign * x, sign * y, sign * z],
        });
        atoms.push(Atom {
            position: operation.position(oxygen),
            length: OXYGEN,
            u: 0.01,
            moment: [0.0; 3],
        });
    }
    let mut phase = phase(parameters, GLIDE, [metal, oxygen]);
    let magnetic = |name: &str, image: &str, moment| MagneticAtom {
        name: name.into(),
        site: "Mn1".into(),
        image: image.into(),
        form_factor: form_factor(),
        multipoles: Vec::new(),
        moments: vec![FourierMoment {
            real: moment,
            imaginary: [0.0; 3],
        }],
        form: braggfit::engine::MomentForm::Components,
    };
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: vec!["-x,-y,-z,-1".into()],
        moments: Moments::Atoms(vec![
            magnetic("m", GLIDE[0], moments[0]),
            magnetic("n", GLIDE[1], moments[1]),
        ]),
    });
    (phase, cell, atoms)
}

/// Largest distance from the truth, in esds, of a fit to the exact pattern.
const EXACT: f64 = 0.01;

fn finds_the_truth(case: &Case) {
    let highest = case.counts.iter().copied().fold(0.0, f64::max);
    println!("highest point {highest:.0}");
    let pulls = case.pulls(case.counts.clone());
    let mut failed = Vec::new();
    for ((name, truth), pull) in case.refined().zip(pulls) {
        println!("{name:<24} {truth:>12.6} {pull:>9.5} esd");
        if pull.abs() > EXACT {
            failed.push(name);
        }
    }
    assert!(failed.is_empty(), "outside the limit: {failed:?}");
}

const SEEDS: u64 = 64;

/// Limits of the mean and of the standard deviation of the pulls of one parameter. A right program
/// fails one of the three tests with a chance of 1 %: normal and χ² quantiles for [`SEEDS`] sets of
/// counts, shared among the 82 refined parameters.
const MEAN: f64 = 0.501;
const SPREAD: [f64; 2] = [0.662, 1.371];

fn pulls_are_standard_normal(case: &Case) {
    let next = AtomicU64::new(1);
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get().div_ceil(2));
    let pulls: Vec<Vec<f64>> = std::thread::scope(|scope| {
        let work = || {
            let mut rows = Vec::new();
            loop {
                let seed = next.fetch_add(1, Ordering::Relaxed);
                if seed > SEEDS {
                    return rows;
                }
                rows.push(case.pulls(direct::counts(&case.counts, seed)));
            }
        };
        let workers: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
        (workers.into_iter())
            .flat_map(|w| w.join().unwrap())
            .collect()
    });
    let count = pulls.len() as f64;
    let mut failed = Vec::new();
    for (i, (name, _)) in case.refined().enumerate() {
        let mean = pulls.iter().map(|p| p[i]).sum::<f64>() / count;
        let square = pulls.iter().map(|p| (p[i] - mean).powi(2)).sum::<f64>();
        let spread = (square / (count - 1.0)).sqrt();
        println!("{name:<24} mean {mean:>7.3} spread {spread:.3}");
        if mean.abs() > MEAN || !(SPREAD[0]..=SPREAD[1]).contains(&spread) {
            failed.push(name);
        }
    }
    assert!(failed.is_empty(), "outside the limits: {failed:?}");
}

#[test]
fn a_representation_is_recovered() {
    finds_the_truth(&representation(None));
}

const WEAK: [Weak; 2] = [
    (ExtinctionModel::Sabine, 60.0),
    (ExtinctionModel::Empirical, 0.3),
];

#[test]
fn extinction_acts_on_the_nuclear_and_the_magnetic_part_together() {
    for weak in WEAK {
        finds_the_truth(&absorbed(Some(weak)));
    }
}

#[test]
fn a_satellite_is_weakened_by_its_own_intensity() {
    for weak in WEAK {
        finds_the_truth(&representation(Some(weak)));
    }
}

#[test]
fn equivalents_of_different_magnetic_strength_are_weakened_apart() {
    for weak in WEAK {
        let (phase, cell, atoms) = low();
        let case = Case::new(phase, &[], [0.65, 1.0], None, Some(weak), |shortest| {
            direct::crystal(&cell, &atoms, shortest)
        });
        let setup = &case.experiment.patterns[0].setup;
        let mut params = initial_parameters(&case.experiment).unwrap();
        for &(name, value) in &case.truth {
            params.get_mut(name).unwrap().value = value;
        }
        let ours = calculate(setup, &params).unwrap().calculated;
        let highest = case.counts.iter().copied().fold(0.0, f64::max);
        let off = (ours.iter().zip(&case.counts)).map(|(a, b)| (a - b).abs());
        let worst = off.fold(0.0, f64::max) / highest;
        println!("{weak:?}: {worst:.1e} of the highest point");
        assert!(worst < 1.0e-5, "{weak:?}: {worst:.1e}");
    }
}

#[test]
fn a_line_of_a_list_is_weakened_as_in_a_pattern() {
    let (phase, cell, atoms) = low();
    let hkls = [[1, 1, 1], [1, 2, 0], [0, 1, 2], [2, 1, -1], [0, 2, 0]];
    let observations = hkls.map(|hkl| {
        vec![Component {
            hkl,
            ..Component::default()
        }]
    });
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Powder,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new(observations.to_vec()),
    });
    let wavelength = 1.8;
    let reflections = direct::crystal(&cell, &atoms, 1.0);
    for (model, value) in WEAK {
        let calculated = |value: f64| {
            let setup = Setup {
                data: Arc::new(Pattern {
                    intensity: vec![1.0; hkls.len()],
                    two_theta: (1..=hkls.len()).map(|n| n as f64).collect(),
                    sigma: None,
                }),
                sampling: Sampling::Point,
                weighting: Some(Weighting::Sqrt),
                lines: vec![Line::sharp(wavelength)],
                radiation: Radiation::Neutron,
                axial: None,
                radius_mm: None,
                shape: None,
                phases: vec![phase.clone()],
                background_terms: 0,
                background_parts: Vec::new(),
                background_filter: None,
                background_least: None,
                max_iterations: 100,
                terms: vec![
                    list.build(std::slice::from_ref(&phase)).unwrap(),
                    Arc::new(Extinction::new(0, &phase, model, value)),
                ],
            };
            let mut params = initial_parameters(&Experiment::from(setup.clone())).unwrap();
            params.get_mut("g/scale").unwrap().value = 1.0;
            calculate(&setup, &params).unwrap().calculated
        };
        let weak: Box<dyn Fn(Reflection) -> f64> = match model {
            ExtinctionModel::Sabine => Box::new(direct::sabine(&cell, value, wavelength)),
            _ => Box::new(direct::empirical(value, wavelength)),
        };
        for ((hkl, with), without) in hkls.iter().zip(calculated(value)).zip(calculated(0.0)) {
            let inverse = cell.inverse_spacing(hkl.map(f64::from));
            let own = (reflections.iter()).filter(|r| (r[0] - inverse).abs() < 1e-9);
            let [all, left] = own.fold([0.0; 2], |[all, left], &r| {
                [all + r[1], left + r[1] * weak(r)]
            });
            let wanted = left / all;
            println!("{hkl:?} {wanted:.6} {:.6}", with / without);
            assert!((with / without / wanted - 1.0).abs() < 1.0e-7, "{hkl:?}");
        }
    }
}

#[test]
fn a_superspace_structure_is_recovered() {
    finds_the_truth(&superspace());
}

#[test]
fn an_absorbed_magnet_is_recovered() {
    finds_the_truth(&absorbed(None));
}

#[test]
#[ignore = "slow: 64 refinements"]
fn representation_pulls_are_standard_normal() {
    pulls_are_standard_normal(&representation(None));
}

#[test]
#[ignore = "slow: 64 refinements"]
fn superspace_pulls_are_standard_normal() {
    pulls_are_standard_normal(&superspace());
}

#[test]
#[ignore = "slow: 64 refinements"]
fn absorbed_pulls_are_standard_normal() {
    pulls_are_standard_normal(&absorbed(None));
}
