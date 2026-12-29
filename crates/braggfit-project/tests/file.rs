mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::collections::BTreeMap;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::Command as Process;
use std::sync::Arc;
use std::time::Duration;

use braggfit_engine::{
    Amount, AngleCurve, Anomalous, Average, BackgroundSpec, BeamAbsorption, BeckerCoppensForm,
    Body, CellAxis, Cloud, Crenel, DirectedPart, DisplacementWave, EnergyAbsorption,
    EnergyDispersive, ExtinctionModel, ExtinctionPart, ExtraSize, Flipping, Formula, FourierMoment,
    Harmonic, HklFactor, HklRule, HklShift, HolderWall, Hump, Image, IncidentSpectrum,
    IntensityFormat, IntensityList, Internal, Interpolation, Least, Line, Link, ListFile, Listed,
    ListedSize, Listing, LorentzLaw, Magnetic, MagneticAtom, MagneticCurve, MagneticFormFactor,
    Member, Modulated, ModulatedAtom, ModulatedMoment, MomentForm, Moments, MosaicSpread,
    Multipole, OrbitalCoefficient, OrbitalRadial, Orbitals, Period, Phase, PoleDensity, PoleShare,
    Poles, PulseShape, Quantity, RadialTerm, Radiation, Restraint, SOrbital, Sampling, Shell,
    Sides, SizeShape, SlaterDensity, SlaterMultipole, Solid, SpecimenShape, SpectrumCurve,
    StackCount, StackLayer, StackSpread, StackTexture, StackTransition, Stacked, State,
    StrainComponent, StrainLaw, TermSpec, TextureAxis, TimeOfFlight, Tls, Weighting,
};
use braggfit_project::{
    Author, Caller, Command, End, Method, Project, ProjectError, Reply, Snapshot, VERSION,
};

use common::{project, refine, setup, sqrt};

fn directory(name: &str) -> PathBuf {
    let path = scratch::folder().join(name);
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).unwrap();
    path
}

fn save(project: &Project, path: &Path) -> Result<Reply, ProjectError> {
    project.execute(Command::Save { path: path.into() })
}

fn history(project: &Project) -> Vec<Arc<Snapshot>> {
    match project.execute(Command::History).unwrap() {
        Reply::History(history) => history,
        other => panic!("{other:?}"),
    }
}

/// That the project in the JSON file `path` is the same after a way through an HDF5 file.
fn survives_hdf5(path: &Path) {
    let [binary, again] = ["h5", "again.json"].map(|end| path.with_extension(end));
    save(&Project::open(path).unwrap(), &binary).unwrap();
    save(&Project::open(&binary).unwrap(), &again).unwrap();
    let [before, after] = [path, &*again].map(|path| std::fs::read(path).unwrap());
    assert!(before == after, "{}", path.display());
}

const LAW: &str = "Made up\n0.02 -0.01 0.01 0.01 0.02 0\n0.02 -0.01 0.02 0.01 0.02 0\n";

/// Two patterns with everything a file has to hold away from its default.
fn everything() -> Project {
    let shape = |text| Some(serde_json::from_str(text).unwrap());
    let mut first = setup(50);
    first.phases[0].particle_um = Some(3.0);
    first.phases[0].anomalous = Anomalous {
        table: true,
        sites: [(first.phases[0].sites()[0].label.clone(), vec![[-0.5, 1.25]])].into(),
    };
    first.axial = Some([0.01, 0.02]);
    first.shape =
        shape(r#"{"name": "thompson_cox_hastings", "asymmetry": [-0.02, 0.0, 0.01, 0.0]}"#);
    first.radius_mm = Some(1000.0);
    first.lines.push(Line {
        weight: 0.5,
        ..Line::sharp(1.01)
    });
    let specs = [
        TermSpec::Capillary { mu_r: 0.3 },
        TermSpec::LineAbsorption { line: 1, mu_r: 0.4 },
        TermSpec::Overflow { two_theta: 20.0 },
        TermSpec::Lorentz {
            factor: LorentzLaw::InPlane,
        },
        TermSpec::IntensityCurve {
            curve: AngleCurve::Points(vec![[1.0, 1.1], [20.0, 0.9]]),
        },
        TermSpec::PhaseShift {
            phase: 0,
            cos_2theta: true,
        },
        TermSpec::Pitschke {
            c: 0.1 + 0.2,
            tau: 0.02,
        },
        TermSpec::Wavelength,
        TermSpec::LineWavelength { line: 1 },
        TermSpec::SmallestSpacing { phase: 0, d: 0.9 },
        TermSpec::LineWidths { line: 1 },
        TermSpec::PhaseLineWidths { phase: 0, line: 1 },
        TermSpec::LineRatio { line: 1 },
        TermSpec::Offset { radius_mm: 500.0 },
        TermSpec::March {
            phase: 0,
            direction: [0, 0, 1],
            axis: TextureAxis::Spindle,
            r: 0.9,
        },
        TermSpec::TextureMixture {
            phase: 0,
            axis: TextureAxis::Beam,
            density: PoleDensity::Exponential,
            parts: vec![PoleShare {
                poles: Poles {
                    direction: [0, 0, 1],
                    coefficient: -1.5,
                },
                share: 0.3,
            }],
            rest: Some(Poles {
                direction: [1, 0, 0],
                coefficient: 0.25,
            }),
        },
        TermSpec::Oriented {
            phase: 0,
            direction: [0, 0, 1],
        },
        TermSpec::HklFactors {
            phase: 0,
            factors: vec![HklFactor {
                hkl: [1.0, 0.0, 1.0],
                value: 1.25,
            }],
            only_listed: true,
        },
        TermSpec::Turbostratic {
            phase: 0,
            stacking: CellAxis::C,
            layers: 15,
            broadening: 2.0,
        },
        TermSpec::Harmonics {
            phase: 0,
            order: 4,
            axis: TextureAxis::Spindle,
        },
        TermSpec::Strain {
            phase: 0,
            strain: 1.0e-3,
            mixing: 0.25,
        },
        TermSpec::Size {
            phase: 0,
            diameter: 500.0,
            mixing: 0.75,
            shape: SizeShape::Quadratic,
            extra: vec![
                ExtraSize::Platelet([0, 0, 1]),
                ExtraSize::Rule(HklRule::new([1, 1, 0], 2, 1).unwrap()),
                ExtraSize::Listed(
                    ListedSize::new(HklRule::new([1, 0, 0], 2, 1).unwrap(), Some([1, 0, -1]))
                        .unwrap(),
                ),
                ExtraSize::Satellites,
            ],
        },
        TermSpec::HklShifts {
            phase: 0,
            shifts: vec![
                HklShift::Cosine([0, 0, 1]),
                HklShift::Form(2),
                HklShift::Listed(HklRule::new([1, 0, 0], 2, 1).unwrap()),
                HklShift::ListedForm([1, 0, 0, 0, 0, -1]),
            ],
        },
        TermSpec::Single {
            phase: 0,
            reflections: vec![[1, 1, 1], [0, 2, 0]],
            of_axis: false,
            pulse: false,
            sides: 0,
        },
        TermSpec::OverallDisplacement { phase: 0, b: -0.3 },
        TermSpec::Extinction {
            phase: 0,
            model: ExtinctionModel::Empirical,
            start: 0.02,
        },
        TermSpec::ResolutionFile {
            text: LAW.into(),
            res: 1,
            bank: 0,
            wavelengths: Some([1.0, 1.01]),
        },
    ];
    let parts = [
        BackgroundSpec::Points {
            points: vec![[15.0, 1.0], [30.0, 2.0], [55.0, 1.5]],
            interpolation: Interpolation::Spline,
        },
        BackgroundSpec::Debye {
            wavelength: 1.0,
            distances: vec![1.6],
        },
        BackgroundSpec::Measured {
            two_theta: vec![10.0, 60.0],
            intensity: vec![3.0, 4.0],
        },
        BackgroundSpec::Peaks(vec![Hump {
            position: 30.0,
            area: 50.0,
            fwhm: Sides::Each([4.0, 6.0]),
            eta: Sides::Both(0.5),
        }]),
        BackgroundSpec::Inverse { at: 15.0, terms: 3 },
    ];
    first.background_parts = parts.iter().map(|spec| spec.build().unwrap()).collect();
    first.background_filter = Some(400);
    first.terms = (specs.iter().map(|spec| spec.build(&first.phases).unwrap())).collect();
    let mut second = setup(40);
    second.phases[0].own_widths = true;
    second.weighting = Some(Weighting::Likelihood);
    second.radiation = Radiation::Electron;
    second.background_least = Some(0.1 + 0.2);
    let slit = TermSpec::VariableSlit.build(&second.phases).unwrap();
    second.terms.push(slit);
    let extinction = TermSpec::BeckerCoppens {
        phase: 0,
        solution: BeckerCoppensForm::Published,
        distribution: MosaicSpread::Gaussian,
        part: ExtinctionPart::Both,
        radius: 0.1 + 0.2,
        mosaic: 250.0,
        path: 1.5,
    };
    (second.terms).push(extinction.build(&second.phases).unwrap());
    second.phases[0].lengths = [
        ("O1".to_owned(), 5.803.into()),
        ("Pb1".to_owned(), [0.1 + 0.2, -13.82].into()),
    ]
    .into();
    second.phases[0].form_factors = [
        (
            "Pb1",
            r#"{"table": [[0.0, 82.1], [0.7, 40.0], [2.0, 9.5]]}"#,
        ),
        (
            "S1",
            r#"{"gaussians": {"terms": [[15.0, 3.3]], "constant": 0.7}}"#,
        ),
    ]
    .map(|(label, text)| (label.to_owned(), serde_json::from_str(text).unwrap()))
    .into();
    let mut beside = second.phases[0].clone();
    beside.name = "h".into();
    beside.intensities = Some(Listing {
        amount: Amount::ReducedAmplitude,
        reflections: vec![Listed {
            hkl: [0, 0, 2],
            multiplicity: 2,
            value: 0.1 + 0.2,
        }],
    });
    beside.shape = shape(r#"{"name": "split_pseudo_voigt", "eta_right": [0.7, 0.001]}"#);
    second.phases.push(beside);
    second.shape = shape(
        r#"{"name": "pearson_vii", "m": [2.0, 1.0, 5.0], "asymmetry": [-0.01, 0.0, 0.0, 0.0],
            "asymmetry_below": 40.0}"#,
    );
    let member = |name: &str, weight, setup| Member {
        name: name.into(),
        weight,
        setup,
    };
    let patterns = vec![member("one", 1.0, first), member("two", 2.5, second)];
    let project = Project::new(braggfit_engine::Experiment {
        patterns,
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap();
    let plain = project.snapshot().revision;
    let tie = Formula::parse("g/a")
        .unwrap()
        .linear(1.0, 1.0 / 3.0)
        .unwrap();
    for command in [
        Command::Set {
            name: "two/g/a".into(),
            value: 0.1 + 0.2 + 7.0,
        },
        Command::SetState {
            name: "g/b".into(),
            state: State::Tied(tie),
        },
        Command::SetState {
            name: "one/zero".into(),
            state: State::Free {
                min: Some(-0.1),
                max: None,
            },
        },
        Command::SetShape {
            pattern: "two".into(),
            phase: Some("g".into()),
            shape: shape(r#"{"name": "thompson_cox_hastings"}"#),
        },
        Command::SetShape {
            pattern: "two".into(),
            phase: Some("h".into()),
            shape: shape(
                r#"{"name": "triple_pseudo_voigt", "eta": [0.1, 0.0], "satellites": [0.28, 0.36],
                    "offset": 0.003}"#,
            ),
        },
        Command::SetShape {
            pattern: "two".into(),
            phase: None,
            shape: shape(
                r#"{"name": "numerical", "angles": [30.0, 90.5],
                    "table": [[-1.5, 0.0, 0.0], [-0.1, 0.9, 0.7], [0.3, 0.5, 0.8], [2, 0, 0]]}"#,
            ),
        },
        Command::SetMaxIterations {
            pattern: "one".into(),
            max_iterations: 60,
        },
        Command::SetRadiation {
            pattern: "one".into(),
            radiation: Radiation::XRay { polarization: 0.9 },
        },
        Command::Restore { revision: 1 },
        Command::SetExcluded {
            pattern: "two".into(),
            regions: vec![[25.0, 26.0], [25.5, 27.0]],
        },
        Command::SetAxial {
            pattern: "one".into(),
            axial: Some([0.1 + 0.2, 0.02]),
        },
        Command::SetRadius {
            pattern: "one".into(),
            radius_mm: Some(217.5),
        },
        Command::SetSampling {
            pattern: "one".into(),
            sampling: Sampling::Bins { width: 0.02 },
        },
        Command::SetRadiation {
            pattern: "two".into(),
            radiation: Radiation::Neutron,
        },
        Command::SetScatteringLengths {
            pattern: "two".into(),
            phase: "g".into(),
            lengths: [("O1".to_owned(), [5.803, -0.5].into())].into(),
        },
        Command::SetMagnetic {
            phase: "g".into(),
            magnetic: Some(magnetic()),
        },
        Command::SetTerms {
            pattern: "two".into(),
            terms: vec![
                TermSpec::MagneticLines { phase: 0 },
                TermSpec::SmallestMagneticSpacing { phase: 0, d: 1.25 },
                TermSpec::SatelliteSize { phase: 0 },
                TermSpec::CorrelatedStrain {
                    phase: 0,
                    components: [0, 1]
                        .map(|i| StrainComponent {
                            form: std::array::from_fn(|j| f64::from(i == j)),
                            start: 1.0e-3 / 3.0,
                        })
                        .to_vec(),
                    mixing: 0.25,
                },
                TermSpec::DirectedStrain {
                    phase: 1,
                    parts: [
                        StrainLaw::Stretch([1, -1, 0]),
                        StrainLaw::Cosine([0, 0, 1]),
                        StrainLaw::Uniform,
                        StrainLaw::L4,
                        StrainLaw::H2l2K2l2,
                        StrainLaw::H2k2K2l2,
                        StrainLaw::H2k2PlusK2l2OverN2,
                        StrainLaw::H2k2,
                    ]
                    .map(|law| DirectedPart {
                        law,
                        start: 1.0e-3 / 3.0,
                    })
                    .to_vec(),
                    mixing: 0.25,
                },
            ],
        },
        Command::SetState {
            name: "g/kx".into(),
            state: State::Free {
                min: None,
                max: None,
            },
        },
        Command::SetAnomalous {
            pattern: "one".into(),
            phase: "g".into(),
            anomalous: Anomalous {
                table: true,
                sites: [("O1".to_owned(), vec![[0.1 + 0.2, 0.03]])].into(),
            },
        },
        Command::SetOwnWidths {
            pattern: "one".into(),
            phase: "g".into(),
            own_widths: true,
        },
        Command::SetLeBail {
            pattern: "one".into(),
            phase: "g".into(),
            lebail: true,
        },
        Command::SetExtraction {
            pattern: "one".into(),
            phase: "g".into(),
            extraction: braggfit_engine::Extraction {
                region: Some([20.0, 60.0]),
                only: Some(braggfit_engine::Part::Main),
                listed: vec![[1.0, 0.0, 0.0], [0.0, 1.0, 1.0]],
                held: vec![braggfit_engine::Held {
                    hkl: [1.0, 0.0, 0.0],
                    area: 25.5,
                }],
                start: vec![braggfit_engine::Held {
                    hkl: [1.0, 1.0, 0.0],
                    area: 2.0,
                }],
                overlap: Some(braggfit_engine::Overlap {
                    within: 0.3,
                    tie: braggfit_engine::Tie::Weight(1.4),
                }),
            },
        },
        Command::SetParticles {
            pattern: "one".into(),
            particle_um: [("g".to_owned(), 28.5)].into(),
        },
    ] {
        project.execute(command).unwrap();
    }
    let operations = ["-x,1/2+y,1/2-z".into()].to_vec();
    let phase = "g".into();
    project
        .execute(Command::SetSymmetry { phase, operations })
        .unwrap();
    project.execute(restrained()).unwrap();
    project.execute(rigid()).unwrap();
    let ai = Caller {
        author: Author::Ai,
        base: None,
        threads: 0,
    };
    let general = PathBuf::from("../braggfit-engine/tests/data/general.cif");
    let commands = vec![
        Command::LoadData {
            pattern: "two".into(),
            path: "../braggfit-cli/tests/data/tiny.xye".into(),
            layout: None,
            frame: Some(1),
            min: Some(20.0),
            max: None,
            time_of_flight: None,
        },
        Command::AddPhase {
            name: "k".into(),
            path: general.clone(),
        },
        Command::SetModulated {
            phase: "k".into(),
            modulated: Some(modulated()),
        },
        Command::Set {
            name: "k/O1/x_s1".into(),
            value: 0.1 / 3.0,
        },
    ];
    project.change(ai, commands).unwrap();
    let revision = project.snapshot().revision;
    let bank = TimeOfFlight {
        relative_bins: Some(0.001 / 3.0),
        curve: Some(SpectrumCurve {
            range: [0.1 + 0.2, 1.0e6 / 3.0],
            terms: 2,
        }),
        ..TimeOfFlight::new(90.0, 5000.0, PulseShape::Crossover)
    };
    project
        .execute(Command::LoadData {
            pattern: "two".into(),
            path: "tests/data/times.xy".into(),
            layout: None,
            frame: None,
            min: None,
            max: None,
            time_of_flight: Some(bank),
        })
        .unwrap();
    project.execute(Command::Restore { revision }).unwrap();
    let detector = EnergyDispersive {
        spectrum: Some(vec![[10.0, 700.0], [30.0, 1000.0 / 3.0]]),
        curve: Some(SpectrumCurve {
            range: [10.0, 0.1 + 29.9],
            terms: 2,
        }),
        absorption: Some(EnergyAbsorption {
            shape: SpecimenShape::Plate,
            size_mm: 0.1 + 0.2,
            coefficients: vec![[10.0, 2.0], [30.0, 0.1 / 3.0]],
        }),
        ..EnergyDispersive::new(14.0)
    };
    // Before the magnetic structures, which X-rays do not see.
    project
        .execute(Command::Restore { revision: plain })
        .unwrap();
    project
        .execute(Command::LoadEnergies {
            pattern: "two".into(),
            path: "tests/data/energies.xy".into(),
            layout: None,
            min: None,
            max: Some(22.5),
            detector,
        })
        .unwrap();
    project
        .execute(Command::Restore { revision: plain })
        .unwrap();
    let mut ferromagnetic = magnetic();
    ferromagnetic.waves = vec![[0.0; 3]];
    if let Moments::Atoms(atoms) = &mut ferromagnetic.moments {
        atoms
            .iter_mut()
            .for_each(|atom| atom.moments[0].imaginary = [0.0; 3]);
        // Without a wave nothing goes round.
        atoms[2].form = MomentForm::Components;
    }
    for command in [
        Command::SetIntensities {
            pattern: "two".into(),
            phase: "h".into(),
            intensities: None,
        },
        Command::SetRadiation {
            pattern: "two".into(),
            radiation: Radiation::Neutron,
        },
        Command::SetMagnetic {
            phase: "g".into(),
            magnetic: Some(ferromagnetic),
        },
        Command::LoadIntensityList {
            pattern: "two".into(),
            path: "tests/data/white.int".into(),
            list: ListFile {
                phase: Some("g".into()),
                transmission: true,
                ..ListFile::new(IntensityFormat::White)
            },
            wavelength: None,
        },
        Command::LoadIntensityList {
            pattern: "two".into(),
            path: "tests/data/ratios.txt".into(),
            list: ListFile {
                phase: Some("g".into()),
                flipping: Some(Flipping {
                    field: [0.0, 0.1 + 0.2, 1.0],
                    polarization: 0.95,
                    flipper: 0.98,
                    listed_nuclei: false,
                    twin_fields: Vec::new(),
                    angle: None,
                }),
                ..ListFile::new(IntensityFormat::Columns)
            },
            wavelength: Some(0.71),
        },
        Command::Restore { revision: plain },
    ] {
        project.execute(command).unwrap();
    }
    let extinction = TermSpec::Extinction {
        phase: 0,
        model: ExtinctionModel::Anisotropic,
        start: 0.1 + 0.2,
    };
    for command in [
        Command::SetIntensities {
            pattern: "two".into(),
            phase: "h".into(),
            intensities: None,
        },
        Command::LoadIntensityList {
            pattern: "two".into(),
            path: "tests/data/twins.hkl".into(),
            list: ListFile {
                format: IntensityFormat::Hklf5,
                phase: Some("g".into()),
                kind: None,
                twins: Vec::new(),
                half_wavelength: true,
                domain_scales: true,
                flipping: None,
                min_over_sigma: Some(Least::All(-1.0e3)),
                weights: [("g".into(), 4.0)].into(),
                partial: None,
                transmission: false,
            },
            wavelength: Some(0.71),
        },
        Command::SetWeighting {
            pattern: "two".into(),
            weighting: Weighting::Shelx {
                a: 0.1 + 0.2,
                b: 0.5,
                c: -2.0,
                d: 0.3,
                e: 0.1,
                f: 1.0 / 3.0,
            },
        },
    ] {
        project.execute(command).unwrap();
    }
    let list = IntensityList::of(&project.snapshot().experiment.patterns[1].setup).unwrap();
    project
        .execute(Command::SetTerms {
            pattern: "two".into(),
            terms: vec![TermSpec::Intensities(list), extinction],
        })
        .unwrap();
    project.execute(Command::Restore { revision }).unwrap();
    let other = Project::new(setup(30)).unwrap();
    project.import(ai, general, &other).unwrap();
    project
}

fn modulated() -> Modulated {
    let harmonic = |cosine, sine| Harmonic { cosine, sine };
    Modulated {
        operations: ["-x1,1/2+x2,1/2-x3,-x4,1", "1/2+x1,1/2-x2,-x3,-x4,1"]
            .map(Into::into)
            .to_vec(),
        wave: [0.0, 0.0, 0.1 + 0.2],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: vec![ModulatedAtom {
            site: "O1".into(),
            occupancy: vec![[0.1 + 0.2, 0.0]],
            position: vec![harmonic([0.01, 0.0, 0.0], [0.02, 0.0, 0.01 / 3.0])],
            displacement: vec![DisplacementWave {
                cosine: vec![0.001 / 3.0],
                sine: vec![0.002],
            }],
            crenel: Some(Crenel {
                along: Vec::new(),
                centre: 0.1 + 0.2,
                width: 0.7,
                position: vec![[0.0, 0.01 / 3.0, 0.0]],
                displacement: vec![vec![0.001]],
            }),
            moment: Some(ModulatedMoment {
                form_factor: MagneticFormFactor {
                    ion: Some("Mn3+".into()),
                    curve: MagneticCurve::Table(vec![[0.0, 1.0], [0.1 + 0.2, 0.6], [2.0, 0.01]]),
                },
                multipoles: vec![Multipole::Slater {
                    slater: SlaterMultipole {
                        order: 3,
                        power: 4,
                        zeta: 0.1 + 0.2,
                    },
                }],
                mean: [0.5, 0.0, 0.1 + 0.2],
                waves: vec![harmonic([1.0, 0.0, 0.0], [0.0, 2.0, 0.0])],
            }),
        }],
    }
}

fn magnetic() -> Magnetic {
    let second = RadialTerm {
        weight: 1.0,
        order: 2,
        gaussians: [[1.5, 18.0], [0.5, 7.0], [0.1 + 0.2, 3.0]],
        constant: 0.002,
    };
    let atom = |name: &str, site: &str, form| MagneticAtom {
        name: name.into(),
        site: site.into(),
        image: "x,y,z".into(),
        multipoles: vec![
            Multipole::Integral(second),
            Multipole::Isotropic { isotropic: second },
            Multipole::Slater {
                slater: SlaterMultipole {
                    order: 4,
                    power: 4,
                    zeta: 0.1 + 0.2,
                },
            },
        ],
        form_factor: MagneticFormFactor {
            ion: Some("Mn3+".into()),
            curve: MagneticCurve::Integrals(vec![RadialTerm {
                weight: 1.0,
                order: 0,
                gaussians: [[0.4, 12.0], [0.5, 5.0], [0.1 + 0.2, 0.5]],
                constant: -0.2,
            }]),
        },
        moments: vec![FourierMoment {
            real: [1.0, 0.0, 0.1 + 0.2],
            imaginary: [0.0, 2.0, 0.0],
        }],
        form,
    };
    let mut atoms = vec![
        atom("m", "Pb1", MomentForm::Components),
        atom("n", "O1", MomentForm::Spherical),
        atom("o", "S1", MomentForm::Helix),
    ];
    let hydrogen = OrbitalRadial::Hydrogen {
        shell: 2,
        zeta: 0.1 + 0.2,
    };
    let coefficient = |m, imaginary| OrbitalCoefficient {
        m,
        real: 0.1 + 0.2,
        imaginary,
    };
    atoms[1].form_factor.curve = MagneticCurve::Orbitals(Box::new(Orbitals {
        degree: 1,
        radial: hydrogen.clone(),
        coefficients: vec![coefficient(0, None), coefficient(-1, Some(0.5))],
        s: Some(SOrbital {
            radial: hydrogen,
            real: 0.25,
            imaginary: Some(0.5),
        }),
        axes: Some([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]]),
    }));
    atoms[2].form_factor.curve = MagneticCurve::Slater(SlaterDensity {
        power: 4,
        zeta: 8.0,
    });
    Magnetic {
        nuclear: true,
        waves: vec![[0.1 + 0.2, 0.0, 0.0]],
        operations: vec!["x1,x2,x3,x4,1".into()],
        moments: Moments::Atoms(atoms),
    }
}

/// With every key a body can have in a file.
fn rigid() -> Command {
    let body = |name: &str, atoms: [Option<&str>; 2], internal, centre| Body {
        name: name.into(),
        phase: "g".into(),
        atoms: atoms.map(|label| label.map(Into::into)).to_vec(),
        internal,
        centre,
        angles: [30.0, 0.1 + 0.2, 0.0],
        tls: None,
    };
    let links = vec![Link::First, Link::Second { distance: 1.5 }];
    let bond = [Some("S1"), Some("O1")];
    let mut first = body("so", bond, Internal::ZMatrix(links), [0.4, 0.1, 0.7]);
    first.tls = Some(Tls {
        t: [0.01, 0.01, 0.02, 0.0, 0.0, 0.0],
        uiso: [("O1".into(), 0.1 + 0.2)].into(),
        ..Tls::default()
    });
    let places = vec![[0.0; 3], [1.0, 1.0, 0.0]];
    let lead = [None, Some("Pb1")];
    let second = body("lead", lead, Internal::Cartesian(places), [0.1, 0.2, 0.3]);
    Command::SetBodies(vec![first, second])
}

#[test]
fn a_rigid_body_and_its_fit_survive() {
    let path = directory("bodies").join("p.json");
    let project = project(50);
    project.execute(sqrt()).unwrap();
    let before = project.snapshot();
    let phase = &before.experiment.patterns[0].setup.phases[0];
    let whole = Body::from_atoms("so", phase, &["S1", "O1"], [0.4, 0.1, 0.7], ["O1", "Pb1"]);
    let lead = Body::from_atoms("lead", phase, &["Pb1"], [0.1, 0.2, 0.3], ["Pb1", "S1"]);
    let mut bodies = vec![whole.unwrap(), lead.unwrap()];
    let all = Command::SetBodies(bodies.clone());
    project.execute(all).unwrap();
    let value = |name: &str| project.snapshot().params[name].value;
    let set = |name: &str, value| {
        let name = name.into();
        project.execute(Command::Set { name, value })
    };
    set("g/so/x", 0.403).unwrap();
    assert!((value("g/S1/x") - 0.403).abs() < 1e-12);

    let refused = [
        ("g/S1/x", "is what rigid body so makes it"),
        ("g/Pb1/y", "is what rigid body lead makes it"),
    ];
    for (name, reason) in refused {
        let error = set(name, 0.3).unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    }
    let state = State::Free {
        min: None,
        max: None,
    };
    for name in ["g/so/x", "g/so/z"] {
        let (name, state) = (name.into(), state.clone());
        project.execute(Command::SetState { name, state }).unwrap();
    }
    refine(&project, Method::Rietveld);
    let fitted = project.snapshot();
    assert!((value("g/so/x") - 0.4).abs() < 1e-5);
    assert_eq!(value("g/so/x"), value("g/S1/x"));

    save(&project, &path).unwrap();
    survives_hdf5(&path);
    let opened = Project::open(&path).unwrap().snapshot();
    assert_eq!(opened.experiment.bodies, fitted.experiment.bodies);
    assert_eq!(opened.params, fitted.params);
    assert_eq!(opened.fit, fitted.fit);

    // One body as it was keeps its values, the atoms of the other stay, its parameters go.
    bodies.clone_from(&fitted.experiment.bodies);
    bodies.pop();
    let lead = value("g/Pb1/x");
    project.execute(Command::SetBodies(bodies)).unwrap();
    assert_eq!(value("g/so/x"), fitted.params["g/so/x"].value);
    assert_eq!(value("g/Pb1/x"), lead);
    let now = project.snapshot();
    assert!(!now.params.keys().any(|name| name.starts_with("g/lead/")));
    project.execute(Command::SetBodies(Vec::new())).unwrap();
    let now = project.snapshot();
    assert_eq!(now.params["g/S1/x"], fitted.params["g/S1/x"]);
    assert!(now.params.keys().eq(before.params.keys()));
}

fn restrained() -> Command {
    let turned = Image {
        rotation: [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
        translation: [0.5, 0.5, 1.0],
        ..Image::new("O1")
    };
    let restraint = |quantity, target, sigma| Restraint {
        quantity,
        target,
        sigma,
    };
    let phase = || "g".to_owned();
    let bond = Quantity::Distance {
        phase: phase(),
        atoms: [Image::new("S1"), turned.clone()],
    };
    let angle = Quantity::Angle {
        phase: phase(),
        atoms: [Image::new("Pb1"), Image::new("S1"), turned.clone()],
    };
    let difference = Quantity::Difference {
        phase: phase(),
        atoms: [
            [Image::new("S1"), turned],
            [Image::new("Pb1"), Image::new("O1")],
        ],
    };
    let sum = Quantity::Sum(vec![(1.0, "g/S1/occ".into()), (-0.5, "g/O1/occ".into())]);
    Command::SetRestraints(vec![
        restraint(bond, 1.5, 0.1 + 0.2),
        restraint(angle, 109.5, 20.0),
        restraint(sum, 0.5, 0.01),
        restraint(difference, 0.0, 0.5),
    ])
}

#[test]
fn restraints_and_what_a_fit_says_of_them_survive() {
    let path = directory("restraints").join("p.json");
    let project = project(50);
    project.execute(sqrt()).unwrap();
    project.execute(Command::SetRestraintsByChi2(true)).unwrap();
    let free = Command::SetState {
        name: "g/O1/occ".into(),
        state: State::Free {
            min: None,
            max: None,
        },
    };
    project.execute(free).unwrap();
    let geometry = |project: &Project, revision| {
        let request = Command::Geometry {
            revision,
            reach: 3.5,
        };
        match project.execute(request) {
            Ok(Reply::Geometry { found, .. }) => found,
            other => panic!("{other:?}"),
        }
    };
    let Command::SetRestraints(mut wrong) = restrained() else {
        unreachable!()
    };
    let before = project.snapshot();
    wrong[0].quantity = Quantity::Distance {
        phase: "g".into(),
        atoms: [Image::new("S1"), Image::new("S9")],
    };
    let error = project.execute(Command::SetRestraints(wrong)).unwrap_err();
    assert!(error.to_string().contains("S9"), "{error}");
    assert!(Arc::ptr_eq(&before, &project.snapshot()));

    project.execute(restrained()).unwrap();
    refine(&project, Method::Rietveld);
    let fitted = project.snapshot();
    let fit = fitted.fit.as_ref().unwrap();
    assert_eq!(fit.restraints.len(), 4);
    assert!(fit.covariance.is_some());
    let found = geometry(&project, None);
    assert!(!found.is_empty() && found.iter().all(|f| f.esd.is_some()));

    save(&project, &path).unwrap();
    survives_hdf5(&path);
    let opened = Project::open(&path).unwrap();
    assert_eq!(opened.snapshot().fit, fitted.fit);
    let restraints = |project: &Project| project.snapshot().experiment.restraints.clone();
    assert_eq!(restraints(&opened), restraints(&project));
    assert!(opened.snapshot().experiment.restraints_by_chi2);
    assert_eq!(geometry(&opened, None), found);

    // Another value has no esd; the fitted one gets its own back.
    let value = fitted.params["g/a"].value + 0.1;
    let name = "g/a".into();
    opened.execute(Command::Set { name, value }).unwrap();
    assert!(geometry(&opened, None).iter().all(|f| f.esd.is_none()));
    let revision = fitted.revision;
    opened.execute(Command::Restore { revision }).unwrap();
    assert_eq!(geometry(&opened, None), found);
}

#[test]
fn a_reloaded_project_is_the_same_and_refines_the_same() {
    let path = directory("reload").join("p.json");
    let project = project(50);
    project.execute(sqrt()).unwrap();
    refine(&project, Method::Rietveld);
    let scale = |value| Command::Set {
        name: "g/scale".into(),
        value,
    };
    project.execute(scale(1.7)).unwrap();
    save(&project, &path).unwrap();
    survives_hdf5(&path);
    let opened = Project::open(&path).unwrap();
    for (a, b) in history(&project).iter().zip(&history(&opened)) {
        assert_eq!(a.params, b.params);
        assert_eq!(a.fit, b.fit);
        assert_eq!((a.revision, &a.origin), (b.revision, &b.origin));
    }
    let fits = [&project, &opened].map(|project| match refine(project, Method::Rietveld) {
        End::Refined { outcome, .. } => outcome,
        other => panic!("{other:?}"),
    });
    assert_eq!(fits[0].values, fits[1].values);
    assert_eq!(fits[0].factors, fits[1].factors);
    assert_eq!(
        fits[0].patterns[0].calculated,
        fits[1].patterns[0].calculated
    );
    let opened_history = history(&opened).len();
    assert_eq!(opened_history, history(&project).len());
}

#[test]
fn everything_in_a_project_survives() {
    let directory = directory("everything");
    let [binary, first, second] = ["p.h5", "1.json", "2.json"].map(|name| directory.join(name));
    let project = everything();
    save(&project, &binary).unwrap();
    let opened = Project::open(&binary).unwrap();
    save(&project, &first).unwrap();
    save(&opened, &second).unwrap();
    assert_eq!(
        std::fs::read(&first).unwrap(),
        std::fs::read(&second).unwrap()
    );
    let calculate = |project: &Project| match project
        .execute(Command::Calculate { revision: None })
        .unwrap()
    {
        Reply::Calculated { patterns, .. } => patterns
            .into_iter()
            .map(|c| c.calculated)
            .collect::<Vec<_>>(),
        other => panic!("{other:?}"),
    };
    assert_eq!(calculate(&project), calculate(&opened));
}

#[test]
fn a_bank_of_times_survives() {
    let directory = directory("bank");
    let mut setup = setup(50);
    let data = Arc::make_mut(&mut setup.data);
    for (i, time) in data.two_theta.iter_mut().enumerate() {
        *time = 5000.0 * 1.0007f64.powi(i32::try_from(i).unwrap());
    }
    setup.radiation = Radiation::Neutron;
    let mut coefficients = [0.0; 12];
    (coefficients[0], coefficients[1]) = (1.5, 0.1 + 0.2);
    let bank = |spectrum, absorption, pulse| {
        TermSpec::TimeOfFlight(TimeOfFlight {
            relative_bins: Some(7.0e-4),
            spectrum: Some(spectrum),
            absorption: Some(absorption),
            ..TimeOfFlight::new(90.0, 5000.0, pulse)
        })
    };
    let banks = [
        bank(
            IncidentSpectrum::Table(vec![[4000.0, 700.0], [30000.0, 1000.0 / 3.0]]),
            BeamAbsorption::Cylinder {
                mu_r: 0.2,
                per_angstrom: 0.3,
                smallest: Some(0.01),
            },
            PulseShape::BackToBack,
        ),
        bank(
            IncidentSpectrum::Coefficients {
                range: [4000.0, 30000.0],
                coefficients,
            },
            BeamAbsorption::Exponential { coefficient: 0.1 },
            PulseShape::Crossover,
        ),
        bank(
            IncidentSpectrum::Table(vec![[4000.0, 700.0], [30000.0, 1.0]]),
            BeamAbsorption::ExponentialLinear { coefficient: 0.1 },
            PulseShape::BackToBack,
        ),
        bank(
            IncidentSpectrum::Table(vec![[4000.0, 700.0], [30000.0, 1.0]]),
            BeamAbsorption::Annulus {
                mu_r: 0.2,
                per_angstrom: 0.3,
                inner: 0.9,
                wall: Some(HolderWall {
                    thickness: 0.02,
                    mu_r: 0.1,
                    per_angstrom: 0.2,
                }),
            },
            PulseShape::BackToBack,
        ),
    ];
    setup.terms = vec![banks[0].build(&setup.phases).unwrap()];
    let project = Project::new(setup).unwrap();
    let calculate = |project: &Project| match project
        .execute(Command::Calculate { revision: None })
        .unwrap()
    {
        Reply::Calculated { patterns, .. } => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let mut earlier = Vec::new();
    for bank in &banks {
        project
            .execute(Command::SetTerms {
                pattern: "pattern".into(),
                terms: vec![bank.clone()],
            })
            .unwrap();
        let path = directory.join("p.json");
        save(&project, &path).unwrap();
        survives_hdf5(&path);
        let opened = Project::open(&path).unwrap();
        let setup = &opened.snapshot().experiment.patterns[0].setup;
        assert_eq!(setup.terms[0].spec().as_ref(), Some(bank));
        let calculated = calculate(&opened);
        assert_eq!(calculated, calculate(&project));
        assert_ne!(calculated, earlier);
        earlier = calculated;
    }
}

#[test]
fn a_file_that_was_saved_without_an_atom_opens_and_names_it() {
    let project = project(5);
    let path = directory("lost-atom").join("p.json");
    save(&project, &path).unwrap();
    let mut saved: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let cif = saved["cifs"][0].as_str().unwrap().trim_end().to_owned();
    saved["cifs"][0] = format!("{cif}\nZ1 O 0.1 0.6 0.1 1 -0.003\n").into();
    std::fs::write(&path, saved.to_string()).unwrap();
    let opened = Project::open(&path).unwrap();
    let calculated = |own: &Project| match own.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    assert_eq!(calculated(&opened), calculated(&project));
    save(&opened, &path).unwrap();
    survives_hdf5(&path);
    let text = std::fs::read_to_string(&path).unwrap();
    let old = text.replace("# BraggFit left out", "# hrpd left out");
    assert_ne!(old, text);
    for text in [text, old] {
        std::fs::write(&path, text).unwrap();
        let again = Project::open(&path).unwrap().snapshot();
        let phase = &again.experiment.patterns[0].setup.phases[0];
        let notes = phase.cif_notes();
        assert!(
            notes.iter().any(|note| note.contains("Z1 O 0.1")),
            "{notes:?}"
        );
    }
}

/// If this fails, what a file holds has changed: raise `VERSION`, keep reading the old ones, and
/// add a file of the new one beside them.
fn can_still_be_read(version: u32) {
    let kept =
        Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/data/version-{version}.json"));
    let opened = Project::open(&kept).unwrap();
    let again = directory(&format!("kept-{version}")).join("p.json");
    save(&opened, &again).unwrap();
    let [old, new] = [&kept, &again].map(|path| std::fs::read_to_string(path).unwrap());
    let numbered = |number| format!("\"format_version\":{number},");
    let old = old
        .trim_end()
        .replace("/sigmaQ", "/sigma_over_d2")
        // Before version 59 moments by size and angles had a mark of their own.
        .replace(r#""spherical":true"#, r#""form":"spherical""#)
        .replacen(&numbered(version), &numbered(VERSION), 1)
        .replacen(
            r#"{"format":"hrpd-project""#,
            r#"{"format":"braggfit-project""#,
            1,
        )
        // The body of version 21 was written with the numbers that its solution started from.
        .replacen(
            r#""centre":[0.3,0.2,0.4],"angles":[137.0680332350591,"#,
            r#""centre":[0.375,0.2,0.4],"angles":[40.5,"#,
            1,
        )
        // Up to version 50 a tied value was kept as it was before it was tied.
        .replace(
            r#""g/b":{"value":7.0,"state":{"tied":"#,
            r#""g/b":{"value":6.333333333333333,"state":{"tied":"#,
        );
    // The earlier versions had no such widths of a pulse: they are added as fixed zeros.
    let mut new = new;
    for (since, name) in [
        (28, "sigma_over_d2"),
        (28, "betaQ"),
        (31, "sigma_times_d"),
        (31, "alphaQ"),
    ] {
        for owner in ["pattern", "two"].iter().filter(|_| version < since) {
            let zero = format!(r#""{owner}/{name}":{{"value":0.0,"state":"fixed"}},"#);
            new = new.replace(&zero, "");
        }
    }
    assert!(old == new, "the format has changed since version {version}");
}

/// A test for each, so that they run side by side.
macro_rules! versions {
    ($($name:ident $version:literal)*) => {
        mod a_file_of_every_version_can_still_be_read {
            $(#[test]
            fn $name() {
                super::can_still_be_read($version);
            })*
        }

        const TESTED: &[u32] = &[$($version),*];
    };
}

versions! {
    version_1 1
    version_2 2
    version_3 3
    version_4 4
    version_5 5
    version_6 6
    version_7 7
    version_8 8
    version_9 9
    version_10 10
    version_11 11
    version_12 12
    version_13 13
    version_14 14
    version_15 15
    version_16 16
    version_17 17
    version_18 18
    version_19 19
    version_20 20
    version_21 21
    version_22 22
    version_23 23
    version_24 24
    version_25 25
    version_26 26
    version_27 27
    version_28 28
    version_29 29
    version_30 30
    version_31 31
    version_32 32
    version_33 33
    version_34 34
    version_35 35
    version_36 36
    version_37 37
    version_38 38
    version_39 39
    version_40 40
    version_41 41
    version_42 42
    version_43 43
    version_44 44
    version_45 45
    version_46 46
    version_47 47
    version_48 48
    version_49 49
    version_50 50
    version_51 51
    version_52 52
    version_53 53
    version_54 54
    version_55 55
    version_56 56
    version_57 57
    version_58 58
    version_59 59
}

/// The file is of the last program that was named hrpd.
#[test]
fn an_hdf5_file_from_before_the_name_braggfit_opens_and_is_saved_under_it() {
    let old = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/before-braggfit.h5");
    let path = directory("before-braggfit").join("p.json");
    save(&Project::open(&old).unwrap(), &path).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.starts_with(r#"{"format":"braggfit-project","#));
    survives_hdf5(&path);
}

#[test]
fn no_version_is_left_out() {
    assert!(TESTED.iter().copied().eq(1..=VERSION));
}

#[test]
fn an_old_displacement_of_a_plate_under_a_fixed_beam_is_left_out_with_a_note() {
    let path = directory("old-displacement").join("p.json");
    let mut setup = setup(50);
    setup.radius_mm = Some(200.0);
    setup.terms = vec![
        TermSpec::FixedIncidence { incidence: 5.0 }
            .build(&setup.phases)
            .unwrap(),
    ];
    let project = Project::new(setup).unwrap();
    let restraint = |name: &str| Restraint {
        quantity: Quantity::Sum(vec![(1.0, name.into())]),
        target: 0.0,
        sigma: 0.1,
    };
    let both = vec![restraint("g/scale"), restraint("pattern/background/0")];
    project.execute(Command::SetRestraints(both)).unwrap();
    save(&project, &path).unwrap();
    let now = std::fs::read_to_string(&path).unwrap();
    assert!(!now.contains("displacement"));
    let zero = r#""pattern/zero":{"value":0.0,"state":"fixed"}"#;
    assert!(now.contains(zero));
    for (value, is_moved) in [("0.0", false), ("0.25", true)] {
        let tied = r#""pattern/zero":{"value":0.0,"state":{"tied":"{pattern/displacement} * 2"}}"#;
        let own = format!(r#""pattern/displacement":{{"value":{value},"state":"fixed"}}"#);
        std::fs::write(&path, now.replace(zero, &format!("{own},{tied}"))).unwrap();
        let opened = Project::open(&path).unwrap();
        let snapshot = opened.snapshot();
        assert!(!snapshot.params.contains_key("pattern/displacement"));
        let zero = &snapshot.params["pattern/zero"];
        assert_eq!(zero.state, State::Fixed);
        assert_eq!(zero.value, 2.0 * value.parse::<f64>().unwrap());
        let [note] = snapshot.notes() else {
            panic!("{:?}", snapshot.notes())
        };
        assert!(note.contains("pattern/displacement is left out"), "{note}");
        assert_eq!(note.contains("it was 0.25 mm"), is_moved, "{note}");
        assert!(matches!(
            opened.execute(Command::Calculate { revision: None }),
            Ok(Reply::Calculated { .. })
        ));
        let set = Command::Set {
            name: "pattern/zero".into(),
            value: 0.0,
        };
        opened.execute(set).unwrap();
        assert!(opened.snapshot().notes().is_empty());
        save(&opened, &path).unwrap();
        assert!(Project::open(&path).unwrap().snapshot().notes().is_empty());
    }
    let own = r#""pattern/displacement":{"value":0.0,"state":"fixed"}"#;
    let old = now
        .replace(zero, &format!("{own},{zero}"))
        .replace(r#"[1.0,"g/scale"]"#, r#"[1.0,"pattern/displacement"]"#);
    std::fs::write(&path, old).unwrap();
    let snapshot = Project::open(&path).unwrap().snapshot();
    assert_eq!(
        snapshot.experiment.restraints,
        [restraint("pattern/background/0")]
    );
    let [_, note] = snapshot.notes() else {
        panic!("{:?}", snapshot.notes())
    };
    assert!(note.contains("restraints"), "{note}");
}

#[test]
fn other_files_are_refused_and_change_nothing() {
    let directory = directory("refused-files");
    let path = directory.join("p.json");
    let project = project(50);
    save(&project, &path).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let version = format!("\"format_version\":{VERSION}");
    assert!(text.contains(&version));
    let newer = format!("\"format_version\":{},\"unknown\":1", VERSION + 1);
    let before = project.snapshot();
    for (text, reason) in [
        (
            text.replace(&version, &newer),
            "a newer BraggFit wrote this file",
        ),
        (
            text.replace("braggfit-project", "other"),
            "this is a other file",
        ),
        (text[..text.len() / 2].to_owned(), "this is not a project"),
        (
            text.replace("\"experiment\":0", "\"experiment\":9"),
            "experiment 9 is missing",
        ),
        (
            text.replace("\"g/scale\"", "\"g/other\""),
            "revision 0 has no g/scale",
        ),
    ] {
        std::fs::write(&path, text).unwrap();
        let open = Command::Open { path: path.clone() };
        let error = project.execute(open).unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
        assert!(Arc::ptr_eq(&before, &project.snapshot()));
    }
}

#[test]
fn a_save_that_fails_keeps_the_old_file() {
    for name in ["p.json", "p.h5"] {
        a_failed_save_keeps(name);
    }
}

fn a_failed_save_keeps(name: &str) {
    let directory = directory("failed-save");
    let path = directory.join(name);
    save(&project(50), &path).unwrap();
    let old = std::fs::read(&path).unwrap();
    // Neither kind of file takes an infinity.
    let mut bad = setup(50);
    bad.lines[0].weight = f64::INFINITY;
    let refused = Project::new(bad).and_then(|project| save(&project, &path));
    assert!(refused.is_err());
    assert_eq!(std::fs::read(&path).unwrap(), old);
    assert_eq!(std::fs::read_dir(&directory).unwrap().count(), 1);
}

const TARGET: &str = "BRAGGFIT_TEST_SAVE_TARGET";

/// Saves two projects in turn for ever if it is started by the test below.
#[test]
fn saves_until_it_is_killed() {
    let Ok(path) = std::env::var(TARGET) else {
        return;
    };
    let projects = [project(50), project(40)];
    for project in projects.iter().cycle() {
        save(project, Path::new(&path)).unwrap();
        println!("saved");
    }
}

#[test]
fn a_killed_save_leaves_a_whole_json_file() {
    a_killed_save_leaves(&directory("killed-json").join("p.json"));
}

#[test]
fn a_killed_save_leaves_a_whole_hdf5_file() {
    a_killed_save_leaves(&directory("killed-hdf5").join("p.h5"));
}

fn a_killed_save_leaves(path: &Path) {
    let whole = [project(50), project(40)].map(|project| {
        save(&project, path).unwrap();
        std::fs::read(path).unwrap()
    });
    assert_ne!(whole[0], whole[1]);
    for round in 0..20 {
        let mut child = Process::new(std::env::current_exe().unwrap())
            .args(["--exact", "saves_until_it_is_killed", "--nocapture"])
            .env(TARGET, path)
            .stdout(std::process::Stdio::piped())
            .spawn()
            .unwrap();
        let mut lines = BufReader::new(child.stdout.take().unwrap()).lines();
        assert!(lines.any(|line| line.unwrap().contains("saved")));
        std::thread::sleep(Duration::from_millis(3 * round));
        child.kill().unwrap();
        child.wait().unwrap();
        assert!(whole.contains(&std::fs::read(path).unwrap()), "{round}");
        Project::open(path).unwrap();
    }
}

#[test]
fn an_empty_project_waits_for_its_model() {
    let project = Project::new(braggfit_engine::Experiment {
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
        patterns: Vec::new(),
    })
    .unwrap();
    let set = Command::Set {
        name: "scale".into(),
        value: 1.0,
    };
    assert!(project.execute(set).is_err());
    let refine = Command::Refine {
        method: braggfit_project::Method::Rietveld,
    };
    assert!(project.execute(refine).is_err());
    let full = everything();
    let from = "somewhere".into();
    project.import(Caller::default(), from, &full).unwrap();
    let path = directory("empty").join("project.json");
    save(&project, &path).unwrap();
    let again = Project::open(&path).unwrap();
    assert_eq!(history(&again).len(), 2);
    assert_eq!(again.snapshot().params, full.snapshot().params);
}

#[test]
fn the_angles_of_a_moment_survive() {
    let directory = directory("angles");
    let mut setup = setup(50);
    setup.radiation = Radiation::Neutron;
    setup.phases[0].magnetic = Some(magnetic());
    let project = Project::new(setup).unwrap();
    let set = |name: &str, value| {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    };
    // Along the pole the components say nothing of φ.
    for (name, value) in [("size", 2.5), ("theta", 0.0), ("phi", 100.0 / 3.0)] {
        set(&format!("g/n/{name}"), value);
    }
    project
        .execute(Command::SetState {
            name: "g/n/iphi".into(),
            state: State::Tied(Formula::parse("{g/n/phi} + 90").unwrap()),
        })
        .unwrap();
    let path = directory.join("p.json");
    save(&project, &path).unwrap();
    survives_hdf5(&path);
    let opened = Project::open(&path).unwrap();
    let (before, after) = (project.snapshot(), opened.snapshot());
    assert_eq!(before.params, after.params);
    assert_eq!(after.params["g/n/phi"].value, 100.0 / 3.0);
    assert!(!after.params.contains_key("g/n/mx") && after.params.contains_key("g/m/mx"));
}

#[test]
fn a_correlated_strain_survives() {
    let directory = directory("correlated");
    let project = project(50);
    let strain = TermSpec::CorrelatedStrain {
        phase: 0,
        components: [0, 1, 2]
            .map(|i| StrainComponent {
                form: std::array::from_fn(|j| f64::from(i == j) * (0.1 + 0.2)),
                start: 1.0e-3 / 3.0,
            })
            .to_vec(),
        mixing: 0.25,
    };
    project
        .execute(Command::SetTerms {
            pattern: "pattern".into(),
            terms: vec![strain.clone()],
        })
        .unwrap();
    let set = |name: &str, value| {
        project.execute(Command::Set {
            name: name.into(),
            value,
        })
    };
    set("g/strain1_2", -0.7).unwrap();
    set("g/strain1_3", -0.7).unwrap();
    let path = directory.join("p.json");
    save(&project, &path).unwrap();
    survives_hdf5(&path);
    let opened = Project::open(&path).unwrap();
    let (before, after) = (project.snapshot(), opened.snapshot());
    let terms = &after.experiment.patterns[0].setup.terms;
    assert_eq!(terms[0].spec(), Some(strain));
    assert_eq!(before.params, after.params);
    assert_eq!(after.params["g/strain1_2"].value, -0.7);
}

#[test]
fn a_harmonic_strain_survives() {
    let path = directory("harmonic").join("p.json");
    let project = project(50);
    let strain = TermSpec::HarmonicStrain {
        phase: 0,
        strain: 1.0e-3 / 3.0,
        order: 4,
        mixing: 0.25,
    };
    project
        .execute(Command::SetTerms {
            pattern: "pattern".into(),
            terms: vec![strain.clone()],
        })
        .unwrap();
    project
        .execute(Command::Set {
            name: "g/strain_2_0".into(),
            value: -0.7,
        })
        .unwrap();
    save(&project, &path).unwrap();
    survives_hdf5(&path);
    let opened = Project::open(&path).unwrap().snapshot();
    let terms = &opened.experiment.patterns[0].setup.terms;
    assert_eq!(terms[0].spec(), Some(strain));
    assert_eq!(project.snapshot().params, opened.params);
    assert_eq!(opened.params["g/strain_2_0"].value, -0.7);
}

#[test]
fn a_project_that_waits_for_a_scattering_length_opens_and_takes_one() {
    let directory = directory("resonant");
    let [cif, path] = ["sm.cif", "p.json"].map(|name| directory.join(name));
    let general =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    let text = std::fs::read_to_string(general).unwrap();
    std::fs::write(&cif, text.replace("Pb1 Pb", "Pb1 Sm")).unwrap();
    let mut resonant = setup(50);
    resonant.radiation = Radiation::Neutron;
    resonant.phases = vec![Phase::from_cif("g", &cif).unwrap()];
    save(&Project::new(resonant).unwrap(), &path).unwrap();
    survives_hdf5(&path);

    let project = Project::open(&path).unwrap();
    let calculate = || project.execute(Command::Calculate { revision: None });
    let refused = calculate().unwrap_err().to_string();
    assert!(refused.contains("g/Pb1: "), "{refused}");
    assert!(
        refused.contains("of Sm changes with the wavelength"),
        "{refused}"
    );
    let End::Failed(reason) = refine(&project, Method::Rietveld) else {
        panic!("refined without a length");
    };
    assert_eq!(reason, refused);
    project.execute(sqrt()).unwrap();
    let extracted = refine(&project, Method::LeBail);
    assert!(matches!(extracted, End::Refined { .. }), "{extracted:?}");

    let lengths = Command::SetScatteringLengths {
        pattern: "pattern".into(),
        phase: "g".into(),
        lengths: [("Pb1".to_owned(), [0.8, -1.65].into())].into(),
    };
    project.execute(lengths).unwrap();
    calculate().unwrap();
}

#[test]
fn atoms_spread_through_bodies_survive() {
    let directory = directory("bodies");
    let project = project(50);
    let (z, x) = ([0.0, 1.0, 0.0], [1.0, 0.0, 0.5]);
    let radii = [0.4, 0.5];
    let length = 0.1 + 0.2;
    let cylinder = Solid::Cylinder {
        radii,
        length,
        z,
        x,
    };
    let radii = [0.4, 0.5, 0.1 + 0.2];
    let shell = Shell {
        radius: 0.7,
        order: 2,
    };
    let given: BTreeMap<String, Cloud> = [
        ("Pb1".to_owned(), shell.into()),
        ("S1".to_owned(), Solid::Ellipsoid { radii, z, x }.into()),
        ("O1".to_owned(), cylinder.into()),
    ]
    .into();
    project
        .execute(Command::SetShells {
            phase: "g".into(),
            shells: given.clone(),
        })
        .unwrap();
    let path = directory.join("p.json");
    save(&project, &path).unwrap();
    survives_hdf5(&path);
    let opened = Project::open(&path).unwrap().snapshot();
    assert_eq!(opened.experiment.patterns[0].setup.phases[0].shells, given);
    assert_eq!(opened.params, project.snapshot().params);
}

#[test]
fn a_stack_with_faults_survives_with_its_values() {
    let directory = directory("stack");
    let setup = setup(50);
    let atoms = setup.phases[0].sites().into_iter().map(|site| site.label);
    let follows = |probability, shift| StackTransition {
        from: "A".into(),
        to: "A".into(),
        probability,
        shift,
        spread: StackSpread::Plane([0.0, 0.1 + 0.2]),
    };
    let mut turned = follows(Some(0.1), [0.0, 0.5, 1.0]);
    turned.spread = StackSpread::Tensor([0.02, 0.01, 0.3, 0.0, -0.004, 0.1 + 0.2 - 0.3]);
    let given = Stacked {
        layers: vec![StackLayer {
            name: "A".into(),
            atoms: atoms.collect(),
        }],
        transitions: vec![follows(None, [0.0, 0.0, 1.0]), turned],
        count: StackCount::Mean(30.0),
        average: Some(Average::Cycle {
            cycle: vec![1, 2],
            group: "P 1".into(),
        }),
        width: Some([150.0, 90.0]),
        texture: Some(StackTexture {
            axis: TextureAxis::Spindle,
            march: 0.7,
        }),
    };
    let project = Project::new(setup).unwrap();
    let alone = Command::SetSymmetry {
        phase: "g".into(),
        operations: vec!["x,y,z".into()],
    };
    project.execute(alone).unwrap();
    let set = |faults| Command::SetFaults {
        phase: "g".into(),
        faults,
    };
    project.execute(set(Some(given.clone()))).unwrap();
    project
        .execute(Command::Set {
            name: "g/stacking_2_probability".into(),
            value: 0.3,
        })
        .unwrap();
    let path = directory.join("p.json");
    save(&project, &path).unwrap();
    survives_hdf5(&path);
    let opened = Project::open(&path).unwrap();
    let now = opened.snapshot();
    let faults = now.experiment.patterns[0].setup.phases[0].faults.as_ref();
    let shown = faults.unwrap().with_values("g", &now.params);
    assert_eq!(faults, Some(&given));
    assert_eq!(shown.transitions[1].probability, Some(0.3));
    let unit = |name| braggfit_project::units::unit(&now.experiment, name);
    assert_eq!(unit("g/stacking_1_spread_normal"), unit("g/b_overall"));
    assert_eq!(unit("g/stacking_2_spread_13"), unit("g/b_overall"));
    assert_eq!(unit("g/stacking_2_y"), Some(""));
    // The numbers that come with the command count, not those from before it.
    opened.execute(set(Some(given))).unwrap();
    let anew = &opened.snapshot().params["g/stacking_2_probability"];
    assert_eq!(anew.value, 0.1);
    opened.execute(set(None)).unwrap();
    let left = opened.snapshot();
    assert!(!left.params.keys().any(|name| name.contains("stacking")));
}

#[test]
fn a_tied_value_that_was_saved_apart_from_its_formula_is_read_with_the_formula() {
    let folder = directory("tied-apart");
    let project = Project::new(setup(1)).unwrap();
    let name = "pattern/background/1";
    let state = State::Tied(Formula::parse("2 * {g/scale}").unwrap());
    let set = |command| project.execute(command).unwrap();
    set(Command::Set {
        name: "g/scale".into(),
        value: 3.0,
    });
    set(Command::SetState {
        name: name.into(),
        state,
    });
    let path = folder.join("tied.json");
    save(&project, &path).unwrap();
    let mut saved: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let last = (saved["history"].as_array_mut().unwrap().last_mut()).unwrap();
    let own = last["params"][name].as_object_mut().unwrap();
    assert_eq!(own["value"], 6.0);
    own["value"] = 0.25.into();
    std::fs::write(&path, saved.to_string()).unwrap();
    let read = Project::open(&path).unwrap().snapshot();
    assert_eq!(read.params[name].value, 6.0);
}
