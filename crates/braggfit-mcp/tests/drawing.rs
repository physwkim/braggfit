//! Files for drawing programs against structures whose atoms and moments are worked out by hand.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::path::Path;
use std::sync::Arc;

use braggfit_engine::{
    Component, Coordination, Crenel, Formula, FourierMoment, Harmonic, IntensityList, Line,
    ListKind, Magnetic, MagneticAtom, MagneticDomain, MagneticFormFactor, Modulated, ModulatedAtom,
    Moments, Period, Phase, RadialTerm, Radiation, Sampling, Setup, State, TermSpec, Weighting,
};
use braggfit_io::Pattern;
use braggfit_mcp::drawing::{Arrows, Look, drawing};
use braggfit_mcp::magnetic::{Own, Quantity, choices};
use braggfit_mcp::structure::{Basis, Choice, Mode, Pointer, amplitudes, drawn as in_3d};
use braggfit_project::{Command, Project};

fn phase(group: &str, cell: [f64; 6], sites: &str) -> Phase {
    let [a, b, c, alpha, beta, gamma] = cell;
    let text = format!(
        "data_t\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n{sites}"
    );
    Phase::from_cif_text("t", Arc::from(text)).unwrap()
}

fn project(phase: Phase) -> Project {
    Project::new(setup(phase)).unwrap()
}

fn setup(phase: Phase) -> Setup {
    let two_theta: Vec<f64> = (0..200).map(|i| 15.0 + 0.1 * f64::from(i)).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.5)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 5,
        terms: Vec::new(),
    }
}

fn drawn(project: &Project, look: &Look, file: &str) -> String {
    drawing(project, None, None, look, Path::new(file))
        .unwrap()
        .text
}

/// The numbers of the lines after `head` up to the first line that `ends`.
fn lines<'a>(text: &'a str, head: &str, ends: impl Fn(&str) -> bool) -> Vec<Vec<&'a str>> {
    let mut all = text.lines().skip_while(|line| *line != head).skip(1);
    let mut found = Vec::new();
    while let Some(line) = all.next().filter(|line| !ends(line)) {
        found.push(line.split_whitespace().collect());
    }
    found
}

fn numbers(words: &[&str]) -> Vec<f64> {
    words.iter().map(|word| word.parse().unwrap()).collect()
}

fn near(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(a, b)| (a - b).abs() < 2.0e-5)
}

/// A right-handed screw of 2 μ_B along c that turns by 90° from cell to cell.
fn screw() -> Project {
    project(helix())
}

fn helix() -> Phase {
    let sites = "Fe Fe3+ 0 0 0 1 0.004\nO O2- 0.25 0.1 0.2 0.5 0.01\n\
                 loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n\
                 _atom_site_aniso_U_33\n_atom_site_aniso_U_23\n_atom_site_aniso_U_13\n\
                 _atom_site_aniso_U_12\nO 0.01 0.02 0.03 0.001 0.002 0.003\n";
    let mut phase = phase("P 4", [4.0, 4.0, 6.0, 90.0, 90.0, 90.0], sites);
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0, 0.0, 0.25]],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: "Fe".into(),
            image: "x,y,z".into(),
            multipoles: Vec::new(),
            form_factor: MagneticFormFactor::from(vec![RadialTerm {
                weight: 1.0,
                order: 0,
                gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
                constant: 0.0,
            }]),
            moments: vec![FourierMoment {
                real: [2.0, 0.0, 0.0],
                imaginary: [0.0, 2.0, 0.0],
            }],
            form: braggfit_engine::MomentForm::Components,
        }]),
    });
    phase
}

const TURNS: [[f64; 3]; 4] = [
    [2.0, 0.0, 0.0],
    [0.0, 2.0, 0.0],
    [-2.0, 0.0, 0.0],
    [0.0, -2.0, 0.0],
];

#[test]
fn a_magnetic_cif_has_the_screw_in_four_cells() {
    let text = drawn(&screw(), &Look::default(), "a.mcif");
    assert!(text.contains("_cell_length_c 24.000000\n"), "{text}");
    let atoms = lines(&text, "_atom_site_U_iso_or_equiv", |line| line == "loop_");
    assert_eq!(atoms.len(), 4 + 4 * 4, "{text}");
    let tensors = lines(&text, "_atom_site_aniso_U_12", |line| line == "loop_");
    assert_eq!(tensors.len(), 4 * 4, "{text}");
    for own in &tensors {
        let atom = atoms.iter().find(|atom| atom[0] == own[0]).unwrap();
        // 11 22 33 23 13 12: a quarter turn changes 11 with 22.
        let turned = near(&numbers(&atom[2..3]), &[0.9]) || near(&numbers(&atom[2..3]), &[0.1]);
        let known = [[0.01, 0.02, 0.03], [0.02, 0.01, 0.03]][usize::from(turned)];
        assert!(near(&numbers(&own[1..4]), &known), "{text}");
    }
    let moments = lines(&text, "_atom_site_moment.crystalaxis_z", |_| false);
    assert_eq!(moments.len(), 4, "{text}");
    for own in &moments {
        let atom = atoms.iter().find(|atom| atom[0] == own[0]).unwrap();
        assert_eq!(atom[1], "Fe");
        let place = numbers(&atom[2..5]);
        let turn = (place[2] * 4.0).round() as usize;
        assert!(near(&place, &[0.0, 0.0, turn as f64 / 4.0]), "{text}");
        assert!(near(&numbers(&own[1..]), &TURNS[turn]), "{text}");
    }
}

#[test]
fn a_drawing_has_the_moments_of_the_domain_that_is_asked_for() {
    let phase = helix();
    let domains = [
        MagneticDomain {
            conjugate: true,
            ..MagneticDomain::FIRST
        },
        MagneticDomain {
            rotation: [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
            ..MagneticDomain::FIRST
        },
    ];
    let mut setup = setup(phase);
    let one = |n: i32| {
        vec![Component {
            hkl: [n % 3, n / 3 % 3, 1 + n / 9],
            ..Component::default()
        }]
    };
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping: None,
        observations: Arc::new((0..27).map(one).collect()),
    });
    let domains = TermSpec::MagneticDomains {
        phase: 0,
        domains: domains.to_vec(),
    };
    setup.data = Arc::new(Pattern {
        intensity: vec![1.0; 27],
        two_theta: (1..=27).map(f64::from).collect(),
        sigma: None,
    });
    setup.background_terms = 0;
    setup.terms = [list, domains]
        .map(|own| own.build(&setup.phases).unwrap())
        .to_vec();
    let project = Project::new(setup).unwrap();
    // The places in the turn of the first domain, from cell to cell.
    for (domain, turns) in [(1, [0, 1, 2, 3]), (2, [0, 3, 2, 1]), (3, [1, 2, 3, 0])] {
        let look = Look {
            domain: Some(domain),
            ..Look::default()
        };
        let own = vesta(&drawn(&project, &look, "a.vesta"));
        assert_eq!(own.vectors.len(), 4);
        for (vector, _, carriers) in &own.vectors {
            let place = own.sites[carriers[0] - 1].3[2];
            let turn = turns[(place * 4.0).round() as usize];
            assert!(near(vector, &TURNS[turn]), "{domain} {place} {vector:?}");
        }
        let magnetic = drawn(&project, &look, "a.mcif");
        assert_eq!(
            magnetic == drawn(&project, &Look::default(), "a.mcif"),
            domain == 1
        );
    }
    let refused =
        |look: &Look, file: &str| drawing(&project, None, None, look, Path::new(file)).unwrap_err();
    let look = |domain| Look {
        domain: Some(domain),
        ..Look::default()
    };
    assert!(refused(&look(4), "a.fst").contains("domains 1 to 3"));
    assert!(refused(&look(0), "a.fst").contains("domains 1 to 3"));
    assert!(refused(&look(2), "a.sch").contains("moments alone"));
    let none = drawing(&screw(), None, None, &look(1), Path::new("a.fst")).unwrap_err();
    assert!(none.contains("no magnetic domains"), "{none}");
}

#[derive(Default)]
struct Vesta {
    cell: Vec<f64>,
    /// Label, symbol, occupancy and position.
    sites: Vec<(String, String, f64, [f64; 3])>,
    u_iso: Vec<f64>,
    /// 11, 22, 33, 12, 13, 23
    u_aniso: Vec<Vec<f64>>,
    bonds: Vec<Vec<String>>,
    /// Components, whether polar, and the numbers of the sites that carry it.
    vectors: Vec<([f64; 3], bool, Vec<usize>)>,
    model: usize,
    scale: f64,
    /// Its name, and the level of the surface.
    map: Option<(String, f64)>,
}

/// By the field list at griffin-group.github.io/vestacrystparser/file_format.html; a line with
/// other entries than those listed there, or a section out of its order, fails.
fn vesta(text: &str) -> Vesta {
    const ORDER: [&str; 36] = [
        "CRYSTAL",
        "TITLE",
        "IMPORT_DENSITY",
        "GROUP",
        "SYMOP",
        "TRANM",
        "LTRANSL",
        "LORIENT",
        "LMATRIX",
        "CELLP",
        "STRUC",
        "THERI",
        "THERT",
        "THERM",
        "SHAPE",
        "BOUND",
        "SBOND",
        "SITET",
        "VECTR",
        "VECTT",
        "SPLAN",
        "LBLAT",
        "LBLSP",
        "DLATM",
        "DLBND",
        "DLPLY",
        "PLN2D",
        "ISURF",
        "ATOMT",
        "STYLE",
        "DISPF",
        "MODEL",
        "SURFS",
        "SECTS",
        "FORMS",
        "ATOMS",
    ];
    fn table<'a>(rows: &[Vec<&'a str>], width: usize, zeros: usize) -> Vec<Vec<&'a str>> {
        let (end, rows) = rows.split_last().unwrap();
        assert_eq!(*end, vec!["0"; zeros]);
        assert!(rows.iter().all(|row| row.len() == width), "{rows:?}");
        rows.to_vec()
    }
    fn count(rows: &[Vec<&str>]) {
        for (number, row) in rows.iter().enumerate() {
            assert_eq!(row[0], (number + 1).to_string());
        }
    }
    assert!(text.starts_with("#VESTA_FORMAT_VERSION 3.5.4\n"));
    let mut sections: Vec<(&str, Vec<Vec<&str>>)> = Vec::new();
    let mut last = 0;
    for line in text.lines().skip(1).filter(|line| !line.trim().is_empty()) {
        let words: Vec<&str> = line.split_whitespace().collect();
        if let Some(place) = ORDER.iter().position(|name| *name == words[0]) {
            assert!(place >= last, "{line}");
            last = place;
            sections.push((words[0], Vec::new()));
        } else if ["BONDS", "POLYS", "VECTS"].contains(&words[0]) {
            sections.push((words[0], Vec::new()));
        }
        let (name, rows) = sections.last_mut().unwrap();
        match words.strip_prefix(&[*name]) {
            Some([]) => {}
            Some(rest) => rows.push(rest.to_vec()),
            None => rows.push(words),
        }
    }
    let mut own = Vesta::default();
    for (name, rows) in &sections {
        match *name {
            "IMPORT_DENSITY" => {
                assert_eq!((rows.len(), &rows[0]), (2, &vec!["1"]));
                assert_eq!((rows[1].len(), rows[1][0]), (2, "+1.000000"));
                own.map = Some((rows[1][1].into(), 0.0));
            }
            "ISURF" => {
                let rows = table(rows, 8, 4);
                count(&rows);
                assert_eq!(rows.len(), 1);
                own.map.as_mut().unwrap().1 = rows[0][2].parse().unwrap();
            }
            "GROUP" => assert_eq!(rows, &[["1", "1", "P", "1"]]),
            "CELLP" => {
                assert_eq!((rows.len(), rows[1].len()), (2, 6));
                own.cell = numbers(&rows[0]);
            }
            "STRUC" => {
                let (end, rows) = rows.split_last().unwrap();
                assert_eq!(*end, ["0"; 7]);
                for (number, pair) in rows.chunks(2).enumerate() {
                    assert_eq!((pair[0].len(), pair[1].len()), (9, 4), "{pair:?}");
                    assert_eq!(pair[0][0], (number + 1).to_string());
                    let place = numbers(&pair[0][3..7]);
                    own.sites.push((
                        pair[0][2].into(),
                        pair[0][1].into(),
                        place[0],
                        [place[1], place[2], place[3]],
                    ));
                }
            }
            "THERI" => {
                assert_eq!(rows[0], ["1"], "U and not B");
                let rows = table(&rows[1..], 3, 3);
                count(&rows);
                own.u_iso = rows.iter().map(|row| numbers(&row[2..])[0]).collect();
            }
            "THERT" => assert_eq!(rows, &[["0"]], "U and not beta"),
            "THERM" => {
                let rows = table(rows, 8, 8);
                count(&rows);
                own.u_aniso = rows.iter().map(|row| numbers(&row[2..])).collect();
            }
            "BOUND" => assert_eq!(numbers(&rows[0]), [0.0, 1.0, 0.0, 1.0, 0.0, 1.0]),
            "SBOND" => {
                let rows = table(rows, 15, 4);
                count(&rows);
                let words = |row: &Vec<&str>| row[1..].iter().map(|own| (*own).into()).collect();
                own.bonds = rows.iter().map(words).collect();
            }
            "SITET" => {
                let rows = table(rows, 11, 6);
                count(&rows);
                assert_eq!(rows.len(), own.sites.len());
            }
            "VECTR" => {
                let mut rows = rows.iter();
                loop {
                    let head = rows.next().unwrap();
                    assert_eq!(head.len(), 5);
                    if *head == ["0"; 5] {
                        break;
                    }
                    assert_eq!(head[0], (own.vectors.len() + 1).to_string());
                    let parts = numbers(&head[1..4]);
                    let mut sites = Vec::new();
                    loop {
                        let row = rows.next().unwrap();
                        if *row == ["0"; 5] {
                            break;
                        }
                        assert_eq!(row[1..], ["0"; 4]);
                        sites.push(row[0].parse().unwrap());
                    }
                    let vector = [parts[0], parts[1], parts[2]];
                    own.vectors.push((vector, head[4] == "1", sites));
                }
                assert!(rows.next().is_none());
            }
            "VECTT" => {
                let rows = table(rows, 6, 5);
                count(&rows);
                assert_eq!(rows.len(), own.vectors.len());
            }
            "ATOMT" => count(&table(rows, 10, 6)),
            "MODEL" => own.model = rows[0][0].parse().unwrap(),
            "VECTS" => own.scale = rows[0][0].parse().unwrap(),
            _ => {}
        }
    }
    let sites = own.sites.len();
    assert_eq!(own.u_iso.len(), sites);
    assert!(own.u_aniso.is_empty() || own.u_aniso.len() == sites);
    own
}

#[test]
fn vesta_gets_the_moments_and_the_turned_ellipsoids() {
    let look = Look {
        length: Some(0.7),
        ..Look::default()
    };
    let own = vesta(&drawn(&screw(), &look, "a.vesta"));
    assert!(near(&own.cell, &[4.0, 4.0, 24.0, 90.0, 90.0, 90.0]));
    assert_eq!((own.sites.len(), own.model, own.scale), (20, 0, 0.7));
    assert!(own.bonds.is_empty());

    assert_eq!(own.vectors.len(), 4);
    for (vector, polar, carriers) in &own.vectors {
        assert!(!polar);
        assert_eq!(carriers.len(), 1);
        let (label, symbol, _, place) = &own.sites[carriers[0] - 1];
        assert_eq!((label.as_str(), symbol.as_str()), ("Fe", "Fe"));
        assert!(near(vector, &TURNS[(place[2] * 4.0).round() as usize]));
    }

    // x,y,z; -y,x,z; -x,-y,z and y,-x,z turn U as 11 22 33 12 13 23.
    let known = [
        ([0.25, 0.1], [0.01, 0.02, 0.03, 0.003, 0.002, 0.001]),
        ([0.9, 0.25], [0.02, 0.01, 0.03, -0.003, -0.001, 0.002]),
        ([0.75, 0.9], [0.01, 0.02, 0.03, 0.003, -0.002, -0.001]),
        ([0.1, 0.75], [0.02, 0.01, 0.03, -0.003, 0.001, -0.002]),
    ];
    let mut turned = 0;
    for (site, (tensor, u_iso)) in own.sites.iter().zip(own.u_aniso.iter().zip(&own.u_iso)) {
        let (label, _, occupancy, place) = site;
        if label == "Fe" {
            assert_eq!((*occupancy, *u_iso), (1.0, 0.004));
            assert!(near(tensor, &[0.0; 6]));
            continue;
        }
        assert_eq!(*occupancy, 0.5);
        let (_, known) = known
            .iter()
            .find(|(own, _)| near(&place[..2], own))
            .unwrap();
        assert!(near(tensor, known), "{place:?} {tensor:?}");
        turned += 1;
    }
    assert_eq!(turned, 16);
}

/// The vector in the cell `r` that a file for FullProf Studio stands for, by the formula of its
/// manual: S = (R + iI)/2 exp(−2πiφ) and its conjugate at −k.
fn studio(text: &str, r: [f64; 3]) -> Vec<(Vec<f64>, [f64; 3])> {
    let mut waves = Vec::new();
    let mut found: Vec<(Vec<f64>, [f64; 3])> = Vec::new();
    for line in text.lines() {
        let words: Vec<&str> = line.split_whitespace().collect();
        match words.first() {
            Some(&"K") => waves.push(numbers(&words[1..])),
            Some(&"MATOM") => found.push((numbers(&words[3..6]), [0.0; 3])),
            Some(&"SKP") => {
                let own = numbers(&words[1..]);
                let k = &waves[own[0] as usize - 1];
                let turns: f64 = k.iter().zip(r).map(|(k, r)| k * r).sum();
                let (sine, cosine) = (TAU * (turns + own[8])).sin_cos();
                let sum = &mut found.last_mut().unwrap().1;
                for i in 0..3 {
                    sum[i] += own[2 + i] * cosine + own[5 + i] * sine;
                }
            }
            _ => {}
        }
    }
    found
}

#[test]
fn fullprof_studio_gets_the_waves() {
    let text = drawn(&screw(), &Look::default(), "a.fst");
    let atoms = text.lines().filter(|line| line.starts_with("ATOM"));
    assert_eq!(atoms.count(), 1 + 4, "{text}");
    assert!(text.contains("\nBOX -0.05 1.05 -0.05 1.05 -0.05 4.05\n"));
    for (turn, known) in TURNS.iter().enumerate() {
        let found = studio(&text, [0.0, 0.0, turn as f64]);
        assert_eq!(found.len(), 1);
        assert!(near(&found[0].1, known), "{text}");
    }
}

#[test]
fn fullprof_studio_gets_the_envelopes_of_moments_that_go_round() {
    let look = Look {
        envelopes: true,
        ..Look::default()
    };
    let text = drawn(&screw(), &look, "a.fst");
    let line = text.lines().find(|line| line.starts_with("MATOM")).unwrap();
    let (_, own) = line.split_once(" GROUP ").unwrap();
    let words: Vec<&str> = own.split(' ').collect();
    assert_eq!(words[..2], ["ENVELOP", "ENVELOPCOL"]);
    assert_eq!(words[6..8], ["EDGE", "EDGECOL"]);
    assert_eq!(words[12..], ["RADIUS", "2.00"]);
    let plain = drawn(&screw(), &Look::default(), "a.fst");
    assert_eq!(text.replace(&format!(" {own}"), ""), plain);

    let error = |project: &Project, file: &str| {
        drawing(project, None, None, &look, Path::new(file)).unwrap_err()
    };
    assert!(error(&screw(), "a.vesta").contains(".fst"));
    let with = |change: &dyn Fn(&mut Magnetic)| {
        let mut phase = screw().snapshot().experiment.patterns[0].setup.phases[0].clone();
        change(phase.magnetic.as_mut().unwrap());
        project(phase)
    };
    // A moment that only grows and shrinks.
    let sine = with(&|own| {
        let Moments::Atoms(atoms) = &mut own.moments else {
            unreachable!("the moments of atoms");
        };
        atoms[0].moments[0].imaginary = [1.0, 0.0, 0.0];
    });
    assert!(error(&sine, "a.fst").contains("ellipse"));
}

#[test]
fn displaced_atoms_are_drawn_where_the_waves_put_them() {
    let sites = "M Mn 0.2 0.3 0.4 1 0.004\nO O 0.7 0.3 0.4 1 0.004\n";
    let mut phase = phase("P 1", [4.0, 5.0, 6.0, 90.0, 90.0, 90.0], sites);
    phase.modulated = Some(Modulated {
        operations: Vec::new(),
        wave: [1.0 / 3.0, 0.0, 0.0],
        further_waves: Vec::new(),
        harmonics: Vec::new(),
        satellites: Vec::new(),
        period: Period::Commensurate { phase: 0.15 },
        atoms: vec![ModulatedAtom {
            site: "M".into(),
            occupancy: Vec::new(),
            position: vec![Harmonic {
                cosine: [0.0, 0.0, 0.05],
                sine: [0.02, 0.0, 0.0],
            }],
            displacement: Vec::new(),
            crenel: None,
            moment: None,
        }],
    });
    let mut partly = phase.clone();
    partly.modulated.as_mut().unwrap().atoms[0].crenel = Some(Crenel {
        along: Vec::new(),
        centre: 0.2,
        width: 0.5,
        position: Vec::new(),
        displacement: Vec::new(),
    });
    let refused = drawing(
        &project(partly),
        None,
        None,
        &Look::default(),
        Path::new("a.mcif"),
    );
    assert!(refused.unwrap_err().contains("M: an atom with a crenel"));
    let project = project(phase);
    let moved = |cell: usize| {
        let (sine, cosine) = (TAU * ((0.2 + cell as f64) / 3.0 + 0.15)).sin_cos();
        [0.02 * sine, 0.0, 0.05 * cosine]
    };

    let text = drawn(&project, &Look::default(), "a.mcif");
    let atoms = lines(&text, "_atom_site_U_iso_or_equiv", |_| false);
    assert_eq!(atoms.len(), 6, "{text}");
    for cell in 0..3 {
        let [x, y, z] = moved(cell);
        let known = [(0.2 + cell as f64 + x) / 3.0, 0.3 + y, 0.4 + z];
        let mut metals = atoms.iter().filter(|atom| atom[1] == "Mn");
        assert!(
            metals.any(|atom| near(&numbers(&atom[2..5]), &known)),
            "{known:?} {text}"
        );
    }

    let look = Look {
        arrows: Some(Arrows::Displacements),
        ..Look::default()
    };
    let text = drawn(&project, &look, "a.fst");
    assert!(text.contains("\nARROW_DISP\n"), "{text}");
    for cell in 0..3 {
        let found = studio(&text, [cell as f64, 0.0, 0.0]);
        assert_eq!(found.len(), 1);
        assert!(near(&found[0].0, &[0.2, 0.3, 0.4]));
        let [x, y, z] = moved(cell);
        assert!(near(&found[0].1, &[4.0 * x, 5.0 * y, 6.0 * z]), "{text}");
    }
    let refused = drawing(&project, None, None, &look, Path::new("a.mcif"));
    assert!(refused.unwrap_err().contains("moments"));
}

#[test]
fn bonds_and_polyhedra_go_by_the_elements() {
    let sites = "Ti Ti4+ 0.5 0.5 0.5 1 0.004\nSr Sr 0 0 0 1 0.004\nO O 0.5 0.5 0 1 0.004\n";
    let cubic = [3.905, 3.905, 3.905, 90.0, 90.0, 90.0];
    let project = project(phase("P m -3 m", cubic, sites));
    let bonds = |centre: Option<&str>| Look {
        bonds: Some(Coordination {
            centre: centre.map(Into::into),
            corners: vec!["O".into()],
            reach: 2.2,
        }),
        ..Look::default()
    };
    let text = drawn(&project, &bonds(Some("Ti")), "a.fst");
    assert!(text.contains("\nCONN Ti O 0 1.95350\n"), "{text}");
    assert_eq!(text.matches("\nPOLY Ti_1\n").count(), 1, "{text}");
    assert_eq!(text.matches("POLY").count(), 1, "{text}");
    let text = drawn(&project, &bonds(Some("Ti")), "a.vesta");
    let own = vesta(&text);
    assert_eq!(own.model, 2);
    assert_eq!(own.bonds.len(), 1);
    // From A1 to A2 by their symbols, to corners outside the cell too, polyhedra, two colours.
    let known = ["Ti", "O", "0.00000", "1.95350", "0", "1", "1", "0", "1"];
    assert_eq!(own.bonds[0][..9], known);

    let refused = |look: &Look, file: &str, about: &str| {
        let error = drawing(&project, None, None, look, Path::new(file)).unwrap_err();
        assert!(error.contains(about), "{error}");
    };
    refused(&Look::default(), "a.cif", ".vesta");
    let look = |arrows, cells| Look {
        arrows,
        cells,
        ..Look::default()
    };
    refused(&look(Some(Arrows::Moments), None), "a.fst", "no magnetic");
    refused(
        &look(Some(Arrows::Displacements), None),
        "a.fst",
        "no waves",
    );
    refused(&look(None, Some([0, 1, 1])), "a.fst", "at least one");
    refused(
        &look(None, Some([usize::MAX, 2, 2])),
        "a.fst",
        "fewer cells",
    );
}

/// Two cells along c, by the records of the tutorial of SCHAKAL and the description of STRUPLO.
#[test]
fn schakal_and_struplo_get_every_atom_of_the_cells() {
    let sites = "Ti Ti4+ 0.5 0.5 0.5 1 0.004\nSr Sr 0 0 0 1 0.004\nO O 0.5 0.5 0 1 0.004\n";
    let cubic = [4.0, 4.0, 4.0, 90.0, 90.0, 90.0];
    let cube = project(phase("P m -3 m", cubic, sites));
    let look = |centre: Option<&str>| Look {
        cells: Some([1, 1, 2]),
        bonds: Some(Coordination {
            centre: centre.map(Into::into),
            corners: vec!["O".into()],
            reach: 2.2,
        }),
        ..Look::default()
    };
    // By hand: Ti in the middle, Sr at the corner, O at the middles of the faces of each cell.
    let known: [(&str, [f64; 3]); 10] = [
        ("TI", [0.5, 0.5, 0.25]),
        ("TI", [0.5, 0.5, 0.75]),
        ("SR", [0.0, 0.0, 0.0]),
        ("SR", [0.0, 0.0, 0.5]),
        ("O", [0.5, 0.5, 0.0]),
        ("O", [0.5, 0.5, 0.5]),
        ("O", [0.5, 0.0, 0.25]),
        ("O", [0.5, 0.0, 0.75]),
        ("O", [0.0, 0.5, 0.25]),
        ("O", [0.0, 0.5, 0.75]),
    ];
    let same = |atoms: &[(String, Vec<f64>)]| {
        assert_eq!(atoms.len(), known.len());
        for (element, place) in known {
            let own = |(name, xyz): &&(String, Vec<f64>)| name == element && near(xyz, &place);
            assert_eq!(atoms.iter().filter(own).count(), 1, "{element} {place:?}");
        }
    };

    let text = drawn(&cube, &look(None), "a.sch");
    let records: Vec<Vec<&str>> = (text.lines())
        .map(|line| line.split_whitespace().collect())
        .collect();
    assert_eq!(records[0], ["TITL", "t"]);
    assert_eq!(records[1][0], "CELL");
    assert!(near(
        &numbers(&records[1][1..]),
        &[4.0, 4.0, 8.0, 90.0, 90.0, 90.0]
    ));
    let atoms: Vec<_> = records.iter().filter(|own| own[0] == "ATOM").collect();
    let mut names: Vec<&str> = atoms.iter().map(|own| own[1]).collect();
    let atoms = atoms.iter().map(|own| {
        let element = own[1].trim_end_matches(|c: char| c.is_ascii_digit());
        assert!(element.len() < own[1].len());
        (element.to_uppercase(), numbers(&own[2..]))
    });
    same(&atoms.collect::<Vec<_>>());
    names.sort_unstable();
    names.dedup();
    assert_eq!(names.len(), known.len());
    assert!(text.contains("\nSPGR P 1\n"), "{text}");
    let bonds: Vec<_> = records.iter().filter(|own| own[0] == "DIST").collect();
    assert!(
        bonds.iter().any(|own| own[1..] == ["Ti", "O", "2.00100"]),
        "{text}"
    );
    assert_eq!(*records.last().unwrap(), ["END"]);

    let text = drawn(&cube, &look(Some("Ti")), "a.dat");
    assert!(text.lines().all(|line| line.len() <= 80) && !text.contains(char::is_lowercase));
    let (told, atoms) = text.split_once("\nEND\n").unwrap();
    assert!(told.starts_with("TITL T\nCELL 4.00000 4.00000 8.00000 "));
    assert!(told.contains("\nSPGR P 1\n"));
    let after = |head: &str| {
        let line = told.lines().find_map(|line| line.strip_prefix(head));
        numbers(&line.unwrap().split_whitespace().collect::<Vec<_>>())
    };
    // The distance of Ti and O, 2 Å, and none beyond it is among those that make a polyhedron.
    for head in ["TETR", "OCTA"] {
        let [_, _, mean, tolerance] = after(head)[..] else {
            panic!("{told}")
        };
        assert!(mean - tolerance < 2.0 && 2.0 < mean + tolerance && mean + tolerance < 2.1);
    }
    let para = after("PARA");
    assert!(
        para[1] == 0.0 && para[4..6] == [1.0, 1.0] && para[7] > 2.0,
        "{told}"
    );
    let atoms: Vec<(String, Vec<f64>)> = (atoms.lines())
        .map(|line| {
            let number: usize = line[2..4].trim().parse().unwrap();
            assert!((1..100).contains(&number));
            let xyz = line[4..].split_whitespace().collect::<Vec<_>>();
            (line[..2].trim().to_owned(), numbers(&xyz))
        })
        .collect();
    same(&atoms);
    let bare = drawn(&cube, &Look::default(), "a.dat");
    assert!(bare.contains("\nPARA 1 0 1 1 0 0 "), "{bare}");

    let refused = |project: &Project, look: &Look, file: &str, about: &str| {
        let error = drawing(project, None, None, look, Path::new(file)).unwrap_err();
        assert!(error.contains(about), "{error}");
    };
    refused(&cube, &look(None), "a.dat", "name their centre");
    let screw = screw();
    for file in ["a.sch", "a.dat"] {
        let made = drawing(&screw, None, None, &Look::default(), Path::new(file)).unwrap();
        // The moments alone would need four cells.
        assert!(
            made.about.contains("1 × 1 × 1 cells, without its moments"),
            "{}",
            made.about
        );
        let look = Look {
            arrows: Some(Arrows::Moments),
            ..Look::default()
        };
        refused(&screw, &look, file, "no arrows");
    }
}

#[test]
fn vesta_opens_a_map_of_the_same_cell_with_the_structure() {
    let folder = scratch::folder().join("drawing-map");
    std::fs::create_dir_all(&folder).unwrap();
    let screw = screw();
    let look = |name: &str, cells| Look {
        cells,
        map: Some(name.into()),
        ..Look::default()
    };
    // The mean of |ρ| is 2.5 and its standard deviation 1.5.
    let values = [1.0, -4.0, 1.0, 4.0];
    let write = |name: &str, c: f64| {
        let cell = [4.0, 4.0, c, 90.0, 90.0, 90.0];
        let file = braggfit_io::volume("grd", cell, [1, 2, 2], &values, "map").unwrap();
        std::fs::write(folder.join(name), file).unwrap();
    };
    write("own.grd", 6.0);
    write("other.grd", 6.1);
    std::fs::write(folder.join("broken.grd"), "map\n").unwrap();
    let make = |look: &Look, file: &str| drawing(&screw, None, None, look, &folder.join(file));

    let made = make(&look("own.grd", None), "a.vesta").unwrap();
    assert!(made.about.contains("own.grd"), "{}", made.about);
    let own = vesta(&made.text);
    assert_eq!(own.map, Some(("own.grd".into(), 5.5)));
    assert_eq!(own.sites.len(), 5);

    // Fe at 0, O and its images at (±0.25, ±0.1, 0.2) and turned, and something at no atom.
    let size = [8, 20, 20];
    let peaks = |oxygen: f32| {
        let mut values = vec![0.0; size.iter().product()];
        let mut set = |[x, y, z]: [usize; 3], own| values[(z * size[1] + y) * size[0] + x] = own;
        set([0, 0, 0], 30.0);
        for place in [[2, 2, 4], [6, 18, 4]] {
            set(place, oxygen);
        }
        for place in [[1, 15, 4], [7, 5, 4]] {
            set(place, oxygen + 1.0);
        }
        set([4, 10, 10], 6.0);
        values
    };
    for (name, oxygen, level, says) in [
        ("strong.grd", 10.0, 8.0, "encloses every atom"),
        ("weak.grd", 4.0, 18.0, "leaves out O"),
    ] {
        let cell = [4.0, 4.0, 6.0, 90.0, 90.0, 90.0];
        let file = braggfit_io::volume("grd", cell, size, &peaks(oxygen), "map").unwrap();
        std::fs::write(folder.join(name), file).unwrap();
        let made = make(&look(name, None), "a.vesta").unwrap();
        assert!(made.about.contains(says), "{}", made.about);
        assert!(made.about.contains("at no atom is 6"), "{}", made.about);
        assert_eq!(vesta(&made.text).map, Some((name.into(), level)));
    }

    let one = Some([1; 3]);
    for (name, cells, file, says) in [
        ("own.grd", Some([1, 1, 4]), "a.vesta", "one cell"),
        ("own.grd", one, "a.fst", ".vesta"),
        ("other.grd", one, "a.vesta", "another cell"),
        ("broken.grd", one, "a.vesta", "line 2"),
        ("none.grd", one, "a.vesta", "none.grd"),
        ("own.ccp4", one, "a.vesta", ".grd"),
        ("../own.grd", one, "a.vesta", "without its folder"),
    ] {
        let refused = make(&look(name, cells), file).unwrap_err();
        assert!(refused.contains(says), "{refused}");
    }
}

fn arrows(length: f64) -> Choice {
    Choice {
        displacements: true,
        displacement_length: Some(length),
        ..Choice::default()
    }
}

fn same(one: [f64; 3], other: [f64; 3]) -> bool {
    near(&one, &other)
}

fn along(own: &Pointer) -> [f64; 3] {
    std::array::from_fn(|i| own.to[i] - own.from[i])
}

/// An atom of P -1 whose x follows Q1 and whose z follows Q2.
fn distorted() -> Project {
    let own = phase(
        "P -1",
        [4.0, 5.0, 6.0, 90.0, 90.0, 90.0],
        "M Mn 0.2 0.3 0.4 1 0.004\n",
    );
    let mut setup = project(own).snapshot().experiment.patterns[0].setup.clone();
    let names = vec!["Q1".into(), "Q2".into()];
    let term = braggfit_engine::TermSpec::ModeAmplitudes { phase: 0, names };
    setup.terms.push(term.build(&setup.phases).unwrap());
    let project = Project::new(setup).unwrap();
    for (name, tie) in [
        ("t/M/x", "0.2 + 0.05 * {t/amplitude_Q1}"),
        ("t/M/z", "0.4 + 0.10 * {t/amplitude_Q2}"),
    ] {
        let state = State::Tied(Formula::parse(tie).unwrap());
        let name = name.into();
        project.execute(Command::SetState { name, state }).unwrap();
    }
    project
}

#[test]
fn one_mode_alone_moves_the_atoms_from_where_all_amplitudes_are_zero() {
    let project = distorted();
    let set = |name: &str, value| {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    };
    set("t/amplitude_Q1", 0.5);
    let snapshot = project.snapshot();
    assert_eq!(amplitudes(&snapshot, "t"), ["Q1", "Q2"]);
    let of = |names: &[&str]| {
        let names = names.iter().map(|name| (*name).to_owned()).collect();
        let mode = Mode::Amplitudes(names);
        in_3d(&snapshot, &BTreeMap::new(), None, Some(&mode), &arrows(1.0))
    };
    // 4 Å · 0.05 · 0.5 of its own value, and 6 Å · 0.1 · 1 in the place of 0; the centre turns it.
    for (names, by) in [
        (&["Q1"][..], [0.1, 0.0, 0.0]),
        (&["Q2"], [0.0, 0.0, 0.6]),
        (&["Q1", "Q2"], [0.1, 0.0, 0.6]),
    ] {
        let found = of(names).unwrap();
        assert_eq!((found.balls.len(), found.pointers.len()), (2, 2));
        for ball in &found.balls {
            let first = same(ball.position, [0.2, 0.3, 0.4]);
            assert!(first || same(ball.position, [0.8, 0.7, 0.6]), "{ball:?}");
            let mut own = found.pointers.iter();
            let own = own.find(|own| same(own.from, ball.place)).unwrap();
            let sign = if first { 1.0 } else { -1.0 };
            assert!(same(along(own), by.map(|x| sign * x)), "{own:?}");
        }
    }
    assert!(of(&["Q3"]).unwrap_err().contains("it has Q1, Q2"));
    assert!(of(&[]).is_err());

    let look = |mode, bonds| Look {
        mode: Some(mode),
        bonds,
        ..Look::default()
    };
    let one = || Mode::Amplitudes(vec!["Q1".into()]);
    let path = Path::new("a.vesta");
    let written = drawing(&project, None, None, &look(one(), None), path).unwrap();
    assert!(written.about.contains("displacement"), "{}", written.about);
    assert!(written.text.contains("VECTR"));
    let bonds = Coordination {
        centre: None,
        corners: Vec::new(),
        reach: 3.0,
    };
    let refused = drawing(&project, None, None, &look(one(), Some(bonds)), path);
    assert!(refused.unwrap_err().contains("not of one mode"));
}

#[test]
fn one_representation_alone_moves_the_atoms_as_its_basis_vectors_say() {
    let sites = "M Mn 0.2 0.3 0.4 1 0.004\nO O 0.7 0.3 0.4 1 0.004\n";
    let own = phase("P -1", [4.0, 5.0, 6.0, 90.0, 90.0, 90.0], sites);
    let snapshot = project(own.clone()).snapshot();
    let of = |wave, number, atoms: &[&str], vectors: &[usize]| {
        let mode = Mode::Representation(Basis {
            wave,
            number,
            atoms: atoms.iter().map(|atom| (*atom).to_owned()).collect(),
            vectors: vectors.to_vec(),
            own: Own::default(),
        });
        in_3d(&snapshot, &BTreeMap::new(), None, Some(&mode), &arrows(1.0))
    };
    // With k = (0 0 1/2) the next cell along c moves the other way, and the centre either turns a
    // displacement round or leaves it.
    let k = [0.0, 0.0, 0.5];
    let mut signs = Vec::new();
    for number in [1, 2] {
        let found = of(k, number, &["M"], &[1]).unwrap();
        assert_eq!(found.cells(), Some([1, 1, 2]));
        let moved: Vec<_> = (found.pointers.iter())
            .map(|own| (own.from, along(own)))
            .collect();
        assert_eq!(moved.len(), 4, "{moved:?}");
        let at = |x: f64, z: f64| {
            let place = |own: &[f64; 3]| (own[0] - 4.0 * x).abs() + (own[2] - 6.0 * z).abs();
            let mut all = moved.iter();
            all.find(|(from, _)| place(from) < 1.0e-6).unwrap().1
        };
        let (one, next) = (at(0.2, 0.4), at(0.2, 1.4));
        assert!(same(one, next.map(|x| -x)), "{one:?} {next:?}");
        let other = at(0.8, 0.6);
        let sign = if same(one, other) { 1 } else { -1 };
        assert!(same(one, other.map(|x| f64::from(sign) * x)));
        signs.push(sign);
    }
    signs.sort_unstable();
    assert_eq!(signs, [-1, 1]);
    // Every atom, the first basis vector of each.
    assert_eq!(of(k, 1, &[], &[]).unwrap().pointers.len(), 8);
    for (refused, about) in [
        (of(k, 3, &["M"], &[]), "has 2"),
        (of(k, 0, &["M"], &[]), "no representation 0"),
        (of(k, 1, &[], &[1]), "name one atom"),
        (of(k, 1, &["Fe"], &[]), "Fe"),
        (of(k, 1, &["M"], &[9]), "9"),
    ] {
        let refused = refused.unwrap_err();
        assert!(refused.contains(about), "{refused}");
    }

    // As the wave of a modulated phase, which the tool tells for each basis vector.
    let k = [1.0 / 3.0, 0.0, 0.0];
    let own = phase("P 1", own.cell(), sites);
    let at = own.sites()[0].xyz;
    let found = choices(&own, at, k, Quantity::Displacement, &Own::default()).unwrap();
    let told = serde_json::to_value(braggfit_mcp::magnetic::shown(&found)).unwrap();
    let told = &told["representations"][0]["vectors"];
    for number in 1..=3 {
        let wave = told[number - 1]["position"][0].clone();
        let wave: Harmonic = serde_json::from_value(wave).unwrap();
        let mut waving = own.clone();
        waving.modulated = Some(Modulated {
            operations: Vec::new(),
            wave: k,
            further_waves: Vec::new(),
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: Period::Commensurate { phase: 0.0 },
            atoms: vec![ModulatedAtom {
                site: "M".into(),
                occupancy: Vec::new(),
                position: vec![wave],
                displacement: Vec::new(),
                crenel: None,
                moment: None,
            }],
        });
        let known = braggfit_mcp::structure::structure(&waving, &arrows(1.0)).unwrap();
        let snapshot = project(own.clone()).snapshot();
        let mode = Mode::Representation(Basis {
            wave: k,
            number: 1,
            atoms: vec!["M".into()],
            vectors: vec![number],
            own: Own::default(),
        });
        let found = in_3d(&snapshot, &BTreeMap::new(), None, Some(&mode), &arrows(1.0)).unwrap();
        let moving: Vec<_> = (known.pointers.iter())
            .filter(|own| along(own).iter().any(|by| by.abs() > 1.0e-9))
            .collect();
        assert!(moving.len() >= 2);
        for own in moving {
            let mut all = found.pointers.iter();
            let found_it = all.any(|two| same(two.from, own.from) && same(along(two), along(own)));
            assert!(found_it, "{own:?} {:?}", found.pointers);
        }
    }
}
