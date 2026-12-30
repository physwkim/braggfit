//! The search for a propagation vector in the window.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{Moments, Radiation};
use braggfit::gui::session::{Action, Session, Subject};
use braggfit::io::Pattern;
use braggfit::project::compare::Trial;
use braggfit::project::index::{Lattice, System};
use braggfit::project::peaks::Search;
use braggfit::project::{AddCell, Command, Project};
use serde_json::{Value, json};

use crate::cell::counts;
use crate::common::{Client, folder, id, save, setup, until};
use crate::screen::{SIZES, Screen};

const CELL: [f64; 6] = [5.6, 5.6, 7.4, 90.0, 90.0, 90.0];
const K: f64 = 0.2873;
const FOREIGN: f64 = 16.6;

/// A phase whose magnetic peaks nothing explains, and one peak of something else.
pub fn measured(phase: Command) -> Project {
    with_satellites(phase, &[[0.0, 0.0, K]])
}

fn with_satellites(phase: Command, waves: &[[f64; 3]]) -> Project {
    let mut setup = setup(6000, 1.0);
    setup.phases.clear();
    setup.radiation = Radiation::Neutron;
    let two_theta = setup.data.two_theta.clone();
    let mut extra = vec![FOREIGN];
    for n in 0..waves.len() * 3 * 3 * 5 {
        let wave = waves[n / 45];
        let hkl = [n / 15 % 3, n / 5 % 3, n % 5].map(|n| n as f64);
        let whole = [hkl[0], hkl[1], hkl[2] - 2.0];
        let q: f64 = (0..3)
            .map(|i| ((whole[i] + wave[i]) / CELL[i]).powi(2))
            .sum();
        let place = 2.0 * (0.5 * q.sqrt()).asin().to_degrees();
        if (5.0..24.0).contains(&place) {
            extra.push(place);
        }
    }
    extra.sort_by(f64::total_cmp);
    extra.dedup_by(|b, a| *b - *a < 1.0e-6);
    setup.data = Arc::new(Pattern {
        intensity: counts(&two_theta, CELL, |_| true, 0.0, &extra),
        two_theta,
        sigma: None,
    });
    let project = Project::new(setup).unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: Search::default(),
    };
    project.execute(find).unwrap();
    project.execute(phase).unwrap();
    project
}

fn bare() -> Command {
    Command::AddCell(Box::new(AddCell {
        name: "magnet".into(),
        cell: Trial {
            system: System::Tetragonal,
            lattice: Lattice::P,
            cell: CELL,
            zero: 0.0,
        },
        group: None,
        pattern: None,
    }))
}

fn by_client(input: &Path) -> Value {
    asked(input, json!({ "up_to": "plane" }), "solutions")
}

fn asked(input: &Path, mut asked: Value, key: &str) -> Value {
    let folder = input.parent().unwrap().to_owned();
    let session = Session::start(folder, Arc::new(braggfit::cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), session.view().now(), Subject::Window);
    let client = Client::looking(&until("server", || session.place().server.clone()));
    let opened = client.call("open_project", json!({ "path": input, "base_revision": 0 }));
    let base = opened.unwrap()["revision"].clone();
    asked["base_revision"] = base;
    let started = client.call("propagation_vector", asked).unwrap();
    until("vectors", || {
        let job = json!({ "job": started["job"] });
        let status = client.call("job_status", job).unwrap();
        assert_ne!(status["state"], "failed", "{status}");
        (!status[key].is_null()).then_some(status)
    })
}

#[test]
fn a_vector_is_found_and_given_to_the_phase() {
    let path = folder("waves").join("p.json");
    save(&measured(bare()), &path);
    let mut screen = Screen::opened("waves", &path, SIZES[0]);
    let before = screen.session().view().snapshot.revision;
    screen.picture("k-before");
    screen.tool("Propagation vector");
    screen.settle();
    screen.typed("vector extra peaks", "many");
    screen.click("Look for the vector");
    screen.settle();
    assert!(screen.sees("⚠ “many” is not a whole number"));
    screen.typed("vector extra peaks", "24");
    screen.click("kinds of vectors");
    screen.settle();
    screen.click("points, lines and planes");
    screen.settle();
    screen.click("Look for the vector");
    screen.until("vectors", |s| s.session().view().vectors().is_some());
    screen.settle();
    screen.picture("k-found");

    let view = screen.session().view().clone();
    assert_eq!(view.snapshot.revision, before);
    let found = view.vectors().unwrap();
    let own = found.solutions[0].waves[0].k;
    assert!(own[0] == 0.0 && (own[2] - K).abs() < 0.002, "{own:?}");
    let theirs = by_client(&path);
    assert_eq!(theirs["solutions"][0]["waves"][0]["k"], json!(own));
    assert_eq!(theirs["solutions"][0]["waves"][0]["letter"], "Λ");
    assert!(screen.sees("line Λ (0, 0, u)"));
    assert_eq!(theirs["solutions"][0]["rank"], found.solutions[0].rank);
    assert_eq!(
        theirs["solutions"].as_array().unwrap().len(),
        found.solutions.len()
    );
    assert_eq!(theirs["extra_peaks"], json!(found.extra));
    let marks = &screen.harness.state().plot.peaks;
    let left: Vec<f64> = marks.iter().filter(|m| !m.used).map(|m| m.at).collect();
    assert_eq!(left.len(), 1, "{left:?}");
    assert!((left[0] - FOREIGN).abs() < 0.01, "{left:?}");

    assert!(screen.sees("magnet needs its atoms, or a Le Bail fit"));
    let lebail = Command::SetLeBail {
        pattern: "pattern".into(),
        phase: "magnet".into(),
        lebail: true,
    };
    screen.session().send(
        Action::Change(vec![lebail]),
        id(screen.session(), before),
        Subject::Window,
    );
    screen.until("the fit without atoms", |s| {
        s.session().view().snapshot.revision > before
    });
    screen.settle();
    screen.take("Give it to the phase");
    screen.until("the vector in the phase", |s| {
        let view = s.session().view();
        let phase = &view.snapshot.experiment.patterns[0].setup.phases[0];
        phase.magnetic.as_ref().is_some_and(|m| m.waves == [own])
    });
    screen.settle();
    assert!(screen.sees("magnet already has wave vectors"));
    screen.picture("k-given");
}

const CIF: &str = "data_a
_cell_length_a 5.6
_cell_length_b 5.6
_cell_length_c 7.4
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 4/m m m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
Mn1 Mn 0 0 0 0.005
";

fn atoms(folder: &Path) -> Command {
    std::fs::write(folder.join("a.cif"), CIF).unwrap();
    Command::AddPhase {
        name: "magnet".into(),
        path: folder.join("a.cif"),
    }
}

#[test]
fn a_magnetic_cif_without_form_factors_is_warned_of() {
    let folder = folder("waves-magnetic-cif");
    let path = folder.join("p.json");
    save(&measured(atoms(&folder)), &path);
    let (head, atom) = CIF
        .split_once("_space_group_name_H-M_alt 'P 4/m m m'")
        .unwrap();
    let magnetic = format!(
        "{head}loop_\n_space_group_symop_magn_operation.id\n\
         _space_group_symop_magn_operation.xyz\n1 x,y,z,+1\n{atom}loop_\n\
         _atom_site_moment.label\n_atom_site_moment.crystalaxis_x\n\
         _atom_site_moment.crystalaxis_y\n_atom_site_moment.crystalaxis_z\nMn1 0 0 3\n"
    );
    std::fs::write(folder.join("b.mcif"), magnetic).unwrap();
    let mut screen = Screen::opened("waves-magnetic-cif", &path, SIZES[0]);
    screen.pick(&folder.join("b.mcif"));
    screen.click("Import");
    screen.click("CIF as a phase…");
    screen.until("note", |s| s.sees("no form factor given for "));
}

#[test]
fn a_supercell_is_found_as_a_client_finds_it() {
    let path = folder("supercell").join("p.json");
    save(&with_satellites(bare(), &[[0.5, 0.5, 0.5]]), &path);
    let mut screen = Screen::opened("supercell", &path, SIZES[0]);
    screen.tool("Propagation vector");
    screen.settle();
    screen.click("a supercell");
    screen.settle();
    screen.typed("vector times up to", "3 3");
    screen.click("Look for the supercell");
    screen.settle();
    assert!(screen.sees("⚠ times up to: one number, or one for each edge"));
    screen.typed("vector times up to", "3");
    screen.typed("vector cell within", "0.02 0.1 1");
    screen.click("Look for the supercell");
    screen.settle();
    assert!(screen.sees("or six"));
    screen.typed("vector cell within", "0.02");
    screen.click("Look for the supercell");
    screen.until("supercells", |s| s.session().view().vectors().is_some());
    screen.settle();
    assert!(screen.sees("Supercell 1: 2 × 2 × 2"));
    screen.picture("supercell");
    let view = screen.session().view().clone();
    let own = view.vectors().unwrap().supercells.as_ref().unwrap()[0].clone();
    let theirs = asked(
        &path,
        json!({ "supercell": [3, 3, 3], "cell_within": [0.02] }),
        "supercells",
    );
    let first = &theirs["supercells"][0];
    let missed = own.lines.iter().filter(|near| !near.explained).count();
    assert_eq!(missed, own.lines.len() - own.explained);
    assert!(missed == 0 || screen.sees("not explained"));
    assert_eq!(first["times"], json!(own.times));
    assert_eq!(first["merit"], json!(own.merit));
    assert_eq!(first["cell"], json!(own.cell));
}

#[test]
fn a_set_of_points_is_found_as_a_client_finds_it() {
    let path = folder("points").join("p.json");
    let points = [[0.5, 0.5, 0.0], [0.5, 0.0, 0.0], [0.0, 0.0, 0.5]];
    save(&with_satellites(bare(), &points), &path);
    let mut screen = Screen::opened("points", &path, SIZES[0]);
    screen.tool("Propagation vector");
    screen.settle();
    screen.typed("vector points from %", "120");
    screen.click("Look for the vector");
    screen.settle();
    screen.until("the reason", |s| s.sees("up to 100 %"));
    screen.typed("vector points from %", "90");
    screen.click("Look for the vector");
    screen.until("vectors", |s| s.session().view().vectors().is_some());
    screen.settle();
    assert!(screen.sees("point M (1/2, 1/2, 0)"));
    screen.picture("k-points");
    let view = screen.session().view().clone();
    let own = &view.vectors().unwrap().solutions[0];
    assert_eq!(own.waves.len(), 3, "{own:?}");
    let theirs = asked(&path, json!({ "points": 90 }), "solutions");
    let first = &theirs["solutions"][0];
    assert_eq!(first["rank"], json!(own.rank));
    let letters: Vec<_> = own.waves.iter().map(|wave| json!(wave.letter)).collect();
    let all = first["waves"].as_array().unwrap().iter();
    assert_eq!(
        all.map(|wave| wave["letter"].clone()).collect::<Vec<_>>(),
        letters
    );
}

#[test]
fn the_zone_shows_the_vector_as_a_client_sees_it() {
    let path = folder("zone").join("p.json");
    save(&measured(bare()), &path);
    let mut screen = Screen::opened("zone", &path, SIZES[0]);
    screen.tool("Brillouin zone");
    screen.settle();
    assert!(screen.sees("6 faces, 8 corners"));
    assert!(screen.harness.state().zone.zone().unwrap().marks.is_empty());
    screen.tool("Propagation vector");
    screen.click("Look for the vector");
    screen.until("vectors", |s| s.session().view().vectors().is_some());
    screen.click("Pattern");
    screen.settle();
    screen.click_button("Brillouin zone");
    screen.settle();
    screen.picture("zone-vector");
    let k = screen.session().view().vectors().unwrap().solutions[0].waves[0].k;
    assert_eq!(screen.harness.state().zone.zone().unwrap().marks[0].k, k);
    assert!(screen.sees("line Λ"));
    screen.typed("vector in the zone", "0.5 0.5 -0.5");
    screen.settle();
    assert!(screen.sees("point A"));
    screen.click("c*");
    screen.settle();
    screen.picture("zone-along-c");

    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    let vectors = json!([k, [0.5, 0.5, -0.5]]);
    let asked = json!({ "vectors": vectors });
    let content = client.content("brillouin_zone", asked.clone()).unwrap();
    let told: Value = serde_json::from_str(content[0]["text"].as_str().unwrap()).unwrap();
    let own = braggfit::mcp::zone::told(screen.harness.state().zone.zone().unwrap());
    assert_eq!(told, own);
    assert_eq!(content[1]["mimeType"], "image/png");
    let write = json!({ "kind": "picture", "path": "zone.png", "zone": asked });
    let wrote = client.call("export", write).unwrap();
    assert_eq!(wrote["shows"]["phase"], "magnet");
    let file = std::fs::read(wrote["path"].as_str().unwrap()).unwrap();
    assert!(file.starts_with(b"\x89PNG"));
}

#[test]
fn a_phase_with_atoms_goes_on_to_its_moments() {
    let folder = folder("waves-atoms");
    let atoms = atoms(&folder);
    let path = folder.join("p.json");
    save(&measured(atoms), &path);
    let mut screen = Screen::opened("waves-atoms", &path, SIZES[0]);
    screen.tool("Propagation vector");
    screen.click("Look for the vector");
    screen.until("vectors", |s| s.session().view().vectors().is_some());
    screen.settle();
    screen.take("Moments with this vector");
    screen.settle();
    let found = screen.session().view().vectors().unwrap().solutions[0].clone();
    let typed = found.waves[0].k.map(braggfit::gui::cells::number).join(" ");
    let field = screen.node("wave vector k magnet").value();
    assert_eq!(field.as_deref(), Some(typed.as_str()));
    assert!(screen.sees("Moments by atom"));
    screen.picture("k-moments");
}

#[test]
fn two_vectors_go_on_to_the_moments_together() {
    let folder = folder("waves-two");
    let path = folder.join("p.json");
    let project = with_satellites(atoms(&folder), &[[0.0, 0.0, K], [0.5, 0.0, 0.0]]);
    save(&project, &path);
    let mut screen = Screen::opened("waves-two", &path, SIZES[0]);
    screen.tool("Propagation vector");
    screen.click("Look for the vector");
    screen.until("vectors", |s| s.session().view().vectors().is_some());
    screen.settle();
    let found = screen.session().view().vectors().unwrap().solutions[0].clone();
    let waves: Vec<[f64; 3]> = found.waves.iter().map(|own| own.k).collect();
    assert_eq!(waves.len(), 2, "{waves:?}");
    screen.take("Moments with these vectors");
    screen.settle();
    screen.picture("k-two-moments");
    let before = screen.session().view().snapshot.revision;
    screen.take("Use this representation magnet");
    screen.until("the first moment", |s| {
        s.session().view().snapshot.revision > before
    });
    screen.settle();
    let view = screen.session().view().clone();
    let phase = &view.snapshot.experiment.patterns[0].setup.phases[0];
    let magnetic = phase.magnetic.as_ref().unwrap();
    let shown = |k: [f64; 3]| k.map(braggfit::gui::cells::number);
    let given: Vec<_> = magnetic.waves.iter().copied().map(shown).collect();
    assert_eq!(given, waves.into_iter().map(shown).collect::<Vec<_>>());
    screen.picture("k-two-used");
    let before = view.snapshot.revision;
    screen.take("Use this representation magnet");
    screen.until("the second moment", |s| {
        s.session().view().snapshot.revision > before
    });
    let view = screen.session().view().clone();
    let phase = &view.snapshot.experiment.patterns[0].setup.phases[0];
    let Moments::Modes(sites) = &phase.magnetic.as_ref().unwrap().moments else {
        panic!("moments by atom");
    };
    let used: Vec<usize> = sites[0].modes.iter().map(|mode| mode.wave).collect();
    assert!(used.contains(&0) && used.contains(&1), "{used:?}");
}
