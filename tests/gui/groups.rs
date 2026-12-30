//! The tables of the space groups and the magnetic space groups in the window.

use std::sync::Arc;

use braggfit::engine::{
    FourierMoment, Magnetic, MagneticAtom, MagneticFormFactor, Moments, Phase, RadialTerm,
};
use braggfit::io::Pattern;
use braggfit::project::compare::Trial;
use braggfit::project::index::{Lattice, System};
use braggfit::project::{AddCell, Command, Method, Project};
use serde_json::json;

use crate::cell::counts;
use crate::common::{Client, folder, id, save, setup, until};
use crate::screen::{SIZES, Screen};
use crate::structure::{PEROVSKITE, with};
use braggfit::gui::session::{Action, Subject};

#[test]
fn a_space_group_leads_to_its_subgroups() {
    let mut screen = Screen::sized("groups-space", None, SIZES[0]);
    screen.tool("Space groups");
    screen.settle();
    assert!(screen.sees("230 groups"));
    screen.typed("find of the groups", "pnma");
    screen.settle();
    assert!(screen.sees("1 group"));
    screen.click("P n m a");
    screen.until("the group", |s| s.sees("maximal subgroups"));
    screen.settle();
    screen.picture("groups-space");
    screen.click("P m n 21 (2)");
    screen.until("the subgroup", |s| s.sees("No. 31"));
}

/// A tetragonal phase with a moment that the symmetry of the atom alone leaves free.
fn magnet() -> Phase {
    let text = PEROVSKITE.replace("'P m -3 m'", "'P 4/m m m'");
    let mut phase = Phase::from_cif_text("p", Arc::from(text)).unwrap();
    let form_factor = MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
        constant: 0.0,
    }]);
    phase.magnetic = Some(Magnetic {
        nuclear: true,
        waves: vec![[0.0; 3]],
        operations: Vec::new(),
        moments: Moments::Atoms(vec![MagneticAtom {
            name: "m".into(),
            site: "Ti1".into(),
            image: "x,y,z".into(),
            multipoles: Vec::new(),
            form_factor,
            moments: vec![FourierMoment {
                real: [0.0, 0.0, 3.0],
                imaginary: [0.0; 3],
            }],
            form: braggfit::engine::MomentForm::Components,
        }]),
    });
    phase
}

#[test]
fn a_magnetic_group_becomes_the_symmetry_of_a_phase() {
    let mut screen = with("groups-magnetic", magnet());
    screen.tool("Space groups");
    screen.click("Magnetic groups");
    screen.settle();
    assert!(screen.sees("1651 groups"));
    screen.typed("find of the groups", "P4/mm'm'");
    screen.settle();
    screen.click("P4/mm'm'");
    screen.until("the group", |s| s.sees("net moment: 0, 0, mz"));
    screen.typed("point of the groups", "0.5 0.5 0.5");
    screen.click("Calculate");
    screen.until("the site", |s| s.sees("multiplicity 1, moment 0, 0, mz"));
    screen.settle();
    screen.picture("groups-magnetic");

    screen.session().send(
        Action::Serve(0),
        screen.session().view().now(),
        Subject::Window,
    );
    let client = Client::new(&until("server", || screen.session().place().server.clone()));
    let asked = json!({ "group": "123.345", "point": [0.5, 0.5, 0.5] });
    let theirs = client.call("magnetic_group", asked).unwrap();
    for own in theirs["operations"].as_array().unwrap() {
        assert!(screen.sees(own["operation"].as_str().unwrap()), "{own}");
    }

    let operations = |screen: &Screen| {
        let snapshot = screen.session().view().snapshot.clone();
        let phase = &snapshot.experiment.patterns[0].setup.phases[0];
        phase.magnetic.as_ref().unwrap().operations.clone()
    };
    screen.click("Use for p");
    screen.until("the symmetry", |s| !operations(s).is_empty());
    assert_eq!(json!(operations(&screen)), theirs["generators"]);

    // In the axes of the phase, the window and the tool say the same.
    screen.typed("find of the groups", "65.486");
    screen.settle();
    screen.click("Cmm'm'");
    screen.until("the group", |s| s.sees("BNS 65.486"));
    screen.click("Places in p");
    screen.until("the place", |s| s.sees("1 place in p"));
    screen.settle();
    screen.picture("groups-places");
    let asked = json!({ "group": "65.486" });
    let theirs = client.call("place_magnetic_group", asked).unwrap();
    let place = &theirs["places"][0];
    assert_eq!(place["moments"][0]["moment"], "mx, -mx, 0", "{place}");
    assert!(screen.sees("Ti1: mx, -mx, 0"));
    screen.click("Use place 1");
    screen.until("the symmetry", |s| {
        json!(operations(s)) == place["operations"]
    });
    let snapshot = screen.session().view().snapshot.clone();
    let phase = &snapshot.experiment.patterns[0].setup.phases[0];
    assert_eq!(json!(phase.magnetic), place["magnetic"]);
    assert!(!place["magnetic"].is_null());

    // A list of operations and a Hall symbol are named, and a line of the table takes over again.
    let list = "-x+1/2,-y,z+1/2,-1; -x,y+1/2,-z,1; -x,-y,-z,-1";
    let theirs = client.call("magnetic_group", json!({ "group": list }));
    let theirs = theirs.unwrap();
    screen.typed("operations of the groups", list);
    screen.click("Name the group");
    let bns = format!("BNS {}", theirs["bns"].as_str().unwrap());
    screen.until("the name", |s| s.sees(&bns) && s.sees("point group:"));
    let tables = theirs["axes_of_the_tables"].as_str().unwrap();
    assert!(screen.sees(tables), "{tables}");
    screen.typed("operations of the groups", "-P 4n' 1'u");
    screen.click("Name the group");
    screen.until("the name", |s| s.sees("BNS 84.57"));
    screen.settle();
    screen.picture("groups-named");

    // The subgroups of the phase, with the domains of one and the parts of a site.
    let before_lower = operations(&screen);
    screen.typed("index of the groups", "16");
    screen.click("Subgroups of p");
    screen.until("the subgroups", |s| s.sees("subgroups of p"));
    screen.typed("point of the groups", "0.5 0 0");
    let asked = json!({ "index": 16, "no_grey": true });
    let theirs = client.call("magnetic_subgroups", asked).unwrap();
    let list = theirs["subgroups"].as_array().unwrap();
    assert!(screen.sees(&format!("{} subgroups of p", list.len())));
    let own = list.iter().find(|own| own["symbol"] == "P-1").unwrap();
    screen.click("P-1");
    let asked = json!({
        "index": 16, "no_grey": true, "pick": own["number"], "point": [0.5, 0, 0]
    });
    let theirs = client.call("magnetic_subgroups", asked).unwrap();
    assert_eq!(theirs["picked"]["sites"].as_array().unwrap().len(), 2);
    screen.until("the domains", |s| s.sees("site 0, 1/2, 0: multiplicity 1"));
    screen.settle();
    screen.picture("groups-lower");
    screen.click("Use for p");
    screen.until("the symmetry", |s| operations(s) != before_lower);
    assert_eq!(json!(operations(&screen)), own["operations"]);
    let order = |screen: &Screen| {
        let snapshot = screen.session().view().snapshot.clone();
        let phase = &snapshot.experiment.patterns[0].setup.phases[0];
        phase.space_group().operations().len()
    };
    assert_eq!(order(&screen), 16);
    screen.click("Write p in it");
    screen.until("the subgroup", |s| order(s) == 2);
    screen.settle();
    screen.picture("groups-written");
    assert!(!screen.sees("Close subgroups"));

    // An operation that the phase has not is refused, and the phase stays as it was.
    let before = operations(&screen);
    screen.typed("find of the groups", "Pn'ma'");
    screen.settle();
    screen.click("Pn'ma'");
    screen.until("the group", |s| s.sees("net moment: 0, my, 0"));
    screen.click("Use for p");
    screen.until("the reason", |s| {
        s.sees("not an operation of the space group")
    });
    assert_eq!(operations(&screen), before);
}

/// A Le Bail fit in a group without absences finds those of P b n m, and the tool finds the same.
#[test]
fn the_reflections_of_a_fit_lead_to_the_group() {
    const CELL: [f64; 6] = [5.40, 6.96, 8.48, 90.0, 90.0, 90.0];
    let mut own = setup(6000, 1.0);
    own.phases.clear();
    let two_theta = own.data.two_theta.clone();
    let allowed = |[h, k, l]: [i32; 3]| (h != 0 || k % 2 == 0) && (k != 0 || (h + l) % 2 == 0);
    own.data = Arc::new(Pattern {
        intensity: counts(&two_theta, CELL, allowed, 0.0, &[]),
        two_theta,
        sigma: None,
    });
    let project = Project::new(own).unwrap();
    let cell = Command::AddCell(Box::new(AddCell {
        name: "unknown".into(),
        cell: Trial {
            system: System::Orthorhombic,
            lattice: Lattice::P,
            cell: CELL,
            zero: 0.0,
        },
        group: None,
        pattern: None,
    }));
    project.execute(cell).unwrap();
    let path = folder("groups-reflections").join("p.json");
    save(&project, &path);

    let mut screen = Screen::opened("groups-reflections", &path, SIZES[0]);
    screen.tool("Space groups");
    screen.click("From reflections");
    screen.settle();
    screen.click("Look for groups");
    screen.settle();
    assert!(screen.sees("unknown has a structure") || screen.sees("no phase of a Le Bail"));
    let base = screen.session().view().snapshot.revision;
    let lebail = Command::SetLeBail {
        pattern: "pattern".into(),
        phase: "unknown".into(),
        lebail: true,
    };
    let fit = Action::Stage(vec![lebail], Method::LeBail);
    screen
        .session()
        .send(fit, id(screen.session(), base), Subject::Window);
    screen.until("the fit", |s| {
        let view = s.session().view();
        view.snapshot.revision > base + 1 && view.running().is_none()
    });
    screen.settle();
    screen.typed("to of the reflections", "28");
    screen.typed("and above of the reflections", "4");
    screen.click("Look for groups");
    screen.until("groups", |s| s.session().place().absences.is_some());
    screen.settle();
    screen.picture("groups-reflections");
    let (_, found) = screen.session().place().absences.clone().unwrap();
    let best = &found.candidates[0];
    assert_eq!(best.groups[0].symbol, "P b n m");
    assert_eq!(best.against, []);

    screen.session().send(
        Action::Serve(0),
        screen.session().view().now(),
        Subject::Window,
    );
    let client = Client::new(&until("server", || screen.session().place().server.clone()));
    let told = client.call(
        "groups_from_reflections",
        json!({ "to": 28.0, "sigmas": 4.0, "most": 3 }),
    );
    let told = told.unwrap();
    assert_eq!(told["candidates"][0]["groups"][0]["symbol"], "P b n m");
    assert_eq!(told["candidates"][0]["allowed"], json!(best.allowed));
    assert_eq!(told["seen"], json!(found.seen));

    screen.click("P b n m");
    screen.until("the group", |s| s.sees("P b n m, No. 62"));
}
