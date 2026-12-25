//! The tables of the space groups and the magnetic space groups in the window.

use std::sync::Arc;

use hrpd_engine::{
    FourierMoment, Magnetic, MagneticAtom, MagneticFormFactor, Moments, Phase, RadialTerm,
};
use serde_json::json;

use crate::common::{Client, until};
use crate::screen::{SIZES, Screen};
use crate::structure::{PEROVSKITE, with};
use hrpd_gui::session::{Action, Subject};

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
            spherical: false,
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

    screen.session().send(Action::Serve(0), 0, Subject::Window);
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
