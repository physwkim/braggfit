//! The layers of a phase with faults, in the window.

use std::sync::Arc;

use braggfit::engine::{StackCount, StackOrder};
use braggfit::mcp::layers::{Draw, Image, Net, Of, Rod, draw, image, rod, structure};
use braggfit::project::Project;
use serde_json::json;

use crate::common::{folder, save, setup, until};
use crate::reach::changes;
use crate::screen::{SIZES, Screen};

#[test]
fn an_order_a_rod_and_a_plane_are_those_of_the_layers() {
    let mut setup = setup(500, 1.0);
    let phase = &mut setup.phases[0];
    phase.set_symmetry(&["x,y,z".to_owned()]).unwrap();
    let sites = phase.sites().into_iter().map(|site| site.label);
    let faults = json!({
        "layers": [{ "name": "A", "atoms": sites.collect::<Vec<_>>() }],
        "transitions": [
            { "from": "A", "to": "A", "shift": [0.0, 0.0, 1.0] },
            { "from": "A", "to": "A", "shift": [0.5, 0.0, 1.0], "probability": 0.3 },
        ],
    });
    phase.faults = Some(serde_json::from_value(faults).unwrap());
    let project = Project::new(setup).unwrap();
    let path = folder("layers").join("p.json");
    save(&project, &path);
    let mut screen = Screen::opened("layers", &path, SIZES[1]);
    let of = Of::default();

    screen.click("2 Phases");
    screen.reach("number of layers to draw");
    screen.enter("number of layers to draw", "9");
    screen.enter(
        "pieces held: layers 11 to 20 are A, C, A, C, …; more go after a ;",
        "2: A",
    );
    screen.reach("Draw an order");
    screen.click("Draw an order");
    screen.settle();
    changes(&mut screen, "order", |s| {
        s.reach("Give the phase this order");
        s.click("Give the phase this order");
    });
    let asked = Draw {
        layers: Some(9),
        seed: None,
        hold: vec!["2: A".into()],
    };
    let drawn = draw(&project.snapshot(), &of, &asked).unwrap();
    let now = Arc::clone(&screen.session().view().snapshot);
    let faults = now.experiment.patterns[0].setup.phases[0].faults.clone();
    assert_eq!(
        faults.unwrap().count,
        StackCount::Transitions(drawn.transitions.clone())
    );

    let file = |name: &str| path.with_file_name(name);
    let saves = |screen: &mut Screen, button: &str, name: &str| {
        let file = file(name);
        screen.picks.lock().unwrap().push(vec![file.clone()]);
        screen.reach(button);
        screen.click(button);
        until("the file", || {
            screen.settle();
            std::fs::read(&file).ok().filter(|own| !own.is_empty())
        })
    };
    let steps = drawn.transitions.clone();
    let orders = [
        ("stack.cif", StackOrder::Once(steps)),
        ("cycle.vesta", StackOrder::Repeated(vec![1, 2])),
    ];
    for (name, order) in orders {
        if matches!(order, StackOrder::Repeated(_)) {
            let field = "transitions that repeat, by number from 1";
            screen.reach(field);
            screen.enter(field, "1 2");
        }
        let written = saves(&mut screen, "Write the structure…", name);
        let own = structure(&now, &of, &order, None, &file(name)).unwrap();
        assert_eq!(String::from_utf8(written).unwrap(), own.text);
    }
    screen.reach("h and k of the rod");
    screen.enter("h and k of the rod", "1 0");
    screen.enter("ends of l", "0 to 2");
    screen.click("Calculate the rod");
    screen.until("rod", |s| s.sees("Write the rod…"));
    let asked = Rod {
        hk: [1, 0],
        from: 0.0,
        to: 2.0,
        step: None,
        layers: None,
    };
    let own = rod(&now, &of, &asked).unwrap();
    let written = saves(&mut screen, "Write the rod…", "rod.txt");
    assert_eq!(
        String::from_utf8(written).unwrap(),
        own.file(&file("rod.txt"))
    );

    screen.reach("Calculate the picture");
    screen.click("0kl");
    screen.enter("largest l of the picture", "2");
    screen.click("Calculate the picture");
    screen.until("plane", |s| s.sees("Write the picture…"));
    let asked = Image {
        net: Net::Okl,
        to: Some(2.0),
        ..Image::default()
    };
    let own = image(&now, &of, &asked).unwrap();
    let written = saves(&mut screen, "Write the picture…", "plane.png");
    assert!(written == own.png().unwrap());
    screen.reach("plane of reciprocal space");
    screen.picture("layers");
}
