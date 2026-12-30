//! What the part Result says of a refinement, and where it leads.

use std::sync::Arc;

use braggfit::engine::{MapKind, Phase, State, Synthesis, TermSpec};
use braggfit::gui::window::Side;
use braggfit::mcp::correlation::{Correlations, STRONG};
use braggfit::mcp::density::{AskedSection, density, given as given_density};
use braggfit::project::beside::Target;
use braggfit::project::given::Given;
use braggfit::project::groups::Group;
use braggfit::project::{Command, Method, Project};
use egui_kittest::kittest::{NodeT as _, Queryable as _};

use crate::common::{cif, folder, save, setup};
use crate::screen::{SIZES, Screen};

/// Two phases, the scale of the first held below that of the data, and two shifts that the data
/// do not tell apart.
fn refined() -> Project {
    let mut setup = setup(3000, 1.0);
    (setup.phases).push(Phase::from_cif("h", &cif()).unwrap());
    let offset = TermSpec::Offset { radius_mm: 1000.0 };
    setup.terms = vec![offset.build(&setup.phases).unwrap()];
    let mut truth = braggfit::engine::initial_parameters(&setup).unwrap();
    let cell = truth["h/a"].value * 1.03;
    for (name, value) in [
        ("g/scale", 2.0),
        ("h/a", cell),
        ("pattern/background/0", 50.0),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    let calculated = braggfit::engine::calculate(&setup, &truth)
        .unwrap()
        .calculated;
    Arc::make_mut(&mut setup.data).intensity = calculated;
    let project = Project::new(setup).unwrap();
    for (name, value) in [("h/a", cell), ("pattern/background/0", 50.0)] {
        let name = name.into();
        project.execute(Command::Set { name, value }).unwrap();
    }
    for (name, max) in [
        ("g/scale", Some(1.6)),
        ("h/scale", None),
        ("pattern/zero", None),
        ("pattern/offset_across", None),
    ] {
        let (name, state) = (name.into(), State::Free { min: None, max });
        project.execute(Command::SetState { name, state }).unwrap();
    }
    let method = Method::Rietveld;
    project.execute(Command::Refine { method }).unwrap();
    let _ = project.job().unwrap().wait();
    project
}

#[test]
fn a_problem_leads_to_what_it_names() {
    let path = folder("problems").join("p.json");
    save(&refined(), &path);
    let mut screen = Screen::opened("problems", &path, SIZES[0]);
    screen.drawer("Result");
    screen.picture("result-problems");
    let shown = screen.session().shown().unwrap();
    let judged = shown.judged.as_ref().unwrap().as_ref().unwrap();
    let parameter = |name: &str| Target::Parameter(name.into());
    let expected = [
        vec![parameter("g/scale")],
        vec![
            parameter("pattern/offset_across"),
            parameter("pattern/zero"),
        ],
    ];
    let show: Vec<_> = judged.problems.iter().map(|p| p.show.clone()).collect();
    assert_eq!(show, expected);
    let [g, h] = &judged.patterns[0].bragg_r[..] else {
        panic!("{:?}", judged.patterns);
    };
    assert_eq!((&*g.phase, &*h.phase), ("g", "h"));
    // The scale of g is held at 1.6 where the data have 2, and h takes a part where both overlap.
    let (of_g, of_h) = (g.percent.unwrap(), h.percent.unwrap());
    assert!((10.0..20.0).contains(&of_g) && of_h < of_g, "{of_g} {of_h}");
    assert!(screen.sees("Bragg R %"));
    assert!(screen.sees(&format!("{of_g:.2}")) && screen.sees(&format!("{of_h:.2}")));

    let snapshot = &screen.session().shown().unwrap().snapshot;
    let strongest = Correlations::of(snapshot).unwrap().strong(STRONG).remove(0);
    let [a, b] = &strongest.parameters;
    let line = format!("{:+.3}  {a}  {b}", strongest.correlation);
    screen.click("Correlations");
    screen.settle();
    assert!(screen.sees(&line), "{line}");
    screen.picture("result-correlations");
    screen.click("Correlations");
    screen.settle();

    screen.click("Show pattern ▸ zero");
    assert_eq!(screen.harness.state().side, Side::Step(Group::Zero));
    screen.settle();
    screen.picture("result-problem-shown");
    screen.click("Show g ▸ scale");
    assert_eq!(screen.harness.state().side, Side::Step(Group::Scale));
    // The same from the list below the verdict.
    screen.click_part("problems ▸");
    assert_eq!(
        screen.harness.query_all_by_label("Show g ▸ scale").count(),
        2
    );
}

#[test]
fn a_map_is_that_of_the_tool_and_says_when_it_is_old() {
    let project = refined();
    let path = folder("map").join("p.json");
    save(&project, &path);
    let mut screen = Screen::opened("map", &path, SIZES[0]);
    screen.drawer("Result");
    screen.reach("Density");
    screen.click("Density");
    screen.settle();
    assert!(screen.node("kind of map").rect().max.y < SIZES[0][1]);
    for (list, next) in [("kind of map", "Fo"), ("phase of the map", "h in pattern")] {
        screen.reach(list);
        screen.click(list);
        screen.settle();
        screen.click(next);
        screen.settle();
    }
    screen.reach("Calculate map");
    screen.typed("smallest d of the map", "x");
    assert!(screen.node("Calculate map").accesskit_node().is_disabled());
    screen.typed("smallest d of the map", "0.9");
    screen.typed("largest d of the map", "4");
    screen.typed("least F of the map in esds", "0.5");
    screen.click("Calculate map");
    screen.until("map", |s| s.session().place().density.is_some());
    screen.settle();
    let drawn = screen.session().place().density.clone().unwrap();
    let wanted = Synthesis {
        kind: MapKind::Observed,
        d_min: Some(0.9),
        d_max: Some(4.0),
        sigmas: Some(0.5),
        ..Synthesis::default()
    };
    let told = density(&project, None, Some("pattern"), Some("h"), wanted).unwrap();
    assert_eq!(drawn.density, told.density);
    assert_eq!(drawn.phase, "h");
    let highest = &told.density.peaks[0];
    let (label, _) = highest.nearest.as_ref().unwrap();
    assert!(highest.height > 0.0 && label == "Pb1", "{highest:?}");
    screen.reach(&told.summary());
    assert!(screen.sees(&format!("{:.3}", highest.height)));
    screen.picture("result-density");

    screen.reach("indices of the plane");
    screen.typed("indices of the plane", "1 -1");
    assert!(screen.node("Draw plane").accesskit_node().is_disabled());
    screen.typed("indices of the plane", "1 -1 0");
    screen.typed("height of the plane", "0.25");
    screen.typed("distance of the contour lines", "1.5");
    screen.click("Draw plane");
    screen.until("plane", |s| s.session().place().section.is_some());
    screen.settle();
    let cut = screen.session().place().section.clone().unwrap();
    let asked = AskedSection {
        hkl: [1, -1, 0],
        height: 0.25,
        contour: Some(1.5),
    };
    let same = told.section(asked).unwrap();
    assert_eq!(cut.section, same.section);
    assert_eq!(cut.levels, same.levels);
    screen.reach(&same.summary());
    // The upper edge of the drawer goes up, to see the plane whole.
    screen.harness.drag_at(egui::pos2(400.0, 510.0));
    screen.harness.step();
    screen.harness.hover_at(egui::pos2(400.0, 60.0));
    screen.harness.step();
    screen.harness.drop_at(egui::pos2(400.0, 60.0));
    screen.settle();
    screen.reach(&format!("{:.3}", highest.height));
    screen.picture("result-density-plane");

    screen.reach("kind of map");
    screen.click("kind of map");
    screen.settle();
    screen.click("Patterson, Fo²");
    screen.settle();
    screen.reach("Calculate map");
    screen.click("Calculate map");
    // A plane goes with its map.
    screen.until("vectors", |s| {
        let place = s.session().place();
        place.density.as_ref().unwrap().density.kind == MapKind::Patterson
    });
    screen.settle();
    assert!(screen.session().place().section.is_none());
    let drawn = screen.session().place().density.clone().unwrap();
    let mut far = drawn.density.peaks.iter();
    let far = far.find(|peak| peak.length.unwrap() > 1.0).unwrap();
    screen.reach(&format!("{:.3}", far.height));
    assert!(screen.sees(&far.nearest.as_ref().unwrap().0));
    assert!(screen.sees(&format!("{:.3}", far.length.unwrap())));
    screen.picture("result-patterson");

    let list = path.with_file_name("own.txt");
    std::fs::write(&list, "0 0 2 20 0\n1 1 1 0 0\n").unwrap();
    screen.pick(&list);
    screen.reach("Map from a file…");
    screen.click("Map from a file…");
    screen.until("file", |s| s.sees("own.txt"));
    screen.reach("scale of the coefficients");
    screen.typed("columns of the coefficients", "h k l A B");
    screen.typed("F(000) of the coefficients", "80");
    screen.typed("scale of the coefficients", "0.5");
    screen.typed("least F of the map in esds", "");
    screen.reach("kind of map");
    screen.click("kind of map");
    screen.settle();
    screen.click("Fo");
    screen.settle();
    screen.reach("Calculate map");
    screen.click("Calculate map");
    screen.until("given", |s| {
        let place = s.session().place();
        place.density.as_ref().unwrap().density.kind == MapKind::Given
    });
    screen.settle();
    let drawn = screen.session().place().density.clone().unwrap();
    let wanted = Synthesis {
        sigmas: None,
        ..wanted
    };
    let given = Given {
        whole: 80.0,
        scale: 0.5,
        ..Given::of(list)
    };
    let told = given_density(&project, None, None, Some("h"), &given, wanted).unwrap();
    assert_eq!(drawn.density, told.density);
    screen.reach(&told.summary());
    screen.picture("result-density-given");

    let map = path.with_file_name("entropy.ccp4");
    std::fs::write(&map, drawn.file(&map).unwrap()).unwrap();
    screen.pick(&map);
    screen.reach("Map from a file…");
    screen.click("Map from a file…");
    screen.until("map file", |s| s.sees("entropy.ccp4"));
    screen.reach("Calculate map");
    screen.click("Calculate map");
    screen.until("refusal", |s| s.sees("no limits of d"));
    screen.typed("smallest d of the map", "");
    screen.typed("largest d of the map", "");
    screen.reach("Calculate map");
    screen.click("Calculate map");
    screen.until("read", |s| {
        let place = s.session().place();
        place.density.as_ref().unwrap().pattern == "entropy.ccp4"
    });
    let read = screen.session().place().density.clone().unwrap();
    assert_eq!(read.density.values, drawn.density.values);
    screen.reach("Use the pattern for the map");
    screen.click("Use the pattern for the map");
    screen.settle();
    assert!(!screen.sees("F(000)"));
}

#[test]
fn a_map_needs_no_refinement() {
    let path = folder("map-first").join("p.json");
    save(&crate::common::project(3000), &path);
    let mut screen = Screen::opened("map-first", &path, SIZES[0]);
    screen.drawer("Result");
    assert!(screen.sees("Nothing was refined yet."));
    screen.reach("Density");
    screen.click("Density");
    screen.settle();
    screen.reach("Calculate map");
    screen.click("Calculate map");
    screen.until("map", |s| s.session().place().density.is_some());
    screen.settle();
    screen.picture("result-map-first");
}
