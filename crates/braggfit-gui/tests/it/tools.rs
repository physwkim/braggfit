use std::path::Path;

use egui_kittest::kittest::Queryable;

use braggfit_mcp::reflections::reflections;
use braggfit_project::Project;

use crate::common::{folder, project, save};
use crate::screen::{SIZES, Screen};

/// The word in the menu, and the title where it is another one.
const TOOLS: [(&str, &str); 27] = [
    ("Peaks of the pattern", "Peaks"),
    ("Cell from the peaks", ""),
    ("Reflections", "Reflections of the pattern"),
    (
        "Propagation vector",
        "Propagation vector from the extra peaks",
    ),
    ("Trial cell", "Reflections of a trial cell"),
    ("Instrument widths", "Peak widths of the instrument"),
    ("Size and strain", "Size and strain from the peaks"),
    ("Pattern operations", ""),
    ("Simulated data", ""),
    ("Search for a structure", "Search"),
    ("Fragment of a structure", ""),
    ("Distances, angles and bond valences", ""),
    ("Restraints", ""),
    ("Rigid bodies", ""),
    ("Magnetic structures", ""),
    ("Modulated structures", ""),
    ("Scattering of single atoms", ""),
    ("Special settings of a phase", ""),
    ("Corrections", ""),
    ("Times, energies and lists", ""),
    ("Space groups", "Space and magnetic groups"),
    ("Conventional cell", ""),
    ("Single-crystal data", ""),
    ("Reciprocal planes", "Planes of the reciprocal lattice"),
    ("Twin laws", ""),
    ("Calculator", ""),
    ("AI client", "AI"),
];

/// What is too wide for the side makes it wider for good, and the curves narrower.
#[test]
fn no_tool_takes_room_from_the_curves() {
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    for (name, files) in [
        ("moments", ["moments.toml", "moments.cif", "moments.xy"]),
        ("search", ["search.toml", "search.cif", "search.xy"]),
    ] {
        let folder = folder(name);
        for file in files {
            std::fs::copy(examples.join(file), folder.join(file)).unwrap();
        }
        let file = folder.join(files[0]);
        let mut screen = Screen::opened(name, &file, SIZES[0]);
        let moved = moved(&mut screen);
        assert!(moved.is_empty(), "{name}: {moved:?}");
    }
}

/// The left side of the tools that differ from that of the first.
fn moved(screen: &mut Screen) -> Vec<(&'static str, f32)> {
    let mut lefts = Vec::new();
    for (tool, title) in TOOLS {
        screen.tool(tool);
        screen.settle();
        let title = if title.is_empty() { tool } else { title };
        let all = screen.harness.query_all_by_label(title);
        let titles = all.filter(|own| own.rect().left() > SIZES[0][0] / 2.0);
        let left = titles
            .map(|own| own.rect())
            .min_by(|a, b| a.top().total_cmp(&b.top()));
        lefts.push((tool, left.unwrap().left()));
    }
    let first = lefts[0].1;
    lefts.retain(|(_, left)| *left != first);
    lefts
}

#[test]
fn a_tool_that_needs_peaks_leads_to_them() {
    let path = folder("needs-peaks").join("p.json");
    save(&project(400), &path);
    let mut screen = Screen::opened("needs-peaks", &path, SIZES[0]);
    for tool in ["Instrument widths", "Size and strain"] {
        screen.tool(tool);
        screen.settle();
        assert!(screen.sees("Find the peaks first."), "{tool}");
        screen.click("Show the peaks");
        screen.settle();
        assert!(screen.sees("No peaks yet."), "{tool}: {}", screen.names());
    }
}

#[test]
fn the_reflections_are_those_of_the_mcp_tool_and_lead_to_their_place() {
    let file = folder("reflections").join("two.json");
    save(&project(3000), &file);
    let mut screen = Screen::opened("reflections", &file, SIZES[0]);
    screen.tool("Reflections");
    let project = Project::open(&file).unwrap();
    let list = reflections(&project, None, None, None).unwrap().list;
    let all = format!("{} reflections", list.len());
    screen.until("the list", |screen| screen.sees(&all));
    let places: Vec<String> = (list.iter().take(3))
        .map(|own| format!("{:.4}", own.position))
        .collect();
    for place in &places {
        screen.node(place);
    }
    screen.picture("reflections");
    screen.click(&places[1]);
    screen.click("Only those in view");
    screen.settle();
    assert!(screen.sees(&places[1]), "{}", screen.names());
    assert!(!screen.sees(&all), "{}", screen.names());
}
