use crate::common::{folder, project, save};
use crate::screen::{SIZES, Screen};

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
