//! The widths of an instrument from the list of peaks, in the window.

use std::path::Path;
use std::sync::Arc;

use hrpd_gui::session::{Action, Session, Subject};
use hrpd_io::Pattern;
use hrpd_project::peaks::Search;
use hrpd_project::{Author, Caller, Command, Project};
use serde_json::{Value, json};

use crate::common::{Client, folder, save, setup, until};
use crate::screen::{SIZES, Screen};

/// Gaussian peaks of a standard, one of them twice as wide as the others, and their list.
fn measured() -> Project {
    let mut setup = setup(6000, 1.0);
    setup.phases.clear();
    let two_theta = setup.data.two_theta.clone();
    let count = |(i, at): (usize, &f64)| {
        let peak = |n: i32| {
            let place = 18.0 + 5.3 * f64::from(n);
            let tan = (0.5 * place).to_radians().tan();
            let wide = if n == 6 { 4.0 } else { 1.0 };
            let variance = wide * (1.0e-3 + 1.5e-3 * tan * tan);
            4000.0 * (-0.5 * (at - place).powi(2) / variance).exp()
        };
        90.0 + (i * 37 % 11) as f64 + (0..11).map(peak).sum::<f64>()
    };
    setup.data = Arc::new(Pattern {
        intensity: two_theta.iter().enumerate().map(count).collect(),
        two_theta,
        sigma: None,
    });
    let project = Project::new(setup).unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: Search {
            significance: 8.0,
            ..Search::default()
        },
    };
    let caller = Caller {
        author: Author::Human,
        base: None,
    };
    project.change(caller, vec![find]).unwrap();
    project
}

fn by_client(path: &Path, place_error: f64) -> Value {
    let folder = path.parent().unwrap().to_owned();
    let session = Session::start(folder, Arc::new(hrpd_cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), 0, Subject::Window);
    let client = Client::new(&until("server", || session.place().server.clone()));
    let opened = client.call("open_project", json!({ "path": path, "base_revision": 0 }));
    opened.unwrap();
    let hold = json!({ "X": 0.0, "Y": 0.0 });
    client
        .call(
            "fit_resolution",
            json!({ "hold": hold, "place_error": place_error }),
        )
        .unwrap()
}

#[test]
fn the_widths_of_the_list_go_to_a_file_and_to_the_pattern() {
    let path = folder("resolution").join("p.json");
    save(&measured(), &path);
    let mut screen = Screen::opened("resolution", &path, SIZES[0]);
    screen.picture("resolution-before");
    screen.tool("Instrument widths");
    screen.settle();
    assert!(screen.sees("11 peaks in use"), "{}", screen.names());
    for letter in ["X", "Y"] {
        screen.click(letter);
        screen.settle();
        assert!(screen.names().contains(&format!("{letter} is held at")));
    }
    screen.enter("X is held at", "0");
    screen.click("Fit the widths");
    screen.until("the fit", |s| s.sees("Rwp"));
    screen.settle();
    let theirs = by_client(&path, 0.0);
    let (rwp, chi2) = (&theirs["rwp"], &theirs["chi2"]);
    let told = format!(
        "Rwp {:.2} %, chi² {:.2}",
        100.0 * rwp.as_f64().unwrap(),
        chi2.as_f64().unwrap()
    );
    assert!(screen.sees(&told), "{told}: {}", screen.names());
    assert!(screen.sees("broader than the law: 49.8"));
    screen.picture("resolution");

    screen.enter("error of the places", "0.3");
    screen.click("Fit the widths");
    let theirs = by_client(&path, 0.3);
    let told = format!("chi² {:.2}", theirs["chi2"].as_f64().unwrap());
    screen.until("the fit along both axes", |s| s.sees(&told));
    screen.settle();
    screen.picture("resolution-places");

    let file = path.with_file_name("widths.irf");
    screen.picks.lock().unwrap().push(vec![file.clone()]);
    screen.reach("Write a file…");
    screen.click("Write a file…");
    let written = until("the file", || {
        screen.settle();
        std::fs::read_to_string(&file)
            .ok()
            .filter(|text| !text.is_empty())
    });
    assert_eq!(json!(written), theirs["irf"]);

    let revision = screen.session().view().snapshot.revision;
    screen.reach("Give the pattern these widths");
    screen.click("Give the pattern these widths");
    screen.settle();
    let snapshot = screen.session().view().snapshot.clone();
    assert!(snapshot.revision > revision);
    for letter in ["U", "V", "W"] {
        let own = snapshot.params.get(&format!("pattern/{letter}")).unwrap();
        assert_eq!(json!(own.value), theirs["constants"][letter]["value"]);
    }
}
