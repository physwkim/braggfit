//! A pattern of energies.

use braggfit::engine::{BackgroundSpec, EnergyDispersive, SpecimenShape};

use crate::common::{energies, folder, project, save};
use crate::screen::{SIZES, Screen};

/// Nothing on the screen speaks of angles or times.
#[track_caller]
fn of_energies(screen: &Screen) {
    for text in ["°", "2θ", "µs"] {
        assert!(!screen.sees(text), "{text}");
    }
}

#[test]
fn a_pattern_of_energies_is_one_everywhere() {
    for size in SIZES {
        let path = folder("energies").join("energies.json");
        save(&energies(), &path);
        let mut screen = Screen::opened("energies", &path, size);
        of_energies(&screen);
        let middle = egui::pos2(size[0] * 0.3, size[1] * 0.4);
        screen.harness.hover_at(middle);
        screen.harness.run_steps(4);
        let readout = screen.harness.state().plot.readout.clone();
        assert!(!readout.contains(['°', 'θ', 'µ']), "{readout}");
        let number = |text: &str| -> f64 { text.split(' ').next().unwrap().parse().unwrap() };
        let energy = number(readout.strip_prefix("energy ").unwrap());
        let (_, d) = readout.split_once("   d ").unwrap();
        let wanted = 12.398_42 / (2.0 * energy * 7.0f64.to_radians().sin());
        assert!((number(d) - wanted).abs() < 5.0e-5, "{readout}");
        let (_, nearest) = readout.split_once("nearest ").unwrap();
        assert!(nearest.ends_with(" keV"), "{readout}");
        screen.picture("energies");

        screen.click("1 Data");
        assert!(screen.sees("2100 points, energy 15"));
        for gone in [
            "wavelengths",
            "radius (mm)",
            "axial divergence",
            "widths",
            "polarization",
            "Microabsorption",
            "Load times of flight…",
            "Load energies…",
            "Load resolution file…",
            "Remove energy dispersive",
            "emission line",
        ] {
            assert!(!screen.sees(gone), "{gone}");
        }
        let revision = |s: &Screen| s.session().view().snapshot.revision;
        for (field, text) in [
            ("exclude pattern: excluded", "40 to 41.5"),
            ("bin width (keV) pattern: sampling", "0.03"),
        ] {
            let before = revision(&screen);
            screen.reach(field);
            screen.enter(field, text);
            screen.until(field, |s| revision(s) > before);
        }
        let before = revision(&screen);
        screen.reach("Add part");
        screen.click("Add part");
        assert!(!screen.sees("debye over time"));
        screen.click("debye over energy");
        screen.until("a Debye part", |s| revision(s) > before);
        let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
        let setup = &snapshot.experiment.patterns[0].setup;
        let two_theta = EnergyDispersive::of(setup).unwrap().two_theta;
        assert!(matches!(
            setup.background_parts[0].spec(),
            Some(BackgroundSpec::DebyeOverEnergy { two_theta: own, .. }) if own == two_theta
        ));
        let before = revision(&screen);
        screen.reach("Add part");
        screen.click("Add part");
        screen.click("points");
        screen.until("nodes", |s| revision(s) > before);
        let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
        let setup = &snapshot.experiment.patterns[0].setup;
        let nodes = setup.background_parts[1].range().unwrap();
        let data = &setup.data.two_theta;
        assert_eq!(nodes, [data[0], data[data.len() - 1]]);
        screen.settle();
        screen.click("1 Data");
        assert!(screen.sees("excluded (keV)"));
        of_energies(&screen);
        screen.picture("energies-background");
        screen.reach("Load data…");
        screen.settle();
        of_energies(&screen);
        screen.picture("energies-model");
        screen.reach("Add correction");
        screen.click("Add correction");
        screen.settle();
        for gone in [
            "magnetic lines",
            "capillary",
            "plate",
            "pitschke",
            "wavelength",
            "time of flight",
        ] {
            assert!(!screen.sees(gone), "{gone}");
        }
        of_energies(&screen);
        screen.picture("energies-corrections");
        screen.harness.key_press(egui::Key::Escape);
        screen.settle();
        screen.reach("Parameters of g");
        of_energies(&screen);

        screen.click("All parameters");
        screen.reach("refine g/scale");
        screen.click("refine g/scale");
        screen.click("Refine");
        screen.settle();
        screen.drawer("Result");
        screen.until("result", |s| s.sees("Worst regions"));
        screen.settle();
        assert!(screen.sees(" keV"));
        of_energies(&screen);
        screen.picture("energies-result");
        screen.drawer("History");
        assert!(screen.sees("pattern is in bins of width 0.03"));
        of_energies(&screen);
    }
}

#[test]
fn energies_are_loaded_with_their_detector_in_one_step() {
    let folder = folder("energies-loaded");
    let path = folder.join("angles.json");
    save(&project(1500), &path);
    let energies = (0..=1500).map(|i| 25.0 + 0.03 * f64::from(i));
    let lines: String = energies.map(|energy| format!("{energy:.2} 7\n")).collect();
    std::fs::write(folder.join("energies.xy"), lines).unwrap();
    for size in SIZES {
        let mut screen = Screen::opened("energies-loaded", &path, size);
        screen.click("1 Data");
        screen.reach("Load energies…");
        screen.click("Load energies…");
        screen.settle();
        screen.reach("Choose the energies…");
        screen.click("Choose the energies…");
        screen.until("refusal", |s| s.sees("type the angle first: 2θ in degrees"));
        screen.enter("angle of the detector", "14");
        screen.enter("range of new data", "25 to 69.98");
        screen.reach("Choose the energies…");
        screen.settle();
        screen.picture("energies-load");
        screen.pick(&folder.join("energies.xy"));
        screen.click("Choose the energies…");
        let detector = |s: &Screen| {
            let snapshot = &s.session().view().snapshot;
            EnergyDispersive::of(&snapshot.experiment.patterns[0].setup)
        };
        screen.until("energies", |s| detector(s).is_some());
        screen.settle();
        assert_eq!(detector(&screen), Some(EnergyDispersive::new(14.0)));
        let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
        let data = &snapshot.experiment.patterns[0].setup.data.two_theta;
        assert_eq!([data[0], data[data.len() - 1]], [25.0, 69.97]);
        // As many points as there were angles, and still the view is that of the energies.
        assert_eq!(data.len(), 1500);
        let (low, high) = screen.harness.state().plot.range();
        assert!(low > 20.0 && low <= 25.0 && (69.97..72.0).contains(&high));
        of_energies(&screen);

        let part = "pattern: correction 1/energy_dispersive/";
        let absorption = |s: &Screen| detector(s)?.absorption;
        let list = format!("absorption {part}absorption kind");
        screen.reach(&list);
        screen.click(&list);
        screen.click("cylinder");
        screen.until("absorption", |s| absorption(s).is_some());
        screen.settle();
        let found = absorption(&screen).unwrap();
        let ends = [0, found.coefficients.len() - 1].map(|i| found.coefficients[i][0]);
        assert_eq!(ends, [25.0, 69.97]);
        let field = format!("size (mm) {part}absorption/size_mm");
        screen.reach(&field);
        screen.enter(&field, "0.8");
        screen.until("0.8", |s| absorption(s).unwrap().size_mm == 0.8);
        screen.settle();
        screen.reach(&list);
        screen.click(&list);
        screen.click("plate");
        let plate = |s: &Screen| absorption(s).unwrap().shape == SpecimenShape::Plate;
        screen.until("plate", plate);
        assert_eq!(absorption(&screen).unwrap().size_mm, 0.8);
        let list = format!("spectrum {part}spectrum kind");
        screen.settle();
        screen.reach(&list);
        screen.click(&list);
        screen.click("table");
        screen.until("spectrum", |s| detector(s).unwrap().spectrum.is_some());
        screen.settle();
        let list = format!("curve {part}curve kind");
        screen.reach(&list);
        screen.click(&list);
        screen.click("polynomial");
        let curve = |s: &Screen| detector(s).unwrap().curve;
        screen.until("curve", |s| curve(s).is_some());
        assert_eq!(curve(&screen).unwrap().range, [25.0, 69.97]);
        screen.settle();
        let field = format!("terms {part}curve/terms");
        screen.reach(&field);
        screen.enter(&field, "2");
        screen.until("terms", |s| curve(s).unwrap().terms == 2);
        let params = &screen.session().view().snapshot.params;
        assert!(params.contains_key("pattern/spectrum/2"));
        assert!(!params.contains_key("pattern/spectrum/3"));
        screen.settle();
        of_energies(&screen);
        screen.picture("energies-absorption");
        screen.reach("Load data…");
        screen.picture("energies-loaded");
        screen.drawer("History");
        assert!(screen.sees("energies of pattern from "));
    }
}
