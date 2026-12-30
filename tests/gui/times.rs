//! A pattern of times of flight.

use braggfit::engine::{BeamAbsorption, PulseShape, Sampling, TermSpec, TimeOfFlight};
use braggfit::project::calibration::offered;

use crate::common::{folder, project, save, times};
use crate::screen::{SIZES, Screen};

/// Nothing on the screen speaks of angles.
#[track_caller]
fn of_times(screen: &Screen) {
    for text in ["°", "2θ"] {
        assert!(!screen.sees(text), "{text}");
    }
}

#[test]
fn a_pattern_of_times_of_flight_is_one_everywhere() {
    for size in SIZES {
        let path = folder("times").join("times.json");
        save(&times(), &path);
        let mut screen = Screen::opened("times", &path, size);
        of_times(&screen);
        let middle = egui::pos2(size[0] * 0.3, size[1] * 0.4);
        screen.harness.hover_at(middle);
        screen.harness.run_steps(4);
        let readout = screen.harness.state().plot.readout.clone();
        assert!(readout.starts_with("time "), "{readout}");
        assert!(!readout.contains(['°', 'θ']), "{readout}");
        let number = |text: &str| -> f64 { text.split(' ').next().unwrap().parse().unwrap() };
        let time = number(readout.strip_prefix("time ").unwrap());
        let (_, d) = readout.split_once("   d ").unwrap();
        assert!((number(d) - time / 5000.0).abs() < 2.0e-5, "{readout}");
        let (_, nearest) = readout.split_once("nearest ").unwrap();
        assert!(nearest.ends_with(" µs"), "{readout}");
        screen.picture("times");

        screen.click("1 Data");
        assert!(screen.sees("2100 points, time 8000 to "));
        for gone in ["wavelengths", "radius (mm)", "axial divergence", "widths"] {
            assert!(!screen.sees(gone), "{gone}");
        }
        let revision = |s: &Screen| s.session().view().snapshot.revision;
        for (field, text) in [
            ("exclude pattern: excluded", "15000 to 15300"),
            ("bin width (µs) pattern: sampling", "4"),
        ] {
            let before = revision(&screen);
            screen.reach(field);
            screen.enter(field, text);
            screen.until(field, |s| revision(s) > before);
        }
        let before = revision(&screen);
        screen.reach("Add part");
        screen.click("Add part");
        screen.click("points");
        screen.until("nodes", |s| revision(s) > before);
        let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
        let setup = &snapshot.experiment.patterns[0].setup;
        assert_eq!(setup.sampling, Sampling::Bins { width: 4.0 });
        let nodes = setup.background_parts[0].range().unwrap();
        let data = &setup.data.two_theta;
        assert_eq!(nodes, [data[0], data[data.len() - 1]]);
        screen.settle();
        screen.click("1 Data");
        assert!(screen.sees("excluded (µs)"));
        of_times(&screen);
        screen.picture("times-background");
        screen.reach("Load data…");
        screen.settle();
        of_times(&screen);
        screen.picture("times-model");
        assert!(!screen.sees("Remove time of flight"));
        screen.reach("absorption pattern: correction 1/time_of_flight/absorption kind");
        screen.settle();
        of_times(&screen);
        screen.picture("times-bank");
        screen.reach("Parameters of g");
        of_times(&screen);

        screen.click("All parameters");
        screen.reach("refine g/scale");
        screen.click("refine g/scale");
        screen.click("Refine");
        screen.settle();
        screen.drawer("Result");
        screen.until("result", |s| s.sees("Worst regions"));
        screen.settle();
        assert!(screen.sees(" µs"));
        of_times(&screen);
        screen.picture("times-result");
        screen.drawer("History");
        assert!(screen.sees("pattern is in bins of width 4"));
        of_times(&screen);
    }
}

#[test]
fn times_of_flight_are_loaded_with_their_bank_in_one_step() {
    let folder = folder("times-loaded");
    let path = folder.join("angles.json");
    save(&project(1500), &path);
    let times = (0..900).map(|i| 10_000.0 * 1.001f64.powi(i));
    let lines: String = times.map(|time| format!("{time:.3} 7\n")).collect();
    std::fs::write(folder.join("times.xy"), &lines).unwrap();
    let bank = |number: usize| lines.replace(" 7\n", &format!(" 0.00{number} 0.001\n"));
    let banks = format!("made up\nBANK 1\n{}BANK 2\n{}", bank(1), bank(7));
    std::fs::write(folder.join("times.gss"), banks).unwrap();
    let flight =
        "Made up\nZD2TOF 1.5 5001 0\nTWOTH 91\nSIGMA 0 4 0\nGAMMA 0 0 0\nALFBE 0 0.05 1 0\n";
    std::fs::write(folder.join("flight.irf"), flight).unwrap();
    for size in SIZES {
        let mut screen = Screen::opened("times-loaded", &path, size);
        screen.click("1 Data");
        screen.reach("Load data…");
        screen.pick(&folder.join("times.xy"));
        screen.click("Load data…");
        screen.until("refusal", |s| s.sees("not angles"));
        screen.reach("Load times of flight…");
        screen.click("Load times of flight…");
        screen.settle();
        screen.enter("angle of the bank", "90");
        screen.reach("Choose the times…");
        screen.click("Choose the times…");
        screen.until("refusal", |s| s.sees("type the difC first: µs/Å"));
        screen.enter("difC of the bank", "5000");
        screen.enter("range of new data", "11000 to 20000");
        screen.reach("pulse of the bank");
        screen.click("pulse of the bank");
        screen.click("Ikeda and Carpenter");
        screen.reach("Choose the times…");
        screen.settle();
        screen.picture("times-load");
        screen.pick(&folder.join("times.gss"));
        screen.click("Choose the times…");
        screen.until("refusal", |s| s.sees("fullprof:14,2"));
        screen.enter("layout of new data", "fullprof:14,2");
        screen.reach("Choose the times…");
        screen.settle();
        screen.picture("bank-load");
        screen.pick(&folder.join("times.gss"));
        screen.click("Choose the times…");
        screen.until("times", |s| {
            let experiment = &s.session().view().snapshot.experiment;
            TimeOfFlight::of(&experiment.patterns[0].setup).is_some()
        });
        screen.settle();
        let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
        let setup = &snapshot.experiment.patterns[0].setup;
        let wanted = TimeOfFlight::new(90.0, 5000.0, PulseShape::IkedaCarpenter);
        assert_eq!(TimeOfFlight::of(setup), Some(wanted));
        let data = &setup.data.two_theta;
        assert!(data[0] >= 11_000.0 && data[data.len() - 1] <= 20_000.0);
        assert!(setup.data.intensity.iter().all(|y| (y - 7.0).abs() < 1e-9));
        of_times(&screen);
        assert!(!screen.sees("Load times of flight…"));
        let list = "absorption pattern: correction 1/time_of_flight/absorption kind";
        screen.reach(list);
        screen.click(list);
        screen.click("cylinder");
        let field = "and per Å \
                     pattern: correction 1/time_of_flight/absorption/cylinder/per_angstrom";
        screen.until("absorption", |s| s.sees(field));
        screen.settle();
        screen.enter(field, "0.16");
        let per_angstrom = |s: &Screen| {
            let snapshot = &s.session().view().snapshot;
            let bank = TimeOfFlight::of(&snapshot.experiment.patterns[0].setup)?;
            match bank.absorption? {
                BeamAbsorption::Cylinder { per_angstrom, .. } => Some(per_angstrom),
                _ => None,
            }
        };
        screen.until("0.16", |s| per_angstrom(s) == Some(0.16));
        screen.settle();
        screen.picture("times-absorption");
        screen.click("6 Widths");
        screen.reach("Res of the resolution file");
        screen.enter("Res of the resolution file", "5");
        screen.reach("Load resolution file…");
        screen.pick(&folder.join("flight.irf"));
        screen.click("Load resolution file…");
        screen.until("resolution file", |s| {
            let terms = &s.session().view().snapshot.experiment.patterns[0]
                .setup
                .terms;
            let mut specs = terms.iter().filter_map(|term| term.spec());
            specs.any(|spec| matches!(spec, TermSpec::ResolutionFile { res: 5, .. }))
        });
        screen.settle();
        of_times(&screen);
        screen.reach("Take its calibration");
        screen.picture("times-widths");
        screen.click("Take its calibration");
        screen.until("calibration", |s| {
            let snapshot = &s.session().view().snapshot;
            offered(snapshot, &snapshot.experiment.patterns[0].name).is_none()
        });
        screen.click("1 Data");
        let own = |s: &Screen| {
            let params = &s.session().view().snapshot.params;
            ["sigma1", "alpha0", "muR"].map(|name| {
                (params.keys()).any(|own| !own.starts_with("pattern/") && own.ends_with(name))
            })
        };
        assert_eq!(own(&screen), [false; 3]);
        let phase = &screen.session().view().snapshot.experiment.patterns[0]
            .setup
            .phases[0];
        let widths = format!("widths pattern/{}: widths", phase.name);
        screen.reach(&widths);
        screen.click(&widths);
        screen.click("own ones, added to those");
        screen.until("own widths", |s| own(s) == [true; 3]);
        screen.settle();
        screen.reach("Load data…");
        screen.picture("times-loaded");
        screen.drawer("History");
        assert!(screen.sees("times of flight of pattern from "));
    }
}
