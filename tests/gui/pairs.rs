//! G(r) in place of a pattern.

use std::sync::Arc;

use braggfit::engine::{Molecule, PairDistribution, Radiation, Sheet, Sphere, State};
use egui::{Key, Modifiers};

use crate::common::{folder, input, project, save};
use crate::screen::{SIZES, Screen};

/// Nothing on the screen speaks of what only reflections have.
#[track_caller]
fn of_distances(screen: &Screen) {
    for text in ["°", "2θ", "µs", "keV"] {
        assert!(!screen.sees(text), "{text}");
    }
}

#[test]
fn g_of_r_is_loaded_and_refined() {
    let folder = folder("pairs");
    let path = folder.join("angles.json");
    save(&project(1500), &path);
    // A curve below zero in part, as G(r) is.
    let points = (0..500).map(|i| {
        let r = 1.5 + 0.02 * f64::from(i);
        format!("{r:.2} {:.5}\n", (3.0 * r).sin() * (-0.1 * r).exp())
    });
    std::fs::write(folder.join("made.gr"), points.collect::<String>()).unwrap();
    for size in SIZES {
        let mut screen = Screen::opened("pairs", &path, size);
        screen.click("1 Data");
        screen.reach("Load G(r)…");
        screen.click("Load G(r)…");
        screen.settle();
        screen.enter("Qmax of G(r)", "25");
        screen.enter("diameters of G(r)", "other: 40");
        screen.reach("Choose the G(r)…");
        screen.click("Choose the G(r)…");
        screen.until("refusal", |s| s.sees("diameters: no phase is named other"));
        screen.enter("diameters of G(r)", "g: 40 of degree 4");
        screen.enter("molecules of G(r)", "g: all");
        screen.enter("thicknesses of G(r)", "g: thin");
        screen.reach("Choose the G(r)…");
        screen.click("Choose the G(r)…");
        screen.until("refusal", |s| s.sees("thicknesses: "));
        let (diameters, thicknesses) = match size {
            size if size == SIZES[0] => ("g: 40 of degree 4", ""),
            _ => ("", "g: 20"),
        };
        screen.enter("diameters of G(r)", diameters);
        screen.enter("thicknesses of G(r)", thicknesses);
        screen.click("widths of near pairs times 1 − exp(−s r), not a ratio");
        screen.enter("range of new data", "2 to 10");
        screen.reach("Choose the G(r)…");
        screen.settle();
        screen.picture("pairs-load");
        screen.pick(&folder.join("made.gr"));
        screen.click("Choose the G(r)…");
        let pairs = |s: &Screen| {
            let snapshot = &s.session().view().snapshot;
            PairDistribution::of(&snapshot.experiment.patterns[0].setup)
        };
        screen.until("G(r)", |s| pairs(s).is_some());
        screen.settle();
        let wanted = PairDistribution {
            qmax: Some(25.0),
            within: 0.0,
            molecules: vec![Molecule {
                phase: 0,
                atoms: Vec::new(),
            }],
            exponential: true,
            spheres: match thicknesses {
                "" => vec![Sphere {
                    phase: 0,
                    diameter: 40.0,
                    degree: Some(4),
                }],
                _ => Vec::new(),
            },
            sheets: match thicknesses {
                "" => Vec::new(),
                _ => vec![Sheet {
                    phase: 0,
                    thickness: 20.0,
                }],
            },
        };
        assert_eq!(pairs(&screen), Some(wanted));
        let snapshot = Arc::clone(&screen.session().view().snapshot);
        let data = &snapshot.experiment.patterns[0].setup.data.two_theta;
        assert_eq!([data[0], data[data.len() - 1]], [2.0, 10.0]);
        of_distances(&screen);
        for gone in ["wavelengths", "polarization", "bin width", "Load G(r)…"] {
            assert!(!screen.sees(gone), "{gone}");
        }
        screen.picture("pairs-data");
        let listed = folder.join("pairs.txt");
        let _ = std::fs::remove_file(&listed);
        screen.pick(&listed);
        screen.click("Export");
        screen.settle();
        assert!(
            !screen.sees("Reflections of pattern"),
            "a G(r) has no reflections"
        );
        screen.take("Pairs of pattern…");
        screen.until("pairs", |s| s.sees(" pairs up to 10 Å"));
        screen.enter("reach of the pairs", "4.5");
        screen.until("nearer pairs", |s| s.sees(" pairs up to 4.5 Å"));
        of_distances(&screen);
        screen.picture("pairs-listed");
        screen.click("Write the pairs…");
        screen.until("pairs", |s| s.sees("pairs.txt"));
        let text = std::fs::read_to_string(&listed).unwrap();
        assert!(text.starts_with("# pattern, up to 4.5 Å\n"), "{text:.200}");
        screen.enter("reach of the pairs", "far");
        assert!(screen.sees("“far” is no distance in Å"));
        screen.enter("reach of the pairs", "");
        screen
            .harness
            .hover_at(egui::pos2(size[0] * 0.3, size[1] * 0.4));
        screen.harness.run_steps(4);
        let readout = screen.harness.state().plot.readout.clone();
        assert!(
            readout.starts_with("r ") && !readout.contains(" d "),
            "{readout}"
        );

        assert!(matches!(
            screen.session().view().snapshot.params["g/scale"].state,
            State::Free { .. }
        ));
        screen.click("Refine");
        screen.settle();
        screen.drawer("Result");
        screen.until("result", |s| s.sees("Worst regions"));
        screen.settle();
        of_distances(&screen);
        screen.picture("pairs-result");
    }
}

#[test]
fn a_new_refinement_starts_from_g_of_r() {
    let folder = folder("pairs-new-files");
    input(&folder);
    let points = (0..500).map(|i| {
        let r = 1.5 + 0.02 * f64::from(i);
        format!("{r:.2} {:.5}\n", (3.0 * r).sin() * (-0.1 * r).exp())
    });
    let points: String = points.collect();
    let settings = "[DEFAULT]\nmode = neutron\nqmax = 21.5\n#### start data\n";
    std::fs::write(folder.join("told.gr"), format!("{settings}{points}")).unwrap();
    std::fs::write(folder.join("made.gr"), points).unwrap();
    let mut screen = Screen::new("pairs-new", None);
    let keys = &mut screen.harness;
    keys.key_press_modifiers(Modifiers::COMMAND, Key::N);
    screen.until("form", |s| s.sees("New refinement"));
    screen.pick(&folder.join("made.gr"));
    screen.click("Choose data files…");
    screen.until("data", |s| {
        s.sees("G(r), 500 points, 1.50–11.48 Å, without σ")
    });
    assert!(screen.sees("Missing: a structure, radiation"));
    for gone in ["Wavelength (Å)", "Sampling: one point is", "Weights"] {
        assert!(!screen.sees(gone), "{gone}");
    }
    screen.click("Remove made.gr");
    screen.settle();
    screen.pick(&folder.join("told.gr"));
    screen.click("Choose data files…");
    screen.until("what the file says", |s| s.sees("Missing: a structure"));
    screen.pick(&folder.join("g.cif"));
    screen.click("Choose CIF files…");
    screen.until("structure", |s| s.sees("Remove g.cif"));
    screen.typed("Last distance", "9");
    screen.settle();
    screen.picture("pairs-new");
    screen.click("Create");
    screen.until("made", |s| {
        !s.session().view().snapshot.experiment.patterns.is_empty() && !s.sees("New refinement")
    });
    let setup = &screen.session().view().snapshot.experiment.patterns[0].setup;
    assert_eq!(
        PairDistribution::of(setup).and_then(|own| own.qmax),
        Some(21.5)
    );
    assert_eq!(setup.radiation, Radiation::Neutron);
    assert_eq!(setup.data.two_theta.last(), Some(&9.0));
}
