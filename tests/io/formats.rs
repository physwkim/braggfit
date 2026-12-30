//! One made-up scan in the layout of each diffractometer and program.

use std::fmt::Write as _;

use braggfit::io::{Measurement, Pattern};

const COUNT: usize = 20;

fn made() -> (Vec<f64>, Vec<f64>) {
    let angles = (0..COUNT).map(|i| 20.0 + 0.05 * i as f64);
    let counts = (0..COUNT).map(|i| 100.0 + (i * i) as f64);
    (angles.collect(), counts.collect())
}

fn lines(point: impl Fn(f64, f64) -> String) -> String {
    let (x, y) = made();
    let lines: Vec<String> = x.iter().zip(&y).map(|(x, y)| point(*x, *y)).collect();
    lines.join("\n") + "\n"
}

fn is_made(text: &str) -> Measurement {
    let read = Measurement::parse(text).unwrap_or_else(|error| panic!("{error}: {text}"));
    let (x, y) = made();
    assert_eq!(read.pattern.intensity, y, "{text}");
    for (found, expected) in read.pattern.two_theta.iter().zip(&x) {
        assert!((found - expected).abs() < 1.0e-9, "{text}");
    }
    read
}

fn refused(text: &str) -> String {
    Pattern::parse(text).unwrap_err().to_string()
}

#[test]
fn titles_and_separators_of_columns() {
    let plain = lines(|x, y| format!("{x} {y}"));
    for text in [
        format!("! a comment\n{plain}"),
        format!("GENERAL\n{COUNT}\n{plain}"),
        format!("IGOR\nWAVES/O tth, yobs\nBEGIN\n{plain}END\n"),
        format!("made up\n2-Theta Angle (Degrees)\nIntensity\n     {COUNT}\n{plain}"),
        "Angle,Intensity\n".to_owned() + &lines(|x, y| format!("{x},{y}")),
        lines(|x, y| format!("{x};{y}")),
        lines(|x, y| format!("{x};{y}").replace('.', ",")),
    ] {
        is_made(&text);
    }
    let read = is_made(&format!("a title\nanother\n{plain}"));
    assert_eq!(read.remarks, ["lines of titles before the numbers: 2"]);
    let short = refused(&format!("a\nb\nc\n{}\n{plain}", COUNT + 1));
    assert!(short.starts_with("line 4:"), "{short}");
    assert!(refused(&format!("{plain}21 x\n")).contains("not a number"));
    assert!(refused("only\nwords\n").starts_with("line 1:"));
}

#[test]
fn steps_and_counts_alone() {
    let (_, y) = made();
    let mut text = String::from("# made up\n20.0 0.05 20.95 a title\n");
    for ten in y.chunks(7) {
        let ten: Vec<String> = ten.iter().map(f64::to_string).collect();
        writeln!(text, "{}", ten.join("  ")).unwrap();
    }
    is_made(&text);
    let one_too_many = text.clone() + "5\n";
    assert!(Pattern::parse(&one_too_many).is_err());
    let with_sigma = lines(|x, y| format!("{x} {y} {}", y.sqrt()));
    assert!(is_made(&with_sigma).pattern.sigma.is_some());
}

#[test]
fn files_of_diffractometers() {
    let (_, y) = made();
    let counts: Vec<String> = y.iter().map(f64::to_string).collect();
    is_made(&format!(
        "SIETRONICS XRD SCAN\n20.00\n20.95\n0.05\nCu\n1.54056\n1-1-2000\n1.0\nmade up\nSCANDATA\n{}\n",
        counts.join("\n")
    ));
    is_made(&format!(
        "Title1,made up,/\nDataAngleRange,20.0,20.95,/\nScanStepSize,0.05,/\nRawScan\n{}/\n",
        counts.join(", ")
    ));
    is_made(&format!(
        "[Measurement conditions]\n[Scan points]\nAngle,Intensity\n{}",
        lines(|x, y| format!("{x},{y}"))
    ));

    let ras = |factor: f64, unit: &str| {
        let points = lines(|x, y| format!("{x:.4} {} {factor:.4}", y / factor));
        format!(
            "*RAS_DATA_START\n*RAS_HEADER_START\n*MEAS_SCAN_UNIT_Y \"{unit}\"\n*RAS_HEADER_END\n\
             *RAS_INT_START\n{points}*RAS_INT_END\n*RAS_DATA_END\n"
        )
    };
    assert!(is_made(&ras(1.0, "counts")).remarks.is_empty());
    let attenuated = is_made(&ras(4.0, "cps"));
    assert_eq!(attenuated.remarks.len(), 2);
    // 100 is 25 counts behind an attenuator of 4.
    assert_eq!(attenuated.pattern.sigma.unwrap()[0], 20.0);
    let cut = ras(1.0, "counts").replace("*RAS_INT_END\n*RAS_DATA_END\n", "");
    assert!(refused(&cut).contains("cut off"));
}

fn xrdml(scans: &[(f64, f64, &str, Option<f64>)]) -> String {
    let scans: String = (scans.iter())
        .map(|(first, last, counts, time)| {
            let time = time.map_or(String::new(), |time| {
                format!("<commonCountingTime unit=\"seconds\">{time}</commonCountingTime>")
            });
            format!(
                "<scan><dataPoints><positions axis=\"2Theta\" unit=\"deg\"><startPosition>{first}\
                 </startPosition><endPosition>{last}</endPosition></positions>{time}\
                 <intensities unit=\"counts\">{counts}</intensities></dataPoints></scan>"
            )
        })
        .collect();
    format!(
        "<?xml version=\"1.0\"?>\n<xrdMeasurements><xrdMeasurement>{scans}</xrdMeasurement>\
         </xrdMeasurements>\n"
    )
}

#[test]
fn scans_over_different_angles_are_put_together_by_their_times() {
    let text = xrdml(&[
        (10.0, 11.0, "100 100 100", Some(1.0)),
        (11.0, 12.0, "300 300 300", Some(3.0)),
    ]);
    let read = Measurement::parse(&text).unwrap();
    assert_eq!(read.pattern.two_theta, [10.0, 10.5, 11.0, 11.5, 12.0]);
    // The mean time of the six points is 2 s, and the rate is 100 counts a second everywhere.
    for y in read.pattern.intensity {
        assert!((y - 200.0).abs() < 1.0e-9);
    }
    let sigma = read.pattern.sigma.unwrap();
    assert!((sigma[2] - 400.0_f64.sqrt() / 2.0).abs() < 1.0e-9);
    let timeless = xrdml(&[
        (10.0, 11.0, "1 1 1", None),
        (11.0, 12.0, "3 3 3", Some(3.0)),
    ]);
    assert!(refused(&timeless).contains("counting time"));
}

#[test]
fn the_profile_of_a_cif() {
    let names = "data_made\n_cell_length_a 4\nloop_\n_pd_meas_2theta_scan\n_pd_meas_counts_total\n";
    let read = is_made(&(names.to_owned() + &lines(|x, y| format!("{x} {y}"))));
    assert_eq!(read.pattern.sigma, None);

    let stepped = "data_made\n_pd_proc_2theta_range_min 20.0\n_pd_proc_2theta_range_max 20.95\n\
                   _pd_proc_2theta_range_inc 0.05\nloop_\n_pd_proc_intensity_total\n\
                   _pd_proc_ls_weight\n_pd_calc_intensity_total\n";
    let read = is_made(&(stepped.to_owned() + &lines(|_, y| format!("{y} 0.25 7"))));
    assert_eq!(read.pattern.sigma.unwrap(), [2.0; COUNT]);
    let read = is_made(&(stepped.to_owned() + &lines(|_, y| format!("{y}(3) 0.25 7"))));
    assert_eq!(read.pattern.sigma.unwrap(), [3.0; COUNT]);

    let without = stepped.replace("_pd_proc_2theta_range_inc 0.05\n", "");
    assert!(refused(&(without + "1 1 1\n")).contains("neither angles"));
    let hole = stepped.to_owned() + "5 1 1\nx 1 1\n";
    assert!(refused(&hole).contains("point 2"));
    assert!(refused("data_made\n_cell_length_a 4\n").contains("structure"));
}
