use braggfit::pcr::Data;

fn scan(first: f64, last: f64, counts: &str) -> String {
    format!(
        "<scan>\n<dataPoints>\n\
         <positions axis=\"Omega\"><startPosition>1</startPosition><endPosition>2</endPosition>\
         </positions>\n\
         <positions axis=\"2Theta\" unit=\"deg\"><startPosition>{first}</startPosition>\
         <endPosition>{last}</endPosition></positions>\n\
         <commonCountingTime unit=\"seconds\">2</commonCountingTime>\n\
         <intensities unit=\"counts\">{counts}</intensities>\n</dataPoints>\n</scan>\n"
    )
}

fn file(scans: &[String]) -> String {
    format!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n\
         <xrdMeasurements xmlns=\"http://www.xrdml.com/XRDMeasurement/1.3\">\n\
         <xrdMeasurement>\n{}</xrdMeasurement>\n</xrdMeasurements>\n",
        scans.concat()
    )
}

fn refused(text: &str) -> String {
    Data::parse(text, 13).unwrap_err().to_string()
}

#[test]
fn the_scans_of_a_measurement_are_added_up() {
    let one = scan(10.0, 11.0, "4 6 8");
    let data = Data::parse(&file(std::slice::from_ref(&one)), 13).unwrap();
    assert_eq!(data.two_theta, [10.0, 10.5, 11.0]);
    assert_eq!(data.intensity, [4.0, 6.0, 8.0]);
    assert!(data.sigma.is_none() && data.remarks.is_empty());

    let data = Data::parse(&file(&[one.clone(), scan(10.0, 11.0, "1 2 3")]), 13).unwrap();
    assert_eq!(data.intensity, [5.0, 8.0, 11.0]);
    assert_eq!(data.remarks, ["the sum of 2 scans"]);

    for other in [scan(10.5, 11.5, "1 2 3"), scan(10.0, 11.0, "1 2")] {
        let text = file(&[one.clone(), other]);
        let data = Data::parse(&text, 13).unwrap();
        assert!(data.remarks[0].contains("mean counting time"));
        let time = "<commonCountingTime unit=\"seconds\">2</commonCountingTime>";
        let reason = refused(&text.replace(time, ""));
        assert!(reason.contains("other angles"), "{reason}");
    }
}

#[test]
fn angles_may_stand_one_by_one() {
    let text = file(&[scan(10.0, 11.0, "4 6 8")]).replace(
        "<startPosition>10</startPosition><endPosition>11</endPosition>",
        "<listPositions>10 10.1 11</listPositions>",
    );
    let data = Data::parse(&text, 13).unwrap();
    assert_eq!(data.two_theta, [10.0, 10.1, 11.0]);
    let reason = refused(&text.replace("10 10.1 11<", "10 11<"));
    assert!(reason.contains("3 for 2 angles"), "{reason}");
}

#[test]
fn what_is_not_counts_is_refused() {
    let text = file(&[scan(10.0, 11.0, "4 6 8")]);
    let reason = refused(&text.replace("unit=\"counts\"", "unit=\"cps\""));
    assert!(reason.contains("in cps"), "{reason}");
    assert!(refused(&text.replace("4 6 8", "4 x 8")).contains("\"x\""));
    assert!(refused(&text.replace("</scan>", "")).contains("XML"));
    assert!(refused("nothing\n").contains("neither"));
}

#[test]
fn the_older_text_files_are_read() {
    let udf = "SampleIdent,Made up,/\nDataAngleRange, 20.0, 20.3,/\nScanStepSize, 0.1,/\n\
               RawScan\n     100,     101,     102,\n     103/\n";
    let data = Data::parse(udf, 13).unwrap();
    assert_eq!(data.intensity, [100.0, 101.0, 102.0, 103.0]);
    assert!((data.two_theta[3] - 20.3).abs() < 1.0e-9);

    let csv = "[Measurement conditions]\nAnode material,Cu\n[Scan points]\nAngle,Intensity\n\
               20.0,100\n20.1,101\n";
    let data = Data::parse(csv, 13).unwrap();
    assert_eq!(data.two_theta, [20.0, 20.1]);
    assert_eq!(data.intensity, [100.0, 101.0]);
    assert!(refused(&csv.replace("20.1,", "19.9,")).contains("rise"));
}
