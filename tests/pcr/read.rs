use braggfit::pcr::{Background, Layout, Pcr};

const SINGLE: &str = include_str!("data/two-phases.pcr");
const MULTI: &str = include_str!("data/two-patterns.pcr");

fn read(text: &str) -> Pcr {
    let reading = Pcr::parse(text).unwrap();
    assert!(reading.remarks.is_empty(), "{:?}", reading.remarks);
    reading.pcr
}

/// `text` with the only occurrence of `old` changed.
fn with(text: &str, old: &str, new: &str) -> String {
    assert_eq!(text.matches(old).count(), 1, "{old}");
    text.replace(old, new)
}

fn reason(text: &str) -> String {
    Pcr::parse(text).unwrap_err().to_string()
}

fn line_of(text: &str, part: &str) -> usize {
    1 + text.lines().position(|l| l.contains(part)).unwrap()
}

#[test]
fn printing_loses_nothing() {
    for text in [SINGLE, MULTI] {
        let pcr = read(text);
        assert_eq!(read(&pcr.to_string()), pcr);
    }
}

#[test]
fn single_pattern_with_two_phases() {
    let pcr = read(SINGLE);
    assert_eq!(pcr.layout, Layout::Single);
    let [pattern] = &pcr.patterns[..] else {
        panic!("one pattern")
    };
    assert_eq!(pattern.range.item.max.get(), 100.0);
    assert_eq!(pattern.excluded[0].item.map(|v| v.get()), [30.0, 31.5]);
    assert_eq!(pattern.scattering[0].item.dfpp.get(), 2.245);
    assert_eq!(pattern.shifts.sycos.item.value.get(), -0.03);
    assert!(matches!(&pattern.background, Background::Linear(points) if points.len() == 4));
    let names: Vec<_> = pcr.phases.iter().map(|p| p.name.item.as_str()).collect();
    assert_eq!(names, ["Cubic", "Hexagonal"]);
    assert_eq!(pcr.phases[0].space_group.item, "F m -3 m");
    assert_eq!(pcr.phases[0].atoms.len(), 3);
    assert_eq!(pcr.limits[0].item.parameter, 13);
}

#[test]
fn a_codeword_is_a_number_and_a_multiplier() {
    let pcr = read(SINGLE);
    let occ = pcr.phases[0].atoms[1].site.occ;
    assert_eq!((occ.item.parameter(), occ.item.multiplier()), (5, -1.0));
    let biso = pcr.phases[0].atoms[2].site.biso;
    assert_eq!((biso.item.parameter(), biso.item.multiplier()), (4, 0.5));
    assert!(!pcr.phases[0].atoms[0].site.x.item.is_refined());
    assert_eq!(biso.line, line_of(SINGLE, "40.50") - 1);
}

#[test]
fn phases_contribute_to_the_patterns_that_name_them() {
    let pcr = read(MULTI);
    assert_eq!(pcr.layout, Layout::Multi);
    assert_eq!(pcr.patterns[1].data.as_ref().unwrap().item, "second.dat");
    assert_eq!(pcr.patterns[0].weight.unwrap().item.get(), 0.6);
    let there: Vec<Vec<bool>> = (pcr.phases.iter())
        .map(|p| p.contributions.iter().map(Option::is_some).collect())
        .collect();
    assert_eq!(there, [[true, true], [false, true]]);
    let second = pcr.phases[0].contributions[1].as_ref().unwrap();
    assert_eq!(second.widths.u.item.value.get(), 0.002);
}

#[test]
fn numbers_may_touch_when_the_second_is_negative() {
    let text = with(
        SINGLE,
        "     0.012000    -0.010000     0.009000     0.050000     0.040000     0.000000     0.000000       0\n        71.00         0.00        61.00        81.00         0.00         0.00         0.00\n!     a ",
        "     0.012000-0.010000     0.009000     0.050000     0.040000     0.000000     0.000000       0\n        71.00         0.00        61.00        81.00         0.00         0.00         0.00\n!     a ",
    );
    assert_eq!(read(&text), read(SINGLE));
}

#[test]
fn an_error_names_line_and_item() {
    let text = with(
        SINGLE,
        "5.140000   5.140000   5.140000",
        "5.140000   5.14x000   5.140000",
    );
    let line = line_of(&text, "5.14x");
    assert_eq!(
        reason(&text).split(": ").take(2).collect::<Vec<_>>(),
        [&format!("line {line}"), "b"]
    );
    let text = with(
        SINGLE,
        "F m -3 m                 <--Space group symbol\n",
        "",
    );
    assert!(reason(&text).starts_with("line "));
}

#[test]
fn what_the_reader_cannot_hold_is_refused() {
    let line_4 = "   0   7   2   4   1   1   1   0   0   0   0   0   0   1   0   0   0   0   1";
    let line = line_of(SINGLE, line_4);
    for (index, value, item) in [(14, "5", "Cry"), (15, "3", "Uni"), (0, "9", "Job")] {
        let mut items: Vec<&str> = line_4.split_whitespace().collect();
        items[index] = value;
        let text = with(SINGLE, line_4, &items.join(" "));
        let reason = reason(&text);
        assert!(
            reason.starts_with(&format!("line {line}: {item}")),
            "{reason}"
        );
    }
}

#[test]
fn a_codeword_beyond_any_parameter_is_refused() {
    let text = with(SINGLE, "   161.00     0.00", "   1e308      0.00");
    assert!(reason(&text).contains("no codeword"));
}

#[test]
fn an_older_file_has_no_axial_terms() {
    let text = with(
        SINGLE,
        "  0.90000  0.00000  0.00000  0.00000  0.00000  0.00000  0.02000  0.03000\n   161.00     0.00     0.00     0.00     0.00     0.00     0.00     0.00",
        "  0.90000  0.00000  0.00000  0.00000  0.00000  0.00000\n   161.00     0.00     0.00     0.00     0.00     0.00",
    );
    let pcr = read(&text);
    let axial = |phase: usize| pcr.phases[phase].contributions[0].as_ref().unwrap().axial;
    assert_eq!([axial(0), axial(1)], [true, false]);
    assert_eq!(read(&pcr.to_string()), pcr);
    let text = with(
        &text,
        "  0.90000  0.00000  0.00000  0.00000  0.00000  0.00000\n",
        "  0.90000  0.00000  0.00000  0.00000  0.00000  0.00000 0.02\n",
    );
    assert!(reason(&text).contains("D_L"));
}

/// `SINGLE` with the background `nba` of so many coefficients, the first 1, the second 2, ….
fn with_background(nba: i32, count: usize) -> String {
    let points: String = (SINGLE.lines().skip_while(|l| !l.contains("Background")))
        .skip(1)
        .take(4)
        .map(|l| format!("{l}\n"))
        .collect();
    let text = with(SINGLE, &points, "");
    let text = with(
        &text,
        "   0   7   2   4   1   1   1",
        &format!("   0   7   2   {nba}   1   1   1"),
    );
    let mut lines = String::new();
    for first in (1..=count).step_by(6) {
        for k in first..first + 6 {
            lines += &format!(" {k}.0");
        }
        lines += "\n 0 0 0 0 0 0\n";
    }
    with(&text, "\nCubic\n", &format!("\n{lines}Cubic\n"))
}

#[test]
fn each_kind_of_background_stays_itself() {
    for (nba, count) in [(0, 6), (-3, 12), (-4, 18), (-5, 24)] {
        let pcr = read(&with_background(nba, count));
        let background = &pcr.patterns[0].background;
        let values = match (nba, background) {
            (0 | -3, Background::Polynomial(values))
            | (-4, Background::Cosine(values))
            | (-5, Background::Chebyshev(values)) => values,
            _ => panic!("Nba = {nba} is read as {background:?}"),
        };
        let values: Vec<f64> = values.iter().map(|v| v.item.value.get()).collect();
        let expected: Vec<f64> = (1..=count).map(|k| k as f64).collect();
        assert_eq!(values, expected);
        assert_eq!(background.nba(), nba);
        assert_eq!(read(&pcr.to_string()), pcr);
    }
}

#[test]
fn missing_codewords_are_zero() {
    let codes = "  141.00000  141.00000  151.00000    0.00000    0.00000  141.00000";
    let short = with(SINGLE, codes, " 141.0 141.0 151.0");
    let reading = Pcr::parse(&short).unwrap();
    let zeros = read(&with(SINGLE, codes, " 141.0 141.0 151.0 0 0 0"));
    assert_eq!(reading.pcr, zeros);
    let [remark] = &reading.remarks[..] else {
        panic!("{:?}", reading.remarks)
    };
    assert_eq!(remark.line, line_of(&short, " 141.0 141.0 151.0"));
    assert_eq!(remark.reason, "3 where 6 belong; the rest are 0");

    let values = "   3.250000   3.250000   5.207000  90.000000  90.000000 120.000000";
    let missing = with(SINGLE, values, "   3.250000   3.250000   5.207000");
    assert!(reason(&missing).contains("3 items where 6 belong"));
}

#[test]
fn a_short_line_after_a_gap_or_with_a_remark_is_refused() {
    let codes = "  141.00000  141.00000  151.00000    0.00000    0.00000  141.00000";
    for text in [
        " 141.0 141.0 ! a and b",
        " 141.0 141.0 a b",
        "\n 141.0 141.0",
        "! codes\n 141.0",
    ] {
        let text = with(SINGLE, codes, text);
        assert!(Pcr::parse(&text).is_err(), "{text}");
    }
}

#[test]
fn numbers_beyond_the_last_item_are_told_unless_zero() {
    let codes = "  141.00000  141.00000  151.00000    0.00000    0.00000  141.00000";
    let remarks = |more: &str| {
        let text = with(SINGLE, codes, &format!("{codes}{more}"));
        Pcr::parse(&text).unwrap().remarks
    };
    assert!(remarks("  0.0  0.00").is_empty());
    let [remark] = &remarks("  0.0  7.5")[..] else {
        panic!("one remark")
    };
    assert_eq!(remark.reason, "0.0 7.5 is left out: the line has 6 items");
}

#[test]
fn each_pattern_names_its_points_after_its_own_line() {
    let line = "   0   0   0   0   0   0   1   0   0   0   0\n";
    let named = "  -2   0   0   0   0   0   1   0   0   0   0\nsecond.spr\n";
    let pcr = Pcr::parse(&with(MULTI, line, named)).unwrap().pcr;
    let points = |pcr: &Pcr| {
        let of = |p: &braggfit::pcr::Pattern| p.points.as_ref().map(|name| name.item.clone());
        pcr.patterns.iter().map(of).collect::<Vec<_>>()
    };
    assert_eq!(points(&pcr), [None, Some("second.spr".to_owned())]);

    let first = "   0   0   0   0   0   0   1  10   0   0   0\n";
    let both = with(
        &with(MULTI, line, named),
        first,
        &named.replace("second", "first"),
    );
    let pcr = Pcr::parse(&both).unwrap().pcr;
    let again = Pcr::parse(&pcr.to_string()).unwrap().pcr;
    let expected = ["first.spr", "second.spr"].map(|name| Some(name.to_owned()));
    assert_eq!(points(&again), expected);
}
