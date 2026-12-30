//! The coefficients here are made up or follow from a wave function; none is of a real ion.

use braggfit::magnetic::{Error, FormFactor, RadialIntegral, Table};
use std::f64::consts::PI;

const LINES: &str = "\
# ion n A a B b C c D
Xx2+ 0  0.5 20.0  0.3 8.0  0.25 2.0  -0.05
Xx2+ 2  1.5 18.0  1.0 6.0  0.5 2.0  0.01   # with a comment

Xx 0  1 1 0 0 0 0 0
";

fn spherical_bessel(order: u8, x: f64) -> f64 {
    let zeroth = x.sin() / x;
    if order == 0 {
        zeroth
    } else {
        (3.0 / (x * x) - 1.0) * zeroth - 3.0 * x.cos() / (x * x)
    }
}

/// ⟨jₙ⟩ of the normalised density r²ᵖ·exp(−r²/b²), by Simpson's rule.
fn by_quadrature(order: u8, power: i32, b: f64, s: f64) -> f64 {
    let steps = 4000;
    let step = 12.0 * b / f64::from(steps);
    let [mut top, mut bottom] = [0.0; 2];
    for i in 1..steps {
        let r = f64::from(i) * step;
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        let density = weight * r.powi(2 * power) * (-(r / b).powi(2)).exp();
        top += density * spherical_bessel(order, 4.0 * PI * s * r);
        bottom += density;
    }
    top / bottom
}

/// For r²·exp(−r²/b²), ⟨j₀⟩ = exp(−κ²b²/4); for r⁴·exp(−r²/b²), ⟨j₂⟩ = (κ²b²/6)·exp(−κ²b²/4),
/// with κ = 4πs. Both have the form of the tables.
#[test]
fn gaussian_shells_agree_with_their_integrals() {
    let b: f64 = 0.4;
    let width = 4.0 * (PI * b).powi(2);
    let shell = |order, amplitude| RadialIntegral {
        order,
        gaussians: [[amplitude, width], [0.0; 2], [0.0; 2]],
        constant: 0.0,
    };
    let j0 = FormFactor::Integrals(vec![(1.0, shell(0, 1.0))]);
    let j2 = FormFactor::Integrals(vec![(1.0, shell(2, 2.0 / 3.0 * width))]);
    for s in [0.05, 0.2, 0.4, 0.7] {
        assert!((j0.at(s * s).0 - by_quadrature(0, 1, b, s)).abs() < 1.0e-9);
        assert!((j2.at(s * s).0 - by_quadrature(2, 2, b, s)).abs() < 1.0e-9);
    }
}

#[test]
fn slopes_agree_with_differences() {
    let table = Table::parse(LINES).unwrap();
    let j0 = table.integral("Xx2+", 0).unwrap();
    let j2 = table.integral("Xx2+", 2).unwrap();
    let factor = FormFactor::dipole(j0, j2, 0.4);
    for square in [0.01_f64, 0.1, 0.4] {
        let step = 1.0e-5 * square;
        let slope = (factor.at(square + step).0 - factor.at(square - step).0) / (2.0 * step);
        let (value, exact) = factor.at(square);
        assert!((slope - exact).abs() < 1.0e-6 * exact.abs());
        let expected = |a: [f64; 7]| {
            let e = |w: f64| (-w * square).exp();
            a[0] * e(a[1]) + a[2] * e(a[3]) + a[4] * e(a[5]) + a[6]
        };
        let zeroth = expected([0.5, 20.0, 0.3, 8.0, 0.25, 2.0, -0.05]);
        let second = expected([1.5, 18.0, 1.0, 6.0, 0.5, 2.0, 0.01]) * square;
        assert!((value - zeroth - 0.4 * second).abs() < 1.0e-14);
    }
}

#[test]
fn both_formats_give_the_same() {
    let json = r#"{"Xx2+": {"j0": [0.5, 20.0, 0.3, 8.0, 0.25, 2.0, -0.05, 0.9],
                            "j2": [1.5, 18.0, 1.0, 6.0, 0.5, 2.0, 0.01, 0.9]},
                   "Xx": {"j0": [1, 1, 0, 0, 0, 0, 0]}}"#;
    let table = Table::parse(LINES).unwrap();
    assert_eq!(table, Table::parse(json).unwrap());
    for name in ["Xx+2", "XX2", "xx2+"] {
        assert_eq!(table.integral(name, 0), table.integral("Xx2+", 0), "{name}");
    }
    assert_ne!(table.integral("Xx", 0), table.integral("Xx2+", 0));
}

#[test]
fn a_missing_ion_is_an_error_that_says_what_to_do() {
    let table = Table::parse(LINES).unwrap();
    for (ion, order) in [
        ("Xx3+", 0),
        ("Xx", 2),
        ("Yy2+", 0),
        ("Xx2+", 4),
        ("", 0),
        ("Xx2-", 0),
    ] {
        let error = table.integral(ion, order).unwrap_err();
        assert_eq!(
            error,
            Error::MissingIntegral {
                ion: ion.to_owned(),
                order
            }
        );
        let text = error.to_string();
        assert!(text.contains("scripts/fetch-magnetic-form-factors.sh"));
        assert!(text.contains("A a B b C c D"));
    }
    assert!(Table::default().integral("Xx2+", 0).is_err());
}

#[test]
fn a_damaged_table_names_the_place() {
    let place = |text: &str| match Table::parse(text) {
        Err(Error::Table(place)) => place,
        other => panic!("{text}: {other:?}"),
    };
    let good = "Xx 0 1 1 0 0 0 0 0\n";
    for bad in [
        "Xx 0 1 1 0 0 0 0",
        "Xx 0 1 1 0 0 0 0 0 0",
        "Xx 1 1 1 0 0 0 0 0",
        "Yy 0 1 1 0 0 nan 0 0",
        "Yy 0 1 1 0 0 a 0 0",
        "Xx 0 1 1 0 0 0 0 0",
        "2+ 0 1 1 0 0 0 0 0",
        "Yy",
    ] {
        assert_eq!(place(&format!("{good}{bad}")), "line 2", "{bad}");
    }
    assert_eq!(place(r#"{"Xx": {"j0": [1, 2]}}"#), "j0 of Xx");
    assert_eq!(
        place(r#"{"Xx": {"k0": [1, 2, 3, 4, 5, 6, 7, 8]}}"#),
        "k0 of Xx"
    );
    assert!(place("{").contains("line 1"));
}
