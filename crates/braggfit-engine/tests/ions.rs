#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::sync::Arc;

use braggfit_engine::*;
use braggfit_io::Pattern;

const A: f64 = 4.2;

/// a₁ b₁ … a₅ b₅ c of Waasmaier & Kirfel, Acta Cryst. A51 (1995) 416.
type Coefficients = ([[f64; 2]; 5], f64);

const TI4: Coefficients = (
    [
        [45.355537, 9.252186],
        [7.092900, 0.523046],
        [7.483858, 13.082852],
        [-43.498817, 10.193876],
        [1.678915, 0.023064],
    ],
    -0.110628,
);
const O2: Coefficients = (
    [
        [3.990247, 16.639956],
        [2.300563, 5.636819],
        [0.607200, 0.108493],
        [1.907882, 47.299709],
        [1.167080, 0.379984],
    ],
    0.025429,
);
const TI: Coefficients = (
    [
        [9.818524, 8.001879],
        [1.522646, 0.029763],
        [1.703101, 39.885422],
        [1.768774, 120.157997],
        [7.082555, 0.532405],
    ],
    0.102473,
);
const O: Coefficients = (
    [
        [2.960427, 14.182259],
        [2.508818, 5.936858],
        [0.637853, 0.112726],
        [0.722838, 34.958481],
        [1.142756, 0.390240],
    ],
    0.027014,
);

fn form((gaussians, constant): Coefficients, hkl_squared: f64) -> f64 {
    let s2 = hkl_squared / (4.0 * A * A);
    let part = gaussians.iter().map(|[a, b]| a * (-b * s2).exp());
    constant + part.sum::<f64>()
}

/// Heights of 111, where the two atoms subtract, and of 200, where they add.
fn heights(titanium: &str, oxygen: &str, radiation: Radiation) -> ([f64; 2], Vec<String>) {
    let cif = include_str!("data/oxide.cif")
        .replace("TI", titanium)
        .replace("OXYGEN", oxygen);
    let file = scratch::folder().join(format!("{titanium}{oxygen}-{radiation:?}.cif"));
    std::fs::write(&file, cif).unwrap();
    let mut phase = Phase::from_cif("p", &file).unwrap();
    phase.anomalous = Anomalous::default();
    let two_theta = [3.0f64, 4.0]
        .map(|n| 2.0 * (n.sqrt() / (2.0 * A)).asin().to_degrees())
        .to_vec();
    let setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; 2],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Unit),
        lines: vec![Line::sharp(1.0)],
        radiation,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: Vec::new(),
    };
    let mut params = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("p/scale", 1.0),
        ("p/Ti1/uiso", 0.0),
        ("p/O1/uiso", 0.0),
        ("pattern/background/0", 0.0),
        ("pattern/U", 0.0),
        ("pattern/V", 0.0),
        ("pattern/W", 1.0e-4),
        ("pattern/X", 0.0),
        ("pattern/Y", 0.0),
    ] {
        params.get_mut(name).unwrap().value = value;
    }
    let result = calculate(&setup, &params).unwrap();
    (result.calculated.try_into().unwrap(), result.warnings)
}

const XRAY: Radiation = Radiation::XRay { polarization: 0.5 };

/// Everything but |F|² is the same for both, so that their ratio is that of the form factors.
#[test]
fn a_type_symbol_with_a_charge_takes_the_form_factor_of_the_ion() {
    let (ions, warnings) = heights("Ti4+", "O2-", XRAY);
    assert!(warnings.is_empty(), "{warnings:?}");
    let (atoms, _) = heights("Ti", "O", XRAY);
    for (i, (squared, sign)) in [(3.0, -1.0), (4.0, 1.0)].into_iter().enumerate() {
        let amplitude = |ti, o| form(ti, squared) + sign * form(o, squared);
        let expected = (amplitude(TI4, O2) / amplitude(TI, O)).powi(2);
        let found = ions[i] / atoms[i];
        assert!(
            (found / expected - 1.0).abs() < 1.0e-9,
            "{found} is not {expected}"
        );
        assert!((expected - 1.0).abs() > 0.01);
    }
}

#[test]
fn an_ion_the_table_lacks_is_a_neutral_atom_with_a_warning() {
    let (ions, warnings) = heights("Ti1+", "O2-", XRAY);
    assert_eq!(ions, heights("Ti", "O2-", XRAY).0);
    assert_eq!(
        warnings,
        ["p/Ti1: the table has no X-ray form factor for Ti1+; that of neutral Ti is used"]
    );
}

#[test]
fn neutrons_do_not_see_the_charge() {
    let ions = heights("Ti1+", "O2-", Radiation::Neutron);
    assert_eq!(ions, heights("Ti", "O", Radiation::Neutron));
}

/// The numbers of the built-in table, given by hand as Gaussians and as a table of values.
#[test]
fn a_given_form_factor_takes_the_place_of_the_table() {
    let setup = |factors: [Option<FormFactor>; 2]| {
        let cif = include_str!("data/oxide.cif")
            .replace("TI", "Ti4+")
            .replace("OXYGEN", "O2-");
        let mut phase = Phase::from_cif_text("p", cif.into()).unwrap();
        for (label, factor) in ["Ti1", "O1"].into_iter().zip(factors) {
            (phase.form_factors).extend(factor.map(|factor| (label.to_owned(), factor)));
        }
        let two_theta: Vec<f64> = (0..2000).map(|i| 10.0 + 0.04 * f64::from(i)).collect();
        Setup {
            data: Arc::new(Pattern {
                intensity: vec![1.0; two_theta.len()],
                two_theta,
                sigma: None,
            }),
            sampling: Sampling::Point,
            weighting: Some(Weighting::Unit),
            lines: vec![Line::sharp(1.0)],
            radiation: XRAY,
            axial: None,
            radius_mm: None,
            shape: None,
            phases: vec![phase],
            background_terms: 1,
            background_parts: Vec::new(),
            background_filter: None,
            background_least: None,
            max_iterations: 1,
            terms: Vec::new(),
        }
    };
    let pattern = |factors| {
        let setup = setup(factors);
        let params = initial_parameters(&setup)?;
        calculate(&setup, &params).map(|found| found.calculated)
    };
    let gaussians = |(terms, constant): Coefficients| FormFactor::Gaussians {
        terms: terms.to_vec(),
        constant,
    };
    let table = |(terms, constant): Coefficients, end: u32| {
        let s = (0..=end).map(|i| 0.02 * f64::from(i));
        let f = |s: f64| {
            let part = terms.iter().map(|[a, b]| a * (-b * s * s).exp());
            constant + part.sum::<f64>()
        };
        FormFactor::Table(s.map(|s| [s, f(s)]).collect())
    };
    let built_in = pattern([None, None]).unwrap();
    let highest = built_in.iter().copied().fold(0.0, f64::max);
    let differ = |factors, by: f64| {
        let found = pattern(factors).unwrap();
        let apart = found.iter().zip(&built_in).map(|(a, b)| (a - b).abs());
        let most = apart.fold(0.0, f64::max) / highest;
        assert!(most < by, "{most}");
    };
    differ([Some(gaussians(TI4)), Some(gaussians(O2))], 1.0e-12);
    differ([None, Some(gaussians(O2))], 1.0e-12);
    differ([Some(table(TI4, 50)), Some(table(O2, 50))], 1.0e-4);

    let refused = |factor| pattern([Some(factor), None]).unwrap_err().to_string();
    let short = refused(table(TI4, 10));
    assert!(short.contains("does not reach sin θ/λ = 0.2"), "{short}");
    let one = refused(FormFactor::Table(vec![[0.0, 1.0]]));
    assert!(
        one.contains("p/Ti1") && one.contains("two or more"),
        "{one}"
    );
    let growing = refused(FormFactor::Gaussians {
        terms: vec![[1.0, -1.0]],
        constant: 0.0,
    });
    assert!(growing.contains("b is below 0"), "{growing}");
}
