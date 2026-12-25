use super::*;
use crate::terms::tests::{RAY, check_at};

fn detector(shape: SpecimenShape) -> EnergyDispersive {
    EnergyDispersive {
        spectrum: Some(vec![
            [5.0, 300.0],
            [30.0, 1000.0],
            [60.0, 700.0],
            [150.0, 20.0],
        ]),
        curve: Some(SpectrumCurve {
            range: [5.0, 150.0],
            terms: 4,
        }),
        absorption: Some(EnergyAbsorption {
            shape,
            size_mm: 0.3,
            coefficients: vec![[5.0, 90.0], [29.2, 0.9], [29.2, 4.0], [150.0, 0.1]],
        }),
        ..EnergyDispersive::new(8.0)
    }
}

const VALUES: [f64; 13] = [
    0.04, 1.003, 2.0e-5, 4.0e-3, 3.0e-4, 2.0e-3, 0.01, 1.0e-3, 0.3, 0.4, -0.7, 0.2, -0.1,
];

#[test]
fn effects_match_finite_differences() {
    for shape in [SpecimenShape::Cylinder, SpecimenShape::Plate] {
        let detector = EnergyDetector::new(&detector(shape)).unwrap();
        assert_eq!(detector.parameters().len(), VALUES.len());
        for d in [0.9, 2.0, 3.7] {
            let mut ray = RAY;
            ray.line.wavelength = detector.wavelength(d);
            let check = |name: &str, effect: &dyn Fn(&Ray, &[f64]) -> Effect| {
                check_at(&format!("{shape:?} {name}"), &ray, &VALUES, effect);
            };
            check("place", &|ray, v| detector.shift(ray, v).unwrap());
            check("degree", &|ray, v| detector.per_degree(ray, v));
            check("intensity", &|ray, v| detector.intensity(ray, v).unwrap());
            check("variance", &|ray, v| {
                detector.widths(ray, v).unwrap().variance
            });
            check("lorentzian", &|ray, v| {
                detector.widths(ray, v).unwrap().lorentzian
            });
        }
    }
}

#[test]
fn own_widths_of_a_phase_add_to_those_of_the_pattern() {
    let cif = concat!(env!("CARGO_MANIFEST_DIR"), "/../../examples/LaB6.cif").as_ref();
    let mut phases = [
        Phase::from_cif("g", cif).unwrap(),
        Phase::from_cif("h", cif).unwrap(),
    ];
    phases[RAY.phase].own_widths = true;
    let name = &phases[RAY.phase].name;
    let detector = EnergyDetector::new(&detector(SpecimenShape::Plate)).unwrap();
    let detector = detector.with_phases(&phases);
    let own = [1.0e-3, -1.0e-4, 1.0e-4, -2.0e-3, 5.0e-4];
    let values = [&VALUES[..], &own].concat();
    let names: Vec<String> = detector.parameters().into_iter().map(|p| p.name).collect();
    assert_eq!(names.len(), values.len());
    assert_eq!(names[VALUES.len()], format!("{name}/sigma0"));
    let mut sums = VALUES;
    for (sum, own) in sums[SIGMA..SIZE].iter_mut().zip(own) {
        *sum += own;
    }
    let mut ray = RAY;
    ray.line.wavelength = detector.wavelength(2.0);
    let mut other = RAY;
    other.line.wavelength = ray.line.wavelength;
    other.phase = 1 - RAY.phase;
    let widths = |ray: &Ray, values: &[f64]| {
        let widths = detector.widths(ray, values).unwrap();
        [widths.variance.value, widths.lorentzian.value]
    };
    let alone = EnergyDetector::new(&detector.spec).unwrap();
    let of_sums = alone.widths(&ray, &sums).unwrap();
    let [variance, lorentzian] = widths(&ray, &values);
    assert!((variance - of_sums.variance.value).abs() < 1.0e-15);
    assert!((lorentzian - of_sums.lorentzian.value).abs() < 1.0e-15);
    assert_eq!(widths(&other, &values), {
        let plain = alone.widths(&ray, &VALUES).unwrap();
        [plain.variance.value, plain.lorentzian.value]
    });
    check_at("variance", &ray, &values, &|ray, v| {
        detector.widths(ray, v).unwrap().variance
    });
    check_at("lorentzian", &ray, &values, &|ray, v| {
        detector.widths(ray, v).unwrap().lorentzian
    });
    check_at("intensity", &ray, &values, &|ray, v| {
        detector.intensity(ray, v).unwrap()
    });
}

/// T₁ to T₄ in full, and the same value beyond an end as at it.
#[test]
fn the_curve_is_an_exponential_of_chebyshev_polynomials() {
    let detector = EnergyDetector::new(&detector(SpecimenShape::Plate)).unwrap();
    let c = &VALUES[9..];
    let at = |x: f64| {
        let [square, all] = [x * x, x];
        let sum = c[0] * all
            + c[1] * (2.0 * square - 1.0)
            + c[2] * (4.0 * square - 3.0) * x
            + c[3] * (8.0 * square * (square - 1.0) + 1.0);
        sum.exp()
    };
    for (energy, x) in [
        (2.0, -1.0),
        (5.0, -1.0),
        (41.25, -0.5),
        (150.0, 1.0),
        (160.0, 1.0),
    ] {
        let value = detector.curve(energy, &VALUES).unwrap().value;
        assert!((value / at(x) - 1.0).abs() < 1.0e-13, "{energy}: {value}");
    }
    for energy in [2.0, 160.0] {
        assert_eq!(detector.curve(energy, &VALUES).unwrap().by_wavelength, 0.0);
    }
}

/// The conditions keep widths positive over the data alone, and peaks beyond reach into them.
#[test]
fn a_width_cut_at_zero_has_no_slope() {
    let detector = EnergyDetector::new(&EnergyDispersive::new(9.0)).unwrap();
    let mut values = VALUES[..SIZE].to_vec();
    values[SIGMA..].copy_from_slice(&[4.0, -0.1, 0.0, 0.4, -0.01]);
    for (energy, open) in [(20.0, true), (60.0, false)] {
        let mut ray = RAY;
        ray.line.wavelength = 1.0e-3 * HC / energy;
        check_at("variance", &ray, &values, &|ray, v| {
            detector.widths(ray, v).unwrap().variance
        });
        check_at("lorentzian", &ray, &values, &|ray, v| {
            detector.widths(ray, v).unwrap().lorentzian
        });
        let widths = detector.widths(&ray, &values).unwrap();
        assert_eq!(widths.variance.value > 0.0, open);
        assert_eq!(widths.lorentzian.value > 0.0, open);
    }
}

/// What a detector displaced by a small angle does to a line, against the slope of its place.
#[test]
fn a_degree_is_what_the_angle_does() {
    let at = |two_theta: f64| {
        let detector = EnergyDetector::new(&EnergyDispersive::new(two_theta)).unwrap();
        1.0e-3 * HC / detector.wavelength(2.0)
    };
    let detector = EnergyDetector::new(&EnergyDispersive::new(8.0)).unwrap();
    let mut ray = RAY;
    ray.line.wavelength = detector.wavelength(2.0);
    let own = detector.per_degree(&ray, &[0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    // A spacing that is seen at a larger angle has, at the angle of the detector, more energy.
    let expected = -(at(8.001) - at(7.999)) / 0.002;
    assert!((own.value / expected - 1.0).abs() < 1.0e-6);
}

#[test]
fn an_energy_leads_back_to_its_spacing() {
    let detector = EnergyDetector::new(&detector(SpecimenShape::Plate)).unwrap();
    for bend in [-1.0e-3, 0.0, 2.0e-5] {
        let mut values = VALUES;
        values[2] = bend;
        for d in [0.9, 2.0, 3.7] {
            let energy = 1.0e-3 * HC / detector.wavelength(d);
            let place = EnergyDetector::position(energy, &values).value;
            let back = detector.shortest([1.0, place - 0.5], 0.5, &values).unwrap();
            assert!((back / d - 1.0).abs() < 1.0e-12, "{bend} {d} {back}");
        }
    }
    let mut values = VALUES;
    values[2] = -1.0e-2;
    let error = detector.shortest([1.0, 60.0], 0.5, &values).unwrap_err();
    assert!(error.to_string().contains("has no energy for 60.5 keV"));
}

#[test]
fn what_has_no_meaning_is_refused() {
    let refused = |change: &dyn Fn(&mut EnergyDispersive), what: &str| {
        let mut spec = detector(SpecimenShape::Plate);
        change(&mut spec);
        let made = EnergyDetector::new(&spec).and_then(|made| made.over([10.0, 100.0]));
        let error = made.unwrap_err().to_string();
        assert!(error.contains(what), "{error}");
    };
    refused(&|spec| spec.two_theta = 180.0, "a scattering angle");
    refused(&|spec| spec.two_theta = 90.0, "away from 90°");
    refused(
        &|spec| spec.absorption.as_mut().unwrap().size_mm = 0.0,
        "positive size",
    );
    refused(
        &|spec| spec.absorption.as_mut().unwrap().coefficients.reverse(),
        "attenuation coefficients need",
    );
    refused(
        &|spec| spec.absorption.as_mut().unwrap().coefficients.truncate(3),
        "goes from 5.000 to 29.200 keV and the data from 10 to 100 keV",
    );
    let curve = |range: [f64; 2], terms: usize| {
        move |spec: &mut EnergyDispersive| spec.curve = Some(SpectrumCurve { range, terms })
    };
    refused(&curve([100.0, 10.0], 3), "a range of growing energies");
    refused(&curve([0.0, 100.0], 3), "a range of growing energies");
    refused(&curve([5.0, 150.0], 0), "1 to 8 terms");
    refused(&curve([5.0, 150.0], 9), "1 to 8 terms");
    refused(
        &curve([20.0, 100.0], 3),
        "the curve of the incident spectrum goes from 20.000",
    );
    refused(
        &|spec| spec.spectrum.as_mut().unwrap()[0][0] = 11.0,
        "the incident spectrum goes from 11.000",
    );
    let low = EnergyDetector::new(&EnergyDispersive::new(8.0)).unwrap();
    assert!(low.over([0.0, 10.0]).is_err());
}
