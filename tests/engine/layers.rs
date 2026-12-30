//! Layers at random, against the ordered crystal of the same layers and against finer rods.

use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

const SPACING: f64 = 7.0;
const HEIGHTS: [(&str, [f64; 2], f64); 3] = [
    ("Si", [0.1, 0.2], 0.0),
    ("Al", [0.45, 0.6], 2.1),
    ("O", [0.8, 0.3], 3.3),
];

/// One layer in a cell of `layers` spacings.
fn phase(name: &str, layers: u32) -> Phase {
    let c = SPACING * f64::from(layers);
    let mut text = format!(
        "data_g\n_cell_length_a 3.5\n_cell_length_b 4.2\n_cell_length_c {c}\n\
         _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 95\n\
         _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_U_iso_or_equiv\n"
    );
    for (element, [x, y], height) in HEIGHTS {
        text += &format!("{element}1 {element} {x} {y} {} 0.01\n", height / c);
    }
    Phase::from_cif_text(name, text.into()).unwrap()
}

fn setup(phases: Vec<Phase>, layers: u32) -> Setup {
    broadened(phases, layers, 0.0)
}

fn broadened(phases: Vec<Phase>, layers: u32, broadening: f64) -> Setup {
    let two_theta: Vec<f64> = (0..1100).map(|i| 5.0 + 0.05 * f64::from(i)).collect();
    let term = Turbostratic::new(0, &phases[0], CellAxis::C, layers).unwrap();
    let term = term.with_broadening(broadening).unwrap();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![100.0; two_theta.len()],
            sigma: None,
            two_theta,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.5406)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases,
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 0,
        terms: vec![Arc::new(term)],
    }
}

/// Of the same amount of matter for any number of layers.
fn params(setup: &Setup, layers: u32, fwhm: f64) -> Params {
    let mut params = initial_parameters(setup).unwrap();
    for (name, value) in [
        ("g/scale", 1.0 / f64::from(layers)),
        ("pattern/W", fwhm * fwhm),
        ("pattern/X", 0.0),
        ("pattern/Y", 0.0),
    ] {
        params.get_mut(name).unwrap().value = value;
    }
    params
}

fn apart(one: &[f64], other: &[f64]) -> f64 {
    let largest = one.iter().copied().fold(0.0, f64::max);
    let each = one.iter().zip(other).map(|(a, b)| (a - b).abs());
    each.fold(0.0, f64::max) / largest
}

#[test]
fn the_reflections_of_the_layers_are_those_of_the_ordered_crystal() {
    let of = |layers| {
        let mut setup = setup(vec![phase("g", layers)], layers);
        let only = Oriented::new(0, &setup.phases[0], [0, 0, 1]).unwrap();
        setup.terms.push(Arc::new(only));
        let params = params(&setup, layers, 0.1);
        calculate(&setup, &params).unwrap().calculated
    };
    let off = apart(&of(1), &of(12));
    assert!(off < 1.0e-9, "{off}");
}

/// The sum over a rod is its integral once the steps are below the widths.
#[test]
fn the_length_of_the_cell_does_not_matter() {
    let of = |layers| {
        let setup = setup(vec![phase("g", layers)], layers);
        let params = params(&setup, layers, 1.2);
        calculate(&setup, &params).unwrap().calculated
    };
    let longest = of(60);
    let off = [apart(&longest, &of(5)), apart(&longest, &of(10))];
    assert!(off[1] < 1.0e-6 && off[1] < off[0], "{off:?}");
    assert!(apart(&longest, &of(1)) > 0.1);
}

/// Twice their distance hides the points of a rod in any cell, while the rest stays sharp.
#[test]
fn a_broadening_by_the_steps_hides_them() {
    let of = |layers, broadening| {
        let setup = broadened(vec![phase("g", layers)], layers, broadening);
        let params = params(&setup, layers, 0.1);
        calculate(&setup, &params).unwrap().calculated
    };
    let off = |broadening| apart(&of(20, broadening), &of(40, broadening));
    let (sharp, broad) = (off(0.0), off(2.0));
    assert!(broad < 0.02 && sharp > 5.0 * broad, "{sharp} {broad}");
}

/// The matter is as dense as in the ordered crystal.
#[test]
fn the_weight_does_not_depend_on_the_length_of_the_cell() {
    let of = |layers| {
        let mut phases = vec![phase("g", layers), phase("h", 1)];
        for (phase, size) in phases.iter_mut().zip([4.0, 30.0]) {
            phase.particle_um = Some(size);
        }
        let setup = setup(phases, layers);
        let mut params = params(&setup, layers, 0.5);
        *params.get_mut("h/scale").unwrap() = Param {
            value: 0.4,
            state: State::Free {
                min: None,
                max: None,
            },
        };
        let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
        outcome.patterns[0].fractions[0].clone()
    };
    let [ordered, layered] = [of(1), of(8)];
    assert!((ordered.value - layered.value).abs() < 1.0e-9);
    let [ordered, layered] = [ordered, layered].map(|f| f.microabsorption.unwrap());
    assert!((ordered - layered).abs() < 1.0e-9);
}

#[test]
fn the_stacking_axis_is_one_of_its_own() {
    let cube = "data_g\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 5\n\
                _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                _symmetry_space_group_name_H-M 'P m -3 m'\nloop_\n_atom_site_label\n\
                _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                _atom_site_fract_z\n_atom_site_U_iso_or_equiv\nSi1 Si 0 0 0 0.01\n";
    let cube = Phase::from_cif_text("g", cube.into()).unwrap();
    assert!(Turbostratic::new(0, &cube, CellAxis::C, 10).is_err());
    assert!(Turbostratic::new(0, &phase("g", 10), CellAxis::C, 0).is_err());
}
