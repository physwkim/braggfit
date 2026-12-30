//! A phase with two atoms and two moments, and what a fit gives of it.

use std::collections::BTreeMap;
use std::sync::Arc;

use braggfit::engine::{
    Extracted, FourierMoment, Line, Magnetic, MagneticAtom, MagneticFormFactor, March, Moments,
    Params, Phase, RadialTerm, Radiation, Sampling, ScatteringLength, Setup, State, TextureAxis,
    observed_intensities, parameters,
};
use braggfit::io::Pattern;
use braggfit::search::Overlap;

pub type Values = BTreeMap<String, f64>;

pub const EXACT: Overlap = Overlap {
    within: 0.0,
    error: 0.0,
    equal: false,
    first: None,
};

pub const OVERLAP: Overlap = Overlap {
    within: 0.4,
    error: 0.01,
    equal: false,
    first: None,
};

pub fn atom(name: &str, image: &str, real: [f64; 3], imaginary: [f64; 3]) -> MagneticAtom {
    MagneticAtom {
        name: name.into(),
        site: "Mn1".into(),
        image: image.into(),
        multipoles: Vec::new(),
        form_factor: MagneticFormFactor::from(vec![RadialTerm {
            weight: 1.0,
            order: 0,
            gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
            constant: 0.0,
        }]),
        moments: vec![FourierMoment { real, imaginary }],
        form: braggfit::engine::MomentForm::Components,
    }
}

/// Two atoms of manganese in P -1 and one of oxygen, with peaks along c weakened by texture.
pub fn setup(wave: [f64; 3], atoms: Vec<MagneticAtom>) -> Setup {
    let text = "data_made\n_cell_length_a 5.1\n_cell_length_b 6.3\n_cell_length_c 7.4\n\
        _cell_angle_alpha 82\n_cell_angle_beta 97\n_cell_angle_gamma 108\n\
        _symmetry_space_group_name_H-M 'P -1'\nloop_\n_atom_site_label\n\
        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
        _atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
        Mn1 Mn 0.15 0.22 0.31 1 0.005\nO1 O 0.4 0.1 0.7 1 0.008\n";
    let mut phase = Phase::from_cif_text("A", text.into()).unwrap();
    for (site, real) in [("Mn1", -3.73), ("O1", 5.803)] {
        let length = ScatteringLength {
            real,
            imaginary: 0.0,
        };
        phase.lengths.insert(site.into(), length);
    }
    phase.magnetic = Some(Magnetic {
        nuclear: wave == [0.0; 3],
        waves: vec![wave],
        operations: Vec::new(),
        moments: Moments::Atoms(atoms),
    });
    let march = March::new(0, &phase, [0, 0, 1], TextureAxis::ScatteringVector, 0.7).unwrap();
    Setup {
        data: Arc::new(Pattern {
            two_theta: (0..1200).map(|i| 5.0 + 0.05 * f64::from(i)).collect(),
            intensity: vec![100.0; 1200],
            sigma: Some(vec![10.0; 1200]),
        }),
        sampling: Sampling::Point,
        weighting: None,
        lines: vec![Line::sharp(1.8)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: vec![Arc::new(march)],
    }
}

pub const FERRI: [[f64; 3]; 2] = [[1.2, -0.7, 2.1], [-0.4, 1.9, -1.1]];

pub fn in_the_cell() -> Setup {
    let [one, two] = FERRI;
    let atoms = vec![
        atom("one", "x,y,z", one, [0.0; 3]),
        atom("two", "-x,-y,-z", two, [0.0; 3]),
    ];
    setup([0.0; 3], atoms)
}

pub fn known(setup: &Setup) -> Params {
    let mut all = parameters(setup).unwrap();
    all.get_mut("A/scale").unwrap().value = 0.37;
    all
}

/// What a Le Bail fit of the pattern of `setup` gives, with 1 % of error.
pub fn areas(setup: &Setup) -> Vec<Extracted> {
    let mut found = observed_intensities(setup, &known(setup), &[]).unwrap();
    let mut list: Vec<braggfit::engine::Reflection> = Vec::new();
    for own in found.swap_remove(0).reflections {
        match list.iter_mut().find(|other| other.hkl == own.hkl) {
            Some(other) => other.calculated += own.calculated,
            None => list.push(own),
        }
    }
    let largest = list.iter().map(|own| own.calculated).fold(0.0, f64::max);
    let own = |(i, own): (usize, &braggfit::engine::Reflection)| Extracted {
        phase: "A".into(),
        hkl: own.hkl,
        multiplicity: own.multiplicity,
        cause: braggfit::engine::Cause::Nuclear,
        position: own.position,
        width: 0.1,
        voigt: None,
        area: own.calculated * (1.0 + 0.01 * ((i * 7919 % 101) as f64 / 50.0 - 1.0)),
        esd: Some((0.01 * own.calculated).max(1.0e-4 * largest)),
        held: false,
        factor: 1.0,
        covariances: Vec::new(),
    };
    list.iter().enumerate().map(own).collect()
}

pub fn free(all: &mut Params, low: f64, high: f64) {
    for own in all.values_mut() {
        own.state = State::Free {
            min: Some(low),
            max: Some(high),
        };
    }
}

pub fn truth(all: &Params) -> Values {
    all.iter()
        .map(|(name, own)| (name.clone(), own.value))
        .collect()
}
