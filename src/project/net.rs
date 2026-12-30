//! The moment that is left of a magnetic structure over the whole crystal.

use std::collections::BTreeMap;

use crate::engine::{Covariance, Experiment, FourierMoment, Params, Phase, State, esds};
use serde::Serialize;

use crate::project::arrows::{Arrow, with_multiplicity};
use crate::project::magnetic::size;
use crate::project::moments::{entries, moved};
use crate::project::numbers::with_esd;

/// Of 1 μ_B/Å³, in kA/m.
const MAGNETISATION: f64 = 9_274.010;
/// μ_B, or degrees of an angle.
const STEP: f64 = 1.0e-3;

/// The sum of the moments of a cell, averaged over the crystal: waves that do not have the period
/// of the lattice leave nothing.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct NetMoment {
    pub phase: String,
    /// μ_B in a cell, along unit vectors parallel to a, b and c.
    pub components: [f64; 3],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub component_esds: Option<[f64; 3]>,
    /// μ_B in a cell.
    pub size: f64,
    /// None for a size of 0, which no small change can lower.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub esd: Option<f64>,
    /// The size over the multiplicity of the general position of the magnetic group.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub per_asymmetric_unit: Option<f64>,
    #[serde(rename = "magnetisation_kA_per_m")]
    pub magnetisation: f64,
}

impl NetMoment {
    /// Without the phase.
    #[must_use]
    pub fn text(&self) -> String {
        let of = |axis: usize| {
            let esd = self.component_esds.map(|esds| esds[axis]);
            with_esd(tidy(self.components[axis]), esd)
        };
        let mut text = format!(
            "{} μB per cell ({}, {}, {} along a, b, c)",
            with_esd(tidy(self.size), self.esd),
            of(0),
            of(1),
            of(2)
        );
        if let Some(own) = self.per_asymmetric_unit {
            text += &format!(", {} μB per asymmetric unit", tidy(own));
        }
        text + &format!(", {:.1} kA/m", self.magnetisation)
    }
}

/// Without the rounding errors of the sum.
fn tidy(value: f64) -> f64 {
    (value * 1.0e4).round() / 1.0e4 + 0.0
}

fn volume([a, b, c, alpha, beta, gamma]: [f64; 6]) -> f64 {
    let [x, y, z] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
    a * b * c * (1.0 - x * x - y * y - z * z + 2.0 * x * y * z).sqrt()
}

fn whole(k: &[f64; 3]) -> bool {
    k.iter().all(|c| (c - c.round()).abs() < 1.0e-6)
}

fn sum(atoms: &[Arrow]) -> [f64; 3] {
    let mut sum = [0.0; 3];
    for atom in atoms {
        for (_, wave) in atom.waves.iter().filter(|(k, _)| whole(k)) {
            for (sum, own) in sum.iter_mut().zip(wave.real) {
                *sum += atom.occupancy * own;
            }
        }
    }
    sum
}

fn length(phase: &Phase, real: [f64; 3]) -> f64 {
    let moment = FourierMoment {
        real,
        ..FourierMoment::default()
    };
    size(phase.cell(), &moment, [0.0; 3])
}

/// Of every phase with moments of the period of the lattice, as the refinement of `experiment` that
/// ended at `params` left it. The esds are those that the moments give.
pub fn net_moments<'a>(
    experiment: &Experiment,
    phases: impl IntoIterator<Item = &'a Phase>,
    params: &Params,
    covariance: Option<&Covariance>,
) -> Result<Vec<NetMoment>, String> {
    let mut found: Vec<NetMoment> = Vec::new();
    for phase in phases {
        // Atoms that some cells lack would need the mean over their crenels.
        let mut waves = phase.modulated.iter().flat_map(|own| &own.atoms);
        let has_crenel = waves.any(|atom| atom.crenel.is_some());
        if has_crenel || found.iter().any(|own| own.phase == phase.name) {
            continue;
        }
        let names: Vec<String> = (entries(phase).iter())
            .flat_map(|entry| {
                let name = |last| format!("{}/{}/{last}", phase.name, entry.name);
                entry.numbers.iter().map(name).collect::<Vec<_>>()
            })
            .collect();
        let (atoms, general) = with_multiplicity(phase)?;
        let mut waves = atoms.iter().flat_map(|atom| &atom.waves);
        // A pattern among several can have them of its own.
        let states = |name: &String| {
            let own = format!("/{name}");
            let own = params
                .iter()
                .filter(move |(key, _)| *key == name || key.ends_with(&own));
            own.map(|(_, param)| &param.state).collect::<Vec<_>>()
        };
        // X-rays alone give moments no parameters.
        if names.iter().all(|name| states(name).is_empty()) || !waves.any(|(k, _)| whole(k)) {
            continue;
        }
        let components = sum(&atoms);
        let size = length(phase, components);
        let (mut component_esds, mut esd) = (None, None);
        if let Some(covariance) = covariance {
            let mut slopes = vec![BTreeMap::new(); 4];
            for name in &names {
                if states(name).iter().all(|state| **state == State::Fixed) {
                    continue;
                }
                let at = |by: f64| -> Result<[f64; 4], String> {
                    let phase = moved(phase, name, by)?;
                    let [a, b, c] = sum(&with_multiplicity(&phase)?.0);
                    Ok([a, b, c, length(&phase, [a, b, c])])
                };
                let (high, low) = (at(STEP)?, at(-STEP)?);
                for (own, (high, low)) in slopes.iter_mut().zip(high.into_iter().zip(low)) {
                    own.insert(name.clone(), (high - low) / (2.0 * STEP));
                }
            }
            let all = esds(experiment, params, covariance, slopes);
            let all = all.map_err(|error| error.to_string())?;
            component_esds = Some([all[0], all[1], all[2]]);
            esd = (size > STEP).then_some(all[3]);
        }
        found.push(NetMoment {
            phase: phase.name.clone(),
            components,
            component_esds,
            size,
            esd,
            per_asymmetric_unit: general.map(|count| size / count as f64),
            magnetisation: MAGNETISATION * size / volume(phase.cell()),
        });
    }
    Ok(found)
}

#[cfg(test)]
mod tests {
    use crate::engine::{
        Crenel, Formula, Magnetic, MagneticAtom, Modulated, ModulatedAtom, ModulatedMoment,
        Moments, Period, Setup, parameters, resolve,
    };

    use super::*;
    use crate::project::magnetic::constant;
    use crate::project::moments::alone;

    fn phase(group: &str, gamma: f64, occupancy: f64) -> Phase {
        let cif = format!(
            "data_g\n_cell_length_a 4\n_cell_length_b {b}\n_cell_length_c 6\n_cell_angle_alpha 90\n\
             _cell_angle_beta 90\n_cell_angle_gamma {gamma}\n\
             _space_group_name_H-M_alt '{group}'\nloop_\n_atom_site_label\n\
             _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
             _atom_site_occupancy\n_atom_site_U_iso_or_equiv\nA Mn 0.1 0.2 0.3 1 0.005\n\
             B Fe 0.6 0.7 0.35 {occupancy} 0.005\n",
            b = if gamma == 90.0 { 5 } else { 4 },
        );
        Phase::from_cif_text("g", cif.into()).unwrap()
    }

    fn with(mut phase: Phase, k: [f64; 3], operations: &[&str], own: &[(&str, [f64; 3])]) -> Phase {
        let atoms = own.iter().map(|(site, real)| MagneticAtom {
            name: (*site).into(),
            site: (*site).into(),
            image: "x,y,z".into(),
            form_factor: constant(),
            multipoles: Vec::new(),
            moments: vec![FourierMoment {
                real: *real,
                ..FourierMoment::default()
            }],
            form: crate::engine::MomentForm::Components,
        });
        phase.magnetic = Some(Magnetic {
            nuclear: true,
            waves: vec![k],
            operations: operations.iter().map(|&text| text.into()).collect(),
            moments: Moments::Atoms(atoms.collect()),
        });
        phase
    }

    fn known(phase: &Phase) -> (Setup, Params) {
        let setup = alone(phase);
        let params = parameters(&setup).unwrap();
        (setup, params)
    }

    fn net(phase: &Phase) -> Vec<NetMoment> {
        let (setup, params) = known(phase);
        net_moments(&setup.into(), [phase], &params, None).unwrap()
    }

    #[track_caller]
    fn near(found: f64, expected: f64) {
        assert!((found - expected).abs() < 1.0e-6, "{found} {expected}");
    }

    const SCREWS: [&str; 2] = ["-x+1/2,-y,z+1/2,1", "-x,y+1/2,-z+1/2,-1"];

    #[test]
    fn the_operations_leave_the_component_that_they_share() {
        let own = with(
            phase("P 21 21 21", 90.0, 0.5),
            [0.0; 3],
            &SCREWS,
            &[("A", [1.0, 2.0, 3.0]), ("B", [0.5, 0.0, -2.0])],
        );
        let found = net(&own);
        // Of a, b and c the group 2'2'2 leaves c, of four atoms each, those of B half there.
        let expected = 4.0 * 3.0 - 0.5 * 4.0 * 2.0;
        assert_eq!(found.len(), 1);
        for (axis, value) in [0.0, 0.0, expected].into_iter().enumerate() {
            near(found[0].components[axis], value);
        }
        near(found[0].size, expected);
        near(found[0].per_asymmetric_unit.unwrap(), expected / 4.0);
        near(found[0].magnetisation, 9274.01 * expected / 120.0);
    }

    #[test]
    fn an_antiferromagnet_has_none_left() {
        let operations = ["-x+1/2,-y,z+1/2,1", "-x,y+1/2,-z+1/2,1"];
        let own = phase("P 21 21 21", 90.0, 1.0);
        let own = with(own, [0.0; 3], &operations, &[("A", [1.0, 2.0, 3.0])]);
        near(net(&own)[0].size, 0.0);
        assert!(
            net(&own)[0]
                .text()
                .starts_with("0 μB per cell (0, 0, 0 along")
        );
    }

    #[test]
    fn a_wave_leaves_nothing_unless_it_has_the_period_of_the_lattice() {
        let own = |k| with(phase("P 1", 90.0, 1.0), k, &[], &[("A", [0.0, 0.0, 3.0])]);
        assert!(net(&own([0.0, 0.0, 0.5])).is_empty());
        assert!(net(&own([0.0, 0.0, 0.17])).is_empty());
        near(net(&own([0.0; 3]))[0].size, 3.0);
    }

    #[test]
    fn a_phase_with_a_crenel_is_left_out() {
        let of = |crenel| {
            let mut own = phase("P 1", 90.0, 1.0);
            own.modulated = Some(Modulated {
                operations: Vec::new(),
                wave: [0.0, 0.0, 0.29],
                further_waves: Vec::new(),
                harmonics: Vec::new(),
                satellites: Vec::new(),
                period: Period::Incommensurate { order: 1 },
                atoms: vec![ModulatedAtom {
                    site: "A".into(),
                    occupancy: Vec::new(),
                    position: Vec::new(),
                    displacement: Vec::new(),
                    crenel,
                    moment: Some(ModulatedMoment {
                        form_factor: constant(),
                        multipoles: Vec::new(),
                        mean: [0.0, 0.0, 3.0],
                        waves: Vec::new(),
                    }),
                }],
            });
            net(&own)
        };
        near(of(None)[0].size, 3.0);
        let crenel = Crenel {
            along: Vec::new(),
            centre: 0.2,
            width: 0.5,
            position: Vec::new(),
            displacement: Vec::new(),
        };
        assert!(of(Some(crenel)).is_empty());
    }

    #[test]
    fn the_size_goes_by_the_angles_of_the_cell() {
        let own = phase("P 1", 120.0, 1.0);
        let own = with(
            own,
            [0.0; 3],
            &[],
            &[("A", [2.0, 0.0, 0.0]), ("B", [0.0, 3.0, 0.0])],
        );
        // 2 and 3 μB at 120°.
        near(net(&own)[0].size, 7.0_f64.sqrt());
        let volume = 96.0 * 0.75_f64.sqrt();
        near(
            net(&own)[0].magnetisation,
            9274.01 * 7.0_f64.sqrt() / volume,
        );
    }

    #[test]
    fn the_esd_takes_in_covariances_and_ties() {
        let own = phase("P 1", 90.0, 0.5);
        let own = with(
            own,
            [0.0; 3],
            &[],
            &[("A", [0.0, 0.0, 3.0]), ("B", [0.0, 0.0, 2.0])],
        );
        let (setup, mut params) = known(&own);
        let free = State::Free {
            min: None,
            max: None,
        };
        for name in ["g/A/mz", "g/B/mz"] {
            params.get_mut(name).unwrap().state = free.clone();
        }
        let names = vec!["g/A/mz".to_owned(), "g/B/mz".to_owned()];
        let covariance = Covariance::new(names, vec![0.04, 0.01, 0.01, 0.09]).unwrap();
        let experiment = setup.into();
        let found = net_moments(&experiment, [&own], &params, Some(&covariance)).unwrap();
        near(found[0].size, 4.0);
        // 0.04 + 0.5² · 0.09 + 2 · 0.5 · 0.01
        let esd = 0.0725_f64.sqrt();
        near(found[0].esd.unwrap(), esd);
        near(found[0].component_esds.unwrap()[2], esd);
        near(found[0].component_esds.unwrap()[0], 0.0);

        params.get_mut("g/B/mz").unwrap().state =
            State::Tied(Formula::parse("-0.8 * {g/A/mz}").unwrap());
        let params = resolve(&experiment, &params).unwrap();
        let covariance = Covariance::new(vec!["g/A/mz".into()], vec![0.04]).unwrap();
        let found = net_moments(&experiment, [&own], &params, Some(&covariance)).unwrap();
        near(found[0].esd.unwrap(), 0.6 * 0.2);
    }
}
