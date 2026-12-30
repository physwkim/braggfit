//! Structure factors of a phase with atoms spread over spheres or bodies, which PhaseSmith does not know:
//! what such an atom scatters depends on the direction, and so on the image of the site.

use std::f64::consts::{PI, TAU};

use super::*;
use crate::engine::lattice::Lattice;
use crate::engine::shell::{ShellModel, Spread, q};

/// Real and imaginary part of the scattering factors summed apart.
type Pair = [Complex64; 2];

pub(super) struct Sums {
    pub(super) value: Pair,
    pub(super) slopes: Vec<Pair>,
    pub(super) terms: Summands,
}

impl PhaseModel {
    /// The rotations of the operations that keep a site in place.
    pub(super) fn site_rotations(lattice: &Lattice, xyz: [f64; 3]) -> Vec<[[i32; 3]; 3]> {
        let keeps = |image: [f64; 3]| {
            image.iter().zip(xyz).all(|(a, b)| {
                let distance = (a - b).rem_euclid(1.0);
                distance.min(1.0 - distance) <= COORDINATE_TOLERANCE
            })
        };
        (lattice.space_group().operations().iter())
            .filter(|operation| keeps(operation.apply_fractional(xyz)))
            .map(|operation| operation.rotation())
            .collect()
    }

    /// By site, as many as [`Self::shell_parameters`] has of it.
    pub(super) fn shell_counts(&self) -> Vec<usize> {
        let mut counts = vec![0; self.sites.len()];
        for shell in &self.shells {
            counts[shell.site] = shell.count();
        }
        counts
    }

    /// The names after that of the phase, and the values they start from.
    pub(super) fn shell_parameters(&self, phase: &Phase) -> Vec<(String, f64)> {
        let of = |shell: &ShellModel| {
            let label = phase.atoms()[shell.site].site_id.replace('/', "_");
            let named = shell.parameters().into_iter();
            named.map(move |(name, start)| (format!("{label}/{name}"), start))
        };
        self.shells.iter().flat_map(of).collect()
    }
}

impl Model<'_> {
    /// By shell: the radius and the coefficients.
    pub(super) fn shell_values(
        &self,
        p: usize,
        params: &Params,
    ) -> Result<Vec<Vec<f64>>, EngineError> {
        let (model, phase) = (&self.phases[p], &self.setup.phases[p]);
        let named = model.shell_parameters(phase);
        let mut names = named.iter();
        let shells = model.shells.iter().map(|shell| {
            let own = names.by_ref().take(shell.count());
            own.map(|(name, _)| value(params, &format!("{}/{name}", phase.name)))
                .collect()
        });
        shells.collect()
    }

    /// By reflection. The columns are those of [`P1ParameterLayout`], then the tensors and the
    /// shells.
    pub(super) fn sums(
        &self,
        p: usize,
        (hkl, s): (&[[i32; 3]], &[f64]),
        params: &Params,
        atoms: &Atoms,
        scattering: &SiteAmplitudes,
    ) -> Result<Vec<Sums>, EngineError> {
        let phase = &self.phases[p];
        let cell = self.cell(p, params)?;
        let metric = Metric::new(cell);
        let values = self.shell_values(p, params)?;
        let sites = phase.sites.len();
        let layout = P1ParameterLayout { site_count: sites };
        let tensors = 6 + 5 * sites;
        let own = tensors + 6 * sites;
        let columns = own + values.iter().map(Vec::len).sum::<usize>();
        let first: Vec<usize> = (values.iter())
            .scan(own, |next, values| {
                let first = *next;
                *next += values.len();
                Some(first)
            })
            .collect();
        let shell_of: Vec<Option<usize>> = (0..sites)
            .map(|site| phase.shells.iter().position(|shell| shell.site == site))
            .collect();
        // a*, b*, c* (Å⁻¹) and their derivatives by the cell.
        let lengths = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|axis| {
            let (square, slopes) = metric.q_squared(axis);
            let length = square.sqrt();
            (length, slopes.map(|slope| 0.5 * slope / length))
        });
        let images = (phase.lattice.space_group())
            .expand_sites(atoms.xyz, COORDINATE_TOLERANCE)
            .map_err(upstream)?;
        let add = |slope: &mut Pair, by: Complex64, factors: [f64; 2]| {
            for (slope, f) in slope.iter_mut().zip(factors) {
                *slope += by * f;
            }
        };
        Ok(execution().map_ordered(s.len(), 4, |r| {
            let s = s[r];
            let hkl = hkl[r].map(f64::from);
            let s_by_cell = metric.q_squared(hkl).1.map(|slope| slope / (8.0 * s));
            let radial: Vec<_> = (phase.shells.iter().zip(&values))
                .map(|(shell, values)| shell.radial(q(s), values))
                .collect();
            // The part of the atoms outside the model goes with the real part.
            let [a, b] = phase.partial.get(r).copied().unwrap_or_default();
            let mut value: Pair = [Complex64::new(a, b), Complex64::default()];
            let mut slopes = vec![[Complex64::default(); 2]; columns];
            let mut terms = Summands::default();
            terms.add(a.hypot(b), 0.0, 0);
            let sum = hkl.iter().map(|h| h.abs()).sum();
            let places = images.source_site.iter().zip(&images.fractional_xyz);
            for ((&site, xyz), rotation) in places.zip(&images.representative_rotation) {
                let turned: [f64; 3] = std::array::from_fn(|i| {
                    (0..3).map(|k| hkl[k] * f64::from(rotation[k][i])).sum()
                });
                let at = r * sites + site;
                let factors = [scattering.real[at], scattering.imag[at]];
                let by_s = [scattering.d_real_d_s[at], scattering.d_imag_d_s[at]];
                let spread = match shell_of[site] {
                    Some(k) => {
                        phase.shells[k].at((turned, q(s)), (cell, &metric), &values[k], &radial[k])
                    }
                    None => Spread::point(),
                };
                let weights = INDICES.map(|(i, j)| {
                    2.0 * PI * PI * if i == j { 1.0 } else { 2.0 } * turned[i] * turned[j]
                });
                // The exponent of the displacement and its derivatives by the cell.
                let (exponent, exponent_by_cell) = match &atoms.displacements[site] {
                    Displacement::Isotropic(u) => {
                        let rate = EIGHT_PI_SQUARED * u;
                        (rate * s * s, s_by_cell.map(|slope| 2.0 * rate * s * slope))
                    }
                    Displacement::Anisotropic(tensor) => {
                        let mut sum = 0.0;
                        let mut by_cell = [0.0; 6];
                        for ((weight, u), (i, j)) in weights.iter().zip(tensor).zip(INDICES) {
                            let ((a, da), (b, db)) = (&lengths[i], &lengths[j]);
                            sum += weight * u * a * b;
                            for (total, (da, db)) in by_cell.iter_mut().zip(da.iter().zip(db)) {
                                *total += weight * u * (da * b + a * db);
                            }
                        }
                        (sum, by_cell)
                    }
                };
                let turns: f64 = hkl.iter().zip(xyz).map(|(h, x)| h * x).sum();
                let wave = Complex64::from_polar((-exponent).exp(), TAU * turns);
                let occupancy = atoms.occupancy[site];
                let one = wave * spread.value;
                let all = one * occupancy;
                let size = (-exponent).exp() * spread.value.norm().max(1.0) * occupancy.abs();
                terms.add(size * (factors[0].abs() + factors[1].abs()), sum, 0);
                for axis in 0..3 {
                    let by = all * Complex64::new(0.0, TAU * turned[axis]);
                    add(&mut slopes[layout.coordinate(site, axis)], by, factors);
                }
                add(&mut slopes[layout.occupancy(site)], one, factors);
                match &atoms.displacements[site] {
                    Displacement::Isotropic(_) => {
                        let by = all * (-EIGHT_PI_SQUARED * s * s);
                        add(&mut slopes[layout.u_iso(site)], by, factors);
                    }
                    Displacement::Anisotropic(_) => {
                        for (c, (weight, (i, j))) in weights.iter().zip(INDICES).enumerate() {
                            let by = -weight * lengths[i].0 * lengths[j].0;
                            add(&mut slopes[tensors + 6 * site + c], all * by, factors);
                        }
                    }
                }
                if let Some(k) = shell_of[site] {
                    for (i, by) in spread.by_own.iter().enumerate() {
                        add(&mut slopes[first[k] + i], wave * by * occupancy, factors);
                    }
                }
                for (c, s_by_cell) in s_by_cell.iter().enumerate() {
                    let by = spread.by_cell[c] + spread.by_q * q(*s_by_cell);
                    let by = wave * by * occupancy - all * exponent_by_cell[c];
                    add(&mut slopes[c], by, factors);
                    for (slope, by_s) in slopes[c].iter_mut().zip(by_s) {
                        *slope += all * (by_s * s_by_cell);
                    }
                }
                for (sum, f) in value.iter_mut().zip(factors) {
                    *sum += all * f;
                }
            }
            Sums {
                value,
                slopes,
                terms,
            }
        }))
    }

    pub(super) fn shelled(
        &self,
        p: usize,
        s: &[f64],
        params: &Params,
        atoms: &Atoms,
        scattering: &SiteAmplitudes,
        mates_apart: bool,
    ) -> Result<Structure, EngineError> {
        let phase = &self.phases[p];
        let tensors = 6 + 5 * phase.sites.len();
        let own = tensors + 6 * phase.sites.len();
        let shells = self.shell_values(p, params)?;
        let columns = own + shells.iter().map(Vec::len).sum::<usize>();
        let sums = self.sums(p, (&phase.hkl, s), params, atoms, scattering)?;
        let rows = execution().map_ordered(sums.len(), 16, |r| {
            let Sums {
                value,
                slopes,
                terms,
            } = &sums[r];
            // As in `by_tensor`: the mates are P ± iQ but for a conjugation.
            let product = |a: Pair, b: Pair| match mates_apart {
                true => {
                    let [a, b] = [a, b].map(|[p, q]| p + Complex64::i() * q);
                    (a.conj() * b).re
                }
                false => (a[0].conj() * b[0] + a[1].conj() * b[1]).re,
            };
            let multiplicity = phase.multiplicity[r] as f64;
            let slopes = slopes.iter();
            let slopes = slopes.map(|slope| 2.0 * multiplicity * product(*value, *slope));
            (
                [
                    multiplicity * product(*value, *value),
                    multiplicity * terms.rounding().powi(2),
                ],
                slopes.collect::<Vec<_>>(),
            )
        });
        let taken = |range: std::ops::Range<usize>| -> Vec<f64> {
            let by_column = range.flat_map(|c| rows.iter().map(move |(_, row)| row[c]));
            by_column.collect()
        };
        let anisotropic = phase.sites.iter().any(|site| site.tensors.is_some());
        Ok(Structure {
            intensity: rows.iter().map(|([intensity, _], _)| *intensity).collect(),
            rounding: rows.iter().map(|([_, rounding], _)| *rounding).collect(),
            derivatives: taken(0..tensors),
            by_tensor: taken(tensors..if anisotropic { own } else { tensors }),
            by_own: Vec::new(),
            by_shell: taken(own..columns),
            by_fault: Vec::new(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::super::integrated::tests::{list, some};
    use super::super::tests::{
        absorbing, directional, modulated, satellites_have_their_derivatives, scattering, setup,
        uneven,
    };
    use super::*;
    use crate::engine::{ListKind, Sampling, Shell, Solid, initial_parameters};

    fn with(mut setup: Setup, shells: &[(&str, f64, usize)]) -> Setup {
        let shells = shells.iter();
        let shells =
            shells.map(|&(label, radius, order)| (label.into(), Shell { radius, order }.into()));
        setup.phases[0].shells = shells.collect();
        setup
    }

    fn cases() -> Vec<Setup> {
        let mut tensors = scattering(setup(Sampling::Point));
        tensors.phases[0]
            .set_anisotropic(|label| label != "S1")
            .unwrap();
        let mut absorber = absorbing([13.82, 5.0]);
        absorber.phases[0]
            .set_anisotropic(|label| label == "O1")
            .unwrap();
        let listed = |setup: &Setup, partial: [f64; 2]| {
            let mut all = some(&[0]);
            all.iter_mut().for_each(|own| own.partial = partial);
            let all = all.into_iter().map(|own| vec![own]).collect();
            let mut setup = list(setup.clone(), ListKind::Crystal, all);
            let sites = &mut setup.phases[0].anomalous.sites;
            sites.values_mut().for_each(|pairs| pairs.truncate(1));
            setup
        };
        vec![
            listed(&tensors, [4.0, -7.0]),
            listed(&absorber, [0.0; 2]),
            tensors,
            absorber,
        ]
    }

    #[test]
    fn a_shell_without_a_radius_is_an_atom() {
        let cases = cases()
            .into_iter()
            .flat_map(|setup| [None, Some(-0.3)].map(|occupancy| (setup.clone(), occupancy)));
        for (case, (setup, occupancy)) in cases.enumerate() {
            let structure = |setup: &Setup| {
                let mut params = initial_parameters(setup).unwrap();
                for atom in ["S1", "O1"] {
                    let own = &mut params.get_mut(&format!("g/{atom}/occ")).unwrap().value;
                    *own = occupancy.unwrap_or(*own);
                }
                let model = Model::new(setup).unwrap();
                let model = model.with_reflections(&params).unwrap();
                let values = model.lattice_values(0, &params).unwrap();
                let indices = model.indices(0, &params).unwrap();
                let (d, _) = spacing(&model.phases[0], &values, &indices).unwrap();
                model.structures(0, &d, &params, &[]).unwrap()
            };
            let atoms = structure(&setup);
            let shells = structure(&with(setup, &[("O1", 0.0, 0)]));
            assert_eq!(atoms.len(), shells.len());
            for (own, theirs) in shells.iter().zip(&atoms) {
                let count = own.intensity.len();
                for (what, own, theirs) in [
                    ("intensity", &own.intensity, &theirs.intensity),
                    ("slopes", &own.derivatives, &theirs.derivatives),
                    ("tensors", &own.by_tensor, &theirs.by_tensor),
                ] {
                    // Of complete crystals PhaseSmith adds a column for the scale.
                    assert!(own.len() <= theirs.len(), "{what} of case {case}");
                    let columns = own.chunks(count).zip(theirs.chunks(count));
                    for (c, (own, theirs)) in columns.enumerate() {
                        let largest = theirs.iter().fold(1.0e-9_f64, |m, v| m.max(v.abs()));
                        for (own, theirs) in own.iter().zip(theirs) {
                            let off = (own - theirs).abs() / largest;
                            assert!(off < 1.0e-9, "{what} {c} of case {case}: {own} {theirs}");
                        }
                    }
                }
            }
        }
    }

    fn structures(setup: &Setup) -> (Vec<[f64; 3]>, Vec<Structure>) {
        let params = uneven(setup);
        let model = Model::new(setup).unwrap();
        let model = model.with_reflections(&params).unwrap();
        let values = model.lattice_values(0, &params).unwrap();
        let indices = model.indices(0, &params).unwrap();
        let (d, _) = spacing(&model.phases[0], &values, &indices).unwrap();
        let made = model.structures(0, &d, &params, &[]).unwrap();
        (indices, made)
    }

    #[test]
    fn a_shell_beside_waves_is_that_of_the_phase_without_them() {
        let shells = [("S1", 1.3, 3)];
        let magnetic = with(directional(&[[0.13, 0.21, 0.37]], true), &shells);
        let mut still = with(modulated(Radiation::Neutron), &shells);
        for atom in &mut still.phases[0].modulated.as_mut().unwrap().atoms {
            atom.occupancy.clear();
            atom.position.clear();
            atom.displacement.clear();
            atom.crenel = None;
            atom.moment = None;
        }
        for setup in [magnetic, still] {
            let mut alone = setup.clone();
            alone.phases[0].magnetic = None;
            alone.phases[0].modulated = None;
            let (known, alone) = structures(&alone);
            let (indices, made) = structures(&setup);
            assert!(!known.is_empty() && indices.len() > known.len());
            let largest = alone[0].intensity.iter().fold(0.0_f64, |m, v| m.max(*v));
            for (r, hkl) in known.iter().enumerate() {
                // 2/m 2/m 2/m.
                let same = |other: &[f64; 3]| {
                    let pairs = other.iter().zip(hkl);
                    pairs.fold(0.0_f64, |m, (a, b)| m.max((a.abs() - b.abs()).abs())) < 1.0e-9
                };
                let own = indices.iter().position(same).unwrap();
                let (a, b) = (alone[0].intensity[r], made[0].intensity[own]);
                assert!((a - b).abs() < 1.0e-9 * largest, "{hkl:?}: {a} {b}");
            }
        }
    }

    fn shell_beside(setup: Setup, parameters: usize) {
        let setup = shortened(with(setup, &[("S1", 1.3, 3)]));
        satellites_have_their_derivatives(&setup, parameters);
    }

    fn shortened(mut setup: Setup) -> Setup {
        let data = std::sync::Arc::make_mut(&mut setup.data);
        let first = data.two_theta[0];
        let end = first + 0.3 * (data.two_theta.last().unwrap() - first);
        let count = data.two_theta.partition_point(|x| *x < end);
        data.two_theta.truncate(count);
        data.intensity.truncate(count);
        setup
    }

    #[test]
    fn shells_beside_moments_have_their_derivatives() {
        shell_beside(directional(&[[0.13, 0.21, 0.37]], true), 54);
    }

    #[test]
    fn shells_beside_waves_have_their_derivatives_for_neutrons() {
        shell_beside(modulated(Radiation::Neutron), 92);
    }

    #[test]
    fn shells_beside_waves_have_their_derivatives_for_x_rays() {
        shell_beside(modulated(Radiation::XRay { polarization: 0.5 }), 83);
    }

    #[test]
    fn an_atom_with_a_moment_is_no_shell() {
        for setup in [
            directional(&[[0.13, 0.21, 0.37]], true),
            modulated(Radiation::Neutron),
        ] {
            let error = initial_parameters(&with(setup, &[("Pb1", 1.0, 0)])).unwrap_err();
            assert!(
                error.to_string().contains("no place for a moment"),
                "{error}"
            );
        }
    }

    #[test]
    fn strengths_of_bodies_have_their_derivatives() {
        let bodies = |mut setup: Setup| {
            let (z, x) = ([0.0, 1.0, 1.0], [1.0, 0.0, 0.0]);
            let cylinder = Solid::Cylinder {
                radii: [0.7, 1.4],
                length: 2.1,
                z,
                x,
            };
            let radii = [0.8, 1.3, 0.5];
            let own = [("O1", Solid::Ellipsoid { radii, z, x }), ("S1", cylinder)];
            setup.phases[0].shells = own.map(|(label, own)| (label.into(), own.into())).into();
            setup
        };
        let own = 3 + 9 + 3 + 3 + 3;
        for (setup, displacements) in cases().into_iter().zip([13, 8, 13, 8]) {
            satellites_have_their_derivatives(&bodies(setup), own + displacements);
        }
        let mut setup = shortened(directional(&[[0.13, 0.21, 0.37]], true));
        setup.phases[0].shells = [("S1".into(), Solid::Ball { radius: 0.9 }.into())].into();
        satellites_have_their_derivatives(&setup, 39);
    }

    #[test]
    fn strengths_of_shells_have_their_derivatives() {
        // Without a symmetry of the site: 3 + 5 + 7 coefficients.
        let own = 3 + 9 + 3 + (1 + 15) + 1;
        for (setup, displacements) in cases().into_iter().zip([13, 8, 13, 8]) {
            let setup = with(setup, &[("O1", 1.3, 3), ("S1", 0.9, 0)]);
            satellites_have_their_derivatives(&setup, own + displacements);
        }
    }
}
