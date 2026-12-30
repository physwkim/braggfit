//! G(r) of the phases in place of a diffraction pattern.

use super::*;
use crate::engine::Image;
use crate::engine::paired::Part;
use crate::engine::pairs::{self, Alike, Atom, Bound, Crystal, Shift, Thermal, Which};

/// Relative change of a cell parameter for the slopes of the reciprocal lengths.
const CELL_STEP: f64 = 1.0e-5;

/// An operation that makes one atom of an orbit, with the rotation of its shifts.
struct Mover {
    apply: phasesmith_crystallography::SymmetryOperation,
    rotation: [[f64; 3]; 3],
}

impl Mover {
    fn vector(&self, v: [f64; 3]) -> [f64; 3] {
        self.rotation
            .map(|row| row.iter().zip(v).map(|(r, v)| r * v).sum())
    }

    /// U_ij of a CIF: a*_j R_ij / a*_i takes the place of R_ij.
    fn tensor(&self, u: [f64; 6], lengths: [f64; 3]) -> [f64; 6] {
        let r: [[f64; 3]; 3] = std::array::from_fn(|i| {
            std::array::from_fn(|j| self.rotation[i][j] * lengths[j] / lengths[i])
        });
        let u = displacement::matrix(u);
        INDICES.map(|(i, j)| {
            let along = |k: usize| (0..3).map(|l| u[k][l] * r[j][l]).sum::<f64>();
            (0..3).map(|k| r[i][k] * along(k)).sum()
        })
    }
}

/// The atoms of the cell of one phase, and what they are made of.
struct Contents {
    crystal: Crystal,
    /// By atom.
    sites: Vec<usize>,
    movers: Vec<Mover>,
    lengths: [f64; 3],
}

impl Contents {
    /// Every pair within a molecule and its images by the group, from the first atoms.
    fn bind(
        &mut self,
        molecule: &[(usize, Image)],
        group: &phasesmith_crystallography::SpaceGroup,
        xyz: &[[f64; 3]],
    ) {
        for operation in group.operations() {
            let (rotation, translation) = (operation.rotation(), operation.translation());
            // The atom of the cell that is each one, and how many cells away.
            let found: Vec<(usize, [i32; 3])> = (molecule.iter())
                .map(|(site, image)| {
                    let own = image.place(xyz[*site]);
                    let place: [f64; 3] = std::array::from_fn(|i| {
                        let turned = (0..3).map(|k| f64::from(rotation[i][k]) * own[k]);
                        turned.sum::<f64>() + translation[i].as_f64()
                    });
                    let apart = |atom: usize| -> [f64; 3] {
                        let own = self.crystal.atoms[atom].xyz;
                        std::array::from_fn(|i| place[i] - own[i])
                    };
                    let off = |atom: usize| -> f64 {
                        apart(atom).iter().map(|v| (v - v.round()).abs()).sum()
                    };
                    let own = (0..self.sites.len()).filter(|&atom| self.sites[atom] == *site);
                    let atom = own.min_by(|a, b| off(*a).total_cmp(&off(*b)));
                    let atom = atom.expect("a site has an atom");
                    (atom, apart(atom).map(|v| v.round() as i32))
                })
                .collect();
            for (i, (one, from)) in found.iter().enumerate() {
                if self.crystal.atoms[*one].equivalents == 0 {
                    continue;
                }
                for (_, (other, to)) in found.iter().enumerate().filter(|(j, _)| *j != i) {
                    self.crystal.bound.push(Bound {
                        ends: [*one, *other],
                        cells: std::array::from_fn(|i| to[i] - from[i]),
                    });
                }
            }
        }
    }
}

fn lengths(cell: [f64; 6]) -> Result<[f64; 3], EngineError> {
    let geometry = crate::engine::model::unit_cell(cell)
        .geometry()
        .map_err(upstream)?;
    Ok(displacement::reciprocal_lengths(&geometry))
}

impl Model<'_> {
    pub(super) fn paired(
        &self,
        params: &Params,
        slots: &[Slot],
    ) -> Result<Evaluation, EngineError> {
        let own = self.terms.paired().expect("asked before");
        let r = &self.setup.data.two_theta;
        let values = self.values(params)?.terms;
        let parts = own.parts();
        let mut y = vec![0.0; r.len()];
        let mut columns = vec![vec![0.0; r.len()]; slots.len()];
        for (p, phase) in self.setup.phases.iter().enumerate() {
            let scale = value(params, &format!("{}/scale", phase.name))?;
            let contents = self.cell_contents(p, params)?;
            let terms = self.pair_terms(p, &values);
            let mut wanted = Vec::new();
            let mut places = Vec::new();
            for (place, slot) in slots.iter().enumerate() {
                if let Some(which) = self.which(p, *slot, &parts, &contents, params)? {
                    wanted.push(which);
                    places.push(place);
                }
            }
            let curve = pairs::calculate(&contents.crystal, &terms, r, &wanted)
                .map_err(|text| unsupported(format!("{}: {text}", phase.name)))?;
            for (y, own) in y.iter_mut().zip(&curve.value) {
                *y += scale * own;
            }
            for (place, slope) in places.into_iter().zip(&curve.slopes) {
                for (y, own) in columns[place].iter_mut().zip(slope) {
                    *y += scale * own;
                }
            }
            for (slot, column) in slots.iter().zip(&mut columns) {
                if matches!(slot, Slot::Scale(own) if *own == p) {
                    column.clone_from(&curve.value);
                }
            }
        }
        let column = |values| Column { start: 0, values };
        Ok(Evaluation {
            y,
            background: vec![0.0; r.len()],
            columns: columns.into_iter().map(column).collect(),
            reflections: Vec::new(),
        })
    }

    /// By [`crate::engine::Terms::values`].
    fn pair_terms(&self, p: usize, values: &[f64]) -> pairs::Terms {
        let own = self.terms.paired().expect("asked before");
        let parts = own.parts();
        let correlation = own.correlation(p, values);
        let of = |part: Part| {
            let place = parts.iter().position(|own| *own == part);
            values[place.expect("always there")]
        };
        pairs::Terms {
            delta1: correlation.delta1,
            delta2: correlation.delta2,
            ratio: correlation.ratio,
            sharpening: correlation.sharpening,
            within: own.spec().within,
            qbroad: of(Part::Qbroad),
            qdamp: of(Part::Qdamp),
            qmax: own.spec().qmax,
            diameter: correlation.diameter,
            degree: correlation.degree,
            thickness: correlation.thickness,
        }
    }

    /// The pairs of each phase less than `reach` (Å) apart; `None` for a pattern that is no G(r).
    pub(crate) fn listed_pairs(
        &self,
        params: &Params,
        reach: f64,
    ) -> Result<Option<Vec<Vec<Alike>>>, EngineError> {
        if self.terms.paired().is_none() {
            return Ok(None);
        }
        let values = self.values(params)?.terms;
        let phases = self.setup.phases.iter().enumerate();
        let found = phases.map(|(p, phase)| {
            let contents = self.cell_contents(p, params)?;
            let terms = self.pair_terms(p, &values);
            pairs::list(&contents.crystal, &terms, &contents.sites, reach)
                .map_err(|text| unsupported(format!("{}: {text}", phase.name)))
        });
        found.collect::<Result<_, _>>().map(Some)
    }

    fn cell_contents(&self, p: usize, params: &Params) -> Result<Contents, EngineError> {
        let phase = &self.phases[p];
        let cell = self.cell(p, params)?;
        let lengths = lengths(cell)?;
        let xyz = self.coordinates(p, params)?;
        let occupancy = self.site_values(p, params, "occ")?;
        let displacements = self.displacements(p, params)?;
        let weights = phase.scattering.evaluate(&[0.0], 0.0)?.real;
        let mut contents = Contents {
            crystal: Crystal {
                cell,
                atoms: Vec::new(),
                bound: Vec::new(),
            },
            sites: Vec::new(),
            movers: Vec::new(),
            lengths,
        };
        for (s, site) in phase.sites.iter().enumerate() {
            let movers = movers(phase.lattice.space_group(), site.reference);
            let count = movers.len() as u32;
            for (i, mover) in movers.into_iter().enumerate() {
                contents.crystal.atoms.push(Atom {
                    xyz: mover.apply.apply_fractional(xyz[s]),
                    occupancy: occupancy[s],
                    weight: weights[s],
                    equivalents: if i == 0 { count } else { 0 },
                    thermal: match displacements[s] {
                        Displacement::Isotropic(u) => Thermal::Isotropic(u),
                        Displacement::Anisotropic(u) => {
                            Thermal::Anisotropic(mover.tensor(u, lengths))
                        }
                    },
                });
                contents.sites.push(s);
                contents.movers.push(mover);
            }
        }
        for molecule in self.terms.paired().expect("asked before").molecules(p) {
            let group = phase.lattice.space_group();
            contents.bind(molecule, group, &xyz);
        }
        let bound = &mut contents.crystal.bound;
        bound.sort_unstable();
        bound.dedup();
        Ok(contents)
    }

    /// What a parameter changes in the curve of phase `p`, besides its scale.
    fn which(
        &self,
        p: usize,
        slot: Slot,
        parts: &[Part],
        contents: &Contents,
        params: &Params,
    ) -> Result<Option<Which>, EngineError> {
        // Of every atom of a site.
        let of_site = |site: usize, shift: &dyn Fn(&Mover) -> Shift| {
            let atoms = contents.sites.iter().zip(&contents.movers).enumerate();
            let own = atoms.filter(|(_, (s, _))| **s == site);
            Which::Structure {
                cell: [0.0; 6],
                atoms: own
                    .map(|(atom, (_, mover))| Shift {
                        atom,
                        ..shift(mover)
                    })
                    .collect(),
            }
        };
        let phase = &self.phases[p];
        Ok(match slot {
            Slot::Term(i) => match parts[i] {
                Part::Qdamp => Some(Which::Qdamp),
                Part::Qbroad => Some(Which::Qbroad),
                Part::Delta1(own) => (own == p).then_some(Which::Delta1),
                Part::Delta2(own) => (own == p).then_some(Which::Delta2),
                Part::Ratio(own) => (own == p).then_some(Which::Ratio),
                Part::Sharpening(own) => (own == p).then_some(Which::Sharpening),
                Part::Diameter(own) => (own == p).then_some(Which::Diameter),
                Part::Thickness(own) => (own == p).then_some(Which::Thickness),
            },
            Slot::Lattice(own, j) if own == p => {
                let values = self.lattice_values(p, params)?;
                let jacobian = phase.lattice.cell_jacobian(&values).map_err(upstream)?;
                let cell = std::array::from_fn(|c| jacobian[c * values.len() + j]);
                Some(Which::Structure {
                    cell,
                    atoms: self.turned(p, params, contents, cell)?,
                })
            }
            Slot::Coordinate(own, s, k) if own == p => Some(of_site(s, &|mover| Shift {
                xyz: mover.vector(phase.sites[s].directions[k].1),
                ..Shift::default()
            })),
            Slot::Occupancy(own, s) if own == p => Some(of_site(s, &|_| Shift {
                occupancy: 1.0,
                ..Shift::default()
            })),
            Slot::UIso(own, s) if own == p => Some(of_site(s, &|_| Shift {
                displacement: [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                ..Shift::default()
            })),
            Slot::UAniso(own, s, k) if own == p => {
                let tensors = phase.sites[s].tensors.as_ref().expect("it has the slot");
                Some(of_site(s, &|mover| Shift {
                    displacement: mover.tensor(tensors[k].1, contents.lengths),
                    ..Shift::default()
                }))
            }
            _ => None,
        })
    }

    /// The tensors of the images change with the cell where an operation takes one axis to another
    /// of a different reciprocal length.
    fn turned(
        &self,
        p: usize,
        params: &Params,
        contents: &Contents,
        by: [f64; 6],
    ) -> Result<Vec<Shift>, EngineError> {
        let cell = contents.crystal.cell;
        let largest = (by.iter().zip(cell)).fold(0.0_f64, |most, (by, c)| most.max(by.abs() / c));
        if largest == 0.0 {
            return Ok(Vec::new());
        }
        let step = CELL_STEP / largest;
        let at = |sign: f64| lengths(std::array::from_fn(|c| cell[c] + sign * step * by[c]));
        let (up, down) = (at(1.0)?, at(-1.0)?);
        let displacements = self.displacements(p, params)?;
        let atoms = contents.sites.iter().zip(&contents.movers).enumerate();
        let moved = atoms.filter_map(|(atom, (&site, mover))| {
            let Displacement::Anisotropic(u) = displacements[site] else {
                return None;
            };
            let (up, down) = (mover.tensor(u, up), mover.tensor(u, down));
            Some(Shift {
                atom,
                displacement: std::array::from_fn(|i| (up[i] - down[i]) / (2.0 * step)),
                ..Shift::default()
            })
        });
        Ok(moved.collect())
    }
}

/// One operation for each atom that the group makes of the one at `xyz`.
fn movers(group: &phasesmith_crystallography::SpaceGroup, xyz: [f64; 3]) -> Vec<Mover> {
    let mut places: Vec<[f64; 3]> = Vec::new();
    let mut movers = Vec::new();
    for operation in group.operations() {
        let image = operation.apply_fractional(xyz);
        let same = |other: &[f64; 3]| {
            image.iter().zip(other).all(|(a, b)| {
                let distance = (a - b).rem_euclid(1.0);
                distance.min(1.0 - distance) <= COORDINATE_TOLERANCE
            })
        };
        if places.iter().any(same) {
            continue;
        }
        places.push(image);
        movers.push(Mover {
            rotation: operation.rotation().map(|row| row.map(f64::from)),
            apply: *operation,
        });
    }
    movers
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::super::tests::check_params;
    use super::*;
    use crate::engine::{
        Control, Experiment, Line, Member, Molecule, PairDistribution, Sampling, Sheet, Sphere,
        State, Status, Weighting, calculate, calculate_all, initial_parameters, rietveld,
    };

    fn phase(name: &str, cell: [f64; 6], group: &str, sites: &str, tensors: &str) -> Phase {
        let [a, b, c, alpha, beta, gamma] = cell;
        let mut text = format!(
            "data_{name}\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
             _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
             {group}\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
             _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
             _atom_site_U_iso_or_equiv\n_atom_site_adp_type\n{sites}\n"
        );
        if !tensors.is_empty() {
            text += &format!(
                "loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n\
                 _atom_site_aniso_U_33\n_atom_site_aniso_U_23\n_atom_site_aniso_U_13\n\
                 _atom_site_aniso_U_12\n{tensors}\n"
            );
        }
        Phase::from_cif_text(name, text.into()).unwrap()
    }

    fn named(group: &str) -> String {
        format!("_symmetry_space_group_name_H-M '{group}'")
    }

    fn corundum() -> Phase {
        phase(
            "corundum",
            [4.76, 4.76, 12.99, 90.0, 90.0, 120.0],
            &named("R -3 c"),
            "Al Al 0 0 0.3522 1 0.004 Uani\nO O 0.3063 0 0.25 1 0.005 Uani",
            "Al 0.004 0.004 0.006 0 0 0.002\nO 0.005 0.006 0.007 0.001 0.0005 0.003",
        )
    }

    fn mixed() -> Phase {
        phase(
            "mixed",
            [5.1, 5.6, 6.9, 90.0, 103.0, 90.0],
            &named("P 1 21/c 1"),
            "Zr Zr 0.27 0.04 0.21 0.7 0.005 Uiso\nTi Ti 0.27 0.04 0.21 0.3 0.007 Uiso\n\
             O O 0.07 0.33 0.34 1 0.009 Uani",
            "O 0.009 0.012 0.007 0.001 0.002 -0.0015",
        )
    }

    fn setup(phases: Vec<Phase>, radiation: Radiation, own: PairDistribution) -> Setup {
        let r: Vec<f64> = (0..460).map(|i| 1.2 + 0.03 * f64::from(i)).collect();
        let term = TermSpec::PairDistribution(own).build(&phases).unwrap();
        Setup {
            data: Arc::new(crate::io::Pattern {
                intensity: vec![1.0; r.len()],
                sigma: None,
                two_theta: r,
            }),
            sampling: Sampling::Point,
            weighting: Some(Weighting::Unit),
            lines: vec![Line::sharp(1.0)],
            radiation,
            axial: None,
            radius_mm: None,
            shape: None,
            phases,
            background_terms: 0,
            background_parts: Vec::new(),
            background_filter: None,
            background_least: None,
            max_iterations: 100,
            terms: vec![term],
        }
    }

    fn both(radiation: Radiation) -> (Setup, Params) {
        let own = PairDistribution {
            qmax: Some(21.0),
            within: 2.4,
            molecules: Vec::new(),
            exponential: false,
            spheres: vec![Sphere {
                phase: 1,
                diameter: 31.0,
                degree: Some(5),
            }],
            sheets: vec![Sheet {
                phase: 0,
                thickness: 14.0,
            }],
        };
        let setup = setup(vec![corundum(), mixed()], radiation, own);
        let mut params = initial_parameters(&setup).unwrap();
        for (name, value) in [
            ("pattern/qdamp", 0.04),
            ("pattern/qbroad", 0.02),
            ("corundum/scale", 0.6),
            ("corundum/delta2", 1.1),
            ("corundum/ratio", 0.9),
            ("mixed/scale", 0.4),
            ("mixed/delta1", 0.5),
            ("mixed/ratio", 0.8),
        ] {
            params.get_mut(name).expect(name).value = value;
        }
        (setup, params)
    }

    #[test]
    fn derivatives_match_finite_differences() {
        for radiation in [Radiation::Neutron, Radiation::XRay { polarization: 0.5 }] {
            let (setup, params) = both(radiation);
            check_params(&setup, params, &Intensities::Structure, true, 2.0e-5);
        }
    }

    fn molecule(phase: usize, atoms: &[&str]) -> Molecule {
        let atoms = atoms.iter().map(|&atom| atom.to_owned()).collect();
        Molecule { phase, atoms }
    }

    #[test]
    fn derivatives_hold_within_molecules() {
        let own = PairDistribution {
            qmax: Some(21.0),
            molecules: vec![molecule(0, &["Al", "O"]), molecule(1, &[])],
            exponential: true,
            ..PairDistribution::default()
        };
        let setup = setup(vec![corundum(), mixed()], Radiation::Neutron, own);
        let mut params = initial_parameters(&setup).unwrap();
        for (name, value) in [
            ("pattern/qdamp", 0.04),
            ("pattern/qbroad", 0.02),
            ("corundum/sharpening", 0.9),
            ("mixed/sharpening", 1.3),
        ] {
            params.get_mut(name).expect(name).value = value;
        }
        check_params(&setup, params, &Intensities::Structure, true, 2.0e-5);
    }

    /// The nearest pairs of corundum, 1.85 Å apart where the next ones are 1.97 Å apart.
    #[test]
    fn the_group_makes_every_molecule_of_one() {
        let short = molecule(0, &["Al", "O x-y-2/3,x-1/3,z+1/6"]);
        for exponential in [false, true] {
            let [near, bound] = [(1.9, vec![]), (0.0, vec![short.clone()])].map(|own| {
                let own = PairDistribution {
                    within: own.0,
                    molecules: own.1,
                    exponential,
                    ..PairDistribution::default()
                };
                let setup = setup(vec![corundum()], Radiation::Neutron, own);
                let mut params = initial_parameters(&setup).unwrap();
                let name = if exponential { "sharpening" } else { "ratio" };
                let name = format!("corundum/{name}");
                let wide = calculate(&setup, &params).unwrap().calculated;
                params.get_mut(&name).expect(&name).value = 0.6;
                let calculated = calculate(&setup, &params).unwrap().calculated;
                assert!(
                    calculated
                        .iter()
                        .zip(wide)
                        .any(|(a, b)| (a - b).abs() > 0.1)
                );
                calculated
            });
            assert!((near.iter().zip(bound)).all(|(a, b)| (a - b).abs() < 1.0e-9));
        }
    }

    #[test]
    fn a_phase_has_particles_of_one_form() {
        let sheet = |phase, thickness| Sheet { phase, thickness };
        for (sheets, wanted) in [
            (vec![sheet(0, 20.0)], "not both"),
            (vec![sheet(1, 0.0)], "above 0"),
            (vec![sheet(1, 20.0), sheet(1, 30.0)], "two thicknesses"),
            (vec![sheet(3, 20.0)], "phase 3"),
        ] {
            let own = PairDistribution {
                spheres: vec![Sphere {
                    phase: 0,
                    diameter: 40.0,
                    degree: None,
                }],
                sheets,
                ..PairDistribution::default()
            };
            let refused = TermSpec::PairDistribution(own).build(&[corundum(), mixed()]);
            let refused = refused.err().unwrap().to_string();
            assert!(refused.contains(wanted), "{refused}");
        }
    }

    #[test]
    fn a_molecule_has_two_atoms_of_the_phase() {
        for (own, wanted) in [
            (molecule(0, &["Al"]), "two atoms"),
            (molecule(0, &["Al", "N"]), "no atom N"),
            (molecule(3, &[]), "phase 3"),
        ] {
            let own = PairDistribution {
                molecules: vec![own],
                ..PairDistribution::default()
            };
            let refused = TermSpec::PairDistribution(own).build(&[corundum()]);
            let refused = refused.err().unwrap().to_string();
            assert!(refused.contains(wanted), "{refused}");
        }
    }

    #[test]
    fn an_amplitude_moves_the_atoms_tied_to_it() {
        let (mut setup, _) = both(Radiation::Neutron);
        let names = vec!["Q".to_owned()];
        let term = TermSpec::ModeAmplitudes { phase: 1, names };
        setup.terms.push(term.build(&setup.phases).unwrap());
        let mut params = both(Radiation::Neutron).1;
        let amplitude = initial_parameters(&setup).unwrap()["mixed/amplitude_Q"].clone();
        params.insert("mixed/amplitude_Q".to_owned(), amplitude);
        let tie = crate::engine::Formula::parse("0.07 + 0.5 * {mixed/amplitude_Q}").unwrap();
        params.get_mut("mixed/O/x").unwrap().state = State::Tied(tie);
        params.get_mut("mixed/amplitude_Q").unwrap().value = 0.02;
        let curve = calculate(&setup, &params).unwrap().calculated;
        Arc::make_mut(&mut setup.data).intensity = curve;
        let start = params.get_mut("mixed/amplitude_Q").unwrap();
        (start.value, start.state) = (
            0.0,
            State::Free {
                min: None,
                max: None,
            },
        );
        let found = rietveld(&setup, &params, &Control::default()).unwrap();
        let value = found.params["mixed/amplitude_Q"].value;
        assert!((value - 0.02).abs() < 1.0e-6, "{value}");
    }

    fn reciprocal([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [f64; 3] {
        let [ca, cb, cg] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
        let volume = (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).sqrt();
        let sine = |cosine: f64| (1.0 - cosine * cosine).sqrt() / volume;
        [sine(ca) / a, sine(cb) / b, sine(cg) / c]
    }

    /// The same crystal by its centred cell and by the primitive one of a, (a + b)/2 and c, whose
    /// twofold axis takes a tensor to one of other components.
    #[test]
    fn an_oblique_choice_of_axes_changes_nothing() {
        let centred = [7.0, 5.0, 6.0, 90.0, 108.0, 90.0];
        let half = 0.5 * 7.0_f64.hypot(5.0);
        let leaning = 3.5 / half * 108.0_f64.to_radians().cos();
        let primitive = [
            7.0,
            half,
            6.0,
            leaning.acos().to_degrees(),
            108.0,
            (3.5 / half).acos().to_degrees(),
        ];
        let u = [
            [0.006, 0.0015, 0.002],
            [0.0015, 0.009, 0.001],
            [0.002, 0.001, 0.005],
        ];
        let turn = [[1.0, -1.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.0]];
        let (old, new) = (reciprocal(centred), reciprocal(primitive));
        let turned = |i: usize, j: usize| {
            let mut sum = 0.0;
            for k in 0..3 {
                for l in 0..3 {
                    sum += turn[i][k] * u[k][l] * old[k] * old[l] * turn[j][l];
                }
            }
            sum / (new[i] * new[j])
        };
        let tensor = |of: &dyn Fn(usize, usize) -> f64| {
            let pairs = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];
            let values = pairs.map(|(i, j)| format!(" {}", of(i, j)));
            format!("Fe{}", values.concat())
        };
        let curve = |cell, group: &str, at: &str, tensor: String| {
            let atom = format!("Fe Fe {at} 1 0.006 Uani");
            let phase = phase("g", cell, group, &atom, &tensor);
            let setup = setup(vec![phase], Radiation::Neutron, PairDistribution::default());
            let params = initial_parameters(&setup).unwrap();
            calculate(&setup, &params).unwrap().calculated
        };
        let by_centred = curve(
            centred,
            &named("C 1 2 1"),
            "0.1 0.2 0.3",
            tensor(&|i, j| u[i][j]),
        );
        let operations = "loop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\n-x-y,y,-z";
        let by_primitive = curve(primitive, operations, "-0.1 0.4 0.3", tensor(&turned));
        let highest = by_centred.iter().fold(0.0_f64, |most, y| most.max(y.abs()));
        for (centred, primitive) in by_centred.iter().zip(&by_primitive) {
            // The two asymmetric units need not hold the same number of atoms, but the scale is
            // of G, not of a cell.
            assert!(
                (centred - primitive).abs() < 1.0e-8 * highest,
                "{centred} {primitive}"
            );
        }
    }

    fn observed(setup: &mut Setup, params: &Params, sigma: f64) {
        let mut data = (*setup.data).clone();
        data.intensity = calculate(&*setup, params).unwrap().calculated;
        data.sigma = Some(vec![sigma; data.intensity.len()]);
        setup.data = Arc::new(data);
        setup.weighting = Some(Weighting::Sqrt);
    }

    fn free(params: &mut Params, names: &[&str]) {
        for name in names {
            params.get_mut(*name).expect(name).state = State::Free {
                min: None,
                max: None,
            };
        }
    }

    /// The damping and broadening start at 0, where a curve does not change with them to first
    /// order.
    #[test]
    fn a_made_curve_gives_its_structure_back() {
        let own = PairDistribution {
            within: 2.4,
            ..PairDistribution::default()
        };
        let mut setup = setup(vec![corundum()], Radiation::Neutron, own);
        let start = initial_parameters(&setup).unwrap();
        let mut truth = start.clone();
        let wanted = [
            ("pattern/qdamp", 0.05),
            ("pattern/qbroad", 0.03),
            ("corundum/scale", 0.7),
            ("corundum/delta2", 1.3),
            ("corundum/ratio", 0.85),
            ("corundum/a", 4.77),
            ("corundum/c", 12.96),
            ("corundum/Al/z", 0.3535),
            ("corundum/O/x", 0.3085),
        ];
        for (name, value) in wanted {
            truth.get_mut(name).expect(name).value = value;
        }
        observed(&mut setup, &truth, 0.01);
        let mut params = start;
        free(&mut params, &wanted.map(|(name, _)| name));
        let outcome = rietveld(&setup, &params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        for (name, value) in wanted {
            let found = outcome.params[name].value;
            assert!(
                (found - value).abs() < 1.0e-4 * value,
                "{name} {found} {value}"
            );
        }
    }
    #[test]
    fn a_diffraction_pattern_and_a_curve_share_a_phase() {
        let own = PairDistribution::default();
        let mut curve = setup(vec![corundum()], Radiation::Neutron, own);
        let mut powder = curve.clone();
        powder.terms.clear();
        let two_theta: Vec<f64> = (0..2200).map(|i| 20.0 + 0.04 * f64::from(i)).collect();
        powder.data = Arc::new(crate::io::Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        });
        (powder.lines, powder.background_terms) = (vec![Line::sharp(1.54)], 1);
        curve.weighting = Some(Weighting::Unit);
        let member = |name: &str, setup| Member {
            name: name.into(),
            weight: 1.0,
            setup,
        };
        let mut both = Experiment {
            patterns: vec![member("bragg", powder), member("pairs", curve)],
            restraints: Vec::new(),
            restraints_by_chi2: false,
            bodies: Vec::new(),
        };
        let start = initial_parameters(&both).unwrap();
        let mut truth = start.clone();
        let wanted = [
            ("corundum/a", 4.768),
            ("corundum/c", 12.97),
            ("corundum/Al/z", 0.3531),
            ("corundum/O/x", 0.3078),
            ("bragg/corundum/scale", 2.0),
            ("bragg/zero", 0.013),
            ("bragg/W", 0.02),
            ("pairs/corundum/scale", 0.8),
            ("pairs/corundum/delta2", 1.2),
            ("pairs/qdamp", 0.045),
        ];
        for (name, value) in wanted {
            truth.get_mut(name).expect(name).value = value;
        }
        let made = calculate_all(&both, &truth).unwrap();
        for (member, made) in both.patterns.iter_mut().zip(made) {
            let mut data = (*member.setup.data).clone();
            data.intensity = made.calculated;
            let highest = data.intensity.iter().copied().fold(0.0, f64::max);
            data.sigma = Some(vec![1.0e-3 * highest; data.intensity.len()]);
            member.setup.data = Arc::new(data);
            member.setup.weighting = Some(Weighting::Sqrt);
        }
        let mut params = start;
        params.get_mut("bragg/W").unwrap().value = 0.025;
        params.get_mut("bragg/corundum/scale").unwrap().value = 1.7;
        free(&mut params, &wanted.map(|(name, _)| name));
        let outcome = rietveld(&both, &params, &Control::default()).unwrap();
        assert_eq!(outcome.status, Status::Converged);
        for (name, value) in wanted {
            let mut values = outcome.values.iter();
            let found = values.find(|own| own.name == name).expect(name);
            let off = (found.value - value) / found.esd.expect(name);
            assert!(off.abs() < 0.01, "{name} is {off} esds off");
        }
        assert_eq!(outcome.warnings, [""; 0]);
        assert!(outcome.patterns[1].fractions.is_empty());
    }

    #[test]
    fn what_a_curve_cannot_have_is_refused() {
        type Change = fn(&mut Setup);
        let changes: [(Change, &str); 7] = [
            (|own| own.background_terms = 1, "cannot have a background"),
            (
                |own| own.radiation = Radiation::Electron,
                "cannot have electrons",
            ),
            (
                |own| own.radius_mm = Some(200.0),
                "cannot have a specimen displacement",
            ),
            (
                |own| own.phases[0].lebail = true,
                "cannot have a phase without a structure",
            ),
            (
                |own| own.weighting = Some(Weighting::Sqrt),
                "cannot have the weights of counts",
            ),
            (
                |own| {
                    let march = TermSpec::OverallDisplacement { phase: 0, b: 0.1 };
                    own.terms.push(march.build(&own.phases).unwrap());
                },
                "cannot have corrections",
            ),
            (
                |own| {
                    let mut data = (*own.data).clone();
                    data.two_theta[0] = 0.0;
                    own.data = Arc::new(data);
                },
                "must rise from above 0",
            ),
        ];
        for (change, expected) in changes {
            let own = PairDistribution::default();
            let mut setup = setup(vec![corundum()], Radiation::Neutron, own);
            change(&mut setup);
            let error = initial_parameters(&setup).unwrap_err().to_string();
            assert!(error.contains(expected), "{error}");
        }
    }
}
