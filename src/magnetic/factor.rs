use crate::magnetic::cell::{Cell, apply, determinant, dot, form, matrix};
use crate::magnetic::operation::{
    self, Member, Rotation, inverse, is_self_opposite, rotate, turn, turn_moment,
};
use crate::magnetic::reflection::vector;
use crate::magnetic::rounding::Summands;
use crate::magnetic::structure::{amplitude, fits};
use crate::magnetic::{
    Atom, Displacement, Error, FormFactor, Operation, Parameter, Part, Reflection, Strength,
    Structure,
};
use num_complex::Complex64;
use std::f64::consts::{PI, TAU};

/// Scattering length of one Bohr magneton, γr₀/2, in fm.
pub const LENGTH_PER_MAGNETON: f64 = 1.913_042_73 * 2.817_940_320_5 / 2.0;

/// Of the components of an anisotropic U.
pub(crate) const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];

pub(crate) type Moments = [Complex64; 3];

/// What an atom adds to its form factor where the density of its moment is not the same in all
/// directions.
#[derive(Clone, Debug, PartialEq)]
pub struct Aspherical {
    pub value: Complex64,
    /// By the indices of the scattering vector, the cell kept.
    pub by_index: [Complex64; 3],
    /// By a, b, c, α, β, γ, the indices kept.
    pub by_cell: [Complex64; 6],
    /// By the parameters of the density.
    pub by_own: Vec<Complex64>,
}

/// What has an [`Aspherical`] for an atom and a scattering vector as that atom sees it, with the
/// number of parameters that each atom has there.
#[derive(Clone, Copy)]
pub struct Shapes<'a, F> {
    pub counts: &'a [usize],
    pub at: F,
}

/// Of no atom.
pub type NoShapes = Shapes<'static, fn(usize, [f64; 3]) -> Option<Aspherical>>;

impl NoShapes {
    pub const NONE: Self = Shapes {
        counts: &[],
        at: |_, _| None,
    };
}

/// What the spin of the neutrons brings in, for h = k_f − k_i and F = Σ exp(2πi h·r) of h = hkl + k.
/// The derivatives are in the order of [`Strength::intensity_by`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Polarized {
    /// F⊥ along the polarization (fm), for one reflection.
    pub along: Complex64,
    pub along_by: Vec<Complex64>,
    /// −i P·(F⊥* × F⊥) of the unit polarization P (fm²).
    pub handed: f64,
    pub handed_by: Vec<f64>,
}

/// F itself, not its part across the scattering vector, to the unit polarization P; the derivatives
/// as in [`Polarized`].
#[derive(Clone, Debug, PartialEq)]
pub struct Standing {
    /// F·P (fm)
    pub along: Complex64,
    pub along_by: Vec<Complex64>,
    /// |F|² (fm²)
    pub square: f64,
    pub square_by: Vec<f64>,
    /// Of an amplitude (fm), where its terms cancel.
    pub rounding: f64,
}

/// How the magnetic structure of a domain comes from the given one; nuclei, indices and
/// propagation vectors stay.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Domain {
    /// By rows in the axes of the cell.
    pub rotation: [[i32; 3]; 3],
    /// Whether the rotation takes the whole arrangement, atoms and moments, after the operations;
    /// else it takes the coefficient given for each atom, before them.
    pub turns_atoms: bool,
    /// Whether every atom has the complex conjugate of the coefficient given for it, before the
    /// operations.
    pub conjugate: bool,
    /// Of [`crate::magnetic::Mode::domains`] from 1, or 0 for the amplitudes of the first domain; atoms with
    /// moments of their own have no others.
    pub amplitudes: usize,
}

const UNTURNED: Rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

impl Domain {
    pub const FIRST: Self = Self {
        rotation: UNTURNED,
        turns_atoms: false,
        conjugate: false,
        amplitudes: 0,
    };

    /// Of the arrangement, and of the coefficients in it.
    pub(crate) fn turns(&self) -> (Rotation, Rotation) {
        match self.turns_atoms {
            true => (self.rotation, UNTURNED),
            false => (UNTURNED, self.rotation),
        }
    }

    /// Whether the rotation takes a cell (Å and degrees) to itself.
    pub fn fits(&self, cell: [f64; 6]) -> Result<bool, Error> {
        let operation = Operation {
            rotation: self.rotation,
            translation: [0.0; 3],
            reverses_time: false,
            extra: Vec::new(),
        };
        Ok(fits(&operation, &Cell::new(cell)?))
    }
}

impl Structure {
    pub fn evaluate(&self, reflection: &Reflection) -> Strength {
        self.evaluate_with(reflection, &[], |_, _| None)
    }

    /// `density` takes the number of an atom and the scattering vector in indices as the atom
    /// itself sees it, whichever of its images scatters. `own` has the number of parameters of
    /// each density: `intensity_by` goes on with them, atom after atom, after
    /// [`Self::parameters`].
    pub fn evaluate_with(
        &self,
        reflection: &Reflection,
        own: &[usize],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
    ) -> Strength {
        self.evaluate_turned(reflection, &Domain::FIRST, own, density)
    }

    /// As [`Self::evaluate_with`], for the same indices in a domain. An arrangement that is turned
    /// by R has at q = h + k what the given one has at q·R.
    pub fn evaluate_turned(
        &self,
        reflection: &Reflection,
        domain: &Domain,
        own: &[usize],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
    ) -> Strength {
        self.both(reflection, domain, own, density, None).0
    }

    /// As [`Self::evaluate_with`], for a polarization along `field`, a direction in the cell.
    /// `None` where there is no such direction.
    pub fn polarized_with(
        &self,
        reflection: &Reflection,
        domain: &Domain,
        own: &[usize],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
        field: [f64; 3],
    ) -> Option<(Strength, Polarized)> {
        let (strength, polarized) = self.both(reflection, domain, own, density, Some(field));
        polarized.map(|(polarized, _)| (strength, polarized))
    }

    /// As [`Self::polarized_with`], with the spacing in place of the intensity of one scattering
    /// vector, for arrangements that keep their place to the field and not to the scattering vector.
    pub fn standing_with(
        &self,
        reflection: &Reflection,
        domain: &Domain,
        own: &[usize],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
        field: [f64; 3],
    ) -> Option<Standing> {
        let (_, polarized) = self.both(reflection, domain, own, density, Some(field));
        polarized.map(|(_, standing)| standing)
    }

    /// The Fourier coefficient ∫ M(r) exp(2πi q·r) dr of the moments over one cell (μB), along unit
    /// vectors parallel to a, b and c, for `q` that is a reciprocal lattice vector and the wave.
    /// `density` as in [`Self::evaluate_with`].
    pub fn coefficient(
        &self,
        wave: usize,
        q: [f64; 3],
        domain: &Domain,
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
    ) -> [Complex64; 3] {
        let square = self.cell.inverse_square(q);
        let still = vec![0.0; self.parameters().len()];
        let (moved, coefficient) = domain.turns();
        let seen = Seen {
            wave,
            q: turn(q, &moved),
            moved,
            coefficient,
            conjugate: domain.conjugate,
        };
        let (total, _, _) = self.sum(&seen, square, &still, &[], density);
        turn_moment(&moved, total, self.cell.lengths).map(|own| half(self.model.waves[wave]) * own)
    }

    fn both(
        &self,
        reflection: &Reflection,
        domain: &Domain,
        own: &[usize],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
        field: Option<[f64; 3]>,
    ) -> (Strength, Option<(Polarized, Standing)>) {
        let field = field.filter(|field| form(&self.cell.metric, *field) > 0.0);
        let wave = reflection.wave;
        let k = self.model.waves[wave];
        let (moved, coefficient) = domain.turns();
        let q = turn(vector(reflection.hkl, k), &moved);
        let square = self.cell.inverse_square(q);
        let square_by: Vec<f64> = self
            .parameters()
            .iter()
            .map(|parameter| match *parameter {
                Parameter::Cell(i) => form(&self.cell.reciprocal_derivatives[i], q),
                Parameter::WaveVector { wave: w, axis } if w == wave => {
                    2.0 * dot(apply(&self.cell.reciprocal, q), moved[axis].map(f64::from))
                }
                _ => 0.0,
            })
            .collect();
        let seen = Seen {
            wave,
            q,
            moved,
            coefficient,
            conjugate: domain.conjugate,
        };
        let (total, total_by, terms) = self.sum(&seen, square, &square_by, own, density);
        let cause = |i: usize| match self.parameters().get(i) {
            Some(&Parameter::Cell(p)) => Cause::Cell(p),
            Some(&Parameter::WaveVector { wave: w, axis }) if w == wave => {
                Cause::Index(moved[axis].map(f64::from))
            }
            _ => Cause::Structure,
        };
        // Of an amplitude.
        let scale = half(k) * LENGTH_PER_MAGNETON;
        let polarized = field.map(|field| {
            // In the axes of the arrangement that is not turned.
            let field = rotate(&inverse(&moved), field);
            let changes = total_by.iter().enumerate().map(|(i, total)| Change {
                cause: cause(i),
                square: square_by.get(i).copied().unwrap_or(0.0),
                total,
            });
            let standing = Standing {
                rounding: scale * terms.rounding() * oblique(&self.cell, q, square),
                ..standing(&self.cell, field, &total, changes.clone(), scale)
            };
            let mut own = polarized(&self.cell, q, field, &total, changes, scale);
            // The moments turn as arrows, so that a mirror takes the product of two of them to the
            // opposite of its image.
            if operation::determinant(&moved) < 0 {
                own.handed = -own.handed;
                own.handed_by.iter_mut().for_each(|by| *by = -*by);
            }
            (own, standing)
        });
        let (perpendicular, perpendicular_by) = perpendicular(
            &self.cell,
            q,
            square,
            &total,
            total_by.iter().enumerate().map(|(i, total)| Change {
                cause: cause(i),
                square: square_by.get(i).copied().unwrap_or(0.0),
                total,
            }),
        );

        let scale = f64::from(reflection.multiplicity) * scale.powi(2);
        let rounding = terms.rounding() * oblique(&self.cell, q, square);
        let spacing = square.sqrt().recip();
        let strength = Strength {
            spacing,
            spacing_by: square_by
                .iter()
                .map(|by| -0.5 * by * spacing / square)
                .collect(),
            intensity: scale * perpendicular,
            intensity_by: perpendicular_by.iter().map(|by| scale * by).collect(),
            rounding: scale * rounding * rounding,
        };
        (strength, polarized)
    }

    /// The sum of the moments of the cell with their phases, its derivatives and its terms.
    fn sum(
        &self,
        seen: &Seen,
        square: f64,
        square_by: &[f64],
        counts: &[usize],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
    ) -> (Moments, Vec<Moments>, Summands) {
        let mut total = [Complex64::ZERO; 3];
        let mut terms = Summands::default();
        let mut first = square_by.len();
        let mut total_by = vec![[Complex64::ZERO; 3]; first + counts.iter().sum::<usize>()];
        let lengths = self.cell.lengths;
        let places: Vec<Place> = (self.members.iter())
            .map(|member| Place::new(member, seen, lengths))
            .collect();
        // The atoms of one site follow each other.
        let mut factor: Option<(&FormFactor, (f64, f64))> = None;
        for (number, atom) in self.model.atoms.iter().enumerate() {
            let of_atom = match factor {
                Some((form_factor, value)) if *form_factor == atom.form_factor => value,
                _ => atom.form_factor.at(0.25 * square),
            };
            factor = Some((&atom.form_factor, of_atom));
            for (member, place) in self.members.iter().zip(&places) {
                let turned = turn(seen.q, &member.rotation);
                self.add_image(
                    &Image {
                        number,
                        atom,
                        factor: of_atom,
                        turned,
                        density: density(number, turned),
                        first,
                        member,
                        place,
                        seen,
                    },
                    square_by,
                    (&mut total, &mut terms),
                    &mut total_by,
                );
            }
            first += counts.get(number).copied().unwrap_or(0);
        }
        (total, total_by, terms)
    }

    fn add_image(
        &self,
        image: &Image,
        square_by: &[f64],
        (total, terms): (&mut Moments, &mut Summands),
        total_by: &mut [Moments],
    ) {
        let &Image {
            number,
            atom,
            factor: (factor, slope),
            turned,
            ref density,
            first,
            member,
            place,
            seen,
        } = image;
        let &Seen {
            wave,
            q,
            moved,
            conjugate,
            ..
        } = seen;
        let k = self.model.waves[wave];
        let action = member.actions[wave];
        let turns = dot(turned, atom.position) + dot(q, member.translation) - member.delay(wave, k);
        let damping = damping(&self.cell, &atom.displacement, turned);
        let unit = self.shares[number] * damping.value * Complex64::cis(TAU * turns);
        let added = density.as_ref().map_or(Complex64::ZERO, |d| d.value);
        let scattered = (factor + added) * unit;
        let lengths = self.cell.lengths;
        let (given, quarter) = match (amplitude(&atom.moments[wave], k), conjugate) {
            (given, false) => (given, Complex64::I),
            (given, true) => (given.map(|c| c.conj()), -Complex64::I),
        };
        let turned_by = &place.turned_by;
        let moment = place.of(given);
        let full = atom.occupancy * scattered;
        add(total, full, &moment);
        let long = |moment: &Moments| moment.iter().map(|c| c.norm()).sum::<f64>();
        let size = self.shares[number] * damping.value * atom.occupancy;
        let size = size.abs() * (factor.abs() + added.norm());
        let sum = (0..3).map(|a| turned[a].abs() * atom.position[a].abs().max(1.0));
        terms.add(size * long(&given).max(long(&moment)), sum.sum(), 0);

        for (p, by) in self.cell.reciprocal_derivatives.iter().enumerate() {
            let added = density.as_ref().map_or(Complex64::ZERO, |d| d.by_cell[p]);
            let change = atom.occupancy * (0.25 * slope * square_by[p] + added) * unit
                + full * damping.by_reciprocal(by);
            add(&mut total_by[p], change, &moment);
        }
        for (edge, length) in lengths.into_iter().enumerate() {
            // lengths[i]/lengths[j] in the turned moment.
            let before = place.along(edge, given[edge]);
            add(&mut total_by[edge], -full / length, &before);
            total_by[edge][edge] += full / length * moment[edge];
        }
        let first_wave = 6 + 3 * wave;
        for (axis, by) in turned_by.iter().enumerate() {
            let along =
                dot(*by, atom.position) + dot(moved[axis].map(f64::from), member.translation);
            let phase = TAU * (along - action.along[axis]);
            let added = density.as_ref().map_or(Complex64::ZERO, |density| {
                (0..3).map(|a| by[a] * density.by_index[a]).sum()
            });
            let i = first_wave + axis;
            let change = atom.occupancy * (0.25 * slope * square_by[i] + added) * unit
                + full * Complex64::new(damping.by_index(*by), phase);
            add(&mut total_by[i], change, &moment);
        }
        let own = self.begins[number]..self.begins[number + 1];
        for (parameter, target) in (self.parameters()[own.clone()].iter()).zip(&mut total_by[own]) {
            let &Parameter::Atom { part, .. } = parameter else {
                continue;
            };
            match part {
                Part::Position(a) => {
                    add(target, full * Complex64::new(0.0, TAU * turned[a]), &moment)
                }
                Part::Occupancy => add(target, scattered, &moment),
                Part::Displacement(c) => add(target, damping.by_component[c] * full, &moment),
                Part::Real { wave: w, axis } if w == wave => {
                    add(target, full, &place.along(axis, Complex64::ONE));
                }
                Part::Imaginary { wave: w, axis } if w == wave => {
                    add(target, full, &place.along(axis, quarter));
                }
                Part::Real { .. } | Part::Imaginary { .. } => {}
            }
        }
        let by_own = density.iter().flat_map(|density| &density.by_own);
        for (target, by) in total_by[first..].iter_mut().zip(by_own) {
            add(target, atom.occupancy * by * unit, &moment);
        }
    }
}

/// −k has half of a wave whose opposite is another reflection.
pub(crate) fn half(k: [f64; 3]) -> f64 {
    if is_self_opposite(k) { 1.0 } else { 0.5 }
}

pub(crate) fn damping(cell: &Cell, displacement: &Displacement, h: [f64; 3]) -> Damping {
    const TWO: f64 = -2.0 * PI * PI;
    let (u, frame, by_component) = match *displacement {
        Displacement::Isotropic(u) => {
            let along = apply(&cell.reciprocal, h);
            let whole = [TWO * dot(along, h), 0.0, 0.0, 0.0, 0.0, 0.0];
            ([u, 0.0, 0.0, 0.0, 0.0, 0.0], Frame::Metric(along), whole)
        }
        Displacement::Anisotropic(u) => {
            let edges: [f64; 3] = std::array::from_fn(|a| cell.reciprocal[a][a].sqrt());
            let by_component = PAIRS.map(|(i, j)| {
                let twice = if i == j { TWO } else { 2.0 * TWO };
                twice * h[i] * h[j] * edges[i] * edges[j]
            });
            (u, Frame::Edges(edges), by_component)
        }
    };
    Damping {
        value: dot6(&by_component, &u).exp(),
        by_component,
        u,
        h,
        frame,
    }
}

/// How a parameter moves what [`perpendicular`] takes.
#[derive(Clone)]
pub(crate) struct Change<'a> {
    pub cause: Cause,
    pub square: f64,
    pub total: &'a Moments,
}

#[derive(Clone)]
pub(crate) enum Cause {
    Cell(usize),
    /// The change of q in indices.
    Index([f64; 3]),
    Structure,
}

/// |F⊥|² for F in components along unit vectors, and its derivatives as those of F·F* − |q·F|²/q²,
/// a difference that for F along q would leave the rounding of F·F*.
pub(crate) fn perpendicular<'a>(
    cell: &Cell,
    q: [f64; 3],
    square: f64,
    total: &Moments,
    changes: impl Iterator<Item = Change<'a>>,
) -> (f64, Vec<f64>) {
    let lengths = cell.lengths;
    let cosines = matrix(|i, j| cell.metric[i][j] / (lengths[i] * lengths[j]));
    let across: Moments = std::array::from_fn(|i| (0..3).map(|j| cosines[i][j] * total[j]).sum());
    let weights: [f64; 3] = std::array::from_fn(|a| q[a] / lengths[a]);
    let project =
        |moments: &Moments| -> Complex64 { (0..3).map(|a| weights[a] * moments[a]).sum() };
    let along = project(total);
    let normal = apply(&cell.reciprocal, q);
    let apart: Moments =
        std::array::from_fn(|a| total[a] - lengths[a] * normal[a] * along / square);
    let value: f64 = (0..3)
        .map(|i| (apart[i].conj() * (0..3).map(|j| cosines[i][j] * apart[j]).sum::<Complex64>()).re)
        .sum();
    let by = changes.map(|change| {
        let turned: f64 = (0..3)
            .map(|a| (across[a].conj() * change.total[a]).re)
            .sum();
        let mut along_change = project(change.total);
        let mut stretched = 0.0;
        match change.cause {
            Cause::Cell(p @ 0..3) => along_change -= weights[p] / lengths[p] * total[p],
            Cause::Cell(p) => {
                let (i, j) = PAIRS[p];
                let sine = cell.metric_derivatives[p][i][j] / (lengths[i] * lengths[j]);
                stretched = 2.0 * sine * (total[i].conj() * total[j]).re;
            }
            Cause::Index(moved) => {
                for a in 0..3 {
                    along_change += moved[a] / lengths[a] * total[a];
                }
            }
            Cause::Structure => {}
        }
        2.0 * turned + stretched - 2.0 * (along.conj() * along_change).re / square
            + along.norm_sqr() * change.square / (square * square)
    });
    (value, by.collect())
}

/// How many times the rounding of a component of F that of F⊥ can be, by the sizes of what
/// [`perpendicular`] adds up.
pub(crate) fn oblique(cell: &Cell, q: [f64; 3], square: f64) -> f64 {
    let edges: [f64; 3] = std::array::from_fn(|a| cell.reciprocal[a][a].sqrt());
    let long: f64 = (0..3).map(|a| edges[a] * q[a].abs()).sum();
    let along: f64 = (0..3).map(|a| q[a].abs() / cell.lengths[a]).sum();
    let share = long * along / square * (1.0 + long * long / square);
    (0..3)
        .map(|a| 1.0 + cell.lengths[a] * edges[a] * share)
        .sum()
}

/// Everything through the metric G, with c the components of F in units of the edges, u the
/// direction and h the indices: F·P = (u·G·c − (u·h)(h·c)/q²)/|u|, and F⊥* × F⊥ is the part of
/// F* × F along h.
fn polarized<'a>(
    cell: &Cell,
    h: [f64; 3],
    u: [f64; 3],
    total: &Moments,
    changes: impl Iterator<Item = Change<'a>>,
    scale: f64,
) -> Polarized {
    let square = cell.inverse_square(h);
    let long = form(&cell.metric, u);
    let volume = determinant(&cell.metric).sqrt();
    // i a* × b, in units of the reciprocal edges times the volume.
    let cross = |a: &Moments, b: &Moments| -> [Complex64; 3] {
        std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            Complex64::i() * (a[j].conj() * b[k] - a[k].conj() * b[j])
        })
    };
    let c: Moments = std::array::from_fn(|a| total[a] / cell.lengths[a]);
    let (tilt, across) = (dot(u, h), apply(&cell.metric, u));
    let turned = apply(&cell.reciprocal, h);
    let own = cross(&c, &c);
    let bare = with(across, &c) - tilt * with(h, &c) / square;
    let twist = with(turned, &own).re;
    let along = bare / long.sqrt();
    let whole = -volume / (square * long.sqrt());
    let share = tilt * whole;
    let handed = share * twist;
    let (along_by, handed_by) = changes
        .map(|change| {
            let mut dc: Moments = std::array::from_fn(|a| change.total[a] / cell.lengths[a]);
            let [mut by_across, mut by_turned, mut by_h] = [[0.0; 3]; 3];
            let [mut by_long, mut by_volume] = [0.0; 2];
            match change.cause {
                Cause::Cell(p) => {
                    if p < 3 {
                        dc[p] -= c[p] / cell.lengths[p];
                    }
                    let metric = &cell.metric_derivatives[p];
                    by_across = apply(metric, u);
                    by_turned = apply(&cell.reciprocal_derivatives[p], h);
                    by_long = dot(u, by_across) / long;
                    // Of the logarithm of the volume: half the trace of G⁻¹ dG.
                    by_volume = 0.5
                        * (0..3)
                            .map(|a| dot(cell.reciprocal[a], metric[a]))
                            .sum::<f64>();
                }
                Cause::Index(moved) => {
                    by_h = moved;
                    by_turned = apply(&cell.reciprocal, moved);
                }
                Cause::Structure => {}
            }
            let by_square = change.square / square;
            let by_tilt = dot(u, by_h);
            let d_bare = with(across, &dc) + with(by_across, &c)
                - tilt * (with(h, &dc) + with(by_h, &c) - by_square * with(h, &c)) / square
                - by_tilt * with(h, &c) / square;
            let d_twist = 2.0 * with(turned, &cross(&c, &dc)).re + with(by_turned, &own).re;
            let relative = by_volume - by_square - 0.5 * by_long;
            (
                scale * (d_bare / long.sqrt() - 0.5 * by_long * along),
                scale * scale * (share * d_twist + relative * handed + by_tilt * whole * twist),
            )
        })
        .unzip();
    Polarized {
        along: scale * along,
        along_by,
        handed: scale * scale * handed,
        handed_by,
    }
}

fn with(v: [f64; 3], c: &Moments) -> Complex64 {
    (0..3).map(|a| v[a] * c[a]).sum()
}

fn standing<'a>(
    cell: &Cell,
    u: [f64; 3],
    total: &Moments,
    changes: impl Iterator<Item = Change<'a>>,
    scale: f64,
) -> Standing {
    let long = form(&cell.metric, u);
    let c: Moments = std::array::from_fn(|a| total[a] / cell.lengths[a]);
    let across = apply(&cell.metric, u);
    let along = with(across, &c) / long.sqrt();
    let product = |metric: &[[f64; 3]; 3], a: &Moments, b: &Moments| -> f64 {
        (0..3).map(|i| (a[i].conj() * with(metric[i], b)).re).sum()
    };
    let (along_by, square_by) = changes
        .map(|change| {
            let mut dc: Moments = std::array::from_fn(|a| change.total[a] / cell.lengths[a]);
            let (mut by_across, mut by_metric) = (Complex64::ZERO, 0.0);
            if let Cause::Cell(p) = change.cause {
                if p < 3 {
                    dc[p] -= c[p] / cell.lengths[p];
                }
                let metric = &cell.metric_derivatives[p];
                let own = apply(metric, u);
                by_across = with(own, &c) / long.sqrt() - 0.5 * dot(u, own) / long * along;
                by_metric = product(metric, &c, &c);
            }
            (
                scale * (with(across, &dc) / long.sqrt() + by_across),
                scale * scale * (2.0 * product(&cell.metric, &c, &dc) + by_metric),
            )
        })
        .unzip();
    Standing {
        along: scale * along,
        along_by,
        square: scale * scale * product(&cell.metric, &c, &c),
        square_by,
        rounding: 0.0,
    }
}

struct Image<'a> {
    number: usize,
    atom: &'a Atom,
    /// The form factor at the scattering vector and its slope by (sin θ/λ)².
    factor: (f64, f64),
    /// `q` as the atom sees it.
    turned: [f64; 3],
    density: Option<Aspherical>,
    /// Where the parameters of the density begin.
    first: usize,
    member: &'a Member,
    place: &'a Place,
    seen: &'a Seen,
}

/// How a member takes the coefficient given for an atom to its image.
struct Place {
    by: [[f64; 3]; 3],
    conjugate: bool,
    /// The change of the scattering vector as the atom sees it with each component of the
    /// propagation vector.
    turned_by: [[f64; 3]; 3],
}

impl Place {
    fn new(member: &Member, seen: &Seen, lengths: [f64; 3]) -> Self {
        let columns: [Moments; 3] = std::array::from_fn(|axis| {
            let own = turn_moment(&seen.coefficient, along(axis, Complex64::ONE), lengths);
            member.moment(seen.wave, own, lengths)
        });
        Self {
            by: matrix(|i, j| columns[j][i].re),
            conjugate: member.actions[seen.wave].sign < 0,
            turned_by: (seen.moved).map(|row| turn(row.map(f64::from), &member.rotation)),
        }
    }

    fn of(&self, given: Moments) -> Moments {
        let given = given.map(|c| if self.conjugate { c.conj() } else { c });
        self.by
            .map(|row| row[0] * given[0] + row[1] * given[1] + row[2] * given[2])
    }

    /// Of one component alone.
    fn along(&self, axis: usize, given: Complex64) -> Moments {
        let given = if self.conjugate { given.conj() } else { given };
        self.by.map(|row| row[axis] * given)
    }
}

/// What the phases of the atoms are taken at.
struct Seen {
    wave: usize,
    q: [f64; 3],
    /// The change of `q` with each component of the propagation vector.
    moved: Rotation,
    /// Of the coefficient given for each atom.
    coefficient: Rotation,
    conjugate: bool,
}

/// What U is measured along.
enum Frame {
    /// The scattering vector alone, here multiplied by the reciprocal metric.
    Metric([f64; 3]),
    /// The reciprocal axes, of these lengths.
    Edges([f64; 3]),
}

/// The displacement factor, and derivatives of its logarithm.
pub(crate) struct Damping {
    pub value: f64,
    /// By the components of U, on which it depends linearly; an isotropic one has the first alone.
    pub by_component: [f64; 6],
    u: [f64; 6],
    h: [f64; 3],
    frame: Frame,
}

impl Damping {
    pub fn by_index(&self, change: [f64; 3]) -> f64 {
        dot6(&self.components_by_index(change), &self.u)
    }

    pub fn by_reciprocal(&self, change: &[[f64; 3]; 3]) -> f64 {
        dot6(&self.components_by_reciprocal(change), &self.u)
    }

    /// Of `by_component`, for a change of the indices.
    pub fn components_by_index(&self, change: [f64; 3]) -> [f64; 6] {
        const FOUR: f64 = -4.0 * PI * PI;
        match self.frame {
            Frame::Metric(along) => [FOUR * dot(along, change), 0.0, 0.0, 0.0, 0.0, 0.0],
            Frame::Edges(edges) => PAIRS.map(|(i, j)| {
                let product = self.h[i] * change[j] + self.h[j] * change[i];
                let once = if i == j { 0.5 * FOUR } else { FOUR };
                once * product * edges[i] * edges[j]
            }),
        }
    }

    /// Of `by_component`, for a change of the reciprocal metric.
    pub fn components_by_reciprocal(&self, change: &[[f64; 3]; 3]) -> [f64; 6] {
        match self.frame {
            Frame::Metric(_) => {
                let square = -2.0 * PI * PI * form(change, self.h);
                [square, 0.0, 0.0, 0.0, 0.0, 0.0]
            }
            Frame::Edges(edges) => {
                let relative: [f64; 3] =
                    std::array::from_fn(|a| change[a][a] / (2.0 * edges[a] * edges[a]));
                std::array::from_fn(|c| {
                    let (i, j) = PAIRS[c];
                    self.by_component[c] * (relative[i] + relative[j])
                })
            }
        }
    }
}

fn dot6(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

pub(crate) fn along(axis: usize, value: Complex64) -> Moments {
    std::array::from_fn(|a| if a == axis { value } else { Complex64::ZERO })
}

pub(crate) fn add(target: &mut Moments, factor: Complex64, moment: &Moments) {
    for a in 0..3 {
        target[a] += factor * moment[a];
    }
}
