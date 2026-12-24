use crate::cell::{Cell, apply, determinant, dot, form, matrix};
use crate::operation::{Member, is_self_opposite, turn};
use crate::reflection::vector;
use crate::structure::amplitude;
use crate::{Atom, Displacement, Parameter, Part, Reflection, Strength, Structure};
use num_complex::Complex64;
use std::f64::consts::{PI, TAU};

/// Scattering length of one Bohr magneton, γr₀/2, in fm.
pub const LENGTH_PER_MAGNETON: f64 = 1.913_042_73 * 2.817_940_320_5 / 2.0;

const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];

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

/// What the spin of the neutrons brings in at k = 0, for h = k_f − k_i and F = Σ exp(2πi h·r).
/// The derivatives are in the order of [`Strength::intensity_by`].
#[derive(Clone, Debug, PartialEq)]
pub struct Polarized {
    /// F⊥ along the polarization (fm), for one reflection.
    pub along: Complex64,
    pub along_by: Vec<Complex64>,
    /// −i P·(F⊥* × F⊥) of the unit polarization P (fm²).
    pub handed: f64,
    pub handed_by: Vec<f64>,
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
        self.both(reflection, own, density, None).0
    }

    /// As [`Self::evaluate_with`], for a polarization along `field`, a direction in the cell.
    /// `None` where the wave of the reflection is not k = 0, or there is no such direction.
    pub fn polarized_with(
        &self,
        reflection: &Reflection,
        own: &[usize],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
        field: [f64; 3],
    ) -> Option<(Strength, Polarized)> {
        let is_whole = self.model.waves[reflection.wave] == [0.0; 3];
        if !is_whole || form(&self.cell.metric, field) <= 0.0 {
            return None;
        }
        let (strength, polarized) = self.both(reflection, own, density, Some(field));
        polarized.map(|polarized| (strength, polarized))
    }

    /// The Fourier coefficient ∫ M(r) exp(2πi q·r) dr of the moments over one cell (μB), along unit
    /// vectors parallel to a, b and c, for `q` that is a reciprocal lattice vector and the wave.
    /// `density` as in [`Self::evaluate_with`].
    pub fn coefficient(
        &self,
        wave: usize,
        q: [f64; 3],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
    ) -> [Complex64; 3] {
        let square = self.cell.inverse_square(q);
        let still = vec![0.0; self.parameters().len()];
        let (total, _) = self.sum(wave, q, square, &still, &[], density);
        total.map(|own| half(self.model.waves[wave]) * own)
    }

    fn both(
        &self,
        reflection: &Reflection,
        own: &[usize],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
        field: Option<[f64; 3]>,
    ) -> (Strength, Option<Polarized>) {
        let wave = reflection.wave;
        let k = self.model.waves[wave];
        let q = vector(reflection.hkl, k);
        let square = self.cell.inverse_square(q);
        let square_by: Vec<f64> = self
            .parameters()
            .iter()
            .map(|parameter| match *parameter {
                Parameter::Cell(i) => form(&self.cell.reciprocal_derivatives[i], q),
                Parameter::WaveVector { wave: w, axis } if w == wave => {
                    2.0 * apply(&self.cell.reciprocal, q)[axis]
                }
                _ => 0.0,
            })
            .collect();
        let (total, total_by) = self.sum(wave, q, square, &square_by, own, density);
        let polarized = field.map(|field| {
            let changes = total_by.iter().enumerate().map(|(i, total)| {
                let cell = match self.parameters().get(i) {
                    Some(&Parameter::Cell(p)) => Some(p),
                    _ => None,
                };
                (cell, total)
            });
            polarized(&self.cell, q, field, &total, changes)
        });
        let (perpendicular, perpendicular_by) = perpendicular(
            &self.cell,
            q,
            square,
            &total,
            total_by.iter().enumerate().map(|(i, total)| Change {
                cause: match self.parameters().get(i) {
                    Some(&Parameter::Cell(p)) => Cause::Cell(p),
                    Some(&Parameter::WaveVector { wave: w, axis }) if w == wave => {
                        Cause::Index(std::array::from_fn(|a| f64::from(u8::from(a == axis))))
                    }
                    _ => Cause::Structure,
                },
                square: square_by.get(i).copied().unwrap_or(0.0),
                total,
            }),
        );

        let scale = f64::from(reflection.multiplicity) * (half(k) * LENGTH_PER_MAGNETON).powi(2);
        let spacing = square.sqrt().recip();
        let strength = Strength {
            spacing,
            spacing_by: square_by
                .iter()
                .map(|by| -0.5 * by * spacing / square)
                .collect(),
            intensity: scale * perpendicular,
            intensity_by: perpendicular_by.iter().map(|by| scale * by).collect(),
        };
        (strength, polarized)
    }

    /// The sum of the moments of the cell with their phases, and its derivatives.
    fn sum(
        &self,
        wave: usize,
        q: [f64; 3],
        square: f64,
        square_by: &[f64],
        counts: &[usize],
        density: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
    ) -> (Moments, Vec<Moments>) {
        let mut total = [Complex64::ZERO; 3];
        let mut first = square_by.len();
        let mut total_by = vec![[Complex64::ZERO; 3]; first + counts.iter().sum::<usize>()];
        for (number, atom) in self.model.atoms.iter().enumerate() {
            let own: Vec<(usize, Part)> = self
                .parameters()
                .iter()
                .enumerate()
                .filter_map(|(i, parameter)| match *parameter {
                    Parameter::Atom { atom, part } if atom == number => Some((i, part)),
                    _ => None,
                })
                .collect();
            for member in &self.members {
                let turned = turn(q, &member.rotation);
                self.add_image(
                    &Image {
                        atom,
                        turned,
                        density: density(number, turned),
                        first,
                        member,
                        share: self.shares[number],
                        wave,
                        q,
                        square,
                    },
                    &own,
                    square_by,
                    &mut total,
                    &mut total_by,
                );
            }
            first += counts.get(number).copied().unwrap_or(0);
        }
        (total, total_by)
    }

    fn add_image(
        &self,
        image: &Image,
        own: &[(usize, Part)],
        square_by: &[f64],
        total: &mut Moments,
        total_by: &mut [Moments],
    ) {
        let &Image {
            atom,
            turned,
            ref density,
            first,
            member,
            share,
            wave,
            q,
            square,
        } = image;
        let k = self.model.waves[wave];
        let action = member.actions[wave];
        let turns = dot(turned, atom.position) + dot(q, member.translation) - member.delay(wave, k);
        let (factor, slope) = atom.form_factor.at(0.25 * square);
        let damping = damping(&self.cell, &atom.displacement, turned, square);
        let unit = share * damping.value * Complex64::cis(TAU * turns);
        let added = density.as_ref().map_or(Complex64::ZERO, |d| d.value);
        let scattered = (factor + added) * unit;
        let lengths = self.cell.lengths;
        let given = amplitude(&atom.moments[wave], k);
        let moment = member.moment(wave, given, lengths);
        let full = atom.occupancy * scattered;
        add(total, full, &moment);

        for (i, parameter) in self.parameters().iter().enumerate() {
            let phase = match *parameter {
                Parameter::Cell(_) => 0.0,
                Parameter::WaveVector { wave: w, axis } if w == wave => {
                    let along: f64 = (0..3)
                        .map(|a| f64::from(member.rotation[axis][a]) * atom.position[a])
                        .sum();
                    TAU * (along + member.translation[axis] - action.along[axis])
                }
                _ => continue,
            };
            let damped = match *parameter {
                Parameter::Cell(p) => damping.by_reciprocal(&self.cell.reciprocal_derivatives[p]),
                Parameter::WaveVector { axis, .. } => {
                    damping.by_index(member.rotation[axis].map(f64::from))
                }
                Parameter::Atom { .. } => 0.0,
            };
            let added = match (density, *parameter) {
                (Some(density), Parameter::Cell(p)) => density.by_cell[p],
                (Some(density), Parameter::WaveVector { axis, .. }) => (0..3)
                    .map(|a| f64::from(member.rotation[axis][a]) * density.by_index[a])
                    .sum(),
                _ => Complex64::ZERO,
            };
            let change = atom.occupancy * (0.25 * slope * square_by[i] + added) * unit
                + full * Complex64::new(damped, phase);
            add(&mut total_by[i], change, &moment);
            if let Parameter::Cell(edge @ 0..3) = *parameter {
                // lengths[i]/lengths[j] in the turned moment.
                let before = member.moment(wave, along(edge, given[edge]), lengths);
                add(&mut total_by[i], -full / lengths[edge], &before);
                total_by[i][edge] += full / lengths[edge] * moment[edge];
            }
        }
        for &(i, part) in own {
            let target = &mut total_by[i];
            match part {
                Part::Position(a) => {
                    add(target, full * Complex64::new(0.0, TAU * turned[a]), &moment)
                }
                Part::Occupancy => add(target, scattered, &moment),
                Part::Displacement(c) => add(target, damping.by_component[c] * full, &moment),
                Part::Real { wave: w, axis } if w == wave => {
                    add(
                        target,
                        full,
                        &member.moment(wave, along(axis, Complex64::ONE), lengths),
                    );
                }
                Part::Imaginary { wave: w, axis } if w == wave => {
                    add(
                        target,
                        full,
                        &member.moment(wave, along(axis, Complex64::I), lengths),
                    );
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
fn half(k: [f64; 3]) -> f64 {
    if is_self_opposite(k) { 1.0 } else { 0.5 }
}

pub(crate) fn damping(
    cell: &Cell,
    displacement: &Displacement,
    h: [f64; 3],
    square: f64,
) -> Damping {
    let two = -2.0 * PI * PI;
    let edges: [f64; 3] = std::array::from_fn(|a| cell.reciprocal[a][a].sqrt());
    // The exponent is form(tensor, h) in both cases.
    let (tensor, by_component, stretch) = match *displacement {
        Displacement::Isotropic(u) => (
            cell.reciprocal.map(|row| row.map(|g| two * u * g)),
            [two * square, 0.0, 0.0, 0.0, 0.0, 0.0],
            Stretch::Metric(two * u),
        ),
        Displacement::Anisotropic(u) => {
            let mut full = [[0.0; 3]; 3];
            for (c, (i, j)) in PAIRS.into_iter().enumerate() {
                full[i][j] = u[c];
                full[j][i] = u[c];
            }
            let by_component = PAIRS.map(|(i, j)| {
                let twice = if i == j { 1.0 } else { 2.0 };
                two * twice * h[i] * h[j] * edges[i] * edges[j]
            });
            let tensor = matrix(|i, j| two * full[i][j] * edges[i] * edges[j]);
            (tensor, by_component, Stretch::Edges)
        }
    };
    Damping {
        value: form(&tensor, h).exp(),
        h,
        gradient: apply(&tensor, h).map(|g| 2.0 * g),
        by_component,
        stretch,
        edges,
    }
}

/// How a parameter moves what [`perpendicular`] takes.
pub(crate) struct Change<'a> {
    pub cause: Cause,
    pub square: f64,
    pub total: &'a Moments,
}

pub(crate) enum Cause {
    Cell(usize),
    /// The change of q in indices.
    Index([f64; 3]),
    Structure,
}

/// |F⊥|² for F in components along unit vectors: F·F* − |q·F|²/q².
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
    let whole: f64 = (0..3).map(|a| (total[a].conj() * across[a]).re).sum();
    let value = whole - along.norm_sqr() / square;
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

/// Everything through the metric G, with c the components of F in units of the edges, u the
/// direction and h the indices: F·P = (u·G·c − (u·h)(h·c)/q²)/|u|, and F⊥* × F⊥ is the part of
/// F* × F along h.
fn polarized<'a>(
    cell: &Cell,
    h: [f64; 3],
    u: [f64; 3],
    total: &Moments,
    changes: impl Iterator<Item = (Option<usize>, &'a Moments)>,
) -> Polarized {
    let square = cell.inverse_square(h);
    let long = form(&cell.metric, u);
    let volume = determinant(&cell.metric).sqrt();
    let with = |v: [f64; 3], c: &Moments| -> Complex64 { (0..3).map(|a| v[a] * c[a]).sum() };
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
    let share = -tilt * volume / (square * long.sqrt());
    let handed = share * twist;
    let scale = LENGTH_PER_MAGNETON;
    let (along_by, handed_by) = changes
        .map(|(parameter, change)| {
            let mut dc: Moments = std::array::from_fn(|a| change[a] / cell.lengths[a]);
            let [mut by_across, mut by_turned] = [[0.0; 3]; 2];
            let [mut by_square, mut by_long, mut by_volume] = [0.0; 3];
            if let Some(p) = parameter {
                if p < 3 {
                    dc[p] -= c[p] / cell.lengths[p];
                }
                let metric = &cell.metric_derivatives[p];
                by_across = apply(metric, u);
                by_turned = apply(&cell.reciprocal_derivatives[p], h);
                by_square = dot(h, by_turned) / square;
                by_long = dot(u, by_across) / long;
                // Of the logarithm of the volume: half the trace of G⁻¹ dG.
                by_volume = 0.5
                    * (0..3)
                        .map(|a| dot(cell.reciprocal[a], metric[a]))
                        .sum::<f64>();
            }
            let d_bare = with(across, &dc) + with(by_across, &c)
                - tilt * (with(h, &dc) - by_square * with(h, &c)) / square;
            let d_twist = 2.0 * with(turned, &cross(&c, &dc)).re + with(by_turned, &own).re;
            let relative = by_volume - by_square - 0.5 * by_long;
            (
                scale * (d_bare / long.sqrt() - 0.5 * by_long * along),
                scale * scale * (share * d_twist + relative * handed),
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

struct Image<'a> {
    atom: &'a Atom,
    /// `q` as the atom sees it.
    turned: [f64; 3],
    density: Option<Aspherical>,
    /// Where the parameters of the density begin.
    first: usize,
    member: &'a Member,
    share: f64,
    wave: usize,
    q: [f64; 3],
    square: f64,
}

enum Stretch {
    /// The tensor is this times the reciprocal metric.
    Metric(f64),
    /// The tensor goes with the reciprocal edges.
    Edges,
}

/// The displacement factor, and derivatives of its logarithm.
pub(crate) struct Damping {
    pub value: f64,
    h: [f64; 3],
    gradient: [f64; 3],
    pub by_component: [f64; 6],
    stretch: Stretch,
    edges: [f64; 3],
}

impl Damping {
    pub fn by_index(&self, change: [f64; 3]) -> f64 {
        dot(self.gradient, change)
    }

    pub fn by_reciprocal(&self, change: &[[f64; 3]; 3]) -> f64 {
        match self.stretch {
            Stretch::Metric(factor) => factor * form(change, self.h),
            Stretch::Edges => (0..3)
                .map(|a| {
                    let relative = change[a][a] / (2.0 * self.edges[a] * self.edges[a]);
                    self.gradient[a] * self.h[a] * relative
                })
                .sum(),
        }
    }
}

pub(crate) fn along(axis: usize, value: Complex64) -> Moments {
    std::array::from_fn(|a| if a == axis { value } else { Complex64::ZERO })
}

pub(crate) fn add(target: &mut Moments, factor: Complex64, moment: &Moments) {
    for a in 0..3 {
        target[a] += factor * moment[a];
    }
}
