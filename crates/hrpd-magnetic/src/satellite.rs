use crate::cell::{apply, dot, form};
use crate::factor::{Aspherical, Cause, Change, Moments, add, along, damping, perpendicular};
use crate::modulated::{ModulatedPart, Section, Term};
use crate::operation::{turn, turn_moment};
use crate::superspace::Member;
use crate::{
    LENGTH_PER_MAGNETON, ModulatedAtom, ModulatedParameter, ModulatedStructure, Satellite, Strength,
};
use num_complex::Complex64;
use std::f64::consts::TAU;

impl ModulatedStructure {
    /// Nuclear and magnetic intensity together, as unpolarised neutrons give.
    ///
    /// `lengths` gives the scattering length of an atom in fm at s² = (sin θ/λ)², in Å⁻², and its
    /// derivative by s². For X-rays it is the form factor with its dispersion terms, and the
    /// intensity is in the square of that unit.
    pub fn evaluate(
        &self,
        reflection: &Satellite,
        lengths: impl Fn(usize, f64) -> (Complex64, Complex64),
    ) -> Strength {
        self.evaluate_with(reflection, lengths, &[], |_, _| None)
    }

    /// `spread` gives what the nuclear amplitude of an atom is multiplied by for a scattering
    /// vector with these indices. The atom has as many parameters there as `counts` says; the
    /// derivatives by them follow the others.
    pub fn evaluate_with(
        &self,
        reflection: &Satellite,
        lengths: impl Fn(usize, f64) -> (Complex64, Complex64),
        counts: &[usize],
        spread: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
    ) -> Strength {
        let indices = (reflection.hkl, reflection.order);
        let q = self.vector(indices);
        let square = self.cell.inverse_square(q);
        let order = f64::from(reflection.order);
        let square_by: Vec<f64> = self
            .parameters()
            .iter()
            .map(|parameter| match *parameter {
                ModulatedParameter::Cell(i) => form(&self.cell.reciprocal_derivatives[i], q),
                ModulatedParameter::Wave(axis) => {
                    2.0 * order * apply(&self.cell.reciprocal, q)[axis]
                }
                ModulatedParameter::Atom { .. } => 0.0,
            })
            .collect();

        let place = Place {
            satellite: reflection,
            square,
            square_by: &square_by,
        };
        let mut total = Amplitude::default();
        let mut total_by = vec![Amplitude::default(); square_by.len()];
        let mut total_by_spread = vec![Amplitude::default(); counts.iter().sum()];
        let mut first_spread = 0;
        for (number, atom) in self.model.atoms.iter().enumerate() {
            let own: Vec<(usize, ModulatedPart)> = self
                .parameters()
                .iter()
                .enumerate()
                .filter_map(|(i, parameter)| match *parameter {
                    ModulatedParameter::Atom { atom, part } if atom == number => Some((i, part)),
                    _ => None,
                })
                .collect();
            let scattering = Scattering {
                length: lengths(number, 0.25 * square),
                form_factor: atom
                    .magnetism
                    .as_ref()
                    .map_or((0.0, 0.0), |m| m.form_factor.at(0.25 * square)),
            };
            let count = counts.get(number).copied().unwrap_or(0);
            let by_spread = &mut total_by_spread[first_spread..][..count];
            first_spread += count;
            for member in &self.members {
                let image = Image {
                    atom,
                    member,
                    share: self.shares[number],
                    scattering,
                    own: &own,
                    spread: spread(number, turn(q, &member.rotation)),
                };
                self.add_image(&place, &image, &mut total, &mut total_by, by_spread);
            }
        }

        let (magnetic, magnetic_by) = perpendicular(
            &self.cell,
            q,
            square,
            &total.moment,
            self.parameters().iter().zip(&total_by).zip(&square_by).map(
                |((parameter, total), square)| Change {
                    cause: match *parameter {
                        ModulatedParameter::Cell(p) => Cause::Cell(p),
                        ModulatedParameter::Wave(axis) => Cause::Index(unit(axis, order)),
                        ModulatedParameter::Atom { .. } => Cause::Structure,
                    },
                    square: *square,
                    total: &total.moment,
                },
            ),
        );
        let nuclear = |by: &Amplitude| {
            let real = (total.real.conj() * by.real).re;
            let imaginary = (total.imaginary.conj() * by.imaginary).re;
            2.0 * (real + imaginary)
        };
        let none = std::iter::repeat_n(0.0, total_by_spread.len());
        let scale = f64::from(reflection.multiplicity);
        let magneton = LENGTH_PER_MAGNETON * LENGTH_PER_MAGNETON;
        let spacing = square.sqrt().recip();
        Strength {
            spacing,
            spacing_by: square_by
                .iter()
                .map(|by| -0.5 * by * spacing / square)
                .chain(none)
                .collect(),
            // The mean over ±q, which leaves no product of the two parts.
            intensity: scale
                * (total.real.norm_sqr() + total.imaginary.norm_sqr() + magneton * magnetic),
            intensity_by: total_by
                .iter()
                .zip(magnetic_by)
                .map(|(by, magnetic)| scale * (nuclear(by) + magneton * magnetic))
                .chain(total_by_spread.iter().map(|by| scale * nuclear(by)))
                .collect(),
        }
    }

    fn add_image(
        &self,
        place: &Place,
        image: &Image,
        total: &mut Amplitude,
        total_by: &mut [Amplitude],
        total_by_spread: &mut [Amplitude],
    ) {
        let Image {
            atom,
            member,
            share,
            scattering,
            own,
            ref spread,
        } = *image;
        let indices = (place.satellite.hkl, place.satellite.order);
        let (hkl, order) = member.turn(indices);
        let hkl = hkl.map(f64::from);
        let turned = turn(self.vector(indices), &member.rotation);
        let damping = damping(&self.cell, &atom.displacement, turned, place.square);
        let turns = dot(hkl, atom.position) + member.phase(indices);
        let unit = share * damping.value * Complex64::cis(TAU * turns);
        let steps = self.steps(atom, member, turned, order);
        let mean = mean(atom, turned, f64::from(order), &steps, own);

        let lengths = self.cell.lengths;
        let bare = unit * mean.whole.nuclear;
        let spread_unit = unit * spread.as_ref().map_or(Complex64::ONE, |s| s.value);
        let moved = |part: &Part| Part {
            nuclear: spread_unit * part.nuclear,
            moment: turn_moment(&member.rotation, part.moment, lengths)
                .map(|c| member.moment_sign() * unit * c),
        };
        let whole = moved(&mean.whole);
        let Scattering {
            length: (length, length_slope),
            form_factor: (factor, factor_slope),
        } = scattering;
        total.add(length, factor, &whole);
        let spread_by = |by: Complex64| Part {
            nuclear: bare * by,
            ..Part::default()
        };
        if let Some(spread) = spread {
            for (target, by) in total_by_spread.iter_mut().zip(&spread.by_own) {
                target.add(length, factor, &spread_by(*by));
            }
        }

        for (i, parameter) in self.parameters().iter().enumerate() {
            let target = &mut total_by[i];
            match *parameter {
                ModulatedParameter::Cell(p) => {
                    let damped = damping.by_reciprocal(&self.cell.reciprocal_derivatives[p]);
                    target.add(length * damped, factor * damped, &whole);
                    if let Some(spread) = spread {
                        target.add(length, factor, &spread_by(spread.by_cell[p]));
                    }
                    if p < 3 {
                        // lengths[i]/lengths[j] in the turned moment.
                        let before = moved(&Part {
                            nuclear: Complex64::ZERO,
                            moment: along(p, mean.whole.moment[p]),
                        });
                        let share = Complex64::from(factor / lengths[p]);
                        add(&mut target.moment, -share, &before.moment);
                        target.moment[p] += share * whole.moment[p];
                    }
                }
                ModulatedParameter::Wave(axis) => {
                    let change = member.rotation[axis]
                        .map(|c| f64::from(place.satellite.order) * f64::from(c));
                    let damped = damping.by_index(change);
                    target.add(length * damped, factor * damped, &whole);
                    if let Some(spread) = spread {
                        let by = change.iter().zip(spread.by_index).map(|(c, by)| by * c);
                        target.add(length, factor, &spread_by(by.sum()));
                    }
                    for (change, shifted) in change.iter().zip(&mean.shifted) {
                        let by = Complex64::new(0.0, TAU * change);
                        target.add_times(by, scattering, &moved(shifted));
                    }
                }
                ModulatedParameter::Atom { .. } => continue,
            }
            let change = 0.25 * place.square_by[i];
            total_by[i].add(change * length_slope, change * factor_slope, &whole);
        }
        for (&(i, part), changed) in own.iter().zip(&mean.own) {
            let target = &mut total_by[i];
            match part {
                ModulatedPart::Position(a) => {
                    let by = Complex64::new(0.0, TAU * hkl[a]);
                    target.add_times(by, scattering, &whole);
                    let by = Complex64::from(self.model.wave[a]);
                    target.add_times(by, scattering, &moved(&mean.slope));
                }
                ModulatedPart::Displacement(c) => {
                    let by = Complex64::from(damping.by_component[c]);
                    target.add_times(by, scattering, &whole);
                }
                _ => target.add(length, factor, &moved(changed)),
            }
        }
    }

    /// The values of x₄ over which the image is a mean.
    fn steps(&self, atom: &ModulatedAtom, member: &Member, turned: [f64; 3], order: i32) -> Steps {
        if let Some(Section { period, phase }) = self.section {
            let k = self.model.wave;
            let there = dot(k, member.translation) + phase - member.shift;
            return Steps {
                first: dot(k, atom.position) + f64::from(member.sign) * there,
                count: period as u32,
            };
        }
        let swings: Vec<f64> = atom
            .shifts
            .iter()
            .map(|shift| {
                let size = |a: usize| shift.cosine[a].abs() + shift.sine[a].abs();
                TAU * (0..3).map(|a| turned[a].abs() * size(a)).sum::<f64>()
            })
            .collect();
        // Equal steps miss only the Fourier coefficients of the integrand from the order `count`
        // on. At x₄ + iσ/2π it is at most exp(Σ swing·sinh(nσ)) times its polynomial part, so its
        // coefficient of order m is at most that times exp(−σm). 1e-16 is exp(−37).
        let waves = atom.magnetism.as_ref().map_or(0, |m| m.waves.len());
        let polynomial = atom.fillings.len() + waves + 2 * atom.shifts.len().max(1);
        let beyond = (0..14)
            .map(|i| {
                let sigma = 0.02 * 1.5_f64.powi(i);
                let growth = (1_u32..).zip(&swings);
                let growth: f64 = growth
                    .map(|(n, swing)| swing * (f64::from(n) * sigma).sinh())
                    .sum();
                (37.0 + growth) / sigma
            })
            .fold(f64::INFINITY, f64::min);
        Steps {
            first: 0.0,
            count: order.unsigned_abs() + polynomial as u32 + beyond.ceil() as u32,
        }
    }
}

fn mean(
    atom: &ModulatedAtom,
    q: [f64; 3],
    order: f64,
    steps: &Steps,
    own: &[(usize, ModulatedPart)],
) -> Mean {
    let mut mean = Mean {
        whole: Part::default(),
        slope: Part::default(),
        shifted: [Part::default(); 3],
        own: vec![Part::default(); own.len()],
    };
    let waves = atom.magnetism.as_ref().map_or(&[][..], |m| &m.waves);
    let harmonics = atom.fillings.len().max(atom.shifts.len()).max(waves.len());
    let share = f64::from(steps.count).recip();
    for step in 0..steps.count {
        let x4 = steps.first + f64::from(step) * share;
        let turns: Vec<Complex64> = (1..=harmonics)
            .map(|n| Complex64::cis(TAU * n as f64 * x4))
            .collect();
        let term = |harmonic: usize, term: Term| match term {
            Term::Cosine => turns[harmonic].re,
            Term::Sine => turns[harmonic].im,
        };
        let filling = wave(
            atom.occupancy,
            atom.fillings.iter().map(|[c, s]| (*c, *s)),
            &turns,
        );
        let shift: [(f64, f64); 3] = std::array::from_fn(|a| {
            let list = atom.shifts.iter().map(|h| (h.cosine[a], h.sine[a]));
            wave(0.0, list, &turns)
        });
        let moment: [(f64, f64); 3] = std::array::from_fn(|a| {
            let list = waves.iter().map(|h| (h.cosine[a], h.sine[a]));
            let constant = atom.magnetism.as_ref().map_or(0.0, |m| m.mean[a]);
            wave(constant, list, &turns)
        });
        let along_q = dot(q, shift.map(|u| u.0));
        let along_q_slope = dot(q, shift.map(|u| u.1));
        let empty = share * Complex64::cis(TAU * (order * x4 + along_q));
        let full = filling.0 * empty;
        let full_slope =
            Complex64::new(filling.1, filling.0 * TAU * (order + along_q_slope)) * empty;
        let now = moment.map(|m| m.0);
        mean.whole.add(full, now);
        mean.slope.add(full_slope, now);
        for a in 0..3 {
            mean.slope.moment[a] += full * moment[a].1;
            mean.shifted[a].add(shift[a].0 * full, now);
        }
        for (&(_, part), target) in own.iter().zip(&mut mean.own) {
            match part {
                ModulatedPart::Occupancy => target.add(empty, now),
                ModulatedPart::Filling { harmonic, term: t } => {
                    target.add(term(harmonic, t) * empty, now);
                }
                ModulatedPart::Shift {
                    harmonic,
                    term: t,
                    axis,
                } => {
                    let by = Complex64::new(0.0, TAU * q[axis] * term(harmonic, t));
                    target.add(by * full, now);
                }
                ModulatedPart::MeanMoment(axis) => target.moment[axis] += full,
                ModulatedPart::Moment {
                    harmonic,
                    term: t,
                    axis,
                } => target.moment[axis] += term(harmonic, t) * full,
                ModulatedPart::Position(_) | ModulatedPart::Displacement(_) => {}
            }
        }
    }
    mean
}

/// A sum of harmonics and its derivative by x₄.
fn wave(
    constant: f64,
    harmonics: impl Iterator<Item = (f64, f64)>,
    turns: &[Complex64],
) -> (f64, f64) {
    let mut sum = (constant, 0.0);
    for ((n, turn), (cosine, sine)) in (1_u32..).zip(turns).zip(harmonics) {
        sum.0 += cosine * turn.re + sine * turn.im;
        sum.1 += TAU * f64::from(n) * (sine * turn.re - cosine * turn.im);
    }
    sum
}

struct Place<'a> {
    satellite: &'a Satellite,
    square: f64,
    square_by: &'a [f64],
}

struct Image<'a> {
    atom: &'a ModulatedAtom,
    member: &'a Member,
    share: f64,
    scattering: Scattering,
    own: &'a [(usize, ModulatedPart)],
    spread: Option<Aspherical>,
}

/// Each with its derivative by s².
#[derive(Clone, Copy)]
struct Scattering {
    length: (Complex64, Complex64),
    form_factor: (f64, f64),
}

struct Steps {
    first: f64,
    count: u32,
}

/// Means over x₄.
struct Mean {
    whole: Part,
    /// Of the derivative by x₄.
    slope: Part,
    /// Times each component of the displacement.
    shifted: [Part; 3],
    /// Derivatives by the coefficients, in the order of the parameters of the atom.
    own: Vec<Part>,
}

/// The amplitude of an atom without its scattering length and form factor.
#[derive(Clone, Copy, Default)]
struct Part {
    nuclear: Complex64,
    moment: Moments,
}

impl Part {
    fn add(&mut self, factor: Complex64, moment: [f64; 3]) {
        self.nuclear += factor;
        add(&mut self.moment, factor, &moment.map(Complex64::from));
    }
}

/// Of the cell.
#[derive(Clone, Default)]
struct Amplitude {
    /// With the real and with the imaginary parts of the scattering lengths: the squares of these
    /// add in the mean over ±q.
    real: Complex64,
    imaginary: Complex64,
    moment: Moments,
}

impl Amplitude {
    fn add(&mut self, length: Complex64, factor: f64, part: &Part) {
        self.real += length.re * part.nuclear;
        self.imaginary += length.im * part.nuclear;
        add(&mut self.moment, Complex64::from(factor), &part.moment);
    }

    fn add_times(&mut self, by: Complex64, scattering: Scattering, part: &Part) {
        let part = Part {
            nuclear: by * part.nuclear,
            moment: part.moment.map(|c| by * c),
        };
        self.add(scattering.length.0, scattering.form_factor.0, &part);
    }
}

fn unit(axis: usize, size: f64) -> [f64; 3] {
    std::array::from_fn(|a| if a == axis { size } else { 0.0 })
}
