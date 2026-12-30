use crate::magnetic::cell::{apply, dot, form};
use crate::magnetic::factor::{
    Aspherical, Cause, Change, Damping, Moments, add, along, damping, oblique, perpendicular,
};
use crate::magnetic::legendre::{gauss, polynomials};
use crate::magnetic::modulated::MOST_WAVES;
use crate::magnetic::modulated::{ModulatedPart, Section, Term};
use crate::magnetic::operation::{turn, turn_moment};
use crate::magnetic::rounding::Summands;
use crate::magnetic::superspace::{Along, Member};
use crate::magnetic::{
    Displacement, LENGTH_PER_MAGNETON, ModulatedAtom, ModulatedParameter, ModulatedStructure,
    NoShapes, Satellite, Shapes, Strength, Window,
};
use num_complex::Complex64;
use std::f64::consts::{PI, TAU};

mod sums;

pub use sums::{ModulatedAmplitude, ModulatedSums};

/// In periods: how near an end of its window an atom of a commensurate structure is on it.
const ON_END: f64 = 1.0e-6;
/// exp(−37) is 1e-16.
const DIGITS: f64 = 37.0;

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
        self.evaluate_with(reflection, lengths, NoShapes::NONE, NoShapes::NONE)
    }

    /// The magnetic form factor of an atom has `density` added, and its nuclear amplitude is
    /// multiplied by `spread`. The derivatives by the parameters of these follow the others in this
    /// order.
    pub fn evaluate_with(
        &self,
        reflection: &Satellite,
        lengths: impl Fn(usize, f64) -> (Complex64, Complex64),
        density: Shapes<impl Fn(usize, [f64; 3]) -> Option<Aspherical>>,
        spread: Shapes<impl Fn(usize, [f64; 3]) -> Option<Aspherical>>,
    ) -> Strength {
        let q = self.vector((reflection.hkl, reflection.orders));
        let square = self.cell.inverse_square(q);
        let order = |wave: usize| f64::from(reflection.orders[wave]);
        let square_by: Vec<f64> = self
            .parameters()
            .iter()
            .map(|parameter| match *parameter {
                ModulatedParameter::Cell(i) => form(&self.cell.reciprocal_derivatives[i], q),
                ModulatedParameter::Wave { wave, axis } => {
                    2.0 * order(wave) * apply(&self.cell.reciprocal, q)[axis]
                }
                ModulatedParameter::Atom { .. } => 0.0,
            })
            .collect();

        let place = Place {
            satellite: reflection,
            square_by: &square_by,
        };
        let mut total = Amplitude::default();
        let mut terms = [Summands::default(); 2];
        let mut total_by = vec![Amplitude::default(); square_by.len()];
        let of_densities: usize = density.counts.iter().sum();
        let of_spreads: usize = spread.counts.iter().sum();
        let mut total_by_shape = vec![Amplitude::default(); of_densities + of_spreads];
        let (mut by_densities, mut by_spreads) = total_by_shape.split_at_mut(of_densities);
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
            let length = lengths(number, 0.25 * square);
            let form_factor =
                (atom.magnetism.as_ref()).map_or((0.0, 0.0), |m| m.form_factor.at(0.25 * square));
            let harmonics = self.model.combinations(atom);
            let by_density = of_atom(&mut by_densities, density.counts, number);
            let by_spread = of_atom(&mut by_spreads, spread.counts, number);
            for member in &self.members {
                let turned = turn(q, &member.rotation);
                let density = (density.at)(number, turned);
                let beyond = density.as_ref().map_or(Complex64::ZERO, |own| own.value);
                let image = Image {
                    atom,
                    harmonics: &harmonics,
                    member,
                    share: self.shares[number],
                    scattering: Scattering {
                        length,
                        form_factor: (form_factor.0 + beyond, form_factor.1),
                    },
                    own: &own,
                    density,
                    spread: (spread.at)(number, turned),
                };
                let by_shape = [&mut *by_density, &mut *by_spread];
                let total = (&mut total, &mut terms);
                self.add_image(&place, &image, total, &mut total_by, by_shape);
            }
        }

        let (magnetic, magnetic_by) = perpendicular(
            &self.cell,
            q,
            square,
            &total.moment,
            (self.parameters().iter().zip(&total_by).zip(&square_by))
                .map(|((parameter, total), square)| Change {
                    cause: match *parameter {
                        ModulatedParameter::Cell(p) => Cause::Cell(p),
                        ModulatedParameter::Wave { wave, axis } => {
                            Cause::Index(unit(axis, order(wave)))
                        }
                        ModulatedParameter::Atom { .. } => Cause::Structure,
                    },
                    square: *square,
                    total: &total.moment,
                })
                .chain(total_by_shape.iter().map(|total| Change {
                    cause: Cause::Structure,
                    square: 0.0,
                    total: &total.moment,
                })),
        );
        let nuclear = |by: &Amplitude| {
            let real = (total.real.conj() * by.real).re;
            let imaginary = (total.imaginary.conj() * by.imaginary).re;
            2.0 * (real + imaginary)
        };
        let none = std::iter::repeat_n(0.0, total_by_shape.len());
        let scale = f64::from(reflection.multiplicity);
        let magneton = LENGTH_PER_MAGNETON * LENGTH_PER_MAGNETON;
        let spacing = square.sqrt().recip();
        let [of_nuclei, of_moments] = terms.map(|terms| terms.rounding());
        let of_moments = of_moments * oblique(&self.cell, q, square);
        Strength {
            rounding: scale * (of_nuclei.powi(2) + magneton * of_moments.powi(2)),
            spacing,
            spacing_by: square_by
                .iter()
                .map(|by| -0.5 * by * spacing / square)
                .chain(none)
                .collect(),
            // The mean over ±q, which leaves no product of the two parts.
            intensity: scale
                * (total.real.norm_sqr() + total.imaginary.norm_sqr() + magneton * magnetic),
            intensity_by: (total_by.iter().chain(&total_by_shape))
                .zip(magnetic_by)
                .map(|(by, magnetic)| scale * (nuclear(by) + magneton * magnetic))
                .collect(),
        }
    }

    /// The filled part of an atom of the model, a mean over all its images in the crystal.
    pub fn filling(&self, atom: usize) -> f64 {
        let atom = &self.model.atoms[atom];
        let harmonics = self.model.combinations(atom);
        let still = damping(&self.cell, &atom.displacement, [0.0; 3]);
        let none = [0; MOST_WAVES];
        let filled = self.members.iter().map(|member| {
            let nodes = self.nodes((atom, &harmonics), member, [0.0; 3], none, &still);
            let mean = mean((atom, &harmonics), [0.0; 3], none, &nodes, &still, &[]);
            mean.whole.nuclear.re
        });
        filled.sum::<f64>() / self.members.len() as f64
    }

    /// The displacement of an atom of the model at values of x₄, x₅ and x₆ that its images have: all of them
    /// in a commensurate structure, many in any other.
    pub fn displacements(&self, atom: usize) -> Vec<Displacement> {
        const STEPS: u32 = 120;
        let atom = &self.model.atoms[atom];
        let harmonics = self.model.combinations(atom);
        let nodes: Vec<Node> = match (self.section, &atom.window) {
            (Some(_), _) => {
                let still = damping(&self.cell, &atom.displacement, [0.0; 3]);
                let members = self.members.iter();
                let none = [0; MOST_WAVES];
                let nodes =
                    members.map(|m| self.nodes((atom, &harmonics), m, [0.0; 3], none, &still));
                nodes.flatten().collect()
            }
            (None, None) => equal_steps(match self.model.waves.len() {
                1 => [STEPS, 1, 1],
                2 => [30, 30, 1],
                _ => [12; MOST_WAVES],
            }),
            (None, Some(window)) => {
                let steps = match self.model.waves.len() {
                    1 => STEPS,
                    2 => 30,
                    _ => 12,
                };
                let ends = (0..=steps).map(|step| -1.0 + 2.0 * f64::from(step) / f64::from(steps));
                let ends: Vec<(f64, f64)> = ends.map(|t| (t, 0.0)).collect();
                let count = |wave| {
                    if wave < self.model.waves.len() {
                        steps
                    } else {
                        1
                    }
                };
                across(window, &ends, std::array::from_fn(count))
            }
        };
        let within = atom.window.as_ref().map_or(&[][..], |w| &w.vibrations);
        let at = |node: &Node, c: usize| -> f64 {
            let waves = harmonics.iter().zip(&atom.vibrations).map(|(h, wave)| {
                let turn = node.turn(*h);
                wave.cosine[c] * turn.re + wave.sine[c] * turn.im
            });
            let polynomials = polynomials(node.t, within.len() + 1);
            let within = within.iter().zip(&polynomials[1..]);
            waves.sum::<f64>() + within.map(|(u, p)| u[c] * p.0).sum::<f64>()
        };
        let all = nodes.iter().map(|node| match atom.displacement {
            Displacement::Isotropic(u) => Displacement::Isotropic(u + at(node, 0)),
            Displacement::Anisotropic(u) => {
                Displacement::Anisotropic(std::array::from_fn(|c| u[c] + at(node, c)))
            }
        });
        all.collect()
    }

    fn add_image(
        &self,
        place: &Place,
        image: &Image,
        (total, [of_nuclei, of_moments]): (&mut Amplitude, &mut [Summands; 2]),
        total_by: &mut [Amplitude],
        [by_density, by_spread]: [&mut [Amplitude]; 2],
    ) {
        let Image {
            atom,
            harmonics,
            member,
            share,
            scattering,
            own,
            ref density,
            ref spread,
        } = *image;
        let indices = (place.satellite.hkl, place.satellite.orders);
        let (hkl, orders) = member.turn(indices);
        let hkl = hkl.map(f64::from);
        let turned = turn(self.vector(indices), &member.rotation);
        let damping = damping(&self.cell, &atom.displacement, turned);
        let turns = dot(hkl, atom.position) + member.phase(indices);
        let unit = share * damping.value * Complex64::cis(TAU * turns);
        let nodes = self.nodes((atom, harmonics), member, turned, orders, &damping);
        let mean = mean((atom, harmonics), turned, orders, &nodes, &damping, own);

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
        let sum = (0..3).map(|a| {
            let order = orders.iter().map(|m| f64::from(m.abs())).sum::<f64>();
            (hkl[a].abs() + order) * atom.position[a].abs().max(1.0)
        });
        let (sum, size) = (sum.sum(), (share * damping.value).abs());
        let spread_size = spread.as_ref().map_or(1.0, |s| s.value.norm().max(1.0));
        let [nuclear, moment] = mean.sizes;
        let length_size = length.re.abs() + length.im.abs();
        of_nuclei.add(size * spread_size * length_size * nuclear, sum, nodes.len());
        of_moments.add(size * factor.norm() * moment, sum, nodes.len());
        let spread_by = |by: Complex64| Part {
            nuclear: bare * by,
            ..Part::default()
        };
        let moment_only = Part {
            nuclear: Complex64::ZERO,
            ..whole
        };
        let (none, one) = (Complex64::ZERO, Complex64::ONE);
        if let Some(density) = density {
            for (target, by) in by_density.iter_mut().zip(&density.by_own) {
                target.add(none, *by, &moment_only);
            }
        }
        if let Some(spread) = spread {
            for (target, by) in by_spread.iter_mut().zip(&spread.by_own) {
                target.add(length, one, &spread_by(*by));
            }
        }

        for (i, parameter) in self.parameters().iter().enumerate() {
            let target = &mut total_by[i];
            match *parameter {
                ModulatedParameter::Cell(p) => {
                    let change = &self.cell.reciprocal_derivatives[p];
                    let damped = damping.by_reciprocal(change);
                    target.add(length * damped, factor * damped, &whole);
                    let by = damping.components_by_reciprocal(change);
                    for (by, widened) in by.into_iter().zip(&mean.widened) {
                        target.add_times(by.into(), scattering, &moved(widened));
                    }
                    if let Some(spread) = spread {
                        target.add(length, one, &spread_by(spread.by_cell[p]));
                    }
                    if let Some(density) = density {
                        target.add(none, density.by_cell[p], &moment_only);
                    }
                    if p < 3 {
                        // lengths[i]/lengths[j] in the turned moment.
                        let before = moved(&Part {
                            nuclear: Complex64::ZERO,
                            moment: along(p, mean.whole.moment[p]),
                        });
                        let share = factor / lengths[p];
                        add(&mut target.moment, -share, &before.moment);
                        target.moment[p] += share * whole.moment[p];
                    }
                }
                ModulatedParameter::Wave { wave, axis } => {
                    let order = place.satellite.orders[wave];
                    let change = member.rotation[axis].map(|c| f64::from(order) * f64::from(c));
                    let damped = damping.by_index(change);
                    target.add(length * damped, factor * damped, &whole);
                    let by = damping.components_by_index(change);
                    for (by, widened) in by.into_iter().zip(&mean.widened) {
                        target.add_times(by.into(), scattering, &moved(widened));
                    }
                    if let Some(spread) = spread {
                        let by = change.iter().zip(spread.by_index).map(|(c, by)| by * c);
                        target.add(length, one, &spread_by(by.sum()));
                    }
                    if let Some(density) = density {
                        let by = change.iter().zip(density.by_index).map(|(c, by)| by * c);
                        target.add(none, by.sum(), &moment_only);
                    }
                    for (change, shifted) in change.iter().zip(&mean.shifted) {
                        let by = Complex64::new(0.0, TAU * change);
                        target.add_times(by, scattering, &moved(shifted));
                    }
                }
                ModulatedParameter::Atom { .. } => continue,
            }
            let change = 0.25 * place.square_by[i];
            let slope = Complex64::from(change * factor_slope);
            total_by[i].add(change * length_slope, slope, &whole);
        }
        for (&(i, part), changed) in own.iter().zip(&mean.own) {
            let target = &mut total_by[i];
            match part {
                ModulatedPart::Position(a) => {
                    let by = Complex64::new(0.0, TAU * hkl[a]);
                    target.add_times(by, scattering, &whole);
                    // All x₄ occur in an incommensurate structure wherever the atom is.
                    if self.section.is_some() {
                        let by = f64::from(direction(atom)[0]) * self.model.waves[0][a];
                        let by = Complex64::from(by);
                        target.add_times(by, scattering, &moved(&mean.slope));
                    }
                }
                ModulatedPart::Displacement(c) => {
                    let by = Complex64::from(damping.by_component[c]);
                    target.add_times(by, scattering, &whole);
                }
                _ => target.add(length, factor, &moved(changed)),
            }
        }
    }

    /// The values of x₄, x₅ and x₆ over which the image is a mean.
    fn nodes(
        &self,
        (atom, harmonics): (&ModulatedAtom, &[Combination]),
        member: &Member,
        turned: [f64; 3],
        orders: [i32; MOST_WAVES],
        damping: &Damping,
    ) -> Vec<Node> {
        if let Some(section) = self.section {
            return self.section_nodes(section, atom, member);
        }
        rule(
            atom,
            &Growth::new((atom, harmonics), turned, &damping.by_component),
            orders.map(i32::unsigned_abs),
            DIGITS,
        )
    }

    fn section_nodes(
        &self,
        Section { period, phase }: Section,
        atom: &ModulatedAtom,
        member: &Member,
    ) -> Vec<Node> {
        let k = self.model.waves[0];
        let there = dot(k, member.translation) + phase - member.shift[0];
        let first = dot(k, atom.position) + f64::from(member.waves[0][0]) * there;
        let mut all = equal_steps([period as u32, 1, 1]);
        all.iter_mut().for_each(|node| node.along[0] += first);
        match &atom.window {
            None => all,
            Some(window) => all.iter().flat_map(|node| inside(node, window)).collect(),
        }
    }
}

/// Points for the mean over all x₄, x₅ and x₆ that miss at most exp(−`digits`) of it.
fn rule(
    atom: &ModulatedAtom,
    growth: &Growth,
    orders: [u32; MOST_WAVES],
    digits: f64,
) -> Vec<Node> {
    let waves = atom.magnetism.as_ref().map_or(0, |m| m.waves.len());
    let longest = atom.shifts.len().max(atom.vibrations.len());
    let polynomial = |wave: usize| {
        let highest = |count: usize| {
            let own = growth.harmonics[..count].iter();
            own.map(|h| h[wave].unsigned_abs()).max().unwrap_or(0)
        };
        highest(atom.fillings.len()) + highest(waves) + 2 * highest(longest).max(1)
    };
    let steps = |orders: [u32; MOST_WAVES], inside: f64| {
        std::array::from_fn(|wave| {
            if growth.harmonics.iter().all(|h| h[wave] == 0) {
                return orders[wave] + 1;
            }
            // Equal steps miss only the Fourier coefficients of the integrand from the order
            // `count` on. That of order m is at most exp(−σm) times the largest value at
            // x₄ + iσ/2π.
            let beyond = (0..14).map(|i| {
                let sigma = 0.02 * 1.5_f64.powi(i);
                (digits + inside + growth.of_waves(wave, sigma)) / sigma
            });
            let beyond = beyond.fold(f64::INFINITY, f64::min);
            orders[wave] + polynomial(wave) + beyond.ceil() as u32
        })
    };
    let Some(window) = &atom.window else {
        return equal_steps(steps(orders, 0.0));
    };
    let own = window.axis();
    let orders = std::array::from_fn(|wave| match wave == own {
        true => orders[own],
        false => orders[wave] + window.along[wave].unsigned_abs() * orders[own],
    });
    // Trefethen, SIAM Rev. 50 (2008) 67, theorem 4.5: n Gauss points miss at most ρ⁻²ⁿ times the
    // largest value on the ellipse in t with the half axes (ρ ± 1/ρ)/2.
    let within = window.shifts.len().max(window.vibrations.len());
    let count = (0..14)
        .map(|i| {
            let rho = 1.0 + 0.1 * 1.6_f64.powi(i);
            let [long, short] = [1.0, -1.0].map(|sign| 0.5 * (rho + sign / rho));
            let sigma = PI * window.width * short;
            let growth = f64::from(orders[own] + polynomial(own)) * sigma
                + growth.of_waves(own, sigma)
                + growth.of_window(long);
            (digits + growth) / (2.0 * rho.ln())
        })
        .fold(f64::INFINITY, f64::min);
    // Rounded up, so that few rules are made.
    let count = (count.ceil() as usize + within + 1).next_multiple_of(4);
    across(window, gauss(count), steps(orders, growth.of_window(1.0)))
}

/// Each of the points in the window, with its weight there, at all combinations of as many steps
/// along each of the waves other than [`Window::axis`].
fn across(window: &Window, points: &[(f64, f64)], mut counts: [u32; MOST_WAVES]) -> Vec<Node> {
    let own = window.axis();
    counts[own] = 1;
    let others = equal_steps(counts);
    let node = |&(t, weight): &(f64, f64), other: &Node| {
        let mut along = other.along;
        let there = window.centre + 0.5 * t * window.width;
        along[own] =
            f64::from(window.along[own]) * (there - dot(window.along.map(f64::from), along));
        Node {
            along,
            weight: 0.5 * window.width * weight * other.weight,
            t,
            t_slope: 0.0,
        }
    };
    let each = points.iter();
    each.flat_map(|point| others.iter().map(move |other| node(point, other)))
        .collect()
}

impl Window {
    /// A wave that is once in the combination: with x of the others in place, x of this one goes
    /// through the window as the combination does.
    fn axis(&self) -> usize {
        let own = self.along.iter().position(|n| n.abs() == 1);
        own.expect("a window without such a wave is refused")
    }
}

/// How x₄, x₅ and x₆ change where the combination of the window grows by as much, or x₄ if there
/// is none.
fn direction(atom: &ModulatedAtom) -> Combination {
    let Some(window) = &atom.window else {
        return [1, 0, 0];
    };
    let own = window.axis();
    std::array::from_fn(|wave| if wave == own { window.along[own] } else { 0 })
}

/// All combinations of as many steps along each.
fn equal_steps(counts: [u32; MOST_WAVES]) -> Vec<Node> {
    let sizes = counts.map(|count| f64::from(count).recip());
    let weight = sizes.iter().product();
    let mut all = Vec::with_capacity(counts.iter().product::<u32>() as usize);
    for a in 0..counts[0] {
        for b in 0..counts[1] {
            for c in 0..counts[2] {
                let steps = [a, b, c];
                all.push(Node {
                    along: std::array::from_fn(|i| f64::from(steps[i]) * sizes[i]),
                    weight,
                    t: 0.0,
                    t_slope: 0.0,
                });
            }
        }
    }
    all
}

/// A window of a whole period has both its ends at one place, where each counts half.
fn inside<'a>(node: &'a Node, window: &'a Window) -> impl Iterator<Item = Node> + 'a {
    let away = dot(window.along.map(f64::from), node.along) - window.centre;
    let nearest = away - away.round();
    [-1.0, 0.0, 1.0].into_iter().filter_map(move |turn| {
        let away = nearest + turn;
        let outside = away.abs() - 0.5 * window.width;
        let share = match outside.abs() < ON_END {
            true => 0.5,
            false if outside < 0.0 => 1.0,
            false => return None,
        };
        Some(Node {
            weight: share * node.weight,
            t: (2.0 * away / window.width).clamp(-1.0, 1.0),
            t_slope: 2.0 / window.width,
            ..*node
        })
    })
}

/// Bounds for the logarithm of the integrand at complex x₄, by the size of every coefficient in
/// the exponent.
struct Growth {
    /// Of the combination of the window, in the place of [`Window::axis`], and the other waves.
    harmonics: Vec<Combination>,
    /// Of the displacements and of their mean squares, by harmonic.
    shifts: Vec<f64>,
    vibrations: Vec<f64>,
    /// Of both, by the order of the Legendre polynomial.
    window: Vec<f64>,
}

impl Growth {
    fn new(
        (atom, harmonics): (&ModulatedAtom, &[Combination]),
        q: [f64; 3],
        by_component: &[f64; 6],
    ) -> Self {
        let shift =
            |size: &dyn Fn(usize) -> f64| TAU * (0..3).map(|a| q[a].abs() * size(a)).sum::<f64>();
        let vibration = |size: &dyn Fn(usize) -> f64| {
            let components = by_component.iter().enumerate();
            components.map(|(c, by)| by.abs() * size(c)).sum::<f64>()
        };
        let shifts = atom.shifts.iter();
        let vibrations = atom.vibrations.iter();
        let mut window = Vec::new();
        if let Some(given) = &atom.window {
            window = vec![0.0; given.shifts.len().max(given.vibrations.len())];
            for (sum, u) in window.iter_mut().zip(&given.shifts) {
                *sum += shift(&|a| u[a].abs());
            }
            for (sum, u) in window.iter_mut().zip(&given.vibrations) {
                *sum += vibration(&|c| u[c].abs());
            }
        }
        let mut harmonics = harmonics.to_vec();
        if let Some(window) = &atom.window {
            let own = window.axis();
            for h in &mut harmonics {
                let times = h[own] * window.along[own];
                *h = std::array::from_fn(|wave| match wave == own {
                    true => times,
                    false => h[wave] - times * window.along[wave],
                });
            }
        }
        Self {
            harmonics,
            shifts: shifts
                .map(|h| shift(&|a| h.cosine[a].abs() + h.sine[a].abs()))
                .collect(),
            vibrations: vibrations
                .map(|h| vibration(&|c| h.cosine[c].abs() + h.sine[c].abs()))
                .collect(),
            window,
        }
    }

    /// At x₄ + iσ/2π, or that of another wave.
    fn of_waves(&self, wave: usize, sigma: f64) -> f64 {
        let sum = |sizes: &[f64], of: fn(f64) -> f64| -> f64 {
            let pairs = self.harmonics.iter().zip(sizes);
            pairs
                .map(|(h, size)| size * of(f64::from(h[wave].abs()) * sigma))
                .sum()
        };
        sum(&self.shifts, f64::sinh) + sum(&self.vibrations, f64::cosh)
    }

    /// On the ellipse in t with this long half axis, at the end of which every Legendre polynomial
    /// is largest.
    fn of_window(&self, long: f64) -> f64 {
        let largest = polynomials(long, self.window.len() + 1);
        let pairs = self.window.iter().zip(&largest[1..]);
        pairs.map(|(size, (value, _))| size * value).sum()
    }
}

fn mean(
    (atom, harmonics): (&ModulatedAtom, &[Combination]),
    q: [f64; 3],
    orders: [i32; MOST_WAVES],
    nodes: &[Node],
    damping: &Damping,
    own: &[(usize, ModulatedPart)],
) -> Mean {
    let window = atom.window.as_ref();
    let is_widened = is_widened(atom);
    let along_order = f64::from(
        (0..MOST_WAVES)
            .map(|w| orders[w] * direction(atom)[w])
            .sum::<i32>(),
    );
    let orders = orders.map(f64::from);
    let mut mean = Mean {
        whole: Part::default(),
        sizes: [0.0; 2],
        slope: Part::default(),
        shifted: [Part::default(); 3],
        widened: vec![Part::default(); if is_widened { 6 } else { 0 }],
        own: vec![Part::default(); own.len()],
    };
    for node in nodes {
        let Local {
            turns,
            polynomials,
            filling,
            shift,
            vibration,
            moment,
        } = Local::new(atom, harmonics, node);
        let term = |harmonic: usize, term: Term| match term {
            Term::Cosine => turns[harmonic].re,
            Term::Sine => turns[harmonic].im,
        };
        let along_q = dot(q, shift.map(|u| u.0));
        let along_q_slope = dot(q, shift.map(|u| u.1));
        let (mut damped, mut damped_slope) = (0.0, 0.0);
        for (by, u) in damping.by_component.iter().zip(&vibration) {
            damped += by * u.0;
            damped_slope += by * u.1;
        }
        let size = node.weight * damped.exp();
        let empty = size * Complex64::cis(TAU * (dot(orders, node.along) + along_q));
        let full = filling.0 * empty;
        let full_slope = Complex64::new(
            filling.1 + filling.0 * damped_slope,
            filling.0 * TAU * (along_order + along_q_slope),
        ) * empty;
        let now = moment.map(|m| m.0);
        let mut slope = Part::default();
        slope.add(full_slope, now);
        for a in 0..3 {
            slope.moment[a] += full * moment[a].1;
            mean.shifted[a].add(shift[a].0 * full, now);
        }
        mean.whole.add(full, now);
        mean.sizes[0] += full.norm();
        mean.sizes[1] += full.norm() * now.iter().map(|m| m.abs()).sum::<f64>();
        mean.slope.add_part(1.0, &slope);
        for (widened, u) in mean.widened.iter_mut().zip(&vibration) {
            widened.add(u.0 * full, now);
        }
        for (&(_, part), target) in own.iter().zip(&mut mean.own) {
            let shifted = |axis: usize| Complex64::new(0.0, TAU * q[axis]) * full;
            match part {
                ModulatedPart::Occupancy => target.add(empty, now),
                ModulatedPart::Filling { harmonic, term: t } => {
                    target.add(term(harmonic, t) * empty, now);
                }
                ModulatedPart::Shift {
                    harmonic,
                    term: t,
                    axis,
                } => target.add(term(harmonic, t) * shifted(axis), now),
                ModulatedPart::Vibration {
                    harmonic,
                    term: t,
                    component,
                } => target.add(
                    damping.by_component[component] * term(harmonic, t) * full,
                    now,
                ),
                // The nodes move with the window, so that its ends need no terms of their own.
                ModulatedPart::Centre => target.add_part(1.0, &slope),
                ModulatedPart::Width => {
                    if let Some(window) = window {
                        target.add(full / window.width, now);
                        target.add_part(0.5 * node.t, &slope);
                    }
                }
                ModulatedPart::WindowShift { order, axis } => {
                    target.add(polynomials[order].0 * shifted(axis), now);
                }
                ModulatedPart::WindowVibration { order, component } => target.add(
                    damping.by_component[component] * polynomials[order].0 * full,
                    now,
                ),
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

/// Whether the displacement parameters change with x₄.
fn is_widened(atom: &ModulatedAtom) -> bool {
    let window = atom.window.as_ref();
    !(atom.vibrations.is_empty() && window.is_none_or(|w| w.vibrations.is_empty()))
}

/// The coefficients of x₄, x₅ and x₆ in the phase of a harmonic.
type Combination = [i32; MOST_WAVES];

/// The atom at one node: each value with its derivative along [`direction`].
struct Local {
    /// By harmonic, as [`Node::turn`].
    turns: Vec<Complex64>,
    /// Of the window, from the first order on.
    polynomials: Vec<(f64, f64)>,
    filling: (f64, f64),
    shift: [(f64, f64); 3],
    /// Without the mean.
    vibration: [(f64, f64); 6],
    moment: [(f64, f64); 3],
}

impl Local {
    fn new(atom: &ModulatedAtom, harmonics: &[Combination], node: &Node) -> Self {
        let window = atom.window.as_ref();
        let window_shifts = window.map_or(&[][..], |w| &w.shifts);
        let window_vibrations = window.map_or(&[][..], |w| &w.vibrations);
        let waves = atom.magnetism.as_ref().map_or(&[][..], |m| &m.waves);
        let orders = window_shifts.len().max(window_vibrations.len());
        let turns: Vec<Complex64> = harmonics.iter().map(|h| node.turn(*h)).collect();
        let direction = direction(atom);
        let times = harmonics
            .iter()
            .map(|h| (0..MOST_WAVES).map(|w| h[w] * direction[w]).sum());
        let times: Vec<i32> = times.collect();
        let wave = |constant: f64, list: &mut dyn Iterator<Item = (f64, f64)>| {
            wave(constant, times.iter().zip(&turns).zip(list))
        };
        let polynomials = match orders {
            0 => Vec::new(),
            _ => polynomials(node.t, orders + 1).split_off(1),
        };
        let inside = |values: &mut dyn Iterator<Item = f64>| {
            let pairs = values.zip(&polynomials);
            pairs.fold((0.0, 0.0), |sum, (by, (value, slope))| {
                (sum.0 + by * value, sum.1 + by * slope * node.t_slope)
            })
        };
        let filling = wave(
            atom.occupancy,
            &mut atom.fillings.iter().map(|[c, s]| (*c, *s)),
        );
        let shift = std::array::from_fn(|a| {
            let mut list = atom.shifts.iter().map(|h| (h.cosine[a], h.sine[a]));
            let wave = wave(0.0, &mut list);
            let within = inside(&mut window_shifts.iter().map(|u| u[a]));
            (wave.0 + within.0, wave.1 + within.1)
        });
        let is_widened = is_widened(atom);
        let vibration = std::array::from_fn(|c| {
            if !is_widened {
                return (0.0, 0.0);
            }
            let mut list = atom.vibrations.iter().map(|h| (h.cosine[c], h.sine[c]));
            let wave = wave(0.0, &mut list);
            let within = inside(&mut window_vibrations.iter().map(|u| u[c]));
            (wave.0 + within.0, wave.1 + within.1)
        });
        let moment = std::array::from_fn(|a| {
            let mut list = waves.iter().map(|h| (h.cosine[a], h.sine[a]));
            let constant = atom.magnetism.as_ref().map_or(0.0, |m| m.mean[a]);
            wave(constant, &mut list)
        });
        Self {
            turns,
            polynomials,
            filling,
            shift,
            vibration,
            moment,
        }
    }
}

/// A sum of harmonics and its derivative along [`direction`], where the phase of each changes by as
/// many turns as stands before it.
fn wave<'a>(
    constant: f64,
    harmonics: impl Iterator<Item = ((&'a i32, &'a Complex64), (f64, f64))>,
) -> (f64, f64) {
    let mut sum = (constant, 0.0);
    for ((times, turn), (cosine, sine)) in harmonics {
        sum.0 += cosine * turn.re + sine * turn.im;
        sum.1 += TAU * f64::from(*times) * (sine * turn.re - cosine * turn.im);
    }
    sum
}

struct Place<'a> {
    satellite: &'a Satellite,
    square_by: &'a [f64],
}

struct Image<'a> {
    atom: &'a ModulatedAtom,
    harmonics: &'a [Combination],
    member: &'a Member,
    share: f64,
    scattering: Scattering,
    own: &'a [(usize, ModulatedPart)],
    density: Option<Aspherical>,
    spread: Option<Aspherical>,
}

/// Each with its derivative by s², the second without that of the density.
#[derive(Clone, Copy)]
struct Scattering {
    length: (Complex64, Complex64),
    form_factor: (Complex64, f64),
}

struct Node {
    /// x₄, x₅ and x₆.
    along: Along,
    weight: f64,
    /// Where in the window, from −1 to 1.
    t: f64,
    /// The change of `t` with x₄, or along [`direction`]; 0 where the window goes along with it.
    t_slope: f64,
}

impl Node {
    /// cis(2π(h₁·x₄ + h₂·x₅ + h₃·x₆)).
    fn turn(&self, combination: Combination) -> Complex64 {
        Complex64::cis(TAU * dot(combination.map(f64::from), self.along))
    }
}

/// Means over x₄, x₅ and x₆.
struct Mean {
    whole: Part,
    /// Of the filling and of the moment at every node, whatever they cancel to.
    sizes: [f64; 2],
    /// Of the derivative along [`direction`].
    slope: Part,
    /// Times each component of the displacement.
    shifted: [Part; 3],
    /// Times each component of the displacement parameters without their mean; empty where these
    /// are constant.
    widened: Vec<Part>,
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

    fn add_part(&mut self, by: f64, part: &Part) {
        self.nuclear += by * part.nuclear;
        add(&mut self.moment, by.into(), &part.moment);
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

/// Takes the next ones, which are those of this atom.
fn of_atom<'a>(
    all: &mut &'a mut [Amplitude],
    counts: &[usize],
    atom: usize,
) -> &'a mut [Amplitude] {
    let count = counts.get(atom).copied().unwrap_or(0);
    all.split_off_mut(..count).unwrap_or_default()
}

impl Amplitude {
    fn add(&mut self, length: Complex64, factor: Complex64, part: &Part) {
        self.real += length.re * part.nuclear;
        self.imaginary += length.im * part.nuclear;
        add(&mut self.moment, factor, &part.moment);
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
