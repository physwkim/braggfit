use crate::cell::{Cell, dot};
use crate::factor::PAIRS;
use crate::operation::{Rotation, is_whole, rotate, snap, turn_moment};
use crate::structure::{SAME_SITE, fits};
use crate::superspace::{Along, Indices, Member, close};
use crate::{Displacement, Error, FormFactor, Operation, SatelliteNumbers};
use num_complex::Complex64;
use std::collections::BTreeSet;
use std::f64::consts::TAU;

/// Wave vectors of one structure.
pub(crate) const MOST_WAVES: usize = 3;
const MOST_CANDIDATES: f64 = 2.0e7;
const LONGEST_PERIOD: i32 = 1000;
/// Of the largest component.
const FORBIDDEN: f64 = 2.0e-3;

/// A structure whose atoms are displaced, fill their sites, or have moments by functions of
/// x₄ = k₁·r, x₅ = k₂·r and x₆ = k₃·r, with r the average position of the atom, not that of its
/// cell.
#[derive(Clone, Debug, PartialEq)]
pub struct ModulatedModel {
    /// a, b, c in Å and α, β, γ in degrees.
    pub cell: [f64; 6],
    /// Generators or the whole group of superspace, with the centring translations, each with
    /// its x₄, x₅ and x₆; the identity may be left out.
    pub operations: Vec<Operation>,
    /// Up to three.
    pub waves: Vec<[f64; 3]>,
    /// Harmonic n of the atoms is by h₁·x₄ + h₂·x₅ + h₃·x₆, with the numbers at n − 1 of this
    /// list. Of a combination and its opposite only one is there, and with each those that symmetry
    /// takes it to. With one wave the list may be empty: harmonic n is then by n·x₄.
    pub harmonics: Vec<[i32; 3]>,
    /// Orders in the wave vectors of the only satellites that [`ModulatedStructure::reflections`]
    /// lists, with those that symmetry takes them to; empty for all of the period.
    pub satellites: Vec<[i32; 3]>,
    pub period: Period,
    pub atoms: Vec<ModulatedAtom>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Period {
    /// Satellites are listed up to `order`, the sum of the orders in each wave, with those that
    /// symmetry takes them to. No two of them may fall on one place, so a wave vector with
    /// fractions alone is not for here.
    Incommensurate { order: u32 },
    /// The one wave vector is a fraction and x₄ = k·r + `phase`. Satellites that differ by a vector
    /// of the reciprocal lattice are one reflection, and only the operations that keep this
    /// phase make reflections equal.
    Commensurate { phase: f64 },
}

/// An atom of the asymmetric unit. Harmonic n is at n − 1 of each list.
#[derive(Clone, Debug, PartialEq)]
pub struct ModulatedAtom {
    /// Without the modulation.
    pub position: [f64; 3],
    /// The mean filled part of the site; inside its window, if there is one.
    pub occupancy: f64,
    pub displacement: Displacement,
    /// Added to `occupancy`: the coefficients of cos(2πn·x₄) and sin(2πn·x₄).
    pub fillings: Vec<[f64; 2]>,
    /// Added to `position`, in parts of a, b and c.
    pub shifts: Vec<Harmonic>,
    /// Added to `displacement`.
    pub vibrations: Vec<Vibration>,
    pub window: Option<Window>,
    pub magnetism: Option<Magnetism>,
}

/// As [`Harmonic`], in the components of the displacement of the atom: an isotropic one has the
/// first alone.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Vibration {
    pub cosine: [f64; 6],
    pub sine: [f64; 6],
}

/// Petříček, van der Lee & Evain, Acta Cryst. A51 (1995) 529: a crenel function, with one wave
/// only. The atom is there for x₄ from `centre` − `width`/2 to `centre` + `width`/2 alone; an atom
/// of a commensurate structure on one of the ends counts half. Inside, t goes from −1 to 1, and order n of the
/// Legendre polynomials Pₙ(t) is at n − 1 of each list.
#[derive(Clone, Debug, PartialEq)]
pub struct Window {
    pub centre: f64,
    /// In periods, up to 1.
    pub width: f64,
    /// Added to `position`.
    pub shifts: Vec<[f64; 3]>,
    /// Added to `displacement`.
    pub vibrations: Vec<[f64; 6]>,
}

/// The moment of the atom where the site is filled, in Bohr magnetons along unit vectors.
#[derive(Clone, Debug, PartialEq)]
pub struct Magnetism {
    pub form_factor: FormFactor,
    pub mean: [f64; 3],
    pub waves: Vec<Harmonic>,
}

/// `cosine`·cos(2πφ) + `sine`·sin(2πφ), where φ is n·x₄, or with several waves the combination
/// h₁·x₄ + h₂·x₅ + h₃·x₆ of [`ModulatedModel::harmonics`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Harmonic {
    pub cosine: [f64; 3],
    pub sine: [f64; 3],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ModulatedParameter {
    /// a, b, c, α, β, γ; by Å or by degree.
    Cell(usize),
    /// Not for a commensurate structure.
    Wave {
        wave: usize,
        axis: usize,
    },
    Atom {
        atom: usize,
        part: ModulatedPart,
    },
}

/// `harmonic` is the place in the list: 0 for n = 1.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ModulatedPart {
    Position(usize),
    Occupancy,
    /// The index in [`Displacement::Anisotropic`], or 0.
    Displacement(usize),
    Filling {
        harmonic: usize,
        term: Term,
    },
    Shift {
        harmonic: usize,
        term: Term,
        axis: usize,
    },
    /// `component` as in `Displacement`.
    Vibration {
        harmonic: usize,
        term: Term,
        component: usize,
    },
    /// The centre and the width of the window: not for a commensurate structure, which they change
    /// by jumps.
    Centre,
    Width,
    /// `order` is the place in the list: 0 for P₁.
    WindowShift {
        order: usize,
        axis: usize,
    },
    WindowVibration {
        order: usize,
        component: usize,
    },
    MeanMoment(usize),
    Moment {
        harmonic: usize,
        term: Term,
        axis: usize,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Term {
    Cosine,
    Sine,
}

/// All reflections that symmetry makes equal: `hkl` + Σ `orders`ᵢ·kᵢ, its equivalents, and their
/// opposites.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Satellite {
    pub hkl: [i32; 3],
    /// By wave, 0 for each that is not there; all 0 for a main reflection.
    pub orders: [i32; 3],
    /// d in Å.
    pub spacing: f64,
    pub multiplicity: u32,
}

#[derive(Clone)]
pub struct ModulatedStructure {
    pub(crate) model: ModulatedModel,
    pub(crate) cell: Cell,
    pub(crate) members: Vec<Member>,
    /// For each atom, one over the number of members that keep its site.
    pub(crate) shares: Vec<f64>,
    pub(crate) section: Option<Section>,
    parameters: Vec<ModulatedParameter>,
    numbers: SatelliteNumbers,
}

/// The values of x₄ that atoms of a commensurate structure have.
#[derive(Clone, Copy)]
pub(crate) struct Section {
    /// `period`·k has whole components.
    pub period: i32,
    pub phase: f64,
}

impl ModulatedStructure {
    pub fn new(mut model: ModulatedModel) -> Result<Self, Error> {
        let cell = Cell::new(model.cell)?;
        if !(1..=MOST_WAVES).contains(&model.waves.len()) {
            return Err(Error::Waves(model.waves.len()));
        }
        let section = match (model.period, &mut model.waves[..]) {
            (Period::Incommensurate { .. }, _) => None,
            (Period::Commensurate { phase }, [wave]) => {
                let (exact, period) = fraction(*wave).ok_or(Error::Fraction(*wave))?;
                *wave = exact;
                Some(Section { period, phase })
            }
            _ => return Err(Error::SeveralWaves("a commensurate structure")),
        };
        for (number, operation) in model.operations.iter().enumerate() {
            if !fits(operation, &cell) {
                return Err(Error::Metric { operation: number });
            }
        }
        let members = close(&model.operations, &model.waves)?;
        model.check_harmonics(&members)?;
        let shares: Result<Vec<f64>, Error> = model
            .atoms
            .iter()
            .enumerate()
            .map(|(number, atom)| share(number, atom, &model, &members, &cell))
            .collect();
        let parameters = parameters(&model);
        let order = match model.period {
            Period::Incommensurate { order } => order,
            Period::Commensurate { .. } => 0,
        };
        if section.is_some() && !model.satellites.is_empty() {
            return Err(Error::ChosenSatellites);
        }
        let numbers = SatelliteNumbers::new(&model.operations, model.waves.len(), order);
        let numbers = numbers
            .choose(&model.satellites)
            .map_err(|orders| Error::NoSatellite { orders, order })?;
        Ok(Self {
            numbers,
            shares: shares?,
            model,
            cell,
            members,
            section,
            parameters,
        })
    }

    /// With the exact fractions of a commensurate wave vector.
    pub fn model(&self) -> &ModulatedModel {
        &self.model
    }

    /// Of a commensurate structure: the values of x₄ of an atom are 1/n apart.
    pub fn period(&self) -> Option<i32> {
        self.section.map(|section| section.period)
    }

    pub fn numbers(&self) -> &SatelliteNumbers {
        &self.numbers
    }

    /// In the order of every list of derivatives.
    pub fn parameters(&self) -> &[ModulatedParameter] {
        &self.parameters
    }

    /// The reflections with a spacing of at least `smallest` Å whose intensity the symmetry lets
    /// differ from zero, from the largest spacing on.
    pub fn reflections(&self, smallest: f64) -> Result<Vec<Satellite>, Error> {
        let radius = 1.0 / smallest;
        let ends = self.cell.lengths.map(|length| radius * length);
        // Those of negative order are opposites of these.
        let orders = match (self.section, self.model.period) {
            (Some(section), _) => section.period - 1,
            (None, Period::Incommensurate { order }) => i32::try_from(order).unwrap_or(i32::MAX),
            (None, Period::Commensurate { .. }) => 0,
        };
        let candidates: f64 = ends.iter().map(|end| 2.0 * end + 1.0).product();
        let count = self.model.waves.len();
        let satellites = match count {
            1 => f64::from(orders) + 1.0,
            _ => (2.0 * f64::from(orders) + 1.0).powi(count as i32),
        };
        // The negation also refuses NaN.
        if !(smallest > 0.0 && candidates * satellites <= MOST_CANDIDATES) {
            return Err(Error::Range(smallest));
        }
        let turns: BTreeSet<(Rotation, [[i32; 3]; MOST_WAVES], Rotation)> = self
            .members
            .iter()
            .filter(|member| self.keeps_section(member))
            .map(|member| (member.rotation, member.index, member.waves))
            .collect();
        let turns: Vec<Member> = turns
            .into_iter()
            .map(|(rotation, index, waves)| Member {
                rotation,
                translation: [0.0; 3],
                reverses_time: false,
                index,
                waves,
                shift: [0.0; MOST_WAVES],
            })
            .collect();
        let mut seen: BTreeSet<Indices> = BTreeSet::new();
        let mut found = Vec::new();
        let is_wanted = |orders: &[i32; MOST_WAVES]| self.numbers.is_wanted(*orders);
        for orders in half(orders, count).into_iter().filter(is_wanted) {
            let start = self.vector(([0; 3], orders));
            let ranges = std::array::from_fn::<_, 3, _>(|a| {
                (-ends[a] - start[a]).floor() as i32..=(ends[a] - start[a]).ceil() as i32
            });
            for h in ranges[0].clone() {
                for k in ranges[1].clone() {
                    for l in ranges[2].clone() {
                        let indices = ([h, k, l], orders);
                        let square = self.cell.inverse_square(self.vector(indices));
                        let is_origin = indices == ([0; 3], [0; MOST_WAVES]);
                        if is_origin || square > radius * radius || seen.contains(&indices) {
                            continue;
                        }
                        let mut set = BTreeSet::new();
                        for turn in &turns {
                            let (hkl, orders) = turn.turn(indices);
                            set.insert(self.reduced((hkl, orders)));
                            set.insert(self.reduced((hkl.map(|i| -i), orders.map(|m| -m))));
                        }
                        let multiplicity = set.len() as u32;
                        let first = set.iter().rev().find(|i| i.1 == orders).copied();
                        seen.extend(set);
                        if !self.is_absent(indices) {
                            let (hkl, orders) = first.unwrap_or(indices);
                            found.push(Satellite {
                                hkl,
                                orders,
                                spacing: square.sqrt().recip(),
                                multiplicity,
                            });
                        }
                    }
                }
            }
        }
        found.sort_by(|a, b| b.spacing.total_cmp(&a.spacing));
        Ok(found)
    }

    pub(crate) fn vector(&self, (hkl, orders): Indices) -> [f64; 3] {
        let mut q = hkl.map(f64::from);
        for (order, k) in orders.iter().zip(&self.model.waves) {
            for a in 0..3 {
                q[a] += f64::from(*order) * k[a];
            }
        }
        q
    }

    /// Of the indices of one reflection of a commensurate structure, those with 0 ≤ m < period.
    fn reduced(&self, (hkl, orders): Indices) -> Indices {
        let Some(Section { period, .. }) = self.section else {
            return (hkl, orders);
        };
        let turns = orders[0].div_euclid(period);
        let whole = self.model.waves[0].map(|c| (f64::from(period) * c).round() as i32);
        (
            std::array::from_fn(|a| hkl[a] + turns * whole[a]),
            [orders[0] - turns * period, 0, 0],
        )
    }

    /// Whether the member takes the atoms of the structure to each other, not only the functions
    /// of x₄.
    fn keeps_section(&self, member: &Member) -> bool {
        self.section.is_none_or(|Section { period, phase }| {
            let there = dot(self.model.waves[0], member.translation) + phase;
            let here = f64::from(member.waves[0][0]) * phase + member.shift[0];
            is_whole(f64::from(period) * (there - here))
        })
    }

    /// Whether the members that keep the reflection leave neither a nuclear amplitude nor a moment
    /// perpendicular to it: the number of free ones is the mean of the characters.
    fn is_absent(&self, indices: Indices) -> bool {
        let mut nuclear = Complex64::ZERO;
        let mut magnetic = Complex64::ZERO;
        let mut count = 0.0;
        let phase = self.section.map_or(0.0, |section| section.phase);
        for member in &self.members {
            if !self.keeps_section(member) || self.reduced(member.turn(indices)) != indices {
                continue;
            }
            // Of the operation of space: its translation holds the cells that the phase needs.
            let back = f64::from(indices.1[0] * (member.waves[0][0] - 1)) * phase;
            let character = Complex64::cis(TAU * (member.phase(indices) + back));
            let trace: i32 = (0..3).map(|a| member.rotation[a][a]).sum();
            nuclear += character;
            magnetic += member.moment_sign() * f64::from(trace - 1) * character;
            count += 1.0;
        }
        let has_moments = match self.model.atoms.is_empty() {
            true => self.members.iter().any(|member| member.reverses_time),
            false => (self.model.atoms.iter()).any(|atom| atom.magnetism.is_some()),
        };
        nuclear.norm() < 0.5 * count && !(has_moments && magnetic.norm() >= 0.5 * count)
    }
}

impl ModulatedModel {
    /// h₁, h₂ and h₃ of harmonic `place` + 1.
    pub fn combination(&self, place: usize) -> [i32; MOST_WAVES] {
        match self.harmonics.is_empty() {
            true => [place as i32 + 1, 0, 0],
            false => self.harmonics[place],
        }
    }

    /// The place of a combination, and whether its opposite stands there.
    pub fn place(&self, combination: [i32; MOST_WAVES]) -> Option<(usize, bool)> {
        if self.harmonics.is_empty() {
            let place = combination[0].unsigned_abs().checked_sub(1)?;
            return Some((place as usize, combination[0] < 0));
        }
        let opposite = combination.map(|h| -h);
        let mut places = self.harmonics.iter().enumerate();
        places.find_map(|(place, own)| match *own {
            own if own == combination => Some((place, false)),
            own if own == opposite => Some((place, true)),
            _ => None,
        })
    }

    /// Of all harmonics of an atom.
    pub fn combinations(&self, atom: &ModulatedAtom) -> Vec<[i32; MOST_WAVES]> {
        (0..atom.harmonics())
            .map(|place| self.combination(place))
            .collect()
    }

    fn check_harmonics(&self, members: &[Member]) -> Result<(), Error> {
        let count = self.waves.len();
        for (n, own) in self.harmonics.iter().enumerate() {
            let beyond = own[count..].iter().any(|h| *h != 0);
            if beyond || *own == [0; 3] || self.place(*own) != Some((n, false)) {
                return Err(Error::Combination(*own));
            }
        }
        for own in &self.harmonics {
            for member in members {
                let to = member.image(*own);
                if self.place(to).is_none() {
                    return Err(Error::OpenCombinations { from: *own, to });
                }
            }
        }
        if self.harmonics.is_empty() && count == 1 {
            return Ok(());
        }
        for (number, atom) in self.atoms.iter().enumerate() {
            if atom.harmonics() > self.harmonics.len() {
                return Err(Error::Combinations {
                    atom: number,
                    found: atom.harmonics(),
                    expected: self.harmonics.len(),
                });
            }
        }
        Ok(())
    }
}

impl ModulatedAtom {
    /// The length of the longest list of them.
    fn harmonics(&self) -> usize {
        let waves = self.magnetism.as_ref().map_or(0, |m| m.waves.len());
        let others = [
            self.fillings.len(),
            self.shifts.len(),
            self.vibrations.len(),
        ];
        others.into_iter().fold(waves, usize::max)
    }
}

/// The orders of `count` waves whose absolute values add up to at most `most`, one of each and its
/// opposite, from the lowest sum on.
pub(crate) fn half(most: i32, count: usize) -> Vec<[i32; MOST_WAVES]> {
    let end = |wave: usize| if wave < count { most } else { 0 };
    let mut all = Vec::new();
    for a in 0..=end(0) {
        for b in -end(1)..=end(1) {
            for c in -end(2)..=end(2) {
                let is_first = [a, b, c].into_iter().find(|m| *m != 0) > Some(0);
                if a + b.abs() + c.abs() <= most && (is_first || [a, b, c] == [0; 3]) {
                    all.push([a, b, c]);
                }
            }
        }
    }
    all.sort_by_key(|own| own.iter().map(|m| m.abs()).sum::<i32>());
    all
}

fn fraction(k: [f64; 3]) -> Option<([f64; 3], i32)> {
    let k = k.map(snap);
    (1..=LONGEST_PERIOD).find_map(|period| {
        let exact = k.map(|c| (c * f64::from(period)).round() / f64::from(period));
        let is_near = (0..3).all(|a| (exact[a] - k[a]).abs() < 1.0e-6);
        is_near.then_some((exact, period))
    })
}

fn parameters(model: &ModulatedModel) -> Vec<ModulatedParameter> {
    let mut list: Vec<_> = (0..6).map(ModulatedParameter::Cell).collect();
    if matches!(model.period, Period::Incommensurate { .. }) {
        for wave in 0..model.waves.len() {
            list.extend((0..3).map(|axis| ModulatedParameter::Wave { wave, axis }));
        }
    }
    let terms = [Term::Cosine, Term::Sine];
    for (number, atom) in model.atoms.iter().enumerate() {
        let mut parts: Vec<_> = (0..3).map(ModulatedPart::Position).collect();
        parts.push(ModulatedPart::Occupancy);
        let components = match atom.displacement {
            Displacement::Isotropic(_) => 1,
            Displacement::Anisotropic(_) => 6,
        };
        parts.extend((0..components).map(ModulatedPart::Displacement));
        for harmonic in 0..atom.fillings.len() {
            parts.extend(terms.map(|term| ModulatedPart::Filling { harmonic, term }));
        }
        for harmonic in 0..atom.shifts.len() {
            for term in terms {
                parts.extend((0..3).map(|axis| ModulatedPart::Shift {
                    harmonic,
                    term,
                    axis,
                }));
            }
        }
        for harmonic in 0..atom.vibrations.len() {
            for term in terms {
                parts.extend((0..components).map(|component| ModulatedPart::Vibration {
                    harmonic,
                    term,
                    component,
                }));
            }
        }
        if let Some(window) = &atom.window {
            if matches!(model.period, Period::Incommensurate { .. }) {
                parts.extend([ModulatedPart::Centre, ModulatedPart::Width]);
            }
            for order in 0..window.shifts.len() {
                parts.extend((0..3).map(|axis| ModulatedPart::WindowShift { order, axis }));
            }
            for order in 0..window.vibrations.len() {
                parts.extend(
                    (0..components)
                        .map(|component| ModulatedPart::WindowVibration { order, component }),
                );
            }
        }
        if let Some(magnetism) = &atom.magnetism {
            parts.extend((0..3).map(ModulatedPart::MeanMoment));
            for harmonic in 0..magnetism.waves.len() {
                for term in terms {
                    parts.extend((0..3).map(|axis| ModulatedPart::Moment {
                        harmonic,
                        term,
                        axis,
                    }));
                }
            }
        }
        list.extend(
            parts
                .into_iter()
                .map(|part| ModulatedParameter::Atom { atom: number, part }),
        );
    }
    list
}

fn share(
    number: usize,
    atom: &ModulatedAtom,
    model: &ModulatedModel,
    members: &[Member],
    cell: &Cell,
) -> Result<f64, Error> {
    // With each, how far it moves x₄, x₅ and x₆ at the site.
    let keepers: Vec<(&Member, Along)> = members
        .iter()
        .filter(|member| {
            let moved = rotate(&member.rotation, atom.position);
            (0..3).all(|a| {
                let shift = moved[a] + member.translation[a] - atom.position[a];
                (shift - shift.round()).abs() < SAME_SITE
            })
        })
        .map(|member| (member, member.delay(atom.position)))
        .collect();
    let share = 1.0 / keepers.len() as f64;
    let refused = |what| Error::Modulation { atom: number, what };
    // `image` is what a keeper makes of the coefficients.
    let check = |what, given: &[Complex64], image: &dyn Fn(&Member, Along) -> Vec<Complex64>| {
        let mut kept = vec![Complex64::ZERO; given.len()];
        for (member, shift) in &keepers {
            for (kept, image) in kept.iter_mut().zip(image(member, *shift)) {
                *kept += share * image;
            }
        }
        let largest = given.iter().map(|c| c.norm()).fold(0.0, f64::max);
        let mut pairs = kept.iter().zip(given);
        match pairs.any(|(kept, given)| (kept - given).norm() > FORBIDDEN * largest) {
            true => Err(refused(what)),
            false => Ok(()),
        }
    };
    let check_waves = |what, given: Vec<Vec<Complex64>>, turn: &Turning| {
        let size = |own: &[Complex64]| own.iter().map(|c| c.norm()).fold(0.0, f64::max);
        let mut kept: Vec<Vec<Complex64>> = Vec::new();
        let mut largest: Vec<f64> = Vec::new();
        for (n, own) in given.iter().enumerate() {
            for (member, shift) in &keepers {
                let (place, image) = member.wave(model, n, *shift, turn(member, own));
                if kept.len() <= place {
                    kept.resize(place + 1, vec![Complex64::ZERO; own.len()]);
                    largest.resize(place + 1, 0.0);
                }
                largest[place] = largest[place].max(size(own));
                for (kept, image) in kept[place].iter_mut().zip(image) {
                    *kept += share * image;
                }
            }
        }
        for (place, kept) in kept.iter().enumerate() {
            let given = given.get(place).into_iter().flatten().copied();
            let given = given.chain(std::iter::repeat(Complex64::ZERO));
            let mut pairs = kept.iter().zip(given);
            if pairs.any(|(kept, given)| (kept - given).norm() > FORBIDDEN * largest[place]) {
                return Err(refused(what));
            }
        }
        Ok(())
    };
    // Order n of the polynomials goes with (−1)ⁿ where x₄ is turned round.
    let check_window = |what, order: usize, given: &[Complex64], turn: &Turning| {
        check(what, given, &|member, _| {
            let is_odd = member.waves[0][0] < 0 && order % 2 == 1;
            let sign = if is_odd { -1.0 } else { 1.0 };
            turn(member, given).into_iter().map(|c| sign * c).collect()
        })
    };
    let three = |v: &[Complex64]| [v[0], v[1], v[2]];
    let polar: &Turning =
        &|member, shift| turn_moment(&member.rotation, three(shift), [1.0; 3]).into();
    let edges: [f64; 3] = std::array::from_fn(|a| cell.reciprocal[a][a].sqrt());
    let components = match atom.displacement {
        Displacement::Isotropic(_) => 1,
        Displacement::Anisotropic(_) => 6,
    };
    let tensor: &Turning = &|member, u| {
        if u.len() == 1 {
            return u.into();
        }
        let r = |i: usize, j: usize| f64::from(member.rotation[i][j]) * edges[j] / edges[i];
        let made = PAIRS.map(|(i, j)| {
            let parts = PAIRS.iter().zip(u).map(|(&(k, l), u)| {
                let other = if k == l { 0.0 } else { r(i, l) * r(j, k) };
                (r(i, k) * r(j, l) + other) * u
            });
            parts.sum()
        });
        made.into()
    };
    let amplitudes = |waves: &[Harmonic]| waves.iter().map(|w| w.amplitude().into()).collect();
    let fillings = atom.fillings.iter();
    let fillings = fillings.map(|[cosine, sine]| vec![Complex64::new(*cosine, *sine)]);
    check_waves("occupancy", fillings.collect(), &|_, filling| {
        filling.into()
    })?;
    check_waves("displacement", amplitudes(&atom.shifts), polar)?;
    let vibrations = atom.vibrations.iter().map(|Vibration { cosine, sine }| {
        let each = (0..components).map(|c| Complex64::new(cosine[c], sine[c]));
        each.collect()
    });
    check_waves("displacement parameters", vibrations.collect(), tensor)?;
    if let Some(window) = &atom.window {
        if model.waves.len() > 1 {
            return Err(Error::SeveralWaves("a window"));
        }
        let Window { centre, width, .. } = *window;
        if !(width > 0.0 && width <= 1.0 && centre.is_finite()) {
            return Err(Error::Window {
                atom: number,
                width,
            });
        }
        let is_kept = |(member, shift): &(&Member, Along)| {
            let moved = shift[0] + f64::from(member.waves[0][0]) * centre - centre;
            (moved - moved.round()).abs() < SAME_SITE
        };
        if !keepers.iter().all(is_kept) {
            return Err(refused("window"));
        }
        for (i, shift) in window.shifts.iter().enumerate() {
            check_window("displacement", i + 1, &shift.map(Complex64::from), polar)?;
        }
        for (i, u) in window.vibrations.iter().enumerate() {
            let given = &u.map(Complex64::from)[..components];
            check_window("displacement parameters", i + 1, given, tensor)?;
        }
    }
    if let Some(magnetism) = &atom.magnetism {
        let turn: &Turning = &|member, moment| {
            let turned = turn_moment(&member.rotation, three(moment), cell.lengths);
            turned.map(|c| member.moment_sign() * c).into()
        };
        let mean = magnetism.mean.map(Complex64::from);
        check("moment", &mean, &|member, _| turn(member, &mean))?;
        check_waves("moment", amplitudes(&magnetism.waves), turn)?;
    }
    Ok(share)
}

type Turning<'a> = dyn Fn(&Member, &[Complex64]) -> Vec<Complex64> + 'a;

impl Member {
    /// The place of harmonic `place` + 1 at an image whose x₄, x₅ and x₆ are moved by `shift`, and
    /// its amplitude there, where `turned` is the one before with its components turned.
    pub fn wave(
        &self,
        model: &ModulatedModel,
        place: usize,
        shift: Along,
        turned: impl IntoIterator<Item = Complex64>,
    ) -> (usize, Vec<Complex64>) {
        let combination = self.image(model.combination(place));
        let (place, is_opposite) = model
            .place(combination)
            .expect("the list holds the images of its combinations");
        let delay = Complex64::cis(TAU * dot(combination.map(f64::from), shift));
        let moved = turned.into_iter().map(|c| {
            let c = delay * c;
            if is_opposite { c.conj() } else { c }
        });
        (place, moved.collect())
    }
}

impl Harmonic {
    /// S in Re[S·exp(−2πi(h₁·x₄ + h₂·x₅ + h₃·x₆))].
    pub(crate) fn amplitude(&self) -> [Complex64; 3] {
        std::array::from_fn(|a| Complex64::new(self.cosine[a], self.sine[a]))
    }
}
