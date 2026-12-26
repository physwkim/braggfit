//! Modulated structure of a phase in terms of the sites of its average one. The intensity itself
//! is that of `hrpd_magnetic`.

use hrpd_magnetic as magnetic;
use magnetic::{Complex64, ModulatedParameter, ModulatedPart, Operation, Term};
use serde::{Deserialize, Serialize};

use crate::density::{Density, Multipole, Shape};
use crate::displacement::{COMPONENTS, Displacement, INDICES};
use crate::harmonics::Metric;
use crate::magnetic::{
    AXES, Built, By, Densities, Kind, MagneticFormFactor, MagneticModel, Now, Nuclear, Own,
    SiteNow, Tied, UNBOUNDED, allowed, cells, determinant, from_integer, moved, of_crate, refusal,
    tie, wave_ties,
};
use crate::{EngineError, Phase, RayKind, unsupported};

/// Harmonics, or orders of Legendre polynomials, of one atom.
const MOST: usize = 12;
/// Of an atom, the part of the wave that it fills and its displacement parameters along it.
pub(crate) type AlongWave = (f64, Vec<magnetic::Displacement>);

/// Of a crenel, in periods.
const NARROWEST: f64 = 1.0e-3;

/// Waves of position, occupancy, displacement parameters and moment along a phase, whose own atoms
/// are the average structure. With r the average position of an atom, its cell included, x₄ = k·r,
/// and harmonic n is `cosine`·cos(2πn x₄) + `sine`·sin(2πn x₄).
///
/// [`crate::Magnetic`] counts its waves from the cell R of an atom at r = R + x instead: the same
/// moments have `real` + i `imaginary` = (`cosine` + i `sine`)·exp(−2πi k·x) there.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Modulated {
    /// Generators of the superspace group, as `x1,-x2,x3,-x4+1/2` with −1 as a fifth item for time
    /// reversal, centring translations included. Without x₄ they are the space group of the phase.
    #[serde(default)]
    pub operations: Vec<String>,
    /// In reciprocal lattice units.
    pub wave: [f64; 3],
    pub period: Period,
    #[serde(default)]
    pub atoms: Vec<ModulatedAtom>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Period {
    /// With satellites up to ± `order`.
    Incommensurate { order: u32 },
    /// The wave vector is a fraction and stays; x₄ = k·r + `phase`.
    Commensurate { phase: f64 },
}

/// Harmonic n is at n − 1 of each list.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModulatedAtom {
    /// Label of an atom of the phase; one that is not in the list has no waves.
    pub site: String,
    /// Added to the occupancy: `[cosine, sine]`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub occupancy: Vec<[f64; 2]>,
    /// Added to the position, in parts of a, b and c.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub position: Vec<Harmonic>,
    /// Added to the displacement parameters.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub displacement: Vec<DisplacementWave>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub crenel: Option<Crenel>,
    /// Neutrons alone see it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub moment: Option<ModulatedMoment>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Harmonic {
    #[serde(default)]
    pub cosine: [f64; 3],
    #[serde(default)]
    pub sine: [f64; 3],
}

/// Å², one number each for an isotropic atom, u11, u22, u33, u23, u13 and u12 for an anisotropic one.
/// Nothing stands for zeros.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DisplacementWave {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cosine: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sine: Vec<f64>,
}

/// Petříček, van der Lee & Evain, Acta Cryst. A51 (1995) 529: the atom is there for x₄ from `centre`
/// − `width`/2 to `centre` + `width`/2 alone, and its occupancy is that inside. From one end to the
/// other t goes from −1 to 1, and the Legendre polynomial Pₙ(t) is at n − 1 of each list.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Crenel {
    pub centre: f64,
    /// In periods, up to 1.
    pub width: f64,
    /// Added to the position, in parts of a, b and c.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub position: Vec<[f64; 3]>,
    /// Added to the displacement parameters, as in [`DisplacementWave`].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub displacement: Vec<Vec<f64>>,
}

/// μ_B along unit vectors parallel to a, b and c.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModulatedMoment {
    pub form_factor: MagneticFormFactor,
    /// As in [`crate::MagneticAtom`]; the same at every x₄.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub multipoles: Vec<Multipole>,
    #[serde(default)]
    pub mean: [f64; 3],
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub waves: Vec<Harmonic>,
}

impl Modulated {
    /// The labels of the sites with moments.
    pub(crate) fn carriers(&self) -> Vec<&str> {
        let atoms = self.atoms.iter().filter(|atom| atom.moment.is_some());
        atoms.map(|atom| atom.site.as_str()).collect()
    }

    /// The same but for the values that a refinement moves.
    pub(crate) fn same_structure(&self, other: &Self) -> bool {
        let still = |modulated: &Self| {
            let mut still = modulated.clone();
            if matches!(still.period, Period::Incommensurate { .. }) {
                still.wave = [0.0; 3];
            }
            for (_, _, value) in still.values() {
                *value = 0.0;
            }
            still
        };
        still(self) == still(other)
    }

    /// Largest order of a satellite. Those of a commensurate structure have the lowest of the
    /// orders that fall on their place, which is at most half the period of the wave.
    pub(crate) fn harmonics(&self) -> usize {
        match self.period {
            Period::Incommensurate { order } => order as usize,
            Period::Commensurate { .. } => {
                // With the tolerances by which hrpd-magnetic finds the fractions.
                let wave = self.wave.map(|c| {
                    let nearest = (24.0 * c).round() / 24.0;
                    if (c - nearest).abs() < 5.0e-4 {
                        nearest
                    } else {
                        c
                    }
                });
                let is_period = |n: &usize| {
                    let n = *n as f64;
                    (wave.iter()).all(|c| ((c * n).round() / n - c).abs() < 1.0e-6)
                };
                (1..=1000).find(is_period).map_or(0, |period| period / 2)
            }
        }
    }

    /// At the cell and atoms of `phase`, for neutrons: with the moments.
    pub fn structure(&self, phase: &Phase) -> Result<magnetic::ModulatedStructure, EngineError> {
        let model = ModulatedModel::new(self, &phase.nuclear()?, true)?;
        let own: Vec<f64> = model.own.iter().map(|own| own.default).collect();
        model.built(phase.cell(), &phase.nuclear()?.sites, &own)
    }

    /// Where in 0 to 1 the symmetry lets a crenel of an atom have its centre; `None`: anywhere.
    pub fn crenel_centres(
        &self,
        phase: &Phase,
        site: &str,
    ) -> Result<Option<Vec<f64>>, EngineError> {
        let nuclear = phase.nuclear()?;
        let bare = Self {
            atoms: Vec::new(),
            ..self.clone()
        };
        ModulatedModel::new(&bare, &nuclear, false)?;
        let place = nuclear.labels.iter().position(|label| *label == site);
        let place = place.ok_or_else(|| unsupported(format!("{site}: no such atom")))?;
        let position = nuclear.sites[place].position;
        let generators = self.operations.iter().map(|text| Operation::parse(text));
        let members = close(&generators.collect::<Result<Vec<_>, _>>().map_err(refusal)?);
        let keepers: Vec<&Member> = members.iter().filter(|m| m.keeps(position)).collect();
        Ok(centres(&keepers, position))
    }

    /// Every coefficient with the place of its atom in the list and what it is.
    fn values(&mut self) -> Vec<(usize, ModulatedPart, &mut f64)> {
        const TERMS: [Term; 2] = [Term::Cosine, Term::Sine];
        let moves = matches!(self.period, Period::Incommensurate { .. });
        let mut all = Vec::new();
        for (a, atom) in self.atoms.iter_mut().enumerate() {
            for (harmonic, pair) in atom.occupancy.iter_mut().enumerate() {
                let pair = TERMS.into_iter().zip(pair);
                all.extend(pair.map(|(term, v)| (a, ModulatedPart::Filling { harmonic, term }, v)));
            }
            for (harmonic, wave) in atom.position.iter_mut().enumerate() {
                for (term, vector) in TERMS.into_iter().zip([&mut wave.cosine, &mut wave.sine]) {
                    all.extend(vector.iter_mut().enumerate().map(|(axis, v)| {
                        let part = ModulatedPart::Shift {
                            harmonic,
                            term,
                            axis,
                        };
                        (a, part, v)
                    }));
                }
            }
            for (harmonic, wave) in atom.displacement.iter_mut().enumerate() {
                let count = wave.cosine.len().max(wave.sine.len());
                for (term, list) in TERMS.into_iter().zip([&mut wave.cosine, &mut wave.sine]) {
                    list.resize(count, 0.0);
                    all.extend(list.iter_mut().enumerate().map(|(component, v)| {
                        let part = ModulatedPart::Vibration {
                            harmonic,
                            term,
                            component,
                        };
                        (a, part, v)
                    }));
                }
            }
            if let Some(crenel) = &mut atom.crenel {
                if moves {
                    all.push((a, ModulatedPart::Centre, &mut crenel.centre));
                    all.push((a, ModulatedPart::Width, &mut crenel.width));
                }
                for (order, vector) in crenel.position.iter_mut().enumerate() {
                    let parts = vector.iter_mut().enumerate();
                    all.extend(
                        parts.map(|(axis, v)| (a, ModulatedPart::WindowShift { order, axis }, v)),
                    );
                }
                for (order, list) in crenel.displacement.iter_mut().enumerate() {
                    all.extend(list.iter_mut().enumerate().map(|(component, v)| {
                        (a, ModulatedPart::WindowVibration { order, component }, v)
                    }));
                }
            }
            if let Some(moment) = &mut atom.moment {
                let mean = moment.mean.iter_mut().enumerate();
                all.extend(mean.map(|(axis, v)| (a, ModulatedPart::MeanMoment(axis), v)));
                for (harmonic, wave) in moment.waves.iter_mut().enumerate() {
                    for (term, vector) in TERMS.into_iter().zip([&mut wave.cosine, &mut wave.sine])
                    {
                        all.extend(vector.iter_mut().enumerate().map(|(axis, v)| {
                            let part = ModulatedPart::Moment {
                                harmonic,
                                term,
                                axis,
                            };
                            (a, part, v)
                        }));
                    }
                }
            }
        }
        all
    }
}

/// A point (x, x₄) goes to (`rotation`·x + `translation`, `index`·x + `sign`·x₄ + `shift`).
#[derive(Clone)]
struct Member {
    rotation: [[i32; 3]; 3],
    translation: [f64; 3],
    reverses_time: bool,
    index: [i32; 3],
    sign: i32,
    shift: f64,
}

impl Member {
    fn after(&self, first: &Self) -> Self {
        let whole = |row: [i32; 3]| -> [i32; 3] {
            std::array::from_fn(|j| (0..3).map(|l| row[l] * first.rotation[l][j]).sum())
        };
        let index = whole(self.index);
        Self {
            rotation: self.rotation.map(whole),
            translation: moved(&self.rotation, self.translation, first.translation)
                .map(|t| t - t.round()),
            reverses_time: self.reverses_time != first.reverses_time,
            index: std::array::from_fn(|j| index[j] + self.sign * first.index[j]),
            sign: self.sign * first.sign,
            shift: along(self.index, first.translation)
                + f64::from(self.sign) * first.shift
                + self.shift,
        }
    }

    fn is(&self, other: &Self) -> bool {
        self.rotation == other.rotation
            && self.reverses_time == other.reverses_time
            && self.sign == other.sign
            && from_integer(self.shift - other.shift) < 1.0e-3
            && (0..3).all(|i| from_integer(self.translation[i] - other.translation[i]) < 1.0e-3)
    }

    fn keeps(&self, position: [f64; 3]) -> bool {
        let to = moved(&self.rotation, self.translation, position);
        cells(to, position).is_some()
    }

    /// What the operation makes of a wave `cosine` + i `sine` of components at the site it keeps.
    /// `turn` is without the wave.
    fn image<const N: usize>(
        &self,
        harmonic: usize,
        position: [f64; 3],
        given: [Complex64; N],
        turn: impl Fn(usize, usize) -> f64,
    ) -> [Complex64; N] {
        let delay = harmonic as f64 * (along(self.index, position) + self.shift);
        let phase = Complex64::cis(std::f64::consts::TAU * delay);
        std::array::from_fn(|i| {
            let made: Complex64 = (0..N).map(|j| given[j] * turn(i, j)).sum();
            phase * if self.sign < 0 { made.conj() } else { made }
        })
    }

    fn axial(&self) -> f64 {
        f64::from(determinant(&self.rotation) * if self.reverses_time { -1 } else { 1 })
    }
}

fn along(index: [i32; 3], v: [f64; 3]) -> f64 {
    (0..3).map(|i| f64::from(index[i]) * v[i]).sum()
}

/// `hrpd_magnetic` has accepted the generators, so that they do close.
fn close(generators: &[Operation]) -> Vec<Member> {
    let generators: Vec<Member> = (generators.iter())
        .map(|operation| {
            let extra = &operation.extra[0];
            Member {
                rotation: operation.rotation,
                translation: operation.translation,
                reverses_time: operation.reverses_time,
                index: extra.index,
                sign: extra.waves[0],
                shift: extra.translation,
            }
        })
        .collect();
    let mut members = vec![Member {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
        reverses_time: false,
        index: [0; 3],
        sign: 1,
        shift: 0.0,
    }];
    let mut next = 0;
    while next < members.len() {
        for generator in &generators {
            let made = generator.after(&members[next]);
            if !members.iter().any(|known| known.is(&made)) {
                members.push(made);
            }
        }
        next += 1;
    }
    members
}

/// The rows that a wave of N components, cosines before sines, has to be orthogonal to.
fn wave_rows<const N: usize>(
    keepers: &[&Member],
    harmonic: usize,
    position: [f64; 3],
    turn: impl Fn(&Member, usize, usize) -> f64,
) -> Vec<Vec<f64>> {
    let mut rows = Vec::new();
    for member in keepers {
        let columns: Vec<[Complex64; N]> = (0..2 * N)
            .map(|c| {
                let mut unit = [Complex64::ZERO; N];
                unit[c % N] = [Complex64::ONE, Complex64::I][c / N];
                let made = member.image(harmonic, position, unit, |i, j| turn(member, i, j));
                std::array::from_fn(|i| made[i] - unit[i])
            })
            .collect();
        for i in 0..N {
            rows.push(columns.iter().map(|c| c[i].re).collect());
            rows.push(columns.iter().map(|c| c[i].im).collect());
        }
    }
    rows
}

/// The rows that what is the same at all x₄ has to be orthogonal to. `turn` is what an operation
/// makes of it.
fn still_rows(
    keepers: &[&Member],
    width: usize,
    turn: impl Fn(&Member, usize, usize) -> f64,
) -> Vec<Vec<f64>> {
    let mut rows = Vec::new();
    for member in keepers {
        for i in 0..width {
            let row = (0..width).map(|j| turn(member, i, j) - f64::from(u8::from(i == j)));
            rows.push(row.collect());
        }
    }
    rows
}

/// Where in 0 to 1 the operations that keep a site let a crenel have its centre; `None`: anywhere.
fn centres(keepers: &[&Member], position: [f64; 3]) -> Option<Vec<f64>> {
    let shift = |member: &Member| along(member.index, position) + member.shift;
    let still = |centre: &f64| {
        let left = |m: &Member| shift(m) + f64::from(m.sign) * centre - centre;
        keepers.iter().all(|m| from_integer(left(m)) < 1.0e-3)
    };
    match keepers.iter().find(|m| m.sign < 0) {
        Some(turned) => {
            let both = [0.0, 0.5].map(|half| (0.5 * shift(turned) + half).rem_euclid(1.0));
            Some(both.into_iter().filter(still).collect())
        }
        None if still(&0.0) => None,
        None => Some(Vec::new()),
    }
}

#[derive(Clone)]
pub(crate) struct ModulatedModel {
    pub(crate) own: Vec<Own>,
    /// As given, with an atom for every site of the phase.
    template: magnetic::ModulatedModel,
    wave: Vec<Tied>,
    /// Of the coefficients in the order of [`Modulated::values`]; the site is that of the phase.
    raw: Vec<(usize, ModulatedPart, Tied)>,
    /// By site, −1 operations that keep it: how they count its coordinates in x₄.
    turning: Vec<Vec<[i32; 3]>>,
    /// By site.
    shapes: Vec<Option<Shape>>,
}

impl ModulatedModel {
    /// Without `moments` nothing is left of them, as X-rays have it.
    pub(crate) fn new(
        spec: &Modulated,
        nuclear: &Nuclear,
        moments: bool,
    ) -> Result<Self, EngineError> {
        let generators: Vec<Operation> = (spec.operations.iter())
            .map(|text| Operation::parse(text).map_err(refusal))
            .collect::<Result<_, _>>()?;
        if !spec.wave.iter().all(|v| v.is_finite()) {
            return Err(unsupported("a wave vector without numbers".into()));
        }
        let period = match spec.period {
            Period::Incommensurate { order } => magnetic::Period::Incommensurate { order },
            Period::Commensurate { phase } if phase.is_finite() => {
                magnetic::Period::Commensurate { phase }
            }
            Period::Commensurate { .. } => {
                return Err(unsupported("a phase that is not a number".into()));
            }
        };
        let mut template = magnetic::ModulatedModel {
            cell: nuclear.cell,
            operations: generators,
            waves: vec![spec.wave],
            harmonics: Vec::new(),
            period,
            atoms: Vec::new(),
        };
        // Refuses what does not close or does not keep the wave.
        magnetic::ModulatedStructure::new(template.clone()).map_err(refusal)?;
        let members = close(&template.operations);
        check_group(&members, nuclear)?;

        let mut model = Self {
            own: Vec::new(),
            template: template.clone(),
            wave: Vec::new(),
            raw: Vec::new(),
            turning: Vec::new(),
            shapes: vec![None; nuclear.sites.len()],
        };
        let waves = members.iter().map(|m| (m.rotation, m.sign)).collect();
        let still = matches!(spec.period, Period::Commensurate { .. });
        model.wave = wave_ties(&mut model.own, spec.wave, waves, still, "");

        template.atoms = (nuclear.sites.iter())
            .map(|site| magnetic::ModulatedAtom {
                position: site.position,
                occupancy: site.occupancy,
                displacement: of_crate(site.displacement),
                fillings: Vec::new(),
                shifts: Vec::new(),
                vibrations: Vec::new(),
                window: None,
                magnetism: None,
            })
            .collect();
        let mut places = Vec::new();
        for atom in &spec.atoms {
            let named = nuclear.labels.iter().position(|label| *label == atom.site);
            let site = named.ok_or_else(|| {
                unsupported(format!(
                    "modulated atom {}: the phase has no such atom",
                    atom.site
                ))
            })?;
            if places.contains(&site) {
                return Err(unsupported(format!(
                    "modulated atom {}: it is in the list twice",
                    atom.site
                )));
            }
            places.push(site);
            let waves = atom.moment.iter().map(|moment| moment.waves.len());
            let own = [
                atom.occupancy.len(),
                atom.position.len(),
                atom.displacement.len(),
            ];
            let crenel = atom.crenel.iter();
            let orders = crenel.flat_map(|c| [c.position.len(), c.displacement.len()]);
            if waves.chain(own).chain(orders).max().unwrap_or(0) > MOST {
                return Err(unsupported(format!(
                    "modulated atom {}: more than {MOST} harmonics",
                    atom.site
                )));
            }
            let made = &mut template.atoms[site];
            made.fillings = vec![[0.0; 2]; atom.occupancy.len()];
            made.shifts = vec![magnetic::Harmonic::default(); atom.position.len()];
            made.vibrations = vec![magnetic::Vibration::default(); atom.displacement.len()];
            made.window = atom.crenel.as_ref().map(|crenel| magnetic::Window {
                centre: crenel.centre,
                width: crenel.width,
                shifts: vec![[0.0; 3]; crenel.position.len()],
                vibrations: vec![[0.0; 6]; crenel.displacement.len()],
            });
            if let (true, Some(moment)) = (moments, &atom.moment) {
                made.magnetism = Some(magnetic::Magnetism {
                    form_factor: moment.form_factor.plain()?,
                    mean: [0.0; 3],
                    waves: vec![magnetic::Harmonic::default(); moment.waves.len()],
                });
            }
        }
        model.template = template;
        model.turning = vec![Vec::new(); nuclear.sites.len()];
        for (atom, &site) in spec.atoms.iter().zip(&places) {
            let position = nuclear.sites[site].position;
            let keepers: Vec<&Member> = members.iter().filter(|m| m.keeps(position)).collect();
            let turning = keepers.iter().filter(|m| m.sign < 0).map(|m| m.index);
            model.turning[site] = turning.collect();
            model.add_atom(atom, site, nuclear, &keepers, moments)?;
            if let (true, Some(moment)) = (moments, &atom.moment) {
                model.shapes[site] = Shape::new(
                    &atom.site.replace('/', "_"),
                    &moment.form_factor.curve,
                    &moment.multipoles,
                    &nuclear.keepers(site),
                    nuclear.cell,
                    &mut model.own,
                )?;
            }
        }
        Ok(model)
    }

    /// Ties every coefficient of an atom to what the operations that keep it leave free.
    fn add_atom(
        &mut self,
        atom: &ModulatedAtom,
        site: usize,
        nuclear: &Nuclear,
        keepers: &[&Member],
        moments: bool,
    ) -> Result<(), EngineError> {
        const TERMS: [(Term, &str); 2] = [(Term::Cosine, "c"), (Term::Sine, "s")];
        let position = nuclear.sites[site].position;
        let what = format!("modulated atom {}", atom.site);
        let prefix = atom.site.replace('/', "_");
        let polar = |m: &Member, i: usize, j: usize| f64::from(m.rotation[i][j]);
        let axial = |m: &Member, i: usize, j: usize| m.axial() * polar(m, i, j);
        if let Some(crenel) = &atom.crenel {
            self.add_window(crenel, site, position, keepers, &prefix)?;
        }
        let mut add = |parts: Vec<(ModulatedPart, String)>,
                       given: &[f64],
                       rows: Vec<Vec<f64>>,
                       seen: bool| {
            let directions = allowed(rows, given.len());
            let (parts, names): (Vec<_>, Vec<_>) = parts.into_iter().unzip();
            let mut unseen = Vec::new();
            let own = if seen { &mut self.own } else { &mut unseen };
            let tied = tie(own, &what, names, given, &directions)?;
            if seen {
                let tied = parts.into_iter().zip(tied);
                self.raw.extend(tied.map(|(part, tied)| (site, part, tied)));
            }
            Ok::<_, EngineError>(())
        };
        for (harmonic, pair) in atom.occupancy.iter().enumerate() {
            let parts = TERMS.map(|(term, letter)| {
                let name = format!("{prefix}/occ_{letter}{}", harmonic + 1);
                (ModulatedPart::Filling { harmonic, term }, name)
            });
            let rows = wave_rows::<1>(keepers, harmonic + 1, position, |_, _, _| 1.0);
            add(parts.into(), pair, rows, true)?;
        }
        for (harmonic, wave) in atom.position.iter().enumerate() {
            let parts = TERMS.into_iter().flat_map(|(term, letter)| {
                let name = move |axis| format!("{}_{letter}{}", AXES[axis], harmonic + 1);
                (0..3).map(move |axis| {
                    let part = ModulatedPart::Shift {
                        harmonic,
                        term,
                        axis,
                    };
                    (part, name(axis))
                })
            });
            let parts = parts.map(|(part, name)| (part, format!("{prefix}/{name}")));
            let rows = wave_rows::<3>(keepers, harmonic + 1, position, polar);
            let given = [wave.cosine, wave.sine].concat();
            add(parts.collect(), &given, rows, true)?;
        }
        let names: &[&str] = match nuclear.sites[site].displacement {
            Displacement::Isotropic(_) => &["uiso"],
            Displacement::Anisotropic(_) => &COMPONENTS,
        };
        let complete = |given: &[f64]| match given.len() == names.len() {
            true => Ok(()),
            false => Err(unsupported(format!(
                "{what}: a wave of its displacement parameters needs {} numbers ({}), not {}",
                names.len(),
                names.join(", "),
                given.len()
            ))),
        };
        let edges: [f64; 3] = std::array::from_fn(|i| {
            let unit = std::array::from_fn(|j| f64::from(u8::from(i == j)));
            Metric::new(nuclear.cell).q_squared(unit).0.sqrt()
        });
        // What it makes of component b in component a.
        let tensor = |m: &Member, a: usize, b: usize| {
            let r = |i: usize, j: usize| f64::from(m.rotation[i][j]) * edges[j] / edges[i];
            let ((i, j), (k, l)) = (INDICES[a], INDICES[b]);
            let other = if k == l { 0.0 } else { r(i, l) * r(j, k) };
            r(i, k) * r(j, l) + other
        };
        let first = |_: &Member, _: usize, _: usize| 1.0;
        for (harmonic, wave) in atom.displacement.iter().enumerate() {
            let zeros = vec![0.0; names.len()];
            let given = [&wave.cosine, &wave.sine].map(|own| match own.is_empty() {
                true => &zeros,
                false => own,
            });
            given.iter().try_for_each(|own| complete(own))?;
            let parts = TERMS.into_iter().flat_map(|(term, letter)| {
                let prefix = &prefix;
                (names.iter().enumerate()).map(move |(component, name)| {
                    let part = ModulatedPart::Vibration {
                        harmonic,
                        term,
                        component,
                    };
                    (part, format!("{prefix}/{name}_{letter}{}", harmonic + 1))
                })
            });
            let rows = match names.len() {
                1 => wave_rows::<1>(keepers, harmonic + 1, position, first),
                _ => wave_rows::<6>(keepers, harmonic + 1, position, tensor),
            };
            add(
                parts.collect(),
                &given.map(|v| v.as_slice()).concat(),
                rows,
                true,
            )?;
        }
        if let Some(crenel) = &atom.crenel {
            // Order n of the polynomials goes with (−1)ⁿ where x₄ is turned round.
            let sign = |m: &Member, order: usize| match m.sign < 0 && order.is_multiple_of(2) {
                true => -1.0,
                false => 1.0,
            };
            for (order, given) in crenel.position.iter().enumerate() {
                let parts = (0..3).map(|axis| {
                    let name = format!("{prefix}/{}_l{}", AXES[axis], order + 1);
                    (ModulatedPart::WindowShift { order, axis }, name)
                });
                let rows = still_rows(keepers, 3, |m, i, j| sign(m, order) * polar(m, i, j));
                add(parts.collect(), given, rows, true)?;
            }
            for (order, given) in crenel.displacement.iter().enumerate() {
                complete(given)?;
                let parts = names.iter().enumerate().map(|(component, name)| {
                    let part = ModulatedPart::WindowVibration { order, component };
                    (part, format!("{prefix}/{name}_l{}", order + 1))
                });
                let rows = match names.len() {
                    1 => still_rows(keepers, 1, |m, _, _| sign(m, order)),
                    _ => still_rows(keepers, 6, |m, i, j| sign(m, order) * tensor(m, i, j)),
                };
                add(parts.collect(), given, rows, true)?;
            }
        }
        let Some(moment) = &atom.moment else {
            return Ok(());
        };
        let parts = (0..3).map(|axis| {
            let name = format!("{prefix}/m{}", AXES[axis]);
            (ModulatedPart::MeanMoment(axis), name)
        });
        let rows = still_rows(keepers, 3, axial);
        add(parts.collect(), &moment.mean, rows, moments)?;
        for (harmonic, wave) in moment.waves.iter().enumerate() {
            let parts = TERMS.into_iter().flat_map(|(term, letter)| {
                let name = move |axis| format!("m{}_{letter}{}", AXES[axis], harmonic + 1);
                (0..3).map(move |axis| {
                    let part = ModulatedPart::Moment {
                        harmonic,
                        term,
                        axis,
                    };
                    (part, name(axis))
                })
            });
            let parts = parts.map(|(part, name)| (part, format!("{prefix}/{name}")));
            let rows = wave_rows::<3>(keepers, harmonic + 1, position, axial);
            let given = [wave.cosine, wave.sine].concat();
            add(parts.collect(), &given, rows, moments)?;
        }
        Ok(())
    }

    /// The ends of the window of a commensurate structure stay: it changes by jumps with them.
    fn add_window(
        &mut self,
        crenel: &Crenel,
        site: usize,
        position: [f64; 3],
        keepers: &[&Member],
        prefix: &str,
    ) -> Result<(), EngineError> {
        let Crenel { centre, width, .. } = *crenel;
        if !(centre.is_finite() && (NARROWEST..=1.0).contains(&width)) {
            return Err(unsupported(format!(
                "modulated atom {prefix}: a crenel needs a centre and a width from {NARROWEST} to 1"
            )));
        }
        let allowed = centres(keepers, position);
        if let Some(all) = &allowed
            && !all.iter().any(|own| from_integer(own - centre) < 1.0e-3)
        {
            let words: Vec<String> = all.iter().map(|own| format!("{own:.4}")).collect();
            return Err(unsupported(match all.is_empty() {
                true => format!(
                    "modulated atom {prefix}: an operation that keeps its site moves x4, and no \
                     crenel is the same after it"
                ),
                false => format!(
                    "modulated atom {prefix}: the symmetry of its site leaves a crenel the centres \
                     {} alone",
                    words.join(" and ")
                ),
            }));
        }
        if matches!(self.template.period, magnetic::Period::Commensurate { .. }) {
            return Ok(());
        }
        let ends = [
            (
                ModulatedPart::Centre,
                "centre",
                centre,
                UNBOUNDED,
                allowed.is_some(),
            ),
            (
                ModulatedPart::Width,
                "width",
                width,
                [NARROWEST, 1.0],
                false,
            ),
        ];
        for (part, name, default, limits, is_fixed) in ends {
            let name = format!("{prefix}/crenel_{name}");
            let mut tied = Tied {
                name: name.clone(),
                reference: default,
                by: Vec::new(),
            };
            if !is_fixed {
                tied.reference = 0.0;
                tied.by.push((self.own.len(), 1.0));
                self.own.push(Own {
                    name,
                    default,
                    kind: Kind::Coefficient,
                    limits,
                });
            }
            self.raw.push((site, part, tied));
        }
        Ok(())
    }

    /// Whether a move of the site turns the waves that its symmetry allows. The coefficients would
    /// then not keep their directions, so that the coordinate is held.
    pub(crate) fn holds(&self, site: usize, direction: [f64; 3]) -> bool {
        (self.turning[site].iter()).any(|&index| along(index, direction).abs() > 1.0e-9)
    }

    fn built(
        &self,
        cell: [f64; 6],
        sites: &[SiteNow],
        own: &[f64],
    ) -> Result<magnetic::ModulatedStructure, EngineError> {
        let mut model = self.template.clone();
        model.cell = cell;
        model.waves = vec![std::array::from_fn(|i| self.wave[i].at(own))];
        for (atom, site) in model.atoms.iter_mut().zip(sites) {
            atom.position = site.position;
            atom.occupancy = site.occupancy;
            atom.displacement = of_crate(site.displacement);
        }
        for (site, atom) in model.atoms.iter_mut().enumerate() {
            self.put(site, atom, own);
        }
        magnetic::ModulatedStructure::new(model).map_err(refusal)
    }

    /// Gives the atom of a site the coefficients of its waves.
    pub(crate) fn put(&self, site: usize, atom: &mut magnetic::ModulatedAtom, own: &[f64]) {
        for (_, part, tied) in self.raw.iter().filter(|raw| raw.0 == site) {
            *coefficient(atom, *part) = tied.at(own);
        }
    }

    /// Of `atoms`, every coefficient that is not fixed by the symmetry: whether it is the centre of
    /// a crenel, the parameters it follows, and its value.
    pub(crate) fn coefficients(
        &self,
        atoms: &[magnetic::ModulatedAtom],
    ) -> impl Iterator<Item = (bool, &[(usize, f64)], f64)> {
        self.raw.iter().map(|(site, part, tied)| {
            let value = *coefficient(&mut atoms[*site].clone(), *part);
            (matches!(part, ModulatedPart::Centre), &*tied.by, value)
        })
    }

    /// The sites whose waves have some of these parameters; `None` if one of them is of no wave.
    pub(crate) fn touched(&self, own: impl Iterator<Item = usize>) -> Option<Vec<usize>> {
        let mut found = Vec::new();
        for i in own {
            let with = |raw: &&(usize, ModulatedPart, Tied)| raw.2.by.iter().any(|by| by.0 == i);
            let sites: Vec<usize> = self.raw.iter().filter(with).map(|raw| raw.0).collect();
            if sites.is_empty() {
                return None;
            }
            found.extend(sites);
        }
        found.sort_unstable();
        found.dedup();
        Some(found)
    }

    fn at(&self, cell: [f64; 6], sites: &[SiteNow], own: &[f64]) -> Result<Now, EngineError> {
        let built = self.built(cell, sites, own)?;
        let add = |tied: &Tied| -> Vec<(By, f64)> {
            tied.by.iter().map(|&(n, w)| (By::Own(n), w)).collect()
        };
        let of_shapes = (self.shapes.iter().flatten())
            .flat_map(Shape::own)
            .map(|n| vec![(By::Own(n), 1.0)]);
        let targets = (built.parameters().iter())
            .map(|parameter| match *parameter {
                ModulatedParameter::Cell(i) => vec![(By::Cell(i), 1.0)],
                ModulatedParameter::Wave { axis, .. } => add(&self.wave[axis]),
                ModulatedParameter::Atom { atom, part } => match part {
                    ModulatedPart::Position(i) => vec![(By::Coordinate(atom, i), 1.0)],
                    ModulatedPart::Occupancy => vec![(By::Occupancy(atom), 1.0)],
                    ModulatedPart::Displacement(i) => match sites[atom].displacement {
                        Displacement::Isotropic(_) => {
                            vec![(By::Isotropic(atom), 1.0)]
                        }
                        Displacement::Anisotropic(_) => {
                            vec![(By::Tensor(atom, i), 1.0)]
                        }
                    },
                    part => (self.raw.iter())
                        .find(|(site, own, _)| *site == atom && *own == part)
                        .map(|(.., tied)| add(tied))
                        .unwrap_or_default(),
                },
            })
            .chain(of_shapes)
            .collect();
        // `hrpd_magnetic` turns q into the frame of the site itself.
        let still = vec![[[1, 0, 0], [0, 1, 0], [0, 0, 1]]];
        let density =
            |shape: &Option<Shape>| Some(Density::new(shape.clone()?, own, still.clone()));
        Ok(Now {
            built: Built::Modulated(Box::new(built)),
            targets,
            densities: Densities::new(cell, self.shapes.iter().map(density).collect()),
        })
    }

    /// Of every site the filled part, and the displacements that the waves give it.
    pub(crate) fn seen(
        &self,
        cell: [f64; 6],
        sites: &[SiteNow],
        own: &[f64],
    ) -> Result<Vec<(f64, Vec<magnetic::Displacement>)>, EngineError> {
        let built = self.built(cell, sites, own)?;
        let all = (0..sites.len()).map(|site| (built.filling(site), built.displacements(site)));
        Ok(all.collect())
    }

    /// The structure at other values, to be saved. X-rays leave the moments as they were.
    pub(crate) fn refined(&self, spec: &Modulated, labels: &[&str], own: &[f64]) -> Modulated {
        let mut spec = spec.clone();
        spec.wave = std::array::from_fn(|i| self.wave[i].at(own));
        let sites: Vec<Option<usize>> = (spec.atoms.iter())
            .map(|atom| labels.iter().position(|label| *label == atom.site))
            .collect();
        for (atom, part, value) in spec.values() {
            let found =
                (self.raw.iter()).find(|(site, own, _)| Some(*site) == sites[atom] && *own == part);
            if let Some((.., tied)) = found {
                *value = tied.at(own);
            }
        }
        spec
    }

    fn absent(&self, name: &str) -> Option<(f64, Vec<&str>)> {
        let defaults: Vec<f64> = self.own.iter().map(|own| own.default).collect();
        let raw = self.raw.iter().map(|(.., tied)| tied);
        let tied = (self.wave.iter().chain(raw)).find(|tied| tied.name == name)?;
        let sources = (tied.by.iter()).map(|&(n, _)| self.own[n].name.as_str());
        Some((tied.at(&defaults), sources.collect()))
    }
}

fn coefficient(atom: &mut magnetic::ModulatedAtom, part: ModulatedPart) -> &mut f64 {
    fn of(wave: &mut magnetic::Harmonic, term: Term, axis: usize) -> &mut f64 {
        match term {
            Term::Cosine => &mut wave.cosine[axis],
            Term::Sine => &mut wave.sine[axis],
        }
    }
    const WINDOW: &str = "an atom with a window";
    let magnetism = atom.magnetism.as_mut();
    let window = atom.window.as_mut();
    match part {
        ModulatedPart::Filling { harmonic, term } => {
            &mut atom.fillings[harmonic][usize::from(term == Term::Sine)]
        }
        ModulatedPart::Shift {
            harmonic,
            term,
            axis,
        } => of(&mut atom.shifts[harmonic], term, axis),
        ModulatedPart::Vibration {
            harmonic,
            term: Term::Cosine,
            component,
        } => &mut atom.vibrations[harmonic].cosine[component],
        ModulatedPart::Vibration {
            harmonic,
            term: Term::Sine,
            component,
        } => &mut atom.vibrations[harmonic].sine[component],
        ModulatedPart::Centre => &mut window.expect(WINDOW).centre,
        ModulatedPart::Width => &mut window.expect(WINDOW).width,
        ModulatedPart::WindowShift { order, axis } => {
            &mut window.expect(WINDOW).shifts[order][axis]
        }
        ModulatedPart::WindowVibration { order, component } => {
            &mut window.expect(WINDOW).vibrations[order][component]
        }
        ModulatedPart::MeanMoment(axis) => {
            &mut magnetism.expect("an atom with a moment").mean[axis]
        }
        ModulatedPart::Moment {
            harmonic,
            term,
            axis,
        } => of(
            &mut magnetism.expect("an atom with a moment").waves[harmonic],
            term,
            axis,
        ),
        ModulatedPart::Position(axis) => &mut atom.position[axis],
        ModulatedPart::Occupancy => &mut atom.occupancy,
        ModulatedPart::Displacement(i) => match &mut atom.displacement {
            magnetic::Displacement::Isotropic(u) => u,
            magnetic::Displacement::Anisotropic(u) => &mut u[i],
        },
    }
}

/// The average structure is that of the phase, whose space group generates its atoms.
fn check_group(members: &[Member], nuclear: &Nuclear) -> Result<(), EngineError> {
    let same = |rotation: &[[i32; 3]; 3], translation: [f64; 3], member: &Member| {
        *rotation == member.rotation
            && (0..3).all(|i| from_integer(translation[i] - member.translation[i]) < 1.0e-3)
    };
    let shown = |rotation: &[[i32; 3]; 3], translation: [f64; 3]| {
        let row = |i: usize| {
            let mut text = String::new();
            for (j, axis) in AXES.iter().enumerate() {
                match rotation[i][j] {
                    0 => {}
                    1 if text.is_empty() => text += axis,
                    1 => text += &format!("+{axis}"),
                    _ => text += &format!("-{axis}"),
                }
            }
            let shift = translation[i].rem_euclid(1.0);
            match from_integer(shift) < 1.0e-3 {
                true => text,
                false => format!("{text}+{shift:.4}"),
            }
        };
        [0, 1, 2].map(row).join(",")
    };
    for (rotation, translation) in &nuclear.group {
        if !members.iter().any(|m| same(rotation, *translation, m)) {
            return Err(unsupported(format!(
                "the superspace operations have nothing for {} of the space group; give it an x4, \
                 or give the phase the symmetry of its average structure",
                shown(rotation, *translation)
            )));
        }
    }
    let extra = (members.iter()).find(|m| {
        let mut group = nuclear.group.iter();
        !group.any(|(rotation, translation)| same(rotation, *translation, m))
    });
    match extra {
        None => Ok(()),
        Some(member) => Err(unsupported(format!(
            "the superspace operation on {} is not one of the space group",
            shown(&member.rotation, member.translation)
        ))),
    }
}

/// What gives a phase reflections besides those of its space group.
pub(crate) enum Waves {
    Magnetic(MagneticModel),
    /// All reflections of the phase are its own, the main ones included.
    Modulated(ModulatedModel),
}

/// `hkl` + `order`·k of propagation vector `wave`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Satellite {
    pub(crate) hkl: [i32; 3],
    pub(crate) wave: usize,
    pub(crate) order: i32,
    pub(crate) spacing: f64,
    pub(crate) multiplicity: u32,
    /// Of the magnetic ones of the phase.
    pub(crate) domain: usize,
}

impl Waves {
    /// Whether the reflections of the space group are apart from these.
    pub(crate) fn nuclear(&self) -> bool {
        match self {
            Self::Magnetic(magnetic) => magnetic.nuclear,
            Self::Modulated(_) => false,
        }
    }

    pub(crate) fn is_magnetic(&self) -> bool {
        matches!(self, Self::Magnetic(_))
    }

    pub(crate) fn own(&self) -> &[Own] {
        match self {
            Self::Magnetic(magnetic) => &magnetic.own,
            Self::Modulated(modulated) => &modulated.own,
        }
    }

    pub(crate) fn kind(&self, satellite: &Satellite) -> RayKind {
        let number = match self {
            Self::Magnetic(_) => satellite.wave + 1,
            Self::Modulated(_) => satellite.order.unsigned_abs() as usize,
        };
        RayKind {
            magnetic: self.is_magnetic(),
            satellite: (number > 0).then_some(number),
            main: Some(satellite.hkl),
        }
    }

    fn tied(&self) -> &[Tied] {
        match self {
            Self::Magnetic(magnetic) => &magnetic.waves,
            Self::Modulated(modulated) => &modulated.wave,
        }
    }

    pub(crate) fn wave_count(&self) -> usize {
        self.tied().len() / 3
    }

    /// What a satellite has besides its hkl.
    pub(crate) fn along(&self, satellite: &Satellite, own: &[f64]) -> [f64; 3] {
        let wave = &self.tied()[3 * satellite.wave..][..3];
        std::array::from_fn(|i| f64::from(satellite.order) * wave[i].at(own))
    }

    pub(crate) fn is_of_lattice(&self, satellite: &Satellite, own: &[f64]) -> bool {
        match self {
            Self::Magnetic(magnetic) => {
                magnetic.is_of_lattice(satellite.hkl, self.along(satellite, own))
            }
            Self::Modulated(_) => true,
        }
    }

    /// Derivative of a propagation vector by a parameter.
    pub(crate) fn wave_by(&self, wave: usize, own: usize) -> [f64; 3] {
        let wave = &self.tied()[3 * wave..][..3];
        std::array::from_fn(|i| {
            let by = wave[i].by.iter().find(|(n, _)| *n == own);
            by.map_or(0.0, |(_, weight)| *weight)
        })
    }

    /// Largest |order| of a satellite whose place a wave vector can move.
    pub(crate) fn highest_order(&self) -> u32 {
        match self {
            Self::Magnetic(_) => 1,
            Self::Modulated(modulated) => match modulated.template.period {
                magnetic::Period::Incommensurate { order } => order,
                magnetic::Period::Commensurate { .. } => 0,
            },
        }
    }

    pub(crate) fn absent(&self, name: &str) -> Option<(f64, Vec<&str>)> {
        match self {
            Self::Magnetic(magnetic) => magnetic.absent(name),
            Self::Modulated(modulated) => modulated.absent(name),
        }
    }

    /// As [`ModulatedModel::seen`]; nothing for a magnetic structure.
    pub(crate) fn seen(
        &self,
        cell: [f64; 6],
        sites: &[SiteNow],
        own: &[f64],
    ) -> Result<Option<Vec<AlongWave>>, EngineError> {
        match self {
            Self::Magnetic(_) => Ok(None),
            Self::Modulated(modulated) => modulated.seen(cell, sites, own).map(Some),
        }
    }

    pub(crate) fn idle(&self, cell: [f64; 6], own: &[f64]) -> Result<Vec<&Own>, EngineError> {
        match self {
            Self::Magnetic(magnetic) => magnetic.idle(cell, own),
            Self::Modulated(_) => Ok(Vec::new()),
        }
    }

    pub(crate) fn at(
        &self,
        cell: [f64; 6],
        sites: &[SiteNow],
        own: &[f64],
    ) -> Result<Now, EngineError> {
        match self {
            Self::Magnetic(magnetic) => magnetic.at(cell, sites, own),
            Self::Modulated(modulated) => modulated.at(cell, sites, own),
        }
    }
}
