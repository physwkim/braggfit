//! Modulated structure of a phase in terms of the sites of its average one. The intensity itself
//! is that of `hrpd_magnetic`.

use hrpd_magnetic as magnetic;
use magnetic::{Complex64, ModulatedParameter, ModulatedPart, Operation, Term};
use serde::{Deserialize, Serialize};

use crate::magnetic::{
    AXES, Built, By, MagneticFormFactor, MagneticModel, Now, Nuclear, Own, SiteNow, Tied, allowed,
    cells, determinant, from_integer, moved, of_crate, refusal, tie, wave_ties,
};
use crate::{EngineError, Phase, RayKind, unsupported};

/// Harmonics of one atom.
const MOST: usize = 12;

/// Waves of position, occupancy and moment along a phase, whose own atoms are the average
/// structure. With r the average position of an atom, its cell included, x₄ = k·r, and harmonic n
/// is `cosine`·cos(2πn x₄) + `sine`·sin(2πn x₄).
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

/// μ_B along unit vectors parallel to a, b and c.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModulatedMoment {
    pub form_factor: MagneticFormFactor,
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

    /// Every coefficient with the place of its atom in the list and what it is.
    fn values(&mut self) -> Vec<(usize, ModulatedPart, &mut f64)> {
        const TERMS: [Term; 2] = [Term::Cosine, Term::Sine];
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
            let extra = operation.extra[0];
            Member {
                rotation: operation.rotation,
                translation: operation.translation,
                reverses_time: operation.reverses_time,
                index: extra.index,
                sign: extra.sign,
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

pub(crate) struct ModulatedModel {
    own: Vec<Own>,
    /// As given, with an atom for every site of the phase.
    template: magnetic::ModulatedModel,
    wave: Vec<Tied>,
    /// Of the coefficients in the order of [`Modulated::values`]; the site is that of the phase.
    raw: Vec<(usize, ModulatedPart, Tied)>,
    /// By site, −1 operations that keep it: how they count its coordinates in x₄.
    turning: Vec<Vec<[i32; 3]>>,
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
            wave: spec.wave,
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
            let most = waves.chain([atom.occupancy.len(), atom.position.len()]);
            if most.max().unwrap_or(0) > MOST {
                return Err(unsupported(format!(
                    "modulated atom {}: more than {MOST} harmonics",
                    atom.site
                )));
            }
            let made = &mut template.atoms[site];
            made.fillings = vec![[0.0; 2]; atom.occupancy.len()];
            made.shifts = vec![magnetic::Harmonic::default(); atom.position.len()];
            if let (true, Some(moment)) = (moments, &atom.moment) {
                made.magnetism = Some(magnetic::Magnetism {
                    form_factor: moment.form_factor.prepared()?,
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
            model.add_atom(atom, site, position, &keepers, moments)?;
        }
        Ok(model)
    }

    /// Ties every coefficient of an atom to what the operations that keep it leave free.
    fn add_atom(
        &mut self,
        atom: &ModulatedAtom,
        site: usize,
        position: [f64; 3],
        keepers: &[&Member],
        moments: bool,
    ) -> Result<(), EngineError> {
        const TERMS: [(Term, &str); 2] = [(Term::Cosine, "c"), (Term::Sine, "s")];
        let what = format!("modulated atom {}", atom.site);
        let prefix = atom.site.replace('/', "_");
        let polar = |m: &Member, i: usize, j: usize| f64::from(m.rotation[i][j]);
        let axial = |m: &Member, i: usize, j: usize| m.axial() * polar(m, i, j);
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
        let Some(moment) = &atom.moment else {
            return Ok(());
        };
        let parts = (0..3).map(|axis| {
            let name = format!("{prefix}/m{}", AXES[axis]);
            (ModulatedPart::MeanMoment(axis), name)
        });
        let rows = keepers.iter().flat_map(|m| {
            (0..3).map(move |i| {
                let row = (0..3).map(|j| axial(m, i, j) - f64::from(u8::from(i == j)));
                row.collect::<Vec<f64>>()
            })
        });
        add(parts.collect(), &moment.mean, rows.collect(), moments)?;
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
        model.wave = std::array::from_fn(|i| self.wave[i].at(own));
        for (atom, site) in model.atoms.iter_mut().zip(sites) {
            atom.position = site.position;
            atom.occupancy = site.occupancy;
            atom.displacement = of_crate(site.displacement);
        }
        for (site, part, tied) in &self.raw {
            *coefficient(&mut model.atoms[*site], *part) = tied.at(own);
        }
        magnetic::ModulatedStructure::new(model).map_err(refusal)
    }

    fn at(&self, cell: [f64; 6], sites: &[SiteNow], own: &[f64]) -> Result<Now, EngineError> {
        let built = self.built(cell, sites, own)?;
        let add = |tied: &Tied| -> Vec<(By, f64)> {
            tied.by.iter().map(|&(n, w)| (By::Own(n), w)).collect()
        };
        let targets = (built.parameters().iter())
            .map(|parameter| match *parameter {
                ModulatedParameter::Cell(i) => vec![(By::Cell(i), 1.0)],
                ModulatedParameter::Wave(axis) => add(&self.wave[axis]),
                ModulatedParameter::Atom { atom, part } => match part {
                    ModulatedPart::Position(i) => vec![(By::Coordinate(atom, i), 1.0)],
                    ModulatedPart::Occupancy => vec![(By::Occupancy(atom), 1.0)],
                    ModulatedPart::Displacement(i) => match sites[atom].displacement {
                        crate::displacement::Displacement::Isotropic(_) => {
                            vec![(By::Isotropic(atom), 1.0)]
                        }
                        crate::displacement::Displacement::Anisotropic(_) => {
                            vec![(By::Tensor(atom, i), 1.0)]
                        }
                    },
                    part => (self.raw.iter())
                        .find(|(site, own, _)| *site == atom && *own == part)
                        .map(|(.., tied)| add(tied))
                        .unwrap_or_default(),
                },
            })
            .collect();
        Ok(Now {
            built: Built::Modulated(Box::new(built)),
            targets,
            densities: Default::default(),
        })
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
    let magnetism = atom.magnetism.as_mut();
    match part {
        ModulatedPart::Filling { harmonic, term } => {
            &mut atom.fillings[harmonic][usize::from(term == Term::Sine)]
        }
        ModulatedPart::Shift {
            harmonic,
            term,
            axis,
        } => of(&mut atom.shifts[harmonic], term, axis),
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
