use crate::magnetic::cell::Cell;
use crate::magnetic::operation::is_self_opposite;
use crate::magnetic::structure::fits;
use crate::magnetic::{
    Amplitudes, Aspherical, Atom, Displacement, Domain, Error, FormFactor, Model, Moment,
    Operation, Parameter, Part, Polarized, Reflection, Standing, Strength, Structure,
};
use num_complex::Complex64;

/// A magnetic structure as a sum of basis vectors. It needs no operations with time reversal: the
/// basis vectors hold the symmetry of the moments.
#[derive(Clone, Debug, PartialEq)]
pub struct ModeModel {
    /// a, b, c in Å and α, β, γ in degrees.
    pub cell: [f64; 6],
    /// As in [`Model::waves`]. Arms of a star that differ by a vector of the reciprocal lattice of
    /// the given cell, which a centring forbids, are one wave here.
    pub waves: Vec<[f64; 3]>,
    pub sites: Vec<Site>,
}

/// Atoms that one operation or another makes of the first.
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    pub position: [f64; 3],
    /// The filled part, 1 for a full site.
    pub occupancy: f64,
    pub displacement: Displacement,
    pub form_factor: FormFactor,
    /// Takes `position` to each atom of the cell once, as [`crate::magnetic::Orbit::images`]; centring
    /// translations count as operations. Time reversal has no meaning here.
    pub images: Vec<Operation>,
    pub modes: Vec<Mode>,
}

/// A basis vector with its coefficient. The amplitude of an atom is the sum over the modes of
/// (`real` + i·`imaginary`)·`amplitudes`.
#[derive(Clone, Debug, PartialEq)]
pub struct Mode {
    pub wave: usize,
    /// One for each image, computed or given.
    pub amplitudes: Amplitudes,
    /// Those in each further domain, with the same coefficient; as many for every mode.
    pub domains: Vec<Amplitudes>,
    pub real: f64,
    pub imaginary: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ModeParameter {
    /// a, b, c, α, β, γ; by Å or by degree.
    Cell(usize),
    WaveVector {
        wave: usize,
        axis: usize,
    },
    Site {
        site: usize,
        part: SitePart,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SitePart {
    Position(usize),
    Occupancy,
    /// The index in [`Displacement::Anisotropic`], or 0.
    Displacement(usize),
    /// Of a mode. A coefficient that cannot change the moments is not in the list: the imaginary
    /// one of a real basis vector where 2k is a reciprocal lattice vector.
    Real(usize),
    Imaginary(usize),
}

/// The atoms of the cell written out. Reflections that a symmetry makes equal are separate: only
/// ±(hkl + k) are taken together.
pub struct ModeStructure {
    model: ModeModel,
    parameters: Vec<ModeParameter>,
    /// By [`Domain::amplitudes`], the first always there.
    pub(crate) domains: Vec<Arrangement>,
    /// Site and image of each atom of `structure`.
    pub(crate) origins: Vec<(usize, usize)>,
}

pub(crate) struct Arrangement {
    pub(crate) structure: Structure,
    /// For each parameter of `structure`, how it moves with those of the modes.
    links: Vec<Vec<(usize, f64)>>,
}

impl Mode {
    /// By [`Domain::amplitudes`].
    fn of_domain(&self, domain: usize) -> &Amplitudes {
        match domain.checked_sub(1) {
            None => &self.amplitudes,
            Some(further) => &self.domains[further],
        }
    }
}

impl ModeStructure {
    pub fn new(model: ModeModel) -> Result<Self, Error> {
        let cell = Cell::new(model.cell)?;
        let mut modes = model.sites.iter().flat_map(|site| &site.modes);
        let further = modes.next().map_or(0, |mode| mode.domains.len());
        let mut origins = Vec::new();
        for (number, site) in model.sites.iter().enumerate() {
            for (mode, given) in site.modes.iter().enumerate() {
                let is_complete = given.domains.len() == further
                    && (0..=further).all(|n| given.of_domain(n).len() == site.images.len());
                if !is_complete || given.wave >= model.waves.len() {
                    return Err(Error::Mode { site: number, mode });
                }
            }
            for (image, operation) in site.images.iter().enumerate() {
                if !fits(operation, &cell) {
                    return Err(Error::Metric { operation: image });
                }
                origins.push((number, image));
            }
        }
        let parameters = parameters(&model);
        let domains = (0..=further)
            .map(|domain| Arrangement::new(&model, domain, &cell, &origins, &parameters))
            .collect::<Result<_, _>>()?;
        Ok(Self {
            model,
            parameters,
            domains,
            origins,
        })
    }

    pub fn model(&self) -> &ModeModel {
        &self.model
    }

    /// The structure with every atom of the cell and its moments.
    pub fn atoms(&self) -> &Model {
        self.domains[0].structure.model()
    }

    /// In the order of every list of derivatives.
    pub fn parameters(&self) -> &[ModeParameter] {
        &self.parameters
    }

    pub fn reflections(&self, smallest: f64) -> Result<Vec<Reflection>, Error> {
        self.domains[0].structure.reflections(smallest)
    }

    pub fn evaluate(&self, reflection: &Reflection) -> Strength {
        self.evaluate_with(reflection, &[], |_, _| None)
    }

    /// As [`Structure::evaluate_with`], with `own` for each site; `density` takes the site, the
    /// image and the scattering vector in the indices of the cell.
    pub fn evaluate_with(
        &self,
        reflection: &Reflection,
        own: &[usize],
        density: impl Fn((usize, usize), [f64; 3]) -> Option<Aspherical>,
    ) -> Strength {
        self.evaluate_turned(reflection, &Domain::FIRST, own, density)
    }

    /// As [`Structure::evaluate_turned`]. Panics where the modes have no such amplitudes.
    pub fn evaluate_turned(
        &self,
        reflection: &Reflection,
        domain: &Domain,
        own: &[usize],
        density: impl Fn((usize, usize), [f64; 3]) -> Option<Aspherical>,
    ) -> Strength {
        let counts = self.counts(own);
        let of_atom = |atom: usize, q| density(self.origins[atom], q);
        let given = &self.domains[domain.amplitudes];
        let full = (given.structure).evaluate_turned(reflection, domain, &counts, of_atom);
        self.by_site(full, own, &given.links)
    }

    /// As [`Structure::polarized_with`]. Panics where the modes have no such amplitudes.
    pub fn polarized_with(
        &self,
        reflection: &Reflection,
        domain: &Domain,
        own: &[usize],
        density: impl Fn((usize, usize), [f64; 3]) -> Option<Aspherical>,
        field: [f64; 3],
    ) -> Option<(Strength, Polarized)> {
        let counts = self.counts(own);
        let of_atom = |atom: usize, q| density(self.origins[atom], q);
        let Arrangement { structure, links } = &self.domains[domain.amplitudes];
        let (strength, found) =
            structure.polarized_with(reflection, domain, &counts, of_atom, field)?;
        let polarized = Polarized {
            along_by: self.gather_complex(&found.along_by, own, links),
            handed_by: self.gather_all(&found.handed_by, own, links),
            ..found
        };
        Some((self.by_site(strength, own, links), polarized))
    }

    /// As [`Structure::standing_with`]. Panics where the modes have no such amplitudes.
    pub fn standing_with(
        &self,
        reflection: &Reflection,
        domain: &Domain,
        own: &[usize],
        density: impl Fn((usize, usize), [f64; 3]) -> Option<Aspherical>,
        field: [f64; 3],
    ) -> Option<Standing> {
        let counts = self.counts(own);
        let of_atom = |atom: usize, q| density(self.origins[atom], q);
        let Arrangement { structure, links } = &self.domains[domain.amplitudes];
        let found = structure.standing_with(reflection, domain, &counts, of_atom, field)?;
        Some(Standing {
            along_by: self.gather_complex(&found.along_by, own, links),
            square_by: self.gather_all(&found.square_by, own, links),
            ..found
        })
    }

    /// As [`Structure::coefficient`], with `density` as in [`Self::evaluate_with`].
    pub fn coefficient(
        &self,
        wave: usize,
        q: [f64; 3],
        domain: &Domain,
        density: impl Fn((usize, usize), [f64; 3]) -> Option<Aspherical>,
    ) -> [Complex64; 3] {
        let of_atom = |atom: usize, q| density(self.origins[atom], q);
        let given = &self.domains[domain.amplitudes];
        (given.structure).coefficient(wave, q, domain, of_atom)
    }

    /// Those of [`Self::atoms`].
    pub fn filled(&self) -> Vec<crate::magnetic::Filled> {
        self.domains[0].structure.filled()
    }

    /// Of the atoms, from those of the sites.
    fn counts(&self, own: &[usize]) -> Vec<usize> {
        let count = |&(site, _): &(usize, usize)| own.get(site).copied().unwrap_or(0);
        self.origins.iter().map(count).collect()
    }

    fn by_site(&self, full: Strength, own: &[usize], links: &[Vec<(usize, f64)>]) -> Strength {
        Strength {
            spacing_by: self.gather(&full.spacing_by, links),
            intensity_by: self.gather_all(&full.intensity_by, own, links),
            ..full
        }
    }

    fn gather_complex(
        &self,
        by: &[Complex64],
        own: &[usize],
        links: &[Vec<(usize, f64)>],
    ) -> Vec<Complex64> {
        let part = |of: fn(&Complex64) -> f64| {
            let values: Vec<f64> = by.iter().map(of).collect();
            self.gather_all(&values, own, links)
        };
        (part(|by| by.re).into_iter().zip(part(|by| by.im)))
            .map(|(re, im)| Complex64::new(re, im))
            .collect()
    }

    /// With the parameters of the densities after the others.
    fn gather_all(&self, by: &[f64], own: &[usize], links: &[Vec<(usize, f64)>]) -> Vec<f64> {
        let mut all = self.gather(by, links);
        let known = all.len();
        all.resize(known + own.iter().sum::<usize>(), 0.0);
        let mut added = &by[links.len()..];
        for (&(site, _), count) in self.origins.iter().zip(self.counts(own)) {
            let (here, rest) = added.split_at(count);
            let first = known + own.iter().take(site).sum::<usize>();
            for (sum, by) in all[first..].iter_mut().zip(here) {
                *sum += by;
            }
            added = rest;
        }
        all
    }

    fn gather(&self, by: &[f64], links: &[Vec<(usize, f64)>]) -> Vec<f64> {
        let mut sum = vec![0.0; self.parameters.len()];
        for (value, link) in by.iter().zip(links) {
            for (target, weight) in link {
                sum[*target] += value * weight;
            }
        }
        sum
    }
}

impl Arrangement {
    fn new(
        model: &ModeModel,
        domain: usize,
        cell: &Cell,
        origins: &[(usize, usize)],
        parameters: &[ModeParameter],
    ) -> Result<Self, Error> {
        let atom = |&(site, image): &(usize, usize)| {
            let site: &Site = &model.sites[site];
            site.atom((image, domain), model.waves.len(), cell)
        };
        let structure = Structure::new(Model {
            cell: model.cell,
            operations: Vec::new(),
            waves: model.waves.clone(),
            atoms: origins.iter().map(atom).collect(),
        })?;
        let links = structure
            .parameters()
            .iter()
            .map(|&parameter| {
                let mut link = Vec::new();
                let mut add = |target: ModeParameter, weight: f64| {
                    if let Some(at) = parameters.iter().position(|p| *p == target) {
                        link.push((at, weight));
                    }
                };
                match parameter {
                    Parameter::Cell(i) => add(ModeParameter::Cell(i), 1.0),
                    Parameter::WaveVector { wave, axis } => {
                        add(ModeParameter::WaveVector { wave, axis }, 1.0);
                    }
                    Parameter::Atom { atom, part } => {
                        let (site, image) = origins[atom];
                        model.sites[site].link(
                            (image, domain),
                            part,
                            cell,
                            &mut |target, weight| {
                                add(target.on(site), weight);
                            },
                        );
                    }
                }
                link
            })
            .collect();
        Ok(Self { structure, links })
    }
}

fn parameters(model: &ModeModel) -> Vec<ModeParameter> {
    let mut list: Vec<ModeParameter> = (0..6).map(ModeParameter::Cell).collect();
    for wave in 0..model.waves.len() {
        list.extend((0..3).map(|axis| ModeParameter::WaveVector { wave, axis }));
    }
    for (number, site) in model.sites.iter().enumerate() {
        let mut parts: Vec<SitePart> = (0..3).map(SitePart::Position).collect();
        parts.push(SitePart::Occupancy);
        let components = match site.displacement {
            Displacement::Isotropic(_) => 1,
            Displacement::Anisotropic(_) => 6,
        };
        parts.extend((0..components).map(SitePart::Displacement));
        for (index, mode) in site.modes.iter().enumerate() {
            let complex = !is_self_opposite(model.waves[mode.wave]);
            let mut components = (0..=mode.domains.len())
                .flat_map(|domain| mode.of_domain(domain))
                .flatten();
            if complex || components.clone().any(|c| c.re != 0.0) {
                parts.push(SitePart::Real(index));
            }
            if complex || components.any(|c| c.im != 0.0) {
                parts.push(SitePart::Imaginary(index));
            }
        }
        list.extend(parts.into_iter().map(|part| part.on(number)));
    }
    list
}

impl SitePart {
    fn on(self, site: usize) -> ModeParameter {
        ModeParameter::Site { site, part: self }
    }
}

/// The two indices of a component of [`Displacement::Anisotropic`].
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];

impl Site {
    fn atom(&self, (image, domain): (usize, usize), waves: usize, cell: &Cell) -> Atom {
        let operation = &self.images[image];
        let mut moments = vec![Moment::default(); waves];
        for mode in &self.modes {
            let coefficient = Complex64::new(mode.real, mode.imaginary);
            let moment = &mut moments[mode.wave];
            for (axis, basis) in mode.of_domain(domain)[image].iter().enumerate() {
                let amplitude = coefficient * basis;
                moment.real[axis] += amplitude.re;
                moment.imaginary[axis] += amplitude.im;
            }
        }
        let displacement = match self.displacement {
            Displacement::Isotropic(u) => Displacement::Isotropic(u),
            Displacement::Anisotropic(u) => Displacement::Anisotropic(std::array::from_fn(|c| {
                let terms = turned(operation, c, cell);
                terms.iter().map(|&(from, weight)| weight * u[from]).sum()
            })),
        };
        Atom {
            position: std::array::from_fn(|a| {
                let row = operation.rotation[a].iter().zip(self.position);
                row.map(|(&r, x)| f64::from(r) * x).sum::<f64>() + operation.translation[a]
            }),
            occupancy: self.occupancy,
            displacement,
            form_factor: self.form_factor.clone(),
            moments,
        }
    }

    /// Gives `add` each parameter that moves this part of the image in a domain, with the
    /// derivative.
    fn link(
        &self,
        (image, domain): (usize, usize),
        part: Part,
        cell: &Cell,
        add: &mut impl FnMut(Target, f64),
    ) {
        let operation = &self.images[image];
        match part {
            Part::Position(a) => {
                for (b, &r) in operation.rotation[a].iter().enumerate() {
                    add(Target::Part(SitePart::Position(b)), f64::from(r));
                }
            }
            Part::Occupancy => add(Target::Part(SitePart::Occupancy), 1.0),
            Part::Displacement(c) => match self.displacement {
                Displacement::Isotropic(_) => add(Target::Part(SitePart::Displacement(c)), 1.0),
                Displacement::Anisotropic(u) => {
                    for (from, weight) in turned(operation, c, cell) {
                        add(Target::Part(SitePart::Displacement(from)), weight);
                        for p in 0..6 {
                            let by =
                                weight * u[from] * (stretch(from, p, cell) - stretch(c, p, cell));
                            add(Target::Cell(p), by);
                        }
                    }
                }
            },
            Part::Real { wave, axis } | Part::Imaginary { wave, axis } => {
                let is_real = matches!(part, Part::Real { .. });
                for (index, mode) in self.modes.iter().enumerate() {
                    if mode.wave != wave {
                        continue;
                    }
                    let basis = mode.of_domain(domain)[image][axis];
                    let (by_real, by_imaginary) = if is_real {
                        (basis.re, -basis.im)
                    } else {
                        (basis.im, basis.re)
                    };
                    add(Target::Part(SitePart::Real(index)), by_real);
                    add(Target::Part(SitePart::Imaginary(index)), by_imaginary);
                }
            }
        }
    }
}

enum Target {
    Cell(usize),
    Part(SitePart),
}

impl Target {
    fn on(self, site: usize) -> ModeParameter {
        match self {
            Self::Cell(i) => ModeParameter::Cell(i),
            Self::Part(part) => part.on(site),
        }
    }
}

/// Component `c` of the turned tensor as a sum over those of the first. The components are in
/// units of the reciprocal edges, which an operation may mix.
fn turned(operation: &Operation, c: usize, cell: &Cell) -> Vec<(usize, f64)> {
    let r = |i: usize, m: usize| f64::from(operation.rotation[i][m]);
    let edge = |i: usize| cell.reciprocal[i][i].sqrt();
    let (i, j) = PAIRS[c];
    PAIRS
        .iter()
        .enumerate()
        .map(|(from, &(m, n))| {
            let mut weight = r(i, m) * r(j, n);
            if m != n {
                weight += r(i, n) * r(j, m);
            }
            (from, weight * edge(m) * edge(n) / (edge(i) * edge(j)))
        })
        .collect()
}

/// The derivative by cell parameter `p` of the logarithm of the two reciprocal edges of `c`.
fn stretch(c: usize, p: usize, cell: &Cell) -> f64 {
    let one = |i: usize| cell.reciprocal_derivatives[p][i][i] / (2.0 * cell.reciprocal[i][i]);
    let (i, j) = PAIRS[c];
    one(i) + one(j)
}
