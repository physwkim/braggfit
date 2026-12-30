use std::f64::consts::PI;

use crate::engine::{
    FourierMoment, Magnetic, MagneticAtom, MagneticDomain, MagneticFormFactor, MagneticSite,
    MomentForm, Moments, Multipole, Phase as Known, SphericalAxes, TermSpec, cell_axes, centring,
    centring_vectors, identity_first,
};
use crate::magnetic::Operation;
use nalgebra::DMatrix;
use num_complex::Complex64;
use phasesmith_crystallography::Rational;
use phasesmith_workflows::SiteCoordinateModel;

use super::codes::Codes;
use super::crystallite::{Listed, crystallite, kinds as of_crystallites};
use super::pattern::{Plan, Scope};
use super::phase::{
    Settled, asks_for_more, contribution, domains, reciprocal, site_names, upstream,
};
use super::scattering::Kinds;
use super::{ExportError, Loss, at, constant};
use crate::pcr::convert::{COMPONENTS, DISPLACEMENT, INDICES, TOLERANCE, directions, tensors};
use crate::pcr::convert::{cis, triplet};
use crate::pcr::model::{
    Atom, Beta, Moment, MomentSymmetry, Param, Phase, PhaseControl, PhaseExtra, Site, Symmetry,
};
use crate::pcr::text::{At, Number};

const AXES: [&str; 3] = ["x", "y", "z"];
const PARTS: [&str; 6] = ["mx", "my", "mz", "ix", "iy", "iz"];
/// In the order of the program.
const ANGLES: [&str; 6] = ["size", "phi", "theta", "isize", "iphi", "itheta"];
const FUNCTIONS: usize = 9;
const OPERATORS: usize = 48;
const MATRICES: usize = 4;
/// Of a moment in μB, or of a place in parts of the cell.
const CLOSE: f64 = 1.0e-6;

type Rotation = [[i32; 3]; 3];
type Vector = [Complex64; 3];

#[derive(Clone, Copy)]
struct Operator {
    rotation: Rotation,
    translation: [f64; 3],
}

/// What one real coefficient gives to every place.
struct Function {
    name: String,
    value: f64,
    by_place: Vec<Vector>,
    /// The same in each further domain.
    by_domain: Vec<Vec<Vector>>,
}

/// The moments of one atom on one wave.
struct Carrier {
    /// Position in the sites of the phase.
    site: usize,
    name: String,
    wave: usize,
    /// The operator that brings the site to each place, which is not brought back into the cell.
    places: Vec<Operator>,
    functions: Vec<Function>,
    /// The six names where the coefficients are sizes and angles, of the first place.
    angles: Option<[String; 6]>,
}

struct Written {
    carrier: usize,
    place: usize,
    fold: f64,
    set: i32,
    values: Vec<Param>,
    has_beta: bool,
    is_spherical: bool,
}

struct Layout {
    symbol: String,
    /// 0 where there are no lines of symmetry.
    isy: i32,
    symmetry: Option<Symmetry>,
    atoms: Vec<Written>,
    /// Those of the lines, with the translations of the letter.
    operators: Vec<Operator>,
    /// The further domains, or `None` where no lines can say them.
    domains: Option<Vec<Image>>,
}

const SAME: Rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

/// What a domain does to the components as written.
#[derive(Clone, Copy, PartialEq)]
struct Image {
    rotation: Rotation,
    conjugate: bool,
    turns_atoms: bool,
}

impl Image {
    fn of(&self, v: Vector) -> Vector {
        let v = if self.conjugate {
            v.map(|x| x.conj())
        } else {
            v
        };
        if self.turns_atoms {
            v
        } else {
            turned(&self.rotation, v)
        }
    }
}

/// Components as written, what a line makes of them, and what is there in each further domain.
struct Step<'a> {
    from: &'a [Vector],
    by: Turned,
    to: &'a [Vec<Vector>],
    /// Of those with an imaginary coefficient, whose i a conjugate domain keeps; none if empty.
    is_imaginary: Vec<bool>,
}

/// The further domains of a phase, with the matrices that may make them.
struct Further<'a> {
    given: &'a [MagneticDomain],
    matrices: Vec<Rotation>,
}

impl<'a> Further<'a> {
    fn new(given: &'a [MagneticDomain], cell: [f64; 6]) -> Self {
        let mut matrices = vec![SAME];
        matrices.extend(given.iter().map(|own| own.rotation));
        if given.iter().any(|own| own.amplitudes > 0) {
            for code in 0..3_i32.pow(9) {
                let digit = |i: usize, j: usize| code / 3_i32.pow((3 * i + j) as u32) % 3 - 1;
                let own = [0, 1, 2].map(|i| [0, 1, 2].map(|j| digit(i, j)));
                let domain = MagneticDomain {
                    rotation: own,
                    ..MagneticDomain::FIRST
                };
                let fits = || crate::magnetic::Domain::from(&domain).fits(cell);
                if determinant(&own).abs() == 1 && fits().unwrap_or(false) {
                    matrices.push(own);
                }
            }
        }
        Self { given, matrices }
    }

    /// The one line of every domain that gives all of its moments.
    fn images(&self, steps: &[Step]) -> Option<Vec<Image>> {
        let each = self.given.iter().enumerate().map(|(n, own)| {
            let matrices = match own.turns_atoms {
                true => std::slice::from_ref(&own.rotation),
                false => &self.matrices[..],
            };
            let mut all = [false, true].into_iter().flat_map(|conjugate| {
                matrices.iter().map(move |rotation| Image {
                    rotation: *rotation,
                    conjugate,
                    turns_atoms: own.turns_atoms,
                })
            });
            all.find(|image| {
                steps.iter().all(|step| {
                    let (matrix, turn) = &step.by;
                    let mut both = step.from.iter().zip(&step.to[n]).enumerate();
                    both.all(|(i, (from, to))| {
                        let keeps = step.is_imaginary.get(i) == Some(&true);
                        let turn = if keeps && image.conjugate {
                            -turn
                        } else {
                            *turn
                        };
                        is_near(scaled(turn, turned(matrix, image.of(*from))), *to)
                    })
                })
            })
        });
        let mut found: Vec<Image> = each.collect::<Option<_>>()?;
        // `twin` stands for all lines, and the program reads no second share beside it.
        if found.iter().any(|own| own.turns_atoms) {
            for own in &mut found {
                if own.conjugate || !own.turns_atoms && own.rotation != SAME {
                    return None;
                }
                own.turns_atoms = true;
            }
        }
        Some(found)
    }
}

/// `MAGDOM`, the first domain last, whose share follows from the others: where its opposite stands
/// beside it, the program lets that one follow.
fn domain_lines(images: &[Image], names: &[String], codes: &mut Codes) -> Vec<At<String>> {
    let total: f64 = names.iter().map(|name| codes.value(name)).sum();
    let line = |rotation: &Rotation, shares: &[Param], twin: bool| {
        let phase = if shares.len() == 2 { 0.1 } else { 0.0 };
        let values = shares.iter().map(|own| own.item.value);
        let numbers = values.chain(shares.iter().map(|own| own.item.code));
        let numbers: Vec<String> = numbers.map(|own| format!("{:?}", own.get())).collect();
        let twin = if twin { " twin" } else { "" };
        let of = letters(rotation);
        at(format!(
            "MAGDOM {of}, {phase:?} : {}{twin}",
            numbers.join(" ")
        ))
    };
    let twin = images.iter().any(|own| own.turns_atoms);
    let terms: Vec<(String, f64)> = names.iter().map(|name| (name.clone(), -1.0)).collect();
    let opposite = images
        .iter()
        .position(|own| own.rotation == SAME && own.conjugate);
    let opposite = opposite.filter(|_| codes.has_one_master(&terms));
    let mut lines = Vec::new();
    let mut is_done: Vec<bool> = (0..images.len()).map(|i| opposite == Some(i)).collect();
    for (i, own) in images.iter().enumerate() {
        if std::mem::replace(&mut is_done[i], true) {
            continue;
        }
        let share = codes.scaled(&names[i], 1.0);
        let other = (i + 1..images.len()).find(|j| {
            let other = &images[*j];
            !is_done[*j] && other.rotation == own.rotation && other.conjugate != own.conjugate
        });
        let other = other.map(|j| {
            is_done[j] = true;
            codes.scaled(&names[j], 1.0)
        });
        let shares = match (own.conjugate, other) {
            (false, None) => vec![share],
            (false, Some(other)) => vec![share, other],
            (true, other) => vec![other.unwrap_or_default(), share],
        };
        lines.push(line(&own.rotation, &shares, twin));
    }
    lines.push(match opposite {
        Some(i) => {
            let first = codes.linear(1.0 - total, &terms);
            let second = codes.number(&names[i], codes.value(&names[i]));
            line(&SAME, &[first, constant(second)], twin)
        }
        None => {
            let rest = codes.number("the share of the domain as it is", 1.0 - total);
            line(&SAME, &[constant(rest)], twin)
        }
    });
    lines
}

fn moved(own: &Operator, xyz: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|i| {
        let turned = (0..3).map(|j| f64::from(own.rotation[i][j]) * xyz[j]);
        turned.sum::<f64>() + own.translation[i]
    })
}

/// The whole cells from one place to another, if they are the same but for these.
fn cells(from: [f64; 3], to: [f64; 3]) -> Option<[f64; 3]> {
    let apart = [0, 1, 2].map(|i| to[i] - from[i]);
    let whole = apart.map(f64::round);
    let is_same = (0..3).all(|i| (apart[i] - whole[i]).abs() < TOLERANCE);
    is_same.then_some(whole)
}

fn dot(k: [f64; 3], x: [f64; 3]) -> f64 {
    k.iter().zip(x).map(|(k, x)| k * x).sum()
}

fn is_near(a: Vector, b: Vector) -> bool {
    a.iter().zip(b).all(|(a, b)| (a - b).norm() < CLOSE)
}

pub fn is_opposite_to_itself(k: [f64; 3]) -> bool {
    k.iter()
        .all(|x| (2.0 * x - (2.0 * x).round()).abs() < CLOSE)
}

fn scaled(by: Complex64, v: Vector) -> Vector {
    v.map(|x| by * x)
}

fn turned(rotation: &Rotation, v: Vector) -> Vector {
    [0, 1, 2].map(|i| (0..3).map(|j| f64::from(rotation[i][j]) * v[j]).sum())
}

fn determinant(r: &Rotation) -> i32 {
    r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
}

impl Function {
    fn has(&self, place: usize) -> bool {
        let mut all = std::iter::once(&self.by_place).chain(&self.by_domain);
        all.any(|own| own[place].iter().any(|x| x.norm() > CLOSE))
    }
}

impl Carrier {
    /// The moments at a place, by function.
    fn at(&self, xyz: [f64; 3], k: [f64; 3], place: [f64; 3]) -> Option<(usize, Vec<Vector>)> {
        let found = self.places.iter().enumerate();
        let mut found = found.filter_map(|(j, own)| Some((j, cells(moved(own, xyz), place)?)));
        let (j, away) = found.next()?;
        let turn = cis(-dot(k, away));
        let all = self.functions.iter();
        Some((j, all.map(|f| scaled(turn, f.by_place[j])).collect()))
    }

    /// By further domain and function, all turned by `turn`.
    fn beyond(&self, place: usize, turn: Complex64) -> Vec<Vec<Vector>> {
        let count = self.functions.first().map_or(0, |f| f.by_domain.len());
        let own = |n: usize| {
            let all = self.functions.iter();
            all.map(|f| scaled(turn, f.by_domain[n][place])).collect()
        };
        (0..count).map(own).collect()
    }

    fn has(&self, place: usize) -> bool {
        self.functions.iter().any(|f| f.has(place))
    }

    fn by_angles(&self, names: &[String; 6], codes: &mut Codes) -> Vec<Param> {
        names.iter().map(|name| codes.scaled(name, 1.0)).collect()
    }

    /// The six components at a place.
    fn components(&self, moments: &[Vector], codes: &mut Codes) -> Vec<Param> {
        let part = |f: fn(&Complex64) -> f64, i: usize| -> Vec<(usize, f64)> {
            let all = moments.iter().enumerate().map(|(n, own)| (n, f(&own[i])));
            all.filter(|(_, gain)| gain.abs() > CLOSE * 1.0e-3)
                .collect()
        };
        let mut made = Vec::new();
        for f in [(|x| x.re) as fn(&Complex64) -> f64, |x| x.im] {
            for i in 0..3 {
                let terms = part(f, i);
                let value = terms
                    .iter()
                    .map(|(n, gain)| gain * self.functions[*n].value);
                let value = value.sum();
                let named = terms.iter();
                let named: Vec<_> = named
                    .map(|(n, gain)| (self.functions[*n].name.clone(), *gain))
                    .collect();
                made.push(codes.linear(value, &named));
            }
        }
        made
    }
}

/// An operation with what it does to every wave: the sign of k and the turns it adds.
#[derive(Clone)]
struct Member {
    rotation: Rotation,
    translation: [f64; 3],
    reverses_time: bool,
    waves: Vec<(i32, [f64; 3])>,
}

impl Member {
    fn new(own: &Operation, waves: &[[f64; 3]]) -> Option<Self> {
        let r = own.rotation;
        let signs = waves.iter().map(|k| {
            // k·R⁻¹ = ±k is k = ±k·R.
            let by = [0, 1, 2].map(|j| (0..3).map(|i| k[i] * f64::from(r[i][j])).sum::<f64>());
            let whole = |sign: f64| {
                let mut apart = by.iter().zip(k).map(|(a, b)| a - sign * b);
                apart.all(|x| (x - x.round()).abs() < 1.0e-4)
            };
            [1, -1].into_iter().find(|s| whole(f64::from(*s)))
        });
        let signs: Option<Vec<i32>> = signs.collect();
        let made = Self {
            rotation: r,
            translation: own.translation,
            reverses_time: own.reverses_time,
            waves: signs?.into_iter().map(|sign| (sign, [0.0; 3])).collect(),
        };
        Some(made.reduced())
    }

    fn reduced(mut self) -> Self {
        for i in 0..3 {
            let away = (self.translation[i] + CLOSE).floor();
            self.translation[i] -= away;
            for (_, along) in &mut self.waves {
                along[i] -= away;
            }
        }
        self
    }

    fn after(&self, first: &Self) -> Self {
        let rotation = [0, 1, 2].map(|i| {
            [0, 1, 2].map(|j| {
                let sum = (0..3).map(|k| self.rotation[i][k] * first.rotation[k][j]);
                sum.sum()
            })
        });
        let own = Operator {
            rotation: self.rotation,
            translation: self.translation,
        };
        let waves = self.waves.iter().zip(&first.waves);
        let waves = waves.map(|((sign, along), (other, before))| {
            let along = [0, 1, 2].map(|i| along[i] + f64::from(*sign) * before[i]);
            (sign * other, along)
        });
        let made = Self {
            rotation,
            translation: moved(&own, first.translation),
            reverses_time: self.reverses_time != first.reverses_time,
            waves: waves.collect(),
        };
        made.reduced()
    }

    fn is_like(&self, other: &Self) -> bool {
        self.rotation == other.rotation
            && self.reverses_time == other.reverses_time
            && cells(self.translation, other.translation).is_some()
    }

    fn image(&self, wave: usize, k: [f64; 3], lengths: [f64; 3], moment: Vector) -> Vector {
        let (sign, along) = self.waves[wave];
        let axial = determinant(&self.rotation) * if self.reverses_time { -1 } else { 1 };
        let moment = moment.map(|x| if sign < 0 { x.conj() } else { x });
        let turn = cis(-dot(k, along)) * f64::from(axial);
        [0, 1, 2].map(|i| {
            let row = (0..3).map(|j| {
                let unit = f64::from(self.rotation[i][j]) * lengths[i] / lengths[j];
                unit * moment[j]
            });
            turn * row.sum::<Complex64>()
        })
    }
}

fn closed(generators: &[String], waves: &[[f64; 3]]) -> Option<Vec<Member>> {
    let read = |text: &String| {
        let own = Operation::parse(text).ok()?;
        if !own.extra.is_empty() {
            return None;
        }
        Member::new(&own, waves)
    };
    let given: Vec<Member> = generators.iter().map(read).collect::<Option<_>>()?;
    let mut all = vec![Member::new(&Operation::parse("x,y,z").ok()?, waves)?];
    let mut next = 0;
    while next < all.len() {
        for own in &given {
            let product = own.after(&all[next]);
            if !all.iter().any(|known| known.is_like(&product)) {
                all.push(product);
            }
        }
        next += 1;
    }
    Some(all)
}

/// The parameters of the components of one wave, with the moment that one of each gives.
fn free_components(
    names: &[(usize, String)],
    keeping: &[&Member],
    wave: usize,
    k: [f64; 3],
    lengths: [f64; 3],
    values: [f64; 6],
) -> Vec<(String, f64, Vector)> {
    let vector = |v: [f64; 6]| [0, 1, 2].map(|i| Complex64::new(v[i], v[i + 3]));
    // The mean over the operations that keep the place is the projector onto what they allow.
    let mut mean = DMatrix::<f64>::zeros(6, 6);
    for column in 0..6 {
        let unit: [f64; 6] = std::array::from_fn(|i| f64::from(u8::from(i == column)));
        for own in keeping {
            let image = own.image(wave, k, lengths, vector(unit));
            for i in 0..3 {
                mean[(i, column)] += image[i].re / keeping.len() as f64;
                mean[(i + 3, column)] += image[i].im / keeping.len() as f64;
            }
        }
    }
    let pivots: Vec<usize> = names.iter().map(|(pivot, _)| *pivot).collect();
    let rows = DMatrix::from_fn(pivots.len(), 6, |i, j| mean[(pivots[i], j)]);
    let inverse = (!pivots.is_empty())
        .then(|| rows.pseudo_inverse(1.0e-6).ok())
        .flatten();
    let Some(inverse) = inverse else {
        return Vec::new();
    };
    let free = &mean * inverse;
    let own = names.iter().enumerate().map(|(n, (pivot, name))| {
        let direction = std::array::from_fn(|i| free[(i, n)]);
        (name.clone(), values[*pivot], vector(direction))
    });
    own.collect()
}

fn suffixed(name: &str, wave: usize) -> String {
    if wave == 0 {
        name.into()
    } else {
        format!("{name}_{}", wave + 1)
    }
}

/// What the engine makes of the moments, before anything is said in the words of the program.
struct Reader<'a> {
    scope: Scope<'a>,
    phase: &'a Known,
    magnetic: &'a Magnetic,
    labels: Vec<String>,
    domains: &'a [MagneticDomain],
}

/// What a domain has where the first has `v`, before the operations.
fn in_domain(domain: &MagneticDomain, lengths: [f64; 3], v: Vector) -> Vector {
    let image = Image {
        rotation: domain.rotation,
        conjugate: domain.conjugate,
        turns_atoms: domain.turns_atoms,
    };
    let there = image.of([0, 1, 2].map(|i| v[i] / lengths[i]));
    [0, 1, 2].map(|i| there[i] * lengths[i])
}

impl Reader<'_> {
    fn name(&self, codes: &Codes, atom: &str, own: &str) -> String {
        let atom = atom.replace('/', "_");
        let full = format!("{}/{atom}/{own}", self.phase.name);
        self.scope.name(codes, &full)
    }

    fn site(&self, label: &str) -> Option<usize> {
        self.labels.iter().position(|own| own == label)
    }

    /// Without the functions that give nothing and stay so.
    fn kept(&self, functions: Vec<Function>, codes: &mut Codes) -> Vec<Function> {
        let is_there = |f: &Function, codes: &Codes| {
            let gives = (0..f.by_place.len()).any(|place| f.has(place));
            gives && (f.value != 0.0 || !codes.is_fixed(&f.name))
        };
        let mut kept = Vec::new();
        for own in functions {
            if is_there(&own, codes) {
                kept.push(own);
            } else {
                codes.claim(&own.name);
            }
        }
        kept
    }

    fn of_modes(&self, own: &MagneticSite, codes: &mut Codes) -> Option<Vec<Carrier>> {
        let site = self.site(&own.site)?;
        let places = || -> Option<Vec<Operator>> {
            let read = |text: &String| {
                let own = Operation::parse(text).ok()?;
                Some(Operator {
                    rotation: own.rotation,
                    translation: own.translation,
                })
            };
            own.images.iter().map(read).collect()
        };
        let mut made = Vec::new();
        for (wave, k) in self.magnetic.waves.iter().enumerate() {
            let is_alone = is_opposite_to_itself(*k);
            let mut functions = Vec::new();
            for (n, mode) in own.modes.iter().enumerate() {
                if mode.wave != wave {
                    continue;
                }
                let parts = [
                    ("c", mode.real, Complex64::ONE),
                    ("s", mode.imaginary, Complex64::I),
                ];
                for (letter, given, unit) in parts {
                    let name = self.name(codes, &own.name, &format!("{letter}{}", n + 1));
                    let value = if codes.has(&name) {
                        codes.value(&name)
                    } else {
                        given
                    };
                    let of = |vector: &[[f64; 2]; 3]| {
                        vector.map(|[re, im]| {
                            let whole = unit * Complex64::new(re, im);
                            if is_alone { whole.re.into() } else { whole }
                        })
                    };
                    let lengths = [0, 1, 2].map(|i| self.phase.cell()[i]);
                    let by_domain = self.domains.iter().map(|domain| {
                        let amplitudes = match domain.amplitudes {
                            0 => &mode.amplitudes,
                            n => &mode.domains[n - 1],
                        };
                        let all = amplitudes
                            .iter()
                            .map(|own| in_domain(domain, lengths, of(own)));
                        all.collect()
                    });
                    functions.push(Function {
                        name,
                        value,
                        by_place: mode.amplitudes.iter().map(of).collect(),
                        by_domain: by_domain.collect(),
                    });
                }
            }
            let functions = self.kept(functions, codes);
            if !functions.is_empty() {
                made.push(Carrier {
                    site,
                    name: own.name.clone(),
                    wave,
                    places: places()?,
                    functions,
                    angles: None,
                });
            }
        }
        Some(made)
    }

    fn of_atom(
        &self,
        own: &MagneticAtom,
        members: &[Member],
        codes: &mut Codes,
    ) -> Option<Vec<Carrier>> {
        let site = self.site(&own.site)?;
        let xyz = self.phase.sites()[site].xyz;
        let image = Operation::parse(&own.image).ok()?;
        let cell = self.phase.cell();
        let lengths = [cell[0], cell[1], cell[2]];
        let waves = &self.magnetic.waves;
        let start = Operator {
            rotation: image.rotation,
            translation: image.translation,
        };
        let from = moved(&start, xyz);
        let reach = |member: &Member| {
            let own = Operator {
                rotation: member.rotation,
                translation: member.translation,
            };
            moved(&own, from)
        };
        // One member for every place, that of the identity first.
        let mut leaders: Vec<&Member> = Vec::new();
        let mut keeping: Vec<(&Member, [f64; 3])> = Vec::new();
        for member in members {
            let place = reach(member);
            if let Some(away) = cells(from, place) {
                keeping.push((member, away));
            }
            let is_new = leaders
                .iter()
                .all(|known| cells(reach(known), place).is_none());
            if is_new {
                leaders.push(member);
            }
        }
        let places = || -> Vec<Operator> {
            let all = leaders.iter().map(|member| {
                let own = Operator {
                    rotation: member.rotation,
                    translation: member.translation,
                };
                let rotation = [0, 1, 2].map(|i| {
                    [0, 1, 2].map(|j| {
                        let sum = (0..3).map(|k| member.rotation[i][k] * start.rotation[k][j]);
                        sum.sum()
                    })
                });
                Operator {
                    rotation,
                    translation: moved(&own, start.translation),
                }
            });
            all.collect()
        };
        // As seen from the place itself, without the cells between.
        let keeping: Vec<Member> = (keeping.into_iter())
            .map(|(member, away)| {
                let mut own = member.clone();
                for (_, along) in &mut own.waves {
                    *along = [0, 1, 2].map(|i| along[i] - away[i]);
                }
                own
            })
            .collect();
        let keeping: Vec<&Member> = keeping.iter().collect();
        let mut made = Vec::new();
        for (wave, k) in waves.iter().enumerate() {
            let given = own.moments.get(wave)?;
            let (free, angles) = match own.form {
                MomentForm::Components => {
                    let named = PARTS.iter().enumerate().filter_map(|(i, part)| {
                        let name = self.name(codes, &own.name, &suffixed(part, wave));
                        codes.has(&name).then_some((i, name))
                    });
                    let named: Vec<(usize, String)> = named.collect();
                    let mut values = parts(given);
                    for (i, name) in &named {
                        values[*i] = codes.value(name);
                    }
                    (
                        free_components(&named, &keeping, wave, *k, lengths, values),
                        None,
                    )
                }
                MomentForm::Spherical => {
                    let names = ANGLES.map(|part| {
                        let part = suffixed(part, wave);
                        self.name(codes, &own.name, &part)
                    });
                    (self.fixed(own, wave, codes)?, Some(names))
                }
                MomentForm::Helix => (self.fixed(own, wave, codes)?, None),
            };
            let by_place = |moment: Vector| -> Vec<Vector> {
                let all = leaders.iter().map(|member| {
                    let image = member.image(wave, *k, lengths, moment);
                    if is_opposite_to_itself(*k) {
                        image.map(|x| x.re.into())
                    } else {
                        image
                    }
                });
                all.collect()
            };
            let functions = free.into_iter().map(|(name, value, moment)| {
                let domains = self.domains.iter();
                Function {
                    name,
                    value,
                    by_place: by_place(moment),
                    by_domain: domains
                        .map(|domain| by_place(in_domain(domain, lengths, moment)))
                        .collect(),
                }
            });
            let functions = self.kept(functions.collect(), codes);
            if functions.is_empty() {
                for name in angles.iter().flatten() {
                    codes.claim(name);
                }
                continue;
            }
            made.push(Carrier {
                site,
                name: own.name.clone(),
                wave,
                places: places(),
                functions,
                // The program measures them from c, which has to be at right angles to a and b.
                angles: angles.filter(|_| cell[3] == 90.0 && cell[4] == 90.0),
            });
        }
        Some(made)
    }

    /// The components of sizes and angles, as six functions without a parameter.
    fn fixed(
        &self,
        own: &MagneticAtom,
        wave: usize,
        codes: &Codes,
    ) -> Option<Vec<(String, f64, Vector)>> {
        let axes = SphericalAxes::new(self.phase.cell()).ok()?;
        let given = parts(own.moments.get(wave)?);
        let value = |part: &str| {
            let name = self.name(codes, &own.name, &suffixed(part, wave));
            codes.has(&name).then(|| codes.value(&name))
        };
        let components = if own.form == MomentForm::Helix {
            let names = ["size", "isize", "theta", "phi", "chi"];
            let known: Option<Vec<f64>> = names.iter().map(|part| value(part)).collect();
            known.map(|known| {
                axes.helix_components(crate::magnetic::Helix {
                    sizes: [known[0], known[1]],
                    theta: known[2],
                    phi: known[3],
                    chi: known[4],
                })
            })
        } else {
            let part = |names: [&str; 3], given: [f64; 3]| {
                let Some(size) = value(names[0]) else {
                    return given;
                };
                axes.components(crate::engine::Spherical {
                    size,
                    theta: value(names[1]).unwrap_or(0.0),
                    phi: value(names[2]).unwrap_or(0.0),
                })
            };
            Some([
                part(["size", "theta", "phi"], [given[0], given[1], given[2]]),
                part(["isize", "itheta", "iphi"], [given[3], given[4], given[5]]),
            ])
        };
        let [real, imaginary] = components?;
        let units = (0..6).map(|i| {
            let unit = if i < 3 { Complex64::ONE } else { Complex64::I };
            let vector = std::array::from_fn(|j| if j == i % 3 { unit } else { Complex64::ZERO });
            let value = if i < 3 { real[i] } else { imaginary[i - 3] };
            (String::new(), value, vector)
        });
        Some(units.filter(|(_, value, _)| *value != 0.0).collect())
    }
}

fn parts(given: &FourierMoment) -> [f64; 6] {
    let ([a, b, c], [d, e, f]) = (given.real, given.imaginary);
    [a, b, c, d, e, f]
}

/// One operator for every rotation of the group.
fn operators(phase: &Known) -> Vec<Operator> {
    let mut made: Vec<Operator> = Vec::new();
    for own in identity_first(phase.space_group()) {
        let rotation = own.rotation().map(|row| row.map(i32::from));
        if made.iter().all(|known| known.rotation != rotation) {
            made.push(Operator {
                rotation,
                translation: own.translation().map(Rational::as_f64),
            });
        }
    }
    made
}

/// Each operator, then each with the first shift, and so on.
fn with_shifts(operators: &[Operator], shifts: &[[f64; 3]]) -> Vec<Operator> {
    let mut made = operators.to_vec();
    for shift in shifts {
        made.extend(operators.iter().map(|own| Operator {
            rotation: own.rotation,
            translation: [0, 1, 2].map(|i| own.translation[i] + shift[i]),
        }));
    }
    made
}

fn letter(shifts: &[[f64; 3]]) -> Option<char> {
    ['P', 'A', 'B', 'C', 'I', 'F'].into_iter().find(|letter| {
        let Ok(own) = centring(*letter) else {
            return false;
        };
        let own: Vec<[f64; 3]> = (own.iter())
            .map(|own| own.translation().map(Rational::as_f64))
            .filter(|t| cells([0.0; 3], *t).is_none())
            .collect();
        let has = |t: &[f64; 3]| own.iter().any(|own| cells(*own, *t).is_some());
        // The generators of F are fewer than its vectors.
        let whole = own.len() + usize::from(*letter == 'F' && own.len() == 2);
        whole == shifts.len() && (shifts.iter().filter(|t| has(t)).count() == own.len())
    })
}

/// The moments of a carrier from its first place on, by operator and function.
struct Course {
    start: usize,
    fold: f64,
    moments: Vec<Vec<Vector>>,
    /// By operator, once more for each shift: those of the further domains, less the turn of the
    /// shift.
    domains: Vec<(usize, Vec<Vec<Vector>>)>,
}

struct Frame<'a> {
    sites: &'a [[f64; 3]],
    waves: &'a [[f64; 3]],
}

impl Frame<'_> {
    /// Which operators reach the moments of every carrier, and nothing else, evenly.
    fn courses(
        &self,
        carriers: &[Carrier],
        all: Vec<Operator>,
        shifts: &[[f64; 3]],
    ) -> Option<(Vec<Operator>, Vec<Course>)> {
        let starts: Vec<usize> = (carriers.iter())
            .map(|own| (0..own.places.len()).find(|place| own.has(*place)))
            .collect::<Option<_>>()?;
        let reach = |own: &Carrier, start: usize, by: &Operator| {
            let xyz = self.sites[own.site];
            own.at(
                xyz,
                self.waves[own.wave],
                moved(by, moved(&own.places[start], xyz)),
            )
        };
        let used = all.into_iter().filter(|by| {
            let mut each = carriers.iter().zip(&starts);
            each.all(|(own, start)| reach(own, *start, by).is_some_and(|(place, _)| own.has(place)))
        });
        let used: Vec<Operator> = used.collect();
        if used.is_empty() || used.len() > OPERATORS {
            return None;
        }
        let mut courses = Vec::new();
        for (own, start) in carriers.iter().zip(&starts) {
            let k = self.waves[own.wave];
            let mut hits = vec![0usize; own.places.len()];
            let mut moments = Vec::new();
            let mut domains = Vec::new();
            let xyz = self.sites[own.site];
            let from = moved(&own.places[*start], xyz);
            let beyond_first = |place: usize, by: &Operator| {
                let away = cells(moved(&own.places[place], xyz), moved(by, from))?;
                Some(own.beyond(place, cis(-dot(k, away))))
            };
            for (s, by) in used.iter().enumerate() {
                let (place, first) = reach(own, *start, by)?;
                hits[place] += 1;
                domains.push((s, beyond_first(place, by)?));
                for shift in shifts {
                    let beyond = Operator {
                        rotation: by.rotation,
                        translation: [0, 1, 2].map(|i| by.translation[i] + shift[i]),
                    };
                    let (place, there) = reach(own, *start, &beyond)?;
                    hits[place] += 1;
                    let turn = cis(-dot(k, *shift));
                    let mut both = first.iter().zip(&there);
                    if !both.all(|(a, b)| is_near(scaled(turn, *a), *b)) {
                        return None;
                    }
                    let mut there = beyond_first(place, &beyond)?;
                    for v in there.iter_mut().flatten() {
                        *v = scaled(turn.conj(), *v);
                    }
                    domains.push((s, there));
                }
                moments.push(first);
            }
            let fold = hits[*start];
            let is_even = (0..hits.len()).all(|place| {
                if own.has(place) {
                    hits[place] == fold
                } else {
                    hits[place] == 0
                }
            });
            if !is_even {
                return None;
            }
            courses.push(Course {
                start: *start,
                fold: fold as f64,
                moments,
                domains,
            });
        }
        Some((used, courses))
    }
}

/// The letter of a lattice, the operators beside it and its translations.
type Way<'a> = (char, Vec<Operator>, &'a [[f64; 3]]);
type Turned = (Rotation, Complex64);

/// The turn by which one set of moments is the other under a matrix, if there is one.
fn turn_of(matrix: &Rotation, from: &[Vector], to: &[Vector]) -> Option<Complex64> {
    let images: Vec<Vector> = from.iter().map(|v| turned(matrix, *v)).collect();
    let pairs = || images.iter().flatten().zip(to.iter().flatten());
    let (a, b) = pairs().max_by(|a, b| a.0.norm().total_cmp(&b.0.norm()))?;
    if a.norm() < CLOSE {
        return None;
    }
    let turn = b / a;
    let is_all = pairs().all(|(a, b)| (turn * a - b).norm() < CLOSE);
    (is_all && (turn.norm() - 1.0).abs() < CLOSE).then_some(turn)
}

/// The sign goes into the matrix.
fn signed(matrix: Rotation, turn: Complex64) -> Turned {
    if (turn + 1.0).norm() < CLOSE {
        (matrix.map(|row| row.map(|x| -x)), Complex64::ONE)
    } else {
        (matrix, turn)
    }
}

/// From moments that each lie along one axis, the columns of a matrix one by one.
fn by_columns(rotation: &Rotation, from: &[Vector], to: &[Vector]) -> Option<Turned> {
    let mut columns: [Option<Vector>; 3] = [None; 3];
    for (own, image) in from.iter().zip(to) {
        let along: Vec<usize> = (0..3).filter(|i| own[*i].norm() > CLOSE).collect();
        let [axis] = along[..] else {
            return None;
        };
        columns[axis] = Some(image.map(|x| x / own[axis]));
    }
    let first = (columns.iter().flatten().flatten()).find(|x| x.norm() > CLOSE)?;
    let turn = first / first.norm();
    let mut matrix = *rotation;
    for (j, column) in columns.iter().enumerate() {
        for (i, x) in column.iter().flatten().enumerate() {
            let x = x / turn;
            let whole = x.re.round();
            if (x - whole).norm() > CLOSE || whole.abs() > 1.0 {
                return None;
            }
            matrix[i][j] = whole as i32;
        }
    }
    let turn = turn_of(&matrix, from, to)?;
    Some(signed(matrix, turn))
}

fn matrices(operators: &[Operator], course: &Course) -> Option<Vec<Turned>> {
    let from = &course.moments[0];
    let each = operators.iter().zip(&course.moments).map(|(by, to)| {
        let whole = turn_of(&by.rotation, from, to).map(|turn| signed(by.rotation, turn));
        whole.or_else(|| by_columns(&by.rotation, from, to))
    });
    each.collect()
}

fn fits(set: &[Turned], course: &Course) -> bool {
    let from = &course.moments[0];
    set.iter().zip(&course.moments).all(|((matrix, turn), to)| {
        let mut both = from.iter().zip(to);
        both.all(|(a, b)| is_near(scaled(*turn, turned(matrix, *a)), *b))
    })
}

/// `u,v,w`
fn letters(matrix: &Rotation) -> String {
    let text = triplet(matrix, [0.0; 3]).replace('x', "u");
    text.replace('y', "v").replace('z', "w")
}

/// `MSYM u,v,w, phase`
fn moment_line((matrix, turn): &Turned) -> At<String> {
    let text = letters(matrix);
    let phase = (-turn.arg() / (2.0 * PI)).rem_euclid(1.0);
    let phase = if phase < CLOSE || phase > 1.0 - CLOSE {
        0.0
    } else {
        phase
    };
    at(format!("MSYM {text}, {phase:?}"))
}

fn operator_lines(operators: &[Operator]) -> Vec<At<String>> {
    let text = |own: &Operator| {
        let within = own.translation.map(|x| (x + CLOSE).rem_euclid(1.0) - CLOSE);
        triplet(&own.rotation, within)
    };
    (operators.iter())
        .map(|own| at(format!("SYMM {}", text(own))))
        .collect()
}

fn with_matrices(
    carriers: &[Carrier],
    operators: &[Operator],
    courses: &[Course],
    further: &Further,
    symbol: &str,
    codes: &mut Codes,
) -> Option<Layout> {
    let mut sets: Vec<Vec<Turned>> = Vec::new();
    let mut chosen = Vec::new();
    for course in courses {
        let known = sets.iter().position(|set| fits(set, course));
        let set = match known {
            Some(set) => set,
            None => {
                sets.push(matrices(operators, course)?);
                sets.len() - 1
            }
        };
        chosen.push(set as i32 + 1);
    }
    if sets.len() > MATRICES {
        return None;
    }
    let steps = courses.iter().zip(&chosen).flat_map(|(course, set)| {
        let set = &sets[*set as usize - 1];
        course.domains.iter().map(|(s, to)| Step {
            from: &course.moments[0],
            by: set[*s],
            to,
            is_imaginary: Vec::new(),
        })
    });
    let steps: Vec<Step> = steps.collect();
    let domains = Some(further.images(&steps)?);
    let lines = (0..operators.len())
        .map(|s| sets.iter().map(|set| moment_line(&set[s])).collect())
        .collect();
    let mut both = carriers.iter().zip(courses);
    let by_angles = both.all(|(own, course)| own.angles.is_some() && course.start == 0);
    let atoms = carriers.iter().zip(courses).zip(chosen).enumerate();
    let atoms = atoms.map(|(i, ((own, course), set))| Written {
        carrier: i,
        place: course.start,
        fold: course.fold,
        set,
        values: match &own.angles {
            Some(names) if by_angles => own.by_angles(names, codes),
            _ => own.components(&course.moments[0], codes),
        },
        has_beta: true,
        is_spherical: by_angles,
    });
    Some(Layout {
        symbol: symbol.into(),
        isy: -1,
        domains,
        operators: Vec::new(),
        atoms: atoms.collect(),
        symmetry: Some(Symmetry {
            header: at([operators.len() as i32, 1, 1]),
            operators: operator_lines(operators),
            moments: Some(MomentSymmetry::Matrices {
                count: sets.len() as i32,
                lines,
            }),
        }),
    })
}

fn with_functions(
    carriers: &[Carrier],
    operators: &[Operator],
    courses: &[Course],
    further: &Further,
    symbol: &str,
    codes: &mut Codes,
) -> Option<Layout> {
    // By operator.
    let mut functions: Vec<Vec<Vector>> = Vec::new();
    let mut places = Vec::new();
    for (own, course) in carriers.iter().zip(courses) {
        let mut taken: Vec<usize> = Vec::new();
        for n in 0..own.functions.len() {
            let course: Vec<Vector> = course.moments.iter().map(|all| all[n]).collect();
            let same = |(at, known): (usize, &Vec<Vector>)| {
                let mut both = known.iter().zip(&course);
                (!taken.contains(&at) && both.all(|(a, b)| is_near(*a, *b))).then_some(at)
            };
            let place = functions.iter().enumerate().find_map(same);
            taken.push(place.unwrap_or(functions.len()));
            if place.is_none() {
                functions.push(course);
            }
        }
        places.push(taken);
    }
    let count = functions.len();
    if count > FUNCTIONS {
        return None;
    }
    let (imaginary, domains) = (0..1 << count).find_map(|set: usize| {
        let imaginary: Vec<bool> = (0..count).map(|i| set >> i & 1 == 1).collect();
        let steps = courses.iter().zip(&places).flat_map(|(course, places)| {
            let own: Vec<bool> = places.iter().map(|place| imaginary[*place]).collect();
            course.domains.iter().map(move |(s, to)| Step {
                from: &course.moments[*s],
                by: (SAME, Complex64::ONE),
                to,
                is_imaginary: own.clone(),
            })
        });
        let steps: Vec<Step> = steps.collect();
        let domains = further.images(&steps)?;
        Some((imaginary, domains))
    })?;
    for (function, _) in functions
        .iter_mut()
        .zip(&imaginary)
        .filter(|(_, own)| **own)
    {
        for v in function {
            *v = scaled(-Complex64::I, *v);
        }
    }
    let is_real = (functions.iter().flatten().flatten()).all(|x| x.im.abs() < CLOSE);
    let line = |s: usize, word: &str, part: fn(&Complex64) -> f64| {
        let numbers = functions.iter().flat_map(|own| own[s]);
        let numbers = numbers.map(|x| format!(" {:.6}", part(&x) + 0.0));
        at(format!("{word} {}", numbers.collect::<String>()))
    };
    let lines = (0..operators.len()).map(|s| {
        let mut own = vec![line(s, "BASR", |x| x.re)];
        if !is_real {
            own.push(line(s, "BASI", |x| x.im));
        }
        own
    });
    let lines = lines.collect();
    let mut atoms = Vec::new();
    for (i, (own, course)) in carriers.iter().zip(courses).enumerate() {
        let mut values = vec![Param::default(); FUNCTIONS];
        for (n, function) in own.functions.iter().enumerate() {
            let named = [(function.name.clone(), 1.0)];
            values[places[i][n]] = codes.linear(function.value, &named);
        }
        atoms.push(Written {
            carrier: i,
            place: course.start,
            fold: course.fold,
            set: 1,
            values,
            has_beta: false,
            is_spherical: false,
        });
    }
    Some(Layout {
        symbol: symbol.into(),
        isy: -2,
        domains: Some(domains),
        operators: Vec::new(),
        atoms,
        symmetry: Some(Symmetry {
            header: at([operators.len() as i32, 1, 1]),
            operators: operator_lines(operators),
            moments: Some(MomentSymmetry::Basis {
                ireps: if is_real { 1 } else { -1 },
                imaginary: at(imaginary.into_iter().map(i32::from).collect()),
                lines,
            }),
        }),
    })
}

/// Every place an atom of its own.
fn one_by_one(carriers: &[Carrier], further: &Further, codes: &mut Codes) -> Layout {
    let by_angles =
        (carriers.iter()).all(|own| own.angles.is_some() && own.has(0) && own.places.len() == 1);
    let mut atoms = Vec::new();
    for (i, own) in carriers.iter().enumerate() {
        for place in (0..own.places.len()).filter(|place| own.has(*place)) {
            let values = match &own.angles {
                Some(names) if by_angles => own.by_angles(names, codes),
                _ => {
                    let moments: Vec<Vector> =
                        own.functions.iter().map(|f| f.by_place[place]).collect();
                    own.components(&moments, codes)
                }
            };
            atoms.push(Written {
                carrier: i,
                place,
                fold: 1.0,
                set: 1,
                values,
                has_beta: true,
                is_spherical: by_angles,
            });
        }
    }
    let by = (SAME, Complex64::ONE);
    let line = moment_line(&by);
    let ways: Vec<(Vec<Vector>, Vec<Vec<Vector>>)> = (atoms.iter())
        .map(|atom| {
            let own = &carriers[atom.carrier];
            let from = own.functions.iter().map(|f| f.by_place[atom.place]);
            (from.collect(), own.beyond(atom.place, Complex64::ONE))
        })
        .collect();
    let steps: Vec<Step> = (ways.iter())
        .map(|(from, to)| Step {
            from,
            by,
            to,
            is_imaginary: Vec::new(),
        })
        .collect();
    Layout {
        domains: further.images(&steps),
        symbol: "P -1".into(),
        isy: -1,
        operators: vec![Operator {
            rotation: SAME,
            translation: [0.0; 3],
        }],
        atoms,
        symmetry: Some(Symmetry {
            header: at([1, 1, 1]),
            operators: vec![at("SYMM x,y,z".into())],
            moments: Some(MomentSymmetry::Matrices {
                count: 1,
                lines: vec![vec![line]],
            }),
        }),
    }
}

fn layout(
    phase: &Known,
    carriers: &[Carrier],
    frame: &Frame,
    further: &Further,
    has_nuclei: bool,
    codes: &mut Codes,
) -> Layout {
    let has_tensors = phase.sites().iter().any(|site| site.u_aniso.is_some());
    let shifts = centring_vectors(phase.space_group());
    let centred = letter(&shifts).filter(|letter| *letter != 'P');
    let mut ways: Vec<Way> = Vec::new();
    if let Some(letter) = centred {
        ways.push((letter, operators(phase), &shifts));
    }
    let every = with_shifts(&operators(phase), &shifts);
    ways.push(('P', every, &[]));
    let mut reached = Vec::new();
    for (letter, all, shifts) in ways {
        let found = frame.courses(carriers, all, shifts);
        let made = |(own, courses): (Vec<Operator>, Vec<Course>)| {
            let every = with_shifts(&own, shifts);
            (format!("{letter} -1"), own, courses, every)
        };
        reached.extend(found.map(made));
    }
    for (symbol, own, courses, every) in &reached {
        if let Some(made) = with_matrices(carriers, own, courses, further, symbol, codes) {
            return Layout {
                operators: every.clone(),
                ..made
            };
        }
    }
    let has_functions = !has_tensors && !has_nuclei;
    for (symbol, own, courses, every) in reached.iter().filter(|_| has_functions) {
        if let Some(made) = with_functions(carriers, own, courses, further, symbol, codes) {
            return Layout {
                operators: every.clone(),
                ..made
            };
        }
    }
    one_by_one(carriers, further, codes)
}

/// The nuclei that no atom with a moment has, by the operators of the lines. `None` if these do not
/// reach them evenly, `Err` if two atoms with moments have the same one.
fn nuclei(
    phase: &Known,
    carriers: &[Carrier],
    layout: &Layout,
) -> Result<Option<Vec<(Carrier, Written)>>, ()> {
    let every = with_shifts(&operators(phase), &centring_vectors(phase.space_group()));
    let is_spherical = layout.atoms.iter().all(|own| own.is_spherical);
    let mut made = Vec::new();
    for (site, own) in phase.sites().iter().enumerate() {
        let mut places: Vec<Operator> = Vec::new();
        for by in &every {
            let there = moved(by, own.xyz);
            if (places.iter()).all(|known| cells(moved(known, own.xyz), there).is_none()) {
                places.push(*by);
            }
        }
        // How often the operators bring one place to each.
        let hits = |from: [f64; 3]| {
            let mut hits = vec![0usize; places.len()];
            for by in &layout.operators {
                let there = moved(by, from);
                let mut all = places.iter();
                hits[all.position(|known| cells(moved(known, own.xyz), there).is_some())?] += 1;
            }
            let fold = hits.iter().copied().max()?;
            let is_even = hits.iter().all(|n| *n == 0 || *n == fold);
            is_even.then_some((hits, fold as f64))
        };
        let mut is_taken = vec![false; places.len()];
        for atom in &layout.atoms {
            let carrier = &carriers[atom.carrier];
            if carrier.site != site {
                continue;
            }
            let Some((hits, _)) = hits(moved(&carrier.places[atom.place], own.xyz)) else {
                return Ok(None);
            };
            for (taken, _) in is_taken.iter_mut().zip(hits).filter(|(_, n)| *n > 0) {
                if std::mem::replace(taken, true) {
                    return Err(());
                }
            }
        }
        while let Some(place) = is_taken.iter().position(|taken| !taken) {
            let Some((hits, fold)) = hits(moved(&places[place], own.xyz)) else {
                return Ok(None);
            };
            for (taken, _) in is_taken.iter_mut().zip(hits).filter(|(_, n)| *n > 0) {
                if std::mem::replace(taken, true) {
                    return Ok(None);
                }
            }
            let carrier = Carrier {
                site,
                name: own.label.clone(),
                wave: 0,
                places: places.clone(),
                functions: Vec::new(),
                angles: None,
            };
            let written = Written {
                carrier: 0,
                place,
                fold,
                set: 0,
                values: Vec::new(),
                has_beta: true,
                is_spherical,
            };
            made.push((carrier, written));
        }
    }
    Ok(Some(made))
}

/// `Nvk`, `Vek` by wave, and the lines of the waves.
fn waves(
    magnetic: &Magnetic,
    phase: &str,
    scope: Scope,
    codes: &mut Codes,
) -> (i32, Vec<i32>, Vec<[Param; 3]>) {
    let given = &magnetic.waves;
    let count = given.len() as i32;
    if given.iter().flatten().all(|x| *x == 0.0) && count == 1 {
        return (0, vec![0], Vec::new());
    }
    let all_alone = given.iter().all(|k| is_opposite_to_itself(*k));
    let numbers = given.iter().zip(1..).map(|(k, n)| match count {
        1 => 0,
        _ if all_alone || is_opposite_to_itself(*k) => n,
        _ => -n,
    });
    let numbers = numbers.collect();
    let lines = given.iter().enumerate().map(|(w, k)| {
        [0, 1, 2].map(|i| {
            let own = suffixed(["kx", "ky", "kz"][i], w);
            let name = scope.name(codes, &format!("{phase}/{own}"));
            if codes.has(&name) {
                codes.scaled(&name, 1.0)
            } else {
                constant(codes.number(&name, k[i]))
            }
        })
    });
    let lines = lines.collect();
    (if all_alone { count } else { -count }, numbers, lines)
}

fn atom(
    phase: &Known,
    scope: Scope,
    own: &Carrier,
    written: Written,
    (label, kind, wave): (String, &str, i32),
    has_nuclei: bool,
    codes: &mut Codes,
) -> Result<Atom, ExportError> {
    let group = phase.space_group();
    let site = &phase.sites()[own.site];
    let prefix = format!("{}/{}", phase.name, site.label.replace('/', "_"));
    let named = |codes: &Codes, name: &str| scope.name(codes, &format!("{prefix}/{name}"));
    let place = &own.places[written.place];
    let turn = place.rotation.map(|row| row.map(f64::from));
    let model = SiteCoordinateModel::new(group, site.xyz, TOLERANCE).map_err(upstream)?;
    let free = directions::<3>(model.basis());
    let start = moved(place, site.xyz);
    let [x, y, z] = [0, 1, 2].map(|i| {
        let terms: Vec<(String, f64)> = (free.iter())
            .map(|(axis, direction)| {
                let rate = (0..3).map(|j| turn[i][j] * direction[j]).sum();
                (named(codes, AXES[*axis]), rate)
            })
            .collect();
        codes.linear(start[i], &terms)
    });
    let share = 1.0 / written.fold;
    let occ = codes.linear(site.occupancy * share, &[(named(codes, "occ"), share)]);
    let mut biso = Param::default();
    let mut beta = Beta::default();
    if let Some(tensor) = site.u_aniso {
        let reciprocal = reciprocal(phase.cell());
        let unit = INDICES.map(|(i, j)| 2.0 * PI * PI * reciprocal[i] * reciprocal[j]);
        // β′ = R β Rᵀ, with an element off the diagonal twice in the sum.
        let part = |(a, b): (usize, usize), k: usize| {
            let (i, j) = INDICES[k];
            let once = turn[a][i] * turn[b][j];
            let other = if i == j { 0.0 } else { turn[a][j] * turn[b][i] };
            (once + other) * unit[k]
        };
        let free = tensors(group, site.xyz);
        let own_u = |k: usize, codes: &Codes| {
            let name = named(codes, COMPONENTS[k]);
            if codes.has(&name) {
                codes.value(&name)
            } else {
                tensor[k]
            }
        };
        let current: [f64; 6] = std::array::from_fn(|k| {
            let mut value = 0.0;
            let mut has_one = false;
            for (pivot, direction) in &free {
                if codes.has(&named(codes, COMPONENTS[*pivot])) {
                    value += own_u(*pivot, codes) * direction[k];
                    has_one = true;
                }
            }
            if has_one { value } else { tensor[k] }
        });
        let mut value = |place: (usize, usize)| {
            let terms = free.iter().map(|(pivot, direction)| {
                let rate = (0..6).map(|k| part(place, k) * direction[k]).sum();
                (named(codes, COMPONENTS[*pivot]), rate)
            });
            let terms: Vec<(String, f64)> = terms.collect();
            let now = (0..6).map(|k| part(place, k) * current[k]).sum();
            (now, codes.linear(now, &terms))
        };
        let beside = [(0, 1), (0, 2), (1, 2)].map(&mut value);
        beta = Beta {
            b11: value((0, 0)).1,
            b22: value((1, 1)).1,
            b33: value((2, 2)).1,
            ..Beta::default()
        };
        if has_nuclei {
            [beta.b12, beta.b13, beta.b23] = beside.map(|(_, param)| param);
        } else if beside.iter().any(|(x, _)| x.abs() > CLOSE) {
            let what = format!("the displacements of {prefix}");
            let reason = "a magnetic atom has only \u{3b2}11, \u{3b2}22 and \u{3b2}33";
            codes.leave(what, reason, Loss::Curve);
        }
    } else {
        biso = codes.scaled(&named(codes, "uiso"), 1.0 / DISPLACEMENT);
    }
    // Beside nuclei a line of tensors is asked for by the atom, and takes the place of B.
    let has_beta = written.has_beta && (!has_nuclei || site.u_aniso.is_some());
    let mut values = written.values;
    if !values.is_empty() {
        values.push(Param::default());
    }
    Ok(Atom {
        label,
        kind: kind.into(),
        site: Site { x, y, z, biso, occ },
        numbers: at([0; 3]),
        beta: has_beta.then_some(beta),
        object: None,
        density: None,
        rigid: None,
        moment: Some(Moment {
            numbers: at([written.set, wave]),
            values,
            spherical: written.is_spherical,
        }),
        modulation: None,
    })
}

fn labels(carriers: &[Carrier], atoms: &[Written]) -> Vec<String> {
    let mut made: Vec<String> = Vec::new();
    for own in atoms {
        let plain = carriers[own.carrier].name.split_whitespace();
        let plain: String = plain.collect();
        let mut label: String = plain.chars().take(6).collect();
        let mut n = 1;
        while made.contains(&label) {
            n += 1;
            let ending = n.to_string();
            label = plain.chars().take(6 - ending.len()).collect::<String>() + &ending;
        }
        made.push(label);
    }
    made
}

impl Reader<'_> {
    fn carriers(&self, codes: &mut Codes) -> Option<Vec<Carrier>> {
        let mut made = Vec::new();
        let mut is_read = true;
        let mut add = |own: Option<Vec<Carrier>>| {
            is_read &= own.is_some();
            made.extend(own.into_iter().flatten());
        };
        match &self.magnetic.moments {
            Moments::Atoms(atoms) => {
                let members = closed(&self.magnetic.operations, &self.magnetic.waves)?;
                for own in atoms {
                    add(self.of_atom(own, &members, codes));
                }
            }
            Moments::Modes(sites) => {
                for own in sites {
                    add(self.of_modes(own, codes));
                }
            }
        }
        is_read.then_some(made)
    }
}

/// A moment along the field, the same on every atom of an orbit.
pub struct Along {
    /// Position in the sites of the phase.
    pub site: usize,
    pub name: String,
    pub factor: MagneticFormFactor,
    pub multipoles: Vec<Multipole>,
    /// In μB.
    pub moment: f64,
    /// What it moves with.
    pub terms: Vec<(String, f64)>,
}

pub fn along(
    plan: &Plan,
    phase: &Known,
    field: [f64; 3],
    codes: &mut Codes,
) -> Result<Vec<Along>, &'static str> {
    let Some(magnetic) = phase.magnetic.as_ref().filter(|own| own.has_moments()) else {
        return Err("there are none, and a flipping ratio is one of moments");
    };
    if magnetic.waves.iter().flatten().any(|x| *x != 0.0) {
        return Err("a density along the field has no propagation vector in the program");
    }
    if !magnetic.nuclear {
        return Err("flipping ratios of a phase of moments alone");
    }
    let sites = phase.sites();
    let reader = Reader {
        scope: plan.scope,
        phase,
        magnetic,
        labels: sites.iter().map(|site| site.label.clone()).collect(),
        domains: &[],
    };
    let carriers = reader.carriers(codes);
    let carriers = carriers.ok_or("their symmetry cannot be written")?;
    waves(magnetic, &phase.name, plan.scope, codes);
    let (to, _) = cell_axes(phase.cell());
    let place = |v: [f64; 3]| to.map(|row| (0..3).map(|i| row[i] * v[i]).sum::<f64>());
    let size = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    let field = place(field);
    let field = field.map(|x| x / size(field));
    let lengths = [0, 1, 2].map(|i| phase.cell()[i]);
    let every = with_shifts(&operators(phase), &centring_vectors(phase.space_group()));

    let mut made: Vec<Along> = Vec::new();
    for own in &carriers {
        if own.angles.is_some() {
            return Err("moments told by size and angles beside a density along the field");
        }
        if made.iter().any(|known| known.site == own.site) {
            return Err("two moments of one site");
        }
        let xyz = sites[own.site].xyz;
        let places: Vec<[f64; 3]> = own.places.iter().map(|by| moved(by, xyz)).collect();
        let has = |by: &Operator| {
            let at = moved(by, xyz);
            places.iter().any(|place| cells(*place, at).is_some())
        };
        if !every.iter().all(has) {
            return Err("only some of the atoms of a site have a moment");
        }
        let total = |at: usize| {
            let mut sum = [0.0; 3];
            for function in &own.functions {
                for (sum, part) in sum.iter_mut().zip(function.by_place[at]) {
                    *sum += function.value * part.re;
                }
            }
            sum
        };
        // Components along unit vectors parallel to a, b, c.
        let cartesian = |v: [f64; 3]| place([0, 1, 2].map(|i| v[i] / lengths[i]));
        let on_field = |v: [f64; 3]| (0..3).map(|i| v[i] * field[i]).sum::<f64>();
        let is_along =
            |v: [f64; 3], moment: f64| size([0, 1, 2].map(|i| v[i] - moment * field[i])) < CLOSE;
        let moment = own
            .places
            .first()
            .map_or(0.0, |_| on_field(cartesian(total(0))));
        if !(0..own.places.len()).all(|at| is_along(cartesian(total(at)), moment)) {
            return Err(
                "in flipping ratios the program has moments along the field alone, the same on \
                 every atom of a site",
            );
        }
        let mut terms = Vec::new();
        for function in own.functions.iter().filter(|own| !own.name.is_empty()) {
            let parts = || function.by_place.iter().map(|v| cartesian(v.map(|x| x.re)));
            let gain = parts().next().map_or(0.0, on_field);
            if parts().all(|v| is_along(v, gain)) {
                terms.push((function.name.clone(), gain));
            } else {
                codes.constant(&function.name, "a moment that may turn away from the field");
            }
        }
        let (factor, multipoles) = match &magnetic.moments {
            Moments::Atoms(all) => (all.iter().find(|atom| atom.name == own.name))
                .map(|atom| (&atom.form_factor, &atom.multipoles)),
            Moments::Modes(all) => (all.iter().find(|atom| atom.name == own.name))
                .map(|atom| (&atom.form_factor, &atom.multipoles)),
        }
        .ok_or("a moment without a form factor")?;
        made.push(Along {
            site: own.site,
            name: own.name.clone(),
            factor: factor.clone(),
            multipoles: multipoles.clone(),
            moment,
            terms,
        });
    }
    if made.iter().all(|own| own.moment == 0.0) {
        return Err("all are zero, and a flipping ratio is one of moments");
    }
    Ok(made)
}

/// The moments of a phase as one of the program, with the nuclei or without, or nothing where it
/// has none.
/// The further domains in the lists that have the phase, and the names of their shares.
fn given_domains<'a>(
    plans: &'a [Plan],
    places: &[Option<usize>],
    name: &str,
    codes: &mut Codes,
) -> Option<(&'a [MagneticDomain], Vec<String>)> {
    let mut all = Vec::new();
    for (plan, place) in plans.iter().zip(places) {
        let (Some(place), Some(_)) = (place, &plan.list) else {
            continue;
        };
        let own = plan.terms.iter().find_map(|term| match term {
            TermSpec::MagneticDomains { phase, domains } if phase == place => Some(&domains[..]),
            _ => None,
        });
        let own = own.unwrap_or_default();
        let shares = (2..own.len() + 2).map(|n| format!("{name}/domain{n}"));
        let shares: Vec<String> = shares.map(|own| plan.scope.name(codes, &own)).collect();
        all.push((own, shares));
    }
    let first = all.first()?.clone();
    if all.iter().any(|own| *own != first) {
        for own in all.iter().flat_map(|(_, shares)| shares) {
            codes.claim(own);
        }
        let reason = "the program has one set of them for all patterns";
        codes.leave(
            format!("the magnetic domains of {name}"),
            reason,
            Loss::Curve,
        );
        return None;
    }
    Some(first)
}

pub fn phase(
    name: &str,
    has_nuclei: bool,
    plans: &[Plan],
    kinds: &Kinds,
    codes: &mut Codes,
    below: &mut [Vec<Option<f64>>],
    settled: &mut [Settled],
) -> Result<Option<Phase>, ExportError> {
    let places: Vec<Option<usize>> = (plans.iter())
        .map(|plan| {
            let own = plan.phases.iter().position(|phase| phase.name == name)?;
            plan.phases[own].magnetic.as_ref().map(|_| own)
        })
        .collect();
    let first = plans.iter().zip(&places).find_map(|(plan, place)| {
        let own = &plan.phases[(*place)?];
        Some((plan, own, own.magnetic.as_ref()?))
    });
    let Some((plan, known, magnetic)) = first else {
        return Ok(None);
    };
    let what = format!("the moments of {name}");
    if !magnetic.has_moments() {
        return Ok(None);
    }
    let given = given_domains(plans, &places, name, codes);
    let (given, shares) = given.unwrap_or_default();
    let reader = Reader {
        scope: plan.scope,
        phase: known,
        magnetic,
        labels: known.sites().into_iter().map(|site| site.label).collect(),
        domains: given,
    };
    let Some(mut carriers) = reader.carriers(codes) else {
        codes.leave(&what, "their symmetry cannot be written", Loss::Curve);
        return Ok(None);
    };
    if !magnetic.nuclear {
        // Atoms without moments add nothing to the curve.
        for (i, site) in known.sites().iter().enumerate() {
            if carriers.iter().all(|own| own.site != i) {
                let mut names = site_names(plan.scope, known, &site.label, codes);
                if names.any(|own| !codes.is_fixed(&own)) {
                    let what = format!("{name}/{}", site.label);
                    let reason = "an atom without a moment in a phase of moments alone";
                    codes.leave(what, reason, Loss::Refinement);
                }
                for own in site_names(plan.scope, known, &site.label, codes) {
                    codes.claim(&own);
                }
            }
        }
    }
    let sees = |plan: &Plan| plan.is_neutron;
    let places: Vec<Option<usize>> = (places.iter().zip(plans))
        .map(|(place, plan)| place.filter(|_| sees(plan)))
        .collect();
    if carriers.is_empty() || places.iter().all(Option::is_none) {
        for own in &carriers {
            let names = own.functions.iter().map(|f| &f.name);
            for name in names.chain(own.angles.iter().flatten()) {
                codes.claim(name);
            }
        }
        waves(magnetic, name, plan.scope, codes);
        codes.leave(
            &what,
            "no pattern sees them, or all are zero",
            Loss::Refinement,
        );
        return Ok(None);
    }
    for own in &carriers {
        let names = own.functions.iter().map(|f| &f.name);
        for own in names.filter(|name| !name.is_empty()) {
            if plans.iter().any(|plan| {
                let of_pattern = format!("{}/{own}", plan.scope.pattern);
                !plan.scope.is_alone && codes.has(&of_pattern)
            }) {
                let reason = "one pattern has moments of its own";
                codes.leave(own.as_str(), reason, Loss::Curve);
            }
        }
    }

    let sites: Vec<[f64; 3]> = known.sites().iter().map(|site| site.xyz).collect();
    let frame = Frame {
        sites: &sites,
        waves: &magnetic.waves,
    };
    let further = Further::new(given, known.cell());
    let mut layout = layout(known, &carriers, &frame, &further, has_nuclei, codes);
    if has_nuclei {
        let alone = match nuclei(known, &carriers, &layout) {
            Ok(None) => {
                layout = one_by_one(&carriers, &further, codes);
                nuclei(known, &carriers, &layout)
            }
            alone => alone,
        };
        let Ok(alone) = alone else {
            let reason = "an atom with moments of several waves would have several nuclei";
            codes.leave(&what, reason, Loss::File);
            return Ok(None);
        };
        for (carrier, written) in alone.into_iter().flatten() {
            layout.atoms.push(Written {
                carrier: carriers.len(),
                ..written
            });
            carriers.push(carrier);
        }
        let is_zero = |k: &[f64; 3]| k.iter().all(|x| *x == 0.0);
        if magnetic.waves.len() > 1 && magnetic.waves.iter().any(is_zero) {
            let reason = "beside nuclei the program leaves out the moments of a listed 0 0 0";
            codes.leave(&what, reason, Loss::Program);
        }
    }
    leave_angles(&carriers, &layout, known, magnetic, plan.scope, codes);
    let (nvk, numbers, lines) = waves(magnetic, name, plan.scope, codes);
    let labels = labels(&carriers, &layout.atoms);
    let is_spherical = layout.atoms.iter().all(|own| own.is_spherical);
    let mut atoms = Vec::new();
    for (written, label) in layout.atoms.into_iter().zip(labels) {
        let own = &carriers[written.carrier];
        let site = &known.sites()[own.site];
        let is_nucleus = written.set == 0;
        let kind = if is_nucleus {
            kinds.name(name, &site.label)
        } else {
            kinds.magnetic_name(name, &own.name)
        };
        if has_nuclei && !is_nucleus {
            let element = site.element.to_ascii_uppercase();
            if kinds.name(name, &site.label) != element {
                let reason = "the program has one length for all magnetic atoms of an element";
                codes.leave(format!("{name}/{}", site.label), reason, Loss::Curve);
            }
        }
        let wave = if is_nucleus { 0 } else { numbers[own.wave] };
        atoms.push(atom(
            known,
            plan.scope,
            own,
            written,
            (label, kind, wave),
            has_nuclei,
            codes,
        )?);
    }

    let mut commands = match &layout.domains {
        Some(images) if !images.is_empty() => domain_lines(images, &shares, codes),
        Some(_) => Vec::new(),
        None => {
            for name in &shares {
                codes.claim(name);
            }
            let reason = "no lines of the program make their moments from those of the first";
            codes.leave(
                format!("the magnetic domains of {name}"),
                reason,
                Loss::Curve,
            );
            Vec::new()
        }
    };
    let mut contributions = Vec::new();
    let mut has_more = false;
    let (strain, by_class) = of_crystallites(plans, &places);
    let reflections = if nvk == 0 {
        Listed::Halves
    } else {
        Listed::Satellites
    };
    for (i, (plan, place)) in plans.iter().zip(&places).enumerate() {
        let Some(place) = *place else {
            contributions.push(None);
            continue;
        };
        for term in &plan.terms {
            let d = match term {
                TermSpec::SmallestMagneticSpacing { phase, d } if *phase == place => d,
                TermSpec::SmallestSpacing { phase, d } if *phase == place && !magnetic.nuclear => d,
                _ => continue,
            };
            commands.push(at(format!("DLIM {} {d:?}", i + 1)));
        }
        let (mut own, limit) = contribution(plan, place, 1.0, codes, &mut settled[i])?;
        if plan.list.is_none() {
            crystallite(
                plan,
                (place, reflections),
                (strain, by_class),
                &mut own,
                codes,
            );
            own.control.item.irf = if nvk == 0 { 0 } else { -1 };
        }
        has_more |= asks_for_more(&own);
        below[i].push(limit);
        contributions.push(Some(own));
    }
    let domains = domains(plans, &places, name, codes);
    let title = if magnetic.nuclear && !has_nuclei {
        format!("{name} magnetic")
    } else {
        name.into()
    };
    Ok(Some(Phase {
        name: at(title),
        commands,
        control: at(PhaseControl {
            jbt: if has_nuclei { 10 } else { 1 } * if is_spherical { -1 } else { 1 },
            str: strain,
            isy: layout.isy,
            nvk,
            ..PhaseControl::default()
        }),
        atz: Number::default(),
        extra: (by_class != 0 || domains != 0 || plans.len() == 1 && has_more).then(|| {
            at(PhaseExtra {
                sol: by_class,
                domains,
                ..PhaseExtra::default()
            })
        }),
        contributions,
        bonds: Vec::new(),
        space_group: at(layout.symbol),
        symmetry: layout.symmetry,
        group: None,
        time_reversal: None,
        superspace: None,
        atoms,
        modes: None,
        user: Vec::new(),
        waves: lines,
        restraints: Vec::new(),
        sizes: Vec::new(),
    }))
}

/// Sizes and angles that were written as the components they give.
fn leave_angles(
    carriers: &[Carrier],
    layout: &Layout,
    phase: &Known,
    magnetic: &Magnetic,
    scope: Scope,
    codes: &mut Codes,
) {
    if layout.atoms.iter().all(|own| own.is_spherical) {
        return;
    }
    let Moments::Atoms(atoms) = &magnetic.moments else {
        return;
    };
    let is_there = |name: &str| carriers.iter().any(|own| own.name == name);
    let by_angles = atoms
        .iter()
        .filter(|own| own.form != MomentForm::Components && is_there(&own.name));
    for own in by_angles {
        let mut is_free = false;
        for wave in 0..magnetic.waves.len() {
            for part in ANGLES.iter().chain(&["chi"]) {
                let part = suffixed(part, wave);
                let atom = own.name.replace('/', "_");
                let name = scope.name(codes, &format!("{}/{atom}/{part}", phase.name));
                is_free |= !codes.is_fixed(&name);
                codes.claim(&name);
            }
        }
        if is_free {
            let what = format!("the angles of {}/{}", phase.name, own.name);
            let reason = "written as the components they give, fixed";
            codes.leave(what, reason, Loss::Refinement);
        }
    }
}
