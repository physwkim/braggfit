//! The superspace groups that a space group or a magnetic one makes with waves.
//!
//! With the phase t of a wave k its coordinate is y = k·x + t. An operation (R, s) of the average
//! crystal takes y to Γ·y + H·x + δ, where kR = Γk + H and H is of the reciprocal lattice. Which
//! k such a Γ allows, and which δ make a group, are equations up to whole numbers; two of their
//! solutions are the same superspace group if another choice of axes, origin, waves or phases
//! takes one to the other. A mirror image counts as another group. After de Wolff, Janssen and
//! Janner (1981), and van Smaalen, Campbell and Stokes (2013), whose tables are not used.

use std::collections::{BTreeMap, HashMap};

use serde::Serialize;

use crate::crystal::affine::within;
use crate::crystal::congruence::{Congruence, Grid, WHOLE, product, unit};
use crate::crystal::input::fraction;
use crate::crystal::lattice::{Matrix, Rotation, Vector, determinant, inverse, real, times};
use crate::crystal::operations::{Operation, Operations};
use crate::crystal::{CrystalError, refuse};

/// Waves, or a sum of them, this near to a reciprocal lattice vector are one.
const NEAR: f64 = 2.0e-4;
const PARAMETERS: [char; 3] = ['α', 'β', 'γ'];

/// What an operation of the average crystal does to the phases.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Phasing {
    pub rotation: Rotation,
    pub translation: Vector,
    pub reverses_time: bool,
    /// By rows, what becomes of each wave.
    pub waves: Vec<Vec<i64>>,
    pub shift: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Superspace {
    /// `(1/2,0,γ)` for each wave, or the wave that was given.
    pub waves: Vec<String>,
    /// One for each rotation of the average crystal and one for each centring translation, the
    /// last item 1 or -1 for time.
    pub operations: Vec<String>,
    /// Enough of them to make the group.
    pub generators: Vec<String>,
    #[serde(skip)]
    pub phasings: Vec<Phasing>,
}

/// An operation in the axes of a primitive cell, the shift in parts of a whole.
struct Turn {
    linear: Grid,
    shift: Vec<i64>,
    reverses: bool,
}

struct Group {
    /// Primitive axes as columns in those of the cell, and back.
    primitive: Matrix,
    back: Grid,
    centring: Vec<Vector>,
    all: Vec<Turn>,
    generators: Vec<usize>,
    /// By generator and operation: first the operation, then the generator.
    table: Vec<Vec<usize>>,
    /// The operations but the identity in an order in which each comes of an earlier one.
    path: Vec<(usize, usize, usize)>,
}

fn whole_parts(v: Vector) -> Vec<i64> {
    let part = |v: &f64| (v * 48.0).round() as i64 * (WHOLE / 48);
    v.iter().map(|v| part(v).rem_euclid(WHOLE)).collect()
}

fn grid(m: &Matrix) -> Option<Grid> {
    let is_whole = |v: &f64| (v - v.round()).abs() < 1.0e-6;
    m.iter().flatten().all(is_whole).then(|| {
        let row = |row: &[f64; 3]| row.iter().map(|v| v.round() as i64).collect();
        m.iter().map(row).collect()
    })
}

fn applied(m: &Grid, v: &[i64]) -> Vec<i64> {
    let row = |row: &Vec<i64>| row.iter().zip(v).map(|(w, v)| w * v).sum();
    m.iter().map(row).collect()
}

fn less(a: &Grid, b: &Grid) -> Grid {
    let row = |(a, b): (&Vec<i64>, &Vec<i64>)| a.iter().zip(b).map(|(a, b)| a - b).collect();
    a.iter().zip(b).map(row).collect()
}

/// Columns that span the lattice, short ones.
fn short(centring: &[Vector]) -> Matrix {
    let volume = 1.0 / centring.len() as f64;
    let mut all: Vec<Vector> = vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for own in centring.iter().filter(|own| **own != [0.0; 3]) {
        for n in 0..8 {
            let moved = std::array::from_fn(|i| {
                let back = (n >> i) & 1 == 1 && own[i] > 0.0;
                own[i] - f64::from(u8::from(back))
            });
            all.push(moved);
        }
    }
    let size = |v: &Vector| v.iter().map(|v| v * v).sum::<f64>();
    let mut best = (f64::INFINITY, [[0.0; 3]; 3]);
    for (n, a) in all.iter().enumerate() {
        for (m, b) in all.iter().enumerate().skip(n + 1) {
            for c in &all[m + 1..] {
                let own = std::array::from_fn(|i| [a[i], b[i], c[i]]);
                let sizes = size(a) + size(b) + size(c);
                let fits = (determinant(&own).abs() - volume).abs() < 1.0e-6;
                if fits && sizes < best.0 - 1.0e-6 {
                    best = (sizes, own);
                }
            }
        }
    }
    best.1
}

impl Group {
    fn new(operations: &[(Rotation, Vector, bool)]) -> Result<Self, CrystalError> {
        const ONE: Rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let steps = operations.iter().filter(|own| own.0 == ONE && !own.2);
        let mut centring: Vec<Vector> = steps.map(|own| own.1.map(within)).collect();
        centring.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        centring.dedup();
        let primitive = short(&centring);
        let to = inverse(&primitive);
        let wrong = || CrystalError::Refused("the operations are no group of a lattice".into());
        let back = grid(&to).ok_or_else(wrong)?;
        let mut place = BTreeMap::new();
        let mut all: Vec<Turn> = Vec::new();
        for (rotation, shift, reverses) in operations {
            let turned = crate::crystal::lattice::product(&to, &real(rotation));
            let turned = crate::crystal::lattice::product(&turned, &primitive);
            let linear = grid(&turned).ok_or_else(wrong)?;
            place.entry((linear.clone(), *reverses)).or_insert_with(|| {
                let is_one = linear == unit(3) && !*reverses;
                let shift = if is_one { [0.0; 3] } else { times(&to, *shift) };
                all.push(Turn {
                    linear,
                    shift: whole_parts(shift),
                    reverses: *reverses,
                });
                all.len() - 1
            });
        }
        let after = |second: usize, first: usize| {
            let linear = product(&all[second].linear, &all[first].linear);
            let own = (linear, all[second].reverses != all[first].reverses);
            place.get(&own).copied().ok_or_else(wrong)
        };
        let one = *place.get(&(unit(3), false)).ok_or_else(wrong)?;
        let spanned = |makers: &[usize]| -> Result<Vec<(usize, usize, usize)>, CrystalError> {
            let mut known = vec![false; all.len()];
            known[one] = true;
            let (mut order, mut path) = (vec![one], Vec::new());
            let mut next = 0;
            while next < order.len() {
                for (n, own) in makers.iter().enumerate() {
                    let made = after(*own, order[next])?;
                    if !std::mem::replace(&mut known[made], true) {
                        order.push(made);
                        path.push((made, n, order[next]));
                    }
                }
                next += 1;
            }
            Ok(path)
        };
        let (mut generators, mut path) = (Vec::new(), Vec::new());
        while path.len() + 1 < all.len() {
            let mut best = (0, Vec::new());
            for own in 0..all.len() {
                let made = spanned(&[generators.as_slice(), &[own]].concat())?;
                if made.len() > best.1.len() {
                    best = (own, made);
                }
            }
            generators.push(best.0);
            path = best.1;
        }
        let row = |own: &usize| (0..all.len()).map(|first| after(*own, first)).collect();
        let table = generators.iter().map(row).collect::<Result<_, _>>()?;
        Ok(Self {
            primitive,
            back,
            centring,
            all,
            generators,
            table,
            path,
        })
    }

    fn one(&self) -> usize {
        let is_one = |own: &Turn| own.linear == unit(3) && !own.reverses;
        self.all.iter().position(is_one).unwrap_or(0)
    }

    /// The matrices of all operations from those of the first generators, if they are a group's.
    fn spread(&self, makers: &[Grid], count: usize) -> Option<Vec<Option<Grid>>> {
        let mut all = vec![None; self.all.len()];
        let mut order = vec![self.one()];
        all[order[0]] = Some(unit(count));
        let mut next = 0;
        while next < order.len() {
            let own = all[order[next]].clone()?;
            for (n, maker) in makers.iter().enumerate() {
                let made = product(maker, &own);
                let place = self.table[n][order[next]];
                match &all[place] {
                    Some(known) if *known != made => return None,
                    Some(_) => {}
                    None => {
                        all[place] = Some(made);
                        order.push(place);
                    }
                }
            }
            next += 1;
        }
        Some(all)
    }

    /// Other axes and origins in which the group is the same: the axes, their inverse, what the
    /// origin moves by, and what becomes of each operation.
    fn settings(&self) -> Vec<Setting> {
        let mut found = Vec::new();
        let unmoved = Setting {
            axes: unit(3),
            back: unit(3),
            shift: vec![0; 3],
            made: (0..self.all.len()).collect(),
        };
        let same = self.shift(&unmoved);
        for shift in same.iter().flat_map(Congruence::solutions) {
            found.push(Setting {
                shift,
                ..unmoved.clone()
            });
        }
        let to = inverse(&self.primitive);
        // Those with a 2 are needed where the group tells odd translations from even ones.
        let steps = (0..18).map(|n| {
            let (i, j) = (n / 6, (n / 6 + 1 + n % 2) % 3);
            let mut own = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            own[i][j] = [2.0, -2.0, 0.0][n / 2 % 3];
            own
        });
        let small = (0..3_i32.pow(9)).map(|n| -> Matrix {
            let entry = |i, j| f64::from(n / 3_i32.pow((3 * i + j) as u32) % 3 - 1);
            std::array::from_fn(|i| std::array::from_fn(|j| entry(i, j)))
        });
        for own in small.chain(steps) {
            if (determinant(&own) - 1.0).abs() > 1.0e-6 {
                continue;
            }
            let turned = |own: &Matrix| {
                let own = crate::crystal::lattice::product(&to, own);
                grid(&crate::crystal::lattice::product(&own, &self.primitive))
            };
            let (Some(axes), Some(back)) = (turned(&own), turned(&inverse(&own))) else {
                continue;
            };
            if axes == unit(3) {
                continue;
            }
            let made = self.all.iter().map(|own| {
                let linear = product(&product(&axes, &own.linear), &back);
                let is = |other: &Turn| other.linear == linear && other.reverses == own.reverses;
                self.all.iter().position(is)
            });
            let Some(made) = made.collect::<Option<Vec<_>>>() else {
                continue;
            };
            let mut setting = Setting {
                axes,
                back,
                shift: Vec::new(),
                made,
            };
            let shifts = self.shift(&setting).map(|own| own.solutions());
            if let Some(shift) = shifts.and_then(|own| own.into_iter().next()) {
                setting.shift = shift;
                found.push(setting);
            }
        }
        found
    }

    /// Shifts of the origin that leave the group in a setting what it is.
    fn shift(&self, setting: &Setting) -> Option<Congruence> {
        let mut rows = Vec::new();
        for (own, made) in self.all.iter().zip(&setting.made) {
            let made = &self.all[*made];
            let moved = applied(&setting.axes, &own.shift);
            let factors = less(&unit(3), &made.linear);
            for (i, row) in factors.into_iter().enumerate() {
                rows.push((row, made.shift[i] - moved[i]));
            }
        }
        Congruence::new(3, rows)
    }
}

#[derive(Clone)]
struct Setting {
    axes: Grid,
    back: Grid,
    shift: Vec<i64>,
    made: Vec<usize>,
}

/// Matrices of whole numbers with a determinant of 1 or -1, each with its inverse.
fn changes(count: usize) -> Vec<(Grid, Grid)> {
    let entries = (count * count) as u32;
    let all = (0..3_usize.pow(entries)).filter_map(|n| {
        let entry = |i, j| (n / 3_usize.pow((count * i + j) as u32) % 3) as i64 - 1;
        let row = |i| (0..count).map(|j| entry(i, j)).collect();
        let own: Grid = (0..count).map(row).collect();
        inverted(&own).map(|back| (own, back))
    });
    all.collect()
}

/// Of a matrix up to 3 by 3 whose inverse has whole numbers.
fn inverted(own: &Grid) -> Option<Grid> {
    let count = own.len();
    let entry = |i: usize, j: usize| match (i < count, j < count) {
        (true, true) => own[i][j] as f64,
        _ => f64::from(u8::from(i == j)),
    };
    let full: Matrix = std::array::from_fn(|i| std::array::from_fn(|j| entry(i, j)));
    if (determinant(&full).abs() - 1.0).abs() > 1.0e-6 {
        return None;
    }
    let back = grid(&inverse(&full))?;
    Some(
        back[..count]
            .iter()
            .map(|row| row[..count].to_vec())
            .collect(),
    )
}

/// The largest finite groups of such matrices, of which any other one is a part in some basis.
fn largest(count: usize) -> Vec<Vec<Grid>> {
    let made = |makers: &[Grid]| {
        let mut all = vec![unit(count)];
        let mut next = 0;
        while next < all.len() {
            for own in makers {
                let made = product(own, &all[next]);
                if !all.contains(&made) {
                    all.push(made);
                }
            }
            next += 1;
        }
        all
    };
    match count {
        1 => vec![made(&[vec![vec![-1]]])],
        2 => vec![
            made(&[vec![vec![0, -1], vec![1, 0]], vec![vec![0, 1], vec![1, 0]]]),
            made(&[vec![vec![1, -1], vec![1, 0]], vec![vec![0, 1], vec![1, 0]]]),
        ],
        _ => {
            let cubic = [
                vec![vec![0, 0, 1], vec![1, 0, 0], vec![0, 1, 0]],
                vec![vec![0, -1, 0], vec![1, 0, 0], vec![0, 0, 1]],
                vec![vec![-1, 0, 0], vec![0, -1, 0], vec![0, 0, -1]],
            ];
            let centred = |basis: Matrix| {
                let to = inverse(&basis);
                let turned = cubic.iter().filter_map(|own| {
                    let own = std::array::from_fn(|i| std::array::from_fn(|j| own[i][j] as f64));
                    let own = crate::crystal::lattice::product(&to, &own);
                    grid(&crate::crystal::lattice::product(&own, &basis))
                });
                made(&turned.collect::<Vec<_>>())
            };
            vec![
                made(&cubic),
                centred([[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0]]),
                centred([[-1.0, 1.0, 1.0], [1.0, -1.0, 1.0], [1.0, 1.0, -1.0]]),
                made(&[
                    vec![vec![1, -1, 0], vec![1, 0, 0], vec![0, 0, 1]],
                    vec![vec![0, 1, 0], vec![1, 0, 0], vec![0, 0, 1]],
                    vec![vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, -1]],
                ]),
            ]
        }
    }
}

/// What a set of waves that the group keeps looks like, but for the free parts of the waves.
struct Form {
    /// What each operation does to the waves.
    waves: Vec<Grid>,
    /// Whose free unknowns are the parameters of the waves, as rows of the waves one by one.
    vectors: Congruence,
    kinds: Vec<Kind>,
    /// Other choices of the waves that leave the matrices what they are.
    kept: Vec<(Grid, Grid)>,
}

/// With the fractions of the waves.
struct Kind {
    /// In parts of a whole.
    vectors: Grid,
    /// H of each operation.
    leaps: Vec<Grid>,
    /// Of the generators, one wave after the other; none if there is no such group.
    shifts: Option<Congruence>,
    solutions: Vec<Vec<i64>>,
}

fn rows(flat: &[i64]) -> Grid {
    flat.chunks(3).map(<[i64]>::to_vec).collect()
}

impl Form {
    fn new(group: &Group, waves: Vec<Grid>) -> Option<Self> {
        let count = waves[0].len();
        let mut equations = Vec::new();
        for own in &group.generators {
            let turn = &group.all[*own].linear;
            for a in 0..count {
                for j in 0..3 {
                    let mut row = vec![0; 3 * count];
                    (0..3).for_each(|i| row[3 * a + i] += turn[i][j]);
                    (0..count).for_each(|b| row[3 * b + j] -= waves[*own][a][b]);
                    equations.push((row, 0));
                }
            }
        }
        let vectors = Congruence::new(3 * count, equations)?;
        let free = vectors.free();
        // No sum of the waves may be a fraction of the reciprocal lattice for all parameters.
        let row = |a: usize| {
            free.iter()
                .flat_map(move |own| own[3 * a..3 * a + 3].to_vec())
        };
        let mut joined: Vec<Vec<f64>> = (0..count)
            .map(|a| row(a).map(|v| v as f64).collect())
            .collect();
        if reduced(&mut joined).len() < count {
            return None;
        }
        Some(Self {
            waves,
            vectors,
            kinds: Vec::new(),
            kept: Vec::new(),
        })
    }

    fn kind(&self, group: &Group, vectors: Grid) -> Kind {
        let count = vectors.len();
        let leaps = group.all.iter().zip(&self.waves).map(|(own, waves)| {
            let turned = less(&product(&vectors, &own.linear), &product(waves, &vectors));
            let whole = |v: &i64| (*v as f64 / WHOLE as f64).round() as i64;
            turned
                .iter()
                .map(|row| row.iter().map(whole).collect())
                .collect()
        });
        let leaps: Vec<Grid> = leaps.collect();
        let unknowns = count * group.generators.len();
        let mut kind = Kind {
            vectors,
            leaps,
            shifts: None,
            solutions: Vec::new(),
        };
        let known = self.along(group, &kind);
        let mut equations = Vec::new();
        for (n, own) in group.generators.iter().enumerate() {
            for (first, made) in group.table[n].iter().enumerate() {
                let (factors, rest) = self.after(group, &kind, n, *own, first, &known[first]);
                for a in 0..count {
                    let of = &known[*made];
                    let row = factors[a].iter().zip(&of.0[a]).map(|(v, own)| v - own);
                    equations.push((row.collect(), of.1[a] - rest[a]));
                }
            }
        }
        kind.shifts = Congruence::new(unknowns, equations);
        kind.solutions = kind
            .shifts
            .as_ref()
            .map_or_else(Vec::new, Congruence::solutions);
        kind
    }

    /// The shift of each operation by factors of those of the generators and what is added.
    fn along(&self, group: &Group, kind: &Kind) -> Vec<(Grid, Vec<i64>)> {
        let count = kind.vectors.len();
        let none = (
            vec![vec![0; count * group.generators.len()]; count],
            vec![0; count],
        );
        let mut all = vec![none; group.all.len()];
        for (made, n, first) in &group.path {
            let own = group.generators[*n];
            all[*made] = self.after(group, kind, *n, own, *first, &all[*first]);
        }
        all
    }

    fn after(
        &self,
        group: &Group,
        kind: &Kind,
        n: usize,
        own: usize,
        first: usize,
        shift: &(Grid, Vec<i64>),
    ) -> (Grid, Vec<i64>) {
        let count = kind.vectors.len();
        let mut factors = product(&self.waves[own], &shift.0);
        (0..count).for_each(|a| factors[a][n * count + a] += 1);
        let turned = applied(&self.waves[own], &shift.1);
        let leapt = applied(&kind.leaps[own], &group.all[first].shift);
        let rest = turned
            .iter()
            .zip(leapt)
            .map(|(a, b)| (a + b).rem_euclid(WHOLE));
        (factors, rest.collect())
    }

    /// The shifts of all operations.
    fn shifts(&self, group: &Group, kind: &Kind, solution: &[i64]) -> Grid {
        let all = self.along(group, kind).into_iter().map(|(factors, rest)| {
            let own = applied(&factors, solution);
            let own = own.iter().zip(rest).map(|(a, b)| (a + b).rem_euclid(WHOLE));
            own.collect()
        });
        all.collect()
    }
}

/// Brings the rows to one leading 1 each and says where those are; rows of zeros go.
fn reduced(rows: &mut Vec<Vec<f64>>) -> Vec<usize> {
    let mut leading = Vec::new();
    let width = rows.first().map_or(0, Vec::len);
    for j in 0..width {
        let done = leading.len();
        let largest =
            (done..rows.len()).max_by(|a, b| rows[*a][j].abs().total_cmp(&rows[*b][j].abs()));
        let Some(largest) = largest.filter(|own| rows[*own][j].abs() > 1.0e-6) else {
            continue;
        };
        rows.swap(done, largest);
        let by = rows[done][j];
        rows[done].iter_mut().for_each(|v| *v /= by);
        let own = rows[done].clone();
        for (_, row) in rows.iter_mut().enumerate().filter(|(i, _)| *i != done) {
            let factor = row[j];
            row.iter_mut()
                .zip(&own)
                .for_each(|(v, own)| *v -= factor * own);
        }
        leading.push(j);
    }
    rows.truncate(leading.len());
    leading
}

/// Everything that is the same group has the same root.
struct Joined(Vec<usize>);

impl Joined {
    fn root(&mut self, mut own: usize) -> usize {
        while self.0[own] != own {
            self.0[own] = self.0[self.0[own]];
            own = self.0[own];
        }
        own
    }

    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.root(a), self.root(b));
        self.0[a.max(b)] = a.min(b);
    }
}

/// The waves by rows, each in the axes of the primitive cell.
type Waves = Vec<Vec<f64>>;

/// Of a form, a kind of it and a solution of that.
type Member = (usize, usize, usize);

struct Forms {
    group: Group,
    all: Vec<Form>,
    /// By the matrices of the generators: the form that has them after this choice of the waves.
    known: HashMap<Vec<Grid>, (usize, Grid, Grid)>,
    /// If the waves are not to be found.
    given: Option<Waves>,
}

impl Forms {
    fn possible(group: Group, count: usize) -> Self {
        let mut own = Self {
            group,
            all: Vec::new(),
            known: HashMap::new(),
            given: None,
        };
        let changes = changes(count);
        for target in largest(count) {
            own.search(&target, &mut Vec::new(), &changes, count);
        }
        for form in &mut own.all {
            let kinds = form.vectors.solutions();
            let kinds = kinds.iter().map(|flat| form.kind(&own.group, rows(flat)));
            form.kinds = kinds.collect();
        }
        own
    }

    fn with(group: Group, waves: Waves) -> Result<Self, CrystalError> {
        const LOST: &str = "a wave, or a sum of the waves, is a fraction of the reciprocal \
                            lattice for this group: such a wave has a larger cell";
        let mut makers = Vec::new();
        for own in &group.generators {
            makers.push(turned(&group, *own, &waves)?);
        }
        let count = waves.len();
        let all = group
            .spread(&makers, count)
            .and_then(|own| own.into_iter().collect());
        let all: Vec<Grid> = all.ok_or_else(|| CrystalError::Refused(LOST.into()))?;
        let mut own = Self {
            group,
            all: Vec::new(),
            known: HashMap::new(),
            given: None,
        };
        own.add(all, &changes(count));
        let Some(form) = own.all.first_mut() else {
            return refuse(LOST);
        };
        let exact = rows(&form.vectors.exact(&waves.concat()));
        form.kinds = vec![form.kind(&own.group, exact)];
        own.given = Some(waves);
        Ok(own)
    }

    fn search(
        &mut self,
        target: &[Grid],
        makers: &mut Vec<Grid>,
        changes: &[(Grid, Grid)],
        count: usize,
    ) {
        let Some(all) = self.group.spread(makers, count) else {
            return;
        };
        if makers.len() == self.group.generators.len() {
            if let Some(all) = all.into_iter().collect() {
                self.add(all, changes);
            }
            return;
        }
        for own in target {
            makers.push(own.clone());
            self.search(target, makers, changes, count);
            makers.pop();
        }
    }

    fn add(&mut self, waves: Vec<Grid>, changes: &[(Grid, Grid)]) {
        let makers = self.group.generators.iter().map(|own| waves[*own].clone());
        let makers: Vec<Grid> = makers.collect();
        if self.known.contains_key(&makers) {
            return;
        }
        let Some(mut form) = Form::new(&self.group, waves) else {
            return;
        };
        for (change, back) in changes {
            let made = makers
                .iter()
                .map(|own| product(&product(change, own), back));
            let made: Vec<Grid> = made.collect();
            if made == makers {
                form.kept.push((change.clone(), back.clone()));
            }
            let entry = self.known.entry(made);
            entry.or_insert_with(|| (self.all.len(), back.clone(), change.clone()));
        }
        // Where any choice will do, all of them come from a few.
        if form.kept.len() == changes.len() {
            let size = |own: &Grid| own.iter().flatten().filter(|v| **v != 0).count();
            let count = makers.first().map_or(1, Vec::len);
            form.kept.retain(|(own, _)| {
                size(own) == count || (0..count).all(|i| own[i][i] == 1) && size(own) == count + 1
            });
        }
        self.all.push(form);
    }

    /// Where another choice of axes, origin and waves takes a member.
    fn moved(
        &self,
        (form, kind, shifts): (usize, usize, &Grid),
        setting: &Setting,
        change: Option<&(Grid, Grid)>,
        added: Option<&Grid>,
    ) -> Option<Member> {
        let (own, group) = (&self.all[form], &self.group);
        let from = &own.kinds[kind];
        let makers = group
            .generators
            .iter()
            .map(|made| setting.made.iter().position(|v| v == made));
        let makers: Vec<usize> = makers.collect::<Option<_>>()?;
        let (to, change) = match change {
            Some((change, _)) => (form, change),
            None => {
                let waves: Vec<Grid> = makers.iter().map(|g| own.waves[*g].clone()).collect();
                let (to, change, _) = self.known.get(&waves)?;
                (*to, change)
            }
        };
        let target = &self.all[to];
        let vectors = product(&product(change, &from.vectors), &setting.back);
        let (place, leap) = match &self.given {
            Some(given) => {
                let turned = |own: &Vec<f64>| -> Vec<f64> {
                    let entry = |j| (0..3).map(|i| own[i] * setting.back[i][j] as f64).sum();
                    (0..3).map(entry).collect()
                };
                let turned: Waves = given.iter().map(turned).collect();
                let mut leap = Vec::new();
                for (row, own) in change.iter().zip(given) {
                    let moved = |j: usize| {
                        let sum = row.iter().zip(&turned).map(|(w, v)| *w as f64 * v[j]);
                        sum.sum::<f64>() - own[j]
                    };
                    let moved: Vec<f64> = (0..3).map(moved).collect();
                    if moved.iter().any(|v| (v - v.round()).abs() > NEAR) {
                        return None;
                    }
                    leap.push(moved.iter().map(|v| v.round() as i64).collect());
                }
                (0, leap)
            }
            None => {
                let place = target.vectors.family(&vectors.concat());
                let own = less(&vectors, &target.kinds[place].vectors).concat();
                let own: Vec<f64> = own.iter().map(|v| *v as f64 / WHOLE as f64).collect();
                (place, rows(&target.vectors.whole_part(&own)))
            }
        };
        let mut flat = Vec::new();
        for (g, made) in makers.iter().zip(&group.generators) {
            let moved = applied(&product(&from.leaps[*g], &setting.back), &setting.shift);
            let shift: Vec<i64> = shifts[*g].iter().zip(moved).map(|(a, b)| a - b).collect();
            let at = &group.all[*made].shift;
            let mut shift = applied(change, &shift);
            for leap in [Some(&leap), added].into_iter().flatten() {
                shift
                    .iter_mut()
                    .zip(applied(leap, at))
                    .for_each(|(v, own)| *v -= own);
            }
            flat.extend(shift);
        }
        Some((
            to,
            place,
            target.kinds[place].shifts.as_ref()?.family(&flat),
        ))
    }

    /// The members of each group.
    fn classes(&self) -> Vec<Vec<Member>> {
        self.classes_by(&self.group.settings())
    }

    fn classes_by(&self, settings: &[Setting]) -> Vec<Vec<Member>> {
        let unmoved = &settings[0];
        let mut members = Vec::new();
        let mut place = HashMap::new();
        for (f, form) in self.all.iter().enumerate() {
            for (k, kind) in form.kinds.iter().enumerate() {
                for n in 0..kind.solutions.len() {
                    place.insert((f, k, n), members.len());
                    members.push((f, k, n));
                }
            }
        }
        let mut joined = Joined((0..members.len()).collect());
        for (own, (f, k, n)) in members.iter().enumerate() {
            let form = &self.all[*f];
            let kind = &form.kinds[*k];
            let shifts = form.shifts(&self.group, kind, &kind.solutions[*n]);
            let from = (*f, *k, &shifts);
            let by_axes = settings.iter().map(|own| self.moved(from, own, None, None));
            let by_waves = form
                .kept
                .iter()
                .map(|own| self.moved(from, unmoved, Some(own), None));
            let free = if self.given.is_some() {
                Vec::new()
            } else {
                form.vectors.free()
            };
            let by_leaps = free
                .iter()
                .map(|own| self.moved(from, unmoved, None, Some(&rows(own))));
            for other in by_axes.chain(by_waves).chain(by_leaps).flatten() {
                joined.join(own, place[&other]);
            }
        }
        let mut classes: BTreeMap<usize, Vec<Member>> = BTreeMap::new();
        for (own, member) in members.iter().enumerate() {
            classes.entry(joined.root(own)).or_default().push(*member);
        }
        classes.into_values().collect()
    }

    /// The waves of a kind in the axes of the cell, moved by whole numbers to look simple, those
    /// whole numbers, and less for what looks simpler.
    fn look(&self, form: &Form, kind: &Kind) -> (f64, Grid, Vec<String>) {
        let count = kind.vectors.len();
        let to_cell = |rows: &Grid| product(rows, &self.group.back).concat();
        let real = |own: Vec<i64>| own.iter().map(|v| *v as f64).collect::<Vec<_>>();
        let mut free: Vec<Vec<f64>> = form
            .vectors
            .free()
            .iter()
            .map(|own| real(to_cell(&rows(own))))
            .collect();
        let leading = reduced(&mut free);
        let fixed = |leap: &Grid| {
            let mut own = real(to_cell(&kind.vectors));
            let leap = real(to_cell(leap));
            own.iter_mut()
                .zip(leap)
                .for_each(|(v, leap)| *v = *v / WHOLE as f64 + leap);
            for (row, j) in free.iter().zip(&leading) {
                let factor = own[*j];
                own.iter_mut()
                    .zip(row)
                    .for_each(|(v, own)| *v -= factor * own);
            }
            own
        };
        let effort = |own: &[f64]| {
            let one = |v: &f64| match v.abs() {
                size if size < 1.0e-6 => 0.0,
                size => 1.0 + size + if *v < 0.0 { 0.1 } else { 0.0 },
            };
            own.iter().map(one).sum::<f64>()
        };
        let mut leap = vec![vec![0; 3]; count];
        let mut best = effort(&fixed(&leap));
        for a in 0..count {
            let before = leap.clone();
            for n in 0..27 {
                let mut tried = before.clone();
                (0..3).for_each(|j| tried[a][j] += n / 3_i64.pow(j as u32) % 3 - 1);
                let own = effort(&fixed(&tried));
                if own < best - 1.0e-6 {
                    (best, leap) = (own, tried);
                }
            }
        }
        let letters: Vec<String> = (leading.iter())
            .map(|j| match j / 3 {
                0 => PARAMETERS[j % 3].to_string(),
                a => format!("{}{}", PARAMETERS[j % 3], a + 1),
            })
            .collect();
        let letters: Vec<&str> = letters.iter().map(String::as_str).collect();
        let fixed = fixed(&leap);
        let entry = |j: usize| {
            let factors: Vec<f64> = free.iter().map(|row| row[j]).collect();
            crate::crystal::affine::expression(&factors, fixed[j], &letters)
        };
        let wave = |a: usize| format!("({})", [0, 1, 2].map(|j| entry(3 * a + j)).join(","));
        let mixed = free.iter().flatten().filter(|v| v.abs() > 1.0e-6).count();
        (
            best + 0.01 * mixed as f64,
            leap,
            (0..count).map(wave).collect(),
        )
    }

    /// The shifts after such a choice of the phases that few are left, and less for fewer.
    fn plain(&self, form: &Form, shifts: &Grid) -> (f64, Grid) {
        const STEPS: i64 = 48;
        // Of as many shifts rather those of mirrors than of rotations; and where time reversal is
        // an operation, rather those with it, and last of all it alone. So do published symbols.
        let alone = |own: &Turn| own.reverses && own.linear == unit(3);
        let is_grey = self.group.all.iter().any(alone);
        let steps = self.group.all.iter().map(|own| {
            let m: Matrix =
                std::array::from_fn(|i| std::array::from_fn(|j| own.linear[i][j] as f64));
            let is_turn = determinant(&m) > 0.0;
            match is_grey && own.reverses {
                true if alone(own) => 1.0,
                true => 0.1 * f64::from(u8::from(is_turn)),
                false => 2.0 + 0.3 * f64::from(u8::from(is_turn)),
            }
        });
        let steps: Vec<f64> = steps.collect();
        let effort = |own: &Grid| {
            let one = |v: &i64| match *v as f64 / WHOLE as f64 {
                0.0 => 0.0,
                0.5 => 1.0,
                v => 1.1 + v,
            };
            let all = own
                .iter()
                .zip(&steps)
                .map(|(own, steps)| own.iter().map(one).sum::<f64>() * (1.0 + 1.0e-5 * steps));
            // Equal sums taken in another order are to stay equal.
            (all.sum::<f64>() * 1.0e7).round() / 1.0e7
        };
        let mut best = (effort(shifts), shifts.clone());
        for a in (0..form.waves[0].len()).chain(0..form.waves[0].len()) {
            let before = best.1.clone();
            for n in 1..STEPS {
                let by = n * WHOLE / STEPS;
                let mut tried = before.clone();
                for (own, waves) in tried.iter_mut().zip(&form.waves) {
                    for (b, v) in own.iter_mut().enumerate() {
                        let factor = i64::from(a == b) - waves[b][a];
                        *v = (*v + factor * by).rem_euclid(WHOLE);
                    }
                }
                let own = effort(&tried);
                if own < best.0 - 1.0e-6 {
                    best = (own, tried);
                }
            }
        }
        best
    }

    fn shown(&self, class: &[Member], is_magnetic: bool) -> ((f64, f64), Superspace) {
        let mut looks = BTreeMap::new();
        for (f, k, _) in class {
            let form = &self.all[*f];
            looks.entry((*f, *k)).or_insert_with(|| match &self.given {
                Some(given) => (0.0, vec![vec![0; 3]; given.len()], Vec::new()),
                None => self.look(form, &form.kinds[*k]),
            });
        }
        let nicest = looks.iter().min_by(|a, b| a.1.0.total_cmp(&b.1.0));
        let (&(f, k), (effort, leap, waves)) = nicest.expect("a class has a member");
        let (form, group) = (&self.all[f], &self.group);
        let kind = &form.kinds[k];
        let solutions = class.iter().filter(|own| (own.0, own.1) == (f, k));
        let shifts = solutions.map(|own| {
            let mut shifts = form.shifts(group, kind, &kind.solutions[own.2]);
            for (shift, own) in shifts.iter_mut().zip(&group.all) {
                let moved = applied(leap, &own.shift);
                shift
                    .iter_mut()
                    .zip(moved)
                    .for_each(|(v, own)| *v = (*v - own).rem_euclid(WHOLE));
            }
            self.plain(form, &shifts)
        });
        let (left, shifts) = shifts
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .expect("the class has a member of this kind");
        let count = kind.vectors.len();
        let part = |v: i64| v as f64 / WHOLE as f64;
        let mut operations = Vec::new();
        let mut phasings = Vec::new();
        for (g, own) in group.all.iter().enumerate() {
            let waves = &form.waves[g];
            let leaps = less(&product(leap, &own.linear), &product(waves, leap));
            let leaps = kind.leaps[g]
                .iter()
                .zip(leaps)
                .map(|(a, b)| a.iter().zip(b).map(|(a, b)| a + b).collect());
            let leaps = product(&leaps.collect(), &group.back);
            let linear: Matrix =
                std::array::from_fn(|i| std::array::from_fn(|j| own.linear[i][j] as f64));
            let turned = crate::crystal::lattice::product(&group.primitive, &linear);
            let turned = crate::crystal::lattice::product(&turned, &inverse(&group.primitive));
            let rotation: Rotation = turned.map(|row| row.map(|v| v.round() as i32));
            let shift = times(
                &group.primitive,
                std::array::from_fn(|i| part(own.shift[i])),
            );
            let in_space = rotation
                .iter()
                .map(|row| [row.to_vec(), vec![0; count]].concat());
            let of_phases = leaps
                .iter()
                .zip(waves)
                .map(|(leap, waves)| leap.iter().chain(waves).map(|v| *v as i32).collect());
            let of_phase: Vec<f64> = shifts[g].iter().map(|v| part(*v)).collect();
            operations.push(Operation {
                linear: in_space.chain(of_phases).collect(),
                shift: shift
                    .map(within)
                    .into_iter()
                    .chain(of_phase.iter().copied())
                    .collect(),
                reverses_time: own.reverses,
            });
            phasings.push(Phasing {
                rotation,
                translation: shift.map(within),
                reverses_time: own.reverses,
                waves: waves.clone(),
                shift: of_phase,
            });
        }
        let still = group
            .centring
            .iter()
            .filter(|own| own.iter().any(|v| *v != 0.0));
        for own in still {
            operations.push(Operation {
                linear: operations[group.one()].linear.clone(),
                shift: own.iter().copied().chain(vec![0.0; count]).collect(),
                reverses_time: false,
            });
        }
        let all = Operations {
            all: operations,
            is_magnetic,
        };
        let text = |n: usize| {
            let own = all.text(n);
            match is_magnetic {
                true => own,
                false => own.trim_end_matches(",1").to_string(),
            }
        };
        let makers = group.generators.iter().copied();
        let makers = makers.chain(group.all.len()..all.size()).map(text);
        let mut generators: Vec<String> = makers.collect();
        if generators.is_empty() {
            generators.push(text(group.one()));
        }
        let own = Superspace {
            waves: waves.clone(),
            operations: (0..all.size()).map(text).collect(),
            generators,
            phasings,
        };
        ((*effort, left), own)
    }
}

/// What an operation makes of each wave, as a sum of all of them.
fn turned(group: &Group, own: usize, waves: &Waves) -> Result<Grid, CrystalError> {
    let count = waves.len();
    let turn = &group.all[own].linear;
    let mut made = Vec::new();
    for wave in waves {
        let image = |j: usize| (0..3).map(|i| wave[i] * turn[i][j] as f64).sum::<f64>();
        let image = [0, 1, 2].map(image);
        let sums = (0..3_usize.pow(count as u32)).map(|n| {
            let factor = |a| (n / 3_usize.pow(a as u32) % 3) as i64 - 1;
            (0..count).map(factor).collect::<Vec<i64>>()
        });
        let fits = |own: &Vec<i64>| {
            (0..3).all(|j| {
                let sum = own.iter().zip(waves).map(|(w, wave)| *w as f64 * wave[j]);
                let left = image[j] - sum.sum::<f64>();
                (left - left.round()).abs() < NEAR
            })
        };
        let mut sums = sums.filter(fits);
        match (sums.next(), sums.next()) {
            (Some(own), None) => made.push(own),
            (None, _) => {
                let to = grid(&inverse(&group.primitive)).unwrap_or_default();
                let entry = |j: usize| (0..3).map(|i| image[i] * to[i][j] as f64).sum::<f64>();
                let image = [0, 1, 2]
                    .map(|j| format!("{:.4}", entry(j) + 0.0))
                    .join(" ");
                return refuse(format!(
                    "the group has another wave, {image}, with these: give it too, or take a \
                     subgroup that keeps the wave"
                ));
            }
            _ => {
                return refuse(
                    "a wave, or a sum of the waves, is a fraction of the reciprocal lattice: such \
                     a wave has a larger cell",
                );
            }
        }
    }
    Ok(made)
}

/// The superspace groups of an average group, all its operations with those of the centring. With
/// waves those that have just these, without them all kinds with so many waves.
pub fn superspace_groups(
    operations: &[(Rotation, Vector, bool)],
    is_magnetic: bool,
    waves: Option<&[Vector]>,
    count: usize,
) -> Result<Vec<Superspace>, CrystalError> {
    let count = waves.map_or(count, <[Vector]>::len);
    if !(1..=3).contains(&count) {
        return refuse("a superspace group has one to three waves");
    }
    let group = Group::new(operations)?;
    let forms = match waves {
        Some(waves) => {
            let to = &group.primitive;
            let own = |wave: &Vector| {
                let entry = |j: usize| (0..3).map(|i| wave[i] * to[i][j]).sum();
                (0..3).map(entry).collect()
            };
            let own = waves.iter().map(own).collect();
            Forms::with(group, own)?
        }
        None => Forms::possible(group, count),
    };
    let classes = forms.classes();
    let mut all: Vec<_> = classes
        .iter()
        .map(|own| forms.shown(own, is_magnetic))
        .collect();
    all.sort_by(|a, b| a.0.0.total_cmp(&b.0.0).then(a.0.1.total_cmp(&b.0.1)));
    let mut all: Vec<Superspace> = all.into_iter().map(|own| own.1).collect();
    for own in &mut all {
        if let Some(waves) = waves {
            let text = |own: &Vector| format!("({})", own.map(fraction).join(","));
            own.waves = waves.iter().map(text).collect();
        }
    }
    Ok(all)
}

#[cfg(test)]
mod tests {
    use moyo::data::{Setting, hall_symbol_entry};

    use super::*;

    fn space(number: i32) -> Vec<(Rotation, Vector, bool)> {
        let hall = Setting::Standard.hall_number(number).unwrap();
        crate::crystal::hall::group(hall_symbol_entry(hall).unwrap().hall_symbol).unwrap()
    }

    fn sum(count: usize) -> usize {
        let one = |number| Group::new(&space(number)).unwrap();
        let all = (1..=230).map(|own| Forms::possible(one(own), count).classes().len());
        all.sum()
    }

    /// The numbers of Stokes, Campbell and van Smaalen, Acta Cryst. A67 (2011) 45.
    #[test]
    fn there_are_as_many_groups_as_the_tables_count() {
        assert_eq!(sum(1), 775);
        assert_eq!(sum(2), 3338);
    }

    fn magnetic(serial: i32) -> Vec<(Rotation, Vector, bool)> {
        let own = moyo::data::MagneticHallSymbol::from_uni_number(serial).unwrap();
        let points = own.centering.lattice_points();
        let mut all = Vec::new();
        for turn in own.traverse() {
            let (linear, shift) = (turn.operation.rotation, turn.operation.translation);
            let linear = std::array::from_fn(|i| std::array::from_fn(|j| linear[(i, j)]));
            for point in &points {
                let shift = std::array::from_fn(|i| within(shift[i] + point[i]));
                all.push((linear, shift, turn.time_reversal));
            }
        }
        all
    }

    fn magnetic_sum(count: usize) -> usize {
        let one = |serial| Group::new(&magnetic(serial)).unwrap();
        let all = (1..=1651).map(|own| Forms::possible(one(own), count).classes().len());
        all.sum()
    }

    /// Stokes and Campbell, Acta Cryst. A78 (2022) 364, count 9303 and 53 756. In eight groups of
    /// type IV on a primitive monoclinic lattice they keep apart what
    /// `oblique_axes_join_eight_pairs_of_magnetic_groups` joins; every other group has as many as there.
    #[test]
    fn there_are_as_many_magnetic_groups_but_for_those_that_oblique_axes_join() {
        assert_eq!(magnetic_sum(1), 9303 - 8);
    }

    #[test]
    #[ignore = "takes most of a minute"]
    fn there_are_as_many_groups_with_more_waves() {
        assert_eq!(magnetic_sum(2), 53756 - 30);
        assert_eq!(sum(3), 12584);
    }

    #[test]
    fn the_operations_make_a_group_that_keeps_the_waves() {
        let k = [[0.0, 0.0, 0.31]];
        for number in [2, 14, 62, 141, 146, 178] {
            let own = space(number);
            for found in superspace_groups(&own, false, None, 1).unwrap() {
                let made = Operations::generated(&found.generators.join(";")).unwrap();
                assert_eq!(made.size(), own.len(), "{number} {found:?}");
                let all = Operations::generated(&found.operations.join(";")).unwrap();
                assert_eq!(all.size(), own.len());
                if found.waves == ["(0,0,γ)"] {
                    made.check(&k, 1.0e-3).unwrap();
                }
            }
        }
    }

    /// Of a wave along the axis the four ways in which mm2 multiplies it by 1 or -1.
    #[test]
    fn a_given_wave_has_a_group_for_each_of_its_representations() {
        let found = superspace_groups(&space(62), false, Some(&[[0.0, 0.0, 0.31]]), 1).unwrap();
        let mut shifts = Vec::new();
        for own in &found {
            let of = |rotation: Rotation| {
                let own = own.phasings.iter().find(|own| own.rotation == rotation);
                own.unwrap().shift[0]
            };
            let (x, y) = (
                [[-1, 0, 0], [0, 1, 0], [0, 0, 1]],
                [[1, 0, 0], [0, -1, 0], [0, 0, 1]],
            );
            shifts.push([of(x), of(y)]);
        }
        shifts.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert_eq!(shifts, [[0.0, 0.0], [0.0, 0.5], [0.5, 0.0], [0.5, 0.5]]);
    }

    /// An operation on (x, y, z, x4) as whole numbers, the shift in 48ths, and -1 for time reversal.
    type Four = ([[i64; 4]; 4], [i64; 4], i64);

    fn in_four(own: &Superspace) -> Vec<Four> {
        let all = Operations::generated(&own.operations.join(";")).unwrap();
        let four = |own: &Operation| -> Four {
            let linear = std::array::from_fn(|i| std::array::from_fn(|j| own.linear[i][j] as i64));
            let shift =
                std::array::from_fn(|i| ((own.shift[i] * 48.0).round() as i64).rem_euclid(48));
            (linear, shift, if own.reverses_time { -1 } else { 1 })
        };
        all.all.iter().map(four).collect()
    }

    /// The operations after x' = `linear` x + `shift`, `back` being the inverse of `linear`.
    fn carried(
        all: &[Four],
        linear: [[i64; 4]; 4],
        back: [[i64; 4]; 4],
        shift: [i64; 4],
    ) -> Vec<Four> {
        let product = |a: [[i64; 4]; 4], b: [[i64; 4]; 4]| -> [[i64; 4]; 4] {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum())
            })
        };
        assert_eq!(
            product(linear, back),
            std::array::from_fn(|i| std::array::from_fn(|j| i64::from(i == j)))
        );
        let one = |(turn, step, time): &Four| -> Four {
            let made = product(product(linear, *turn), back);
            let moved = std::array::from_fn(|i| {
                let own: i64 = (0..4)
                    .map(|j| linear[i][j] * step[j] - made[i][j] * shift[j])
                    .sum();
                (own + shift[i]).rem_euclid(48)
            });
            (made, moved, *time)
        };
        all.iter().map(one).collect()
    }

    /// The published table has one entry more for each of these with one wave, and with two as many
    /// more as follow the name. They are apart here too when axes such as a - 2c are not tried, and
    /// x3' = x3 + 2 x1, x4' = x4 + x1 (x1 and x3 the other way round for a wave (1/2, β, 0)), which
    /// keeps the lattice, the hand and time, takes every operation of the one to one of the other.
    #[test]
    fn oblique_axes_join_eight_pairs_of_magnetic_groups() {
        let eight = [
            ("3.4", 4),
            ("4.10", 2),
            ("6.21", 4),
            ("7.28", 4),
            ("10.47", 5),
            ("11.55", 3),
            ("13.72", 5),
            ("14.82", 3),
        ];
        let serial = |name: &str| {
            let is = |own: &i32| {
                moyo::data::get_magnetic_space_group_type(*own)
                    .unwrap()
                    .bns_number
                    == name
            };
            (1..=1651).find(is).unwrap()
        };
        for (name, more) in eight {
            let apart = |count: usize| {
                let forms = Forms::possible(Group::new(&magnetic(serial(name))).unwrap(), count);
                let settings = forms.group.settings();
                let is_near =
                    |own: &&super::Setting| own.axes.iter().flatten().all(|v| v.abs() < 2);
                let near: Vec<_> = settings.iter().filter(is_near).cloned().collect();
                let classes = [forms.classes_by(&settings), forms.classes_by(&near)];
                (forms, classes)
            };
            let (_, [joined, split]) = apart(2);
            assert_eq!(split.len() - joined.len(), more, "{name}");
            let (forms, [joined, split]) = apart(1);
            assert_eq!(split.len() - joined.len(), 1, "{name}");
            let whole = joined.iter().find(|own| !split.contains(own)).unwrap();
            let pair = split.iter().filter(|own| whole.contains(&own[0]));
            let pair: Vec<Superspace> = pair.map(|own| forms.shown(own, true).1).collect();
            assert_eq!(pair.len(), 2);
            let [from, to] = [0, 1].map(|n| in_four(&pair[n]));
            let sorted = |mut own: Vec<Four>| {
                own.sort_unstable();
                own
            };
            let to = sorted(to);
            assert_ne!(sorted(from.clone()), to);
            let (i, j) = if pair[0].waves == ["(0,β,1/2)"] {
                (0, 2)
            } else {
                (2, 0)
            };
            let by = |sign: i64| {
                let mut own = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
                own[j][i] = 2 * sign;
                own[3][i] = sign;
                own
            };
            let shifts = (0..256).map(|n| [0, 1, 2, 3].map(|i| n / 4_i64.pow(i) % 4 * 12));
            let mut fits = shifts.filter(|own| sorted(carried(&from, by(1), by(-1), *own)) == to);
            assert!(fits.next().is_some(), "{name}");
        }
    }

    #[test]
    fn what_no_group_keeps_is_refused() {
        let refused = |waves: &[Vector]| {
            let own = superspace_groups(&space(75), false, Some(waves), 1);
            own.unwrap_err().to_string()
        };
        assert!(refused(&[[0.31, 0.0, 0.0]]).contains("0.0000 -0.3100 0.0000"));
        assert!(refused(&[[0.0, 0.0, 0.5]]).contains("larger cell"));
        let both = [[0.31, 0.0, 0.0], [0.0, 0.31, 0.0]];
        assert_eq!(
            superspace_groups(&space(75), false, Some(&both), 1)
                .unwrap()
                .len(),
            1
        );
    }
}
