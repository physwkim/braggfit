//! Groups given by operations that may reverse time and act on coordinates of superspace.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::TAU;

use serde::Serialize;

use crate::crystal::affine::{sums, whole, within};
use crate::crystal::classes::Relation;
use crate::crystal::lattice::{
    Hkl, Rotation, Vector, determinant, real, times, transposed, with_inversion,
};
use crate::crystal::{CrystalError, refuse};

const LETTERS: [char; 6] = ['x', 'y', 'z', 't', 'u', 'v'];
const MOST: usize = 4608;
/// A third written as 0.3333.
const ROUNDED: f64 = 5.0e-4;

/// One of 3 + d coordinates: those of the crystal turn among themselves.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Operation {
    /// By rows, 3 + d of them.
    pub linear: Vec<Vec<i32>>,
    pub shift: Vec<f64>,
    pub reverses_time: bool,
}

impl Operation {
    fn parse(text: &str) -> Option<(Self, bool)> {
        let mut text: String = text.to_lowercase().split_whitespace().collect();
        for (n, letter) in (1..).zip(LETTERS) {
            text = text.replace(&format!("x{n}"), &letter.to_string());
        }
        let mut rows = sums(&text, LETTERS)?;
        let time = (rows.last()).filter(|own| own.0 == [0.0; 6] && own.1.abs() == 1.0);
        let time = time.map(|own| own.1);
        if time.is_some() {
            rows.pop();
        }
        let size = rows.len();
        if !(3..=6).contains(&size) {
            return None;
        }
        let is_whole = |own: &[f64; 6]| {
            (own.iter().all(|v| v.fract() == 0.0)) && own[size..].iter().all(|v| *v == 0.0)
        };
        if !rows.iter().all(|own| is_whole(&own.0)) {
            return None;
        }
        let near = |v: f64| {
            let exact = (24.0 * v).round() / 24.0;
            within(if (v - exact).abs() < ROUNDED {
                exact
            } else {
                v
            })
        };
        let linear = rows.iter();
        let linear = linear.map(|own| own.0[..size].iter().map(|v| *v as i32).collect());
        let own = Self {
            linear: linear.collect(),
            shift: rows.iter().map(|own| near(own.1)).collect(),
            reverses_time: time == Some(-1.0),
        };
        let in_space = own.linear[..3]
            .iter()
            .all(|row| row[3..] == vec![0; size - 3]);
        let phases = own.linear[3..].iter().map(|row| &row[3..]);
        let turns_phases = phases
            .clone()
            .all(|row| row.iter().map(|v| v.abs()).sum::<i32>() == 1)
            && (3..size).all(|j| own.linear[3..].iter().any(|row| row[j] != 0));
        let is_rotation = determinant(&real(&own.rotation())).abs() == 1.0;
        (in_space && turns_phases && is_rotation).then_some((own, time.is_some()))
    }

    pub fn rotation(&self) -> Rotation {
        std::array::from_fn(|i| std::array::from_fn(|j| self.linear[i][j]))
    }

    /// First the other, then this.
    fn after(&self, first: &Self) -> Self {
        let size = self.shift.len();
        let entry = |i: usize, j: usize| -> i32 {
            (0..size)
                .map(|k| self.linear[i][k] * first.linear[k][j])
                .sum()
        };
        let shift = |i: usize| {
            let turned = (self.linear[i].iter().zip(&first.shift)).map(|(w, t)| f64::from(*w) * t);
            within(turned.sum::<f64>() + self.shift[i])
        };
        Self {
            linear: (0..size)
                .map(|i| (0..size).map(|j| entry(i, j)).collect())
                .collect(),
            shift: (0..size).map(shift).collect(),
            reverses_time: self.reverses_time != first.reverses_time,
        }
    }

    fn key(&self) -> (Vec<Vec<i32>>, Vec<i64>, bool) {
        let shift = self.shift.iter().map(|t| (t * 1.0e4).round() as i64);
        (self.linear.clone(), shift.collect(), self.reverses_time)
    }

    /// The indices as a row times the operation.
    pub(crate) fn turned(&self, indices: &[i32]) -> Vec<i32> {
        let size = indices.len();
        (0..size)
            .map(|j| (0..size).map(|i| indices[i] * self.linear[i][j]).sum())
            .collect()
    }
}

/// What a reflection is of.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Nature {
    Nuclear,
    Magnetic,
    Both,
}

impl Nature {
    pub(crate) fn and(self, other: Self) -> Self {
        if self == other { self } else { Self::Both }
    }
}

/// All operations of a group but whole translations.
#[derive(Clone, Debug)]
pub struct Operations {
    pub(crate) all: Vec<Operation>,
    /// The operations say what becomes of time.
    pub is_magnetic: bool,
}

impl Operations {
    /// The group that generators such as `-x,y+1/2,-z,-1` or `x1,-x2,x3+1/2,x4+1/2,1` make, with
    /// semicolons between them. The last item tells whether time is reversed.
    pub fn generated(text: &str) -> Result<Self, CrystalError> {
        let mut is_magnetic = false;
        let mut generators = Vec::new();
        for own in text.split([';', '\n']).filter(|own| !own.trim().is_empty()) {
            let Some((read, tells_time)) = Operation::parse(own) else {
                return refuse(format!(
                    "“{}” is no operation such as -x,y+1/2,-z or, with time reversal and a fourth \
                     coordinate, x1,-x2,x3,x4+1/2,-1",
                    own.trim()
                ));
            };
            is_magnetic |= tells_time;
            generators.push(read);
        }
        let Some(size) = generators.first().map(|own| own.shift.len()) else {
            return refuse("a group needs an operation");
        };
        if generators.iter().any(|own| own.shift.len() != size) {
            return refuse("the operations have different numbers of coordinates");
        }
        let one = Operation {
            linear: (0..size)
                .map(|i| (0..size).map(|j| i32::from(i == j)).collect())
                .collect(),
            shift: vec![0.0; size],
            reverses_time: false,
        };
        let mut known = BTreeSet::from([one.key()]);
        let mut all = vec![one];
        let mut next = 0;
        while next < all.len() {
            for own in &generators {
                let made = own.after(&all[next]);
                if known.insert(made.key()) {
                    all.push(made);
                }
            }
            if all.len() > MOST {
                return refuse("the operations make no group");
            }
            next += 1;
        }
        Ok(Self { all, is_magnetic })
    }

    pub fn size(&self) -> usize {
        self.all.len()
    }

    /// The number of what comes of each after each other one; the identity is the first.
    pub(crate) fn products(&self) -> Vec<Vec<usize>> {
        let keys = self.all.iter().map(Operation::key).zip(0..);
        let place: HashMap<_, usize> = keys.collect();
        let row = |own: &Operation| {
            let made = self.all.iter().map(|first| place[&own.after(first).key()]);
            made.collect()
        };
        self.all.iter().map(row).collect()
    }

    /// `x,-y+1/2,z,-1`, with four and more coordinates `x1,-x2+1/2,x3,x4,1`.
    pub fn text(&self, number: usize) -> String {
        let own = &self.all[number];
        let size = own.shift.len();
        let name = |j: usize| match size {
            3 => LETTERS[j].to_string(),
            _ => format!("x{}", j + 1),
        };
        let mut text = String::new();
        for (row, shift) in own.linear.iter().zip(&own.shift) {
            let start = text.len();
            for (j, v) in row.iter().enumerate().filter(|own| *own.1 != 0) {
                match *v {
                    v if v < 0 => text.push('-'),
                    _ if text.len() > start => text.push('+'),
                    _ => {}
                }
                if v.abs() != 1 {
                    text += &v.abs().to_string();
                }
                text += &name(j);
            }
            if *shift > 0.0 {
                text += &format!("+{}", crate::crystal::input::fraction(*shift));
            }
            text.push(',');
        }
        text + if own.reverses_time { "-1" } else { "1" }
    }

    /// What the operation makes of a domain.
    pub(crate) fn relation(&self, number: usize) -> Relation {
        let own = &self.all[number];
        let turn = |sign: i32| {
            let entry = |i: usize, j: usize| if i == j { sign } else { 0 };
            (own.linear.iter().enumerate())
                .all(|(i, row)| (row.iter().enumerate()).all(|(j, v)| *v == entry(i, j)))
        };
        let still = own.shift.iter().all(|v| *v == 0.0);
        match (turn(1), turn(-1)) {
            (true, _) if still && !own.reverses_time => Relation::Same,
            (true, _) if still => Relation::TimeReversal,
            (true, _) => Relation::Antiphase,
            (_, true) => Relation::Inversion,
            _ => Relation::Orientation,
        }
    }

    /// Less for an operation that is easier to picture.
    pub(crate) fn effort(&self, number: usize) -> (bool, usize, i32) {
        let own = &self.all[number];
        let moved = own.shift.iter().filter(|v| **v != 0.0).count();
        let rotation = own.rotation();
        let trace: i32 = (0..3).map(|i| rotation[i][i]).sum();
        (own.reverses_time, moved, -trace)
    }

    /// 1 to 4: without time reversal, with it alone, with a turn only, with a translation.
    pub fn kind(&self, members: &[usize]) -> u8 {
        let mut kind = 1;
        for own in members.iter().filter(|own| self.all[**own].reverses_time) {
            match self.relation(*own) {
                Relation::TimeReversal => return 2,
                Relation::Antiphase => kind = 4,
                _ => kind = kind.max(3),
            }
        }
        kind
    }

    /// The part in the crystal of each operation.
    pub fn turns(&self) -> impl Iterator<Item = (Rotation, Vector, bool)> {
        self.all.iter().map(|own| {
            let shift = std::array::from_fn(|i| own.shift[i]);
            (own.rotation(), shift, own.reverses_time)
        })
    }

    /// Waves that the coordinates beyond the third belong to.
    pub fn waves(&self) -> usize {
        self.all[0].shift.len() - 3
    }

    /// With the inversion.
    pub fn laue(&self) -> BTreeSet<Rotation> {
        with_inversion(self.rotations())
    }

    pub fn rotations(&self) -> BTreeSet<Rotation> {
        self.all.iter().map(Operation::rotation).collect()
    }

    /// Whether every operation brings the waves onto themselves as it says.
    pub fn check(&self, waves: &[Vector], tolerance: f64) -> Result<(), CrystalError> {
        if waves.len() != self.waves() {
            return refuse(format!(
                "the operations have {} coordinates and so need {} waves, not {}",
                3 + self.waves(),
                self.waves(),
                waves.len()
            ));
        }
        for own in &self.all {
            let turn = transposed(&real(&own.rotation()));
            for (n, wave) in waves.iter().enumerate() {
                let row = &own.linear[3 + n];
                let off = (times(&turn, *wave).into_iter().enumerate()).any(|(i, q)| {
                    let phases = waves
                        .iter()
                        .zip(&row[3..])
                        .map(|(k, e)| f64::from(*e) * k[i]);
                    (q - phases.sum::<f64>() - f64::from(row[i])).abs() > tolerance
                });
                if off {
                    return refuse(format!(
                        "an operation of the group does not take the wave {} {} {} to where its \
                         last coordinates say",
                        wave[0], wave[1], wave[2]
                    ));
                }
            }
        }
        Ok(())
    }

    /// These orders of the waves with all that the operations make of them, one of each and its
    /// opposite.
    pub fn harmonics(&self, asked: &[Vec<i32>]) -> Vec<Vec<i32>> {
        let mut found: Vec<Vec<i32>> = Vec::new();
        for own in asked {
            let mut indices = vec![0; 3];
            indices.extend(own);
            for one in &self.all {
                let made = one.turned(&indices)[3..].to_vec();
                let opposite: Vec<i32> = made.iter().map(|m| -m).collect();
                if !found.contains(&made) && !found.contains(&opposite) {
                    found.push(made);
                }
            }
        }
        found
    }

    /// What acts on indices, each once: the rotation and for each harmonic n₁, −n₁, n₂, … the
    /// number of the harmonic it becomes and what is added to h k l.
    pub fn images(
        &self,
        harmonics: &[Vec<i32>],
        inversion: bool,
    ) -> Vec<(Rotation, Vec<(i32, Hkl)>)> {
        let number = |own: &[i32]| -> i32 {
            let at = |sign: i32| {
                let is = |one: &Vec<i32>| one.iter().zip(own).all(|(a, b)| *a == sign * b);
                harmonics.iter().position(is).map(|n| sign * (n as i32 + 1))
            };
            at(1).or(at(-1)).expect("the harmonics are closed")
        };
        let mut found = BTreeMap::new();
        for own in &self.all {
            for sign in if inversion { &[1, -1][..] } else { &[1] } {
                let images = harmonics.iter().flat_map(|m| {
                    [*sign, -sign].map(|sign| {
                        let mut indices = vec![0; 3];
                        indices.extend(m.iter().map(|m| sign * m));
                        let made = own.turned(&indices);
                        (number(&made[3..]), [made[0], made[1], made[2]])
                    })
                });
                let rotation = own.rotation().map(|row| row.map(|v| sign * v));
                let images: Vec<(i32, Hkl)> = images.collect();
                found.insert((rotation, images), ());
            }
        }
        found.into_keys().collect()
    }

    /// Nothing for a reflection that the group forbids. The operations that leave the indices
    /// keep of the density and of the moment across the scattering vector what they do not cancel.
    pub fn nature(&self, hkl: Hkl, orders: &[i32]) -> Option<Nature> {
        let mut indices = hkl.to_vec();
        indices.extend(orders);
        let [mut nuclear, mut magnetic, mut count] = [0.0; 3];
        for own in self
            .all
            .iter()
            .filter(|own| own.turned(&indices) == indices)
        {
            let turn = indices.iter().zip(&own.shift);
            let turn: f64 = turn.map(|(h, t)| f64::from(*h) * t).sum();
            let phase = if whole(turn) { 1.0 } else { (TAU * turn).cos() };
            let rotation = own.rotation();
            let trace: i32 = (0..3).map(|i| rotation[i][i]).sum();
            let time = if own.reverses_time { -1.0 } else { 1.0 };
            nuclear += phase;
            // Along the scattering vector it is 1 of the trace.
            magnetic += time * determinant(&real(&rotation)) * f64::from(trace - 1) * phase;
            count += 1.0;
        }
        let has = |sum: f64| sum / count > 0.01;
        match (has(nuclear), self.is_magnetic && has(magnetic)) {
            (true, true) => Some(Nature::Both),
            (true, false) => Some(Nature::Nuclear),
            (false, true) => Some(Nature::Magnetic),
            (false, false) => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn group(text: &str) -> Operations {
        Operations::generated(text).unwrap()
    }

    #[test]
    fn x_and_x1_may_stand_together() {
        let one = group("-x1,x2+1/2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1");
        for text in [
            "-x,y+1/2,-z,-x4,1; x,y,z,x4+1/2,-1",
            "-x,y+1/2,-z,-t,1; x,y,z,t+1/2,-1",
        ] {
            assert_eq!(group(text).all, one.all);
        }
    }

    #[test]
    fn an_antitranslation_parts_the_two_kinds() {
        // C_c, a cell doubled along c: moments from l odd alone, nuclei from l even.
        let own = group("x,-y,z,-1; x+1/2,y+1/2,z,1; x,y,z+1/2,-1");
        assert_eq!(own.all.len(), 8);
        assert_eq!(own.nature([1, 1, 2], &[]), Some(Nature::Nuclear));
        assert_eq!(own.nature([1, 1, 1], &[]), Some(Nature::Magnetic));
        assert_eq!(own.nature([2, 0, 1], &[]), Some(Nature::Magnetic));
        assert_eq!(own.nature([1, 0, 1], &[]), None);
    }

    #[test]
    fn moments_along_the_axis_leave_the_axis_dark() {
        // The sum over four atoms has moments along z only.
        let own = group("-y,x,z,1");
        assert_eq!(own.nature([0, 0, 1], &[]), Some(Nature::Nuclear));
        assert_eq!(own.nature([1, 0, 0], &[]), Some(Nature::Both));
        assert_eq!(
            group("-y,x,z,-1").nature([0, 0, 1], &[]),
            Some(Nature::Nuclear)
        );
        // A screw axis with moments across: 0 0 l of odd l is of the moments alone.
        let own = group("-x,-y,z+1/2,1");
        assert_eq!(own.nature([0, 0, 1], &[]), Some(Nature::Magnetic));
        assert_eq!(own.nature([0, 0, 2], &[]), Some(Nature::Nuclear));
    }

    #[test]
    fn a_grey_group_has_no_moments_in_main_reflections() {
        let own = group("x,y,z,t+1/2,-1");
        assert_eq!(own.nature([1, 2, 3], &[0]), Some(Nature::Nuclear));
        assert_eq!(own.nature([1, 2, 3], &[1]), Some(Nature::Magnetic));
        assert_eq!(own.nature([1, 2, 3], &[2]), Some(Nature::Nuclear));
    }

    #[test]
    fn a_wave_has_to_go_where_its_coordinate_says() {
        let own = group("-x1,-x2,x3,x4+1/2; -x1,-x2,-x3,-x4");
        assert!(own.check(&[[0.0, 0.0, 0.31]], 1.0e-3).is_ok());
        assert!(own.check(&[[0.31, 0.0, 0.0]], 1.0e-3).is_err());
        // The wave (1/2, 0, γ) turned about c is itself less a*.
        let own = group("-x,-y,z,t-x; x,y,z,t");
        assert!(own.check(&[[0.5, 0.0, 0.31]], 1.0e-3).is_ok());
        assert_eq!(
            own.images(&[vec![1]], false),
            [
                (
                    [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
                    vec![(1, [-1, 0, 0]), (-1, [1, 0, 0])]
                ),
                (
                    [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                    vec![(1, [0; 3]), (-1, [0; 3])]
                ),
            ]
        );
        // Two waves of a tetragonal crystal.
        let own = group("-y,x,z,-u,t");
        assert!(
            own.check(&[[0.2, 0.0, 0.0], [0.0, 0.2, 0.0]], 1.0e-3)
                .is_ok()
        );
        assert_eq!(
            own.harmonics(&[vec![1, 0], vec![1, 1]]),
            [[1, 0], [0, -1], [1, 1], [1, -1]]
        );
    }

    #[test]
    fn what_is_no_operation_is_refused() {
        for text in [
            "",
            "x,y",
            "x,y,z+t,t",
            "x,y,z,2t",
            "x/2,y,z",
            "x,y,z,1; x,y,z,t,1",
            "x,x,z",
        ] {
            assert!(Operations::generated(text).is_err(), "{text}");
        }
    }
}
