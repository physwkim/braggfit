//! The quadratic form Q = 1/d² = h²A + k²B + l²C + klD + hlE + hkF of a lattice.

use std::ops::RangeInclusive;

use serde::{Deserialize, Serialize};

pub type Hkl = [i32; 3];

/// From the most to the least symmetric. Trigonal lattices are hexagonal ones or, with centring R
/// in hexagonal axes, rhombohedral.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum System {
    Cubic,
    Hexagonal,
    Trigonal,
    Tetragonal,
    Orthorhombic,
    Monoclinic,
    Triclinic,
}

impl System {
    pub const ALL: [Self; 7] = [
        Self::Cubic,
        Self::Hexagonal,
        Self::Trigonal,
        Self::Tetragonal,
        Self::Orthorhombic,
        Self::Monoclinic,
        Self::Triclinic,
    ];

    /// How many constants the form has.
    pub fn size(self) -> usize {
        match self {
            Self::Cubic => 1,
            Self::Hexagonal | Self::Trigonal | Self::Tetragonal => 2,
            Self::Orthorhombic => 3,
            Self::Monoclinic => 4,
            Self::Triclinic => 6,
        }
    }

    /// Of a general reflection.
    pub fn multiplicity(self) -> f64 {
        match self {
            Self::Cubic => 48.0,
            Self::Hexagonal => 24.0,
            Self::Trigonal => 12.0,
            Self::Tetragonal => 16.0,
            Self::Orthorhombic => 8.0,
            Self::Monoclinic => 4.0,
            Self::Triclinic => 2.0,
        }
    }

    /// The least share of the places that is taken to be seen where the lines are densest. The
    /// higher systems have more absences and more places that fall together.
    pub(crate) fn seen(self) -> f64 {
        match self {
            Self::Triclinic | Self::Monoclinic => 0.4,
            Self::Orthorhombic => 0.33,
            _ => 0.2,
        }
    }

    /// By how much a lattice may be centred.
    pub(crate) fn centred(self) -> f64 {
        match self {
            Self::Cubic | Self::Orthorhombic => 4.0,
            Self::Trigonal => 3.0,
            Self::Tetragonal | Self::Monoclinic => 2.0,
            Self::Hexagonal | Self::Triclinic => 1.0,
        }
    }

    pub fn lattices(self) -> &'static [Lattice] {
        use Lattice::{A, B, C, F, I, P, R};
        match self {
            Self::Cubic => &[P, I, F],
            Self::Hexagonal | Self::Triclinic => &[P],
            Self::Trigonal => &[R],
            Self::Tetragonal => &[P, I],
            Self::Orthorhombic => &[P, A, B, C, I, F],
            Self::Monoclinic => &[P, A, C, I],
        }
    }

    /// What the constants of the form are multiplied with for a reflection.
    pub fn row(self, [h, k, l]: Hkl) -> [f64; 6] {
        let [h, k, l] = [h, k, l].map(f64::from);
        match self {
            Self::Cubic => [h * h + k * k + l * l, 0.0, 0.0, 0.0, 0.0, 0.0],
            Self::Hexagonal | Self::Trigonal => [h * h + h * k + k * k, l * l, 0.0, 0.0, 0.0, 0.0],
            Self::Tetragonal => [h * h + k * k, l * l, 0.0, 0.0, 0.0, 0.0],
            Self::Orthorhombic => [h * h, k * k, l * l, 0.0, 0.0, 0.0],
            Self::Monoclinic => [h * h, k * k, l * l, h * l, 0.0, 0.0],
            Self::Triclinic => [h * h, k * k, l * l, k * l, h * l, h * k],
        }
    }

    /// All six constants of the form.
    pub fn full(self, form: &[f64]) -> [f64; 6] {
        match (self, form) {
            (Self::Cubic, &[a, ..]) => [a, a, a, 0.0, 0.0, 0.0],
            (Self::Hexagonal | Self::Trigonal, &[a, c, ..]) => [a, a, c, 0.0, 0.0, a],
            (Self::Tetragonal, &[a, c, ..]) => [a, a, c, 0.0, 0.0, 0.0],
            (Self::Orthorhombic, &[a, b, c, ..]) => [a, b, c, 0.0, 0.0, 0.0],
            (Self::Monoclinic, &[a, b, c, e, ..]) => [a, b, c, 0.0, e, 0.0],
            (Self::Triclinic, &[a, b, c, d, e, f]) => [a, b, c, d, e, f],
            _ => [f64::NAN; 6],
        }
    }

    /// The constants that the system leaves, of all six.
    pub fn own(self, full: &[f64; 6]) -> [f64; 6] {
        let [a, b, c, d, e, f] = *full;
        match self {
            Self::Cubic => [(a + b + c) / 3.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            Self::Hexagonal | Self::Trigonal | Self::Tetragonal => {
                [0.5 * (a + b), c, 0.0, 0.0, 0.0, 0.0]
            }
            Self::Orthorhombic => [a, b, c, 0.0, 0.0, 0.0],
            Self::Monoclinic => [a, b, c, e, 0.0, 0.0],
            Self::Triclinic => [a, b, c, d, e, f],
        }
    }

    /// Whether `hkl` stands for all the reflections that the system makes equal to it.
    fn stands([h, k, l]: Hkl, system: Self) -> bool {
        match system {
            Self::Cubic => h >= k && k >= l && l >= 0,
            Self::Hexagonal | Self::Tetragonal => h >= k && k >= 0 && l >= 0,
            Self::Trigonal => h >= k && k >= 0 && l >= 0,
            Self::Orthorhombic => h >= 0 && k >= 0 && l >= 0,
            Self::Monoclinic => k >= 0 && (h > 0 || h == 0 && l >= 0),
            Self::Triclinic => h > 0 || h == 0 && (k > 0 || k == 0 && l > 0),
        }
    }

    /// The indices that the centring allows of those with the same Q.
    pub fn named(self, [h, k, l]: Hkl) -> Hkl {
        match self {
            Self::Trigonal if (k - h + l).rem_euclid(3) != 0 => [k, h, l],
            _ => [h, k, l],
        }
    }

    /// The k that stand for a kind of reflection with this h, up to `most`.
    fn ks(self, h: i32, most: i32) -> RangeInclusive<i32> {
        match self {
            Self::Triclinic => -most..=most,
            _ if self.size() <= 2 => 0..=most.min(h),
            _ => 0..=most,
        }
    }

    /// The l that stand for a kind of reflection with this k, up to `most`.
    fn ls(self, k: i32, most: i32) -> RangeInclusive<i32> {
        match self {
            Self::Cubic => 0..=most.min(k),
            Self::Monoclinic | Self::Triclinic => -most..=most,
            _ => 0..=most,
        }
    }

    /// One reflection of each kind, up to these indices.
    pub fn reflections(self, most: Hkl) -> Vec<Hkl> {
        let mut all = Vec::new();
        for h in 0..=most[0] {
            for k in self.ks(h, most[1]) {
                for l in self.ls(k, most[2]) {
                    let hkl = [h, k, l];
                    if hkl != [0; 3] && Self::stands(hkl, self) {
                        all.push(hkl);
                    }
                }
            }
        }
        all
    }

    /// One reflection of each kind with its Q, as far as `most`; None for more than can be told
    /// apart.
    pub fn within(self, form: &[f64; 6], most: f64) -> Option<Vec<(f64, Hkl)>> {
        let reach = reach(*form, most)?;
        let size = reach.iter().map(|h| *h as f64 + 1.0).product::<f64>();
        if size > 60_000.0 {
            return None;
        }
        let mut all = Vec::new();
        for h in 0..=reach[0] {
            for k in self.ks(h, reach[1]) {
                // Between the roots of Q(l) = most.
                let middle = -0.5 * (form[3] * f64::from(k) + form[4] * f64::from(h)) / form[2];
                let base = at(&Self::Triclinic.row([h, k, 0]), form) - form[2] * middle * middle;
                let half = ((most - base) / form[2]).max(0.0).sqrt() + 1.0e-6;
                let ls = self.ls(k, reach[2]);
                let from = (*ls.start()).max((middle - half).ceil() as i32);
                for l in from..=(*ls.end()).min((middle + half).floor() as i32) {
                    let hkl = [h, k, l];
                    let q = at(&Self::Triclinic.row(hkl), form);
                    if q <= most && hkl != [0; 3] && Self::stands(hkl, self) {
                        all.push((q, hkl));
                    }
                }
            }
        }
        Some(all)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Lattice {
    P,
    A,
    B,
    C,
    I,
    F,
    R,
}

impl Lattice {
    pub const ALL: [Self; 7] = [
        Self::P,
        Self::A,
        Self::B,
        Self::C,
        Self::I,
        Self::F,
        Self::R,
    ];

    pub fn letter(self) -> char {
        match self {
            Self::P => 'P',
            Self::A => 'A',
            Self::B => 'B',
            Self::C => 'C',
            Self::I => 'I',
            Self::F => 'F',
            Self::R => 'R',
        }
    }

    /// Lattice points in a cell.
    pub fn points(self) -> f64 {
        match self {
            Self::P => 1.0,
            Self::A | Self::B | Self::C | Self::I => 2.0,
            Self::R => 3.0,
            Self::F => 4.0,
        }
    }

    pub fn allows(self, [h, k, l]: Hkl) -> bool {
        let even = |n: i32| n.rem_euclid(2) == 0;
        match self {
            Self::P => true,
            Self::A => even(k + l),
            Self::B => even(h + l),
            Self::C => even(h + k),
            Self::I => even(h + k + l),
            Self::F => even(h + k) && even(k + l),
            Self::R => {
                // Either sign of l has the same Q.
                (k - h + l).rem_euclid(3) == 0 || (k - h - l).rem_euclid(3) == 0
            }
        }
    }

    /// The vectors of a primitive cell in the axes of the centred one.
    pub fn primitive(self) -> [[f64; 3]; 3] {
        const T: f64 = 1.0 / 3.0;
        match self {
            Self::P => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            Self::A => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.5, 0.5]],
            Self::B => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.0, 0.5]],
            Self::C => [[1.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.0, 1.0]],
            Self::I => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.5, 0.5]],
            Self::F => [[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]],
            Self::R => [[2.0 * T, T, T], [-T, T, T], [-T, -2.0 * T, T]],
        }
    }
}

/// `metric`, as [G11, G22, G33, G23, G13, G12], of the other of the two spaces.
fn other(metric: [f64; 6]) -> Option<([f64; 6], f64)> {
    let [a, b, c, d, e, f] = metric;
    let det = a * b * c + 2.0 * d * e * f - a * d * d - b * e * e - c * f * f;
    if !(det > 0.0 && det.is_finite() && a > 0.0 && b > 0.0 && a * b > f * f) {
        return None;
    }
    let inverse = [
        b * c - d * d,
        a * c - e * e,
        a * b - f * f,
        e * f - a * d,
        d * f - b * e,
        d * e - c * f,
    ];
    Some((inverse.map(|v| v / det), det))
}

fn metric([a, b, c, d, e, f]: [f64; 6]) -> [f64; 6] {
    [a, b, c, 0.5 * d, 0.5 * e, 0.5 * f]
}

/// Edges and angles of the cell of a form; `None` if it has none.
pub fn cell(form: [f64; 6]) -> Option<[f64; 6]> {
    let (direct, _) = other(metric(form))?;
    let [a, b, c] = [direct[0], direct[1], direct[2]].map(f64::sqrt);
    let angle = |cosine: f64| cosine.clamp(-1.0, 1.0).acos().to_degrees();
    Some([
        a,
        b,
        c,
        angle(direct[3] / (b * c)),
        angle(direct[4] / (a * c)),
        angle(direct[5] / (a * b)),
    ])
}

pub fn direct([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [f64; 6] {
    // Exact for right angles, where the cosine of a rounded π/2 is not.
    let cosine = |angle: f64| match angle {
        90.0 => 0.0,
        _ => angle.to_radians().cos(),
    };
    [
        a * a,
        b * b,
        c * c,
        b * c * cosine(alpha),
        a * c * cosine(beta),
        a * b * cosine(gamma),
    ]
}

/// The form of a cell; `None` if there is no such cell.
pub fn inverse(cell: [f64; 6]) -> Option<[f64; 6]> {
    let ([a, b, c, d, e, f], _) = other(direct(cell))?;
    Some([a, b, c, 2.0 * d, 2.0 * e, 2.0 * f])
}

/// Å³; 0 of what is no form.
pub fn volume(form: [f64; 6]) -> f64 {
    other(metric(form)).map_or(0.0, |(_, det)| det.sqrt().recip())
}

/// The largest indices with a Q up to `most`.
pub fn reach(form: [f64; 6], most: f64) -> Option<Hkl> {
    let (direct, _) = other(metric(form))?;
    let reach = [direct[0], direct[1], direct[2]].map(|g| (g * most).sqrt().floor());
    // No powder pattern can tell the lines of a longer cell apart.
    (reach.iter().all(|h| *h < 100.0)).then(|| reach.map(|h| h as i32))
}

#[inline]
pub fn at(row: &[f64; 6], form: &[f64; 6]) -> f64 {
    let mut sum = 0.0;
    for i in 0..6 {
        sum += row[i] * form[i];
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cell_comes_back_from_its_form() {
        for own in [
            [5.0, 6.0, 7.0, 80.0, 95.0, 110.0],
            [5.0, 5.0, 9.0, 90.0, 90.0, 120.0],
        ] {
            let form = inverse(own).unwrap();
            for (a, b) in cell(form).unwrap().iter().zip(own) {
                assert!((a - b).abs() < 1.0e-9);
            }
        }
        assert_eq!(inverse([5.0, 5.0, 5.0, 60.0, 60.0, 130.0]), None);
    }

    #[test]
    fn the_centred_reflections_are_those_of_the_primitive_cell() {
        for lattice in [
            Lattice::A,
            Lattice::B,
            Lattice::C,
            Lattice::I,
            Lattice::F,
            Lattice::R,
        ] {
            for hkl in System::Triclinic.reflections([3, 3, 3]) {
                let whole = lattice.primitive().iter().all(|v| {
                    let phase: f64 = v.iter().zip(hkl).map(|(x, h)| x * f64::from(h)).sum();
                    (phase - phase.round()).abs() < 1.0e-9
                });
                let either = whole
                    || lattice == Lattice::R && {
                        let [h, k, l] = hkl;
                        (k - h - l).rem_euclid(3) == 0
                    };
                assert_eq!(lattice.allows(hkl), either, "{lattice:?} {hkl:?}");
            }
        }
    }

    #[test]
    fn the_short_ways_skip_no_kind_of_reflection() {
        let form = |system| match system {
            System::Cubic => System::Cubic.full(&[0.02, 0.0, 0.0, 0.0, 0.0, 0.0]),
            System::Triclinic => [0.02, 0.013, 0.03, 0.011, -0.009, 0.004],
            _ => system.full(&[0.02, 0.013, 0.03, -0.017, 0.0, 0.0]),
        };
        for system in System::ALL {
            let mut every = Vec::new();
            for h in -9..=9 {
                for k in -9..=9 {
                    for l in -9..=9 {
                        let hkl = [h, k, l];
                        if hkl != [0; 3] && System::stands(hkl, system) {
                            every.push(hkl);
                        }
                    }
                }
            }
            assert_eq!(system.reflections([9; 3]), every, "{system:?}");
            let form = form(system);
            let q = |hkl: &Hkl| at(&System::Triclinic.row(*hkl), &form);
            every.retain(|hkl| q(hkl) <= 0.5);
            let near: Vec<Hkl> = (system.within(&form, 0.5).unwrap().iter())
                .map(|(_, hkl)| *hkl)
                .collect();
            assert!(every.len() > 5, "{system:?}");
            assert_eq!(near, every, "{system:?}");
        }
    }
}
