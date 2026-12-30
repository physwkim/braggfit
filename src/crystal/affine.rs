//! Maps x' = A x + t written with letters, and what a symmetry operation is geometrically.

use phasesmith_crystallography::SymmetryOperation;

use crate::crystal::input::fraction;
use crate::crystal::lattice::{
    Matrix, Rotation, Vector, determinant, inverse, product, real, times,
};

pub const TINY: f64 = 1.0e-6;
const ONE: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Affine {
    pub linear: Matrix,
    pub shift: Vector,
}

impl Affine {
    pub const IDENTITY: Self = Self {
        linear: ONE,
        shift: [0.0; 3],
    };

    pub fn of(own: &SymmetryOperation) -> Self {
        Self {
            linear: real(&own.rotation()),
            shift: own.translation().map(|t| t.as_f64()),
        }
    }

    pub fn at(&self, x: Vector) -> Vector {
        let turned = times(&self.linear, x);
        std::array::from_fn(|i| turned[i] + self.shift[i])
    }

    /// First the other, then this.
    pub fn after(&self, first: &Self) -> Self {
        Self {
            linear: product(&self.linear, &first.linear),
            shift: self.at(first.shift),
        }
    }

    pub fn inverse(&self) -> Self {
        let linear = inverse(&self.linear);
        Self {
            linear,
            shift: times(&linear, self.shift).map(|v| -v),
        }
    }

    /// `x,2y+1/2,-z/3`
    pub fn text(&self) -> String {
        let row = |i: usize| expression(&self.linear[i], self.shift[i], &["x", "y", "z"]);
        [0, 1, 2].map(row).join(",")
    }

    /// The new axes in the old ones and the new origin: `a,-c,b;1/2,0,0`.
    pub fn axes_text(&self) -> String {
        let column = |j: usize| {
            let column = [0, 1, 2].map(|i| self.linear[i][j]);
            expression(&column, 0.0, &["a", "b", "c"])
        };
        let axes = [0, 1, 2].map(column).join(",");
        format!("{axes};{}", self.shift.map(fraction).join(","))
    }

    /// As [`Affine::axes_text`] writes it; the origin may be left out.
    pub fn from_axes(text: &str) -> Result<Self, String> {
        let refuse = || format!("“{text}” are no axes and origin such as a,-c,b;1/2,0,0");
        let (axes, origin) = text.split_once(';').unwrap_or((text, "0,0,0"));
        let axes = terms(axes, ['a', 'b', 'c']).ok_or_else(refuse)?;
        if axes.iter().any(|own| own.1 != 0.0) {
            return Err(refuse());
        }
        let linear: Matrix = std::array::from_fn(|i| std::array::from_fn(|j| axes[j].0[i]));
        if determinant(&linear).abs() < TINY {
            return Err(refuse());
        }
        Ok(Self {
            linear,
            shift: crate::crystal::input::vector(origin)?,
        })
    }

    /// From `x,2x+1/2,-z/3`.
    pub fn from_text(text: &str) -> Option<Self> {
        let rows = terms(text, ['x', 'y', 'z'])?;
        Some(Self {
            linear: rows.map(|own| own.0),
            shift: rows.map(|own| own.1),
        })
    }

    /// Whether both give the same place in a cell for every x.
    pub fn same_place(&self, other: &Self) -> bool {
        let linear = self.linear.iter().flatten();
        let same = (linear.zip(other.linear.iter().flatten())).all(|(a, b)| (a - b).abs() < TINY);
        same && (self.shift.iter().zip(other.shift)).all(|(a, b)| whole(a - b))
    }
}

pub fn whole(v: f64) -> bool {
    (v - v.round()).abs() < 1.0e-5
}

/// Into 0 ≤ v < 1, where a value that is 1 but for rounding is 0.
pub fn within(v: f64) -> f64 {
    let own = v.rem_euclid(1.0);
    if whole(own) { 0.0 } else { own }
}

/// Three sums such as `2x-y/3+1/2`.
fn terms(text: &str, letters: [char; 3]) -> Option<[([f64; 3], f64); 3]> {
    sums(text, letters)?.try_into().ok()
}

/// Of each part between commas the factors of the letters and the rest.
pub fn sums<const N: usize>(text: &str, letters: [char; N]) -> Option<Vec<([f64; N], f64)>> {
    let compact: String = text.to_lowercase().split_whitespace().collect();
    compact
        .split(',')
        .map(|own| {
            let signed = own.replace('-', "+-");
            let mut factors = [0.0; N];
            let mut rest = 0.0;
            for term in signed.strip_prefix('+').unwrap_or(&signed).split('+') {
                let bare = term.replace(letters, "");
                let bare = match bare.as_str() {
                    "" => "1".to_owned(),
                    "-" => "-1".to_owned(),
                    own if own.starts_with('/') => format!("1{own}"),
                    own if own.starts_with("-/") => own.replacen('-', "-1", 1),
                    own => own.to_owned(),
                };
                match term.find(letters) {
                    Some(at) => {
                        let which = letters
                            .iter()
                            .position(|own| term[at..].starts_with(*own))?;
                        factors[which] += crate::crystal::input::number(&bare)?;
                    }
                    None if term.is_empty() => return None,
                    None => rest += crate::crystal::input::number(&bare)?,
                }
            }
            Some((factors, rest))
        })
        .collect()
}

/// `2x-y/3+1/2`
pub fn expression(factors: &[f64], rest: f64, letters: &[&str]) -> String {
    let mut text = String::new();
    for (factor, letter) in factors.iter().zip(letters) {
        if factor.abs() < TINY {
            continue;
        }
        let sign = match (*factor < 0.0, text.is_empty()) {
            (true, _) => "-",
            (false, true) => "",
            (false, false) => "+",
        };
        let size = fraction(factor.abs());
        let own = match size.split_once('/') {
            _ if size == "1" => (*letter).to_owned(),
            Some(("1", below)) => format!("{letter}/{below}"),
            Some((above, below)) => format!("{above}{letter}/{below}"),
            None => format!("{size}{letter}"),
        };
        text.push_str(sign);
        text.push_str(&own);
    }
    if text.is_empty() {
        return fraction(if rest.abs() < TINY { 0.0 } else { rest });
    }
    if rest.abs() >= TINY {
        text.push(if rest < 0.0 { '-' } else { '+' });
        text.push_str(&fraction(rest.abs()));
    }
    text
}

/// What the points `projector` u + `shift` have in common: each coordinate by the first ones that
/// are free.
pub fn relations<const N: usize>(
    projector: &[[f64; N]; N],
    shift: &[f64; N],
) -> [([f64; N], f64); N] {
    let rows: Vec<Vec<f64>> = projector.iter().map(|row| row.to_vec()).collect();
    let made = related(&rows);
    std::array::from_fn(|i| {
        let by: [f64; N] = std::array::from_fn(|k| made[i][k]);
        let rest = shift[i] - (0..N).map(|k| by[k] * shift[k]).sum::<f64>();
        (by, rest)
    })
}

/// Each coordinate of the vectors `projector` u by the first ones that are free.
pub fn related(projector: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let size = projector.len();
    // A combination of rows, the place of its largest element, and the coordinates it is made of.
    let mut free: Vec<(Vec<f64>, usize, Vec<f64>)> = Vec::new();
    let row = |(i, own): (usize, &Vec<f64>)| {
        let mut left = own.clone();
        let mut made = vec![0.0; size];
        for (row, lead, of) in &free {
            let factor = left[*lead] / row[*lead];
            for k in 0..size {
                left[k] -= factor * row[k];
                made[k] += factor * of[k];
            }
        }
        let lead = (0..size).max_by(|a, b| left[*a].abs().total_cmp(&left[*b].abs()));
        let lead = lead.unwrap_or(0);
        if left[lead].abs() > TINY {
            let mut of: Vec<f64> = made.iter().map(|v| -v).collect();
            of[i] += 1.0;
            free.push((left, lead, of));
            made = vec![0.0; size];
            made[i] = 1.0;
        }
        made
    };
    projector.iter().enumerate().map(row).collect()
}

/// The points that all the maps of a finite group leave where they are: the mean of the maps takes
/// any point to one of them.
pub fn mean(maps: &[Affine]) -> Affine {
    let count = maps.len() as f64;
    let sum = |own: &dyn Fn(&Affine) -> f64| maps.iter().map(own).sum::<f64>() / count;
    Affine {
        linear: std::array::from_fn(|i| std::array::from_fn(|j| sum(&|own| own.linear[i][j]))),
        shift: std::array::from_fn(|i| sum(&|own| own.shift[i])),
    }
}

/// `x,x+1/4,0`
pub fn place(fixed: &Affine) -> String {
    let own = relations(&fixed.linear, &fixed.shift);
    let own = own.map(|(factors, rest)| expression(&factors, rest, &["x", "y", "z"]));
    own.join(",")
}

fn powers(own: &Affine) -> Vec<Affine> {
    let mut all = vec![Affine::IDENTITY];
    loop {
        let next = own.after(&all[all.len() - 1]);
        let off = next.linear.iter().flatten().zip(ONE.iter().flatten());
        if off.fold(0.0, |most: f64, (a, b)| most.max((a - b).abs())) < TINY {
            return all;
        }
        all.push(next);
    }
}

/// The lowest whole numbers along a direction; the last that is not zero is positive.
fn direction(v: Vector) -> [i32; 3] {
    let largest = v.iter().fold(0.0_f64, |most, own| most.max(own.abs()));
    for n in 1..=12 {
        let own = v.map(|own| own / largest * f64::from(n));
        if own.iter().all(|own| whole(*own)) {
            let own = own.map(|own| own.round() as i32);
            let last = own.iter().rev().find(|own| **own != 0);
            let sign = last.map_or(1, |own| own.signum());
            return own.map(|own| own * sign);
        }
    }
    [0; 3]
}

/// Of a rotation by its matrix alone: 1, 2, 3, 4, 6, -1, m, -3, -4 or -6.
pub fn kind(rotation: &Rotation) -> &'static str {
    let own = real(rotation);
    let proper = determinant(&own) > 0.0;
    let trace = rotation[0][0] + rotation[1][1] + rotation[2][2];
    match (proper, if proper { trace } else { -trace }) {
        (true, 3) => "1",
        (true, -1) => "2",
        (true, 0) => "3",
        (true, 1) => "4",
        (true, _) => "6",
        (false, 3) => "-1",
        (false, -1) => "m",
        (false, 0) => "-3",
        (false, 1) => "-4",
        (false, _) => "-6",
    }
}

/// The element of an operation and where it is, in the manner of the International Tables:
/// `2 (0,0,1/2) 1/4,0,z`, `c x,1/4,z`, `-4+ 0,0,z; 0,0,0`.
pub fn element(own: &SymmetryOperation) -> String {
    let rotation = own.rotation();
    let map = Affine::of(own);
    let kind = kind(&rotation);
    let all = powers(&map);
    let along = |shift: Vector| format!("({})", shift.map(fraction).join(","));
    if kind == "1" {
        return match map.shift.iter().all(|v| v.abs() < TINY) {
            true => "1".to_owned(),
            false => format!("t {}", along(map.shift)),
        };
    }
    let turns = mean(
        &(all.iter())
            .map(|own| Affine {
                linear: own.linear,
                shift: [0.0; 3],
            })
            .collect::<Vec<_>>(),
    );
    let slide = turns.at(map.shift);
    let slides = slide.iter().any(|v| v.abs() > TINY);
    let still = Affine {
        linear: map.linear,
        shift: std::array::from_fn(|i| map.shift[i] - slide[i]),
    };
    let fixed = mean(&powers(&still));
    if kind == "-1" {
        return format!("-1 {}", place(&fixed));
    }
    if kind == "m" {
        let halves = slide.iter().filter(|v| (v.abs() - 0.5).abs() < TINY);
        let halves = halves.count();
        let others = slide.iter().filter(|v| v.abs() > TINY).count() - halves;
        let quarters = slide.iter().filter(|v| (v.abs() - 0.25).abs() < TINY);
        let on_axes = (0..3).all(|i| rotation[i][i] != 0);
        let name = match (halves, others) {
            (0, 0) => "m".to_owned(),
            (1, 0) => {
                let axis = slide.iter().position(|v| v.abs() > TINY);
                ["a", "b", "c"][axis.unwrap_or(0)].to_owned()
            }
            (2, 0) if on_axes => format!("n {}", along(slide)),
            (3, 0) => format!("n {}", along(slide)),
            (0, n) if n > 1 && quarters.count() == n => format!("d {}", along(slide)),
            _ => format!("g {}", along(slide)),
        };
        return format!("{name} {}", place(&fixed));
    }
    let proper = determinant(&map.linear) > 0.0;
    let turning = match proper {
        true => still,
        false => {
            // The rotation part alone, about the point that stays.
            let linear = map.linear.map(|row| row.map(|v| -v));
            let turned = times(&linear, fixed.shift);
            Affine {
                linear,
                shift: std::array::from_fn(|i| fixed.shift[i] - turned[i]),
            }
        }
    };
    let axis = mean(&powers(&turning));
    let towards = (0..3)
        .map(|j| [0, 1, 2].map(|i| axis.linear[i][j]))
        .max_by(|a, b| {
            let size = |v: &Vector| v.iter().map(|v| v * v).sum::<f64>();
            size(a).total_cmp(&size(b))
        })
        .map_or([0; 3], direction);
    let mut name = kind.to_owned();
    if kind != "2" {
        let sense = ONE
            .iter()
            .map(|x| determinant(&[towards.map(f64::from), *x, times(&turning.linear, *x)]))
            .find(|v| v.abs() > TINY);
        name.push(if sense.unwrap_or(1.0) > 0.0 { '+' } else { '-' });
    }
    if slides {
        name.push(' ');
        name.push_str(&along(slide));
    }
    let point = match proper {
        true => String::new(),
        false => format!("; {}", fixed.shift.map(fraction).join(",")),
    };
    format!("{name} {}{point}", place(&axis))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::parse_operation;

    /// The entries of International Tables A for P 4_2/n n m, F d -3 m, P 6_1 2 2 and others.
    #[test]
    fn elements_are_those_of_the_international_tables() {
        for (operation, own) in [
            ("x,y,z", "1"),
            ("x+1/2,y+1/2,z", "t (1/2,1/2,0)"),
            ("-x,-y,-z+1/2", "-1 0,0,1/4"),
            ("-x+1/2,-y,z+1/2", "2 (0,0,1/2) 1/4,0,z"),
            ("-x,y+1/2,-z+1/2", "2 (0,1/2,0) 0,y,1/4"),
            ("x,-y+1/2,z+1/2", "c x,1/4,z"),
            ("x+1/2,-y+1/2,z+1/2", "n (1/2,0,1/2) x,1/4,z"),
            ("x+1/4,-y+1/4,z+1/4", "d (1/4,0,1/4) x,1/8,z"),
            ("-y,x,z+1/4", "4+ (0,0,1/4) 0,0,z"),
            ("y,-x,-z", "-4+ 0,0,z; 0,0,0"),
            ("-y,x,-z", "-4- 0,0,z; 0,0,0"),
            ("-y,x-y,z+1/3", "3+ (0,0,1/3) 0,0,z"),
            ("x-y,x,z", "6+ 0,0,z"),
            ("z,x,y", "3+ x,x,x"),
            ("y,z,x", "3- x,x,x"),
            ("y,x,-z", "2 x,x,0"),
            ("x,x-y,-z", "2 x,x/2,0"),
            ("y,x,z", "m x,x,z"),
            ("y+1/2,x+1/2,z+1/2", "n (1/2,1/2,1/2) x,x,z"),
            ("y,x,z+1/2", "c x,x,z"),
        ] {
            let read = parse_operation(operation).unwrap();
            assert_eq!(element(&read), own, "{operation}");
        }
    }

    #[test]
    fn axes_and_places_are_written_as_they_are_read() {
        for text in ["a,-c,b;1/2,0,0", "2a/3+b/3,-a/3+b/3,c;0,1/4,1/3"] {
            let own = Affine::from_axes(text).unwrap();
            assert_eq!(own.axes_text(), text);
            let back = own.after(&own.inverse());
            assert!(back.same_place(&Affine::IDENTITY));
        }
        assert_eq!(
            Affine::from_axes("a+b, a-b, c").unwrap().linear,
            [[1.0, 1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 1.0]]
        );
        for text in ["a,b", "a,b,a", "a,b,c+1/2", "x,y,z", "a,b,c;0,0", "a,,c"] {
            assert!(Affine::from_axes(text).is_err(), "{text}");
        }
        let own = Affine::from_text("x,2x+1/2,-z/3").unwrap();
        assert_eq!(own.text(), "x,2x+1/2,-z/3");
    }
}
