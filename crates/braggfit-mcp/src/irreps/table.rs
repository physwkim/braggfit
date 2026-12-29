//! Representations as a table to print: numbers that are no simple ones get a letter, in the order
//! in which they appear, and their values stand below.

use braggfit_magnetic::{Complex64, Representation, Star};
use std::f64::consts::TAU;

const LETTERS: &str = "abcdfghmnpqrstuvw";
const CLOSE: f64 = 1.0e-7;

#[derive(Clone, Debug, PartialEq)]
pub struct Symbolic {
    /// The symmetry element of each operation that keeps k.
    pub elements: Vec<String>,
    /// For each representation the matrix of each operation: `-1`, `a*`, `(0 1; a 0)`.
    pub matrices: Vec<Vec<String>>,
    pub constants: Vec<Constant>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Constant {
    pub name: String,
    pub value: Complex64,
    /// Such as `exp(2πi/3)` or `exp(2πi(ky/2))`, where one was found.
    pub form: Option<String>,
}

impl Symbolic {
    pub(crate) fn of(star: &Star, all: &[Representation]) -> Result<Self, String> {
        let elements = star.little_group.iter().map(|own| {
            let own = braggfit_engine::operation(own.rotation, own.translation);
            own.map(|own| braggfit_crystal::element(&own))
        });
        let elements = elements.collect::<Result<_, _>>();
        let mut names = Names {
            k: star.arms[0].k,
            shifts: star.little_group.iter().map(|o| o.translation).collect(),
            constants: Vec::new(),
        };
        let matrices = all.iter().map(|own| {
            let matrices = own.matrices.iter();
            matrices
                .map(|matrix| names.matrix(own.dimension, matrix))
                .collect()
        });
        Ok(Self {
            matrices: matrices.collect(),
            elements: elements.map_err(|error| error.to_string())?,
            constants: names.constants,
        })
    }

    /// Whether a form names a component of k.
    pub fn has_k(&self) -> bool {
        let mut forms = self.constants.iter().filter_map(|own| own.form.as_ref());
        forms.any(|form| form.contains('k'))
    }
}

struct Names {
    k: [f64; 3],
    shifts: Vec<[f64; 3]>,
    constants: Vec<Constant>,
}

impl Names {
    fn matrix(&mut self, size: usize, matrix: &[Complex64]) -> String {
        let entries: Vec<String> = matrix.iter().map(|&value| self.entry(value)).collect();
        match &entries[..] {
            [only] => only.clone(),
            _ => {
                let rows = entries.chunks(size).map(|row| row.join(" "));
                format!("({})", rows.collect::<Vec<_>>().join("; "))
            }
        }
    }

    fn entry(&mut self, value: Complex64) -> String {
        let is = |other: Complex64| (value - other).norm() < CLOSE;
        let (one, i) = (Complex64::ONE, Complex64::I);
        let simple = [
            ("0", Complex64::ZERO),
            ("1", one),
            ("-1", -one),
            ("i", i),
            ("-i", -i),
        ];
        if let Some((text, _)) = simple.into_iter().find(|&(_, own)| is(own)) {
            return text.to_owned();
        }
        let known = self.constants.iter().find_map(|own| {
            let (name, value) = (&own.name, own.value);
            let ways = [
                (name.clone(), value),
                (format!("-{name}"), -value),
                (format!("{name}*"), value.conj()),
                (format!("-{name}*"), -value.conj()),
            ];
            ways.into_iter().find(|&(_, own)| is(own))
        });
        if let Some((text, _)) = known {
            return text;
        }
        let place = self.constants.len();
        let letter = LETTERS.as_bytes()[place % LETTERS.len()] as char;
        let round = match place / LETTERS.len() {
            0 => String::new(),
            round => round.to_string(),
        };
        let name = format!("{letter}{round}");
        self.constants.push(Constant {
            name: name.clone(),
            value,
            form: self.form(value),
        });
        name
    }

    fn form(&self, value: Complex64) -> Option<String> {
        let size = root(value.norm_sqr())?;
        let turns = value.arg() / TAU;
        let phase = match fraction(turns) {
            Some((0, _)) => return size,
            Some((_, 2)) => return size.map(|size| format!("-{size}")),
            Some((n, 4)) => {
                let sign = if n < 0 { "-" } else { "" };
                return Some(match size {
                    Some(size) => format!("{sign}i {size}"),
                    None => format!("{sign}i"),
                });
            }
            Some((n, d)) => {
                let sign = if n < 0 { "-" } else { "" };
                match n.abs() {
                    1 => format!("exp({sign}2πi/{d})"),
                    n => format!("exp({sign}2πi {n}/{d})"),
                }
            }
            None => format!("exp(2πi({}))", self.along_k(turns)?),
        };
        Some(match size {
            Some(size) => format!("{size} {phase}"),
            None => phase,
        })
    }

    /// k·t and a fraction, where t is the translation of an operation but for whole cells.
    fn along_k(&self, turns: f64) -> Option<String> {
        let cells = (0..27).map(|n| [n / 9, n / 3 % 3, n % 3].map(|n| [0.0, 1.0, -1.0][n]));
        let cells: Vec<[f64; 3]> = cells.collect();
        let mut best: Option<(f64, String)> = None;
        for shift in &self.shifts {
            for (sign, cell) in [1.0, -1.0]
                .into_iter()
                .flat_map(|sign| cells.iter().map(move |cell| (sign, cell)))
            {
                // Along a component that is a simple fraction itself the rest says it.
                let t: [f64; 3] = std::array::from_fn(|i| match fraction(self.k[i]) {
                    Some(_) => 0.0,
                    None => sign * shift[i] + cell[i],
                });
                let along: f64 = (0..3).map(|i| self.k[i] * t[i]).sum();
                let rest = turns - along;
                let Some(rest) = fraction(rest - rest.round()) else {
                    continue;
                };
                let length =
                    t.iter().map(|t| t.abs()).sum::<f64>() + f64::from(u8::from(rest.0 != 0));
                if best
                    .as_ref()
                    .is_some_and(|(least, _)| *least <= length + CLOSE)
                {
                    continue;
                }
                best = sum(&t, rest).map(|text| (length, text)).or(best);
            }
        }
        best.map(|(_, text)| text)
    }
}

fn sum(t: &[f64; 3], rest: (i32, i32)) -> Option<String> {
    let mut text = String::new();
    let mut add = |(n, d): (i32, i32), what: &str| {
        if n == 0 {
            return;
        }
        let sign = match (n < 0, text.is_empty()) {
            (true, true) => "-",
            (true, false) => " - ",
            (false, true) => "",
            (false, false) => " + ",
        };
        let top = match (n.abs(), what) {
            (1, what) if !what.is_empty() => what.to_owned(),
            (n, what) => format!("{n}{what}"),
        };
        let under = if d == 1 {
            String::new()
        } else {
            format!("/{d}")
        };
        text += &format!("{sign}{top}{under}");
    };
    for (t, what) in t.iter().zip(["kx", "ky", "kz"]) {
        add(fraction(*t)?, what);
    }
    add(rest, "");
    Some(text)
}

/// In lowest terms, with a denominator that crystallographic phases have.
fn fraction(value: f64) -> Option<(i32, i32)> {
    [1, 2, 3, 4, 6, 8, 12, 24].into_iter().find_map(|d| {
        let top = value * f64::from(d);
        ((top - top.round()).abs() < CLOSE).then(|| (top.round() as i32, d))
    })
}

/// The square root of a simple fraction, `None` inside for 1.
fn root(square: f64) -> Option<Option<String>> {
    if (square - 1.0).abs() < CLOSE {
        return Some(None);
    }
    let whole = |n: i32| {
        let root = f64::from(n).sqrt().round() as i32;
        match root * root == n {
            true => root.to_string(),
            false => format!("√{n}"),
        }
    };
    let (n, d) = fraction(square)?;
    Some(Some(match d {
        1 => whole(n),
        _ => format!("{}/{}", whole(n), whole(d)),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use braggfit_magnetic::{Operation, SpaceGroup};

    fn names(k: [f64; 3]) -> Names {
        Names {
            k,
            shifts: vec![[0.0; 3], [0.5, 0.0, 0.25]],
            constants: Vec::new(),
        }
    }

    #[test]
    fn a_number_and_those_that_go_with_it_have_one_letter() {
        let mut names = names([0.0; 3]);
        let third = Complex64::cis(TAU / 3.0);
        let own = [third, third.conj(), -third, Complex64::I, Complex64::ZERO];
        let own = own.map(|value| names.entry(value));
        assert_eq!(own, ["a", "a*", "-a", "i", "0"]);
        assert_eq!(names.entry(Complex64::from(0.75_f64.sqrt())), "b");
        assert_eq!(names.entry(Complex64::new(0.1, 0.2)), "c");
        let forms: Vec<_> = names.constants.iter().map(|c| c.form.as_deref()).collect();
        assert_eq!(forms, [Some("exp(2πi/3)"), Some("√3/2"), None]);
        for _ in 0..20 {
            let next = Complex64::from(2.0 + names.constants.len() as f64);
            names.entry(next);
        }
        assert_eq!(names.constants[17].name, "a1");
    }

    /// P 6₃ m c.
    #[test]
    fn the_symbols_say_what_the_matrices_are() {
        let operations = "x,y,z; -x,-x+y,z+1/2; -x,-y,z+1/2; x,x-y,z; -x+y,-x,z; y,x,z+1/2; \
            x-y,x,z+1/2; -y,-x,z; x-y,-y,z+1/2; -y,x-y,z; -x+y,y,z; y,-x+y,z+1/2";
        let operations = operations
            .split(';')
            .map(|o| Operation::parse(o.trim()).unwrap());
        let operations: Vec<_> = operations.collect();
        let group = SpaceGroup::new([3.0, 3.0, 5.0, 90.0, 90.0, 120.0], &operations).unwrap();
        for (k, letters) in [
            ([0.0, 0.0, 0.0], 1),
            ([1.0 / 3.0, 1.0 / 3.0, 0.0], 1),
            ([0.0, 0.0, 0.31], 7),
            ([0.5, 0.0, 0.17], 1),
        ] {
            let star = group.star(k);
            let all = star.representations();
            let table = Symbolic::of(&star, &all).unwrap();
            assert_eq!(table.constants.len(), letters, "{k:?}");
            assert!(table.constants.iter().all(|own| own.form.is_some()));
            let read = |text: &str| {
                let (minus, text) = match text.strip_prefix('-') {
                    Some(text) => (-1.0, text),
                    None => (1.0, text),
                };
                let name = text.trim_end_matches('*');
                let known = table.constants.iter().find(|own| own.name == name);
                let value = match (name, known) {
                    ("i", _) => Complex64::I,
                    (_, Some(own)) => own.value,
                    _ => Complex64::from(name.parse::<f64>().unwrap()),
                };
                minus * if name == text { value } else { value.conj() }
            };
            for (own, texts) in all.iter().zip(&table.matrices) {
                for (matrix, text) in own.matrices.iter().zip(texts) {
                    let text = text.replace(['(', ')', ';'], " ");
                    let read: Vec<Complex64> = text.split_whitespace().map(read).collect();
                    assert_eq!(read.len(), matrix.len());
                    let far = read.iter().zip(matrix).map(|(a, b)| (a - b).norm());
                    assert!(far.fold(0.0, f64::max) < 1.0e-6, "{text}");
                }
            }
        }
    }

    #[test]
    fn a_phase_is_said_with_the_components_of_k() {
        let names = names([0.2341, 0.5, 0.17]);
        let form = |turns: f64, size: f64| names.form(Complex64::from_polar(size, TAU * turns));
        let text = |turns, size| form(turns, size).unwrap();
        assert_eq!(text(-0.2341, 1.0), "exp(2πi(-kx))");
        assert_eq!(
            text(0.2341 / 2.0 + 0.17 / 4.0, 1.0),
            "exp(2πi(kx/2 + kz/4))"
        );
        assert_eq!(
            text(0.125 - 0.2341 / 2.0 + 3.0 * 0.17 / 4.0, 0.5_f64.sqrt()),
            "1/√2 exp(2πi(-kx/2 + 3kz/4 + 1/8))"
        );
        assert_eq!(text(-0.25, 0.5), "-i 1/2");
        assert_eq!(text(5.0 / 12.0, 1.0), "exp(2πi 5/12)");
        assert_eq!(form(0.0777, 1.0), None);
    }
}
