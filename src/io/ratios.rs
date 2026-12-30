//! FullProf's list of flipping ratios ("Flipping Ratios in FullProf", the file CODFIL.int).

use crate::io::PatternError;
use crate::io::intensities::{Kind, fail, fields, numbers, split, whole};

#[derive(Clone, Debug, PartialEq)]
pub struct Ratios {
    pub wavelength: f64,
    /// With the spins along the field and against it.
    pub polarizations: [f64; 2],
    /// The third row of the UB matrix: the direction of the field, in components along a, b, c.
    pub vertical: Option<[f64; 3]>,
    pub reflections: Vec<Ratio>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ratio {
    pub hkl: [i32; 3],
    pub ratio: f64,
    pub sigma: f64,
    /// sin² of the angle between the scattering vector and the field, where no matrix is listed.
    pub across: Option<f64>,
    /// Of the nuclei: that of a primitive cell, and half of it in a centrosymmetric group.
    pub nuclear: Option<[f64; 2]>,
}

impl Ratios {
    /// `None` where the line of the wavelength says that the values are something else.
    pub fn parse(text: &str) -> Result<Option<Self>, PatternError> {
        let count = text.lines().count();
        let mut lines = (1..).zip(text.lines()).skip(1);
        let Some((format_line, format)) = lines.next() else {
            return Ok(None);
        };
        let mut lines = lines.filter(|(_, raw)| !raw.trim_start().starts_with('!'));
        let Some((line, head)) = lines.next() else {
            return Ok(None);
        };
        let head = numbers(head);
        // A 2 behind it is of a powder.
        if head.get(1) != Some(&2.0) || head.get(2) == Some(&2.0) {
            return Ok(None);
        }
        let at = |i: usize| head.get(i).copied().unwrap_or(0.0);
        let wavelength = at(0);
        if !(wavelength > 0.0 && wavelength.is_finite()) {
            return Err(fail(line, "has no wavelength"));
        }
        let (has_matrix, has_factors) = (at(5) == 1.0, at(7) != 0.0);
        let vertical = if has_matrix || at(6) < 0.0 {
            let mut matrix = Vec::new();
            while matrix.len() < 9 {
                let (line, raw) =
                    (lines.next()).ok_or_else(|| fail(count, "ends before the UB matrix"))?;
                let row = numbers(raw);
                if row.is_empty() {
                    return Err(fail(line, "is not of the UB matrix"));
                }
                matrix.extend(row);
            }
            matrix.get(6..9).and_then(|row| row.first_chunk()).copied()
        } else {
            None
        };

        let own = fields(format);
        let own = own.ok_or_else(|| fail(format_line, "is not a Fortran format of i, f and x"))?;
        let needed = 5 + usize::from(!has_matrix) + 2 * usize::from(has_factors);
        // The code behind σ counts only where something follows that is needed.
        let needed = needed + usize::from(needed > 5);
        let ends = (own.iter().enumerate()).filter(|(_, (kind, _))| *kind != Kind::Skip);
        let end = ends.map(|(place, _)| place).nth(needed - 1);
        let end = end.ok_or_else(|| fail(format_line, "has fewer numbers than the list needs"))?;
        let own = &own[..=end];
        let mut reflections = Vec::new();
        for (line, raw) in lines {
            if raw.trim().is_empty() {
                break;
            }
            let read = || {
                let found: Vec<f64> = (split(raw, own)?.into_iter())
                    .map(|value| value.unwrap_or(0.0))
                    .collect();
                let index = |i: usize| whole(found[i]);
                let behind = 6 + usize::from(!has_matrix);
                Some(Ratio {
                    hkl: [index(0)?, index(1)?, index(2)?],
                    ratio: found[3],
                    sigma: found[4],
                    across: (!has_matrix).then(|| found[6]),
                    nuclear: has_factors.then(|| [found[behind], found[behind + 1]]),
                })
            };
            let own = read().ok_or_else(|| fail(line, "does not follow the format"))?;
            if own.hkl == [0; 3] {
                return Err(fail(line, "is no reflection"));
            }
            reflections.push(own);
        }
        Ok(Some(Self {
            wavelength,
            polarizations: [at(3), at(4)],
            vertical,
            reflections,
        }))
    }

    /// Lines of h, k, l, the ratio and its uncertainty.
    pub fn columns(&self) -> String {
        let line = |own: &Ratio| {
            let [h, k, l] = own.hkl;
            format!("{h} {k} {l} {:?} {:?}\n", own.ratio, own.sigma)
        };
        self.reflections.iter().map(line).collect()
    }
}

#[cfg(test)]
mod tests {
    use crate::io::{Intensities, IntensityFormat};

    use super::*;

    const ANGLES: &str = "made up\n(3i4,2f8.4,i4,3f8.4)\n! a remark\n 0.8 2 0 0.95 0.93 0 0 1\n   \
                          1   0  -2  1.2500  0.0100   1  0.7500  0.5000 -0.2500\n   \
                          0   3   0  0.9000  0.0200          1.0000\n\n not read\n";

    #[test]
    fn a_list_has_its_beam_and_the_factors_of_the_nuclei() {
        let read = Ratios::parse(ANGLES).unwrap().unwrap();
        assert_eq!((read.wavelength, read.polarizations), (0.8, [0.95, 0.93]));
        assert_eq!(read.vertical, None);
        let wanted = |hkl, ratio, sigma, across, nuclear| Ratio {
            hkl,
            ratio,
            sigma,
            across: Some(across),
            nuclear: Some(nuclear),
        };
        assert_eq!(
            read.reflections,
            [
                wanted([1, 0, -2], 1.25, 0.01, 0.75, [0.5, -0.25]),
                wanted([0, 3, 0], 0.9, 0.02, 1.0, [0.0, 0.0]),
            ]
        );
        let list = Intensities::parse(ANGLES, IntensityFormat::Fullprof).unwrap();
        assert_eq!((list.wavelength, list.powder), (Some(0.8), Some(false)));
        assert_eq!(list.observations[0].value, 1.25);
        let first = list.observations[0].reflections[0];
        assert_eq!((first.hkl, first.partial), ([1, 0, -2], Some([0.5, -0.25])));
        assert_eq!(list.ratios, Some(read));
    }

    #[test]
    fn the_field_is_the_third_row_of_a_matrix() {
        let text = "made up\n(3i4,2f8.4)\n 0.8 2 0 1 1 1 0\n 1 0 0 0 1 0\n 0.1 0.2 0.3\n   \
                    1   0   0  1.2500  0.0100\n   0   1   0  1.1000  0.0100\n";
        let read = Ratios::parse(text).unwrap().unwrap();
        assert_eq!(read.vertical, Some([0.1, 0.2, 0.3]));
        assert_eq!(read.reflections[1].across, None);
        assert_eq!(read.reflections[1].nuclear, None);
        assert_eq!(read.columns(), "1 0 0 1.25 0.01\n0 1 0 1.1 0.01\n");
    }

    #[test]
    fn a_list_that_lacks_something_says_its_line() {
        let refused = |from: &str, to: &str| {
            assert!(ANGLES.contains(from));
            let text = ANGLES.replace(from, to);
            Ratios::parse(&text).unwrap_err().to_string()
        };
        assert!(refused("i4,3f8.4", "i4,2f8.4").contains("line 2: has fewer numbers"));
        assert!(refused("0.7500", "0.75x0").contains("line 5: does not follow"));
        assert!(refused(" 0.8 2", " 0 2").contains("line 4: has no wavelength"));
        let matrix = Ratios::parse("t\n(3i4,2f8.4)\n 0.8 2 0 1 1 1 0\n 1 0 0\n");
        assert!((matrix.unwrap_err().to_string()).contains("ends before the UB matrix"),);
        assert_eq!(Ratios::parse("t\n(3i4,2f8.2)\n1.5 0 0\n").unwrap(), None);
    }
}
