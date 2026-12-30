//! Lines that have the same profile, such as those of k and -k and of a reflection that magnetic
//! and nuclear scattering share.

use std::collections::HashMap;

use super::Peaks;

/// By number, in the order of the first line of each profile.
pub(super) struct Alike {
    /// The profile of every line.
    pub of: Vec<usize>,
    /// The first line that has it.
    pub first: Vec<usize>,
    /// As [`Peaks::ends`].
    pub ends: Vec<usize>,
}

impl Alike {
    /// `angles` are those of [`Peaks::angle`](crate::engine::terms::Peaks::angle).
    pub fn new(peaks: &Peaks, angles: &[f64]) -> Self {
        let mut alike = Self {
            of: Vec::with_capacity(peaks.owner.len()),
            first: Vec::new(),
            ends: Vec::with_capacity(peaks.ends.len()),
        };
        if !peaks.point.is_empty() {
            alike.of.extend(0..peaks.owner.len());
            alike.first.clone_from(&alike.of);
            alike.ends.clone_from(&peaks.ends);
            return alike;
        }
        for &end in &peaks.ends {
            let mut known = HashMap::new();
            for (line, &angle) in angles.iter().enumerate().take(end).skip(alike.of.len()) {
                let widths = &peaks.widths[line];
                let form = widths.form.iter().flat_map(|own| &**own);
                let mut by_form = [0.0; 4];
                by_form.iter_mut().zip(form).for_each(|(a, b)| *a = b.value);
                let tails = peaks.tails.get(line).map_or([0.0; 3], |tails| {
                    [&tails.rise, &tails.fall, &tails.share].map(|part| part.value)
                });
                let place = [peaks.position[line], angle];
                let sizes = [widths.variance.value, widths.lorentzian.value];
                let what = (
                    place.map(f64::to_bits),
                    sizes.map(f64::to_bits),
                    by_form.map(f64::to_bits),
                    tails.map(f64::to_bits),
                    widths.by_two_theta().map(f64::to_bits),
                );
                let profile = *known.entry(what).or_insert_with(|| {
                    alike.first.push(line);
                    alike.first.len() - 1
                });
                alike.of.push(profile);
            }
            alike.ends.push(alike.first.len());
        }
        alike
    }

    /// The sum over the lines of each profile.
    pub fn sums<const N: usize>(
        &self,
        lines: impl Iterator<Item = (usize, [f64; N])>,
    ) -> Vec<[f64; N]> {
        let mut sums = vec![[0.0; N]; self.first.len()];
        for (line, values) in lines {
            for (sum, value) in sums[self.of[line]].iter_mut().zip(values) {
                *sum += value;
            }
        }
        sums
    }
}
