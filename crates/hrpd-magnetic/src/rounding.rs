use std::f64::consts::TAU;

/// The sizes of the terms of an amplitude, whatever they cancel to.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Summands {
    count: f64,
    size: f64,
    /// Each size times the roundings behind the term.
    rounded: f64,
}

impl Summands {
    /// A term with the phase 2π h·x takes `sum`, that of |h|, and `steps` is how many were added up
    /// to it before.
    pub fn add(&mut self, size: f64, sum: f64, steps: usize) {
        // Of the coordinate, its image, the product and the sum.
        const OF_PHASE: f64 = 4.0;
        self.count += 1.0;
        self.size += size;
        self.rounded += size * (steps as f64 + OF_PHASE * TAU * sum);
    }

    pub fn size(&self) -> f64 {
        self.size
    }

    /// The most that rounding leaves where the terms cancel.
    pub fn rounding(&self) -> f64 {
        f64::EPSILON * (self.count * self.size + self.rounded)
    }
}
