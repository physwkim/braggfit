/// SplitMix64: Steele, Lea & Flood, OOPSLA (2014) 453. Written out so that a seed gives the same
/// search with every version of every library.
pub struct Random(u64);

fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

impl Random {
    /// The sequence of run number `run`.
    pub fn new(seed: u64, run: u64) -> Self {
        Self(mix(mix(seed) ^ run.wrapping_mul(0x9e37_79b9_7f4a_7c15)))
    }

    /// From 0 up to 1.
    pub fn unit(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        (mix(self.0) >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// From -1 up to 1.
    pub fn signed(&mut self) -> f64 {
        2.0 * self.unit() - 1.0
    }

    /// Uniform in the unit ball of N dimensions, with its length.
    fn ball<const N: usize>(&mut self) -> ([f64; N], f64) {
        loop {
            let v = std::array::from_fn(|_| self.signed());
            let length = v.iter().map(|v| v * v).sum::<f64>().sqrt();
            if length > 1.0e-3 && length <= 1.0 {
                return (v, length);
            }
        }
    }

    /// A rotation, all orientations being as likely.
    pub fn quaternion(&mut self) -> [f64; 4] {
        let (v, length) = self.ball();
        v.map(|v| v / length)
    }

    pub fn direction(&mut self) -> [f64; 3] {
        let (v, length) = self.ball();
        v.map(|v| v / length)
    }
}
