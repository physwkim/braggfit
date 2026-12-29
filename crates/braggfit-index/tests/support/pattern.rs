//! The pattern of a cell, with no structure behind its intensities.

#[path = "q.rs"]
pub mod q;

/// Counts at `two_theta` of the cell at a wavelength of 1 Å, with `zero` added to its places, and
/// of `foreign` lines. The peaks are 0.05° wide, their areas and the scatter of the counts look
/// random and are the same every time.
pub fn counts(
    two_theta: &[f64],
    cell: [f64; 6],
    allowed: impl Fn([i32; 3]) -> bool,
    zero: f64,
    foreign: &[f64],
) -> Vec<f64> {
    let mut state = 7_u64;
    let mut even = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        (state >> 33) as f64 / (1_u64 << 31) as f64
    };
    let mut all = Vec::new();
    for h in -12..=12 {
        for k in -12..=12 {
            for l in -12..=12 {
                if [h, k, l] != [0, 0, 0] && allowed([h, k, l]) {
                    all.push(q::q(cell, [h, k, l]));
                }
            }
        }
    }
    all.sort_by(f64::total_cmp);
    all.dedup_by(|b, a| *b - *a < 1.0e-9);
    let places = all.into_iter().take_while(|q| 0.5 * q.sqrt() < 0.6);
    let places = places.map(|q| 2.0 * (0.5 * q.sqrt()).asin().to_degrees() + zero);
    let mut lines: Vec<[f64; 2]> = places.map(|at| [at, 1_000.0 + 7_000.0 * even()]).collect();
    lines.extend(foreign.iter().map(|at| [*at, 3_000.0]));
    let count = |at: &f64| {
        let top = |[place, height]: &[f64; 2]| height * (-((at - place) / 0.03).powi(2)).exp();
        let near = lines.iter().filter(|line| (line[0] - at).abs() < 0.3);
        let mean = 100.0 + near.map(top).sum::<f64>();
        let normal = (0..12).map(|_| even()).sum::<f64>() - 6.0;
        (mean + normal * mean.sqrt()).round()
    };
    two_theta.iter().map(count).collect()
}
