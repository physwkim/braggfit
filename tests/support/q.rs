/// 1/d² through the vectors of the reciprocal lattice.
pub fn q([a, b, c, alpha, beta, gamma]: [f64; 6], [h, k, l]: [i32; 3]) -> f64 {
    let [ca, cb, cg] = [alpha, beta, gamma].map(|v| v.to_radians().cos());
    let sg = gamma.to_radians().sin();
    let along = [
        [a, 0.0, 0.0],
        [b * cg, b * sg, 0.0],
        [c * cb, c * (ca - cb * cg) / sg, 0.0],
    ];
    let height = (c * c - along[2][0].powi(2) - along[2][1].powi(2)).sqrt();
    let x = f64::from(h) / a;
    let y = (f64::from(k) - x * along[1][0]) / along[1][1];
    let z = (f64::from(l) - x * along[2][0] - y * along[2][1]) / height;
    x * x + y * y + z * z
}
