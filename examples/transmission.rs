//! Transmission of a capillary of the μR given, at the 2θ (degrees) on standard input.

use braggfit::engine::{Capillary, Line, Ray, RayKind, Term};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mu_r: f64 = std::env::args()
        .nth(1)
        .ok_or("usage: transmission <muR>")?
        .parse()?;
    let capillary = Capillary::new(mu_r);
    for line in std::io::stdin().lines() {
        let ray = Ray {
            phase: 0,
            hkl: [1.0, 0.0, 0.0],
            kind: RayKind::default(),
            cell: [5.0, 5.0, 5.0, 90.0, 90.0, 90.0],
            line: Line::sharp(1.0),
            source: 0,
            two_theta: line?.parse()?,
        };
        let factor = capillary.intensity(&ray, &[mu_r]).ok_or("no factor")?;
        println!("{:e}", factor.value);
    }
    Ok(())
}
