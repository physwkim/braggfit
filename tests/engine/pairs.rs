//! G(r) from pairs against the sum over the reflections of the crystal, shells of neighbours,
//! a ball of atoms and differences.

use std::collections::BTreeSet;
use std::f64::consts::PI;

#[path = "../../src/engine/pairs.rs"]
mod source;
use phasesmith_execution::ExecutionContext;
use source::{
    Atom, Bound, Crystal, Curve, Shift, Structure, Terms, Thermal, Which, calculate, transform,
};

/// In place of the threads of the crate, as many as a test asks for.
mod pattern {
    use super::ExecutionContext;
    use std::cell::Cell;

    thread_local! {
        static OWN: Cell<&'static ExecutionContext> = Cell::new(of(2));
    }

    fn of(threads: usize) -> &'static ExecutionContext {
        Box::leak(Box::new(ExecutionContext::new(threads).unwrap()))
    }

    pub fn take(threads: usize) {
        OWN.set(of(threads));
    }

    pub fn execution() -> &'static ExecutionContext {
        OWN.get()
    }
}

fn atom(xyz: [f64; 3], occupancy: f64, weight: f64, u: f64) -> Atom {
    Atom {
        xyz,
        occupancy,
        weight,
        equivalents: 1,
        thermal: Thermal::Isotropic(u),
    }
}

const FACES: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [0.0, 0.5, 0.5],
    [0.5, 0.0, 0.5],
    [0.5, 0.5, 0.0],
];

fn nickel(u: f64) -> Crystal {
    Crystal {
        bound: Vec::new(),
        cell: [3.524, 3.524, 3.524, 90.0, 90.0, 90.0],
        atoms: FACES.map(|xyz| atom(xyz, 1.0, 10.3, u)).to_vec(),
    }
}

/// Low symmetry, a negative scattering length and a site shared by two atoms.
fn mixed() -> Crystal {
    Crystal {
        bound: Vec::new(),
        cell: [4.1, 5.2, 6.3, 82.0, 97.0, 105.0],
        atoms: vec![
            atom([0.1, 0.2, 0.05], 0.7, 7.7, 0.006),
            atom([0.1, 0.2, 0.05], 0.3, -3.4, 0.009),
            atom([0.6, 0.35, 0.4], 1.0, 5.8, 0.011),
            atom([0.3, 0.75, 0.7], 0.9, 6.6, 0.008),
        ],
    }
}

fn distances(from: f64, step: f64, count: usize) -> Vec<f64> {
    (0..count).map(|i| from + step * i as f64).collect()
}

/// The axes of a cell in Cartesian coordinates.
fn axes([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [[f64; 3]; 3] {
    let [ca, cb, cg] = [alpha, beta, gamma].map(|v: f64| v.to_radians().cos());
    let sg = gamma.to_radians().sin();
    let y = (ca - cb * cg) / sg;
    [
        [a, 0.0, 0.0],
        [b * cg, b * sg, 0.0],
        [c * cb, c * y, c * (1.0 - cb * cb - y * y).sqrt()],
    ]
}

/// Volume and reciprocal axes, without 2π.
fn reciprocal(cell: [f64; 6]) -> (f64, [[f64; 3]; 3]) {
    let own = axes(cell);
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let volume = own[0][0] * own[1][1] * own[2][2];
    let axes = [(1, 2), (2, 0), (0, 1)].map(|(i, j)| cross(own[i], own[j]).map(|v| v / volume));
    (volume, axes)
}

/// Q (S(Q) - 1) of a crystal from 0 to Qmax, from its reflections and the diffuse scattering of
/// atoms that vibrate each on its own, every reflection a Gaussian of the width qdamp.
fn waves(crystal: &Crystal, qmax: f64, qdamp: f64) -> (f64, Vec<f64>) {
    let (volume, own) = reciprocal(crystal.cell);
    let direct = axes(crystal.cell).map(|v| v.iter().map(|x| x * x).sum::<f64>().sqrt());
    let far = qmax + 8.0 * qdamp;
    let [hs, ks, ls] = direct.map(|a| (a * far / (2.0 * PI)).ceil() as i32);
    let count: f64 = crystal.atoms.iter().map(|a| a.occupancy).sum();
    let mean: f64 = crystal.atoms.iter().map(|a| a.occupancy * a.weight).sum();
    let norm = count / (mean * mean);
    let u = |a: &Atom| match a.thermal {
        Thermal::Isotropic(u) => u,
        Thermal::Anisotropic(_) => unreachable!(),
    };
    let mut lines = Vec::new();
    for h in -hs..=hs {
        for k in -ks..=ks {
            for l in -ls..=ls {
                let hkl = [h, k, l].map(f64::from);
                let s: [f64; 3] =
                    std::array::from_fn(|x| (0..3).map(|i| hkl[i] * own[i][x]).sum::<f64>());
                let q = 2.0 * PI * s.iter().map(|v| v * v).sum::<f64>().sqrt();
                if q == 0.0 || q > far {
                    continue;
                }
                let mut sum = [0.0; 2];
                for a in &crystal.atoms {
                    let angle = 2.0 * PI * (0..3).map(|i| hkl[i] * a.xyz[i]).sum::<f64>();
                    let size = a.occupancy * a.weight * (-0.5 * u(a) * q * q).exp();
                    sum[0] += size * angle.cos();
                    sum[1] += size * angle.sin();
                }
                lines.push((
                    q,
                    norm * (sum[0] * sum[0] + sum[1] * sum[1]) * 4.0 * PI / volume / q,
                ));
            }
        }
    }
    // Atoms on one site are one atom that is either.
    let mut sites: Vec<([f64; 3], Vec<&Atom>)> = Vec::new();
    for a in &crystal.atoms {
        match sites.iter_mut().find(|(xyz, _)| *xyz == a.xyz) {
            Some((_, own)) => own.push(a),
            None => sites.push((a.xyz, vec![a])),
        }
    }
    let own = |q: f64| -> f64 {
        let wave = |a: &&Atom| a.occupancy * a.weight * (-0.5 * u(a) * q * q).exp();
        let all = sites.iter();
        all.map(|(_, own)| own.iter().map(wave).sum::<f64>().powi(2))
            .sum()
    };
    let nodes = 6000;
    let width = qmax / f64::from(nodes);
    let gauss = |x: f64| (-0.5 * (x / qdamp).powi(2)).exp() / (qdamp * (2.0 * PI).sqrt());
    let mut smeared: Vec<f64> = vec![0.0; nodes as usize + 1];
    let mut add = |q: f64, area: f64| {
        for (center, area) in [(q, area), (-q, -area)] {
            let [from, to] = [-8.0, 8.0].map(|by| (center + by * qdamp) / width);
            let [from, to] = [from, to].map(|v| (v.max(0.0) as usize).min(smeared.len()));
            for (i, y) in smeared[from..to].iter_mut().enumerate() {
                *y += area * gauss(width * (from + i) as f64 - center);
            }
        }
    };
    for (q, area) in lines {
        add(q, area);
    }
    for i in 1..=(far / width) as usize {
        let q = width * i as f64;
        add(q, -norm * own(q) * q * width * 2.0 / PI);
    }
    smeared.iter_mut().for_each(|y| *y *= PI / 2.0);
    (width, smeared)
}

/// G(r) from [`waves`] with the trapezoidal rule.
fn from_reflections(crystal: &Crystal, qmax: f64, qdamp: f64, r: &[f64]) -> Vec<f64> {
    let (width, smeared) = waves(crystal, qmax, qdamp);
    r.iter()
        .map(|r| {
            let each = smeared.iter().enumerate();
            let sum: f64 = each
                .map(|(i, y)| {
                    let end = if i + 1 == smeared.len() { 0.5 } else { 1.0 };
                    end * y * (width * i as f64 * r).sin()
                })
                .sum();
            sum * width * 2.0 / PI
        })
        .collect()
}

fn largest(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |top, v| top.max(v.abs()))
}

fn apart(one: &[f64], other: &[f64]) -> f64 {
    let each = one.iter().zip(other).map(|(a, b)| (a - b).abs());
    each.fold(0.0, f64::max) / largest(one)
}

#[test]
fn pairs_give_what_the_reflections_give() {
    for crystal in [nickel(0.005), mixed()] {
        for qmax in [14.03, 25.0, 60.0] {
            let r = distances(1.2, 0.037, 500);
            let terms = Terms {
                qmax: Some(qmax),
                qdamp: 0.08,
                ..Terms::default()
            };
            let own = calculate(&crystal, &terms, &r, &[]).unwrap().value;
            let off = apart(&from_reflections(&crystal, qmax, 0.08, &r), &own);
            println!("{qmax} {off:.1e}");
            assert!(off < 1.0e-3, "{qmax}: {off}");
            if qmax == 60.0 {
                let all = Terms {
                    qmax: None,
                    ..terms
                };
                let off = apart(&own, &calculate(&crystal, &all, &r, &[]).unwrap().value);
                println!("whole {off:.1e}");
                assert!(off < 1.0e-3, "without a cut-off: {off}");
            }
        }
    }
}

/// ∫ r (G + 4π r ρ) dr over a peak.
#[test]
fn a_reflection_near_a_sharp_cut_off_is_in_or_out() {
    // The reflections of nickel next to 22 Å⁻¹, from either side.
    let a = nickel(0.005).cell[0];
    let lines = [148.0_f64, 152.0].map(|square| 2.0 * PI * square.sqrt() / a);
    let r = distances(1.2, 0.037, 500);
    for qdamp in [0.008, 0.02] {
        for (line, by) in lines
            .into_iter()
            .flat_map(|q| [(q, -0.04), (q, 0.04), (q, 0.3)])
        {
            let qmax = line + by;
            let terms = Terms {
                qmax: Some(qmax),
                qdamp,
                ..Terms::default()
            };
            let own = calculate(&nickel(0.005), &terms, &r, &[]).unwrap().value;
            let off = apart(&from_reflections(&nickel(0.005), qmax, qdamp, &r), &own);
            println!("{qdamp} {qmax:.3} {off:.1e}");
            assert!(off < 5.0e-4, "{qdamp} {qmax}: {off}");
        }
    }
}

fn neighbours(crystal: &Crystal, terms: &Terms, from: f64, to: f64) -> [f64; 3] {
    let step = 1.0e-3;
    let r = distances(from, step, ((to - from) / step) as usize);
    let own = calculate(crystal, terms, &r, &[]).unwrap().value;
    let (volume, _) = reciprocal(crystal.cell);
    let count: f64 = crystal.atoms.iter().map(|a| a.occupancy).sum();
    let peak = |power: i32, center: f64| -> f64 {
        let each = r.iter().zip(&own);
        each.map(|(r, g)| (g + 4.0 * PI * r * count / volume) * (r - center).powi(power))
            .sum::<f64>()
            * step
    };
    let area = peak(0, 0.0);
    let center = peak(1, 0.0) / area;
    [area * center, center, peak(2, center) / area]
}

#[test]
fn shells_of_nickel_have_their_neighbours() {
    let nearest = 3.524 / 2.0_f64.sqrt();
    for (n, count) in [(1.0, 12.0), (2.0, 6.0), (3.0, 24.0), (4.0, 12.0)] {
        let r = nearest * f64::sqrt(n);
        let [own, center, square] =
            neighbours(&nickel(0.001), &Terms::default(), r - 0.33, r + 0.33);
        assert!((own / count - 1.0).abs() < 1.0e-6, "{n}: {own}");
        assert!((center - r).abs() < 1.0e-6);
        assert!((square / 0.002 - 1.0).abs() < 1.0e-5, "{square}");
    }
}

#[test]
fn peaks_have_the_width_of_their_terms() {
    let r: f64 = 3.524;
    let near = Terms {
        delta1: 0.4,
        delta2: 1.1,
        ratio: 0.8,
        within: 3.6,
        qbroad: 0.05,
        ..Terms::default()
    };
    let far = Terms {
        within: 3.4,
        ..near
    };
    for (terms, ratio) in [(near, 0.8), (far, 1.0)] {
        let [.., square] = neighbours(&nickel(0.002), &terms, r - 0.33, r + 0.33);
        let by = 1.0 - 0.4 / r - 1.1 / (r * r) + 0.0025 * r * r;
        assert!((square / (0.004 * ratio * ratio * by) - 1.0).abs() < 1.0e-5);
    }
}

/// The U_ij along the bond, in Cartesian coordinates.
#[test]
fn anisotropic_atoms_widen_a_peak_by_what_they_have_along_it() {
    let cell = [5.0, 5.7, 6.6, 80.0, 98.0, 104.0];
    let u = [0.004, 0.006, 0.003, 0.0006, -0.0005, 0.0009];
    let crystal = Crystal {
        bound: Vec::new(),
        cell,
        atoms: vec![
            Atom {
                thermal: Thermal::Anisotropic(u),
                ..atom([0.0; 3], 1.0, 1.0, 0.0)
            },
            atom([0.21, 0.17, 0.12], 1.0, 1.0, 0.002),
        ],
    };
    let own = axes(cell);
    let (_, star) = reciprocal(cell);
    let bond: [f64; 3] =
        std::array::from_fn(|x| (0..3).map(|i| crystal.atoms[1].xyz[i] * own[i][x]).sum());
    let r = bond.iter().map(|v| v * v).sum::<f64>().sqrt();
    // ⟨(u·n)²⟩ with u = Σ u_i a*_i a_i and ⟨u_i u_j⟩ = U_ij.
    let part: [f64; 3] = std::array::from_fn(|i| {
        let long = star[i].iter().map(|v| v * v).sum::<f64>().sqrt();
        long * (0..3).map(|x| own[i][x] * bond[x]).sum::<f64>() / r
    });
    let [xx, yy, zz, yz, xz, xy] = u;
    let [x, y, z] = part;
    let along = xx * x * x + yy * y * y + zz * z * z + 2.0 * (yz * y * z + xz * x * z + xy * x * y);
    let [_, center, square] = neighbours(&crystal, &Terms::default(), r - 0.5, r + 0.5);
    assert!((center - r).abs() < 1.0e-5, "{center} {r}");
    assert!(
        (square / (along + 0.002) - 1.0).abs() < 1.0e-3,
        "{square} {along}"
    );
}

/// Atoms of a ball cut out of a crystal, its centre anywhere.
#[test]
fn a_ball_of_atoms_has_the_pairs_of_the_sphere() {
    let diameter = 24.0;
    let edge = 3.0;
    let crystal = Crystal {
        bound: Vec::new(),
        cell: [edge, edge, edge, 90.0, 90.0, 90.0],
        atoms: vec![atom([0.0; 3], 1.0, 1.0, 0.004)],
    };
    let terms = Terms {
        diameter: Some(diameter),
        ..Terms::default()
    };
    // Number of atoms whose neighbour n edges away lies in the ball too, over all atoms.
    let mut inside = [0.0; 7];
    let fine = 5;
    for i in 0..fine * fine * fine {
        let at = [i / (fine * fine), i / fine % fine, i % fine];
        let center = at.map(|v| (f64::from(v) + 0.5) / f64::from(fine));
        let within = |p: [i32; 3]| {
            let square = p
                .iter()
                .zip(center)
                .map(|(p, c)| (f64::from(*p) - c).powi(2));
            square.sum::<f64>() * edge * edge < 0.25 * diameter * diameter
        };
        for x in -6..=6 {
            for y in -6..=6 {
                for z in (-6..=6).filter(|&z| within([x, y, z])) {
                    for (n, sum) in inside.iter_mut().enumerate() {
                        *sum += f64::from(u8::from(within([x, y, z + n as i32])));
                    }
                }
            }
        }
    }
    for n in 1..inside.len() {
        let r = edge * n as f64;
        let points = [r];
        let of = |terms: &Terms| calculate(&crystal, terms, &points, &[]).unwrap().value[0];
        let own = of(&terms) / of(&Terms::default());
        let counted = inside[n] / inside[0];
        println!("{n} {own:.4} {counted:.4}");
        assert!((own - counted).abs() < 0.01, "{n}: {own} {counted}");
    }
}

#[test]
fn distributed_diameters_give_the_mean_of_their_spheres() {
    let crystal = Crystal {
        bound: Vec::new(),
        cell: [3.0, 3.0, 3.0, 90.0, 90.0, 90.0],
        atoms: vec![atom([0.0; 3], 1.0, 1.0, 0.004)],
    };
    let points = [3.0, 9.0, 30.0];
    let of = |diameter: f64, degree: Option<u32>| {
        let terms = Terms {
            diameter: Some(diameter),
            degree,
            ..Terms::default()
        };
        calculate(&crystal, &terms, &points, &[]).unwrap().value
    };
    for degree in [3, 4, 11] {
        let (mean, n) = (24.0, f64::from(degree));
        let own = of(mean, Some(degree));
        let mut sum = [0.0; 4];
        let step = 0.2;
        for i in 0..800 {
            let diameter = step * (f64::from(i) + 0.5);
            let x = diameter * (n + 1.0) / mean;
            let share = (n * x.ln() - x).exp();
            for (sum, value) in sum.iter_mut().zip(of(diameter, None)) {
                *sum += share * value;
            }
            sum[3] += share;
        }
        for i in 0..3 {
            let wanted = sum[i] / sum[3];
            println!("{degree} {} {:.6} {wanted:.6}", points[i], own[i]);
            assert!((own[i] - wanted).abs() < 1.0e-4 * own[0].abs());
        }
    }
}

#[test]
fn sheets_have_the_pairs_of_a_slab_at_every_slant() {
    let crystal = Crystal {
        bound: Vec::new(),
        cell: [3.0, 3.0, 3.0, 90.0, 90.0, 90.0],
        atoms: vec![atom([0.0; 3], 1.0, 1.0, 0.004)],
    };
    let points = [3.0, 9.0, 12.0, 15.0, 30.0];
    let of = |terms: &Terms| calculate(&crystal, terms, &points, &[]).unwrap().value;
    let thickness = 12.0;
    let sheets = of(&Terms {
        thickness: Some(thickness),
        ..Terms::default()
    });
    for ((r, sheet), whole) in points.iter().zip(sheets).zip(of(&Terms::default())) {
        // The part of the slab whose neighbour at r, at the slant u to its normal, is in it too.
        let steps = 2000;
        let slants = (0..steps).map(|i| (f64::from(i) + 0.5) / f64::from(steps));
        let shared: f64 = slants.map(|u| (1.0 - r * u / thickness).max(0.0)).sum();
        let shared = shared / f64::from(steps);
        assert!(
            (sheet / whole - shared).abs() < 1.0e-6,
            "{r}: {sheet} {whole}"
        );
    }
}

#[test]
fn slopes_hold_for_sheets() {
    let r = distances(1.1, 0.05, 500);
    for qmax in [None, Some(18.0)] {
        let terms = Terms {
            qmax,
            qdamp: 0.03,
            thickness: Some(11.0),
            ..Terms::default()
        };
        let wanted = [Which::Thickness, Which::Qdamp];
        let own = calculate(&mixed(), &terms, &r, &wanted).unwrap();
        for (which, slope) in wanted.iter().zip(&own.slopes) {
            let [up, down] = [1.0e-5, -1.0e-5].map(|by| {
                let (crystal, terms) = moved(&mixed(), &terms, which, by);
                calculate(&crystal, &terms, &r, &[]).unwrap().value
            });
            let differences = up.iter().zip(&down).map(|(a, b)| (a - b) / 2.0e-5);
            let off = apart(&differences.collect::<Vec<_>>(), slope);
            assert!(off < 1.0e-4, "{qmax:?} {which:?}: {off}");
        }
    }
}

#[test]
fn one_atom_stands_for_its_orbit() {
    let mut own = nickel(0.005);
    for (atom, equivalents) in own.atoms.iter_mut().zip([4, 0, 0, 0]) {
        atom.equivalents = equivalents;
    }
    let r = distances(1.0, 0.02, 900);
    let terms = Terms {
        qmax: Some(20.0),
        ..Terms::default()
    };
    let cell = Which::Structure {
        cell: [1.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        atoms: Vec::new(),
    };
    let of = |crystal: &Crystal| -> Curve {
        calculate(crystal, &terms, &r, std::slice::from_ref(&cell)).unwrap()
    };
    let [one, all] = [of(&own), of(&nickel(0.005))];
    assert!(apart(&all.value, &one.value) < 1.0e-12);
    assert!(apart(&all.slopes[0], &one.slopes[0]) < 1.0e-12);
}

fn moved(crystal: &Crystal, terms: &Terms, which: &Which, by: f64) -> (Crystal, Terms) {
    let (mut crystal, mut terms) = (crystal.clone(), *terms);
    match which {
        Which::Structure { cell, atoms } => {
            for (own, slope) in crystal.cell.iter_mut().zip(cell) {
                *own += by * slope;
            }
            for shift in atoms {
                let own = &mut crystal.atoms[shift.atom];
                (own.xyz.iter_mut().zip(shift.xyz)).for_each(|(x, slope)| *x += by * slope);
                own.occupancy += by * shift.occupancy;
                match &mut own.thermal {
                    Thermal::Isotropic(u) => *u += by * shift.displacement[0],
                    Thermal::Anisotropic(u) => (u.iter_mut().zip(shift.displacement))
                        .for_each(|(u, slope)| *u += by * slope),
                }
            }
        }
        Which::Delta1 => terms.delta1 += by,
        Which::Delta2 => terms.delta2 += by,
        Which::Ratio => terms.ratio += by,
        Which::Sharpening => *terms.sharpening.as_mut().unwrap() += by,
        Which::Qbroad => terms.qbroad += by,
        Which::Qdamp => terms.qdamp += by,
        Which::Diameter => *terms.diameter.as_mut().unwrap() += by,
        Which::Thickness => *terms.thickness.as_mut().unwrap() += by,
    }
    (crystal, terms)
}

/// Low symmetry with an anisotropic atom, and every kind of parameter.
fn everything() -> (Crystal, Vec<Which>) {
    let mut crystal = mixed();
    crystal.atoms[2].thermal = Thermal::Anisotropic([0.01, 0.02, 0.015, 0.002, -0.001, 0.004]);
    let mut wanted: Vec<Which> = (0..6)
        .map(|i| Which::Structure {
            cell: std::array::from_fn(|k| f64::from(u8::from(i == k))),
            atoms: Vec::new(),
        })
        .collect();
    let mut shifts = Vec::new();
    for atom in 0..4 {
        let own = Shift {
            atom,
            ..Shift::default()
        };
        for x in 0..3 {
            let mut shift = own;
            shift.xyz[x] = 1.0;
            shifts.push(vec![shift]);
        }
        shifts.push(vec![Shift {
            occupancy: 1.0,
            ..own
        }]);
        for i in 0..if atom == 2 { 6 } else { 1 } {
            let mut shift = own;
            shift.displacement[i] = 1.0;
            shifts.push(vec![shift]);
        }
    }
    // Two atoms with one parameter, and the cell with them.
    let both = [(0, 0.7), (3, -1.3)].map(|(atom, by)| Shift {
        atom,
        xyz: [by, 0.0, 0.5],
        occupancy: 0.1 * by,
        displacement: [0.01, 0.0, 0.0, 0.0, 0.0, 0.0],
    });
    let one = shifts.into_iter().map(|atoms| ([0.0; 6], atoms));
    let joint = ([0.3, 0.1, 0.0, 2.0, 0.0, -1.0], both.to_vec());
    wanted.extend(
        one.chain([joint])
            .map(|(cell, atoms)| Which::Structure { cell, atoms }),
    );
    wanted.extend([
        Which::Delta1,
        Which::Delta2,
        Which::Ratio,
        Which::Qbroad,
        Which::Qdamp,
        Which::Diameter,
    ]);
    (crystal, wanted)
}

#[test]
fn slopes_are_those_of_differences() {
    let (crystal, wanted) = everything();
    let r = distances(1.1, 0.05, 300);
    let cases = [
        (None, 0.04, 40.0, None, None),
        (Some(18.0), 0.04, 40.0, None, None),
        (Some(18.0), 0.01, 300.0, None, None),
        (Some(18.0), 0.04, 40.0, Some(4), None),
        (Some(18.0), 0.04, 40.0, None, Some(0.7)),
    ];
    for (qmax, qdamp, diameter, degree, sharpening) in cases {
        let mut wanted = wanted.clone();
        wanted.extend(sharpening.map(|_| Which::Sharpening));
        let terms = Terms {
            delta1: 0.2,
            delta2: 0.6,
            ratio: 0.9,
            sharpening,
            within: 3.0,
            qbroad: 0.03,
            qdamp,
            qmax,
            diameter: Some(diameter),
            degree,
            thickness: None,
        };
        let own = calculate(&crystal, &terms, &r, &wanted).unwrap();
        for (which, slope) in wanted.iter().zip(&own.slopes) {
            let step = 1.0e-5;
            let [up, down] = [step, -step].map(|by| {
                let (crystal, terms) = moved(&crystal, &terms, which, by);
                calculate(&crystal, &terms, &r, &[]).unwrap().value
            });
            let differences: Vec<f64> = (up.iter().zip(&down))
                .map(|(a, b)| (a - b) / (2.0 * step))
                .collect();
            let off = apart(&differences, slope);
            // The slopes leave out that of the mean U in the far pairs.
            let limit = if qdamp < 0.02 { 2.0e-4 } else { 1.0e-4 };
            assert!(off < limit, "{qmax:?} {qdamp} {which:?}: {off}");
        }
    }
}

/// Rock salt, whose pairs at one distance part when an atom leaves its site.
fn salt() -> Crystal {
    let mut crystal = Crystal {
        bound: Vec::new(),
        cell: [4.43, 4.43, 4.43, 90.0, 90.0, 90.0],
        atoms: FACES.map(|xyz| atom(xyz, 1.0, -3.7, 0.004)).to_vec(),
    };
    let other = FACES.map(|xyz| atom(xyz.map(|x| x + 0.5), 1.0, 5.8, 0.005));
    crystal.atoms.extend(other);
    crystal
}

#[test]
fn slopes_hold_where_an_atom_leaves_its_site() {
    let r = distances(1.5, 0.05, 1200);
    let one = |atoms: &[(usize, [f64; 3])]| Which::Structure {
        cell: [0.0; 6],
        atoms: (atoms.iter())
            .map(|&(atom, xyz)| Shift {
                atom,
                xyz,
                ..Shift::default()
            })
            .collect(),
    };
    let wanted = [
        one(&[(0, [1.0, 0.0, 0.0])]),
        one(&[(4, [1.0, 0.0, 0.0]), (6, [0.0, -1.0, 0.0])]),
    ];
    for qmax in [None, Some(20.5)] {
        let terms = Terms {
            qmax,
            ..Terms::default()
        };
        let mut scale = 0.0;
        for off_site in [0.01, 1.0e-3, 1.0e-5, 0.0] {
            let mut crystal = salt();
            crystal.atoms[0].xyz[0] += off_site;
            crystal.atoms[4].xyz[0] += off_site;
            let own = calculate(&crystal, &terms, &r, &wanted).unwrap();
            for (which, slope) in wanted.iter().zip(&own.slopes) {
                let step = 1.0e-5;
                let [up, down] = [step, -step].map(|by| {
                    let (crystal, terms) = moved(&crystal, &terms, which, by);
                    calculate(&crystal, &terms, &r, &[]).unwrap().value
                });
                let off = (up.iter().zip(&down).zip(slope))
                    .map(|((a, b), slope)| ((a - b) / (2.0 * step) - slope).abs())
                    .fold(0.0, f64::max);
                // On its site an atom has no slope, by symmetry.
                scale = largest(slope).max(scale);
                println!("{qmax:?} {off_site} {off:.1e} of {scale:.1e}");
                assert!(off < 1.0e-4 * scale, "{qmax:?} {off_site} {which:?}: {off}");
            }
        }
    }
}

/// Every pair once, also where the shells of the crystal meet the ends of the parts that are
/// summed.
#[test]
fn a_long_curve_is_the_sum_of_its_pairs() {
    let r = distances(1.5, 0.0913, 850);
    let last = r[r.len() - 1];
    for mut crystal in [salt(), mixed()] {
        crystal.atoms.iter_mut().for_each(|a| a.occupancy = 1.0);
        let own = calculate(&crystal, &Terms::default(), &r, &[])
            .unwrap()
            .value;
        let axes = axes(crystal.cell);
        let reach = crystal.cell.map(|a| (1.3 * last / a) as i32 + 2);
        let count = crystal.atoms.len() as f64;
        let mean: f64 = crystal.atoms.iter().map(|a| a.weight).sum();
        let norm = count / (mean * mean);
        let line = 4.0 * PI * count / reciprocal(crystal.cell).0;
        let mut sum: Vec<f64> = r.iter().map(|r| -line * r).collect();
        for x in -reach[0]..=reach[0] {
            for y in -reach[1]..=reach[1] {
                for z in -reach[2]..=reach[2] {
                    for one in &crystal.atoms {
                        for other in &crystal.atoms {
                            let by: [f64; 3] = std::array::from_fn(|i| {
                                other.xyz[i] - one.xyz[i] + f64::from([x, y, z][i])
                            });
                            let square: f64 = (0..3)
                                .map(|k| (0..3).map(|i| by[i] * axes[i][k]).sum::<f64>())
                                .map(|d| d * d)
                                .sum();
                            let far = square.sqrt();
                            if !(0.01..last + 1.5).contains(&far) {
                                continue;
                            }
                            let u = |a: &Atom| match a.thermal {
                                Thermal::Isotropic(u) => u,
                                Thermal::Anisotropic(_) => unreachable!(),
                            };
                            let wide = u(one) + u(other);
                            let height =
                                norm * one.weight * other.weight / (far * (2.0 * PI * wide).sqrt());
                            let from = r.partition_point(|r| *r < far - 8.0 * wide.sqrt());
                            for (r, y) in r.iter().zip(&mut sum).skip(from) {
                                if *r > far + 8.0 * wide.sqrt() {
                                    break;
                                }
                                *y += height * (-0.5 * (r - far).powi(2) / wide).exp();
                            }
                        }
                    }
                }
            }
        }
        let off = apart(&sum, &own);
        println!("{off:.1e}");
        assert!(off < 1.0e-6, "{off}");
    }
}

#[test]
fn the_number_of_threads_changes_no_bit() {
    let (crystal, wanted) = everything();
    for (qmax, r) in [
        (None, distances(1.1, 0.05, 300)),
        (Some(18.0), distances(1.1, 0.05, 300)),
        (Some(18.0), distances(1.1, 0.05, 800)),
    ] {
        let terms = Terms {
            delta2: 0.6,
            ratio: 0.9,
            within: 3.0,
            qbroad: 0.03,
            qdamp: 0.01,
            qmax,
            diameter: Some(300.0),
            ..Terms::default()
        };
        let [one, three, six] = [1, 3, 6].map(|threads| {
            pattern::take(threads);
            let own = calculate(&crystal, &terms, &r, &wanted).unwrap();
            let all = own.slopes.into_iter().chain([own.value]).flatten();
            all.map(f64::to_bits).collect::<Vec<u64>>()
        });
        assert!(one == three && one == six, "{qmax:?}");
    }
}

#[test]
fn a_structure_function_gives_the_curve_of_its_crystal() {
    let terms = Terms {
        qmax: Some(25.0),
        qdamp: 0.08,
        ..Terms::default()
    };
    let r = distances(1.0, 0.03, 600);
    for crystal in [nickel(0.005), mixed()] {
        let (width, smeared) = waves(&crystal, 25.0, 0.08);
        // From 0.5 Å⁻¹ on, below the first reflection, and every third point beyond 5 Å⁻¹.
        let points: Vec<usize> = (120..1200).chain((1200..=6000).step_by(3)).collect();
        let q: Vec<f64> = points.iter().map(|i| width * *i as f64).collect();
        let value: Vec<f64> = (points.iter().zip(&q))
            .map(|(i, q)| 1.0 + smeared[*i] / q)
            .collect();
        let given = Structure {
            q: &q,
            value: &value,
            sigma: None,
        };
        let (own, errors) = transform(&given, &r, false).unwrap();
        assert!(errors.is_none());
        let off = apart(&calculate(&crystal, &terms, &r, &[]).unwrap().value, &own);
        println!("{off:.1e}");
        assert!(off < 2.0e-3, "{off}");
    }
}

/// Uneven points, with the window, against the trapezoidal rule on a fine grid.
#[test]
fn the_window_multiplies_the_waves() {
    let wave = |q: f64| (2.5 * q).sin() * (-0.004 * q * q).exp();
    let last = 20.0;
    let q: Vec<f64> = (1..=4000)
        .map(|i| last * (f64::from(i) / 4000.0).powf(1.2))
        .collect();
    let value: Vec<f64> = q.iter().map(|q| 1.0 + wave(*q) / q).collect();
    let r = distances(0.05, 0.1, 100);
    let given = Structure {
        q: &q,
        value: &value,
        sigma: None,
    };
    let (own, _) = transform(&given, &r, true).unwrap();
    let step = last / 20000.0;
    let expected: Vec<f64> = (r.iter())
        .map(|r| {
            let each = (1..20000).map(|i| {
                let q = step * f64::from(i);
                let x = PI * q / last;
                wave(q) * x.sin() / x * (q * r).sin()
            });
            2.0 / PI * step * each.sum::<f64>()
        })
        .collect();
    let off = apart(&expected, &own);
    assert!(off < 1.0e-4, "{off}");
}

#[test]
fn uncertainties_are_the_scatter_of_noisy_curves() {
    let q = distances(0.5, 0.05, 400);
    let sigma: Vec<f64> = q.iter().map(|q| 0.01 + 0.002 * q).collect();
    let r = [0.8, 2.0, 7.3, 20.0];
    let runs = 2000;
    let all = noise(runs * q.len());
    let mut squares = [0.0; 4];
    let mut errors = Vec::new();
    for run in all.chunks(q.len()) {
        let value: Vec<f64> = (run.iter().zip(&sigma)).map(|(e, s)| 1.0 + e * s).collect();
        let given = Structure {
            q: &q,
            value: &value,
            sigma: Some(&sigma),
        };
        let (own, own_errors) = transform(&given, &r, false).unwrap();
        (squares.iter_mut().zip(own)).for_each(|(sum, y)| *sum += y * y);
        errors = own_errors.unwrap();
    }
    for (square, error) in squares.iter().zip(&errors) {
        let ratio = (square / runs as f64).sqrt() / error;
        assert!((ratio - 1.0).abs() < 0.06, "{ratio}");
    }
}

#[test]
fn a_structure_function_that_is_none_is_refused() {
    let of = |q: &[f64], value: &[f64], sigma: Option<&[f64]>, r: &[f64]| {
        transform(&Structure { q, value, sigma }, r, false).is_err()
    };
    let (q, s, r) = ([1.0, 2.0], [1.0, 1.1], [1.0]);
    assert!(!of(&q, &s, Some(&[0.1, 0.1]), &r));
    assert!(of(&[], &[], None, &r));
    assert!(of(&[0.0, 2.0], &s, None, &r));
    assert!(of(&[2.0, 1.0], &s, None, &r));
    assert!(of(&q, &s[..1], None, &r));
    assert!(of(&q, &s, Some(&[0.1]), &r));
    assert!(of(&q, &[1.0, f64::NAN], None, &r));
    assert!(of(&q, &s, None, &[0.0]));
}

/// Solves a symmetric system, and gives the diagonal of its inverse.
fn solve(matrix: &[Vec<f64>], right: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = right.len();
    let mut rows: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            let unit = (0..n).map(|j| f64::from(u8::from(i == j)));
            let own = matrix[i].iter().copied();
            own.chain([right[i]]).chain(unit).collect()
        })
        .collect();
    for i in 0..n {
        let pivot = rows[i][i];
        rows[i].iter_mut().for_each(|v| *v /= pivot);
        let own = rows[i].clone();
        for (_, row) in rows.iter_mut().enumerate().filter(|(j, _)| *j != i) {
            let by = row[i];
            row.iter_mut().zip(&own).for_each(|(v, o)| *v -= by * o);
        }
    }
    let shifts = rows.iter().map(|row| row[n]).collect();
    (shifts, (0..n).map(|i| rows[i][n + 1 + i]).collect())
}

/// Normal deviates of a fixed sequence.
fn noise(count: usize) -> Vec<f64> {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    (0..count)
        .map(|_| (-2.0 * (1.0 - next()).ln()).sqrt() * (2.0 * PI * next()).cos())
        .collect()
}

#[test]
fn a_made_curve_refines_back_to_what_made_it() {
    let of = |cell: usize| Which::Structure {
        cell: std::array::from_fn(|k| f64::from(u8::from(k == cell))),
        atoms: Vec::new(),
    };
    let shift = |atom: usize, change: &dyn Fn(&mut Shift)| {
        let mut own = Shift {
            atom,
            ..Shift::default()
        };
        change(&mut own);
        Which::Structure {
            cell: [0.0; 6],
            atoms: vec![own],
        }
    };
    // What is refined, and how far off it starts.
    let refined = [
        (of(0), 0.02),
        (of(1), -0.02),
        (of(2), 0.02),
        (of(4), 0.3),
        (shift(2, &|s| s.xyz[0] = 1.0), 0.01),
        (shift(2, &|s| s.xyz[2] = 1.0), -0.01),
        (shift(3, &|s| s.occupancy = 1.0), -0.1),
        (shift(2, &|s| s.displacement[0] = 1.0), 0.004),
        (shift(3, &|s| s.displacement[0] = 1.0), -0.002),
        (Which::Delta2, -0.8),
        (Which::Qdamp, 0.02),
    ];
    let wanted: Vec<Which> = refined.iter().map(|(which, _)| which.clone()).collect();
    let r = distances(1.5, 0.05, 500);
    let truth = mixed();
    let terms = Terms {
        delta2: 1.5,
        qdamp: 0.05,
        qmax: Some(22.0),
        ..Terms::default()
    };
    let scale = 0.8;
    let made = calculate(&truth, &terms, &r, &[]).unwrap().value;
    let sigma = 0.01 * largest(&made);
    let observed: Vec<f64> = (made.iter().zip(noise(r.len())))
        .map(|(y, e)| scale * y + sigma * e)
        .collect();

    // By how much each is off its truth, the scale last.
    let mut off: Vec<f64> = refined.iter().map(|(_, by)| *by).collect();
    off.push(0.3);
    let mut errors = Vec::new();
    for _ in 0..12 {
        let (mut crystal, mut own) = (truth.clone(), terms);
        for (which, by) in wanted.iter().zip(&off) {
            (crystal, own) = moved(&crystal, &own, which, *by);
        }
        let factor = scale + off.last().unwrap();
        let Curve { value, slopes } = calculate(&crystal, &own, &r, &wanted).unwrap();
        let mut columns: Vec<Vec<f64>> = (slopes.iter())
            .map(|slope| slope.iter().map(|v| factor * v).collect())
            .collect();
        columns.push(value.clone());
        let left: Vec<f64> = (observed.iter().zip(&value))
            .map(|(o, v)| o - factor * v)
            .collect();
        let product = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(a, b)| a * b).sum() };
        let matrix: Vec<Vec<f64>> = (columns.iter())
            .map(|a| columns.iter().map(|b| product(a, b)).collect())
            .collect();
        let right: Vec<f64> = columns.iter().map(|a| product(a, &left)).collect();
        let (shifts, variances) = solve(&matrix, &right);
        off.iter_mut().zip(shifts).for_each(|(v, by)| *v += by);
        errors = variances.iter().map(|v| sigma * v.sqrt()).collect();
    }
    for (i, (off, error)) in off.iter().zip(&errors).enumerate() {
        println!("{i} {off:.1e} {error:.1e}");
        assert!(off.abs() < 3.5 * error, "{i}: {off} {error}");
    }
}

#[test]
fn what_has_no_curve_is_refused() {
    let r = distances(1.0, 0.1, 50);
    let of = |change: &dyn Fn(&mut Crystal, &mut Terms)| {
        let (mut crystal, mut terms) = (nickel(0.005), Terms::default());
        change(&mut crystal, &mut terms);
        calculate(&crystal, &terms, &r, &[]).is_err()
    };
    assert!(!of(&|_, _| {}));
    assert!(of(&|own, _| own.cell[4] = 185.0));
    assert!(of(&|own, _| own.atoms[1].equivalents = 0));
    assert!(of(&|own, _| own.atoms.clear()));
    assert!(of(&|own, _| own.atoms[..2]
        .iter_mut()
        .for_each(|a| a.weight = -10.3)));
    assert!(of(
        &|own, _| own.atoms[0].thermal = Thermal::Isotropic(-0.01)
    ));
    assert!(of(&|_, terms| terms.delta2 = 9.0));
    assert!(of(&|_, terms| terms.qmax = Some(0.0)));
    assert!(of(&|_, terms| terms.diameter = Some(-1.0)));
    assert!(of(&|_, terms| terms.degree = Some(4)));
    assert!(of(&|_, terms| terms.thickness = Some(0.0)));
    assert!(of(&|_, terms| {
        (terms.diameter, terms.thickness) = (Some(40.0), Some(20.0));
    }));
    assert!(of(&|_, terms| {
        (terms.diameter, terms.degree) = (Some(40.0), Some(2));
    }));
    let nickel = nickel(0.005);
    let new = |r: &[f64], wanted: &[Which]| calculate(&nickel, &Terms::default(), r, wanted);
    assert!(new(&[], &[]).is_err());
    assert!(new(&[0.0, 1.0], &[]).is_err());
    assert!(new(&[2.0, 1.0], &[]).is_err());
    assert!(new(&r, &[Which::Diameter]).is_err());
}

/// The peaks of the listed pairs and the mean density make the curve.
#[test]
fn listed_pairs_add_to_the_curve() {
    let (mut crystal, _) = everything();
    crystal.bound = vec![
        Bound {
            ends: [0, 3],
            cells: [0, -1, 0],
        },
        Bound {
            ends: [3, 0],
            cells: [0, 1, 0],
        },
    ];
    let terms = Terms {
        delta1: 0.2,
        ratio: 0.9,
        sharpening: Some(0.8),
        within: 2.5,
        qbroad: 0.03,
        ..Terms::default()
    };
    let listed = source::list(&crystal, &terms, &[0, 1, 2, 3], 14.0).unwrap();
    assert!(
        listed
            .windows(2)
            .all(|two| two[0].distance <= two[1].distance)
    );
    let factors: BTreeSet<bool> = listed.iter().map(|own| own.factor < 1.0).collect();
    assert_eq!(factors.len(), 2);
    let (volume, _) = reciprocal(crystal.cell);
    let count: f64 = crystal.atoms.iter().map(|a| a.occupancy).sum();
    let r = distances(1.0, 0.01, 1100);
    let made: Vec<f64> = (r.iter())
        .map(|r| {
            let of = |own: &source::Alike| {
                let shape = (-0.5 * (r - own.distance).powi(2) / own.square).exp();
                own.area / own.distance * shape / (2.0 * PI * own.square).sqrt()
            };
            listed.iter().map(of).sum::<f64>() - 4.0 * PI * r * count / volume
        })
        .collect();
    let curve = calculate(&crystal, &terms, &r, &[]).unwrap().value;
    let off = apart(&curve, &made);
    assert!(off < 1.0e-5, "{off}");
}

#[test]
fn pairs_of_no_mean_scattering_length_are_refused() {
    let mut own = nickel(0.002);
    own.atoms[..2].iter_mut().for_each(|a| a.weight = -10.3);
    let found = source::list(&own, &Terms::default(), &[0, 1, 2, 3], 5.0);
    let error = found.map(|list| list.len()).unwrap_err();
    assert!(error.contains("mean scattering length"), "{error}");
}

#[test]
fn pairs_alike_by_symmetry_are_listed_once() {
    let mut own = nickel(0.002);
    let list = |crystal: &Crystal, sites: &[usize]| {
        let found = source::list(crystal, &Terms::default(), sites, 5.0).unwrap();
        let told = |own: &source::Alike| [own.distance, own.count, own.area];
        found.iter().map(told).collect::<Vec<_>>()
    };
    let near = 3.524 / 2.0_f64.sqrt();
    let wanted = [(1.0, 12.0), (2.0, 6.0), (3.0, 24.0), (4.0, 12.0)];
    let right = |found: Vec<[f64; 3]>| {
        assert_eq!(found.len(), 4, "{found:?}");
        for ([distance, count, area], (n, around)) in found.into_iter().zip(wanted) {
            assert!((distance - near * f64::sqrt(n)).abs() < 1.0e-9);
            assert!((count - 2.0 * around).abs() < 1.0e-9, "{count}");
            assert!((area - around).abs() < 1.0e-9, "{area}");
        }
    };
    right(list(&own, &[0; 4]));
    for (atom, equivalents) in own.atoms.iter_mut().zip([4, 0, 0, 0]) {
        atom.equivalents = equivalents;
    }
    right(list(&own, &[0; 4]));
}
