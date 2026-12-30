//! Faulted stacks against the ordinary phase, all sequences of short stacks, layers at random and
//! the peak shifts of B. E. Warren, X-ray Diffraction (1969), ch. 13.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use braggfit::engine::*;
use braggfit::io::Pattern;

#[path = "../../src/engine/faults.rs"]
mod source;
use source::{
    Atom, Count, FACTOR_STEP, Factor, Factors, Grid, Powder, Rods, Spread, Stacking, Thermal,
    Transition, Which,
};

const WAVELENGTH: f64 = 1.54;
const FWHM: f64 = 0.4;
const THIRD: f64 = 1.0 / 3.0;

fn atom(xyz: [f64; 3], u: f64) -> Atom {
    Atom {
        xyz,
        occupancy: 1.0,
        thermal: Thermal::Isotropic(u),
    }
}

fn next(from: usize, to: usize, probability: Option<f64>, x: f64) -> Transition {
    Transition {
        from,
        to,
        probability,
        shift: [x, -x, 1.0],
        spread: Spread::default(),
    }
}

fn add(rods: &Rods) -> Powder {
    let mut sum = rods.rod(0);
    for i in 1..rods.len() {
        let own = rods.rod(i);
        let columns = sum.slopes.iter_mut().zip(&own.slopes);
        for (sum, own) in columns.chain([(&mut sum.strength, &own.strength)]) {
            sum.iter_mut().zip(own).for_each(|(sum, own)| *sum += own);
        }
    }
    sum
}

fn grid(top: f64) -> Grid {
    let step = 2.0e-4;
    let start = 0.06;
    Grid {
        factors: FACTOR_STEP,
        start,
        step,
        count: ((top - start) / step) as usize,
    }
}

fn angles() -> Vec<f64> {
    (0..1000).map(|i| 12.0 + 0.1 * f64::from(i)).collect()
}

/// The neutron pattern of strengths on a grid, with Gaussian lines of [`FWHM`].
fn folded(grid: &Grid, strength: &[f64]) -> Vec<f64> {
    let sigma = FWHM / (8.0 * 2.0_f64.ln()).sqrt();
    let mut y = vec![0.0; angles().len()];
    for (k, strength) in strength.iter().enumerate() {
        let sin = 0.5 * WAVELENGTH * (grid.start + grid.step * k as f64);
        if sin >= 0.95 {
            break;
        }
        let theta = sin.asin();
        let area = strength / (sin * sin * theta.cos());
        for (y, x) in y.iter_mut().zip(angles()) {
            let u = (x - 2.0 * theta.to_degrees()) / sigma;
            if u.abs() < 9.0 {
                *y += area * (-0.5 * u * u).exp() / (sigma * (2.0 * PI).sqrt());
            }
        }
    }
    y
}

fn length(element: &str) -> f64 {
    match tabulated_length(element, None) {
        TabulatedLength::Agreed(length) | TabulatedLength::Disputed(length, _) => length,
        TabulatedLength::Refused(reason) => panic!("{reason}"),
    }
}

fn neutrons(lengths: &[f64]) -> impl Fn(&[f64]) -> Result<Factors, String> {
    let own: Vec<Factor> = (lengths.iter())
        .map(|&b| Factor {
            value: [b, 0.0],
            slope: [0.0; 2],
        })
        .collect();
    move |s| Ok(vec![own.clone(); s.len()])
}

/// Pattern of a faulted phase.
fn layered(stacking: &Stacking, lengths: &[f64]) -> Vec<f64> {
    let grid = grid(1.26);
    let rods = Rods::new(stacking, grid, &neutrons(lengths), &[]).unwrap();
    folded(&grid, &add(&rods).strength)
}

/// Pattern of the engine, over the square of the number of layers in the cell.
fn ordinary(
    cell: [f64; 6],
    group: &str,
    sites: &[(&str, [f64; 3], f64)],
    layers: f64,
    turbostratic: Option<u32>,
) -> Vec<f64> {
    let [a, b, c, alpha, beta, gamma] = cell;
    let mut text = format!(
        "data_g\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n\
         _cell_angle_alpha {alpha}\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         _symmetry_space_group_name_H-M '{group}'\nloop_\n_atom_site_label\n\
         _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         _atom_site_U_iso_or_equiv\n"
    );
    for (i, (element, [x, y, z], u)) in sites.iter().enumerate() {
        text += &format!("{element}{i} {element} {x} {y} {z} {u}\n");
    }
    let phase = Phase::from_cif_text("g", text.into()).unwrap();
    let mut terms: Vec<Arc<dyn Term>> = Vec::new();
    if let Some(count) = turbostratic {
        let term = Turbostratic::new(0, &phase, CellAxis::C, count).unwrap();
        terms.push(Arc::new(term));
    }
    let setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![100.0; angles().len()],
            sigma: None,
            two_theta: angles(),
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(WAVELENGTH)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase],
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 0,
        terms,
    };
    let mut params = initial_parameters(&setup).unwrap();
    for (name, value) in [
        ("g/scale", 1.0 / (layers * layers)),
        ("pattern/U", 0.0),
        ("pattern/V", 0.0),
        ("pattern/W", FWHM * FWHM / (8.0 * 2.0_f64.ln())),
        ("pattern/X", 0.0),
        ("pattern/Y", 0.0),
    ] {
        params.get_mut(name).unwrap().value = value;
    }
    calculate(&setup, &params).unwrap().calculated
}

/// Engine's units over those of [`folded`], from one layer straight above the other.
fn unit() -> f64 {
    let cell = [3.0, 3.0, 4.0, 90.0, 90.0, 120.0];
    let engine = ordinary(cell, "P 1", &[("Cu", [0.0; 3], 0.01)], 1.0, None);
    let own = Stacking {
        cell,
        contents: vec![vec![atom([0.0; 3], 0.01)]],
        layers: vec![0],
        transitions: vec![next(0, 0, None, 0.0)],
        count: Count::Infinite,
        width: None,
    };
    let own = layered(&own, &[length("Cu")]);
    let ratio = engine.iter().sum::<f64>() / own.iter().sum::<f64>();
    let off = apart(&engine, &own.iter().map(|y| y * ratio).collect::<Vec<_>>());
    assert!(off < 1.0e-4, "{off}");
    ratio
}

fn apart(one: &[f64], other: &[f64]) -> f64 {
    let largest = one.iter().copied().fold(0.0, f64::max);
    let each = one.iter().zip(other).map(|(a, b)| (a - b).abs());
    each.fold(0.0, f64::max) / largest
}

const COPPER: f64 = 3.615;

fn copper(faults: f64, count: Count) -> Stacking {
    let a = COPPER / 2.0_f64.sqrt();
    let c = COPPER / 3.0_f64.sqrt();
    Stacking {
        cell: [a, a, c, 90.0, 90.0, 120.0],
        contents: vec![vec![atom([0.0; 3], 0.007)]],
        layers: vec![0],
        transitions: vec![next(0, 0, None, THIRD), next(0, 0, Some(faults), -THIRD)],
        count,
        width: None,
    }
}

#[test]
fn without_faults_the_pattern_is_that_of_the_ordinary_phase() {
    let unit = unit();
    let compare = |engine: Vec<f64>, own: Vec<f64>| {
        let own: Vec<f64> = own.iter().map(|y| y * unit).collect();
        let off = apart(&engine, &own);
        assert!(off < 1.0e-4, "{off}");
    };
    let cell = [COPPER, COPPER, COPPER, 90.0, 90.0, 90.0];
    let cubic = ordinary(cell, "F m -3 m", &[("Cu", [0.0; 3], 0.007)], 4.0, None);
    let own = layered(&copper(0.0, Count::Infinite), &[length("Cu")]);
    compare(cubic, own);

    // Wurtzite: two layer types that differ by a turn, each always followed by the other.
    let [a, c, u] = [3.82, 6.26, 0.375];
    let sites = [
        ("Zn", [THIRD, 2.0 * THIRD, 0.0], 0.01),
        ("S", [THIRD, 2.0 * THIRD, u], 0.012),
    ];
    let engine = ordinary([a, a, c, 90.0, 90.0, 120.0], "P 63 m c", &sites, 2.0, None);
    let layer = |x: f64| vec![atom([x, -x, 0.0], 0.01), atom([x, -x, 2.0 * u], 0.012)];
    let own = Stacking {
        cell: [a, a, c / 2.0, 90.0, 90.0, 120.0],
        contents: vec![layer(THIRD), layer(-THIRD)],
        layers: vec![0, 1],
        transitions: vec![next(0, 1, None, 0.0), next(1, 0, None, 0.0)],
        count: Count::Infinite,
        width: None,
    };
    let [zinc, sulfur] = [length("Zn"), length("S")];
    compare(engine, layered(&own, &[zinc, sulfur, zinc, sulfur]));
}

const HEIGHTS: [(&str, [f64; 3], f64); 3] = [
    ("Si", [0.1, 0.2, 0.0], 0.01),
    ("Al", [0.45, 0.6, 0.3], 0.01),
    ("O", [0.8, 0.3, 0.47], 0.01),
];

#[test]
fn shifts_at_random_are_the_turbostratic_layers() {
    let cell = [3.5, 4.2, 7.0, 90.0, 90.0, 95.0];
    let long = 160;
    let mut tall = cell;
    tall[2] *= f64::from(long);
    let mut sites = HEIGHTS;
    for (_, xyz, _) in &mut sites {
        xyz[2] /= f64::from(long);
    }
    // The layer in the long cell is the only one, and the sum over l has `long` points.
    let engine = ordinary(tall, "P 1", &sites, f64::from(long).sqrt(), Some(long));
    let mut any = next(0, 0, None, 0.0);
    any.spread = Spread::Plane([1.0e4, 0.0]);
    let own = Stacking {
        cell,
        contents: vec![HEIGHTS.map(|(_, xyz, u)| atom(xyz, u)).to_vec()],
        layers: vec![0],
        transitions: vec![any],
        count: Count::Infinite,
        width: None,
    };
    let unit = unit();
    let own = layered(&own, &HEIGHTS.map(|(element, ..)| length(element)));
    let own: Vec<f64> = own.iter().map(|y| y * unit).collect();
    let off = apart(&engine, &own);
    assert!(off < 1.0e-4, "{off}");
}

/// Of the atoms of [`mixed`], with anomalous parts.
fn waves(s: f64) -> [Factor; 4] {
    [
        [14.0, 3.0, 0.2, 0.9],
        [8.0, 5.0, 0.1, 0.3],
        [30.0, 2.0, -1.5, 2.2],
        [11.0, 4.0, 0.0, 0.1],
    ]
    .map(|[f, b, f1, f2]| {
        let value = f * (-b * s * s).exp();
        Factor {
            value: [value + f1, f2],
            slope: [-2.0 * b * s * value, 0.0],
        }
    })
}

fn mixed(count: Count) -> Stacking {
    let link = |from, to, probability, shift, spread| Transition {
        from,
        to,
        probability,
        shift,
        spread: Spread::Plane(spread),
    };
    let mut first = atom([0.1, 0.2, 0.05], 0.01);
    first.occupancy = 0.8;
    let mut second = atom([0.6, 0.35, 0.4], 0.0);
    second.thermal = Thermal::Anisotropic([0.01, 0.02, 0.015, 0.002, -0.001, 0.004]);
    let mut turned = link(1, 1, Some(0.15), [0.0, 0.0, 1.2], [0.0, 0.0]);
    turned.spread = Spread::Tensor([0.03, 0.012, 0.02, 0.004, -0.007, 0.01]);
    Stacking {
        cell: [4.1, 5.2, 6.3, 82.0, 97.0, 105.0],
        contents: vec![
            vec![first, second],
            vec![atom([0.0, 0.5, 0.1], 0.02), atom([0.3, 0.7, 0.3], 0.008)],
        ],
        layers: vec![0, 1, 0],
        transitions: vec![
            link(0, 0, Some(0.2), [0.1, 0.3, 0.9], [0.0, 0.0]),
            link(0, 1, Some(0.5), [0.25, 0.0, 1.1], [0.02, 0.01]),
            link(0, 2, None, [0.0, 0.4, 1.0], [0.0, 0.0]),
            link(1, 0, None, [0.4, 0.2, 1.0], [0.0, 0.03]),
            turned,
            link(1, 1, Some(0.25), [0.5, 0.0, 1.05], [0.01, 0.0]),
            link(2, 1, None, [0.1, 0.1, 1.0], [0.0, 0.0]),
        ],
        count,
        width: None,
    }
}

fn general(stacking: &Stacking, wanted: &[Which]) -> Rods {
    let factors = |s: &[f64]| Ok(s.iter().map(|&s| waves(s).to_vec()).collect());
    let grid = Grid {
        factors: FACTOR_STEP,
        start: 0.08,
        step: 5.0e-4,
        count: 1300,
    };
    Rods::new(stacking, grid, &factors, wanted).unwrap()
}

/// Volume and reciprocal axes of a cell, in Cartesian coordinates.
fn axes([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [[f64; 3]; 3] {
    let [ca, cb, cg] = [alpha, beta, gamma].map(|v: f64| v.to_radians().cos());
    let sg = gamma.to_radians().sin();
    let y = (ca - cb * cg) / sg;
    let own = [
        [a, 0.0, 0.0],
        [b * cg, b * sg, 0.0],
        [c * cb, c * y, c * (1.0 - cb * cb - y * y).sqrt()],
    ];
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let volume = own[0][0] * own[1][1] * own[2][2];
    [(1, 2), (2, 0), (0, 1)].map(|(i, j)| cross(own[i], own[j]).map(|v| v / volume))
}

/// Shares of the layer types by following the stack for long.
fn shares(stacking: &Stacking) -> Vec<f64> {
    let types = stacking.layers.len();
    let mut now = vec![1.0 / types as f64; types];
    for _ in 0..500 {
        let mut then = vec![0.0; types];
        for own in &stacking.transitions {
            then[own.to] += now[own.from] * chance(stacking, own);
        }
        now = then;
    }
    now
}

fn chance(stacking: &Stacking, own: &Transition) -> f64 {
    let others = stacking.transitions.iter().filter(|o| o.from == own.from);
    let others = others.filter_map(|o| o.probability);
    own.probability.unwrap_or(1.0 - others.sum::<f64>())
}

/// Mean over every sequence of `count` layers, or of the one that is given, of the |amplitude|² per
/// layer.
fn by_sequences(stacking: &Stacking, count: usize, hkl: [f64; 3]) -> f64 {
    let reciprocal = axes(stacking.cell);
    let s: [f64; 3] = std::array::from_fn(|x| (0..3).map(|i| hkl[i] * reciprocal[i][x]).sum());
    let square: f64 = s.iter().map(|v| v * v).sum();
    let long = reciprocal.map(|v| v.iter().map(|x| x * x).sum::<f64>().sqrt());
    let through = |u: [f64; 6]| {
        let [h, k, l] = [0, 1, 2].map(|i| hkl[i] * long[i]);
        h * h * u[0]
            + k * k * u[1]
            + l * l * u[2]
            + 2.0 * (k * l * u[3] + h * l * u[4] + h * k * u[5])
    };
    let phase = |r: [f64; 3]| TAU * hkl.iter().zip(r).map(|(h, x)| h * x).sum::<f64>();
    let factors = waves(0.5 * square.sqrt());
    let amplitudes: Vec<[f64; 2]> = (stacking.layers.iter())
        .map(|&content| {
            let mut sum = [0.0; 2];
            for (own, f) in stacking.contents[content]
                .iter()
                .zip(&factors[2 * content..])
            {
                let exponent = match own.thermal {
                    Thermal::Isotropic(u) => u * square,
                    Thermal::Anisotropic(u) => through(u),
                };
                let size = own.occupancy * (-2.0 * PI * PI * exponent).exp();
                let (sin, cos) = phase(own.xyz).sin_cos();
                sum[0] += size * (f.value[0] * cos - f.value[1] * sin);
                sum[1] += size * (f.value[0] * sin + f.value[1] * cos);
            }
            sum
        })
        .collect();
    // c* is along z, so that the layers are across it.
    let normal = s[2] * s[2];
    let mut sum = 0.0;
    let mut open: Vec<_> = (shares(stacking).into_iter().enumerate())
        .map(|(i, share)| (share, vec![(i, 0.0, 0.0)]))
        .collect();
    let given = match &stacking.count {
        Count::Given(first, steps) => {
            open = vec![(1.0, vec![(*first, 0.0, 0.0)])];
            Some(steps)
        }
        _ => None,
    };
    while let Some((weight, stack)) = open.pop() {
        if stack.len() < count {
            let &(last, at, blur) = stack.last().unwrap();
            for (t, own) in stacking.transitions.iter().enumerate() {
                let chance = match given {
                    Some(steps) if steps[stack.len() - 1] == t => 1.0,
                    None if own.from == last => chance(stacking, own),
                    _ => continue,
                };
                let more = match own.spread {
                    Spread::Plane([within, along]) => within * (square - normal) + along * normal,
                    Spread::Tensor(u) => through(u),
                };
                let more = 2.0 * PI * PI * more;
                let mut longer = stack.clone();
                longer.push((own.to, at + phase(own.shift), blur + more));
                open.push((weight * chance, longer));
            }
            continue;
        }
        for &(i, at, blur) in &stack {
            for &(j, other, more) in &stack {
                let ([a, b], [c, d]) = (amplitudes[i], amplitudes[j]);
                let (sin, cos) = (other - at).sin_cos();
                let pair = (a * c + b * d) * cos - (a * d - b * c) * sin;
                sum += weight * pair * (-(more - blur).abs()).exp();
            }
        }
    }
    sum / count as f64
}

const POINTS: [[f64; 3]; 5] = [
    [1.0, 0.0, 0.37],
    [0.0, 0.0, 1.02],
    [-1.0, 2.0, 1.71],
    [2.0, 1.0, -0.83],
    [0.0, -1.0, 2.0],
];

#[test]
fn short_stacks_are_the_sum_over_all_sequences() {
    for count in 1..=7 {
        let stacking = mixed(Count::Exactly(count));
        let rods = general(&stacking, &[]);
        for hkl in POINTS {
            let [own, direct] = [
                rods.at(hkl)[0],
                by_sequences(&stacking, count as usize, hkl),
            ];
            assert!(
                (own / direct - 1.0).abs() < 1.0e-7,
                "{count} {hkl:?}: {own} {direct}"
            );
        }
    }
}

#[test]
fn a_given_order_is_the_sum_over_its_layers() {
    for steps in [vec![], vec![2, 6, 5, 4, 3, 0, 1], vec![0, 0, 0], vec![1, 3]] {
        let count = steps.len() + 1;
        let stacking = mixed(Count::Given(0, steps));
        let rods = general(&stacking, &[]);
        for hkl in POINTS {
            let [own, direct] = [rods.at(hkl)[0], by_sequences(&stacking, count, hkl)];
            // Four layers of a half period each cancel at the last point.
            assert!(
                (own - direct).abs() < 1.0e-9 * direct.max(1.0),
                "{count} {hkl:?}: {own} {direct}"
            );
        }
    }
}

/// A stack that may end after any layer is a mixture of stacks of all lengths.
#[test]
fn stacks_of_a_mean_length_are_a_mixture() {
    let mean = 4.0;
    let own = general(&mixed(Count::Mean(mean)), &[]);
    let on: f64 = 1.0 - 1.0 / mean;
    let mut sums = [0.0; POINTS.len()];
    for count in 1..=120 {
        let part = general(&mixed(Count::Exactly(count)), &[]);
        let weight = on.powi(count as i32 - 1) / mean * f64::from(count) / mean;
        for (sum, hkl) in sums.iter_mut().zip(POINTS) {
            *sum += weight * part.at(hkl)[0];
        }
    }
    for (sum, hkl) in sums.into_iter().zip(POINTS) {
        assert!((sum / own.at(hkl)[0] - 1.0).abs() < 1.0e-9, "{hkl:?}");
    }
}

/// The parameters of [`mixed`] and the change of each.
fn moved(stacking: &Stacking, which: Which, by: f64) -> Stacking {
    let mut own = stacking.clone();
    match which {
        Which::Cell(i) => own.cell[i] += by,
        Which::Position(c, a, axis) => own.contents[c][a].xyz[axis] += by,
        Which::Occupancy(c, a) => own.contents[c][a].occupancy += by,
        Which::Displacement(c, a, i) => match &mut own.contents[c][a].thermal {
            Thermal::Isotropic(u) => *u += by,
            Thermal::Anisotropic(u) => u[i] += by,
        },
        Which::Probability(t) => *own.transitions[t].probability.as_mut().unwrap() += by,
        Which::Shift(t, axis) => own.transitions[t].shift[axis] += by,
        Which::Spread(t, i) => own.transitions[t].spread.values_mut()[i] += by,
        Which::Count => match &mut own.count {
            Count::Mean(mean) => *mean += by,
            _ => unreachable!(),
        },
        Which::Width(i) => own.width.as_mut().unwrap()[i] += by,
    }
    own
}

fn all() -> Vec<Which> {
    let mut all: Vec<Which> = (0..6).map(Which::Cell).collect();
    for (c, a) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
        all.extend((0..3).map(|axis| Which::Position(c, a, axis)));
        all.push(Which::Occupancy(c, a));
        all.extend((0..if (c, a) == (0, 1) { 6 } else { 1 }).map(|i| Which::Displacement(c, a, i)));
    }
    all.extend([0, 1, 4, 5].map(Which::Probability));
    for t in 0..7 {
        all.extend((0..3).map(|axis| Which::Shift(t, axis)));
    }
    all.extend([(1, 0), (1, 1), (3, 1), (5, 0)].map(|(t, i)| Which::Spread(t, i)));
    all.extend((0..6).map(|i| Which::Spread(4, i)));
    all
}

#[test]
fn slopes_are_those_of_differences() {
    for count in [
        Count::Exactly(1),
        Count::Exactly(6),
        Count::Exactly(13),
        Count::Mean(5.5),
        Count::Given(1, vec![3, 1, 5, 3, 2, 6, 4, 3, 0]),
    ] {
        let mut wanted = all();
        if let Count::Given(..) = count {
            wanted.retain(|which| !matches!(which, Which::Probability(_)));
        }
        if count == Count::Mean(5.5) {
            wanted.push(Which::Count);
        }
        let stacking = mixed(count.clone());
        let rods = general(&stacking, &wanted);
        for (at, &which) in wanted.iter().enumerate() {
            let step = 1.0e-5;
            let [up, down] = [step, -step].map(|by| general(&moved(&stacking, which, by), &[]));
            for hkl in POINTS {
                let own = rods.at(hkl);
                let slope = (up.at(hkl)[0] - down.at(hkl)[0]) / (2.0 * step);
                let off = (slope - own[1 + at]).abs();
                assert!(
                    off < 1.0e-6 * (slope.abs() + own[0]),
                    "{count:?} {which:?} {hkl:?}: {slope} {}",
                    own[1 + at]
                );
            }
        }
    }
}

/// The slopes of the powder, the cell moving the points of the rods, once it has a line width.
#[test]
fn slopes_of_the_powder_are_those_of_differences() {
    let mut wanted: Vec<Which> = (0..6).map(Which::Cell).collect();
    wanted.extend([
        Which::Probability(1),
        Which::Shift(3, 2),
        Which::Position(1, 0, 2),
    ]);
    wanted.push(Which::Count);
    let mut stacking = mixed(Count::Mean(5.5));
    compare_slopes(&stacking, &wanted);
    stacking.width = Some([90.0, 140.0]);
    wanted.extend([0, 1].map(Which::Width));
    compare_slopes(&stacking, &wanted);
}

#[test]
fn a_rod_moves_aside_with_the_cell() {
    let wanted: Vec<Which> = (0..6).map(Which::Cell).collect();
    let stacking = mixed(Count::Infinite);
    let rods = general(&stacking, &wanted);
    let step = 1.0e-5;
    for (at, &which) in wanted.iter().enumerate() {
        let [up, down] = [step, -step].map(|by| general(&moved(&stacking, which, by), &[]));
        for rod in 0..12 {
            let slope = (up.aside(rod).0 - down.aside(rod).0) / (2.0 * step);
            let (aside, slopes) = rods.aside(rod);
            assert!((slope - slopes[at]).abs() < 1.0e-6 * (aside + 1.0e-3));
        }
    }
}

fn compare_slopes(stacking: &Stacking, wanted: &[Which]) {
    let wide = |strength: &[f64]| -> Vec<f64> {
        let centers = (40..660).step_by(10);
        let value = |center: usize| {
            let near = strength.iter().enumerate().map(|(k, y)| {
                let u = (k as f64 - center as f64) / 6.0;
                y * (-0.5 * u * u).exp()
            });
            near.sum()
        };
        centers.map(value).collect()
    };
    let own = add(&general(stacking, wanted));
    for (&which, slope) in wanted.iter().zip(&own.slopes) {
        let step = 1.0e-4;
        let [up, down] =
            [step, -step].map(|by| wide(&add(&general(&moved(stacking, which, by), &[])).strength));
        let differences = up.iter().zip(&down).map(|(a, b)| (a - b) / (2.0 * step));
        let differences: Vec<f64> = differences.collect();
        let largest = differences.iter().map(|v| v.abs()).fold(0.0, f64::max);
        for (slope, difference) in wide(slope).iter().zip(&differences) {
            let off = (slope - difference).abs() / largest;
            assert!(off < 1.0e-3, "{which:?}: {off}");
        }
    }
}

/// One layer of one atom in a cell: Debye's sum over its pairs, whose number falls with their
/// distance r as exp(−2r/W).
#[test]
fn a_layer_of_finite_width_scatters_as_its_pairs() {
    let cell: [f64; 6] = [3.1, 4.3, 5.0, 90.0, 90.0, 104.0];
    let direct = [[cell[0], 0.0], {
        let (sin, cos) = cell[5].to_radians().sin_cos();
        [cell[1] * cos, cell[1] * sin]
    }];
    let volume = cell[0] * direct[1][1] * cell[2];
    let width = 40.0_f64;
    let own = Stacking {
        cell,
        contents: vec![vec![atom([0.0; 3], 0.0)]],
        layers: vec![0],
        transitions: vec![Transition {
            from: 0,
            to: 0,
            probability: None,
            shift: [0.0, 0.0, 1.0],
            spread: Spread::default(),
        }],
        count: Count::Exactly(1),
        width: Some([width; 2]),
    };
    let grid = Grid {
        factors: FACTOR_STEP,
        start: 0.05,
        step: 5.0e-4,
        count: 1400,
    };
    let rods = Rods::new(&own, grid, &neutrons(&[1.0]), &[]).unwrap();
    let found = add(&rods).strength;
    let mut pairs = Vec::new();
    for m in -200..=200 {
        for n in -150..=150 {
            let [m, n] = [m, n].map(f64::from);
            let [x, y] = [0, 1].map(|i| m * direct[0][i] + n * direct[1][i]);
            let r = x.hypot(y);
            if r > 0.0 && r < 14.0 * width {
                pairs.push(r);
            }
        }
    }
    for k in (100..1300).step_by(47).skip(5) {
        let q = grid.start + grid.step * k as f64;
        let term = |r: &f64| {
            let phase = std::f64::consts::TAU * q * r;
            (-2.0 * r / width).exp() * phase.sin() / phase
        };
        let sum = 1.0 + pairs.iter().map(term).sum::<f64>();
        let truth = sum * 4.0 * std::f64::consts::PI * q * q * grid.step * volume;
        let off = found[k] / truth - 1.0;
        // What the tails of the rods beyond the end of the calculation would add.
        assert!(off.abs() < 0.02, "{q}: {off}");
    }
}

#[test]
fn very_wide_layers_are_those_without_an_end() {
    let mut stacking = mixed(Count::Mean(5.5));
    let without = add(&general(&stacking, &[])).strength;
    stacking.width = Some([1.0e5; 2]);
    let with = add(&general(&stacking, &[])).strength;
    let line = |of: &[f64], at: usize| of[at - 20..at + 20].iter().sum::<f64>();
    for at in (40..1240).step_by(20) {
        let off = line(&with, at) / line(&without, at) - 1.0;
        assert!(off.abs() < 3.0e-3, "{at}: {off}");
    }
}

/// Warren's shift of a line of a face-centred cubic metal with deformation faults of small
/// probability α: Δ2θ = 90√3 α tan θ G / π², in degrees, G by line.
#[test]
fn few_deformation_faults_shift_the_lines_of_copper_as_warren_says() {
    let faults = 1.0e-4;
    let grid = grid(1.26);
    let of = |faults: f64| {
        let stacking = copper(faults, Count::Infinite);
        let rods = Rods::new(&stacking, grid, &neutrons(&[length("Cu")]), &[]).unwrap();
        add(&rods).strength
    };
    let [with, without] = [of(faults), of(0.0)];
    let lines = [
        ([1.0, 1.0, 1.0], 0.25),
        ([2.0, 0.0, 0.0], -0.5),
        ([2.0, 2.0, 0.0], 0.25),
        ([3.0, 1.0, 1.0], -1.0 / 11.0),
        ([2.0, 2.0, 2.0], -0.125),
        ([4.0, 0.0, 0.0], 0.25),
    ];
    for (hkl, by) in lines {
        let center = hkl.iter().map(|v| v * v).sum::<f64>().sqrt() / COPPER;
        // Position of the maximum of the line folded with a Gaussian much wider than the faults
        // make it, which is where its slope is 0.
        let sigma = 0.0025;
        let shift = |strength: &[f64]| {
            let mut sums = [0.0; 2];
            for (k, y) in strength.iter().enumerate() {
                let u = (grid.start + grid.step * k as f64 - center) / sigma;
                let weight = y * (-0.5 * u * u).exp();
                sums[0] += weight * u;
                sums[1] += weight * (1.0 - u * u);
            }
            sigma * sums[0] / sums[1]
        };
        let moved = (shift(&with) - shift(&without)) / center;
        // Δ(1/d) d = Δθ / tan θ
        let own = 2.0 * moved.to_degrees();
        let warren = 90.0 * 3.0_f64.sqrt() * faults / (PI * PI) * by;
        assert!((own / warren - 1.0).abs() < 0.02, "{hkl:?}: {own} {warren}");
    }
}

/// Peaks far below a step keep their area, their place and the slopes of both, wherever the points
/// of the grid fall.
#[test]
fn sharp_peaks_do_not_feel_the_grid() {
    let step = 2.0e-4;
    let wanted = [
        Which::Cell(0),
        Which::Cell(2),
        Which::Shift(0, 0),
        Which::Shift(0, 2),
    ];
    // 0 0 1 and 1 0 1 with 1 0 -1 of the layers: 1 1 1 and 2 0 0 of the cube.
    let c = COPPER / 3.0_f64.sqrt();
    for (center, b, size) in [
        (1.0 / c, length("Cu"), 8.0),
        (2.0 / COPPER, length("Cu"), 6.0),
    ] {
        let area = size * (-4.0 * PI * PI * 0.007 * center * center).exp() * b * b;
        for faults in [0.0, 0.05] {
            let of = |fraction: f64, stacking: &Stacking, wanted: &[Which]| {
                let grid = Grid {
                    factors: FACTOR_STEP,
                    start: center - (100.0 + fraction) * step,
                    step,
                    count: 201,
                };
                let rods = Rods::new(stacking, grid, &neutrons(&[b]), wanted).unwrap();
                let sum = add(&rods);
                let at = move |k: usize| grid.start + step * k as f64 - center;
                // Folded with a line of 5 steps, at some places.
                let folded = move |values: &[f64]| -> Vec<f64> {
                    let sigma = 5.0 * step / (8.0 * 2.0_f64.ln()).sqrt();
                    let places = (-8..=8).map(|i| 0.7 * step * f64::from(i));
                    let own = places.map(|place| {
                        let all = values.iter().enumerate();
                        all.map(|(k, y)| y * (-0.5 * ((at(k) - place) / sigma).powi(2)).exp())
                            .sum()
                    });
                    own.collect()
                };
                let moments = [0, 1].map(|power| -> f64 {
                    let all = sum.strength.iter().enumerate();
                    all.map(|(k, y)| y * at(k).powi(power)).sum()
                });
                let slopes: Vec<_> = sum.slopes.iter().map(|own| folded(own)).collect();
                (moments, folded(&sum.strength), slopes)
            };
            let stacking = copper(faults, Count::Infinite);
            let (_, first, slopes) = of(0.0, &stacking, &wanted);
            // Some slopes are 0 by symmetry.
            let least = 0.02 * first.iter().copied().fold(0.0, f64::max) / step;
            for fraction in [0.1, 0.25, 0.5, 0.8] {
                let ([sum, moment], folded, others) = of(fraction, &stacking, &wanted);
                if faults == 0.0 {
                    assert!((sum / area - 1.0).abs() < 1.0e-3, "{sum} {area}");
                    assert!(
                        (moment / sum / step).abs() < 1.0e-2,
                        "{}",
                        moment / sum / step
                    );
                }
                let off = apart(&first, &folded);
                assert!(off < 2.0e-3, "{center} {faults} {fraction}: {off}");
                for ((which, one), other) in wanted.iter().zip(&slopes).zip(&others) {
                    let largest = one.iter().map(|v| v.abs()).fold(least, f64::max);
                    let off = one.iter().zip(other).map(|(a, b)| (a - b).abs());
                    let off = off.fold(0.0, f64::max) / largest;
                    assert!(
                        off < 3.0e-2,
                        "{center} {faults} {fraction} {which:?}: {off}"
                    );
                }
            }
            for (&which, slope) in wanted.iter().zip(&slopes) {
                let by = 3.0e-6;
                let [up, down] = [by, -by].map(|by| of(0.3, &moved(&stacking, which, by), &[]).1);
                let largest = slope.iter().map(|v| v.abs()).fold(least, f64::max);
                for ((up, down), slope) in up.iter().zip(&down).zip(slope) {
                    let off = ((up - down) / (2.0 * by) - slope).abs() / largest;
                    assert!(off < 3.0e-2, "{center} {faults} {which:?}: {off}");
                }
            }
        }
    }
}

#[test]
fn six_numbers_that_spread_evenly_are_the_two() {
    let two = mixed(Count::Mean(5.5));
    let reciprocal = axes(two.cell);
    let dot = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let mut six = two.clone();
    for own in &mut six.transitions {
        if let Spread::Plane([within, normal]) = own.spread {
            let tensor = [[0, 0], [1, 1], [2, 2], [1, 2], [0, 2], [0, 1]].map(|[i, j]| {
                // c* is along z.
                let (a, b) = (reciprocal[i], reciprocal[j]);
                let across = a[2] * b[2];
                (within * (dot(a, b) - across) + normal * across) / (dot(a, a) * dot(b, b)).sqrt()
            });
            own.spread = Spread::Tensor(tensor);
        }
    }
    let cells: Vec<Which> = (0..6).map(Which::Cell).collect();
    let [one, other] = [&two, &six].map(|own| general(own, &[]));
    let away = |own: &Stacking| add(&general(own, &cells)).strength;
    for hkl in POINTS {
        let [one, other] = [&one, &other].map(|own| own.at(hkl)[0]);
        assert!((one - other).abs() < 1.0e-9 * one, "{hkl:?}: {one} {other}");
    }
    let (one, other) = (away(&two), away(&six));
    let largest = one.iter().copied().fold(0.0, f64::max);
    for (one, other) in one.iter().zip(&other) {
        assert!((one - other).abs() < 1.0e-9 * largest, "{one} {other}");
    }
}

#[test]
fn a_tensor_below_zero_along_a_direction_counts_as_zero_there() {
    let with = |u: [f64; 6]| {
        let mut own = mixed(Count::Infinite);
        for transition in &mut own.transitions {
            transition.spread = Spread::Tensor(u);
        }
        own
    };
    let wanted = [Which::Spread(1, 0), Which::Spread(1, 5)];
    let below = general(&with([0.01, 0.01, 0.01, 0.0, 0.0, 0.03]), &wanted);
    let none = general(&with([0.0; 6]), &[]);
    let (along, against) = ([1.0, 1.0, 0.37], [1.0, -2.0, 0.37]);
    let held = below.at(against);
    assert!((held[0] - none.at(against)[0]).abs() < 1.0e-12 * held[0]);
    assert_eq!(held[1..], [0.0, 0.0]);
    let damped = below.at(along);
    assert!((damped[0] - none.at(along)[0]).abs() > 1.0e-3 * damped[0]);
    assert!(damped[1..].iter().all(|&slope| slope != 0.0), "{damped:?}");
}

#[test]
fn what_is_no_stack_is_refused() {
    let new = |stacking: &Stacking, wanted: &[Which]| {
        Rods::new(stacking, grid(0.5), &neutrons(&[1.0]), wanted).map(|rods| rods.is_empty())
    };
    let good = copper(0.1, Count::Mean(10.0));
    assert_eq!(new(&good, &[Which::Probability(1)]), Ok(false));
    assert!(new(&good, &[Which::Probability(0)]).is_err());
    assert!(new(&copper(0.1, Count::Infinite), &[Which::Count]).is_err());
    for change in [
        |own: &mut Stacking| own.count = Count::Exactly(0),
        |own: &mut Stacking| own.count = Count::Mean(0.5),
        |own: &mut Stacking| own.count = Count::Given(1, vec![0]),
        |own: &mut Stacking| own.count = Count::Given(0, vec![2]),
        |own: &mut Stacking| own.cell[5] = 190.0,
        |own: &mut Stacking| own.width = Some([50.0, 0.0]),
        |own: &mut Stacking| own.layers = vec![1],
        |own: &mut Stacking| own.transitions[0].to = 1,
        |own: &mut Stacking| own.transitions[0].probability = Some(0.9),
        |own: &mut Stacking| own.transitions[1].probability = None,
        |own: &mut Stacking| own.transitions[1].probability = Some(1.2),
        |own: &mut Stacking| own.transitions[1].spread = Spread::Plane([-0.1, 0.0]),
        |own: &mut Stacking| {
            own.layers = vec![0, 0];
            own.transitions = vec![next(0, 0, None, THIRD), next(1, 1, None, -THIRD)];
        },
    ] {
        let mut bad = good.clone();
        change(&mut bad);
        assert!(new(&bad, &[]).is_err(), "{bad:?}");
    }
}
