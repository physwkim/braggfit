//! Waves along up to three wave vectors, by the dictionaries of modulated and of magnetic structures
//! (`cif_ms.dic`, `cif_mag.dic`).

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use braggfit_engine::{
    Crenel, DisplacementWave, EngineError, Harmonic, Modulated, ModulatedAtom, ModulatedMoment,
    Period, Phase,
};
use braggfit_magnetic::Operation;
use num_complex::Complex64;

use super::{
    ASTRAY, Block, constant, determinant, is_near, keeps, moments, number, phase_of, products,
    refuse, size,
};

const OPERATION: &str = "_space_group_symop_magn_ssg_operation_algebraic";
const CENTRING: &str = "_space_group_symop_magn_ssg_centering_algebraic";
const WAVE: [&str; 3] = [
    "_cell_wave_vector_x",
    "_cell_wave_vector_y",
    "_cell_wave_vector_z",
];
const HARMONIC: &str = "_atom_site_fourier_wave_vector";
const MOST_WAVES: usize = 3;
const COMMENSURATE: [&str; 3] = [
    "_atom_sites_modulation_global_phase_t_1",
    "_cell_commen_",
    "_jana_cell_commen_",
];
const PHASE: [&str; 3] = [
    "_atom_sites_modulation_global_phase_t_1",
    "_cell_commen_t_section_1",
    "_jana_cell_commen_t_section_1",
];
/// Of a wave vector that the file gives for a harmonic.
const ROUNDING: f64 = 2.0e-3;
/// What rounding in the file may put against the symmetry of a site, for parts of an edge,
/// occupancies and Å², and for μ_B.
const SMALL: [f64; 2] = [1.0e-3, 5.0e-3];
/// Of the centre of a crenel that symmetry holds, in periods.
const NEAR_CENTRE: f64 = 5.0e-3;
const HIGHEST: u32 = 12;
const REFUSED: [(&str, &str); 14] = [
    ("_cell_subsystem", "a composite of subsystems"),
    (
        "_atom_site_moment_special_func_",
        "a sawtooth of the moment",
    ),
    (
        "_atom_site_displace_sawtooth_",
        "a sawtooth of the position",
    ),
    (
        "_atom_site_displace_special_func_",
        "a sawtooth of the position",
    ),
    ("_atom_site_displace_zigzag_", "a zigzag of the position"),
    ("_atom_site_displace_legendre_", "Legendre polynomials"),
    ("_atom_site_occ_legendre_", "Legendre polynomials"),
    ("_atom_site_u_legendre_", "Legendre polynomials"),
    ("_atom_site_displace_ortho_", "orthogonalized functions"),
    ("_atom_site_occ_ortho_", "orthogonalized functions"),
    ("_atom_site_u_ortho_", "orthogonalized functions"),
    ("_atom_site_rot_", "a modulated rotation of a molecule"),
    ("_atom_site_phason_", "a phason"),
    (
        "_atom_site_anharmonic_adp_fourier_",
        "waves of anharmonic motion",
    ),
];
const AXES: [&str; 3] = ["x", "y", "z"];
const TENSOR: [&str; 6] = ["u11", "u22", "u33", "u23", "u13", "u12"];
const PAIRS: [[usize; 2]; 6] = [[0, 0], [1, 1], [2, 2], [1, 2], [0, 2], [0, 1]];

pub(super) fn is_modulated(block: &Block<'_, '_>) -> bool {
    block.has("_space_group_symop_magn_ssg_operation_")
}

/// Generators as the engine writes them.
fn written(block: &Block<'_, '_>, item: &str) -> Result<Vec<String>, String> {
    let plain = |text: &&str| {
        let own = text.to_lowercase().replace('t', "x4");
        let own = own.replace('u', "x5").replace('v', "x6");
        own.chars().filter(|c| !c.is_whitespace()).collect()
    };
    Ok(block.values(item)?.iter().map(plain).collect())
}

pub(super) fn read(
    phase: &str,
    block: &Block<'_, '_>,
) -> Result<(Phase, Vec<String>), EngineError> {
    if let Some((_, what)) = REFUSED.iter().find(|(start, _)| block.has(start)) {
        return Err(refuse(format!("{what} in a magnetic CIF is not read")));
    }
    let [own, centrings] = [OPERATION, CENTRING].map(|item| written(block, item));
    let (own, centrings) = (own.map_err(refuse)?, centrings.map_err(refuse)?);
    let vectors = vectors(block).map_err(refuse)?;
    let parsed = |all: &[String]| -> Result<Vec<Operation>, EngineError> {
        let parse = |text: &String| {
            let made = Operation::parse(text).map_err(|error| refuse(error.to_string()))?;
            match made.extra.len() {
                n if n == vectors.len() => Ok(made),
                n => Err(refuse(format!(
                    "{text}: {n} coordinates beyond the third, and the wave vectors are {}",
                    vectors.len()
                ))),
            }
        };
        all.iter().map(parse).collect()
    };
    let all = products(OPERATION, parsed(&own)?, parsed(&centrings)?).map_err(refuse)?;

    let named_waves = waves(block, &vectors).map_err(refuse)?;
    let mut notes = Vec::new();
    let windows = windows(block).map_err(refuse)?;
    if vectors.len() > 1 && !windows.is_empty() {
        return Err(refuse(
            "a crenel in a structure with several wave vectors is not read".to_owned(),
        ));
    }
    let inside = inside(block, &windows, &mut notes).map_err(refuse)?;
    let (mut made, cell) = phase_of(phase, block, &all, &inside)?;

    let of = |stem: &str, axis: Option<&str>, names: &[&str]| -> Result<Series, EngineError> {
        series(block, &named_waves, vectors.len(), stem, axis, names).map_err(refuse)
    };
    let filling = of("_atom_site_occ_fourier", None, &[])?;
    let position = of("_atom_site_displace_fourier", Some("axis"), &AXES)?;
    let isotropic = of("_atom_site_u_fourier", Some("tens_elem"), &["uiso"])?;
    let anisotropic = of("_atom_site_u_fourier", Some("tens_elem"), &TENSOR)?;
    let turning = of("_atom_site_moment_fourier", Some("axis"), &AXES)?;
    let means = moments(block).map_err(refuse)?;

    let sites = made.sites();
    let mut named: Vec<&String> = means.iter().map(|(label, _)| label).collect();
    named.extend(windows.keys());
    for all in [&filling, &position, &isotropic, &anisotropic, &turning] {
        named.extend(all.keys());
    }
    if let Some(label) = named
        .iter()
        .find(|label| sites.iter().all(|site| site.label != ***label))
    {
        return Err(refuse(format!(
            "{label} is modulated and is no atom of the structure"
        )));
    }

    let of_file = [&filling, &position, &isotropic, &anisotropic, &turning];
    let given = (of_file.iter()).flat_map(|all| all.values().flat_map(|own| own.keys()));
    let mut harmonics: Vec<Orders> = given.map(|(orders, _)| *orders).collect();
    if vectors.len() == 1 {
        let highest = harmonics.iter().map(|own| own[0]).max().unwrap_or(0);
        harmonics = (1..=highest).map(|n| [n, 0, 0]).collect();
    } else {
        let mut next = 0;
        while let Some(orders) = harmonics.get(next).copied() {
            for made in all.iter().map(|own| before(orders, own)) {
                let made = match is_opposite(made) {
                    true => made.map(|n| -n),
                    false => made,
                };
                if !harmonics.contains(&made) {
                    harmonics.push(made);
                }
            }
            next += 1;
        }
        harmonics.sort_by_key(|own| (total(*own), own.map(|n| -n)));
        harmonics.dedup();
    }
    let mut modulated = Modulated {
        operations: own.into_iter().chain(centrings).collect(),
        wave: vectors[0],
        further_waves: vectors[1..].to_vec(),
        harmonics: match vectors.len() {
            1 => Vec::new(),
            n => harmonics.iter().map(|own| own[..n].to_vec()).collect(),
        },
        satellites: Vec::new(),
        period: Period::Incommensurate { order: 1 },
        atoms: Vec::new(),
    };
    let [a, b, c, alpha, beta, gamma] = cell;
    let lengths = [a, b, c];
    // In proportion to the edges of the reciprocal cell.
    let edges = [
        alpha.to_radians().sin() / a,
        beta.to_radians().sin() / b,
        gamma.to_radians().sin() / c,
    ];
    let most = |count: usize| harmonics[..count].iter().map(|own| total(*own)).max();
    let mut highest = [0, 0];
    for site in &sites {
        let label = &site.label;
        let keepers: Vec<&Operation> = all.iter().filter(|own| keeps(own, site.xyz)).collect();
        let place = Place {
            label,
            xyz: site.xyz,
            keepers: &keepers,
            harmonics: &harmonics,
        };
        let filling = place.held(filling.get(label), "occupancy", SMALL[0], 1, |_, _, _| 1.0)?;
        let position = place.held(position.get(label), "position", SMALL[0], 3, |own, i, j| {
            f64::from(own.rotation[i][j])
        })?;
        let one = place.held(
            isotropic.get(label),
            "displacement",
            SMALL[0],
            1,
            |_, _, _| 1.0,
        )?;
        let six = place.held(
            anisotropic.get(label),
            "displacement",
            SMALL[0],
            6,
            |own, i, j| tensor(own, edges, i, j),
        )?;
        if !one.is_empty() && !six.is_empty() {
            return Err(refuse(format!(
                "{label} has waves of an isotropic and of an anisotropic displacement"
            )));
        }
        let axial = |own: &Operation, i: usize, j: usize| {
            f64::from(sense(own) * own.rotation[i][j]) * lengths[i] / lengths[j]
        };
        let waves = place.held(turning.get(label), "moment", SMALL[1], 3, axial)?;
        let mean = means.iter().find(|(own, _)| own == label);
        let mean = match mean.map(|(_, mean)| *mean) {
            None => [0.0; 3],
            Some(mean) => {
                let images = keepers.iter().map(|own| {
                    [0, 1, 2].map(|i| (0..3).map(|j| axial(own, i, j) * mean[j]).sum::<f64>())
                });
                let sum = images.fold([0.0; 3], |sum, own| [0, 1, 2].map(|i| sum[i] + own[i]));
                let allowed = sum.map(|sum| sum / keepers.len() as f64);
                let off = size([0, 1, 2].map(|i| allowed[i] - mean[i]));
                check(label, "mean moment", off, size(mean), SMALL[1])?;
                allowed
            }
        };
        let crenel = match windows.get(label) {
            None => None,
            Some(&[centre, width]) => {
                let allowed = modulated
                    .crenel_centres(&made, label, &[])?
                    .unwrap_or_default();
                let near = |at: &&f64| is_near(centre - **at, NEAR_CENTRE);
                Some(Crenel {
                    along: Vec::new(),
                    centre: allowed.iter().find(near).copied().unwrap_or(centre),
                    width,
                    position: Vec::new(),
                    displacement: Vec::new(),
                })
            }
        };

        let of_structure = [&filling, &position, &one, &six].map(Vec::len);
        let bends = most(of_structure.into_iter().max().unwrap_or(0)).unwrap_or(0);
        highest[0] = highest[0].max(if crenel.is_some() {
            bends.max(1)
        } else {
            bends
        });
        highest[1] = highest[1].max(most(waves.len()).unwrap_or(0));
        let moment = (mean != [0.0; 3] || !waves.is_empty()).then(|| ModulatedMoment {
            form_factor: constant(),
            multipoles: Vec::new(),
            mean,
            waves: waves.iter().map(|own| vector(own)).collect(),
        });
        let own = ModulatedAtom {
            site: label.clone(),
            occupancy: filling.iter().map(|g| [g[0].re, g[0].im]).collect(),
            position: position.iter().map(|own| vector(own)).collect(),
            displacement: (one.iter().chain(&six))
                .map(|own| DisplacementWave {
                    cosine: own.iter().map(|g| g.re).collect(),
                    sine: own.iter().map(|g| g.im).collect(),
                })
                .collect(),
            crenel,
            moment,
        };
        let is_still = own.occupancy.is_empty()
            && own.position.is_empty()
            && own.displacement.is_empty()
            && own.crenel.is_none()
            && own.moment.is_none();
        if !is_still {
            modulated.atoms.push(own);
        }
    }
    if modulated.atoms.is_empty() {
        notes.push("no wave and no moment is given: the average structure is read".to_owned());
        return Ok((made, notes));
    }

    if COMMENSURATE.iter().any(|start| block.has(start)) {
        let mut phase = 0.0;
        for item in PHASE {
            if !block.values(item).map_err(refuse)?.is_empty() {
                phase = block.number(item).map_err(refuse)?;
                break;
            }
        }
        modulated.period = Period::Commensurate { phase };
    } else {
        // An intensity has the products of two waves.
        let order = match highest {
            [0, 0] => 1,
            [0, waves] => waves,
            [bends, waves] => 2 * bends.max(waves),
        };
        modulated.period = Period::Incommensurate { order };
        notes.push(format!(
            "satellites are taken up to order {order}: the file does not say how far they go"
        ));
    }
    modulated.structure(&made)?;
    if modulated.atoms.iter().all(|own| own.moment.is_none()) {
        notes.push("every moment is zero: the structure is modulated and not magnetic".to_owned());
    }
    made.modulated = Some(modulated);
    Ok((made, notes))
}

/// ±1 for what an operation makes of an axial vector that time reversal turns round.
fn sense(own: &Operation) -> i32 {
    determinant(&own.rotation) * if own.reverses_time { -1 } else { 1 }
}

/// Of U by components in units of the reciprocal edges.
fn tensor(own: &Operation, edges: [f64; 3], i: usize, j: usize) -> f64 {
    let r = |i: usize, j: usize| f64::from(own.rotation[i][j]) * edges[j] / edges[i];
    let ([i, k], [j, l]) = (PAIRS[i], PAIRS[j]);
    r(i, j) * r(k, l) + if j == l { 0.0 } else { r(i, l) * r(k, j) }
}

fn vector(own: &[Complex64]) -> Harmonic {
    Harmonic {
        cosine: [0, 1, 2].map(|i| own[i].re),
        sine: [0, 1, 2].map(|i| own[i].im),
    }
}

fn check(label: &str, what: &str, off: f64, size: f64, small: f64) -> Result<(), EngineError> {
    if off > (ASTRAY * size).max(small) {
        return Err(refuse(format!(
            "the operations that keep {label} in its place do not keep its {what} as the file has \
             it"
        )));
    }
    Ok(())
}

struct Place<'a> {
    label: &'a str,
    xyz: [f64; 3],
    keepers: &'a [&'a Operation],
    harmonics: &'a [Orders],
}

impl Place<'_> {
    /// The mean of what the operations that keep the atom make of its waves, harmonic by harmonic.
    /// With f = Re G(n)·exp(−2πi n·y), an operation y → W·y + δ of the phases y of the waves makes
    /// G(n·W)·exp(2πi n·δ) of G(n), and G(−n) = G(n)*.
    fn held(
        &self,
        given: Option<&BTreeMap<(Orders, usize), Complex64>>,
        what: &str,
        small: f64,
        count: usize,
        turn: impl Fn(&Operation, usize, usize) -> f64,
    ) -> Result<Vec<Vec<Complex64>>, EngineError> {
        let Some(given) = given else {
            return Ok(Vec::new());
        };
        let of = |orders: Orders| -> Vec<Complex64> {
            let at = |orders, j| given.get(&(orders, j)).copied().unwrap_or_default();
            match is_opposite(orders) {
                true => (0..count)
                    .map(|j| at(orders.map(|n| -n), j).conj())
                    .collect(),
                false => (0..count).map(|j| at(orders, j)).collect(),
            }
        };
        let mut made = Vec::new();
        for orders in self.harmonics {
            let own = of(*orders);
            let mut allowed = vec![Complex64::default(); count];
            for keeper in self.keepers {
                let mut delay = 0.0;
                for (n, wave) in orders.iter().zip(&keeper.extra) {
                    let along = (0..3).map(|i| f64::from(wave.index[i]) * self.xyz[i]);
                    delay += f64::from(*n) * (along.sum::<f64>() + wave.translation);
                }
                let before = of(before(*orders, keeper));
                for (i, allowed) in allowed.iter_mut().enumerate() {
                    let sum: Complex64 = (0..count).map(|j| turn(keeper, i, j) * before[j]).sum();
                    *allowed += Complex64::cis(TAU * delay) * sum / self.keepers.len() as f64;
                }
            }
            let norm = |all: &mut dyn Iterator<Item = Complex64>| -> f64 {
                all.map(|g| g.norm_sqr()).sum::<f64>().sqrt()
            };
            let off = norm(&mut allowed.iter().zip(&own).map(|(a, b)| a - b));
            let given = norm(&mut own.iter().copied());
            check(
                self.label,
                &format!("{what}, harmonic {},", name(*orders, self.keepers)),
                off,
                given,
                small,
            )?;
            made.push(allowed);
        }
        while made.last().is_some_and(|own: &Vec<Complex64>| {
            own.iter().all(|value| *value == Complex64::default())
        }) {
            made.pop();
        }
        Ok(made)
    }
}

/// How often each wave vector is in a harmonic. Of a pair of opposite ones, that whose first number
/// other than 0 is positive.
pub(crate) type Orders = [i32; MOST_WAVES];

pub(crate) fn is_opposite(orders: Orders) -> bool {
    orders.iter().find(|n| **n != 0).is_some_and(|n| *n < 0)
}

pub(crate) fn total(orders: Orders) -> u32 {
    orders.iter().map(|n| n.unsigned_abs()).sum()
}

/// The harmonic that the operation makes this one of.
pub(crate) fn before(orders: Orders, own: &Operation) -> Orders {
    let mut made = [0; MOST_WAVES];
    for (n, wave) in orders.iter().zip(&own.extra) {
        for (made, turned) in made.iter_mut().zip(&wave.waves) {
            *made += n * turned;
        }
    }
    made
}

/// By the order of the superspace coordinates.
fn vectors(block: &Block<'_, '_>) -> Result<Vec<[f64; 3]>, String> {
    let ids = block.values("_cell_wave_vector_seq_id")?;
    let columns = WAVE.map(|item| block.values(item));
    let [x, y, z] = columns;
    let columns = [x?, y?, z?];
    let count = columns.iter().map(Vec::len).max().unwrap_or(0).max(1);
    if count > MOST_WAVES {
        return Err(format!(
            "{count} wave vectors, and at most {MOST_WAVES} are read"
        ));
    }
    let mut found = vec![[0.0; 3]; count];
    for (row, wave) in found.iter_mut().enumerate() {
        for (i, own) in wave.iter_mut().enumerate() {
            if count == 1 {
                *own = block.number(WAVE[i])?;
            } else if let Some(word) = columns[i].get(row) {
                *own = number(WAVE[i], word)?;
            }
        }
        if *wave == [0.0; 3] {
            return Err(format!("the wave vector ({}) is zero", WAVE[0]));
        }
    }
    if count > 1 && ids.len() == count {
        let mut placed = vec![None; count];
        for (id, wave) in ids.iter().zip(&found) {
            let place = id.parse::<usize>().ok().and_then(|n| n.checked_sub(1));
            let place = place.and_then(|n| placed.get_mut(n));
            *place.ok_or_else(|| format!("_cell_wave_vector_seq_id {id}: not 1 to {count}"))? =
                Some(*wave);
        }
        found = (placed.into_iter().collect::<Option<_>>())
            .ok_or("_cell_wave_vector_seq_id names a wave vector twice")?;
    }
    Ok(found)
}

/// The least orders of the wave vectors that make `own`.
fn orders_of(own: [f64; 3], vectors: &[[f64; 3]]) -> Option<Orders> {
    let highest = HIGHEST as i32;
    let range = |i: usize| match vectors.get(i) {
        Some(_) => -highest..=highest,
        None => 0..=0,
    };
    let mut found: Option<Orders> = None;
    for l in range(0) {
        for m in range(1) {
            for n in range(2) {
                let orders = [l, m, n];
                let made = [0, 1, 2].map(|i| {
                    let parts = vectors.iter().zip(orders);
                    parts.map(|(k, n)| f64::from(n) * k[i]).sum::<f64>()
                });
                let near = ROUNDING * f64::from(total(orders).max(1));
                let is_near = (0..3).all(|i| (own[i] - made[i]).abs() <= near);
                if is_near && found.is_none_or(|known| total(orders) < total(known)) {
                    found = Some(orders);
                }
            }
        }
    }
    found
}

/// The harmonic that each name of a wave in the file stands for.
fn waves(block: &Block<'_, '_>, vectors: &[[f64; 3]]) -> Result<BTreeMap<String, Orders>, String> {
    let names = block.values(&format!("{HARMONIC}_seq_id"))?;
    let coefficients = [1, 2, 3].map(|i| block.values(&format!("{HARMONIC}_q{i}_coeff")));
    let [first, second, third] = coefficients;
    let coefficients = [first?, second?, third?];
    let mut found = BTreeMap::new();
    for (row, id) in names.iter().enumerate() {
        let mut orders = [0; MOST_WAVES];
        if coefficients.iter().any(|column| column.get(row).is_some()) {
            for (i, column) in coefficients.iter().enumerate() {
                let Some(word) = column.get(row) else {
                    continue;
                };
                let n = number(&format!("{HARMONIC}_q{}_coeff", i + 1), word)?;
                if n.fract() != 0.0 || n.abs() > f64::from(HIGHEST) {
                    return Err(format!(
                        "wave {id} is {n} times wave vector {}, not a whole number up to {HIGHEST}",
                        i + 1
                    ));
                }
                if n != 0.0 && i >= vectors.len() {
                    return Err(format!("wave {id}: there is no wave vector {}", i + 1));
                }
                orders[i] = n as i32;
            }
        } else {
            let mut own = [0.0; 3];
            for (own, axis) in own.iter_mut().zip(AXES) {
                let item = format!("{HARMONIC}_{axis}");
                let column = block.values(&item)?;
                let word = column.get(row).ok_or_else(|| {
                    format!("wave {id} is given neither by {item} nor by {HARMONIC}_q1_coeff")
                })?;
                *own = number(&item, word)?;
            }
            orders = orders_of(own, vectors)
                .ok_or_else(|| format!("wave {id} is no sum of multiples of the wave vectors"))?;
        }
        if orders == [0; MOST_WAVES] {
            return Err(format!("wave {id} is 0 times the wave vector"));
        }
        found.insert((*id).to_owned(), orders);
    }
    Ok(found)
}

/// Of a harmonic in a message: its number, or those of each wave.
fn name(orders: Orders, keepers: &[&Operation]) -> String {
    let count = keepers.first().map_or(1, |own| own.extra.len());
    let all: Vec<String> = orders[..count].iter().map(ToString::to_string).collect();
    all.join(" ")
}

/// By atom, and by harmonic and component: cosine + i sine.
type Series = BTreeMap<String, BTreeMap<(Orders, usize), Complex64>>;

/// One kind of waves, whose components are `names`; without an `axis` there is one alone.
fn series(
    block: &Block<'_, '_>,
    harmonics: &BTreeMap<String, Orders>,
    count: usize,
    stem: &str,
    axis: Option<&str>,
    names: &[&str],
) -> Result<Series, String> {
    let mut found = Series::new();
    let labels = block.values(&format!("{stem}_atom_site_label"))?;
    if labels.is_empty() {
        return match block.has(&format!("{stem}_")) {
            true => Err(format!("{stem}_atom_site_label is missing")),
            false => Ok(found),
        };
    }
    let column = |item: &str| -> Result<Vec<&str>, String> {
        let values = block.values(item)?;
        match values.len() == labels.len() {
            true => Ok(values),
            false => Err(format!("{item} is needed for every wave")),
        }
    };
    let waves = column(&format!("{stem}_wave_vector_seq_id"))?;
    let axes = axis
        .map(|axis| column(&format!("{stem}_{axis}")))
        .transpose()?;
    let parameter = |name: &str| block.values(&format!("{stem}_param_{name}"));
    let (cosine, sine) = (parameter("cos")?, parameter("sin")?);
    let (modulus, phase) = (parameter("modulus")?, parameter("phase")?);
    let by_parts = !cosine.is_empty() || !sine.is_empty();
    let [first, second] = if by_parts {
        [&cosine, &sine]
    } else {
        [&modulus, &phase]
    };
    let ids = parameter("id")?;
    let own = match ids.is_empty() {
        true => Vec::new(),
        false => column(&format!("{stem}_id"))?,
    };
    if first.is_empty() || first.len() != second.len() {
        return Err(format!(
            "{stem}_param_cos and _sin, or _modulus and _phase, are needed for every wave"
        ));
    }
    for (row, label) in labels.iter().enumerate() {
        let place = match own.get(row) {
            Some(id) => ids.iter().position(|other| other == id),
            None => Some(row),
        };
        let component = match &axes {
            None => 0,
            Some(axes) => {
                let name = axes[row].to_ascii_lowercase();
                match names.iter().position(|own| *own == name) {
                    Some(component) => component,
                    // Read as the other kind of displacement.
                    None if name == "uiso" || TENSOR.contains(&&*name) => continue,
                    None => {
                        return Err(format!(
                            "a wave of {label} is along {}: only waves along the axes of the \
                             crystal are read",
                            axes[row]
                        ));
                    }
                }
            }
        };
        let values = place.and_then(|at| Some((first.get(at)?, second.get(at)?)));
        let (a, b) = values.ok_or_else(|| format!("a wave of {label} has no {stem}_param_"))?;
        let what = format!("{stem}_param_ of {label}");
        let (a, b) = (number(&what, a)?, number(&what, b)?);
        // A cos(2πn x₄ + 2πφ).
        let sum = if by_parts {
            Complex64::new(a, b)
        } else {
            Complex64::from_polar(a, -TAU * b)
        };
        // Without a list, a number is a multiple of the one wave vector or one of several.
        let by_number = || -> Option<Orders> {
            let n: i32 = waves[row].parse().ok().filter(|_| harmonics.is_empty())?;
            match count {
                1 => (n != 0 && n.unsigned_abs() <= HIGHEST).then_some([n, 0, 0]),
                _ => (n >= 1 && n as usize <= count)
                    .then(|| std::array::from_fn(|i| i32::from(i + 1 == n as usize))),
            }
        };
        let orders = harmonics.get(waves[row]).copied().or_else(by_number);
        let orders =
            orders.ok_or_else(|| format!("{HARMONIC}_seq_id does not list wave {}", waves[row]))?;
        let (orders, sum) = match is_opposite(orders) {
            true => (orders.map(|n| -n), sum.conj()),
            false => (orders, sum),
        };
        let of_atom = found.entry((*label).to_owned()).or_default();
        if of_atom.insert((orders, component), sum).is_some() {
            return Err(format!("a wave of {label} is given twice ({stem})"));
        }
    }
    for own in found.values_mut() {
        own.retain(|_, sum| *sum != Complex64::default());
    }
    Ok(found)
}

/// Centre and width of the crenels.
fn windows(block: &Block<'_, '_>) -> Result<BTreeMap<String, [f64; 2]>, String> {
    let mut found = BTreeMap::new();
    for (label, names) in [
        (
            "_atom_site_occ_crenel_atom_site_label",
            ["_atom_site_occ_crenel_c", "_atom_site_occ_crenel_w"],
        ),
        (
            "_atom_site_occ_special_func_atom_site_label",
            [
                "_atom_site_occ_special_func_crenel_c",
                "_atom_site_occ_special_func_crenel_w",
            ],
        ),
    ] {
        let labels = block.values(label)?;
        let columns = [block.values(names[0])?, block.values(names[1])?];
        for (row, label) in labels.iter().enumerate() {
            let mut own = [0.0; 2];
            for (i, own) in own.iter_mut().enumerate() {
                let word = columns[i].get(row);
                let word = word.ok_or_else(|| format!("{} of {label} is missing", names[i]))?;
                *own = number(&format!("{} of {label}", names[i]), word)?;
            }
            if !(own[1] > 0.0 && own[1] <= 1.0) {
                return Err(format!("the crenel of {label} is {} periods wide", own[1]));
            }
            found.insert((*label).to_owned(), own);
        }
    }
    Ok(found)
}

/// Occupancies inside the crenels, for those that the file gives as the mean over a period.
fn inside(
    block: &Block<'_, '_>,
    windows: &BTreeMap<String, [f64; 2]>,
    notes: &mut Vec<String>,
) -> Result<BTreeMap<String, f64>, String> {
    let labels = block.values("_atom_site_label")?;
    let given = block.values("_atom_site_occupancy")?;
    let mut found = BTreeMap::new();
    for (label, word) in labels.iter().zip(given) {
        let Some([_, width]) = windows.get(*label) else {
            continue;
        };
        let own = number(&format!("_atom_site_occupancy of {label}"), word)?;
        if own > width * (1.0 + ASTRAY) {
            continue;
        }
        let value = own / width;
        if !is_near(value - 1.0, ROUNDING) || *width < 1.0 {
            notes.push(format!(
                "{label}: the occupancy of {own} is the mean over a period, {value:.4} inside its \
                 crenel"
            ));
        }
        found.insert((*label).to_owned(), value);
    }
    Ok(found)
}

#[cfg(test)]
mod tests;
