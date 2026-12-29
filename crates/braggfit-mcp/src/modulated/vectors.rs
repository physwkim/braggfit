//! Wave vectors and harmonics of a modulated phase that come, go or change their order, with the
//! symmetry, the satellites and the waves of the atoms that go by them.

use braggfit_engine::{Crenel, DisplacementWave, Harmonic, Modulated, ModulatedAtom, Period};
use braggfit_magnetic::Operation;

const MOST: usize = 3;
const EXTRA: [&str; MOST] = ["x4", "x5", "x6"];

/// `k1 + k2` or `2k1 − k3`; `k` and `2k` of a single wave vector.
pub fn combination(orders: &[i32]) -> String {
    let mut text = String::new();
    for (n, order) in (1..).zip(orders).filter(|(_, order)| **order != 0) {
        text += match (*order < 0, text.is_empty()) {
            (true, true) => "−",
            (true, false) => " − ",
            (false, true) => "",
            (false, false) => " + ",
        };
        if order.abs() > 1 {
            text += &order.unsigned_abs().to_string();
        }
        text += "k";
        if orders.len() > 1 {
            text += &n.to_string();
        }
    }
    match text.is_empty() {
        true => "0".into(),
        false => text,
    }
}

/// Reads what [`combination`] writes, with a semicolon between two, or the bare orders `1 1`.
pub fn combinations(text: &str, waves: usize) -> Result<Vec<Vec<i32>>, String> {
    let parts = text.split(';').map(str::trim);
    let parts = parts.filter(|part| !part.is_empty());
    let own = parts.map(|part| {
        let refuse = || match waves {
            1 => format!("“{part}” is not a multiple of k such as 2k"),
            _ => format!("“{part}” is not a sum of k1 to k{waves} such as k1 + k2"),
        };
        let orders = if part.contains(['k', 'K']) {
            sum(part, waves)
        } else {
            let numbers = part.split_whitespace().map(|n| n.parse().ok());
            let numbers: Option<Vec<i32>> = numbers.collect();
            numbers.filter(|own| own.len() == waves)
        };
        orders.ok_or_else(refuse)
    });
    own.collect()
}

fn sum(text: &str, waves: usize) -> Option<Vec<i32>> {
    let compact: String = text.split_whitespace().collect();
    let signed = compact.to_lowercase().replace('−', "-").replace('-', "+-");
    let mut orders = vec![0_i32; waves];
    let terms = signed.strip_prefix('+').unwrap_or(&signed).split('+');
    for term in terms {
        let (times, wave) = term.split_once('k')?;
        let times = match times {
            "" => 1,
            "-" => -1,
            times => times.parse().ok()?,
        };
        let wave = match wave {
            "" if waves == 1 => 1,
            wave => wave.parse::<usize>().ok()?,
        };
        let own = orders.get_mut(wave.checked_sub(1)?)?;
        *own = own.checked_add(times)?;
    }
    Some(orders)
}

fn units(waves: usize) -> Vec<Vec<i32>> {
    let unit = |own: usize| (0..waves).map(|i| i32::from(i == own)).collect();
    (0..waves).map(unit).collect()
}

/// How many harmonics the atoms use.
fn used(modulated: &Modulated) -> usize {
    let each = modulated.atoms.iter().map(|atom| {
        let moments = atom.moment.as_ref().map_or(0, |own| own.waves.len());
        let own = [
            atom.occupancy.len(),
            atom.position.len(),
            atom.displacement.len(),
        ];
        own.into_iter().fold(moments, usize::max)
    });
    each.max().unwrap_or(0)
}

/// The harmonics that waves 1, 2, … of the atoms go by, also where the phase leaves them out.
pub fn harmonics(modulated: &Modulated) -> Vec<Vec<i32>> {
    match (modulated.harmonics.is_empty(), modulated.waves().count()) {
        (false, _) => modulated.harmonics.clone(),
        (true, 1) => (1..=used(modulated).max(1))
            .map(|n| vec![n as i32])
            .collect(),
        (true, waves) => units(waves),
    }
}

/// The first harmonic of the atoms whose own satellites are of a higher order than the pattern has.
pub fn beyond(modulated: &Modulated) -> Option<Vec<i32>> {
    let Period::Incommensurate { order } = modulated.period else {
        return None;
    };
    let mut own = harmonics(modulated).into_iter().take(used(modulated));
    own.find(|own| own.iter().map(|n| n.unsigned_abs()).sum::<u32>() > order)
}

/// Leaves out what holds without it.
fn listed(harmonics: Vec<Vec<i32>>, waves: usize) -> Vec<Vec<i32>> {
    let is_plain = match waves {
        1 => (1..).zip(&harmonics).all(|(n, own)| *own == [n]),
        _ => harmonics == units(waves),
    };
    if is_plain { Vec::new() } else { harmonics }
}

/// What an operation of real space makes of the waves from number `from` on, such as `-x4` or
/// `x5-x`, without a shift; nothing if it takes one of them elsewhere.
pub fn images(rotation: [[i32; 3]; 3], waves: &[[f64; 3]], from: usize) -> Option<Vec<String>> {
    let count = waves.len();
    let digits = (0..3_usize.pow(count as u32)).map(|n| {
        let digit = |place: usize| [0, 1, -1][n / 3_usize.pow(place as u32) % 3];
        (0..count).map(digit).collect::<Vec<i32>>()
    });
    let mut sums: Vec<Vec<i32>> = digits.collect();
    sums.sort_by_key(|own| own.iter().map(|c| c.abs()).sum::<i32>());
    sums.remove(0);
    let image = |k: &[f64; 3]| {
        let turned: [f64; 3] = std::array::from_fn(|j| {
            let along = (0..3).map(|i| k[i] * f64::from(rotation[i][j]));
            along.sum()
        });
        let (sum, left) = sums.iter().find_map(|sum| {
            let left: [f64; 3] = std::array::from_fn(|j| {
                let there = sum.iter().zip(waves).map(|(n, k)| f64::from(*n) * k[j]);
                turned[j] - there.sum::<f64>()
            });
            // But for a vector of the reciprocal lattice.
            let is_met = left.iter().all(|c| (c - c.round()).abs() < 1.0e-6);
            is_met.then_some((sum, left))
        })?;
        let terms = sum.iter().zip(EXTRA);
        let terms = terms.map(|(n, axis)| (f64::from(*n), axis));
        let own = terms.chain(left.into_iter().zip(["x", "y", "z"]));
        let own = own.map(|(c, axis)| {
            let term = if c < 0.0 { "-" } else { "+" };
            format!("{term}{axis}").repeat(c.round().abs() as usize)
        });
        Some(own.collect::<String>().trim_start_matches('+').to_owned())
    };
    waves[from..].iter().map(image).collect()
}

/// With one more wave vector, which gets a harmonic of its own behind those there are. What the
/// operations do to the others stays as it is.
pub fn with_vector(mut modulated: Modulated, k: [f64; 3]) -> Result<Modulated, String> {
    let count = modulated.waves().count();
    if count >= MOST {
        return Err(format!("{MOST} wave vectors are the most"));
    }
    if matches!(modulated.period, Period::Commensurate { .. }) {
        return Err("a commensurate structure has one wave vector".into());
    }
    let mut harmonics = harmonics(&modulated);
    for own in harmonics.iter_mut().chain(&mut modulated.satellites) {
        own.push(0);
    }
    let own = units(count + 1).remove(count);
    if !modulated.satellites.is_empty() {
        modulated.satellites.push(own.clone());
    }
    harmonics.push(own);
    modulated.harmonics = listed(harmonics, count + 1);
    for crenel in modulated.atoms.iter_mut().filter_map(|a| a.crenel.as_mut()) {
        if !crenel.along.is_empty() {
            crenel.along.push(0);
        }
    }
    modulated.further_waves.push(k);
    let waves: Vec<[f64; 3]> = modulated.waves().collect();
    for text in &mut modulated.operations {
        let own = Operation::parse(text).map_err(|error| error.to_string())?;
        if own.extra.is_empty() {
            continue;
        }
        let image = images(own.rotation, &waves, count).ok_or_else(|| {
            format!(
                "{text} takes the new wave vector to another one: add that one first, or give \
                 the phase the symmetry that keeps it"
            )
        })?;
        let mut items: Vec<&str> = text.split(',').collect();
        items.splice(3 + count..3 + count, image.iter().map(String::as_str));
        *text = items.join(",");
    }
    Ok(modulated)
}

/// Without a wave vector, the harmonics and satellites that have it, and the waves and crenels of
/// the atoms that go by it.
pub fn without_vector(mut modulated: Modulated, wave: usize) -> Result<Modulated, String> {
    let mut waves: Vec<[f64; 3]> = modulated.waves().collect();
    if waves.len() < 2 || wave >= waves.len() {
        return Err("this is the only wave vector: remove the modulation instead".into());
    }
    let all = harmonics(&modulated);
    for text in &mut modulated.operations {
        let own = Operation::parse(text).map_err(|error| error.to_string())?;
        if own.extra.is_empty() {
            continue;
        }
        let mixes = |(row, fourth): (usize, &braggfit_magnetic::Fourth)| {
            (fourth.waves.iter().enumerate())
                .any(|(column, n)| *n != 0 && (row == wave) != (column == wave))
        };
        if own.extra.iter().enumerate().any(mixes) {
            return Err(format!(
                "{text} takes k{} to another wave vector, so that they stay together: give the \
                 phase another symmetry first",
                wave + 1
            ));
        }
        let mut items: Vec<String> = text.split(',').map(str::to_owned).collect();
        items.remove(3 + wave);
        for item in items.iter_mut().skip(3) {
            for later in wave + 1..waves.len() {
                *item = item.replace(EXTRA[later], EXTRA[later - 1]);
            }
        }
        *text = items.join(",");
    }
    let to: Vec<Option<usize>> = (all.iter())
        .scan(0, |next, own| {
            let is_kept = own[wave] == 0;
            *next += usize::from(is_kept);
            Some(is_kept.then(|| *next - 1))
        })
        .collect();
    for atom in &mut modulated.atoms {
        atom.crenel = atom.crenel.take().and_then(|mut crenel| {
            if crenel.along.is_empty() {
                crenel.along = units(waves.len()).remove(0);
            }
            let is_kept = crenel.along.remove(wave) == 0;
            if crenel.along == units(waves.len() - 1)[0] {
                crenel.along.clear();
            }
            is_kept.then_some(crenel)
        });
    }
    move_waves(&mut modulated.atoms, &to);
    if modulated.atoms.is_empty() {
        return Err(format!(
            "every wave of the atoms goes by k{}: remove the modulation instead",
            wave + 1
        ));
    }
    let without = |list: Vec<Vec<i32>>| -> Vec<Vec<i32>> {
        let mut left: Vec<Vec<i32>> = list.into_iter().filter(|own| own[wave] == 0).collect();
        for own in &mut left {
            own.remove(wave);
        }
        left
    };
    modulated.harmonics = listed(without(all), waves.len() - 1);
    modulated.satellites = without(modulated.satellites);
    waves.remove(wave);
    modulated.wave = waves[0];
    modulated.further_waves = waves[1..].to_vec();
    Ok(modulated)
}

/// With another list of harmonics. A wave of an atom stays with its harmonic where that has another
/// place, keeps its place where another harmonic is written there, and goes with one that is gone.
pub fn with_harmonics(
    mut modulated: Modulated,
    wanted: Vec<Vec<i32>>,
) -> Result<Modulated, String> {
    let count = modulated.waves().count();
    let wanted = match wanted.is_empty() {
        true if count > 1 => units(count),
        true => (1..=used(&modulated).max(1))
            .map(|n| vec![n as i32])
            .collect(),
        false => wanted,
    };
    let before = harmonics(&modulated);
    let to = before.iter().enumerate().map(|(place, own)| {
        let there = wanted.iter().position(|other| other == own);
        let is_new = wanted.get(place).is_some_and(|new| !before.contains(new));
        there.or(is_new.then_some(place))
    });
    move_waves(&mut modulated.atoms, &to.collect::<Vec<_>>());
    if modulated.atoms.is_empty() {
        return Err("no atom has a wave of these harmonics: remove the modulation instead".into());
    }
    modulated.harmonics = listed(wanted, count);
    Ok(modulated)
}

/// Atoms without a wave go.
fn move_waves(atoms: &mut Vec<ModulatedAtom>, to: &[Option<usize>]) {
    fn moved<T: Clone>(list: &mut Vec<T>, to: &[Option<usize>], zero: impl Fn(&T) -> T) {
        let Some(zero) = list.first().map(zero) else {
            return;
        };
        let mut new = Vec::new();
        for (own, to) in list.drain(..).zip(to) {
            let Some(place) = *to else {
                continue;
            };
            if new.len() <= place {
                new.resize(place + 1, zero.clone());
            }
            new[place] = own;
        }
        *list = new;
    }
    for atom in atoms.iter_mut() {
        moved(&mut atom.occupancy, to, |_| [0.0; 2]);
        moved(&mut atom.position, to, |_| Harmonic::default());
        moved(&mut atom.displacement, to, |own| DisplacementWave {
            cosine: vec![0.0; own.cosine.len()],
            sine: vec![0.0; own.sine.len()],
        });
        if let Some(moment) = &mut atom.moment {
            moved(&mut moment.waves, to, |_| Harmonic::default());
        }
    }
    atoms.retain(|atom| {
        let crenel: Option<&Crenel> = atom.crenel.as_ref();
        !atom.occupancy.is_empty()
            || !atom.position.is_empty()
            || !atom.displacement.is_empty()
            || crenel.is_some()
            || atom.moment.is_some()
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atom(position: Vec<Harmonic>) -> ModulatedAtom {
        ModulatedAtom {
            site: "A".into(),
            occupancy: Vec::new(),
            position,
            displacement: Vec::new(),
            crenel: None,
            moment: None,
        }
    }

    fn wave(size: f64) -> Harmonic {
        Harmonic {
            cosine: [size, 0.0, 0.0],
            sine: [0.0; 3],
        }
    }

    fn modulated(waves: &[[f64; 3]], sizes: &[f64], operations: &[&str]) -> Modulated {
        Modulated {
            operations: operations.iter().map(|&text| text.into()).collect(),
            wave: waves[0],
            further_waves: waves[1..].to_vec(),
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: Period::Incommensurate { order: 2 },
            atoms: vec![atom(sizes.iter().map(|size| wave(*size)).collect())],
        }
    }

    fn sizes(modulated: &Modulated) -> Vec<f64> {
        let position = &modulated.atoms[0].position;
        position.iter().map(|own| own.cosine[0]).collect()
    }

    const ALONG: [[f64; 3]; 2] = [[0.0, 0.0, 0.31], [0.0, 0.23, 0.0]];

    #[test]
    fn sums_of_vectors_are_read_as_they_are_written() {
        for (orders, text) in [
            (vec![1, 1], "k1 + k2"),
            (vec![2, -1], "2k1 − k2"),
            (vec![-1, 0, 3], "−k1 + 3k3"),
            (vec![2], "2k"),
            (vec![-1], "−k"),
        ] {
            assert_eq!(combination(&orders), text);
            assert_eq!(combinations(text, orders.len()), Ok(vec![orders]));
        }
        assert_eq!(
            combinations("1 0; k2-K1;", 2),
            Ok(vec![vec![1, 0], vec![-1, 1]])
        );
        for wrong in ["k3", "k", "k0", "1", "1 0 0", "k1 k2", "a", "k1 +"] {
            assert!(combinations(wrong, 2).is_err(), "{wrong}");
        }
    }

    #[test]
    fn a_new_vector_keeps_the_waves_and_the_shifts_of_the_operations() {
        let one = modulated(&ALONG[..1], &[1.0, 2.0], &["-x1,x2+1/2,-x3,-x4+1/2,-1"]);
        let mut chosen = one.clone();
        chosen.satellites = vec![vec![2]];
        let two = with_vector(chosen, ALONG[1]).unwrap();
        assert_eq!(two.operations, ["-x1,x2+1/2,-x3,-x4+1/2,x5,-1"]);
        assert_eq!(two.harmonics, [[1, 0], [2, 0], [0, 1]]);
        assert_eq!(two.satellites, [[2, 0], [0, 1]]);
        assert_eq!(sizes(&two), [1.0, 2.0]);
        assert_eq!(
            without_vector(with_vector(one.clone(), ALONG[1]).unwrap(), 1),
            Ok(one)
        );

        let plain = with_vector(modulated(&ALONG[..1], &[1.0], &[]), ALONG[1]).unwrap();
        assert!(plain.harmonics.is_empty());
        let three = with_vector(plain, [0.2, 0.0, 0.0]).unwrap();
        assert!(three.harmonics.is_empty());
        assert!(with_vector(three, [0.1, 0.0, 0.0]).is_err());
    }

    #[test]
    fn the_first_vector_goes_with_its_waves() {
        let mut two = modulated(&ALONG, &[1.0, 2.0, 3.0], &["-x1,x2,-x3,-x4,x5+1/2"]);
        two.harmonics = vec![vec![1, 0], vec![0, 1], vec![1, 1]];
        two.satellites = vec![vec![1, 0], vec![0, 2]];
        let one = without_vector(two, 0).unwrap();
        assert_eq!((one.wave, one.further_waves.len()), (ALONG[1], 0));
        assert_eq!(one.operations, ["-x1,x2,-x3,x4+1/2"]);
        assert!(one.harmonics.is_empty());
        assert_eq!(one.satellites, [[2]]);
        assert_eq!(sizes(&one), [2.0]);
        assert!(without_vector(one, 0).is_err());
        assert!(without_vector(modulated(&ALONG, &[1.0], &[]), 0).is_err());
        let exchanged = [[0.2, 0.3, 0.0], [-0.2, 0.3, 0.0]];
        let exchanged = modulated(&exchanged, &[1.0, 1.0], &["-x1,x2,-x3,x5,x4"]);
        assert!(without_vector(exchanged, 0).unwrap_err().contains("k1"));
    }

    #[test]
    fn a_crenel_keeps_its_wave_vectors() {
        let with = |waves: &[[f64; 3]], along: &[i32]| {
            let mut own = modulated(waves, &[1.0, 1.0], &[]);
            own.atoms[0].crenel = Some(Crenel {
                along: along.to_vec(),
                centre: 0.3,
                width: 0.6,
                position: Vec::new(),
                displacement: Vec::new(),
            });
            own
        };
        let along = |own: Result<Modulated, String>| {
            let crenel = own.unwrap().atoms.remove(0).crenel;
            crenel.map(|crenel| crenel.along)
        };
        let k = [0.2, 0.0, 0.0];
        assert_eq!(along(with_vector(with(&ALONG[..1], &[]), k)), Some(vec![]));
        let three = with_vector(with(&ALONG, &[1, 1]), k);
        assert_eq!(along(three.clone()), Some(vec![1, 1, 0]));
        assert_eq!(along(without_vector(three.unwrap(), 0)), None);
        assert_eq!(along(without_vector(with(&ALONG, &[]), 1)), Some(vec![]));
        assert_eq!(along(without_vector(with(&ALONG, &[]), 0)), None);
        assert_eq!(
            along(without_vector(with(&ALONG, &[0, 1]), 0)),
            Some(vec![])
        );
        assert_eq!(
            along(without_vector(with(&ALONG, &[0, -1]), 0)),
            Some(vec![-1])
        );
    }

    #[test]
    fn a_wave_stays_with_its_harmonic() {
        let two = modulated(&ALONG, &[1.0, 2.0], &[]);
        let list = |text| combinations(text, 2).unwrap();
        let with = |now: &Modulated, text| with_harmonics(now.clone(), list(text)).unwrap();
        let turned = with(&two, "k2; k1 + k2; k1");
        assert_eq!(sizes(&turned), [2.0, 0.0, 1.0]);
        assert_eq!(with(&turned, "k1; k2").harmonics.len(), 0);
        assert_eq!(sizes(&with(&turned, "k1; k2")), [1.0, 2.0]);
        assert_eq!(sizes(&with(&two, "k1; k1 + k2")), [1.0, 2.0]);
        assert_eq!(sizes(&with(&two, "k2")), [2.0]);
        assert!(with(&two, "").harmonics.is_empty());
        assert_eq!(beyond(&turned), None);
        let period = Period::Incommensurate { order: 1 };
        assert_eq!(beyond(&Modulated { period, ..turned }), Some(vec![1, 1]));
    }
}
