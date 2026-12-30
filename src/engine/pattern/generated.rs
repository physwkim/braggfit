//! Every reflection that a crystal has between two angles.

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::io::Pattern;

use super::integrated::satellite;
use super::{Metric, Model, cell_array};
use crate::engine::experiment::{Reflections, Stack};
use crate::engine::known::Known;
use crate::engine::modulated::Waves;
use crate::engine::{
    Component, EngineError, Extraction, Flipping, IntensityList, Line, ListKind, Param, Params,
    Patterns, Period, Setup, State, TermSpec, calculate, unsupported,
};

/// Of the largest intensity: what the symmetry forbids comes out as rounding.
const NOTHING: f64 = 1.0e-12;
const MOST: f64 = 5.0e5;
/// Within which two places are one, in reciprocal lattice units.
const SAME: f64 = 1.0e-6;

/// Reflections of one phase to generate.
#[derive(Clone, Debug)]
pub struct Generation<'a> {
    pub phase: &'a str,
    /// Å; `None` for that of the pattern.
    pub wavelength: Option<f64>,
    /// 2θ in degrees.
    pub from: f64,
    pub to: f64,
    /// A main reflection that has a satellite at its place has no ratio, and neither is given then.
    pub flipping: Option<Flipping>,
}

/// Reflections at one place of reciprocal space.
#[derive(Clone, Debug, PartialEq)]
pub struct Spot {
    /// A main reflection and the satellites that fall on it, or one of these. Their `phase` is 0.
    pub components: Vec<Component>,
    /// Along a*, b* and c*, the propagation vector included.
    pub indices: [f64; 3],
    /// Degrees.
    pub two_theta: f64,
    /// F² of the cell with extinction, whatever the scale of the phase in its pattern; of an
    /// unpolarized beam.
    pub intensity: f64,
    pub ratio: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Generated {
    pub wavelength: f64,
    /// Those of [`Component::satellite`] other than 0, with where they are from hkl.
    pub waves: Vec<(i32, [f64; 3])>,
    /// By 2θ. The symmetry merges none of them; what it forbids is left out.
    pub spots: Vec<Spot>,
}

/// With the structure, the overall displacement, the extinction and the magnetic domains that the
/// phase has in `pattern` at these parameters.
pub fn generate<'a>(
    patterns: impl Into<Patterns<'a>>,
    params: &Params,
    pattern: &str,
    asked: &Generation<'_>,
) -> Result<Generated, EngineError> {
    let patterns = patterns.into();
    let params = Known::new(&patterns)?.resolve(params)?.params;
    let stack = Stack::new(&patterns, &Reflections::Calculated(&params))?;
    let part = (stack.parts.iter().find(|part| part.name == pattern))
        .ok_or_else(|| unsupported(format!("there is no pattern {pattern}")))?;
    let mut params = part.local(&params)?;
    let phase = (part
        .setup
        .phases
        .iter()
        .position(|own| own.name == asked.phase))
    .ok_or_else(|| unsupported(format!("no phase is named {}", asked.phase)))?;
    let mut setup = alone(part.setup, phase)?;
    let wavelength = (asked.wavelength)
        .or_else(|| params.get("pattern/wavelength").map(|own| own.value))
        .unwrap_or_else(|| part.setup.wavelength());
    if !(wavelength.is_finite() && wavelength > 0.0) {
        return Err(unsupported(
            "the reflections of a crystal need a wavelength above 0".into(),
        ));
    }
    let Generation { from, to, .. } = *asked;
    if !(from >= 0.0 && from < to && to <= 180.0) {
        return Err(unsupported(format!(
            "from {from}° to {to}° is no range of 2θ: it takes 0 ≤ from < to ≤ 180"
        )));
    }
    setup.lines = vec![Line::sharp(wavelength)];

    // The places do not depend on the list, which has to have something.
    let first = Component {
        hkl: [1, 0, 0],
        ..Component::default()
    };
    let probe = listed(&setup, None, vec![vec![first]])?;
    let model = Model::new(&probe)?;
    for (name, value) in model.defaults() {
        let state = State::Fixed;
        (params.entry(name.clone())).or_insert(Param { value, state });
    }
    for (name, value) in [
        (format!("{}/scale", asked.phase), 1.0),
        ("pattern/wavelength".to_owned(), wavelength),
    ] {
        if let Some(own) = params.get_mut(&name) {
            own.value = value;
        }
    }
    let mut places = model.places(&params, wavelength, [from, to])?;
    if asked.flipping.is_some() {
        let group = &setup.phases[0].structure.space_group;
        for place in &mut places {
            let is_alone = place.components.iter().all(|part| part.satellite == 0)
                || place.components.iter().all(|part| part.satellite != 0);
            if is_alone {
                continue;
            }
            let main = place.components.iter().find(|part| part.satellite == 0);
            let hkl = main.expect("one of both").hkl;
            match (group.is_systematically_absent(hkl)).map_err(crate::engine::upstream)? {
                true => place.components.retain(|part| part.satellite != 0),
                false => place.components.clear(),
            }
        }
        places.retain(|own| !own.components.is_empty());
    }
    if places.is_empty() {
        return Err(unsupported(format!(
            "{} has no reflection from {from}° to {to}° at {wavelength} Å",
            asked.phase
        )));
    }
    let of = |flipping, places: &[Place]| {
        let components = places.iter().map(|own| own.components.clone());
        let setup = listed(&setup, flipping, components.collect())?;
        let mut found = calculate(&setup, &params)?.calculated;
        found.truncate(places.len());
        Ok::<_, EngineError>(found)
    };
    let intensities = of(None, &places)?;
    let least = NOTHING * intensities.iter().copied().fold(0.0, f64::max);
    let (places, intensities): (Vec<_>, Vec<_>) = (places.into_iter().zip(intensities))
        .filter(|(_, intensity)| *intensity > least)
        .unzip();
    let ratios = match asked.flipping {
        Some(_) if !places.is_empty() => {
            let ratios = of(asked.flipping.clone(), &places)?;
            ratios.into_iter().map(Some).collect()
        }
        _ => vec![None; places.len()],
    };
    let spots = places.into_iter().zip(intensities).zip(ratios);
    let spots = spots.map(|((place, intensity), ratio)| Spot {
        components: place.components,
        indices: place.indices,
        two_theta: place.two_theta,
        intensity,
        ratio,
    });
    let waves = model.waves_of(&params)?.into_iter().skip(1);
    Ok(Generated {
        wavelength,
        waves: waves.map(|(number, _, wave)| (number, wave)).collect(),
        spots: spots.collect(),
    })
}

/// What a crystal of one phase has of the setup of a pattern.
fn alone(setup: &Setup, phase: usize) -> Result<Setup, EngineError> {
    let own = &setup.phases[phase];
    if own.lebail || own.intensities.is_some() || own.atoms().is_empty() {
        return Err(unsupported(format!(
            "{}: the intensities of a crystal are calculated from atoms, and it has none in this \
             pattern",
            own.name
        )));
    }
    let mut phase_alone = own.clone();
    (phase_alone.own_widths, phase_alone.particle_um) = (false, None);
    (phase_alone.shape, phase_alone.extraction) = (None, Extraction::default());
    let phases = vec![phase_alone];
    let kept = setup.terms.iter().filter_map(|term| match term.spec()? {
        mut own @ TermSpec::BeckerCoppens { .. } => {
            let TermSpec::BeckerCoppens { phase: of, .. } = &mut own else {
                return None;
            };
            let is_own = *of == phase;
            *of = 0;
            is_own.then_some(own)
        }
        TermSpec::OverallDisplacement { phase: of, b } if of == phase => {
            Some(TermSpec::OverallDisplacement { phase: 0, b })
        }
        TermSpec::Extinction {
            phase: of,
            model,
            start,
        } if of == phase => Some(TermSpec::Extinction {
            phase: 0,
            model,
            start,
        }),
        TermSpec::MagneticDomains { phase: of, domains } if of == phase => {
            Some(TermSpec::MagneticDomains { phase: 0, domains })
        }
        _ => None,
    });
    let terms = kept
        .map(|spec| spec.build(&phases))
        .collect::<Result<_, _>>()?;
    Ok(Setup {
        phases,
        terms,
        weighting: None,
        axial: None,
        shape: None,
        radius_mm: None,
        background_terms: 0,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        ..setup.clone()
    })
}

/// With the first one again at the end, since a pattern has two points or more.
fn listed(
    setup: &Setup,
    flipping: Option<Flipping>,
    mut observations: Vec<Vec<Component>>,
) -> Result<Setup, EngineError> {
    let mut setup = setup.clone();
    observations.extend(observations.first().cloned());
    let count = observations.len();
    setup.data = Arc::new(Pattern {
        two_theta: (1..=count).map(|n| n as f64).collect(),
        intensity: vec![0.0; count],
        sigma: None,
    });
    let list = TermSpec::Intensities(IntensityList {
        kind: ListKind::Crystal,
        half_wavelength: false,
        domain_scales: false,
        weights: Vec::new(),
        flipping,
        observations: Arc::new(observations),
    });
    setup.terms.push(list.build(&setup.phases)?);
    Ok(setup)
}

struct Place {
    components: Vec<Component>,
    indices: [f64; 3],
    two_theta: f64,
}

impl Model<'_> {
    /// Those of the only phase, by 2θ.
    fn places(
        &self,
        params: &Params,
        wavelength: f64,
        [from, to]: [f64; 2],
    ) -> Result<Vec<Place>, EngineError> {
        let phase = &self.phases[0];
        let cell = phase.lattice.to_cell(&self.lattice_values(0, params)?)?;
        let geometry = cell.geometry().map_err(crate::engine::upstream)?;
        let highest = 2.0 * (0.5 * to).to_radians().sin() / wavelength;
        let count = 4.0 / 3.0 * std::f64::consts::PI * geometry.volume_angstrom3 * highest.powi(3);
        let waves = self.waves_of(params)?;
        let expected = count * waves.len() as f64;
        if expected > MOST {
            return Err(unsupported(format!(
                "{} has some {expected:.1e} reflections up to {to}° at {wavelength} Å, more than \
                 {MOST:.0e}",
                self.setup.phases[0].name
            )));
        }
        let metric = Metric::new(cell_array(&cell));
        let edges = [cell.a_angstrom, cell.b_angstrom, cell.c_angstrom];
        // |h| = |r*·a| ≤ a/d
        let ends = |i: usize, wave: [f64; 3]| {
            let reach = edges[i] * highest;
            (-reach - wave[i]).ceil() as i32..=(reach - wave[i]).floor() as i32
        };
        // Those at the same place, which rounding must not tell apart.
        let mut found: BTreeMap<[i64; 3], (Place, Vec<usize>)> = BTreeMap::new();
        for &(number, kind, wave) in &waves {
            for h in ends(0, wave) {
                for k in ends(1, wave) {
                    for l in ends(2, wave) {
                        let hkl = [h, k, l];
                        let indices = std::array::from_fn(|i| f64::from(hkl[i]) + wave[i]);
                        let sine = 0.5 * wavelength * metric.q_squared(indices).0.sqrt();
                        if !(sine > 1.0e-9 && sine <= 1.0) {
                            continue;
                        }
                        let two_theta = 2.0 * sine.asin().to_degrees();
                        if two_theta < from || two_theta > to {
                            continue;
                        }
                        if number != 0 && !self.is_of_lattice(hkl, wave) {
                            continue;
                        }
                        let component = Component {
                            hkl,
                            satellite: number,
                            ..Component::default()
                        };
                        let key = indices.map(|c: f64| (c / SAME).round() as i64);
                        let (place, kinds) = found.entry(key).or_insert_with(|| {
                            let components = Vec::new();
                            let place = Place {
                                components,
                                indices,
                                two_theta,
                            };
                            (place, Vec::new())
                        });
                        if kinds.contains(&kind) {
                            continue;
                        }
                        kinds.push(kind);
                        place.components.push(component);
                    }
                }
            }
        }
        let mut found: Vec<_> = found.into_values().map(|own| own.0).collect();
        found.sort_by_key(|own| (own.two_theta * 1.0e6).round() as i64);
        Ok(found)
    }

    /// Every [`Component::satellite`] of the only phase, what it is a wave of and its vector. One
    /// of a kind has the whole intensity at a place where several of the kind meet: hkl + k and
    /// hkl - k of half a lattice vector, or all orders of a commensurate structure.
    fn waves_of(&self, params: &Params) -> Result<Vec<(i32, usize, [f64; 3])>, EngineError> {
        let mut all = vec![(0, 0, [0.0; 3])];
        let Some(waves) = &self.phases[0].waves else {
            return Ok(all);
        };
        let own = self.own(0, params)?;
        match waves {
            Waves::Magnetic(_) => {
                for wave in 0..waves.wave_count() {
                    let along = waves.along(&satellite(wave, 1), &own);
                    // The main reflections have it.
                    if along.iter().all(|c| c.abs() < 1.0e-9) {
                        continue;
                    }
                    let number = wave as i32 + 1;
                    all.push((number, wave + 1, along));
                    all.push((-number, wave + 1, along.map(|c| 0.0 - c)));
                }
            }
            Waves::Modulated(_) => {
                let own_waves = self.setup.phases[0].modulated.as_ref();
                let own_waves = own_waves.expect("the waves are its");
                let one = matches!(own_waves.period, Period::Commensurate { .. });
                for n in own_waves.numbers().wanted() {
                    for (order, kind) in [(n, 2 * n - 1), (-n, 2 * n)] {
                        let kind = if one { 0 } else { kind as usize };
                        all.push((order, kind, waves.along(&satellite(0, order), &own)));
                    }
                }
            }
        }
        Ok(all)
    }

    fn is_of_lattice(&self, hkl: [i32; 3], wave: [f64; 3]) -> bool {
        match &self.phases[0].waves {
            Some(Waves::Magnetic(magnetic)) => magnetic.is_of_lattice(hkl, wave),
            _ => true,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{directional, modulated, modulated_twice};
    use super::*;
    use crate::engine::{Radiation, initial_parameters};

    const ASKED: Generation<'_> = Generation {
        phase: "g",
        wavelength: Some(1.3),
        from: 10.0,
        to: 50.0,
        flipping: None,
    };

    fn generated(setup: &Setup, asked: &Generation<'_>) -> Generated {
        generate(setup, &initial_parameters(setup).unwrap(), "pattern", asked).unwrap()
    }

    /// By angle, what a powder has: its lines and the intensity that a list of kind powder gives
    /// for one reflection of each set of equivalents.
    fn powder(setup: &Setup) -> (BTreeMap<i64, f64>, BTreeMap<i64, f64>) {
        let mut alone = alone(setup, 0).unwrap();
        alone.lines = vec![Line::sharp(1.3)];
        let mut params = initial_parameters(setup).unwrap();
        params.get_mut("g/scale").unwrap().value = 1.0;
        let mut whole = setup.clone();
        whole.lines.clone_from(&alone.lines);
        let mut model = Model::new(&whole).unwrap();
        model.generate(&params, (&whole.lines, 50.0)).unwrap();
        let (phase, magnetic) = (&model.phases[0], setup.phases[0].magnetic.as_ref());
        // Of k = 0 the main reflections have both parts, also those that the nuclei leave out.
        let still = magnetic.is_some_and(|own| own.waves == [[0.0; 3]]);
        let first = if still { phase.hkl.len() } else { 0 };
        let main = phase.hkl.iter().map(|&hkl| (hkl, 0));
        let satellites = phase.satellites.iter().map(|own| match magnetic {
            Some(_) if still => (own.hkl, 0),
            Some(_) => (own.hkl, own.order * (own.wave as i32 + 1)),
            None => (own.hkl, own.order),
        });
        let all = main.chain(satellites).zip(&phase.multiplicity).skip(first);
        let components = all.map(|((hkl, satellite), &count)| {
            let multiplicity = Some(count as u32);
            vec![Component {
                hkl,
                satellite,
                multiplicity,
                ..Component::default()
            }]
        });
        let mut list = listed(&alone, None, components.collect()).unwrap();
        let TermSpec::Intensities(mut own) = list.terms.pop().unwrap().spec().unwrap() else {
            unreachable!()
        };
        own.kind = ListKind::Powder;
        list.terms
            .push(TermSpec::Intensities(own).build(&list.phases).unwrap());
        let areas = calculate(&list, &params).unwrap().calculated;
        let cell = phase
            .lattice
            .to_cell(&model.lattice_values(0, &params).unwrap());
        let metric = Metric::new(cell_array(&cell.unwrap()));
        let most = areas.iter().copied().fold(0.0, f64::max);
        let (mut counts, mut sums) = (BTreeMap::new(), BTreeMap::new());
        let indices = model.indices(0, &params).unwrap().into_iter().skip(first);
        let multiplicity = phase.multiplicity.iter().skip(first);
        for ((hkl, count), area) in indices.zip(multiplicity).zip(areas) {
            let sine = 0.65 * metric.q_squared(hkl).0.sqrt();
            let angle = 2.0 * sine.min(1.0).asin().to_degrees();
            if (10.0..=50.0).contains(&angle) && area > 1.0e-9 * most {
                *counts.entry(at(angle)).or_default() += *count as f64;
                let lorentz = 1.0 / (sine * sine * (1.0 - sine * sine).sqrt());
                *sums.entry(at(angle)).or_default() += area / lorentz;
            }
        }
        (counts, sums)
    }

    fn at(angle: f64) -> i64 {
        (angle * 1.0e5).round() as i64
    }

    #[test]
    fn a_crystal_has_all_that_a_powder_adds_up() {
        let mut commensurate = modulated(Radiation::Neutron);
        let own = commensurate.phases[0].modulated.as_mut().unwrap();
        own.wave = [0.0, 0.0, 0.5];
        own.period = Period::Commensurate { phase: 0.1 };
        for setup in [
            directional(&[[0.0; 3]], true),
            directional(&[[0.5, 0.0, 0.5]], true),
            directional(&[[0.13, 0.21, 0.0], [0.0, 0.0, 0.32]], true),
            directional(&[[0.13, 0.21, 0.37]], false),
            modulated(Radiation::Neutron),
            modulated_twice(Radiation::Neutron),
            commensurate,
        ] {
            let found = generated(&setup, &ASKED);
            let (counts, sums) = powder(&setup);
            let (mut seen, mut added) = (BTreeMap::new(), BTreeMap::new());
            for spot in &found.spots {
                *seen.entry(at(spot.two_theta)).or_default() += spot.components.len() as f64;
                *added.entry(at(spot.two_theta)).or_default() += spot.intensity;
            }
            assert!(seen.len() > 5);
            assert_eq!(seen, counts);
            let most: f64 = sums.values().copied().fold(0.0, f64::max);
            for (at, sum) in &sums {
                let added: f64 = added[at];
                assert!((added - sum).abs() < 1.0e-8 * most, "{at}: {added} {sum}");
            }
        }
    }

    #[test]
    fn a_flipping_ratio_is_beside_the_intensity_without_polarization() {
        let setup = directional(&[[0.0; 3]], true);
        let flipping = Flipping {
            field: [0.0, 0.0, 1.0],
            polarization: 0.95,
            flipper: 0.98,
            listed_nuclei: false,
            twin_fields: Vec::new(),
            angle: None,
        };
        let plain = generated(&setup, &ASKED);
        let ratios = generated(
            &setup,
            &Generation {
                flipping: Some(flipping),
                ..ASKED
            },
        );
        assert_eq!(plain.spots.len(), ratios.spots.len());
        for (one, other) in plain.spots.iter().zip(&ratios.spots) {
            assert_eq!((one.intensity, one.ratio), (other.intensity, None));
            assert!(other.ratio.unwrap() > 0.0);
        }
        assert!(
            ratios
                .spots
                .iter()
                .any(|own| (own.ratio.unwrap() - 1.0).abs() > 0.01)
        );
    }

    #[test]
    fn satellites_have_flipping_ratios_where_the_nuclei_have_nothing() {
        let asked = Generation {
            flipping: Some(Flipping {
                field: [0.0, 0.0, 1.0],
                polarization: 0.95,
                flipper: 0.98,
                listed_nuclei: false,
                twin_fields: Vec::new(),
                angle: None,
            }),
            ..ASKED
        };
        let away = generated(&directional(&[[0.13, 0.21, 0.0]], true), &asked);
        let of = |sign: i32| {
            let own = away.spots.iter().filter(move |spot| {
                spot.components.len() == 1 && spot.components[0].satellite == sign
            });
            own.map(|spot| (spot.ratio.unwrap() - 1.0).abs())
        };
        assert!(of(0).count() > 5 && of(0).all(|off| off < 1.0e-12));
        assert!([1, -1].iter().all(|sign| of(*sign).any(|off| off > 0.05)));

        // P 2₁2₁2₁ leaves out the odd ones of the axes alone.
        let whole = generated(&directional(&[[0.0, 0.0, 1.0]], true), &asked);
        assert!(!whole.spots.is_empty());
        for spot in &whole.spots {
            assert!(spot.components.iter().all(|part| part.satellite != 0));
            let is_axis = spot.indices.iter().filter(|c| c.abs() > 0.5).count() == 1;
            assert!(is_axis && spot.indices.iter().any(|c| c.abs() % 2.0 == 1.0));
        }
    }

    #[test]
    fn what_cannot_be_generated_is_refused() {
        let setup = directional(&[[0.0; 3]], true);
        let params = initial_parameters(&setup).unwrap();
        for (asked, why) in [
            (
                Generation {
                    phase: "h",
                    ..ASKED
                },
                "no phase is named h",
            ),
            (
                Generation {
                    from: 60.0,
                    ..ASKED
                },
                "no range of 2θ",
            ),
            (
                Generation {
                    wavelength: Some(0.0),
                    ..ASKED
                },
                "a wavelength above 0",
            ),
            (
                Generation {
                    wavelength: Some(0.01),
                    to: 180.0,
                    ..ASKED
                },
                "more than",
            ),
            (
                Generation {
                    wavelength: Some(100.0),
                    ..ASKED
                },
                "has no reflection",
            ),
        ] {
            let error = generate(&setup, &params, "pattern", &asked).unwrap_err();
            assert!(error.to_string().contains(why), "{error}");
        }
        let mut extracted = setup;
        extracted.phases[0].lebail = true;
        let error = generate(&extracted, &params, "pattern", &ASKED).unwrap_err();
        assert!(
            error.to_string().contains("calculated from atoms"),
            "{error}"
        );
    }
}
