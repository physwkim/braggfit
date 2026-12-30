use std::collections::BTreeMap;

use crate::engine::{
    EngineError, FormFactor, MagneticCurve, Moments, Phase, TabulatedLength, anomalous_factors,
    form_factor, read_filled, tabulated_length,
};
use phasesmith_crystallography::PreparedXrayScattering;

use super::codes::Codes;
use super::pattern::Plan;
use super::{ExportError, Loss, at};
use crate::pcr::convert::{OTHER_CURVES, Spline, species};
use crate::pcr::model::{Form, Scattering};
use crate::pcr::text::{At, Number};

/// The program loses its place in the file after a table of more.
const POINTS: usize = 57;
/// Share of the curve by which a table joined by straight lines may miss it.
const MISSED: f64 = 1e-3;
/// Above it the two lines of a tube need two f′ or f″, in electrons.
const APART: f64 = 0.1;

#[derive(Clone, PartialEq)]
enum Curve {
    Table(String),
    Own(FormFactor),
}

/// What an atom does in one pattern.
#[derive(Clone, PartialEq)]
enum Power {
    /// In fm.
    Length([f64; 2]),
    Cloud {
        curve: Curve,
        anomalous: [f64; 2],
    },
}

type Powers = Vec<Option<Power>>;

struct Kind {
    name: String,
    element: String,
    /// By pattern; `None` where no atom of the kind is in it.
    powers: Powers,
}

pub struct Kinds {
    all: Vec<Kind>,
    /// By phase and label.
    of: BTreeMap<(String, String), usize>,
    moments: Vec<Carrier>,
}

/// A magnetic form factor.
struct Carrier {
    name: String,
    element: String,
    curve: MagneticCurve,
    /// By pattern.
    is_there: Vec<bool>,
    /// The phases and names of the magnetic atoms that have it.
    of: Vec<(String, String)>,
}

impl Kinds {
    pub fn magnetic_name(&self, phase: &str, atom: &str) -> &str {
        let has = |own: &&Carrier| own.of.iter().any(|(p, a)| p == phase && a == atom);
        self.moments.iter().find(has).map_or("", |own| &own.name)
    }

    fn magnetic_lines(
        &self,
        pattern: usize,
        shortest: f64,
        codes: &mut Codes,
    ) -> Vec<At<Scattering>> {
        let there = || self.moments.iter().filter(|own| own.is_there[pattern]);
        let is_table = there().any(|own| plain(&own.curve).is_none());
        let line = |own: &Carrier| {
            let what = format!("form factor {}", own.name);
            let form = match plain(&own.curve).filter(|_| !is_table) {
                Some(row) => Form::Gaussians(at(row.map(|v| codes.number(&what, v)).to_vec())),
                None => {
                    let given = match &own.curve {
                        MagneticCurve::Table(given) => given.as_slice(),
                        _ => &[],
                    };
                    let points = points(shortest, given, |s| strength(&own.curve, s), &what, codes);
                    joined(&points, &own.name, |s| strength(&own.curve, s), codes);
                    Form::Table(points)
                }
            };
            at(Scattering {
                name: own.name.clone(),
                dfp: Number::default(),
                dfpp: Number::default(),
                ity: 1,
                form,
            })
        };
        there().map(line).collect()
    }

    pub fn name(&self, phase: &str, label: &str) -> &str {
        let at = self.of.get(&(phase.into(), label.into()));
        at.map_or("", |&at| &self.all[at].name)
    }

    pub fn lines(&self, pattern: usize, plan: &Plan, codes: &mut Codes) -> Vec<At<Scattering>> {
        let powers = || {
            let all = self.all.iter();
            all.filter_map(|kind| Some((kind, kind.powers[pattern].as_ref()?)))
        };
        let lines = plan.setup.lines.iter();
        let shortest = lines.fold(f64::INFINITY, |least, line| line.wavelength.min(least));
        let of_beams = plan.list.as_ref().and_then(|list| list.shortest);
        let shortest = of_beams.unwrap_or(shortest);
        // One line of coefficients or a table is for all of a pattern.
        let is_table = powers().any(|(kind, power)| match power {
            Power::Length(_) => false,
            Power::Cloud { curve, .. } => match curve {
                Curve::Table(key) => !is_known(&kind.name, key),
                Curve::Own(FormFactor::Gaussians { terms, .. }) => terms.len() > 4,
                Curve::Own(FormFactor::Table(_)) => true,
            },
        });
        let line = |kind: &Kind, pair: [f64; 2], ity, form, codes: &mut Codes| {
            let what = format!("f′ or f″ or the length of {}", kind.name);
            let [dfp, dfpp] = pair.map(|v| codes.number(&what, v));
            at(Scattering {
                name: kind.name.clone(),
                dfp,
                dfpp,
                ity,
                form,
            })
        };
        let lines = powers().map(|(kind, power)| {
            let what = format!("form factor {}", kind.name);
            match power {
                Power::Length(length) => {
                    let tenth = length.map(|b| b / 10.0);
                    line(kind, tenth, 0, Form::Tabulated, codes)
                }
                Power::Cloud { curve, anomalous } => match curve {
                    Curve::Table(key) if is_known(&kind.name, key) => {
                        line(kind, *anomalous, 2, Form::Tabulated, codes)
                    }
                    Curve::Own(FormFactor::Gaussians { terms, constant }) if !is_table => {
                        let mut row: Vec<_> = terms
                            .iter()
                            .flatten()
                            .map(|v| codes.number(&what, *v))
                            .collect();
                        row.resize(8, Number::default());
                        row.push(codes.number(&what, *constant));
                        line(kind, *anomalous, 0, Form::Gaussians(at(row)), codes)
                    }
                    curve => {
                        let given = match curve {
                            Curve::Own(FormFactor::Table(given)) => given.as_slice(),
                            _ => &[],
                        };
                        let points = points(shortest, given, |s| height(curve, s), &what, codes);
                        joined(&points, &kind.name, |s| height(curve, s), codes);
                        line(kind, *anomalous, 0, Form::Table(points), codes)
                    }
                },
            }
        });
        let mut lines: Vec<_> = lines.collect();
        lines.extend(self.magnetic_lines(pattern, shortest, codes));
        lines
    }
}

/// The program joins the points of a table by straight lines.
fn joined(points: &[At<[Number; 2]>], name: &str, height: impl Fn(f64) -> f64, codes: &mut Codes) {
    let missed = points.windows(2).map(|pair| {
        let [[low, first], [high, second]] = [0, 1].map(|i| pair[i].item.map(|v| v.get()));
        (height((low + high) / 4000.0) - (first + second) / 2.0).abs()
    });
    let missed = missed.fold(0.0, f64::max) / height(0.0).abs();
    if missed > MISSED {
        let reason = format!(
            "FullProf joins the points of the table by straight lines, which miss the curve by up \
             to {:.2} % of its first value",
            100.0 * missed
        );
        codes.leave(format!("form factor {name}"), reason, Loss::Program);
    }
}

fn points(
    shortest: f64,
    given: &[[f64; 2]],
    height: impl Fn(f64) -> f64,
    what: &str,
    codes: &mut Codes,
) -> Vec<At<[Number; 2]>> {
    let mut row = |s: f64| at([2000.0 * s, height(s)].map(|v| codes.number(what, v)));
    // The spline through its own points and others on it is the same one.
    if (2..=POINTS).contains(&given.len()) {
        let parts = (POINTS - 1) / (given.len() - 1);
        let part = |pair: &[[f64; 2]], i: usize| {
            pair[0][0] + (pair[1][0] - pair[0][0]) * i as f64 / parts as f64
        };
        let inner = (given.windows(2)).flat_map(|pair| (0..parts).map(move |i| part(pair, i)));
        let last = given[given.len() - 1][0];
        return inner.chain([last]).map(row).collect();
    }
    let point = |i: usize| {
        let part = i as f64 / (POINTS - 1) as f64;
        row(match given.last() {
            // Constant from its last point on.
            Some([last, _]) => part * last.min(1.0 / shortest),
            // Closer where the curve bends.
            None => part.powf(1.5) / shortest,
        })
    };
    (0..POINTS).map(point).collect()
}

/// `A a B b C c D`, if that is all of it.
fn plain(curve: &MagneticCurve) -> Option<[f64; 7]> {
    let MagneticCurve::Integrals(terms) = curve else {
        return None;
    };
    let [term] = terms.as_slice() else {
        return None;
    };
    let [[a, x], [b, y], [c, z]] = term.gaussians;
    let w = term.weight;
    // The program uses the first two alone where the third is 0.
    let is_whole = b != 0.0 || c == 0.0 && term.constant == 0.0;
    (term.order == 0 && is_whole).then_some([w * a, x, w * b, y, w * c, z, w * term.constant])
}

fn strength(curve: &MagneticCurve, s: f64) -> f64 {
    match curve {
        MagneticCurve::Integrals(terms) => {
            let each = terms.iter().map(|term| {
                let sum = term.gaussians.iter().map(|[a, x]| a * (-x * s * s).exp());
                let sum = sum.sum::<f64>() + term.constant;
                term.weight * sum * if term.order == 0 { 1.0 } else { s * s }
            });
            each.sum()
        }
        MagneticCurve::Table(points) => between(points, s, 2),
        MagneticCurve::Slater(_) | MagneticCurve::Orbitals(_) => 1.0,
    }
}

/// Whether the program has this curve under this name.
fn is_known(name: &str, key: &str) -> bool {
    !OTHER_CURVES.contains(&key) && species(name).as_deref() == Some(key)
}

fn height(curve: &Curve, s: f64) -> f64 {
    match curve {
        Curve::Table(key) => PreparedXrayScattering::new([key.as_str()])
            .and_then(|table| table.evaluate(&[s]))
            .map_or(0.0, |batch| batch.real[0]),
        Curve::Own(FormFactor::Gaussians { terms, constant }) => {
            let terms = terms.iter().map(|[a, b]| a * (-b * s * s).exp());
            constant + terms.sum::<f64>()
        }
        Curve::Own(FormFactor::Table(points)) => between(points, s, 1),
    }
}

/// The natural spline of the calculation through the points, in this power of s, level beyond.
fn between(points: &[[f64; 2]], s: f64, power: i32) -> f64 {
    let at: Vec<f64> = points.iter().map(|[x, _]| x.powi(power)).collect();
    let heights: Vec<f64> = points.iter().map(|[_, y]| *y).collect();
    let Some(ends) = at.first().zip(at.last()) else {
        return 0.0;
    };
    let x = s.powi(power).clamp(*ends.0, *ends.1);
    match Spline::new(&at) {
        Some(spline) if at.len() > 1 => spline.height(&heights, x),
        _ => heights[0],
    }
}

fn moments(plans: &[Plan], codes: &mut Codes) -> Vec<Carrier> {
    let mut made: Vec<Carrier> = Vec::new();
    for (pattern, plan) in plans.iter().enumerate().filter(|(_, plan)| plan.is_neutron) {
        // A density along a field names its form factor by the atom.
        if plan.list.as_ref().is_some_and(|list| list.field.is_some()) {
            continue;
        }
        for phase in plan.phases.iter().filter(|phase| !phase.lebail) {
            let own = phase.magnetic.as_ref().map(|magnetic| &magnetic.moments);
            let atoms: Vec<_> = match own {
                None => Vec::new(),
                Some(Moments::Atoms(all)) => (all.iter())
                    .map(|own| (&own.name, &own.site, &own.form_factor, &own.multipoles))
                    .collect(),
                Some(Moments::Modes(all)) => (all.iter())
                    .map(|own| (&own.name, &own.site, &own.form_factor, &own.multipoles))
                    .collect(),
            };
            let modulated = phase.modulated.iter().flat_map(|own| &own.atoms);
            let atoms = atoms.into_iter().chain(modulated.filter_map(|own| {
                let moment = own.moment.as_ref()?;
                Some((
                    &own.site,
                    &own.site,
                    &moment.form_factor,
                    &moment.multipoles,
                ))
            }));
            for (name, site, factor, multipoles) in atoms {
                let what = format!("the magnetic form factor of {}/{name}", phase.name);
                let is_density = matches!(
                    factor.curve,
                    MagneticCurve::Slater(_) | MagneticCurve::Orbitals(_)
                );
                if is_density || !multipoles.is_empty() {
                    let reason = "a density of the moment is not written by this version";
                    codes.leave(what, reason, Loss::Curve);
                }
                let of = (phase.name.clone(), name.clone());
                let element = element(phase, site);
                let same = |own: &&mut Carrier| own.curve == factor.curve && own.element == element;
                match made.iter_mut().find(same) {
                    Some(own) => {
                        own.is_there[pattern] = true;
                        own.of.push(of);
                    }
                    None => {
                        let mut is_there = vec![false; plans.len()];
                        is_there[pattern] = true;
                        made.push(Carrier {
                            name: magnetic_name(factor.ion.as_deref(), &element, &made),
                            element,
                            curve: factor.curve.clone(),
                            is_there,
                            of: vec![of],
                        });
                    }
                }
            }
        }
    }
    made
}

fn element(phase: &Phase, site: &str) -> String {
    let sites = phase.sites();
    let own = sites.iter().find(|own| own.label == site);
    own.map(|own| own.element.to_ascii_uppercase())
        .unwrap_or_default()
}

/// `MFE3` of `Fe3+`, or a free name of as many characters.
fn magnetic_name(ion: Option<&str>, element: &str, taken: &[Carrier]) -> String {
    let is_free = |name: &String| !taken.iter().any(|own| own.name == *name);
    let ion = ion.unwrap_or_default().trim_end_matches('+');
    let is_ion = ion.ends_with(|c: char| c.is_ascii_digit())
        && ion.len() <= 3
        && ion
            .trim_end_matches(|c: char| c.is_ascii_digit())
            .eq_ignore_ascii_case(element)
        && ion.chars().all(|c| c.is_ascii_alphanumeric());
    let own = is_ion.then(|| format!("M{}", ion.to_ascii_uppercase()));
    let of_element = (0..10).flat_map(|n| ["M", "J"].map(|letter| format!("{letter}{element}{n}")));
    let mut names = own.into_iter().chain(of_element);
    names.find(is_free).unwrap_or_default()
}

struct Species {
    element: String,
    charge: Option<i32>,
    isotope: Option<u32>,
}

fn in_cif(phase: &Phase) -> Result<BTreeMap<String, Species>, EngineError> {
    let read = read_filled(phase.cif())?;
    let sites = read.structure.sites.into_iter();
    Ok(sites
        .map(|site| {
            let own = Species {
                element: site.element_symbol,
                charge: site.charge,
                isotope: site.isotope,
            };
            (site.site_id, own)
        })
        .collect())
}

fn power(
    plan: &Plan,
    phase: &Phase,
    label: &str,
    atom: &Species,
    codes: &mut Codes,
) -> Result<Power, EngineError> {
    let element = &atom.element;
    let what = format!("{}/{label}", phase.name);
    if plan.is_neutron {
        if let Some(length) = phase.lengths.get(label) {
            return Ok(Power::Length([length.real, length.imaginary]));
        }
        return Ok(Power::Length(
            match tabulated_length(element, atom.isotope) {
                TabulatedLength::Agreed(length) | TabulatedLength::Disputed(length, _) => {
                    [length, 0.0]
                }
                TabulatedLength::Refused(reason) => {
                    codes.leave(what, reason, Loss::Curve);
                    [0.0; 2]
                }
            },
        ));
    }
    let curve = match phase.form_factors.get(label) {
        Some(own) => Curve::Own(own.clone()),
        None => match form_factor(element, atom.charge).or_else(|| form_factor(element, None)) {
            Some(key) => Curve::Table(key),
            None => {
                codes.leave(what, "no form factor is known for it", Loss::Curve);
                return Ok(Power::Length([0.0; 2]));
            }
        },
    };
    let mut pairs = Vec::new();
    for (i, line) in plan.setup.lines.iter().enumerate() {
        let pair = match phase.anomalous.sites.get(label) {
            Some(pairs) => pairs.get(i).or(pairs.first()).copied().unwrap_or_default(),
            None if phase.anomalous.table => anomalous_factors(element, line.wavelength)?.0,
            None => [0.0; 2],
        };
        pairs.push((line.weight, pair));
    }
    let whole: f64 = pairs.iter().map(|(weight, _)| weight).sum();
    let anomalous = [0, 1].map(|k| {
        let parts = pairs.iter().map(|(weight, pair)| weight * pair[k]);
        parts.sum::<f64>() / whole
    });
    let apart = (pairs
        .iter()
        .flat_map(|(_, pair)| [pair[0] - anomalous[0], pair[1] - anomalous[1]]))
    .fold(0.0_f64, |most, d| most.max(d.abs()));
    if apart > 0.0 {
        let loss = if apart > APART {
            Loss::Curve
        } else {
            Loss::Refinement
        };
        let of = |[real, imaginary]: [f64; 2]| format!("{real:.4} and {imaginary:.4}");
        let own = plan.setup.lines.iter().zip(&pairs);
        let own =
            own.map(|(line, (_, pair))| format!("{} at {} \u{c5}", of(*pair), line.wavelength));
        let own: Vec<_> = own.collect();
        let reason = format!(
            "f\u{2032} and f\u{2033} are {}; the file has their mean, {}, for both lines",
            own.join(", "),
            of(anomalous),
        );
        codes.leave(format!("{element} of {}", plan.scope.pattern), reason, loss);
    }
    Ok(Power::Cloud { curve, anomalous })
}

pub fn kinds(plans: &[Plan], codes: &mut Codes) -> Result<Kinds, ExportError> {
    let mut found: BTreeMap<(String, String), (String, Powers)> = BTreeMap::new();
    let mut order = Vec::new();
    for (at, plan) in plans.iter().enumerate() {
        for phase in plan.phases {
            let has_nuclei = phase.magnetic.as_ref().is_none_or(|own| own.nuclear);
            if phase.lebail || phase.intensities.is_some() || !has_nuclei {
                continue;
            }
            let atoms = in_cif(phase)?;
            for site in phase.sites() {
                let Some(atom) = atoms.get(&site.label) else {
                    continue;
                };
                let power = power(plan, phase, &site.label, atom, codes)?;
                let key = (phase.name.clone(), site.label.clone());
                let (_, powers) = found.entry(key.clone()).or_insert_with(|| {
                    order.push(key);
                    (atom.element.clone(), vec![None; plans.len()])
                });
                powers[at] = Some(power);
            }
        }
    }
    let mut kinds = Kinds {
        all: Vec::new(),
        of: BTreeMap::new(),
        moments: moments(plans, codes),
    };
    for key in order {
        let Some((element, powers)) = found.remove(&key) else {
            continue;
        };
        let agrees = |kind: &Kind| {
            let mut both = kind.powers.iter().zip(&powers);
            let agree = both.all(|(a, b)| a.is_none() || b.is_none() || a == b);
            kind.element == element && agree
        };
        let at = match kinds.all.iter().position(agrees) {
            Some(at) => {
                let known = kinds.all[at].powers.iter_mut().zip(powers);
                for (kept, own) in known {
                    if kept.is_none() {
                        *kept = own;
                    }
                }
                at
            }
            None => {
                let name = name(&element, &powers, &kinds.all);
                kinds.all.push(Kind {
                    name,
                    element,
                    powers,
                });
                kinds.all.len() - 1
            }
        };
        kinds.of.insert(key, at);
    }
    Ok(kinds)
}

/// The name under which the program knows the curve, or else a free one, with an X that ends no
/// symbol of an element.
fn name(element: &str, powers: &[Option<Power>], taken: &[Kind]) -> String {
    let is_free = |name: &str| !taken.iter().any(|kind| kind.name == name);
    let upper = element.to_ascii_uppercase();
    let key = powers.iter().flatten().find_map(|power| match power {
        Power::Cloud {
            curve: Curve::Table(key),
            ..
        } => Some(key.as_str()),
        _ => None,
    });
    let has_cloud = powers
        .iter()
        .flatten()
        .any(|power| matches!(power, Power::Cloud { .. }));
    let known = match key {
        Some(key) => {
            let charge = &key[element.len().min(key.len())..];
            let sign = charge.chars().last();
            let known = match sign {
                Some(sign @ ('+' | '-')) => {
                    format!("{upper}{sign}{}", charge.trim_end_matches(['+', '-']))
                }
                _ => upper.clone(),
            };
            is_known(&known, key).then_some(known)
        }
        None => (!has_cloud).then(|| upper.clone()),
    };
    if let Some(known) = known.filter(|name| is_free(name)) {
        return known;
    }
    let letters = std::iter::once(String::new()).chain(('A'..='Z').map(String::from));
    let mut names = letters.map(|letter| format!("{upper}X{letter}"));
    names.find(|name| is_free(name)).unwrap_or(upper)
}
