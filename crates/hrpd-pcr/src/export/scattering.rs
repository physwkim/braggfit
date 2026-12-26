use std::collections::BTreeMap;

use hrpd_engine::{
    EngineError, FormFactor, Phase, TabulatedLength, anomalous_factors, form_factor, read_filled,
    tabulated_length,
};
use phasesmith_crystallography::PreparedXrayScattering;

use super::codes::Codes;
use super::pattern::Plan;
use super::{ExportError, Loss, at, number};
use crate::convert::{OTHER_CURVES, Spline, species};
use crate::model::{Form, Scattering};
use crate::text::{At, Number};

/// The program loses its place in the file after a table of more.
const POINTS: usize = 56;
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
}

impl Kinds {
    pub fn name(&self, phase: &str, label: &str) -> &str {
        let at = self.of.get(&(phase.into(), label.into()));
        at.map_or("", |&at| &self.all[at].name)
    }

    pub fn lines(&self, pattern: usize, plan: &Plan) -> Vec<At<Scattering>> {
        let powers = || {
            let all = self.all.iter();
            all.filter_map(|kind| Some((kind, kind.powers[pattern].as_ref()?)))
        };
        let lines = plan.setup.lines.iter();
        let shortest = lines.fold(f64::INFINITY, |least, line| line.wavelength.min(least));
        // One line of coefficients or a table is for all of a pattern.
        let is_table = powers().any(|(kind, power)| match power {
            Power::Length(_) => false,
            Power::Cloud { curve, .. } => match curve {
                Curve::Table(key) => !is_known(&kind.name, key),
                Curve::Own(FormFactor::Gaussians { terms, .. }) => terms.len() > 4,
                Curve::Own(FormFactor::Table(_)) => true,
            },
        });
        let line = |kind: &Kind, [real, imaginary]: [f64; 2], ity, form| {
            at(Scattering {
                name: kind.name.clone(),
                dfp: number(real),
                dfpp: number(imaginary),
                ity,
                form,
            })
        };
        let lines = powers().map(|(kind, power)| match power {
            Power::Length(length) => {
                let tenth = length.map(|b| b / 10.0);
                line(kind, tenth, 0, Form::Tabulated)
            }
            Power::Cloud { curve, anomalous } => match curve {
                Curve::Table(key) if is_known(&kind.name, key) => {
                    line(kind, *anomalous, 2, Form::Tabulated)
                }
                Curve::Own(FormFactor::Gaussians { terms, constant }) if !is_table => {
                    let mut row: Vec<_> = terms.iter().flatten().copied().map(number).collect();
                    row.resize(8, number(0.0));
                    row.push(number(*constant));
                    line(kind, *anomalous, 0, Form::Gaussians(at(row)))
                }
                curve => {
                    let given = match curve {
                        Curve::Own(FormFactor::Table(given)) => given.as_slice(),
                        _ => &[],
                    };
                    let points = points(shortest, given, |s| height(curve, s));
                    line(kind, *anomalous, 0, Form::Table(points))
                }
            },
        });
        lines.collect()
    }
}

/// Whether the program has this curve under this name.
fn is_known(name: &str, key: &str) -> bool {
    !OTHER_CURVES.contains(&key) && species(name).as_deref() == Some(key)
}

fn points(shortest: f64, given: &[[f64; 2]], height: impl Fn(f64) -> f64) -> Vec<At<[Number; 2]>> {
    let row = |s: f64| at([number(2000.0 * s), number(height(s))]);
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
        // Closer where the curve bends.
        let s = (i as f64 / (POINTS - 1) as f64).powf(1.5) / shortest;
        row(s)
    };
    (0..POINTS).map(point).collect()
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
        Curve::Own(FormFactor::Table(points)) => between(points, s),
    }
}

/// The natural spline of the calculation through the points, level beyond.
fn between(points: &[[f64; 2]], s: f64) -> f64 {
    let at: Vec<f64> = points.iter().map(|[x, _]| *x).collect();
    let heights: Vec<f64> = points.iter().map(|[_, y]| *y).collect();
    let Some(ends) = at.first().zip(at.last()) else {
        return 0.0;
    };
    let x = s.clamp(*ends.0, *ends.1);
    match Spline::new(&at) {
        Some(spline) if at.len() > 1 => spline.height(&heights, x),
        _ => heights[0],
    }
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
        let reason = format!(
            "f\u{2032} and f\u{2033} differ between the lines by up to {apart:.3} electrons from \
             their mean, which the file has for both"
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
            if phase.lebail || phase.intensities.is_some() {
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
