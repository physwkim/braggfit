//! Terms whose parameters are factors of functions of the direction, on other axes.

use std::f64::consts::PI;

use braggfit_engine::{EngineError, HklRule, Line, Ray, RayKind, Term, TermSpec};

use super::matrix::{metric, times};
use super::{Linear, Turn, inverse_of, inverted, refuse, tidy};

/// Whether this is a factor of an invariant or a harmonic, which are others on other axes.
pub fn is_component(last: &str) -> bool {
    let mut labels = (["s", "shift_", "size_", "strain_", "texture_"].iter())
        .filter_map(|start| last.strip_prefix(start)?.chars().next());
    labels.any(|first| first.is_ascii_digit())
}

fn is_of(spec: &TermSpec, index: usize) -> bool {
    matches!(spec, TermSpec::Strain { phase, .. }
        | TermSpec::CorrelatedStrain { phase, .. }
        | TermSpec::DirectedStrain { phase, .. }
        | TermSpec::HarmonicStrain { phase, .. }
        | TermSpec::Size { phase, .. }
        | TermSpec::HklShifts { phase, .. }
        | TermSpec::Harmonics { phase, .. } if *phase == index)
}

/// What the effect of the term grows by with each of its parameters, all of them being 0.
fn slopes(term: &dyn Term, index: usize, hkl: [f64; 3], cell: [f64; 6]) -> Vec<f64> {
    let ray = Ray {
        phase: index,
        hkl,
        kind: RayKind {
            magnetic: false,
            satellite: None,
            main: None,
        },
        cell,
        line: Line::sharp(1.0),
        source: 0,
        two_theta: 40.0,
    };
    let own = term.parameters();
    let is_mixing = |name: &str| name.ends_with("_mixing");
    let values: Vec<f64> = (own.iter())
        .map(|own| if is_mixing(&own.name) { 0.5 } else { 0.0 })
        .collect();
    let mut all = vec![0.0; values.len()];
    let widths = term.widths(&ray, &values);
    let widths = widths.map(|own| [own.variance, own.lorentzian]);
    let effects = (widths.into_iter().flatten())
        .chain(term.shift(&ray, &values))
        .chain(term.shift_on_axis(&ray, &values))
        .chain(term.intensity(&ray, &values));
    for effect in effects {
        for (sum, by) in all.iter_mut().zip(effect.by_parameters) {
            *sum += by;
        }
    }
    all
}

/// Indices of directions that cover half a sphere evenly.
fn directions(cell: [f64; 6], count: usize) -> Vec<[f64; 3]> {
    // The rows of the root of the metric are the axes in some Cartesian frame.
    let own = metric(cell);
    let mut root = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..=i {
            let sum: f64 = (0..j).map(|k| root[i][k] * root[j][k]).sum();
            root[i][j] = match i == j {
                true => f64::sqrt(own[i][i] - sum),
                false => (own[i][j] - sum) / root[j][j],
            };
        }
    }
    let golden = PI * (3.0 - 5.0_f64.sqrt());
    let one = |i: usize| {
        let z = (i as f64 + 0.5) / count as f64;
        let across = (1.0 - z * z).sqrt();
        let (sin, cos) = (golden * i as f64).sin_cos();
        times(&root, [across * cos, across * sin, z])
    };
    (0..count).map(one).collect()
}

/// How the components among the parameters of a term go over, both named in their order, or
/// nothing for a term without any. The other parameters have to mean the same on both axes.
pub fn turned(
    turn: &Turn,
    index: usize,
    old: &dyn Term,
    new: &dyn Term,
) -> Result<Option<Linear>, EngineError> {
    if !new.spec().is_some_and(|spec| is_of(&spec, index)) {
        return Ok(None);
    }
    let split = |term: &dyn Term| -> Vec<bool> {
        let own = term.parameters().into_iter();
        own.map(|own| is_component(own.name.rsplit('/').next().unwrap_or_default()))
            .collect()
    };
    let (from, to) = (split(old), split(new));
    let pick = |row: &[f64], which: &[bool], wanted: bool| -> Vec<f64> {
        let own = row.iter().zip(which).filter(|(_, own)| **own == wanted);
        own.map(|(v, _)| *v).collect()
    };
    let mut before = Vec::new();
    let mut after = Vec::new();
    for hkl in directions(turn.old, 4 * to.len() + 24) {
        let was = slopes(old, index, hkl, turn.old);
        let is = slopes(new, index, turn.hkl(hkl), turn.new);
        let others = pick(&was, &from, false)
            .into_iter()
            .zip(pick(&is, &to, false));
        for (a, b) in others {
            if (a - b).abs() > 1.0e-7 * (a.abs() + b.abs()) {
                return refuse(
                    "a strain by a law of h, k, l is another one on the new axes: take the term \
                     away first",
                );
            }
        }
        before.push(pick(&was, &from, true));
        after.push(pick(&is, &to, true));
    }
    let count = after[0].len();
    if count == 0 && before[0].is_empty() {
        return Ok(None);
    }
    let lengths: Vec<f64> = (0..count)
        .map(|j| after.iter().map(|row| row[j] * row[j]).sum::<f64>().sqrt())
        .collect();
    for row in &mut after {
        row.iter_mut().zip(&lengths).for_each(|(v, by)| *v /= by);
    }
    // The least squares are exact, as both are bases of the same functions.
    let squares = |i: usize| {
        let sum = |j: usize| after.iter().map(|row| row[i] * row[j]).sum();
        (0..count).map(sum).collect()
    };
    let back = inverse_of(&(0..count).map(squares).collect::<Vec<Vec<f64>>>());
    let lost = || refuse("a term by direction has other functions on the new axes");
    let Some(back) = back else {
        return lost();
    };
    let columns = before[0].len();
    let sides: Vec<Vec<f64>> = (0..count)
        .map(|i| {
            let sum = |k: usize| after.iter().zip(&before).map(|(a, b)| a[i] * b[k]).sum();
            (0..columns).map(sum).collect()
        })
        .collect();
    let mut forward = vec![vec![0.0; columns]; count];
    for (i, row) in forward.iter_mut().enumerate() {
        for (k, v) in row.iter_mut().enumerate() {
            let sum: f64 = (0..count).map(|j| back[i][j] * sides[j][k]).sum();
            *v = tidy(sum / lengths[i]);
        }
    }
    for (was, is) in before.iter().zip(&after) {
        for (k, was) in was.iter().enumerate() {
            let sum: f64 = (0..count).map(|j| is[j] * lengths[j] * forward[j][k]).sum();
            let size = (0..count).map(|j| (is[j] * lengths[j]).abs()).sum::<f64>();
            if (sum - was).abs() > 1.0e-6 * (size + was.abs()) {
                return lost();
            }
        }
    }
    match inverted(&forward) {
        Some(back) => Ok(Some(Linear { forward, back })),
        None => lost(),
    }
}

/// n·h of the old indices is n'·h' of the new ones.
pub fn rule(turn: &Turn, own: &HklRule) -> Result<HklRule, EngineError> {
    let words = |error: serde_json::Error| EngineError::Unsupported(error.to_string());
    let mut written = serde_json::to_value(own).map_err(words)?;
    let read = |of: &serde_json::Value| of.as_i64().and_then(|v| i32::try_from(v).ok());
    let coefficients: Option<Vec<i32>> =
        (written["coefficients"].as_array()).and_then(|own| own.iter().map(read).collect());
    let Some(&[h, k, l]) = coefficients.as_deref() else {
        return refuse("a rule of h, k, l without coefficients");
    };
    let turned = turn.vector([h, k, l].map(f64::from));
    for factor in 1..=24 {
        let own = turned.map(|v| v * f64::from(factor));
        if own.into_iter().all(super::whole) {
            written["coefficients"] = own.map(|v| v.round() as i32).to_vec().into();
            for name in ["modulus", "remainder"] {
                let number = read(&written[name]).unwrap_or_default();
                written[name] = number.saturating_mul(factor).into();
            }
            return serde_json::from_value(written).map_err(words);
        }
    }
    refuse("a rule of h, k, l has no whole coefficients on the new axes")
}
