//! Preferred orientation about one or several directions, `Nor` 0 to 3.

use crate::engine::PoleDensity;

use super::links::{Links, Unit};
use super::{Log, Setting, is_active};
use crate::pcr::model::{BEAM, Contribution, Param, Poles, SERIES};
use crate::pcr::text::Number;

/// Above it `Pref1` with `Nor` 0 leaves only the reflections of the direction.
const PERFECT: f64 = 99.0;

/// The key of `[[phase]]`, or empty, and by what the scale of the program is to be multiplied.
pub fn texture(
    setting: &Setting,
    contribution: &Contribution,
    name: &str,
    links: &mut Links,
    log: &mut Log,
) -> (String, f64) {
    let nor = setting.pattern.control.item.nor;
    if nor == SERIES || contribution.list.is_some() {
        return (String::new(), 1.0);
    }
    if let Some(poles) = &contribution.poles {
        let toml = several(poles, nor, name, links, log);
        return (toml.unwrap_or_default(), 1.0);
    }
    let axis = contribution.orientation;
    let direction = [axis.item.pr1, axis.item.pr2, axis.item.pr3];
    match nor {
        0 => exponential(contribution, (axis.line, direction), name, links, log),
        _ => {
            let toml = march(contribution, (axis.line, direction), name, links, log);
            (toml.unwrap_or_default(), 1.0)
        }
    }
}

/// The least multiple of `direction` in whole numbers, to the digits that a file gives.
fn whole((line, direction): (usize, [Number; 3]), log: &mut Log) -> Option<[i32; 3]> {
    let direction = direction.map(Number::get);
    let found = (1..=100).map(f64::from).find_map(|n| {
        let rounded = direction.map(|v| (n * v).round());
        let near = |(v, r): (f64, f64)| (n * v - r).abs() <= 5.0e-4 * n;
        let all = direction.into_iter().zip(rounded).all(near);
        (all && rounded != [0.0; 3] && rounded.iter().all(|r| r.abs() < 1.0e6)).then_some(rounded)
    });
    if found.is_none() {
        let reason = "no direction for the preferred orientation";
        log.drop(line, "Pr1 Pr2 Pr3", reason);
    }
    found.map(|rounded| rounded.map(|r| r as i32))
}

/// March's coefficient, for which the program takes 1 when it is not above zero.
fn coefficient(first: Param, item: &str, log: &mut Log) -> Option<f64> {
    let given = first.item.value.get();
    if given < 0.0 {
        let reason = format!("{given}: a coefficient below zero has no meaning; 1 takes its place");
        log.note(first.line, item, reason);
    }
    let r = if given <= 0.0 { 1.0 } else { given };
    if !(0.1..=10.0).contains(&r) {
        log.drop(first.line, item, "a coefficient outside 0.1 to 10");
        return None;
    }
    Some(r)
}

/// Pᵢ = G₂ + (1 − G₂) · March(G₁).
fn march(
    contribution: &Contribution,
    axis: (usize, [Number; 3]),
    name: &str,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let (first, second) = (contribution.shape.pref1, contribution.shape.pref2);
    let own = first.item.value.get();
    if (own == 0.0 || own == 1.0) && !first.item.is_refined() {
        return None;
    }
    let direction = whole(axis, log)?;
    let r = coefficient(first, "Pref1", log)?;
    if !is_active(second) {
        let name = format!("{name}/march");
        links.set(&name, r);
        links.refine(&name, first, Unit::scale(1.0), log);
        return Some(format!(
            "march = {{ direction = {direction:?}, axis = \"scattering_vector\", r = {r:?} }}\n"
        ));
    }
    let share = 1.0 - second.item.value.get();
    if !(0.0..=1.0).contains(&share) {
        log.drop(second.line, "Pref2", "a share outside 0 to 1");
        return None;
    }
    let pole = format!("{name}/pole1");
    links.set(&pole, r);
    links.refine(&pole, first, Unit::scale(1.0), log);
    let of = format!("{name}/pole_share1");
    links.set(&of, share);
    let unit = Unit::meeting(-1.0, second.item.value.get(), share);
    links.refine(&of, second, unit, log);
    let kind = ("march", "scattering_vector");
    Some(mixture(kind, &[(direction, r, share)], None))
}

/// Pᵢ = G₂ + (1 − G₂) · exp(G₁ α²), which has no mean of one: the engine's has, and the scale
/// takes up the difference.
fn exponential(
    contribution: &Contribution,
    axis: (usize, [Number; 3]),
    name: &str,
    links: &mut Links,
    log: &mut Log,
) -> (String, f64) {
    let none = (String::new(), 1.0);
    let (first, second) = (contribution.shape.pref1, contribution.shape.pref2);
    let (g1, g2) = (first.item.value.get(), second.item.value.get());
    if !first.item.is_refined() && g1 <= 1.0 {
        if g1 != 0.0 {
            let reason = format!(
                "{g1} with Nor 0: the program takes a coefficient up to 1 that is not refined \
                 for no preferred orientation"
            );
            log.note(first.line, "Pref1", reason);
        }
        return none;
    }
    let Some(direction) = whole(axis, log) else {
        return none;
    };
    if g1 > PERFECT {
        return (format!("oriented = {direction:?}\n"), 1.0);
    }
    if g1 < -50.0 || g1 > 50.0 {
        log.drop(first.line, "Pref1", "a coefficient outside -50 to 50");
        return none;
    }
    if !(0.0..=1.0).contains(&g2) {
        log.drop(second.line, "Pref2", "a share outside 0 to 1");
        return none;
    }
    let mean = PoleDensity::exponential_mean(g1)[0];
    let sum = g2 + (1.0 - g2) * mean;
    let share = (1.0 - g2) * mean / sum;
    let pole = format!("{name}/pole1");
    links.set(&pole, g1);
    links.refine(&pole, first, Unit::scale(1.0), log);
    let of = format!("{name}/pole_share1");
    links.set(&of, share);
    let unit = Unit::meeting(-mean / (sum * sum), g2, share);
    links.refine(&of, second, unit, log);
    if links.can_move(first) && !links.can_move(contribution.sample.scale) {
        let reason = "the exponential function has a mean of one here, so that the scale, which \
                      is fixed, would change with it";
        log.note(first.line, "Pref1", reason);
    }
    let toml = mixture(
        ("exponential", "scattering_vector"),
        &[(direction, g1, share)],
        None,
    );
    (toml, sum)
}

/// `Nor` 2 and 3, where the last direction has what the others leave.
fn several(
    poles: &Poles,
    nor: i32,
    name: &str,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let axis = if nor == BEAM {
        let reason = "the program averages about the beam with sin²θ in place of sin θ and \
                      without the term in both angles; the curve here is that of the geometry";
        log.note(poles.parts.first()?.line, "Nor", reason);
        "beam"
    } else {
        "scattering_vector"
    };
    let (last, others) = poles.parts.split_last()?;
    let mut parts = Vec::new();
    for (i, pole) in poles.parts.iter().enumerate() {
        let direction = whole((pole.line, pole.item.direction), log)?;
        let r = coefficient(pole.item.coefficient, "MD-r", log)?;
        parts.push((direction, r, pole.item.fraction.item.value.get()));
        let name = match others {
            [] => format!("{name}/march"),
            _ => format!("{name}/pole{}", i + 1),
        };
        links.set(&name, r);
        links.refine(&name, pole.item.coefficient, Unit::scale(1.0), log);
    }
    let shares: Vec<f64> = parts[..others.len()].iter().map(|p| p.2).collect();
    if shares.iter().any(|share| !(0.0..=1.0).contains(share)) || shares.iter().sum::<f64>() > 1.0 {
        log.drop(last.line, "Fraction", "fractions outside 0 to 1");
        return None;
    }
    for (i, (pole, &share)) in others.iter().zip(&shares).enumerate() {
        let name = format!("{name}/pole_share{}", i + 1);
        links.set(&name, share);
        links.refine(&name, pole.item.fraction, Unit::scale(1.0), log);
    }
    let (direction, r, given) = parts.pop()?;
    let left = 1.0 - shares.iter().sum::<f64>();
    if (given - left).abs() > 1.0e-3 {
        let reason = format!("{given}: the last direction has what the others leave, {left:.4}");
        log.note(last.line, "Fraction", reason);
    }
    Some(match others {
        [] => format!("march = {{ direction = {direction:?}, axis = \"{axis}\", r = {r:?} }}\n"),
        _ => mixture(("march", axis), &parts, Some((direction, r))),
    })
}

type Part = ([i32; 3], f64, f64);

fn mixture((density, axis): (&str, &str), parts: &[Part], rest: Option<([i32; 3], f64)>) -> String {
    let parts: Vec<String> = parts
        .iter()
        .map(|(direction, coefficient, share)| {
            format!(
                "{{ direction = {direction:?}, coefficient = {coefficient:?}, share = {share:?} }}"
            )
        })
        .collect();
    let rest = rest.map_or_else(String::new, |(direction, coefficient)| {
        format!(", rest = {{ direction = {direction:?}, coefficient = {coefficient:?} }}")
    });
    format!(
        "texture = {{ density = \"{density}\", axis = \"{axis}\", parts = [{}]{rest} }}\n",
        parts.join(", ")
    )
}
