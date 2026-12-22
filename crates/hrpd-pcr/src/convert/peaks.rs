//! Peak shapes and widths.

use std::fmt::Write;

use super::links::{Links, Unit};
use super::{Log, Member, Setting, VARIANCE, is_active, is_shared, nonnegative};
use crate::model::{Contribution, Param};

/// `Npr` of the Thompson-Cox-Hastings function, the only one with Lorentzian widths of its own.
const TCH: i32 = 7;
const PSEUDO_VOIGT: i32 = 5;
const PEARSON_VII: i32 = 6;
const SPLIT: i32 = 11;

fn value(param: Param) -> f64 {
    param.item.value.get()
}

fn function(setting: &Setting, contribution: &Contribution) -> i32 {
    match contribution.control.item.npr {
        0 => setting.pattern.control.item.npr,
        own => own,
    }
}

fn is_axial(contribution: &Contribution) -> bool {
    let shape = contribution.shape;
    value(shape.s_l) > 0.0 || value(shape.d_l) > 0.0
}

fn has_asymmetry(contribution: &Contribution) -> bool {
    let shape = contribution.shape;
    let params = [shape.asy1, shape.asy2, shape.asy3, shape.asy4];
    params.into_iter().any(is_active)
}

/// The `axial` of the pattern, which acts on the phases without a shape of their own.
pub fn axial(setting: &Setting, toml: &mut String, links: &mut Links, log: &mut Log) {
    let members = setting.phases.iter().map(|m| m.contribution);
    let all: Vec<&Contribution> = members
        .filter(|c| function(setting, c) == TCH && is_axial(c))
        .collect();
    let Some(shape) = all.first().map(|c| c.shape) else {
        return;
    };
    let pair = [shape.s_l, shape.d_l];
    let same = |a: Param, b: Param| a.item == b.item;
    if let Some(other) =
        (all.iter()).find(|c| !same(c.shape.s_l, pair[0]) || !same(c.shape.d_l, pair[1]))
    {
        let reason = "differ between phases in value or codeword; a project has one pair, that of \
                      the first";
        log.drop(other.shape.s_l.line, "S_L D_L", reason);
    }
    let [s, h] = pair.map(value);
    writeln!(toml, "axial = [{:?}, {:?}]", s.max(0.0), h.max(0.0)).expect("a String takes all");
    let reason = "the program computes this asymmetry in another way; the same values give \
                  somewhat different low-angle peaks, so refine them again";
    log.note(pair[0].line, "S_L D_L", reason);
    let limit = setting.pattern.optics.item.asy_lim.get();
    let reason =
        format!("the program has asymmetric peaks only below {limit}°, a project everywhere");
    log.note(setting.pattern.optics.line, "AsyLim", reason);
    for ((name, param), label) in ["pattern/S_L", "pattern/H_L"]
        .into_iter()
        .zip(pair)
        .zip(["S_L", "D_L"])
    {
        links.set(name, nonnegative(value(param), param.line, label, log));
        links.refine(name, param, Unit::scale(1.0), log);
    }
}

/// `shape` of a phase, if it is not that of the pattern.
pub fn shape(
    setting: &Setting,
    member: &Member,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let Member {
        contribution, name, ..
    } = member;
    let (shape, widths, sample) = (contribution.shape, contribution.widths, contribution.sample);
    let number = function(setting, contribution);
    let one = Unit::scale(1.0);
    let mut free = |label: &str, param: Param, unit: Unit, log: &mut Log| {
        let name = format!("{name}/{label}");
        links.set(&name, unit.of(value(param)));
        links.refine(name, param, unit, log);
    };
    let mut text = match number {
        0 => "gaussian".to_owned(),
        1 => "lorentzian".into(),
        2 => "modified_lorentzian".into(),
        3 => "intermediate_lorentzian".into(),
        PSEUDO_VOIGT => {
            free("eta", sample.shape1, one, log);
            free("eta_slope", widths.x, one, log);
            "pseudo_voigt".into()
        }
        PEARSON_VII => {
            free("m", sample.shape1, one, log);
            free("m_1", widths.x, Unit::scale(100.0), log);
            free("m_2", widths.y, Unit::scale(1.0e4), log);
            "pearson_vii".into()
        }
        TCH => "thompson_cox_hastings".into(),
        SPLIT => {
            split(contribution, name, links, log);
            return Some("{ name = \"split_pseudo_voigt\" }".into());
        }
        _ => {
            let reason = format!("{number}: a project has no such peak shape");
            log.fatal(contribution.control.line, "Npr", reason);
            return None;
        }
    };
    text = format!("name = \"{text}\"");
    if number != PSEUDO_VOIGT && number != PEARSON_VII && is_active(sample.shape1) {
        let reason = format!("has no effect with Npr = {number} and is left out");
        log.note(sample.shape1.line, "Shape1", reason);
    }
    if number == TCH && is_axial(contribution) {
        if has_asymmetry(contribution) {
            let reason = "this correction for asymmetry besides that of S_L and D_L";
            log.drop(shape.asy1.line, "Asy1 to Asy4", reason);
        }
        return None;
    }
    if has_asymmetry(contribution) {
        asymmetry(contribution, name, links, log);
        let below = setting.pattern.optics.item.asy_lim.get();
        text.push_str(", asymmetry = [0, 0, 0, 0]");
        if below < 180.0 {
            write!(text, ", asymmetry_below = {below:?}").expect("a String takes all");
        }
        return Some(format!("{{ {text} }}"));
    }
    let others = setting.phases.iter().map(|m| m.contribution);
    let is_plain = number == TCH && !others.into_iter().any(is_axial);
    (!is_plain).then(|| format!("{{ {text} }}"))
}

/// The program writes the two functions of each angle as sums of ours.
fn asymmetry(contribution: &Contribution, name: &str, links: &mut Links, log: &mut Log) {
    let shape = contribution.shape;
    for (first, second, labels) in [
        (shape.asy1, shape.asy2, [1, 2]),
        (shape.asy3, shape.asy4, [3, 4]),
    ] {
        let [a, b] = labels.map(|i| format!("{name}/asymmetry_{i}"));
        let sum = Unit {
            gain: -1.0,
            shift: -3.0 * value(second),
        };
        links.set(&a, sum.of(value(first)));
        links.set(&b, -value(second));
        if first.item.is_refined() {
            links.refine(a, first, sum, log);
            links.refine(b, second, Unit::scale(-1.0), log);
        } else {
            let follows = Unit {
                gain: -3.0,
                shift: -value(first),
            };
            links.refine_together(vec![(b, Unit::scale(-1.0)), (a, follows)], second, log);
        }
    }
}

/// The right half has widths of its own there, and here what it is wider by.
fn split(contribution: &Contribution, name: &str, links: &mut Links, log: &mut Log) {
    let (widths, sample) = (contribution.widths, contribution.sample);
    let one = Unit::scale(1.0);
    for (label, param) in [("eta", sample.shape1), ("eta_slope", widths.x)] {
        let name = format!("{name}/{label}");
        links.set(&name, value(param));
        links.refine(name, param, one, log);
    }
    let [u, v, w, eta, slope] = contribution.right[..] else {
        let reason = "the right half of the split function is missing";
        log.fatal(contribution.control.line, "Ur Vr Wr Eta0r Xr", reason);
        return;
    };
    for (label, param) in [("eta_right", eta), ("eta_right_slope", slope)] {
        let name = format!("{name}/{label}");
        links.set(&name, value(param));
        links.refine(name, param, one, log);
    }
    for (label, right, left) in [("U", u, widths.u), ("V", v, widths.v), ("W", w, widths.w)] {
        let name = format!("{name}/wider_{label}");
        let wider = VARIANCE * (value(right) - value(left));
        links.set(&name, wider);
        let same = right.item.is_refined()
            && left.item.is_refined()
            && right.item.parameter() != 0
            && right.item.parameter() == left.item.parameter();
        if !same {
            let moved = if right.item.is_refined() { right } else { left };
            links.refine_alone(name, moved, wider, log);
        }
    }
}

/// U, V, W, X and Y of a project, with the factors to them; `None` is a zero.
fn terms(setting: &Setting, contribution: &Contribution) -> [Option<Param>; 5] {
    let widths = contribution.widths;
    // Lorentzian terms: X is that of strain here and that of size in a project.
    let lorentzian = function(setting, contribution) == TCH;
    let [x, y] = [widths.y, widths.x].map(|p| lorentzian.then_some(p));
    [Some(widths.u), Some(widths.v), Some(widths.w), x, y]
}

/// Whether the phases need widths of their own.
pub fn own_widths(setting: &Setting) -> bool {
    let functions = setting
        .phases
        .iter()
        .map(|m| function(setting, m.contribution) == TCH);
    let functions: Vec<bool> = functions.collect();
    let labels: [fn(&Contribution) -> Param; 6] = [
        |c| c.widths.u,
        |c| c.widths.v,
        |c| c.widths.w,
        |c| c.widths.x,
        |c| c.widths.y,
        |c| c.widths.gau_siz,
    ];
    functions.iter().any(|f| *f != functions[0])
        || !labels.into_iter().all(|of| is_shared(setting, of))
}

/// Widths of one phase as the parameters `owner/U` and so on.
pub fn widths(
    setting: &Setting,
    owner: &str,
    contribution: &Contribution,
    links: &mut Links,
    log: &mut Log,
) {
    let size = contribution.widths.gau_siz;
    let mut parts = Vec::new();
    let labels = ["U", "V", "W", "X", "Y"];
    for (label, param) in labels.into_iter().zip(terms(setting, contribution)) {
        let name = format!("{owner}/{label}");
        let Some(param) = param else {
            links.set(name, 0.0);
            continue;
        };
        let factor = if "UVW".contains(label) { VARIANCE } else { 1.0 };
        // IG/cos²θ is IG + IG·tan²θ.
        let isotropic = "UW".contains(label);
        let shift = if isotropic { factor * value(size) } else { 0.0 };
        let unit = Unit {
            gain: factor,
            shift,
        };
        links.set(&name, unit.of(value(param)));
        links.refine(&name, param, unit, log);
        if isotropic {
            parts.push((
                name,
                Unit {
                    gain: factor,
                    shift: factor * value(param),
                },
            ));
        }
    }
    let [u, w] = [contribution.widths.u, contribution.widths.w];
    if size.item.is_refined() && (u.item.is_refined() || w.item.is_refined()) {
        let reason = "refined together with U or W, of which it is a part";
        log.drop(size.line, "GauSiz", reason);
    } else {
        links.refine_together(parts, size, log);
    }
}
