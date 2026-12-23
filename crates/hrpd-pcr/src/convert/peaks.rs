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
const TRIPLE: i32 = 4;
const NUMERICAL: i32 = 8;
/// The program takes an S_L or D_L below this as none.
const ZERO: f64 = 2.0e-4;

fn value(param: Param) -> f64 {
    param.item.value.get()
}

/// `Npr` of the phase.
pub fn function(setting: &Setting, contribution: &Contribution) -> i32 {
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
    let [s, h] = pair;
    // With one of the two at zero the program weights the heights as a triangle, which is what
    // two equal halves give.
    let halves = match pair.map(|p| value(p) > ZERO) {
        [true, false] => Some((s, h)),
        [false, true] => Some((h, s)),
        _ => None,
    };
    let names = ["pattern/S_L", "pattern/H_L"];
    let one = Unit::scale(1.0);
    if let Some((given, none)) = halves {
        let half = Unit::scale(0.5);
        let axial = half.of(value(given));
        writeln!(toml, "axial = [{axial:?}, {axial:?}]").expect("a String takes all");
        for name in names {
            links.set(name, axial);
        }
        links.refine_together(names.map(|n| (n.into(), half)).into(), given, log);
        if links.is_coded(none) {
            let reason = "refined from zero, where the program's profile is another; stays half \
                          of the sum";
            log.drop(none.line, "S_L D_L", reason);
        }
    } else {
        let [s, h] = pair.map(|p| value(p).max(0.0));
        writeln!(toml, "axial = [{s:?}, {h:?}]").expect("a String takes all");
        for ((name, param), label) in names.into_iter().zip(pair).zip(["S_L", "D_L"]) {
            let param = nonnegative(param, label, links, log);
            links.set(name, value(param));
            links.refine(name, param, one, log);
        }
    }
    let given = |c: &Contribution| {
        let shape = c.shape;
        [shape.asy1, shape.asy2, shape.asy3, shape.asy4].map(|p| p.item)
    };
    if let Some(other) = all.iter().find(|c| given(c) != given(all[0])) {
        let reason = "differ in value or codeword between phases with S_L and D_L, which have one \
                      shape in a project, that of the first";
        log.drop(other.shape.asy1.line, "Asy1 to Asy4", reason);
    }
    if has_asymmetry(all[0]) {
        asymmetry(all[0], "pattern", links, log);
        let keys = asymmetry_keys(setting);
        writeln!(toml, "shape = {{ name = \"thompson_cox_hastings\"{keys} }}")
            .expect("a String takes all");
    }
    let reason = "the program integrates this asymmetry coarsely, which moves narrow peaks at low \
                  angles by up to 0.01° and those above 100° by up to 0.07°; refine the zero and \
                  these again";
    log.note(s.line, "S_L D_L", reason);
    let limit = setting.pattern.optics.item.asy_lim.get();
    let reason =
        format!("the program has asymmetric peaks only below {limit}°, a project everywhere");
    log.note(setting.pattern.optics.line, "AsyLim", reason);
}

fn asymmetry_keys(setting: &Setting) -> String {
    let below = setting.pattern.optics.item.asy_lim.get();
    let mut keys = String::from(", asymmetry = [0, 0, 0, 0]");
    if below < 180.0 {
        write!(keys, ", asymmetry_below = {below:?}").expect("a String takes all");
    }
    keys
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
    let (widths, sample) = (contribution.widths, contribution.sample);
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
        TRIPLE => {
            let Some(&[distance, _]) = contribution.shape_more.first_chunk() else {
                let reason = "the line of SHP1 is missing";
                log.fatal(contribution.control.line, "SHP1", reason);
                return None;
            };
            // The satellites are those of a wavelength changed by the share SHP1/2, X at the
            // lower angle; the manual has neither.
            let half = Unit::scale(0.5);
            let (eta, x, y) = (value(sample.shape1), value(widths.x), value(widths.y));
            let offset = half.of(value(distance));
            free("eta", sample.shape1, one, log);
            free("satellite_below", widths.x, one, log);
            free("satellite_above", widths.y, one, log);
            free("satellite_offset", distance, half, log);
            without_asymmetry(contribution, log);
            return Some(format!(
                "{{ name = \"triple_pseudo_voigt\", eta = [{eta:?}, 0.0], satellites = [{y:?}, {x:?}], \
                 offset = {offset:?} }}"
            ));
        }
        NUMERICAL => {
            without_asymmetry(contribution, log);
            let line = contribution.control.line;
            let Some(text) = &setting.input.profile else {
                log.fatal(line, "Npr", "8: the file of the peak shape is missing");
                return None;
            };
            return match numerical(text) {
                Ok((shape, notes)) => {
                    for note in notes {
                        log.note(line, "Npr", format!("8: file of the peak shape: {note}"));
                    }
                    Some(shape)
                }
                Err(reason) => {
                    log.fatal(line, "Npr", format!("8: file of the peak shape: {reason}"));
                    None
                }
            };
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
        return None;
    }
    if has_asymmetry(contribution) {
        asymmetry(contribution, name, links, log);
        text.push_str(&asymmetry_keys(setting));
        return Some(format!("{{ {text} }}"));
    }
    let others = setting.phases.iter().map(|m| m.contribution);
    let is_plain = number == TCH && !others.into_iter().any(is_axial);
    (!is_plain).then(|| format!("{{ {text} }}"))
}

fn without_asymmetry(contribution: &Contribution, log: &mut Log) {
    if has_asymmetry(contribution) {
        let reason = "asymmetry of a function that a project has without";
        log.drop(contribution.shape.asy1.line, "Asy1 to Asy4", reason);
    }
}

/// A title, the numbers of points and of angles with the angles, and rows of x and at each angle
/// the height and its slope. The result is the shape, and what the user should know.
fn numerical(text: &str) -> Result<(String, Vec<String>), String> {
    let mut numbers = Vec::new();
    for word in text.lines().skip(1).flat_map(str::split_whitespace) {
        let number = word.parse::<f64>().ok().filter(|v| v.is_finite());
        numbers.push(number.ok_or_else(|| format!("{word:?} is not a number"))?);
    }
    let counted = |i: usize| {
        let number = numbers.get(i).copied()?;
        (number.fract() == 0.0 && (1.0..1e5).contains(&number)).then_some(number as usize)
    };
    let (Some(points), Some(angles)) = (counted(0), counted(1)) else {
        return Err("the second line needs the numbers of points and of angles".into());
    };
    let columns = 1 + 2 * angles;
    let Some((head, rows)) = numbers.split_at_checked(2 + angles) else {
        return Err(format!("{angles} angles do not follow"));
    };
    if rows.len() < points * columns {
        return Err(format!("fewer than {points} rows of {columns} numbers"));
    }
    let mut table: Vec<Vec<f64>> = Vec::new();
    for row in rows.chunks(columns).take(points) {
        table.push(
            [0].into_iter()
                .chain((1..columns).step_by(2))
                .map(|i| row[i])
                .collect(),
        );
    }
    let mut angles = head[2..].to_vec();
    if angles.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err("the angles do not increase".into());
    }
    // Below the first angle the program goes on along the straight line of the first two, a
    // project stays at the nearest one.
    if let [first, second, ..] = angles[..] {
        for row in &mut table {
            let start = row[1] - first / (second - first) * (row[2] - row[1]);
            row.insert(1, start);
        }
        angles.insert(0, 0.0);
    }
    let area = |column: usize| -> f64 {
        let pieces =
            (table.windows(2)).map(|r| 0.5 * (r[1][0] - r[0][0]) * (r[0][column] + r[1][column]));
        pieces.sum()
    };
    let is_unit = (1..=angles.len()).all(|column| (area(column) - 1.0).abs() < 0.01);
    let rows: Vec<String> = table.iter().map(|row| format!("{row:?}")).collect();
    let shape = format!(
        "{{ name = \"numerical\", angles = {angles:?}, table = [{}] }}",
        rows.join(", ")
    );
    let mut notes = Vec::new();
    if !is_unit {
        notes.push(
            "a profile has not the area 1, which a project gives it; the scale differs".into(),
        );
    }
    if let [.., _, last] = angles[..] {
        notes.push(format!(
            "above {last}°, its last angle, the program multiplies the peaks by 2θ/{last}°, a \
             project does not"
        ));
    }
    Ok((shape, notes))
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
        if links.is_coded(first) {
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
        links.set(&name, VARIANCE * (value(right) - value(left)));
        difference(name, [left, right], links, log);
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
    if setting.pattern.flight.is_some() {
        return false;
    }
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
                    shift: unit.of(value(param)) - factor * value(size),
                },
            ));
        }
    }
    let [u, w] = [contribution.widths.u, contribution.widths.w];
    if links.is_coded(size) && (links.is_coded(u) || links.is_coded(w)) {
        let reason = "refined together with U or W, of which it is a part";
        log.drop(size.line, "GauSiz", reason);
    } else {
        links.refine_together(parts, size, log);
    }
}

/// The widths of the second wavelength, as what they are wider by than those of the first in every
/// phase.
pub fn second_widths(setting: &Setting, links: &mut Links, log: &mut Log) {
    if !setting.has_two_lines() || !setting.has_second_widths() {
        return;
    }
    let pairs = |c: &Contribution| -> Vec<[Param; 2]> {
        let first = [c.widths.u, c.widths.v, c.widths.w];
        first
            .into_iter()
            .zip(c.second.iter().copied())
            .map(<[_; 2]>::from)
            .collect()
    };
    let wider = |[first, second]: [Param; 2]| VARIANCE * (value(second) - value(first));
    let codes = |pair: [Param; 2]| pair.map(|p| p.item.code.get());
    let of_phases: Vec<_> = setting
        .phases
        .iter()
        .map(|m| pairs(m.contribution))
        .collect();
    for (i, label) in ["U2", "V2", "W2"].into_iter().enumerate() {
        let all = || of_phases.iter().filter_map(|pairs| pairs.get(i).copied());
        let Some(first) = all().next() else { return };
        let line = first[1].line;
        if all().any(|pair| (wider(pair) - wider(first)).abs() > 1.0e-12) {
            let reason = "is wider than that of the first wavelength by an amount that differs \
                          between phases";
            log.fatal(line, label, reason);
            return;
        }
        let name = format!("pattern/{label}");
        links.set(&name, wider(first));
        let follows = |pair| !is_apart(pair, links);
        if all().all(|pair| codes(pair) == codes(first)) {
            difference(name, first, links, log);
        } else if !all().all(follows) {
            let reason = "is refined apart from that of the first wavelength in a way that \
                          differs between phases; what it is wider by stays";
            log.drop(line, label, reason);
        }
    }
}

/// Whether the difference of the pair changes in a refinement.
fn is_apart([first, second]: [Param; 2], links: &Links) -> bool {
    let [a, b] = [first.item, second.item];
    let is_same = a.parameter() == b.parameter() && a.parameter() != 0;
    let is_fixed = !links.is_coded(first) && !links.is_coded(second);
    !is_fixed && !(is_same && a.multiplier() == b.multiplier())
}

/// Refine `name`, the variance of the second width less that of the first.
fn difference(name: String, pair: [Param; 2], links: &mut Links, log: &mut Log) {
    if !is_apart(pair, links) {
        return;
    }
    let [first, second] = pair;
    let wider = VARIANCE * (value(second) - value(first));
    let of = |param: Param, gain: f64| Unit {
        gain,
        shift: wider - gain * value(param),
    };
    let [a, b] = [first.item, second.item];
    if !links.is_coded(first) {
        links.refine(name, second, of(second, VARIANCE), log);
    } else if !links.is_coded(second) {
        links.refine(name, first, of(first, -VARIANCE), log);
    } else if a.parameter() == b.parameter() && a.parameter() != 0 && a.multiplier() != 0.0 {
        let gain = VARIANCE * (b.multiplier() / a.multiplier() - 1.0);
        links.refine(name, first, of(first, gain), log);
    } else {
        links.refine_alone(name, second, wider, log);
    }
}
