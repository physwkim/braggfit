//! Peak shapes and widths.

use std::f64::consts::{FRAC_PI_2, LN_2, PI};
use std::fmt::Write;

use super::links::{Links, Unit};
use super::{
    Folded, Log, Member, RefinedWidth, SampleWidth, SampleWidths, Setting, VARIANCE, flight,
    is_active, is_shared, nonnegative,
};
use crate::pcr::model::{Coded, Contribution, Param};

/// `Npr` of the Thompson-Cox-Hastings function, the only one with Lorentzian widths of its own.
pub const TCH: i32 = 7;
pub const PSEUDO_VOIGT: i32 = 5;
pub const PEARSON_VII: i32 = 6;
pub const SPLIT: i32 = 11;
pub const TRIPLE: i32 = 4;
pub const NUMERICAL: i32 = 8;
/// A pseudo-Voigt function with the axial divergence laid over it.
pub const CONVOLUTED: i32 = 12;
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

/// S_L and D_L, from where the function of the phase has them.
fn divergence(setting: &Setting, contribution: &Contribution) -> Option<[Param; 2]> {
    let shape = contribution.shape;
    let pair = match function(setting, contribution) {
        TCH => [shape.s_l, shape.d_l],
        // The program reads D_L here and does not use it.
        CONVOLUTED => {
            let source = *contribution.shape_more.first()?;
            [source, source.at(Coded::default())]
        }
        _ => return None,
    };
    pair.iter().any(|p| value(*p) > 0.0).then_some(pair)
}

fn is_axial(setting: &Setting, contribution: &Contribution) -> bool {
    divergence(setting, contribution).is_some()
}

fn has_asymmetry(contribution: &Contribution) -> bool {
    let shape = contribution.shape;
    let params = [shape.asy1, shape.asy2, shape.asy3, shape.asy4];
    params.into_iter().any(is_active)
}

/// Whether the shape that [`axial`] gives the pattern, that of the first phase with a divergence, is
/// also the shape of this one.
fn has_shape_of_pattern(setting: &Setting, contribution: &Contribution) -> bool {
    let mut all = setting.phases.iter().map(|m| m.contribution);
    let Some(first) = all.find(|c| is_axial(setting, c)) else {
        return false;
    };
    let form = |c: &Contribution| {
        let (number, shape) = (function(setting, c), c.shape);
        let share = (number == CONVOLUTED).then_some((c.sample.shape1, c.widths.x));
        let asymmetry = [shape.asy1, shape.asy2, shape.asy3, shape.asy4].map(|p| p.item);
        (number, share, asymmetry, divergence(setting, c))
    };
    is_axial(setting, contribution) && form(contribution) == form(first)
}

/// The `axial` of the pattern, that of the first phase with a divergence.
pub fn axial(setting: &Setting, toml: &mut String, links: &mut Links, log: &mut Log) {
    let members = setting.phases.iter().map(|m| m.contribution);
    let all: Vec<(&Contribution, [Param; 2])> = members
        .filter_map(|c| Some((c, divergence(setting, c)?)))
        .collect();
    let Some(&(first, pair)) = all.first() else {
        return;
    };
    let number = function(setting, first);
    let own = halves(pair, "pattern", links, log);
    writeln!(toml, "axial = {own}").expect("a String takes all");
    for (c, _) in &all {
        if function(setting, c) != CONVOLUTED {
            continue;
        }
        if let Some(unused) = c.shape_more.get(1).filter(|p| is_active(**p)) {
            let reason = "not used, as the program does not with Npr 12";
            log.note(unused.line, "SHP2", reason);
        }
    }
    if number == CONVOLUTED {
        share(first, "pattern", links, log);
    }
    let mut keys = String::new();
    if has_asymmetry(first) {
        asymmetry(first, "pattern", links, log);
        keys = asymmetry_keys(setting);
    }
    if number == CONVOLUTED || !keys.is_empty() {
        let name = match number {
            CONVOLUTED => "pseudo_voigt",
            _ => "thompson_cox_hastings",
        };
        writeln!(toml, "shape = {{ name = \"{name}\"{keys} }}").expect("a String takes all");
    }
    let reason = "the program integrates this asymmetry coarsely, which moves narrow peaks at low \
                  angles by up to 0.01° and those above 100° by up to 0.07°; refine the zero and \
                  these again";
    log.note(pair[0].line, "S_L D_L", reason);
    let limit = setting.pattern.optics.item.asy_lim.get();
    let reason =
        format!("the program has asymmetric peaks only below {limit}°, a project everywhere");
    log.note(setting.pattern.optics.line, "AsyLim", reason);
}

/// S/L and H/L of `owner` as a project has them.
fn halves(pair: [Param; 2], owner: &str, links: &mut Links, log: &mut Log) -> String {
    let [s, h] = pair;
    // With one of the two at zero the program weights the heights as a triangle, which is what
    // two equal halves give.
    let single = match pair.map(|p| value(p) > ZERO) {
        [true, false] => Some((s, h)),
        [false, true] => Some((h, s)),
        _ => None,
    };
    let names = ["S_L", "H_L"].map(|label| format!("{owner}/{label}"));
    let one = Unit::scale(1.0);
    if let Some((given, none)) = single {
        let half = Unit::scale(0.5);
        let axial = half.of(value(given));
        for name in &names {
            links.set(name, axial);
        }
        links.refine_together(names.map(|n| (n, half)).into(), given, log);
        if links.is_coded(none) {
            let reason = "refined from zero, where the program's profile is another; stays half \
                          of the sum";
            log.drop(none.line, "S_L D_L", reason);
        }
        format!("[{axial:?}, {axial:?}]")
    } else {
        for ((name, param), label) in names.into_iter().zip(pair).zip(["S_L", "D_L"]) {
            let param = nonnegative(param, label, links, log);
            links.set(&name, value(param));
            links.refine(name, param, one, log);
        }
        let [s, h] = pair.map(|p| value(p).max(0.0));
        format!("[{s:?}, {h:?}]")
    }
}

/// The Lorentzian share of `owner`, η = `eta` + `eta_slope`·2θ.
pub fn share(contribution: &Contribution, owner: &str, links: &mut Links, log: &mut Log) {
    let terms = [
        ("eta", contribution.sample.shape1),
        ("eta_slope", contribution.widths.x),
    ];
    for (label, param) in terms {
        let name = format!("{owner}/{label}");
        links.set(&name, value(param));
        links.refine(name, param, Unit::scale(1.0), log);
    }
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
    if has_shape_of_pattern(setting, contribution) {
        return None;
    }
    let one = Unit::scale(1.0);
    let mut free = |label: &str, param: Param, unit: Unit, log: &mut Log| {
        let name = format!("{name}/{label}");
        links.set(&name, unit.of(value(param)));
        links.refine(name, param, unit, log);
    };
    let mut text = match number {
        PSEUDO_VOIGT | CONVOLUTED => {
            share(contribution, name, links, log);
            "pseudo_voigt".into()
        }
        PEARSON_VII => {
            free("m", sample.shape1, one, log);
            free("m_1", widths.x, Unit::scale(100.0), log);
            free("m_2", widths.y, Unit::scale(1.0e4), log);
            "pearson_vii".into()
        }
        TCH => {
            if let Some(Folded::ThompsonCoxHastings(sides)) = setting.input.folded {
                if has_asymmetry(contribution) {
                    let reason = "has no effect beside the split shape of the instrument";
                    log.note(contribution.shape.asy1.line, "Asy1 to Asy4", reason);
                }
                let [left, right] = sides.map(|[u, v, w, eta, slope]| {
                    let [u, v, w] = variances([u, v, w]);
                    format!(
                        "{{ U = {u:?}, V = {v:?}, W = {w:?}, eta = {eta:?}, eta_slope = {slope:?} }}"
                    )
                });
                return Some(format!(
                    "{{ name = \"thompson_cox_hastings\", \
                     instrument = {{ left = {left}, right = {right} }} }}"
                ));
            }
            "thompson_cox_hastings".into()
        }
        SPLIT => {
            let [u, v, w, x] = [widths.u, widths.v, widths.w, widths.x];
            let left = [u, v, w, sample.shape1, x];
            let Some(right) = contribution.right.first_chunk::<5>() else {
                let reason = "the right half of the split function is missing";
                log.fatal(contribution.control.line, "Ur Vr Wr Eta0r Xr", reason);
                return None;
            };
            split([left, *right], name, links, log);
            if let Some(Folded::Split([u, v, w, x, y])) = setting.input.folded {
                let [u, v, w] = variances([u, v, w]);
                return Some(format!(
                    "{{ name = \"split_pseudo_voigt\", instrument = \
                     {{ U = {u:?}, V = {v:?}, W = {w:?}, X = {y:?}, Y = {x:?} }} }}"
                ));
            }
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
            let shape = format!(
                "{{ name = \"triple_pseudo_voigt\", eta = [{eta:?}, 0.0], satellites = [{y:?}, {x:?}], \
                 offset = {offset:?} }}"
            );
            return Some(with_asymmetry(shape, setting, member, links, log));
        }
        NUMERICAL => {
            let shape = of_file(setting, contribution.control.line, "°", log)?;
            return Some(with_asymmetry(shape, setting, member, links, log));
        }
        _ => {
            let Some(name) = plain(number) else {
                let reason = format!("{number}: a project has no such peak shape");
                log.fatal(contribution.control.line, "Npr", reason);
                return None;
            };
            name.to_owned()
        }
    };
    text = format!("name = \"{text}\"");
    let mut pairs = setting.phases.iter().map(|m| m.contribution);
    let of_pattern = pairs.find_map(|c| divergence(setting, c));
    let axial = divergence(setting, contribution).map(|own| match of_pattern {
        Some(pair) if pair == own => "true".into(),
        _ => halves(own, name, links, log),
    });
    if let Some(axial) = axial {
        write!(text, ", axial = {axial}").expect("a String takes all");
    }
    if ![PSEUDO_VOIGT, CONVOLUTED, PEARSON_VII].contains(&number) && is_active(sample.shape1) {
        let reason = format!("has no effect with Npr = {number} and is left out");
        log.note(sample.shape1.line, "Shape1", reason);
    }
    if has_asymmetry(contribution) {
        asymmetry(contribution, name, links, log);
        text.push_str(&asymmetry_keys(setting));
        return Some(format!("{{ {text} }}"));
    }
    let others = setting.phases.iter().map(|m| m.contribution);
    let is_plain = number == TCH && !others.into_iter().any(|c| self::is_axial(setting, c));
    (!is_plain).then(|| format!("{{ {text} }}"))
}

/// The shapes without a parameter.
pub fn plain(number: i32) -> Option<&'static str> {
    match number {
        0 => Some("gaussian"),
        1 => Some("lorentzian"),
        2 => Some("modified_lorentzian"),
        3 => Some("intermediate_lorentzian"),
        _ => None,
    }
}

/// The numerical shape of the file beside the control file.
pub fn of_file(setting: &Setting, line: usize, unit: &str, log: &mut Log) -> Option<String> {
    let Some(text) = &setting.input.profile else {
        log.fatal(line, "Npr", "8: the file of the peak shape is missing");
        return None;
    };
    match numerical(text, unit) {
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
    }
}

/// Of the Gaussian widths of an instrument, for which a project wants more than nothing.
fn variances(squares: [f64; 3]) -> [f64; 3] {
    match squares {
        [0.0, 0.0, 0.0] => [0.0, 0.0, 1.0e-10],
        _ => squares.map(|own| own * VARIANCE),
    }
}

/// `shape`, a table in braces, with the asymmetry of the phase if it has one.
fn with_asymmetry(
    shape: String,
    setting: &Setting,
    member: &Member,
    links: &mut Links,
    log: &mut Log,
) -> String {
    if !has_asymmetry(member.contribution) {
        return shape;
    }
    asymmetry(member.contribution, &member.name, links, log);
    let open = shape.strip_suffix(" }").unwrap_or(&shape);
    format!("{open}{} }}", asymmetry_keys(setting))
}

/// A title, the numbers of points and of angles with the angles, and rows of x and at each angle
/// the height and its slope. The result is the shape, and what the user should know.
fn numerical(text: &str, unit: &str) -> Result<(String, Vec<String>), String> {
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
            "above {last}{unit}, its last one, the program multiplies the peaks by the position \
             over {last}{unit}, a project does not"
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
pub fn split(sides: [[Param; 5]; 2], name: &str, links: &mut Links, log: &mut Log) {
    let one = Unit::scale(1.0);
    let [left, right] = sides;
    for (label, param) in [
        ("eta", left[3]),
        ("eta_slope", left[4]),
        ("eta_right", right[3]),
        ("eta_right_slope", right[4]),
    ] {
        let name = format!("{name}/{label}");
        links.set(&name, value(param));
        links.refine(name, param, one, log);
    }
    for ((label, left), right) in ["U", "V", "W"].into_iter().zip(left).zip(right) {
        let name = format!("{name}/wider_{label}");
        links.set(&name, VARIANCE * (value(right) - value(left)));
        difference(name, [left, right], links, log);
    }
}

/// Names the tails that the program leaves out.
pub fn cut(setting: &Setting, angles: &[f64], log: &mut Log) {
    let optics = setting.pattern.optics;
    let limit = optics.item.wdt.get();
    let phases = setting.phases.iter();
    let shares: Option<Vec<f64>> = phases
        .map(|m| beyond(setting, m.contribution, angles, limit))
        .collect();
    let share = shares.map(|all| all.into_iter().fold(0.0, f64::max));
    let size = match share {
        Some(share) if share < 1.0e-4 => return,
        Some(share) => format!("{} % of the area", digits(100.0 * share)),
        None => "a part, not computed for this shape,".into(),
    };
    let reason = format!(
        "the peaks get longer tails than in the program, so refine the scale and the background \
         again: it ends a peak at {limit} times its width, and up to {size} of a peak lies beyond"
    );
    log.note(optics.line, "Wdt", reason);
}

/// The share of a Lorentzian peak on one side of a point `limit` widths off its middle.
pub fn least_measured(limit: f64) -> f64 {
    1.0 - bell(1.0, limit) / 2.0
}

/// Two significant digits.
fn digits(number: f64) -> String {
    let places = (1.0 - number.log10().floor()).max(0.0) as usize;
    format!("{number:.places$}")
}

/// The largest share of the area of a peak that lies further out than `limit` times its width,
/// where the file has all that the width comes from.
fn beyond(
    setting: &Setting,
    contribution: &Contribution,
    angles: &[f64],
    limit: f64,
) -> Option<f64> {
    let (widths, eta) = (contribution.widths, value(contribution.sample.shape1));
    let gaussian = 1.0
        - inside(limit, |x| {
            (-4.0 * LN_2 * x * x).exp() * 2.0 * (LN_2 / PI).sqrt()
        });
    let mixed = |eta: f64| {
        let eta = eta.clamp(0.0, 1.0);
        eta * bell(1.0, limit) + (1.0 - eta) * gaussian
    };
    let largest = |of: &dyn Fn(f64) -> f64| angles.iter().map(|x| of(*x)).fold(0.0, f64::max);
    match function(setting, contribution) {
        0 => Some(gaussian),
        1 => Some(bell(1.0, limit)),
        2 => Some(bell(2.0, limit)),
        3 => Some(bell(1.5, limit)),
        PSEUDO_VOIGT | CONVOLUTED => Some(largest(&|x| mixed(eta + value(widths.x) * x))),
        TCH if setting.pattern.control.item.res == 0
            && contribution.broadening_blocks().next().is_none() =>
        {
            Some(largest(&|x| {
                let (sin, cos) = (x / 2.0).to_radians().sin_cos();
                let tan = sin / cos;
                let [u, v, w, size] = [widths.u, widths.v, widths.w, widths.gau_siz].map(value);
                let variance = (u * tan + v) * tan + w + size / (cos * cos);
                let lorentz = (value(widths.x) * tan + value(widths.y) / cos).max(0.0);
                mixed(lorentzian_share(variance.max(0.0).sqrt(), lorentz))
            }))
        }
        _ => None,
    }
}

/// η of Thompson, Cox & Hastings, J. Appl. Cryst. 20 (1987) 79, Table 3, from the two widths.
fn lorentzian_share(gauss: f64, lorentz: f64) -> f64 {
    let coefficients = [1.0, 2.69269, 2.42843, 4.47163, 0.07842, 1.0];
    let powers =
        (0..6).map(|i| coefficients[i] * gauss.powi(5 - i as i32) * lorentz.powi(i as i32));
    let width = powers.sum::<f64>().powf(0.2);
    if width == 0.0 {
        return 0.0;
    }
    let q = lorentz / width;
    q * (1.36603 + q * (-0.47719 + q * 0.11116))
}

/// The share outside ±`limit` widths of (1 + c·x²)^-m, half as high at x = ½.
fn bell(m: f64, limit: f64) -> f64 {
    let start = (2.0 * limit * (2.0_f64.powf(1.0 / m) - 1.0).sqrt()).atan();
    let part = |from: f64| simpson(from, FRAC_PI_2, |t| t.cos().max(0.0).powf(2.0 * m - 2.0));
    part(start) / part(0.0)
}

fn inside(limit: f64, of: impl Fn(f64) -> f64) -> f64 {
    2.0 * simpson(0.0, limit.min(10.0), of)
}

fn simpson(from: f64, to: f64, of: impl Fn(f64) -> f64) -> f64 {
    const STEPS: usize = 400;
    let step = (to - from) / STEPS as f64;
    let weight = |i: usize| match i {
        0 | STEPS => 1.0,
        _ if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let sum: f64 = (0..=STEPS)
        .map(|i| weight(i) * of(from + step * i as f64))
        .sum();
    sum * step / 3.0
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
    if setting.pattern.is_list {
        return false;
    }
    if setting.pattern.flight.is_some() {
        return flight::own_widths(setting);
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
    links.refine_together(parts, size, log);
}

/// The variance that a width gives, as part of a value of the project.
enum Square {
    Fixed(f64),
    Free(Option<[f64; 2]>),
    /// By a formula.
    Made(String),
}

fn square(fwhm: f64) -> f64 {
    VARIANCE * fwhm * fwhm
}

/// How the Lorentzian part `linear` moves, if it does and within which limits, and the Gaussian one.
fn parts(of: &SampleWidth, linear: &str) -> (Option<Option<[f64; 2]>>, Square) {
    let SampleWidth { fwhm, gaussian, .. } = *of;
    match of.refined {
        RefinedWidth::Nothing => (None, Square::Fixed(square(gaussian * fwhm))),
        RefinedWidth::Width(ends) if gaussian == 1.0 => {
            (None, Square::Free(ends.map(|ends| ends.map(square))))
        }
        RefinedWidth::Width(ends) if gaussian == 0.0 => (Some(ends), Square::Fixed(0.0)),
        RefinedWidth::Width(ends) => {
            // The square cannot tell a width below 0 from one above.
            let ends = ends.unwrap_or([0.0, f64::INFINITY]);
            let ends = ends.map(|end| (1.0 - gaussian) * end);
            let factor = square(gaussian / (1.0 - gaussian));
            let made = format!("{factor:?} * {linear} * {linear}");
            (Some(Some(ends)), Square::Made(made))
        }
        RefinedWidth::Share([low, high]) => {
            let ends = [high, low].map(|share| (1.0 - share) * fwhm);
            let rest = format!("({fwhm:?} - {linear})");
            let made = format!("{VARIANCE:?} * {rest} * {rest}");
            (Some(Some(ends)), Square::Made(made))
        }
        RefinedWidth::Both => {
            let ends = Some([0.0, f64::INFINITY]);
            (Some(ends), Square::Free(ends))
        }
    }
}

/// What the crystallites add to the widths of a phase.
pub fn sample_widths(setting: &Setting, phase: &str, own: &SampleWidths, links: &mut Links) {
    let is_timed = setting.pattern.flight.is_some();
    let labels = match is_timed {
        true => ["gamma2", "gamma1", "sigma2", "sigma1"],
        false => ["X", "Y", "W", "U"],
    };
    let names = labels.map(|label| format!("{phase}/{label}"));
    let [size_l, strain_l, size_g, strain_g] = names.each_ref().map(String::as_str);
    let SampleWidths { size, strain } = own;
    let linear = |of: &SampleWidth| (1.0 - of.gaussian) * of.fwhm;
    let of_size = square(size.gaussian * size.fwhm);
    // By angle a variance S/cos²θ is S + S·tan²θ.
    let both = if is_timed { 0.0 } else { of_size };
    let of_strain = both + square(strain.gaussian * strain.fwhm);
    let added = [linear(size), linear(strain), of_size, of_strain];
    let mut before = [0.0; 4];
    for ((before, name), more) in before.iter_mut().zip(&names).zip(added) {
        *before = links.add(name, more);
    }
    let without = |i: usize| format!("({{{}}} - {:?})", names[i], before[i]);
    let within = |ends: Option<[f64; 2]>, base: f64| ends.map(|ends| ends.map(|end| base + end));

    let (size_moves, size_square) = parts(size, &without(0));
    let (strain_moves, strain_square) = parts(strain, &without(1));
    for (i, moves) in [size_moves, strain_moves].into_iter().enumerate() {
        if let Some(ends) = moves {
            let value = before[i] + added[i];
            links.free_within(vec![(names[i].clone(), value)], within(ends, before[i]));
        }
    }
    let sources = [size_l, strain_l, size_g];
    match &size_square {
        Square::Fixed(_) => {}
        Square::Free(ends) => {
            let mut moved = vec![(size_g.to_owned(), before[2] + of_size)];
            if !is_timed && matches!(strain_square, Square::Fixed(_)) {
                moved.push((strain_g.to_owned(), before[3] + of_strain));
            }
            links.free_within(moved, within(*ends, before[2]));
        }
        Square::Made(formula) => {
            links.compute(size_g, &format!("{:?} + {formula}", before[2]), &sources);
        }
    }
    let size_there = match &size_square {
        _ if is_timed => Square::Fixed(0.0),
        Square::Fixed(value) => Square::Fixed(*value),
        Square::Free(_) => Square::Made(without(2)),
        Square::Made(formula) => Square::Made(formula.clone()),
    };
    let constant = match size_there {
        Square::Fixed(value) => before[3] + value,
        _ => before[3],
    };
    let made = match (size_there, strain_square) {
        (_, Square::Free(ends)) => {
            let value = before[3] + of_strain;
            links.free_within(vec![(strain_g.to_owned(), value)], within(ends, constant));
            return;
        }
        (Square::Made(size), Square::Made(strain)) => format!("{constant:?} + {size} + {strain}"),
        (_, Square::Made(strain)) => format!("{constant:?} + {strain}"),
        (Square::Made(size), Square::Fixed(strain)) if !matches!(size_square, Square::Free(_)) => {
            format!("{:?} + {size}", constant + strain)
        }
        _ => return,
    };
    links.compute(strain_g, &made, &sources);
}

fn pairs(contribution: &Contribution) -> impl Iterator<Item = [Param; 2]> {
    let widths = contribution.widths;
    let first = [widths.u, widths.v, widths.w];
    (first.into_iter().zip(contribution.second.iter().copied())).map(<[_; 2]>::from)
}

fn wider([first, second]: [Param; 2]) -> f64 {
    VARIANCE * (value(second) - value(first))
}

/// Whether the second wavelength is wider than the first by another amount in each phase, or is
/// refined so.
pub fn own_line_widths(setting: &Setting) -> bool {
    if setting.pattern.is_list || !setting.has_two_lines() || !setting.has_second_widths() {
        return false;
    }
    let codes = |pair: [Param; 2]| pair.map(|p| p.item.code.get());
    let is_even = |pair| codes(pair)[0] == codes(pair)[1];
    let mut of_phases = setting.phases.iter().map(|m| pairs(m.contribution));
    let Some(first) = of_phases.next() else {
        return false;
    };
    let first: Vec<_> = first.collect();
    of_phases.any(|own| {
        own.zip(&first).any(|(own, &first)| {
            let is_alike = codes(own) == codes(first) || is_even(own) && is_even(first);
            (wider(own) - wider(first)).abs() > 1.0e-12 || !is_alike
        })
    })
}

/// The widths of the second wavelength, as what they are wider by than those of the first.
pub fn second_widths(setting: &Setting, links: &mut Links, log: &mut Log) {
    if !setting.has_two_lines() || !setting.has_second_widths() {
        return;
    }
    let is_own = own_line_widths(setting);
    let members = setting.phases.iter().take(match is_own {
        true => usize::MAX,
        false => 1,
    });
    for member in members {
        let owner = if is_own { &member.name } else { "pattern" };
        for (label, pair) in ["U2", "V2", "W2"].iter().zip(pairs(member.contribution)) {
            let name = format!("{owner}/{label}");
            links.set(&name, wider(pair));
            difference(name, pair, links, log);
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
    let wider = wider(pair);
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
        links.refine(&name, first, of(first, -VARIANCE), log);
        links.refine(name, second, of(second, VARIANCE), log);
    }
}
