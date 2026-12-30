use std::f64::consts::{LN_2, PI};

use crate::engine::{Asymmetry, PeakShape, Sampling, Setup, Symmetric};

use super::Loss;
use super::codes::Codes;
use super::pattern::{Plan, WIDTH};
use crate::pcr::model::{Contribution, Param};
use crate::pcr::text::Number;

const THOMPSON: i32 = 7;

/// The number of the profile function, the widths and all else of the form of the peaks. Returns
/// the angle below which it is asymmetric.
pub fn shape(
    plan: &Plan,
    at: usize,
    contribution: &mut Contribution,
    codes: &mut Codes,
) -> Option<f64> {
    let phase = &plan.phases[at];
    let scope = plan.scope;
    let (kind, owner) = match (&phase.shape, &plan.setup.shape) {
        (Some(own), _) => (own.clone(), phase.name.as_str()),
        (None, Some(shape)) => (shape.clone(), "pattern"),
        (None, None) => (
            PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, None),
            "pattern",
        ),
    };
    let own = |codes: &Codes, name: &str| scope.name(codes, &format!("{owner}/{name}"));
    // The widths of the pattern and those of the phase add up.
    let width = |codes: &Codes, name: &str, gain: f64| -> Vec<(String, f64)> {
        let of_all = scope.name(codes, &format!("pattern/{name}"));
        let of_one = scope.name(codes, &format!("{}/{name}", phase.name));
        vec![(of_all, gain), (of_one, gain)]
    };
    // Over energies the program has them by 1/d.
    let per = plan.energies.map(|own| own.gain.recip());
    let [u, v, w] = match per {
        None => ["U", "V", "W"].map(|name| width(codes, name, WIDTH)),
        Some(per) => [("sigma2", per * per), ("sigma1", per), ("sigma0", 1.0)]
            .map(|(name, gain)| width(codes, name, gain * WIDTH)),
    };
    let what = format!("the peak shape of {}/{}", scope.pattern, phase.name);
    let refuse = |codes: &mut Codes, reason: &str| codes.leave(&what, reason, Loss::Curve);
    let of_bins = match plan.setup.sampling {
        Sampling::Point => 0.0,
        Sampling::Bins { width } => {
            let name = format!("bins of {}", scope.pattern);
            let reason = "the program has the height at each point, not the mean over a bin; W \
                          holds the width of the bin, as a W refined in FullProf does";
            codes.leave(name, reason, Loss::Curve);
            let value = |name: &str| codes.value(&own(codes, name));
            bend(&kind, middle(plan), &value) * width * width / 12.0
        }
    };
    let widths = &mut contribution.widths;
    widths.u = codes.sum(&u);
    widths.v = codes.sum(&v);
    widths.w = codes.raised(&w, of_bins);
    if plan.has_second_widths {
        contribution.second = [("U2", &u), ("V2", &v), ("W2", &w)]
            .map(|(name, first)| {
                let mut terms = first.clone();
                terms.extend(width(codes, name, WIDTH));
                codes.raised(&terms, if name == "W2" { of_bins } else { 0.0 })
            })
            .to_vec();
    }

    let is_thompson = |shape: &Symmetric| matches!(shape, Symmetric::ThompsonCoxHastings);
    let (form, asymmetry, divergence) = match &kind {
        PeakShape::Symmetric(form, asymmetry) => {
            let of_pattern = phase.shape.is_none()
                && plan.setup.axial.is_some()
                && matches!(
                    form,
                    Symmetric::ThompsonCoxHastings | Symmetric::PseudoVoigt { .. }
                );
            (
                Some(form),
                asymmetry.as_ref(),
                of_pattern.then_some("pattern"),
            )
        }
        PeakShape::Diverging(form, asymmetry, own) => {
            let owner = match own {
                Some(_) => Some(phase.name.as_str()),
                None => plan.setup.axial.map(|_| "pattern"),
            };
            (Some(form), asymmetry.as_ref(), owner)
        }
        PeakShape::Triple(_, asymmetry) | PeakShape::Numerical(_, asymmetry) => {
            (None, asymmetry.as_ref(), None)
        }
        PeakShape::Split(_) | PeakShape::Folded(_) => (None, None, None),
    };
    let [x, y] = match per {
        None => ["X", "Y"].map(|name| width(codes, name, 1.0)),
        Some(per) => [width(codes, "gamma0", 1.0), width(codes, "gamma1", per)],
    };
    let of_lines = width_of_lines(plan.setup);
    let is_lorentzian = form.is_some_and(is_thompson);
    if of_lines != 0.0 {
        let name = format!("lines of {}", scope.pattern);
        let reason = if is_lorentzian {
            "a line of the radiation has no width of its own in the program; X holds it, as an X \
             refined in FullProf does"
        } else {
            "a line of the radiation has no width of its own in the program"
        };
        codes.leave(name, reason, Loss::Curve);
    }
    if is_lorentzian {
        contribution.widths.x = codes.raised(&y, of_lines);
        contribution.widths.y = codes.sum(&x);
    } else {
        for (name, _) in x.iter().chain(&y) {
            if codes.is_active(name) {
                refuse(codes, "a Lorentzian width beside a shape that has none");
            }
            codes.claim(name);
        }
    }
    let mut npr = match form {
        Some(Symmetric::Gaussian) => 0,
        Some(Symmetric::Lorentzian) => 1,
        Some(Symmetric::ModifiedLorentzian) => 2,
        Some(Symmetric::IntermediateLorentzian) => 3,
        Some(Symmetric::PseudoVoigt { .. }) => {
            contribution.sample.shape1 = codes.scaled(&own(codes, "eta"), 1.0);
            contribution.widths.x = codes.scaled(&own(codes, "eta_slope"), 1.0);
            5
        }
        Some(Symmetric::PearsonVii { .. }) => {
            contribution.sample.shape1 = codes.scaled(&own(codes, "m"), 1.0);
            contribution.widths.x = codes.scaled(&own(codes, "m_1"), 0.01);
            contribution.widths.y = codes.scaled(&own(codes, "m_2"), 1.0e-4);
            6
        }
        Some(Symmetric::ThompsonCoxHastings) => THOMPSON,
        None => 0,
    };
    match &kind {
        PeakShape::Split(_) => {
            npr = 11;
            contribution.sample.shape1 = codes.scaled(&own(codes, "eta"), 1.0);
            contribution.widths.x = codes.scaled(&own(codes, "eta_slope"), 1.0);
            let mut right = [("wider_U", &u), ("wider_V", &v), ("wider_W", &w)]
                .map(|(name, left)| {
                    let mut terms = left.clone();
                    terms.push((own(codes, name), WIDTH));
                    codes.raised(&terms, if name == "wider_W" { of_bins } else { 0.0 })
                })
                .to_vec();
            right.push(codes.scaled(&own(codes, "eta_right"), 1.0));
            right.push(codes.scaled(&own(codes, "eta_right_slope"), 1.0));
            contribution.right = right;
        }
        PeakShape::Triple(..) => {
            npr = 4;
            contribution.sample.shape1 = codes.scaled(&own(codes, "eta"), 1.0);
            let slope = own(codes, "eta_slope");
            if codes.is_active(&slope) {
                refuse(
                    codes,
                    "the mixing does not change with the angle in the program",
                );
            }
            codes.claim(&slope);
            contribution.widths.x = codes.scaled(&own(codes, "satellite_below"), 1.0);
            contribution.widths.y = codes.scaled(&own(codes, "satellite_above"), 1.0);
            let offset = codes.scaled(&own(codes, "satellite_offset"), 2.0);
            contribution.shape_more = vec![offset, Param::default()];
        }
        PeakShape::Numerical(..) | PeakShape::Folded(..) => {
            refuse(codes, "not written by this version");
        }
        PeakShape::Symmetric(..) | PeakShape::Diverging(..) => {}
    }
    if let Some(owner) = divergence {
        let [source, slit] =
            ["S_L", "H_L"].map(|name| scope.name(codes, &format!("{owner}/{name}")));
        let values = [&source, &slit].map(|name| codes.value(name));
        match form {
            Some(Symmetric::ThompsonCoxHastings) => {
                contribution.shape.s_l = codes.scaled(&source, 1.0);
                contribution.shape.d_l = codes.scaled(&slit, 1.0);
                if (values[0] == 0.0) != (values[1] == 0.0) {
                    refuse(codes, "the program halves S_L where D_L is zero");
                }
            }
            Some(Symmetric::PseudoVoigt { .. }) => {
                npr = 12;
                let sum = codes.sum(&[(source, 1.0), (slit, 1.0)]);
                contribution.shape_more = vec![sum, Param::default()];
                if (values[0] - values[1]).abs() > 1.0e-9 {
                    refuse(
                        codes,
                        "one number stands for S_L and H_L, which differ here",
                    );
                }
            }
            _ => refuse(
                codes,
                "the axial divergence belongs to other shapes in the program",
            ),
        }
    }
    contribution.axial = npr == THOMPSON;
    contribution.control.item.npr = npr;
    let Asymmetry { below, .. } = asymmetry?;
    let [p1, p2, p3, p4] = [1, 2, 3, 4].map(|n| own(codes, &format!("asymmetry_{n}")));
    contribution.shape.asy1 = codes.sum(&[(p1, -1.0), (p2.clone(), 3.0)]);
    contribution.shape.asy2 = codes.scaled(&p2, -1.0);
    contribution.shape.asy3 = codes.sum(&[(p3, -1.0), (p4.clone(), 3.0)]);
    contribution.shape.asy4 = codes.scaled(&p4, -1.0);
    Some(*below)
}

fn middle(plan: &Plan) -> f64 {
    let x = &plan.setup.data.two_theta;
    let [low, high] = [x.first(), x.last()].map(|x| x.copied().unwrap_or(90.0));
    f64::midpoint(low, high)
}

/// -f″(0) H² / f(0) of a peak f of the FWHM H. The mean over a bin b takes b² / 24 of that share
/// from its height, as does a growth of H² by b² / 12 of it with the same area.
fn bend(kind: &PeakShape, at: f64, value: &dyn Fn(&str) -> f64) -> f64 {
    let pearson = |m: f64| 8.0 * m * (m.recip().exp2() - 1.0);
    let (PeakShape::Symmetric(form, _) | PeakShape::Diverging(form, ..)) = kind else {
        return WIDTH;
    };
    match form {
        Symmetric::Gaussian | Symmetric::ThompsonCoxHastings => WIDTH,
        Symmetric::Lorentzian => pearson(1.0),
        Symmetric::ModifiedLorentzian => pearson(2.0),
        Symmetric::IntermediateLorentzian => pearson(1.5),
        Symmetric::PearsonVii { .. } => {
            pearson((value("m") + (value("m_1") + value("m_2") / at) / at).max(0.6))
        }
        Symmetric::PseudoVoigt { .. } => {
            let eta = value("eta") + value("eta_slope") * at;
            let [tails, core] = [eta * 2.0 / PI, (1.0 - eta) * 2.0 * (LN_2 / PI).sqrt()];
            (tails * pearson(1.0) + core * WIDTH) / (tails + core)
        }
    }
}

/// What the mean width of the lines adds to X of the program, as FWHM / tan θ in degrees.
fn width_of_lines(setup: &Setup) -> f64 {
    let whole: f64 = setup.lines.iter().map(|line| line.weight).sum();
    let parts = setup.lines.iter();
    let wide: f64 = parts
        .map(|line| line.weight * line.width / line.wavelength)
        .sum();
    (2.0 * wide / whole).to_degrees()
}

/// `AsyLim` of a pattern from those of its phases.
pub fn limit(below: &[Option<f64>], pattern: &str, codes: &mut Codes) -> Number {
    let mut given = below.iter().flatten();
    let Some(first) = given.next() else {
        return Number::from(180);
    };
    if given.any(|other| other != first) {
        let reason = "the phases have different ones, and a pattern has one";
        codes.leave(format!("asymmetry_below of {pattern}"), reason, Loss::Curve);
    }
    codes.number(format!("asymmetry_below of {pattern}"), *first)
}
