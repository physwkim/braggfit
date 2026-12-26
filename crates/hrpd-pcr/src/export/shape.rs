use hrpd_engine::{Asymmetry, PeakShape, Symmetric};

use super::codes::Codes;
use super::pattern::{Plan, WIDTH};
use super::{Loss, number};
use crate::model::{Contribution, Param};
use crate::text::Number;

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
    let [u, v, w] = ["U", "V", "W"].map(|name| width(codes, name, WIDTH));
    let widths = &mut contribution.widths;
    widths.u = codes.sum(&u);
    widths.v = codes.sum(&v);
    widths.w = codes.sum(&w);
    if plan.has_second_widths {
        contribution.second = [("U2", &u), ("V2", &v), ("W2", &w)]
            .map(|(name, first)| {
                let mut terms = first.clone();
                terms.extend(width(codes, name, WIDTH));
                codes.sum(&terms)
            })
            .to_vec();
    }
    let what = format!("the peak shape of {}/{}", scope.pattern, phase.name);
    let refuse = |codes: &mut Codes, reason: &str| codes.leave(&what, reason, Loss::Curve);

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
    let [x, y] = ["X", "Y"].map(|name| width(codes, name, 1.0));
    if form.is_some_and(is_thompson) {
        contribution.widths.x = codes.sum(&y);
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
                    codes.sum(&terms)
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

/// `AsyLim` of a pattern from those of its phases.
pub fn limit(below: &[Option<f64>], pattern: &str, codes: &mut Codes) -> Number {
    let mut given = below.iter().flatten();
    let Some(first) = given.next() else {
        return number(180.0);
    };
    if given.any(|other| other != first) {
        let reason = "the phases have different ones, and a pattern has one";
        codes.leave(format!("asymmetry_below of {pattern}"), reason, Loss::Curve);
    }
    number(*first)
}
