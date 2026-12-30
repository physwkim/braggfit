//! The parameters by the steps in which a refinement is usually built up.

use crate::engine::{Body, Experiment, Params, State, is_scale};
use serde::Serialize;

use crate::project::axis::Axis;
use crate::project::units::{Owner, numbered, owner};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Group {
    /// The wavelengths and the ratios of the lines.
    Data,
    /// The phases themselves, which have no parameter of their own.
    Phases,
    /// Scales and the background.
    Scale,
    /// Whatever moves all peaks: the zero, the place of the sample, the calibration.
    Zero,
    Cell,
    /// Widths and shape of the peaks, with size and strain.
    Widths,
    /// Coordinates, occupancies and displacements.
    Atoms,
    /// Whatever is in none of the others: absorption, texture, moments, rigid bodies.
    More,
}

impl Group {
    pub const ALL: [Self; 8] = [
        Self::Data,
        Self::Phases,
        Self::Scale,
        Self::Zero,
        Self::Cell,
        Self::Widths,
        Self::Atoms,
        Self::More,
    ];
}

/// Every parameter is in exactly one group.
#[must_use]
pub fn group(experiment: &Experiment, name: &str) -> Group {
    match owner(experiment, name) {
        Some(Owner::Pattern(_, rest)) => of_pattern(rest),
        Some(Owner::Phase(_, phase, rest)) => match rest.split_once('/') {
            None => of_phase(rest),
            Some((atom, rest)) => {
                let is_body = |body: &Body| body.phase == phase && body.name == atom;
                match experiment.bodies.iter().any(is_body) {
                    true => Group::More,
                    false => of_atom(rest),
                }
            }
        },
        None => Group::More,
    }
}

/// Refined parameters by what they act on.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub struct ParameterCounts {
    /// Of a pattern, whatever its phases.
    pub global: usize,
    /// Of a phase: scale, cell, widths, shifts.
    pub profile: usize,
    /// What makes one reflection stronger than another: atoms, moments, texture.
    pub intensity: usize,
}

pub fn parameter_counts<'a>(
    experiment: &Experiment,
    names: impl IntoIterator<Item = &'a str>,
) -> ParameterCounts {
    let mut counts = ParameterCounts::default();
    for name in names {
        let of_pattern = matches!(owner(experiment, name), Some(Owner::Pattern(..)));
        match group(experiment, name) {
            _ if of_pattern => counts.global += 1,
            Group::Atoms | Group::More => counts.intensity += 1,
            _ => counts.profile += 1,
        }
    }
    counts
}

fn starts(name: &str, starts: &[&str]) -> bool {
    starts.iter().any(|start| name.starts_with(start))
}

/// Widths and shape, which a phase can have of its own.
fn is_width(name: &str) -> bool {
    let letters = ["U", "V", "W", "X", "Y"];
    let counted = ["sigma", "gamma", "alpha", "beta"];
    // Those of a pulse can end in the kind of its neutrons: alpha0_e.
    let plain = (name.strip_suffix("_e").or(name.strip_suffix("_t"))).unwrap_or(name);
    letters
        .iter()
        .any(|l| name == *l || numbered(name, l) || name.strip_prefix("magnetic_") == Some(l))
        || counted.iter().any(|l| numbered(plain, l))
        || matches!(
            name,
            "S_L" | "H_L" | "m" | "m_1" | "m_2" | "kappa" | "alphaQ" | "betaQ"
        )
        || starts(
            name,
            &["eta", "asymmetry_", "wider", "satellite_", "sigma_"],
        )
}

fn of_pattern(name: &str) -> Group {
    match name {
        _ if starts(name, &["wavelength", "ratio"]) || name == "half_wavelength" => Group::Data,
        _ if starts(name, &["background/", "spectrum/"]) => Group::Scale,
        "zero" | "zero_e" | "difC" | "difC_e" | "difA" | "difB" | "gain" | "gain2"
        | "displacement" | "offset_across" | "offset_along" | "crossover" | "crossover_width" => {
            Group::Zero
        }
        "qdamp" | "qbroad" => Group::Widths,
        _ if is_width(name) => Group::Widths,
        _ => Group::More,
    }
}

fn of_phase(name: &str) -> Group {
    match name {
        _ if is_scale(name) => Group::Scale,
        "a" | "b" | "c" | "alpha" | "beta" | "gamma" => Group::Cell,
        "b_overall" => Group::Atoms,
        "magnetic_shift" => Group::Zero,
        "delta1" | "delta2" | "ratio" | "sharpening" | "diameter" | "thickness" => Group::Widths,
        _ if name.starts_with("shift_") => Group::Zero,
        "layer_width_a" | "layer_width_b" => Group::Widths,
        _ if name == "layers" || name.starts_with("stacking_") => Group::Atoms,
        _ if is_width(name) || numbered(name, "s") => Group::Widths,
        _ if starts(
            name,
            &[
                "size_",
                "strain",
                "variance_",
                "lorentzian_",
                "fwhm_",
                "eta_",
                "rise_",
                "fall_",
            ],
        ) =>
        {
            Group::Widths
        }
        _ => Group::More,
    }
}

fn of_atom(name: &str) -> Group {
    match name {
        "x" | "y" | "z" | "occ" | "uiso" => Group::Atoms,
        _ if name.starts_with("shell_") || is_size(name) => Group::Atoms,
        _ if numbered(name, "u") => Group::Atoms,
        _ => Group::More,
    }
}

/// Of the sphere or the body that an atom is spread over.
fn is_size(name: &str) -> bool {
    matches!(
        name,
        "radius" | "radius_1" | "radius_2" | "radius_3" | "length"
    )
}

/// Whether a rigid body gives the value of this parameter of an atom.
fn from_body(experiment: &Experiment, name: &str) -> bool {
    let Some(Owner::Phase(_, phase, rest)) = owner(experiment, name) else {
        return false;
    };
    let Some((atom, rest)) = rest.split_once('/') else {
        return false;
    };
    experiment.bodies.iter().any(|body| {
        let given = match rest {
            "x" | "y" | "z" => true,
            "occ" => false,
            _ if rest.starts_with("shell_") || is_size(rest) => false,
            _ => body.tls.is_some(),
        };
        let mut labels = body.atoms.iter().flatten();
        body.phase == phase && given && labels.any(|label| label.replace('/', "_") == atom)
    })
}

/// Whether the parameter is among those that a refinement usually frees in its group. The others
/// are for whoever knows why.
#[must_use]
pub fn is_usual(experiment: &Experiment, name: &str) -> bool {
    let last = name.rsplit('/').next().unwrap_or(name);
    match (group(experiment, name), owner(experiment, name)) {
        (Group::Scale, Some(Owner::Phase(..))) | (Group::Cell, _) => true,
        (Group::Scale, _) => {
            let part = name.contains("/background/");
            let polynomial = last.bytes().all(|b| b.is_ascii_digit());
            part && (polynomial || numbered(last, "point") || last == "file_scale")
        }
        (Group::Zero, _) => last == "zero",
        (Group::Widths, Some(Owner::Pattern(member, rest))) => match Axis::of(&member.setup) {
            Axis::Time => rest == "sigma1",
            Axis::Energy => rest == "sigma0",
            Axis::Angle | Axis::Number => matches!(rest, "U" | "V" | "W" | "X" | "Y"),
            Axis::Distance => false,
        },
        (Group::Atoms, _) => {
            !matches!(last, "occ" | "b_overall")
                && !last.starts_with("shell_")
                && !is_size(last)
                && !from_body(experiment, name)
        }
        _ => false,
    }
}

/// The parameters of a group that a refinement usually frees, without those that follow others.
#[must_use]
pub fn usual(experiment: &Experiment, params: &Params, wanted: Group) -> Vec<String> {
    let found = params.iter().filter(|(name, param)| {
        !matches!(param.state, State::Tied(_))
            && group(experiment, name) == wanted
            && is_usual(experiment, name)
    });
    found.map(|(name, _)| name.clone()).collect()
}

/// How many parameters a group has, and how many of them are refined or tied.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct Count {
    pub group: Group,
    pub parameters: usize,
    pub refined: usize,
    pub tied: usize,
}

/// One for each of [`Group::ALL`], in that order.
#[must_use]
pub fn counts(experiment: &Experiment, params: &Params) -> [Count; 8] {
    let mut counts = Group::ALL.map(|group| Count {
        group,
        parameters: 0,
        refined: 0,
        tied: 0,
    });
    for (name, param) in params {
        let count = &mut counts[group(experiment, name) as usize];
        count.parameters += 1;
        match param.state {
            State::Free { .. } => count.refined += 1,
            State::Tied(_) => count.tied += 1,
            State::Fixed => {}
        }
    }
    counts
}
