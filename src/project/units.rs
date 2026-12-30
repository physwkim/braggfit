//! The units of the parameters, by their names.

use crate::engine::{
    BeamAbsorption, Experiment, ExtinctionModel, Member, PulseShape, Setup, TermSpec, TimeOfFlight,
    is_scale,
};

use crate::project::axis::Axis;

const DEGREE: &str = "degree";
const DEGREE2: &str = "degree^2";
const ANGSTROM2: &str = "angstrom^2";
const MOMENT: &str = "bohr_magneton";

/// The units that matter most, for whoever only sees numbers.
pub const NOTE: &str = "names and values are those of BraggFit: U V W are Gaussian variances in deg^2 \
    (not FWHM^2), X (1/cos theta) and Y (tan theta) Lorentzian FWHM in deg, uiso is in angstrom^2 \
    (Biso = 8 pi^2 uiso)";

/// What a parameter belongs to, and the rest of its name.
pub(crate) enum Owner<'a> {
    Pattern(&'a Member, &'a str),
    /// The phase of one pattern, or of the first that has it.
    Phase(&'a Member, &'a str, &'a str),
}

pub(crate) fn owner<'a>(experiment: &'a Experiment, name: &'a str) -> Option<Owner<'a>> {
    let patterns = &experiment.patterns;
    let (owner, rest) = name.split_once('/')?;
    let alone = |member: &&Member| match &patterns[..] {
        [_] => owner == "pattern",
        _ => member.name == owner,
    };
    if let Some(member) = patterns.iter().find(alone) {
        let mut phases = member.setup.phases.iter();
        let own = phases.find_map(|phase| {
            let own = rest.strip_prefix(&phase.name)?.strip_prefix('/')?;
            Some(Owner::Phase(member, &phase.name, own))
        });
        return Some(own.unwrap_or(Owner::Pattern(member, rest)));
    }
    let member = patterns.iter().find(|member| {
        let mut phases = member.setup.phases.iter();
        phases.any(|phase| phase.name == owner)
    })?;
    Some(Owner::Phase(member, owner, rest))
}

/// Empty for a plain number, and `None` for a name that is not known here.
#[must_use]
pub fn unit(experiment: &Experiment, name: &str) -> Option<&'static str> {
    match owner(experiment, name)? {
        Owner::Pattern(member, rest) => {
            of_detector(rest, &member.setup).or_else(|| of_pattern(rest, Axis::of(&member.setup)))
        }
        Owner::Phase(member, _, "extinction") => of_extinction(member, name),
        Owner::Phase(member, phase, rest) => {
            let axis = Axis::of(&member.setup);
            of_detector(rest, &member.setup)
                .or_else(|| of_phase(rest, axis))
                .or_else(|| of_single(member, phase, rest, axis))
        }
    }
}

/// Of single reflections away from angles, where they may be in degrees too.
fn of_single(member: &Member, phase: &str, name: &str, axis: Axis) -> Option<&'static str> {
    let mut specs = member.setup.terms.iter().filter_map(|term| term.spec());
    let of_axis = specs.find_map(|spec| match spec {
        TermSpec::Single {
            phase: own,
            of_axis,
            ..
        } if member.setup.phases.get(own)?.name == phase => Some(of_axis),
        _ => None,
    })?;
    let [width, variance] = match axis {
        Axis::Time if of_axis => ["us", "us^2"],
        Axis::Energy if of_axis => ["keV", "keV^2"],
        _ => [DEGREE, DEGREE2],
    };
    let is = |start: &str| name.starts_with(start);
    if axis == Axis::Time && (is("rise_") || is("fall_")) {
        return Some("1/us");
    }
    match name {
        _ if is("variance_") => Some(variance),
        _ if is("lorentzian_") || is("shift_") || is("fwhm_") => Some(width),
        _ if is("eta_") => Some(""),
        _ => None,
    }
}

/// The pulse of a bank, the absorption by wavelength and the constants of a shape, which a phase
/// can have of its own.
fn of_detector(name: &str, setup: &Setup) -> Option<&'static str> {
    let axis = Axis::of(setup);
    match (name, axis) {
        ("eta" | "eta_right" | "m" | "m_1" | "m_2", _) => return Some(""),
        ("satellite_above" | "satellite_below" | "satellite_offset", _) => return Some(""),
        ("eta_slope" | "eta_right_slope", Axis::Angle) => return Some("1/degree"),
        ("eta_slope" | "eta_right_slope", Axis::Time) => return Some("1/angstrom"),
        ("eta_slope" | "eta_right_slope", Axis::Energy) => return Some("1/keV"),
        ("wider_U" | "wider_V" | "wider_W", Axis::Angle) => return Some(DEGREE2),
        ("wider_U", Axis::Time) => return Some("us^2/angstrom^4"),
        ("wider_V", Axis::Time) => return Some("us^2/angstrom^2"),
        ("wider_W", Axis::Time) => return Some("us^2"),
        ("wider_U", Axis::Energy) => return Some(""),
        ("wider_V", Axis::Energy) => return Some("keV"),
        ("wider_W", Axis::Energy) => return Some("keV^2"),
        _ => {}
    }
    let bank = TimeOfFlight::of(setup)?;
    let of_pulse = match (bank.pulse, name) {
        (PulseShape::BackToBack, "alpha0" | "beta0") => "1/us",
        (PulseShape::BackToBack, "alpha1") => "angstrom/us",
        (PulseShape::BackToBack, "alphaQ") => "angstrom^0.5/us",
        (PulseShape::BackToBack, "beta1") => "angstrom^4/us",
        (PulseShape::BackToBack, "betaQ") => "angstrom^2/us",
        (PulseShape::IkedaCarpenter, "alpha0" | "beta0") => "us",
        (PulseShape::IkedaCarpenter, "alpha1") => "us/angstrom",
        // 81.799 meV Å² over it and λ² has none.
        (PulseShape::IkedaCarpenter, "kappa") => "meV",
        (PulseShape::Crossover, "zero_e" | "alpha0_e" | "alpha0_t" | "beta0_e" | "beta0_t") => "us",
        (PulseShape::Crossover, "difC_e" | "alpha1_e" | "beta1_e") => "us/angstrom",
        (PulseShape::Crossover, "alpha1_t" | "beta1_t") => "us angstrom",
        (PulseShape::Crossover, "crossover") => "1/angstrom",
        (PulseShape::Crossover, "crossover_width") => "angstrom",
        (_, "muR_per_A" | "muT_per_A") => "1/angstrom",
        (_, "muT") => "",
        (_, "absorption") => match bank.absorption? {
            BeamAbsorption::Exponential { .. } => "1/angstrom^2",
            _ => "1/angstrom",
        },
        _ => return None,
    };
    Some(of_pulse)
}

fn of_extinction(member: &Member, name: &str) -> Option<&'static str> {
    let mut specs = member.setup.terms.iter().filter_map(|term| term.spec());
    specs.find_map(|spec| match spec {
        TermSpec::Extinction { phase, model, .. } => {
            let phase = &member.setup.phases.get(phase)?.name;
            let sabine = model == ExtinctionModel::Sabine;
            let own = name.ends_with(&format!("{phase}/extinction"));
            own.then_some(if sabine { "um^2" } else { "" })
        }
        _ => None,
    })
}

/// Whether `name` is `start` and then only digits, one at least.
pub(crate) fn numbered(name: &str, start: &str) -> bool {
    name.strip_prefix(start)
        .is_some_and(|end| !end.is_empty() && end.bytes().all(|b| b.is_ascii_digit()))
}

/// Widths and shifts, which a phase can have of its own.
fn of_line(name: &str, axis: Axis) -> Option<&'static str> {
    let name = name.strip_prefix("magnetic_").unwrap_or(name);
    let is = |letters: &[&str]| {
        letters
            .iter()
            .any(|letter| name == *letter || numbered(name, letter))
    };
    Some(match axis {
        Axis::Angle if is(&["U", "V", "W"]) => DEGREE2,
        Axis::Angle if is(&["X", "Y"]) => DEGREE,
        Axis::Time => match name {
            "sigma0" => "us^2",
            "sigma1" => "us^2/angstrom^2",
            "sigma2" => "us^2/angstrom^4",
            "sigma_over_d2" => "us^2 angstrom^2",
            "sigma_times_d" => "us^2/angstrom",
            "gamma0" => "us",
            "gamma1" => "us/angstrom",
            "gamma2" => "us/angstrom^2",
            _ => return None,
        },
        Axis::Energy => match name {
            "sigma0" => "keV^2",
            "sigma1" => "keV",
            "sigma2" | "gamma1" => "",
            "gamma0" => "keV",
            _ => return None,
        },
        _ => return None,
    })
}

fn of_pattern(name: &str, axis: Axis) -> Option<&'static str> {
    if let Some(unit) = of_line(name, axis) {
        return Some(unit);
    }
    let plain = ["background/", "spectrum/", "asymmetry_", "roughness_"];
    if name.starts_with("background/") && name.contains("distance") {
        return Some("angstrom");
    }
    let on_axis = [
        "background/position",
        "background/fwhm",
        "background/file_shift",
    ];
    if on_axis.iter().any(|start| name.starts_with(start)) {
        return of_pattern("zero", axis);
    }
    Some(match (axis, name) {
        (Axis::Angle, "zero") => DEGREE,
        (Axis::Angle, "displacement" | "offset_across" | "offset_along" | "radius") => "mm",
        (Axis::Angle, "thickness") => "mm",
        (Axis::Angle, "mu") => "1/cm",
        (Axis::Angle, _) if numbered(name, "mu") => "1/cm",
        (Axis::Time, "zero") => "us",
        (Axis::Time, "inner") => "",
        (Axis::Time, "difC") => "us/angstrom",
        (Axis::Time, "difA") => "us/angstrom^2",
        (Axis::Time, "difB") => "us angstrom",
        (Axis::Energy, "zero") => "keV",
        (Axis::Energy, "gain2") => "1/keV",
        (Axis::Energy, "gain") => "",
        (Axis::Distance, "qdamp" | "qbroad") => "1/angstrom",
        (_, "muR" | "mu_t" | "S_L" | "H_L" | "half_wavelength") => "",
        _ if name == "wavelength" || numbered(name, "wavelength") => "angstrom",
        _ if numbered(name, "ratio") || numbered(name, "muR") => "",
        _ if plain.iter().any(|start| name.starts_with(start)) => "",
        _ => return None,
    })
}

fn of_phase(name: &str, axis: Axis) -> Option<&'static str> {
    if let Some(unit) = of_line(name, axis) {
        return Some(unit);
    }
    let digits = |start: &str, count: usize| numbered(name, start) && name.len() == count + 1;
    let Some((_, of_atom)) = name.rsplit_once('/') else {
        return Some(match name {
            _ if is_scale(name) => "",
            "mu_t" | "muR" | "inner" | "march" | "layer_march" | "S_L" | "H_L" | "kx" | "ky"
            | "kz" => "",
            _ if ["asymmetry_", "pole", "texture_"]
                .iter()
                .any(|s| name.starts_with(s)) =>
            {
                ""
            }
            "a" | "b" | "c" => "angstrom",
            "delta1" | "diameter" | "thickness" if axis == Axis::Distance => "angstrom",
            "delta2" if axis == Axis::Distance => ANGSTROM2,
            "ratio" if axis == Axis::Distance => "",
            "sharpening" if axis == Axis::Distance => "1/angstrom",
            "alpha" | "beta" | "gamma" => DEGREE,
            "b_overall" => ANGSTROM2,
            "extinction_radius" => "um",
            "extinction_mosaic" => "1/rad",
            _ if name.starts_with("extinction") || name == "layers" => "",
            "layer_width_a" | "layer_width_b" => "angstrom",
            _ if name.starts_with("stacking_") => match name.contains("_spread") {
                true => ANGSTROM2,
                false => "",
            },
            "magnetic_shift" | "shift_cos" | "shift_sin" | "zero" | "shift_cos_theta"
            | "shift_sin_2theta" | "shift_cos_2theta"
                if axis == Axis::Angle =>
            {
                DEGREE
            }
            "zero" | "shift_cos" | "shift_sin" if matches!(axis, Axis::Time | Axis::Energy) => {
                return of_pattern("zero", axis);
            }
            // In the unit of what the ties give, whatever that is.
            _ if name.starts_with("amplitude_") => return None,
            _ if numbered(name, "domain") => "",
            _ if name.ends_with("_mixing") => "",
            _ if digits("s", 3) => "1e-8/angstrom^4",
            _ if name.starts_with("size_") || name.starts_with("satellite_size") => "1e-3/angstrom",
            _ if name.starts_with("strain_variance") => "1e-8",
            // Correlations are strain1_2, the harmonics strain_2_0.
            _ if name.starts_with("strain")
                && !name.starts_with("strain_")
                && name.contains('_') =>
            {
                ""
            }
            _ if name.starts_with("strain") => "1e-4",
            _ => return None,
        });
    };
    let wave = of_atom.split_once('_').map_or(of_atom, |(name, _)| name);
    let two = |letter: &str| numbered(wave, letter) && wave.len() == letter.len() + 2;
    Some(match wave {
        "x" | "y" | "z" | "occ" | "crenel" | "shell" => "",
        "isotropic" | "orbital" => "",
        _ if of_atom.starts_with("multipole_zeta") => "1/angstrom",
        "zeta" => "1/angstrom",
        "radius" | "length" | "distance" => "angstrom",
        "uiso" => ANGSTROM2,
        "mx" | "my" | "mz" | "ix" | "iy" | "iz" | "size" | "isize" => MOMENT,
        "theta" | "phi" | "chi" | "itheta" | "iphi" | "angle" | "torsion" => DEGREE,
        "multipole" => "",
        _ if two("u") || two("t") => ANGSTROM2,
        _ if two("l") => DEGREE2,
        _ if two("s") => "angstrom degree",
        _ if numbered(of_atom, "c") || numbered(of_atom, "s") => MOMENT,
        _ => return None,
    })
}
