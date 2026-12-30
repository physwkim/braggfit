//! Numbers of the model that are parameters. The parameters own them: after every change and every
//! fit [`settle`] writes them into the model, so that whoever reads it finds the present ones, and
//! what is given back as it was read changes nothing.
//!
//! A start from which several parameters are made, such as one strain for all directions, is none of
//! them and stays as it was given.

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::engine::{
    Asymmetry, BackgroundSpec, BeamAbsorption, Body, Experiment, ExtinctionModel, Folded, Internal,
    Line, Link, Params, PeakShape, Phase, SizeShape, SpecimenShape, State, Symmetric, TermSpec,
};

use crate::project::Snapshot;

/// How a parameter follows from its number in the model.
#[derive(Clone, Copy, PartialEq)]
enum Unit {
    Same,
    Times(f64),
    Over(f64),
}

impl Unit {
    fn parameter(self, number: f64) -> f64 {
        match self {
            Self::Same => number,
            Self::Times(factor) => number * factor,
            Self::Over(factor) => factor / number,
        }
    }

    fn number(self, parameter: f64) -> f64 {
        match self {
            Self::Same => parameter,
            Self::Times(factor) => parameter / factor,
            Self::Over(factor) => factor / parameter,
        }
    }
}

/// The name of a parameter in its pattern, and its number in the model.
struct Slot<'a>(String, &'a mut f64, Unit);

fn slots<'a>(
    owner: &str,
    own: impl IntoIterator<Item = (&'static str, &'a mut f64)>,
) -> Vec<Slot<'a>> {
    let own = own.into_iter();
    own.map(|(name, number)| Slot(format!("{owner}/{name}"), number, Unit::Same))
        .collect()
}

fn of_symmetric<'a>(
    owner: &str,
    symmetric: &'a mut Symmetric,
    asymmetry: &'a mut Option<Asymmetry>,
) -> Vec<Slot<'a>> {
    let mut all = match symmetric {
        Symmetric::PseudoVoigt { eta } => slots(owner, ["eta", "eta_slope"].into_iter().zip(eta)),
        Symmetric::PearsonVii { m } => slots(owner, ["m", "m_1", "m_2"].into_iter().zip(m)),
        _ => Vec::new(),
    };
    all.extend(of_asymmetry(owner, asymmetry));
    all
}

fn of_asymmetry<'a>(owner: &str, asymmetry: &'a mut Option<Asymmetry>) -> Vec<Slot<'a>> {
    let Some(asymmetry) = asymmetry else {
        return Vec::new();
    };
    let names = ["asymmetry_1", "asymmetry_2", "asymmetry_3", "asymmetry_4"];
    slots(owner, names.into_iter().zip(&mut asymmetry.p))
}

fn of_shape<'a>(owner: &str, shape: &'a mut PeakShape) -> Vec<Slot<'a>> {
    match shape {
        PeakShape::Symmetric(symmetric, asymmetry)
        | PeakShape::Diverging(symmetric, asymmetry, None) => {
            of_symmetric(owner, symmetric, asymmetry)
        }
        PeakShape::Diverging(symmetric, asymmetry, Some(axial)) => {
            let mut all = of_symmetric(owner, symmetric, asymmetry);
            all.extend(of_axial(owner, axial));
            all
        }
        PeakShape::Split(split) | PeakShape::Folded(Folded::Split(split, _)) => {
            let names = [
                "eta",
                "eta_slope",
                "eta_right",
                "eta_right_slope",
                "wider_U",
                "wider_V",
                "wider_W",
            ];
            let eta = split.eta.iter_mut().chain(&mut split.eta_right);
            slots(owner, names.into_iter().zip(eta.chain(&mut split.wider)))
        }
        PeakShape::Triple(triple, asymmetry) => {
            let names = [
                "eta",
                "eta_slope",
                "satellite_above",
                "satellite_below",
                "satellite_offset",
            ];
            let numbers = triple.eta.iter_mut().chain(&mut triple.satellites);
            let mut all = slots(
                owner,
                names.into_iter().zip(numbers.chain([&mut triple.offset])),
            );
            all.extend(of_asymmetry(owner, asymmetry));
            all
        }
        PeakShape::Numerical(_, asymmetry) => of_asymmetry(owner, asymmetry),
        PeakShape::Folded(_) => Vec::new(),
    }
}

fn of_axial<'a>(owner: &str, axial: &'a mut [f64; 2]) -> Vec<Slot<'a>> {
    slots(owner, ["S_L", "H_L"].into_iter().zip(axial))
}

fn of_background(part: &mut BackgroundSpec) -> Vec<Slot<'_>> {
    let numbered = |what: &str, index: usize, number| {
        let name = format!("pattern/background/{what}{}", index + 1);
        Slot(name, number, Unit::Same)
    };
    match part {
        BackgroundSpec::Points { points, .. } => (points.iter_mut().enumerate())
            .map(|(index, [_, height])| numbered("point", index, height))
            .collect(),
        BackgroundSpec::Debye { distances, .. }
        | BackgroundSpec::DebyeOverTime { distances, .. }
        | BackgroundSpec::DebyeOverEnergy { distances, .. } => (distances.iter_mut().enumerate())
            .map(|(index, distance)| numbered("distance", index, distance))
            .collect(),
        BackgroundSpec::Measured { .. } | BackgroundSpec::Inverse { .. } => Vec::new(),
        BackgroundSpec::Peaks(peaks) => {
            let mut all = Vec::new();
            for (index, own) in peaks.iter_mut().enumerate() {
                all.push(numbered("position", index, &mut own.position));
                all.push(numbered("area", index, &mut own.area));
                for (what, sides) in [("fwhm", &mut own.fwhm), ("eta", &mut own.eta)] {
                    let names = sides.names().iter();
                    all.extend(
                        names.zip(sides.numbers_mut()).map(|(side, number)| {
                            numbered(&format!("{what}{side}"), index, number)
                        }),
                    );
                }
            }
            all
        }
    }
}

/// `phases` are the names of those that the term counts.
fn of_term<'a>(term: &'a mut TermSpec, phases: &[String]) -> Vec<Slot<'a>> {
    let pattern = "pattern";
    let owner = |phase: usize| phases.get(phase).map_or("", String::as_str);
    match term {
        TermSpec::Capillary { mu_r } => slots(pattern, [("muR", mu_r)]),
        TermSpec::LineAbsorption { line, mu_r } => {
            let name = format!("{pattern}/muR{}", *line + 1);
            vec![Slot(name, mu_r, Unit::Times(1.0))]
        }
        TermSpec::LineThickness { line, mu_t } => {
            let name = format!("{pattern}/mu_t{}", *line + 1);
            vec![Slot(name, mu_t, Unit::Times(1.0))]
        }
        TermSpec::Transmission { mu_t, .. } => slots(pattern, [("mu_t", mu_t)]),
        TermSpec::Film { layers } => (layers.iter_mut())
            .flat_map(|layer| slots(owner(layer.phase), [("mu_t", &mut layer.mu_t)]))
            .collect(),
        TermSpec::Plate {
            mu_per_cm,
            thickness_mm,
            lines,
            ..
        } => {
            let thickness = thickness_mm.iter_mut().map(|own| ("thickness", own));
            let mut all = slots(pattern, [("mu", mu_per_cm)].into_iter().chain(thickness));
            all.extend(lines.iter_mut().map(|own| {
                let name = format!("{pattern}/mu{}", own.line + 1);
                Slot(name, &mut own.mu_per_cm, Unit::Times(1.0))
            }));
            all
        }
        TermSpec::Roughness { p, q } => slots(pattern, [("roughness_p", p), ("roughness_q", q)]),
        TermSpec::Pitschke { c, tau } => {
            slots(pattern, [("roughness_c", c), ("roughness_tau", tau)])
        }
        TermSpec::March { phase, r, .. } => slots(owner(*phase), [("march", r)]),
        TermSpec::TextureMixture {
            phase, parts, rest, ..
        } => {
            let owner = owner(*phase);
            let (mut all, mut shares) = (Vec::new(), Vec::new());
            let of = |name: &str, i: usize| format!("{owner}/{name}{}", i + 1);
            for (i, part) in parts.iter_mut().enumerate() {
                let share = Slot(of("pole_share", i), &mut part.share, Unit::Times(1.0));
                shares.push(share);
                let coefficient = &mut part.poles.coefficient;
                all.push(Slot(of("pole", i), coefficient, Unit::Times(1.0)));
            }
            if let Some(rest) = rest {
                let name = of("pole", all.len());
                all.push(Slot(name, &mut rest.coefficient, Unit::Times(1.0)));
            }
            all.extend(shares);
            all
        }
        TermSpec::OverallDisplacement { phase, b } => slots(owner(*phase), [("b_overall", b)]),
        TermSpec::Extinction {
            phase,
            model: ExtinctionModel::Sabine | ExtinctionModel::Empirical,
            start,
        } => slots(owner(*phase), [("extinction", start)]),
        TermSpec::BeckerCoppens {
            phase,
            part,
            radius,
            mosaic,
            ..
        } => {
            let own = [
                (part.has_radius(), "extinction_radius", radius),
                (part.has_mosaic(), "extinction_mosaic", mosaic),
            ];
            let own = own.into_iter().filter(|(is_there, ..)| *is_there);
            slots(owner(*phase), own.map(|(_, name, value)| (name, value)))
        }
        TermSpec::Strain { phase, mixing, .. } => slots(owner(*phase), [("strain_mixing", mixing)]),
        TermSpec::CorrelatedStrain {
            phase,
            components,
            mixing,
        } => {
            let owner = owner(*phase);
            let mut all = slots(owner, [("strain_mixing", mixing)]);
            all.extend(components.iter_mut().enumerate().map(|(index, component)| {
                let name = format!("{owner}/strain{}", index + 1);
                Slot(name, &mut component.start, Unit::Times(1.0e4))
            }));
            all
        }
        TermSpec::DirectedStrain { phase, mixing, .. } => {
            slots(owner(*phase), [("strain_mixing", mixing)])
        }
        TermSpec::HarmonicStrain {
            phase,
            strain,
            order,
            mixing,
        } => {
            let owner = owner(*phase);
            let mut all = slots(owner, [("strain_mixing", mixing)]);
            if *order == 0 {
                let name = format!("{owner}/strain_0_0");
                all.push(Slot(name, strain, Unit::Times(1.0e4)));
            }
            all
        }
        TermSpec::Size {
            phase,
            diameter,
            mixing,
            shape,
            ..
        } => {
            let owner = owner(*phase);
            let mut all = slots(owner, [("size_mixing", mixing)]);
            if *shape == SizeShape::Harmonics(0) {
                let name = format!("{owner}/size_0_0");
                all.push(Slot(name, diameter, Unit::Over(1000.0)));
            }
            all
        }
        TermSpec::TimeOfFlight(bank) => {
            let absorption = match &mut bank.absorption {
                Some(BeamAbsorption::Cylinder {
                    mu_r, per_angstrom, ..
                }) => {
                    vec![("muR", mu_r), ("muR_per_A", per_angstrom)]
                }
                Some(BeamAbsorption::Annulus {
                    mu_r,
                    per_angstrom,
                    inner,
                    ..
                }) => {
                    vec![("muR", mu_r), ("muR_per_A", per_angstrom), ("inner", inner)]
                }
                Some(
                    BeamAbsorption::Plate { mu_t, per_angstrom }
                    | BeamAbsorption::PlateBackwards { mu_t, per_angstrom },
                ) => {
                    vec![("muT", mu_t), ("muT_per_A", per_angstrom)]
                }
                Some(
                    BeamAbsorption::Exponential { coefficient }
                    | BeamAbsorption::ExponentialLinear { coefficient },
                ) => {
                    vec![("absorption", coefficient)]
                }
                None => Vec::new(),
            };
            let own = std::iter::once(("difC", &mut bank.dif_c));
            slots(pattern, own.chain(absorption))
        }
        TermSpec::PairDistribution(own) => {
            let diameters = own.spheres.iter_mut();
            let named = diameters.flat_map(|sphere| {
                slots(owner(sphere.phase), [("diameter", &mut sphere.diameter)])
            });
            let sheets = own
                .sheets
                .iter_mut()
                .flat_map(|sheet| slots(owner(sheet.phase), [("thickness", &mut sheet.thickness)]));
            named.chain(sheets).collect()
        }
        TermSpec::EnergyDispersive(detector) => {
            let size = detector.absorption.as_mut().map(|absorption| {
                let name = match absorption.shape {
                    SpecimenShape::Cylinder => "radius",
                    SpecimenShape::Plate => "thickness",
                };
                (name, &mut absorption.size_mm)
            });
            slots(pattern, size)
        }
        TermSpec::Extinction { .. }
        | TermSpec::FixedIncidence { .. }
        | TermSpec::VariableSlit
        | TermSpec::Overflow { .. }
        | TermSpec::Lorentz { .. }
        | TermSpec::LeastMeasured { .. }
        | TermSpec::HeldBackground { .. }
        | TermSpec::IntensityCurve { .. }
        | TermSpec::PhaseShift { .. }
        | TermSpec::PhaseZero { .. }
        | TermSpec::ModeAmplitudes { .. }
        | TermSpec::MagneticDomains { .. }
        | TermSpec::Oriented { .. }
        | TermSpec::HklFactors { .. }
        | TermSpec::Turbostratic { .. }
        | TermSpec::Wavelength
        | TermSpec::LineWavelength { .. }
        | TermSpec::SmallestSpacing { .. }
        | TermSpec::SmallestMagneticSpacing { .. }
        | TermSpec::SmallestSatelliteSpacing { .. }
        | TermSpec::LineWidths { .. }
        | TermSpec::PhaseLineWidths { .. }
        | TermSpec::LineRatio { .. }
        | TermSpec::Offset { .. }
        | TermSpec::Harmonics { .. }
        | TermSpec::HklShifts { .. }
        | TermSpec::Single { .. }
        | TermSpec::MagneticLines { .. }
        | TermSpec::SatelliteSize { .. }
        | TermSpec::ResolutionFile { .. }
        | TermSpec::Intensities(_) => Vec::new(),
    }
}

fn of_body(body: &mut Body) -> Vec<Slot<'_>> {
    let own = format!("{}/{}", body.phase, body.name);
    let places = ["x", "y", "z"].into_iter().zip(&mut body.centre);
    let angles = ["theta", "phi", "chi"].into_iter().zip(&mut body.angles);
    let mut all = slots(&own, places.chain(angles));
    let lines: Vec<Vec<(&'static str, &mut f64)>> = match &mut body.internal {
        Internal::Cartesian(atoms) => (atoms.iter_mut())
            .map(|atom| ["x", "y", "z"].into_iter().zip(atom).collect())
            .collect(),
        Internal::Spherical(atoms) => (atoms.iter_mut())
            .map(|atom| ["distance", "theta", "phi"].into_iter().zip(atom).collect())
            .collect(),
        Internal::ZMatrix(links) => (links.iter_mut())
            .map(|link| match link {
                Link::First => Vec::new(),
                Link::Second { distance } => vec![("distance", distance)],
                Link::Third {
                    distance, angle, ..
                } => vec![("distance", distance), ("angle", angle)],
                Link::Further {
                    distance,
                    angle,
                    torsion,
                    ..
                } => vec![
                    ("distance", distance),
                    ("angle", angle),
                    ("torsion", torsion),
                ],
            })
            .collect(),
    };
    for (index, (atom, line)) in body.atoms.iter().zip(lines).enumerate() {
        let atom = match atom {
            Some(label) => label.replace('/', "_"),
            None => index.to_string(),
        };
        all.extend(slots(&format!("{own}/{atom}"), line));
    }
    if let Some(tls) = &mut body.tls {
        let t = ["t11", "t22", "t33", "t23", "t13", "t12"];
        let l = ["l11", "l22", "l33", "l23", "l13", "l12"];
        let s = [
            "s11", "s12", "s13", "s21", "s22", "s23", "s31", "s32", "s33",
        ];
        let tensors = t
            .into_iter()
            .zip(&mut tls.t)
            .chain(l.into_iter().zip(&mut tls.l));
        all.extend(slots(&own, tensors.chain(s.into_iter().zip(&mut tls.s))));
        for (label, value) in &mut tls.uiso {
            let atom = format!("{own}/{}", label.replace('/', "_"));
            all.extend(slots(&atom, [("uiso", value)]));
        }
    }
    all
}

/// The same with every such number 0: whether two differ in more than those.
pub(crate) trait Form: Clone {
    fn form(&self) -> Self;
}

fn cleared(slots: Vec<Slot<'_>>) {
    for Slot(_, number, _) in slots {
        *number = 0.0;
    }
}

macro_rules! form {
    ($of:ty, $slots:expr) => {
        impl Form for $of {
            fn form(&self) -> Self {
                let mut own = self.clone();
                cleared($slots(&mut own));
                own
            }
        }
    };
}

form!(PeakShape, |own| of_shape("", own));
form!([f64; 2], |own| of_axial("", own));
form!(BackgroundSpec, of_background);
form!(TermSpec, |own| of_term(own, &[]));
form!(Body, of_body);

/// Shows `see` every such number of the patterns under the name that its parameter has in the whole experiment. What
/// `see` changes takes effect as far as the engine takes it.
fn each(experiment: &mut Experiment, see: &mut dyn FnMut(&str, &mut f64, Unit)) {
    let alone = experiment.patterns.len() == 1;
    let mut see_all = |pattern: Option<&str>, slots: Vec<Slot<'_>>| {
        let mut changed = false;
        for Slot(name, number, unit) in slots {
            let name = match pattern {
                Some(pattern) => {
                    format!(
                        "{pattern}/{}",
                        name.strip_prefix("pattern/").unwrap_or(&name)
                    )
                }
                None => name,
            };
            let before = *number;
            see(&name, number, unit);
            changed |= before != *number;
        }
        changed
    };
    for member in &mut experiment.patterns {
        let pattern = (!alone).then_some(member.name.as_str());
        let setup = &mut member.setup;
        if let Some(shape) = &mut setup.shape {
            see_all(pattern, of_shape("pattern", shape));
        }
        if let Some(axial) = &mut setup.axial {
            see_all(pattern, of_axial("pattern", axial));
        }
        for phase in &mut setup.phases {
            if let Some(shape) = &mut phase.shape {
                see_all(pattern, of_shape(&phase.name, shape));
            }
        }
        for part in &mut setup.background_parts {
            if let Some(mut spec) = part.spec()
                && see_all(pattern, of_background(&mut spec))
                && let Ok(built) = spec.build()
            {
                *part = built;
            }
        }
        let phases: Vec<String> = setup
            .phases
            .iter()
            .map(|phase| phase.name.clone())
            .collect();
        for term in &mut setup.terms {
            if let Some(mut spec) = term.spec()
                && see_all(pattern, of_term(&mut spec, &phases))
                && let Ok(built) = spec.build(&setup.phases)
            {
                *term = built;
            }
        }
    }
}

/// Gives tied parameters the values of their formulas, and writes all into the model.
pub(crate) fn settle(next: &mut Snapshot) {
    if next.experiment.patterns.is_empty() {
        return;
    }
    let Ok(now) = crate::engine::resolve(&*next.experiment, &next.params) else {
        return;
    };
    let mut settled = (*next.experiment).clone();
    let mut changed = false;
    each(&mut settled, &mut |name, number, unit| {
        let Some(param) = now.get(name) else {
            return;
        };
        let present = unit.number(param.value);
        if unit.parameter(*number) != param.value && present.is_finite() && present != *number {
            *number = present;
            changed = true;
        }
    });
    let phases: Vec<Phase> = (settled.patterns.iter())
        .flat_map(|member| member.setup.phases.iter().cloned())
        .collect();
    for body in &mut settled.bodies {
        let Ok(moved) = body.with_values(&phases, &now) else {
            continue;
        };
        // A centre that comes to lie at a place of higher symmetry would have other parameters.
        let names = |body: &Body| {
            let own = body.parameters(&phases).ok()?;
            Some(own.into_iter().map(|own| own.name).collect::<Vec<_>>())
        };
        if moved != *body && names(&moved) == names(body) {
            *body = moved;
            changed = true;
        }
    }
    if changed {
        next.experiment = Arc::new(settled);
    }
    for (name, param) in &mut next.params {
        if let (State::Tied(_), Some(now)) = (&param.state, now.get(name)) {
            param.value = now.value;
        }
    }
}

/// The model of `of` as it would be with the values that `other` has.
#[must_use]
pub fn with_values_of(of: &Snapshot, other: &Snapshot) -> Snapshot {
    let mut next = of.clone();
    if let Ok(values) = crate::engine::resolve(&*other.experiment, &other.params) {
        for (name, param) in &mut next.params {
            param.state = State::Fixed;
            if let Some(given) = values.get(name) {
                param.value = given.value;
            }
        }
    }
    settle(&mut next);
    next
}

/// Every such number of the model, as the parameter it stands for.
fn numbers(experiment: &Experiment) -> BTreeMap<String, f64> {
    let mut all = BTreeMap::new();
    each(&mut experiment.clone(), &mut |name, number, unit| {
        all.insert(name.to_owned(), unit.parameter(*number));
    });
    for body in &mut experiment.bodies.clone() {
        for Slot(name, number, unit) in of_body(body) {
            all.insert(name, unit.parameter(*number));
        }
    }
    all
}

/// Gives the parameters the numbers that the model of `next` has and that of `current` had not. One
/// that was tied is fixed then, and so is one that would be out of its bounds.
pub(crate) fn take(next: &mut Snapshot, current: &Snapshot) {
    let before = numbers(&current.experiment);
    for (name, number) in numbers(&next.experiment) {
        if before.get(&name) == Some(&number) {
            continue;
        }
        if let Some(param) = next.params.get_mut(&name) {
            param.value = number;
            if !allows(&param.state, number) {
                param.state = State::Fixed;
            }
        }
    }
}

/// Whether a free parameter may start there.
pub(crate) fn allows(state: &State, value: f64) -> bool {
    match state {
        State::Free { min, max } => {
            min.is_none_or(|min| min <= value) && max.is_none_or(|max| value <= max)
        }
        State::Fixed => true,
        State::Tied(_) => false,
    }
}

/// What the names of the parameters of a pattern begin with.
pub fn owner<'a>(experiment: &Experiment, pattern: &'a str) -> &'a str {
    match experiment.patterns.len() {
        1 => "pattern",
        _ => pattern,
    }
}

/// Points of the background keep their states by their places: their numbers change with those that
/// come and go.
pub(crate) fn keep_points(next: &mut Snapshot, current: &Snapshot, pattern: &str) {
    let prefix = owner(&current.experiment, pattern);
    let own = format!("{prefix}/background/point");
    let places = |of: &Snapshot| -> Vec<(u64, f64, String)> {
        let patterns = of.experiment.patterns.iter();
        let members = patterns.filter(|member| member.name == pattern);
        let parts = members.flat_map(|member| &member.setup.background_parts);
        let points = parts.filter_map(|part| match part.spec() {
            Some(BackgroundSpec::Points { points, .. }) => Some(points),
            _ => None,
        });
        let points = points.flatten().enumerate();
        let named = points
            .map(|(index, [at, height])| (at.to_bits(), height, format!("{own}{}", index + 1)));
        named.collect()
    };
    let before = places(current);
    for (at, height, name) in places(next) {
        let was = before.iter().find(|(was, ..)| *was == at);
        let Some((_, before, was)) = was else {
            continue;
        };
        let (Some(was), Some(param)) = (current.params.get(was), next.params.get_mut(&name)) else {
            continue;
        };
        let stays = match &was.state {
            State::Tied(formula) => height == *before && !formula.to_string().contains(&own),
            state => allows(state, param.value),
        };
        if stays {
            param.state = was.state.clone();
        }
    }
}

/// The lines of a pattern at its present wavelength and with their present ratio. In the model they stay as they were given: f′
/// and f″ are those of the given ones.
#[must_use]
pub fn lines(snapshot: &Snapshot, pattern: &str) -> Vec<Line> {
    present_lines(&snapshot.experiment, &snapshot.params, pattern)
}

/// The value of now of a parameter, also of one that a formula gives.
pub(crate) fn present(experiment: &Experiment, params: &Params, name: &str) -> Option<f64> {
    let own = params.get(name)?;
    if matches!(own.state, State::Tied(_))
        && let Ok(now) = crate::engine::resolve(experiment, params)
    {
        return Some(now.get(name)?.value);
    }
    Some(own.value)
}

pub(crate) fn present_lines(experiment: &Experiment, params: &Params, pattern: &str) -> Vec<Line> {
    let mut patterns = experiment.patterns.iter();
    let Some(member) = patterns.find(|member| member.name == pattern) else {
        return Vec::new();
    };
    let mut lines = member.setup.lines.clone();
    let own = owner(experiment, pattern);
    let present = |name: String| present(experiment, params, &name);
    let given = member.setup.wavelength();
    let first = present(wavelength(own, 0)).unwrap_or(given);
    let reference = lines.first().map_or(1.0, |line| line.weight);
    for (index, line) in lines.iter_mut().enumerate() {
        let now = match present(wavelength(own, index)) {
            Some(own) => own,
            None => line.wavelength * (first / given),
        };
        if now != line.wavelength {
            line.width *= now / line.wavelength;
            line.wavelength = now;
        }
        if let Some(now) = present(ratio(own, index))
            && now != line.weight / reference
        {
            line.weight = now * reference;
        }
    }
    lines
}

/// The parameter of the wavelength of a line, counted from 0.
pub(crate) fn wavelength(pattern: &str, line: usize) -> String {
    match line {
        0 => format!("{pattern}/wavelength"),
        _ => format!("{pattern}/wavelength{}", line + 1),
    }
}

/// The parameter of the intensity of a line, counted from 0, over that of the first.
pub(crate) fn ratio(pattern: &str, line: usize) -> String {
    format!("{pattern}/ratio{}", line + 1)
}
