//! A phase on other axes: the same crystal, with its atoms, moments and constraints, in a new cell.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::sync::Arc;

use crate::engine::{
    Average, Body, CellAxis, EngineError, Experiment, ExtraSize, Formula, HklShift, Image,
    IntensityList, Magnetic, MomentForm, Moments, Param, Params, Phase, Quantity, Setup, Site,
    StackSpread, State, StrainLaw, TermSpec, identity_first, is_scale, parse_operation,
    read_filled, space_group,
};
use crate::magnetic::{Fourth, Operation};
use serde::{Deserialize, Serialize};

use crate::project::{Snapshot, renew, specs, structures};

mod bodies;
mod direction;
mod layers;
mod lower;
pub(crate) mod matrix;

pub use layers::StackLayers;
pub use lower::LowerSymmetry;

use matrix::{
    Matrix, Vector, cell, determinant, inverse, metric, product, real, times, transposed,
};

/// What [`crate::project::Command::ChangeAxes`] does.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ChangeAxes {
    pub phase: String,
    /// The new axes in the old ones, by rows: vectors of the lattice, right-handed.
    pub axes: Matrix,
    /// The new origin in the old axes.
    #[serde(default)]
    pub origin: Vector,
}

const CELL: [&str; 6] = ["a", "b", "c", "alpha", "beta", "gamma"];
const PLACE: [&str; 3] = ["x", "y", "z"];
/// In the order of a tensor in a CIF.
const TENSOR: [&str; 6] = ["u11", "u22", "u33", "u23", "u13", "u12"];
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];
const MOMENT: [&str; 6] = ["mx", "my", "mz", "ix", "iy", "iz"];
/// With those of a helix.
const SPHERICAL: [&str; 7] = ["size", "theta", "phi", "isize", "itheta", "iphi", "chi"];
const WAVE: [&str; 3] = ["kx", "ky", "kz"];

/// Of lattice vectors and of coefficients that are zero.
const WHOLE: f64 = 1.0e-5;
const TINY: f64 = 1.0e-9;
/// Of the highest point of the pattern, by which it may differ on the new axes.
const SAME: f64 = 1.0e-6;

fn refuse<T>(reason: impl Into<String>) -> Result<T, EngineError> {
    Err(EngineError::Unsupported(reason.into()))
}

fn whole(v: f64) -> bool {
    (v - v.round()).abs() < WHOLE
}

fn is_lattice(v: Vector) -> bool {
    v.into_iter().all(whole)
}

fn dot(a: Vector, b: Vector) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn suffix(wave: usize) -> String {
    match wave {
        0 => String::new(),
        _ => format!("_{}", wave + 1),
    }
}

/// From the old axes to the new ones.
struct Turn {
    axes: Matrix,
    /// Of coordinates.
    direct: Matrix,
    origin: Vector,
    old: [f64; 6],
    new: [f64; 6],
}

fn reciprocal(cell: [f64; 6]) -> Vector {
    let back = inverse(&metric(cell));
    [0, 1, 2].map(|i| back[i][i].sqrt())
}

impl Turn {
    fn new(change: &ChangeAxes, old: [f64; 6]) -> Self {
        let axes = change.axes;
        let own = product(&axes, &product(&metric(old), &transposed(&axes)));
        Self {
            axes,
            direct: transposed(&inverse(&axes)),
            origin: change.origin,
            old,
            new: cell(&own),
        }
    }

    fn point(&self, x: Vector) -> Vector {
        times(&self.direct, [0, 1, 2].map(|i| x[i] - self.origin[i]))
    }

    fn vector(&self, v: Vector) -> Vector {
        times(&self.direct, v)
    }

    fn hkl(&self, hkl: Vector) -> Vector {
        times(&self.axes, hkl)
    }

    fn whole_hkl(&self, hkl: [i32; 3]) -> Result<[i32; 3], EngineError> {
        let new = self.hkl(hkl.map(f64::from));
        match is_lattice(new) {
            true => Ok(new.map(|v| v.round() as i32)),
            false => refuse(format!(
                "the reflection {hkl:?} of a list has no whole indices on the new axes"
            )),
        }
    }

    /// A direction of the lattice, as short as it goes.
    fn direction(&self, v: [i32; 3], turned: Vector) -> Result<[i32; 3], EngineError> {
        for factor in 1..=24 {
            let own = turned.map(|v| v * f64::from(factor));
            if is_lattice(own) {
                return Ok(own.map(|v| v.round() as i32));
            }
        }
        refuse(format!(
            "the direction {v:?} has no whole numbers on the new axes"
        ))
    }

    fn rotation(&self, rotation: &[[i32; 3]; 3]) -> Result<[[i32; 3]; 3], EngineError> {
        let own = product(
            &self.direct,
            &product(&real(rotation), &transposed(&self.axes)),
        );
        match own.into_iter().all(is_lattice) {
            true => Ok(own.map(|row| row.map(|v| v.round() as i32))),
            false => refuse(format!(
                "the symmetry does not keep the lattice of the new axes: the rotation {rotation:?}"
            )),
        }
    }

    fn translation(&self, rotation: &[[i32; 3]; 3], translation: Vector) -> Vector {
        let moved = times(&real(rotation), self.origin);
        self.vector([0, 1, 2].map(|i| translation[i] + moved[i] - self.origin[i]))
    }

    fn tensor(&self, u: [f64; 6]) -> [f64; 6] {
        let (old, new) = (reciprocal(self.old), reciprocal(self.new));
        let mut full = [[0.0; 3]; 3];
        for (value, (i, j)) in u.into_iter().zip(PAIRS) {
            full[i][j] = value * old[i] * old[j];
            full[j][i] = full[i][j];
        }
        let turned = product(&self.direct, &product(&full, &transposed(&self.direct)));
        PAIRS.map(|(i, j)| turned[i][j] / (new[i] * new[j]))
    }

    /// Coefficients of h², k², l², kl, hl, hk.
    fn form(&self, own: [f64; 6]) -> [f64; 6] {
        let mut full = [[0.0; 3]; 3];
        for (value, (i, j)) in own.into_iter().zip(PAIRS) {
            full[i][j] += 0.5 * value;
            full[j][i] += 0.5 * value;
        }
        let turned = product(&self.direct, &product(&full, &transposed(&self.direct)));
        PAIRS.map(|(i, j)| clean(turned[i][j] * if i == j { 1.0 } else { 2.0 }))
    }

    /// Components along unit vectors parallel to the axes.
    fn moment(&self, m: Vector) -> Vector {
        let own = self.vector([0, 1, 2].map(|i| m[i] / self.old[i]));
        [0, 1, 2].map(|i| own[i] * self.new[i])
    }

    /// The old lattice in the new cell, where the new one is coarser.
    fn centrings(&self) -> Vec<Vector> {
        let columns = transposed(&self.direct).into_iter();
        columns.filter(|column| !is_lattice(*column)).collect()
    }
}

/// What the readers of the engine take: no factors before a letter.
fn operation_text(rotation: &[[i32; 3]; 3], translation: Vector, letters: [&str; 3]) -> String {
    [0, 1, 2]
        .map(|i| row_text(rotation[i], &[], translation[i], letters))
        .join(",")
}

fn row_text(row: [i32; 3], waves: &[i32], shift: f64, letters: [&str; 3]) -> String {
    let mut text = String::new();
    let own = row.into_iter().zip(letters.map(str::to_owned));
    let beyond = (waves.iter().zip(4..)).map(|(factor, place)| (*factor, format!("x{place}")));
    for (factor, letter) in own.chain(beyond) {
        for _ in 0..factor.abs() {
            text.push_str(match factor < 0 {
                true => "-",
                false if text.is_empty() => "",
                false => "+",
            });
            text.push_str(&letter);
        }
    }
    let below = [1, 2, 3, 4, 6, 8, 12, 24].into_iter().find_map(|below| {
        let above = (shift * f64::from(below)).round();
        ((shift - above / f64::from(below)).abs() < WHOLE).then_some((above, below))
    });
    let _ = match below {
        Some((0.0, _)) => Ok(()),
        Some((above, 1)) => write!(text, "{above:+}"),
        Some((above, below)) => write!(text, "{above:+}/{below}"),
        None => write!(text, "{shift:+}"),
    };
    text
}

fn magnetic_text(own: &Operation) -> String {
    let time = if own.reverses_time { "-1" } else { "1" };
    if own.extra.is_empty() {
        let space = operation_text(&own.rotation, own.translation, ["x", "y", "z"]);
        return format!("{space},{time}");
    }
    let letters = ["x1", "x2", "x3"];
    let mut text = operation_text(&own.rotation, own.translation, letters);
    for fourth in &own.extra {
        let row = row_text(fourth.index, &fourth.waves, fourth.translation, letters);
        let _ = write!(text, ",{row}");
    }
    format!("{text},{time}")
}

fn magnetic_operation(turn: &Turn, text: &str, waves: &[Vector]) -> Result<String, EngineError> {
    let own = Operation::parse(text).or_else(|error| refuse(error.to_string()))?;
    let mut extra = Vec::new();
    for (fourth, wave) in own.extra.iter().zip(waves) {
        let index = fourth.index.map(f64::from);
        let along = |(factor, k): (&i32, &Vector)| f64::from(*factor) * dot(*k, turn.origin);
        let made: f64 = fourth.waves.iter().zip(waves).map(along).sum();
        extra.push(Fourth {
            index: turn.whole_hkl(fourth.index)?,
            waves: fourth.waves.clone(),
            translation: fourth.translation + made - dot(*wave, turn.origin)
                + dot(index, turn.origin),
        });
    }
    Ok(magnetic_text(&Operation {
        rotation: turn.rotation(&own.rotation)?,
        translation: turn.translation(&own.rotation, own.translation),
        reverses_time: own.reverses_time,
        extra,
    }))
}

fn magnetic(turn: &Turn, own: &Magnetic) -> Result<Magnetic, EngineError> {
    let mut new = own.clone();
    new.waves = own.waves.iter().map(|k| turn.hkl(*k)).collect();
    let turned = |text: &String| magnetic_operation(turn, text, &own.waves);
    new.operations = own
        .operations
        .iter()
        .map(turned)
        .collect::<Result<_, _>>()?;
    if own.has_moments() {
        // A translation of the old lattice takes the wave along.
        let is_steady = own.waves.iter().flatten().all(|v| v.abs() < TINY);
        let count = if is_steady { 0 } else { own.waves.len() };
        let extra = (0..count).map(|i| Fourth {
            index: [0; 3],
            waves: (0..count).map(|j| i32::from(i == j)).collect(),
            translation: 0.0,
        });
        let extra: Vec<Fourth> = extra.collect();
        new.operations
            .extend(turn.centrings().into_iter().map(|own_shift| {
                magnetic_text(&Operation {
                    rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                    translation: own_shift,
                    reverses_time: false,
                    extra: extra.clone(),
                })
            }));
    }
    let image = |text: &str| -> Result<String, EngineError> {
        let own = Operation::parse(text).or_else(|error| refuse(error.to_string()))?;
        let shift = turn.translation(&own.rotation, own.translation);
        let rotation = turn.rotation(&own.rotation)?;
        Ok(operation_text(&rotation, shift, ["x", "y", "z"]))
    };
    match &mut new.moments {
        Moments::Atoms(atoms) => {
            for atom in atoms {
                atom.image = image(&atom.image)?;
                for moment in &mut atom.moments {
                    moment.real = turn.moment(moment.real);
                    moment.imaginary = turn.moment(moment.imaginary);
                }
            }
        }
        Moments::Modes(sites) => {
            for site in sites {
                for own in &mut site.images {
                    *own = image(own)?;
                }
                let all = site.modes.iter_mut().flat_map(|mode| {
                    let further = mode.domains.iter_mut().flatten();
                    mode.amplitudes.iter_mut().chain(further)
                });
                for amplitude in all {
                    let part = |i: usize| turn.moment(amplitude.map(|c| c[i]));
                    let (real, imaginary) = (part(0), part(1));
                    *amplitude = [0, 1, 2].map(|i| [real[i], imaginary[i]]);
                }
            }
        }
    }
    Ok(new)
}

/// The operations of the phase on the new axes, those of the finer old lattice among them.
fn operations(turn: &Turn, phase: &Phase) -> Result<Vec<String>, EngineError> {
    let text = |rotation: &[[i32; 3]; 3], shift: Vector| {
        let shift = shift.map(|v| if whole(v) { 0.0 } else { v.rem_euclid(1.0) });
        operation_text(rotation, shift, ["x", "y", "z"])
    };
    let mut some = Vec::new();
    for own in phase.space_group().operations() {
        let translation = own.translation().map(|t| t.as_f64());
        let shift = turn.translation(&own.rotation(), translation);
        some.push(text(&turn.rotation(&own.rotation())?, shift));
    }
    let one = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    some.extend(turn.centrings().into_iter().map(|shift| text(&one, shift)));
    let some = some.iter().map(|text| parse_operation(text));
    let some = some.collect::<Result<Vec<_>, _>>();
    let group = some.and_then(|some| space_group(&some)).or_else(|error| {
        refuse(format!(
            "the symmetry cannot be written on the new axes with this origin: {error}"
        ))
    })?;
    let all = identity_first(&group).into_iter();
    Ok(all
        .map(|own| text(&own.rotation(), own.translation().map(|t| t.as_f64())))
        .collect())
}

/// The type symbols by atom.
fn types(own: &Phase) -> Result<BTreeMap<String, String>, EngineError> {
    let sites = read_filled(own.cif())?.structure.sites.into_iter();
    Ok(sites.map(|site| (site.site_id, site.type_symbol)).collect())
}

fn written(
    name: &str,
    cell: [f64; 6],
    operations: &[String],
    sites: &[Site],
    types: &BTreeMap<String, String>,
) -> Result<Phase, EngineError> {
    let mut text = format!("data_{}\n", name.replace(char::is_whitespace, "_"));
    let names = [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ];
    for (name, value) in names.iter().zip(cell) {
        let _ = writeln!(text, "_cell_{name} {value}");
    }
    text.push_str("loop_\n_space_group_symop_operation_xyz\n");
    for operation in operations {
        let _ = writeln!(text, "'{operation}'");
    }
    let quoted = |text: &str| match text.contains('\'') {
        true => format!("\"{text}\""),
        false => format!("'{text}'"),
    };
    if !sites.is_empty() {
        text.push_str("loop_\n");
        for name in [
            "label",
            "type_symbol",
            "fract_x",
            "fract_y",
            "fract_z",
            "occupancy",
            "U_iso_or_equiv",
        ] {
            let _ = writeln!(text, "_atom_site_{name}");
        }
    }
    for site in sites {
        let [x, y, z] = site.xyz;
        let kind = types.get(&site.label).unwrap_or(&site.element);
        let u = site.u_iso.map_or("?".into(), |u| u.to_string());
        let (label, kind) = (quoted(&site.label), quoted(kind));
        let _ = writeln!(text, "{label} {kind} {x} {y} {z} {} {u}", site.occupancy);
    }
    if sites.iter().any(|site| site.u_aniso.is_some()) {
        text.push_str("loop_\n_atom_site_aniso_label\n");
        for name in ["11", "22", "33", "23", "13", "12"] {
            let _ = writeln!(text, "_atom_site_aniso_U_{name}");
        }
    }
    for site in sites {
        if let Some(u) = site.u_aniso {
            let u = u.map(|v| v.to_string()).join(" ");
            let _ = writeln!(text, "{} {u}", quoted(&site.label));
        }
    }
    let mut new = Phase::from_cif_text(name, Arc::from(text))?;
    new.restore(cell, sites)?;
    Ok(new)
}

/// The phase on the new axes, and by atom the whole cells that its coordinates were moved by.
fn turned(
    turn: &Turn,
    own: &Phase,
    keep: bool,
) -> Result<(Phase, BTreeMap<String, Vector>), EngineError> {
    let mut sites = own.sites();
    let mut cells = BTreeMap::new();
    for site in &mut sites {
        let at = turn.point(site.xyz);
        let cell = match keep {
            true => [0.0; 3],
            false => at.map(|v| if whole(v) { -v.round() } else { -v.floor() }),
        };
        site.xyz = [0, 1, 2].map(|i| at[i] + cell[i]);
        site.u_aniso = site.u_aniso.map(|u| turn.tensor(u));
        cells.insert(site.label.clone(), cell);
    }
    let types = types(own)?;
    let operations = operations(turn, own)?;
    let mut new = written(&own.name, turn.new, &operations, &sites, &types)?;
    new.anomalous = own.anomalous.clone();
    new.form_factors = own.form_factors.clone();
    new.lengths = own.lengths.clone();
    new.shells = own.shells.clone();
    new.own_widths = own.own_widths;
    new.particle_um = own.particle_um;
    new.shape = own.shape.clone();
    new.lebail = own.lebail;
    new.intensities = own.intensities.clone();
    if let Some(listing) = &mut new.intensities {
        for own in &mut listing.reflections {
            own.hkl = turn.whole_hkl(own.hkl)?;
        }
    }
    new.extraction = own.extraction.clone();
    for hkl in &mut new.extraction.listed {
        *hkl = turn.hkl(*hkl);
    }
    let extraction = &mut new.extraction;
    for own in extraction.held.iter_mut().chain(&mut extraction.start) {
        own.hkl = turn.hkl(own.hkl);
    }
    new.magnetic = (own.magnetic.as_ref())
        .map(|own| magnetic(turn, own))
        .transpose()?;
    new.faults = own.faults.clone();
    // The group of an average crystal is that of its own axes.
    if let Some(faults) = &mut new.faults
        && let Some(Average::Cycle { cycle, group }) = &faults.average
    {
        let repeated = faults.repeated(own.cell(), cycle);
        let (cell, _) = repeated.map_err(EngineError::Unsupported)?;
        let group = group.clone();
        faults.average = Some(Average::Cell { cell, group });
    }
    for transition in new.faults.iter_mut().flat_map(|own| &mut own.transitions) {
        transition.shift = turn.vector(transition.shift);
        if let StackSpread::Tensor(own) = &mut transition.spread {
            *own = turn.tensor(*own);
        }
    }
    Ok((new, cells))
}

fn term(turn: &Turn, spec: TermSpec, index: usize) -> Result<TermSpec, EngineError> {
    let plane = |hkl: [i32; 3]| turn.direction(hkl, turn.hkl(hkl.map(f64::from)));
    let along = |v: [i32; 3]| turn.direction(v, turn.vector(v.map(f64::from)));
    let mut spec = spec;
    match &mut spec {
        TermSpec::March {
            phase, direction, ..
        }
        | TermSpec::Oriented { phase, direction }
            if *phase == index =>
        {
            *direction = plane(*direction)?;
        }
        TermSpec::TextureMixture {
            phase, parts, rest, ..
        } if *phase == index => {
            for own in parts.iter_mut().map(|part| &mut part.poles).chain(rest) {
                own.direction = plane(own.direction)?;
            }
        }
        TermSpec::MagneticDomains { phase, domains } if *phase == index => {
            for own in domains {
                own.rotation = turn.rotation(&own.rotation)?;
            }
        }
        TermSpec::HklFactors { phase, factors, .. } if *phase == index => {
            for own in factors {
                own.hkl = turn.hkl(own.hkl);
            }
        }
        TermSpec::Single {
            phase, reflections, ..
        } if *phase == index => {
            for hkl in reflections {
                *hkl = turn.whole_hkl(*hkl)?;
            }
        }
        TermSpec::HklShifts { phase, shifts } if *phase == index => {
            for own in shifts {
                match own {
                    HklShift::Cosine(v) | HklShift::Sine(v) => *v = along(*v)?,
                    HklShift::Rule(own) => *own = direction::rule(turn, own)?,
                    HklShift::Form(_) => {}
                    HklShift::Listed(_) | HklShift::ListedForm(_) => {
                        return refuse(
                            "a listed shift asks the one of the equivalent reflections that \
                             belongs to the old axes",
                        );
                    }
                }
            }
        }
        TermSpec::Size { phase, extra, .. } if *phase == index => {
            for own in extra {
                match own {
                    ExtraSize::Platelet(v) | ExtraSize::Needle(v) => *v = along(*v)?,
                    ExtraSize::Rule(own) => *own = direction::rule(turn, own)?,
                    ExtraSize::Satellites => {}
                    ExtraSize::Listed(_) => {
                        return refuse(
                            "a listed size asks the one of the equivalent reflections that \
                             belongs to the old axes",
                        );
                    }
                }
            }
        }
        TermSpec::Intensities(IntensityList {
            observations,
            flipping,
            ..
        }) => {
            let mut all = Vec::clone(observations);
            for own in all.iter_mut().flatten().filter(|own| own.phase == index) {
                own.hkl = turn.whole_hkl(own.hkl)?;
            }
            *observations = Arc::new(all);
            if let Some(flipping) = flipping {
                flipping.field = turn.vector(flipping.field);
                for field in &mut flipping.twin_fields {
                    *field = turn.vector(*field);
                }
            }
        }
        TermSpec::Turbostratic {
            phase, stacking, ..
        } if *phase == index => {
            let all = [CellAxis::A, CellAxis::B, CellAxis::C];
            let Some(axis) = turn.stacks(*stacking as usize) else {
                return refuse(
                    "layers without order need the axis of their stacking and the plane of the \
                     layers on the new axes as well",
                );
            };
            *stacking = all[axis];
        }
        TermSpec::CorrelatedStrain {
            phase, components, ..
        } if *phase == index => {
            for own in components {
                own.form = turn.form(own.form);
            }
        }
        TermSpec::DirectedStrain { phase, parts, .. } if *phase == index => {
            for own in parts {
                if let StrainLaw::Stretch(v) | StrainLaw::Cosine(v) = &mut own.law {
                    *v = along(*v)?;
                }
            }
        }
        _ => {}
    }
    Ok(spec)
}

/// Numbers of the structure that turn together.
#[derive(Clone, Debug, PartialEq)]
enum Part {
    Cell,
    Place(String),
    Tensor(String),
    /// By the names of the atom and the number of the wave.
    Moment(String, usize),
    Spherical(String, usize),
    Wave(usize),
    /// That of the phase or of one of its domains, by the last part of its name.
    Scale(String),
    /// By the place of the term.
    Term(usize),
    /// From layer to layer, by the place of the transition.
    Shift(usize),
    /// The tensor of such a shift.
    Spread(usize),
}

impl Part {
    /// As in the parameters of one pattern alone.
    fn names(&self, phase: &str, setup: &Setup) -> Vec<String> {
        let last: &[&str] = match self {
            Self::Cell => &CELL,
            Self::Place(_) => &PLACE,
            Self::Tensor(_) => &TENSOR,
            Self::Moment(..) => &MOMENT,
            Self::Spherical(..) => &SPHERICAL,
            Self::Wave(_) => &WAVE,
            Self::Scale(own) => return vec![self.name(phase, own)],
            Self::Shift(_) => &PLACE,
            Self::Spread(_) => &TENSOR,
            Self::Term(at) => {
                let own = setup.terms[*at]
                    .parameters()
                    .into_iter()
                    .map(|own| own.name);
                let is_own = |name: &String| {
                    let last = name.strip_prefix(phase)?.strip_prefix('/')?;
                    Some(direction::is_component(last))
                };
                return own.filter(|name| is_own(name) == Some(true)).collect();
            }
        };
        last.iter().map(|last| self.name(phase, last)).collect()
    }

    fn name(&self, phase: &str, last: &str) -> String {
        match self {
            Self::Cell | Self::Scale(_) | Self::Term(_) => format!("{phase}/{last}"),
            Self::Place(atom) | Self::Tensor(atom) => {
                format!("{phase}/{}/{last}", atom.replace('/', "_"))
            }
            Self::Moment(atom, wave) | Self::Spherical(atom, wave) => {
                format!("{phase}/{atom}/{last}{}", suffix(*wave))
            }
            Self::Wave(wave) => format!("{phase}/{last}{}", suffix(*wave)),
            Self::Shift(at) => format!("{phase}/stacking_{}_{last}", at + 1),
            Self::Spread(at) => {
                let pair = last.trim_start_matches('u');
                format!("{phase}/stacking_{}_spread_{pair}", at + 1)
            }
        }
    }

    fn all(phase: &Phase, setup: &Setup) -> Vec<Self> {
        let mut all = vec![Self::Cell, Self::Scale("scale".into())];
        let own = setup.terms.iter().flat_map(|term| term.parameters());
        all.extend(own.filter_map(|own| {
            let last = own.name.strip_prefix(&phase.name)?.strip_prefix('/')?;
            is_scale(last).then(|| Self::Scale(last.to_owned()))
        }));
        all.extend((0..setup.terms.len()).map(Self::Term));
        let transitions = phase.faults.iter().flat_map(|own| &own.transitions);
        for (at, own) in transitions.enumerate() {
            all.push(Self::Shift(at));
            if matches!(own.spread, StackSpread::Tensor(_)) {
                all.push(Self::Spread(at));
            }
        }
        for site in phase.sites() {
            all.push(Self::Place(site.label.clone()));
            all.push(Self::Tensor(site.label));
        }
        let Some(magnetic) = &phase.magnetic else {
            return all;
        };
        all.extend((0..magnetic.waves.len()).map(Self::Wave));
        if let Moments::Atoms(atoms) = &magnetic.moments {
            for atom in atoms {
                let waves = 0..atom.moments.len();
                all.extend(waves.map(|wave| match atom.form {
                    MomentForm::Components => Self::Moment(atom.name.clone(), wave),
                    _ => Self::Spherical(atom.name.clone(), wave),
                }));
            }
        }
        all
    }

    /// All numbers, in the order of the names, those that are no parameters among them.
    fn numbers(&self, phase: &Phase) -> Option<Vec<f64>> {
        let site = |label: &String| phase.sites().into_iter().find(|own| own.label == *label);
        match self {
            Self::Cell => Some(phase.cell().to_vec()),
            Self::Place(label) => Some(site(label)?.xyz.to_vec()),
            Self::Tensor(label) => Some(site(label)?.u_aniso?.to_vec()),
            Self::Moment(name, wave) => {
                let Moments::Atoms(atoms) = &phase.magnetic.as_ref()?.moments else {
                    return None;
                };
                let own = atoms.iter().find(|own| own.name == *name)?;
                let own = own.moments.get(*wave)?;
                Some([own.real, own.imaginary].concat())
            }
            Self::Wave(wave) => Some(phase.magnetic.as_ref()?.waves.get(*wave)?.to_vec()),
            Self::Spherical(..)
            | Self::Scale(_)
            | Self::Term(_)
            | Self::Shift(_)
            | Self::Spread(_) => None,
        }
    }

    /// A small change of a parameter.
    fn step(&self, component: usize) -> f64 {
        match self {
            Self::Cell if component >= 3 => 1.0 / 64.0,
            Self::Tensor(_) => 1.0 / 4096.0,
            Self::Moment(..) => 1.0 / 16.0,
            _ => 1.0 / 1024.0,
        }
    }

    /// What a change of the numbers is on the new axes, or nothing where that is not linear.
    fn turned(&self, turn: &Turn, change: &[f64]) -> Option<Vec<f64>> {
        let three = |at: usize| [change[at], change[at + 1], change[at + 2]];
        match self {
            Self::Place(_) => Some(turn.vector(three(0)).to_vec()),
            Self::Wave(_) => Some(turn.hkl(three(0)).to_vec()),
            Self::Tensor(_) => {
                let own: [f64; 6] = std::array::from_fn(|i| change[i]);
                Some(turn.tensor(own).to_vec())
            }
            Self::Moment(..) => Some([turn.moment(three(0)), turn.moment(three(3))].concat()),
            Self::Cell => turn.along().map(|own| {
                let length = |i: usize| own[i].1.abs() * change[own[i].0];
                let angle = |i: usize| {
                    let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                    own[j].1.signum() * own[k].1.signum() * change[3 + own[i].0]
                };
                vec![
                    length(0),
                    length(1),
                    length(2),
                    angle(0),
                    angle(1),
                    angle(2),
                ]
            }),
            Self::Spherical(..)
            | Self::Scale(_)
            | Self::Term(_)
            | Self::Shift(_)
            | Self::Spread(_) => None,
        }
    }
}

impl Turn {
    /// Where each new axis lies along an old one: which, and how often it holds it.
    fn along(&self) -> Option<[(usize, f64); 3]> {
        let one = |row: Vector| {
            let mut own = (0..3).filter(|&j| row[j].abs() > TINY);
            let first = own.next()?;
            own.next().is_none().then_some((first, row[first]))
        };
        let [a, b, c] = self.axes.map(one);
        Some([a?, b?, c?])
    }

    /// The new axis that is this old one, forwards or backwards, with the other two in the plane
    /// of the other two.
    fn stacks(&self, old: usize) -> Option<usize> {
        let new = (0..3).find(|&i| self.axes[i][old].abs() > TINY)?;
        let is_same = (0..3).all(|j| {
            let along = f64::from(u8::from(j == old));
            let across = f64::from(u8::from(j == new));
            (self.axes[new][j].abs() - along).abs() < TINY
                && (self.axes[j][old].abs() - across).abs() < TINY
        });
        is_same.then_some(new)
    }

    /// Of the volume, new over old.
    fn volume(&self) -> f64 {
        determinant(&self.axes)
    }
}

/// The parameters of a part, in one pattern or shared, with what they become:
/// new = `forward` · old + `shift`.
struct Block {
    old: Vec<String>,
    new: Vec<String>,
    /// Of the new ones.
    values: Vec<f64>,
    linear: Option<Linear>,
    /// Those old and those new that the symmetry keeps from being refined.
    held: [Vec<String>; 2],
}

/// A block with the pattern it was found in and the places of its names, old and then new, in the
/// part.
struct Placed {
    at: usize,
    places: Vec<usize>,
    part: Part,
    block: Block,
}

impl Block {
    fn set(&mut self, linear: Option<Linear>, params: &Params) {
        if let Some(Linear { forward, .. }) = &linear {
            let of = |row: &Vec<f64>| {
                let values = self.old.iter().map(|name| params[name].value);
                row.iter().zip(values).map(|(by, v)| by * v).sum()
            };
            self.values = forward.iter().map(of).collect();
        }
        self.linear = linear;
    }
}

struct Linear {
    forward: Vec<Vec<f64>>,
    back: Vec<Vec<f64>>,
}

impl Linear {
    fn of(matrix: &Matrix) -> Self {
        let rows = |own: &Matrix| own.map(|row| row.map(tidy).to_vec()).to_vec();
        Self {
            forward: rows(matrix),
            back: rows(&inverse(matrix)),
        }
    }

    fn of_tensor(turn: &Turn) -> Result<Self, EngineError> {
        let unit = |i: usize| std::array::from_fn(|j| f64::from(u8::from(i == j)));
        let columns: [[f64; 6]; 6] = std::array::from_fn(|i| turn.tensor(unit(i)));
        let row = |i: usize| columns.iter().map(|own| tidy(own[i])).collect();
        let forward: Vec<Vec<f64>> = (0..6).map(row).collect();
        match inverted(&forward) {
            Some(back) => Ok(Self { forward, back }),
            None => refuse("the new axes leave out a part of the spread of the layers"),
        }
    }
}

/// Coefficients are small fractions, but for those of a ratio of axes.
fn tidy(v: f64) -> f64 {
    let near = (v * 24.0).round() / 24.0;
    if (v - near).abs() < 1.0e-8 { near } else { v }
}

fn inverted(matrix: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let mut own = inverse_of(matrix)?;
    own.iter_mut().flatten().for_each(|v| *v = tidy(*v));
    Some(own)
}

fn inverse_of(matrix: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = matrix.len();
    let unit = |i: usize| (0..n).map(move |j| f64::from(u8::from(i == j)));
    let mut rows: Vec<Vec<f64>> = (matrix.iter().enumerate())
        .map(|(i, row)| row.iter().copied().chain(unit(i)).collect())
        .collect();
    for column in 0..n {
        let size = |i: &usize| rows[*i][column].abs();
        let best = (column..n).max_by(|a, b| size(a).total_cmp(&size(b)))?;
        if rows[best][column].abs() < TINY {
            return None;
        }
        rows.swap(column, best);
        eliminate(&mut rows, column, column);
    }
    Some(rows.into_iter().map(|row| row[n..].to_vec()).collect())
}

/// Leaves 1 at `row`, `column` and 0 in the other rows.
fn eliminate(rows: &mut [Vec<f64>], row: usize, column: usize) {
    let factor = rows[row][column];
    for v in &mut rows[row] {
        *v /= factor;
    }
    let pivot = rows[row].clone();
    for (i, other) in rows.iter_mut().enumerate() {
        let factor = other[column];
        if i != row && factor != 0.0 {
            for (v, p) in other.iter_mut().zip(&pivot) {
                *v -= factor * p;
            }
        }
    }
}

/// `2 * {x} - {y} + 0.5`
fn sum_text(terms: &[(f64, String)], rest: f64) -> String {
    let mut text = String::new();
    for (factor, own) in terms {
        let sign = match (text.is_empty(), *factor < 0.0) {
            (true, false) => "",
            (true, true) => "-",
            (false, false) => " + ",
            (false, true) => " - ",
        };
        text.push_str(sign);
        if factor.abs() != 1.0 {
            let _ = write!(text, "{} * ", factor.abs());
        }
        text.push_str(own);
    }
    match (text.is_empty(), rest < 0.0) {
        (true, _) => text = format!("{rest}"),
        _ if rest == 0.0 => {}
        (_, true) => text.push_str(&format!(" - {}", -rest)),
        (_, false) => text.push_str(&format!(" + {rest}")),
    }
    text
}

fn clean(v: f64) -> f64 {
    let v = (v * 1.0e12).round() / 1.0e12;
    if v == 0.0 { 0.0 } else { v }
}

/// The names a formula has in it, with braces or alone.
fn mentioned(formula: &Formula) -> Vec<String> {
    let text = formula.to_string();
    if !text.contains('{') {
        return match text.trim().parse::<f64>() {
            Ok(_) => Vec::new(),
            Err(_) => vec![text.trim().to_owned()],
        };
    }
    let parts = text.split('{').skip(1);
    parts
        .filter_map(|part| Some(part.split_once('}')?.0.trim().to_owned()))
        .collect()
}

/// The formula with other text in place of names.
fn replaced(formula: &Formula, with: &dyn Fn(&str) -> Option<String>) -> String {
    let text = formula.to_string();
    if !text.contains('{') {
        return with(text.trim()).unwrap_or(text);
    }
    let mut parts = text.split('{');
    let mut made = parts.next().unwrap_or_default().to_owned();
    for part in parts {
        let (name, rest) = part.split_once('}').unwrap_or((part, ""));
        made.push_str(&with(name.trim()).unwrap_or_else(|| format!("{{{name}}}")));
        made.push_str(rest);
    }
    made
}

/// What the old parameters are in the new ones.
struct Expressions {
    linear: BTreeMap<String, (Vec<(f64, String)>, f64)>,
    /// Those that are no sum of new ones.
    bent: Vec<String>,
}

impl Expressions {
    fn of(blocks: &[Block], params: &Params) -> Self {
        let mut own = Self {
            linear: BTreeMap::new(),
            bent: Vec::new(),
        };
        for block in blocks {
            let Some(Linear { back, .. }) = &block.linear else {
                own.bent.extend(block.old.iter().cloned());
                continue;
            };
            for (name, row) in block.old.iter().zip(back) {
                let present: f64 = row.iter().zip(&block.values).map(|(a, q)| a * q).sum();
                let terms = row.iter().zip(&block.new);
                let terms = terms.filter(|(factor, _)| factor.abs() > TINY);
                let terms = terms.map(|(factor, name)| (*factor, name.clone()));
                let rest = clean(params[name].value - present);
                own.linear.insert(name.clone(), (terms.collect(), rest));
            }
        }
        own
    }

    fn formula(&self, name: &str, own: &Formula) -> Result<Formula, EngineError> {
        if let Some(bent) = mentioned(own).iter().find(|own| self.bent.contains(own)) {
            return refuse(format!(
                "{name} follows {bent}, which is no sum of parameters on the new axes: untie it first"
            ));
        }
        let text = replaced(own, &|name| {
            let (terms, rest) = self.linear.get(name)?;
            let braced = |(factor, name): &(f64, String)| (*factor, format!("{{{name}}}"));
            let terms: Vec<_> = terms.iter().map(braced).collect();
            let text = sum_text(&terms, *rest);
            Some(
                match terms.len() == 1 && *rest == 0.0 && terms[0].0 == 1.0 {
                    true => text,
                    false => format!("({text})"),
                },
            )
        });
        Formula::parse(&text)
    }
}

/// A tie of one parameter of a block to others of it: the derivatives by them, and the formula
/// without them if more than a number is left.
fn inner(
    block: &Block,
    i: usize,
    formula: &Formula,
    current: &Snapshot,
) -> Result<(Vec<f64>, Option<Formula>), EngineError> {
    let names = mentioned(formula);
    let mut slopes = vec![0.0; block.old.len()];
    if !block.old.iter().any(|name| names.contains(name)) {
        return Ok((slopes, Some(formula.clone())));
    }
    let mut fixed = current.params.clone();
    for param in fixed.values_mut() {
        param.state = State::Fixed;
    }
    fixed.get_mut(&block.old[i]).expect("of the block").state = State::Tied(formula.clone());
    let at = |moves: &[(&String, f64)]| -> Result<f64, EngineError> {
        let mut moved = fixed.clone();
        for (name, by) in moves {
            moved.get_mut(*name).expect("resolved before").value += by;
        }
        Ok(crate::engine::resolve(&*current.experiment, &moved)?[&block.old[i]].value)
    };
    let step = 0.125;
    let start = at(&[])?;
    for (slope, name) in slopes.iter_mut().zip(&block.old) {
        if names.contains(name) {
            *slope = tidy((at(&[(name, step)])? - start) / step);
        }
    }
    // Products and quotients of parameters give themselves away once all have moved.
    let others: Vec<&String> = (names.iter())
        .filter(|name| fixed.contains_key(*name))
        .collect();
    let outer: Vec<_> = (others.iter())
        .filter(|name| !block.old.contains(name))
        .map(|name| (*name, 0.25))
        .collect();
    let mut both = outer.clone();
    let mut expected = at(&outer)?;
    for (name, slope) in block.old.iter().zip(&slopes) {
        if names.contains(name) {
            both.push((name, 0.375));
            expected += 0.375 * slope;
        }
    }
    if (at(&both)? - expected).abs() > 1.0e-9 {
        return refuse(format!(
            "the tie of {} is no sum of its parameters: untie it first",
            block.old[i]
        ));
    }
    if names.iter().all(|name| block.old.contains(name)) {
        return Ok((slopes, None));
    }
    let rest = replaced(formula, &|name| {
        block.old.iter().any(|own| own == name).then(|| "0".into())
    });
    Ok((slopes, Some(Formula::parse(&rest)?)))
}

/// The states of the new parameters of a block.
fn states(
    block: &Block,
    expressions: &Expressions,
    current: &Snapshot,
    notes: &mut Vec<String>,
) -> Result<Vec<State>, EngineError> {
    let free = State::Free {
        min: None,
        max: None,
    };
    let old: Vec<&State> = (block.old.iter())
        .map(|name| &current.params[name].state)
        .collect();
    let is_free = |own: &State| matches!(own, State::Free { .. });
    let limited =
        |own: &State| matches!(own, State::Free { min, max } if min.is_some() || max.is_some());
    let count = block.new.len();
    let Some(Linear { forward, back }) = &block.linear else {
        if old.iter().all(|own| **own == State::Fixed) {
            return Ok(vec![State::Fixed; count]);
        }
        let own = block.old.iter().zip(&old);
        let mut open = own.filter(|(name, _)| !block.held[0].contains(name));
        if !open.all(|(_, own)| is_free(own)) {
            return refuse(format!(
                "{} turn into each other on the new axes: fix them all or free them all first",
                block.old.join(", ")
            ));
        }
        let lost = block.old.iter().zip(&old).filter(|(_, own)| limited(own));
        notes.extend(lost.map(|(name, _)| format!("the limits of {name} do not go over")));
        let made = |name: &String| match block.held[1].contains(name) {
            true => State::Fixed,
            false => free.clone(),
        };
        let made: Vec<State> = block.new.iter().map(made).collect();
        let free_ones = |all: &[State]| all.iter().filter(|own| is_free(own)).count();
        if free_ones(&made) < old.iter().filter(|own| is_free(own)).count() {
            notes.push(format!(
                "on the new axes the symmetry holds {}, which move only together: fewer are free",
                block.held[1].join(", ")
            ));
        }
        return Ok(made);
    };
    // Each parameter that is not free is one equation of the new ones: coefficients, a number,
    // then those of the formulas.
    let ties = old
        .iter()
        .filter(|own| matches!(own, State::Tied(_)))
        .count();
    let mut rows = Vec::new();
    let mut texts = Vec::new();
    let sum = |row: &[f64]| -> f64 { row.iter().zip(&block.values).map(|(a, q)| a * q).sum() };
    let value = |i: usize| current.params[&block.old[i]].value;
    for (i, state) in old.iter().enumerate() {
        let (slopes, rest) = match state {
            State::Free { .. } => continue,
            State::Fixed => (vec![0.0; count], None),
            State::Tied(formula) => inner(block, i, formula, current)?,
        };
        let mut row = back[i].clone();
        for (slope, other) in slopes.iter().zip(back) {
            for (v, w) in row.iter_mut().zip(other) {
                *v -= slope * w;
            }
        }
        let mut tail = vec![0.0; 1 + ties];
        tail[0] = sum(&row);
        if let Some(rest) = rest {
            // The formula gives this part of the present sum.
            let inside: f64 = slopes.iter().enumerate().map(|(k, s)| s * value(k)).sum();
            tail[0] -= value(i) - inside;
            tail[1 + texts.len()] = 1.0;
            texts.push(expressions.formula(&block.old[i], &rest)?.to_string());
        }
        row.extend(tail);
        rows.push(row);
    }
    let mut made: Vec<Option<State>> = vec![None; count];
    let mut pivots = Vec::new();
    for r in 0..rows.len() {
        let mut best = None;
        for column in 0..count {
            let size = rows[r][column].abs();
            if size > TINY && best.is_none_or(|b: usize| size >= rows[r][b].abs() - TINY) {
                best = Some(column);
            }
        }
        if let Some(column) = best {
            eliminate(&mut rows, r, column);
            pivots.push((r, column));
        }
    }
    for (r, column) in pivots {
        let row = &rows[r];
        let mut terms = Vec::new();
        for (j, name) in block.new.iter().enumerate() {
            if j != column && row[j].abs() > TINY {
                terms.push((tidy(-row[j]), format!("{{{name}}}")));
            }
        }
        for (factor, text) in row[count + 1..].iter().zip(&texts) {
            if factor.abs() > TINY {
                let bare = text.starts_with('{') && text.find('}') == Some(text.len() - 1);
                let own = match (bare, text.contains('{') || text.parse::<f64>().is_ok()) {
                    (true, _) => text.clone(),
                    (_, true) => format!("({text})"),
                    (_, false) => format!("{{{text}}}"),
                };
                terms.push((tidy(*factor), own));
            }
        }
        made[column] = Some(match terms.is_empty() {
            true => State::Fixed,
            false => State::Tied(Formula::parse(&sum_text(&terms, clean(row[count])))?),
        });
    }
    let mut carried = vec![false; old.len()];
    let made = made.into_iter().enumerate().map(|(j, own)| {
        own.unwrap_or_else(|| {
            let mut sources = (0..old.len()).filter(|&k| forward[j][k].abs() > TINY);
            let (Some(k), None) = (sources.next(), sources.next()) else {
                return free.clone();
            };
            let State::Free { min, max } = old[k] else {
                return free.clone();
            };
            carried[k] = true;
            let factor = forward[j][k];
            let shift = clean(block.values[j] - factor * value(k));
            let moved = |limit: &Option<f64>| limit.map(|v| clean(v * factor + shift));
            let (min, max) = match factor < 0.0 {
                true => (moved(max), moved(min)),
                false => (moved(min), moved(max)),
            };
            State::Free { min, max }
        })
    });
    let made = made.collect();
    let lost = (0..old.len()).filter(|&k| limited(old[k]) && !carried[k]);
    notes.extend(lost.map(|k| format!("the limits of {} do not go over", block.old[k])));
    Ok(made)
}

/// The parameters of one pattern by itself, under the names that they have when shared.
fn alone(experiment: &Experiment, at: usize) -> Result<Params, EngineError> {
    let own = Experiment {
        patterns: vec![experiment.patterns[at].clone()],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    };
    crate::engine::parameters(&own)
}

fn blocks(
    phase: &str,
    turns: &BTreeMap<usize, Turn>,
    next: &Snapshot,
    current: &Snapshot,
) -> Result<Vec<Block>, EngineError> {
    let mut all: Vec<Placed> = Vec::new();
    for &at in turns.keys() {
        let member = &current.experiment.patterns[at];
        let own = member.setup.phases.iter().find(|own| own.name == phase);
        let own = own.expect("it has a turn");
        let before = alone(&current.experiment, at)?;
        let after = alone(&next.experiment, at)?;
        let turned = &next.experiment.patterns[at].setup;
        for part in Part::all(own, &member.setup) {
            let local = |setup: &Setup, params: &Params| -> (Vec<usize>, Vec<String>) {
                let names = part.names(phase, setup).into_iter().enumerate();
                names.filter(|(_, name)| params.contains_key(name)).unzip()
            };
            let (from, old) = local(&member.setup, &before);
            let (to, new) = local(turned, &after);
            let own_name = |name: &String| format!("{}/{name}", member.name);
            let own: Vec<bool> = (old.iter())
                .map(|name| current.params.contains_key(&own_name(name)))
                .collect();
            let linear = match part {
                Part::Term(term) => {
                    let index = member.setup.phases.iter().position(|own| own.name == phase);
                    let index = index.expect("it has a turn");
                    let [old, new] = [&member.setup, turned].map(|setup| &*setup.terms[term]);
                    direction::turned(&turns[&at], index, old, new)?
                }
                Part::Shift(_) => Some(Linear::of(&turns[&at].direct)),
                Part::Spread(_) => Some(Linear::of_tensor(&turns[&at])?),
                _ => None,
            };
            if from.is_empty() && to.is_empty() {
                continue;
            }
            if from.len() != to.len() {
                return refuse(format!(
                    "{} has {} free numbers on the old axes and {} on the new ones",
                    old.first().or(new.first()).map_or("", String::as_str),
                    from.len(),
                    to.len()
                ));
            }
            if own.contains(&true) && own.contains(&false) {
                return refuse(format!(
                    "{} has some of {} for itself and shares the others: share all or none first",
                    member.name,
                    old.join(", ")
                ));
            }
            let global = |name: &String| match own.contains(&true) {
                true => own_name(name),
                false => name.clone(),
            };
            let mut block = Block {
                old: old.iter().map(global).collect(),
                new: new.iter().map(global).collect(),
                values: new.iter().map(|name| after[name].value).collect(),
                linear: None,
                held: Default::default(),
            };
            if all.iter().any(|other| other.block.old == block.old) {
                continue;
            }
            if let Some(lost) = block
                .old
                .iter()
                .find(|own| !current.params.contains_key(*own))
            {
                return refuse(format!("there is no parameter {lost}"));
            }
            block.set(linear, &current.params);
            let places = [from, to].concat();
            all.push(Placed {
                at,
                places,
                part,
                block,
            });
        }
    }
    measure(phase, turns, current, &mut all)?;
    Ok(all.into_iter().map(|own| own.block).collect())
}

/// Moves the parameters to see which numbers follow them, one of every block at a time.
fn measure(
    phase: &str,
    turns: &BTreeMap<usize, Turn>,
    current: &Snapshot,
    all: &mut [Placed],
) -> Result<(), EngineError> {
    let mut start = current.clone();
    // Bodies would hold their atoms where they are.
    for body in std::mem::take(&mut Arc::make_mut(&mut start.experiment).bodies) {
        let own = format!("{}/{}/", body.phase, body.name);
        start.params.retain(|name, _| !name.starts_with(&own));
    }
    for param in start.params.values_mut() {
        param.state = State::Fixed;
    }
    let phases = |snapshot: &Snapshot| -> Result<Vec<Option<Phase>>, EngineError> {
        let own = structures(snapshot).or_else(refuse)?.into_iter();
        Ok(own
            .map(|(_, phases)| phases.into_iter().find(|own| own.name == phase))
            .collect())
    };
    let still = phases(&start)?;
    let most = all.iter().map(|own| own.block.old.len()).max();
    let mut columns: Vec<Vec<Vec<f64>>> = vec![Vec::new(); all.len()];
    for k in 0..most.unwrap_or(0) {
        let mut moved = start.clone();
        for own in all.iter() {
            let Placed {
                places,
                part,
                block,
                ..
            } = own;
            if let Some(name) = block.old.get(k)
                && !matches!(
                    part,
                    Part::Scale(_) | Part::Term(_) | Part::Shift(_) | Part::Spread(_)
                )
            {
                let param = moved.params.get_mut(name).expect("a parameter");
                param.value += part.step(places[k]);
            }
        }
        let moved = phases(&moved)?;
        for (own, columns) in all.iter().zip(&mut columns) {
            let Placed {
                at,
                places,
                part,
                block,
            } = own;
            if k >= block.old.len() {
                continue;
            }
            let numbers = |of: &[Option<Phase>]| part.numbers(of[*at].as_ref()?);
            let (Some(from), Some(to)) = (numbers(&still), numbers(&moved)) else {
                continue;
            };
            let step = part.step(places[k]);
            let change: Vec<f64> = (from.iter().zip(&to))
                .map(|(from, to)| (to - from) / step)
                .collect();
            if let Some(turned) = part.turned(&turns[at], &change) {
                let wanted = &places[block.old.len()..];
                columns.push(wanted.iter().map(|&i| tidy(turned[i])).collect());
            }
        }
    }
    let measured = all.iter_mut().zip(columns);
    for (own, columns) in measured.filter(|(own, _)| own.block.linear.is_none()) {
        let Placed {
            at, part, block, ..
        } = own;
        let count = block.old.len();
        let columns = match part {
            Part::Scale(_) => {
                let factor = turns[at].volume().powi(-2);
                block.values = vec![start.params[&block.old[0]].value * factor];
                vec![vec![factor]]
            }
            _ => columns,
        };
        if columns.len() == count {
            let forward: Vec<Vec<f64>> = (0..count)
                .map(|j| columns.iter().map(|column| column[j]).collect())
                .collect();
            let back = inverted(&forward);
            block.linear = back.map(|back| Linear { forward, back });
        }
    }
    Ok(())
}

impl ChangeAxes {
    fn check(&self, own: &Phase) -> Result<(), EngineError> {
        let all = self.axes.as_flattened().iter().chain(&self.origin);
        if !all.into_iter().all(|v| v.is_finite()) {
            return refuse("the axes and the origin have to be numbers");
        }
        let volume = determinant(&self.axes);
        if volume.abs() < TINY {
            return refuse("the new axes lie in one plane");
        }
        if volume < 0.0 {
            return refuse("the new axes are left-handed: turn one of them round");
        }
        let centrings = crate::engine::centring_vectors(own.space_group());
        for (axis, name) in self.axes.iter().zip(["a", "b", "c"]) {
            let at = |by: Vector| [0, 1, 2].map(|i| axis[i] - by[i]);
            if !is_lattice(*axis) && !centrings.iter().any(|by| is_lattice(at(*by))) {
                return refuse(format!(
                    "the new {name}, {axis:?}, is no vector of the lattice of {}",
                    self.phase
                ));
            }
        }
        if own.modulated.is_some() {
            return refuse(format!(
                "{} is modulated: that is not turned yet",
                self.phase
            ));
        }
        let turn = Turn::new(self, own.cell());
        if own.faults.is_some() && !(turn.stacks(2) == Some(2) && self.axes[2][2] > 0.0) {
            return refuse(format!(
                "{} has layers with faults along its c axis: that has to be the new c as well, and \
                 the new a and b have to lie in the layers",
                self.phase
            ));
        }
        let keeps_a = self.axes[0][0] > 0.0 && self.axes[0][1].abs() < TINY;
        if own.faults.as_ref().is_some_and(|own| own.width.is_some()) && !keeps_a {
            return refuse(format!(
                "the layers of {} have a width along a: its direction has to stay",
                self.phase
            ));
        }
        Ok(())
    }

    pub(crate) fn apply(&self, next: &mut Snapshot, current: &Snapshot) -> Result<(), EngineError> {
        // Of a tied parameter the value is what its formula gives.
        let mut now = current.clone();
        now.params = crate::engine::resolve(&*current.experiment, &current.params)?;
        let present = structures(&now).or_else(refuse)?;
        let is_own = |own: &Body| own.phase == self.phase;
        let has_bodies = current.experiment.bodies.iter().any(is_own);
        let of_all = |members: &[(String, Vec<Phase>)]| -> Vec<Phase> {
            members.iter().flat_map(|own| own.1.clone()).collect()
        };
        let before = of_all(&present);
        // Moments are those of the atom in one cell, and patterns without them share the atoms.
        let magnetic = (present.iter().flat_map(|(_, phases)| phases))
            .any(|own| own.name == self.phase && own.magnetic.is_some());
        let mut turns = BTreeMap::new();
        let mut cells = BTreeMap::new();
        let members = &mut Arc::make_mut(&mut next.experiment).patterns;
        for (at, (member, (_, phases))) in members.iter_mut().zip(present).enumerate() {
            let setup = &mut member.setup;
            let place = setup.phases.iter().position(|own| own.name == self.phase);
            let own = phases.into_iter().find(|own| own.name == self.phase);
            let (Some(place), Some(own)) = (place, own) else {
                continue;
            };
            self.check(&own)?;
            let turn = Turn::new(self, own.cell());
            // A body puts its atoms where they are, not into the cell.
            let keep = magnetic || has_bodies || own.faults.is_some();
            let (new, moved) = turned(&turn, &own, keep)?;
            setup.phases[place] = new;
            let terms = specs(setup)?.into_iter();
            let terms = terms.map(|spec| term(&turn, spec, place)?.build(&setup.phases));
            setup.terms = terms.collect::<Result<_, _>>()?;
            if cells.is_empty() {
                cells = moved;
            }
            turns.insert(at, turn);
        }
        let Some(turn) = turns.values().next() else {
            return refuse(format!("no phase is named {}", self.phase));
        };
        let mut blocks = blocks(&self.phase, &turns, next, &now)?;
        let first = *turns.keys().next().expect("one has the phase");
        let cells_of = [
            alone(&current.experiment, first)?,
            alone(&next.experiment, first)?,
        ];
        let experiment = Arc::make_mut(&mut next.experiment);
        let after: Vec<Phase> = (experiment.patterns.iter())
            .flat_map(|member| member.setup.phases.iter().cloned())
            .collect();
        for body in experiment.bodies.iter_mut().filter(|own| is_own(own)) {
            let (made, own) =
                bodies::turned(turn, body, [&before, &after], &now.params, &cells_of)?;
            *body = made;
            blocks.extend(own);
        }
        let expressions = Expressions::of(&blocks, &now.params);
        self.restraints(turn, &cells, &expressions, next)?;
        let mut notes = Vec::new();
        let mut made = Vec::new();
        for block in &blocks {
            let states = states(block, &expressions, &now, &mut notes)?;
            made.extend((block.new.iter().zip(&block.values)).zip(states));
        }
        for name in blocks.iter().flat_map(|block| &block.old) {
            next.params.remove(name);
        }
        for (name, param) in &mut next.params {
            if let State::Tied(formula) = &param.state {
                param.state = State::Tied(expressions.formula(name, formula)?);
            }
        }
        for ((name, value), state) in made {
            let value = *value;
            next.params.insert(name.clone(), Param { value, state });
        }
        let common = Arc::clone(&next.experiment);
        renew(next, current, &common)?;
        let bodies = common.bodies.iter().filter(|own| is_own(own));
        for body in bodies.filter(|own| bodies::is_at_pole(own, &next.params)) {
            notes.push(format!(
                "theta of the rigid body {} is {:.0}\u{b0} on the new axes, where phi and chi turn \
                 it about the same axis: fix one of them before a fit",
                body.name, body.angles[0]
            ));
        }
        compare(next, current, "on the new axes")?;
        next.notes = notes.into();
        Ok(())
    }

    fn restraints(
        &self,
        turn: &Turn,
        cells: &BTreeMap<String, Vector>,
        expressions: &Expressions,
        next: &mut Snapshot,
    ) -> Result<(), EngineError> {
        let image = |own: &mut Image| -> Result<(), EngineError> {
            let shift = turn.translation(&own.rotation, own.translation);
            own.rotation = turn.rotation(&own.rotation)?;
            let cell = cells.get(&own.label).copied().unwrap_or_default();
            let back = times(&real(&own.rotation), cell);
            own.translation = [0, 1, 2].map(|i| clean(shift[i] - back[i]));
            Ok(())
        };
        for own in &mut Arc::make_mut(&mut next.experiment).restraints {
            match &mut own.quantity {
                Quantity::Distance { phase, atoms } if *phase == self.phase => {
                    atoms.iter_mut().try_for_each(image)?;
                }
                Quantity::Angle { phase, atoms } if *phase == self.phase => {
                    atoms.iter_mut().try_for_each(image)?;
                }
                Quantity::Torsion { phase, atoms } if *phase == self.phase => {
                    atoms.iter_mut().try_for_each(image)?;
                }
                Quantity::Difference { phase, atoms } if *phase == self.phase => {
                    atoms.iter_mut().flatten().try_for_each(image)?;
                }
                Quantity::RealPart { phase, .. } if *phase == self.phase => {
                    return refuse(format!(
                        "{} is of the present waves and origin: take the restraint away first",
                        own.quantity
                    ));
                }
                Quantity::Sum(terms) => {
                    let mut made: Vec<(f64, String)> = Vec::new();
                    for (factor, name) in terms.iter() {
                        if expressions.bent.contains(name) {
                            return refuse(format!(
                                "a restraint has {name}, which is no sum of parameters on the new \
                                 axes: take it away first"
                            ));
                        }
                        let itself = (vec![(1.0, name.clone())], 0.0);
                        let (parts, rest) = expressions.linear.get(name).unwrap_or(&itself);
                        own.target -= factor * rest;
                        for (own, name) in parts {
                            match made.iter_mut().find(|(_, other)| other == name) {
                                Some((sum, _)) => *sum += factor * own,
                                None => made.push((factor * own, name.clone())),
                            }
                        }
                    }
                    made.retain(|(factor, _)| factor.abs() > TINY);
                    *terms = made;
                }
                _ => {}
            }
        }
        Ok(())
    }
}

/// Refuses axes or a symmetry with which the pattern is another one. Without a pattern before there is nothing to
/// compare, as for a phase whose intensities a fit has yet to find.
fn compare(next: &Snapshot, current: &Snapshot, on: &str) -> Result<(), EngineError> {
    let all = |snapshot: &Snapshot| {
        crate::engine::calculate_extracted(&*snapshot.experiment, &snapshot.params, &[])
    };
    let phases = (current.experiment.patterns.iter()).flat_map(|member| &member.setup.phases);
    if phases
        .into_iter()
        .any(|own| own.lebail || own.sites().is_empty())
    {
        return Ok(());
    }
    let Ok(before) = all(current) else {
        return Ok(());
    };
    for ((old, new), member) in before.iter().zip(all(next)?).zip(&next.experiment.patterns) {
        let highest = old
            .calculated
            .iter()
            .fold(0.0, |high: f64, v| high.max(v.abs()));
        let off = old.calculated.iter().zip(&new.calculated);
        let off = off.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        if off > SAME * highest {
            return refuse(format!(
                "{on} the calculated pattern of {} would change by up to {:.3} % of its \
                 highest point: nothing was changed",
                member.name,
                100.0 * off / highest
            ));
        }
    }
    Ok(())
}
