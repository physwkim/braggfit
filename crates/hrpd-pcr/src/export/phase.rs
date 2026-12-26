use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

use hrpd_engine::{
    EngineError, Lattice, Phase as Known, PoleDensity, TermSpec, TextureAxis, atomic_mass,
};
use phasesmith_crystallography::UnitCell;
use phasesmith_workflows::SiteCoordinateModel;

use super::codes::Codes;
use super::crystallite::{Listed, crystallite, kinds as of_crystallites};
use super::density::{self, Table};
use super::energy::Scale;
use super::group::{Named, named};
use super::magnetic;
use super::pattern::{Plan, Scope, leave_term};
use super::scattering::Kinds;
use super::shape::{limit, shape};
use super::superspace::Space;
use super::{ExportError, Files, Loss, at, constant, flight, list, number};
use crate::convert::{COMPONENTS, DISPLACEMENT, INDICES, TOLERANCE, directions, repeats, tensors};
use crate::model::{
    Atom, Beta, Cell, Contribution, ContributionControl, Orientation, Param, Phase, PhaseControl,
    PhaseExtra, Sample, Shape, Site, Widths,
};
use crate::text::Number;

const AXES: [&str; 3] = ["x", "y", "z"];
const EDGES: [&str; 3] = ["a", "b", "c"];

pub fn upstream(error: impl std::fmt::Display) -> EngineError {
    EngineError::Unsupported(error.to_string())
}

pub fn phases(
    plans: &[Plan],
    kinds: &Kinds,
    codes: &mut Codes,
    stem: &str,
    files: &mut Files,
    table: &mut Table,
) -> Result<(Vec<Phase>, Vec<Settled>), ExportError> {
    let mut names: Vec<&str> = Vec::new();
    for phase in plans.iter().flat_map(|plan| plan.phases) {
        if !names.contains(&phase.name.as_str()) {
            names.push(&phase.name);
        }
    }
    let mut below: Vec<Vec<Option<f64>>> = vec![Vec::new(); plans.len()];
    let mut settled: Vec<Settled> = plans.iter().map(|_| Settled::default()).collect();
    let mut made = Vec::new();
    for name in names {
        let of_name = || plans.iter().flat_map(|plan| plan.phases);
        let has_nuclei = (of_name().filter(|phase| phase.name == name))
            .all(|own| own.lebail || own.magnetic.as_ref().is_none_or(|own| own.nuclear));
        let (own, is_lebail) = (of_name().find(|own| own.name == name))
            .map_or((None, false), |own| (own.magnetic.as_ref(), own.lebail));
        let has_moments = !is_lebail && own.is_some_and(|own| own.nuclear && own.has_moments());
        if has_moments {
            let there = |plan: &&Plan| plan.phases.iter().any(|phase| phase.name == name);
            let there = || plans.iter().filter(there);
            let in_list = |plan: &Plan| plan.list.is_some() && plan.is_neutron;
            let is_ratio =
                |plan: &Plan| plan.list.as_ref().is_some_and(|list| list.field.is_some());
            if there().any(is_ratio) {
                if there().count() > 1 {
                    let reason = "flipping ratios and another pattern of one phase";
                    codes.leave(name, reason, Loss::File);
                }
                let (mut own, _) = phase(name, plans, kinds, codes, &mut below, &mut settled)?;
                for plan in there().take(1) {
                    for known in plan.phases.iter().filter(|own| own.name == name) {
                        density::add(&mut own, (plan, known), kinds, codes, table);
                    }
                }
                made.push(own);
                continue;
            }
            if there().all(in_list) {
                let of_all =
                    magnetic::phase(name, true, plans, kinds, codes, &mut below, &mut settled)?;
                if let Some(of_all) = of_all {
                    let first = of_name().find(|own| own.name == name);
                    first.into_iter().for_each(|own| leave_parts(own, codes));
                    made.push(of_all);
                    continue;
                }
            } else if there().any(in_list) {
                let reason = "nuclei and moments in a list and in another pattern";
                codes.leave(name, reason, Loss::File);
            }
        }
        if has_nuclei {
            let (phase, list) = phase(name, plans, kinds, codes, &mut below, &mut settled)?;
            made.push(phase);
            files.extend(list.map(|text| (format!("{stem}{}.hkl", made.len()), text)));
        }
        let is_lebail = of_name().any(|phase| phase.name == name && phase.lebail);
        if !is_lebail {
            let moments =
                magnetic::phase(name, false, plans, kinds, codes, &mut below, &mut settled)?;
            made.extend(moments);
        }
    }
    for ((settled, below), plan) in settled.iter_mut().zip(&below).zip(plans) {
        settled.asy_lim = limit(below, plan.scope.pattern, codes);
    }
    Ok((made, settled))
}

/// What the phases say of a whole pattern.
#[derive(Default)]
pub struct Settled {
    pub nor: Option<i32>,
    pub asy_lim: Number,
}

fn phase(
    name: &str,
    plans: &[Plan],
    kinds: &Kinds,
    codes: &mut Codes,
    below: &mut [Vec<Option<f64>>],
    settled: &mut [Settled],
) -> Result<(Phase, Option<String>), ExportError> {
    let places: Vec<Option<usize>> = (plans.iter())
        .map(|plan| plan.phases.iter().position(|phase| phase.name == name))
        .collect();
    let mut present = places.iter().zip(plans).filter_map(|(at, plan)| {
        let at = (*at)?;
        Some((plan, &plan.phases[at]))
    });
    let (first_plan, first) = present.next().expect("a name comes from a pattern");
    let is_lebail = first.lebail;
    if present.any(|(_, other)| other.lebail != is_lebail) {
        let reason = "a Le Bail fit in one pattern and a structure in another";
        codes.leave(name, reason, Loss::Curve);
    }
    let space = Space::new(first_plan.scope, first, codes);
    leave_parts(first, codes);
    let list = listed(first, space.as_ref(), codes);
    let of_places = places.iter().zip(plans);
    let mut known = of_places.filter_map(|(at, plan)| Some(&plan.phases[(*at)?]));
    if known.any(|other| other.extraction != first.extraction) {
        let reason = "one list of reflections is that of all patterns";
        codes.leave(format!("the extraction of {name}"), reason, Loss::Curve);
    }

    let group = first.space_group();
    let of_space = space.as_ref().map(|own| Named {
        symbol: own.symbol().into(),
        symmetry: None,
    });
    let Some(known) = of_space.or_else(|| named(group)) else {
        let reason = "no symbol and no list of operators says it";
        codes.leave(format!("space group of {name}"), reason, Loss::File);
        return Err(ExportError::Left(codes.left.clone()));
    };
    let gamma = first.cell()[5];
    let is_rhombohedral = known.symbol.starts_with('R') && (gamma - 120.0).abs() > 1.0e-3;
    let points = match &space {
        Some(space) => space.points(),
        None if is_rhombohedral => 9.0,
        None => 1.0,
    };

    let layer = layer(plans, &places, codes);
    let (mut atoms, atz) = if is_lebail {
        claim_atoms(first_plan, first, codes);
        (Vec::new(), 0.0)
    } else {
        let mut edges = [1.0; 3];
        if let Some((axis, _)) = layer {
            edges[axis] = first.cell()[axis];
        }
        atoms(first_plan, first, edges, kinds, codes)?
    };
    let mut superspace = None;
    let mut waves = Vec::new();
    if let Some(space) = &space {
        let there = || {
            let of_places = plans.iter().zip(&places);
            of_places.filter_map(|(plan, place)| place.map(|_| plan))
        };
        let modulated = first.modulated.iter().flat_map(|own| &own.atoms);
        let has_moments = modulated.into_iter().any(|own| own.moment.is_some());
        let seeing = there().find(|plan| plan.is_neutron);
        if has_moments && seeing.is_some() && there().any(|plan| !plan.is_neutron) {
            let reason = "moments and a pattern of X-rays of one phase";
            codes.leave(name, reason, Loss::File);
        }
        space.dress(seeing.unwrap_or(first_plan), &mut atoms, kinds, codes)?;
        let limits = there().map(|plan| largest_s(plan, codes));
        superspace = Some(space.header(limits.fold(0.0, f64::max)));
        waves.extend(space.waves(codes));
    }
    let mut commands = Vec::new();
    if let Some((axis, count)) = layer {
        commands.push(at(format!("LAYER_{} {count}", ["A", "B", "C"][axis])));
        let edge = first_plan
            .scope
            .name(codes, &format!("{name}/{}", EDGES[axis]));
        if codes.is_active(&edge) {
            let reason = "the atoms of a layer keep their distances in the program and grow with \
                          the cell here";
            codes.leave(&edge, reason, Loss::Refinement);
        }
    }
    let mut contributions = Vec::new();
    let mut has_more = false;
    let (strain, by_class) = of_crystallites(plans, &places);
    for (i, (plan, place)) in plans.iter().zip(&places).enumerate() {
        let Some(place) = *place else {
            contributions.push(None);
            continue;
        };
        for term in &plan.terms {
            if let TermSpec::SmallestSpacing { phase, d } = term
                && *phase == place
            {
                commands.push(at(format!("DLIM {} {d:?}", i + 1)));
            }
        }
        let (mut own, limit) = contribution(plan, place, points, codes, &mut settled[i])?;
        if plan.list.is_none() {
            crystallite(
                plan,
                (place, Listed::Families),
                (strain, by_class),
                &mut own,
                codes,
            );
            own.control.item.irf = list.as_ref().map_or(0, |(irf, _)| *irf);
        }
        has_more |= asks_for_more(&own);
        below[i].push(limit);
        contributions.push(Some(own));
    }
    if let Some(space) = &space {
        space.widths(plans, &mut contributions, codes);
    }
    let is_alone = plans.len() == 1;
    let domains = domains(plans, &places, name, codes);
    // Without it the program makes no list of the satellites of its own.
    let jvi = if is_lebail && space.is_some() { 13 } else { 0 };
    let made = Phase {
        name: at(name.into()),
        commands,
        control: at(PhaseControl {
            jbt: match space {
                _ if is_lebail => 2,
                Some(_) => 7,
                None => 0,
            },
            str: strain,
            isy: if space.is_some() {
                2
            } else {
                -i32::from(known.symmetry.is_some())
            },
            nvk: if space.is_some() {
                waves.len() as i32
            } else {
                0
            },
            ..PhaseControl::default()
        }),
        atz: number(atz),
        extra: (by_class != 0 || domains != 0 || jvi != 0 || is_alone && has_more).then(|| {
            at(PhaseExtra {
                jvi,
                sol: by_class,
                domains,
                ..PhaseExtra::default()
            })
        }),
        contributions,
        bonds: Vec::new(),
        space_group: at(known.symbol),
        symmetry: known.symmetry,
        group: None,
        time_reversal: None,
        superspace,
        atoms,
        modes: None,
        user: Vec::new(),
        waves,
        restraints: Vec::new(),
        sizes: Vec::new(),
    };
    Ok((made, list.map(|(_, text)| text)))
}

/// Whether a pattern is one of times or energies.
fn is_over(plan: &Plan) -> bool {
    plan.flight.is_some() || plan.energies.is_some()
}

/// Of sin θ/λ in a pattern, a little more than there is.
fn largest_s(plan: &Plan, codes: &Codes) -> f64 {
    let wavelengths = plan.setup.lines.iter().map(|line| line.wavelength);
    let shortest = wavelengths.fold(f64::INFINITY, f64::min);
    let times = &plan.setup.data.two_theta;
    let s = if plan.flight.is_some() {
        let first = times.iter().copied().fold(f64::INFINITY, f64::min);
        0.6 * codes.value(&plan.scope.name(codes, "pattern/difC")) / first
    } else if let Some(Scale { c, .. }) = plan.energies {
        0.6 * times.iter().copied().fold(0.0, f64::max) / c
    } else {
        1.0 / shortest
    };
    (s * 1.0e4).ceil() / 1.0e4
}

fn leave_parts(phase: &Known, codes: &mut Codes) {
    let name = &phase.name;
    let parts = [
        (
            "the magnetic structure",
            phase.magnetic.is_some() && phase.lebail,
        ),
        ("the stacking faults", phase.faults.is_some()),
        ("the shells of the atoms", !phase.shells.is_empty()),
        ("the listed intensities", phase.intensities.is_some()),
        ("the size of the particles", phase.particle_um.is_some()),
    ];
    for (what, _) in parts.iter().filter(|(_, is_there)| *is_there) {
        let what = format!("{what} of {name}");
        codes.leave(what, "not written by this version", Loss::Curve);
    }
}

/// Whether the line of a phase after `More` has something of a pattern.
pub fn asks_for_more(own: &Contribution) -> bool {
    let control = &own.control.item;
    control.ph_shift != 0 || control.nsp_ref != 0 || own.orientation.item.rmu_a.get() != 0.0
}

/// `N_Domains`, which a phase has once for all lists.
pub fn domains(plans: &[Plan], places: &[Option<usize>], name: &str, codes: &mut Codes) -> i32 {
    let of = plans.iter().zip(places);
    let mut all = of.filter_map(|(plan, place)| Some(plan.list.as_ref()?.domains((*place)?)));
    let first = all.next().unwrap_or(0);
    if all.any(|other| other != first) {
        let reason = "a phase has one number of domains for all lists";
        codes.leave(format!("the domains of {name}"), reason, Loss::File);
    }
    first
}

/// `Irf` and the file of the reflections of a Le Bail fit.
fn listed(phase: &Known, space: Option<&Space>, codes: &mut Codes) -> Option<(i32, String)> {
    let own = &phase.extraction;
    let what = format!("the extraction of {}", phase.name);
    if own.region.is_some() || own.only.is_some() || !own.held.is_empty() {
        codes.leave(&what, "intensities that are held", Loss::Curve);
    }
    let areas: Vec<Option<f64>> = (own.listed.iter())
        .map(|hkl| own.start.iter().find(|of| of.hkl == *hkl).map(|of| of.area))
        .collect();
    let has_areas = !areas.is_empty() && areas.iter().all(Option::is_some);
    if own.overlap.is_some() || !own.start.is_empty() && !has_areas {
        let reason = "the program divides overlapped peaks its own way";
        codes.leave(&what, reason, Loss::Refinement);
    }
    if own.listed.is_empty() {
        return None;
    }
    if let Some(space) = space {
        return Some((2, space.listed(&own.listed, &areas, (&what, codes))));
    }
    let rotations = phase.space_group().rotations();
    let mut text = format!("Reflections of {}\n   h   k   l  mult\n", phase.name);
    for (hkl, area) in own.listed.iter().zip(areas) {
        let area = area.filter(|_| has_areas);
        let area = area.map_or_else(String::new, |area| format!(" {area:?}"));
        let [h, k, l] = hkl.map(|v| v.round() as i32);
        let mut family = BTreeSet::new();
        for by in rotations.iter().map(|r| r.map(|row| row.map(i32::from))) {
            let turned = [0, 1, 2].map(|j| h * by[0][j] + k * by[1][j] + l * by[2][j]);
            family.extend([turned, turned.map(|v| -v)]);
        }
        text += &format!("{h:4}{k:4}{l:4}{:6}{area}\n", family.len());
    }
    Some((if has_areas { 2 } else { 1 }, text))
}

pub fn contribution(
    plan: &Plan,
    place: usize,
    points: f64,
    codes: &mut Codes,
    settled: &mut Settled,
) -> Result<(Contribution, Option<f64>), ExportError> {
    let phase = &plan.phases[place];
    let scope = plan.scope;
    let own = |codes: &Codes, name: &str| scope.name(codes, &format!("{}/{name}", phase.name));
    let mut made = Contribution {
        control: at(ContributionControl {
            jtyp: i32::from(plan.is_neutron),
            ..ContributionControl::default()
        }),
        orientation: at(Orientation {
            pr3: number(1.0),
            ..Orientation::default()
        }),
        sample: Sample::default(),
        strain_model: at(0),
        widths: Widths::default(),
        size_model: at(0),
        broadening: Vec::new(),
        right: Vec::new(),
        cell: cell(plan, phase, codes)?,
        shape: Shape::default(),
        shifts: Vec::new(),
        poles: None,
        flight: None,
        axial: false,
        thermal: false,
        second: Vec::new(),
        shape_more: Vec::new(),
        anisotropic: Vec::new(),
        list: None,
    };
    if let Some(listing) = &plan.list {
        made.control.item.irf = match (plan.phases.len() > 1, listing.has_partial) {
            (true, _) => 0,
            (false, true) if listing.field.is_none() => -4,
            _ => 4,
        };
        made.shape.pref1 = constant(1.0);
        // 0 stands for 1.
        let weight = listing.weight(place);
        made.orientation.item.rmu_a = number(if weight == 1.0 { 0.0 } else { weight });
        let gain = match listing.field {
            Some(_) => plan.factor * points / repeats(phase.space_group()).powi(2),
            None => plan.factor * points,
        };
        made.list = Some(list::scale(plan, listing, place, gain, codes));
        return Ok((made, None));
    }
    let below = match &plan.flight {
        None => shape(plan, place, &mut made, codes),
        Some(bank) => {
            flight::profile(bank, plan, (phase, points), &mut made, codes);
            None
        }
    };
    let is_none = constant(1.0);
    made.shape.pref1 = is_none;
    let mut textured = 1.0;
    let mut shifts: Vec<Param> = Vec::new();
    for term in &plan.terms {
        match term {
            TermSpec::PhaseZero { phase } if *phase == place && is_over(plan) => {
                let zero = own(codes, "zero");
                if codes.is_active(&zero) {
                    let reason = "it moves no line over times and energies in the program";
                    codes.leave(&zero, reason, Loss::Curve);
                }
                codes.claim(&zero);
            }
            TermSpec::PhaseZero { phase } if *phase == place => {
                shifts.resize(3, Param::default());
                shifts[0] = codes.scaled(&own(codes, "zero"), 1.0);
            }
            TermSpec::PhaseShift { phase, cos_2theta } if *phase == place => {
                shifts.resize(3, Param::default());
                let across = if *cos_2theta {
                    "shift_cos_2theta"
                } else {
                    "shift_cos_theta"
                };
                shifts[1] = codes.scaled(&own(codes, across), 1.0);
                shifts[2] = codes.scaled(&own(codes, "shift_sin_2theta"), 1.0);
            }
            TermSpec::OverallDisplacement { phase, .. } if *phase == place => {
                made.sample.bov = codes.scaled(&own(codes, "b_overall"), 1.0);
            }
            TermSpec::March {
                phase,
                direction,
                axis: TextureAxis::ScatteringVector,
                ..
            } if *phase == place => {
                orient(&mut made, *direction);
                made.shape.pref1 = codes.scaled(&own(codes, "march"), 1.0);
                settle(settled, 1, scope.pattern, codes);
            }
            TermSpec::TextureMixture {
                phase,
                axis: TextureAxis::ScatteringVector,
                density,
                parts,
                rest: None,
            } if *phase == place && parts.len() == 1 => {
                orient(&mut made, parts[0].poles.direction);
                let [pole, share] = ["pole1", "pole_share1"].map(|name| own(codes, name));
                made.shape.pref1 = codes.scaled(&pole, 1.0);
                let s = codes.value(&share);
                match density {
                    PoleDensity::March => {
                        made.shape.pref2 = codes.linear(1.0 - s, &[(share, -1.0)]);
                        settle(settled, 1, scope.pattern, codes);
                    }
                    PoleDensity::Exponential => {
                        let strength = codes.value(&pole);
                        if strength <= 1.0 && codes.is_fixed(&pole) {
                            let reason = "the program takes a strength up to 1 for none";
                            codes.leave(&pole, reason, Loss::Program);
                        }
                        let mean = PoleDensity::exponential_mean(strength)[0];
                        let whole = s + mean * (1.0 - s);
                        let rest = mean * (1.0 - s) / whole;
                        textured = rest + (1.0 - rest) * mean;
                        let gain = -mean / (whole * whole);
                        made.shape.pref2 = codes.linear(rest, &[(share, gain)]);
                        settle(settled, 0, scope.pattern, codes);
                    }
                }
            }
            TermSpec::March { phase, .. } | TermSpec::TextureMixture { phase, .. }
                if *phase == place =>
            {
                leave_term(codes, scope, plan.setup, term, "the texture");
            }
            _ => {}
        }
    }
    if !shifts.is_empty() {
        made.control.item.ph_shift = 1;
        made.shifts = shifts;
    }
    let scale = own(codes, "scale");
    made.sample.scale = if codes.has(&scale) {
        codes.scaled(&scale, 1.0 / (plan.factor * points * textured))
    } else {
        constant(1.0)
    };
    Ok((made, below))
}

fn orient(made: &mut Contribution, direction: [i32; 3]) {
    let [pr1, pr2, pr3] = direction.map(|i| number(f64::from(i)));
    let orientation = &mut made.orientation.item;
    (orientation.pr1, orientation.pr2, orientation.pr3) = (pr1, pr2, pr3);
}

fn settle(settled: &mut Settled, nor: i32, pattern: &str, codes: &mut Codes) {
    if *settled.nor.get_or_insert(nor) != nor {
        let reason = "its phases have different laws, and a pattern has one";
        codes.leave(format!("texture of {pattern}"), reason, Loss::Curve);
    }
}

fn unit_cell([a, b, c, alpha, beta, gamma]: [f64; 6]) -> UnitCell {
    UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    }
}

fn cell(plan: &Plan, phase: &Known, codes: &mut Codes) -> Result<Cell, ExportError> {
    let cell = phase.cell();
    let lattice = Lattice::new(phase.space_group().clone(), unit_cell(cell))?;
    let values = lattice.values_from_cell(unit_cell(cell))?;
    let jacobian = lattice.cell_jacobian(&values)?;
    let mut names = Vec::new();
    for name in lattice.parameter_names() {
        let name = name.trim_end_matches("_angstrom").trim_end_matches("_deg");
        names.push(plan.scope.name(codes, &format!("{}/{name}", phase.name)));
    }
    let mut row = |i: usize| {
        let terms = names.iter().cloned().enumerate();
        let terms: Vec<(String, f64)> = terms
            .map(|(j, name)| (name, jacobian[i * names.len() + j]))
            .collect();
        codes.linear(cell[i], &terms)
    };
    Ok(Cell {
        a: row(0),
        b: row(1),
        c: row(2),
        alpha: row(3),
        beta: row(4),
        gamma: row(5),
    })
}

/// The parameters an atom may have.
pub fn site_names(
    scope: Scope,
    phase: &Known,
    label: &str,
    codes: &Codes,
) -> std::vec::IntoIter<String> {
    let label = label.replace('/', "_");
    let own = ["x", "y", "z", "occ", "uiso"].into_iter().chain(COMPONENTS);
    let own = own.map(|own| scope.name(codes, &format!("{}/{label}/{own}", phase.name)));
    own.collect::<Vec<_>>().into_iter()
}

fn claim_atoms(plan: &Plan, phase: &Known, codes: &mut Codes) {
    for site in phase.sites() {
        for name in site_names(plan.scope, phase, &site.label, codes) {
            codes.claim(&name);
        }
    }
    if !phase.sites().is_empty() {
        let what = format!("the atoms of {}", phase.name);
        let reason = "a phase of a Le Bail fit has none in the program";
        codes.leave(what, reason, Loss::Refinement);
    }
}

fn atoms(
    plan: &Plan,
    phase: &Known,
    // What a coordinate of 1 is in the file.
    edges: [f64; 3],
    kinds: &Kinds,
    codes: &mut Codes,
) -> Result<(Vec<Atom>, f64), ExportError> {
    let group = phase.space_group();
    let order = group.operations().len() as f64;
    let reciprocal = reciprocal(phase.cell());
    let labels = labels(phase);
    let mut made = Vec::new();
    let mut mass = 0.0;
    for site in phase.sites() {
        let prefix = format!("{}/{}", phase.name, site.label.replace('/', "_"));
        let own = |codes: &Codes, name: &str| plan.scope.name(codes, &format!("{prefix}/{name}"));
        let model = SiteCoordinateModel::new(group, site.xyz, TOLERANCE).map_err(upstream)?;
        let free = directions::<3>(model.basis());
        let [x, y, z] = [0, 1, 2].map(|i| {
            let terms: Vec<(String, f64)> = (free.iter())
                .map(|(axis, direction)| (own(codes, AXES[*axis]), edges[i] * direction[i]))
                .collect();
            codes.linear(edges[i] * site.xyz[i], &terms)
        });
        let orbit = group
            .expand_sites(&[site.xyz], TOLERANCE)
            .map_err(upstream)?;
        let share = orbit.fractional_xyz.len() as f64 / order;
        let occ = own(codes, "occ");
        let occ = codes.linear(site.occupancy * share, &[(occ, share)]);
        mass += atomic_mass(&site.element).unwrap_or(0.0)
            * site.occupancy
            * orbit.fractional_xyz.len() as f64;
        let mut biso = Param::default();
        let mut beta = None;
        if let Some(tensor) = site.u_aniso {
            // β = 2π² a*ᵢ a*ⱼ Uᵢⱼ
            let unit = INDICES.map(|(i, j)| 2.0 * PI * PI * reciprocal[i] * reciprocal[j]);
            let free = tensors(group, site.xyz);
            let mut value = |k: usize| {
                let terms: Vec<(String, f64)> = (free.iter())
                    .map(|(pivot, direction)| {
                        let name = own(codes, COMPONENTS[*pivot]);
                        (name, unit[*pivot] * direction[k])
                    })
                    .collect();
                codes.linear(unit[k] * tensor[k], &terms)
            };
            beta = Some(Beta {
                b11: value(0),
                b22: value(1),
                b33: value(2),
                b12: value(5),
                b13: value(4),
                b23: value(3),
            });
        } else {
            biso = codes.scaled(&own(codes, "uiso"), 1.0 / DISPLACEMENT);
        }
        made.push(Atom {
            label: labels[&site.label].clone(),
            kind: kinds.name(&phase.name, &site.label).into(),
            site: Site { x, y, z, biso, occ },
            numbers: at([0; 3]),
            beta,
            object: None,
            density: None,
            rigid: None,
            moment: None,
            modulation: None,
        });
    }
    Ok((made, mass))
}

/// The axis across the layer that the phase is in every pattern, and the spacings in the cell.
fn layer(plans: &[Plan], places: &[Option<usize>], codes: &mut Codes) -> Option<(usize, u32)> {
    let there: Vec<_> = (plans.iter().zip(places))
        .filter_map(|(plan, place)| Some((plan, (*place)?)))
        .collect();
    let of = |plan: &Plan, place: usize| {
        (plan.terms.iter()).position(
            |term| matches!(term, TermSpec::Turbostratic { phase, .. } if *phase == place),
        )
    };
    let read = |&(plan, place): &(&Plan, usize)| {
        let TermSpec::Turbostratic {
            stacking,
            layers,
            broadening,
            ..
        } = &plan.terms[of(plan, place)?]
        else {
            return None;
        };
        let phase = &plan.phases[place];
        let steps = if plan.flight.is_some() { 1.0 } else { 2.0 };
        let is_plain = !phase.lebail && phase.magnetic.is_none() && phase.modulated.is_none();
        (is_plain && *broadening == steps).then_some((*stacking as usize, *layers))
    };
    let mut known = there.iter().map(read);
    let first = known.next()?;
    if first.is_some() && known.all(|other| other == first) {
        return first;
    }
    for (plan, place) in there {
        if let Some(i) = of(plan, place) {
            let what = "turbostratic layers";
            leave_term(codes, plan.scope, plan.setup, &plan.terms[i], what);
        }
    }
    None
}

/// Of at most six characters, each once.
fn labels(phase: &Known) -> BTreeMap<String, String> {
    const LONGEST: usize = 6;
    let mut taken: Vec<String> = Vec::new();
    let mut made = BTreeMap::new();
    for site in phase.sites() {
        let plain: String = site.label.split_whitespace().collect();
        let mut label: String = plain.chars().take(LONGEST).collect();
        let mut n = 1;
        while taken.contains(&label) {
            n += 1;
            let ending = n.to_string();
            let start = site.element.chars().chain(['_']);
            label = start.take(LONGEST - ending.len()).collect::<String>() + &ending;
        }
        taken.push(label.clone());
        made.insert(site.label, label);
    }
    made
}

pub fn reciprocal([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [f64; 3] {
    let [ca, cb, cg] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
    let [sa, sb, sg] = [alpha, beta, gamma].map(|angle| angle.to_radians().sin());
    let volume = (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).sqrt();
    [sa / (a * volume), sb / (b * volume), sg / (c * volume)]
}
