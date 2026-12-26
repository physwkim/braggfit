//! From the structure back to text.

use std::fmt::{self, Display, Formatter};

use crate::model::*;
use crate::read::{
    FLIGHT_OPTICS, IABSCOR, LINE_4, LINE_4_COMMON, LINE_4_PATTERN, LINE_7, LINE_9, LINE_19,
    LINE_19_1, LINE_19_COMMON,
};
use crate::text::Number;

fn line<T: Display>(f: &mut Formatter, items: impl IntoIterator<Item = T>) -> fmt::Result {
    for item in items {
        write!(f, " {item:>9}")?;
    }
    writeln!(f)
}

/// The items that `find` has under `names`, below a comment with the names.
fn row(f: &mut Formatter, names: &[&str], find: impl Fn(&str) -> Option<String>) -> fmt::Result {
    write!(f, "!")?;
    line(f, names)?;
    let items = names.iter().map(|name| find(name).unwrap_or("0".into()));
    line(f, items)
}

fn coded(f: &mut Formatter, values: &[Param]) -> fmt::Result {
    line(f, values.iter().map(|v| v.item.value))?;
    line(f, values.iter().map(|v| v.item.code))
}

fn coded_with(f: &mut Formatter, values: &[Param], last: i32) -> fmt::Result {
    for value in values {
        write!(f, " {:>9}", value.item.value)?;
    }
    writeln!(f, " {last}")?;
    line(f, values.iter().map(|v| v.item.code))
}

fn pairs(values: &[Param]) -> impl Iterator<Item = Number> {
    values.iter().flat_map(|v| [v.item.value, v.item.code])
}

fn string<T: Display>(item: Option<T>) -> Option<String> {
    item.map(|item| item.to_string())
}

impl Display for Pcr {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        writeln!(f, "{}", self.title.item)?;
        let patterns = &self.patterns;
        let common = |name: &str| match name {
            "Nph" => string(Some(self.phases.len())),
            "Nre" => string(Some(self.limits.len())),
            _ => string(self.control.item.get(name)),
        };
        match self.layout {
            Layout::Single => {
                for p in patterns {
                    row(f, LINE_4, |name| p.head(name).or_else(|| common(name)))?;
                    weight_line(f, p)?;
                }
            }
            Layout::Multi => {
                write!(f, "NPATT {}", patterns.len())?;
                for p in patterns {
                    write!(f, " {}", i32::from(p.active.item))?;
                }
                writeln!(f)?;
                let weights: Vec<Number> = patterns
                    .iter()
                    .filter_map(|p| p.weight.map(|w| w.item))
                    .collect();
                if !weights.is_empty() {
                    write!(f, "W_PAT")?;
                    line(f, weights)?;
                }
                row(f, LINE_4_COMMON, common)?;
                for p in patterns {
                    row(f, LINE_4_PATTERN, |name| p.head(name))?;
                }
                for p in patterns {
                    weight_line(f, p)?;
                }
                for p in patterns {
                    line(f, p.data.iter().map(|name| &name.item))?;
                }
            }
        }
        for name in patterns.iter().filter_map(|p| p.resolution.as_ref()) {
            writeln!(f, "{}", name.item)?;
        }

        let common = |name: &str| match name {
            "NLI" if !self.sums.is_empty() => string(Some(self.sums.len())),
            "NLI" if !self.constraints.is_empty() => string(Some(self.constraints.len())),
            _ => string(self.output.item.get(name)),
        };
        if self.layout == Layout::Multi {
            row(f, Output::LABELS, common)?;
        }
        for p in patterns {
            let own = |name: &str| string(p.output.item.get(name));
            match self.layout {
                Layout::Single => row(f, LINE_7, |name| own(name).or_else(|| common(name)))?,
                Layout::Multi => row(f, PatternOutput::LABELS, own)?,
            }
        }
        for name in patterns.iter().filter_map(|p| p.points.as_ref()) {
            writeln!(f, "{}", name.item)?;
        }
        for p in patterns.iter().filter(|p| !p.is_list) {
            let own = |name: &str| string(p.optics.item.get(name));
            let iabscor = (p.flight.map(|flight| flight.iabscor))
                .or_else(|| p.energy.map(|energy| energy.iabscor));
            match iabscor {
                None => row(f, Optics::LABELS, own)?,
                Some(kind) => row(f, FLIGHT_OPTICS, |name| match name {
                    IABSCOR => string(Some(kind.item)),
                    _ => own(name),
                })?,
            }
        }
        for command in &self.commands {
            writeln!(f, "{}", command.item)?;
        }
        let common = |name: &str| match name {
            // The program stops at a dot here.
            "NCY" => Some(format!("{}", self.cycles.item.ncy.get())),
            _ => string(self.cycles.item.get(name)),
        };
        if self.layout == Layout::Multi {
            row(f, Cycles::LABELS, common)?;
        }
        for p in patterns {
            let own = |name: &str| string(p.range.item.get(name));
            match self.layout {
                Layout::Single => row(f, LINE_9, |name| own(name).or_else(|| common(name)))?,
                Layout::Multi if p.is_list => {}
                Layout::Multi => row(f, Range::LABELS, own)?,
            }
        }
        for p in patterns {
            if let Background::Linear(points) | Background::Spline(points) = &p.background {
                for point in points {
                    let Coded { value, code } = point.value.item;
                    line(f, [point.two_theta, value, code])?;
                }
            }
            for region in &p.excluded {
                line(f, region.item)?;
            }
        }
        for entry in patterns.iter().flat_map(|p| &p.scattering) {
            scattering(f, &entry.item)?;
        }
        writeln!(f, "{}", self.refined.item)?;
        for p in patterns.iter().filter(|p| !p.is_list) {
            let (shifts, two_theta) = match (&p.flight, &p.energy) {
                (Some(flight), _) => {
                    let law = flight.law.values();
                    // The program reads no term of 1/d where it reads a second law.
                    let count = law.len() - usize::from(flight.thermal.is_some());
                    (law[..count].to_vec(), Some(flight.two_theta))
                }
                (_, Some(energy)) => (energy.law.values().to_vec(), Some(energy.two_theta)),
                _ => (p.shifts.values().to_vec(), None),
            };
            for value in pairs(&shifts) {
                write!(f, " {value}")?;
            }
            match two_theta {
                None => writeln!(f, " {}", i32::from(p.microabsorption.is_some()))?,
                Some(two_theta) => writeln!(f, " {}", two_theta.item)?,
            }
            if let Some(thermal) = p.flight.and_then(|flight| flight.thermal) {
                coded(f, &thermal.values())?;
            }
            if let Some(values) = p.microabsorption {
                line(f, pairs(&values.values()))?;
            }
            background(f, &p.background)?;
        }
        for phase in &self.phases {
            phase_lines(f, self.layout, phase)?;
        }
        for limit in &self.limits {
            let l = &limit.item;
            writeln!(
                f,
                "{} {} {} {} {} {}",
                l.parameter, l.low, l.high, l.step, l.bound, l.name
            )?;
        }
        for settings in &self.search {
            line(f, &settings.item)?;
        }
        for sum in &self.sums {
            let s = &sum.item;
            write!(f, "{} {} {} {}", s.name, s.terms.len(), s.target, s.sigma)?;
            match s.when {
                Some(Temperature::Above(limit)) => writeln!(f, " T>{limit}")?,
                Some(Temperature::Below(limit)) => writeln!(f, " T<{limit}")?,
                None => writeln!(f)?,
            }
            let terms = s.terms.iter();
            line(
                f,
                terms.map(|(factor, number)| format!("{factor} {number}")),
            )?;
        }
        for constraint in &self.constraints {
            let c = &constraint.item;
            writeln!(f, "{} {}", c.name, c.terms.len() + 1)?;
            write!(f, "{} =", c.number)?;
            let terms = c.terms.iter();
            line(
                f,
                terms.map(|(factor, number)| format!("{factor} {number}")),
            )?;
        }
        for plot in patterns.iter().filter_map(|p| p.plot.as_ref()) {
            line(f, &plot.item)?;
        }
        for plot in &self.plots {
            line(f, &plot.item)?;
        }
        Ok(())
    }
}

fn weight_line(f: &mut Formatter, pattern: &Pattern) -> fmt::Result {
    match &pattern.weights {
        Some(weights) => writeln!(f, "{}", weights.item),
        None => Ok(()),
    }
}

impl Pattern {
    /// Items of line 4.
    fn head(&self, name: &str) -> Option<String> {
        match name {
            "Nba" => string(Some(self.background.nba())),
            "Nex" => string(Some(self.excluded.len())),
            "Nsc" => {
                let count = self.scattering.len() as i32;
                let table = |s: &crate::At<Scattering>| matches!(s.item.form, Form::Table(_));
                let sign = if self.scattering.iter().any(table) {
                    -1
                } else {
                    1
                };
                string(Some(sign * count))
            }
            _ => string(self.control.item.get(name)),
        }
    }
}

impl Background {
    /// `Nba` on line 4.
    #[must_use]
    pub fn nba(&self) -> i32 {
        match self {
            Self::Polynomial(values) if values.len() > 6 => -3,
            Self::Polynomial(_) => 0,
            Self::Cosine(_) => -4,
            Self::Chebyshev(_) => -5,
            Self::Debye { .. } => -1,
            Self::File(_) => 1,
            Self::Filter(_) => -2,
            Self::Linear(points) => points.len() as i32,
            Self::Spline(points) => -(points.len() as i32),
        }
    }
}

fn background(f: &mut Formatter, background: &Background) -> fmt::Result {
    match background {
        Background::Polynomial(values)
        | Background::Cosine(values)
        | Background::Chebyshev(values) => values.chunks(6).try_for_each(|six| coded(f, six)),
        Background::File(values) => coded(f, values),
        Background::Debye {
            polynomial,
            amplitudes,
            distances,
        } => {
            coded(f, polynomial)?;
            coded(f, amplitudes)?;
            coded(f, distances)
        }
        Background::Filter(window) => line(f, &window.item),
        Background::Linear(_) | Background::Spline(_) => Ok(()),
    }
}

fn scattering(f: &mut Formatter, entry: &Scattering) -> fmt::Result {
    let Scattering {
        name,
        dfp,
        dfpp,
        ity,
        form,
    } = entry;
    writeln!(f, "{name} {dfp} {dfpp} {ity}")?;
    match form {
        Form::Tabulated => Ok(()),
        Form::Gaussians(values) => line(f, &values.item),
        Form::Table(points) => {
            for point in points {
                line(f, point.item)?;
            }
            writeln!(f, "-100")
        }
    }
}

fn mode_lines(f: &mut Formatter, modes: &Modes) -> fmt::Result {
    let kinds = [("V", "A", &modes.displacive), ("M", "MA", &modes.magnetic)];
    for (name, _, amplitudes) in kinds {
        if !amplitudes.modes.is_empty() {
            writeln!(f, "{name}_MODES {}", amplitudes.modes.len())?;
        }
        for mode in &amplitudes.modes {
            let Mode {
                number,
                atom,
                representation,
                vector: [x, y, z],
                factor,
            } = &mode.item;
            writeln!(f, "{number} {atom} {representation} {x} {y} {z} {factor}")?;
        }
    }
    for (_, name, amplitudes) in kinds {
        if !amplitudes.values.is_empty() {
            writeln!(f, "{name}_MODES {}", amplitudes.values.len())?;
        }
        if let Some(limit) = amplitudes.limit {
            writeln!(f, "Max_Amplitude {}", limit.item)?;
        }
        for (name, value) in &amplitudes.values {
            writeln!(f, "{name} {} {}", value.item.value, value.item.code)?;
        }
    }
    Ok(())
}

fn phase_lines(f: &mut Formatter, layout: Layout, phase: &Phase) -> fmt::Result {
    writeln!(f, "{}", phase.name.item)?;
    if !phase.commands.is_empty() {
        writeln!(f, "COMMANDS")?;
        for command in &phase.commands {
            writeln!(f, "{}", command.item)?;
        }
        writeln!(f, "END_COMMANDS")?;
    }
    let restraints = phase.control.item.dis;
    let common = |name: &str| match name {
        "Nat" => string(Some(phase.atoms.len())),
        "Dis" => string(Some(restraints)),
        "Furth" => string(Some(phase.user.len())),
        "ATZ" => string(Some(phase.atz)),
        "More" => string(Some(i32::from(phase.extra.is_some()))),
        _ => string(phase.control.item.get(name)),
    };
    let extra = |name: &str| string(phase.extra.and_then(|extra| extra.item.get(name)));
    let own = |c: &Contribution, name: &str| {
        string(c.control.item.get(name)).or_else(|| string(c.orientation.item.get(name)))
    };
    let contributions = || phase.contributions.iter().flatten();
    match layout {
        Layout::Single => {
            for c in contributions() {
                row(f, LINE_19, |name| common(name).or_else(|| own(c, name)))?;
                if phase.extra.is_some() {
                    row(f, LINE_19_1, |name| extra(name).or_else(|| own(c, name)))?;
                }
            }
        }
        Layout::Multi => {
            row(f, LINE_19_COMMON, common)?;
            if phase.extra.is_some() {
                row(f, PhaseExtra::LABELS, extra)?;
            }
            let flags = phase.contributions.iter();
            line(f, flags.map(|c| i32::from(c.is_some())))?;
            for c in contributions() {
                row(f, ContributionControl::LABELS, |name| own(c, name))?;
                row(f, Orientation::LABELS, |name| own(c, name))?;
            }
        }
    }
    for bond in &phase.bonds {
        writeln!(f, "{}", bond.item)?;
    }
    writeln!(f, "{:<20} <--Space group symbol", phase.space_group.item)?;
    if let Some(group) = &phase.group {
        for setting in &group.settings {
            writeln!(f, "{}", setting.item)?;
        }
        let MagneticGroup {
            cen,
            centring,
            reversing,
            operators,
            ..
        } = group;
        if let Some(cen) = cen {
            let counts = [operators.len(), centring.len(), reversing.len()];
            writeln!(f, "{} {} {} {}", counts[0], cen.item, counts[1], counts[2])?;
        }
        for vector in centring.iter().chain(reversing) {
            line(f, vector.item)?;
        }
        for operator in operators {
            writeln!(f, "{}", operator.item)?;
        }
    }
    if let Some(symmetry) = &phase.symmetry {
        let [nsym, cen, laue] = symmetry.header.item;
        let own = match &symmetry.moments {
            None => {
                writeln!(f, "{nsym} {cen} {laue} 0")?;
                &Vec::new()
            }
            Some(MomentSymmetry::Matrices { count, lines }) => {
                writeln!(f, "{nsym} {cen} {laue} {count}")?;
                lines
            }
            Some(MomentSymmetry::Basis {
                ireps,
                imaginary,
                lines,
            }) => {
                let functions = &imaginary.item;
                writeln!(f, "{nsym} {cen} {laue} {ireps} {}", functions.len())?;
                line(f, functions)?;
                lines
            }
        };
        for (index, operator) in symmetry.operators.iter().enumerate() {
            writeln!(f, "{}", operator.item)?;
            for text in own.get(index).into_iter().flatten() {
                writeln!(f, "{}", text.item)?;
            }
        }
    }
    if let Some(superspace) = &phase.superspace {
        let generators: Vec<&str> = (superspace.generators.iter())
            .map(|g| g.item.as_str())
            .collect();
        writeln!(f, "generators {}", generators.join("; "))?;
        writeln!(f, "N_qc {}\nQ_coeff", superspace.harmonics.len())?;
        for harmonic in &superspace.harmonics {
            for count in &harmonic.item {
                write!(f, " {count}")?;
            }
            writeln!(f)?;
        }
        if superspace.kinds.item != "D" {
            let kinds: String = (superspace.kinds.item.chars())
                .flat_map(|c| [' ', c])
                .collect();
            writeln!(f, "NUC_MOD{kinds}")?;
        }
        // The program passes over all lines up to this one.
        writeln!(f, "!Atom  Typ  Max_Qcoeff X Y Z Biso Occ N_type Spc")?;
    }
    if let Some(signs) = &phase.time_reversal {
        writeln!(f, "{}", signs.item)?;
    }
    for atom in &phase.atoms {
        write!(f, "{:<6} {:<6}", atom.label, atom.kind)?;
        let site = atom.site.values();
        if phase.control.item.jbt == 4 {
            rigid_atom(f, atom)?;
            continue;
        }
        if let Some(moment) = &atom.moment {
            let [matrix, wave] = moment.numbers.item;
            if phase.superspace.is_some() {
                superspace_atom(f, atom, moment)?;
                continue;
            }
            write!(f, " {matrix} {wave}")?;
            if matches!(phase.control.item.jbt.abs(), 1 | 5) {
                moment_atom(f, atom, moment)?;
                continue;
            }
        }
        for value in &site {
            write!(f, " {:>9}", value.item.value)?;
        }
        let [first, last, species] = atom.numbers.item;
        let mut n_t = match (&atom.object, &atom.beta) {
            (Some(_), _) => 4,
            (None, Some(_)) => 2,
            (None, None) => 0,
        };
        if let Some(moment) = &atom.moment {
            if atom.density.is_some() {
                n_t = 4 + i32::from(atom.beta.is_some());
            } else if !moment.values.is_empty() {
                n_t += 1;
            }
            writeln!(f, " {n_t} {species}")?;
        } else {
            writeln!(f, " {first} {last} {n_t} {species}")?;
        }
        line(f, site.iter().map(|v| v.item.code))?;
        if let Some(moment) = &atom.moment
            && !moment.values.is_empty()
        {
            coded(f, &moment.values)?;
        }
        if let Some(density) = &atom.density {
            density_lines(f, density)?;
        }
        if let Some(beta) = atom.beta {
            coded(f, &beta.values())?;
        }
        if let Some(object) = &atom.object {
            for values in object.values.chunks(7) {
                coded(f, values)?;
            }
            if let Some(harmonics) = &object.harmonics {
                let name = if harmonics.cubic { "klj" } else { "ylmp" };
                write!(f, "{name} {} ", harmonics.indices.len())?;
                line(f, harmonics.axes.item.iter())?;
                line(f, harmonics.indices.iter().flatten())?;
            }
        }
    }
    if let Some(modes) = &phase.modes {
        mode_lines(f, modes)?;
    }
    for c in contributions() {
        contribution(f, c)?;
    }
    for (name, value) in &phase.user {
        writeln!(f, "{name} {} {}", value.item.value, value.item.code)?;
    }
    for (n, wave) in phase.waves.iter().enumerate() {
        let Some(superspace) = &phase.superspace else {
            coded(f, wave)?;
            continue;
        };
        for value in wave {
            write!(f, " {:>9}", value.item.value)?;
        }
        let (order, limit) = (&superspace.orders[n], &superspace.limits[n]);
        writeln!(f, " {} {}", order.item, limit.item)?;
        line(f, wave.iter().map(|v| v.item.code))?;
    }
    if phase.superspace.is_some() {
        for c in contributions().filter(|c| !c.broadening.is_empty()) {
            coded(f, &c.broadening)?;
        }
    }
    for restraint in phase.restraints.iter().chain(&phase.sizes) {
        writeln!(f, "{}", restraint.item)?;
    }
    Ok(())
}

/// What follows `Mag Vek` of an atom in a purely magnetic phase.
fn moment_atom(f: &mut Formatter, atom: &Atom, moment: &Moment) -> fmt::Result {
    let (real, rest) = moment.values.split_at(3);
    let (rest, phase) = rest.split_at(rest.len() - 1);
    let beta = atom.beta.map(|beta| beta.values()).unwrap_or_default();
    let beta = &beta[..beta.len().min(3)];
    coded(f, &[&atom.site.values(), real].concat())?;
    coded(f, &[rest, beta, phase].concat())
}

/// Lines of `count` values, each after `word` and its number.
fn numbered(f: &mut Formatter, word: &str, values: &[Param], count: usize) -> fmt::Result {
    for (index, own) in values.chunks(count).enumerate() {
        write!(f, "{word}-{}:", index + 1)?;
        coded(f, own)?;
    }
    Ok(())
}

fn modulation(f: &mut Formatter, waves: &Modulation) -> fmt::Result {
    numbered(f, "Dcos-Dsin", &waves.positions, 6)?;
    numbered(f, "Ocos-Osin", &waves.occupancies, 2)?;
    numbered(f, "Bcos-Bsin", &waves.displacements, 2)?;
    numbered(f, "Ucos-Usin", &waves.tensors, 12)?;
    let Some(crenel) = &waves.crenel else {
        return Ok(());
    };
    let Crenel { centre, width, .. } = crenel;
    let [positions, tensors] = [crenel.positions.len() / 3, crenel.tensors.len() / 6];
    let [x40, delta] = [centre, width].map(|p| p.item.value);
    writeln!(f, "Crenel: {x40} {delta} {positions} {tensors}")?;
    writeln!(f, " {} {} 0 0", centre.item.code, width.item.code)?;
    numbered(f, "Leg", &crenel.positions, 3)?;
    numbered(f, "LegU", &crenel.tensors, 6)
}

/// What follows label and kind of an atom in superspace.
fn superspace_atom(f: &mut Formatter, atom: &Atom, moment: &Moment) -> fmt::Result {
    write!(f, " {}", moment.numbers.item[0])?;
    let site = atom.site.values();
    for value in &site {
        write!(f, " {:>9}", value.item.value)?;
    }
    let beta = atom.beta.map(|beta| beta.values()).unwrap_or_default();
    let kind = i32::from(!moment.values.is_empty()) + if beta.is_empty() { 0 } else { 2 };
    writeln!(f, " {kind} 0")?;
    line(f, site.iter().map(|v| v.item.code))?;
    if let Some((mean, waves)) = moment.values.split_at_checked(3) {
        write!(f, "MagM0-Moment:")?;
        coded(f, mean)?;
        for (index, wave) in waves.chunks(6).enumerate() {
            write!(f, "Mcos-Msin-{}:", index + 1)?;
            coded(f, wave)?;
        }
    }
    if let Some(waves) = &atom.modulation {
        modulation(f, waves)?;
    }
    if beta.is_empty() {
        return Ok(());
    }
    write!(f, "Beta_0(i,j):")?;
    coded(f, &beta)
}

/// What follows label and kind of an atom in a phase of rigid bodies.
fn density_lines(f: &mut Formatter, density: &Density) -> fmt::Result {
    for values in density.values.chunks(7) {
        coded(f, values)?;
    }
    if let Some(exponents) = &density.exponents {
        line(f, exponents.item.iter())?;
    }
    match density.frame.as_ref().map(|frame| &frame.item) {
        Some(Axes::Turned(turn)) => line(f, turn.iter()),
        Some(Axes::Atoms { axes, names }) => {
            writeln!(f, "{} {} {}", axes[0], axes[1], names.join(" "))
        }
        None => Ok(()),
    }
}

fn rigid_atom(f: &mut Formatter, atom: &Atom) -> fmt::Result {
    let mut first = atom.site.values();
    let head = atom.rigid.as_ref().and_then(|r| r.head);
    let placement = head.map(|head| head.placement.values()).unwrap_or_default();
    first.extend(placement.iter().take(3));
    for value in &first {
        write!(f, " {:>9}", value.item.value)?;
    }
    if head.is_none() {
        let [a, b, c] = atom.rigid.as_ref().map_or([0; 3], |r| r.to);
        write!(f, " {a} {b} {c}")?;
    }
    writeln!(f, " {}", atom.numbers.item[2])?;
    line(f, first.iter().map(|v| v.item.code))?;
    let Some(rigid) = &atom.rigid else {
        return Ok(());
    };
    let mut second = rigid.own.to_vec();
    second.extend(placement.iter().skip(3));
    for value in &second {
        write!(f, " {:>9}", value.item.value)?;
    }
    if let Some(head) = head {
        let kind = match head.kind {
            Internal::Spherical => 0,
            Internal::Cartesian => 1,
            Internal::Cylindrical => 2,
            Internal::ZMatrix => 3,
        };
        write!(f, " {} {kind}", i32::from(head.degrees))?;
    }
    writeln!(f)?;
    line(f, second.iter().map(|v| v.item.code))
}

fn contribution(f: &mut Formatter, c: &Contribution) -> fmt::Result {
    let mut sample = c.sample.values();
    if let Some(list) = &c.list {
        match &list.domains {
            DomainScales::Shares(scale, shares) => {
                let all = [&[*scale], &shares[..]].concat();
                let mut left = &all[..];
                for count in DomainScales::lines_of_shares(all.len()) {
                    let (here, rest) = left.split_at(count.min(left.len()));
                    coded(f, here)?;
                    left = rest;
                }
            }
            DomainScales::Each(scales) => {
                for (i, some) in scales.chunks(6).enumerate() {
                    match i32::try_from(scales.len()) {
                        Ok(count) if i == 0 && count > 6 => coded_with(f, some, count)?,
                        _ => coded(f, some)?,
                    }
                }
            }
        }
        coded_with(f, &list.extinction.values(), list.model.item)?;
        coded(f, &c.cell.values())?;
        coded(f, &list.half_wavelength)?;
        if let Some(own) = list.simulated.map(|own| own.item) {
            let [up, down] = own.polarizations;
            let has_matrix = i32::from(own.orientation.is_some());
            writeln!(
                f,
                "{} {} {} {up} {down} {has_matrix}",
                own.wavelength, own.kind, own.power
            )?;
            for row in own.orientation.iter().flatten() {
                line(f, row)?;
            }
        }
    } else if let Some(flight) = &c.flight {
        let own = flight.values();
        sample[1] = own[0];
        coded_with(f, &sample, c.strain_model.item)?;
        coded_with(f, &own[1..8], c.size_model.item)?;
        coded(f, &own[8..13])?;
        coded(f, &c.cell.values())?;
        coded(f, &[&[c.shape.pref1, c.shape.pref2], &own[13..19]].concat())?;
        if c.thermal {
            coded(f, &own[21..])?;
        }
    } else {
        coded_with(f, &sample, c.strain_model.item)?;
        coded_with(f, &c.widths.values(), c.size_model.item)?;
        if !c.right.is_empty() {
            coded(f, &c.right)?;
        }
        coded(f, &c.cell.values())?;
        coded(f, &c.shape.values()[..if c.axial { 8 } else { 6 }])?;
    }
    if !c.shifts.is_empty() {
        coded(f, &c.shifts)?;
    }
    if let Some(poles) = &c.poles {
        write!(f, " {}", poles.parts.len())?;
        if let Some(steps) = poles.steps {
            write!(f, " {steps}")?;
        }
        writeln!(f)?;
        for pole in &poles.parts {
            let own = [pole.item.coefficient, pole.item.fraction];
            line(f, pole.item.direction.into_iter().chain(pairs(&own)))?;
        }
    }
    if let Some(flight) = &c.flight {
        line(f, pairs(&flight.values()[19..21]))?;
    }
    if !c.second.is_empty() {
        coded(f, &c.second)?;
    }
    if !c.shape_more.is_empty() {
        line(f, pairs(&c.shape_more))?;
    }
    for block in &c.anisotropic {
        match block {
            Block::Plain(values) => line(f, &values.item)?,
            Block::Coded(values) => coded(f, values)?,
            Block::Shifts(values, model) => coded_with(f, values, model.item)?,
            Block::Pairs(values) => line(f, pairs(values))?,
            Block::Texture(highest, terms) => {
                writeln!(f, " {} {}", highest.item, terms.len())?;
                for term in terms {
                    let [l, n] = term.degree.item;
                    write!(f, " {l} {n}")?;
                    line(f, pairs(&[term.coefficient]))?;
                }
            }
            Block::Special(hkl, own) => {
                for index in &hkl.item {
                    write!(f, " {}", index.get())?;
                }
                line(f, pairs(own))?;
            }
        }
    }
    Ok(())
}
