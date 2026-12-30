//! Parts of the model as JSON, and the commands that put changed ones in their place.

use crate::engine::{
    Body, Debye, Found, Held, Line, ListKind, Member, Overlap, PeakShape, Quantity, State,
    Symmetric, TermSpec, Tie, Tls, Weighting,
};
use crate::mcp::view::{self, Axis, Centre, Form, Gathered};
use crate::project::{Command, Snapshot};
use serde_json::{Value, json};

use crate::gui::cells;

pub type Commands = Result<Vec<Command>, String>;

pub fn corrections(member: &Member) -> Vec<Value> {
    let terms = member.setup.terms.iter().filter_map(|term| term.spec());
    terms.map(|spec| view::brief(&spec)).collect()
}

pub fn set_corrections(member: &Member, asked: Vec<Value>) -> Commands {
    let loaded = member.setup.terms.iter().filter_map(|term| term.spec());
    Ok(vec![Command::SetTerms {
        pattern: member.name.clone(),
        terms: view::terms(asked, loaded.collect())?,
    }])
}

#[derive(Clone, Debug, PartialEq)]
pub struct Background {
    pub terms: usize,
    pub parts: Vec<Value>,
    pub filter: Option<usize>,
    pub least: Option<f64>,
}

pub fn background(member: &Member) -> Background {
    let parts = member.setup.background_parts.iter();
    let parts = parts.filter_map(|part| part.spec());
    Background {
        terms: member.setup.background_terms,
        parts: parts.map(|spec| view::brief(&spec)).collect(),
        filter: member.setup.background_filter,
        least: member.setup.background_least,
    }
}

pub fn set_background(member: &Member, asked: Background) -> Commands {
    let loaded = member.setup.background_parts.iter();
    let loaded = loaded.filter_map(|part| part.spec());
    Ok(vec![Command::SetBackground {
        pattern: member.name.clone(),
        terms: asked.terms,
        parts: view::parts(asked.parts, loaded.collect())?,
        filter: asked.filter,
        least: asked.least,
    }])
}

/// `null` is the default of a pattern, or the shape of the pattern for a phase.
pub fn set_shape(member: &Member, phase: Option<&str>, shape: Value) -> Commands {
    let shape: Option<PeakShape> =
        serde_json::from_value(shape).map_err(|error| error.to_string())?;
    Ok(vec![Command::SetShape {
        pattern: member.name.clone(),
        phase: phase.map(str::to_owned),
        shape,
    }])
}

/// `example` with the numbers of its instrument taken from the widths that the pattern has now,
/// which a standard was refined with. None where the present shape is no instrument to `example`.
pub fn with_present_instrument(
    example: &Value,
    snapshot: &Snapshot,
    member: &Member,
) -> Option<Value> {
    let axis = Axis::of(&member.setup);
    let widths = width_names(snapshot, member);
    let value = |name: &String| snapshot.params.get(name).map_or(0.0, |param| param.value);
    let all: Vec<f64> = widths.iter().map(value).collect();
    let &[u, v, w, ..] = all.as_slice() else {
        return None;
    };
    let instrument = match (&member.setup.shape, example["name"].as_str()?) {
        (
            None | Some(PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, None)),
            "split_pseudo_voigt",
        ) => own_names(axis)
            .iter()
            .zip(&all)
            .map(|(name, value)| ((*name).to_owned(), json!(value)))
            .collect(),
        (Some(PeakShape::Split(split)), "thompson_cox_hastings") => {
            let side = |[u, v, w]: [f64; 3], [eta, slope]: [f64; 2]| json!({ "U": u, "V": v, "W": w, "eta": eta, "eta_slope": slope });
            let [more_u, more_v, more_w] = split.wider;
            json!({
                "left": side([u, v, w], split.eta),
                "right": side([u + more_u, v + more_v, w + more_w], split.eta_right),
            })
        }
        _ => return None,
    };
    let mut example = example.clone();
    *example.get_mut("instrument")? = instrument;
    Some(example)
}

/// The Gaussian ones first, from the highest power down.
fn own_names(axis: Axis) -> &'static [&'static str] {
    match axis {
        Axis::Angle => &["U", "V", "W", "X", "Y"],
        Axis::Time => &[
            "sigma2",
            "sigma1",
            "sigma0",
            "sigma_over_d2",
            "sigma_times_d",
            "gamma0",
            "gamma1",
            "gamma2",
        ],
        Axis::Energy => &["sigma2", "sigma1", "sigma0", "gamma0", "gamma1"],
        Axis::Number | Axis::Distance => &[],
    }
}

fn width_names(snapshot: &Snapshot, member: &Member) -> Vec<String> {
    let owner = match snapshot.experiment.patterns.len() {
        1 => "pattern",
        _ => &member.name,
    };
    let names = own_names(Axis::of(&member.setup)).iter();
    names.map(|name| format!("{owner}/{name}")).collect()
}

/// What of the widths is left to the sample once an instrument has them: a tenth of the Gaussian
/// width to begin with. Tied ones follow what they are tied to.
pub fn narrow_sample(snapshot: &Snapshot, member: &Member) -> Vec<Command> {
    // Over times the Gaussian width goes with d.
    let kept = match Axis::of(&member.setup) {
        Axis::Time => 1,
        _ => 2,
    };
    let names = width_names(snapshot, member).into_iter().enumerate();
    let sets = names.filter_map(|(index, name)| {
        let param = snapshot.params.get(&name)?;
        let value = if index == kept {
            0.01 * param.value
        } else {
            0.0
        };
        (!matches!(param.state, State::Tied(_))).then_some(Command::Set { name, value })
    });
    sets.collect()
}

/// `next` in the place of `now`, with the numbers of `now` if only an asymmetry, an axial divergence
/// or an instrument comes or goes.
pub fn shape_after(now: &Value, next: &Value) -> Value {
    let mut after = next.clone();
    if now["name"] != next["name"] {
        return after;
    }
    let fields = after.as_object_mut().into_iter().flatten();
    for (name, value) in fields.filter(|(name, _)| !matches!(&***name, "axial" | "instrument")) {
        if let Some(own) = now.get(name).filter(|own| !own.is_null()) {
            *value = own.clone();
        }
    }
    after
}

pub fn shape_name(shape: &Value) -> String {
    let name = shape["name"].as_str().unwrap_or_default().replace('_', " ");
    let asymmetric = shape.get("asymmetry").is_some_and(|own| !own.is_null());
    let folded = shape.get("instrument").is_some_and(|own| !own.is_null());
    let more = [
        (asymmetric, ", asymmetric"),
        (shape["axial"] == true, ", axial"),
        (shape["axial"].is_array(), ", axial of its own"),
        (folded, ", with an instrument"),
    ];
    let more = more
        .into_iter()
        .filter_map(|(has, word)| has.then_some(word));
    std::iter::once(name.as_str()).chain(more).collect()
}

/// `text` is S/L and H/L, or nothing for no axial divergence.
pub fn set_axial(member: &Member, text: &str) -> Commands {
    let parts = text
        .split([' ', ','])
        .filter(|part| !part.is_empty())
        .map(cells::parse_value);
    let axial = match parts.collect::<Result<Vec<_>, _>>()?[..] {
        [] => None,
        [s, h] => Some([s, h]),
        _ => return Err(format!("“{text}” is not S/L and H/L, such as 0.01 0.012")),
    };
    Ok(vec![Command::SetAxial {
        pattern: member.name.clone(),
        axial,
    }])
}

/// The sizes (µm) by phase, as [`set_particles`] reads them.
pub fn particles(member: &Member) -> String {
    let sizes = member.setup.phases.iter().filter_map(|phase| {
        let size = cells::number(phase.particle_um?);
        Some(format!("{}: {size}", phase.name))
    });
    sizes.collect::<Vec<_>>().join(", ")
}

pub fn set_particles(member: &Member, text: &str) -> Commands {
    let form = || format!("“{text}” is not of the form g: 28, k: 5");
    let one = |part: &str| {
        let (phase, size) = part.rsplit_once(':').ok_or_else(form)?;
        let size = cells::parse_value(size.trim()).map_err(|_| form())?;
        Ok((phase.trim().to_owned(), size))
    };
    let parts = text.split(',').filter(|_| !text.trim().is_empty());
    Ok(vec![Command::SetParticles {
        pattern: member.name.clone(),
        particle_um: parts.map(one).collect::<Result<_, String>>()?,
    }])
}

/// Two numbers with a word between them, or none.
pub fn pair_of(text: &str, example: &str) -> Result<Option<[f64; 2]>, String> {
    let form = || format!("“{text}” is not of the form {example}");
    let mut words = text.split_whitespace();
    let Some(first) = words.next() else {
        return Ok(None);
    };
    match (words.next(), words.next(), words.next()) {
        (Some("to" | "and"), Some(second), None) => {
            let number = |word: &str| cells::parse_value(word).map_err(|_| form());
            Ok(Some([number(first)?, number(second)?]))
        }
        _ => Err(form()),
    }
}

/// Such as 0.3 and 1.4, or 0.3 weight 1.
pub fn overlap_of(text: &str) -> Result<Option<Overlap>, String> {
    let form = "0.3 and 1.4 or 0.3 weight 1";
    let of = |text: &str| pair_of(text, form).map_err(|_| format!("“{text}” is not {form}"));
    let (pair, tie): (_, fn(f64) -> Tie) = match text.split_once(" weight ") {
        Some((within, weight)) => (of(&format!("{within} and {weight}"))?, Tie::Weight),
        None => (of(text)?, Tie::Spread),
    };
    Ok(pair.map(|[within, value]| Overlap {
        within,
        tie: tie(value),
    }))
}

/// Such as 1 0 0: 25.5; 1 1 0: 3.
pub fn held(all: &[Held]) -> String {
    let one = |Held {
                   hkl: [h, k, l],
                   area,
               }: &Held| format!("{h} {k} {l}: {area}");
    all.iter().map(one).collect::<Vec<_>>().join("; ")
}

pub fn indices(all: &[[f64; 3]]) -> String {
    let one = |[h, k, l]: &[f64; 3]| format!("{h} {k} {l}");
    all.iter().map(one).collect::<Vec<_>>().join("; ")
}

pub fn indices_of(text: &str) -> Result<Vec<[f64; 3]>, String> {
    let parts = text.split(';').filter(|part| !part.trim().is_empty());
    let read = parts.map(|part| {
        let numbers = part.split_whitespace().map(str::parse);
        let numbers: Result<Vec<f64>, _> = numbers.collect();
        let hkl = numbers.ok().and_then(|own| own.try_into().ok());
        hkl.ok_or_else(|| format!("“{part}” is not of the form 1 0 0"))
    });
    read.collect()
}

pub fn held_of(text: &str) -> Result<Vec<Held>, String> {
    let parts = text.split(';').filter(|part| !part.trim().is_empty());
    let read = parts.map(|part| {
        let mut one = crate::engine::read_held(&part.replace(':', " ")).unwrap_or_default();
        let held = one.pop().filter(|_| one.is_empty());
        held.ok_or_else(|| format!("“{part}” is not of the form 1 0 0: 25.5"))
    });
    read.collect()
}

/// The coefficients of h², k², l², kl, hl and hk in 1/d².
fn inverse_squares([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [f64; 6] {
    let [ca, cb, cg] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
    let volume = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg;
    [
        (1.0 - ca * ca) / (a * a),
        (1.0 - cb * cb) / (b * b),
        (1.0 - cg * cg) / (c * c),
        2.0 * (cb * cg - ca) / (b * c),
        2.0 * (ca * cg - cb) / (a * c),
        2.0 * (ca * cb - cg) / (a * b),
    ]
    .map(|coefficient| coefficient / volume)
}

/// An example that `member` can take: its first phase need not have the reflection of the one for
/// single reflections, and its data have their own range.
pub fn fitted(example: &Value, snapshot: &Snapshot, member: &Member) -> Value {
    let mut example = example.clone();
    let axis = Axis::of(&member.setup);
    let angles = &member.setup.data.two_theta;
    let range = [angles.first(), angles.last()].map(|angle| angle.copied().unwrap_or(0.0));
    for places in [
        "/points/points",
        "/intensity_curve/curve/points",
        "/time_of_flight/spectrum/table",
        "/energy_dispersive/spectrum",
        "/energy_dispersive/absorption/coefficients",
    ] {
        if let Some(Value::Array(nodes)) = example.pointer_mut(places) {
            let of = |node: &Value| node[0].as_f64().unwrap_or(0.0);
            let [first, last] = [of(&nodes[0]), of(&nodes[nodes.len() - 1])];
            for node in nodes {
                let share = (of(node) - first) / (last - first);
                node[0] = json!(match share {
                    0.0 => range[0],
                    1.0 => range[1],
                    share => axis.round(range[0] + (range[1] - range[0]) * share),
                });
            }
        }
    }
    if range[0] > 0.0
        && let Some(at) = example.pointer_mut("/inverse/at")
    {
        *at = json!(range[0]);
    }
    for debye in ["debye", "debye_over_time", "debye_over_energy"] {
        if let Some(distances) = example.get(debye).map(|own| own["distances"].clone())
            && let Ok(distances) = serde_json::from_value::<Vec<f64>>(distances)
            && let Ok(own) = Debye::of(&member.setup, &distances)
        {
            example = json!(crate::engine::Background::spec(&own));
        }
    }
    if let Some(peaks) = example.get_mut("peaks")
        && let Some(peak) = crate::project::background::some_peak(member)
    {
        *peaks = json!([peak]);
    }
    for covered in [
        "/time_of_flight/spectrum/coefficients/range",
        "/energy_dispersive/curve/range",
    ] {
        if let Some(covered) = example.pointer_mut(covered) {
            *covered = json!(range);
        }
    }
    if let Some(form) = example.pointer_mut("/correlated_strain/components/0/form") {
        // Any symmetry allows 1/d² itself: the same relative change in all directions.
        let present = view::structures(snapshot).unwrap_or_default();
        let own = present.iter().find(|(name, _)| *name == member.name);
        let phases = own.map_or(&member.setup.phases, |(_, phases)| phases);
        if let Some(phase) = phases.first() {
            *form = json!(inverse_squares(phase.cell()));
        }
    }
    if example.get("single").is_some() {
        let rows = view::mark_rows(snapshot, &snapshot.params, &member.name, range);
        let marks = rows.unwrap_or_default().into_iter().next();
        let marks = marks.map(|row| row.marks).unwrap_or_default();
        let first = marks
            .iter()
            .min_by(|a, b| a.two_theta.total_cmp(&b.two_theta));
        if let Some(mark) = first {
            example["single"]["reflections"] = json!([mark.hkl]);
        }
        if matches!(axis, Axis::Time | Axis::Energy) {
            example["single"]["of_axis"] = json!(true);
        }
        if axis == Axis::Time {
            example["single"]["pulse"] = json!(true);
        }
        let first = member.setup.phases.first();
        let shape = first.and_then(|phase| phase.shape.as_ref());
        let sides = shape.or(member.setup.shape.as_ref());
        if let Some(count) = sides.map(PeakShape::sides).filter(|count| *count > 0) {
            example["single"]["sides"] = json!(count);
        }
    }
    example
}

pub fn weighting(weighting: Weighting) -> &'static str {
    match weighting {
        Weighting::Sqrt => "1/intensity",
        Weighting::Unit => "equal",
        Weighting::Likelihood => "likelihood of counts",
        Weighting::Shelx { .. } => "SHELX",
        Weighting::Common => "equal, from the mean σ²",
        Weighting::Chi2 => "1/(σ²χ²) of the list",
    }
}

pub fn added(list: &[Value], example: &Value) -> Vec<Value> {
    let mut list = list.to_vec();
    list.push(example.clone());
    list
}

pub fn without<T: Clone>(list: &[T], index: usize) -> Vec<T> {
    let mut list = list.to_vec();
    list.remove(index);
    list
}

pub fn replaced(list: &[Value], index: usize, spec: Value) -> Vec<Value> {
    let mut list = list.to_vec();
    list[index] = spec;
    list
}

/// What of a correction can be typed: all but the reflections of a list, and what may be left out.
pub fn fillable(spec: &Value) -> Value {
    let mut shown = spec.clone();
    if let Some(list) = shown.get_mut("intensities").and_then(Value::as_object_mut) {
        list.remove("observations");
        list.entry("half_wavelength").or_insert(json!(false));
        list.entry("domain_scales").or_insert(json!(false));
        let is_powder = list.get("kind") == Some(&json!("powder"));
        if let Some(beam) = list.get_mut("flipping").and_then(Value::as_object_mut) {
            beam.entry("twin_fields").or_insert(json!([]));
            if is_powder {
                beam.entry("angle").or_insert(Value::Null);
            }
        }
    }
    for kind in ["energy_dispersive", "time_of_flight"] {
        if let Some(own) = shown.get_mut(kind).and_then(Value::as_object_mut) {
            own.entry("curve").or_insert(Value::Null);
        }
    }
    let solid = shown.pointer_mut("/time_of_flight/absorption/cylinder");
    if let Some(solid) = solid.and_then(Value::as_object_mut) {
        solid.entry("smallest").or_insert(Value::Null);
    }
    let hollow = shown.pointer_mut("/time_of_flight/absorption/annulus");
    if let Some(hollow) = hollow.and_then(Value::as_object_mut) {
        hollow.entry("wall").or_insert(Value::Null);
    }
    if let Some(layers) = shown.get_mut("turbostratic").and_then(Value::as_object_mut) {
        layers.entry("broadening").or_insert(json!(0.0));
    }
    if let Some(shift) = shown.get_mut("phase_shift").and_then(Value::as_object_mut) {
        shift.entry("cos_2theta").or_insert(json!(false));
    }
    if let Some(given) = shown.get_mut("hkl_factors").and_then(Value::as_object_mut) {
        given.entry("only_listed").or_insert(json!(false));
    }
    if let Some(single) = shown.get_mut("single").and_then(Value::as_object_mut) {
        single.entry("of_axis").or_insert(json!(false));
        single.entry("pulse").or_insert(json!(false));
        single.entry("sides").or_insert(json!(0));
    }
    shown
}

/// `typed`, which comes from [`fillable`], with what was left out of `whole`.
pub fn filled(mut typed: Value, whole: &Value) -> Value {
    if let Some(observations) = whole.pointer("/intensities/observations") {
        typed["intensities"]["observations"] = observations.clone();
    }
    typed
}

/// A list of intensities as one of flipping ratios, with the field along c, or the other way.
pub fn with_beam(list: &Value, has_beam: bool) -> Value {
    let mut list = list.clone();
    if let Some(own) = list.get_mut("intensities").and_then(Value::as_object_mut) {
        own.remove("flipping");
        if has_beam {
            own.insert("flipping".into(), json!({ "field": [0.0, 0.0, 1.0] }));
        }
    }
    list
}

/// Whether an example has a meaning in `member`.
pub fn offered(example: &Value, member: &Member) -> bool {
    let axis = Axis::of(&member.setup);
    match crate::gui::forms::kind(example) {
        // What the data are is said when they are loaded.
        "time_of_flight" | "energy_dispersive" | "intensities" | "pair_distribution" => false,
        "debye" => axis == Axis::Angle,
        "debye_over_time" => axis == Axis::Time,
        "debye_over_energy" => axis == Axis::Energy,
        // It needs single reflections.
        "extinction" if example["extinction"]["model"] == "anisotropic" => {
            let mut specs = member.setup.terms.iter().filter_map(|term| term.spec());
            specs.any(|spec| {
                matches!(spec, TermSpec::Intensities(list) if list.kind == ListKind::Crystal)
            })
        }
        _ => serde_json::from_value(example.clone())
            .map_or(true, |term| Axis::takes(&member.setup, &term)),
    }
}

/// Name of an example among others of its kind.
pub fn example_name(example: &Value) -> String {
    let kind = match crate::gui::corrections::named(example) {
        Some(named) => named.title.to_owned(),
        None => crate::gui::forms::kind(example).replace('_', " "),
    };
    if let Some(pulse) = example["time_of_flight"]["pulse"].as_str() {
        return format!("{kind}, {}", pulse.replace('_', " "));
    }
    if example["extinction"]["model"] == "anisotropic" {
        return format!("{kind}, anisotropic");
    }
    if (example["plate"]["lines"].as_array()).is_some_and(|lines| !lines.is_empty()) {
        return format!("{kind}, by line");
    }
    if let Some(curve) = example["intensity_curve"].get("curve") {
        return format!("{kind}, {}", crate::gui::forms::kind(curve));
    }
    if let Some(mixture) = example.get("texture_mixture") {
        let rest = if mixture["rest"].is_null() {
            "the rest at random"
        } else {
            "the rest along one more"
        };
        return format!("{kind}, {rest}");
    }
    match &example["size"]["shape"] {
        Value::Null => kind,
        Value::String(shape) => format!("{kind}, {shape}"),
        _ => format!("{kind}, harmonics"),
    }
}

/// Whether a command holds more of the model than what is changed.
pub fn composed(command: &Command) -> bool {
    matches!(
        command,
        Command::SetTerms { .. }
            | Command::SetMagnetic { .. }
            | Command::SetModulated { .. }
            | Command::SetBackground { .. }
            | Command::SetShape { .. }
            | Command::SetFormFactors { .. }
            | Command::SetScatteringLengths { .. }
            | Command::SetShells { .. }
            | Command::SetFaults { .. }
            | Command::SetAnomalous { .. }
            | Command::SetParticles { .. }
            | Command::SetRestraints(_)
            | Command::SetRestraintsByChi2(_)
            | Command::SetBodies(_)
            | Command::TakeSolution(_)
    )
}

/// A body as it is typed.
#[derive(Clone, Debug, Default)]
pub struct NewBody {
    pub name: String,
    /// Empty for the only one.
    pub phase: String,
    pub atoms: String,
    /// An atom or a place.
    pub centre: String,
    pub along: String,
    pub beside: String,
    pub form: Form,
    pub tls: bool,
}

impl NewBody {
    /// As [`view::bodies`] reads it, which finds what is wrong with it.
    pub fn asked(&self) -> Value {
        let words = |text: &str| -> Vec<String> {
            let words = text.split(|c: char| c == ',' || c.is_whitespace());
            let words = words.filter(|word| !word.is_empty());
            words.map(str::to_owned).collect()
        };
        let place = words(&self.centre)
            .iter()
            .map(|word| crate::gui::cells::parse_value(word).ok())
            .collect::<Option<Vec<f64>>>()
            .and_then(|place| place.try_into().ok());
        let phase = self.phase.trim();
        json!(Gathered {
            name: self.name.trim().into(),
            phase: (!phase.is_empty()).then(|| phase.to_owned()),
            atoms: words(&self.atoms),
            centre: match place {
                Some(place) => Centre::Place(place),
                None => Centre::Atom(self.centre.trim().into()),
            },
            along: self.along.trim().into(),
            beside: self.beside.trim().into(),
            form: self.form,
            tls: self.tls.then(Tls::default),
        })
    }
}

pub fn atoms_of(body: &Body) -> String {
    let labels = body
        .atoms
        .iter()
        .map(|label| label.as_deref().unwrap_or("(point)"));
    labels.collect::<Vec<_>>().join(", ")
}

/// "g: Si – O = 1.612(3)" in the words of a restraint.
pub fn measured(found: &Found) -> String {
    let unit = match found.quantity {
        Quantity::Distance { .. } | Quantity::Difference { .. } => " Å",
        Quantity::Angle { .. } | Quantity::Torsion { .. } => " degrees",
        Quantity::Moment { .. } | Quantity::RealPart { .. } => " μ_B",
        Quantity::Sum(_) => "",
    };
    let value = crate::gui::cells::value(found.value, found.esd);
    match found.esd {
        Some(esd) => {
            let esd = crate::gui::cells::uncertainty(Some(esd));
            format!("{} = {value} ± {esd}{unit}", found.quantity)
        }
        None => format!("{} = {value}{unit}", found.quantity),
    }
}

/// Without a value for it a data file keeps its whole range.
pub fn range(text: &str) -> Result<[Option<f64>; 2], String> {
    let text = text.trim();
    let (min, max) = text.split_once(" to ").unwrap_or((text, ""));
    let end = |text: &str| match text.is_empty() {
        true => Ok(None),
        false => crate::gui::cells::parse_value(text).map(Some),
    };
    Ok([end(min)?, end(max)?])
}

/// An excluded region; whether it can be is for the project to say.
pub fn region(text: &str) -> Result<[f64; 2], String> {
    match range(text)? {
        [Some(low), Some(high)] => Ok([low, high]),
        _ => Err("a region has two limits, as in 20 to 21.5".into()),
    }
}

/// A line of the radiation as [`line`] reads it.
pub fn line_text(line: &Line) -> String {
    let Line {
        wavelength,
        weight,
        width,
    } = line;
    match *width == 0.0 {
        true => format!("{wavelength}, {weight}"),
        false => format!("{wavelength}, {weight}, {width}"),
    }
}

/// Wavelength, weight and width; what is not given is as in `now`.
pub fn line(text: &str, now: Line) -> Result<Line, String> {
    let numbers = text.split(',').map(crate::gui::cells::parse_value);
    let numbers = numbers.collect::<Result<Vec<_>, _>>()?;
    let (wavelength, weight, width) = match numbers[..] {
        [wavelength] => (wavelength, now.weight, now.width),
        [wavelength, weight] => (wavelength, weight, now.width),
        [wavelength, weight, width] => (wavelength, weight, width),
        _ => return Err("a line is wavelength, weight and width, as in 1.5444, 0.5, 0".into()),
    };
    Ok(Line {
        wavelength,
        weight,
        width,
    })
}

#[cfg(test)]
mod tests {
    use crate::engine::{CorrelatedStrain, Phase, StrainComponent};

    use super::*;

    #[test]
    fn both_kinds_of_tie_between_neighbours_are_read() {
        let read = |text: &str| overlap_of(text).map(|own| own.map(|own| (own.within, own.tie)));
        assert_eq!(read("0.3 and 1.4"), Ok(Some((0.3, Tie::Spread(1.4)))));
        assert_eq!(read("0.1 weight 2"), Ok(Some((0.1, Tie::Weight(2.0)))));
        assert_eq!(read(""), Ok(None));
        assert!(read("0.1 weight").is_err() && read("0.1 weight 2 3").is_err());
    }

    #[test]
    fn any_symmetry_takes_the_strain_that_is_offered() {
        let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/engine/data");
        for file in ["corundum", "fluorite", "general", "oblique", "wurtzite"] {
            let path = format!("{folder}/{file}.cif");
            let phase = Phase::from_cif("g", path.as_ref()).unwrap();
            let form = inverse_squares(phase.cell());
            let one = StrainComponent { form, start: 1e-3 };
            CorrelatedStrain::new(0, &phase, &[one], 0.5).unwrap();

            let [a, b, c, alpha, beta, gamma] = phase.cell();
            let [ca, cb, cg] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
            let direct = [
                [a * a, a * b * cg, a * c * cb],
                [a * b * cg, b * b, b * c * ca],
                [a * c * cb, b * c * ca, c * c],
            ];
            let [hh, kk, ll, kl, hl, hk] = form;
            let [kl, hl, hk] = [kl, hl, hk].map(|twice| twice / 2.0);
            let inverse = [[hh, hk, hl], [hk, kk, kl], [hl, kl, ll]];
            for (i, row) in direct.iter().enumerate() {
                for (j, column) in inverse.iter().enumerate() {
                    let product: f64 = row.iter().zip(column).map(|(x, y)| x * y).sum();
                    let unit = f64::from(u8::from(i == j));
                    assert!((product - unit).abs() < 1e-12, "{file}: {product}");
                }
            }
        }
    }

    #[test]
    fn a_line_keeps_what_is_not_given() {
        let now = Line {
            wavelength: 1.5406,
            weight: 2.0,
            width: 5.0e-4,
        };
        assert_eq!(line(&line_text(&now), now), Ok(now));
        let wavelength = 1.5444;
        assert_eq!(line("1.5444", now), Ok(Line { wavelength, ..now }));
        let sharp = Line::sharp(wavelength);
        assert_eq!(line("1.5444, 1, 0", now), Ok(sharp));
        assert_eq!(line_text(&sharp), "1.5444, 1");
        assert!(line("", now).is_err());
        assert!(line("1, 2, 3, 4", now).is_err());
    }

    #[test]
    fn a_range_may_miss_either_end() {
        assert_eq!(range(""), Ok([None, None]));
        assert_eq!(range("10 to 120"), Ok([Some(10.0), Some(120.0)]));
        assert_eq!(range("10"), Ok([Some(10.0), None]));
        assert!(range("ten").is_err());
        assert_eq!(region("20 to 21.5"), Ok([20.0, 21.5]));
        assert!(region("20").is_err());
        assert!(region("").is_err());
    }

    #[test]
    fn the_centre_of_a_body_is_an_atom_or_a_place() {
        let mut new = NewBody {
            name: " so4 ".into(),
            atoms: "S, O1 O2".into(),
            centre: "S".into(),
            ..NewBody::default()
        };
        let asked = new.asked();
        assert_eq!(asked["name"], "so4");
        assert_eq!(asked["atoms"], json!(["S", "O1", "O2"]));
        assert_eq!(asked["centre"], "S");
        assert!(asked.get("phase").is_none() && asked.get("tls").is_none());
        new.centre = "0.1, 0.2 0.3".into();
        assert_eq!(new.asked()["centre"], json!([0.1, 0.2, 0.3]));
    }

    #[test]
    fn a_distance_carries_its_uncertainty() {
        let quantity = view::example_restraints()[0];
        let quantity = crate::mcp::restraints::parse(quantity).unwrap().quantity;
        let mut found = Found {
            quantity,
            value: 1.612345,
            esd: Some(0.00321),
        };
        assert_eq!(measured(&found), "A: Si – O -x+1,y,z = 1.6123 ± 0.0032 Å");
        found.esd = None;
        assert_eq!(measured(&found), "A: Si – O -x+1,y,z = 1.612345 Å");
    }

    #[test]
    fn a_list_is_changed_in_one_place() {
        let list = [Value::from(1), Value::from(2)];
        assert_eq!(without(&list, 0), [Value::from(2)]);
        assert_eq!(replaced(&list, 1, 3.into()), [1, 3].map(Value::from));
        assert_eq!(added(&list, &3.into()), [1, 2, 3].map(Value::from));
    }
}
