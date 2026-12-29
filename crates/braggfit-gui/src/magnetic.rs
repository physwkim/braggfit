//! Changes of the magnetic structure of a phase, as they are typed.

use braggfit_engine::{
    FourierMoment, Magnetic, MagneticCurve, MagneticFormFactor, MomentForm, Moments, Multipole,
    OrbitalCoefficient, OrbitalRadial, Orbitals, Params, RadialTerm, SOrbital, SlaterDensity,
    SlaterMultipole,
};
use braggfit_project::Command;
use braggfit_project::magnetic as shared;

use crate::{cells, curves};

pub fn set(phase: &str, magnetic: Option<Magnetic>) -> Command {
    Command::SetMagnetic {
        phase: phase.to_owned(),
        magnetic,
    }
}

/// One of the numbers of a structure.
pub struct Number {
    /// In the name of its parameter, after the phase.
    pub name: String,
    pub was: f64,
    pub wanted: f64,
}

/// New values for the parameters where there are some, so that ranges and ties count; else
/// `whole`, about which the engine says what symmetry allows.
pub fn values(params: &Params, phase: &str, numbers: &[Number], whole: Command) -> Vec<Command> {
    let name = |number: &Number| format!("{phase}/{}", number.name);
    let still_zero = |number: &Number| number.was == 0.0 && number.wanted == 0.0;
    let known = |number: &Number| params.contains_key(&name(number)) || still_zero(number);
    if !numbers.iter().all(known) {
        return vec![whole];
    }
    moved(phase, numbers)
}

/// New values for parameters, which there must be.
pub fn moved(phase: &str, numbers: &[Number]) -> Vec<Command> {
    let moved = numbers.iter().filter(|number| number.was != number.wanted);
    let moved = moved.map(|number| Command::Set {
        name: format!("{phase}/{}", number.name),
        value: number.wanted,
    });
    moved.collect()
}

/// The structure with an atom refined in another form at the moment that it has.
pub fn with_form(mut magnetic: Magnetic, index: usize, form: MomentForm) -> Magnetic {
    if let Moments::Atoms(atoms) = &mut magnetic.moments {
        atoms[index].form = form;
    }
    magnetic
}

/// `_2` for the second wave vector, as in the names of its parameters.
pub fn suffix(wave: usize) -> String {
    match wave {
        0 => String::new(),
        _ => format!("_{}", wave + 1),
    }
}

pub fn numbers(text: &str) -> Result<Vec<f64>, String> {
    let parts = text.split(|c: char| c == ',' || c.is_whitespace());
    let parts = parts.filter(|part| !part.is_empty());
    parts.map(cells::parse_value).collect()
}

pub fn vector(text: &str) -> Result<[f64; 3], String> {
    let found = numbers(text)?;
    let refuse = |_| format!("“{text}” is not three components, such as 0 0 3.8");
    found.try_into().map_err(refuse)
}

pub fn shown(vector: [f64; 3]) -> String {
    vector.map(cells::number).join(" ")
}

/// An atom with a moment as it is typed: `Mn1: 0 0 3.8`, or `Mn1 -x,y+1/2,-z: 0 0 3.8` for the
/// atom that the operation makes of it.
pub struct NewAtom<'a> {
    pub label: &'a str,
    pub image: Option<&'a str>,
    pub moment: [f64; 3],
}

pub fn atom(text: &str) -> Result<NewAtom<'_>, String> {
    let refuse = || format!("“{text}” is not an atom and its moment, such as Mn1: 0 0 3.8");
    let (which, moment) = text.rsplit_once(':').ok_or_else(refuse)?;
    let which = which.trim();
    let (label, image) = match which.split_once(char::is_whitespace) {
        Some((label, image)) => (label, Some(image.trim())),
        None => (which, None),
    };
    if label.is_empty() {
        return Err(refuse());
    }
    Ok(NewAtom {
        label,
        image,
        moment: vector(moment)?,
    })
}

/// `Mn3+` or `Mn3+, 0.2` with the coefficient of ⟨j2⟩, or `Mn3+: table 0 1, 0.5 0.4` with or
/// without the ion, or in braces as a project file has it.
pub fn ion(text: &str, table: Option<&str>) -> Result<MagneticFormFactor, String> {
    if text.trim_start().starts_with('{') {
        return shared::form_factor(as_stored(text)?, chosen(table));
    }
    let (ion, own) = match text.split_once(':') {
        Some((ion, own)) => (Some(ion.trim().to_owned()), own),
        None => (None, text),
    };
    if let Some(pairs) = own.trim().strip_prefix("table ") {
        let points = curves::parse_pairs(pairs).ok_or_else(|| {
            format!("“{pairs}” is not pairs of sin θ/λ and value, such as 0 1, 0.5 0.4")
        })?;
        return Ok(MagneticFormFactor {
            curve: MagneticCurve::Table(points),
            ion: ion.filter(|ion| !ion.is_empty()),
        });
    }
    let table = table.ok_or("choose the table of form factors first")?;
    let (ion, c2) = match text.split_once(',') {
        Some((ion, c2)) => (ion, cells::parse_value(c2)?),
        None => (text, 0.0),
    };
    MagneticFormFactor::from_table(table, ion.trim(), c2).map_err(|error| error.to_string())
}

/// What a form factor may be instead of the table of an ion.
pub const DENSITIES: [&str; 4] = [
    "density rⁿ exp(−ζr)",
    "p orbitals",
    "d orbitals",
    "f orbitals",
];

/// Which of [`DENSITIES`] it is.
pub fn density(of: &MagneticCurve) -> Option<usize> {
    match of {
        MagneticCurve::Slater(_) => Some(0),
        MagneticCurve::Orbitals(own) => Some(own.degree.into()),
        _ => None,
    }
}

/// One of [`DENSITIES`] to start from, with the shell of 2p, 3d or 4f.
pub fn begun(index: usize, ion: Option<String>) -> MagneticFormFactor {
    let zeta = 8.0;
    let degree = index as u8;
    let curve = match degree {
        0 => MagneticCurve::Slater(SlaterDensity { power: 4, zeta }),
        degree => MagneticCurve::Orbitals(Box::new(Orbitals {
            degree,
            radial: OrbitalRadial::Hydrogen {
                shell: degree + 1,
                zeta,
            },
            coefficients: vec![OrbitalCoefficient {
                m: 0,
                real: 1.0,
                imaginary: None,
            }],
            s: None,
            axes: None,
        })),
    };
    MagneticFormFactor { curve, ion }
}

/// The curve with the present values of its parameters, which are named after `prefix`.
pub fn present(of: &MagneticFormFactor, params: &Params, prefix: &str) -> MagneticFormFactor {
    let now = |name: &str, value: &mut f64| {
        if let Some(param) = params.get(&format!("{prefix}/{name}")) {
            *value = param.value;
        }
    };
    let radial = |name: &str, of: &mut OrbitalRadial| match of {
        OrbitalRadial::Hydrogen { zeta, .. } | OrbitalRadial::Slater { zeta, .. } => {
            now(name, zeta);
        }
        OrbitalRadial::Integrals(_) => {}
    };
    let mut of = of.clone();
    match &mut of.curve {
        MagneticCurve::Slater(own) => now("zeta", &mut own.zeta),
        MagneticCurve::Orbitals(own) => {
            radial("zeta", &mut own.radial);
            for own in own.coefficients.iter_mut().skip(1) {
                let m = harmonic(own.m);
                now(&format!("orbital_{m}"), &mut own.real);
                if let Some(imaginary) = &mut own.imaginary {
                    now(&format!("orbital_i_{m}"), imaginary);
                }
            }
            if let Some(s) = &mut own.s {
                radial("zeta_s", &mut s.radial);
                now("orbital_s", &mut s.real);
                if let Some(imaginary) = &mut s.imaginary {
                    now("orbital_i_s", imaginary);
                }
            }
        }
        MagneticCurve::Integrals(_) | MagneticCurve::Table(_) => {}
    }
    of
}

/// As in the names of the parameters: 0, 1+, 1-.
fn harmonic(m: i8) -> String {
    match m {
        0 => "0".into(),
        m => format!("{}{}", m.unsigned_abs(), if m > 0 { "+" } else { "-" }),
    }
}

/// The names of the real orbitals of degree 1, 2 and 3 with their m.
pub fn orbital_names(degree: u8) -> &'static [(i8, &'static str)] {
    match degree {
        1 => &[(0, "z"), (1, "x"), (-1, "y")],
        2 => &[(0, "z²"), (1, "xz"), (-1, "yz"), (2, "x²−y²"), (-2, "xy")],
        _ => &[
            (0, "z³"),
            (1, "xz²"),
            (-1, "yz²"),
            (2, "z(x²−y²)"),
            (-2, "xyz"),
            (3, "x(x²−3y²)"),
            (-3, "y(3x²−y²)"),
        ],
    }
}

/// `z² 1, xz 0.5 0.1`, the second number for an imaginary part.
pub fn combination(of: &Orbitals) -> String {
    let one = |own: &OrbitalCoefficient| {
        let mut names = orbital_names(of.degree).iter();
        let name = names.find(|(m, _)| *m == own.m);
        let name = name.map_or_else(|| own.m.to_string(), |(_, name)| (*name).to_owned());
        format!("{name} {}", complex(own.real, own.imaginary))
    };
    of.coefficients
        .iter()
        .map(one)
        .collect::<Vec<_>>()
        .join(", ")
}

fn complex(real: f64, imaginary: Option<f64>) -> String {
    let parts = std::iter::once(real).chain(imaginary);
    parts.map(cells::number).collect::<Vec<_>>().join(" ")
}

/// As [`combination`] writes it, with 2 and - for ² and − as well.
pub fn read_combination(text: &str, degree: u8) -> Result<Vec<OrbitalCoefficient>, String> {
    let plain = |text: &str| text.replace('²', "2").replace('³', "3").replace('−', "-");
    let names = orbital_names(degree);
    let one = |text: &str| {
        let (name, rest) = text.trim().split_once(' ').unwrap_or((text.trim(), "1"));
        let mut known = names.iter();
        let Some((m, _)) = known.find(|(_, known)| plain(known) == plain(name)) else {
            let known: Vec<_> = names.iter().map(|(_, name)| *name).collect();
            return Err(format!("“{name}” is none of {}", known.join(", ")));
        };
        let (real, imaginary) = read_complex(rest)?;
        Ok(OrbitalCoefficient {
            m: *m,
            real,
            imaginary,
        })
    };
    text.split(',').map(one).collect()
}

fn read_complex(text: &str) -> Result<(f64, Option<f64>), String> {
    match numbers(text)?[..] {
        [real] => Ok((real, None)),
        [real, imaginary] => Ok((real, Some(imaginary))),
        _ => Err(format!("“{text}” is not one number or two")),
    }
}

/// How much of an s orbital is mixed in, empty for none.
pub fn mixed(of: &Orbitals) -> String {
    let own = |s: &SOrbital| complex(s.real, s.imaginary);
    of.s.as_ref().map_or(String::new(), own)
}

/// As [`mixed`] writes it. A new one has the shell above, with the exponent of the other orbitals.
pub fn read_mixed(text: &str, of: &Orbitals) -> Result<Option<SOrbital>, String> {
    if text.trim().is_empty() {
        return Ok(None);
    }
    let (real, imaginary) = read_complex(text)?;
    let radial = match (&of.s, &of.radial) {
        (Some(s), _) => s.radial.clone(),
        (None, OrbitalRadial::Hydrogen { shell, zeta }) => OrbitalRadial::Hydrogen {
            shell: shell + 1,
            zeta: *zeta,
        },
        (None, OrbitalRadial::Slater { power, zeta }) => OrbitalRadial::Slater {
            power: *power,
            zeta: *zeta,
        },
        (None, OrbitalRadial::Integrals(_)) => {
            return Err("an s orbital needs a radial function with ζ for the others too".into());
        }
    };
    Ok(Some(SOrbital {
        radial,
        real,
        imaginary,
    }))
}

/// `0 0 1, 1 0 0` or `O1; O2 x,y,z+1`: along z and towards x; empty where the site decides.
pub fn read_axes(text: &str) -> Result<Option<[shared::Toward; 2]>, String> {
    if text.trim().is_empty() {
        return Ok(None);
    }
    // An operation after an atom has commas of its own.
    let between = if text.contains(';') { ';' } else { ',' };
    let read = |text: &str| match text.trim().starts_with(|c: char| c.is_alphabetic()) {
        true => Ok(shared::Toward::Atom(text.trim().to_owned())),
        false => vector(text).map(shared::Toward::Vector),
    };
    match text.split(between).collect::<Vec<_>>()[..] {
        [z, x] => Ok(Some([read(z)?, read(x)?])),
        _ => Err(format!(
            "“{text}” is not two directions, such as 0 0 1, 1 0 0 or O1; O2"
        )),
    }
}

/// The ⟨j_l⟩ of the orbitals of an ion.
pub fn integrals(
    of: &MagneticFormFactor,
    degree: u8,
    table: Option<&str>,
) -> Result<OrbitalRadial, String> {
    let ion = of
        .ion
        .as_deref()
        .ok_or("choose “of an ion” and give it first")?;
    let table = table.ok_or("choose the table of form factors first")?;
    let orders: Vec<u8> = (0..=degree).map(|half| 2 * half).collect();
    let terms = RadialTerm::from_table(table, ion, &orders).map_err(|error| error.to_string())?;
    Ok(OrbitalRadial::Integrals(terms))
}

fn as_stored(text: &str) -> Result<serde_json::Value, String> {
    serde_json::from_str(text).map_err(|error| error.to_string())
}

/// Whatever a text calls it, the table is the one that is open.
fn chosen(table: Option<&str>) -> impl Fn(&str) -> Result<String, String> {
    move |_| {
        let table = table.ok_or("choose the table of form factors first")?;
        Ok(table.to_owned())
    }
}

/// The orders of multipoles, as 2, 4, with the functions of the ion of the form factor; none for a
/// density that is the same in all directions. Functions without a table stay as they are in
/// `before`. In brackets or braces as a project file has them, for all of them.
pub fn multipoles(
    text: &str,
    before: &[Multipole],
    of: &MagneticFormFactor,
    table: Option<&str>,
) -> Result<Vec<Multipole>, String> {
    if text.trim_start().starts_with(['[', '{']) {
        return shared::multipoles(as_stored(text)?, chosen(table));
    }
    let orders = text.split([',', ' ']).filter(|part| !part.is_empty());
    let orders: Result<Vec<u8>, _> = orders.map(str::parse).collect();
    let orders = orders.map_err(|_| format!("“{text}” is not a list of orders, such as 2, 4"))?;
    let others = before.iter().copied();
    let others = others.filter(|own| !matches!(own, Multipole::Integral(_)));
    if orders.is_empty() {
        return Ok(others.collect());
    }
    let ion = of.ion.as_deref().ok_or("give the ion first")?;
    let table = table.ok_or("choose the table of form factors first")?;
    let terms = RadialTerm::from_table(table, ion, &orders).map_err(|error| error.to_string())?;
    let terms = terms.into_iter().map(Multipole::Integral);
    Ok(terms.chain(others).collect())
}

/// With ⟨j2⟩ of the ion in all directions alike, as an orbital part of the moment adds.
pub fn with_isotropic(
    before: &[Multipole],
    of: &MagneticFormFactor,
    table: Option<&str>,
) -> Result<Vec<Multipole>, String> {
    let ion = of.ion.as_deref().ok_or("give the ion first")?;
    let table = table.ok_or("choose the table of form factors first")?;
    let terms = RadialTerm::from_table(table, ion, &[2]).map_err(|error| error.to_string())?;
    let new = terms
        .into_iter()
        .map(|isotropic| Multipole::Isotropic { isotropic });
    Ok(before.iter().copied().chain(new).collect())
}

/// With one of the first order that has none yet, 0 being that of the form factor.
pub fn with_slater(before: &[Multipole]) -> Vec<Multipole> {
    let taken = |l: &u8| {
        before.iter().any(|own| match own {
            Multipole::Integral(term) => term.order == *l,
            Multipole::Isotropic { .. } => false,
            Multipole::Slater { slater } => slater.order == *l,
        })
    };
    let order = [2, 4, 6, 3, 1, 5, 0].into_iter().find(|l| !taken(l));
    let slater = SlaterMultipole {
        order: order.unwrap_or(2),
        power: 4,
        zeta: 8.0,
    };
    let new = Multipole::Slater { slater };
    before.iter().copied().chain([new]).collect()
}

/// Of the functions of the table, as [`multipoles`] reads them.
pub fn orders(of: &[Multipole]) -> String {
    let order = |one: &Multipole| match one {
        Multipole::Integral(term) => Some(term.order.to_string()),
        _ => None,
    };
    let orders: Vec<String> = of.iter().filter_map(order).collect();
    orders.join(", ")
}

fn radial(of: &OrbitalRadial) -> String {
    match of {
        OrbitalRadial::Integrals(_) => "the ⟨j⟩ of a table".into(),
        OrbitalRadial::Hydrogen { shell, zeta } => {
            format!(
                "shell {shell} of hydrogen, ζ from {} Å⁻¹",
                cells::number(*zeta)
            )
        }
        OrbitalRadial::Slater { power, zeta } => {
            format!("r^{power} exp(−ζr), ζ from {} Å⁻¹", cells::number(*zeta))
        }
    }
}

pub fn form_factor(of: &MagneticFormFactor) -> String {
    if *of == braggfit_mcp::magnetic::constant() {
        return "1 at every angle".into();
    }
    let terms = match &of.curve {
        MagneticCurve::Integrals(terms) => terms.iter().map(|term| match term.weight {
            1.0 => format!("⟨j{}⟩", term.order),
            weight => format!("{} ⟨j{}⟩", cells::number(weight), term.order),
        }),
        MagneticCurve::Table(points) => return format!("table of {} values", points.len()),
        MagneticCurve::Slater(own) => {
            let zeta = cells::number(own.zeta);
            return format!("density r^{} exp(−ζr), ζ from {zeta} Å⁻¹", own.power);
        }
        MagneticCurve::Orbitals(own) => {
            let s = own.s.as_ref().map_or("", |_| " with s");
            let radial = radial(&own.radial);
            return format!(
                "{} orbitals of l = {}{s}, {radial}",
                own.coefficients.len(),
                own.degree
            );
        }
    };
    terms.collect::<Vec<_>>().join(" + ")
}

pub fn with_wave(mut magnetic: Magnetic, k: [f64; 3]) -> Magnetic {
    magnetic.waves.push(k);
    if let Moments::Atoms(atoms) = &mut magnetic.moments {
        for atom in atoms {
            atom.moments.push(FourierMoment::default());
        }
    }
    magnetic
}

/// Without a wave vector and what the moments have of it; nothing if no moment is left.
pub fn without_wave(mut magnetic: Magnetic, wave: usize) -> Option<Magnetic> {
    magnetic.waves.remove(wave);
    match &mut magnetic.moments {
        Moments::Atoms(atoms) => {
            for atom in atoms {
                atom.moments.remove(wave);
            }
        }
        Moments::Modes(sites) => {
            for site in &mut *sites {
                site.modes.retain(|mode| mode.wave != wave);
                for mode in &mut site.modes {
                    mode.wave -= usize::from(mode.wave > wave);
                }
            }
            sites.retain(|site| !site.modes.is_empty());
        }
    }
    some(magnetic)
}

pub fn without_atom(mut magnetic: Magnetic, index: usize) -> Option<Magnetic> {
    match &mut magnetic.moments {
        Moments::Atoms(atoms) => drop(atoms.remove(index)),
        Moments::Modes(sites) => drop(sites.remove(index)),
    }
    some(magnetic)
}

fn some(magnetic: Magnetic) -> Option<Magnetic> {
    let empty = match &magnetic.moments {
        Moments::Atoms(atoms) => atoms.is_empty(),
        Moments::Modes(sites) => sites.is_empty(),
    };
    (!empty && !magnetic.waves.is_empty()).then_some(magnetic)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_form_factor_is_typed_as_an_ion_or_as_a_curve() {
        let curve = MagneticCurve::Table(vec![[0.0, 1.0], [0.5, 0.4]]);
        for (text, name) in [
            ("table 0 1, 0.5 0.4", None),
            (" Mn3+ : table 0 1,0.5 0.4", Some("Mn3+")),
        ] {
            let read = ion(text, None).unwrap();
            assert_eq!((read.curve, read.ion.as_deref()), (curve.clone(), name));
        }
        let slater = ion("{\"slater\": {\"power\": 4, \"zeta\": 8}}", None).unwrap();
        assert_eq!(form_factor(&slater), "density r^4 exp(−ζr), ζ from 8 Å⁻¹");
        let text = "[{\"slater\":{\"order\":3,\"power\":4,\"zeta\":8.0}}]";
        let own = multipoles(text, &[], &slater, None).unwrap();
        assert_eq!(
            (orders(&own), serde_json::json!(own).to_string()),
            (String::new(), text.into())
        );
        assert_eq!(multipoles("", &own, &slater, None).unwrap(), own);
        assert!(ion("table 0 1, 0.5", None).unwrap_err().contains("pairs"));
        assert!(ion("Mn3+", None).unwrap_err().contains("choose the table"));
    }

    #[test]
    fn orbitals_are_typed_by_name() {
        let MagneticCurve::Orbitals(mut own) = begun(2, None).curve else {
            unreachable!()
        };
        own.coefficients = read_combination("z2, x2-y2 0.3 0.1,xy -1", 2).unwrap();
        assert_eq!(combination(&own), "z² 1, x²−y² 0.3 0.1, xy -1");
        assert_eq!(
            own.coefficients.iter().map(|c| c.m).collect::<Vec<_>>(),
            [0, 2, -2]
        );
        assert!(
            read_combination("xz 1", 1)
                .unwrap_err()
                .contains("none of z, x, y")
        );
        for degree in 1..=3 {
            let names = orbital_names(degree);
            assert_eq!(names.len(), 2 * usize::from(degree) + 1);
            for (m, name) in names {
                assert_eq!(read_combination(name, degree).unwrap()[0].m, *m);
            }
        }
        own.s = read_mixed("0.2", &own).unwrap();
        assert_eq!(mixed(&own), "0.2");
        assert_eq!(
            own.s.unwrap().radial,
            OrbitalRadial::Hydrogen {
                shell: 4,
                zeta: 8.0
            }
        );
        assert!(read_axes("").unwrap().is_none());
        assert!(matches!(
            read_axes("0 0 1, 1 0 0").unwrap(),
            Some([shared::Toward::Vector(z), shared::Toward::Vector(x)])
                if z == [0.0, 0.0, 1.0] && x == [1.0, 0.0, 0.0]
        ));
        assert!(matches!(
            read_axes("O1 x,y,z+1; 1 0 0").unwrap(),
            Some([shared::Toward::Atom(z), shared::Toward::Vector(_)]) if z == "O1 x,y,z+1"
        ));
    }
}
