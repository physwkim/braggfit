//! Changes of the magnetic structure of a phase, as they are typed.

use hrpd_engine::{
    FourierMoment, Magnetic, MagneticCurve, MagneticFormFactor, Moments, Multipole, OrbitalRadial,
    Params, RadialTerm,
};
use hrpd_project::Command;
use hrpd_project::magnetic as shared;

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

/// The structure with an atom refined by a size and angles, or by components, at the moment that
/// it has.
pub fn with_spherical(mut magnetic: Magnetic, index: usize, spherical: bool) -> Magnetic {
    if let Moments::Atoms(atoms) = &mut magnetic.moments {
        atoms[index].spherical = spherical;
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
/// density that is the same in all directions. In brackets or braces as a project file has them.
pub fn multipoles(
    text: &str,
    of: &MagneticFormFactor,
    table: Option<&str>,
) -> Result<Vec<Multipole>, String> {
    if text.trim_start().starts_with(['[', '{']) {
        return shared::multipoles(as_stored(text)?, chosen(table));
    }
    let orders = text.split([',', ' ']).filter(|part| !part.is_empty());
    let orders: Result<Vec<u8>, _> = orders.map(str::parse).collect();
    let orders = orders.map_err(|_| format!("“{text}” is not a list of orders, such as 2, 4"))?;
    if orders.is_empty() {
        return Ok(Vec::new());
    }
    let ion = of.ion.as_deref().ok_or("give the ion first")?;
    let table = table.ok_or("choose the table of form factors first")?;
    let terms = RadialTerm::from_table(table, ion, &orders).map_err(|error| error.to_string())?;
    Ok(terms.into_iter().map(Multipole::Integral).collect())
}

/// As [`multipoles`] reads them.
pub fn orders(of: &[Multipole]) -> String {
    let order = |one: &Multipole| match one {
        Multipole::Integral(term) => Some(term.order.to_string()),
        _ => None,
    };
    let orders: Option<Vec<String>> = of.iter().map(order).collect();
    orders.map_or_else(
        || serde_json::json!(of).to_string(),
        |orders| orders.join(", "),
    )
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
    if *of == hrpd_mcp::magnetic::constant() {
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
        assert_eq!(orders(&multipoles(text, &slater, None).unwrap()), text);
        assert!(ion("table 0 1, 0.5", None).unwrap_err().contains("pairs"));
        assert!(ion("Mn3+", None).unwrap_err().contains("choose the table"));
    }
}
