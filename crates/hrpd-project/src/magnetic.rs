//! The moments that a magnetic structure gives to the atoms of a phase.

use hrpd_engine::{
    BasisVector, FourierMoment, Magnetic, MagneticFormFactor, MagneticSite, Moments, Multipole,
    Phase, RadialTerm, Site,
};
use hrpd_magnetic::{
    Complex64, Displacement, FormFactor, Mode, ModeModel, ModeStructure, Operation, RadialIntegral,
    Table,
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::path::Path;

fn words(error: impl std::fmt::Display) -> String {
    error.to_string()
}

/// The site of a phase with this label.
pub fn site(phase: &Phase, label: &str) -> Result<Site, String> {
    let sites = phase.sites();
    let labels: Vec<String> = sites.iter().map(|site| site.label.clone()).collect();
    let found = sites.into_iter().find(|site| site.label == label);
    found.ok_or_else(|| {
        let labels = labels.join(", ");
        format!("{} has no atom {label}; it has {labels}", phase.name)
    })
}

/// In place of a form factor that nobody has given yet: 1 at every angle.
pub fn constant() -> MagneticFormFactor {
    MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[0.0; 2]; 3],
        constant: 1.0,
    }])
}

/// The text of a table of form factors, for [`form_factor`] and [`multipoles`].
pub fn ion_table(path: &Path) -> Result<String, String> {
    let refused = |error: String| format!("{}: {error}", path.display());
    let bytes = std::fs::read(path).map_err(|error| refused(words(error)))?;
    let text = String::from_utf8_lossy(&bytes).into_owned();
    let error = match Table::parse(&text) {
        Ok(table) if table != Table::default() => return Ok(text),
        Ok(_) => "it names no ion".into(),
        Err(error) => words(error),
    };
    Err(refused(format!(
        "this is no table of magnetic form factors: {error}. A line of one is \
         `ion n A a B b C c D`; magnetic_form_factors.json of neutronpy is read as well"
    )))
}

/// A form factor as a user gives it: as [`MagneticFormFactor`] is stored, or as an ion of a table.
/// `read` gives the text of the table at a path.
pub fn form_factor(
    mut given: Value,
    read: impl FnOnce(&str) -> Result<String, String>,
) -> Result<MagneticFormFactor, String> {
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Ion {
        table: String,
        ion: String,
        #[serde(default)]
        c2: f64,
    }
    let refused = |error: String| {
        format!(
            "form_factor: {error}; it is {{ table, ion, c2 }} for an ion of a table file, or \
             {{ ion, terms }} or the terms alone for its coefficients, or {{ ion, table }} with \
             pairs of sin θ/λ and the value in `table`, or {{ slater = {{ power, zeta }} }}, or \
             {{ orbitals = {{ degree, radial, coefficients }} }}"
        )
    };
    let own = |key: &str| given.get(key).is_some();
    if own("orbitals") || own("slater") {
        let degree = given.pointer("/orbitals/degree").and_then(Value::as_u64);
        if let Some(radial) = given.pointer_mut("/orbitals/radial")
            && radial.get("table").is_some()
        {
            #[derive(Deserialize)]
            #[serde(deny_unknown_fields)]
            struct Radial {
                table: String,
                ion: String,
            }
            let Radial { table, ion } =
                serde_json::from_value(radial.take()).map_err(|error| refused(words(error)))?;
            let orders = (0..=degree.unwrap_or(0).min(3) as u8).map(|half| 2 * half);
            let terms = RadialTerm::from_table(&read(&table)?, &ion, &orders.collect::<Vec<_>>());
            *radial = json!({ "integrals": terms.map_err(words)? });
        }
        return serde_json::from_value(given).map_err(|error| refused(words(error)));
    }
    match (given.get("table"), given.get("terms")) {
        (Some(_), Some(_)) => Err(refused("both `table` and `terms`".into())),
        (None, None) if given.is_object() => Err(refused("neither `table` nor `terms`".into())),
        (Some(table), None) if table.is_string() => {
            let Ion { table, ion, c2 } =
                serde_json::from_value(given).map_err(|error| refused(words(error)))?;
            MagneticFormFactor::from_table(&read(&table)?, &ion, c2).map_err(words)
        }
        _ => serde_json::from_value(given).map_err(|error| refused(words(error))),
    }
}

/// The multipoles of a density as a user gives them: one or a list of them as they are stored, or
/// `{ table, ion, orders }` for those of an ion of a table, which may stand in `isotropic` too.
pub fn multipoles(
    given: Value,
    read: impl Fn(&str) -> Result<String, String>,
) -> Result<Vec<Multipole>, String> {
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Ion {
        table: String,
        ion: String,
        orders: Vec<u8>,
    }
    let refused = |error: serde_json::Error| {
        format!(
            "multipoles: {error}; they are {{ table, ion, orders }} for an ion of a table file, \
             with orders such as [2, 4], {{ isotropic = … }} with the same for ⟨j_l⟩ without a \
             direction, {{ slater = {{ order, power, zeta }} }}, or a list of these or of terms \
             with their coefficients"
        )
    };
    let terms = |given: Value| {
        let Ion { table, ion, orders } = serde_json::from_value(given).map_err(refused)?;
        RadialTerm::from_table(&read(&table)?, &ion, &orders).map_err(words)
    };
    let mut found = Vec::new();
    let all = match given {
        Value::Array(all) => all,
        one => vec![one],
    };
    for one in all {
        let kind = |of: &Value| of.get("table").is_some() || of.get("orders").is_some();
        if kind(&one) {
            found.extend(terms(one)?.into_iter().map(Multipole::Integral));
        } else if let Some(own) = one.get("isotropic").filter(|own| kind(own)) {
            let own = terms(own.clone())?.into_iter();
            found.extend(own.map(|isotropic| Multipole::Isotropic { isotropic }));
        } else {
            found.push(serde_json::from_value(one).map_err(refused)?);
        }
    }
    Ok(found)
}

/// The same everywhere in the atom, where only the moments count.
pub(crate) fn constant_factor() -> FormFactor {
    FormFactor::Integrals(vec![(
        1.0,
        RadialIntegral {
            order: 0,
            gaussians: [[0.0; 2]; 3],
            constant: 1.0,
        },
    )])
}

pub fn applied(operation: &Operation, x: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| {
        let turned = (0..3).map(|j| f64::from(operation.rotation[i][j]) * x[j]);
        turned.sum::<f64>() + operation.translation[i]
    })
}

/// An atom with a moment.
#[derive(Clone, Debug, PartialEq)]
pub struct Moment {
    pub position: [f64; 3],
    /// One for each wave vector.
    pub moments: Vec<FourierMoment>,
    /// The largest that each wave alone gives in any cell.
    pub sizes: Vec<f64>,
}

/// The moments of every entry of a structure: of the atom that is given, or of all that basis
/// vectors are for.
pub fn moments(phase: &Phase, magnetic: &Magnetic) -> Result<Vec<(String, Vec<Moment>)>, String> {
    let cell = phase.cell();
    let made = |position, moments: Vec<FourierMoment>| Moment {
        position,
        sizes: (moments.iter().zip(&magnetic.waves))
            .map(|(moment, k)| size(cell, moment, *k))
            .collect(),
        moments,
    };
    match &magnetic.moments {
        Moments::Atoms(atoms) => (atoms.iter())
            .map(|own| {
                let image = Operation::parse(&own.image).map_err(words)?;
                let position = applied(&image, site(phase, &own.site)?.xyz);
                Ok((own.name.clone(), vec![made(position, own.moments.clone())]))
            })
            .collect(),
        Moments::Modes(sites) => {
            let model = mode_model(phase, magnetic, sites, |mode, _| {
                [mode.real, mode.imaginary]
            })?;
            let built = ModeStructure::new(model).map_err(words)?;
            let mut atoms = built.atoms().atoms.iter().map(|atom| {
                let moments = atom.moments.iter().map(|moment| FourierMoment {
                    real: moment.real,
                    imaginary: moment.imaginary,
                });
                made(atom.position, moments.collect())
            });
            let own = |own: &MagneticSite| {
                let count = own.images.len();
                (own.name.clone(), atoms.by_ref().take(count).collect())
            };
            Ok(sites.iter().map(own).collect())
        }
    }
}

/// The largest size of real·cos(φ) + imaginary·sin(φ) over the phase angles of the cells.
pub fn size([_, _, _, alpha, beta, gamma]: [f64; 6], moment: &FourierMoment, k: [f64; 3]) -> f64 {
    let [yz, xz, xy] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
    let product = |u: [f64; 3], v: [f64; 3]| {
        (u[0] * v[0] + u[1] * v[1] + u[2] * v[2])
            + yz * (u[1] * v[2] + u[2] * v[1])
            + xz * (u[0] * v[2] + u[2] * v[0])
            + xy * (u[0] * v[1] + u[1] * v[0])
    };
    let cosine = product(moment.real, moment.real);
    if k.iter()
        .all(|c| (2.0 * c - (2.0 * c).round()).abs() < 1.0e-6)
    {
        return cosine.max(0.0).sqrt();
    }
    let sine = product(moment.imaginary, moment.imaginary);
    let mixed = product(moment.real, moment.imaginary);
    let half = 0.5 * (cosine - sine);
    (0.5 * (cosine + sine) + half.hypot(mixed)).sqrt()
}

/// With the real and the imaginary coefficient that `coefficient` gives to each mode, by its
/// number in the structure.
pub fn mode_model(
    phase: &Phase,
    magnetic: &Magnetic,
    sites: &[MagneticSite],
    coefficient: impl Fn(&BasisVector, usize) -> [f64; 2],
) -> Result<ModeModel, String> {
    let mut count = 0;
    let sites = sites.iter().map(|own| {
        let images = own.images.iter().map(|image| Operation::parse(image));
        let modes = own.modes.iter().map(|mode| {
            let [real, imaginary] = coefficient(mode, count);
            count += 1;
            let complex = |[re, im]: [f64; 2]| Complex64::new(re, im);
            Mode {
                wave: mode.wave,
                amplitudes: mode.amplitudes.iter().map(|a| a.map(complex)).collect(),
                real,
                imaginary,
            }
        });
        Ok(hrpd_magnetic::Site {
            position: site(phase, &own.site)?.xyz,
            occupancy: 1.0,
            displacement: Displacement::Isotropic(0.0),
            form_factor: constant_factor(),
            modes: modes.collect(),
            images: images.collect::<Result<_, _>>().map_err(words)?,
        })
    });
    Ok(ModeModel {
        cell: phase.cell(),
        waves: magnetic.waves.clone(),
        sites: sites.collect::<Result<_, String>>()?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use hrpd_engine::MagneticCurve;

    #[test]
    fn a_form_factor_has_one_of_three_forms() {
        let ions = include_str!("../../hrpd-cli/tests/data/made_up_ions.txt");
        let read = |given: Value| {
            form_factor(given, |path| match path {
                "ions.txt" => Ok(ions.to_owned()),
                _ => Err(format!("{path}: no such file")),
            })
        };
        let named = read(json!({ "table": "ions.txt", "ion": "MX2", "c2": 0.1 })).unwrap();
        assert_eq!(named.ion.as_deref(), Some("MX2"));
        assert_eq!(read(json!(named)).unwrap(), named);
        let points = json!({ "table": [[0, 1], [0.5, 0.4], [1, 0.1]] });
        let pairs = MagneticCurve::Table(vec![[0.0, 1.0], [0.5, 0.4], [1.0, 0.1]]);
        let table = read(points.clone()).unwrap();
        assert_eq!((&table.curve, &table.ion), (&pairs, &None));
        assert_eq!(
            json!(table),
            json!({ "table": [[0.0, 1.0], [0.5, 0.4], [1.0, 0.1]] })
        );
        let table = read(json!({ "ion": "Mn3+", "table": points["table"] })).unwrap();
        assert_eq!(table.ion.as_deref(), Some("Mn3+"));
        assert_eq!(read(json!(table)).unwrap(), table);

        let MagneticCurve::Integrals(terms) = named.curve else {
            panic!("no integrals");
        };
        let bare = MagneticFormFactor::from(terms);
        assert!(json!(bare).is_array());
        assert_eq!(read(json!(bare)).unwrap(), bare);

        let terms = json!(bare);
        for (given, why) in [
            (json!({}), "neither"),
            (json!({ "ion": "MX2" }), "neither"),
            (json!({ "table": [[0, 1, 2]] }), "pairs"),
            (
                json!({ "table": "ions.txt", "ion": "MX2", "terms": terms }),
                "both",
            ),
            (
                json!({ "table": "ions.txt", "ion": "MX2", "c3": 1.0 }),
                "c3",
            ),
            (
                json!({ "ion": "MX2", "terms": terms, "c2": 1.0 }),
                "form_factor",
            ),
            (json!("MX2"), "form_factor"),
        ] {
            let error = read(given.clone()).unwrap_err();
            assert!(error.contains(why), "{given}: {error}");
            assert!(error.contains("{ table, ion, c2 }") && error.contains("{ ion, terms }"));
        }
        let error = read(json!({ "table": "none.txt", "ion": "MX2" })).unwrap_err();
        assert_eq!(error, "none.txt: no such file");
        for given in [
            json!({ "ion": "Mn3+", "slater": { "power": 4, "zeta": 8.0 } }),
            json!({ "orbitals": {
                "degree": 1,
                "radial": { "hydrogen": { "shell": 2, "zeta": 4.0 } },
                "coefficients": [{ "m": 0, "real": 1.0 }, { "m": -1, "real": 0.3, "imaginary": 0.1 }],
                "s": { "radial": { "slater": { "power": 1, "zeta": 5.0 } }, "real": 0.2 },
                "axes": [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]],
            } }),
        ] {
            assert_eq!(json!(read(given.clone()).unwrap()), given);
        }
        let given = json!({ "orbitals": {
            "degree": 2, "radial": { "table": "ions.txt", "ion": "MX2" },
            "coefficients": [{ "m": 2, "real": 1.0 }],
        } });
        let error = read(given).unwrap_err();
        assert!(error.contains('4'), "{error}");
    }

    #[test]
    fn multipoles_are_those_of_an_ion_or_terms() {
        let ions = include_str!("../../hrpd-cli/tests/data/made_up_ions.txt");
        let read = |given: Value| multipoles(given, |_| Ok(ions.to_owned()));
        let given = json!({ "table": "ions.txt", "ion": "MX2", "orders": [2] });
        let found = read(given).unwrap();
        let [Multipole::Integral(second)] = found[..] else {
            panic!("{found:?}")
        };
        assert_eq!((second.order, second.weight), (2, 1.0));
        assert_eq!(read(json!(found)).unwrap(), found);
        let isotropic =
            json!({ "isotropic": { "table": "ions.txt", "ion": "MX2", "orders": [2] } });
        let slater = json!({ "slater": { "order": 3, "power": 4, "zeta": 8.0 } });
        let mixed = read(json!([isotropic, slater, second])).unwrap();
        assert!(matches!(mixed[0], Multipole::Isotropic { isotropic } if isotropic == second));
        assert!(matches!(&mixed[1], Multipole::Slater { slater } if slater.order == 3));
        assert_eq!(mixed[2], Multipole::Integral(second));
        assert_eq!(read(json!(mixed)).unwrap(), mixed);
        for (given, why) in [
            (
                json!({ "table": "ions.txt", "ion": "MX2", "orders": [4] }),
                "4",
            ),
            (json!({ "table": "ions.txt", "ion": "MX2" }), "orders"),
            (json!([2, 4]), "multipoles"),
            (json!({ "slater": { "order": 3 } }), "multipoles"),
        ] {
            let error = read(given.clone()).unwrap_err();
            assert!(error.contains(why), "{given}: {error}");
        }
    }

    #[test]
    fn a_size_counts_the_angles_of_the_cell_and_the_turn_of_the_wave() {
        let hexagonal = [5.0, 5.0, 9.0, 90.0, 90.0, 120.0];
        let moment = |real, imaginary| FourierMoment { real, imaginary };
        let general = [0.1, 0.2, 0.3];
        for (cell, moment, k, wanted) in [
            (hexagonal, moment([1.0, 1.0, 0.0], [0.0; 3]), [0.0; 3], 1.0),
            (
                [5.0, 5.0, 5.0, 90.0, 90.0, 90.0],
                moment([3.0, 0.0, 0.0], [0.0, 3.0, 0.0]),
                general,
                3.0,
            ),
            (
                hexagonal,
                moment([3.0, 0.0, 0.0], [4.0, 0.0, 0.0]),
                general,
                5.0,
            ),
        ] {
            assert!((size(cell, &moment, k) - wanted).abs() < 1.0e-9);
        }
    }
}
