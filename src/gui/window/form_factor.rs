//! The magnetic density of an atom, where it is not that of a table for an ion.

use std::sync::Arc;

use crate::engine::{
    MagneticCurve, MagneticFormFactor, Moments, Multipole, OrbitalRadial, Orbitals,
};
use crate::mcp::magnetic::placed;
use crate::project::magnetic::{Toward, axes_of_orbitals};
use crate::project::{Command, Snapshot};
use egui::Ui;

use super::desk::{Desk, colored, name};
use crate::gui::cells;
use crate::gui::magnetic::{self, DENSITIES, Number};

/// Whose density it is.
#[derive(Clone, Copy)]
pub struct Whose<'a> {
    pub phase: &'a str,
    pub atom: &'a str,
    pub form_factor: &'a MagneticFormFactor,
    /// The text of the table of form factors.
    pub table: Option<&'a str>,
}

impl Whose<'_> {
    fn key(&self, what: &str) -> String {
        format!("{}/{}: {what}", self.phase, self.atom)
    }

    fn axes(&self, snapshot: &Snapshot, given: [Toward; 2]) -> Result<[[f64; 3]; 2], String> {
        let phase = placed(snapshot, self.phase)?.ok_or("the phase has gone")?;
        let site = match phase.magnetic.as_ref().map(|own| &own.moments) {
            Some(Moments::Atoms(all)) => all.iter().find(|a| a.name == self.atom).map(|a| &a.site),
            Some(Moments::Modes(all)) => all.iter().find(|a| a.name == self.atom).map(|a| &a.site),
            None => None,
        };
        axes_of_orbitals(&phase, site.ok_or("the moment has gone")?, given)
    }
}

/// What the density is, and the fields of one that has its own numbers.
pub fn density(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    of: Whose<'_>,
    with: impl Fn(MagneticFormFactor) -> Command,
) {
    let snapshot = Arc::clone(&desk.view.snapshot);
    let params = &snapshot.params;
    let now = magnetic::present(of.form_factor, params, &format!("{}/{}", of.phase, of.atom));
    let mut words = vec!["of an ion or a table".to_owned()];
    words.extend(DENSITIES.map(str::to_owned));
    let which = magnetic::density(&now.curve).map_or(0, |index| index + 1);
    let key = of.key("density");
    desk.choice(ui, &key, "density", &words[which], &words, |index| {
        let Some(index) = index.checked_sub(1) else {
            let ion = (now.ion.as_deref()).ok_or("type the ion or the table in the line above")?;
            return Ok(vec![with(magnetic::ion(ion, of.table)?)]);
        };
        let made = magnetic::begun(index, now.ion.clone());
        Ok(vec![with(made)])
    });
    let changed = |curve| {
        let ion = now.ion.clone();
        with(MagneticFormFactor { curve, ion })
    };
    // Where there is a parameter its value alone changes, and else the structure.
    let moved = |numbers: &[(&str, f64, f64)], curve| {
        let numbers = numbers.iter().map(|(name, was, wanted)| Number {
            name: format!("{}/{name}", of.atom),
            was: *was,
            wanted: *wanted,
        });
        let numbers: Vec<_> = numbers.collect();
        magnetic::values(params, of.phase, &numbers, changed(curve))
    };
    match &now.curve {
        MagneticCurve::Integrals(_) | MagneticCurve::Table(_) => return,
        MagneticCurve::Slater(own) => {
            whole(ui, desk, &of.key("power"), "power n", own.power, |power| {
                let mut own = *own;
                own.power = power;
                vec![changed(MagneticCurve::Slater(own))]
            });
            exponent(ui, desk, &of.key("zeta"), own.zeta, |zeta| {
                let mut next = *own;
                next.zeta = zeta;
                moved(&[("zeta", own.zeta, zeta)], MagneticCurve::Slater(next))
            });
        }
        MagneticCurve::Orbitals(own) => {
            let curve = |own: Orbitals| MagneticCurve::Orbitals(Box::new(own));
            let shown = magnetic::combination(own);
            desk.line(ui, &of.key("orbitals"), "orbitals", &shown, |text| {
                let mut next = Orbitals::clone(own);
                next.coefficients = magnetic::read_combination(text, own.degree)?;
                Ok(vec![changed(curve(next))])
            });
            let set = |radial, zeta: Option<[f64; 2]>| {
                let mut next = Orbitals::clone(own);
                next.radial = radial;
                match zeta {
                    Some([was, wanted]) => moved(&[("zeta", was, wanted)], curve(next)),
                    None => vec![changed(curve(next))],
                }
            };
            radial(ui, desk, of, "", &own.radial, set);
            let shown = magnetic::mixed(own);
            desk.line(ui, &of.key("s"), "s mixed in", &shown, |text| {
                let mut next = Orbitals::clone(own);
                next.s = magnetic::read_mixed(text, own)?;
                Ok(vec![changed(curve(next))])
            });
            if let Some(s) = &own.s {
                let set = |radial, zeta: Option<[f64; 2]>| {
                    let mut next = Orbitals::clone(own);
                    if let Some(s) = &mut next.s {
                        s.radial = radial;
                    }
                    match zeta {
                        Some([was, wanted]) => moved(&[("zeta_s", was, wanted)], curve(next)),
                        None => vec![changed(curve(next))],
                    }
                };
                radial(ui, desk, of, " of s", &s.radial, set);
            }
            let axes = own.axes.map(|axes| axes.map(magnetic::shown).join(", "));
            let shown = axes.unwrap_or_default();
            desk.line(ui, &of.key("axes"), "axes z, x", &shown, |text| {
                let mut next = Orbitals::clone(own);
                next.axes = match magnetic::read_axes(text)? {
                    Some(axes) => Some(of.axes(&snapshot, axes)?),
                    None => None,
                };
                Ok(vec![changed(curve(next))])
            });
            let names = magnetic::orbital_names(own.degree).iter();
            let names: Vec<_> = names.map(|(_, name)| *name).collect();
            let words = format!(
                "{} with their coefficients, such as {} 1, {} 0.5; a second number is the \
                 imaginary part. The first sets the scale and the others are parameters. The \
                 axes are lattice vectors, or atoms as O1; O2 for the nearest of them; \
                 without them z is along the axis of the site",
                names.join(", "),
                names[0],
                names[1]
            );
            ui.label(colored(words, desk.colors.muted));
        }
    }
    let words = "ζ = Z/(n a₀) for a nucleus of charge Z, 1.89 Z/n in Å⁻¹; it is a parameter";
    ui.label(colored(words, desk.colors.muted));
}

fn radial(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    of: Whose<'_>,
    which: &str,
    now: &OrbitalRadial,
    set: impl Fn(OrbitalRadial, Option<[f64; 2]>) -> Vec<Command>,
) {
    let mut words = vec!["as in hydrogen".to_owned(), "rⁿ exp(−ζr)".to_owned()];
    let degree = match &of.form_factor.curve {
        MagneticCurve::Orbitals(own) => own.degree,
        _ => 0,
    };
    // An s orbital mixed in has no table.
    if which.is_empty() {
        words.push("⟨j⟩ of the ion".into());
    }
    let (index, zeta) = match now {
        OrbitalRadial::Hydrogen { zeta, .. } => (0, *zeta),
        OrbitalRadial::Slater { zeta, .. } => (1, *zeta),
        OrbitalRadial::Integrals(_) => (2, 8.0),
    };
    let key = of.key(&format!("radial part{which}"));
    let label = format!("radial part{which}");
    desk.choice(ui, &key, &label, &words[index], &words, |index| {
        let radial = match index {
            0 => OrbitalRadial::Hydrogen {
                shell: if which.is_empty() {
                    degree + 1
                } else {
                    degree + 2
                },
                zeta,
            },
            1 => OrbitalRadial::Slater {
                power: degree,
                zeta,
            },
            _ => magnetic::integrals(of.form_factor, degree, of.table)?,
        };
        Ok(set(radial, None))
    });
    let zeta_line = |ui: &mut Ui, desk: &mut Desk<'_>, with: &dyn Fn(f64) -> OrbitalRadial| {
        let key = of.key(&format!("zeta{which}"));
        exponent(ui, desk, &key, zeta, |wanted| {
            set(with(wanted), Some([zeta, wanted]))
        });
    };
    match *now {
        OrbitalRadial::Integrals(_) => {}
        OrbitalRadial::Hydrogen { shell, zeta } => {
            let key = of.key(&format!("shell{which}"));
            whole(ui, desk, &key, "shell n", shell, |shell| {
                set(OrbitalRadial::Hydrogen { shell, zeta }, None)
            });
            zeta_line(ui, desk, &|zeta| OrbitalRadial::Hydrogen { shell, zeta });
        }
        OrbitalRadial::Slater { power, zeta } => {
            let key = of.key(&format!("power{which}"));
            whole(ui, desk, &key, "power n", power, |power| {
                set(OrbitalRadial::Slater { power, zeta }, None)
            });
            zeta_line(ui, desk, &|zeta| OrbitalRadial::Slater { power, zeta });
        }
    }
}

/// The functions that depend on the direction, or that no table has.
pub fn multipoles(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    of: Whose<'_>,
    all: &[Multipole],
    with: impl Fn(Vec<Multipole>) -> Command,
) {
    let snapshot = Arc::clone(&desk.view.snapshot);
    let params = &snapshot.params;
    let mut now = all.to_vec();
    for own in &mut now {
        if let Multipole::Slater { slater } = own {
            let name = format!("{}/{}/multipole_zeta_{}", of.phase, of.atom, slater.order);
            slater.zeta = params.get(&name).map_or(slater.zeta, |param| param.value);
        }
    }
    let shown = magnetic::orders(&now);
    let key = of.key("multipoles");
    desk.line(ui, &key, "multipoles", &shown, |text| {
        let terms = magnetic::multipoles(text, &now, of.form_factor, of.table)?;
        Ok(vec![with(terms)])
    });
    let mut number = 0;
    for (index, own) in now.iter().enumerate() {
        let title = match own {
            Multipole::Integral(_) => continue,
            Multipole::Isotropic { isotropic } => {
                format!("⟨j{}⟩ alike in all directions", isotropic.order)
            }
            Multipole::Slater { .. } => {
                number += 1;
                format!("function {number}, rⁿ exp(−ζr)")
            }
        };
        ui.horizontal(|ui| {
            ui.label(&title);
            let remove = ui.button("Remove");
            let label = format!("Remove {} {title}", of.key("multipole"));
            name(ui.ctx(), remove.id, &label);
            if remove.clicked() {
                let mut left = now.clone();
                left.remove(index);
                desk.change(vec![with(left)]);
            }
        });
        let Multipole::Slater { slater } = own else {
            continue;
        };
        let changed = |slater| {
            let mut next = now.clone();
            next[index] = Multipole::Slater { slater };
            with(next)
        };
        let key = |what: &str| of.key(&format!("function {number} {what}"));
        whole(ui, desk, &key("order"), "order l", slater.order, |order| {
            let mut next = *slater;
            next.order = order;
            vec![changed(next)]
        });
        whole(ui, desk, &key("power"), "power n", slater.power, |power| {
            let mut next = *slater;
            next.power = power;
            vec![changed(next)]
        });
        exponent(ui, desk, &key("zeta"), slater.zeta, |zeta| {
            let mut next = *slater;
            next.zeta = zeta;
            let number = Number {
                name: format!("{}/multipole_zeta_{}", of.atom, slater.order),
                was: slater.zeta,
                wanted: zeta,
            };
            magnetic::values(params, of.phase, &[number], changed(next))
        });
    }
    let new = ["⟨j2⟩ alike in all directions", "rⁿ exp(−ζr)"].map(str::to_owned);
    let key = of.key("add function");
    desk.choice(ui, &key, "add function", "", &new, |index| {
        let next = match index {
            0 => magnetic::with_isotropic(&now, of.form_factor, of.table)?,
            _ => magnetic::with_slater(&now),
        };
        Ok(vec![with(next)])
    });
    let words = "orders such as 2, 4 for a density that depends on the direction in the atom, with \
                 the ⟨j2⟩ and ⟨j4⟩ of the ion; empty for one that does not. “Add function” is for \
                 ⟨j2⟩ without a direction and for functions without a table. Their coefficients \
                 are parameters";
    ui.label(colored(words, desk.colors.muted));
}

fn whole(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    key: &str,
    label: &str,
    now: u8,
    set: impl Fn(u8) -> Vec<Command>,
) {
    desk.line(ui, key, label, &now.to_string(), |text| {
        let typed = text.trim().parse();
        Ok(set(
            typed.map_err(|_| format!("“{text}” is not a whole number"))?
        ))
    });
}

fn exponent(
    ui: &mut Ui,
    desk: &mut Desk<'_>,
    key: &str,
    now: f64,
    set: impl Fn(f64) -> Vec<Command>,
) {
    desk.line(ui, key, "ζ (Å⁻¹)", &cells::number(now), |text| {
        Ok(set(cells::parse_value(text)?))
    });
}
