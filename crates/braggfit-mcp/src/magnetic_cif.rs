//! A magnetic structure as magnetic CIF (dictionary `cif_mag.dic` of the IUCr): the cell after
//! which the moments repeat, the operations that keep them, and one atom of each orbit.

use std::fmt::Write as _;

use braggfit_engine::{MomentForm, Moments, Phase, operation, parse_operation};
use braggfit_project::arrows::{self, Arrow};
use braggfit_project::numbers::{number, rounded};

use crate::cif::{self, CELL, Facts, TENSOR, quoted, tied};
use crate::drawing::{SAME, apart, arrow_at, first, reciprocal, repeat, seen, turned};

type Rotation = [[i32; 3]; 3];
/// Numerators and denominators.
type Translation = [(i64, i64); 3];

/// Share of the longest moment by which two moments may differ and be the same.
const ALIKE: f64 = 1.0e-3;

/// p → `rotation`·p + `translation` in cells of the phase, moments with `sign`·`rotation`.
#[derive(Clone)]
struct Kept {
    rotation: Rotation,
    translation: Translation,
    /// Of time reversal alone.
    reverses_time: bool,
}

impl Kept {
    fn put(&self, p: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|i| {
            let (top, bottom) = self.translation[i];
            product(&self.rotation, p, i) + top as f64 / bottom as f64
        })
    }

    /// In the cell of `cells` cells of the phase.
    fn text(&self, cells: [usize; 3]) -> Option<String> {
        let rotation = scaled(&self.rotation, cells)?;
        let translation: Translation = std::array::from_fn(|i| {
            let (top, bottom) = self.translation[i];
            let bottom = bottom * cells[i] as i64;
            reduced(top.rem_euclid(bottom), bottom)
        });
        let sign = if self.reverses_time { "-1" } else { "+1" };
        Some(format!("{},{sign}", cif::written(rotation, translation)))
    }

    /// The engine follows translations by eighths and twelfths alone.
    fn is_readable(&self, cells: [usize; 3]) -> bool {
        let translation = std::array::from_fn(|i| {
            let (top, bottom) = self.translation[i];
            top as f64 / (bottom * cells[i] as i64) as f64
        });
        operation(self.rotation, translation).is_ok()
    }
}

fn product(rotation: &Rotation, p: [f64; 3], i: usize) -> f64 {
    (0..3).map(|j| f64::from(rotation[i][j]) * p[j]).sum()
}

fn reduced(top: i64, bottom: i64) -> (i64, i64) {
    let (mut a, mut b) = (bottom, top);
    while b != 0 {
        (a, b) = (b, a % b);
    }
    (top / a, bottom / a)
}

/// None if an axis would go to a part of one.
fn scaled(rotation: &Rotation, cells: [usize; 3]) -> Option<Rotation> {
    let mut found = *rotation;
    for (i, row) in found.iter_mut().enumerate() {
        for (j, own) in row.iter_mut().enumerate() {
            let top = *own * cells[j] as i32;
            if top % cells[i] as i32 != 0 {
                return None;
            }
            *own = top / cells[i] as i32;
        }
    }
    Some(found)
}

fn determinant(m: &Rotation) -> i32 {
    let minor = |j: usize, k: usize| m[1][j] * m[2][k] - m[1][k] * m[2][j];
    m[0][0] * minor(1, 2) - m[0][1] * minor(0, 2) + m[0][2] * minor(0, 1)
}

fn each_cell(cells: [usize; 3]) -> impl Iterator<Item = [usize; 3]> {
    let [a, b, c] = cells;
    (0..a).flat_map(move |i| (0..b).flat_map(move |j| (0..c).map(move |k| [i, j, k])))
}

struct Moved<'a> {
    arrows: &'a [Arrow],
    cells: [usize; 3],
    lengths: [f64; 3],
    /// μ_B
    tolerance: f64,
}

impl Moved<'_> {
    fn moment(&self, site: &str, p: [f64; 3]) -> [f64; 3] {
        let own = |arrow: &&Arrow| arrow.site == site && !apart(arrow.position, p);
        match self.arrows.iter().find(own) {
            Some(arrow) => arrow_at(arrow, p, [0.0; 3]),
            None => [0.0; 3],
        }
    }

    fn is_kept_by(&self, own: &Kept) -> bool {
        let sign =
            f64::from(determinant(&own.rotation)) * if own.reverses_time { -1.0 } else { 1.0 };
        self.arrows.iter().all(|arrow| {
            each_cell(self.cells).all(|cell| {
                let r = cell.map(|n| n as f64);
                let p = std::array::from_fn(|i| arrow.position[i] + r[i]);
                let before = arrow.at(r);
                let part = std::array::from_fn(|i| before[i] / self.lengths[i]);
                let after = self.moment(&arrow.site, own.put(p));
                (0..3).all(|i| {
                    let made = sign * product(&own.rotation, part, i) * self.lengths[i];
                    (made - after[i]).abs() < self.tolerance
                })
            })
        })
    }

    /// The translations, the identity first, and one operation for each other rotation.
    fn group(&self, phase: &Phase) -> (Vec<Kept>, Vec<Kept>) {
        let mut rotations: Vec<(Rotation, Vec<Translation>)> = Vec::new();
        for own in phase.space_group().operations() {
            let translation = own.translation().map(|t| (t.numerator(), t.denominator()));
            match rotations
                .iter_mut()
                .find(|(found, _)| *found == own.rotation())
            {
                Some((_, all)) => all.push(translation),
                None => rotations.push((own.rotation(), vec![translation])),
            }
        }
        let candidates = |rotation: Rotation, all: Vec<Translation>| {
            let cells = self.cells;
            all.into_iter().flat_map(move |t| {
                each_cell(cells).flat_map(move |cell| {
                    [false, true].map(|reverses_time| Kept {
                        rotation,
                        translation: std::array::from_fn(|i| {
                            (t[i].0 + cell[i] as i64 * t[i].1, t[i].1)
                        }),
                        reverses_time,
                    })
                })
            })
        };
        let (mut translations, mut others) = (Vec::new(), Vec::new());
        for (rotation, all) in rotations {
            if rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]] {
                let kept = candidates(rotation, all).filter(|own| self.is_kept_by(own));
                translations = kept.collect();
            } else if scaled(&rotation, self.cells).is_some() {
                others.extend(candidates(rotation, all).find(|own| self.is_kept_by(own)));
            }
        }
        let is_first =
            |own: &Kept| !own.reverses_time && own.translation.iter().all(|t| t.0 % t.1 == 0);
        translations.sort_by_key(|own| {
            let far: i64 = own.translation.iter().map(|t| t.0 / t.1).sum();
            (!is_first(own) || far != 0, own.reverses_time)
        });
        (translations, others)
    }
}

/// An atom of the cell of the phase.
struct Image {
    position: [f64; 3],
    rotation: Rotation,
}

fn images(phase: &Phase, xyz: [f64; 3]) -> Vec<Image> {
    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let mut found = vec![Image {
        position: xyz,
        rotation: identity,
    }];
    for own in phase.space_group().operations() {
        let (rotation, translation) = (own.rotation(), own.translation());
        let position =
            std::array::from_fn(|i| first(product(&rotation, xyz, i) + translation[i].as_f64()));
        if found.iter().all(|own| apart(own.position, position)) {
            found.push(Image { position, rotation });
        }
    }
    found
}

/// One atom of the file.
struct Atom<'a> {
    label: String,
    site: usize,
    image: &'a Image,
    cell: [usize; 3],
    /// How many there are in the cell of the file.
    count: usize,
}

struct Written<'a> {
    phase: &'a Phase,
    facts: Facts,
    cells: [usize; 3],
    waves: Vec<[f64; 3]>,
    translations: Vec<Kept>,
    others: Vec<Kept>,
    atoms: Vec<Atom<'a>>,
    moved: Moved<'a>,
}

fn free_label(wanted: String, taken: &[Atom<'_>], phase: &Phase) -> String {
    let sites = phase.sites();
    let is_free = |name: &String| {
        taken.iter().all(|own| own.label != *name) && sites.iter().all(|own| own.label != *name)
    };
    let more = (1..).map(|n| format!("{wanted}_{n}"));
    let mut all = std::iter::once(wanted.clone()).chain(more);
    all.find(is_free).unwrap_or(wanted)
}

/// Where the atoms with a moment of their own are, which come before others of their site.
fn named(phase: &Phase) -> Vec<(String, [f64; 3], String)> {
    let Some(Moments::Atoms(atoms)) = phase.magnetic.as_ref().map(|own| &own.moments) else {
        return Vec::new();
    };
    let sites = phase.sites();
    let found = atoms
        .iter()
        .filter(|own| own.form == MomentForm::Components)
        .filter_map(|own| {
            let site = sites.iter().find(|site| site.label == own.site)?;
            let image = parse_operation(&own.image).ok()?;
            let position = std::array::from_fn(|i| {
                product(&image.rotation(), site.xyz, i) + image.translation()[i].as_f64()
            });
            Some((own.site.clone(), position, own.name.clone()))
        });
    found.collect()
}

impl Written<'_> {
    fn atoms<'a>(
        &self,
        images: &'a [Vec<Image>],
        named: &[(String, [f64; 3], String)],
    ) -> Vec<Atom<'a>> {
        let mut found: Vec<Atom<'a>> = Vec::new();
        for (site, (own, images)) in self.phase.sites().iter().zip(images).enumerate() {
            let place = |p: [f64; 3]| {
                let at = images.iter().position(|image| !apart(image.position, p))?;
                let cell: [usize; 3] = std::array::from_fn(|i| {
                    let cells = (p[i] - images[at].position[i]).round() as i64;
                    cells.rem_euclid(self.cells[i] as i64) as usize
                });
                Some((at, cell))
            };
            let [_, b, c] = self.cells;
            let index = |(at, [i, j, k]): (usize, [usize; 3])| {
                at * self.cells.iter().product::<usize>() + (i * b + j) * c + k
            };
            let mut order: Vec<(usize, [usize; 3])> = vec![(0, [0; 3])];
            let given = named.iter().filter(|(site, ..)| *site == own.label);
            order.extend(given.filter_map(|(_, p, _)| place(*p)));
            for cell in each_cell(self.cells) {
                order.extend((0..images.len()).map(|at| (at, cell)));
            }
            let mut taken = vec![false; images.len() * self.cells.iter().product::<usize>()];
            let start = found.len();
            for (at, cell) in order {
                if taken[index((at, cell))] {
                    continue;
                }
                let p = std::array::from_fn(|i| images[at].position[i] + cell[i] as f64);
                let mut count = 0;
                let turned = self.others.iter().map(|own| own.put(p));
                for one in std::iter::once(p).chain(turned) {
                    for translation in &self.translations {
                        let Some(made) = place(translation.put(one)) else {
                            continue;
                        };
                        let taken = &mut taken[index(made)];
                        count += usize::from(!*taken);
                        *taken = true;
                    }
                }
                found.push(Atom {
                    label: own.label.clone(),
                    site,
                    image: &images[at],
                    cell,
                    count,
                });
            }
            if found.len() > start + 1 {
                for at in start..found.len() {
                    let wanted = format!("{}_{}", own.label, at - start + 1);
                    found[at].label = free_label(wanted, &found, self.phase);
                }
            }
        }
        found
    }

    fn block(
        &self,
        esd: &impl Fn(&str) -> Option<f64>,
        volume_esd: Option<f64>,
        named: &[(String, [f64; 3], String)],
        least: i32,
    ) -> String {
        let mut text = format!("data_{}\n", cif::data_name(&self.phase.name));
        let cell = self.phase.cell();
        let lengths: Vec<_> = (CELL[..3].iter().enumerate())
            .map(|(i, (_, name))| (*name, cell[i], self.cells[i] as f64))
            .collect();
        for (i, (_, value, cells)) in lengths.iter().enumerate() {
            // Those equal by symmetry may repeat after unequal numbers of cells.
            let equal = lengths.iter().filter(|(_, other, _)| other == value);
            let own = esd(CELL[i].1).or_else(|| equal.clone().find_map(|(name, ..)| esd(name)));
            let value = rounded(value * cells, own.map(|esd| esd * cells), least);
            let _ = writeln!(text, "_cell_{} {value}", CELL[i].0);
        }
        let angles: Vec<_> = (3..6).map(|i| (CELL[i].1, cell[i])).collect();
        for ((name, _), value) in CELL[3..].iter().zip(tied(&angles, esd, least)) {
            let _ = writeln!(text, "_cell_{name} {value}");
        }
        let count = self.cells.iter().product::<usize>();
        let volume = self.facts.volume * count as f64;
        let volume_esd = volume_esd.map(|esd| esd * count as f64);
        let _ = writeln!(text, "_cell_volume {}", rounded(volume, volume_esd, 0));
        if let Some((units, formula)) = &self.facts.formula {
            let _ = writeln!(text, "_cell_formula_units_Z {}", *units as usize * count);
            let _ = writeln!(text, "_chemical_formula_sum '{formula}'");
        }
        if let Some(number) = self.facts.number {
            let _ = writeln!(text, "_parent_space_group.IT_number {number}");
        }
        if let Some(symbol) = &self.facts.symbol {
            let _ = writeln!(text, "_parent_space_group.name_H-M_alt {}", quoted(symbol));
        }
        let axes = [0, 1, 2].map(|i| match self.cells[i] {
            1 => ["a", "b", "c"][i].to_owned(),
            cells => format!("{cells}{}", ["a", "b", "c"][i]),
        });
        let axes = axes.join(",");
        let _ = writeln!(
            text,
            "_parent_space_group.child_transform_Pp_abc '{axes};0,0,0'"
        );
        text += "loop_\n_parent_propagation_vector.id\n_parent_propagation_vector.kxkykz\n";
        for (i, k) in self.waves.iter().enumerate() {
            let k = k.map(number).join(" ");
            let _ = writeln!(text, "k{} '[{k}]'", i + 1);
        }
        let identity = &self.translations[..1];
        for (name, own) in [
            ("operation", [identity, &self.others].concat()),
            ("centering", self.translations.clone()),
        ] {
            let _ = writeln!(
                text,
                "loop_\n_space_group_symop_magn_{name}.id\n_space_group_symop_magn_{name}.xyz"
            );
            for (i, own) in own.iter().enumerate() {
                let _ = writeln!(
                    text,
                    "{} {}",
                    i + 1,
                    own.text(self.cells).unwrap_or_default()
                );
            }
        }
        self.add_atoms(&mut text, esd, named, least);
        text
    }

    fn add_atoms(
        &self,
        text: &mut String,
        esd: &impl Fn(&str) -> Option<f64>,
        named: &[(String, [f64; 3], String)],
        least: i32,
    ) {
        *text += "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
                  _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
                  _atom_site_U_iso_or_equiv\n_atom_site_adp_type\n";
        let sites = self.phase.sites();
        let reciprocal = reciprocal(self.phase.cell());
        let (mut tensors, mut moments) = (String::new(), String::new());
        for atom in &self.atoms {
            let site = &sites[atom.site];
            let own = |name: &str| esd(&format!("{}/{name}", site.label.replace('/', "_")));
            let xyz: Vec<String> = (0..3)
                .map(|i| {
                    let cells = self.cells[i] as f64;
                    let value = (atom.image.position[i] + atom.cell[i] as f64) / cells;
                    // That of a sum of coordinates would need their covariance.
                    let row = atom.image.rotation[i];
                    let from: Vec<usize> = (0..3).filter(|&j| row[j] != 0).collect();
                    let esd = match from[..] {
                        [j] => {
                            let equal = (0..3).filter(|&k| site.xyz[k] == site.xyz[j]);
                            let mut names = std::iter::once(j).chain(equal);
                            names.find_map(|k| own(["x", "y", "z"][k]))
                        }
                        _ => None,
                    };
                    rounded(value, esd.map(|esd| esd / cells), least)
                })
                .collect();
            let u = (site.u_iso).map_or_else(|| ".".to_owned(), |u| rounded(u, own("uiso"), 0));
            let kind = if site.u_aniso.is_some() {
                "Uani"
            } else {
                "Uiso"
            };
            let label = quoted(&atom.label);
            let _ = writeln!(
                text,
                "{label} {} {} {} {u} {kind}",
                quoted(&site.element),
                xyz.join(" "),
                rounded(site.occupancy, own("occ"), 0),
            );
            if let Some(tensor) = site.u_aniso {
                let is_in_place = atom.image.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
                let own = |index: &str| own(&format!("u{index}")).filter(|_| is_in_place);
                let tensor = turned(tensor, atom.image.rotation, reciprocal);
                let tensor: Vec<_> = TENSOR.into_iter().zip(tensor).collect();
                let _ = writeln!(tensors, "{label} {}", tied(&tensor, own, least).join(" "));
            }
            if !self
                .moved
                .arrows
                .iter()
                .any(|arrow| arrow.site == site.label)
            {
                continue;
            }
            let p = std::array::from_fn(|i| atom.image.position[i] + atom.cell[i] as f64);
            let moment = self.moved.moment(&site.label, p);
            let is_named = |(of, at, _): &&(String, [f64; 3], String)| {
                *of == site.label && !apart(*at, p) && self.cells == [1; 3]
            };
            let name = named.iter().find(is_named).map(|(.., name)| name);
            let own = |axis: &str| esd(&format!("{}/{axis}", name?));
            let zero = |value: f64| if value.abs() < 1.0e-9 { 0.0 } else { value };
            let moment = ["mx", "my", "mz"].into_iter().zip(moment.map(zero));
            let moment = tied(&moment.collect::<Vec<_>>(), own, least);
            let _ = writeln!(moments, "{label} {}", moment.join(" "));
        }
        if !tensors.is_empty() {
            *text += "loop_\n_atom_site_aniso_label\n";
            for index in TENSOR {
                let _ = writeln!(text, "_atom_site_aniso_U_{index}");
            }
            *text += &tensors;
        }
        *text += "loop_\n_atom_site_moment.label\n_atom_site_moment.crystalaxis_x\n\
                  _atom_site_moment.crystalaxis_y\n_atom_site_moment.crystalaxis_z\n";
        *text += &moments;
    }
}

/// `esd` and `volume_esd` as [`cif::write`] takes them.
pub(crate) fn write(
    phase: &Phase,
    volume_esd: Option<f64>,
    esd: impl Fn(&str) -> Option<f64>,
) -> Result<String, String> {
    let name = &phase.name;
    if phase.modulated.is_some() {
        return Err(format!(
            "{name}: a modulated phase needs a superspace group, which is not written; `braggfit draw` \
             writes the atoms of some of its cells as magnetic CIF"
        ));
    }
    let mut arrows = arrows::moments(phase)?;
    let longest = arrows.iter().flat_map(|arrow| &arrow.waves);
    let longest = longest.flat_map(|(_, own)| own.real.into_iter().chain(own.imaginary));
    let longest = longest.map(f64::abs).fold(0.0, f64::max);
    if longest < 1.0e-9 {
        return Err(format!("{name} has no magnetic moments"));
    }
    let cells = {
        let all: Vec<&Arrow> = arrows.iter().collect();
        [0, 1, 2].map(|axis| repeat(&all, axis))
    };
    let mut waves: Vec<[f64; 3]> = Vec::new();
    for arrow in &mut arrows {
        arrow.waves.retain(|(_, own)| seen(own));
        for (k, _) in &mut arrow.waves {
            let whole: [f64; 3] =
                std::array::from_fn(|i| (k[i] * cells[i] as f64).round() / cells[i] as f64);
            if (0..3).any(|i| (whole[i] - k[i]).abs() * cells[i] as f64 > 10.0 * SAME) {
                return Err(format!(
                    "{name}: the wave of {} does not repeat within 12 cells and needs a superspace \
                     group, which is not written; `braggfit draw` writes the atoms of some of its cells \
                     as magnetic CIF",
                    k.map(number).join(" ")
                ));
            }
            *k = whole;
            if !waves.contains(k) {
                waves.push(*k);
            }
        }
    }
    let sites = phase.sites();
    let images: Vec<_> = sites.iter().map(|site| images(phase, site.xyz)).collect();
    let [a, b, c, ..] = phase.cell();
    let moved = Moved {
        arrows: &arrows,
        cells,
        lengths: [a, b, c],
        tolerance: ALIKE * longest,
    };
    let (translations, others) = moved.group(phase);
    let named = named(phase);
    let mut own = Written {
        phase,
        facts: Facts::of(phase)?,
        cells,
        waves,
        translations,
        others,
        atoms: Vec::new(),
        moved,
    };
    own.atoms = own.atoms(&images, &named);
    let (counts, moments): (Vec<usize>, usize) = {
        let has = |atom: &&Atom<'_>| {
            let p = std::array::from_fn(|i| atom.image.position[i] + atom.cell[i] as f64);
            let moment = own.moved.moment(&sites[atom.site].label, p);
            moment.iter().any(|m| m.abs() > own.moved.tolerance)
        };
        let counts = own.atoms.iter().map(|atom| atom.count).collect();
        (counts, own.atoms.iter().filter(has).count())
    };
    let mut all = own.translations.iter().chain(&own.others);
    if !all.all(|own| own.is_readable(cells)) {
        return Ok(own.block(&esd, volume_esd, &named, 12));
    }
    let mut problem = "atoms leave their special positions".to_owned();
    for least in [0, 12] {
        let text = own.block(&esd, volume_esd, &named, least);
        match braggfit_pcr::magnetic_cif(name, &text) {
            Ok(read) => {
                let found = match read.phase.magnetic.as_ref().map(|own| &own.moments) {
                    Some(Moments::Atoms(atoms)) => atoms.len(),
                    _ => 0,
                };
                if found >= moments && cif::orbits(&read.phase)? == counts {
                    return Ok(text);
                }
            }
            Err(error) => problem = error.to_string(),
        }
    }
    Err(format!("the magnetic CIF would not be readable: {problem}"))
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use braggfit_engine::{FourierMoment, Magnetic, MagneticAtom};

    use super::*;

    #[test]
    fn esds_follow_the_cell_and_belong_to_moments_of_k_zero() {
        let text = "data_t\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 5\n\
                    _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                    _symmetry_space_group_name_H-M 'P 4/m m m'\nloop_\n_atom_site_label\n\
                    _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                    _atom_site_fract_z\nMn Mn 0 0 0\nO O 0.5 0.5 0.2\n";
        let mut phase = Phase::from_cif_text("t", Arc::from(text)).unwrap();
        let esd = |name: &str| match name {
            "a" => Some(0.001),
            "c" => Some(0.002),
            "O/z" => Some(0.004),
            "m/mz" => Some(0.02),
            _ => None,
        };
        let mut lines = |k: f64| {
            phase.magnetic = Some(Magnetic {
                nuclear: true,
                waves: vec![[0.0, 0.0, k]],
                operations: Vec::new(),
                moments: Moments::Atoms(vec![MagneticAtom {
                    name: "m".into(),
                    site: "Mn".into(),
                    image: "x,y,z".into(),
                    multipoles: Vec::new(),
                    form_factor: braggfit_project::magnetic::constant(),
                    moments: vec![FourierMoment {
                        real: [0.0, 0.0, 3.0],
                        imaginary: [0.0; 3],
                    }],
                    form: braggfit_engine::MomentForm::Components,
                }]),
            });
            write(&phase, None, esd).unwrap()
        };
        let one = lines(0.0);
        for wanted in [
            "_cell_length_c 5.000(2)",
            "O O 0.5 0.5 0.200(4)",
            "Mn 0 0 3.00(2)",
        ] {
            assert!(one.contains(wanted), "{wanted}: {one}");
        }
        let two = lines(0.5);
        for wanted in [
            "_cell_length_c 10.000(4)",
            "O O 0.5 0.5 0.100(2)",
            "Mn 0 0 3\n",
        ] {
            assert!(two.contains(wanted), "{wanted}: {two}");
        }
    }
}
