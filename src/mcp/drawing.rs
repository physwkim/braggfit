//! Files for programs that draw structures: VESTA (Momma & Izumi, J. Appl. Cryst. 44 (2011) 1272),
//! FullProf Studio, SCHAKAL, STRUPLO, and those that read magnetic CIF (Perez-Mato et al., Annu.
//! Rev. Mater. Res. 45 (2015) 217).

mod schakal;
mod struplo;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use crate::engine::{Coordination, FourierMoment, Image, Phase};
use crate::project::Project;
use crate::project::arrows::{self, Arrow};
use crate::project::numbers::number;
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;

use crate::mcp::cif::{data_name, element, quoted};
use crate::mcp::structure::shapes::turning;
use crate::mcp::structure::{Alone, Mode, alone};
use crate::mcp::view::shown;
use crate::mcp::{magnetic, polyhedra};

/// Most cells along an axis that are drawn unless more are asked for.
const REPEAT: usize = 12;
const MOST_ATOMS: usize = 100_000;
/// Å of the longest arrow when no length is asked for.
pub(crate) const LONGEST: f64 = 2.0;
pub(crate) const SAME: f64 = 1.0e-4;
/// Å or degrees.
const SAME_CELL: f64 = 1.0e-3;
/// Å from an atom to the maximum of a map that is its peak.
const NEAR: f64 = 0.5;
/// Told apart by people who do not see all colours: Okabe & Ito (2008).
const COLORS: [[u8; 3]; 7] = [
    [0, 114, 178],
    [230, 159, 0],
    [0, 158, 115],
    [204, 121, 167],
    [86, 180, 233],
    [240, 228, 66],
    [213, 94, 0],
];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Arrows {
    /// Magnetic moments.
    Moments,
    /// From the average position of an atom of a modulated phase to where its waves put it.
    Displacements,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Look {
    /// Cells along a, b and c; those after which the waves repeat if left out.
    pub cells: Option<[usize; 3]>,
    /// The moments, if there are any, if left out.
    pub arrows: Option<Arrows>,
    /// Å for a moment of 1 μ_B, or for a displacement of 1 Å.
    pub length: Option<f64>,
    /// Bonds from the centres to the corners, and polyhedra when a centre is named.
    pub bonds: Option<Coordination>,
    /// For VESTA: the name of a map of one cell, a .grd file in the folder of the drawing.
    pub map: Option<String>,
    /// For FullProf Studio: ellipses that the moments of single waves go round.
    pub envelopes: bool,
    /// The magnetic domain whose moments are drawn, from 1; the first if left out.
    pub domain: Option<usize>,
    /// What this alone does to the atoms, in place of the structure of the model.
    pub mode: Option<Mode>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Drawing {
    pub revision: u64,
    pub text: String,
    pub about: String,
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Vesta,
    Studio,
    MagneticCif,
    Schakal,
    Struplo,
}

impl Kind {
    fn of(path: &Path) -> Result<Self, String> {
        let ending = path.extension().and_then(|own| own.to_str());
        match ending.map(str::to_ascii_lowercase).as_deref() {
            Some("vesta") => Ok(Self::Vesta),
            Some("fst") => Ok(Self::Studio),
            Some("mcif") => Ok(Self::MagneticCif),
            Some("sch") => Ok(Self::Schakal),
            Some("dat") => Ok(Self::Struplo),
            _ => Err(
                "the path of a drawing ends in .vesta, in .fst for FullProf Studio, in .mcif, in \
                 .sch for SCHAKAL or in .dat for STRUPLO"
                    .into(),
            ),
        }
    }

    fn has_arrows(self) -> bool {
        !matches!(self, Self::Schakal | Self::Struplo)
    }
}

struct Map {
    name: String,
    /// Of the surface that is drawn.
    level: f64,
    /// What it encloses and what it does not.
    about: String,
}

/// An atom of the first cell.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Atom {
    pub(crate) label: String,
    /// What brings the atom of the list here.
    pub(crate) image: Image,
    pub(crate) element: String,
    pub(crate) position: [f64; 3],
    pub(crate) occupancy: f64,
    pub(crate) u_iso: f64,
    /// 11, 22, 33, 23, 13, 12
    pub(crate) u_aniso: Option<[f64; 6]>,
    pub(crate) arrow: Option<Arrow>,
    pub(crate) shift: Option<Arrow>,
}

/// A label with spaces would count as two entries of a line.
fn word(label: &str) -> String {
    label.split_whitespace().collect::<Vec<_>>().join("_")
}

pub(crate) fn apart(a: [f64; 3], b: [f64; 3]) -> bool {
    (0..3).any(|i| {
        let between = a[i] - b[i];
        (between - between.round()).abs() > SAME
    })
}

pub(crate) fn first(x: f64) -> f64 {
    let own = x - (x + 0.5 * SAME).floor();
    if own.abs() < 1.0e-9 { 0.0 } else { own }
}

const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)];

/// U_ij, which counts in lengths of the reciprocal axes, of the atom that `rotation` makes.
pub(crate) fn turned(u: [f64; 6], rotation: [[i32; 3]; 3], reciprocal: [f64; 3]) -> [f64; 6] {
    let mut beta = [[0.0; 3]; 3];
    for ((i, j), own) in PAIRS.into_iter().zip(u) {
        beta[i][j] = own * reciprocal[i] * reciprocal[j];
        beta[j][i] = beta[i][j];
    }
    PAIRS.map(|(i, j)| {
        let mut sum = 0.0;
        for k in 0..3 {
            for l in 0..3 {
                sum += f64::from(rotation[i][k] * rotation[j][l]) * beta[k][l];
            }
        }
        sum / (reciprocal[i] * reciprocal[j])
    })
}

/// Lengths of a*, b* and c* but for a common factor.
pub(crate) fn reciprocal(cell: [f64; 6]) -> [f64; 3] {
    [0, 1, 2].map(|i| cell[i + 3].to_radians().sin() / cell[i])
}

pub(crate) fn atoms(phase: &Phase, moments: &[Arrow], shifts: &[Arrow]) -> Vec<Atom> {
    let reciprocal = reciprocal(phase.cell());
    let group = phase.space_group();
    let mut all: Vec<Atom> = Vec::new();
    for site in phase.sites() {
        let start = all.len();
        for operation in group.operations() {
            let (rotation, translation) = (operation.rotation(), operation.translation());
            let moved: [f64; 3] = std::array::from_fn(|i| {
                let turned: f64 = (0..3)
                    .map(|j| f64::from(rotation[i][j]) * site.xyz[j])
                    .sum();
                let moved = translation[i];
                turned + moved.numerator() as f64 / moved.denominator() as f64
            });
            let position = moved.map(first);
            if all[start..]
                .iter()
                .any(|own| !apart(own.position, position))
            {
                continue;
            }
            let of = |arrows: &[Arrow]| {
                let own =
                    |arrow: &&Arrow| arrow.site == site.label && !apart(arrow.position, position);
                arrows.iter().find(own).cloned()
            };
            let u_aniso = site.u_aniso.map(|u| turned(u, rotation, reciprocal));
            let (mut image, from) = match apart(site.xyz, position) {
                true => (Image::moved(&site.label, operation, [0; 3]), moved),
                false => (Image::new(&site.label), site.xyz),
            };
            for (i, own) in image.translation.iter_mut().enumerate() {
                *own += (position[i] - from[i]).round();
            }
            all.push(Atom {
                label: word(&site.label),
                image,
                element: element(&site.element),
                position,
                occupancy: site.occupancy,
                u_iso: site.u_iso.unwrap_or(0.0),
                u_aniso,
                arrow: of(moments),
                shift: of(shifts),
            });
        }
    }
    all
}

/// Of the atom at `position`, which may be a cell beside that of its arrow, in the cell `r`.
pub(crate) fn arrow_at(arrow: &Arrow, position: [f64; 3], r: [f64; 3]) -> [f64; 3] {
    arrow.at([0, 1, 2].map(|i| r[i] + (position[i] - arrow.position[i]).round()))
}

pub(crate) fn seen(moment: &FourierMoment) -> bool {
    (moment.real.iter().chain(&moment.imaginary)).any(|component| component.abs() > 1.0e-9)
}

/// The fewest cells after which every wave is nearest to where it began.
pub(crate) fn repeat(arrows: &[&Arrow], axis: usize) -> usize {
    let waves = arrows.iter().flat_map(|arrow| &arrow.waves);
    let numbers: Vec<f64> = (waves.filter(|(_, own)| seen(own)))
        .map(|(k, _)| k[axis])
        .collect();
    let off = |cells: usize| {
        let each = numbers.iter().map(|k| k * cells as f64);
        each.map(|turns| (turns - turns.round()).abs())
            .fold(0.0, f64::max)
    };
    (2..=REPEAT).fold(1, |best, cells| {
        if off(cells) < off(best) - SAME {
            cells
        } else {
            best
        }
    })
}

struct Bond {
    from: String,
    to: String,
    longest: f64,
}

struct Scene<'a> {
    phase: &'a Phase,
    atoms: Vec<Atom>,
    cells: [usize; 3],
    arrows: Option<Arrows>,
    length: f64,
    bonds: Vec<Bond>,
    /// Labels of the atoms in the middle of polyhedra.
    centres: Vec<String>,
    map: Option<Map>,
    envelopes: bool,
}

/// An atom of one of the cells drawn.
struct Drawn<'a> {
    atom: &'a Atom,
    /// In parts of the large cell.
    position: [f64; 3],
    arrow: Option<[f64; 3]>,
}

impl Atom {
    fn shown(&self, arrows: Option<Arrows>) -> Option<&Arrow> {
        match arrows? {
            Arrows::Moments => self.arrow.as_ref(),
            Arrows::Displacements => self.shift.as_ref(),
        }
    }
}

impl Scene<'_> {
    fn elements(&self) -> Vec<&str> {
        let mut all: Vec<&str> = Vec::new();
        for atom in &self.atoms {
            if !all.contains(&atom.element.as_str()) {
                all.push(&atom.element);
            }
        }
        all
    }

    fn color(&self, element: &str) -> [u8; 3] {
        let place = self.elements().iter().position(|own| *own == element);
        COLORS[place.unwrap_or(0) % COLORS.len()]
    }

    /// Every atom where its waves put it, or at its average position under an arrow that shows
    /// this.
    fn drawn(&self) -> Vec<Drawn<'_>> {
        let cell = self.phase.cell();
        let mut all = Vec::new();
        for atom in &self.atoms {
            for x in 0..self.cells[0] {
                for y in 0..self.cells[1] {
                    for z in 0..self.cells[2] {
                        let r = [x, y, z].map(|n| n as f64);
                        let moved = match (&atom.shift, self.arrows) {
                            (None, _) | (_, Some(Arrows::Displacements)) => [0.0; 3],
                            (Some(shift), _) => arrow_at(shift, atom.position, r),
                        };
                        let position = std::array::from_fn(|i| {
                            let place = atom.position[i] + r[i] + moved[i] / cell[i];
                            place / self.cells[i] as f64
                        });
                        let arrow = atom.shown(self.arrows);
                        let arrow = arrow.map(|own| arrow_at(own, atom.position, r));
                        all.push(Drawn {
                            atom,
                            position,
                            arrow,
                        });
                    }
                }
            }
        }
        all
    }

    fn cell(&self) -> [f64; 6] {
        let mut cell = self.phase.cell();
        for (length, cells) in cell.iter_mut().zip(self.cells) {
            *length *= cells as f64;
        }
        cell
    }

    fn vesta(&self) -> String {
        const VIEW: &str = "TRANM 0\n 0.000000  0.000000  0.000000  1  0  0   0  1  0   0  0  1\n\
             LTRANSL\n -1\n 0.000000  0.000000  0.000000  0.000000  0.000000  0.000000\n\
             LORIENT\n -1   0   0   0   0\n 1.000000  0.000000  0.000000  1.000000  0.000000  0.000000\n \
             0.000000  0.000000  1.000000  0.000000  0.000000  1.000000\n\
             LMATRIX\n 1.000000  0.000000  0.000000  0.000000\n 0.000000  1.000000  0.000000  0.000000\n \
             0.000000  0.000000  1.000000  0.000000\n 0.000000  0.000000  0.000000  1.000000\n \
             0.000000  0.000000  0.000000\n";
        let mut text = String::from("#VESTA_FORMAT_VERSION 3.5.4\n\n\nCRYSTAL\n\nTITLE\n");
        // The name could be a word that starts a section.
        let _ = writeln!(text, "phase {}\n", self.phase.name);
        if let Some(Map { name, .. }) = &self.map {
            let _ = writeln!(text, "IMPORT_DENSITY 1\n+1.000000 {name}\n");
        }
        text += "GROUP\n1 1 P 1\nSYMOP\n 0.000000  0.000000  0.000000  1  0  0   0  1  0   0  0  1   1\n \
                 -1.0 -1.0 -1.0  0 0 0  0 0 0  0 0 0\n";
        text += VIEW;
        let [a, b, c, alpha, beta, gamma] = self.cell();
        let _ = writeln!(
            text,
            "CELLP\n {a:.6} {b:.6} {c:.6} {alpha:.6} {beta:.6} {gamma:.6}\n \
             0.000000 0.000000 0.000000 0.000000 0.000000 0.000000"
        );
        let drawn = self.drawn();
        text += "STRUC\n";
        for (number, own) in drawn.iter().enumerate() {
            let Atom {
                label,
                element,
                occupancy,
                ..
            } = own.atom;
            let [x, y, z] = own.position;
            let _ = writeln!(
                text,
                " {} {element} {label} {occupancy:.4} {x:.6} {y:.6} {z:.6} 1a 1\n \
                 0.000000 0.000000 0.000000 0.00",
                number + 1
            );
        }
        text += " 0 0 0 0 0 0 0\nTHERI 1\n";
        for (number, own) in drawn.iter().enumerate() {
            let Atom { label, u_iso, .. } = own.atom;
            let _ = writeln!(text, " {} {label} {u_iso:.6}", number + 1);
        }
        text += " 0 0 0\n";
        if drawn.iter().any(|own| own.atom.u_aniso.is_some()) {
            text += "THERT 0\nTHERM\n";
            for (number, own) in drawn.iter().enumerate() {
                let [u11, u22, u33, u23, u13, u12] = own.atom.u_aniso.unwrap_or_default();
                let _ = writeln!(
                    text,
                    " {} {} {u11:.6} {u22:.6} {u33:.6} {u12:.6} {u13:.6} {u23:.6}",
                    number + 1,
                    own.atom.label
                );
            }
            text += " 0 0 0 0 0 0 0 0\n";
        }
        text += "SHAPE\n 0 0 0 0 0.000000 0 192 192 192 192\n\
                 BOUND\n 0 1 0 1 0 1\n 0 0 0 0 0\nSBOND\n";
        for (number, bond) in self.bonds.iter().enumerate() {
            let solid = u8::from(!self.centres.is_empty());
            let Bond { from, to, longest } = bond;
            let _ = writeln!(
                text,
                " {} {from} {to} 0.00000 {longest:.5} 0 1 {solid} 0 1 0.250 2.000 127 127 127",
                number + 1
            );
        }
        text += " 0 0 0 0\nSITET\n";
        for (number, own) in drawn.iter().enumerate() {
            let Atom { label, element, .. } = own.atom;
            let [r, g, b] = self.color(element);
            let _ = writeln!(
                text,
                " {} {label} 0.8000 {r} {g} {b} {r} {g} {b} 204 0",
                number + 1
            );
        }
        text += " 0 0 0 0 0 0\nVECTR\n";
        let polar = u8::from(self.arrows == Some(Arrows::Displacements));
        let mut styles = String::new();
        let arrows = drawn.iter().enumerate();
        let arrows = arrows.filter_map(|(atom, own)| Some((atom + 1, own.arrow?)));
        for (number, (atom, [x, y, z])) in arrows.enumerate() {
            let number = number + 1;
            let _ = writeln!(
                text,
                " {number} {x:.5} {y:.5} {z:.5} {polar}\n {atom} 0 0 0 0\n 0 0 0 0 0"
            );
            let _ = writeln!(styles, " {number} 0.250 213 94 0 1");
        }
        let _ = writeln!(text, " 0 0 0 0 0\nVECTT\n{styles} 0 0 0 0 0");
        text += "SPLAN\n 0 0 0 0\nLBLAT\n -1\nLBLSP\n -1\nDLATM\n -1\nDLBND\n -1\nDLPLY\n -1\n\
                 PLN2D\n 0 0 0 0\n";
        if let Some(Map { level, .. }) = &self.map {
            let _ = writeln!(text, "ISURF\n 1 1 {level:.6} 255 255 0 127 255\n 0 0 0 0");
        }
        text += "ATOMT\n";
        for (number, element) in self.elements().iter().enumerate() {
            let [r, g, b] = self.color(element);
            let _ = writeln!(
                text,
                " {} {element} 0.8000 {r} {g} {b} {r} {g} {b} 204",
                number + 1
            );
        }
        let model = if self.centres.is_empty() { 0 } else { 2 };
        let _ = writeln!(
            text,
            " 0 0 0 0 0 0\n\nSTYLE\nDISPF 37753794\nMODEL {model} 1 0\nSURFS 0 1 1\n\
             SECTS 32 1\nFORMS 0 1\nATOMS 0 0 1\nBONDS 1\nPOLYS 1\nVECTS {:.6}",
            self.length
        );
        text
    }

    /// One cell with the waves themselves, which the program follows from cell to cell.
    fn studio(&self) -> String {
        let mut text = format!("! {}\nSPACEG P 1\nCELL", self.phase.name);
        for number in self.phase.cell() {
            let _ = write!(text, " {number:.6}");
        }
        let _ = write!(text, " DISPLAY MULTIPLE\nBOX");
        for cells in self.cells {
            let _ = write!(text, " -0.05 {:.2}", cells as f64 + 0.05);
        }
        text.push('\n');
        let mut lines = String::new();
        let mut waves: Vec<[f64; 3]> = Vec::new();
        for (number, atom) in self.atoms.iter().enumerate() {
            let Atom {
                label,
                element,
                position: [x, y, z],
                ..
            } = atom;
            let name = format!("{label}_{}", number + 1);
            let [r, g, b] = self.color(element).map(|part| f64::from(part) / 255.0);
            let _ = writeln!(
                text,
                "ATOM {name} {element} {x:.6} {y:.6} {z:.6} COLOR {r:.3} {g:.3} {b:.3} 1"
            );
            let Some(arrow) = atom.shown(self.arrows) else {
                continue;
            };
            let own: Vec<_> = arrow.waves.iter().filter(|(_, own)| seen(own)).collect();
            if own.is_empty() {
                continue;
            }
            let _ = writeln!(
                lines,
                "MATOM {name} {element} {x:.6} {y:.6} {z:.6} SCALE {:.4} GROUP{}",
                self.length,
                if self.envelopes && goes_round(arrow) {
                    format!(
                        " ENVELOP ENVELOPCOL {r:.3} {g:.3} {b:.3} 0.50 \
                         EDGE EDGECOL {r:.3} {g:.3} {b:.3} 1 RADIUS 2.00"
                    )
                } else {
                    String::new()
                }
            );
            for (k, moment) in own {
                let known = waves.iter().position(|wave| wave == k);
                let wave = known.unwrap_or_else(|| {
                    waves.push(*k);
                    waves.len() - 1
                });
                let _ = write!(lines, "SKP {} 1", wave + 1);
                let turns = arrow_turns(arrow, atom.position, *k);
                let (sine, cosine) = (std::f64::consts::TAU * turns).sin_cos();
                let real = |i: usize| moment.real[i] * cosine + moment.imaginary[i] * sine;
                let imaginary = |i: usize| moment.imaginary[i] * cosine - moment.real[i] * sine;
                for number in [0, 1, 2]
                    .map(real)
                    .into_iter()
                    .chain([0, 1, 2].map(imaginary))
                {
                    let _ = write!(lines, " {number:.5}");
                }
                lines += " 0.00000\n";
            }
        }
        for Bond { from, to, longest } in &self.bonds {
            let _ = writeln!(text, "CONN {from} {to} 0 {longest:.5}");
        }
        for (number, atom) in self.atoms.iter().enumerate() {
            if self.centres.contains(&atom.label) {
                let _ = writeln!(text, "POLY {}_{}", atom.label, number + 1);
            }
        }
        if waves.is_empty() {
            return text;
        }
        if self.arrows == Some(Arrows::Displacements) {
            text += "ARROW_DISP\n";
        }
        text += "{\nLATTICE P\n";
        for [x, y, z] in waves {
            let _ = writeln!(text, "K {x:.6} {y:.6} {z:.6}");
        }
        text + "SYMM x,y,z\nMSYM u,v,w,0.0\n" + &lines + "}\n"
    }

    fn magnetic_cif(&self) -> String {
        let mut text = format!("data_{}\n", data_name(&self.phase.name));
        let names = [
            "length_a",
            "length_b",
            "length_c",
            "angle_alpha",
            "angle_beta",
            "angle_gamma",
        ];
        for (name, number) in names.into_iter().zip(self.cell()) {
            let _ = writeln!(text, "_cell_{name} {number:.6}");
        }
        text += "loop_\n_space_group_symop_magn_operation.id\n_space_group_symop_magn_operation.xyz\n\
                 1 x,y,z,+1\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
                 _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
                 _atom_site_U_iso_or_equiv\n";
        let mut moments = String::new();
        let mut tensors = String::new();
        for (number, own) in self.drawn().iter().enumerate() {
            let Atom {
                label,
                element,
                occupancy,
                u_iso,
                u_aniso,
                ..
            } = own.atom;
            let label = quoted(&format!("{label}_{}", number + 1));
            let [x, y, z] = own.position;
            let _ = writeln!(
                text,
                "{label} {element} {x:.6} {y:.6} {z:.6} {occupancy:.4} {u_iso:.6}"
            );
            if let Some([x, y, z]) = own.arrow {
                let _ = writeln!(moments, "{label} {x:.5} {y:.5} {z:.5}");
            }
            if let Some([u11, u22, u33, u23, u13, u12]) = u_aniso {
                let _ = writeln!(
                    tensors,
                    "{label} {u11:.6} {u22:.6} {u33:.6} {u23:.6} {u13:.6} {u12:.6}"
                );
            }
        }
        if !tensors.is_empty() {
            text += "loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n\
                     _atom_site_aniso_U_22\n_atom_site_aniso_U_33\n_atom_site_aniso_U_23\n\
                     _atom_site_aniso_U_13\n_atom_site_aniso_U_12\n";
            text += &tensors;
        }
        if !moments.is_empty() {
            text += "loop_\n_atom_site_moment.label\n_atom_site_moment.crystalaxis_x\n\
                     _atom_site_moment.crystalaxis_y\n_atom_site_moment.crystalaxis_z\n";
        }
        text + &moments
    }
}

/// Of the wave `k` from the cell of the arrow to that of the atom at `position`.
fn arrow_turns(arrow: &Arrow, position: [f64; 3], k: [f64; 3]) -> f64 {
    let cells = (0..3).map(|i| k[i] * (position[i] - arrow.position[i]).round());
    cells.sum()
}

/// Whether the moment turns by one wave alone, the only case that FullProf Studio has an ellipse for.
fn goes_round(arrow: &Arrow) -> bool {
    let waves = arrow.waves.iter().filter(|(_, own)| seen(own));
    waves.count() == 1 && turning(arrow, |own| own).is_some()
}

/// The length along axes that are not at right angles.
fn size(cell: [f64; 6], [x, y, z]: [f64; 3]) -> f64 {
    let [alpha, beta, gamma] = [cell[3], cell[4], cell[5]].map(|angle| angle.to_radians().cos());
    let mixed = y * z * alpha + x * z * beta + x * y * gamma;
    (x * x + y * y + z * z + 2.0 * mixed).max(0.0).sqrt()
}

/// A map on a grid, whatever the order of its values.
pub(crate) struct Points<'a> {
    /// Of the phase.
    pub(crate) cell: [f64; 6],
    /// How many of them the map holds along a, b and c.
    pub(crate) cells: [usize; 3],
    pub(crate) size: [usize; 3],
    pub(crate) at: &'a dyn Fn([usize; 3]) -> f32,
}

/// Places in the cell of the phase and heights of what is above 0 and above all points around it.
fn maxima(map: &Points<'_>) -> Vec<([f64; 3], f64)> {
    let [nx, ny, nz] = map.size;
    let at = |x: usize, y: usize, z: usize| (map.at)([x, y, z]);
    let around = |i: usize, n: usize| [(i + n - 1) % n, i, (i + 1) % n];
    let mut found = Vec::new();
    for x in 0..nx {
        for y in 0..ny {
            for z in 0..nz {
                let own = at(x, y, z);
                let highest = || {
                    around(x, nx).iter().all(|x| {
                        let mut ys = around(y, ny).into_iter();
                        ys.all(|y| around(z, nz).iter().all(|z| at(*x, y, *z) <= own))
                    })
                };
                if own > 0.0 && highest() {
                    let own = f64::from(own);
                    let place = std::array::from_fn(|axis| {
                        let step = map.cells[axis] as f64 / map.size[axis] as f64;
                        [x, y, z][axis] as f64 * step
                    });
                    found.push((place, own));
                }
            }
        }
    }
    found
}

/// What VESTA gives a map by itself, ⟨|ρ|⟩ + 2σ(|ρ|).
pub(crate) fn plain_level(values: &[f32]) -> f64 {
    let count = values.len() as f64;
    let sizes = || values.iter().map(|own| f64::from(own.abs()));
    let mean = sizes().sum::<f64>() / count;
    let spread = sizes().map(|own| (own - mean).powi(2)).sum::<f64>() / count;
    mean + 2.0 * spread.sqrt()
}

/// Halfway from the highest maximum at no atom to the lowest atom above it. A map without peaks at
/// atoms has the plain level.
pub(crate) fn surface(map: &Points<'_>, atoms: &[Atom]) -> (f64, String) {
    let mut peaks = vec![0.0_f64; atoms.len()];
    let mut elsewhere = 0.0_f64;
    for (place, height) in maxima(map) {
        let mut free = true;
        for (atom, peak) in atoms.iter().zip(&mut peaks) {
            let between: [f64; 3] = std::array::from_fn(|i| {
                let own = place[i] - atom.position[i];
                (own - own.round()) * map.cell[i]
            });
            if size(map.cell, between) < NEAR {
                *peak = peak.max(height);
                free = false;
            }
        }
        if free {
            elsewhere = elsewhere.max(height);
        }
    }
    let lowest = (peaks.iter().copied()).filter(|peak| *peak > elsewhere);
    let lowest = lowest.fold(f64::INFINITY, f64::min);
    if lowest.is_infinite() {
        let [nx, ny, nz] = map.size;
        let all = (0..nx).flat_map(|x| (0..ny).flat_map(move |y| (0..nz).map(move |z| [x, y, z])));
        let level = plain_level(&all.map(map.at).collect::<Vec<_>>());
        return (level, "no atom stands out of the map".into());
    }
    let level = f64::midpoint(elsewhere, lowest);
    let mut outside: Vec<String> = Vec::new();
    for (atom, peak) in atoms.iter().zip(&peaks) {
        let own = match *peak {
            peak if peak > level => continue,
            0.0 => format!("{} without a peak", atom.label),
            peak => format!("{} with a peak of {peak:.3}", atom.label),
        };
        if !outside.contains(&own) {
            outside.push(own);
        }
    }
    let left = if outside.is_empty() {
        "it encloses every atom".to_owned()
    } else {
        format!("it leaves out {}", outside.join(", "))
    };
    (
        level,
        format!("{left}; the highest maximum at no atom is {elsewhere:.3}"),
    )
}

fn map(folder: &Path, name: &str, cell: [f64; 6], atoms: &[Atom]) -> Result<Map, String> {
    let own = Path::new(name);
    let grid = own
        .extension()
        .is_some_and(|end| end.eq_ignore_ascii_case("grd"));
    if !grid || own.file_name() != Some(own.as_os_str()) || name.contains(char::is_whitespace) {
        return Err(format!(
            "{name}: the map of a drawing is named without its folder, which is that of the \
             drawing, has no spaces in its name and ends in .grd"
        ));
    }
    let path = folder.join(name);
    let told = |error: String| format!("{}: {error}", path.display());
    let text = crate::io::text(&path).map_err(|error| told(error.to_string()))?;
    let grid = crate::io::Grid::parse(&text).map_err(told)?;
    if (grid.cell.iter().zip(cell)).any(|(one, other)| (one - other).abs() > SAME_CELL) {
        return Err(told("the map is of another cell than the phase".into()));
    }
    let [_, ny, nz] = grid.size;
    let points = Points {
        cell: grid.cell,
        cells: [1; 3],
        size: grid.size,
        at: &|[x, y, z]| grid.values[(x * ny + y) * nz + z],
    };
    let (level, about) = surface(&points, atoms);
    Ok(Map {
        name: name.to_owned(),
        level,
        about,
    })
}

/// Of `phase`, which may be left out when there is only one; the kind of file is that of `path`.
pub fn drawing(
    project: &Project,
    revision: Option<u64>,
    phase: Option<&str>,
    look: &Look,
    path: &Path,
) -> Result<Drawing, String> {
    let snapshot = shown(project, revision)?;
    let own = match &look.mode {
        None => {
            let phase = magnetic::phase(&snapshot, phase)?;
            let domain = (look.domain).map(|number| arrows::domain(&snapshot, &phase.name, number));
            Alone::model(phase, domain.transpose()?.as_ref())?
        }
        Some(_) if look.bonds.is_some() || look.map.is_some() => {
            return Err(
                "bonds, polyhedra and maps are of the structure of the model, not of one mode"
                    .into(),
            );
        }
        Some(mode) => alone(&snapshot, &BTreeMap::new(), phase, mode)?,
    };
    let phase = &own.phase;
    let (text, about) = drawn(&own, look, path, |asked| {
        polyhedra::polyhedra(project, revision, Some(&phase.name), asked, None)
    })?;
    Ok(Drawing {
        revision: snapshot.revision,
        text,
        about,
    })
}

/// The text of the file, and what it shows. `coordination` finds the bonds that are asked for.
pub(crate) fn drawn(
    own: &Alone,
    look: &Look,
    path: &Path,
    coordination: impl Fn(Coordination) -> Result<polyhedra::Shown, String>,
) -> Result<(String, String), String> {
    let kind = Kind::of(path)?;
    if look.cells.is_some_and(|cells| cells.contains(&0)) {
        return Err("at least one cell along each axis".into());
    }
    if look
        .length
        .is_some_and(|own| !(own.is_finite() && own > 0.0))
    {
        return Err("the length of the arrows must be above 0".into());
    }
    let Alone {
        phase,
        moments,
        shifts,
    } = own;
    let wanted = match look.arrows {
        Some(_) if !kind.has_arrows() => {
            return Err("a drawing for SCHAKAL or STRUPLO has no arrows".into());
        }
        None if look.mode.is_some() && kind == Kind::MagneticCif => {
            return Err("a magnetic CIF has no arrows but those of moments".into());
        }
        None if look.mode.is_some() && kind.has_arrows() && !shifts.is_empty() => {
            Some(Arrows::Displacements)
        }
        None if moments.is_empty() || !kind.has_arrows() => None,
        None => Some(Arrows::Moments),
        Some(Arrows::Moments) if moments.is_empty() => {
            return Err(format!("{} has no magnetic moments", phase.name));
        }
        Some(Arrows::Displacements) if shifts.is_empty() => {
            return Err(format!("no waves displace the atoms of {}", phase.name));
        }
        Some(Arrows::Displacements) if kind == Kind::MagneticCif => {
            return Err("a magnetic CIF has no arrows but those of moments".into());
        }
        given => given,
    };
    if look.domain.is_some() && wanted != Some(Arrows::Moments) {
        return Err("a magnetic domain is seen in a drawing of moments alone".into());
    }
    if look.envelopes {
        if kind != Kind::Studio || wanted != Some(Arrows::Moments) {
            return Err(
                "only a drawing of moments for FullProf Studio, in .fst, has envelopes".into(),
            );
        }
        if !moments.iter().any(goes_round) {
            return Err(format!(
                "no moment of {} goes round an ellipse by a single wave",
                phase.name
            ));
        }
    }
    let atoms = atoms(phase, moments, shifts);
    if atoms.is_empty() {
        return Err(format!("{} has no atoms to draw", phase.name));
    }
    let told: &[Arrow] = if kind.has_arrows() { moments } else { &[] };
    let waves: Vec<&Arrow> = told.iter().chain(shifts).collect();
    let cells = look.cells.unwrap_or_else(|| match look.map {
        Some(_) => [1; 3],
        None => [0, 1, 2].map(|axis| repeat(&waves, axis)),
    });
    let count = cells
        .iter()
        .try_fold(atoms.len(), |all, own| all.checked_mul(*own));
    if count.is_none_or(|count| count > MOST_ATOMS) {
        return Err(format!("more than {MOST_ATOMS} atoms: ask for fewer cells"));
    }
    let mut scene = Scene {
        phase,
        atoms,
        cells,
        arrows: wanted,
        length: 1.0,
        bonds: Vec::new(),
        centres: Vec::new(),
        map: None,
        envelopes: look.envelopes,
    };
    if let Some(name) = &look.map {
        if kind != Kind::Vesta {
            return Err("only a drawing for VESTA, in .vesta, takes a map".into());
        }
        if cells != [1; 3] {
            return Err("a map is of one cell: ask for 1 cell along each axis".into());
        }
        let folder = path.parent().unwrap_or(Path::new(""));
        scene.map = Some(map(folder, name, phase.cell(), &scene.atoms)?);
    }
    let longest = scene.drawn().into_iter().filter_map(|own| own.arrow);
    let longest = longest.fold(0.0, |most, arrow| size(phase.cell(), arrow).max(most));
    scene.length = match look.length {
        Some(length) => length,
        None if longest > 1.0e-9 => LONGEST / longest,
        None => 1.0,
    };
    if let Some(asked) = &look.bonds {
        let polyhedral = asked.centre.is_some();
        if kind == Kind::Struplo && !polyhedral {
            return Err("STRUPLO draws polyhedra and no bonds: name their centre".into());
        }
        let made = coordination(asked.clone())?;
        scene.bonds = (made.found.contacts.iter())
            .map(|own| Bond {
                from: element(&own.from),
                to: element(&own.to),
                longest: own.longest + 0.001,
            })
            .collect();
        if polyhedral {
            scene.centres = made.found.atoms.iter().map(|own| word(&own.atom)).collect();
        }
    }
    let [a, b, c] = cells;
    let mut about = format!("{} in {a} × {b} × {c} cells", phase.name);
    if let Some(arrows) = wanted {
        let (what, unit) = match arrows {
            Arrows::Moments => ("moments", "μB"),
            Arrows::Displacements => ("displacements", "Å"),
        };
        let _ = write!(about, ", {what} up to {longest:.3} {unit}");
    }
    if let Some(number) = look.domain {
        let _ = write!(about, ", magnetic domain {number}");
    }
    if !kind.has_arrows() && !moments.is_empty() {
        about += ", without its moments, which the file cannot hold";
    }
    if let Some(map) = &scene.map {
        let Map {
            name,
            level,
            about: told,
        } = map;
        let _ = write!(
            about,
            ", with the map {name}, its surface at {}: {told}",
            number(*level)
        );
    }
    let text = match kind {
        Kind::Vesta => scene.vesta(),
        Kind::Studio => scene.studio(),
        Kind::MagneticCif => scene.magnetic_cif(),
        Kind::Schakal => scene.schakal(),
        Kind::Struplo => scene.struplo(),
    };
    Ok((text, about))
}
