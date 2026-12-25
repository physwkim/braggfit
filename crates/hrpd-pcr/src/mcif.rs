//! Magnetic CIF, by the magnetic dictionary of the IUCr (`cif_mag.dic`): a cell that holds the
//! whole magnetic structure, its operations with time reversal, and moments in μ_B along unit
//! vectors parallel to the axes.

use std::fmt::Write as _;

use hrpd_engine::{
    EngineError, FourierMoment, Magnetic, MagneticAtom, MagneticFormFactor, Moments, Phase,
    RadialTerm, operation, space_group,
};
use hrpd_io::cif::{Table, Word, name, tables, with_esd, words};
use hrpd_magnetic::Operation;

use crate::shelx::{Refusal, Structure, cif_head};

const CELL: [&str; 6] = [
    "_cell_length_a",
    "_cell_length_b",
    "_cell_length_c",
    "_cell_angle_alpha",
    "_cell_angle_beta",
    "_cell_angle_gamma",
];
const OPERATION: &str = "_space_group_symop_magn_operation_xyz";
const CENTRING: &str = "_space_group_symop_magn_centering_xyz";
const LABEL: &str = "_atom_site_moment_label";
const COMPONENTS: [&str; 3] = [
    "_atom_site_moment_crystalaxis_x",
    "_atom_site_moment_crystalaxis_y",
    "_atom_site_moment_crystalaxis_z",
];
const REFUSED: [(&str, &str); 5] = [
    ("_space_group_symop_magn_ssg_", "a superspace group"),
    ("_cell_wave_vector_", "a modulation"),
    ("_atom_site_moment_fourier_", "a modulation"),
    ("_atom_site_fourier_wave_vector_", "a modulation"),
    (
        "_space_group_symop_magn_og_",
        "operations in the cell of the parent (the OG setting)",
    ),
];
/// Fraction of a cell within which an operation keeps an atom in its place: a third may be 0.333.
const NEAR: f64 = 2.0e-3;
/// Share of a moment that rounding in the file may put against the symmetry of its site.
const ASTRAY: f64 = 0.05;

pub(crate) fn is_magnetic(text: &str) -> bool {
    words(text).iter().filter_map(name).any(|own| {
        ["_space_group_symop_magn_", "_atom_site_moment_"]
            .iter()
            .any(|start| own.starts_with(start))
    })
}

struct Block<'w, 'a> {
    words: &'w [Word<'a>],
    tables: Vec<Table<'w, 'a>>,
}

impl<'w, 'a> Block<'w, 'a> {
    fn new(words: &'w [Word<'a>]) -> Self {
        Self {
            words,
            tables: tables(words),
        }
    }

    fn has(&self, start: &str) -> bool {
        let mut names = self.words.iter().filter_map(name);
        names.any(|own| own.starts_with(start))
    }

    /// The values of an item, whether it stands in a loop or alone.
    fn values(&self, item: &str) -> Result<Vec<&'a str>, String> {
        for table in &self.tables {
            if let Some(at) = table.names.iter().position(|own| own == item) {
                let width = table.names.len();
                if table.body.len() % width != 0 {
                    return Err(format!("the loop with {item} has rows of unequal length"));
                }
                let column = table.body.iter().skip(at).step_by(width);
                return Ok(column.map(|word| word.1).collect());
            }
        }
        let mut pairs = self.words.windows(2);
        let found = pairs.find(|pair| name(&pair[0]).as_deref() == Some(item));
        Ok(found.map(|pair| pair[1].1).into_iter().collect())
    }

    fn number(&self, item: &str) -> Result<f64, String> {
        let values = self.values(item)?;
        let word = values.first().ok_or(format!("{item} is missing"))?;
        number(item, word)
    }

    /// The tables of the atoms as they are.
    fn atoms(&self) -> String {
        let mut text = String::new();
        for table in &self.tables {
            let own = |item: &str| table.names.iter().any(|name| name == item);
            if !own("_atom_site_label") && !own("_atom_site_aniso_label") {
                continue;
            }
            text += "loop_\n";
            for name in &table.names {
                let _ = writeln!(text, "{name}");
            }
            for row in table.body.chunks(table.names.len()) {
                let row = row.iter().map(|(is_quoted, word)| match is_quoted {
                    false => (*word).to_owned(),
                    true if word.contains(['\n', '\'']) => format!("\n;{word}\n;\n"),
                    true => format!("'{word}'"),
                });
                let _ = writeln!(text, "{}", row.collect::<Vec<_>>().join(" "));
            }
        }
        text
    }
}

fn number(item: &str, word: &str) -> Result<f64, String> {
    let found = with_esd(word).map(|[value, _]| value);
    found
        .filter(|value| value.is_finite())
        .ok_or_else(|| format!("{item} is {word}, not a number"))
}

fn blocks<'w, 'a>(words: &'w [Word<'a>]) -> Vec<Block<'w, 'a>> {
    let starts = |word: &Word| {
        !word.0 && (word.1.get(..5)).is_some_and(|start| start.eq_ignore_ascii_case("data_"))
    };
    let mut at: Vec<usize> = (0..words.len()).filter(|&i| starts(&words[i])).collect();
    at.push(words.len());
    at.windows(2)
        .map(|pair| Block::new(&words[pair[0]..pair[1]]))
        .collect()
}

fn after(second: &Operation, first: &Operation) -> Operation {
    let [r, s] = [&second.rotation, &first.rotation];
    Operation {
        rotation: [0, 1, 2].map(|i| [0, 1, 2].map(|j| (0..3).map(|k| r[i][k] * s[k][j]).sum())),
        translation: [0, 1, 2].map(|i| {
            let turned = (0..3).map(|k| f64::from(r[i][k]) * first.translation[k]);
            turned.sum::<f64>() + second.translation[i]
        }),
        reverses_time: first.reverses_time != second.reverses_time,
        extra: Vec::new(),
    }
}

fn determinant(m: &[[i32; 3]; 3]) -> i32 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

fn is_near(between: f64, tolerance: f64) -> bool {
    (between - between.round()).abs() < tolerance
}

/// The mean of what the operations that keep the atom at `xyz` make of its moment.
fn kept(all: &[Operation], lengths: [f64; 3], xyz: [f64; 3], moment: [f64; 3]) -> [f64; 3] {
    let (mut sum, mut count) = ([0.0; 3], 0.0);
    for own in all {
        let turned = |v: [f64; 3], i: usize| -> f64 {
            (0..3).map(|j| f64::from(own.rotation[i][j]) * v[j]).sum()
        };
        if !(0..3).all(|i| is_near(turned(xyz, i) + own.translation[i] - xyz[i], NEAR)) {
            continue;
        }
        let sign =
            f64::from(determinant(&own.rotation)) * if own.reverses_time { -1.0 } else { 1.0 };
        let part = [0, 1, 2].map(|i| moment[i] / lengths[i]);
        for (i, sum) in sum.iter_mut().enumerate() {
            *sum += sign * turned(part, i) * lengths[i];
        }
        count += 1.0;
    }
    sum.map(|sum| sum / count)
}

fn size(m: [f64; 3]) -> f64 {
    m.iter().map(|m| m * m).sum::<f64>().sqrt()
}

/// 1 at every angle.
fn constant() -> MagneticFormFactor {
    MagneticFormFactor::from(vec![RadialTerm {
        weight: 1.0,
        order: 0,
        gaussians: [[0.0; 2]; 3],
        constant: 1.0,
    }])
}

fn free_name(label: &str, taken: &[MagneticAtom]) -> String {
    let plain = |c: char| if c.is_ascii_alphanumeric() { c } else { '_' };
    let own: String = label.chars().map(plain).collect();
    let is_free = |name: &String| taken.iter().all(|atom| atom.name != *name);
    let more = (2..).map(|n| format!("{own}_{n}"));
    let mut names = std::iter::once(own.clone()).chain(more);
    names.find(is_free).unwrap_or(own)
}

/// The structure of a magnetic CIF. Form factors are 1 at every angle until they are given.
pub fn magnetic_cif(phase: &str, text: &str) -> Result<Structure, EngineError> {
    read(phase, text).map_err(|error| match error {
        Refusal::Engine(error) => error,
        Refusal::Issue(issue) => refuse(issue.to_string()),
    })
}

pub(crate) fn read(phase: &str, text: &str) -> Result<Structure, Refusal> {
    let words = words(text);
    let all = blocks(&words);
    let mut own = all.iter().filter(|block| {
        [LABEL, "_space_group_symop_magn_"]
            .iter()
            .any(|start| block.has(start))
    });
    let block = own
        .next()
        .ok_or_else(|| refuse("no data block holds a magnetic structure".into()))?;
    let mut notes = Vec::new();
    if own.next().is_some() {
        notes.push("several magnetic structures: the first is read".to_owned());
    }
    let (mut made, moments) = structure(phase, block)?;
    notes.extend_from_slice(made.cif_notes());
    match &moments[..] {
        [] => notes.push("every moment is zero: there is no magnetic structure".to_owned()),
        atoms => {
            let names: Vec<_> = atoms.iter().map(|atom| atom.name.as_str()).collect();
            notes.push(format!(
                "a magnetic CIF names no form factors: give those of {}, which are 1 at every \
                 angle until then",
                names.join(", ")
            ));
        }
    }
    if !moments.is_empty() {
        made.magnetic = Some(Magnetic {
            nuclear: true,
            waves: vec![[0.0; 3]],
            operations: generators(block).map_err(refuse)?,
            moments: Moments::Atoms(moments),
        });
    }
    Ok(Structure {
        phase: made,
        ties: Vec::new(),
        restraints: Vec::new(),
        bodies: Vec::new(),
        notes,
    })
}

fn refuse(words: String) -> EngineError {
    EngineError::Unsupported(words)
}

/// Operations and centring translations, as the file has them.
fn generators(block: &Block<'_, '_>) -> Result<Vec<String>, String> {
    let mut all = block.values(OPERATION)?;
    all.extend(block.values(CENTRING)?);
    Ok(all.into_iter().map(str::to_owned).collect())
}

fn operations(block: &Block<'_, '_>) -> Result<Vec<Operation>, String> {
    let read = |item: &str| -> Result<Vec<Operation>, String> {
        let parse = |text: &&str| Operation::parse(text).map_err(|error| error.to_string());
        block.values(item)?.iter().map(parse).collect()
    };
    let (own, mut centrings) = (read(OPERATION)?, read(CENTRING)?);
    if own.is_empty() {
        return Err(format!(
            "the operations of the magnetic group are needed ({OPERATION}): its name alone does \
             not say them"
        ));
    }
    if own
        .iter()
        .chain(&centrings)
        .any(|own| !own.extra.is_empty())
    {
        return Err("operations of a superspace group are not read".to_owned());
    }
    if centrings.is_empty() {
        centrings.push(Operation::parse("x,y,z,+1").map_err(|error| error.to_string())?);
    }
    let pairs = centrings
        .iter()
        .flat_map(|t| own.iter().map(move |own| after(t, own)));
    Ok(pairs.collect())
}

fn structure(
    phase: &str,
    block: &Block<'_, '_>,
) -> Result<(Phase, Vec<MagneticAtom>), EngineError> {
    if let Some((_, what)) = REFUSED.iter().find(|(start, _)| block.has(start)) {
        return Err(refuse(format!("{what} in a magnetic CIF is not read")));
    }
    let all = operations(block).map_err(refuse)?;
    let alone = all
        .iter()
        .map(|own| operation(own.rotation, own.translation));
    let group = space_group(&alone.collect::<Result<Vec<_>, _>>()?)?;
    let mut cell = [0.0; 6];
    for (value, item) in cell.iter_mut().zip(CELL) {
        *value = block.number(item).map_err(refuse)?;
    }
    let mut text = cif_head(&cell, &group);
    if let Some(units) = block
        .values("_cell_formula_units_z")
        .map_err(refuse)?
        .first()
    {
        let _ = writeln!(text, "_cell_formula_units_Z {units}");
    }
    text += &block.atoms();
    let made = Phase::from_cif_text(phase, text.into())?;

    let labels = block.values(LABEL).map_err(refuse)?;
    let mut columns = Vec::new();
    for item in COMPONENTS {
        let column = block.values(item).map_err(refuse)?;
        if column.len() != labels.len() {
            return Err(refuse(format!(
                "the moments are needed along the axes of the crystal ({item}); Cartesian and \
                 spherical components are not read"
            )));
        }
        columns.push(column);
    }
    let sites = made.sites();
    let mut moments: Vec<MagneticAtom> = Vec::new();
    for (row, label) in labels.iter().enumerate() {
        let mut moment = [0.0; 3];
        for (i, value) in moment.iter_mut().enumerate() {
            *value = number(&format!("{} of {label}", COMPONENTS[i]), columns[i][row])
                .map_err(refuse)?;
        }
        if size(moment) == 0.0 {
            continue;
        }
        let site = (sites.iter().find(|site| site.label == *label)).ok_or_else(|| {
            refuse(format!(
                "{label} has a moment and is no atom of the structure"
            ))
        })?;
        if moments.iter().any(|own| own.site == *label) {
            return Err(refuse(format!("{label} has two moments")));
        }
        let [a, b, c, ..] = cell;
        let allowed = kept(&all, [a, b, c], site.xyz, moment);
        let off = [0, 1, 2].map(|i| allowed[i] - moment[i]);
        if size(off) > ASTRAY * size(moment) {
            return Err(refuse(format!(
                "the operations that keep {label} in its place do not keep its moment"
            )));
        }
        moments.push(MagneticAtom {
            name: free_name(label, &moments),
            site: (*label).to_owned(),
            image: "x,y,z".to_owned(),
            form_factor: constant(),
            multipoles: Vec::new(),
            moments: vec![FourierMoment {
                real: allowed,
                imaginary: [0.0; 3],
            }],
            spherical: false,
        });
    }
    Ok((made, moments))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tetragonal cell whose two Mn, at 0 and at the centre, have opposite moments along c.
    const TWO: &str = "#\\#CIF_1.1\ndata_other\n_cell_length_a 1\ndata_two
_parent_space_group.child_transform_Pp_abc 'a,b,c;0,0,0'
_space_group_magn.number_BNS 81.33
_cell_length_a 4.8736(2)\n_cell_length_b 4.8736(2)\n_cell_length_c 3.3000
_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90
loop_
_space_group_symop_magn_operation.id
_space_group_symop_magn_operation.xyz
1 x,y,z,+1
2 -x,-y,z,+1
3 -y+1/2,x+1/2,z+1/2,-1
4 y+1/2,-x+1/2,z+1/2,-1
loop_
_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y
_atom_site_fract_z\n_atom_site_U_iso_or_equiv
Mn1 Mn 0 0 0 0.004
F1 F 0.305 0.305 0 0.01
loop_
_atom_site_moment.label
_atom_site_moment.crystalaxis_x
_atom_site_moment.crystalaxis_y
_atom_site_moment.crystalaxis_z
_atom_site_moment.symmform
Mn1 0 0 4.6(1) 0,0,mz
F1 0 0 0 .
";

    fn made(text: &str) -> Structure {
        read("two", text).unwrap()
    }

    fn told(text: &str) -> String {
        read("two", text).unwrap_err().to_string()
    }

    #[test]
    fn a_structure_with_time_reversal_is_read() {
        let found = made(TWO);
        assert_eq!(found.phase.cell()[0], 4.8736);
        assert_eq!(found.phase.space_group().operations().len(), 4);
        let magnetic = found.phase.magnetic.unwrap();
        assert_eq!(magnetic.waves, [[0.0; 3]]);
        assert_eq!(magnetic.operations[2], "-y+1/2,x+1/2,z+1/2,-1");
        let Moments::Atoms(atoms) = &magnetic.moments else {
            panic!()
        };
        assert_eq!(atoms.len(), 1);
        assert_eq!((&*atoms[0].name, &*atoms[0].site), ("Mn1", "Mn1"));
        assert_eq!(atoms[0].moments[0].real, [0.0, 0.0, 4.6]);
        assert!(
            found
                .notes
                .iter()
                .any(|note| note.contains("give those of Mn1"))
        );
    }

    #[test]
    fn rounded_components_are_put_where_the_site_allows_them() {
        // Along the axis 2 at x, 2x of a hexagonal cell the components are m, 2m.
        let text = TWO
            .replace("3.3000", "5")
            .replace("gamma 90", "gamma 120")
            .replace(
                "2 -x,-y,z,+1\n3 -y+1/2,x+1/2,z+1/2,-1\n4 y+1/2,-x+1/2,z+1/2,-1",
                "2 y-x,y,-z,+1",
            )
            .replace("Mn1 0 0 4.6(1)", "Mn1 1.15 2.31 0")
            .replace("0.305 0.305 0", "0.3 0.6 0");
        let magnetic = made(&text).phase.magnetic.unwrap();
        let Moments::Atoms(atoms) = &magnetic.moments else {
            panic!()
        };
        let [x, y, z] = atoms[0].moments[0].real;
        assert!((y - 2.0 * x).abs() < 1e-12 && (y - 2.31).abs() < 0.01 && z == 0.0);
    }

    #[test]
    fn a_structure_without_moments_has_no_magnetic_model() {
        let found = made(&TWO.replace("4.6(1)", "0.0"));
        assert!(found.phase.magnetic.is_none());
        assert!(
            found
                .notes
                .iter()
                .any(|note| note.contains("every moment is zero"))
        );
    }

    #[test]
    fn what_is_not_followed_is_refused_by_name() {
        for (from, to, words) in [
            ("0 0 4.6(1)", "4.6 0 0", "do not keep its moment"),
            ("0 0 4.6(1)", "0 0 ?", "crystalaxis_z of Mn1 is ?"),
            ("crystalaxis_", "Cartn_", "Cartesian"),
            ("Mn1 0 0 4.6(1)", "Mn2 0 0 4.6(1)", "Mn2 has a moment"),
            (
                "magn_operation.xyz",
                "magn_operation.other",
                "its name alone",
            ),
            ("magn_operation.", "magn_ssg_operation.", "superspace"),
        ] {
            let said = told(&TWO.replace(from, to));
            assert!(said.contains(words), "{to}: {said}");
        }
        assert!(!is_magnetic(
            "data_a\n_cell_length_a 4\n# _atom_site_moment.label\n"
        ));
    }
}
